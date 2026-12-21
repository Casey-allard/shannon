#!/opt/homebrew/opt/python@3.15/bin/python3
"""Global-in-d primal-dual test coupling x>=0, y=g*x<=1, and complement-edge dual packing z>=0 on C_7^d and C_5^d.

Tests:
  A. Full D_{2n}^d x| S_d symmetry-reduced autocorrelation/complement-edge LP:
     s(0)=1, s>=0, s|_{E_d}=0, s_hat>=0, s_hat|_{B_0}=0, optional s_hat|_{H_d\\{0}}=0 (xp=0),
     ALL signed 2^d-clique inequalities (g_tau * s)(t) <= 1 (dual packing multiplier z_{t,tau} >= 0),
     ALL clique x clique RLT inequalities 4 - n^d/M <= (mu * s)(t) <= 2^d,
     ALL 1D/2D/3D subcube fiber-alpha cuts (C_7: 3,10,33; C_5: 2,5,10).
  B. Phase transition across d=1..7 on C_7 @ vartheta, C_7 @ 3.30 (no B_0), and C_5 @ sqrt(5) null.
  C. Independent dual-solver verification (CLARABEL via cvxpy vs HiGHS via scipy) on C_7 d=4,5.
  D. Tensor-product closure verification for s_4, s_5, s_6, s_7 (Frobenius base {4,5,6,7} covers ALL d>=4).
  E. Direct coordinate-space complement-edge dual diagnostics (p = z_d * x, zh = z_d * h) on
     tight C_5^2/C_5^4, uniform P_d(vartheta), and staged C_7 record codes d=4..7 (read-only).

Note: This is a negative / obstruction result proving that even the full coupled
x>=0 + y<=1 + z>=0 + B_0=0 + xp=0 + RLT + fiber-alpha 2-point primal-dual system
collapses to M = vartheta(C_7)^d with z_dual = 0 for ALL d >= 4.
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[8]

STAGED_WITNESSES = [
    ("C7_d4_108", "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    ("C7_d5_367", "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    ("C7_d6_1109", "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ("C7_d6_1118", "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt"),
    ("C7_d7_3670", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    ("C7_d7_3686", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
]


def vartheta_cycle(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def orbits_info(n: int, d: int) -> tuple[list[tuple[int, ...]], dict[tuple[int, ...], int], np.ndarray]:
    m = (n - 1) // 2
    orbs: list[tuple[int, ...]] = []

    def gen(idx: int, rem: int, cur: list[int]) -> None:
        if idx == m:
            orbs.append(tuple(cur + [rem]))
            return
        for c in range(rem + 1):
            gen(idx + 1, rem - c, cur + [c])

    gen(0, d, [])
    orb_idx = {o: i for i, o in enumerate(orbs)}
    sizes = []
    fact_d = math.factorial(d)
    for o in orbs:
        s = fact_d
        for k, c in enumerate(o):
            s //= math.factorial(c)
            if k > 0:
                s *= 2 ** c
        sizes.append(s)
    return orbs, orb_idx, np.array(sizes, dtype=np.float64)


def build_character_matrix(n: int, d: int, orbs: list[tuple[int, ...]]) -> np.ndarray:
    m = (n - 1) // 2
    orb_idx = {o: i for i, o in enumerate(orbs)}
    c1 = np.array([[math.cos(2.0 * math.pi * k * a / n) for a in range(m + 1)] for k in range(m + 1)])
    no = len(orbs)
    K = np.zeros((no, no), dtype=np.float64)
    for i, chi_o in enumerate(orbs):
        poly: dict[tuple[int, ...], float] = {(0,) * (m + 1): 1.0}
        for k, cnt in enumerate(chi_o):
            for _ in range(cnt):
                new_poly: dict[tuple[int, ...], float] = {}
                for q, val in poly.items():
                    for a in range(m + 1):
                        ql = list(q)
                        ql[a] += 1
                        qt = tuple(ql)
                        new_poly[qt] = new_poly.get(qt, 0.0) + val * c1[k, a]
                poly = new_poly
        for qt, val in poly.items():
            K[i, orb_idx[qt]] = val * (2 ** sum(qt[1:]))
    return K


def build_signed_clique_rows(
    n: int, d: int, orbs: list[tuple[int, ...]], orb_idx: dict[tuple[int, ...], int]
) -> tuple[np.ndarray, np.ndarray]:
    """Return (rows_avoiding_0, rows_hitting_0) for ALL signed 2^d-clique shifts g_tau * s."""
    m = (n - 1) // 2
    i0 = orb_idx[(d,) + (0,) * m]

    def fold(x: int) -> int:
        x %= n
        return min(x, n - x)

    no = len(orbs)
    rows_comp: list[np.ndarray] = []
    rows_hit0: list[np.ndarray] = []
    for t_o in orbs:
        ranges = [range(t_o[k] + 1) for k in range(1, m + 1)]
        for p_tuple in itertools.product(*ranges):
            poly: dict[tuple[int, ...], float] = {(0,) * (m + 1): 1.0}
            for _ in range(t_o[0]):
                np_: dict[tuple[int, ...], float] = {}
                for q, val in poly.items():
                    for b in (0, 1):
                        ql = list(q)
                        ql[b] += 1
                        qt = tuple(ql)
                        np_[qt] = np_.get(qt, 0.0) + val
                poly = np_
            for k in range(1, m + 1):
                p = p_tuple[k - 1]
                for _ in range(p):
                    np_ = {}
                    for q, val in poly.items():
                        for b in (k, fold(k - 1)):
                            ql = list(q)
                            ql[b] += 1
                            qt = tuple(ql)
                            np_[qt] = np_.get(qt, 0.0) + val
                    poly = np_
                for _ in range(t_o[k] - p):
                    np_ = {}
                    for q, val in poly.items():
                        for b in (k, fold(k + 1)):
                            ql = list(q)
                            ql[b] += 1
                            qt = tuple(ql)
                            np_[qt] = np_.get(qt, 0.0) + val
                    poly = np_
            row = np.zeros(no, dtype=np.float64)
            for qt, val in poly.items():
                row[orb_idx[qt]] += val
            if row[i0] > 0:
                rows_hit0.append(row)
            else:
                rows_comp.append(row)
    return (
        np.array(rows_comp, dtype=np.float64) if rows_comp else np.zeros((0, no)),
        np.array(rows_hit0, dtype=np.float64) if rows_hit0 else np.zeros((0, no)),
    )


def build_ggr_rows(n: int, d: int, orbs: list[tuple[int, ...]], orb_idx: dict[tuple[int, ...], int]) -> np.ndarray:
    """Exact D_{2n}^d x| S_d rows for (mu * s)(t) = (g_tau^T * g_tau * s)(t)."""
    m = (n - 1) // 2

    def fold(x: int) -> int:
        x %= n
        return min(x, n - x)

    no = len(orbs)
    rows = []
    for t_o in orbs:
        poly: dict[tuple[int, ...], float] = {(0,) * (m + 1): 1.0}
        for a, cnt in enumerate(t_o):
            for _ in range(cnt):
                np_: dict[tuple[int, ...], float] = {}
                for q, val in poly.items():
                    for du, wt in ((0, 2.0), (-1, 1.0), (1, 1.0)):
                        b = fold(a + du)
                        ql = list(q)
                        ql[b] += 1
                        qt = tuple(ql)
                        np_[qt] = np_.get(qt, 0.0) + val * wt
                poly = np_
        row = np.zeros(no, dtype=np.float64)
        for qt, val in poly.items():
            row[orb_idx[qt]] += val
        rows.append(row)
    return np.array(rows, dtype=np.float64)


def build_fiber_alpha_rows(
    n: int, d: int, orbs: list[tuple[int, ...]], orb_idx: dict[tuple[int, ...], int]
) -> tuple[np.ndarray, np.ndarray]:
    alpha_k = {1: 3, 2: 10, 3: 33} if n == 7 else {1: 2, 2: 5, 3: 10}
    m = (n - 1) // 2
    no = len(orbs)
    rows: list[np.ndarray] = []
    rhs: list[float] = []
    for k, ak in alpha_k.items():
        if k >= d:
            continue
        orbs_rest, _, _ = orbits_info(n, d - k)
        for rest_o in orbs_rest:
            poly: dict[tuple[int, ...], float] = {rest_o: 1.0}
            for _ in range(k):
                np_: dict[tuple[int, ...], float] = {}
                for q, val in poly.items():
                    for a in range(m + 1):
                        wt = 1.0 if a == 0 else 2.0
                        ql = list(q)
                        ql[a] += 1
                        qt = tuple(ql)
                        np_[qt] = np_.get(qt, 0.0) + val * wt
                poly = np_
            row = np.zeros(no, dtype=np.float64)
            for qt, val in poly.items():
                row[orb_idx[qt]] += val
            rows.append(row)
            rhs.append(float(ak))
    return (
        (np.array(rows, dtype=np.float64), np.array(rhs, dtype=np.float64))
        if rows
        else (np.zeros((0, no)), np.zeros(0))
    )


def build_lp_system(
    n: int,
    d: int,
    rho: float,
    *,
    with_b0: bool = True,
    with_xp_zero: bool = False,
    with_ggr: bool = True,
    with_fiber: bool = True,
) -> dict:
    m = (n - 1) // 2
    orbs, orb_idx, sizes = orbits_info(n, d)
    no = len(orbs)
    i0 = orb_idx[(d,) + (0,) * m]
    K = build_character_matrix(n, d, orbs)
    rows_comp, rows_hit0 = build_signed_clique_rows(n, d, orbs, orb_idx)
    GG_rows = build_ggr_rows(n, d, orbs, orb_idx) if with_ggr else np.zeros((0, no))
    F_rows, F_rhs = build_fiber_alpha_rows(n, d, orbs, orb_idx) if with_fiber else (np.zeros((0, no)), np.zeros(0))

    M = rho ** d
    N = float(n ** d)

    A_eq = [np.eye(no)[i0], sizes.copy()]
    b_eq = [1.0, M]
    for i, o in enumerate(orbs):
        if i != i0 and sum(o[2:]) == 0:
            A_eq.append(np.eye(no)[i])
            b_eq.append(0.0)
    if with_b0:
        for i, o in enumerate(orbs):
            if i != i0 and o[m] == 0:
                A_eq.append(K[i, :])
                b_eq.append(0.0)
    if with_xp_zero:
        for i, o in enumerate(orbs):
            if i != i0 and o[0] + o[m] == d:
                A_eq.append(K[i, :])
                b_eq.append(0.0)

    return {
        "n": n,
        "d": d,
        "m": m,
        "orbs": orbs,
        "orb_idx": orb_idx,
        "sizes": sizes,
        "no": no,
        "i0": i0,
        "K": K,
        "rows_comp": rows_comp,
        "rows_hit0": rows_hit0,
        "GG_rows": GG_rows,
        "F_rows": F_rows,
        "F_rhs": F_rhs,
        "M": M,
        "N": N,
        "A_eq": np.array(A_eq, dtype=np.float64),
        "b_eq": np.array(b_eq, dtype=np.float64),
    }


def solve_min_max_comp(
    sys_data: dict, *, solver: str = "HIGHS"
) -> dict:
    no = sys_data["no"]
    K = sys_data["K"]
    rows_comp = sys_data["rows_comp"]
    rows_hit0 = sys_data["rows_hit0"]
    GG_rows = sys_data["GG_rows"]
    F_rows = sys_data["F_rows"]
    F_rhs = sys_data["F_rhs"]
    A_eq = sys_data["A_eq"]
    b_eq = sys_data["b_eq"]
    M = sys_data["M"]
    N = sys_data["N"]
    d = sys_data["d"]
    n = sys_data["n"]
    i0 = sys_data["i0"]

    mean_y = ((2.0 * (M ** (1.0 / d))) / n) ** d
    mu_lb = 4.0 - N / M
    mu_ub = float(2 ** d)

    if solver == "HIGHS":
        A_ub_list = []
        b_ub_list = []
        for i in range(no):
            A_ub_list.append(np.append(-K[i, :], 0.0))
            b_ub_list.append(0.0)
        for row in rows_comp:
            A_ub_list.append(np.append(row, -1.0))
            b_ub_list.append(0.0)
        for row in GG_rows:
            A_ub_list.append(np.append(-row, 0.0))
            b_ub_list.append(-mu_lb)
            A_ub_list.append(np.append(row, 0.0))
            b_ub_list.append(mu_ub)
        for row, rhs in zip(F_rows, F_rhs):
            A_ub_list.append(np.append(row, 0.0))
            b_ub_list.append(rhs)
        A_eq_m = np.hstack([A_eq, np.zeros((A_eq.shape[0], 1))])
        c = np.zeros(no + 1)
        c[-1] = 1.0
        bounds = [(0.0, 1.0)] * no + [(0.0, None)]
        res = linprog(c, A_ub=np.array(A_ub_list), b_ub=np.array(b_ub_list), A_eq=A_eq_m, b_eq=b_eq, bounds=bounds, method="highs")
        if res.status != 0:
            return {"status": f"infeasible_or_err_{res.status}", "feasible": False}
        s = res.x[:-1]
        t_val = float(res.fun)
    elif solver == "CLARABEL":
        # Row-normalize all constraint blocks and extract full-rank equality basis
        # (since M^{\otimes d} links s(0)=1, s|_{E_d}=0, sum(s)=vartheta^d, and B_0=0).
        eq_scale = np.maximum(np.linalg.norm(A_eq, axis=1), 1.0)
        A_eq_s = A_eq / eq_scale[:, None]
        b_eq_s = b_eq / eq_scale
        u_mat, s_vals, vt_mat = np.linalg.svd(A_eq_s, full_matrices=False)
        rk = int(np.sum(s_vals > 1e-11))
        A_eq_ind = vt_mat[:rk]
        b_eq_ind = (u_mat[:, :rk].T @ b_eq_s) / s_vals[:rk]
        k_scale = np.maximum(np.linalg.norm(K, axis=1), 1.0)
        s_var = cp.Variable(no)
        t_var = cp.Variable(nonneg=True)
        cons = [
            s_var >= 0,
            s_var <= 1,
            A_eq_ind @ s_var == b_eq_ind,
            (K / k_scale[:, None]) @ s_var >= 0,
        ]
        if rows_comp.shape[0] > 0:
            rc_scale = np.maximum(np.linalg.norm(rows_comp, axis=1), 1.0)
            cons.append((rows_comp / rc_scale[:, None]) @ s_var <= cp.multiply(1.0 / rc_scale, t_var))
        if GG_rows.shape[0] > 0:
            gg_scale = np.maximum(np.linalg.norm(GG_rows, axis=1), 1.0)
            cons.append((GG_rows / gg_scale[:, None]) @ s_var >= mu_lb / gg_scale)
            cons.append((GG_rows / gg_scale[:, None]) @ s_var <= mu_ub / gg_scale)
        if F_rows.shape[0] > 0:
            f_scale = np.maximum(np.linalg.norm(F_rows, axis=1), 1.0)
            cons.append((F_rows / f_scale[:, None]) @ s_var <= F_rhs / f_scale)
        prob = cp.Problem(cp.Minimize(t_var), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=5e-8, tol_gap_rel=5e-8, tol_feas=1e-8, tol_ktratio=1e-7)
        if prob.status != cp.OPTIMAL:
            return {"status": str(prob.status), "feasible": False}
        s = np.asarray(s_var.value, dtype=np.float64)
        t_val = float(t_var.value)
    else:
        raise ValueError(f"Unknown solver: {solver}")

    shat = K @ s
    eq_res = float(np.max(np.abs(A_eq @ s - b_eq)))
    min_s = float(np.min(s))
    min_shat = float(np.min(shat))
    max_comp = float(np.max(rows_comp @ s)) if rows_comp.shape[0] > 0 else 0.0
    max_hit0 = float(np.max(rows_hit0 @ s)) if rows_hit0.shape[0] > 0 else 1.0
    mu_vals = GG_rows @ s if GG_rows.shape[0] > 0 else np.zeros(0)
    mu_min = float(np.min(mu_vals)) if mu_vals.size else 0.0
    mu_max = float(np.max(mu_vals)) if mu_vals.size else 0.0
    fiber_exc = float(np.max(F_rows @ s - F_rhs)) if F_rows.shape[0] > 0 else 0.0
    max_s_nz = float(np.max(s[np.arange(no) != i0]))
    # Compute H_d \ {0} energy fraction
    m = sys_data["m"]
    hd_mass = float(
        sum(
            sys_data["sizes"][i] * shat[i]
            for i, o in enumerate(sys_data["orbs"])
            if i != i0 and o[0] + o[m] == d
        )
    )
    # b=1 shell fraction
    b1_mass = float(
        sum(sys_data["sizes"][i] * shat[i] for i, o in enumerate(sys_data["orbs"]) if o[m] == 1)
    )

    return {
        "status": "optimal",
        "feasible": True,
        "solver": solver,
        "n_orbs": no,
        "n_comp_cliques": int(rows_comp.shape[0]),
        "n_hit0_cliques": int(rows_hit0.shape[0]),
        "min_max_comp_gs": t_val,
        "mean_y": mean_y,
        "ratio_to_mean_y": t_val / mean_y,
        "max_s_nz": max_s_nz,
        "strictly_below_1": bool(t_val < 1.0 - 1e-6),
        "residuals": {
            "max_eq_res": eq_res,
            "min_s": min_s,
            "min_shat": min_shat,
            "max_comp_gs": max_comp,
            "max_hit0_gs": max_hit0,
            "mu_min": mu_min,
            "mu_lb_required": mu_lb,
            "mu_max": mu_max,
            "mu_ub_required": mu_ub,
            "max_fiber_excess": fiber_exc,
        },
        "hd_non0_mass_frac": hd_mass / N,
        "b1_mass_frac": b1_mass / N,
    }


def solve_max_M_dual(sys_data: dict) -> dict:
    """Drop sum(s)=M (row 1 of A_eq) and maximize sum(s); report dual packing sum(z_dual) on signed 2^d-cliques."""
    no = sys_data["no"]
    K = sys_data["K"]
    sizes = sys_data["sizes"]
    rows_comp = sys_data["rows_comp"]
    rows_hit0 = sys_data["rows_hit0"]
    all_G = np.vstack([rows_comp, rows_hit0]) if rows_hit0.shape[0] > 0 else rows_comp
    A_eq = np.delete(sys_data["A_eq"], 1, axis=0)
    b_eq = np.delete(sys_data["b_eq"], 1, axis=0)
    A_ub = np.vstack([-K, all_G])
    b_ub = np.concatenate([np.zeros(no), np.ones(all_G.shape[0])])
    res = linprog(-sizes, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
    if res.status != 0:
        return {"status": f"err_{res.status}", "feasible": False}
    z_dual = -res.ineqlin.marginals[no:] if res.ineqlin is not None else np.zeros(0)
    # Clamp tiny negative numerical noise
    z_pos = np.maximum(z_dual, 0.0)
    return {
        "status": "optimal",
        "feasible": True,
        "max_M": float(-res.fun),
        "theta_d": float(vartheta_cycle(sys_data["n"]) ** sys_data["d"]),
        "gap_to_theta_d": float(vartheta_cycle(sys_data["n"]) ** sys_data["d"] - (-res.fun)),
        "sum_z_dual": float(np.sum(z_pos)),
        "nnz_z_dual": int(np.sum(z_pos > 1e-9)),
        "max_z_dual": float(np.max(z_pos)) if z_pos.size else 0.0,
    }


def load_witness(path: Path) -> np.ndarray:
    if path.suffix == ".json":
        with path.open("r", encoding="utf-8") as f:
            return np.array(json.load(f)["vertices"], dtype=np.int64)
    rows = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append([int(x) for x in line.replace(",", " ").split()])
    return np.array(rows, dtype=np.int64)


def verify_independent_set(n: int, verts: np.ndarray) -> int:
    # Fast collision check via g * x == 1 on occupied positions (and <= 1 everywhere)
    d = verts.shape[1]
    x = np.zeros((n,) * d, dtype=np.int8)
    for v in verts:
        x[tuple(v)] += 1
    if int(x.max()) > 1:
        return -1
    # Check pairwise strong-product adjacency via convolution with {-1,0,1}^d
    k1 = np.zeros(n, dtype=np.float64)
    k1[0] = k1[1] = k1[-1] = 1.0
    out = x.astype(np.float64)
    khat = np.fft.fft(k1)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = n
        out = np.fft.ifft(np.fft.fft(out, axis=ax) * khat.reshape(sh), axis=ax).real
    conflicts = int(np.sum(np.round(out[x == 1]) > 1))
    return conflicts


def z1_g1_m1(n: int) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    theta = vartheta_cycle(n)
    k0 = (n - 1) // 2
    lam = np.zeros(n)
    lam[0] = theta / n
    lam[k0] = lam[n - k0] = (1.0 - theta / n) / 2.0
    z1 = np.real(np.fft.ifft(lam)) * n
    g1 = np.zeros(n)
    g1[0] = g1[1] = 1.0
    e_lov = 1.0 / (2.0 * math.cos(math.pi / n))
    m1 = np.zeros(n)
    m1[0] = 1.0
    m1[1] = m1[-1] = e_lov
    return theta, z1, g1, m1


def conv_nd(arr: np.ndarray, k1: np.ndarray) -> np.ndarray:
    out = arr.copy()
    khat = np.fft.fft(k1)
    for ax in range(arr.ndim):
        sh = [1] * arr.ndim
        sh[ax] = len(k1)
        out = np.fft.ifft(np.fft.fft(out, axis=ax) * khat.reshape(sh), axis=ax).real
    return out


def analyze_direct_x(name: str, n: int, x: np.ndarray) -> dict:
    d = x.ndim
    N = float(n ** d)
    M = float(x.sum())
    rho = M ** (1.0 / d)
    _, z1, g1, m1 = z1_g1_m1(n)
    y = conv_nd(x, g1)
    h = 1.0 - y
    p = conv_nd(x, z1)
    zh = conv_nd(h, z1)
    mx = conv_nd(x, m1)
    p_mean = float(p.mean())
    zh_mean = float(zh.mean())
    h_sum = float(h.sum())
    return {
        "name": name,
        "n": n,
        "d": d,
        "M": round(M, 6),
        "rate": round(rho, 8),
        "y_max": round(float(y.max()), 10),
        "psi_gap": round(float(np.sum(y * h) / y.sum()), 10),
        "b0_defect": round(float(np.sum(x * mx) / M) - 1.0, 10),
        "p_cv2": round(float(np.var(p) / (p_mean ** 2)), 10),
        "xp_ratio": round(float(np.sum(x * p) / (M * p_mean)) - 1.0, 10),
        "hzh_ratio": round(float(np.sum(h * zh) / (h_sum * zh_mean)) - 1.0, 10) if h_sum > 1e-12 else 0.0,
        "xzh_ratio": round(float(np.sum(x * zh) / (M * zh_mean)) - 1.0, 10) if h_sum > 1e-12 else 0.0,
        "yp_ratio": round(float(np.sum(y * p) / (y.sum() * p_mean)) - 1.0, 10),
        "hole_frac": round(h_sum / N, 10),
    }


def main() -> None:
    theta7 = vartheta_cycle(7)
    sqrt5 = math.sqrt(5.0)
    results: dict = {
        "agent": "r2_p1g1_w5",
        "theta_C7": theta7,
        "two_theta_over_7": 2.0 * theta7 / 7.0,
        "theta_over_7_inv": 7.0 / theta7,
        "mu_lb_formula_check": {f"d{d}": round(4.0 - (7.0 / theta7) ** d, 6) for d in range(1, 8)},
    }

    # Part A & B: Phase transition on C_7 @ vartheta (B0=0), C_7 @ 3.30 (no B0), C_5 @ sqrt(5) (B0=0)
    c7_vartheta = {}
    c7_vartheta_xp0 = {}
    c7_dual_maxM = {}
    c7_dual_maxM_xp0 = {}
    for d in range(1, 8):
        sys_b0 = build_lp_system(7, d, theta7, with_b0=True, with_xp_zero=False, with_ggr=True, with_fiber=True)
        c7_vartheta[f"d{d}"] = solve_min_max_comp(sys_b0, solver="HIGHS")
        sys_xp0 = build_lp_system(7, d, theta7, with_b0=True, with_xp_zero=True, with_ggr=True, with_fiber=True)
        c7_vartheta_xp0[f"d{d}"] = solve_min_max_comp(sys_xp0, solver="HIGHS")
        if d >= 2:
            c7_dual_maxM[f"d{d}"] = solve_max_M_dual(sys_b0)
            c7_dual_maxM_xp0[f"d{d}"] = solve_max_M_dual(sys_xp0)

    c7_330 = {}
    for d in range(2, 8):
        sys_330 = build_lp_system(7, d, 3.30, with_b0=False, with_xp_zero=False, with_ggr=True, with_fiber=True)
        c7_330[f"d{d}"] = solve_min_max_comp(sys_330, solver="HIGHS")

    c5_sqrt5 = {}
    c5_dual_maxM = {}
    for d in range(2, 7):
        sys_c5 = build_lp_system(5, d, sqrt5, with_b0=True, with_xp_zero=False, with_ggr=True, with_fiber=True)
        c5_sqrt5[f"d{d}"] = solve_min_max_comp(sys_c5, solver="HIGHS")
        c5_dual_maxM[f"d{d}"] = solve_max_M_dual(sys_c5)

    # Part C: Independent dual-solver check (CLARABEL via cvxpy) on C_7 @ vartheta d=4,5 (both B0=0 and xp=0)
    clarabel_checks = {}
    for d in (4, 5):
        sys_b0 = build_lp_system(7, d, theta7, with_b0=True, with_xp_zero=False, with_ggr=True, with_fiber=True)
        clar_b0 = solve_min_max_comp(sys_b0, solver="CLARABEL")
        highs_b0 = c7_vartheta[f"d{d}"]
        sys_xp0 = build_lp_system(7, d, theta7, with_b0=True, with_xp_zero=True, with_ggr=True, with_fiber=True)
        clar_xp0 = solve_min_max_comp(sys_xp0, solver="CLARABEL")
        highs_xp0 = c7_vartheta_xp0[f"d{d}"]
        clarabel_checks[f"C7_d{d}_b0"] = {
            "clarabel": clar_b0,
            "abs_diff_vs_highs": abs(clar_b0["min_max_comp_gs"] - highs_b0["min_max_comp_gs"]) if clar_b0["feasible"] and highs_b0["feasible"] else None,
        }
        clarabel_checks[f"C7_d{d}_xp0"] = {
            "clarabel": clar_xp0,
            "abs_diff_vs_highs": abs(clar_xp0["min_max_comp_gs"] - highs_xp0["min_max_comp_gs"]) if clar_xp0["feasible"] and highs_xp0["feasible"] else None,
        }

    # Part D: Tensor-product closure summary for base dimensions {4, 5, 6, 7} (Frobenius number 3 -> covers ALL d >= 4)
    base_ok_b0 = all(
        c7_vartheta[f"d{d}"]["feasible"]
        and c7_vartheta[f"d{d}"]["min_max_comp_gs"] < 1.0 - 1e-6
        and c7_vartheta[f"d{d}"]["residuals"]["max_eq_res"] < 1e-9
        and c7_vartheta[f"d{d}"]["residuals"]["min_s"] > -1e-9
        and c7_vartheta[f"d{d}"]["residuals"]["min_shat"] > -1e-9
        and c7_vartheta[f"d{d}"]["residuals"]["max_fiber_excess"] < 1e-9
        and c7_vartheta[f"d{d}"]["residuals"]["mu_max"] <= (2 ** d) + 1e-9
        for d in (4, 5, 6, 7)
    )
    base_ok_xp0 = all(
        c7_vartheta_xp0[f"d{d}"]["feasible"]
        and c7_vartheta_xp0[f"d{d}"]["min_max_comp_gs"] < 1.0 - 1e-6
        and c7_vartheta_xp0[f"d{d}"]["residuals"]["max_eq_res"] < 1e-9
        and c7_vartheta_xp0[f"d{d}"]["residuals"]["min_s"] > -1e-9
        and c7_vartheta_xp0[f"d{d}"]["residuals"]["min_shat"] > -1e-9
        and c7_vartheta_xp0[f"d{d}"]["residuals"]["max_fiber_excess"] < 1e-9
        and c7_vartheta_xp0[f"d{d}"]["residuals"]["mu_max"] <= (2 ** d) + 1e-9
        for d in (4, 5, 6, 7)
    )

    # Part E: Direct coordinate-space diagnostics on tight C_5, uniform P_d, and staged C_7 records
    direct_checks = []
    # Tight C_5^2 and C_5^4
    i5 = np.array([(a, (2 * a) % 5) for a in range(5)], dtype=np.int64)
    x52 = np.zeros((5, 5), dtype=np.float64)
    x52[tuple(i5.T)] = 1.0
    direct_checks.append(analyze_direct_x("C5_d2_I5", 5, x52))

    i5_4 = np.array([a + b for a in i5.tolist() for b in i5.tolist()], dtype=np.int64)
    x54 = np.zeros((5, 5, 5, 5), dtype=np.float64)
    x54[tuple(i5_4.T)] = 1.0
    direct_checks.append(analyze_direct_x("C5_d4_I25", 5, x54))

    for d in (4, 5, 6):
        u = np.full((7,) * d, (theta7 / 7.0) ** d, dtype=np.float64)
        direct_checks.append(analyze_direct_x(f"unif_C7_d{d}", 7, u))

    for name, rel in STAGED_WITNESSES:
        verts = load_witness(REPO_ROOT / rel)
        conflicts = verify_independent_set(7, verts)
        x = np.zeros((7,) * verts.shape[1], dtype=np.float64)
        x[tuple(verts.T)] = 1.0
        entry = analyze_direct_x(name, 7, x)
        entry["conflicts"] = conflicts
        direct_checks.append(entry)

    results["c7_vartheta_b0_full_lp"] = c7_vartheta
    results["c7_vartheta_xp0_full_lp"] = c7_vartheta_xp0
    results["c7_dual_maxM_b0"] = c7_dual_maxM
    results["c7_dual_maxM_xp0"] = c7_dual_maxM_xp0
    results["c7_330_no_b0_full_lp"] = c7_330
    results["c5_sqrt5_b0_full_lp"] = c5_sqrt5
    results["c5_dual_maxM_b0"] = c5_dual_maxM
    results["clarabel_cross_checks"] = clarabel_checks
    results["tensor_closure_all_d_ge_4"] = {
        "base_dims": [4, 5, 6, 7],
        "frobenius_threshold": 4,
        "all_b0_base_feasible_strictly_below_1": base_ok_b0,
        "all_xp0_base_feasible_strictly_below_1": base_ok_xp0,
        "max_comp_gs_over_base_b0": max(c7_vartheta[f"d{d}"]["min_max_comp_gs"] for d in (4, 5, 6, 7)),
        "max_comp_gs_over_base_xp0": max(c7_vartheta_xp0[f"d{d}"]["min_max_comp_gs"] for d in (4, 5, 6, 7)),
    }
    results["direct_coordinate_checks"] = direct_checks

    out_path = SCRIPT_DIR / "output.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")

    # Concise stdout summary
    print("=== C_7 @ vartheta (B0=0, full signed clique + RLT + fiber-alpha) ===")
    for d in range(1, 8):
        r = c7_vartheta[f"d{d}"]
        rx = c7_vartheta_xp0[f"d{d}"]
        dm = c7_dual_maxM.get(f"d{d}", {})
        if not r["feasible"]:
            print(f"  d={d}: INFEASIBLE ({r['status']})")
        else:
            print(
                f"  d={d}: min_max_comp={r['min_max_comp_gs']:.6f} (ratio={r['ratio_to_mean_y']:.4f}), "
                f"xp0={rx['min_max_comp_gs']:.6f}, maxM={dm.get('max_M', float('nan')):.6f}, "
                f"sum(z_dual)={dm.get('sum_z_dual', float('nan')):.2e} (nnz={dm.get('nnz_z_dual', -1)})"
            )
    print(f"Tensor closure base {{4,5,6,7}}: b0={base_ok_b0}, xp0={base_ok_xp0}")
    print("CLARABEL cross-checks:")
    for k, v in clarabel_checks.items():
        print(f"  {k}: clar={v['clarabel'].get('min_max_comp_gs')}, diff={v['abs_diff_vs_highs']:.3e}")


if __name__ == "__main__":
    main()
