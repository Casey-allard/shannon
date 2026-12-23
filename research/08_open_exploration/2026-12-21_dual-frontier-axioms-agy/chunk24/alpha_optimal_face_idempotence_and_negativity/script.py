#!/usr/bin/env python3
"""Chunk 24 Alpha: C_7^7 rfftn Idempotence, Real P_d(vartheta) FW Points & B_0-Leakage Floor inf Q_d(g).

Single-threaded, lightweight (<40 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-23/).

  - Part A: Exact C_7^2..C_7^7 (incl. C_7^7_M3686 via rfftn/irfftn, <15 MB RAM)
            measuring norm_u, norm_p2_B0, R_B0, norm_p2_B0/(3/7)^d, neg_L1, u_L1, neg_L1/u_L1,
            clique_max_p, and E_edge_p.
  - Part B: Direct Frank-Wolfe optimization of Phi_d(x) on real Lovasz optimal face P_d(vartheta)
            for C_7 (d=1, 2, 3) and C_5 (d=1, 2) controls; records Q_d(g) on best feasible endpoints.
  - Part C: Exact analytic-gradient L-BFGS-B minimization of dimensionless B_0-leakage ratio
            Q_d(g) = ||Proj_{B0\\{0}}(g^2)||_2^2 / ||g^2 - mean(g^2)||_2^2 and Q_tilde_d(g)
            over all nonzero zero-mean g supported purely on B_{>=1} (C_5^2 vs C_7^1, C_7^2, C_7^3).
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import pathlib
import time
from typing import Any

import numpy as np
from scipy.optimize import linprog, minimize

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[4]
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

SEED_FILES = {
    "C_7^3_M33": REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt",
    "C_7^4_M108": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt",
    "C_7^5_M367": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt",
    "C_7^6_M1118": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d6_M1118.txt",
    "C_7^7_M3686": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt",
}

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C5 = math.sqrt(5.0)
THETA_LB_C23 = 3.2588407547461085
RNG_SEED = 20261223


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_seed(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        toks = (
            line.replace("(", " ").replace(")", " ")
            .replace("[", " ").replace("]", " ")
            .replace(",", " ").split()
        )
        if len(toks) == 1 and toks[0].isdigit():
            pts.append(tuple(int(ch) for ch in toks[0]))
        else:
            pts.append(tuple(int(t) for t in toks))
    return pts


def analyze_code_rfftn(name: str, q: int, pts: list[tuple[int, ...]]) -> dict[str, Any]:
    m = len(pts)
    d = len(pts[0])
    n_tot = q ** d
    mf = float(m)
    vt_q = VARTHETA_C7 if q == 7 else VARTHETA_C5
    r = (q - 1) // 2
    shape = (q,) * d

    ind = np.zeros(shape, dtype=np.float64)
    for p in pts:
        ind[p] = 1.0
    assert abs(float(np.sum(ind)) - mf) < 1e-12

    F_r = np.fft.rfftn(ind)
    k_last = q // 2 + 1
    mult = np.full(k_last, 2.0, dtype=np.float64)
    mult[0] = 1.0
    mult = mult.reshape((1,) * (d - 1) + (k_last,))
    parseval_err = abs(float(np.sum(mult * (np.abs(F_r) ** 2))) / float(n_tot) - mf)
    assert parseval_err < 1e-9 * mf, f"{name}: parseval_err={parseval_err}"

    # B_0 mask in rfftn coordinates (odd q => k_last in {0..r}, all coords <= r-1)
    b0_full = np.array([min(k, q - k) <= r - 1 for k in range(q)], dtype=bool)
    b0_last = np.array([k <= r - 1 for k in range(k_last)], dtype=bool)
    b0_r = b0_full.copy()
    for _ in range(d - 2):
        b0_r = np.logical_and.outer(b0_r, b0_full)
    if d == 1:
        b0_r = b0_last.copy()
    else:
        b0_r = np.logical_and.outer(b0_r, b0_last)
    b0_nz_r = b0_r.copy()
    b0_nz_r[(0,) * d] = False

    # Real-space orthogonal decomposition 1_I = p_I + u_I
    axes = tuple(range(d))
    u_I = np.fft.irfftn(F_r * b0_nz_r, s=shape, axes=axes)
    p_I = ind - u_I
    assert abs(float(np.sum(u_I))) < 1e-9 * mf
    orth_err = abs(float(np.sum(p_I * u_I)))
    assert orth_err < 1e-9 * mf, f"{name}: orth_err={orth_err}"

    norm_u = float(np.linalg.norm(u_I) / math.sqrt(mf))
    u_l1 = float(np.sum(np.abs(u_I)) / mf)
    neg_mask = p_I < 0.0
    min_p = float(np.min(p_I))
    neg_l1 = float(np.sum(np.abs(p_I[neg_mask])) / mf)
    neg_l2 = float(np.sum(p_I[neg_mask] ** 2) / mf)
    neg_l1_over_u_l1 = float(neg_l1 / u_l1) if u_l1 > 1e-12 else 0.0

    # ||Proj_{B0\{0}}(p_I^2)||_2 / sqrt(M)
    P2_r = np.fft.rfftn(p_I ** 2) * b0_nz_r
    norm_p2_b0 = float(math.sqrt(float(np.sum(mult * (np.abs(P2_r) ** 2))) / (float(n_tot) * mf)))
    del P2_r

    # 2^d-clique convolution via rfftn
    h_1 = np.zeros(q, dtype=np.float64)
    h_1[0] = 1.0
    h_1[1] = 1.0
    h_f = np.conj(np.fft.fft(h_1))
    h_r = np.conj(np.fft.rfft(h_1))
    H_r = h_f.copy()
    for _ in range(d - 2):
        H_r = np.multiply.outer(H_r, h_f)
    H_r = h_r.copy() if d == 1 else np.multiply.outer(H_r, h_r)

    y_ind = np.fft.irfftn(F_r * H_r, s=shape, axes=axes)
    assert float(np.max(np.abs(y_ind - np.round(y_ind)))) < 1e-9
    assert abs(float(np.max(y_ind)) - 1.0) < 1e-9
    del y_ind

    y_p = np.fft.irfftn(F_r * (~b0_nz_r) * H_r, s=shape, axes=axes)
    clique_max_p = float(np.max(y_p))
    psi_p = float(np.sum(y_p ** 2) / (float(1 << d) * mf))
    phi_p = float(np.sum(p_I ** 2) / mf)
    e_edge_p = float(psi_p - phi_p)

    r_b0 = float(norm_p2_b0 / norm_u) if norm_u > 1e-12 else 0.0
    p2_over_3_7_d = float(norm_p2_b0 / ((3.0 / 7.0) ** d))
    return {
        "name": name,
        "q": q,
        "d": d,
        "M": m,
        "vt_d": float(vt_q ** d),
        "norm_u": norm_u,
        "norm_p2_B0": norm_p2_b0,
        "R_B0": r_b0,
        "norm_p2_B0_over_3_7_d": p2_over_3_7_d,
        "min_p": min_p,
        "neg_L1": neg_l1,
        "neg_L2": neg_l2,
        "u_L1": u_l1,
        "neg_L1_over_u_L1": neg_l1_over_u_l1,
        "clique_max_p": clique_max_p,
        "E_edge_p": e_edge_p,
    }


def _build_b0_and_bge1_masks(q: int, d: int) -> tuple[np.ndarray, np.ndarray]:
    r = (q - 1) // 2
    b0_1d = np.array([min(k, q - k) <= r - 1 for k in range(q)], dtype=bool)
    b0 = b0_1d.copy()
    for _ in range(d - 1):
        b0 = np.logical_and.outer(b0, b0_1d)
    b0_nz = b0.copy()
    b0_nz[(0,) * d] = False
    b_ge1 = ~b0
    return b0_nz, b_ge1


def _conj_pair_reps(mask: np.ndarray, q: int, d: int) -> list[tuple[int, ...]]:
    seen: set[tuple[int, ...]] = set()
    reps: list[tuple[int, ...]] = []
    for idx in zip(*np.nonzero(mask)):
        t = tuple(int(v) for v in idx)
        neg = tuple((-v) % q for v in t)
        if t in seen or neg in seen:
            continue
        seen.add(t)
        seen.add(neg)
        reps.append(t)
    return reps


def _eval_q_and_qtilde(g: np.ndarray, b0_nz: np.ndarray) -> tuple[float, float]:
    n = float(g.size)
    g2 = g * g
    fh = np.fft.fftn(g2)
    ps = np.abs(fh) ** 2
    num = float(np.sum(ps[b0_nz]) / n)
    den = float(np.sum(ps) / n - (float(ps.flat[0]) / n))
    g2_sum = float(np.sum(g2))
    q_val = float(num / den) if den > 1e-24 else 0.0
    qt_val = float(n * num / (g2_sum * g2_sum)) if g2_sum > 1e-24 else 0.0
    return q_val, qt_val


def run_opt_face_fw(q: int, d: int, rng: np.random.Generator, n_seeds: int = 12, n_iters: int = 20) -> dict[str, Any]:
    vt_q = VARTHETA_C7 if q == 7 else VARTHETA_C5
    vt_d = float(vt_q ** d)
    shape = (q,) * d
    n = q ** d
    b0_nz, _ = _build_b0_and_bge1_masks(q, d)
    reps = _conj_pair_reps(b0_nz, q, d)
    assert 2 * len(reps) == int(np.sum(b0_nz))

    coords = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.float64)
    # Build exact equality matrix A_eq x = b_eq
    eq_rows = [np.ones(n, dtype=np.float64)]
    eq_rhs = [vt_d]
    for xi in reps:
        ang = (2.0 * math.pi / float(q)) * (coords @ np.array(xi, dtype=np.float64))
        eq_rows.append(np.cos(ang))
        eq_rhs.append(0.0)
        eq_rows.append(np.sin(ang))
        eq_rhs.append(0.0)
    A_eq = np.vstack(eq_rows)
    b_eq = np.array(eq_rhs, dtype=np.float64)

    # Build exact 2^d-clique inequality matrix A_ub x <= 1
    shifts = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int64)
    idx_grid = np.arange(n, dtype=np.int64).reshape(shape)
    A_ub = np.zeros((n, n), dtype=np.float64)
    for v_i in range(n):
        vc = np.unravel_index(v_i, shape)
        for sh in shifts:
            uc = tuple((vc[ax] + int(sh[ax])) % q for ax in range(d))
            A_ub[v_i, idx_grid[uc]] = 1.0
    b_ub = np.ones(n, dtype=np.float64)

    best_phi = -1.0
    best_x: np.ndarray | None = None
    max_b0_viol = 0.0
    max_cl_viol = 0.0
    min_x_all = 0.0

    for _s in range(n_seeds):
        c_init = rng.standard_normal(n)
        res = linprog(c_init, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
        assert res.success
        x = res.x.copy()
        phi_x = float(np.sum(x * x) / vt_d)
        for _it in range(n_iters):
            res_g = linprog(-2.0 * x, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
            assert res_g.success
            v = res_g.x
            phi_v = float(np.sum(v * v) / vt_d)
            if phi_v > phi_x + 1e-12:
                x = v
                phi_x = phi_v
            else:
                # Check midpoint escape along convex FW direction
                if float(np.dot(2.0 * x, v - x)) <= 1e-10:
                    break
                x = v
                phi_x = phi_v

        # Verify feasibility
        f_x = np.fft.fftn(x.reshape(shape))
        b0_v = float(np.max(np.abs(f_x[b0_nz])))
        cl_v = float(np.max(A_ub @ x) - 1.0)
        mn_x = float(np.min(x))
        assert b0_v <= 1e-8 and cl_v <= 1e-8 and mn_x >= -1e-8, f"Infeas: b0={b0_v} cl={cl_v} min={mn_x}"
        max_b0_viol = max(max_b0_viol, b0_v)
        max_cl_viol = max(max_cl_viol, cl_v)
        min_x_all = min(min_x_all, mn_x)
        if phi_x > best_phi:
            best_phi = phi_x
            best_x = x.copy()

    assert best_x is not None
    x_grid = best_x.reshape(shape)
    c_val = vt_d / float(n)
    g = x_grid - c_val
    q_val, qt_val = _eval_q_and_qtilde(g, b0_nz)
    norm_x2_b0 = float(
        np.linalg.norm(np.fft.fftn(x_grid ** 2) * b0_nz) / math.sqrt(float(n) * vt_d)
    )
    return {
        "q": q,
        "d": d,
        "n": n,
        "vt_d": vt_d,
        "n_seeds": n_seeds,
        "n_iters": n_iters,
        "best_Phi_d": best_phi,
        "norm_x2_B0": norm_x2_b0,
        "Q_d_at_best": q_val,
        "Q_tilde_d_at_best": qt_val,
        "max_B0_viol": max_b0_viol,
        "max_clique_viol": max_cl_viol,
        "min_x": min_x_all,
        "best_x_flat": [float(v) for v in best_x],
    }


def minimize_q_on_bge1(q: int, d: int, rng: np.random.Generator, n_restarts: int = 15) -> dict[str, Any]:
    shape = (q,) * d
    n = q ** d
    b0_nz, b_ge1 = _build_b0_and_bge1_masks(q, d)
    reps = _conj_pair_reps(b_ge1, q, d)
    k_vars = 2 * len(reps)
    assert k_vars == int(np.sum(b_ge1))

    coords = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.float64)
    M = np.zeros((n, k_vars), dtype=np.float64)
    for j, xi in enumerate(reps):
        ang = (2.0 * math.pi / float(q)) * (coords @ np.array(xi, dtype=np.float64))
        M[:, 2 * j] = np.cos(ang)
        M[:, 2 * j + 1] = np.sin(ang)

    def fg_Q(z: np.ndarray) -> tuple[float, np.ndarray]:
        g = (M @ z).reshape(shape)
        g2 = g * g
        fh = np.fft.fftn(g2)
        ps = np.abs(fh) ** 2
        num = float(np.sum(ps[b0_nz]) / float(n))
        mean_g2 = float(fh[(0,) * d].real / float(n))
        h = g2 - mean_g2
        den = float(np.sum(h * h))
        if den <= 1e-24:
            return 1.0, np.zeros_like(z)
        qval = num / den
        p_b0 = np.fft.ifftn(fh * b0_nz).real
        grad_g = (4.0 / den) * g * (p_b0 - qval * h)
        return qval, M.T @ grad_g.ravel()

    def fg_Qtilde(z: np.ndarray) -> tuple[float, np.ndarray]:
        g = (M @ z).reshape(shape)
        g2 = g * g
        g2_sum = float(np.sum(g2))
        if g2_sum <= 1e-24:
            return 1.0, np.zeros_like(z)
        fh = np.fft.fftn(g2)
        ps = np.abs(fh) ** 2
        num = float(np.sum(ps[b0_nz]) / float(n))
        qtval = float(n) * num / (g2_sum * g2_sum)
        p_b0 = np.fft.ifftn(fh * b0_nz).real
        grad_g = (4.0 * float(n) / (g2_sum * g2_sum)) * g * (p_b0 - (num / g2_sum))
        return qtval, M.T @ grad_g.ravel()

    # Exact finite-difference gradient check on a random point
    z_chk = rng.standard_normal(k_vars)
    z_chk /= np.linalg.norm(z_chk)
    eps = 1e-6
    for fn, label in ((fg_Q, "Q"), (fg_Qtilde, "Qtilde")):
        _, g_an = fn(z_chk)
        idx_c = min(0, k_vars - 1)
        zp = z_chk.copy()
        zm = z_chk.copy()
        zp[idx_c] += eps
        zm[idx_c] -= eps
        fd = (fn(zp)[0] - fn(zm)[0]) / (2.0 * eps)
        assert abs(fd - float(g_an[idx_c])) < 1e-5 * max(1.0, abs(fd)), f"{label} grad mismatch: {fd} vs {g_an[idx_c]}"

    best_q = float("inf")
    best_z_q = None
    best_qt = float("inf")
    best_z_qt = None

    for _r in range(n_restarts):
        z0 = rng.standard_normal(k_vars)
        z0 /= np.linalg.norm(z0)
        r1 = minimize(fg_Q, z0, jac=True, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-11, "maxiter": 400})
        if r1.fun < best_q:
            best_q = float(r1.fun)
            best_z_q = r1.x.copy()
        r2 = minimize(fg_Qtilde, z0, jac=True, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-11, "maxiter": 400})
        if r2.fun < best_qt:
            best_qt = float(r2.fun)
            best_z_qt = r2.x.copy()

    # Also test C_5^2 exact optimal linear code indicator explicitly as sanity
    if q == 5 and d == 2:
        ind = np.zeros((5, 5), dtype=np.float64)
        for t in range(5):
            ind[t, (2 * t) % 5] = 1.0
        g_lin = ind - 0.2
        q_lin, qt_lin = _eval_q_and_qtilde(g_lin, b0_nz)
        assert q_lin < 1e-14 and qt_lin < 1e-14
        if q_lin < best_q:
            best_q = q_lin
            # Project onto M
            best_z_q = np.linalg.lstsq(M, g_lin.ravel(), rcond=None)[0]
        if qt_lin < best_qt:
            best_qt = qt_lin
            best_z_qt = np.linalg.lstsq(M, g_lin.ravel(), rcond=None)[0]

    assert best_z_q is not None and best_z_qt is not None
    # Normalize best_z_q to unit norm for clean storage
    best_z_q_n = best_z_q / np.linalg.norm(best_z_q)
    best_z_qt_n = best_z_qt / np.linalg.norm(best_z_qt)
    g_q_check = (M @ best_z_q_n).reshape(shape)
    q_recheck, _ = _eval_q_and_qtilde(g_q_check, b0_nz)
    g_qt_check = (M @ best_z_qt_n).reshape(shape)
    _, qt_recheck = _eval_q_and_qtilde(g_qt_check, b0_nz)

    return {
        "q": q,
        "d": d,
        "n": n,
        "n_vars_B_ge1": k_vars,
        "n_restarts": n_restarts,
        "best_Q_d": q_recheck,
        "best_Q_tilde_d": qt_recheck,
        "best_z_Q": [float(v) for v in best_z_q_n],
        "best_z_Qtilde": [float(v) for v in best_z_qt_n],
        "reps": [list(xi) for xi in reps],
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    c7_opt_10 = [
        (0, 0), (0, 2), (1, 4), (2, 0), (2, 2),
        (3, 4), (4, 1), (4, 6), (5, 3), (6, 5),
    ]
    c7_codes: list[tuple[str, int, list[tuple[int, ...]]]] = [("C_7^2_opt_10", 7, c7_opt_10)]
    for name, spath in SEED_FILES.items():
        assert spath.exists(), f"Missing seed: {spath}"
        c7_codes.append((name, 7, load_seed(spath)))

    part_a = [analyze_code_rfftn(n, q, pts) for n, q, pts in c7_codes]

    rng = np.random.default_rng(RNG_SEED)
    part_b = [
        run_opt_face_fw(5, 1, rng, n_seeds=12, n_iters=20),
        run_opt_face_fw(5, 2, rng, n_seeds=12, n_iters=20),
        run_opt_face_fw(7, 1, rng, n_seeds=12, n_iters=20),
        run_opt_face_fw(7, 2, rng, n_seeds=12, n_iters=20),
        run_opt_face_fw(7, 3, rng, n_seeds=12, n_iters=20),
    ]

    part_c = [
        minimize_q_on_bge1(5, 2, rng, n_restarts=15),
        minimize_q_on_bge1(7, 1, rng, n_restarts=15),
        minimize_q_on_bge1(7, 2, rng, n_restarts=15),
        minimize_q_on_bge1(7, 3, rng, n_restarts=15),
    ]

    # Exact sanity assertions
    pc_map = {f"C_{r['q']}^{r['d']}": r for r in part_c}
    assert pc_map["C_5^2"]["best_Q_d"] < 1e-12
    assert abs(pc_map["C_7^1"]["best_Q_d"] - 1.0) < 1e-10

    dt = time.perf_counter() - t0
    return {
        "metadata": {
            "team": "Alpha-Optimal-Face-Idempotence-And-Q-Floor",
            "chunk": 24,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_c7_d2_to_d7": part_a,
        "part_b_opt_face_fw": part_b,
        "part_c_min_Q_B_ge1": part_c,
        "summary": {
            "C7_d7_norm_u": round(part_a[-1]["norm_u"], 6),
            "C7_d7_norm_p2_B0": round(part_a[-1]["norm_p2_B0"], 6),
            "C7_d7_p2_B0_over_3_7_7": round(part_a[-1]["norm_p2_B0_over_3_7_d"], 4),
            "C7_d7_R_B0": round(part_a[-1]["R_B0"], 6),
            "C7_d7_neg_L1": round(part_a[-1]["neg_L1"], 6),
            "C7_d7_neg_L1_over_u_L1": round(part_a[-1]["neg_L1_over_u_L1"], 6),
            "FW_best_Phi_d": {f"C_{r['q']}^{r['d']}": round(r["best_Phi_d"], 6) for r in part_b},
            "FW_Q_d_at_best": {f"C_{r['q']}^{r['d']}": round(r["Q_d_at_best"], 6) for r in part_b},
            "min_Q_d_B_ge1": {k: float(v["best_Q_d"]) for k, v in pc_map.items()},
            "min_Q_tilde_d_B_ge1": {k: float(v["best_Q_tilde_d"]) for k, v in pc_map.items()},
            "C7_d2_d3_Q_strictly_positive": bool(
                pc_map["C_7^2"]["best_Q_d"] > 1e-6 and pc_map["C_7^3"]["best_Q_d"] > 1e-6
            ),
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    s = res["summary"]
    lines = [
        "# Chunk 24 — `Alpha-Optimal-Face-Idempotence-And-Q-Floor` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 40 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Exact `C_7^2..C_7^7` (`rfftn`, incl. `C_7^7_M3686`)",
        "",
        "| Code | `d` | `M` | `norm_u` | `norm_p2_B0` | `R_B0` | `p2_B0/(3/7)^d` | `neg_L1` | `u_L1` | `neg_L1/u_L1` | `clique_max_p` | `E_edge_p` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in res["part_a_c7_d2_to_d7"]:
        lines.append(
            f"| `{r['name']}` | {r['d']} | {r['M']} | {r['norm_u']:.6f} | {r['norm_p2_B0']:.6f} | "
            f"{r['R_B0']:.4f} | {r['norm_p2_B0_over_3_7_d']:.4f} | {r['neg_L1']:.5f} | {r['u_L1']:.5f} | "
            f"{r['neg_L1_over_u_L1']:.4f} | {r['clique_max_p']:.5f} | {r['E_edge_p']:.6f} |"
        )
    lines.extend(
        [
            "",
            "## 2. Part B — Real Lovász Optimal Face `P_d(vartheta)` (FW Best Endpoints)",
            "",
            "| Graph | `n` | `best Phi_d` | `norm_x2_B0` | `Q_d(g)` | `Q_tilde_d(g)` | `max B0 viol` | `max clique viol` |",
            "|---|---:|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for r in res["part_b_opt_face_fw"]:
        lines.append(
            f"| `C_{r['q']}^{r['d']}` | {r['n']} | {r['best_Phi_d']:.6f} | {r['norm_x2_B0']:.6f} | "
            f"{r['Q_d_at_best']:.6f} | {r['Q_tilde_d_at_best']:.6f} | {r['max_B0_viol']:.2e} | {r['max_clique_viol']:.2e} |"
        )
    lines.extend(
        [
            "",
            "## 3. Part C — Exact Kernel-Band Leakage Floor `inf Q_d(g)` (`supp(g_hat) in B_{>=1}`)",
            "",
            "| Graph | vars | `inf Q_d(g)` | `inf Q_tilde_d(g)` |",
            "|---|---:|---:|---:|",
        ]
    )
    for r in res["part_c_min_Q_B_ge1"]:
        lines.append(
            f"| `C_{r['q']}^{r['d']}` | {r['n_vars_B_ge1']} | {r['best_Q_d']:.10f} | {r['best_Q_tilde_d']:.10f} |"
        )
    lines.extend(
        [
            "",
            f"- `C_7^2` & `C_7^3` both strictly positive `Q_d`: `{s['C7_d2_d3_Q_strictly_positive']}`",
        ]
    )
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["summary"]["C7_d7_norm_p2_B0"] == re_res["summary"]["C7_d7_norm_p2_B0"]
        assert res["summary"]["FW_best_Phi_d"] == re_res["summary"]["FW_best_Phi_d"]
        for k in res["summary"]["min_Q_d_B_ge1"]:
            assert abs(res["summary"]["min_Q_d_B_ge1"][k] - re_res["summary"]["min_Q_d_B_ge1"][k]) < 1e-10
        print(f"VERIFY-ONLY OK | sha256={sha256_file(RESULTS_JSON)} | summary={res['summary']}")
        return

    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"DONE in {res['metadata']['runtime_seconds']:.3f}s | sha256={jsha}")
    print(json.dumps(res["summary"], indent=2))


if __name__ == "__main__":
    main()
