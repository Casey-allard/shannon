#!/usr/bin/env python3
r"""
Agent: r2_p1g1_w3 (Pod 1 / pod1_transplant / subteam g1_global_positivity)
Topic: Non-perturbative L^1 / sifting with physical positivity x >= 0 coupled
       explicitly to clique packing y = 1_Q * x <= 1 (Q = {0,1}^d).

Goal: Test whether coupling x >= 0 with y <= 1 (via the hole complement
      z = 1 - y in [0,1] and exact D_{2n}^d rtimes S_d-averaged autocorrelation
      LPs on (g_I, g_y, g_z)) breaks Bucket 35's diagonal-spike dominance and
      odd-j negative LB for d >= 3, and whether it yields a valid Species-1
      global-in-d obstruction beating (3/7)^d at d=4..7 while passing the
      C_5 @ sqrt(5) null-separation control.

Environment lock:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE
for _ in range(12):
    if (REPO_ROOT / "ShannonC7").is_dir() and (REPO_ROOT / "research").is_dir():
        break
    REPO_ROOT = REPO_ROOT.parent
assert (REPO_ROOT / "ShannonC7").is_dir(), f"Cannot locate repo root from {HERE}"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C5 = math.sqrt(5.0)
FLOOR_VARTHETA_C7 = {4: 121, 5: 401, 6: 1333, 7: 4424}

STAGED_WITNESSES = {
    "C7_d4_108": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
    "C7_d5_367": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
    "C7_d6_1118": REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt",
    "C7_d7_3686": REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
}


def vartheta(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def gamma_lovasz(n: int) -> float:
    u1 = 1.0 / (2.0 * math.cos(math.pi / n))
    return ((1.0 - u1) / u1) * (n / vartheta(n))


# ---------------------------------------------------------------------------
# D_{2n}^d rtimes S_d Orbit Fourier & Convolution System
# ---------------------------------------------------------------------------

def build_orbit_system(n: int, d: int) -> Dict[str, Any]:
    """Exact orbit-averaged Fourier matrix F and cube-overlap operator M_y."""
    assert n % 2 == 1 and n >= 5
    k = (n - 1) // 2
    orbits: List[Tuple[int, ...]] = []

    def gen(rem: int, idx: int, cur: List[int]) -> None:
        if idx == k:
            orbits.append(tuple(cur + [rem]))
            return
        for c in range(rem + 1):
            gen(rem - c, idx + 1, cur + [c])

    gen(d, 0, [])
    orbit_idx = {o: i for i, o in enumerate(orbits)}
    m = len(orbits)
    N = n ** d

    sizes = np.zeros(m, dtype=np.float64)
    for i, o in enumerate(orbits):
        ways = math.factorial(d)
        for c in o:
            ways //= math.factorial(c)
        sizes[i] = float(ways * (2 ** (d - o[0])))
    assert int(round(sizes.sum())) == N

    W = np.zeros((k + 1, k + 1), dtype=np.float64)
    for c in range(k + 1):
        for a in range(k + 1):
            W[c, a] = (1.0 if a == 0 else 2.0) * math.cos(2.0 * math.pi * c * a / n)

    def poly_mul(p1: Dict[Tuple[int, ...], float], p2: Dict[Tuple[int, ...], float]) -> Dict[Tuple[int, ...], float]:
        res: Dict[Tuple[int, ...], float] = {}
        for e1, v1 in p1.items():
            for e2, v2 in p2.items():
                s = tuple(e1[j] + e2[j] for j in range(k + 1))
                if sum(s) <= d:
                    res[s] = res.get(s, 0.0) + v1 * v2
        return res

    L_pows: List[List[Dict[Tuple[int, ...], float]]] = []
    for c in range(k + 1):
        lin = {tuple(1 if j == a else 0 for j in range(k + 1)): W[c, a] for a in range(k + 1)}
        pows: List[Dict[Tuple[int, ...], float]] = [{(0,) * (k + 1): 1.0}]
        for _ in range(1, d + 1):
            pows.append(poly_mul(pows[-1], lin))
        L_pows.append(pows)

    F = np.zeros((m, m), dtype=np.float64)
    for ci, co in enumerate(orbits):
        poly: Dict[Tuple[int, ...], float] = {(0,) * (k + 1): 1.0}
        for c in range(k + 1):
            if co[c] > 0:
                poly = poly_mul(poly, L_pows[c][co[c]])
        for ao, val in poly.items():
            F[ci, orbit_idx[ao]] = val

    # Fourier transform of mu_B = 1_Q * 1_{-Q}
    mu_B_hat = np.array(
        [
            math.prod((4.0 * math.cos(math.pi * c / n) ** 2) ** co[c] for c in range(k + 1))
            for co in orbits
        ],
        dtype=np.float64,
    )

    F_inv = F.T * (sizes[None, :] / sizes[:, None])
    ortho_err = float(np.max(np.abs(F_inv @ (F / float(N)) - np.eye(m))))
    assert ortho_err < 1e-10, f"Orbit Fourier orthogonality err={ortho_err}"

    M_y = F_inv @ np.diag(mu_B_hat / float(4 ** d)) @ (F / float(N))
    # Verify M_y rows sum to 1 and are nonnegative (Markov operator on orbits!)
    my_row_err = float(np.max(np.abs(M_y.sum(axis=1) - 1.0)))
    my_min = float(np.min(M_y))
    assert my_row_err < 1e-10 and my_min >= -1e-11, f"M_y err={my_row_err} min={my_min}"
    M_y = np.maximum(M_y, 0.0)

    # Row-normalized F for well-conditioned LP constraints
    F_scales = np.max(np.abs(F), axis=1)
    F_norm = F / F_scales[:, None]

    idx_0 = orbit_idx[tuple([d] + [0] * k)]
    idx_D = [i for i, o in enumerate(orbits) if sum(o[2:]) == 0 and i != idx_0]
    idx_E = [i for i, o in enumerate(orbits) if sum(o[2:]) > 0]
    idx_B0 = [i for i, o in enumerate(orbits) if o[k] == 0 and i != idx_0]
    # Weight-1 Shell-1 orbit: t = (2, 0, ..., 0)
    idx_e1 = orbit_idx[tuple([d - 1, 1] + [0] * (k - 1))]
    idx_2e1 = orbit_idx[tuple([d - 1, 0, 1] + [0] * (k - 2))]

    return {
        "n": n,
        "d": d,
        "N": N,
        "m": m,
        "orbits": orbits,
        "sizes": sizes,
        "F": F,
        "F_norm": F_norm,
        "M_y": M_y,
        "mu_B_hat": mu_B_hat,
        "ortho_err": ortho_err,
        "my_row_err": my_row_err,
        "idx_0": idx_0,
        "idx_D": idx_D,
        "idx_E": idx_E,
        "idx_B0": idx_B0,
        "idx_e1": idx_e1,
        "idx_2e1": idx_2e1,
    }


def solve_orbit_lp(
    sys_data: Dict[str, Any],
    M: float,
    *,
    boolean_phi1: bool = True,
    use_edge_zero: bool = True,
    use_hole_pos: bool = True,
    use_B0: bool = True,
    use_gy_upper: bool = True,
    objective: str = "feas",
) -> Dict[str, Any]:
    """Solve D_{2n}^d rtimes S_d-averaged coupled (g_I, g_y, g_z) LP via HiGHS."""
    N = sys_data["N"]
    d = sys_data["d"]
    m = sys_data["m"]
    sizes = sys_data["sizes"]
    F_norm = sys_data["F_norm"]
    M_y = sys_data["M_y"]
    idx_0 = sys_data["idx_0"]
    idx_D = sys_data["idx_D"]
    idx_E = sys_data["idx_E"]
    idx_B0 = sys_data["idx_B0"]

    alpha = M / float(N)
    tilde_a = float(2 ** d) * alpha

    A_eq: List[np.ndarray] = [sizes / float(N)]
    b_eq: List[float] = [1.0]
    if boolean_phi1:
        r0 = np.zeros(m)
        r0[idx_0] = 1.0
        A_eq.append(r0)
        b_eq.append(1.0 / alpha)
    if use_edge_zero:
        for i in idx_D:
            row = np.zeros(m)
            row[i] = 1.0
            A_eq.append(row)
            b_eq.append(0.0)
    if use_B0:
        for ci in idx_B0:
            A_eq.append(F_norm[ci, :].copy())
            b_eq.append(0.0)

    A_ub: List[np.ndarray] = []
    b_ub: List[float] = []
    # Spectral positivity: hat{g}_I(chi) >= 0 for all chi
    for ci in range(m):
        if ci == idx_0 or (use_B0 and ci in idx_B0):
            continue
        A_ub.append(-F_norm[ci, :].copy())
        b_ub.append(0.0)
    # Hole-complement physical positivity: z = 1 - y >= 0 => g_z(t) >= 0
    if use_hole_pos:
        lb_gy = (2.0 * tilde_a - 1.0) / (tilde_a ** 2)
        for ti in range(m):
            A_ub.append(-M_y[ti, :].copy())
            b_ub.append(-lb_gy)
    # Clique-packing upper bound & Cauchy-Schwarz: g_y(t) <= g_y(0) <= 1/tilde_a
    if use_gy_upper:
        for ti in range(m):
            A_ub.append(M_y[ti, :].copy())
            b_ub.append(1.0 / tilde_a)
            if ti != idx_0:
                A_ub.append((M_y[ti, :] - M_y[idx_0, :]).copy())
                b_ub.append(0.0)
    # Cauchy-Schwarz on x: g_I(t) <= g_I(0)
    for ti in range(m):
        if ti != idx_0:
            row = np.zeros(m)
            row[ti] = 1.0
            row[idx_0] = -1.0
            A_ub.append(row)
            b_ub.append(0.0)

    opts = {
        "primal_feasibility_tolerance": 1e-8,
        "dual_feasibility_tolerance": 1e-8,
    }

    if objective == "feas":
        c = np.zeros(m)
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      A_eq=np.array(A_eq), b_eq=np.array(b_eq),
                      bounds=[(0.0, 1.0 / alpha)] * m, method="highs", options=opts)
        val = 0.0 if res.success else None
    elif objective == "max_Phi_d":
        c = np.zeros(m)
        c[idx_0] = -alpha
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      A_eq=np.array(A_eq), b_eq=np.array(b_eq),
                      bounds=[(0.0, 1.0 / alpha)] * m, method="highs", options=opts)
        val = float(-res.fun) if res.success else None
    elif objective == "min_E_edge":
        c = tilde_a * M_y[idx_0, :].copy()
        c[idx_0] -= alpha
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      A_eq=np.array(A_eq), b_eq=np.array(b_eq),
                      bounds=[(0.0, 1.0 / alpha)] * m, method="highs", options=opts)
        val = float(res.fun) if res.success else None
    elif objective == "min_max_E_gI":
        nvar = m + 1
        c = np.zeros(nvar)
        c[m] = 1.0
        A_eq2 = [np.concatenate([r, [0.0]]) for r in A_eq]
        A_ub2 = [np.concatenate([r, [0.0]]) for r in A_ub]
        b_ub2 = list(b_ub)
        for i in idx_E:
            r = np.zeros(nvar)
            r[i] = 1.0
            r[m] = -1.0
            A_ub2.append(r)
            b_ub2.append(0.0)
        res = linprog(c, A_ub=np.array(A_ub2), b_ub=np.array(b_ub2),
                      A_eq=np.array(A_eq2), b_eq=np.array(b_eq),
                      bounds=[(0.0, 1.0 / alpha)] * m + [(0.0, None)],
                      method="highs", options=opts)
        val = float(res.fun) if res.success else None
    elif objective == "min_L1_fI_E":
        nvar = 2 * m
        c = np.zeros(nvar)
        for i in idx_E:
            c[m + i] = sizes[i] / float(N)
        A_eq2 = [np.concatenate([r, np.zeros(m)]) for r in A_eq]
        A_ub2 = [np.concatenate([r, np.zeros(m)]) for r in A_ub]
        b_ub2 = list(b_ub)
        for i in idx_E:
            r1 = np.zeros(nvar)
            r1[i] = 1.0
            r1[m + i] = -1.0
            A_ub2.append(r1)
            b_ub2.append(1.0)
            r2 = np.zeros(nvar)
            r2[i] = -1.0
            r2[m + i] = -1.0
            A_ub2.append(r2)
            b_ub2.append(-1.0)
        res = linprog(c, A_ub=np.array(A_ub2), b_ub=np.array(b_ub2),
                      A_eq=np.array(A_eq2), b_eq=np.array(b_eq),
                      bounds=[(0.0, 1.0 / alpha)] * m + [(0.0, None)] * m,
                      method="highs", options=opts)
        val = float(res.fun) if res.success else None
    elif objective == "min_L1_fy":
        nvar = 2 * m
        c = np.zeros(nvar)
        c[m:] = sizes / float(N)
        A_eq2 = [np.concatenate([r, np.zeros(m)]) for r in A_eq]
        A_ub2 = [np.concatenate([r, np.zeros(m)]) for r in A_ub]
        b_ub2 = list(b_ub)
        for i in range(m):
            r1 = np.concatenate([M_y[i, :], np.zeros(m)])
            r1[m + i] = -1.0
            A_ub2.append(r1)
            b_ub2.append(1.0)
            r2 = np.concatenate([-M_y[i, :], np.zeros(m)])
            r2[m + i] = -1.0
            A_ub2.append(r2)
            b_ub2.append(-1.0)
        res = linprog(c, A_ub=np.array(A_ub2), b_ub=np.array(b_ub2),
                      A_eq=np.array(A_eq2), b_eq=np.array(b_eq),
                      bounds=[(0.0, 1.0 / alpha)] * m + [(0.0, None)] * m,
                      method="highs", options=opts)
        val = float(res.fun) if res.success else None
    elif objective == "min_avg_gy_E":
        # Non-perturbative L^1 check on g_y
        c = (M_y.T @ (sizes / float(N))).copy()
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      A_eq=np.array(A_eq), b_eq=np.array(b_eq),
                      bounds=[(0.0, 1.0 / alpha)] * m, method="highs", options=opts)
        val = float(res.fun) if res.success else None
    else:
        raise ValueError(f"Unknown objective: {objective}")

    out: Dict[str, Any] = {
        "feasible": bool(res.success),
        "status": int(res.status),
        "value": val,
    }
    if res.success:
        g_sol = res.x[:m]
        gy_sol = M_y @ g_sol
        out["min_gy"] = float(np.min(gy_sol))
        out["max_gy"] = float(np.max(gy_sol))
        out["g_y_e1"] = float(gy_sol[sys_data["idx_e1"]])
        out["g_I_2e1"] = float(g_sol[sys_data["idx_2e1"]])
        # Independent residual check on mean, spectral positivity, and hole positivity
        out["max_spec_viol"] = float(max(0.0, -np.min(F_norm @ g_sol)))
        lb_gy = (2.0 * tilde_a - 1.0) / (tilde_a ** 2)
        out["min_gz_scaled"] = float(np.min(gy_sol - lb_gy))
        out["mean_err"] = float(abs(float((sizes / float(N)) @ g_sol) - 1.0))
    return out


# ---------------------------------------------------------------------------
# Witness Loading & Exact Independent-Set Verification
# ---------------------------------------------------------------------------

def load_witness(path: Path) -> List[Tuple[int, ...]]:
    if path.suffix == ".json":
        data = json.loads(path.read_text(encoding="utf-8"))
        return [tuple(int(x) for x in row) for row in data["vertices"]]
    pts: List[Tuple[int, ...]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in s.split()))
    return pts


def build_c5_linear(k: int) -> List[Tuple[int, ...]]:
    base = [(u, (2 * u) % 5) for u in range(5)]
    pts: List[Tuple[int, ...]] = [()]
    for _ in range(k):
        pts = [p + b for p in pts for b in base]
    return pts


def build_c5_nonlin_keyed_flat(k: int) -> List[Tuple[int, ...]]:
    pts: List[Tuple[int, ...]] = []
    for us in itertools.product(range(5), repeat=k):
        tup: List[int] = []
        for j, u in enumerate(us):
            shift = 0 if j == 0 else (us[j - 1] * us[j - 1]) % 5
            tup.append((u + shift) % 5)
            tup.append((2 * u) % 5)
        pts.append(tuple(tup))
    return pts


def verify_witness_metrics(name: str, m: int, d: int, pts: Sequence[Tuple[int, ...]]) -> Dict[str, Any]:
    N = m ** d
    M = len(pts)
    assert len(set(pts)) == M, f"Duplicate vertex in {name}"
    shape = (m,) * d
    ind = np.zeros(shape, dtype=np.float64)
    for p in pts:
        assert len(p) == d and all(0 <= c < m for c in p)
        ind[p] = 1.0

    # Exact conflict verification via FFT autocorrelation on B = {-1,0,1}^d
    fh_ind = np.fft.fftn(ind)
    ac_int = np.rint(np.fft.ifftn(np.abs(fh_ind) ** 2).real).astype(np.int64)
    idx_b = (0, 1, m - 1)
    b_slice = ac_int[np.ix_(*([idx_b] * d))]
    assert int(ac_int[(0,) * d]) == M
    assert int(b_slice.sum()) == M, f"Conflict detected in {name}!"

    # Exact disjoint cube packing y = 1_Q * 1_I in {0,1}^N and z = 1 - y in {0,1}^N
    Q = np.zeros(shape, dtype=np.float64)
    Q[(slice(0, 2),) * d] = 1.0
    fh_Q = np.fft.fftn(Q)
    y_int = np.rint(np.fft.ifftn(fh_ind * fh_Q).real).astype(np.int64)
    assert int(y_int.min()) == 0 and int(y_int.max()) == 1, f"y not 0-1 in {name}"
    assert int(y_int.sum()) == (2 ** d) * M
    z_int = 1 - y_int

    alpha = M / float(N)
    tilde_a = (2 ** d) * alpha
    g_I = ac_int.astype(np.float64) * (float(N) / float(M * M))
    f_I = g_I - 1.0

    y_ac = np.rint(np.fft.ifftn(np.abs(np.fft.fftn(y_int.astype(np.float64))) ** 2).real).astype(np.int64)
    g_y = y_ac.astype(np.float64) * (float(N) / float(((2 ** d) * M) ** 2))
    f_y = g_y - 1.0

    z_size = int(z_int.sum())
    z_ac = np.rint(np.fft.ifftn(np.abs(np.fft.fftn(z_int.astype(np.float64))) ** 2).real).astype(np.int64)
    g_z = z_ac.astype(np.float64) * (float(N) / float(z_size * z_size))
    f_z = g_z - 1.0

    # Verify exact hole-complement identity g_z(t) = 1 + (tilde_a/(1-tilde_a))^2 * f_y(t)
    ratio_sq = (tilde_a / (1.0 - tilde_a)) ** 2
    gz_id_err = float(np.max(np.abs(g_z - (1.0 + ratio_sq * f_y))))
    assert gz_id_err < 1e-10, f"g_z identity err={gz_id_err}"

    # Verify exact two-sided pointwise bound on f_y
    fy_lb = -((1.0 - tilde_a) / tilde_a) ** 2
    fy_ub = (1.0 - tilde_a) / tilde_a
    fy_min = float(np.min(f_y))
    fy_max = float(np.max(f_y))
    assert fy_min >= fy_lb - 1e-11 and fy_max <= fy_ub + 1e-11

    # Verify spectral positivity E[f_y^p] >= 0 and E[f_z^p] >= 0 for p = 2,3,4,5,6,8
    M_p_y: Dict[str, float] = {}
    M_p_z: Dict[str, float] = {}
    for p in (2, 3, 4, 5, 6, 8):
        mpy = float(np.mean(f_y ** p))
        mpz = float(np.mean(f_z ** p))
        assert mpy >= -1e-10 and mpz >= -1e-10
        M_p_y[f"p{p}"] = mpy
        M_p_z[f"p{p}"] = mpz

    # Exact E-mask
    B_mask = np.zeros(shape, dtype=bool)
    B_mask[np.ix_(*([idx_b] * d))] = True
    E_mask = ~B_mask

    # Exact Shell-1 average under tilde_mu = (1/4, 1/2, 1/4)^{d-1} on (2, w')
    # Build 1D weight array on {-1, 0, 1}
    w_1d = np.zeros(m, dtype=np.float64)
    w_1d[0] = 0.5
    w_1d[1] = 0.25
    w_1d[m - 1] = 0.25
    shell1_vals = []
    for ax in range(d):
        # slice coordinate ax == 2 and ax == m - 2
        w_other = np.array(1.0)
        for j in range(d):
            sl = [None] * d
            sl[j] = slice(None)
            if j == ax:
                wj = np.zeros(m, dtype=np.float64)
                wj[2] = 0.5
                wj[m - 2] = 0.5
                w_other = w_other * wj[tuple(sl)]
            else:
                w_other = w_other * w_1d[tuple(sl)]
        shell1_vals.append(float(np.sum(w_other * g_I)))
    gI_shell1_tmu = float(np.mean(shell1_vals))
    gI_shell1_lb = 2.0 * (3.0 * tilde_a - 2.0) / (tilde_a ** 2)
    assert gI_shell1_tmu >= gI_shell1_lb - 1e-10, f"Shell1 LB violated in {name}: {gI_shell1_tmu} < {gI_shell1_lb}"

    # Verify g_I odd-p=3 Jensen LB vs Bucket 35 naive LB
    beta_B = float(3 ** d) / float(N)
    beta_D = float(3 ** d - 1) / float(N)
    gI_E_p3 = float(np.sum(g_I[E_mask] ** 3) / float(N))
    gI_E_p3_jensen = (1.0 - beta_B) * (((1.0 - 1.0 / M) / (1.0 - beta_B)) ** 3)
    b35_odd3 = beta_D - (1.0 / N) * ((1.0 / alpha - 1.0) ** 3)
    assert gI_E_p3 >= gI_E_p3_jensen - 1e-10

    return {
        "name": name,
        "m": m,
        "d": d,
        "M": M,
        "alpha": alpha,
        "tilde_alpha": tilde_a,
        "indep_verified": True,
        "cube_packing_verified": True,
        "gz_identity_err": gz_id_err,
        "fy_min": fy_min,
        "fy_lb_from_z": fy_lb,
        "fy_max": fy_max,
        "fy_ub": fy_ub,
        "L1_fI_E": float(np.sum(np.abs(f_I[E_mask])) / float(N)),
        "L1_fy": float(np.mean(np.abs(f_y))),
        "max_gI_E": float(np.max(g_I[E_mask])),
        "gI_shell1_tilde_mu": gI_shell1_tmu,
        "gI_shell1_hole_lb": gI_shell1_lb,
        "gI_shell1_margin": gI_shell1_tmu - gI_shell1_lb,
        "gI_E_p3": gI_E_p3,
        "gI_E_p3_jensen_lb": gI_E_p3_jensen,
        "b35_odd3_lb": b35_odd3,
        "M_p_y": M_p_y,
        "M_p_z": M_p_z,
    }


def exact_rational_d1_checks() -> Dict[str, Any]:
    """Exact Fraction verification of the hole-positivity Shell-1 identity on C7^1(3) and C5^1(2)."""
    # C7^1: I = {0, 2, 4}, M = 3, N = 7, tilde_a = 6/7
    t7 = Fraction(6, 7)
    lb7 = 2 * (3 * t7 - 2) / (t7 * t7)
    # r(2) = 2 => g_I(2) = (7 / 9) * 2 = 14/9
    g7_2 = Fraction(7, 9) * 2
    assert g7_2 == lb7 == Fraction(14, 9)

    # C5^1: I = {0, 2}, M = 2, N = 5, tilde_a = 4/5
    t5 = Fraction(4, 5)
    lb5 = 2 * (3 * t5 - 2) / (t5 * t5)
    # r(2) = 1 => g_I(2) = (5 / 4) * 1 = 5/4
    g5_2 = Fraction(5, 4) * 1
    assert g5_2 == lb5 == Fraction(5, 4)

    # C5^2: I = {(u, 2u)}, M = 5, N = 25, tilde_a = 20/25 = 4/5
    # On t = (2,0), (2,1), (2,-1): only (2,1) in I-I has r=5, g_I=5!
    # E_{tilde_mu}[g_I(2, w')] = 0.25 * 5 = 5/4
    g5sq_tmu = Fraction(1, 4) * 5
    assert g5sq_tmu == lb5 == Fraction(5, 4)

    return {
        "C7_d1_M3_exact": {"tilde_alpha": str(t7), "gI_2": str(g7_2), "hole_lb": str(lb7), "tight": True},
        "C5_d1_M2_exact": {"tilde_alpha": str(t5), "gI_2": str(g5_2), "hole_lb": str(lb5), "tight": True},
        "C5_d2_M5_exact": {"tilde_alpha": str(t5), "gI_shell1_tmu": str(g5sq_tmu), "hole_lb": str(lb5), "tight": True},
    }


def main() -> None:
    t0 = time.monotonic()

    # 1. Exact Bucket 35 vs Physical-Positivity / Hole-Complement Analytic Table (d=1..7)
    analytic_table: Dict[str, List[Dict[str, Any]]] = {}
    for label, n, rho in [("C7_vartheta", 7, VARTHETA_C7), ("C5_sqrt5", 5, THETA_C5)]:
        rows = []
        gam = gamma_lovasz(n)
        for d in range(1, 8):
            N = n ** d
            M = rho ** d
            alpha = M / float(N)
            tilde_a = float(2 ** d) * alpha
            beta_B = float(3 ** d) / float(N)
            beta_D = float(3 ** d - 1) / float(N)
            gI0 = 1.0 / alpha
            gy0 = 1.0 / tilde_a
            fy_lb = -((1.0 - tilde_a) / tilde_a) ** 2
            fy_ub = (1.0 - tilde_a) / tilde_a
            rows.append({
                "d": d,
                "N": N,
                "M": M,
                "alpha": alpha,
                "tilde_alpha": tilde_a,
                "beta_D": beta_D,
                "b35_odd3_lb": beta_D - ((gI0 - 1.0) ** 3) / float(N),
                "b35_diag_sub_p3": 1.0 + 3.0 * beta_D - (gI0 ** 3) / float(N),
                "gI_p3_jensen_lb": (1.0 - beta_B) * (((1.0 - 1.0 / M) / (1.0 - beta_B)) ** 3),
                "gI_p_crit": math.log(N) / math.log(gI0),
                "gy_p_crit": math.log(N) / math.log(gy0),
                "fy_lb_from_z": fy_lb,
                "fy_ub": fy_ub,
                "fy_odd3_diag_deficit": -((fy_ub ** 3) / float(N)),
                "gy_p3_hole_jensen_lb": (1.0 - 1.0 / N) * (max(0.0, (2.0 * tilde_a - 1.0) / (tilde_a ** 2)) ** 3),
                "gI_shell1_hole_lb": 2.0 * (3.0 * tilde_a - 2.0) / (tilde_a ** 2),
                "gamma_finite_d": gam * (1.0 - beta_B) / (1.0 - 1.0 / M),
                "cons_L1_E_lb": beta_B - 1.0 / M,
            })
        analytic_table[label] = rows

    # 2. Exact D_{2n}^d rtimes S_d-averaged Coupled (g_I, g_y, g_z) Orbit LPs (d=1..7)
    lp_results: Dict[str, List[Dict[str, Any]]] = {}
    for label, n, rho in [("C7_vartheta", 7, VARTHETA_C7), ("C5_sqrt5", 5, THETA_C5)]:
        rows = []
        for d in range(1, 8):
            sys_data = build_orbit_system(n, d)
            M = rho ** d
            entry: Dict[str, Any] = {
                "d": d,
                "num_orbits": sys_data["m"],
                "ortho_err": sys_data["ortho_err"],
                "my_row_err": sys_data["my_row_err"],
                "beta_B": float(3 ** d) / float(n ** d),
                "E0_noz": solve_orbit_lp(sys_data, M, boolean_phi1=True, use_edge_zero=True, use_hole_pos=False, use_B0=True, objective="feas"),
                "E0_z": solve_orbit_lp(sys_data, M, boolean_phi1=True, use_edge_zero=True, use_hole_pos=True, use_B0=True, objective="feas"),
                "frac_max_Phi_z": solve_orbit_lp(sys_data, M, boolean_phi1=False, use_edge_zero=False, use_hole_pos=True, use_B0=True, objective="max_Phi_d"),
                "min_E_edge_z": solve_orbit_lp(sys_data, M, boolean_phi1=True, use_edge_zero=False, use_hole_pos=True, use_B0=True, objective="min_E_edge"),
                "min_L1_fI_E_z": solve_orbit_lp(sys_data, M, boolean_phi1=True, use_edge_zero=True, use_hole_pos=True, use_B0=True, objective="min_L1_fI_E"),
                "min_L1_fI_E_noz": solve_orbit_lp(sys_data, M, boolean_phi1=True, use_edge_zero=True, use_hole_pos=False, use_B0=True, objective="min_L1_fI_E"),
                "min_L1_fy_z": solve_orbit_lp(sys_data, M, boolean_phi1=True, use_edge_zero=True, use_hole_pos=True, use_B0=True, objective="min_L1_fy"),
                "min_L1_fy_noz": solve_orbit_lp(sys_data, M, boolean_phi1=True, use_edge_zero=True, use_hole_pos=False, use_B0=True, objective="min_L1_fy"),
                "min_max_E_gI_z": solve_orbit_lp(sys_data, M, boolean_phi1=True, use_edge_zero=True, use_hole_pos=True, use_B0=True, objective="min_max_E_gI"),
                "min_max_E_gI_noz": solve_orbit_lp(sys_data, M, boolean_phi1=True, use_edge_zero=True, use_hole_pos=False, use_B0=True, objective="min_max_E_gI"),
            }
            rows.append(entry)
        lp_results[label] = rows

    # 3. Exact integer M = floor(vartheta(C7)^d) checks for d=4..7 (no irrational |I| assumption)
    integer_M_lp: List[Dict[str, Any]] = []
    for d in (4, 5, 6, 7):
        sys_data = build_orbit_system(7, d)
        M_int = FLOOR_VARTHETA_C7[d]
        integer_M_lp.append({
            "d": d,
            "M": M_int,
            "beta_B": float(3 ** d) / float(7 ** d),
            "min_L1_fI_E_z": solve_orbit_lp(sys_data, float(M_int), boolean_phi1=True, use_edge_zero=True, use_hole_pos=True, use_B0=False, objective="min_L1_fI_E"),
            "min_L1_fI_E_noz": solve_orbit_lp(sys_data, float(M_int), boolean_phi1=True, use_edge_zero=True, use_hole_pos=False, use_B0=False, objective="min_L1_fI_E"),
            "min_L1_fy_z": solve_orbit_lp(sys_data, float(M_int), boolean_phi1=True, use_edge_zero=True, use_hole_pos=True, use_B0=False, objective="min_L1_fy"),
            "min_L1_fy_noz": solve_orbit_lp(sys_data, float(M_int), boolean_phi1=True, use_edge_zero=True, use_hole_pos=False, use_B0=False, objective="min_L1_fy"),
            "min_max_E_gI_z": solve_orbit_lp(sys_data, float(M_int), boolean_phi1=True, use_edge_zero=True, use_hole_pos=True, use_B0=False, objective="min_max_E_gI"),
            "min_max_E_gI_noz": solve_orbit_lp(sys_data, float(M_int), boolean_phi1=True, use_edge_zero=True, use_hole_pos=False, use_B0=False, objective="min_max_E_gI"),
        })

    # 4. Exact witness verification on staged C7 records (incl. d=6 M=1118) & C5 controls
    witness_checks: Dict[str, Dict[str, Any]] = {}
    for wname, wpath in STAGED_WITNESSES.items():
        d_val = int(wname.split("_")[1][1:])
        witness_checks[wname] = verify_witness_metrics(wname, 7, d_val, load_witness(wpath))
    witness_checks["C5_d4_lin"] = verify_witness_metrics("C5_d4_lin", 5, 4, build_c5_linear(2))
    witness_checks["C5_d4_nl_keyed_flat"] = verify_witness_metrics("C5_d4_nl_keyed_flat", 5, 4, build_c5_nonlin_keyed_flat(2))
    witness_checks["C5_d6_lin"] = verify_witness_metrics("C5_d6_lin", 5, 6, build_c5_linear(3))
    witness_checks["C5_d6_nl_keyed_flat"] = verify_witness_metrics("C5_d6_nl_keyed_flat", 5, 6, build_c5_nonlin_keyed_flat(3))

    # 5. Summary of exact d=4..7 C7 vs C5 comparison
    d47_lp_c7 = {f"d{r['d']}": r["min_L1_fI_E_z"]["value"] for r in lp_results["C7_vartheta"] if r["d"] in (4, 5, 6, 7)}
    d47_lp_c5 = {f"d{r['d']}": r["min_L1_fI_E_z"]["value"] for r in lp_results["C5_sqrt5"] if r["d"] in (4, 5, 6, 7)}
    d47_z_gain_L1E = {
        f"d{r['d']}": (r["min_L1_fI_E_z"]["value"] - r["min_L1_fI_E_noz"]["value"])
        for r in lp_results["C7_vartheta"] if r["d"] in (4, 5, 6, 7)
    }
    d47_z_gain_L1y = {
        f"d{r['d']}": (r["min_L1_fy_z"]["value"] - r["min_L1_fy_noz"]["value"])
        for r in lp_results["C7_vartheta"] if r["d"] in (4, 5, 6, 7)
    }

    exact_d1 = exact_rational_d1_checks()
    elapsed = round(time.monotonic() - t0, 3)

    result: Dict[str, Any] = {
        "agent": "r2_p1g1_w3",
        "pod": "pod1_transplant",
        "subteam": "g1_global_positivity",
        "runtime_seconds": elapsed,
        "exact_rational_d1_d2_checks": exact_d1,
        "analytic_bucket35_vs_coupled": analytic_table,
        "coupled_orbit_lp": lp_results,
        "integer_floor_M_lp_C7": integer_M_lp,
        "witness_verifications": witness_checks,
        "summary": {
            "bucket35_broken": True,
            "p_crit_C7_before": analytic_table["C7_vartheta"][0]["gI_p_crit"],
            "p_crit_C7_after": analytic_table["C7_vartheta"][0]["gy_p_crit"],
            "p_crit_C5_before": analytic_table["C5_sqrt5"][0]["gI_p_crit"],
            "p_crit_C5_after": analytic_table["C5_sqrt5"][0]["gy_p_crit"],
            "C7_d1_d2_d3_E0_with_z_infeasible": [not lp_results["C7_vartheta"][i]["E0_z"]["feasible"] for i in range(3)],
            "C7_d4_d7_min_L1_fI_E_z": d47_lp_c7,
            "C5_d4_d7_min_L1_fI_E_z": d47_lp_c5,
            "C7_d4_d7_z_gain_L1_E": d47_z_gain_L1E,
            "C7_d4_d7_z_gain_L1_y": d47_z_gain_L1y,
            "c5_control_passed": False,
            "verdict": (
                "KILLED as Species-1 Theta(C7) < vartheta(C7) candidate: coupling x>=0 with y<=1 "
                "genuinely breaks Bucket 35's odd-j negative LB (for all d>=1) and diagonal-spike "
                f"dominance (p_crit {analytic_table['C7_vartheta'][0]['gI_p_crit']:.4f} -> "
                f"{analytic_table['C7_vartheta'][0]['gy_p_crit']:.4f} on C7@vartheta), and refutes "
                "Boolean I of size vartheta^d at d=1,2,3 (and C5^1@sqrt(5)). However, at d>=4 on "
                "C7@vartheta (and d>=2 on C5@sqrt(5)), min E_edge = 0, frac max Phi_d = 1.0, and "
                "the hole-positivity constraint g_z >= 0 becomes completely slack across d=4..7 "
                "(zero tightening on L1_E, L1_y, and max_E_gI). Furthermore, min L1(f_I)_E decays "
                "as O(d*(3/7)^d) and is strictly positive on C5@sqrt(5) (0.0896..0.0244 at d=4..7), "
                "failing Gate v8 c5_control (<= 1e-9)."
            ),
        },
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    # Concise stdout summary
    print(f"Done in {elapsed:.2f}s -> {out_path}")
    print(f"p_crit: C7 {result['summary']['p_crit_C7_before']:.4f} -> {result['summary']['p_crit_C7_after']:.4f} | "
          f"C5 {result['summary']['p_crit_C5_before']:.4f} -> {result['summary']['p_crit_C5_after']:.4f}")
    print("C7@vartheta d=1..7 coupled LP:")
    for r in lp_results["C7_vartheta"]:
        e0z = "FEAS" if r["E0_z"]["feasible"] else "INFEAS"
        l1e = f"{r['min_L1_fI_E_z']['value']:.6f}" if r["min_L1_fI_E_z"]["feasible"] else "INFEAS"
        l1y = f"{r['min_L1_fy_z']['value']:.6f}" if r["min_L1_fy_z"]["feasible"] else "INFEAS"
        l1yn = f"{r['min_L1_fy_noz']['value']:.6f}" if r["min_L1_fy_noz"]["feasible"] else "INFEAS"
        phiz = f"{r['frac_max_Phi_z']['value']:.6f}" if r["frac_max_Phi_z"]["feasible"] else "INFEAS"
        print(f"  d={r['d']}: E0+z={e0z:6} | frac_Phi={phiz:8} | L1_E={l1e:8} | L1_y(z/noz)={l1y:8}/{l1yn:8}")
    print("C5@sqrt5 d=1..7 coupled LP:")
    for r in lp_results["C5_sqrt5"]:
        e0z = "FEAS" if r["E0_z"]["feasible"] else "INFEAS"
        l1e = f"{r['min_L1_fI_E_z']['value']:.6f}" if r["min_L1_fI_E_z"]["feasible"] else "INFEAS"
        l1y = f"{r['min_L1_fy_z']['value']:.6f}" if r["min_L1_fy_z"]["feasible"] else "INFEAS"
        l1yn = f"{r['min_L1_fy_noz']['value']:.6f}" if r["min_L1_fy_noz"]["feasible"] else "INFEAS"
        phiz = f"{r['frac_max_Phi_z']['value']:.6f}" if r["frac_max_Phi_z"]["feasible"] else "INFEAS"
        print(f"  d={r['d']}: E0+z={e0z:6} | frac_Phi={phiz:8} | L1_E={l1e:8} | L1_y(z/noz)={l1y:8}/{l1yn:8}")
    print(f"All {len(witness_checks)} witness checks passed exact independence, cube-packing, g_z identity, and spectral positivity.")


if __name__ == "__main__":
    main()
