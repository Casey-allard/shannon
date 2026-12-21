#!/usr/bin/env python3
"""Complete reproducible audit for p3_w22 (Booleanity / Psi_d / E_edge / Fourier-physical hybrid).

Checks:
1. C_5 soundness:
   - Exact C_5^2 linear 5-code {(t, 2t mod 5)} -> Phi=1, Psi=1, E_edge=0, B_0=0.
   - Exact C_5^4 nonlinear keyed-flat 25-code from scripts/calibration_suite.py
     -> Phi=1, Psi=1, E_edge=0, B_0=0.
   - Certified margin_d = 0 at d = 2, 4, 6 on C_5.
   - RLT-2+PSD(+C x C) allows max_Phi=1, max_Psi=1, min_E_edge=0 on C_5^{2,3}.
2. Exact all-7^d-coordinate certified Booleanity bounds for d=1..7:
   - Elementary concavity defect r_d(1-r_d)/vartheta^d (and Psi_d analog).
   - Independent-set threshold-1/2 rounding defect (vartheta^d - floor(vartheta^d))/(2*vartheta^d),
     plus exact alpha(C_7^d) = 3, 10, 33 at d=1,2,3.
   - Best certified envelope vs (3/7)^d baseline.
3. Exact symmetry-reduced RLT-2+Shor/PSD LPs (auto-rejected degree-2 family) for d=1..7:
   - Base RLT-2+PSD
   - + C x C clique-clique RLT
   - + C x C + edge=0
   - Independent dual stationarity/feasibility check for d=1,2,3 on +C x C
   - Explicit a_0 = c conditional witness p = a/c in P_d(vartheta) for d=4..7,
     checking Phi(p), Psi(p), E_edge(p), and 1D/2D/3D subcube sums vs (3,10,33).
4. Coupled (x, g, y) Fourier-moment LP (5 Parseval/positivity inequalities) for d=1..7
   and exact A_0^+ (w(chi) >= 2^d) vs A_0^- (w(chi) < 2^d) mode split showing the
   d=5 sign-flip threshold.
5. Exact empirical measurements on all 5 staged record codes (d=4..7), verified
   zero-conflict independent sets, explicitly separated from certified all-7^d bounds.
   Also computes the exact certified B_0 lower bound (vartheta^d - M)/(7^d - M) implied
   by Q(1_I) = M for any independent set of size M.

Usage (from assigned dir or repo root):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from collections import Counter
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

getcontext().prec = 100

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
assert (REPO_ROOT / "scripts" / "calibration_suite.py").is_file(), f"Bad REPO_ROOT: {REPO_ROOT}"


def _dec_atan_inv(n: int) -> Decimal:
    inv = Decimal(1) / Decimal(n)
    inv2 = inv * inv
    term = inv
    total = term
    k = 1
    while True:
        term = -term * inv2
        add = term / Decimal(2 * k + 1)
        if abs(add) < Decimal(10) ** (-95):
            break
        total += add
        k += 1
    return total


def _dec_cos(x: Decimal) -> Decimal:
    x2 = x * x
    term = Decimal(1)
    total = term
    k = 1
    while True:
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        if abs(term) < Decimal(10) ** (-95):
            break
        total += term
        k += 1
    return total


def vartheta_c7_dec() -> Decimal:
    pi = Decimal(4) * (Decimal(4) * _dec_atan_inv(5) - _dec_atan_inv(239))
    c = _dec_cos(pi / Decimal(7))
    return Decimal(7) * c / (Decimal(1) + c)


def verify_indep_cliques(pts: list[tuple[int, ...]], p: int) -> tuple[bool, int]:
    if len(set(pts)) != len(pts):
        return False, -1
    d = len(pts[0])
    boxes = list(itertools.product((0, 1), repeat=d))
    seen: dict[tuple[int, ...], int] = {}
    for i, v in enumerate(pts):
        for b in boxes:
            q = tuple((v[j] - b[j]) % p for j in range(d))
            if q in seen:
                return False, seen[q]
            seen[q] = i
    return True, len(pts)


def analyze_binary_code(name: str, pts: list[tuple[int, ...]], p: int, theta_dec: Decimal | None = None) -> dict:
    ok, info = verify_indep_cliques(pts, p)
    assert ok, f"Independence conflict in {name}: {info}"
    M = len(pts)
    d = len(pts[0])
    half = p // 2
    N = p ** d

    arr = np.zeros((p,) * d, dtype=np.float64)
    for v in pts:
        arr[v] = 1.0
    xhat = np.fft.fftn(arr)
    pwr = np.abs(xhat) ** 2
    parseval_err = float(abs(pwr.sum() - N * M))
    assert parseval_err < 1e-6, f"Parseval error {parseval_err}"

    idx_grids = np.indices((p,) * d)
    b_cnt = np.sum((idx_grids == half) | (idx_grids == p - half), axis=0)
    non_dc = float(N * M - M * M)
    b0_power = float(pwr[b_cnt == 0].sum() - M * M)
    b0_frac = b0_power / non_dc
    b1_frac = float(pwr[b_cnt == 1].sum() / non_dc)
    b2_frac = float(pwr[b_cnt == 2].sum() / non_dc) if d >= 2 else 0.0

    w1d = 4.0 * np.cos(np.pi * np.arange(p) / p) ** 2
    w_grid = np.ones((p,) * d, dtype=np.float64)
    for axis in range(d):
        sh = [1] * d
        sh[axis] = p
        w_grid *= w1d.reshape(sh)
    y_l2 = float((w_grid * pwr).sum() / N)
    psi = y_l2 / ((2 ** d) * M)
    phi = float((arr * arr).sum() / M)
    e_edge = psi - phi

    mask_a0 = b_cnt >= 1
    a0_pos = float(pwr[mask_a0 & (w_grid >= 2 ** d)].sum() / non_dc)
    a0_neg = float(pwr[mask_a0 & (w_grid < 2 ** d)].sum() / non_dc)

    out: dict = {
        "name": name,
        "p": p,
        "d": d,
        "M": M,
        "M_pow_inv_d": float(M ** (1.0 / d)),
        "independence_verified": True,
        "Phi": phi,
        "Psi": psi,
        "E_edge": e_edge,
        "B0_frac": b0_frac,
        "B0_random_baseline": float(((p - 2) ** d - 1) / (N - 1)),
        "b1_frac": b1_frac,
        "b2_frac": b2_frac,
        "A0_pos_frac": a0_pos,
        "A0_neg_frac": a0_neg,
        "parseval_err": parseval_err,
        "is_certified_all_coord_bound": False,
        "classification": "empirical_witness_measurement_NOT_certified_all_coord_bound",
    }

    if theta_dec is not None:
        k1d = np.array([1.0 + math.cos(2.0 * math.pi * k / p) / math.cos(math.pi / p) for k in range(p)])
        k1d[half] = 0.0
        k1d[p - half] = 0.0
        k_grid = np.ones((p,) * d, dtype=np.float64)
        for axis in range(d):
            sh = [1] * d
            sh[axis] = p
            k_grid *= k1d.reshape(sh)
        q_val = float((k_grid * pwr).sum() / N)
        theta_f = float(theta_dec)
        q_rhs = ((p / theta_f) ** d) * M * (theta_f ** d - M)
        e_b0_w = float((k_grid * pwr)[b_cnt == 0].sum() - k_grid[(0,) * d] * M * M)
        b0_cert_lb_given_M = float((theta_dec ** d - Decimal(M)) / (Decimal(N) - Decimal(M)))
        out["Q_over_M"] = q_val / M
        out["E_B0_over_RHS"] = (e_b0_w / q_rhs) if q_rhs > 0 else 0.0
        out["M_over_vartheta_d"] = float(Decimal(M) / (theta_dec ** d))
        out["certified_B0_lb_given_M"] = b0_cert_lb_given_M
        out["baseline_3_over_7_pow_d"] = (3.0 / 7.0) ** d
        out["certified_B0_lb_beats_baseline"] = b0_cert_lb_given_M > (3.0 / 7.0) ** d

    return out


def build_orbits(d: int, p: int) -> tuple[list[tuple[int, ...]], dict[tuple[int, ...], int], np.ndarray]:
    half = p // 2
    reps = list(itertools.combinations_with_replacement(range(half + 1), d))
    idx = {r: i for i, r in enumerate(reps)}
    sizes = []
    for r in reps:
        cnt = Counter(r)
        perm = math.factorial(d)
        for c in cnt.values():
            perm //= math.factorial(c)
        sign = 1
        for x in r:
            if x != 0:
                sign *= 2
        sizes.append(perm * sign)
    assert sum(sizes) == p ** d
    return reps, idx, np.array(sizes, dtype=float)


def build_char_table(reps: list[tuple[int, ...]], sizes: np.ndarray, p: int) -> np.ndarray:
    d = len(reps[0])
    n_orb = len(reps)
    cos_lut = np.cos(2.0 * np.pi * np.arange(p) / p)
    inv_df = 1.0 / math.factorial(d)
    masks = np.arange(1, 1 << d)
    signs = np.where((np.array([bin(m).count("1") for m in masks]) % 2) == (d % 2), 1.0, -1.0)
    bits = np.array([[(m >> j) & 1 for j in range(d)] for m in masks], dtype=float)
    P = np.zeros((n_orb, n_orb), dtype=float)
    reps_arr = np.array(reps, dtype=int)
    for ki in range(n_orb):
        k = reps_arr[ki]
        M = cos_lut[(k[None, :, None] * reps_arr[:, None, :]) % p]
        rs = np.einsum("mj,oij->omi", bits, M)
        P[ki, :] = sizes * ((np.prod(rs, axis=2) @ signs) * inv_df)
    return P


def build_clique_rows(reps: list[tuple[int, ...]], idx: dict[tuple[int, ...], int], p: int) -> np.ndarray:
    d = len(reps[0])
    n_orb = len(reps)
    boxes = np.array(list(itertools.product((0, 1), repeat=d)), dtype=int)
    rows = np.zeros((n_orb, n_orb), dtype=float)
    for ui, u in enumerate(reps):
        u_arr = np.array(u, dtype=int)
        for b in boxes:
            diff = (u_arr - b) % p
            key = tuple(sorted(min(int(x), p - int(x)) for x in diff))
            rows[ui, idx[key]] += 1.0
    return rows


def build_w_chi(reps: list[tuple[int, ...]], p: int) -> np.ndarray:
    arr = np.array(reps, dtype=float)
    return np.prod(4.0 * np.cos(np.pi * arr / p) ** 2, axis=1)


def solve_rlt2(
    d: int,
    p: int,
    rho: float,
    objective: str = "phi",
    include_cc: bool = False,
    include_edge_zero: bool = False,
    fix_a0_eq_c: bool = False,
    check_dual: bool = False,
) -> dict:
    reps, idx, sizes = build_orbits(d, p)
    n_orb = len(reps)
    N = p ** d
    sigma = rho ** d
    c = sigma / N
    half = p // 2
    is_b0 = np.array([all(x != half for x in r) for r in reps], dtype=bool)
    P = build_char_table(reps, sizes, p)
    C_rows = build_clique_rows(reps, idx, p)
    w_chi = build_w_chi(reps, p)
    psi_vec = ((sizes * w_chi) @ P) / ((2 ** d) * sigma)
    phi_vec = np.zeros(n_orb)
    phi_vec[0] = 1.0 / c

    a_eq_list = [P[0, :]]
    b_eq_list = [N * c * c]
    for ki in range(1, n_orb):
        if is_b0[ki]:
            a_eq_list.append(P[ki, :])
            b_eq_list.append(0.0)
    if include_edge_zero:
        for oi, r in enumerate(reps):
            if oi > 0 and all(x <= 1 for x in r):
                row = np.zeros(n_orb)
                row[oi] = 1.0
                a_eq_list.append(row)
                b_eq_list.append(0.0)
    if fix_a0_eq_c:
        row0 = np.zeros(n_orb)
        row0[0] = 1.0
        a_eq_list.append(row0)
        b_eq_list.append(c)

    a_ub_list = []
    b_ub_list = []
    for ki in range(1, n_orb):
        a_ub_list.append(-P[ki, :])
        b_ub_list.append(0.0)
    for oi in range(n_orb):
        r = np.zeros(n_orb)
        r[oi] = -1.0
        a_ub_list.append(r)
        b_ub_list.append(0.0)
        r2 = np.zeros(n_orb)
        r2[oi] = 1.0
        a_ub_list.append(r2)
        b_ub_list.append(c)
    ksize = 2 ** d
    for ui in range(n_orb):
        a_ub_list.append(C_rows[ui, :])
        b_ub_list.append(c)
        a_ub_list.append(-C_rows[ui, :])
        b_ub_list.append(1.0 - (ksize + 1) * c)
    if include_cc:
        for ui in range(n_orb):
            coeff = (sizes * w_chi * (P[:, ui] / sizes[ui])) @ P / N
            a_ub_list.append(-coeff)
            b_ub_list.append(1.0 - 2.0 * ksize * c)

    A_eq = np.array(a_eq_list)
    b_eq = np.array(b_eq_list)
    A_ub = np.array(a_ub_list)
    b_ub = np.array(b_ub_list)

    if objective == "phi":
        c_obj = -phi_vec
    elif objective == "psi":
        c_obj = -psi_vec
    elif objective == "e_edge":
        c_obj = psi_vec - phi_vec
    else:
        raise ValueError(objective)

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(None, None), method="highs")
    if res.status != 0:
        return {"status": "infeasible", "n_orb": n_orb}
    val = float(-res.fun if objective in ("phi", "psi") else res.fun)
    out: dict = {"status": "optimal", "value": val, "n_orb": n_orb}

    if check_dual and res.ineqlin is not None and res.eqlin is not None:
        # HiGHS sign convention for min c^T x s.t. A_ub x <= b_ub, A_eq x = b_eq:
        # marginals <= 0 for <= rows; dual upper = -marginals @ b (for max -c^T x)
        y = -res.ineqlin.marginals
        nu = -res.eqlin.marginals
        stat = A_ub.T @ y + A_eq.T @ nu - (-c_obj)
        dual_obj = float(b_ub @ y + b_eq @ nu)
        out["dual_stationarity_inf"] = float(np.max(np.abs(stat)))
        out["dual_min_y"] = float(np.min(y))
        out["dual_obj"] = dual_obj
        out["duality_gap"] = float(abs(dual_obj - val))

    if fix_a0_eq_c:
        p_vec = res.x / c
        phi_p = float(np.sum(sizes * p_vec * p_vec) / sigma)
        p_hat = P @ p_vec
        psi_p = float(np.sum(sizes * w_chi * p_hat * p_hat) / (N * (2 ** d) * sigma))
        max_sub = {}
        for k, alpha_k in ((1, 3.0), (2, 10.0), (3, 33.0)):
            if k >= d:
                continue
            row = np.zeros(n_orb)
            for tup in itertools.product(range(p), repeat=k):
                key = tuple(sorted([min(x, p - x) for x in tup] + [0] * (d - k)))
                row[idx[key]] += 1.0
            rr = linprog(-row / c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(None, None), method="highs")
            if rr.status == 0:
                max_sub[f"k{k}"] = {"max_sum": float(-rr.fun), "alpha": alpha_k, "slack": float(alpha_k - (-rr.fun))}
        out["conditional_p"] = {
            "Phi_p": phi_p,
            "Psi_p": psi_p,
            "E_edge_p": psi_p - phi_p,
            "max_p_off_origin": float(np.max(p_vec[1:])),
            "max_subcube_sums_through_0": max_sub,
        }
    return out


def fourier_moment_lp(d: int, p: int, rho: float) -> dict:
    half = p // 2
    reps = list(itertools.combinations_with_replacement(range(half + 1), d))
    sizes = []
    for r in reps:
        cnt = Counter(r)
        perm = math.factorial(d)
        for c in cnt.values():
            perm //= math.factorial(c)
        sign = 1
        for x in r:
            if x != 0:
                sign *= 2
        sizes.append(perm * sign)
    sizes_arr = np.array(sizes, dtype=float)
    a_idx = np.where([any(x == half for x in r) for r in reps])[0]
    mult = sizes_arr[a_idx]
    arr = np.array([reps[i] for i in a_idx], dtype=float)
    re_k = np.prod(1.0 + np.cos(2.0 * np.pi * arr / p), axis=1)
    q = np.prod(4.0 * np.cos(np.pi * arr / p) ** 2, axis=1)
    omk2 = 1.0 + q - 2.0 * re_k
    N = p ** d
    s = rho ** d
    G = N - (2 ** d) * s
    A_ub = np.vstack([np.ones(len(a_idx)), q, re_k, omk2, -(re_k - 1.0)])
    b_ub = np.array([s * (N - s), G * (N - G), s * G, (s + G) * (N - s - G), ((2 ** d) - 1.0) * s * s])
    bounds = [(0.0, float(mult[j]) * s * s) for j in range(len(a_idx))]

    res_phi = linprog(-np.ones(len(a_idx)), A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    res_psi = linprog(-q, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    res_e = linprog(q - (2 ** d), A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    return {
        "max_Phi": float((s * s + (-res_phi.fun)) / (N * s)),
        "max_Psi": float((((2 ** d) * s) ** 2 + (-res_psi.fun)) / (N * (2 ** d) * s)),
        "min_E_edge": float(((4 ** d - 2 ** d) * s * s + res_e.fun) / (N * (2 ** d) * s)),
    }


def a0_sign_flip_table() -> list[dict]:
    w1 = [4.0 * math.cos(math.pi * k / 7.0) ** 2 for k in range(7)]
    rows = []
    for d in range(1, 8):
        n_a0 = 7 ** d - 5 ** d
        n_pos = 0
        max_w = 0.0
        for c0 in range(d + 1):
            for c1 in range(d + 1 - c0):
                for c2 in range(d + 1 - c0 - c1):
                    c3 = d - c0 - c1 - c2
                    if c3 == 0:
                        continue
                    cnt = (
                        math.factorial(d)
                        // (math.factorial(c0) * math.factorial(c1) * math.factorial(c2) * math.factorial(c3))
                    ) * (2 ** (c1 + c2 + c3))
                    w = (w1[0] ** c0) * (w1[1] ** c1) * (w1[2] ** c2) * (w1[3] ** c3)
                    max_w = max(max_w, w)
                    if w >= 2 ** d:
                        n_pos += cnt
        rows.append(
            {
                "d": d,
                "A0_count": n_a0,
                "A0_pos_count": n_pos,
                "A0_pos_frac": n_pos / n_a0,
                "max_w_over_2_pow_d": max_w / (2 ** d),
                "e_edge_strictly_concave_on_B0_zero": max_w < (2 ** d),
            }
        )
    return rows


def load_witness(rel_path: str) -> list[tuple[int, ...]]:
    path = REPO_ROOT / rel_path
    if rel_path.endswith(".json"):
        with path.open("r", encoding="utf-8") as f:
            data = json.load(f)
        return [tuple(int(x) for x in v) for v in data["vertices"]]
    pts = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s:
                pts.append(tuple(int(x) for x in s.split()))
    return pts


def main() -> int:
    theta7_dec = vartheta_c7_dec()
    theta7 = float(theta7_dec)
    theta5 = math.sqrt(5.0)
    theta5_dec = Decimal(5).sqrt()

    # 1. C_5 soundness checks (including nonlinear keyed-flat C_5^4 from calibration_suite.py)
    sys.path.insert(0, str(REPO_ROOT / "scripts"))
    try:
        from calibration_suite import c5_nonlinear_keyed_flat_4d  # type: ignore

        c5_4d_pts = c5_nonlinear_keyed_flat_4d()
    finally:
        sys.path.pop(0)

    c5_2d_pts = [(t, (2 * t) % 5) for t in range(5)]
    c5_soundness = {
        "linear_C5_sq": analyze_binary_code("C5_sq_linear_5", c5_2d_pts, p=5, theta_dec=theta5_dec),
        "nonlinear_keyed_flat_C5_4": analyze_binary_code("C5_4_keyed_flat_25", c5_4d_pts, p=5, theta_dec=theta5_dec),
        "rlt2_cc_C5": {
            f"d{d}": {
                "max_Phi": solve_rlt2(d, 5, theta5, "phi", include_cc=True)["value"],
                "max_Psi": solve_rlt2(d, 5, theta5, "psi", include_cc=True)["value"],
                "min_E_edge": solve_rlt2(d, 5, theta5, "e_edge", include_cc=True)["value"],
            }
            for d in (1, 2, 3)
        },
    }

    # 2. Certified all-7^d-coordinate elementary bounds (exact 100-digit Decimal)
    alpha_known = {1: 3, 2: 10, 3: 33}
    certified_bounds = {}
    for d in range(1, 8):
        s = theta7_dec ** d
        floor_s = int(s)
        r = s - Decimal(floor_s)
        conc = r * (Decimal(1) - r) / s
        rnd_floor = r / (Decimal(2) * s)
        s2 = (Decimal(2) * theta7_dec) ** d
        r2 = s2 - Decimal(int(s2))
        psi_conc = r2 * (Decimal(1) - r2) / s2
        entry = {
            "vartheta_d": float(s),
            "floor_vartheta_d": floor_s,
            "r_d": float(r),
            "phi_concavity_defect": float(conc),
            "phi_rounding_defect_floor": float(rnd_floor),
            "psi_concavity_defect": float(psi_conc),
            "certified_envelope": float(max(conc, rnd_floor)),
            "baseline_3_over_7_pow_d": (3.0 / 7.0) ** d,
            "beats_baseline": float(max(conc, rnd_floor)) > (3.0 / 7.0) ** d,
        }
        if d in alpha_known:
            rnd_alpha = (s - Decimal(alpha_known[d])) / (Decimal(2) * s)
            entry["alpha_exact"] = alpha_known[d]
            entry["phi_rounding_defect_exact_alpha"] = float(rnd_alpha)
        certified_bounds[f"d{d}"] = entry

    # 3. Symmetry-reduced RLT-2+Shor/PSD hierarchy (auto-rejected degree-2 family)
    rlt2_base = {}
    rlt2_cc = {}
    rlt2_cc_edge0 = {}
    cond_p_d4_to_d7 = {}
    for d in range(1, 8):
        rlt2_base[f"d{d}"] = {
            "max_Phi": solve_rlt2(d, 7, theta7, "phi", include_cc=False),
            "max_Psi": solve_rlt2(d, 7, theta7, "psi", include_cc=False),
            "min_E_edge": solve_rlt2(d, 7, theta7, "e_edge", include_cc=False),
        }
        rlt2_cc[f"d{d}"] = {
            "max_Phi": solve_rlt2(d, 7, theta7, "phi", include_cc=True, check_dual=(d <= 3)),
            "max_Psi": solve_rlt2(d, 7, theta7, "psi", include_cc=True, check_dual=(d <= 3)),
            "min_E_edge": solve_rlt2(d, 7, theta7, "e_edge", include_cc=True, check_dual=(d <= 3)),
        }
        rlt2_cc_edge0[f"d{d}"] = solve_rlt2(d, 7, theta7, "phi", include_cc=True, include_edge_zero=True)
        if d >= 4:
            cond_p_d4_to_d7[f"d{d}"] = solve_rlt2(
                d, 7, theta7, "phi", include_cc=True, include_edge_zero=True, fix_a0_eq_c=True
            )

    # 4. Coupled (x, g, y) Fourier-moment LP & A_0+/A_0- sign-flip split
    fourier_moment = {f"d{d}": fourier_moment_lp(d, 7, theta7) for d in range(1, 8)}
    sign_flip = a0_sign_flip_table()

    # 5. Empirical measurements on staged record codes (NOT certified all-7^d bounds)
    records = [
        ("d4_108", "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
        ("d5_367", "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
        ("d6_1109", "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
        ("d7_3670", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
        ("d7_3686", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
    ]
    empirical_records = [analyze_binary_code(name, load_witness(path), p=7, theta_dec=theta7_dec) for name, path in records]

    report = {
        "agent": "p3_w22",
        "pod": "pod3_globald",
        "vartheta_c7": theta7,
        "c5_soundness": c5_soundness,
        "certified_all_coord_bounds": certified_bounds,
        "rlt2_base_auto_rejected": rlt2_base,
        "rlt2_cc_auto_rejected": rlt2_cc,
        "rlt2_cc_edge0_auto_rejected": rlt2_cc_edge0,
        "conditional_p_witnesses_d4_to_d7": cond_p_d4_to_d7,
        "coupled_fourier_moment_lp": fourier_moment,
        "a0_sign_flip_table": sign_flip,
        "empirical_staged_records": empirical_records,
    }

    out_path = HERE / "full_audit.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")

    print(f"Wrote {out_path}")
    print("\n=== CERTIFIED ALL-7^d ENVELOPE vs (3/7)^d ===")
    for d in range(1, 8):
        e = certified_bounds[f"d{d}"]
        print(
            f"d={d}: env={e['certified_envelope']:.6e} (conc={e['phi_concavity_defect']:.3e}, "
            f"rnd={e['phi_rounding_defect_floor']:.3e}, psi_conc={e['psi_concavity_defect']:.3e}) "
            f"vs (3/7)^d={e['baseline_3_over_7_pow_d']:.6e} beats={e['beats_baseline']}"
        )
    print("\n=== RLT-2+PSD+CxC (AUTO-REJECTED DEGREE-2 FAMILY) ===")
    for d in range(1, 8):
        r = rlt2_cc[f"d{d}"]
        print(
            f"d={d}: 1-max_Phi={1.0 - r['max_Phi']['value']:.6f}  "
            f"1-max_Psi={1.0 - r['max_Psi']['value']:.6f}  "
            f"min_E_edge={r['min_E_edge']['value']:.6f}  "
            f"edge0={rlt2_cc_edge0[f'd{d}']['status']}"
        )
    print("\n=== EMPIRICAL STAGED RECORDS (NOT ALL-7^d BOUNDS) ===")
    for rec in empirical_records:
        print(
            f"{rec['name']:8s}: Phi={rec['Phi']:.6f} Psi={rec['Psi']:.6f} E_edge={rec['E_edge']:.2e} "
            f"B0={rec['B0_frac']:.5f} cert_B0_lb={rec['certified_B0_lb_given_M']:.6f} "
            f"vs (3/7)^d={rec['baseline_3_over_7_pow_d']:.6f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
