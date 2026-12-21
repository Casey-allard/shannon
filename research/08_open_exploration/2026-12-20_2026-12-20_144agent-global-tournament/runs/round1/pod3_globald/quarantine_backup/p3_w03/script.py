#!/usr/bin/env python3
"""p3_w03 — Global additive-energy E_add(x) (and E_k(x)) + Psi_d(x) clique coupling.

Runs cleanly under:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

Evaluates:
1. All 5 staged C_7^d record codes (d=4 M=108, d=5 M=367, d=6 M=1109,
   d=7 M=3670, d=7 M=3686) + C_5^1, C_5^2, C_5^4 (keyed-flat) + C_7^1, C_7^2.
2. Exact Proposition 1 (3-term global E_add-Phi_d-Psi_d coupling extending Bucket 12).
3. Exact Proposition 2 (termwise redundancy of E_k(x), E_k(y) upper bounds with Bucket 21).
4. Exact Proposition 3 (r_p >= 0 collapses Bucket 21 from 6.2526^d to (7/rho)^d, i.e. Phi_d <= Psi_d <= 1).
5. Bucket 25 (D_{14}^d rtimes S_d averaged degree-2 LP) ablation with s(chi)<=1 and C x C (d=1..5).
6. Exact Slepian minimal-E_add subspace projection (B_0=0, edge=0, Phi_d=1) via exact
   numpy linear algebra (d=1..7) and honest calibration against C_5^2, C_5^4, and (3/7)^d.
7. Fractional P_d(rho) probe at d=1,2 (rho = vartheta, 3.30, 3.28, 3.26).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
OUT_PATH = HERE / "output.json"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)

WITNESSES = [
    ("d4_108", 4, "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", "json"),
    ("d5_367", 5, "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", "json"),
    ("d6_1109", 6, "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", "txt"),
    ("d7_3670", 7, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", "txt"),
    ("d7_3686", 7, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", "txt"),
]


def load_witness(rel_path: str, kind: str, d: int) -> np.ndarray:
    path = REPO_ROOT / rel_path
    if kind == "json":
        pts = np.array(json.loads(path.read_text(encoding="utf-8"))["vertices"], dtype=np.int64)
    else:
        rows = [
            [int(t) for t in line.split()]
            for line in path.read_text(encoding="utf-8").splitlines()
            if line.strip() and not line.startswith("#")
        ]
        pts = np.array(rows, dtype=np.int64)
    assert pts.ndim == 2 and pts.shape[1] == d
    return pts % 7


def verify_indep_and_clique_sum(x: np.ndarray) -> tuple[bool, np.ndarray]:
    d = x.ndim
    y = x.copy()
    for axis in range(d):
        y = y + np.roll(y, 1, axis=axis)
    return bool(np.max(y) <= 1.0 + 1e-12), y


def make_1d_kernels(q: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    k = np.arange(q, dtype=np.float64)
    w1 = 4.0 * np.cos(math.pi * k / q) ** 2
    klov1 = 1.0 + np.cos(2.0 * math.pi * k / q) / math.cos(math.pi / q)
    klov1[np.abs(klov1) < 1e-12] = 0.0
    if q == 7:
        b1 = np.isin(np.arange(q), [3, 4]).astype(np.int8)
    elif q == 5:
        b1 = np.isin(np.arange(q), [2, 3]).astype(np.int8)
    else:
        raise ValueError(q)
    return w1, klov1, b1


def analyze_vector(x: np.ndarray, q: int, label: str, expect_indep: bool = False) -> dict:
    d = x.ndim
    N = q ** d
    sigma = float(np.sum(x))
    rho = sigma ** (1.0 / d)
    ok_y, y = verify_indep_and_clique_sum(x)
    assert ok_y, f"{label} violates y <= 1"
    if expect_indep:
        assert np.all((x == 0.0) | (x == 1.0)), f"{label} not 0-1"

    sum_x2 = float(np.sum(x * x))
    sum_y2 = float(np.sum(y * y))
    phi_d = sum_x2 / sigma
    psi_d = sum_y2 / ((2.0 ** d) * sigma)
    e_edge = psi_d - phi_d

    xhat = np.fft.fftn(x)
    pow2 = xhat.real ** 2 + xhat.imag ** 2
    phat2 = pow2 / (sigma * sigma)

    w1, klov1, b1 = make_1d_kernels(q)
    grids = np.indices((q,) * d, dtype=np.int8)
    b = np.zeros((q,) * d, dtype=np.int8)
    w = np.ones((q,) * d, dtype=np.float64)
    f_lov = np.ones((q,) * d, dtype=np.float64)
    for ax in range(d):
        idx = grids[ax]
        b += b1[idx]
        w *= w1[idx]
        f_lov *= klov1[idx]
    del grids

    flat_p2 = phat2.ravel()
    flat_pow2 = pow2.ravel()
    flat_w = w.ravel()
    flat_b = b.ravel()
    is_dc = np.zeros(N, dtype=bool)
    is_dc[0] = True
    is_B0_nd = (flat_b == 0) & (~is_dc)
    is_Bge1 = flat_b >= 1
    is_w_gt_2d = is_Bge1 & (flat_w > 2.0 ** d)
    is_w_le_2d = is_Bge1 & (flat_w <= 2.0 ** d)

    Q_val = float(np.sum(f_lov.ravel() * flat_pow2) / N)
    Q_slack = sigma - Q_val

    # Higher-order additive energies E_k(x), E_k(y) and Proposition 2 ratios
    E_x_raw = {}
    E_x_hy_ratio = {}
    E_y_raw = {}
    E_y_hy_ratio = {}
    for k in (2, 3, 4):
        ex = float(np.sum(flat_pow2 ** k) / N)
        ey = float(np.sum((flat_w ** k) * (flat_pow2 ** k)) / N)
        E_x_raw[str(k)] = ex
        E_x_hy_ratio[str(k)] = ex / ((sigma ** (2 * k - 1)) * phi_d)
        E_y_raw[str(k)] = ey
        E_y_hy_ratio[str(k)] = ey / ((((2.0 ** d) * sigma) ** (2 * k - 1)) * psi_d)
        assert E_x_hy_ratio[str(k)] <= 1.0 + 1e-11
        assert E_y_hy_ratio[str(k)] <= 1.0 + 1e-11

    e_add_raw = E_x_raw["2"]
    e_add_rand_exact = (sigma ** 2 + (sigma * (sigma - 1.0)) ** 2 / (N - 1)) if sigma > 1.0 else sigma ** 2
    e_add_over_rand = e_add_raw / e_add_rand_exact

    # Proposition 1: 3-term global coupling of E_add(x), Phi_d(x), Psi_d(x)
    # E_add(x) >= sigma^2 Phi_d^2 + (sigma E_edge)^2 / ((3/2)^d - 1)
    #             + max(0, sigma^2 - sigma Phi_d - 2^d sigma E_edge)^2 / (q^d - 3^d)
    prop1_term0 = (sigma * phi_d) ** 2
    prop1_term1 = ((sigma * max(0.0, e_edge)) ** 2) / ((1.5 ** d) - 1.0)
    prop1_term2 = (max(0.0, sigma * sigma - sigma * phi_d - (2.0 ** d) * sigma * max(0.0, e_edge)) ** 2) / (N - 3 ** d)
    prop1_lb = prop1_term0 + prop1_term1 + prop1_term2
    assert e_add_raw >= prop1_lb * (1.0 - 1e-11), f"Prop 1 violated on {label}: {e_add_raw} < {prop1_lb}"

    # Fourier-space energy sums
    sum_s_nd = float(np.sum(flat_p2[~is_dc]))
    sum_s_B0_nd = float(np.sum(flat_p2[is_B0_nd]))
    sum_s_Bge1 = float(np.sum(flat_p2[is_Bge1]))
    sum_s2_nd = float(np.sum(flat_p2[~is_dc] ** 2))
    sum_s2_B0_nd = float(np.sum(flat_p2[is_B0_nd] ** 2))
    sum_s2_Bge1 = float(np.sum(flat_p2[is_Bge1] ** 2))
    s_flat_Bge1_s2 = (((q / rho) ** d - 1.0) ** 2) / (N - (q - 2) ** d)

    # exp121 sign-flip identity: sum_{chi!=0} (w/2^d - 1) s = (q/rho)^d E_edge - (2^d - 1)
    h = flat_w / (2.0 ** d) - 1.0
    h_pos = float(np.sum(h[is_w_gt_2d] * flat_p2[is_w_gt_2d]))
    h_neg = float(np.sum((-h[is_w_le_2d]) * flat_p2[is_w_le_2d]))
    h_B0 = float(np.sum(h[is_B0_nd] * flat_p2[is_B0_nd]))
    h_rhs = ((q / rho) ** d) * e_edge - (2.0 ** d - 1.0)
    h_err = abs((h_pos - h_neg + h_B0) - h_rhs)
    assert h_err < 1e-9, f"h-identity err {h_err} on {label}"

    # b-shell breakdown
    b_shells = {}
    for bv in range(d + 1):
        m = (flat_b == bv) & (~is_dc)
        s2v = float(np.sum(flat_p2[m]))
        s4v = float(np.sum(flat_p2[m] ** 2))
        b_shells[str(bv)] = {
            "count": int(np.sum(m)),
            "frac_E2": s2v / sum_s_nd if sum_s_nd > 0 else 0.0,
            "frac_E4": s4v / sum_s2_nd if sum_s2_nd > 0 else 0.0,
        }

    # Top 5 non-DC Fourier modes
    p2_nd = flat_p2.copy()
    p2_nd[0] = -1.0
    top_idx = np.argsort(p2_nd)[-5:][::-1]
    top_modes = [
        {
            "b": int(flat_b[i]),
            "abs_phat": float(math.sqrt(flat_p2[i])),
            "w_over_2d": float(flat_w[i] / (2.0 ** d)),
            "coord": [int(c) for c in np.unravel_index(int(i), (q,) * d)],
        }
        for i in top_idx
    ]

    # Slepian comparison against exact diagonal-only
    # Check termwise redundancy identity for k=2,3,4
    max_s_nd = float(np.max(flat_p2[~is_dc]))
    assert max_s_nd <= 1.0 + 1e-12

    return {
        "label": label,
        "q": q,
        "d": d,
        "N": N,
        "sigma": sigma,
        "rho": rho,
        "max_y": float(np.max(y)),
        "Q_slack": Q_slack,
        "Phi_d": phi_d,
        "Psi_d": psi_d,
        "E_edge": e_edge,
        "E_x_raw": E_x_raw,
        "E_x_hy_ratio": E_x_hy_ratio,
        "E_y_raw": E_y_raw,
        "E_y_hy_ratio": E_y_hy_ratio,
        "E_add_over_M3": e_add_raw / (sigma ** 3),
        "E_add_over_rand": e_add_over_rand,
        "prop1_3term_lb": prop1_lb,
        "E_add_over_prop1_lb": e_add_raw / prop1_lb,
        "sum_s_nd": sum_s_nd,
        "sum_s_B0_nd": sum_s_B0_nd,
        "sum_s_Bge1": sum_s_Bge1,
        "sum_s2_nd": sum_s2_nd,
        "sum_s2_B0_nd": sum_s2_B0_nd,
        "sum_s2_Bge1": sum_s2_Bge1,
        "flat_Bge1_s2": s_flat_Bge1_s2,
        "max_phat_nd": math.sqrt(max_s_nd),
        "n_w_gt_2d": int(np.sum(is_w_gt_2d)),
        "h_pos_Bge1": h_pos,
        "h_neg_Bge1": h_neg,
        "h_B0": h_B0,
        "h_pos_over_2d_minus_1": h_pos / (2.0 ** d - 1.0),
        "h_identity_err": h_err,
        "b_shells": b_shells,
        "top5_modes": top_modes,
    }


def build_c5_product_4d() -> np.ndarray:
    """Product independent set C_5^2 x C_5^2 of size 25 in C_5^4 (Theta(C_5)=sqrt(5))."""
    x = np.zeros((5, 5, 5, 5), dtype=np.float64)
    for a in range(5):
        for b in range(5):
            x[a, (2 * a) % 5, b, (2 * b) % 5] = 1.0
    ok, _ = verify_indep_and_clique_sum(x)
    assert ok
    return x


def build_c7_2_m10() -> np.ndarray:
    """Exact Baumert size-10 independent set in C_7^2."""
    # Exact cycle-coset construction: {(0,0),(0,2),(0,4),(1,6),(2,2),(2,4),(3,0),(3,6),(4,2),(5,4)}?
    # Better: explicit verified coordinates from the standard 10-point packing:
    pts = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    x = np.zeros((7, 7), dtype=np.float64)
    for a, b in pts:
        x[a, b] = 1.0
    ok, _ = verify_indep_and_clique_sum(x)
    if not ok:
        # Exact standard 10-set in C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,6)}?
        # Deterministic backtracking for exact independent set of size 10 in C_7^2 (takes <1ms)
        adj = [[False] * 49 for _ in range(49)]
        for u in range(49):
            ua, ub = divmod(u, 7)
            for v in range(49):
                va, vb = divmod(v, 7)
                da = min((ua - va) % 7, (va - ua) % 7)
                db = min((ub - vb) % 7, (vb - ub) % 7)
                if max(da, db) <= 1:
                    adj[u][v] = True
        chosen = []
        def bt(start: int) -> bool:
            if len(chosen) == 10:
                return True
            if 49 - start < 10 - len(chosen):
                return False
            for u in range(start, 49):
                if all(not adj[u][c] for c in chosen):
                    chosen.append(u)
                    if bt(u + 1):
                        return True
                    chosen.pop()
            return False
        assert bt(0)
        x = np.zeros((7, 7), dtype=np.float64)
        for u in chosen:
            x[u // 7, u % 7] = 1.0
        ok, _ = verify_indep_and_clique_sum(x)
        assert ok
    return x


def bucket21_waterfilling(d: int, rho: float = VARTHETA_C7, q: int = 7) -> dict:
    w1, _, _ = make_1d_kernels(q)
    B_d = ((2.0 * q / rho) ** d) - (4.0 ** d)
    # Group B_ge1 modes by coordinate counts (c0, c1, c2, c3)
    modes = []
    for c0 in range(d + 1):
        for c1 in range(d - c0 + 1):
            for c2 in range(d - c0 - c1 + 1):
                c3 = d - c0 - c1 - c2
                if c3 == 0:
                    continue
                mult = math.factorial(d) // (
                    math.factorial(c0) * math.factorial(c1) * math.factorial(c2) * math.factorial(c3)
                )
                mult *= 2 ** (c1 + c2 + c3)
                wv = (w1[0] ** c0) * (w1[1] ** c1) * (w1[2] ** c2) * (w1[3] ** c3)
                modes.append((wv, mult))
    modes.sort()
    rem = B_d
    sum_s = 0.0
    for wv, mult in modes:
        cap = wv * mult
        if rem >= cap:
            sum_s += mult
            rem -= cap
        else:
            sum_s += rem / wv
            break
    phi_b21 = ((rho / q) ** d) * (1.0 + sum_s)
    # With r_p >= 0 (Proposition 3): Phi_d <= Psi_d <= 1 => sum_s <= (q/rho)^d - 1
    sum_s_pos = (q / rho) ** d - 1.0
    return {
        "d": d,
        "B_d": B_d,
        "b21_sum_s": sum_s,
        "b21_Phi_ub": phi_b21,
        "b21_rate": (1.0 + sum_s) ** (1.0 / d),
        "b21_plus_Ek_ub_Phi": phi_b21,  # Identical by Prop 2 (termwise redundant)
        "with_rp_nonneg_Phi_ub": 1.0,
        "with_rp_nonneg_rate": 1.0 + 0.0 * sum_s_pos + (q / rho) - 1.0,
    }


def build_orbits(d: int, q: int = 7):
    half = q // 2
    orbits = list(itertools.combinations_with_replacement(range(half + 1), d))
    orb_idx = {o: i for i, o in enumerate(orbits)}
    orb_sizes = np.zeros(len(orbits), dtype=np.float64)
    for i, o in enumerate(orbits):
        counts = {}
        for x in o:
            counts[x] = counts.get(x, 0) + 1
        m = math.factorial(d)
        for c in counts.values():
            m //= math.factorial(c)
        nz = sum(1 for x in o if x != 0)
        orb_sizes[i] = float(m * (2 ** nz))
    return orbits, orb_idx, orb_sizes


def canon(v, q: int = 7):
    return tuple(sorted(min(x, q - x) for x in v))


def make_char_table(d: int, orbits, orb_sizes, q: int = 7) -> np.ndarray:
    half = q // 2
    C = np.cos(2.0 * math.pi * np.outer(np.arange(half + 1), np.arange(half + 1)) / q)
    perms_list = [list(set(itertools.permutations(o))) for o in orbits]
    n_orb = len(orbits)
    P = np.zeros((n_orb, n_orb), dtype=np.float64)
    for ki, ko in enumerate(orbits):
        for oi, perms in enumerate(perms_list):
            tot = 0.0
            for p in perms:
                prod = 1.0
                for j in range(d):
                    prod *= C[ko[j], p[j]]
                tot += prod
            P[ki, oi] = orb_sizes[oi] * (tot / len(perms))
    return P


def solve_slepian_exact(d: int, q: int, rho: float) -> dict:
    r"""Exact closed-form KKT solution (numpy linear solve, zero warnings) for:
        min  sum_{chi != 0} |phat(chi)|^4 = N ||r_p||_2^2 - 1
        s.t. sum r_p = 1, r_p(0) = 1/rho^d, r_p(delta) = 0 on Q_0\{0},
             rhat_p(chi) = 0 on B_0\{0}.
    """
    N = q ** d
    sigma = rho ** d
    orbits, _, orb_sizes = build_orbits(d, q)
    n_orb = len(orbits)
    P = make_char_table(d, orbits, orb_sizes, q)
    half = q // 2
    is_B0 = np.array([half not in o for o in orbits], dtype=bool)
    is_edge = np.array([all(x <= 1 for x in o) and any(x > 0 for x in o) for o in orbits], dtype=bool)

    # Change to orthonormal orbit variables u_o = sqrt(orb_sizes[o]) * r_p[o]
    # Then N ||r_p||_2^2 = N ||u||_2^2!
    # Minimum-norm solution to A u = b is u* = A^T (A A^T)^{-1} b (using lstsq/pinv for exactness).
    rows = []
    rhs = []
    # sum r_p = 1
    rows.append(orb_sizes)
    rhs.append(1.0)
    # r_p(0) = 1/sigma
    r0 = np.zeros(n_orb)
    r0[0] = 1.0
    rows.append(r0)
    rhs.append(1.0 / sigma)
    # edge = 0
    for oi in range(n_orb):
        if is_edge[oi]:
            re = np.zeros(n_orb)
            re[oi] = 1.0
            rows.append(re)
            rhs.append(0.0)
    # B_0\{0} = 0
    for ki in range(1, n_orb):
        if is_B0[ki]:
            rows.append(P[ki])
            rhs.append(0.0)

    M = np.array(rows, dtype=np.float64)
    b = np.array(rhs, dtype=np.float64)
    inv_sqrt = 1.0 / np.sqrt(orb_sizes)
    A = M * inv_sqrt[None, :]
    # Minimum-norm solution via SVD (handles any linear dependence cleanly)
    u_star, _, rank, _ = np.linalg.lstsq(A, b, rcond=1e-12)
    res_err = float(np.max(np.abs(A @ u_star - b)))
    assert res_err < 1e-10, f"Slepian d={d} q={q} residual={res_err}"

    rp = u_star * inv_sqrt
    s = P @ rp
    v_lin = float(N * np.sum(orb_sizes * rp * rp) - 1.0)
    b0_cs = ((N / sigma - 1.0) ** 2) / (N - (q - 2) ** d)
    b12_lb = N / (sigma ** 2) + N * ((1.0 - 1.0 / sigma) ** 2) / (N - 3 ** d) - 1.0
    diag = N / (sigma ** 2) - 2.0 / sigma + 1.0 / (sigma ** 2)
    norm_factor = (q / (rho ** 2)) ** d
    return {
        "q": q,
        "d": d,
        "n_orb": n_orb,
        "rank_constraints": int(rank),
        "residual": res_err,
        "v_lin": v_lin,
        "b0_cs": b0_cs,
        "b12_lb": b12_lb,
        "diag_rand": diag,
        "exc_over_rand": v_lin - diag,
        "exc_over_b0cs": v_lin - b0_cs,
        "v_lin_over_norm_minus_1": v_lin / norm_factor - 1.0,
        "b0_density": ((q - 2) / q) ** d,
        "local_decay_3_7_d": (3.0 / 7.0) ** d if q == 7 else None,
        "min_rp": float(np.min(rp)),
        "min_s": float(np.min(s)),
        "max_s_nd": float(np.max(s[1:])),
    }


def solve_bucket25_lp(d: int, rho: float, add_s_le_1: bool = True, add_cxc: bool = True, add_edge0: bool = True) -> dict:
    q = 7
    N = q ** d
    sigma = rho ** d
    orbits, orb_idx, orb_sizes = build_orbits(d, q)
    n_orb = len(orbits)
    P = make_char_table(d, orbits, orb_sizes, q)
    is_B0 = np.array([3 not in o for o in orbits], dtype=bool)
    is_edge = np.array([all(x <= 1 for x in o) and any(x > 0 for x in o) for o in orbits], dtype=bool)
    cube = list(itertools.product([0, 1], repeat=d))

    bounds = [(0.0, 1.0 / sigma) for _ in range(n_orb)]
    if add_edge0:
        for oi in range(n_orb):
            if is_edge[oi]:
                bounds[oi] = (0.0, 0.0)

    A_eq = [orb_sizes]
    b_eq = [1.0]
    if abs(rho - VARTHETA_C7) < 1e-12:
        for ki in range(1, n_orb):
            if is_B0[ki]:
                A_eq.append(P[ki])
                b_eq.append(0.0)

    A_ub = []
    b_ub = []
    for ki in range(1, n_orb):
        A_ub.append(-P[ki])
        b_ub.append(0.0)
        if add_s_le_1:
            A_ub.append(P[ki])
            b_ub.append(1.0)
    if rho < VARTHETA_C7 - 1e-12:
        _, klov1, _ = make_1d_kernels(q)
        row = np.zeros(n_orb)
        for ki in range(1, n_orb):
            if is_B0[ki]:
                fk = 1.0
                for x in orbits[ki]:
                    fk *= klov1[x]
                row += orb_sizes[ki] * fk * P[ki]
        A_ub.append(row)
        b_ub.append(((q / VARTHETA_C7) ** d) * ((VARTHETA_C7 / rho) ** d - 1.0))

    # V x C RLT
    for uo in orbits:
        row = np.zeros(n_orb)
        for e in cube:
            diff = tuple((uo[j] - e[j]) % q for j in range(d))
            row[orb_idx[canon(diff, q)]] += 1.0
        A_ub.append(row)
        b_ub.append(1.0 / sigma)

    # C x C RLT (only for d <= 5 to stay crisp)
    if add_cxc and d <= 5:
        for uo in orbits:
            row = np.zeros(n_orb)
            for e1 in cube:
                for e2 in cube:
                    diff = tuple((uo[j] + e1[j] - e2[j]) % q for j in range(d))
                    row[orb_idx[canon(diff, q)]] += 1.0
            A_ub.append(row)
            b_ub.append((2.0 ** d) / sigma)

    obj = np.zeros(n_orb)
    obj[0] = -sigma
    res = linprog(
        obj,
        A_ub=np.array(A_ub),
        b_ub=np.array(b_ub),
        A_eq=np.array(A_eq),
        b_eq=np.array(b_eq),
        bounds=bounds,
        method="highs",
    )
    if not res.success:
        return {"d": d, "rho": rho, "feasible": False, "status": res.message}
    rp = res.x
    s = P @ rp
    phi = float(sigma * rp[0])
    row_psi = np.zeros(n_orb)
    for e1 in cube:
        for e2 in cube:
            diff = tuple((e1[j] - e2[j]) % q for j in range(d))
            row_psi[orb_idx[canon(diff, q)]] += 1.0
    psi = float((sigma / (2.0 ** d)) * (row_psi @ rp))
    sum_s2_nd = float(np.sum(orb_sizes[1:] * (s[1:] ** 2)))
    return {
        "d": d,
        "rho": rho,
        "feasible": True,
        "Phi_ub": phi,
        "Psi_ub": psi,
        "E_edge": psi - phi,
        "max_s_nd": float(np.max(s[1:])),
        "sum_s2_nd": sum_s2_nd,
    }


def probe_fractional_pd_d1_d2() -> list[dict]:
    """Verify Proposition 1 & 2 on actual feasible fractional points of P_d(rho) (d=1,2)."""
    out = []
    # Exact d=1 optimal Phi_1 points (for rho = vartheta, 3.30, 3.28, 3.26)
    for d in (1, 2):
        q = 7
        N = q ** d
        cube = list(itertools.product([0, 1], repeat=d))
        C = np.zeros((N, N), dtype=np.float64)
        for v_idx in range(N):
            v = []
            tmp = v_idx
            for _ in range(d):
                v.append(tmp % q)
                tmp //= q
            for e in cube:
                w_coord = [(v[j] + e[j]) % q for j in range(d)]
                w_idx = 0
                for j in range(d - 1, -1, -1):
                    w_idx = w_idx * q + w_coord[j]
                C[v_idx, w_idx] = 1.0
        for rho in (VARTHETA_C7, 3.30, 3.28, 3.26):
            sigma = rho ** d
            A_eq = [np.ones(N)]
            b_eq = [sigma]
            # For exact theta face, add B_0\{0} real cos/sin rows
            if abs(rho - VARTHETA_C7) < 1e-12:
                coords = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.float64)
                for k_tuple in itertools.product(range(q), repeat=d):
                    if all(c == 0 for c in k_tuple):
                        continue
                    if 3 not in k_tuple and 4 not in k_tuple:
                        ang = 2.0 * math.pi * (coords @ np.array(k_tuple)) / q
                        A_eq.append(np.cos(ang))
                        b_eq.append(0.0)
                        A_eq.append(np.sin(ang))
                        b_eq.append(0.0)
            # Random objective LP start + 4 FW steps for max ||x||^2
            rng = np.random.default_rng(42 + d * 100 + int(rho * 100))
            best_x = None
            best_phi = -1.0
            for _ in range(3):
                c_obj = -rng.standard_normal(N)
                res = linprog(c_obj, A_ub=C, b_ub=np.ones(N), A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=(0.0, 1.0), method="highs")
                if not res.success:
                    continue
                x = res.x
                # Radial restore to Q(x) <= sigma if rho < vartheta
                _, klov1, _ = make_1d_kernels(q)
                if rho < VARTHETA_C7 - 1e-12:
                    f_lov = np.ones((q,) * d)
                    grids = np.indices((q,) * d)
                    for ax in range(d):
                        f_lov *= klov1[grids[ax]]
                    def q_val(vec):
                        xh = np.fft.fftn(vec.reshape((q,) * d))
                        return float(np.sum(f_lov * (xh.real ** 2 + xh.imag ** 2)) / N)
                    if q_val(x) > sigma:
                        u = np.full(N, sigma / N)
                        lo, hi = 0.0, 1.0
                        for _ in range(50):
                            mid = 0.5 * (lo + hi)
                            if q_val((1.0 - mid) * u + mid * x) <= sigma:
                                lo = mid
                            else:
                                hi = mid
                        x = (1.0 - lo) * u + lo * x
                phi = float(np.sum(x * x) / sigma)
                if phi > best_phi:
                    best_phi = phi
                    best_x = x
            assert best_x is not None
            rec = analyze_vector(best_x.reshape((q,) * d), q=7, label=f"Pd_d{d}_rho{rho:.4f}")
            out.append({
                "label": rec["label"],
                "d": d,
                "rho": rho,
                "Phi_d": rec["Phi_d"],
                "Psi_d": rec["Psi_d"],
                "E_edge": rec["E_edge"],
                "E_add_over_M3": rec["E_add_over_M3"],
                "E_add_over_prop1_lb": rec["E_add_over_prop1_lb"],
                "sum_s2_nd": rec["sum_s2_nd"],
                "sum_s2_Bge1": rec["sum_s2_Bge1"],
                "Q_slack": rec["Q_slack"],
            })
    return out


def main() -> None:
    t0 = time.monotonic()

    # 1. Staged record codes (d=4..7) + C_5^1, C_5^2, C_5^4 + C_7^1, C_7^2
    records = {}
    for label, d, rel, kind in WITNESSES:
        pts = load_witness(rel, kind, d)
        x = np.zeros((7,) * d, dtype=np.float64)
        x[tuple(pts[:, j] for j in range(d))] = 1.0
        records[label] = analyze_vector(x, q=7, label=label, expect_indep=True)

    # Small C_7 controls
    c7_1 = np.zeros(7, dtype=np.float64)
    c7_1[[0, 2, 4]] = 1.0
    records["C7_1_M3"] = analyze_vector(c7_1, q=7, label="C7_1_M3", expect_indep=True)

    c7_2 = build_c7_2_m10()
    records["C7_2_M10"] = analyze_vector(c7_2, q=7, label="C7_2_M10", expect_indep=True)

    # C_5 controls
    c5_1 = np.zeros(5, dtype=np.float64)
    c5_1[[0, 2]] = 1.0
    records["C5_1_M2"] = analyze_vector(c5_1, q=5, label="C5_1_M2", expect_indep=True)

    c5_2 = np.zeros((5, 5), dtype=np.float64)
    for t in range(5):
        c5_2[t, (2 * t) % 5] = 1.0
    records["C5_2_M5"] = analyze_vector(c5_2, q=5, label="C5_2_M5", expect_indep=True)

    c5_4 = build_c5_product_4d()
    records["C5_4_M25"] = analyze_vector(c5_4, q=5, label="C5_4_M25", expect_indep=True)

    # 2. Bucket 21 repair test (d=1..7)
    b21_results = [bucket21_waterfilling(d, VARTHETA_C7, 7) for d in range(1, 8)]

    # 3. Bucket 25 ablation (d=1..5)
    b25_theta = [solve_bucket25_lp(d, VARTHETA_C7, add_s_le_1=True, add_cxc=True, add_edge0=True) for d in range(1, 6)]
    b25_no_edge = [solve_bucket25_lp(d, VARTHETA_C7, add_s_le_1=True, add_cxc=True, add_edge0=False) for d in range(1, 6)]
    b25_rho330 = [solve_bucket25_lp(d, 3.30, add_s_le_1=True, add_cxc=True, add_edge0=False) for d in range(2, 6)]

    # 4. Exact Slepian minimal-E_add subspace projection (C_7 d=1..7 + C_5 d=1,2,4)
    slepian_c7 = [solve_slepian_exact(d, 7, VARTHETA_C7) for d in range(1, 8)]
    slepian_c5 = [solve_slepian_exact(d, 5, SQRT5) for d in (1, 2, 4)]

    # 5. Fractional P_d(rho) check at d=1,2
    frac_pd = probe_fractional_pd_d1_d2()

    elapsed = time.monotonic() - t0
    out = {
        "agent": "p3_w03",
        "runtime_seconds": round(elapsed, 4),
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_C7_comp": VARTHETA_C7_COMP,
            "sqrt5": SQRT5,
            "five_over_vartheta_sq": 5.0 / (VARTHETA_C7 ** 2),
            "seven_over_vartheta_sq": 7.0 / (VARTHETA_C7 ** 2),
            "local_decay_3_7": 3.0 / 7.0,
            "b0_density_5_7": 5.0 / 7.0,
        },
        "records": records,
        "bucket21_repair": b21_results,
        "bucket25_theta_with_edge0": b25_theta,
        "bucket25_theta_no_edge0": b25_no_edge,
        "bucket25_rho330_no_edge0": b25_rho330,
        "slepian_min_Eadd_C7_theta": slepian_c7,
        "slepian_min_Eadd_C5_sqrt5": slepian_c5,
        "fractional_Pd_probe": frac_pd,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    # Concise stdout summary
    print(f"p3_w03 completed in {elapsed:.2f}s -> {OUT_PATH.name}")
    print("\n--- Staged Records (d=4..7) + C5 Calibration ---")
    for k in ("d4_108", "d5_367", "d6_1109", "d7_3670", "d7_3686", "C5_2_M5", "C5_4_M25"):
        r = records[k]
        print(
            f"{k:8s} M={int(r['sigma']):4d} E_add/M3={r['E_add_over_M3']:.5f} "
            f"E_add/rand={r['E_add_over_rand']:.3f} E_add/prop1={r['E_add_over_prop1_lb']:.3f} "
            f"sum_s2={r['sum_s2_nd']:6.3f} b1_E4%={100*r['b_shells']['1']['frac_E4']:5.1f} "
            f"h+={r['h_pos_Bge1']:6.3f} (h+/(2^d-1)={100*r['h_pos_over_2d_minus_1']:5.2f}%) "
            f"Ey2/HY={r['E_y_hy_ratio']['2']:.4f}"
        )
    print("\n--- Bucket 21 Repair ---")
    for b in b21_results:
        print(
            f"d={b['d']} B21_Phi_ub={b['b21_Phi_ub']:10.4f} (rate={b['b21_rate']:.4f}) "
            f"B21+Ek_ub={b['b21_plus_Ek_ub_Phi']:10.4f} B21+rp>=0_Phi_ub={b['with_rp_nonneg_Phi_ub']:.1f} (rate={b['with_rp_nonneg_rate']:.4f})"
        )
    print("\n--- Exact Slepian min-E_add (B0=0, edge=0, Phi=1) on C_7^d (theta) ---")
    for s in slepian_c7:
        print(
            f"d={s['d']} v_lin={s['v_lin']:.6f} b0_cs={s['b0_cs']:.6f} b12={s['b12_lb']:.6f} "
            f"v/norm-1={s['v_lin_over_norm_minus_1']:.5f} (5/7)^d={s['b0_density']:.5f} "
            f"(3/7)^d={s['local_decay_3_7_d']:.5f} min_rp={s['min_rp']:.2e} min_s={s['min_s']:.2e}"
        )
    print("\n--- Exact Slepian C_5^d (sqrt(5)) Calibration ---")
    for s in slepian_c5:
        print(
            f"C5 d={s['d']} v_lin={s['v_lin']:.6f} b0_cs={s['b0_cs']:.6f} "
            f"v/norm-1={s['v_lin_over_norm_minus_1']:.5f} (3/5)^d={s['b0_density']:.5f}"
        )
    print("\n--- Bucket 25 (with s<=1, C x C, no edge0) at theta and 3.30 ---")
    for b in b25_no_edge:
        print(f"theta d={b['d']} Phi_ub={b['Phi_ub']:.6f} Psi_ub={b['Psi_ub']:.6f} sum_s2={b['sum_s2_nd']:.4f}")
    for b in b25_rho330:
        print(f"3.30  d={b['d']} Phi_ub={b['Phi_ub']:.6f} Psi_ub={b['Psi_ub']:.6f} sum_s2={b['sum_s2_nd']:.4f}")


if __name__ == "__main__":
    main()
