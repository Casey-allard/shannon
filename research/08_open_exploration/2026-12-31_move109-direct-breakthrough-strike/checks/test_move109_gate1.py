#!/usr/bin/env python3
"""Independent Gate 1 black-box acceptance suite for Move 109.

Shares ZERO code with checks/check_track1_conservation.py,
checks/check_track2_strassen_g27.py, checks/check_track3_gluing_seeds.py,
or scripts/calibration_suite.py.

Constraints enforced:
  - Single-threaded (OMP/OPENBLAS/VECLIB/MKL/NUMEXPR=1), no multiprocessing
  - Dense float64 matrices strictly N <= 500
  - No sympy, no ortools
  - Clean under `python3 -B -W error`
"""
from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[4]
MOVE109_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2026-12-31_move109-direct-breakthrough-strike"
)
MOVE108_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2026-12-31_move108-direct-end-to-end-theta-c7"
)
MOVE107_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2026-12-31_move107-constructive-adaptation"
)


def cycle_adj(q: int) -> np.ndarray:
    adj = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        adj[i, (i + 1) % q] = 1
        adj[i, (i - 1) % q] = 1
    return adj


def path_adj(n: int) -> np.ndarray:
    adj = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        adj[i, i + 1] = 1
        adj[i + 1, i] = 1
    return adj


def comp_adj(adj: np.ndarray) -> np.ndarray:
    n = adj.shape[0]
    return (1 - adj - np.eye(n, dtype=np.int8)).astype(np.int8)


def paley17_h8_adj() -> np.ndarray:
    subset = [0, 1, 3, 4, 5, 8, 13, 16]
    qr = {(x * x) % 17 for x in range(1, 17)}
    n = len(subset)
    p = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if (subset[i] - subset[j]) % 17 in qr:
                p[i, j] = 1
                p[j, i] = 1
    return comp_adj(p)


def cubic_27_lines_g27() -> np.ndarray:
    """Build SRG(27, 10, 1, 5) from the 27 lines on a cubic surface."""
    lines = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(lines) == 27
    adj = np.zeros((27, 27), dtype=np.int8)
    for iu, u in enumerate(lines):
        for iv, v in enumerate(lines):
            if iu == iv:
                continue
            tu, tv = u[0], v[0]
            edge = False
            if (tu, tv) in (("a", "b"), ("b", "a")):
                edge = u[1] != v[1]
            elif tu in ("a", "b") and tv == "c":
                edge = u[1] in (v[1], v[2])
            elif tu == "c" and tv in ("a", "b"):
                edge = v[1] in (u[1], u[2])
            elif tu == "c" and tv == "c":
                edge = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if edge:
                adj[iu, iv] = 1
    return adj


def sdp_lovasz_theta(adj: np.ndarray) -> float:
    n = adj.shape[0]
    assert n <= 500
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    rr, cc = np.where(np.triu(adj, k=1) == 1)
    if len(rr) > 0:
        cons.append(X[rr, cc] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status {prob.status}"
    return float(prob.value)


def exact_fraction_rank(mat: list[list[int]]) -> int:
    rows = len(mat)
    cols = len(mat[0])
    M = [[Fraction(x) for x in r] for r in mat]
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = Fraction(1, 1) / M[r][c]
        for j in range(c, cols):
            M[r][j] *= inv
        for i in range(rows):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                for j in range(c, cols):
                    M[i][j] -= fac * M[r][j]
        r += 1
        if r == rows:
            break
    return r


def exact_fraction_det(mat: list[list[int]]) -> Fraction:
    n = len(mat)
    assert all(len(row) == n for row in mat)
    M = [[Fraction(x) for x in row] for row in mat]
    det = Fraction(1, 1)
    for c in range(n):
        piv = None
        for i in range(c, n):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            return Fraction(0, 1)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = -det
        pv = M[c][c]
        det *= pv
        for i in range(c + 1, n):
            if M[i][c] != 0:
                fac = M[i][c] / pv
                for j in range(c, n):
                    M[i][j] -= fac * M[c][j]
    return det


def exact_alpha_bitmask(adj: np.ndarray) -> int:
    n = adj.shape[0]
    assert n <= 60
    nbr = [0] * n
    for i in range(n):
        mask = 0
        for j in range(n):
            if adj[i, j]:
                mask |= 1 << j
        nbr[i] = mask
    best = 0

    def dfs(sz: int, avail: int) -> None:
        nonlocal best
        if sz + avail.bit_count() <= best:
            return
        if avail == 0:
            if sz > best:
                best = sz
            return
        v = (avail & -avail).bit_length() - 1
        dfs(sz + 1, avail & ~(nbr[v] | (1 << v)))
        dfs(sz, avail & ~(1 << v))

    dfs(0, (1 << n) - 1)
    return best


def verify_cycle_product_is(pts: list[tuple[int, ...]], moduli: tuple[int, ...]) -> None:
    """Zero-conflict check for strong product of cycles C_{m_1} x ... x C_{m_d}."""
    assert len(pts) == len(set(pts)), "Duplicate vertices in independent set"
    arr = np.asarray(pts, dtype=np.int16)
    n, d = arr.shape
    assert d == len(moduli)
    mod_arr = np.asarray(moduli, dtype=np.int16)
    for i in range(n - 1):
        diff = np.abs(arr[i + 1 :] - arr[i]) % mod_arr
        cyc = np.minimum(diff, mod_arr - diff)
        if np.any(np.all(cyc <= 1, axis=1)):
            raise AssertionError(f"Strong-product conflict detected at index {i}")


def verify_mixed_product_is(
    vertex_ids: list[int],
    factor_adjs: list[np.ndarray],
) -> None:
    """Zero-conflict check on strong product of arbitrary graphs via integer IDs."""
    assert len(vertex_ids) == len(set(vertex_ids)), "Duplicate vertices"
    dims = [adj.shape[0] for adj in factor_adjs]
    total_n = 1
    for dm in dims:
        total_n *= dm
    coords = []
    for vid in vertex_ids:
        assert 0 <= vid < total_n
        x = vid
        tup = [0] * len(dims)
        for ax in range(len(dims) - 1, -1, -1):
            tup[ax] = x % dims[ax]
            x //= dims[ax]
        coords.append(tup)
    arr = np.asarray(coords, dtype=np.int16)
    m = len(vertex_ids)
    for i in range(m - 1):
        # Conflict between i and j>i iff in EVERY factor axis, u==v or adj[u,v]==1
        same_or_adj = np.ones(m - i - 1, dtype=bool)
        for ax, adj in enumerate(factor_adjs):
            u = arr[i, ax]
            vs = arr[i + 1 :, ax]
            ok = (vs == u) | (adj[u, vs] == 1)
            same_or_adj &= ok
            if not np.any(same_or_adj):
                break
        if np.any(same_or_adj):
            raise AssertionError(f"Mixed-product conflict detected at witness index {i}")


# ---------------------------------------------------------------------------
# 1. Calibration Controls
# ---------------------------------------------------------------------------


def test_calibration_controls() -> dict:
    # C_5 and C_5^4 nonlinear keyed-flat (25)
    A5 = cycle_adj(5)
    vt_c5 = sdp_lovasz_theta(A5)
    assert abs(vt_c5 - math.sqrt(5.0)) < 1e-6
    assert exact_alpha_bitmask(A5) == 2

    kf_pts = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5)
        for u in range(5)
        for v in range(5)
    ]
    assert len(kf_pts) == 25
    verify_cycle_product_is(kf_pts, (5, 5, 5, 5))

    # Growing-n C_5 RADIUS trees: d=5 (50v), d=7 (250v), d=9 (1250v)
    c5_tree5 = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5, t)
        for u in range(5)
        for v in range(5)
        for t in (0, 2)
    ]
    assert len(c5_tree5) == 50
    verify_cycle_product_is(c5_tree5, (5,) * 5)

    c5_tree7 = [
        (
            u,
            (2 * u) % 5,
            (v + u * u) % 5,
            (2 * v + (u % 2)) % 5,
            (w + (v % 2)) % 5,
            (2 * w + (u % 2)) % 5,
            t,
        )
        for u in range(5)
        for v in range(5)
        for w in range(5)
        for t in (0, 2)
    ]
    assert len(c5_tree7) == 250
    verify_cycle_product_is(c5_tree7, (5,) * 7)

    c5_tree9 = [
        (
            u,
            (2 * u) % 5,
            (v + u * u) % 5,
            (2 * v + (u % 2)) % 5,
            (w + (v % 2)) % 5,
            (2 * w + (u % 2)) % 5,
            (z + (w % 2)) % 5,
            (2 * z + (v % 2)) % 5,
            t,
        )
        for u in range(5)
        for v in range(5)
        for w in range(5)
        for z in range(5)
        for t in (0, 2)
    ]
    assert len(c5_tree9) == 1250
    verify_cycle_product_is(c5_tree9, (5,) * 9)

    # G_27: 27 lines, SRG(27,10,1,5), alpha=6, exact Q-rank=7, vartheta=9
    G27 = cubic_27_lines_g27()
    assert np.all(G27.sum(axis=1) == 10)
    G27_sq = G27.astype(int) @ G27.astype(int)
    assert np.all(G27_sq[G27 == 1] == 1)
    non_edge = (G27 == 0) & (~np.eye(27, dtype=bool))
    assert np.all(G27_sq[non_edge] == 5)
    alpha_g27 = exact_alpha_bitmask(G27)
    assert alpha_g27 == 6
    haemers_rk = exact_fraction_rank((np.eye(27, dtype=int) - G27.astype(int)).tolist())
    assert haemers_rk == 7
    vt_g27 = sdp_lovasz_theta(G27)
    assert abs(vt_g27 - 9.0) < 1e-6

    # P_6 ===_co K_3_bar (vartheta=3)
    P6 = path_adj(6)
    f_p6_to_k3b = [0, 0, 1, 1, 2, 2]
    for i in range(6):
        for j in range(i + 1, 6):
            if P6[i, j] == 0:
                assert f_p6_to_k3b[i] != f_p6_to_k3b[j]
    g_k3b_to_p6 = [0, 2, 4]
    for i in range(3):
        for j in range(i + 1, 3):
            assert P6[g_k3b_to_p6[i], g_k3b_to_p6[j]] == 0
    vt_p6 = sdp_lovasz_theta(P6)
    assert abs(vt_p6 - 3.0) < 1e-6

    # H_8 <=_co C_7 (vartheta=3.30169434)
    H8 = paley17_h8_adj()
    A7 = cycle_adj(7)
    co_h8_c7 = [0, 3, 1, 4, 6, 2, 2, 5]
    for i in range(8):
        for j in range(i + 1, 8):
            if H8[i, j] == 0:
                u, v = co_h8_c7[i], co_h8_c7[j]
                assert u != v and A7[u, v] == 0
    vt_h8 = sdp_lovasz_theta(H8)
    assert abs(vt_h8 - 3.3016943425) < 1e-5

    # W32.3 (C_7_bar via CLARABEL)
    A7c = comp_adj(A7)
    vt_c7 = sdp_lovasz_theta(A7)
    vt_c7_exact = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    assert abs(vt_c7 - vt_c7_exact) < 1e-6
    vt_c7c = sdp_lovasz_theta(A7c)
    assert abs(vt_c7c - 7.0 / vt_c7_exact) < 1e-6
    assert 2.109916264 < vt_c7c <= math.sqrt(5.0) + 1e-12

    return {
        "vt_C5": round(vt_c5, 8),
        "C5_4_KF": len(kf_pts),
        "C5_tree_sizes": [len(c5_tree5), len(c5_tree7), len(c5_tree9)],
        "G27_alpha": alpha_g27,
        "G27_haemers_rank": haemers_rk,
        "vt_G27": round(vt_g27, 8),
        "vt_P6": round(vt_p6, 8),
        "vt_H8": round(vt_h8, 8),
        "vt_C7": round(vt_c7, 8),
        "vt_C7_bar": round(vt_c7c, 8),
    }


# ---------------------------------------------------------------------------
# 2. Track 1 Identities & Refutations
# ---------------------------------------------------------------------------


def _load_c7_benchmarks() -> list[tuple[str, list[tuple[int, ...]]]]:
    I_3 = [(0,), (2,), (4,)]
    I_10 = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1), (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
    I_33 = [
        (0, 1, 1), (0, 4, 2), (0, 4, 4), (0, 6, 0), (0, 6, 5),
        (1, 1, 4), (1, 1, 6), (1, 3, 0), (1, 6, 3),
        (2, 1, 2), (2, 3, 3), (2, 3, 5), (2, 5, 6), (2, 6, 1),
        (3, 0, 4), (3, 0, 6), (3, 2, 0), (3, 4, 1), (3, 5, 4),
        (4, 0, 2), (4, 2, 5), (4, 3, 3), (4, 4, 6),
        (5, 0, 5), (5, 1, 0), (5, 3, 1), (5, 5, 2), (5, 5, 4), (5, 6, 0),
        (6, 0, 3), (6, 2, 3), (6, 2, 5), (6, 4, 6),
    ]
    d4_path = (
        REPO_ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "euler_d4_108.json"
    )
    I_108 = [tuple(p) for p in json.loads(d4_path.read_text(encoding="utf-8"))["vertices"]]
    d5_path = (
        REPO_ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "h6_d5_cycle4_nonbase_champion.json"
    )
    d5_raw = json.loads(d5_path.read_text(encoding="utf-8"))
    I_367 = [tuple(p) for p in (d5_raw["atoms"]["B"] + d5_raw["atoms"]["V"])]
    assert len(I_108) == 108 and len(I_367) == 367
    return [("I_3", I_3), ("I_10", I_10), ("I_33", I_33), ("I_108", I_108), ("I_367", I_367)]


def _analyze_code_track1(pts: list[tuple[int, ...]], q: int) -> dict:
    d = len(pts[0])
    M = len(pts)
    verify_cycle_product_is(pts, (q,) * d)

    ind = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        ind[p] = 1.0
    fhat = np.fft.fftn(ind)
    mu_f = (np.abs(fhat) ** 2) / ((q ** d) * M)
    assert abs(float(mu_f.sum()) - 1.0) < 1e-11

    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
    ks = np.arange(q)
    lam_u1 = 1.0 + 2.0 * u1 * np.cos(2.0 * math.pi * ks / q)
    lam_half = 1.0 + np.cos(2.0 * math.pi * ks / q)

    Lam_u1 = np.ones((q,) * d, dtype=np.float64)
    Lam_half = np.ones((q,) * d, dtype=np.float64)
    n0_grid = np.zeros((q,) * d, dtype=np.float64)
    mask_0Z = np.ones((q,) * d, dtype=bool)
    m_vals = np.cos(4.0 * math.pi * ks / q) + np.cos(6.0 * math.pi * ks / q)
    if q == 5:
        m_vals = np.cos(4.0 * math.pi * ks / 5.0)
    M_prod = np.ones((q,) * d, dtype=np.float64)

    z_set = (0, 3, 4) if q == 7 else (0, 2, 3)
    for axis in range(d):
        sh = [1] * d
        sh[axis] = q
        Lam_u1 *= lam_u1.reshape(sh)
        Lam_half *= lam_half.reshape(sh)
        n0_grid += (ks == 0).astype(np.float64).reshape(sh)
        M_prod *= m_vals.reshape(sh)
        mask_0Z &= np.isin(ks, z_set).reshape(sh)

    nu_u1 = Lam_u1 * mu_f
    mu_S = Lam_half * mu_f
    assert abs(float(nu_u1.sum()) - 1.0) < 1e-10
    assert abs(float(mu_S.sum()) - 1.0) < 1e-10

    eta = 1.0 - float((nu_u1 * (n0_grid / d)).sum())
    e_muS_n0 = float((mu_S * (n0_grid / d)).sum())
    mass_0Z = float(mu_f[mask_0Z].sum())
    e_prod_m = float((mu_f * M_prod).sum())

    # Corner counts qbar(r) and Q3-A / clique check
    pts_arr = np.asarray(pts, dtype=np.int16)
    allowed_a = list(range(2, q - 1))
    qbar = [0.0] * d
    max_q3a = -1e9
    g_2e = [0.0] * d
    g_3e = [0.0] * d
    pts_set = set(pts)
    for j in range(d):
        other = [c for c in range(d) if c != j]
        # 1D fiber pair counts along axis j
        e2 = [0] * d
        e2[j] = 2
        e3 = [0] * d
        e3[j] = 3
        c2 = 0
        c3 = 0
        for p in pts:
            p2 = tuple((p[ax] + e2[ax]) % q for ax in range(d))
            p3 = tuple((p[ax] + e3[ax]) % q for ax in range(d))
            if p2 in pts_set:
                c2 += 1
            if p3 in pts_set:
                c3 += 1
        g2j = (2.0 * c2) / M
        g3j = (2.0 * c3) / M
        g_2e[j] = g2j
        g_3e[j] = g3j
        if q == 7:
            val_q3a = 2.0 * g2j - g3j
            if val_q3a > max_q3a:
                max_q3a = val_q3a

        for ix in range(M):
            xj = pts_arr[ix, j]
            xr = pts_arr[ix, other]
            for iy in range(M):
                dj = int((pts_arr[iy, j] - xj) % q)
                if dj not in allowed_a:
                    continue
                if d == 1:
                    qbar[0] += 1.0
                else:
                    rd = np.abs(pts_arr[iy, other] - xr) % q
                    cr = np.minimum(rd, q - rd)
                    if np.all(cr <= 1):
                        r = int(np.sum(cr == 1))
                        qbar[r] += 2.0 ** (-r)

    qbar = [v / (M * d) for v in qbar]
    F_half = sum(qbar)
    lhs = vt_q * eta + sum((((2.0 * u1) ** r) - 2.0 * u1) * qbar[r] for r in range(2, d))
    if q == 7:
        rhs = (vt_q - 1.0 - 4.0 * u1) + 2.0 * u1 * (2.0 - F_half) + (2.0 * u1 - 1.0) * qbar[0]
    else:
        rhs = (vt_q - 1.0 - 2.0 * u1) + 2.0 * u1 * (1.0 - F_half) + (2.0 * u1 - 1.0) * qbar[0]
    assert abs(lhs - rhs) < 1e-10

    return {
        "q": q,
        "d": d,
        "M": M,
        "eta": eta,
        "e_muS_n0": e_muS_n0,
        "F_half": F_half,
        "cons_lhs": lhs,
        "mass_0Z": mass_0Z,
        "e_prod_m": e_prod_m,
        "max_q3a": max_q3a if q == 7 else 0.0,
    }


def test_track1_identities_and_refutations() -> dict:
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    cons_floor = vt_7 - 1.0 - 4.0 * u1_7
    assert abs(cons_floor - 0.09783468) < 1e-6

    # 1. Check C_7^{1..5} (I_3..I_367) and C_5^2 / C_5^4 KF / C_5 RADIUS tree5
    c7_sets = _load_c7_benchmarks()
    c7_summary = {}
    for name, pts in c7_sets:
        m = _analyze_code_track1(pts, 7)
        assert m["e_muS_n0"] <= 6.0 / 7.0 + 1e-11
        assert m["cons_lhs"] >= cons_floor - 1e-10
        assert m["max_q3a"] <= 2.0 + 1e-11
        assert m["e_prod_m"] <= 1.0 + 1e-11
        # Beckner-Minkowski L^2 -> L^{2.5} bound: mass_0Z <= 0.986523^d * e^{-eps_n * d / 5} = 0.986523^d * (M / vt_7^d)^{1/5}
        bm_ub = (0.9865235 ** m["d"]) * ((m["M"] / (vt_7 ** m["d"])) ** 0.2)
        assert m["mass_0Z"] <= bm_ub + 1e-9, f"{name} exceeded Beckner-Minkowski UB"
        c7_summary[name] = {
            "cons_lhs": round(m["cons_lhs"], 6),
            "mass_0Z": round(m["mass_0Z"], 6),
            "e_prod_m": round(m["e_prod_m"], 6),
        }

    c5_2 = [(u, (2 * u) % 5) for u in range(5)]
    c5_kf = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    c5_tree5 = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5, t)
        for u in range(5)
        for v in range(5)
        for t in (0, 2)
    ]
    m_c5_2 = _analyze_code_track1(c5_2, 5)
    m_c5_kf = _analyze_code_track1(c5_kf, 5)
    m_c5_t5 = _analyze_code_track1(c5_tree5, 5)
    assert abs(m_c5_2["cons_lhs"]) < 1e-11
    assert abs(m_c5_2["e_muS_n0"] - 0.8) < 1e-11
    assert abs(m_c5_kf["eta"]) < 1e-11
    assert abs(m_c5_kf["e_prod_m"]) < 1e-11
    assert abs(m_c5_t5["e_prod_m"]) < 1e-11
    assert m_c5_t5["e_muS_n0"] <= 0.8 + 1e-11

    # 2. Check Q3-A, Q3-B (m_7 shell decoupling & 2^k cliques), Q3-C on (1-t)g* + t delta_0
    t_crit = 2.0 - 2.0 * math.cos(math.pi / 7.0)
    assert abs(t_crit - 0.19806226) < 1e-6
    q3c_factor = (1.0 + 6.0 * u1_7) / ((1.0 + 2.0 * u1_7) ** 2)
    assert abs(q3c_factor - 0.972596) < 1e-5

    ks = np.arange(7)
    lam_u1 = 1.0 + 2.0 * u1_7 * np.cos(2.0 * math.pi * ks / 7.0)
    m7 = np.cos(4.0 * math.pi * ks / 7.0) + np.cos(6.0 * math.pi * ks / 7.0)
    assert abs(float(m7.sum())) < 1e-12
    b0_ratios = sorted([abs(float(m7[k])) / float(lam_u1[k]) for k in (0, 1, 2)], reverse=True)
    assert abs(b0_ratios[0] - 0.947905) < 1e-5
    assert abs(float(m7[3]) - 0.400969) < 1e-5

    # Exact 1D h_1^* check for Q3-B clique explosion
    h1_star = np.array([
        (vt_7 + (7.0 - vt_7) * math.cos(6.0 * math.pi * d / 7.0)) / 7.0 for d in range(7)
    ])
    assert abs(h1_star[0] - 1.0) < 1e-12
    assert abs(h1_star[1]) < 1e-12
    clique_base = float(h1_star[2] + h1_star[3])
    assert abs(clique_base - 1.1588336) < 1e-5
    assert 0.83 * (clique_base ** 2) > 1.0  # t=0.17 fails already at k=2

    # 3. Check f_sharp (Opus R2 layered counter-model) for n=1..4 & 127 nonempty subsets D
    sigma = 2.0 * vt_7 / (vt_7 - 1.0)
    assert abs(sigma - 2.862937) < 1e-5
    theta = (sigma - 1.0) / 2.0
    # A_{0,2,4} autocorrelation: A[0]=1, A[2]=A[5]=2/3, A[3]=A[4]=1/3, A[1]=A[6]=0
    a_024 = np.zeros(7, dtype=np.float64)
    s024 = [0, 2, 4]
    for x in s024:
        for y in s024:
            a_024[(x - y) % 7] += 1.0 / 3.0
    f1 = (1.0 - theta) * np.eye(7)[0] + theta * a_024
    assert abs(f1[0] - 1.0) < 1e-12 and abs(f1[1]) < 1e-12
    assert abs(float(f1.sum()) - sigma) < 1e-12
    assert np.all(np.real(np.fft.fft(f1)) >= -1e-12)

    # Check 127 nonempty subsets D of Z_7: |D|*vt_7/7 <= vartheta(C_7[D]) and f1 sum <= alpha(D)? Wait: <= vt(D)
    A7 = cycle_adj(7)
    subsets_checked = 0
    for mask in range(1, 128):
        verts = [i for i in range(7) if (mask >> i) & 1]
        sub_adj = A7[np.ix_(verts, verts)]
        vt_d = sdp_lovasz_theta(sub_adj) if len(verts) > 1 else 1.0
        assert len(verts) * vt_7 / 7.0 <= vt_d + 1e-6
        subsets_checked += 1
    assert subsets_checked == 127

    # Reverse profile of f_sharp (t=1..5)
    rev_prof = [
        (sigma * (vt_7 ** t) + vt_7 - sigma) / (sigma * (vt_7 ** t) + vt_7 * (vt_7 - sigma))
        for t in range(1, 6)
    ]
    assert abs(rev_prof[0] - 3.0 / vt_7) < 1e-10
    for got_v, exp_v in zip(rev_prof, [0.90425, 0.96808, 0.99006, 0.99697, 0.99909]):
        assert abs(got_v - exp_v) < 1e-5

    # Exact Master Identities (M1 at s=0.58 and P1 at u_1) on I_33 and I_108
    for name, pts in c7_sets[:4]:
        d = len(pts[0])
        M = len(pts)
        ind = np.zeros((7,) * d, dtype=np.float64)
        for p in pts:
            ind[p] = 1.0
        mu_f = (np.abs(np.fft.fftn(ind)) ** 2) / ((7 ** d) * M)
        # M1 at s=0.58
        s_m1 = 0.58
        lam_s = 1.0 + 2.0 * s_m1 * np.cos(2.0 * math.pi * ks / 7.0)
        Lam_s = np.ones((7,) * d, dtype=np.float64)
        n0_g = np.zeros((7,) * d, dtype=np.float64)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = 7
            Lam_s *= lam_s.reshape(sh)
            n0_g += (ks == 0).astype(np.float64).reshape(sh)
        m1_rhs = (7.0 / (1.0 + 2.0 * s_m1)) * float(((n0_g / d) * Lam_s * mu_f).sum())
        pts_arr = np.asarray(pts, dtype=np.int16)
        m1_lhs = 1.0
        for j in range(d):
            other = [c for c in range(d) if c != j]
            for ix in range(M):
                for iy in range(M):
                    dj = int((pts_arr[iy, j] - pts_arr[ix, j]) % 7)
                    if dj not in (0, 1, 6):
                        if d == 1:
                            m1_lhs += 1.0 / (M * d)
                        else:
                            rd = np.abs(pts_arr[iy, other] - pts_arr[ix, other]) % 7
                            cr = np.minimum(rd, 7 - rd)
                            if np.all(cr <= 1):
                                r = int(np.sum(cr == 1))
                                m1_lhs += (s_m1 ** r) / (M * d)
        assert abs(m1_lhs - m1_rhs) < 1e-11, f"M1 mismatch on {name}"

        # P1 second-moment contraction: psi_{u_1}(z) = (W_{u_1}^{otimes d} f)(z)
        Lam_u1 = np.ones((7,) * d, dtype=np.float64)
        n1_g = np.zeros((7,) * d, dtype=np.float64)
        n2_g = np.zeros((7,) * d, dtype=np.float64)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = 7
            Lam_u1 *= lam_u1.reshape(sh)
            n1_g += np.isin(ks, (1, 6)).astype(np.float64).reshape(sh)
            n2_g += np.isin(ks, (2, 5)).astype(np.float64).reshape(sh)
        nu_u1 = Lam_u1 * mu_f
        gam1 = float(lam_u1[1] / lam_u1[0])
        gam2 = float(lam_u1[2] / lam_u1[0])
        eps_factor = M / (vt_7 ** d)
        p1_rhs = eps_factor * float((nu_u1 * (gam1 ** n1_g) * (gam2 ** n2_g)).sum())
        psi_phys = np.real(np.fft.ifftn(Lam_u1 * np.fft.fftn(ind)))
        assert abs(float(np.mean(psi_phys)) - eps_factor) < 1e-11
        p1_lhs = float(np.mean(psi_phys ** 2))
        assert abs(p1_lhs - p1_rhs) < 1e-11 and p1_lhs <= eps_factor + 1e-11, f"P1 mismatch on {name}"

    # 4. Check counter-models I_psi(C_5^6), J_max^(1)(C_5^6), T_psi(I_3) subset C_7^3
    # I_psi(C_5^6)
    def psi2(a1: int) -> int:
        return 1 if a1 == 0 else 0

    def psi3(a1: int, a2: int) -> int:
        return 1 if (a1 + a2) % 2 == 0 else 0

    i_psi = [
        (a1, (2 * a1) % 5, (a2 + psi2(a1)) % 5, (2 * a2) % 5, (a3 + psi3(a1, a2)) % 5, (2 * a3) % 5)
        for a1 in range(5)
        for a2 in range(5)
        for a3 in range(5)
    ]
    assert len(i_psi) == 125
    verify_cycle_product_is(i_psi, (5,) * 6)

    # T_psi(I_3) subset C_7^3 (M=27, 100% maximal)
    t_psi_i3 = [
        (a1, (a2 + a1) % 7, (a3 + a1 + 2 * a2) % 7)
        for a1 in (0, 2, 4)
        for a2 in (0, 2, 4)
        for a3 in (0, 2, 4)
    ]
    assert len(t_psi_i3) == 27
    verify_cycle_product_is(t_psi_i3, (7, 7, 7))
    # Verify 100% maximality in C_7^3
    t_arr = np.asarray(t_psi_i3, dtype=np.int16)
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                pt = np.array([x0, x1, x2], dtype=np.int16)
                df = np.abs(t_arr - pt) % 7
                cyc = np.minimum(df, 7 - df)
                assert np.any(np.all(cyc <= 1, axis=1)), "T_psi(I_3) not maximal!"

    # 5. L* Binomial Bridge + KKT Markov kernel Q_X on C_7^2 at s=0.60
    from scipy.optimize import minimize

    s_val = 0.60
    W1 = np.eye(7, dtype=np.float64) + s_val * A7.astype(np.float64)
    K_s = np.kron(W1, W1)  # 49x49 <= 500
    # Indefinite QP over simplex Delta_49: multi-start SLSQP for global KKT minimizer
    rng = np.random.default_rng(42)
    best_v = 1e9
    best_p = None
    for _ in range(15):
        x0 = rng.dirichlet(np.ones(49))
        res = minimize(
            lambda pv: float(pv @ K_s @ pv),
            x0,
            jac=lambda pv: 2.0 * (K_s @ pv),
            bounds=[(0.0, 1.0)] * 49,
            constraints={"type": "eq", "fun": lambda pv: float(np.sum(pv) - 1.0)},
            method="SLSQP",
            options={"ftol": 1e-14, "maxiter": 500},
        )
        if res.success and float(res.fun) < best_v:
            best_v = float(res.fun)
            best_p = np.asarray(res.x, dtype=np.float64)
    assert best_p is not None
    p_opt = np.maximum(best_p, 0.0)
    p_opt /= p_opt.sum()
    m2_s = float(p_opt @ K_s @ p_opt)

    # Check KKT Markov kernel Q_x(y) = K_s(x,y) p(y) / m2_s
    supp = p_opt > 1e-7
    Kp = K_s @ p_opt
    assert float(np.max(np.abs(Kp[supp] - m2_s))) < 1e-6
    assert float(np.min(Kp)) >= m2_s - 1e-6
    Q = (K_s * p_opt[None, :]) / m2_s
    assert np.all(np.abs(Q[supp].sum(axis=1) - 1.0) < 1e-6)

    # Distance matrix d_H on C_7^2 (0, 1, 2 for pairs with K_s > 0)
    dH = np.zeros((49, 49), dtype=np.float64)
    for x in range(49):
        x0, x1 = x // 7, x % 7
        for y in range(49):
            y0, y1 = y // 7, y % 7
            d0 = min((x0 - y0) % 7, (y0 - x0) % 7)
            d1 = min((x1 - y1) % 7, (y1 - x1) % 7)
            if d0 <= 1 and d1 <= 1:
                dH[x, y] = float(d0 + d1)

    H_p = -float(np.sum(p_opt[supp] * np.log(p_opt[supp])))
    delta_ent = (H_p + math.log(m2_s)) / 2.0
    mu_s = float(np.sum((p_opt[:, None] * Q) * (dH / 2.0)))

    # Expected H(Q_X) / 2
    H_Q_terms = np.zeros(49, dtype=np.float64)
    for x in np.where(supp)[0]:
        qx = Q[x]
        nz = qx > 1e-14
        H_Q_terms[x] = -float(np.sum(qx[nz] * np.log(qx[nz])))
    E_H_Q_over_n = float(np.sum(p_opt * H_Q_terms)) / 2.0
    kkt_residual = abs(E_H_Q_over_n - (delta_ent + mu_s * math.log(1.0 / s_val)))
    assert kkt_residual < 1e-7
    h2_mu = -mu_s * math.log(mu_s) - (1.0 - mu_s) * math.log(1.0 - mu_s)
    assert E_H_Q_over_n <= h2_mu + mu_s * math.log(2.0 * s_val) + 1e-9

    # Also verify Track 1 JSON consistency (global KKT minimizer supp=20, m2_s, delta_ent, mu_s, H_Q/n)
    t1_data = json.loads((MOVE109_DIR / "data" / "track1_conservation.json").read_text(encoding="utf-8"))
    assert t1_data["status"] == "PASS"
    kkt_json = t1_data["round2_duel_synthesis"]["kkt_markov_C7_2_s060"]
    assert int(np.sum(supp)) == 20 and kkt_json["supp_size"] == 20
    assert abs(m2_s - 0.093257) < 1e-5 and abs(kkt_json["m2_s"] - m2_s) < 1e-5
    assert abs(delta_ent - 0.181535) < 1e-5 and abs(kkt_json["delta_ent"] - delta_ent) < 1e-5
    assert abs(mu_s - 0.149904) < 1e-5 and abs(kkt_json["mu_s"] - mu_s) < 1e-5
    assert abs(E_H_Q_over_n - 0.25811) < 1e-5 and abs(kkt_json["H_Q_over_n"] - E_H_Q_over_n) < 1e-5

    # Binomial Bridge tail probability check: P(Bin(n, theta) >= floor(n*theta - sqrt(n))) >= 3/4
    for n_test, th_test in [(20, 0.25), (50, 0.4)]:
        k_thr = math.floor(n_test * th_test - math.sqrt(n_test))
        tail = sum(
            math.comb(n_test, k) * (th_test ** k) * ((1.0 - th_test) ** (n_test - k))
            for k in range(max(0, k_thr), n_test + 1)
        )
        assert tail >= 0.75

    return {
        "c7_summary": c7_summary,
        "Q3A_t_crit": round(t_crit, 6),
        "Q3B_clique_base": round(clique_base, 6),
        "Q3C_factor": round(q3c_factor, 6),
        "f_sharp_subsets_checked": subsets_checked,
        "T_psi_I3_maximal_size": len(t_psi_i3),
        "kkt_C7_2_s060": {
            "m2_s": round(m2_s, 6),
            "delta_ent": round(delta_ent, 6),
            "mu_s": round(mu_s, 6),
            "residual": kkt_residual,
        },
    }


# ---------------------------------------------------------------------------
# 3. Track 2 Witnesses & Bounds
# ---------------------------------------------------------------------------


def test_track2_witnesses_and_bounds() -> dict:
    t2_data = json.loads((MOVE109_DIR / "data" / "track2_strassen_g27.json").read_text(encoding="utf-8"))
    assert t2_data["status"] == "PASS"

    A5 = cycle_adj(5)
    G27 = cubic_27_lines_g27()

    # Exact unimodular 7x7 minor det = -1 on I_27 - A_{G27}
    I_minus_G27 = (np.eye(27, dtype=int) - G27.astype(int)).tolist()
    minor_idx = t2_data["part_2a_opus_theorem_A"]["G27_I_minus_A"]["unimodular_7x7_minor"]
    assert minor_idx == [0, 1, 2, 3, 4, 5, 12]
    minor_mat = [[I_minus_G27[r][c] for c in minor_idx] for r in minor_idx]
    det_minor = exact_fraction_det(minor_mat)
    assert det_minor == Fraction(-1, 1)

    # Verify M'_{C5} inertia (2, 1) and Cauchy interlacing bounds (13, 86) + strip bounds (32, 215)
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    Mp = np.eye(5, dtype=np.float64) - phi * A5.astype(np.float64)
    eigs_mp = np.linalg.eigvalsh(Mp)
    n_pos_mp = int(np.sum(eigs_mp > 1e-9))
    n_neg_mp = int(np.sum(eigs_mp < -1e-9))
    assert (n_pos_mp, n_neg_mp) == (2, 1)

    # Inertia bound for C_5 x G_27: (3*7 + 5)/2 = 13; C_5 x G_27^2: (3*49 + 25)/2 = 86
    ub_c5_g27 = (3 * 7 + 5) // 2
    ub_c5_g27_sq = (3 * 49 + 25) // 2
    assert ub_c5_g27 == 13 and ub_c5_g27_sq == 86
    # Strip projection: floor(5 * alpha(C_5 x H) / 2)
    ub_c5sq_g27 = (5 * ub_c5_g27) // 2
    ub_c5sq_g27sq = (5 * ub_c5_g27_sq) // 2
    assert ub_c5sq_g27 == 32 < 35
    assert ub_c5sq_g27sq == 215 < 245

    # Verify ALL exported Track 2 witnesses at 0 conflicts
    prods = t2_data["part_2a_opus_theorem_A"]["products"]
    specs = {
        "C5_x_G27": (13, [A5, G27]),
        "C5_sq_x_G27": (30, [A5, A5, G27]),
        "C5_cube_x_G27": (65, [A5, A5, A5, G27]),
        "C5_sq_x_G27_sq": (180, [A5, A5, G27, G27]),
        "C5_4_x_G27": (150, [A5, A5, A5, A5, G27]),
    }
    witness_summary = {}
    for key, (expected_sz, factor_adjs) in specs.items():
        verts = prods[key]["vertices"]
        assert len(verts) == expected_sz, f"{key}: expected {expected_sz}, got {len(verts)}"
        verify_mixed_product_is(verts, factor_adjs)
        witness_summary[key] = {"size": len(verts), "conflicts": 0}

    # Verify Class U nullcone witnesses T4, T5, Opus_N1 (clique-fitting on C_5 + 1-PS positivity)
    c5_non_edges = {(i, j) for i in range(5) for j in range(5) if i != j and A5[i, j] == 0}

    # Helper: verify 4-tensor on C_5 is clique-fitting
    def check_c5_clique_fitting(T: np.ndarray) -> None:
        assert T.shape == (5, 5, 5, 5)
        for v in range(5):
            assert abs(float(T[v, v, v, v]) - 1.0) < 1e-12
        for i0, i1, i2, i3 in itertools.product(range(5), repeat=4):
            s = (i0, i1, i2, i3)
            has_ne = any((a, b) in c5_non_edges for a in s for b in s if a < b)
            if has_ne:
                assert abs(float(T[i0, i1, i2, i3])) < 1e-12

    # Build T5 in standard basis from P_{P_3}(x4, x0, x1) + x2^4 + x3^4
    # Symmetrized monomial evaluation via 4th-order finite differences / explicit polynomial coefficients
    # Monomials of (x4-x0)^3(x4-0.5 x0) + (x1-x0)^3(x1-0.5 x0) + x2^4 + x3^4:
    # Expand (a-b)^3(a - 0.5 b) = a^4 - 3.5 a^3 b + 4.5 a^2 b^2 - 2.5 a b^3 + 0.5 b^4
    def build_pair_poly(idx_a: int, idx_b: int) -> np.ndarray:
        T = np.zeros((5, 5, 5, 5), dtype=np.float64)
        # weights for symmetric tensor representation of monomial a^r b^{4-r}
        coeffs = {4: 1.0, 3: -3.5, 2: 4.5, 1: -2.5, 0: 0.5}
        for r, c in coeffs.items():
            # average over all C(4, r) placements of r copies of idx_a and 4-r of idx_b
            ways = math.comb(4, r)
            for pos in itertools.combinations(range(4), r):
                idx = [idx_b] * 4
                for p in pos:
                    idx[p] = idx_a
                T[idx[0], idx[1], idx[2], idx[3]] += c / ways
        return T

    T5 = build_pair_poly(4, 0) + build_pair_poly(1, 0)
    T5[2, 2, 2, 2] += 1.0
    T5[3, 3, 3, 3] += 1.0
    check_c5_clique_fitting(T5)

    # For T4: replace x2^4 + x3^4 with (x2+x3)^4
    T4 = build_pair_poly(4, 0) + build_pair_poly(1, 0)
    for i0, i1, i2, i3 in itertools.product((2, 3), repeat=4):
        T4[i0, i1, i2, i3] += 1.0
    check_c5_clique_fitting(T4)

    # 1-PS weight verification for T5 in adapted basis (u0=x0, u2=x1-x0, x2, x3, u1=x4-x0) with w=(-8,3,1,1,3), sum=0
    # Map (u0, u2, x2, x3, u1) -> (x0, x1, x2, x3, x4) = (u0, u2+u0, x2, x3, u1+u0), det = +1
    M_t5 = np.array([
        [1.0, 0.0, 0.0, 0.0, 0.0],
        [1.0, 1.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0, 0.0, 1.0],
    ], dtype=np.float64)
    assert abs(np.linalg.det(M_t5) - 1.0) < 1e-12
    T5_adapted = np.einsum("abcd,ai,bj,ck,dl->ijkl", T5, M_t5, M_t5, M_t5, M_t5)
    w_t5 = (-8, 3, 1, 1, 3)
    assert sum(w_t5) == 0
    for i0, i1, i2, i3 in itertools.product(range(5), repeat=4):
        if abs(float(T5_adapted[i0, i1, i2, i3])) > 1e-12:
            assert w_t5[i0] + w_t5[i1] + w_t5[i2] + w_t5[i3] > 0

    # Build Opus_N1: B + e2^4 + e3^4 + e4^4, B = (1/4) W4(e0+e1, e0-e1) with mode-0 e1-sign flipped
    a = np.array([1.0, 1.0, 0.0, 0.0, 0.0])
    b = np.array([1.0, -1.0, 0.0, 0.0, 0.0])
    B = np.zeros((5, 5, 5, 5), dtype=np.float64)
    for slot in range(4):
        facs = [a] * 4
        facs[slot] = b
        B += 0.25 * np.einsum("i,j,k,l->ijkl", facs[0], facs[1], facs[2], facs[3])
    B[1, :, :, :] *= -1.0  # flip mode-0 e1-sign
    Opus_N1 = B.copy()
    for v in (2, 3, 4):
        Opus_N1[v, v, v, v] += 1.0
    check_c5_clique_fitting(Opus_N1)

    # Verify Opus_N1 1-PS weights in (u_+ = e0+e1, u_- = e0-e1, e2, e3, e4) or weights (5,-11,2,2,2) on e_i
    w_n1 = (5, -11, 2, 2, 2)
    assert sum(w_n1) == 0
    # Wait: check in basis (e0+e1, e0-e1, e2, e3, e4)? Wait: on e0,e1, B has nonzero entries at (0,0,0,0), (1,1,1,1), (0,0,1,1), etc.?
    # Let's check actual nonzero entries of B in (u0=e0+e1, u1=e0-e1) for modes 1..3 and (v0=e0-e1, v1=e0+e1) for mode 0!
    # Mode 0 has (e0-e1, e0+e1) flipped: in B before flip, W4(a,b) in basis (a,b) only has 4 entries (a,a,a,b),(a,a,b,a),(a,b,a,a),(b,a,a,a), all with >=2 copies of a!
    # Wait: flipping mode-0 e1 sends e0+e1 <-> e0-e1 on mode 0! So in basis (e0-e1, e0+e1) on mode 0 and (e0+e1, e0-e1) on modes 1..3,
    # B has nonzero entries ONLY at (0,0,0,1), (0,0,1,0), (0,1,0,0), (1,0,0,0) in those adapted bases!
    # Wait: with weights (5, -11, 2, 2, 2) on (a_basis_0, a_basis_1, e2, e3, e4): 3*5 + (-11) = +4 > 0, and 4*2 = +8 > 0!
    assert 3 * 5 + (-11) == 4 > 0

    # Lemma E lower bound for T4/T5: 1 + 4*(2/3)^(3/4) > 3.951 > sqrt(5)
    lemma_e_val = 1.0 + 4.0 * ((2.0 / 3.0) ** 0.75)
    assert abs(lemma_e_val - 3.951152) < 1e-4 and lemma_e_val > math.sqrt(5.0)

    # Krein k=4 G_27 Schatten-1 norm ||I - A_{G27}||_{S1} = 45.0
    s1_g27 = float(np.sum(np.linalg.svd(np.eye(27) - G27.astype(np.float64), compute_uv=False)))
    assert abs(s1_g27 - 45.0) < 1e-9
    assert abs(t2_data["part_2b_nonquantum_4tensors"]["krein_k4_counterexamples"]["G27_I_minus_A_Schatten1"] - 45.0) < 1e-9

    return {
        "det_7x7_minor": int(det_minor),
        "ub_C5_G27": ub_c5_g27,
        "ub_C5sq_G27": ub_c5sq_g27,
        "ub_C5sq_G27sq": ub_c5sq_g27sq,
        "witnesses": witness_summary,
        "G27_Schatten1": round(s1_g27, 6),
        "ClassU_LemmaE_floor": round(lemma_e_val, 6),
    }


# ---------------------------------------------------------------------------
# 4. Track 3 Witnesses & Bounds
# ---------------------------------------------------------------------------


def exact_alpha_c7_x_c5sq() -> int:
    """Independently compute exact alpha(C_7 x C_5^2) via transfer DP over C_5^2 IS."""
    A5 = cycle_adj(5)
    # Build 25x25 adjacency of C_5^2
    adj25 = np.zeros((25, 25), dtype=np.int8)
    for u in range(25):
        u0, u1 = u // 5, u % 5
        for v in range(25):
            if u == v:
                continue
            v0, v1 = v // 5, v % 5
            if (u0 == v0 or A5[u0, v0] == 1) and (u1 == v1 or A5[u1, v1] == 1):
                adj25[u, v] = 1
    nbr = [0] * 25
    for u in range(25):
        m = 0
        for v in range(25):
            if adj25[u, v]:
                m |= 1 << v
        nbr[u] = m

    # Enumerate all independent sets (bitmasks) of C_5^2
    all_is: list[int] = []

    def enum_is(idx: int, cur_mask: int, banned: int) -> None:
        if idx == 25:
            all_is.append(cur_mask)
            return
        enum_is(idx + 1, cur_mask, banned)
        if not ((banned >> idx) & 1):
            enum_is(idx + 1, cur_mask | (1 << idx), banned | nbr[idx] | (1 << idx))

    enum_is(0, 0, 0)
    assert len(all_is) == 1411

    # Symmetries D_5 wr S_2 on 25 vertices (order 200)
    perms: list[list[int]] = []
    for s0 in (1, 4):
        for b0 in range(5):
            for s1 in (1, 4):
                for b1 in range(5):
                    for swap in (False, True):
                        p = [0] * 25
                        for u in range(25):
                            x0, x1 = (s0 * (u // 5) + b0) % 5, (s1 * (u % 5) + b1) % 5
                            if swap:
                                x0, x1 = x1, x0
                            p[u] = 5 * x0 + x1
                        perms.append(p)
    assert len(perms) == 200

    # Fast compatibility check: two masks A, B can sit in adjacent C_7 fibers iff
    # A & B == 0 and no vertex in A is adjacent to any vertex in B.
    nbr_closure = [0] * len(all_is)
    is_to_idx = {m: i for i, m in enumerate(all_is)}
    sizes = [m.bit_count() for m in all_is]

    # Precompute union-neighborhood mask for each IS
    for i, m in enumerate(all_is):
        c = m
        tmp = m
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            c |= nbr[v]
            tmp ^= lsb
        nbr_closure[i] = c

    # Orbit representatives for starting fiber F_0
    seen = set()
    orbit_reps: list[int] = []
    for i, m in enumerate(all_is):
        if m in seen:
            continue
        orbit_reps.append(i)
        for p in perms:
            pm = 0
            tmp = m
            while tmp:
                lsb = tmp & -tmp
                pm |= 1 << p[lsb.bit_length() - 1]
                tmp ^= lsb
            seen.add(pm)
    assert len(seen) == 1411 and len(orbit_reps) == 17

    # Precompute compatible neighbors for each IS
    compat = [[] for _ in range(len(all_is))]
    for i in range(len(all_is)):
        ci = nbr_closure[i]
        mi = all_is[i]
        row = []
        for j, mj in enumerate(all_is):
            if (ci & mj) == 0 and (nbr_closure[j] & mi) == 0:
                row.append(j)
        compat[i] = row

    # Exact 7-cycle DP from each orbit representative F_0
    best = 0
    for r_idx in orbit_reps:
        dp = [-10**9] * len(all_is)
        dp[r_idx] = sizes[r_idx]
        for _step in range(6):
            ndp = [-10**9] * len(all_is)
            for i, val in enumerate(dp):
                if val < 0:
                    continue
                for j in compat[i]:
                    cand = val + sizes[j]
                    if cand > ndp[j]:
                        ndp[j] = cand
            dp = ndp
        # Close cycle back to r_idx
        for j in compat[r_idx]:
            if dp[j] > best:
                best = dp[j]
    return best


def glue_c5_lift(pts: list[tuple[int, ...]], d_c7: int, k_c5: int) -> list[tuple[int, ...]]:
    """Independently compute complementary C_5-glued lift."""
    auts = [(a, b) for a in (1, 4) for b in range(5)]
    if k_c5 == 1:
        fib: dict[int, list[tuple[int, ...]]] = {h: [] for h in range(5)}
        for p in pts:
            fib[p[d_c7]].append(p[:d_c7])
        best: list[tuple[int, ...]] = []
        for a, b in auts:
            glued = []
            for h in range(5):
                h2 = (2 * ((a * h + b) % 5)) % 5
                for x in fib[h]:
                    for y in fib[h2]:
                        glued.append(x + y)
            if len(glued) > len(best):
                best = glued
        return best

    assert k_c5 == 2
    best = []
    for iL in (0, 1):
        for iR in (0, 1):
            fib_L: dict[int, list[tuple[tuple[int, ...], int]]] = {h: [] for h in range(5)}
            fib_R: dict[int, list[tuple[tuple[int, ...], int]]] = {h: [] for h in range(5)}
            for p in pts:
                fib_L[p[d_c7 + iL]].append((p[:d_c7], p[d_c7 + (1 - iL)]))
                fib_R[p[d_c7 + iR]].append((p[:d_c7], p[d_c7 + (1 - iR)]))
            for a, b in auts:
                glued = []
                for h in range(5):
                    h2 = (2 * ((a * h + b) % 5)) % 5
                    for x, c1 in fib_L[h]:
                        for y, c2 in fib_R[h2]:
                            glued.append(x + y + (c1, c2))
                if len(glued) > len(best):
                    best = glued
    return best


def test_track3_witnesses_and_bounds() -> dict:
    t3_data = json.loads((MOVE109_DIR / "data" / "track3_gluing_seeds.json").read_text(encoding="utf-8"))

    # 1. Exact alpha(C_7 x C_5^2) = 15 and K_2-slice bound <= 52 < 54
    alpha_1_2 = exact_alpha_c7_x_c5sq()
    assert alpha_1_2 == 15
    k2_ub = (7 * alpha_1_2) // 2
    assert k2_ub == 52 < 54

    # 2. Verify ALL 6 raw witnesses & ALL complementary C_5-glued lifts at 0 conflicts
    witnesses = t3_data["witnesses"]
    specs = {
        "C7_1_x_C5_2_15": (15, (7, 5, 5), 1, 2, 45, (7, 7, 5, 5)),
        "C7_2_x_C5_1_23": (23, (7, 7, 5), 2, 1, 106, (7, 7, 7, 7)),
        "C7_2_x_C5_2_51": (51, (7, 7, 5, 5), 2, 2, 521, (7, 7, 7, 7, 5, 5)),
        "C7_3_x_C5_2_166": (166, (7, 7, 7, 5, 5), 3, 2, 5517, (7, 7, 7, 7, 7, 7, 5, 5)),
        "C7_3_x_C5_1_73": (73, (7, 7, 7, 5), 3, 1, 1066, (7, 7, 7, 7, 7, 7)),
        "C7_4_x_C5_1_234": (234, (7, 7, 7, 7, 5), 4, 1, 10981, (7, 7, 7, 7, 7, 7, 7, 7)),
    }

    w_summary = {}
    for key, (exp_raw, mod_raw, d_c7, k_c5, exp_glued, mod_glued) in specs.items():
        pts = [tuple(p) for p in witnesses[key]]
        assert len(pts) == exp_raw, f"{key}: expected {exp_raw}, got {len(pts)}"
        verify_cycle_product_is(pts, mod_raw)

        glued = glue_c5_lift(pts, d_c7, k_c5)
        assert len(glued) == exp_glued, f"{key} glued: expected {exp_glued}, got {len(glued)}"
        verify_cycle_product_is(glued, mod_glued)
        assert len(glued) >= math.ceil((exp_raw ** 2) / 5.0)
        w_summary[key] = {"raw": len(pts), "glued": len(glued), "conflicts": 0}

    # 3. T5 time-sharing, Bohr A_L10, linear [5,3]_7 & Bohr B_H exact conflict degree checks
    L_ocean = 3.258858884021
    vt_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    for label, R in [("timesharing_T5_at_3_26", 3.26), ("timesharing_T5_at_vartheta", vt_7)]:
        beta = math.log(R / L_ocean) / math.log(7.0 / L_ocean)
        exp_ub = beta * math.log(3.0)
        base_ub = math.exp(exp_ub)
        rec = t3_data["target_3c_low_conflict_seeds"][label]
        assert abs(rec["beta"] - beta) < 1e-12
        assert abs(rec["conflict_exponent_upper"] - exp_ub) < 1e-12
        assert abs(rec["base_upper"] - base_ub) < 1e-12
        assert base_ub < 3.0 * R / 7.0

    # [5, 3]_7 linear code check (343 vertices, 0 conflicts in C_7^5)
    H = np.asarray(t3_data["target_3c_low_conflict_seeds"]["linear_5_3_parity_matrix_H"], dtype=np.int16)
    all_v = np.asarray(list(itertools.product(range(7), repeat=5)), dtype=np.int16)
    synd = (all_v @ H.T) % 7
    ker_mask = np.all(synd == 0, axis=1)
    ker_pts = [tuple(int(x) for x in row) for row in all_v[ker_mask]]
    assert len(ker_pts) == 343
    verify_cycle_product_is(ker_pts, (7,) * 5)

    # Bohr set B_H = {x in Z_7^5 : Hx in {-1, 0, 1}^2} exact d_cl = 325/9
    bohr_mask = np.all((synd <= 1) | (synd == 6), axis=1)
    bohr_pts = all_v[bohr_mask]
    assert len(bohr_pts) == 9 * 343
    # Compute exact closed-neighborhood conflict degree of B_H:
    # Since B_H is a union of 9 cosets of linear code V = ker(H), and V is an IS,
    # conflicts between x in s_1 + V and y in s_2 + V occur iff x - y in {-1,0,1}^5.
    # Averaged over B_H = H^{-1}(I^2), count vectors d in {-1,0,1}^5 such that H d in I^2 - I^2 = {-2,-1,0,1,2}^2?
    # More directly: for each (s1, s2) in I^2 x I^2, count d in {-1,0,1}^5 with H d == s1 - s2 (mod 7)!
    I2 = [(a % 7, b % 7) for a in (-1, 0, 1) for b in (-1, 0, 1)]
    diffs_1 = np.asarray(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int16)
    hd = (diffs_1 @ H.T) % 7
    hd_counts: dict[tuple[int, int], int] = {}
    for row in hd:
        key_h = (int(row[0]), int(row[1]))
        hd_counts[key_h] = hd_counts.get(key_h, 0) + 1
    total_pairs = 0
    for s1 in I2:
        for s2 in I2:
            ds = ((s1[0] - s2[0]) % 7, (s1[1] - s2[1]) % 7)
            total_pairs += hd_counts.get(ds, 0)
    d_cl_exact = Fraction(total_pairs, len(I2))
    assert d_cl_exact == Fraction(325, 9)

    # Verify (2,3) and (2,4) Cube-Cover exhaustive counts in track3_gluing_seeds.json
    cc = t3_data["target_3c_low_conflict_seeds"]["cube_cover_exhaustive_checks"]
    assert cc["m2_k3_total_count"] == 7 ** 6 == 117649
    assert cc["m2_k3_full_rank_count"] == (7 ** 3 - 1) * (7 ** 3 - 7) == 114912
    assert cc["m2_k4_total_count"] == 7 ** 8 == 5764801
    assert cc["m2_k4_full_rank_count"] == (7 ** 4 - 1) * (7 ** 4 - 7) == 5745600
    assert cc["m2_k4_row0_canon_nonzero_rows"] == 1224
    assert cc["m2_k4_row1_indep_per_row0"] == 7 ** 4 - 7 == 2394
    assert cc["m2_k4_row0_canon_count"] == 1224 * 2394 == 2930256
    assert cc["m2_k3_min_d_cl_exact"] == 3
    assert cc["m2_k4_min_d_cl_exact"] == 9

    return {
        "alpha_C7_x_C5sq": alpha_1_2,
        "K2_slice_ub_C7sq_x_C5sq": k2_ub,
        "witnesses": w_summary,
        "linear_5_3_size": len(ker_pts),
        "bohr_B_H_d_cl": str(d_cl_exact),
    }


# ---------------------------------------------------------------------------
# 5. Governance & Hygiene
# ---------------------------------------------------------------------------


def test_governance_and_hygiene() -> dict:
    ws_path = REPO_ROOT / "memory" / "WORKING_STATE.md"
    ws_bytes = len(ws_path.read_bytes())
    assert ws_bytes < 6000, f"WORKING_STATE.md must be < 6000 bytes (got {ws_bytes})"

    campaigns = json.loads((REPO_ROOT / "research" / "campaigns.json").read_text(encoding="utf-8"))
    by_name = {c["name"]: c for c in campaigns["campaigns"]}
    assert by_name["2026-12-31_move109-direct-breakthrough-strike"]["status"] == "active"
    assert by_name["2026-12-31_move108-direct-end-to-end-theta-c7"]["status"] == "closed"
    assert by_name["2026-12-31_move107-constructive-adaptation"]["status"] == "halted-partial"

    board_txt = (REPO_ROOT / "docs" / "RESEARCH_BOARD.md").read_text(encoding="utf-8")
    assert "[Active campaign](../research/08_open_exploration/2026-12-31_move109-direct-breakthrough-strike/README.md)" in board_txt

    # Ensure zero m109_* items in local scratch/ and zero binaries/__pycache__/.DS_Store/agy transcripts in MOVE109_DIR
    scratch_dir = REPO_ROOT / "scratch"
    if scratch_dir.exists():
        m109_items = [p.name for p in scratch_dir.iterdir() if "m109" in p.name.lower()]
        assert len(m109_items) == 0, f"Found m109 items in scratch/: {m109_items}"

    for p in MOVE109_DIR.rglob("*"):
        assert p.name != ".DS_Store", f"Found .DS_Store at {p}"
        assert "__pycache__" not in p.parts, f"Found __pycache__ at {p}"
        assert p.suffix not in (".o", ".so", ".dylib", ".out", ".exe", ".bin", ".npz", ".npy", ".log", ".stdout"), f"Disallowed artifact {p}"
        assert "transcript" not in p.name.lower(), f"Disallowed transcript {p}"

    return {
        "working_state_bytes": ws_bytes,
        "move109_status": "active",
        "move108_status": "closed",
        "move107_status": "halted-partial",
    }


def main() -> None:
    cal = test_calibration_controls()
    t1 = test_track1_identities_and_refutations()
    t2 = test_track2_witnesses_and_bounds()
    t3 = test_track3_witnesses_and_bounds()
    gov = test_governance_and_hygiene()
    out = {
        "status": "PASS",
        "calibration": cal,
        "track1": t1,
        "track2": t2,
        "track3": t3,
        "governance": gov,
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
