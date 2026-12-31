#!/usr/bin/env python3
"""Independent Gate 1 black-box acceptance suite for Move 108.

Shares ZERO code with checks/check_trackA_spectrum.py,
checks/check_trackB_actual_set.py, checks/check_trackC_constructions.py,
or scripts/calibration_suite.py.

Constraints enforced:
  - Single-threaded (OMP/OPENBLAS/VECLIB/MKL/NUMEXPR=1), no multiprocessing
  - Dense float64 matrices strictly N <= 500
  - No sympy, no ortools
  - Clean under `python3 -B -W error`
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[4]
MOVE108_DIR = REPO_ROOT / "research" / "08_open_exploration" / "2026-12-31_move108-direct-end-to-end-theta-c7"
MOVE107_DIR = REPO_ROOT / "research" / "08_open_exploration" / "2026-12-31_move107-constructive-adaptation"


def cyclic_graph_adj(q: int) -> np.ndarray:
    adj = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        adj[i, (i + 1) % q] = 1
        adj[i, (i - 1) % q] = 1
    return adj


def path_graph_adj(n: int) -> np.ndarray:
    adj = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        adj[i, i + 1] = 1
        adj[i + 1, i] = 1
    return adj


def complement_adj(adj: np.ndarray) -> np.ndarray:
    n = adj.shape[0]
    return (1 - adj - np.eye(n, dtype=np.int8)).astype(np.int8)


def paley17_subcomplement_h8() -> np.ndarray:
    subset = [0, 1, 3, 4, 5, 8, 13, 16]
    qr = {(x * x) % 17 for x in range(1, 17)}
    n = len(subset)
    paley = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if (subset[i] - subset[j]) % 17 in qr:
                paley[i, j] = 1
                paley[j, i] = 1
    return complement_adj(paley)


def schlafli_complement_g27() -> np.ndarray:
    """Construct SRG(27, 10, 1, 5) directly from the 27 lines on a cubic surface."""
    lines = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(lines) == 27
    adj = np.zeros((27, 27), dtype=np.int8)
    for idx_u, u in enumerate(lines):
        for idx_v, v in enumerate(lines):
            if idx_u == idx_v:
                continue
            tu, tv = u[0], v[0]
            hit = False
            if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
                hit = u[1] != v[1]
            elif tu in ("a", "b") and tv == "c":
                hit = u[1] in (v[1], v[2])
            elif tu == "c" and tv in ("a", "b"):
                hit = v[1] in (u[1], u[2])
            elif tu == "c" and tv == "c":
                hit = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if hit:
                adj[idx_u, idx_v] = 1
    return adj


def primal_lovasz_theta(adj: np.ndarray) -> float:
    n = adj.shape[0]
    assert n <= 500
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    rows, cols = np.where(np.triu(adj, k=1) == 1)
    if len(rows) > 0:
        cons.append(X[rows, cols] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status {prob.status}"
    return float(prob.value)


def exact_fraction_rank(mat: list[list[int]]) -> int:
    """Exact rank over Q via Fraction Gaussian elimination."""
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


def exact_alpha_small(adj: np.ndarray) -> int:
    """Exact independence number via bitmask branch-and-bound for N <= 60."""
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

    def dfs(cur_size: int, avail: int) -> None:
        nonlocal best
        if cur_size + avail.bit_count() <= best:
            return
        if avail == 0:
            if cur_size > best:
                best = cur_size
            return
        v = (avail & -avail).bit_length() - 1
        # Branch 1: include v
        dfs(cur_size + 1, avail & ~(nbr[v] | (1 << v)))
        # Branch 2: exclude v
        dfs(cur_size, avail & ~(1 << v))

    dfs(0, (1 << n) - 1)
    return best


def verify_strong_product_is(pts: list[tuple[int, ...]], moduli: tuple[int, ...]) -> None:
    """Exact zero-conflict verifier for strong product of cycles C_{m_1} x ... x C_{m_d}."""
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


def test_calibration_benchmarks() -> dict:
    # 1. C_5 & C_5^4 KF
    A5 = cyclic_graph_adj(5)
    vt_c5 = primal_lovasz_theta(A5)
    assert abs(vt_c5 - math.sqrt(5.0)) < 1e-6, f"vartheta(C_5) mismatch: {vt_c5}"
    assert exact_alpha_small(A5) == 2

    kf_pts = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5)
        for u in range(5)
        for v in range(5)
    ]
    assert len(kf_pts) == 25
    verify_strong_product_is(kf_pts, (5, 5, 5, 5))

    # 2. G_27: SRG(27, 10, 1, 5), N(0) = 5 K_2, alpha=6, Haemers rank=7, vartheta=9
    G27 = schlafli_complement_g27()
    degs = G27.sum(axis=1)
    assert np.all(degs == 10)
    G27_sq = G27.astype(int) @ G27.astype(int)
    assert np.all(G27_sq[G27 == 1] == 1)
    non_adj = (G27 == 0) & (~np.eye(27, dtype=bool))
    assert np.all(G27_sq[non_adj] == 5)

    n0 = np.where(G27[0] == 1)[0]
    assert len(n0) == 10
    sub_n0 = G27[np.ix_(n0, n0)]
    assert np.all(sub_n0.sum(axis=1) == 1), "N(0) in G_27 must be 5 K_2"

    alpha_g27 = exact_alpha_small(G27)
    assert alpha_g27 == 6, f"Expected alpha(G_27)=6, got {alpha_g27}"
    I_minus_G27 = (np.eye(27, dtype=int) - G27.astype(int)).tolist()
    haemers_rk = exact_fraction_rank(I_minus_G27)
    assert haemers_rk == 7, f"Expected exact Haemers rank 7, got {haemers_rk}"
    vt_g27 = primal_lovasz_theta(G27)
    assert abs(vt_g27 - 9.0) < 1e-6, f"vartheta(G_27) mismatch: {vt_g27}"

    # 3. P_6 ===_co K_3_bar
    P6 = path_graph_adj(6)
    f_p6_to_k3bar = [0, 0, 1, 1, 2, 2]
    for i in range(6):
        for j in range(i + 1, 6):
            if P6[i, j] == 0:
                assert f_p6_to_k3bar[i] != f_p6_to_k3bar[j]
    g_k3bar_to_p6 = [0, 2, 4]
    for i in range(3):
        for j in range(i + 1, 3):
            u, v = g_k3bar_to_p6[i], g_k3bar_to_p6[j]
            assert u != v and P6[u, v] == 0
    vt_p6 = primal_lovasz_theta(P6)
    assert abs(vt_p6 - 3.0) < 1e-6, f"vartheta(P_6) mismatch: {vt_p6}"

    # 4. H_8 <=_co C_7
    H8 = paley17_subcomplement_h8()
    A7 = cyclic_graph_adj(7)
    co_map = [0, 3, 1, 4, 6, 2, 2, 5]
    for i in range(8):
        for j in range(i + 1, 8):
            if H8[i, j] == 0:
                u, v = co_map[i], co_map[j]
                assert u != v and A7[u, v] == 0, f"H_8 <=_co C_7 failed at {(i, j)}"
    vt_h8 = primal_lovasz_theta(H8)
    assert abs(vt_h8 - 3.3016943425) < 1e-5, f"vartheta(H_8) mismatch: {vt_h8}"

    # 5. W32.3 Window
    A7c = complement_adj(A7)
    vt_c7 = primal_lovasz_theta(A7)
    vt_c7_exact = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    assert abs(vt_c7 - vt_c7_exact) < 1e-6
    vt_c7c = primal_lovasz_theta(A7c)
    assert abs(vt_c7c - 7.0 / vt_c7_exact) < 1e-6
    assert 2.109916264 < vt_c7c <= math.sqrt(5.0) + 1e-12

    return {
        "vt_C5": round(vt_c5, 8),
        "C5_4_KF_size": len(kf_pts),
        "G27_alpha": alpha_g27,
        "G27_haemers_rank": haemers_rk,
        "vt_G27": round(vt_g27, 8),
        "vt_P6": round(vt_p6, 8),
        "vt_H8": round(vt_h8, 8),
        "vt_C7": round(vt_c7, 8),
        "vt_C7_bar": round(vt_c7c, 8),
    }


def compute_trackb_metrics(pts: list[tuple[int, ...]], q: int) -> dict:
    """Compute Cube-Face Packing & Spectral-vs-Corner Conservation Law independently."""
    d = len(pts[0])
    M = len(pts)
    verify_strong_product_is(pts, (q,) * d)

    ind = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        ind[p] = 1.0
    fhat = np.fft.fftn(ind)
    mu_f = (np.abs(fhat) ** 2) / ((q ** d) * M)
    assert abs(float(mu_f.sum()) - 1.0) < 1e-11

    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))

    # 1D eigenvalues lambda_k(u) = 1 + 2 u cos(2*pi*k/q)
    ks = np.arange(q)
    lam_half = 1.0 + np.cos(2.0 * math.pi * ks / q)
    lam_u1 = 1.0 + 2.0 * u1 * np.cos(2.0 * math.pi * ks / q)

    Lam_half = np.ones((q,) * d, dtype=np.float64)
    Lam_u1 = np.ones((q,) * d, dtype=np.float64)
    n0_grid = np.zeros((q,) * d, dtype=np.float64)
    for axis in range(d):
        shape = [1] * d
        shape[axis] = q
        Lam_half *= lam_half.reshape(shape)
        Lam_u1 *= lam_u1.reshape(shape)
        is_zero = (ks == 0).astype(np.float64).reshape(shape)
        n0_grid += is_zero

    mu_S = Lam_half * mu_f
    nu_u1 = Lam_u1 * mu_f
    assert abs(float(mu_S.sum()) - 1.0) < 1e-10
    assert abs(float(nu_u1.sum()) - 1.0) < 1e-10

    e_muS_n0 = float((mu_S * (n0_grid / d)).sum())
    eta = 1.0 - float((nu_u1 * (n0_grid / d)).sum())

    # Combinatorial corner counting for qbar(r)
    pts_arr = np.asarray(pts, dtype=np.int16)
    allowed_a = list(range(2, q - 1))  # {2,3,...,q-2} = {+-2, +-3} for q=7, {+-2} for q=5
    qbar = [0.0] * d
    for j in range(d):
        other_cols = [c for c in range(d) if c != j]
        for idx_x in range(M):
            x_j = pts_arr[idx_x, j]
            x_rest = pts_arr[idx_x, other_cols]
            for idx_y in range(M):
                diff_j = int((pts_arr[idx_y, j] - x_j) % q)
                if diff_j not in allowed_a:
                    continue
                if d == 1:
                    qbar[0] += 1.0
                else:
                    rest_diff = np.abs(pts_arr[idx_y, other_cols] - x_rest) % q
                    cyc_rest = np.minimum(rest_diff, q - rest_diff)
                    if np.all(cyc_rest <= 1):
                        r = int(np.sum(cyc_rest == 1))
                        qbar[r] += 2.0 ** (-r)
    qbar = [val / (M * d) for val in qbar]
    F_half = sum(qbar)
    lhs = vt_q * eta + sum((((2.0 * u1) ** r) - 2.0 * u1) * qbar[r] for r in range(2, d))
    if q == 7:
        rhs = (vt_q - 1.0 - 4.0 * u1) + 2.0 * u1 * (2.0 - F_half) + (2.0 * u1 - 1.0) * qbar[0]
    else:
        rhs = (vt_q - 1.0 - 2.0 * u1) + 2.0 * u1 * (1.0 - F_half) + (2.0 * u1 - 1.0) * qbar[0]

    assert abs(lhs - rhs) < 1e-10, f"Conservation identity mismatch: lhs={lhs}, rhs={rhs}"

    return {
        "q": q,
        "d": d,
        "M": M,
        "E_muS_n0_per_d": e_muS_n0,
        "eta": eta,
        "F_half": F_half,
        "qbar": qbar,
        "conservation_lhs": lhs,
    }


def test_trackb_identities() -> dict:
    # Canonical C_7 independent sets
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
    champ_path = (
        REPO_ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "h6_d5_cycle4_nonbase_champion.json"
    )
    champ = json.loads(champ_path.read_text(encoding="utf-8"))
    I_367 = [tuple(p) for p in (champ["atoms"]["B"] + champ["atoms"]["V"])]
    assert len(I_367) == 367

    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    cons_floor_7 = vt_7 - 1.0 - 4.0 * u1_7  # 0.09783468...
    assert abs(cons_floor_7 - 0.09783468) < 1e-6

    # Lovasz 2-point fake mu* value on C_7
    fake_muS_n0 = 2.0 * vt_7 / 7.0
    assert fake_muS_n0 > 6.0 / 7.0 + 0.09

    c7_results = {}
    for name, pts in [("I_3", I_3), ("I_10", I_10), ("I_33", I_33), ("I_367", I_367)]:
        m = compute_trackb_metrics(pts, 7)
        assert m["E_muS_n0_per_d"] <= 6.0 / 7.0 + 1e-11, f"{name} exceeded 6/7"
        assert m["F_half"] <= 2.0 + 1e-11, f"{name} F_half > 2"
        assert m["conservation_lhs"] >= cons_floor_7 - 1e-10, f"{name} conservation below floor"
        c7_results[name] = {
            "E_muS_n0_per_d": round(m["E_muS_n0_per_d"], 6),
            "conservation_lhs": round(m["conservation_lhs"], 6),
        }

    # C_5^2, C_5^4 KF, and C_5 RADIUS translated tree (d=5, M=50)
    c5_2 = [(u, (2 * u) % 5) for u in range(5)]
    c5_4_kf = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    c5_tree5 = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5, t)
        for u in range(5)
        for v in range(5)
        for t in (0, 2)
    ]
    assert len(c5_tree5) == 50

    u1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    vt_5 = math.sqrt(5.0)
    assert abs(vt_5 - 1.0 - 2.0 * u1_5) < 1e-12

    m_c5_2 = compute_trackb_metrics(c5_2, 5)
    m_c5_kf = compute_trackb_metrics(c5_4_kf, 5)
    m_c5_tree = compute_trackb_metrics(c5_tree5, 5)

    assert abs(m_c5_2["E_muS_n0_per_d"] - 0.8) < 1e-10
    assert abs(m_c5_2["conservation_lhs"]) < 1e-10
    assert m_c5_kf["E_muS_n0_per_d"] <= 0.8 + 1e-10
    assert abs(m_c5_kf["eta"]) < 1e-10
    assert m_c5_tree["E_muS_n0_per_d"] <= 0.8 + 1e-10
    assert m_c5_tree["conservation_lhs"] >= -1e-10

    return {
        "c7_results": c7_results,
        "C5_2_E_muS_n0": round(m_c5_2["E_muS_n0_per_d"], 6),
        "C5_2_conservation": round(m_c5_2["conservation_lhs"], 10),
        "C5_4_KF_E_muS_n0": round(m_c5_kf["E_muS_n0_per_d"], 6),
        "C5_4_KF_eta": round(m_c5_kf["eta"], 10),
        "C5_tree5_E_muS_n0": round(m_c5_tree["E_muS_n0_per_d"], 6),
    }


def glue_c5_witnesses(pts: list[tuple[int, ...]], d_c7: int, k_c5: int) -> list[tuple[int, ...]]:
    """Independently perform Lemma C3.1 / Theorem C3.2 complementary C5 gluing."""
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


def test_trackc_witnesses() -> dict:
    data = json.loads((MOVE108_DIR / "data" / "trackC_constructions.json").read_text(encoding="utf-8"))
    witnesses = data["c3_gluing_and_covering_towers"]["witnesses"]

    specs = {
        "C7_2_x_C5_1": (23, (7, 7, 5), 2, 1, 106, (7, 7, 7, 7)),
        "C7_2_x_C5_2": (51, (7, 7, 5, 5), 2, 2, 521, (7, 7, 7, 7, 5, 5)),
        "C7_3_x_C5_1": (70, (7, 7, 7, 5), 3, 1, None, None),
        "C7_3_x_C5_2": (166, (7, 7, 7, 5, 5), 3, 2, 5517, (7, 7, 7, 7, 7, 7, 5, 5)),
    }

    out = {}
    for key, (expected_len, moduli, d_c7, k_c5, glued_len, glued_moduli) in specs.items():
        pts = [tuple(p) for p in witnesses[key]]
        assert len(pts) == expected_len, f"{key}: expected {expected_len}, got {len(pts)}"
        verify_strong_product_is(pts, moduli)
        entry = {"raw_size": len(pts), "raw_conflicts": 0}
        if glued_len is not None and glued_moduli is not None:
            glued = glue_c5_witnesses(pts, d_c7, k_c5)
            assert len(glued) == glued_len, f"{key} glued expected {glued_len}, got {len(glued)}"
            verify_strong_product_is(glued, glued_moduli)
            entry["glued_size"] = len(glued)
            entry["glued_conflicts"] = 0
        out[key] = entry
    return out


def test_repo_governance() -> dict:
    ws_path = REPO_ROOT / "memory" / "WORKING_STATE.md"
    ws_bytes = ws_path.stat().st_size
    assert ws_bytes < 6144, f"WORKING_STATE.md exceeds 6 KB ({ws_bytes} bytes)"

    m107_readme = (MOVE107_DIR / "README.md").read_text(encoding="utf-8")
    assert "halted-partial" in m107_readme, "Move 107 README missing halted-partial"
    assert (MOVE107_DIR / "checks" / "check_track1_b56_hn.py").is_file()
    assert (MOVE107_DIR / "checks" / "check_track3_s3_heisenberg.py").is_file()

    campaigns = json.loads((REPO_ROOT / "research" / "campaigns.json").read_text(encoding="utf-8"))
    by_name = {c["name"]: c for c in campaigns["campaigns"]}
    assert by_name["2026-12-31_move107-constructive-adaptation"]["status"] == "halted-partial"
    assert by_name["2026-12-31_move108-direct-end-to-end-theta-c7"]["status"] == "active"

    data_a = json.loads((MOVE108_DIR / "data" / "trackA_spectrum.json").read_text(encoding="utf-8"))
    data_b = json.loads((MOVE108_DIR / "data" / "trackB_actual_set.json").read_text(encoding="utf-8"))
    assert data_a["status"] == "PASS"
    assert data_b["status"] == "PASS"

    return {
        "working_state_bytes": ws_bytes,
        "move107_status": "halted-partial",
        "move108_status": "active",
    }


def test_round2_regressions() -> dict:
    # Regression 1: Track A 2-point mixture g_mix = (1-t)g* + t delta_0 (t=0.17)
    theta_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    t = 0.17
    eta_fake = t * (1.0 - 1.0 / theta_7)
    theta_eta_fake = theta_7 * eta_fake
    assert abs(eta_fake - 0.11875918) < 1e-7
    assert abs(theta_eta_fake - t * (theta_7 - 1.0)) < 1e-12
    assert abs(theta_eta_fake - 0.39400343) < 1e-7
    wrong_eta = t * (1.0 - theta_7 / 7.0)
    assert abs(eta_fake - wrong_eta) > 0.02

    data_a = json.loads((MOVE108_DIR / "data" / "trackA_spectrum.json").read_text(encoding="utf-8"))
    tb_cp = data_a["trackB_cross_pollination_checks"]
    assert abs(tb_cp["fake_2pt_eta"] - eta_fake) < 1e-6
    assert abs(tb_cp["fake_2pt_theta_eta"] - theta_eta_fake) < 1e-6

    # Regression 2: Track C overlap-1 de Bruijn A={0,2,4}^2 & witnesses C7_2_IS_10, C7_3_IS_33, prod_230, prod_759
    debruijn_A = [(u, v) for u in (0, 2, 4) for v in (0, 2, 4)]
    assert len(debruijn_A) == 9
    verify_strong_product_is(debruijn_A, (7, 7))
    T_A = np.zeros((7, 7), dtype=np.float64)
    for u, v in debruijn_A:
        T_A[u, v] = 1.0
    max_row_sum = int(T_A.sum(axis=1).max())
    assert max_row_sum == 3
    rho_TA = float(np.max(np.abs(np.linalg.eigvals(T_A))))
    assert abs(rho_TA - 3.0) < 1e-10

    data_c = json.loads((MOVE108_DIR / "data" / "trackC_constructions.json").read_text(encoding="utf-8"))
    assert abs(data_c["c1_torus_and_mackey"]["overlap1_debruijn_example_A_024_sq_rho"] - 3.0) < 1e-10
    witnesses = data_c["c3_gluing_and_covering_towers"]["witnesses"]

    w_c7_2_c5 = [tuple(p) for p in witnesses["C7_2_x_C5_1"]]
    w_is10 = [tuple(p) for p in witnesses["C7_2_IS_10"]]
    w_is33 = [tuple(p) for p in witnesses["C7_3_IS_33"]]
    assert len(w_is10) == 10
    assert len(w_is33) == 33
    verify_strong_product_is(w_is10, (7, 7))
    verify_strong_product_is(w_is33, (7, 7, 7))

    prod_230 = [a + b for a in w_c7_2_c5 for b in w_is10]
    assert len(prod_230) == 230
    verify_strong_product_is(prod_230, (7, 7, 5, 7, 7))

    prod_759 = [a + b for a in w_c7_2_c5 for b in w_is33]
    assert len(prod_759) == 759
    verify_strong_product_is(prod_759, (7, 7, 5, 7, 7, 7))

    return {
        "fake_2pt_eta": round(eta_fake, 8),
        "fake_2pt_theta_eta": round(theta_eta_fake, 8),
        "debruijn_A_size": len(debruijn_A),
        "debruijn_max_row_sum": max_row_sum,
        "debruijn_rho": round(rho_TA, 8),
        "C7_2_IS_10_size": len(w_is10),
        "C7_3_IS_33_size": len(w_is33),
        "prod_230_size": len(prod_230),
        "prod_759_size": len(prod_759),
    }


def main() -> None:
    cal = test_calibration_benchmarks()
    tb = test_trackb_identities()
    tc = test_trackc_witnesses()
    gov = test_repo_governance()
    reg = test_round2_regressions()
    report = {
        "status": "PASS",
        "calibration": cal,
        "trackB": tb,
        "trackC": tc,
        "governance": gov,
        "regressions": reg,
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
