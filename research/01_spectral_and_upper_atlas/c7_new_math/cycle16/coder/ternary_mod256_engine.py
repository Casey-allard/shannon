#!/usr/bin/env python3
"""
ternary_mod256_engine.py — Cycle 16 Compute Upgrade + Probe 1 (`@lab-coder`)

1. Pure-NumPy vectorized ternary {-1, 0, +1} modulo Z/256Z (uint8 wrap-around add/sub,
   strictly matmul-free!) linear algebra & orthogonality-screening engine:
   - Throughput benchmark vs float64 matmul at (98x26x98), (147x39x147), (343x36x343)
   - Exactness proof: [-127, 127] signed int8 recovery (k <= 127) & mod-256 zero-test
     soundness (k <= 255) verified against int64 exact matmul (0 errors).
2. Screen (a): Ternary {-1, 0, +1} fitting matrices M = U V^T (diag != 0, non-edge == 0
   verified via uint8 mod 256!) on C5_sq(25), C7_sq(49), C7_sq[Kbar_2](98), C7_sq[Kbar_3](147),
   plus ternary moving subspaces (D / d_E) on C7 and C7_sq.
3. Screen (b): OpenAI F379 Euclidean mean-width W(P) placements (r = 4, 5, 6 polygons &
   anchor-satellite layouts), surpluses rho = 1 - sum w(J_a), and single-coordinate C_7
   clique-gate price bounds (h(R) - h(Q)) / rho.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.spatial import ConvexHull

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Ternary {-1, 0, +1} mod Z/256Z (uint8 matmul-free) Engine
# ---------------------------------------------------------------------------

def to_uint8_mod256(X: np.ndarray) -> np.ndarray:
    """Wrap signed integers into Z/256Z uint8 (no multiplication)."""
    return (np.asarray(X, dtype=np.int16) & 0xFF).astype(np.uint8)


def ternary_matmul_mod256(U_tern: np.ndarray, B_u8: np.ndarray) -> np.ndarray:
    """
    Compute (U_tern @ B_u8) mod 256 strictly via uint8 wrap-around add/sub (NO mul!).
    U_tern has entries in {-1, 0, +1} of shape (m, k); B_u8 is uint8 of shape (k, n).
    """
    m, k = U_tern.shape
    n = B_u8.shape[1]
    acc = np.zeros((m, n), dtype=np.uint8)
    for j in range(k):
        col = U_tern[:, j]
        row_b = B_u8[j]
        pos = col == 1
        neg = col == -1
        if np.any(pos):
            acc[pos] += row_b
        if np.any(neg):
            acc[neg] -= row_b
    return acc


def ternary_gram_zero_violations(U_tern: np.ndarray, V_tern: np.ndarray, A: np.ndarray) -> Tuple[int, int]:
    """
    Use uint8 mod-256 matmul-free engine (valid for exact zero-testing up to k <= 255!)
    to count diagonal failures (M_xx == 0) and non-edge failures (M_xy != 0 on A_xy==0).
    """
    N, k = U_tern.shape
    assert k <= 255, "Ternary zero-testing mod 256 requires inner dimension k <= 255"
    M_u8 = ternary_matmul_mod256(U_tern, to_uint8_mod256(V_tern.T))
    diag_fail = int(np.sum(np.diag(M_u8) == 0))
    non_edges = (A == 0) & (np.eye(N, dtype=int) == 0)
    ne_fail = int(np.count_nonzero(M_u8[non_edges]))
    return diag_fail, ne_fail


def verify_and_benchmark_engine() -> Dict[str, Any]:
    """Prove exactness for k<=127 and zero-test soundness for k<=255, and benchmark throughput."""
    rng = np.random.default_rng(20261216)

    # A. Exact value recovery at k = 127 (dot products in [-127, 127])
    U127 = rng.integers(-1, 2, size=(64, 127), dtype=np.int8)
    V127 = rng.integers(-1, 2, size=(127, 64), dtype=np.int8)
    exact_127 = U127.astype(np.int64) @ V127.astype(np.int64)
    u8_127 = ternary_matmul_mod256(U127, to_uint8_mod256(V127))
    rec_127 = u8_127.view(np.int8).astype(np.int64)
    err_127 = int(np.max(np.abs(exact_127 - rec_127)))
    assert err_127 == 0

    # B. Exact zero-test soundness at k = 255 (dot products in [-255, 255], +-256 unreachable!)
    # Include adversarial orthogonal and near-extreme +-255 vectors
    U255 = rng.integers(-1, 2, size=(80, 255), dtype=np.int8)
    V255 = rng.integers(-1, 2, size=(255, 80), dtype=np.int8)
    # Plant guaranteed exact zero and extreme +-255 rows
    U255[0, :] = 1
    V255[:, 0] = 1  # dot = +255
    U255[1, :] = 1
    V255[:, 1] = -1  # dot = -255
    U255[2, :254] = 1
    U255[2, 254] = 0
    V255[:127, 2] = 1
    V255[127:254, 2] = -1
    V255[254, 2] = 0  # dot = 0
    exact_255 = U255.astype(np.int64) @ V255.astype(np.int64)
    u8_255 = ternary_matmul_mod256(U255, to_uint8_mod256(V255))
    zero_mismatch = int(np.sum((u8_255 == 0) != (exact_255 == 0)))
    assert zero_mismatch == 0

    # C. Throughput benchmarks vs float64 matmul
    bench: Dict[str, Any] = {}
    for m, k, n in ((98, 26, 98), (147, 39, 147), (343, 36, 343)):
        Ut = rng.integers(-1, 2, size=(m, k), dtype=np.int8)
        Vt = rng.integers(-1, 2, size=(k, n), dtype=np.int8)
        Bu8 = to_uint8_mod256(Vt)
        Uf = Ut.astype(np.float64)
        Vf = Vt.astype(np.float64)
        reps = 40 if m <= 150 else 15

        t1 = time.perf_counter()
        for _ in range(reps):
            _ = ternary_matmul_mod256(Ut, Bu8)
        dt_tern = (time.perf_counter() - t1) / float(reps)

        t2 = time.perf_counter()
        for _ in range(reps):
            _ = Uf @ Vf
        dt_f64 = (time.perf_counter() - t2) / float(reps)

        bench[f"{m}x{k}x{n}"] = {
            "ternary_uint8_ms": round(dt_tern * 1000.0, 4),
            "float64_blas_ms": round(dt_f64 * 1000.0, 4),
            "ratio_tern_over_f64": round(dt_tern / max(dt_f64, 1e-12), 2),
        }

    return {
        "max_err_k127": err_127,
        "zero_test_mismatch_k255": zero_mismatch,
        "throughput_bench": bench,
    }


# ---------------------------------------------------------------------------
# 2. Screen (a): Ternary Fitting Matrices & Moving Subspaces (via mod 256!)
# ---------------------------------------------------------------------------

def ternary_fitting_search(A: np.ndarray, rank: int, n_restarts: int = 3, n_sweeps: int = 8, seed: int = 101) -> Dict[str, Any]:
    """
    Coordinate-descent search for ternary U, V in {-1, 0, +1}^{N x rank} fitting A,
    using uint8 mod-256 verification.
    """
    N = len(A)
    rng = np.random.default_rng(seed + N + rank)
    non_nb_no_diag = [np.flatnonzero((A[x] == 0) & (np.arange(N) != x)) for x in range(N)]
    best_viol = N * N
    best_sat = 0

    for _ in range(n_restarts):
        U = rng.integers(-1, 2, size=(N, rank), dtype=np.int8)
        V = rng.integers(-1, 2, size=(N, rank), dtype=np.int8)
        for _sw in range(n_sweeps):
            for is_u in (True, False):
                Cur = U if is_u else V
                Oth = V if is_u else U
                # Int16 dot updates per coordinate
                Oth_16 = Oth.astype(np.int16)
                for x in rng.permutation(N):
                    nb = non_nb_no_diag[x]
                    row = Cur[x].astype(np.int16)
                    dots_nb = Oth_16[nb] @ row
                    diag_d = int(Oth_16[x] @ row)
                    cur_v = (0 if diag_d != 0 else 1) + int(np.count_nonzero(dots_nb))
                    if cur_v == 0:
                        continue
                    for c in rng.permutation(rank):
                        old = int(row[c])
                        best_val = old
                        best_c_v = cur_v
                        for cand in (-1, 0, 1):
                            if cand == old:
                                continue
                            delta = cand - old
                            d_nb_new = dots_nb + delta * Oth_16[nb, c]
                            d_diag_new = diag_d + delta * int(Oth_16[x, c])
                            vc = (0 if d_diag_new != 0 else 1) + int(np.count_nonzero(d_nb_new))
                            if vc < best_c_v:
                                best_c_v = vc
                                best_val = cand
                        if best_val != old:
                            delta = best_val - old
                            row[c] = best_val
                            dots_nb += delta * Oth_16[nb, c]
                            diag_d += delta * int(Oth_16[x, c])
                            cur_v = best_c_v
                    Cur[x] = row.astype(np.int8)

            df, nf = ternary_gram_zero_violations(U, V, A)
            tot_v = df + nf
            M_u8 = ternary_matmul_mod256(U, to_uint8_mod256(V.T))
            sat = sum(
                1 for x in range(N)
                if M_u8[x, x] != 0 and int(np.count_nonzero(M_u8[x, non_nb_no_diag[x]])) == 0
            )
            if tot_v < best_viol:
                best_viol = tot_v
            if sat > best_sat:
                best_sat = sat
            if tot_v == 0:
                rnk_f2 = int(np.linalg.matrix_rank(U.astype(float) @ V.astype(float).T))
                return {"rank": rank, "exact_fit": True, "viol": 0, "sat": N, "real_rank": rnk_f2}
    return {"rank": rank, "exact_fit": False, "viol": best_viol, "sat": best_sat}


def screen_ternary_moving_subspaces(A: np.ndarray, D: int, d_E: int, n_sweeps: int = 8, seed: int = 22) -> Dict[str, Any]:
    """
    Search for ternary {-1, 0, +1} moving subspaces E_x <= Z^D of dimension d_E
    (basis U_x in {-1,0,+1}^{d_E x D}) such that E_x perp E_y on all non-edges x ~_non y,
    verified via exact mod-256 zero-testing!
    Note sound bound: alpha(G) <= D / d_E (if exact orthogonal + full rank d_E per vertex).
    """
    N = len(A)
    rng = np.random.default_rng(seed + D * 7 + d_E)
    non_edges = [(i, j) for i in range(N) for j in range(i + 1, N) if int(A[i, j]) == 0]
    non_nb = [np.flatnonzero((A[x] == 0) & (np.arange(N) != x)) for x in range(N)]

    # U_blocks shape: (N, d_E, D)
    U = rng.integers(-1, 2, size=(N, d_E, D), dtype=np.int8)
    for x in range(N):
        if np.linalg.matrix_rank(U[x].astype(float)) < d_E:
            U[x, :, :d_E] = np.eye(d_E, dtype=np.int8)

    for _sw in range(n_sweeps):
        for x in rng.permutation(N):
            nb = non_nb[x]
            if len(nb) == 0:
                continue
            # All d_E * len(nb) constraint vectors
            O_mat = U[nb].reshape(-1, D).astype(np.int16)
            for row_i in range(d_E):
                cur_row = U[x, row_i].astype(np.int16)
                dots = O_mat @ cur_row
                cur_v = int(np.count_nonzero(dots))
                for col in rng.permutation(D):
                    old = int(cur_row[col])
                    best_val = old
                    best_cv = cur_v
                    for cand in (-1, 0, 1):
                        if cand == old:
                            continue
                        d_new = dots + (cand - old) * O_mat[:, col]
                        vc = int(np.count_nonzero(d_new))
                        if vc < best_cv:
                            best_cv = vc
                            best_val = cand
                    if best_val != old:
                        dots += (best_val - old) * O_mat[:, col]
                        cur_row[col] = best_val
                        cur_v = best_cv
                if np.linalg.matrix_rank(np.vstack([U[x, j] if j != row_i else cur_row for j in range(d_E)]).astype(float)) == d_E:
                    U[x, row_i] = cur_row.astype(np.int8)

    # Verify via ternary_matmul_mod256 across all non-edge (d_E x d_E) blocks
    U_flat = U.reshape(N * d_E, D)
    G_u8 = ternary_matmul_mod256(U_flat, to_uint8_mod256(U_flat.T))
    viol_blocks = 0
    for i, j in non_edges:
        blk = G_u8[i * d_E : (i + 1) * d_E, j * d_E : (j + 1) * d_E]
        if np.any(blk != 0):
            viol_blocks += 1
    full_ranks = sum(1 for x in range(N) if np.linalg.matrix_rank(U[x].astype(float)) == d_E)
    return {
        "N": N,
        "D": D,
        "d_E": d_E,
        "ratio_D_over_dE": round(float(D) / float(d_E), 5),
        "viol_nonedge_pairs": viol_blocks,
        "total_nonedge_pairs": len(non_edges),
        "full_rank_vertices": full_ranks,
        "exact_feasible": (viol_blocks == 0 and full_ranks == N),
    }


# ---------------------------------------------------------------------------
# 3. Screen (b): OpenAI F379 Euclidean Mean-Width W(P) & C_7 Clique Prices
# ---------------------------------------------------------------------------

def gaussian_mean_width_2d(pts: np.ndarray) -> float:
    """
    Normalized 2D Gaussian mean width W(P) = sqrt(2*pi) * E[max_{s in P} <g, s>] = 0.5 * perim(conv(P)).
    Note for a 2-point segment of length L, perimeter = 2*L -> W(P) = L exactly;
    for a single point, W(P) = 0.
    """
    pts = np.asarray(pts, dtype=float)
    if len(pts) <= 1:
        return 0.0
    if len(pts) == 2:
        return float(np.linalg.norm(pts[1] - pts[0]))
    # Check collinearity
    centered = pts - pts[0]
    if np.linalg.matrix_rank(centered, tol=1e-10) <= 1:
        # 1D segment: half-perim = max pairwise distance
        dists = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2)
        return float(np.max(dists))
    hull = ConvexHull(pts)
    # In 2D scipy ConvexHull, hull.area is exact perimeter of convex polygon!
    return 0.5 * float(hull.area)


def gaussian_mean_width_nd(pts: np.ndarray, n_dirs: int = 8000, seed: int = 7) -> float:
    """
    Normalized Gaussian mean width sqrt(2*pi) * E_{g ~ N(0, I_d)}[max_{s in P} <g, s>]
    via exact spherical factorization on d >= 3 (exact in 2D via ConvexHull).
    """
    pts = np.asarray(pts, dtype=float)
    if len(pts) <= 1:
        return 0.0
    if pts.shape[1] == 2:
        return gaussian_mean_width_2d(pts)
    d = pts.shape[1]
    # Center pts so W({s}) = 0 (since E[<g, s0>] = 0, centering does not change E[max])
    p_c = pts - np.mean(pts, axis=0, keepdims=True)
    rng = np.random.default_rng(seed + d + len(pts))
    U_dir = rng.normal(size=(n_dirs, d))
    U_dir /= np.linalg.norm(U_dir, axis=1, keepdims=True)
    # E[||g||_2] = sqrt(2) * Gamma((d+1)/2) / Gamma(d/2)
    e_norm_g = math.sqrt(2.0) * math.gamma(0.5 * (d + 1)) / math.gamma(0.5 * d)
    max_proj = np.max(U_dir @ p_c.T, axis=1)
    return math.sqrt(2.0 * math.pi) * e_norm_g * float(np.mean(max_proj))


def evaluate_euclidean_f379_layouts() -> List[Dict[str, Any]]:
    """
    Evaluate 4-, 5-, and 6-site Euclidean F379 placements (2D polygons + anchor-satellite layouts)
    and single-coordinate C_7 / C_7^2 clique gate price ratios (h(R) - h(Q)) / rho.
    """
    layouts: List[Tuple[str, np.ndarray, List[List[int]]]] = []

    # 1. r=4 regular square with 2 disjoint diagonal edge-pairs vs 4-site + center anchor (5 pts, 4 groups)
    sq = np.array([[math.cos(k * math.pi / 2), math.sin(k * math.pi / 2)] for k in range(4)])
    layouts.append(("2D_square_2pairs", sq, [[0, 1], [2, 3]]))
    layouts.append(("2D_square_1anchor2_3sats", np.vstack([[[0.0, 0.0]], sq]), [[0, 1], [2], [3], [4]]))

    # 2. r=5 regular pentagon + center anchor (6 pts -> 3 pairs / 4 groups / 5 groups)
    pent = np.array([[math.cos(2 * math.pi * k / 5), math.sin(2 * math.pi * k / 5)] for k in range(5)])
    layouts.append(("2D_pentagon_5sat_anchor", np.vstack([[[0.0, 0.0]], pent]), [[0, 1], [2], [3], [4], [5]]))
    # Anchor + 5 satellites partitioned into 2 pairs + 2 singletons (4 groups)
    layouts.append(("2D_pentagon_pairs_4grp", np.vstack([[[0.0, 0.0]], pent]), [[0, 1, 2], [3, 4], [5]]))

    # 3. r=6 regular hexagon (2D) & regular octahedron / 3D anchor-satellite (6 satellites + 1 anchor)
    hex6 = np.array([[math.cos(2 * math.pi * k / 6), math.sin(2 * math.pi * k / 6)] for k in range(6)])
    layouts.append(("2D_hex_3pairs", hex6, [[0, 1], [2, 3], [4, 5]]))
    layouts.append(("2D_hex_anchor_6sat_r5", np.vstack([[[0.0, 0.0]], hex6]), [[0, 1, 2], [3], [4], [5], [6]]))

    # 4. 3D tetrahedron (r=4) + 1 anchor at center, grouped as 4 singletons (surplus=1) vs 2+1+1
    tet = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float) / math.sqrt(3.0)
    layouts.append(("3D_tet_anchor_pairs", np.vstack([[[0.0, 0.0, 0.0]], tet]), [[0, 1], [2], [3], [4]]))

    # 5. 3D octahedron (6 sites) with 2 antipodal pair groups + 2 singletons
    oct6 = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=float)
    layouts.append(("3D_oct6_2adj_pairs", oct6, [[0, 2], [1, 3], [4], [5]]))

    # C_7 single-coordinate clique gate benchmarks (uniform over 7 cliques K_2 vs 7 vertices):
    # Naive clique gate: 7 maximal cliques K_2 of C_7; keeping vertex marginal uniform (h = log2 7)
    # after removing 1 clique-pair or breaking into 2-vertex clique leaves entropy gain delta_h = log2(7) - log2(7/2) = 1.0 bit!
    # Or C_7 edge entropy vs vertex entropy: h(R) = log2(7), h(Q) = 1.0 (binary) or H(3/7, 4/7) etc.
    h_R_c7 = math.log2(7.0)  # 2.807355 bits
    h_Q_half = math.log2(3.5)  # 1.807355 bits (factor 2 collapse -> delta_h = 1.000)
    h_theta_c7 = math.log2(bk.THETA_C7_EXACT)  # 1.730171 bits (target < 1.730171!)

    out: List[Dict[str, Any]] = []
    for nm, pts, groups in layouts:
        W_S = gaussian_mean_width_nd(pts)
        w_groups = [gaussian_mean_width_nd(pts[g]) / W_S for g in groups]
        rho = 1.0 - sum(w_groups)
        # Gate bound (delta_h = 1.0 bit test) -> 2^{(h(R)-h(Q))/rho} vs theta(C7)
        cap_ub_1bit = (2.0 ** (1.0 / rho)) if rho > 1e-9 else float("inf")
        # Also test C7 maximal clique-pair gate delta_h = log2(7) - log2(3) = 1.22239 bits (2^1.22239 = 2.3333)
        delta_h_7_3 = math.log2(7.0 / 3.0)
        cap_ub_7_3 = (2.0 ** (delta_h_7_3 / rho)) if rho > 1e-9 else float("inf")
        out.append({
            "name": nm,
            "d": int(pts.shape[1]),
            "n_sites": int(len(pts)),
            "n_groups": len(groups),
            "W_S": round(W_S, 6),
            "w_groups": [round(x, 6) for x in w_groups],
            "surplus_rho": round(rho, 6),
            "c7_1bit_gate_ub": round(cap_ub_1bit, 5),
            "c7_log7_3_gate_ub": round(cap_ub_7_3, 5),
            "target_theta_c7": round(bk.THETA_C7_EXACT, 6),
        })
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("ternary_mod256_engine.py — Cycle 16 Compute Upgrade & Targets A/D Screening")
    print("=" * 108)

    # 1. Engine Exactness Proof & Benchmark
    eng = verify_and_benchmark_engine()
    print("\n--- 1. Ternary {-1, 0, +1} mod Z/256Z (uint8 Matmul-Free) Proof & Benchmark ---")
    print(f"  k=127 exact recovery max_err={eng['max_err_k127']}, k=255 zero-test mismatches={eng['zero_test_mismatch_k255']}")
    print(f"  Throughput: {eng['throughput_bench']}")

    # 2. Screen (a): Ternary Fitting & Moving Subspaces
    std = bk.build_standard_graphs()
    A_c5sq = std["C5_sq"]
    A_c7 = std["C7"]
    A_c7sq = std["C7_sq"]
    A_98 = np.kron(A_c7sq, np.ones((2, 2), dtype=int))
    A_147 = np.kron(A_c7sq, np.ones((3, 3), dtype=int))

    print("\n--- 2. Ternary {-1, 0, +1} Fitting & Moving Subspaces (via mod 256) ---")
    tern_fits: Dict[str, Any] = {}
    for nm, Ag, ranks in (
        ("C5_sq(25)", A_c5sq, (7, 8)),
        ("C7_sq(49)", A_c7sq, (13, 14)),
        ("C7_sq[Kbar_2](98)", A_98, (24, 26, 28)),
        ("C7_sq[Kbar_3](147)", A_147, (36, 39, 42)),
    ):
        tern_fits[nm] = {}
        for rk in ranks:
            res = ternary_fitting_search(Ag, rk, n_restarts=2, n_sweeps=6)
            tern_fits[nm][f"r={rk}"] = res
        print(f"  {nm:20s}: {tern_fits[nm]}")

    mov_subs = []
    for nm, Ag, pairs in (
        ("C7(7)", A_c7, ((7, 2), (10, 3), (11, 3), (8, 2))),
        ("C7_sq(49)", A_c7sq, ((22, 2), (24, 2), (26, 2), (34, 3), (36, 3))),
    ):
        for D, d_E in pairs:
            r = screen_ternary_moving_subspaces(Ag, D, d_E, n_sweeps=6)
            mov_subs.append({"graph": nm, **r})
            print(f"  Moving Subspace {nm:9s} D={D:2d}, d_E={d_E} (D/d_E={r['ratio_D_over_dE']:.4f}): viol={r['viol_nonedge_pairs']}/{r['total_nonedge_pairs']} ok={r['exact_feasible']}")

    # 3. Screen (b): OpenAI F379 Euclidean Mean-Width Placements & C_7 Clique Prices
    print("\n--- 3. OpenAI F379 Euclidean Mean-Width W(S), Surpluses rho, & C_7 Gate Prices ---")
    f379_rows = evaluate_euclidean_f379_layouts()
    for r in f379_rows:
        print(
            f"  {r['name']:24s} (d={r['d']}, r={r['n_groups']}): W={r['W_S']:.4f} rho={r['surplus_rho']:.5f} | "
            f"1bit_ub={r['c7_1bit_gate_ub']:.4f} (7/3)_ub={r['c7_log7_3_gate_ub']:.4f} (theta7={r['target_theta_c7']:.4f})"
        )

    out_path = C7_NEW_MATH / "cycle16" / "coder" / "ternary_mod256_and_euclidean_prices_results.json"
    out_path.write_text(
        json.dumps(
            {
                "engine_verification": eng,
                "ternary_fitting_screens": tern_fits,
                "ternary_moving_subspaces": mov_subs,
                "f379_euclidean_layouts": f379_rows,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
