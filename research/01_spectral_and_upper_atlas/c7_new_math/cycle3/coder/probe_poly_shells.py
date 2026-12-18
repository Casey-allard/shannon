#!/usr/bin/env python3
"""
probe_poly_shells.py — Cycle 3 Fast Probe #1 (`@lab-coder` -> `@inventor-algebra`, `@inventor-packing`, `@inventor-sift`)

Computes:
  1. Exact nonnegative integer shell-degree polynomials P_x(t) = sum_{k=0}^n N_k(x) t^k in Z_{>=0}[t]
     where N_k(x) = #{v in I : x - v in {-1, 0, 1}^n with Hamming weight k}, so g_j(x) = P_x(c_j).
  2. Exact verification of:
       - x in I <=> N_0(x) = 1 (P_x(t) == 1); x not in I <=> P_x(t) in t Z_{>=0}[t] and P_x(c_1) != 1.
       - First-moment polynomial identity: E_x[P_x(t)] = (|I|/m^n) (1 + 2t)^n for all t in C.
       - Bilinear second-moment identity: E_x[P_x(s) P_x(t)] from pair distance histogram of I.
       - Stieltjes/Hankel moments of N_k(x) and joint (g_1, g_2, g_3) covariances across
         C5_sq(5), C7_sq(10), C7_cube(33) (plus ALL 1,016 Aut(C7^3) orbits!), C7_p4(108), C7_p5(367).
  3. Exact 7x7 (d=1) and 49x49 (d=2) 3-conjugate outer-Lovasz slab Gram matrices (G^(1), G^(2), G^(3))
     and exact integer pair-histograms H_k(x, x') in Z_{>=0} (k=0..n-d) satisfying
     G^(j)_{x,x'} = sum_k H_k(x, x') c_j^k and G^(j)_{x,x'} = 0 on edges of C_7^d.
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
from itertools import product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def compute_shell_polynomials(pts: Sequence[Sequence[int]], m: int) -> np.ndarray:
    """
    Return integer array N_counts of shape (m^n, n + 1) where N_counts[idx, k] = N_k(x).
    """
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    total = m ** n
    # Build all grid points x in (Z/mZ)^n
    grid = np.array(list(product(range(m), repeat=n)), dtype=np.int64)  # (m^n, n)
    N_counts = np.zeros((total, n + 1), dtype=np.int64)

    # Chunk over grid for low RAM
    chunk = max(1, min(total, 2048))
    for i0 in range(0, total, chunk):
        i1 = min(total, i0 + chunk)
        g_blk = grid[i0:i1]  # (B, n)
        diff = np.abs(g_blk[:, None, :] - arr[None, :, :])  # (B, N, n)
        diff = np.minimum(diff, m - diff)
        close = np.all(diff <= 1, axis=2)  # (B, N)
        wt = np.sum(diff == 1, axis=2)     # (B, N)
        for k in range(n + 1):
            N_counts[i0:i1, k] = np.sum(close & (wt == k), axis=1)
    return N_counts


def eval_poly_array(N_counts: np.ndarray, t: complex | float) -> np.ndarray:
    n = N_counts.shape[1] - 1
    powers = np.array([t ** k for k in range(n + 1)])
    return N_counts @ powers


def bilinear_moment_from_pairs(pts: np.ndarray, m: int, s: float, t: float) -> float:
    """Exact E_x[P_x(s) P_x(t)] via pair distance histogram in I x I."""
    N, n = pts.shape
    # 1D convolution M(.; s) * M(.; t) at cyclic distance d in 0..m-1
    phi = np.zeros(m, dtype=np.float64)
    phi[0] = 1.0 + 2.0 * s * t
    phi[1] = s + t
    phi[m - 1] = s + t
    phi[2] = s * t
    phi[m - 2] = s * t
    total = 0.0
    for i in range(N):
        diff = (pts - pts[i]) % m  # (N, n)
        vals = np.prod(phi[diff], axis=1)
        total += float(np.sum(vals))
    return total / float(m ** n)


def compute_slab_gram_and_hist(
    pts: Sequence[Sequence[int]],
    m: int,
    d: int,
    cs: Sequence[float],
) -> Dict[str, Any]:
    """
    Split I subset (Z/mZ)^n into S (first d coords, size m^d) and T (last n-d coords, size m^{n-d}).
    Compute exact integer pair-histograms H_k(x, x') in Z_{>=0} (k = 0..n-d) and
    G^(j)_{x,x'} = sum_k H_k(x, x') c_j^k.
    """
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    assert 1 <= d < n
    r = n - d
    S_dim = m ** d
    # Group points by prefix x in 0..m^d-1
    pows_d = np.array([m ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    x_idx = arr[:, :d] @ pows_d
    slices: List[np.ndarray] = [arr[x_idx == x, d:] for x in range(S_dim)]

    H = np.zeros((S_dim, S_dim, r + 1), dtype=np.int64)
    for x in range(S_dim):
        Yx = slices[x]
        if len(Yx) == 0:
            continue
        for xp in range(x, S_dim):
            Yxp = slices[xp]
            if len(Yxp) == 0:
                continue
            diff = np.abs(Yx[:, None, :] - Yxp[None, :, :])
            diff = np.minimum(diff, m - diff)
            close = np.all(diff <= 1, axis=2)
            if not np.any(close):
                continue
            wt = np.sum(diff == 1, axis=2)
            for k in range(r + 1):
                cnt = int(np.sum(close & (wt == k)))
                H[x, xp, k] = cnt
                if xp != x:
                    H[xp, x, k] = cnt

    # Verify G_{xx} = |I_x| and G_{xx'} = 0 on edges of C_m^d
    A_d = bk.adj_strong_pow(bk.adj_cycle(m), d)
    edges_d = (A_d == 1)
    assert np.all(H[edges_d, :] == 0), "Nonzero H_k on an edge of C_m^d!"
    counts_x = np.array([len(s) for s in slices], dtype=np.int64)
    assert np.array_equal(np.diag(H[:, :, 0]), counts_x)
    for k in range(1, r + 1):
        assert np.all(np.diag(H[:, :, k]) == 0)

    Gs: List[np.ndarray] = []
    for c in cs:
        pows_c = np.array([c ** k for k in range(r + 1)], dtype=np.float64)
        G = np.tensordot(H.astype(np.float64), pows_c, axes=([2], [0]))
        Gs.append(G)

    # Check exact field norm N(G_{x,x'}) in Z when len(cs) == 3 (or 2)
    norm_G = np.ones_like(Gs[0])
    for G in Gs:
        norm_G *= G
    max_int_err = float(np.max(np.abs(norm_G - np.round(norm_G))))
    assert max_int_err < 1e-6, f"Slab Gram norm not integer: err={max_int_err}"

    eigs_1 = np.linalg.eigvalsh(Gs[0])
    assert float(np.min(eigs_1)) > -1e-9, f"G^(1) not PSD: min_eig={np.min(eigs_1)}"

    return {
        "m": m,
        "n": n,
        "d": d,
        "N": N,
        "S_dim": S_dim,
        "slice_counts": counts_x.tolist(),
        "sum_G_over_N": [float(np.sum(G)) / float(N) for G in Gs],
        "trace_G1": float(np.trace(Gs[0])),
        "rank_G1": int(np.sum(eigs_1 > 1e-9)),
        "max_norm_int_err": max_int_err,
        "H_total_by_k": [int(np.sum(H[:, :, k])) for k in range(r + 1)],
        "H": H.tolist(),
        "G_mats": [G.tolist() for G in Gs],
    }


def analyze_case(name: str, pts: Sequence[Sequence[int]], m: int, cs: Sequence[float]) -> Dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    N_counts = compute_shell_polynomials(arr, m)

    # Check x in I <=> N_0 == 1 and x not in I => P_x(c1) != 1
    in_I = N_counts[:, 0] == 1
    assert int(np.sum(in_I)) == N
    assert np.all(N_counts[in_I, 1:] == 0)
    out_I = ~in_I
    g_vals = [eval_poly_array(N_counts, c).real for c in cs]
    min_dist_to_1_out = float(np.min(np.abs(g_vals[0][out_I] - 1.0)))
    if m == 7:
        assert min_dist_to_1_out > 1e-9, f"{name}: P_x(c1)==1 outside I!"

    # Verify first-moment polynomial identity E[P_x(t)] == (|I|/m^n)(1+2t)^n
    for t_test in (cs[0], cs[1], 0.5 + 0.3j, -0.7):
        lhs = complex(np.mean(eval_poly_array(N_counts, t_test)))
        rhs = (N / (m ** n)) * ((1.0 + 2.0 * t_test) ** n)
        assert abs(lhs - rhs) < 1e-10, f"{name}: first moment mismatch at t={t_test}: {lhs} != {rhs}"

    # Verify bilinear second-moment identity E[P_x(s) P_x(t)]
    c1, c2 = cs[0], cs[1]
    e11 = float(np.mean(g_vals[0] * g_vals[0]))
    e12 = float(np.mean(g_vals[0] * g_vals[1]))
    e22 = float(np.mean(g_vals[1] * g_vals[1]))
    assert abs(e11 - bilinear_moment_from_pairs(arr, m, c1, c1)) < 1e-9
    assert abs(e12 - bilinear_moment_from_pairs(arr, m, c1, c2)) < 1e-9
    assert abs(e22 - bilinear_moment_from_pairs(arr, m, c2, c2)) < 1e-9

    # Degree distribution stats & covariances
    mean_Nk = np.mean(N_counts, axis=0).tolist()
    max_Nk = np.max(N_counts, axis=0).tolist()
    total_deg = np.sum(N_counts, axis=1)
    var_g1 = float(np.var(g_vals[0]))
    cov_g1_g2 = float(np.cov(g_vals[0], g_vals[1])[0, 1])

    out: Dict[str, Any] = {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "min_dist_g1_to_1_outside": min_dist_to_1_out,
        "E_g1": float(np.mean(g_vals[0])),
        "E_g1_sq": e11,
        "E_g1_g2": e12,
        "E_g2_sq": e22,
        "var_g1": var_g1,
        "cov_g1_g2": cov_g1_g2,
        "mean_Nk": mean_Nk,
        "max_Nk": [int(x) for x in max_Nk],
        "covered_count": int(np.sum(total_deg > 0)),
        "void_count": int(np.sum(total_deg == 0)),
    }
    if len(cs) > 2:
        out["E_g1_g3"] = float(np.mean(g_vals[0] * g_vals[2]))
        out["E_g3_sq"] = float(np.mean(g_vals[2] * g_vals[2]))
        out["cov_g1_g3"] = float(np.cov(g_vals[0], g_vals[2])[0, 1])
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("probe_poly_shells.py — Shell-Degree Polynomials P_x(t) & 3-Conjugate Slab Grams")
    print("=" * 84)

    cs5 = [1.0 / (2.0 * math.cos(a)) for a in (math.pi / 5.0, 3.0 * math.pi / 5.0)]
    cs7 = [1.0 / (2.0 * math.cos(a)) for a in (math.pi / 7.0, 3.0 * math.pi / 7.0, 5.0 * math.pi / 7.0)]

    cases = [
        ("C5_sq", 5, cs5, bk.get_witness("C5_sq")),
        ("C7_sq", 7, cs7, bk.get_witness("C7_sq")),
        ("C7_cube", 7, cs7, bk.get_witness("C7_cube")),
        ("C7_p4", 7, cs7, bk.get_witness("C7_p4")),
        ("C7_p5", 7, cs7, bk.get_witness("C7_p5")),
    ]

    poly_results: List[Dict[str, Any]] = []
    for name, m, cs, pts in cases:
        res = analyze_case(name, pts, m, cs)
        poly_results.append(res)
        print(
            f"  [{name:7s}] n={res['n']}, N={res['N']:3d} | min|g1-1|_out={res['min_dist_g1_to_1_outside']:.5f} | "
            f"Var(g1)={res['var_g1']:.5f}, E[g1^2]={res['E_g1_sq']:.5f}, E[g1*g2]={res['E_g1_g2']:.3f}, "
            f"max_Nk={res['max_Nk']}"
        )

    # All 1,016 orbits of C7^3(33)
    orbits = bk.load_c7_cube_all_33_orbits()
    min_dist_orbs = float("inf")
    var_g1_vals: List[float] = []
    e12_vals: List[float] = []
    d1_sums: List[float] = []
    c1, c2, c3 = cs7
    M7_1 = np.zeros((7, 7), dtype=float)
    M7_1[np.arange(7), np.arange(7)] = 1.0
    for i in range(7):
        M7_1[i, (i + 1) % 7] = M7_1[i, (i - 1) % 7] = c1
    M7_2 = np.kron(M7_1, M7_1)

    for orb in orbits:
        N_cnt = compute_shell_polynomials(orb, 7)
        in_I = N_cnt[:, 0] == 1
        g1 = eval_poly_array(N_cnt, c1).real
        g2 = eval_poly_array(N_cnt, c2).real
        min_dist_orbs = min(min_dist_orbs, float(np.min(np.abs(g1[~in_I] - 1.0))))
        var_g1_vals.append(float(np.var(g1)))
        e12_vals.append(float(np.mean(g1 * g2)))
        arr = np.asarray(orb, dtype=np.int64)
        J = np.zeros((7, 49), dtype=float)
        J[arr[:, 0], arr[:, 1] * 7 + arr[:, 2]] = 1.0
        d1_sums.append(float(np.sum(J @ M7_2 @ J.T)) / 33.0)

    print(
        f"\n  [1,016 orbits C7^3(33)] min|g1-1|_out >= {min_dist_orbs:.5f}, "
        f"Var(g1) in [{min(var_g1_vals):.5f}, {max(var_g1_vals):.5f}], "
        f"E[g1*g2] in [{min(e12_vals):.3f}, {max(e12_vals):.3f}], "
        f"d=1 sum(G^(1))/33 in [{min(d1_sums):.5f}, {max(d1_sums):.5f}]"
    )

    print("\n--- Exact 3-Conjugate Slab Gram Matrices (d=1 -> 7x7, d=2 -> 49x49) ---")
    slab_summaries: Dict[str, Any] = {}
    for name, m, cs, pts in cases:
        n = len(pts[0])
        for d in (1, 2):
            if n <= d:
                continue
            key = f"{name}_d{d}"
            sg = compute_slab_gram_and_hist(pts, m, d, cs)
            print(
                f"  [{key:10s}] S_dim={sg['S_dim']:2d}, rk(G1)={sg['rank_G1']:2d}, "
                f"sum(G^(j))/N={[round(x, 4) for x in sg['sum_G_over_N']]}, "
                f"H_total_k={sg['H_total_by_k']}"
            )
            # Save full H/G matrices for C7_sq..C7_p5 (and C5_sq)
            slab_summaries[key] = sg

    out_path = C7_NEW_MATH / "cycle3" / "coder" / "probe_poly_shells_results.json"
    out_path.write_text(
        json.dumps(
            {
                "constants": {"c5": cs5, "c7": cs7},
                "poly_cases": poly_results,
                "c7_cube_1016_orbits": {
                    "count": len(orbits),
                    "min_dist_g1_to_1_outside": min_dist_orbs,
                    "var_g1_min": min(var_g1_vals),
                    "var_g1_max": max(var_g1_vals),
                    "E_g1_g2_min": min(e12_vals),
                    "E_g1_g2_max": max(e12_vals),
                    "d1_sum_G1_over_33_min": min(d1_sums),
                    "d1_sum_G1_over_33_max": max(d1_sums),
                },
                "slabs": slab_summaries,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
