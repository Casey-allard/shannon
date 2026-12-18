#!/usr/bin/env python3
"""
probe_tilted_bohr.py — Cycle 4 Fast Probe #1 (`@lab-coder` -> `@inventor-sift`, `@inventor-packing`)

Computes:
  1. Top heavy Fourier characters Gamma_r subset F_m^n for C5_sq(5), C7_sq(10),
     C7_cube(33), C7_p4(108), C7_p5(367), GL_n(F_7)-aligned basis A, tilted
     wide-Bohr capture |I cap B(Gamma_r, w)| / |I|, and exact Lovasz theta
     theta(C_7^n[B(Gamma_r, w)]) on true induced subgraphs (when |B| <= 220).
  2. 7-slice (I_0, ..., I_6) and adjacent pair-union (I_a U I_{a+1}) profiles along
     each coordinate axis: slice sizes, pair-union sizes, Lovasz energy
     1_{I_a}^T M_7^{otimes(n-1)} 1_{I_b}, and active-shell / z_perp / cov12 metrics.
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


def gf_rank_mod_p(vecs: Sequence[Tuple[int, ...]], p: int) -> int:
    """Rank over F_p of a list of row vectors."""
    if not vecs:
        return 0
    M = np.array(vecs, dtype=np.int64) % p
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r] = (M[r] * inv) % p
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
        if r == rows:
            break
    return r


def top_independent_characters(pts: np.ndarray, m: int, max_chars: int = 5) -> List[Tuple[Tuple[int, ...], float]]:
    """
    Find top Fourier characters xi != 0 (mod sign +-xi) sorted by |hat(1_I)(xi)|^2 / |I|^2,
    greedily selecting linearly independent characters over F_m!
    """
    N, n = pts.shape
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    P = np.abs(np.fft.fftn(ind)) ** 2 / float(N ** 2)
    # Collect nonzero canonical modes (first nonzero entry in 1..(m-1)//2)
    cands: List[Tuple[float, Tuple[int, ...]]] = []
    for idx, val in np.ndenumerate(P):
        if all(c == 0 for c in idx):
            continue
        for c in idx:
            if c != 0:
                if c <= (m - 1) // 2:
                    cands.append((float(val), tuple(int(x) for x in idx)))
                break
    cands.sort(key=lambda kv: -kv[0])
    chosen: List[Tuple[Tuple[int, ...], float]] = []
    chosen_vecs: List[Tuple[int, ...]] = []
    for val, xi in cands:
        if gf_rank_mod_p(chosen_vecs + [xi], m) > len(chosen_vecs):
            chosen.append((xi, val))
            chosen_vecs.append(xi)
            if len(chosen) >= max_chars or len(chosen) >= n:
                break
    return chosen


def induced_bohr_adj(pts_S: np.ndarray, m: int) -> np.ndarray:
    """Exact induced adjacency matrix of C_m^{boxtimes n}[S] without allocating m^n."""
    diff = np.abs(pts_S[:, None, :] - pts_S[None, :, :])
    diff = np.minimum(diff, m - diff)
    adj = np.all(diff <= 1, axis=2).astype(np.int8)
    np.fill_diagonal(adj, 0)
    return adj


def best_tilted_bohr_capture(
    pts: np.ndarray,
    m: int,
    xis: Sequence[Tuple[int, ...]],
    width: int,
    compute_theta: bool = True,
) -> Dict[str, Any]:
    """
    For r characters xi_1, ..., xi_r and symmetric layer width w (e.g. w=3 -> {-1,0,1},
    w=5 -> {-2,-1,0,1,2}):
      - Find the coset shift s in Z_m^r maximizing |I cap B(Gamma_r, w, s)| / |I|.
      - Build all x in Z_m^n in that shifted Bohr set B(Gamma_r, w, s) and compute
        exact Lovasz theta(C_m^n[B]) if |B| <= 220 (note: shift invariance of C_m^n
        means theta depends only on Gamma_r, w, NOT s!).
    """
    N, n = pts.shape
    r = len(xis)
    X = np.array(xis, dtype=np.int64)  # (r, n)
    proj = (pts @ X.T) % m             # (N, r)

    # Enumerate shifts s in (Z/mZ)^r so layer (proj - s) % m lies in {0, ..., width - 1}
    best_cap = -1
    best_shift: Tuple[int, ...] = (0,) * r
    for s in product(range(m), repeat=r):
        s_arr = np.array(s, dtype=np.int64)
        d = (proj - s_arr[None, :]) % m
        hit = int(np.sum(np.all(d < width, axis=1)))
        if hit > best_cap:
            best_cap = hit
            best_shift = tuple(int(x) for x in s)

    cap_frac = float(best_cap) / float(N)
    # Count size |B| = width^r * m^{n - r} (valid when r <= n and X full rank)
    B_size = (width ** r) * (m ** (n - r))
    th_B = None
    ratio_to_th_n = None
    implied_full = None
    if compute_theta and B_size <= 85:
        grid = np.array(list(product(range(m), repeat=n)), dtype=np.int64)
        g_proj = (grid @ X.T) % m
        s_arr = np.array(best_shift, dtype=np.int64)
        dg = (g_proj - s_arr[None, :]) % m
        mask = np.all(dg < width, axis=1)
        pts_B = grid[mask]
        assert len(pts_B) == B_size
        A_B = induced_bohr_adj(pts_B, m)
        th_B = bk.solve_lovasz_sdp_fast(A_B, nonneg=False)
        th_1 = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
        ratio_to_th_n = th_B / (th_1 ** n)
        if cap_frac > 0:
            implied_full = th_B / cap_frac

    return {
        "r": r,
        "width": width,
        "xis": [list(x) for x in xis],
        "best_shift": list(best_shift),
        "capture_count": best_cap,
        "capture_frac": cap_frac,
        "B_size": B_size,
        "theta_B": th_B,
        "theta_B_over_theta_n": ratio_to_th_n,
        "implied_full_bound": implied_full,
    }


def slice_and_pair_union_profile(pts: np.ndarray, m: int, axis: int = 0) -> Dict[str, Any]:
    """
    Slice I subset C_m^n along coordinate `axis` into m slices I_0, ..., I_{m-1}.
    Compute:
      - |I_a| and adjacent pair-union |I_a U I_{a+1}| (independent in C_m^{n-1}!).
      - Lovasz slab Gram matrix G_{a,b} = 1_{I_a}^T M_m^{otimes(n-1)} 1_{I_b}.
      - Active-shell leakage, z_perp^2 / |S|, and Cov12 on each slice I_a and pair-union.
    """
    N, n = pts.shape
    other = [j for j in range(n) if j != axis]
    slices = [pts[pts[:, axis] == a][:, other] for a in range(m)]
    counts = [int(len(s)) for s in slices]
    pair_unions = [
        np.vstack([slices[a], slices[(a + 1) % m]])
        if (len(slices[a]) + len(slices[(a + 1) % m])) > 0
        else np.zeros((0, n - 1), dtype=np.int64)
        for a in range(m)
    ]
    pair_counts = [int(len(u)) for u in pair_unions]

    c1 = 1.0 / (2.0 * math.cos(math.pi / m))
    c2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / m))
    M1 = np.eye(m, dtype=float)
    M2 = np.eye(m, dtype=float)
    for i in range(m):
        M1[i, (i + 1) % m] = M1[i, (i - 1) % m] = c1
        M2[i, (i + 1) % m] = M2[i, (i - 1) % m] = c2

    # Build (m-1)-dim convolution via FFT for speed
    def tensor_outer(vec: np.ndarray, d: int) -> np.ndarray:
        out = vec
        for _ in range(d - 1):
            out = np.multiply.outer(out, vec)
        return out

    lam1 = np.fft.fft(M1[0]).real
    lam1[np.abs(lam1) < 1e-13] = 0.0
    lam2 = np.fft.fft(M2[0]).real
    lam2[np.abs(lam2) < 1e-13] = 0.0
    L1 = tensor_outer(lam1, n - 1)
    L2 = tensor_outer(lam2, n - 1)

    def _stats(sub: np.ndarray) -> Dict[str, float]:
        if len(sub) == 0:
            return {"N": 0.0, "sum_M1": 0.0, "z_perp_sq": 0.0, "cov12": 0.0}
        ind = np.zeros((m,) * (n - 1), dtype=float)
        ind[tuple(sub.T)] = 1.0
        F = np.fft.fftn(ind)
        g1 = np.fft.ifftn(F * L1).real
        g2 = np.fft.ifftn(F * L2).real
        th_nm1 = (bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT) ** (n - 1)
        # z_perp^2 = ||P_umb 1_S||^2 - (|S|^2 / theta^{n-1}) = |S| - |S|^2 / theta^{n-1}
        k = len(sub)
        zp_sq = float(k) - (float(k) ** 2) / th_nm1
        sum_M1 = float(np.sum(ind * g1))
        assert abs(sum_M1 - float(k)) < 1e-7
        return {
            "N": float(k),
            "z_perp_sq": zp_sq,
            "z_perp_ratio": zp_sq / float(k),
            "cov12": float(np.cov(g1.ravel(), g2.ravel(), ddof=0)[0, 1]),
        }

    slice_stats = [_stats(s) for s in slices]
    pair_stats = [_stats(u) for u in pair_unions]

    # Full m x m slab Gram G_{a,b}
    G1 = np.zeros((m, m), dtype=float)
    F_slices = []
    for s in slices:
        ind = np.zeros((m,) * (n - 1), dtype=float)
        if len(s) > 0:
            ind[tuple(s.T)] = 1.0
        F_slices.append(np.fft.fftn(ind))
    for a in range(m):
        for b in range(a, m):
            val = float(np.sum(F_slices[a].conj() * F_slices[b] * L1).real) / float(m ** (n - 1))
            G1[a, b] = G1[b, a] = val
    # Active-shell leakage in G1_bar
    G1_bar = G1 / float(N)
    f_G = np.real(np.fft.fft(G1_bar @ (np.fft.fft(np.eye(m)) / math.sqrt(m))))
    # Circulant-projected eigenvalues via DFT diag of G1_bar
    F_m = np.fft.fft(np.eye(m)) / math.sqrt(m)
    eig_diag = np.real(np.diag(F_m.conj().T @ G1_bar @ F_m))
    leak_sum = float(2.0 * (eig_diag[1] + eig_diag[2])) if m == 7 else float(2.0 * eig_diag[1])

    return {
        "axis": axis,
        "slice_counts": counts,
        "pair_union_counts": pair_counts,
        "max_pair_union": max(pair_counts),
        "min_pair_union": min(pair_counts),
        "slab_sum_G1_over_N": float(np.sum(G1)) / float(N),
        "leak_2_lam1_plus_lam2": leak_sum,
        "slice_cov12_range": [
            min(st["cov12"] for st in slice_stats if st["N"] > 0),
            max(st["cov12"] for st in slice_stats if st["N"] > 0),
        ],
        "pair_cov12_range": [
            min(st["cov12"] for st in pair_stats if st["N"] > 0),
            max(st["cov12"] for st in pair_stats if st["N"] > 0),
        ],
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("probe_tilted_bohr.py — Tilted Wide-Bohr Capture/Theta & 7-Slice Pair-Union Profiles")
    print("=" * 84)

    cases = [
        ("C5_sq", 5, bk.get_witness("C5_sq")),
        ("C7_sq", 7, bk.get_witness("C7_sq")),
        ("C7_cube", 7, bk.get_witness("C7_cube")),
        ("C7_p4", 7, bk.get_witness("C7_p4")),
        ("C7_p5", 7, bk.get_witness("C7_p5")),
    ]

    bohr_results: Dict[str, Any] = {}
    slice_results: Dict[str, Any] = {}

    for name, m, words in cases:
        pts = np.asarray(words, dtype=np.int64)
        N, n = pts.shape
        top_chars = top_independent_characters(pts, m, max_chars=n)
        print(f"\n--- {name} (m={m}, n={n}, N={N}) ---")
        print("  Top independent Fourier characters:", [(list(x), round(v, 5)) for x, v in top_chars])

        runs: List[Dict[str, Any]] = []
        for r in range(1, min(n, 4) + 1):
            xis = [x for x, _ in top_chars[:r]]
            for w in (3, 4, 5):
                if w >= m:
                    continue
                res = best_tilted_bohr_capture(pts, m, xis, width=w, compute_theta=True)
                runs.append(res)
                th_s = f"{res['theta_B']:.4f} (ratio={res['theta_B_over_theta_n']:.4f}, impl={res['implied_full_bound']:.2f})" if res["theta_B"] is not None else f"|B|={res['B_size']} (skip SDP)"
                print(
                    f"  r={r}, w={w}: cap={res['capture_count']:3d}/{N} ({res['capture_frac']:.4f}) | "
                    f"theta(B)={th_s}"
                )
        bohr_results[name] = {"top_chars": [(list(x), v) for x, v in top_chars], "tilted_runs": runs}

        # 7-slice and adjacent pair-union across all axes
        ax_profiles = [slice_and_pair_union_profile(pts, m, axis=ax) for ax in range(n)]
        slice_results[name] = ax_profiles
        best_ax = min(ax_profiles, key=lambda d: d["max_pair_union"])
        avg_leak = float(np.mean([d["leak_2_lam1_plus_lam2"] for d in ax_profiles]))
        avg_sumG = float(np.mean([d["slab_sum_G1_over_N"] for d in ax_profiles]))
        print(
            f"  7-slices across {n} axes: avg sum(G1)/N={avg_sumG:.5f}, avg leak={avg_leak:.5f} | "
            f"min-max-pair axis={best_ax['axis']}: slices={best_ax['slice_counts']}, "
            f"pair_unions={best_ax['pair_union_counts']} (max={best_ax['max_pair_union']}), "
            f"pair_cov12={ [round(x, 4) for x in best_ax['pair_cov12_range']] }"
        )

    out_path = C7_NEW_MATH / "cycle4" / "coder" / "probe_tilted_bohr_results.json"
    out_path.write_text(
        json.dumps(
            {
                "bohr": bohr_results,
                "slices": slice_results,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
