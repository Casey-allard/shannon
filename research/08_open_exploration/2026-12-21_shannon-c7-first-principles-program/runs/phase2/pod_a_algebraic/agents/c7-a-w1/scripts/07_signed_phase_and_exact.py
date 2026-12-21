#!/usr/bin/env python3
"""Exact N7 checks + exhaustive signed matching variants + phase samples."""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"


def n7():
    N = np.zeros((14, 14), dtype=int)
    for i in range(7):
        N[2*i, 2*i] = N[2*i+1, 2*i+1] = 1
        u, v = 2*i, 2*((i+1) % 7) + 1
        N[u, v] = N[v, u] = 1
    return N


def pair_blocks_from_signs(signs):
    """7 disjoint coordinate pairs (u, v); each 2x2 block [[1,a],[b,1]]."""
    N = np.zeros((14, 14), dtype=float)
    pairs = []
    for i in range(7):
        u, v = 2*i, 2*((i+1) % 7) + 1
        pairs.append((u, v))
    for (u, v), (a, b) in zip(pairs, signs):
        N[u, u] = N[v, v] = 1.0
        N[u, v] = a
        N[v, u] = b
    return N, pairs


def score_sv(s, p):
    return float(np.sum(np.where(s > 1e-10, s, 0.0) ** p) / 2.0)


def main():
    N = n7()
    s = np.linalg.svd(N, compute_uv=False)
    N2_res = np.max(np.abs(N @ N - 2 * N))
    # exact rank over Q by modular rank
    def mod_rank(M, p):
        A = [row[:] for row in M.tolist()]
        n, r = len(A), len(A[0])
        rank = 0
        for c in range(r):
            piv = None
            for i in range(rank, n):
                if A[i][c] % p:
                    piv = i; break
            if piv is None:
                continue
            A[rank], A[piv] = A[piv], A[rank]
            inv = pow(int(A[rank][c] % p), p - 2, p)
            A[rank] = [(v * inv) % p for v in A[rank]]
            for i in range(n):
                if i != rank and A[i][c] % p:
                    f = A[i][c] % p
                    A[i] = [(x - f * y) % p for x, y in zip(A[i], A[rank])]
            rank += 1
        return rank

    ranks_mod = {str(p): mod_rank(N, p) for p in (1000000007, 1000003, 998244353)}

    # exhaustive signed matching patterns: each pair (a,b) in {+-1}^2
    ps = [0.005, 0.02, 0.1, 0.5]
    best = {str(p): (1e9, None, None) for p in ps}
    vals_by_pattern = {}
    for bits in itertools.product((1, -1), repeat=14):
        signs = [(bits[2*i], bits[2*i+1]) for i in range(7)]
        M, _ = pair_blocks_from_signs(signs)
        sv = np.linalg.svd(M, compute_uv=False)
        key = None
        for p in ps:
            v = score_sv(sv, p)
            if v < best[str(p)][0]:
                best[str(p)] = (v, bits, sv.tolist())
        # classify by number of anti-aligned pairs
        anti = sum(1 for a, b in signs if a != b)
        vals_by_pattern.setdefault(anti, set()).update(
            [round(score_sv(sv, p) - (3.5 * 2 ** p), 10) for p in ps])
    # Note: anti-aligned pairs each have singular values sqrt2,sqrt2 (contribution
    # 2*(sqrt2)^p vs 2^p for aligned); all aligned is the minimum for p<1.
    print("N7 N^2-2N max", N2_res, "ranks_mod", ranks_mod, "max singular dev",
          float(np.max(np.abs(s - np.array([2]*7 + [0]*7)))), flush=True)
    print("best signed values", {k: (v[0], v[1]) for k, v in best.items()}, flush=True)
    print("anti-aligned deviations", {k: sorted(v) for k, v in vals_by_pattern.items()}, flush=True)

    # random unit-phase variants of the 7 pair blocks
    rng = np.random.default_rng(99)
    phase_min = {str(p): 1e9 for p in ps}
    phase_min_vs_n7 = {str(p): 1e9 for p in ps}
    for _ in range(2000):
        signs = []
        for i in range(7):
            ph = rng.uniform(0, 2 * math.pi)
            a = np.exp(0.5j * ph)
            b = np.exp(0.5j * ph)  # product phase phi
            # could also independent phases; test independent below
            signs.append((a, b))
        M, pairs = pair_blocks_from_signs([(1, 1)] * 7)  # dummy
        M = np.zeros((14, 14), dtype=complex)
        for (u, v), (a, b) in zip(pairs, signs):
            M[u, u] = M[v, v] = 1
            M[u, v] = a; M[v, u] = b
        sv = np.linalg.svd(M, compute_uv=False)
        for p in ps:
            v = score_sv(sv, p)
            phase_min[str(p)] = min(phase_min[str(p)], v)
            phase_min_vs_n7[str(p)] = min(phase_min_vs_n7[str(p)], v - 3.5 * 2 ** p)
    print("phase min", phase_min, "min minus N7", phase_min_vs_n7, flush=True)

    out = {
        "N7": {
            "matrix": N.tolist(),
            "N2_minus_2N_max_abs": int(N2_res),
            "modular_ranks": ranks_mod,
            "singular_values_float": [float(x) for x in s],
            "exact_singular_values": "2 (mult 7), 0 (mult 7)",
            "G_p_formula": "(7/2)*2^p",
            "G_p_values": {str(p): 3.5 * 2 ** p for p in ps},
        },
        "signed_matching": {
            "count_patterns": 4 ** 7,
            "best": {k: {"value": v[0], "bits": v[1],
                         "singular_values": v[2]} for k, v in best.items()},
            "anti_aligned_deviations_from_N7": {str(k): sorted(v) for k, v in vals_by_pattern.items()},
            "conclusion": "aligned (a=b=+-1) gives N7 value (7/2)2^p; anti-aligned pair gives sqrt2,sqrt2 and larger sum for 0<p<=1",
        },
        "phase_samples": {"n": 2000, "min_values": phase_min,
                          "min_minus_N7": phase_min_vs_n7},
    }
    (OUT / "07_signed_phase_and_exact.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "07_signed_phase_and_exact.json", flush=True)


if __name__ == "__main__":
    main()
