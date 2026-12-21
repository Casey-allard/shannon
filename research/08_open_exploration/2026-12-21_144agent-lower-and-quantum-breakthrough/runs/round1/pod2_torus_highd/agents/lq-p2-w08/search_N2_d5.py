#!/usr/bin/env python3
"""Search Z_14-lattice packings in the d=5 torus (scaled T=(R/7Z)^5).

A finite subgroup H <= (Z_14)^5 of order 392 = 2^3 * 7^2 splits under
(Z_14)^5 = F_2^5 x F_7^5 as H_2 x H_7 with dim H_2=3, dim H_7=2.
Scaled separation >= 2 means every nonzero h has some coordinate
k_i in {4,5,6,7,8,9,10} mod 14.
Under CRT (u mod 2, v mod 7):
  allowed: (u_i=0 & v_i in A0={1,3,4,6}) or (u_i=1 & v_i in A1={0,2,5}).
  forbidden at i: (u_i=0 & v_i in E0={0,2,5}) or (u_i=1 & v_i in E1={1,3,4,6}).

We enumerate all 3-dim subspaces H_2 <= F_2^5 and test all 2-dim subspaces
H_7 <= F_7^5 against the union of forbidden boxes.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

A0 = {1, 3, 4, 6}
A1 = {0, 2, 5}
E0 = np.array([0, 2, 5], dtype=np.int64)
E1 = np.array([1, 3, 4, 6], dtype=np.int64)


def rref_spaces(p, n, r):
    """All r-dim subspaces of F_p^n as canonical RREF matrices (list of arrays)."""
    out = []
    for piv in itertools.combinations(range(n), r):
        free_pos = []
        # row i: zeros before piv[i], 1 at piv[i]; zeros at other pivot columns;
        # free entries only in columns > piv[i] excluding pivot columns.
        for i in range(r):
            for c in range(piv[i] + 1, n):
                if c not in piv:
                    free_pos.append((i, c))
        for vals in itertools.product(range(p), repeat=len(free_pos)):
            M = np.zeros((r, n), dtype=np.int64)
            for i, c in enumerate(piv):
                M[i, c] = 1
            for (i, c), val in zip(free_pos, vals):
                M[i, c] = val
            out.append(M)
    return out


def encode(v, n, p):
    mult = p ** np.arange(n, dtype=np.int64)
    return np.asarray(v, dtype=np.int64) @ mult


def main():
    t0 = time.time()
    d = 5
    # ---- H_2: 3-dim subspaces of F_2^5 ----
    H2_list = rref_spaces(2, d, 3)
    print("dim3 subspaces of F_2^5 (RREF count):", len(H2_list), flush=True)
    # ---- H_7: 2-dim subspaces of F_7^5 ----
    H7_mats = rref_spaces(7, d, 2)
    print("dim2 subspaces of F_7^5 (RREF count):", len(H7_mats), flush=True)
    n7 = 7 ** d
    pow7 = 7 ** np.arange(d, dtype=np.int64)
    # nonzero elements of each H_7 (48 each)
    combos = np.array([(a, b) for a in range(7) for b in range(7)
                       if not (a == 0 and b == 0)], dtype=np.int64)  # (48,2)
    H7_vec = np.stack([(combos @ M.astype(np.int64)) % 7 for M in H7_mats]).astype(np.int8)  # (N7,48,5)
    H7_enc = (H7_vec @ pow7)  # (N7,48)
    print("built H7 arrays", H7_enc.shape, f"{time.time()-t0:.1f}s", flush=True)

    H2_combos = np.array([(a, b, c) for a in range(2) for b in range(2)
                          for c in range(2) if (a, b, c) != (0, 0, 0)],
                         dtype=np.int64)  # (7,3)
    # vectorized add-all: for each H2, nonzero elements
    E0grid = np.stack(np.meshgrid(*([E0] * d), indexing="ij"), -1).reshape(-1, d)
    E1grid = np.stack(np.meshgrid(*([E1] * d), indexing="ij"), -1).reshape(-1, d)
    box_E0_enc = E0grid @ pow7  # (3^5,)
    solutions = []
    for hi, M2 in enumerate(H2_list):
        t1 = time.time()
        u_nz = (H2_combos @ M2.astype(np.int64)) % 2  # (7,5)
        F = np.zeros(n7, dtype=bool)
        F[box_E0_enc] = True   # pair (u=0, v): forbidden iff v all in E0
        for u in u_nz:
            mask = (u == 1)
            # build all v: coordinates on support from E1 (4 choices), off from E0 (3)
            supp = np.nonzero(mask)[0]
            off = np.nonzero(~mask)[0]
            grids = []
            for j in range(d):
                grids.append(E1 if mask[j] else E0)
            V = np.stack(np.meshgrid(*grids, indexing="ij"), -1).reshape(-1, d)
            F[V @ pow7] = True
        F[0] = False  # zero difference is exempt
        # test all H7: no nonzero element in F
        bad = F[H7_enc].any(axis=1)
        good_idx = np.nonzero(~bad)[0]
        if len(good_idx):
            print(f"H2[{hi}] Fsize={int(F.sum())} found {len(good_idx)} good H7; first={good_idx[0]} ({time.time()-t1:.2f}s)", flush=True)
            for gi in good_idx[:5]:
                solutions.append((hi, int(gi), M2.tolist(), H7_mats[int(gi)].tolist()))
            if len(solutions) >= 20:
                break
        elif hi % 10 == 0:
            print(f"H2[{hi}] Fsize={int(F.sum())} none ({time.time()-t1:.2f}s)", flush=True)
    print("total solutions found:", len(solutions), f"time={time.time()-t0:.1f}s")
    Path("candidates").mkdir(exist_ok=True)
    Path("candidates/N2_d5_solutions.json").write_text(json.dumps(solutions, indent=1))
    # Build explicit H for the first solution and verify separation exactly
    if solutions:
        hi, gi, M2, M7 = solutions[0]
        M2 = np.array(M2, dtype=np.int64); M7 = np.array(M7, dtype=np.int64)
        u_nz = (H2_combos @ M2) % 2
        v_nz = (combos @ M7) % 7
        ks = []
        for u in [np.zeros(d, dtype=np.int64)] + list(u_nz):
            for v in [np.zeros(d, dtype=np.int64)] + list(v_nz):
                # CRT k mod 14: k ≡ u (mod2), k ≡ v (mod7)
                k = (v + 7 * ((u - v) % 2)) % 14
                ks.append(k)
        ks = np.unique(np.array(ks, dtype=np.int64), axis=0)
        print("built H of order", len(ks))
        nz = ks[np.any(ks != 0, axis=1)]
        ok = np.all(np.any((nz >= 4) & (nz <= 10), axis=1))
        print("all nonzero have coord in [4,10]:", bool(ok))
        # torus witness coordinates x = k/4 mod 7/2 (k in 0..13 -> k/4 in [0,3.25])
        from fractions import Fraction
        pts = [[Fraction(int(k), 4) for k in row] for row in ks]
        meta = {"d": d, "N": 2, "order": int(len(ks)),
                "H2": M2.tolist(), "H7": M7.tolist(),
                "verified_dist": bool(ok)}
        Path("candidates/N2_d5_H.json").write_text(json.dumps(meta, indent=1))
        np.save("candidates/N2_d5_H.npy", ks)
        # also floor-snapped discrete code
        disc = (np.floor(np.array([[float(k) / 2 for k in row] for row in ks])) % 7).astype(np.int64)
        disc = np.unique(disc, axis=0)
        print("floor-snap discrete size:", len(disc))
        np.save("candidates/N2_d5_disc_snap.npy", disc)


if __name__ == "__main__":
    main()
