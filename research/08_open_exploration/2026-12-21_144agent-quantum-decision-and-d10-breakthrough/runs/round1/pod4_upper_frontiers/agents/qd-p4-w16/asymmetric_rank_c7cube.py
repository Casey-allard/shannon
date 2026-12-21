#!/usr/bin/env python3
"""
asymmetric_rank_c7cube.py -- qd-p4-w16.

Exact linear-algebra screen of the translation-invariant closed-clique
3-tensor lift on C7^{boxtimes d}, d=1,2,3 (343 vertices at d=3),
over F_2, F_3 and F_7.

Objects
-------
G_d = C7^{boxtimes d} = Cayley graph on (Z/7Z)^d with connection set
      S0 = {-1,0,1}^d (closed neighbourhood of 0; |S0|=3^d).
T_d(x,y,z) = 1  iff x,y,z are pairwise equal-or-adjacent (a closed clique),
            0  otherwise.
T_d is translation invariant: T_d(x,y,z) = f(y-x, z-x), with f supported on
pairs (u,v) in S0^2 with v-u in S0.  At d=3 the support has 7^6 = 117649 triples.

Bound used
----------
For a closed-clique 3-tensor T over a field F, restrict the mode-1
flattening Fl_1(T) (rows x, columns (y,z)) to an independent set I:
T(x,y,y) = 0 for distinct x,y in I and T(x,x,x) != 0, so Fl_1(T)
contains a |I| x |I| diagonal non-singular submatrix.  Hence
      alpha(G) <= rank_F Fl_1(T).
Equivalently, a rank-r mode-1 flattening gives an explicit decomposition
T = sum_{a=1}^r u_a(x) A_a(y,z) into r slices, and the subset-partition
lemma (Cycle-20 Thm S20.2) yields alpha(G) <= r.  Note rank(Fl_1) is an
UPPER bound on the slice rank of T, not a lower bound.

Diagonal slice: M_T(x,y) = T(x,y,y) is a Haemers fitting matrix
(M_xx != 0, M_xy = 0 on non-edges), so rank(M_T) is also an upper bound
on alpha(G); for T_d one has M_T = B_d, the closed-neighbourhood (0/1)
matrix I + A(G_d).

All ranks below are EXACT (Gaussian elimination over the stated finite
field; no floating point, no randomised step).
"""
from __future__ import annotations
import itertools
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)


def coords_of(d: int) -> np.ndarray:
    P = 7 ** d
    idx = np.arange(P)
    c = np.empty((P, d), dtype=np.int64)
    for j in range(d):
        c[:, j] = (idx // (7 ** (d - 1 - j))) % 7
    return c


def closed_adjacency(d: int) -> np.ndarray:
    c = coords_of(d)
    D = (c[:, None, :] - c[None, :, :]) % 7
    return np.all((D == 0) | (D == 1) | (D == 6), axis=2)


def build_flattening_clique(d: int) -> np.ndarray:
    """Return (P, P*P) uint8 mode-1 flattening of the closed-clique tensor T_d."""
    P = 7 ** d
    B = closed_adjacency(d)
    rows = np.zeros((P, P * P), dtype=np.uint8)
    for x in range(P):
        nx = np.flatnonzero(B[x])
        blk = B[np.ix_(nx, nx)].astype(np.uint8)
        rows[x, (nx[:, None] * P + nx[None, :]).reshape(-1)] = blk.reshape(-1)
    return rows


def rank_f2_bitsets(rows_u8: np.ndarray) -> int:
    """Exact F_2 rank via Python-int bitsets (independent of packbits quirks)."""
    basis = {}
    for r in rows_u8:
        v = int.from_bytes(np.packbits(r).tobytes(), "big")
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                break
    return len(basis)


def rank_mod_p(A: np.ndarray, p: int) -> int:
    """Exact rank of a uint8/int matrix over F_p by Gaussian elimination."""
    M = np.array(A, dtype=np.int64) % p
    m, n = M.shape
    r = 0
    for c in range(n):
        col = M[r:, c]
        nz = np.flatnonzero(col)
        if nz.size == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            M[[r, i]] = M[[i, r]]
        piv = int(M[r, c])
        if piv != 1:
            M[r] = (M[r] * pow(piv, -1, p)) % p
        colv = M[r + 1:, c]
        nzr = np.flatnonzero(colv)
        if nzr.size:
            M[r + 1 + nzr] = (M[r + 1 + nzr] - np.outer(colv[nzr], M[r])) % p
        r += 1
        if r == m:
            break
    return r


def main():
    res = {"script": Path(__file__).name, "exact": True, "rank_field": "F2,F3,F7"}
    t0 = time.time()
    # calibration at d=1 and d=2, main object d=3
    for d in (1, 2, 3):
        P = 7 ** d
        B = closed_adjacency(d)
        F = build_flattening_clique(d)
        t1 = time.time()
        ranks = {}
        if d <= 2:
            # small enough for all three fields with direct elimination
            ranks["F2"] = rank_mod_p(F, 2)
            ranks["F3"] = rank_mod_p(F, 3)
            ranks["F7"] = rank_mod_p(F, 7)
        else:
            ranks["F2"] = rank_f2_bitsets(F)
            ranks["F3"] = rank_mod_p(F, 3)
            ranks["F7"] = rank_mod_p(F, 7)
        diag = {"F2": rank_mod_p(B, 2), "F3": rank_mod_p(B, 3), "F7": rank_mod_p(B, 7)}
        rec = {
            "d": d,
            "vertices": P,
            "closed_degree": int(B.sum(axis=1)[0]),
            "flattening_shape": list(F.shape),
            "support_nnz": int(F.sum()),
            "flattening_rank": ranks,
            "diagonal_slice_matrix_rank": diag,
            "elapsed_s": round(time.time() - t1, 3),
        }
        if d == 3:
            # structural counts: maximal cliques are translates of {0,1}^3
            # number of closed-clique triples = support_nnz = 7^6
            rec["support_nnz_equals_7pow6"] = (rec["support_nnz"] == 7 ** 6)
            rec["max_clique_size"] = 8
            rec["clique_partition_lower_bound"] = -(-P // 8)
        res[f"d{d}"] = rec
        print(json.dumps(rec, sort_keys=True), flush=True)

    res["targets"] = {
        "alpha_C7cube": 33,
        "theta_C7": 3.3176672073940954,
        "theta_C7_cube": 3.3176672073940954 ** 3,
        "baseline_C7": 3.2588407547461085,
        "baseline_C7_cube": 3.2588407547461085 ** 3,
        "fractional_Haemers_C7cube": 3.5 ** 3,
        "disjoint_clique_partition_lower_bound_C7cube": -(-343 // 8),
    }
    res["targets"]["theta_C7_cube_repr"] = repr(3.3176672073940954 ** 3)
    res["targets"]["baseline_C7_cube_repr"] = repr(3.2588407547461085 ** 3)
    res["elapsed_s"] = round(time.time() - t0, 3)
    (OUT / "exact_ranks.json").write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print("SUMMARY", json.dumps(res["targets"], sort_keys=True), flush=True)
    print("DONE", res["elapsed_s"], "s", flush=True)


if __name__ == "__main__":
    main()
