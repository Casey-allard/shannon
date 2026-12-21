#!/usr/bin/env python3
"""
ansatz_ranks.py -- qd-p4-w16.

Exact ranks over F_2, F_3, F_7 of the C7^3-invariant (D7 wr S3-symmetric)
fitting-matrix ansatz

    M(c1,c2,c3) = I + c1 A1 + c2 A2 + c3 A3,

where A_k has entry 1 when the difference of two vertices of (Z/7Z)^3 has
exactly k nonzero coordinates, all in {-1,+1} (k=1,2,3).  Every such M is a
Haemers fitting matrix for C7^{boxtimes 3}: diagonal 1, off-diagonal 0 on all
non-edges (differences outside {-1,0,1}^3).  rank(M) is therefore an upper
bound on alpha(C7^{boxtimes 3}) and on minrank_F(C7^{boxtimes 3}).

Run:
    python3 -B -W error ansatz_ranks.py           # F2, F3 exhaustive (fast)
    python3 -B -W error ansatz_ranks.py --f7      # also F7 exhaustive (~2 min)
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
P = 343
c = np.array([(i // 49, (i // 7) % 7, i % 7) for i in range(P)], dtype=np.int64)
D = (c[:, None, :] - c[None, :, :]) % 7
closed = np.all((D == 0) | (D == 1) | (D == 6), axis=2)
k = ((D == 1) | (D == 6)).sum(axis=2)
I = np.eye(P, dtype=np.int64)
As = [np.where(closed & (k == j), 1, 0).astype(np.int64) for j in (1, 2, 3)]


def rank_mod_p(A: np.ndarray, p: int) -> int:
    M = np.array(A, dtype=np.int64) % p
    m, n = M.shape
    r = 0
    for col in range(n):
        nz = np.flatnonzero(M[r:, col])
        if nz.size == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            M[[r, i]] = M[[i, r]]
        piv = int(M[r, col])
        if piv != 1:
            M[r] = (M[r] * pow(piv, -1, p)) % p
        colv = M[r + 1:, col]
        nzr = np.flatnonzero(colv)
        if nzr.size:
            M[r + 1 + nzr] = (M[r + 1 + nzr] - np.outer(colv[nzr], M[r])) % p
        r += 1
        if r == m:
            break
    return r


def sweep(p: int):
    t0 = time.time()
    hist = {}
    best = None
    arg = None
    for c1, c2, c3 in itertools.product(range(p), repeat=3):
        r = rank_mod_p(I + c1 * As[0] + c2 * As[1] + c3 * As[2], p)
        hist[r] = hist.get(r, 0) + 1
        if best is None or r < best:
            best, arg = r, [c1, c2, c3]
    return {
        "field_size": p,
        "min_rank": best,
        "argmin_c1_c2_c3": arg,
        "rank_histogram": {str(k): v for k, v in sorted(hist.items())},
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    fields = [2, 3] + ([7] if "--f7" in sys.argv else [])
    out = {"ansatz": "I + c1*A1 + c2*A2 + c3*A3 on C7^3", "fields": []}
    for p in fields:
        rec = sweep(p)
        out["fields"].append(rec)
        print(json.dumps(rec, sort_keys=True), flush=True)
    # diagonal closed-neighbourhood B=I+A1+A2+A3 ranks as reference
    B = I + As[0] + As[1] + As[2]
    out["closed_neighbourhood_rank"] = {str(p): rank_mod_p(B, p) for p in (2, 3, 7)}
    name = "ansatz_ranks_f7.json" if "--f7" in sys.argv else "ansatz_ranks_quick.json"
    (OUT / name).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("CLOSED_NEIGHBOURHOOD_RANK", out["closed_neighbourhood_rank"], flush=True)


if __name__ == "__main__":
    main()
