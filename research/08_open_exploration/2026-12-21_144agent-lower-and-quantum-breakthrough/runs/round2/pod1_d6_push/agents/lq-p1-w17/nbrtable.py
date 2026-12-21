"""Full neighbourhood index table for Z_7^6: TAB[v] = flat indices of N[v]
(729 int32 entries per vertex; 117649*729*4 = 343 MB).

Usage (benchmark):
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error nbrtable.py
"""
import itertools
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z7lib as Z

D = 6
TOT = 7 ** D
W6 = 7 ** np.arange(D - 1, -1, -1, dtype=np.int64)
OFF = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int8)  # (729,6)
DW = (OFF.astype(np.int64) * W6).sum(axis=1)
POW3 = 3 ** np.arange(D)


def chunk_keys(vals):
    """boundary key for flat indices vals: digit 1 if coord==0, 2 if coord==6."""
    dig = Z.decode(vals)
    k = ((dig == 0).astype(np.int64) * 1 + (dig == 6).astype(np.int64) * 2) @ POW3
    return k


def build_corr():
    """corr[key] = array over 729 offsets of the wrapped-index correction."""
    corr = np.zeros((3 ** D, 3 ** D), dtype=np.int32)
    keys = np.arange(3 ** D)
    for j in range(D):
        bj = (keys // (3 ** j)) % 3
        lo = np.flatnonzero(OFF[:, j] == -1)
        hi = np.flatnonzero(OFF[:, j] == 1)
        rows_lo = np.flatnonzero(bj == 1)
        rows_hi = np.flatnonzero(bj == 2)
        corr[np.ix_(rows_lo, lo)] += np.int32(7 * W6[j])
        corr[np.ix_(rows_hi, hi)] -= np.int32(7 * W6[j])
    return corr


def build_table(chunk=8192):
    t0 = time.time()
    corr = build_corr()
    TAB = np.empty((TOT, 3 ** D), dtype=np.int32)
    allv = np.arange(TOT, dtype=np.int64)
    keys_all = chunk_keys(allv)
    for s in range(0, TOT, chunk):
        e = min(s + chunk, TOT)
        blk = np.arange(s, e, dtype=np.int64)
        c = corr[keys_all[s:e]].astype(np.int64)  # (n,729)
        tmp = blk[:, None] + DW[None, :] + c
        assert tmp.min() >= 0 and tmp.max() < TOT
        TAB[s:e] = tmp.astype(np.int32)
    print(f"TAB built shape={TAB.shape} dtype={TAB.dtype} bytes={TAB.nbytes} in {time.time()-t0:.2f}s",
          flush=True)
    return TAB


def check_table(TAB, pts):
    nbr = Z.Nbr()
    coords = Z.decode(Z.encode(pts))
    for i in range(min(len(pts), 300)):
        v = int(Z.encode(pts[i:i + 1])[0])
        nf = nbr(v, coords[i])
        a = np.sort(TAB[v].astype(np.int64))
        b = np.sort(nf)
        assert np.array_equal(a, b), ("table mismatch at", i)
    print("TAB correctness OK against Nbr on 300 points")


if __name__ == '__main__':
    TAB = build_table()
    HERE = os.path.dirname(os.path.abspath(__file__))
    R2 = os.path.normpath(os.path.join(HERE, '..', '..'))
    pts = Z.load_points(os.path.join(R2, 'START_d6_M1120.json'))
    check_table(TAB, pts)
    v = int(Z.encode(pts[0:1])[0])
    nf = TAB[v]
    F = Z.build_forb_idx(Z.encode(pts)).astype(np.int16)
    t = time.time()
    for i in range(1000):
        F[nf] -= 1
    print(f"TAB[nf] += op: {(time.time()-t)*1e6/1000:.2f} us/op")
    print("mem table MB", TAB.nbytes / 1e6)
