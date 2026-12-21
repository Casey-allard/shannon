"""library: fast symmetry orbit maps and K1 constraints for n=3.

Uses the same derivation as 01_k1_n2.py.  n=3 has Kh=1536 H-orbit variables,
19 nonzero-d orbits and 2867 distinct-triple orbits.  PSD block is 343x343.
SCS is expected to be the practical solver; values are numeric lab bounds.
"""
import itertools, json, sys, time, warnings
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import cvxpy as cp
sys.path.insert(0, str(Path(__file__).resolve().parent))
import k1_lib
from k1_lib import build_add, build_neg, point_group_perms, w_vector

HERE = Path(__file__).resolve().parent
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)

def maps_fast(n, verbose=True):
    t0 = time.time(); N = 7 ** n
    build_add(n); build_neg(n)
    perms = point_group_perms(n)
    U = np.repeat(np.arange(N, dtype=np.int64), N).reshape(N, N)
    V = np.tile(np.arange(N, dtype=np.int64), (N, 1))
    # unordered pair orbit keys
    best = np.full((N, N), N * N + 1, dtype=np.int64)
    for p in perms:
        A = p[U]; B = p[V]
        a = np.minimum(A, B); b = np.maximum(A, B)
        np.minimum(best, a * N + b, out=best)
    keys = np.unique(best.ravel()); kmap = {int(k): i for i, k in enumerate(keys)}
    orb_pair = np.searchsorted(keys, best).astype(np.int64)  # keys sorted and best values in keys
    Kh = len(keys)
    # d orbits
    bestd = np.full(N, N, dtype=np.int64)
    for p in perms: np.minimum(bestd, p, out=bestd)
    dkeys = np.unique(bestd); d_orb = np.searchsorted(dkeys, bestd).astype(np.int64)
    Kd = len(dkeys)
    # ordered pair orbit keys
    best2 = np.full((N, N), N * N + 1, dtype=np.int64)
    for p in perms:
        A = p[U]; B = p[V]
        np.minimum(best2, A * N + B, out=best2)
    valid = (U != 0) & (V != 0) & (U != V)
    keys2 = np.unique(best2[valid]); Ktr = len(keys2)
    trip_idx = np.full((N, N), -1, dtype=np.int64)
    trip_idx[valid] = np.searchsorted(keys2, best2[valid]).astype(np.int64)
    if verbose:
        print("n=%d N=%d |G|=%d Kh=%d Kd(nonzero)=%d Ktr=%d time=%.1fs"
              % (n, N, len(perms), Kh, int(Kd - 1), Ktr, time.time() - t0), flush=True)
    return {"n": n, "N": N, "perms": perms, "orb_pair": orb_pair, "Kh": Kh,
            "d_orb": d_orb, "Kd": Kd, "trip_idx": trip_idx, "Ktr": Ktr, "valid": valid}

def constraints_fast(n, s, maps):
    N = maps["N"]; Kh = maps["Kh"]; orb = maps["orb_pair"]; tr = maps["trip_idx"]
    w = w_vector(n, s); add = k1_lib._ADD[n]; neg = k1_lib._NEG[n]
    rows = []; consts = []
    row = np.zeros(Kh + 1); row[0] = -1.0; row[1 + orb[0, 0]] -= 1.0
    rows.append(row); consts.append(1.0)
    seen = set()
    for d in range(1, N):
        ko = int(maps["d_orb"][d])
        if ko in seen: continue
        seen.add(ko)
        row = np.zeros(Kh + 1); row[0] = -3.0
        row[1 + orb[0, d]] -= 2.0; row[1 + orb[d, d]] -= 1.0
        rows.append(row); consts.append(1.0 + 2.0 * w[d])
    done = np.zeros(maps["Ktr"], dtype=bool)
    for d1 in range(N):
        if d1 == 0: continue
        for d2 in range(N):
            if d2 == 0 or d2 == d1: continue
            ko = int(tr[d1, d2])
            if ko < 0 or done[ko]: continue
            done[ko] = True
            d3 = int(add[d2, neg[d1]])
            md1, md2, md3 = int(neg[d1]), int(neg[d2]), int(neg[d3])
            row = np.zeros(Kh + 1); row[0] = -3.0
            row[1 + orb[d1, d2]] -= 1.0
            row[1 + orb[md1, d3]] -= 1.0
            row[1 + orb[md2, md3]] -= 1.0
            rows.append(row); consts.append(w[d1] + w[d2] + w[d3])
    return np.vstack(rows), np.array(consts)

