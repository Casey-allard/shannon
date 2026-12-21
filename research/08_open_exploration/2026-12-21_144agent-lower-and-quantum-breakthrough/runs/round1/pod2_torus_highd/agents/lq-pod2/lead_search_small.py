#!/usr/bin/env python3
"""Lead quick search: subgroups R <= (Z/M)^d of order M with exact cyclic min-max norm >= ceil(2M/7).

Squarefree M: R = sum_p (M/p) * span_Fp(a_p), one projective nonzero a_p per prime p|M.
Each such R gives a lattice torus packing with M points x = 7 r / (2M) in (R/(7/2)Z)^d.
"""
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
D_THRESH = {3: 35, 4: 113, 5: 368, 6: 1198, 7: 3904, 8: 12721}


def factor_squarefree(M):
    fac = []
    x = M
    p = 2
    while p * p <= x:
        if x % p == 0:
            fac.append(p)
            x //= p
            if x % p == 0:
                return None
        p += 1
    if x > 1:
        fac.append(x)
    return fac


def projective_vectors(p, d):
    """All nonzero vectors in F_p^d up to scaling, as int arrays shape (N,d)."""
    # normalize first nonzero coordinate to 1
    rows = []
    for first in range(d):
        prefix = np.zeros(first, dtype=np.int64)
        # enumerate remaining d-first-1 coords in F_p
        if d - first - 1 == 0:
            v = np.zeros((1, d), dtype=np.int64)
            v[0, first] = 1
            rows.append(v)
        else:
            rest = np.array(list(itertools.product(range(p), repeat=d - first - 1)), dtype=np.int64)
            v = np.zeros((len(rest), d), dtype=np.int64)
            v[:, first] = 1
            v[:, first + 1:] = rest
            rows.append(v)
    return np.concatenate(rows, axis=0)


def subgroup_elements(M, primes, alphas, d):
    """All elements r of R subset (Z/M)^d as int64 array (M,d)."""
    # start with zero
    arr = np.zeros((1, d), dtype=np.int64)
    for p, a in zip(primes, alphas):
        coef = (M // p)
        t = np.arange(p, dtype=np.int64)[:, None]
        gen = (coef * a.astype(np.int64))[None, :]
        new = (arr[:, None, :] + (t * gen)[None, :, :]).reshape(-1, d) % M
        arr = new
    return arr


def min_cyc_max(R, M):
    d = R.shape[1]
    cyc = np.minimum(R, M - R)
    mx = cyc.max(axis=1)
    mx[0] = M  # ignore zero element
    return int(mx.min())


def search_d(M, d, max_seconds=60.0, seed=0, rng=None, verbose=True):
    fac = factor_squarefree(M)
    if fac is None:
        return None
    rng = rng or np.random.default_rng(seed)
    D = (2 * M + 6) // 7
    pvs = [projective_vectors(p, d) for p in fac]
    total = 1
    for v in pvs:
        total *= len(v)
    if verbose:
        print(f"d={d} M={M} primes={fac} combos={total} D={D}", flush=True)
    best = (-1, None)
    t0 = time.time()
    # random order over combos if huge; exhaustive otherwise
    if total <= 3_000_000:
        it = itertools.product(*[range(len(v)) for v in pvs])
        # iterate combos; for speed check full subgroup each time
        for ci, idx in enumerate(it):
            alphas = [pvs[j][idx[j]] for j in range(len(fac))]
            R = subgroup_elements(M, fac, alphas, d)
            mn = min_cyc_max(R, M)
            if mn > best[0]:
                best = (mn, [a.tolist() for a in alphas])
                if verbose:
                    print(f"  new best min_cyc={mn} (need {D}) alphas={best[1]}", flush=True)
            if mn >= D:
                return {"ok": True, "M": M, "d": d, "primes": fac, "alphas": best[1],
                        "min_cyc": mn, "D": D, "seconds": time.time() - t0}
            if time.time() - t0 > max_seconds:
                break
        return {"ok": False, "M": M, "d": d, "primes": fac, "best_min_cyc": best[0],
                "best_alphas": best[1], "D": D, "checked": ci + 1, "total": total,
                "seconds": time.time() - t0}
    else:
        # random sampling
        for ci in range(200000):
            idx = [int(rng.integers(len(v))) for v in pvs]
            alphas = [pvs[j][idx[j]] for j in range(len(fac))]
            R = subgroup_elements(M, fac, alphas, d)
            mn = min_cyc_max(R, M)
            if mn > best[0]:
                best = (mn, [a.tolist() for a in alphas])
                if verbose:
                    print(f"  new best min_cyc={mn} (need {D}) alphas={best[1]}", flush=True)
            if mn >= D:
                return {"ok": True, "M": M, "d": d, "primes": fac, "alphas": best[1],
                        "min_cyc": mn, "D": D, "seconds": time.time() - t0}
            if time.time() - t0 > max_seconds:
                break
        return {"ok": False, "M": M, "d": d, "primes": fac, "best_min_cyc": best[0],
                "best_alphas": best[1], "D": D, "checked": ci + 1, "total": total,
                "seconds": time.time() - t0}


def main():
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    lo = int(sys.argv[2]) if len(sys.argv) > 2 else D_THRESH[d]
    hi = int(sys.argv[3]) if len(sys.argv) > 3 else lo + 7
    secs = float(sys.argv[4]) if len(sys.argv) > 4 else 30.0
    rng = np.random.default_rng(12345 + d)
    results = []
    for M in range(lo, hi + 1):
        fac = factor_squarefree(M)
        if fac is None:
            continue
        r = search_d(M, d, max_seconds=secs, rng=rng)
        results.append(r)
        print(json.dumps(r), flush=True)
        if r and r.get("ok"):
            (HERE / f"lead_hit_d{d}_M{M}.json").write_text(json.dumps(r, indent=1))
    (HERE / f"lead_small_d{d}_{lo}_{hi}.json").write_text(json.dumps(results, indent=1))


if __name__ == "__main__":
    main()
