#!/usr/bin/env python3
"""Simulated-annealing / local search for cyclic lattice packings (rank-1 superlattices).

Cyclic R = <a> mod M, a in (Z/M)^d, gcd(a_1,...,a_d,M)=1.
rmin(a) = min_{1<=k<M} max_i min(k a_i mod M, M - k a_i mod M).
Valid torus packing iff 7*rmin >= 2M.
"""
from __future__ import annotations
import argparse, json, math, time
import numpy as np

def rmin_cyclic(a, M):
    a = np.asarray(a, dtype=np.int64) % M
    k = np.arange(1, M, dtype=np.int64)[:, None]
    v = (k * a[None, :]) % M
    dist = np.minimum(v, M - v)
    mx = dist.max(axis=1)
    return int(mx.min())

def objective(a, M, T):
    """sum of squared deficits below T, plus count info."""
    a = np.asarray(a, dtype=np.int64) % M
    k = np.arange(1, M, dtype=np.int64)[:, None]
    v = (k * a[None, :]) % M
    dist = np.minimum(v, M - v)
    mx = dist.max(axis=1)
    deficits = T - mx
    pos = deficits > 0
    if not pos.any():
        return 0, 0.0, int(mx.min())
    e = float((deficits[pos].astype(np.float64) ** 2).sum())
    return int(pos.sum()), e, int(mx.min())

def search(d, M, seed=0, iters=200000, Tstart=None, Tend=0.02, verbose=False):
    rng = np.random.default_rng(seed)
    Tthr = (2 * M + 6) // 7
    def rand_a():
        while True:
            a = rng.integers(0, M, size=d, dtype=np.int64)
            if math.gcd(int(np.gcd.reduce(a)), M) == 1:
                return a
    a = rand_a()
    nb, e, f = objective(a, M, Tthr)
    best_a = a.copy(); best_bad = nb; best_e = e; best_f = f
    temp = Tstart if Tstart is not None else max(1.0, 0.02 * M)
    for it in range(iters):
        if nb == 0:
            break
        i = int(rng.integers(0, d))
        # propose perturbation
        r = rng.random()
        if r < 0.55:
            delta = int(rng.integers(-8, 9))
        elif r < 0.8:
            delta = int(rng.integers(-64, 65))
        else:
            delta = int(rng.integers(-M // 4, M // 4 + 1))
        b = a.copy()
        b[i] = (b[i] + delta) % M
        if math.gcd(int(np.gcd.reduce(b)), M) != 1:
            continue
        nb2, e2, f2 = objective(b, M, Tthr)
        accept = False
        if nb2 < nb or (nb2 == nb and e2 <= e):
            accept = True
        else:
            de = (nb2 - nb) * (Tthr * Tthr) * 1.0 + (e2 - e)
            if de > 0 and rng.random() < math.exp(-min(50.0, de / max(temp, 1e-9))):
                accept = True
        if accept:
            a, nb, e, f = b, nb2, e2, f2
            if (nb, e) < (best_bad, best_e) or (nb == best_bad and f > best_f):
                if nb < best_bad or (nb == best_bad and e < best_e) or (nb == best_bad and f > best_f):
                    best_a = a.copy(); best_bad = nb; best_e = e; best_f = f
        temp *= 0.999995
        if temp < Tend:
            temp = Tend
    exact = rmin_cyclic(best_a, M)
    return {"d": d, "M": M, "threshold_2M_over_7": 2 * M / 7, "Tceil": Tthr,
            "rmin": exact, "valid": bool(7 * exact >= 2 * M),
            "bad_count": int(best_bad), "deficit2": float(best_e),
            "a": [int(x) for x in best_a], "iters": int(it + 1)}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, default=6)
    ap.add_argument("--M", type=int, nargs="+", default=[1200])
    ap.add_argument("--iters", type=int, default=200000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()
    t0 = time.time()
    results = []
    for M in args.M:
        r = search(args.d, M, seed=args.seed + M, iters=args.iters)
        print(json.dumps(r), flush=True)
        results.append(r)
        if args.out:
            with open(args.out, "w") as f:
                json.dump(results, f, indent=1)
    print("elapsed", round(time.time() - t0, 1), flush=True)
