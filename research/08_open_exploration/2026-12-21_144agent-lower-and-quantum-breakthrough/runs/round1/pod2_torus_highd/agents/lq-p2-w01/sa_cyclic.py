#!/usr/bin/env python3
"""Simulated annealing on cyclic d=5 lattice vectors c (R = <c> mod M).

Objective f(c) = min_{1<=k<M} max_i cyc_M(k c_i); valid packing iff
f(c) >= ceil(2M/7).  Moves change one or two coordinates of c.
"""
from __future__ import annotations
import sys, time, json, random
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


class CyclicScorer:
    def __init__(self, M):
        self.M = int(M)
        self.k = np.arange(1, self.M, dtype=np.int64)
        self.th = (2 * self.M + 6) // 7

    def f(self, c):
        c = np.asarray(c, dtype=np.int64)
        arr = (self.k[:, None] * c[None, :]) % self.M
        cyc = np.minimum(arr, self.M - arr)
        return int(cyc.max(axis=1).min())

    def f_batch(self, C):
        C = np.asarray(C, dtype=np.int64)
        k = self.k
        out = np.empty(len(C), dtype=np.int64)
        for s in range(0, len(C), 256):
            cc = C[s:s + 256]
            arr = (k[None, :, None] * cc[:, None, :]) % self.M
            cyc = np.minimum(arr, self.M - arr)
            out[s:s + 256] = cyc.max(axis=2).min(axis=1)
        return out


def anneal(M, c0, steps, seed, T0=1.5, T1=0.05, log=True):
    sc = CyclicScorer(M)
    rng = random.Random(seed)
    c = [int(x) % M for x in c0]
    f = sc.f(c)
    best = [f, c[:]]
    t0 = time.time()
    for s in range(steps):
        T = T0 * (T1 / T0) ** (s / max(1, steps - 1))
        nc = c[:]
        nm = rng.random()
        if nm < 0.7:
            j = rng.randrange(5)
            if rng.random() < 0.5:
                nc[j] = (nc[j] + rng.randint(-40, 40)) % M
            else:
                nc[j] = rng.randrange(M)
        elif nm < 0.95:
            j = rng.randrange(5)
            k2 = rng.randrange(5)
            nc[j] = (nc[j] + rng.randint(-10, 10)) % M
            nc[k2] = (nc[k2] + rng.randint(-10, 10)) % M
        else:
            # scale coordinate by unit
            j = rng.randrange(5)
            u = rng.randrange(1, M)
            nc[j] = (nc[j] * u) % M
        g = M
        for x in nc:
            g = __import__("math").gcd(g, x)
        if g != 1:
            continue
        nf = sc.f(nc)
        if nf >= f or rng.random() < np.exp((nf - f) / T):
            c, f = nc, nf
            if f > best[0]:
                best = [f, c[:]]
                if log:
                    print("M", M, "step", s, "f", f, "th", sc.th,
                          "T", round(T, 3), "c", c, "elapsed", round(time.time() - t0, 1), flush=True)
                if f >= sc.th:
                    break
    return best, sc.th


if __name__ == "__main__":
    M = int(sys.argv[1])
    steps = int(sys.argv[2])
    seed = int(sys.argv[3])
    starts = sys.argv[4]
    sc0 = [int(x) for x in starts.split(",")]
    best, th = anneal(M, sc0, steps, seed)
    print("FINAL M", M, "best", best, "th", th, "ok", best[0] >= th, flush=True)
    with open(HERE / f"sa_cyclic_M{M}_s{seed}.json", "w") as fh:
        json.dump({"M": M, "best_f": best[0], "best_c": best[1], "threshold": th,
                   "ok": best[0] >= th}, fh, indent=1)
