#!/usr/bin/env python3
"""Search for exact rational LATTICE packings on (R/(7/2)Z)^7.

A lattice packing with denominator q (q even) corresponds to a finite
subgroup H <= Z_n^7, n = 7q/2, with minimum cyclic Lee distance >= q:
    for all nonzero x in H: some coordinate i has min(x_i, n-x_i) >= q.
Size M = |H|, points y_i = x_i / q in [0, 7/2).

For composite n (squarefree parts) Z_n^7 splits as product of Z_p^7.
We randomly sample subspaces of each factor and count "bad" elements.
"""
from __future__ import annotations
import itertools
import sys
import time
import numpy as np

TAB_CACHE = {}


def crt_table(primes):
    """table indexed by tuple of residues (mod each prime) -> value mod prod."""
    n = 1
    for p in primes:
        n *= p
    shape = tuple(primes)
    T = np.zeros(shape, dtype=np.int16)
    for vals in itertools.product(*[range(p) for p in primes]):
        x = 0
        for r, p in zip(vals, primes):
            M = n // p
            inv = pow(M, -1, p)
            x = (x + r * M * inv) % n
        T[vals] = x
    return T, n


def subspace_elements(G, p):
    """All elements of row space of G (k,7) over F_p: array (p^k,7) int16."""
    k = G.shape[0]
    if k == 0:
        return np.zeros((1, 7), dtype=np.int16)
    # iterate coefficients in base p
    idx = np.arange(p ** k, dtype=np.int64)
    C = np.empty((p ** k, k), dtype=np.int16)
    q = idx.copy()
    for j in range(k):
        C[:, j] = (q % p).astype(np.int16)
        q //= p
    E = (C.astype(np.int32) @ G.astype(np.int32)) % p
    return E.astype(np.int16)


def bad_count_multi(E_list, primes, n, q_need):
    """E_list: list of arrays (N_p,7) of residues for each prime factor.
    Count nonzero combined elements with all coords cyclic < q_need."""
    T = TAB_CACHE[tuple(primes)][0]
    # full cartesian product of component elements
    allE = [np.arange(e.shape[0]) for e in E_list]
    grids = np.meshgrid(*allE, indexing="ij")
    flat = [g.ravel() for g in grids]
    M = flat[0].shape[0]
    # build X in chunks
    bad = 0
    zero = 0
    CH = 200000
    for s in range(0, M, CH):
        e = slice(s, s + CH)
        idx = tuple(flat[t][e] for t in range(len(primes)))
        # values per prime coordinate
        Xs = []
        for t, p in enumerate(primes):
            Xs.append(E_list[t][flat[t][e]])
        # CRT coordinatewise via table lookup: T index for each coordinate
        X = T[tuple(Xs[t] for t in range(len(primes)))]
        cyc = np.minimum(X, n - X)
        good = (cyc >= q_need).any(axis=1)
        iszero = (X == 0).all(axis=1)
        bad += int((~good & ~iszero).sum())
        zero += int(iszero.sum())
    return bad, M - zero


def sample_candidate(primes, dims, n, q_need, nsamples=2000, seed=0, report_every=200):
    rng = np.random.default_rng(seed)
    best = None
    t0 = time.time()
    hist = {}
    for it in range(nsamples):
        E_list = []
        for p, k in zip(primes, dims):
            if k == 0:
                E_list.append(np.zeros((1, 7), dtype=np.int16))
            else:
                while True:
                    G = rng.integers(0, p, size=(k, 7), dtype=np.int16)
                    E = subspace_elements(G, p)
                    if np.unique(E, axis=0).shape[0] == p ** k:
                        break
                E_list.append(E)
        b, nz = bad_count_multi(E_list, primes, n, q_need)
        hist[b] = hist.get(b, 0) + 1
        if best is None or b < best[0]:
            best = (b, nz, [e.copy() for e in E_list], it)
            print(f"  [{primes} dims={dims}] it={it} best bad={b} (nz={nz}) t={time.time()-t0:.1f}", flush=True)
        if b == 0:
            print("FOUND ZERO", primes, dims, n, q_need, "it", it, flush=True)
            return best, hist
    print("hist min..:", sorted(hist.items())[:6], flush=True)
    return best, hist


if __name__ == "__main__":
    T, n = crt_table((2, 3, 7))
    TAB_CACHE[(2, 3, 7)] = (T, n)
    # n=42 (q=12): candidates
    # 3969 = 3^4 * 7^2 -> dims (0,4,2)
    # 4032 = 2^6 * 3^2 * 7 -> (6,2,1)
    # 4116 = 2^2 * 3 * 7^3 -> (2,1,3)
    # 4374 = 2 * 3^7 -> (1,7,0)
    cands = [
        ((2, 3, 7), (0, 4, 2), 42, 12),
        ((2, 3, 7), (6, 2, 1), 42, 12),
        ((2, 3, 7), (2, 1, 3), 42, 12),
        ((2, 3, 7), (1, 7, 0), 42, 12),
    ]
    which = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    ns = int(sys.argv[2]) if len(sys.argv) > 2 else 500
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    primes, dims, n, q_need = cands[which]
    best, hist = sample_candidate(primes, dims, n, q_need, nsamples=ns, seed=seed)
    print("BEST", best[0], best[1], "hist", sorted(hist.items())[:10])
    np.save(f"lat_best_{which}_{seed}.npy", np.array([best[2][0], best[2][1], best[2][2]], dtype=object), allow_pickle=True)
