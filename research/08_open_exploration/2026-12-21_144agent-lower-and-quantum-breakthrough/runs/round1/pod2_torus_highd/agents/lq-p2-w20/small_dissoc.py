#!/usr/bin/env python3
"""Exact max dissociated subset size in F_7^n for n=1,2 (3 maybe)."""
import numpy as np, itertools, sys, time

def max_dissoc(n, verbose=True):
    G = 7**n
    POW = 7**np.arange(n, dtype=np.int64)
    DIG = np.zeros((G, n), dtype=np.int16)
    t = np.arange(G)
    for j in range(n):
        DIG[:, j] = t % 7; t //= 7
    def enc(Y): return Y @ POW
    best = [0]; bestset = [None]
    t0 = time.time()
    nodes = [0]
    def dfs(start, S, cols):
        nodes[0] += 1
        if len(cols) > best[0]:
            best[0] = len(cols); bestset[0] = list(cols)
            if verbose: print("n", n, "new best", best[0], bestset[0], "nodes", nodes[0], "elapsed", round(time.time()-t0,1), flush=True)
        # difference set S-S
        D = np.zeros(G, dtype=bool)
        # compute via digits
        SD = DIG[S]
        dif = (SD[:, None, :] - SD[None, :, :]) % 7
        D[enc(dif.reshape(-1, n))] = True
        for c in range(start, G):
            if D[c]: continue
            # new subset sums
            newS = enc((DIG[S] + DIG[c]) % 7)
            S2 = np.concatenate([S, newS])
            if np.unique(S2).size == S2.size:
                dfs(c+1, S2, cols+[c])
    dfs(1, np.zeros(1, dtype=np.int64), [])
    return best[0], bestset[0], nodes[0]

if __name__ == "__main__":
    for n in [1,2]:
        t0=time.time(); print("MAX n=", n, max_dissoc(n), "time", round(time.time()-t0,2))
