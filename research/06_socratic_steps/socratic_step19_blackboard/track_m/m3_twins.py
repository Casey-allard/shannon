#!/usr/bin/env python3
"""Track M3 — exact module (twin) compression: iterated true-twin (equal closed nbhd -> clique module, weight
max) and false-twin (equal open nbhd -> independent module, weights add) reduction.  Exact for MWIS of all
strong powers (cliques/independent sets substitute multiplicatively)."""
import sys, json
import numpy as np

def adjm(P):
    D = np.abs(P[:, None, :] - P[None, :, :]); D = np.minimum(D, 7 - D)
    A = np.all(D <= 1, axis=2); np.fill_diagonal(A, False); return A

def reduce_twins(A, w):
    A = A.copy(); w = w.astype(np.int64).copy(); alive = list(range(len(w))); groups = {i: [i] for i in alive}
    changed = True
    while changed:
        changed = False
        idx = np.array(alive)
        sub = A[np.ix_(idx, idx)]
        n = len(idx)
        # false twins: equal open rows, nonadjacent
        keys = {}
        for k in range(n):
            keys.setdefault(sub[k].tobytes(), []).append(k)
        for ks in keys.values():
            if len(ks) > 1:
                r = idx[ks[0]]
                for k in ks[1:]:
                    v = idx[k]; w[r] += w[v]; groups[r] += groups.pop(v); alive.remove(v)
                changed = True
        if changed:
            continue
        closed = sub | np.eye(n, dtype=bool)
        keys = {}
        for k in range(n):
            keys.setdefault(closed[k].tobytes(), []).append(k)
        for ks in keys.values():
            if len(ks) > 1:
                r = idx[ks[0]]
                for k in ks[1:]:
                    v = idx[k]; w[r] = max(w[r], w[v]); groups[r] += groups.pop(v); alive.remove(v)
                changed = True
    return alive, w, groups

if __name__ == "__main__":
    out = {}
    for path in sys.argv[1:]:
        P = np.loadtxt(path, dtype=np.int64); A = adjm(P)
        alive, w, groups = reduce_twins(A, np.ones(len(P)))
        deg = A.sum(1)
        out[path.split("/")[-1]] = {"n": len(P), "n_compressed": len(alive), "weight_hist": {int(k): int(v) for k, v in zip(*np.unique(w[alive], return_counts=True))},
                                    "iso": int((deg == 0).sum())}
        print(out[path.split("/")[-1]])
    json.dump(out, open("logs/m3_twins.json", "w"), indent=1)
