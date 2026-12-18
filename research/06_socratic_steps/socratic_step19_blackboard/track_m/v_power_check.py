#!/usr/bin/env python3
"""Track M — INDEPENDENT verifier for independent sets in strong powers G^{m} of an induced subgraph G of C_7^5
(no code shared with any search script).

G is rebuilt from its 5D coordinate rows: a ~= b iff every coordinate has cyclic distance <= 1 (includes a = b).
Independence of S in G^m <=> for every s in S, the only element of S in N[s_1] x ... x N[s_m] is s itself.
Computed exactly as the multilinear count C = S x_1 B x_2 B ... x_m B (B = adjacency-or-equal 0/1 matrix, mode
products in float32, exact for integers < 2^24); S is independent iff C[s] == 1 for all s in S.
Inputs:  <G verts.txt> <m> ids <file.bin>           (uint32 ids, id = a*n+b or (a*n+b)*n+c)
         <G verts.txt> <m> atoms <file.json>        (json with 'atoms' (vertex lists) and 'chosen_tuples')
"""
import json
import sys

import numpy as np
import scipy.sparse as sps


def main():
    vpath, m, kind, spath = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
    P = np.loadtxt(vpath, dtype=np.int64)
    n = len(P)
    rows, cols = [], []
    for i in range(n):
        d = np.abs(P - P[i])
        d = np.minimum(d, 7 - d)
        nb = np.nonzero(np.all(d <= 1, axis=1))[0]
        rows.extend([i] * len(nb))
        cols.extend(nb.tolist())
    B = sps.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(n, n))
    S = np.zeros((n,) * m, dtype=np.float32)
    if kind == "ids":
        ids = np.fromfile(spath, dtype=np.uint32).astype(np.int64)
        assert len(np.unique(ids)) == len(ids)
        S.reshape(-1)[ids] = 1.0
    else:
        with open(spath) as f:
            d = json.load(f)
        atoms = [np.array(a, dtype=np.int64) for a in d["atoms"]]
        for t in d["chosen_tuples"]:
            grids = np.meshgrid(*[atoms[k] for k in t], indexing="ij")
            idx = np.ravel_multi_index([g.ravel() for g in grids], (n,) * m)
            assert not S.reshape(-1)[idx].any(), "overlapping tuples"
            S.reshape(-1)[idx] = 1.0
    size = int(S.sum(dtype=np.float64))
    C = S
    for ax in range(m):
        Cm = np.moveaxis(C, ax, 0)
        sh = Cm.shape
        Cm = (B @ Cm.reshape(n, -1)).reshape(sh)
        C = np.moveaxis(Cm, 0, ax)
    vals = C[S > 0]
    ok = bool(np.all(vals == 1.0))
    res = {"verts": vpath, "n": n, "m": m, "solution": spath, "size": size, "independent": ok,
           "max_closed_count_on_S": float(vals.max()) if size else 0.0}
    print(json.dumps(res))


if __name__ == "__main__":
    main()
