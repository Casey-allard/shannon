#!/usr/bin/env python3
"""Track M — independent check (no shared code) that each <graph verts, MIS rows> pair is an independent set of
the C_7^5-induced graph: rows distinct, contained in the vertex file, no two at coordinatewise cyclic distance <= 1."""
import json, sys
import numpy as np
for gpath, spath in zip(sys.argv[1::2], sys.argv[2::2]):
    G = {tuple(r) for r in np.loadtxt(gpath, dtype=np.int64).tolist()}
    S = np.loadtxt(spath, dtype=np.int64).reshape(-1, 5)
    rows = [tuple(r) for r in S.tolist()]
    ok = len(set(rows)) == len(rows) and all(r in G for r in rows)
    for i in range(len(S)):
        d = np.abs(S[i + 1:] - S[i]); d = np.minimum(d, 7 - d)
        if np.any(np.all(d <= 1, axis=1)):
            ok = False
            break
    print(json.dumps({"graph": gpath, "set": spath, "size": len(rows), "independent_subset": ok}))
