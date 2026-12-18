#!/usr/bin/env python3
"""Max affine-hyperplane occupancy of the exact witnesses (non-zero linear functional)."""
import json, itertools
import numpy as np
import sp_common as C
OUT = C.SIT + '/04b_hyperplane_result.json'
out = {}
for d in [2,3,4,5]:
    F = C.Field(d).build(); S = C.word_indices(d); T = np.array(F.T, dtype=np.int16)[S]
    best = 0; bestu = None
    U = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int16)[1:]
    for i in range(0, len(U), 512):
        Ub = U[i:i+512]
        vals = (Ub @ T.T) % 7
        mx = np.array([np.bincount(vals[r], minlength=7).max() for r in range(vals.shape[0])])
        j = int(mx.argmax())
        if int(mx[j]) > best: best = int(mx[j]); bestu = Ub[j].tolist()
    out[str(d)] = dict(k=len(S), max_hyperplane=best, frac=round(best/len(S),4), u=bestu,
                       random_expectation=round(len(S)/7,2))
    print(d, out[str(d)], flush=True)
json.dump(out, open(OUT, 'w'), indent=1)
