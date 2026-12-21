#!/usr/bin/env python3
import json, time
import numpy as np
from lib import *
from ils import Graph, ARW

def get_F(b, h):
    H, piv = rref([list(h)], b)
    assert len(H) == 1 and valid_subspace(H, b)
    Pmat = parity_check(H, b, piv)
    return cube_image(Pmat, b, all_cube(b))

for h in [[1,4,4,4,4,4],[1,4,4,4,4,0],[1,4,4,4,0,0],[1,4,4,0,0,0],[1,1,1,2,3,4]]:
    t0=time.time()
    F = get_F(6, h)
    G = Graph.from_cayley(5, F)
    tb=time.time()-t0
    ar = ARW(G, seed=3)
    best = ar.run(iters=8, ls_steps=20000, ls_seconds=6.0)
    print(json.dumps({"h":h,"F":int(len(F)),"alpha_lb":len(best),"ok":bool(G.verify(best)),"build_t":round(tb,1),"t":round(time.time()-t0,1)}), flush=True)
