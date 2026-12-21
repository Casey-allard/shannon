#!/usr/bin/env python3
import json, time, sys
import numpy as np
from lib import *
from ils import Graph, ARW

def get_F(b, h):
    H, piv = rref([list(h)], b)
    assert len(H) == 1
    assert valid_subspace(H, b)
    Pmat = parity_check(H, b, piv)
    return cube_image(Pmat, b, all_cube(b))

if __name__ == "__main__":
    which = sys.argv[1]
    if which == "b4":
        pats = [[1,1,5,6],[1,3,6,3],[1,1,1,3],[1,2,4,5],[0,1,1,2],[2,1,1,1]]
        for h in pats:
            can = min(tuple((c*x)%7 for x in h) for c in range(1,7))
            F = get_F(4, can)
            t0=time.time()
            G = Graph.from_cayley(3, F)
            tb=time.time()-t0
            ar = ARW(G, seed=5)
            best = ar.run(iters=40, ls_steps=20000, ls_seconds=1.0)
            ok = G.verify(best)
            print(json.dumps({"h":can,"F":int(len(F)),"alpha_lb":len(best),"ok":bool(ok),"build_t":round(tb,2),"t":round(time.time()-t0,2)}), flush=True)
    elif which == "b5":
        pats = [[1,4,4,4,0],[1,4,4,4,4],[1,4,4,0,0],[1,1,1,2,3]]
        for h in pats:
            F = get_F(5, h)
            t0=time.time(); G = Graph.from_cayley(4, F); tb=time.time()-t0
            ar = ARW(G, seed=5)
            best = ar.run(iters=20, ls_steps=20000, ls_seconds=1.0)
            print(json.dumps({"h":h,"F":int(len(F)),"alpha_lb":len(best),"ok":bool(G.verify(best)),"build_t":round(tb,2),"t":round(time.time()-t0,2)}), flush=True)
