#!/usr/bin/env python3
"""Greedy + local search alphas for single-block quotient graphs."""
import json, time, sys
import numpy as np
from lib import *
from search_util import Cayley, search_block

def block_F(b, H):
    H, piv = rref(H, b)
    assert len(H) == 1 or len(H) == 2
    ok = valid_subspace(H, b)
    Pmat = parity_check(H, b, piv)
    cube = all_cube(b)
    F = cube_image(Pmat, b, cube)
    return H, piv, ok, F

def run(b, h, restarts=100, local_rounds=0, seed=7):
    t0=time.time()
    H, piv, ok, F = block_F(b, [list(h)])
    m = b - 1
    cg = Cayley(m, F)
    rng = np.random.default_rng(seed)
    best = []
    for t in range(restarts):
        S = cg.greedy(rng)
        if len(S) > len(best): best = S
    g = len(best)
    if local_rounds:
        best = cg.local_improve(best, rng, rounds=local_rounds)
    okind, bad = cg.check_independent(best)
    assert okind, bad
    return {"b": b, "h": list(h), "valid": bool(ok), "Fsize": int(len(F)), "N": cg.N,
            "greedy": g, "improved": len(best), "t": time.time()-t0, "best": [int(x) for x in best]}

if __name__ == "__main__":
    cands5 = [(2,1,1,1,1),(2,1,1,1,0),(2,1,1,0,0),(2,1,0,0,0),(1,1,1,2,3),(2,1,1,1,6),(2,1,2,1,2),(1,2,3,4,5)]
    out=[]
    for h in cands5:
        can = min(tuple((c*x)%7 for x in h) for c in range(1,7))
        r = run(5, can, restarts=100, local_rounds=0, seed=11)
        print(json.dumps({k:v for k,v in r.items() if k!='best'}), flush=True)
        out.append(r)
    with open("eval_b5k1.json","w") as f: json.dump(out,f)
