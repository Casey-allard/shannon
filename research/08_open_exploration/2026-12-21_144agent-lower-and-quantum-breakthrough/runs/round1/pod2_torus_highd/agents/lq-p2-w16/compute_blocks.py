#!/usr/bin/env python3
"""Exact alpha for block quotient graphs (b=3,4; b=5 heuristic/exact)."""
import itertools, json, time, sys
import numpy as np
from lib import *
from block_alpha import block_info, cayley_edges, exact_mis

def alpha_for(b, h, do_exact=True):
    info = block_info(b, list(h))
    if info is None or not info["valid"]:
        return {"h": list(h), "valid": False}
    m = info["m"]; N = info["N"]
    Fnz = info["Fnz"]
    edges = cayley_edges(N, Fnz, m)
    out = {"h": list(h), "valid": True, "b": b, "m": m, "N": N, "Fsize": info["Fsize"], "E": len(edges)}
    if do_exact:
        t0=time.time(); a, I = exact_mis(N, edges); out["alpha"]=int(a); out["t"]=time.time()-t0
    return out

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv)>1 else "b3"
    if which == "b3":
        # only test representative patterns with distinct |F|
        pats = [(1,1,2),(1,1,3),(1,2,3),(0,1,2),(1,2,5)]
        for p in pats:
            r = alpha_for(3, p)
            print(json.dumps(r), flush=True)
    elif which == "b4":
        pats = [(2,1,0,0),(2,1,1,0),(2,1,1,1),(2,2,1,1),(1,2,3,0),(1,2,3,4),(1,1,2,0)]
        for p in pats:
            r = alpha_for(4, p)
            print(json.dumps(r), flush=True)
