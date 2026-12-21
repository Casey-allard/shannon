#!/usr/bin/env python3
"""Compute exact alpha of small block quotient Cayley graphs and evaluate block products."""
import itertools, json, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from lib import *

def cayley_edges(N, Fset, m):
    """edges (u,v) u<v, u-v in Fset\\{0}."""
    dig = decode(np.arange(N), m)
    edges = []
    Fnz = [f for f in Fset if f != 0]
    for u in range(N):
        du = dig[u]
        for f in Fnz:
            v = int(encode((du + decode(np.int64(f), m)) % 7, m))
            if u < v:
                edges.append((u, v))
    return edges

def exact_mis(N, edges):
    if not edges:
        return N, list(range(N))
    A = lil_matrix((len(edges), N), dtype=np.float64)
    for i,(u,v) in enumerate(edges):
        A[i,u] = 1; A[i,v] = 1
    res = milp(c=-np.ones(N), constraints=LinearConstraint(A.tocsr(), -np.inf, np.ones(len(edges))),
               integrality=np.ones(N), bounds=Bounds(0,1),
               options={"presolve": True})
    assert res.success, res.message
    x = np.rint(res.x).astype(int)
    assert all(x[u]+x[v] <= 1 for u,v in edges)
    return int(x.sum()), list(np.nonzero(x)[0])

def block_info(b, h):
    d = b
    Hrows, piv = rref([h], d)
    if len(Hrows) != 1:
        return None
    ok = valid_subspace(Hrows, d)
    Pmat = parity_check(Hrows, d, piv)
    cube = all_cube(d)
    F = cube_image(Pmat, d, cube)
    m = d - 1
    # F are base-7 encoded in m dims
    Fnz = [int(f) for f in F if f != 0]
    N = 7 ** m
    return {"b": b, "h": list(h), "m": m, "N": N, "Fsize": int(len(F)), "Fnz": Fnz, "P": Pmat.tolist(), "valid": ok}

if __name__ == "__main__":
    # explore h patterns of length 3
    print("=== block size 3, k=1 ===")
    seen = set()
    for h in itertools.product(range(7), repeat=3):
        if h == (0,0,0): continue
        # canonical up to scalar
        can = min(tuple((c*x)%7 for x in h) for c in range(1,7))
        if can in seen: continue
        seen.add(can)
        info = block_info(3, list(can))
        if info and info["valid"]:
            print(can, "|F|=", info["Fsize"], "N=", info["N"])
    print("=== block size 4, k=1: sample patterns ===")
    pats = [(2,1,1,1),(2,1,1,0),(2,1,0,0),(2,1,1,6),(2,1,6,6),(1,2,3,0),(1,2,3,4),(2,2,1,1),(2,1,2,1),(1,1,2,0)]
    for p in pats:
        can = min(tuple((c*x)%7 for x in p) for c in range(1,7))
        info = block_info(4, list(can))
        print(p, "valid=", info["valid"], "|F|=", info["Fsize"], "N=", info["N"])
