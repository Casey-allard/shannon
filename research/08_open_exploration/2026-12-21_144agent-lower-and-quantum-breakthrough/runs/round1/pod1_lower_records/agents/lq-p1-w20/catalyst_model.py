"""Catalyst-lift CSP model for d=8.

The d=8 seed is a fiber lift over Z7^3: each occupied prefix u in Z7^3 gets a
compatible subset of the 5 C5 fibers fib[0..4] (independent sets in Z7^5).
Two conflicting prefixes u~u' (all coords cyclic distance <=1) may only carry
color subsets that are cross-compatible (all fiber pairs have 0 conflicts).
"""
import json, os, itertools
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))

def load_fibers():
    with open(os.path.join(HERE, "fibers.json")) as f: d = json.load(f)
    raw = [d["tB5"], d["tPH5"], sorted(set(map(tuple,d["tXV5"]))|set(map(tuple,d["tX05"]))), d["tXH5"], d["tPV5"]]
    return [set(map(tuple,x)) for x in raw]

def cyc(a, b):
    z = (a - b) % 7
    return z if z <= 3 else 7 - z

def close(a, b):
    return all(cyc(x, y) <= 1 for x, y in zip(a, b))

def build_model():
    fib = load_fibers()
    cf = [[0]*5 for _ in range(5)]
    for i in range(5):
        for j in range(5):
            cf[i][j] = sum(1 for a in fib[i] for b in fib[j] if close(a,b))
    compat_color = [[cf[i][j] == 0 for j in range(5)] for i in range(5)]
    # allowed color subsets: masks (bitmask over 5 colors), 0 = empty
    allowed = []
    for mask in range(32):
        cols = [i for i in range(5) if mask >> i & 1]
        ok = True
        for a in range(len(cols)):
            for b in range(a+1, len(cols)):
                if not compat_color[cols[a]][cols[b]]: ok = False
        if not ok: continue
        U = set()
        for i in cols: U |= fib[i]
        allowed.append((mask, tuple(cols), len(U)))
    allowed.sort()
    masks = [a[0] for a in allowed]
    weights = [a[2] for a in allowed]
    k = len(masks)
    # cross compatibility between masks on conflicting prefixes
    def mcomp(m1, m2):
        c1 = [i for i in range(5) if m1 >> i & 1]
        c2 = [i for i in range(5) if m2 >> i & 1]
        if not c1 or not c2: return True
        return all(compat_color[i][j] for i in c1 for j in c2)
    comp = [[mcomp(masks[a], masks[b]) for b in range(k)] for a in range(k)]
    comp_bits = [0]*k
    for a in range(k):
        for b in range(k):
            if comp[a][b]: comp_bits[a] |= 1 << b
    # points Z7^3 index = x*49+y*7+z
    def idx(p): return p[0]*49+p[1]*7+p[2]
    def pt(i): return (i//49, (i//7)%7, i%7)
    neigh = [[] for _ in range(343)]
    for i in range(343):
        u = pt(i)
        for dx in (-1,0,1):
            for dy in (-1,0,1):
                for dz in (-1,0,1):
                    if dx==0 and dy==0 and dz==0: continue
                    v = ((u[0]+dx)%7,(u[1]+dy)%7,(u[2]+dz)%7)
                    neigh[i].append(idx(v))
    return dict(fib=fib, masks=masks, weights=weights, comp=comp, comp_bits=comp_bits,
                neigh=neigh, idx=idx, pt=pt, cf=cf)

def seed_assignment(model, seed_path):
    """Derive the current catalyst assignment (as mask ids) from the materialized d=8 seed."""
    fib = model["fib"]; masks=model["masks"]; weights=model["weights"]
    # map a tail set to mask id
    mask_of_set = {}
    for m,w in zip(masks,weights):
        U=set()
        for i in range(5):
            if m>>i&1: U |= fib[i]
        mask_of_set[frozenset(U)] = m
    # read seed
    pts=[]
    with open(seed_path) as f:
        for line in f:
            s=line.strip()
            if s and not s.startswith('#'):
                t=tuple(map(int,s.split())); pts.append(t)
    g=defaultdict(set)
    for p in pts: g[p[:3]].add(p[3:])
    arr=[0]*343
    for u,T in g.items():
        m=mask_of_set.get(frozenset(T))
        assert m is not None, ("unknown tail set", len(T))
        arr[model["idx"](u)] = masks.index(m)
    return arr, pts

def assignment_objective(model, arr):
    return sum(model["weights"][a] for a in arr)

def assignment_feasible(model, arr):
    n=model["neigh"]; comp=model["comp"]
    for u in range(343):
        au=arr[u]
        for v in n[u]:
            if not comp[au][arr[v]]: return False, (u,v)
    return True, None
