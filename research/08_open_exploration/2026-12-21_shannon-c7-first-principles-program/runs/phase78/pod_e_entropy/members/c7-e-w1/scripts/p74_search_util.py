#!/usr/bin/env python3
"""Shared permutation-search helpers (adjacent/wide descent, moves, archive)."""
import time
import numpy as np

def add_arch(arch, order, val, cap=100, extra=None):
    key=tuple(int(x) for x in order)
    arch[:] = [a for a in arch if tuple(a["order"])!=key]
    rec={"order":list(map(int,order)),"R_phi":float(val)}
    if extra: rec.update(extra)
    arch.append(rec)
    arch.sort(key=lambda a:a["R_phi"])
    if len(arch)>cap: del arch[cap:]

def adj_descent(fo, order, tol=1e-12, max_sweeps=400, counts=None):
    o=list(map(int,order)); cur=fo.rphi(o)
    if counts is not None: counts["order_evals"]=counts.get("order_evals",0)+1
    for _ in range(max_sweeps):
        bestv=cur; besto=None
        for a in range(20):
            oo=o.copy(); oo[a],oo[a+1]=oo[a+1],oo[a]
            v=fo.rphi(oo)
            if counts is not None: counts["order_evals"]=counts.get("order_evals",0)+1
            if v < bestv-tol:
                bestv=v; besto=oo
        if besto is None: break
        o=besto; cur=bestv
        if counts is not None: counts["improvements"]=counts.get("improvements",0)+1
    return o,cur

def wide_neighbors(o):
    n=len(o)
    for i in range(n-1):
        for j in range(i+1,n):
            oo=o.copy(); oo[i],oo[j]=oo[j],oo[i]; yield oo
    for i in range(n):
        for j in range(n):
            if i==j: continue
            oo=o.copy(); x=oo.pop(i); oo.insert(j,x); yield oo
    for i in range(n):
        for j in range(i+2,n):
            oo=o.copy(); oo[i:j+1]=oo[i:j+1][::-1]; yield oo

def wide_descent(fo, order, tol=1e-12, max_sweeps=30, counts=None):
    o=list(map(int,order)); cur=fo.rphi(o)
    if counts is not None: counts["order_evals"]=counts.get("order_evals",0)+1
    for _ in range(max_sweeps):
        bestv=cur; besto=None
        for oo in wide_neighbors(o):
            v=fo.rphi(oo)
            if counts is not None: counts["order_evals"]=counts.get("order_evals",0)+1
            if v < bestv-tol:
                bestv=v; besto=oo
        if besto is None: break
        o=besto; cur=bestv
        if counts is not None: counts["improvements"]=counts.get("improvements",0)+1
    return o,cur

def rand_move(rng, o, mode=None):
    n=len(o); oo=o.copy()
    if mode is None:
        mode=int(rng.choice(6,p=[.30,.20,.20,.15,.10,.05]))
    if mode==0:
        a=int(rng.integers(0,n-1)); oo[a],oo[a+1]=oo[a+1],oo[a]
    elif mode==1:
        a,b=rng.choice(n,2,replace=False); oo[int(a)],oo[int(b)]=oo[int(b)],oo[int(a)]
    elif mode==2:
        a=int(rng.integers(0,n)); b=int(rng.integers(0,n))
        x=oo.pop(a); oo.insert(b,x)
    elif mode==3:
        a=int(rng.integers(0,n-1)); b=int(rng.integers(a+1,n))
        oo[a:b+1]=oo[a:b+1][::-1]
    elif mode==4:
        a=int(rng.integers(0,n-1)); b=int(rng.integers(a+1,n))
        k=int(rng.integers(1,b-a+1)); seg=oo[a:b+1]; oo[a:b+1]=seg[k:]+seg[:k]
    else:
        pts=sorted(rng.choice(np.arange(1,n),3,replace=False).tolist())
        a,b,c=pts; oo=o[:a]+o[c:]+o[b:c]+o[a:b]
    return oo
