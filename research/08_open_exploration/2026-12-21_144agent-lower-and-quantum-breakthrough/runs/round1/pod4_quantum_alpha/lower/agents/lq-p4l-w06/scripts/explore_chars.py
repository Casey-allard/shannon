#!/usr/bin/env python3
"""Explore translation-covariant (Fourier/character) frame structure.

L is the 9 x r matrix with rows d in N={-1,0,1}^2, columns characters
chi_s(d)=omega^{s.d}, s in S subset Z7^2, |S|=r.
"""
import itertools, json
import numpy as np
import structlib as S

w = np.exp(2j*np.pi/7)
NBOX = [(a,b) for a in (-1,0,1) for b in (-1,0,1)]
CHARS = [(p,q) for p in range(7) for q in range(7)]

def Lmat(Sset):
    return np.array([[w**((p*d1+q*d2)%7) for (p,q) in Sset] for (d1,d2) in NBOX], dtype=complex)

def rank_of(Sset, tol=1e-9):
    if len(Sset)==0: return 0
    sv = np.linalg.svd(Lmat(Sset), compute_uv=False)
    return int(np.sum(sv > tol*max(1.0,sv[0])))

out={}
# natural character sets: lines through 0 (non-isotropic?), unions of lines, boxes
sets={}
# all 1D subgroups (lines) of Z7^2
for a in range(7):
    for b in range(7):
        if (a,b)==(0,0): continue
        pts=[(t*a%7, t*b%7) for t in range(7)]
        sets["line(%d,%d)"%(a,b)] = sorted(set(pts))
# 2D small grids around 0: {0..k}x{0..k}
for k in range(1,4):
    sets["box%d"%k] = [(a,b) for a in range(k+1) for b in range(k+1)]
ranks={}
for name,Sset in sets.items():
    ranks[name]={"size":len(Sset),"rank":rank_of(Sset)}
out["ranks_natural_sets"]=ranks

# random subsets: distribution of rank deficiency for r=6..10
rng=np.random.default_rng(20261221)
def_hist={}
for r in range(6,11):
    hist={}
    for _ in range(300):
        Sset=[CHARS[i] for i in rng.choice(49,size=r,replace=False)]
        rk=rank_of(Sset)
        hist[rk]=hist.get(rk,0)+1
    def_hist[str(r)]=hist
out["random_subset_rank_hist_300"]=def_hist
print(json.dumps(out,indent=2))
S.save_json("explore_chars.json",out)
