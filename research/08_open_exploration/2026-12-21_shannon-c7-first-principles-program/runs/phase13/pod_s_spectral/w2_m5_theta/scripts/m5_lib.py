#!/usr/bin/env python3
"""m=5 quotient Q_H = C7^{boxtimes 5}/H, H=<v> subset F7^5, S=pi(D5\\{0}) distinct in Z7^4."""
import itertools, math
import numpy as np
P=7
D5=np.array(list(itertools.product([0,1,6],repeat=5)),dtype=int)
ELEMS4=list(itertools.product(range(7),repeat=4)); IDX4={e:i for i,e in enumerate(ELEMS4)}

def build(v):
    v=np.array(v,dtype=int)%P; H={tuple((t*v)%P) for t in range(P)}
    inter=[h for h in H if any(h) and all(x in (0,1,6) for x in h)]
    assert len(H)==7 and not inter, (v,'bad',inter)
    piv=next(i for i,x in enumerate(v) if x); inv=pow(int(v[piv]),-1,P)
    def pi(x):
        t=int(x[piv])*inv%P
        return tuple(int((x[j]-t*v[j])%P) for j in range(5) if j!=piv)
    S=sorted({pi(d) for d in D5 if any(d)})
    return v,H,pi,S

def pairs():
    """canonical reps k in Z7^4 nonzero with first nonzero in {1,2,3}; 1200 reps for +- pairs."""
    ps=[]
    for k in ELEMS4:
        if k==(0,0,0,0): continue
        first=next(x for x in k if x)
        if first in (1,2,3): ps.append(k)
    return ps

def cos_matrix():
    """C[x_index, pair_index]=cos(2pi k.x/7), shape (2401,1200)."""
    K=np.array(pairs(),dtype=int); X=np.array(ELEMS4,dtype=int)
    # shape 2401,1200 via mod dot chunk
    C=np.empty((len(X),len(K)))
    for i,x in enumerate(X):
        dots=(K@x)%P
        C[i]=np.cos(2*np.pi*dots/P)
    return C

def s_representatives(S):
    seen=set(); reps=[]
    for s in S:
        if s in seen: continue
        neg=tuple((-x)%P for x in s); seen.add(s); seen.add(neg); reps.append(s)
    return reps
