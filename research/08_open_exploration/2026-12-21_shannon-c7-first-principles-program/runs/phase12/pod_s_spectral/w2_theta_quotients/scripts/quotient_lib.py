#!/usr/bin/env python3
"""Build m=4 quotient Cayley graphs Q_H = C7^{boxtimes 4}/H for lines H=<v>."""
import itertools, math
import numpy as np
P=7
D4=[d for d in itertools.product([0,1,6],repeat=4)]

def build_quotient(v):
    v=tuple(x%P for x in v); H={tuple((t*x)%P for x in v) for t in range(P)}
    assert len(H)==7
    inter=[h for h in H if h!=(0,0,0,0) and all(x in (0,1,6) for x in h)]
    assert not inter, (v,'H cap D4 nonzero',inter)
    piv=next(i for i,x in enumerate(v) if x); inv=pow(v[piv],-1,P)
    def pi(x):
        t=x[piv]*inv%P
        return tuple((x[j]-t*v[j])%P for j in range(4) if j!=piv)
    S=sorted({pi(d) for d in D4 if d!=(0,0,0,0)})
    return H,pi,S,inter

def spectrum_from_S(S):
    elems=list(itertools.product(range(P),repeat=3)); N=P**3
    lam=[]
    for k in elems:
        z=sum(complex(math.cos(2*math.pi*sum(k[j]*s[j] for j in range(3))/P),math.sin(2*math.pi*sum(k[j]*s[j] for j in range(3))/P)) for s in S)
        lam.append(z)
    lam=np.array(lam)
    return elems,lam

def delsarte_mats(S):
    N=P**3; elems=list(itertools.product(range(P),repeat=3))
    C=np.empty((N,N))
    for ki,k in enumerate(elems):
        for si,s in enumerate(elems):
            C[ki,si]=math.cos(2*math.pi*sum(k[j]*s[j] for j in range(3))/P)
    Sset=set(S); Srep=[]; seen=set()
    for s in S:
        if s in seen: continue
        neg=tuple((-x)%P for x in s); seen.add(s); seen.add(neg); Srep.append(s)
    rows=[np.ones(N)]
    for s in Srep:
        si=elems.index(s); rows.append(C[:,si])
    Aeq=np.array(rows); beq=np.zeros(len(rows)); beq[0]=1.0
    return C,Aeq,beq,Srep,elems
