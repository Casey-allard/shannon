"""Minimal stand-alone Q_H = Q_(1,2,3) construction (copied logic from phase2 c7-l-w1 qh_common)."""
import itertools
import numpy as np
P=7
B_LINES=[(1,b,c) for b in (2,3,4,5) for c in (2,3,4,5) if (b*c)%7 in (1,6)]
D3=[x for x in itertools.product((6,0,1),repeat=3) if any(x)]
def reduce_line(x,B):
    c=x[0]%7
    return ((x[1]-c*B[1])%7,(x[2]-c*B[2])%7)
def quotient_S(B):
    return sorted({reduce_line(x,B) for x in D3})
def S0(B=(1,2,3)):
    return set(quotient_S(B))|{(0,0)}
def verts2():
    return list(itertools.product(range(7),repeat=2))
def adjacency_Q(B=(1,2,3)):
    s0=S0(B); verts=verts2(); n=len(verts)
    A=np.zeros((n,n),dtype=bool)
    for i,u in enumerate(verts):
        for j,v in enumerate(verts):
            if i==j: continue
            d=((v[0]-u[0])%7,(v[1]-u[1])%7)
            if d in s0: A[i,j]=True
    return verts,A
