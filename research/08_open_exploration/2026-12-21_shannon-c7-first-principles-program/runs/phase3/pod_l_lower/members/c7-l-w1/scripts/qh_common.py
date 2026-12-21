"""Q_H reconstruction and utilities (Phase 2).  Z7 arithmetic only."""
import itertools, math
import numpy as np

P=7
B_LINES=[(1,b,c) for b in (2,3,4,5) for c in (2,3,4,5) if (b*c)%7 in (1,6)]
# order as in phase1 w5: b in 2..5, c in 2..5 with bc=+-1
assert len(B_LINES)==8
D3=[x for x in itertools.product((6,0,1),repeat=3) if any(x)]

def reduce_line(x,B):
    c=x[0]%7
    return ((x[1]-c*B[1])%7,(x[2]-c*B[2])%7)

def quotient_S(B):
    return sorted({reduce_line(x,B) for x in D3})

def S0(B):
    return set(quotient_S(B))|{(0,0)}

def verts2():
    return list(itertools.product(range(7),repeat=2))

def adjacency_Q(B):
    s0=S0(B)
    verts=verts2()
    n=len(verts)
    A=np.zeros((n,n),dtype=bool)
    for i,u in enumerate(verts):
        for j,v in enumerate(verts):
            if i==j: continue
            d=((v[0]-u[0])%7,(v[1]-u[1])%7)
            if d in s0: A[i,j]=True
    return verts,A

def gl2_elements():
    for a,b,c,d in itertools.product(range(7),repeat=4):
        det=(a*d-b*c)%7
        if det!=0:
            yield (a,b,c,d)

def apply_gl(M,x):
    a,b,c,d=M
    return ((a*x[0]+b*x[1])%7,(c*x[0]+d*x[1])%7)
