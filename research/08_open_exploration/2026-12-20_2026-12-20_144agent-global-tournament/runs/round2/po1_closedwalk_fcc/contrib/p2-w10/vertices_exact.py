import itertools, numpy as np
from scipy.spatial import HalfspaceIntersection
from explore_closure import *

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n):
        A[i,(i+1)%n]=True; A[i,(i-1)%n]=True
    return A

def intersect_vertices(Aineq,bineq,n,tol=1e-9):
    """Enumerate vertices of {x: Aineq x <= bineq} by active sets (small n)."""
    m=len(bineq); pts=[]
    for comb in itertools.combinations(range(m),n):
        M=Aineq[list(comb)]
        if abs(np.linalg.det(M))<1e-11: continue
        x=np.linalg.solve(M,bineq[list(comb)])
        if np.all(Aineq@x<=bineq+tol):
            x[np.abs(x)<1e-10]=0.0
            if not any(np.allclose(x,p,atol=1e-7) for p in pts): pts.append(x)
    return pts

def qstab_vertices(A):
    n=A.shape[0]
    cl=[C for C in maximal_cliques(A) if C]
    Aineq=[]; bineq=[]
    for C in cl:
        row=np.zeros(n); row[list(C)]=1.0; Aineq.append(row); bineq.append(1.0)
    for v in range(n):
        row=np.zeros(n); row[v]=-1.0; Aineq.append(row); bineq.append(0.0)
    Aineq=np.array(Aineq); bineq=np.array(bineq)
    return intersect_vertices(Aineq,bineq,n)

def C_facets(A):
    d=CData(A); n=d.n
    qv=qstab_vertices(A)
    Aineq=[]; bineq=[]; labels=[]
    for I in d.mis:
        row=np.zeros(n); row[list(I)]=1.0; Aineq.append(row); bineq.append(1.0); labels.append(("STAB",I))
    for xi,x in enumerate(qv):
        if np.max(x)<1e-12: continue
        row=x/d.w
        Aineq.append(row); bineq.append(1.0); labels.append(("Q",xi))
    for v in range(n):
        row=np.zeros(n); row[v]=-1.0; Aineq.append(row); bineq.append(0.0); labels.append(("nonneg",v))
    return np.array(Aineq),np.array(bineq),labels,qv

def C_vertices(A,use_halfspace=True):
    Aineq,bineq,labels,qv=C_facets(A)
    n=A.shape[0]
    if not use_halfspace:
        return intersect_vertices(Aineq,bineq,n),labels,qv
    # halfspaces: A x - b <=0
    hs=np.hstack([Aineq, -bineq[:,None]])
    interior=np.ones(n)*1e-4
    # ensure interior feasible; scale down if needed
    while np.max(Aineq@interior-bineq)>=-1e-8:
        interior*=0.5
    hi=HalfspaceIntersection(hs,interior)
    pts=[]
    for x in hi.intersections:
        x[np.abs(x)<1e-9]=0.0
        if not any(np.allclose(x,p,atol=1e-7) for p in pts): pts.append(x)
    return pts,labels,qv

if __name__=="__main__":
    A7=cycle(7)
    qv=qstab_vertices(A7)
    print("QSTAB(C7) vertices",len(qv))
    for x in qv: print(np.round(x,6))
    pts,labels,qv2=C_vertices(A7)
    print("C(C7) vertices",len(pts))
    for p in sorted(pts,key=lambda p:tuple(np.round(p,6))): print(np.round(p,6),"sum",p.sum())
