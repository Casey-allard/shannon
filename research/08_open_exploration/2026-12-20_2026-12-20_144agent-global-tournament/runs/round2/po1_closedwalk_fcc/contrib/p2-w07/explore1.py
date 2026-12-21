#!/usr/bin/env python3
import numpy as np, math, itertools, time
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.spatial import HalfspaceIntersection

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A
def petersen():
    A=np.zeros((10,10),dtype=bool)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=True
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=True
        A[i,5+i]=A[5+i,i]=True
    return A
def comp(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def sp(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool),B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M

def maximal_cliques(A):
    n=A.shape[0]; nbr=[0]*n
    for i in range(n):
        for j in range(n):
            if A[i,j]: nbr[i]|=1<<j
    out=[]
    def bk(R,P,X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R>>i&1)); return
        ux=P|X; bu=-1; bc=-1; u=ux
        while u:
            b=u&-u; v=b.bit_length()-1; cnt=(P&nbr[v]).bit_count()
            if cnt>bc: bc,bu=cnt,v
            u&=~b
        cand=P&~nbr[bu] if bu>=0 else P
        while cand:
            b=cand&-cand; v=b.bit_length()-1
            bk(R|b,P&nbr[v],X&nbr[v]); P&=~b; X|=b; cand&=~b
    bk(0,(1<<n)-1,0)
    return out

def weights_exact_float(A):
    n=A.shape[0]; N=A.astype(object)+np.eye(n,dtype=object)
    def mp(k):
        R=np.eye(n,dtype=object); B=N
        while k:
            if k&1: R=R@B
            B=B@B; k//=2
        return R
    N4=mp(4); N5=mp(5)
    c4=np.array([int(N4[i,i]) for i in range(n)])
    c5=np.array([int(N5[i,i]) for i in range(n)])
    return c4,c5,c4**3/(c5.astype(float)**2.23)

def cheb(A_ub,b_ub):
    m,n=A_ub.shape
    c=np.zeros(n+1); c[-1]=-1.0
    A=np.hstack([A_ub.astype(float), np.ones((m,1))])
    res=linprog(c,A_ub=A,b_ub=b_ub.astype(float),bounds=[(None,None)]*n+[(0,None)],method='highs')
    if not res.success: raise RuntimeError('cheb fail '+res.message)
    return res.x[:n], res.x[-1]

def vertices(A_ub,b_ub,eps=1e-9):
    x0,t=cheb(A_ub,b_ub)
    hs=np.hstack([np.asarray(A_ub,float), -np.asarray(b_ub,float).reshape(-1,1)])
    hi=HalfspaceIntersection(hs,x0)
    pts=hi.intersections
    # dedupe
    out=[]
    for p in pts:
        p=np.round(p,8)
        if not any(np.max(np.abs(p-q))<1e-6 for q in out): out.append(p)
    return np.array(out), t

def qstab_vertices(A):
    n=A.shape[0]
    cl=[c for c in maximal_cliques(A) if c]
    rows=[]; bs=[]
    for c in cl:
        r=np.zeros(n)
        for v in c: r[v]=1.0
        rows.append(r); bs.append(1.0)
    for v in range(n):
        r=np.zeros(n); r[v]=-1.0; rows.append(r); bs.append(0.0)
    return vertices(np.array(rows),np.array(bs))

def C_vertices(A):
    n=A.shape[0]; c4,c5,w=weights_exact_float(A)
    Qext,tq=qstab_vertices(A)
    mis=[c for c in maximal_cliques(comp(A)) if c]
    rows=[]; bs=[]
    # b>=0
    for v in range(n):
        r=np.zeros(n); r[v]=-1.0; rows.append(r); bs.append(0.0)
    # STAB^o constraints
    for I in mis:
        r=np.zeros(n)
        for v in I: r[v]=1.0
        rows.append(r); bs.append(1.0)
    # QSTAB^o faceted via extreme pts of QSTAB: sum x_v b_v/w_v <=1
    for x in Qext:
        r=x/w
        rows.append(r); bs.append(1.0)
    V,t=vertices(np.array(rows),np.array(bs))
    return V,w,Qext,mis,t

if __name__=='__main__':
    graphs={'P3':path(3),'P4':path(4),'P5':path(5),'P6':path(6),'C4':cycle(4),'C5':cycle(5),'C7':cycle(7),'Cbar7':comp(cycle(7))}
    for name,A in graphs.items():
        t0=time.time()
        V,w,Qext,mis,t=C_vertices(A)
        print(f"{name:6s} n={A.shape[0]} Qext={len(Qext)} MIS={len(mis)} Cverts={len(V)} cheb={t:.3e} w={np.round(w,5)} time={time.time()-t0:.2f}",flush=True)
        # print vertices for small
        if name in ('P3','P4'):
            print('  V=',np.round(V,4).tolist())
