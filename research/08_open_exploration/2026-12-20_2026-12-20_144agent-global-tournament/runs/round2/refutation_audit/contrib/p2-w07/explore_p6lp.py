#!/usr/bin/env python3
import numpy as np, itertools
from scipy.optimize import linprog

def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A
def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def comp(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def max_cliques(A):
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
    return [c for c in out if c]

def weights_int(A):
    n=A.shape[0]; N=A.astype(object)+np.eye(n,dtype=object)
    def matpow(k):
        R=np.eye(n,dtype=object); B=N
        while k:
            if k&1: R=R@B
            B=B@B; k//=2
        return R
    c4=np.array([int(matpow(4)[i,i]) for i in range(n)])
    c5=np.array([int(matpow(5)[i,i]) for i in range(n)])
    w=c4**3/(c5.astype(float)**2.23)
    return c4,c5,w

def solve(A):
    n=A.shape[0]; c4,c5,w=weights_int(A)
    cl=max_cliques(A); mis=max_cliques(comp(A))
    m=len(cl); Nv=m+n+1
    c=np.zeros(Nv); c[-1]=-1.0
    A_ub=[]; b_ub=[]
    # sum lambda <=1
    r=np.zeros(Nv); r[:m]=1; A_ub.append(r); b_ub.append(1.0)
    # q_v - sum_Cni v lam <=0
    for v in range(n):
        r=np.zeros(Nv); r[m+v]=1
        for j,C in enumerate(cl):
            if v in C: r[j]-=1
        A_ub.append(r); b_ub.append(0.0)
    # -w_v q_v + t <=0
    for v in range(n):
        r=np.zeros(Nv); r[m+v]=-w[v]; r[-1]=1
        A_ub.append(r); b_ub.append(0.0)
    # sum_{I} w_v q_v <=1
    for I in mis:
        r=np.zeros(Nv)
        for v in I: r[m+v]=w[v]
        A_ub.append(r); b_ub.append(1.0)
    bounds=[(0,None)]*(m+n)+[(None,None)]
    res=linprog(c,A_ub=np.array(A_ub),b_ub=np.array(b_ub),bounds=bounds,method='highs')
    return res,c4,c5,w,cl,mis

for name,A in [('P6',path(6)),('C4',cycle(4)),('Kbar2',np.zeros((2,2),dtype=bool)),('C7',cycle(7))]:
    res,c4,c5,w,cl,mis=solve(A)
    print('====',name,'success',res.success)
    print('c4',c4.tolist()); print('c5',c5.tolist()); print('w',w.tolist())
    print('cliques',cl); print('MIS',mis)
    print('objective',res.fun,'t*',-res.fun,'phi',1/(-res.fun))
    print('x',np.round(res.x,12).tolist())
    print('marginals',np.round(res.ineqlin.marginals,10).tolist())
    print('lower',np.round(res.ineqlin.residual,10).tolist())
