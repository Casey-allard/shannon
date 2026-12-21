import numpy as np, math, itertools
import cvxpy as cp
from probe_corner import cycle,path,complement,disjoint_union,petersen,wvec,corner_data,F_value,max_b_coord
from scipy.optimize import linprog

def h2(p): return -p*math.log2(p)-(1-p)*math.log2(1-p)

def support_func(A,y):
    # max_{b in C(A)} <y,b>  via LP
    n=A.shape[0]; cliques,mis,w=corner_data(A); m=len(cliques)
    c=-np.asarray(y,float)  # minimize -y b
    A_ub=[]; b_ub=[]
    row=np.zeros(n+m); row[n:]=1; A_ub.append(row); b_ub.append(1.0)
    for v in range(n):
        row=np.zeros(n+m); row[v]=1
        for j,C in enumerate(cliques):
            if v in C: row[n+j]-=w[v]
        A_ub.append(row); b_ub.append(0.0)
    for I in mis:
        row=np.zeros(n+m); row[:n]=0
        for v in I: row[v]=1
        A_ub.append(row); b_ub.append(1.0)
    res=linprog(c,A_ub=np.array(A_ub),b_ub=np.array(b_ub),bounds=[(0,None)]*(n+m),method='highs')
    if not res.success: raise RuntimeError(res.message)
    return -res.fun, res.x[:n]

if __name__=='__main__':
    graphs={'K1':np.zeros((1,1),dtype=bool),'K2':np.array([[False,True],[True,False]]),
      'C5':cycle(5),'C7':cycle(7),'Cbar7':complement(cycle(7)),'P6':path(6),'C4':cycle(4),'Pet':petersen()}
    pairs=[('C5','K1'),('P6','K1'),('C7','K1'),('Cbar7','K1'),('C5','C5'),('C5','C7'),('C7','Cbar7'),('P6','C5'),('P6','C7')]
    for gn,hn in pairs:
        A=disjoint_union(graphs[gn],graphs[hn]); n=A.shape[0]
        w,_,_=wvec(A)
        # F of mixture 1/2 delta_0(G) + 1/2 delta_0(H)
        P=np.zeros(n); P[0]=0.5; P[graphs[gn].shape[0]]=0.5
        Fm,st=F_value(A,P)
        # F(G,delta_0) = -log2 maxb_0(G)
        mbg,_=max_b_coord(graphs[gn],0); mbh,_=max_b_coord(graphs[hn],0)
        fg=-math.log2(mbg); fh=-math.log2(mbh)
        rhs=0.5*fg+0.5*fh+1.0
        # also F(G,u),F(H,u) comparison if vertex-transitive? skip
        print(f"{gn}+{hn}: w_min={w.min():.6f} wmax={w.max():.6f} Fmix={Fm:.9f} FdG={fg:.9f} FdH={fh:.9f} rhs={rhs:.9f} residual={Fm-rhs:+.9f} status={st}",flush=True)
