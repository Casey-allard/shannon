import sys, time, math
sys.path.insert(0, '../../shared')
import graphlib as G
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog

def alpha(A):
    n=A.shape[0]
    # max sum x_i s.t. x_i+x_j<=1 for edges; use scipy milp
    rows=[]; ub=[]
    for i,j in G.edge_list(A):
        r=np.zeros(n); r[i]=1; r[j]=1; rows.append(r); ub.append(1.0)
    if rows:
        cons=LinearConstraint(np.array(rows), -np.inf, np.array(ub))
        res=milp(-np.ones(n), integrality=np.ones(n), bounds=Bounds(0,1), constraints=cons, options={'presolve':True})
    else:
        res=milp(-np.ones(n), integrality=np.ones(n), bounds=Bounds(0,1))
    return int(round(-res.fun))

def chibar_f(A):
    t=time.time()
    cl=G.maximal_cliques(A)
    # ensure singletons if no edges
    n=A.shape[0]
    M=np.zeros((n,len(cl)))
    for k,C in enumerate(cl):
        for v in C: M[v,k]=1.0
    res=linprog(np.ones(len(cl)), A_ub=-M, b_ub=-np.ones(n), bounds=(0,None), method='highs')
    return float(res.fun), len(cl), time.time()-t

for name,A in G.gate_graphs().items():
    t=time.time(); al=alpha(A); t1=time.time()-t
    print(name, 'n=',A.shape[0], 'alpha=',al, '(%.3fs)'%t1)
    if name in ('C5_sq','C7_sq','C7_x_Cbar7'):
        cbf,ncl,t2=chibar_f(A)
        print('   chibar_f',cbf,'ncliques',ncl,'time',round(t2,3))
