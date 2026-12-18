#!/usr/bin/env python3
"""Partition LP diagnostics: for x_j slices of U_lowe_K6, compute internal-clique LP bound."""
import numpy as np, itertools, time
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64); n=len(P)
D=np.abs(P[:,None,:]-P[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
def slice_lp(idx):
    Q=P[idx]; k=len(idx)
    d=np.abs(Q[:,None,:]-Q[None,:,:]); d=np.minimum(d,7-d); a=np.all(d<=1,axis=2); np.fill_diagonal(a,False)
    # enumerate maximal cliques inside slice via unit cubes (global); use per-slice brute force: greedy from all edges... 
    # simpler: use all maximal cliques of C_7^5 restricted to idx: unit cubes
    code={tuple(r):i for i,r in enumerate(Q.tolist())}
    offs=list(itertools.product([0,1],repeat=5)); cl=set()
    for base in itertools.product(range(7),repeat=5):
        mem=[]
        for o in offs:
            q=tuple((base[j]+o[j])%7 for j in range(5))
            if q in code: mem.append(code[q])
        if len(mem)>=2: cl.add(tuple(sorted(mem)))
    cl=list(cl); rows=[]; cols=[]
    for j,c in enumerate(cl): rows+=[j]*len(c); cols+=list(c)
    Ac=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(cl),k))
    r=linprog(-np.ones(k), A_ub=Ac, b_ub=np.ones(len(cl)), bounds=(0,None), method='highs')
    return k,len(cl),-r.fun
for j in [0,1]:
    tot=0; stats=[]
    for v in range(7):
        idx=np.nonzero(P[:,j]==v)[0]; k,nc,val=slice_lp(idx); tot+=val; stats.append((k,round(val,2)))
    print('coord',j,'sum slice LP',round(tot,2), stats, flush=True)