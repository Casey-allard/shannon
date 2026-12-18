#!/usr/bin/env python3
"""Clique LP bound for U_lowe_K4,K5,K6: max sum x s.t. sum_C x <= 1 over all unit-cube cliques."""
import numpy as np, itertools, time
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
def cliques(K):
    P=np.loadtxt(f'{T}/frames/U_lowe_K{K}.txt',dtype=np.int64); n=len(P)
    code={tuple(r):i for i,r in enumerate(P.tolist())}
    offs=list(itertools.product([0,1],repeat=5)); cl=set()
    for base in itertools.product(range(7),repeat=5):
        mem=[]
        for o in offs:
            q=tuple((base[j]+o[j])%7 for j in range(5))
            if q in code: mem.append(code[q])
        if len(mem)>=2: cl.add(tuple(sorted(mem)))
    return n,list(cl)
for K in (4,5,6):
    n,cl=cliques(K); rows=[]; cols=[]
    for j,c in enumerate(cl):
        rows+= [j]*len(c); cols+=list(c)
    Ac=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(cl),n))
    t0=time.time(); res=linprog(-np.ones(n), A_ub=Ac, b_ub=np.ones(len(cl)), bounds=(0,None), method='highs')
    print(f'K{K} clique LP: {-res.fun:.6f} (n={n}, cliques={len(cl)}, {time.time()-t0:.1f}s) status={res.status}', flush=True)
    np.save(R+f'/results/cliquelp_K{K}_x.npy', res.x)