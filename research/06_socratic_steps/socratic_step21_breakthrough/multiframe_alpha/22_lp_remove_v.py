#!/usr/bin/env python3
"""Round 4: LP(U5 - N(v)) for v in V6; if max_v [1 + LP] <= 367 then t=1 is impossible."""
import numpy as np, itertools, time, sys
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
P5=np.loadtxt(T+'/frames/U_lowe_K5.txt',dtype=np.int64); n5=len(P5)
P6=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64); code6={tuple(r):i for i,r in enumerate(P6.tolist())}
U5idx=np.array([code6[tuple(r)] for r in P5.tolist()]); u5map={int(v):i for i,v in enumerate(U5idx)}
V6=np.array([i for i in range(len(P6)) if i not in u5map])
D=np.abs(P6[:,None,:]-P6[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
# cliques from U6 restricted to U5: unit-cube members within U5
code={tuple(r):i for i,r in enumerate(P5.tolist())}
offs=list(itertools.product([0,1],repeat=5)); cl=set()
for base in itertools.product(range(7),repeat=5):
    mem=[]
    for o in offs:
        q=tuple((base[j]+o[j])%7 for j in range(5))
        if q in code: mem.append(code[q])
    if len(mem)>=2: cl.add(tuple(sorted(mem)))
cl=sorted(cl,key=len,reverse=True); print('cliques U5',len(cl),flush=True)
rows=[];cols=[]
for j,c in enumerate(cl): rows+=[j]*len(c); cols+=list(c)
from scipy.sparse import csr_matrix as CM
Ac=CM((np.ones(len(rows)),(rows,cols)),shape=(len(cl),n5))
t0=time.time(); res=linprog(-np.ones(n5),A_ub=Ac,b_ub=np.ones(len(cl)),bounds=(0,None),method='highs')
x5=-res.fun; print('LP(U5)=',x5,'%.1fs'%(time.time()-t0),flush=True)
xstar=res.x
# for each v: restricted LP. Do 5 quick ones first.
# assign U5-local indices for N(v)∩U5
def lp_with_forbidden(forb_local):
    ub=np.ones(n5); ub[forb_local]=0.0
    r=linprog(-np.ones(n5),A_ub=Ac,b_ub=np.ones(len(cl)),bounds=list(zip(np.zeros(n5),ub)),method='highs')
    return -r.fun
for v in list(V6)[:5]:
    nv=[u5map[int(i)] for i in np.nonzero(A[v])[0] if int(i) in u5map]
    t0=time.time(); val=lp_with_forbidden(np.array(nv)); print('v',int(v),'|N|',len(nv),'LP(U5-N(v))',round(val,3),'1+LP',round(1+val,3),'%.1fs'%(time.time()-t0),flush=True)