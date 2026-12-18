#!/usr/bin/env python3
"""Round 4: LP(U5 - N(v)) for ALL v in V6, parallel; determines LP-excluded V6 vertices."""
import numpy as np, itertools, time, os, json
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from multiprocessing import Pool
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
P5=np.loadtxt(T+'/frames/U_lowe_K5.txt',dtype=np.int64); n5=len(P5)
P6=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64); code6={tuple(r):i for i,r in enumerate(P6.tolist())}
U5idx=np.array([code6[tuple(r)] for r in P5.tolist()]); u5map={int(v):i for i,v in enumerate(U5idx)}
V6=np.array([i for i in range(len(P6)) if i not in u5map])
D=np.abs(P6[:,None,:]-P6[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
code={tuple(r):i for i,r in enumerate(P5.tolist())}; offs=list(itertools.product([0,1],repeat=5)); cl=set()
for base in itertools.product(range(7),repeat=5):
    mem=[]
    for o in offs:
        q=tuple((base[j]+o[j])%7 for j in range(5))
        if q in code: mem.append(code[q])
    if len(mem)>=2: cl.add(tuple(sorted(mem)))
cl=list(cl); rows=[]; cols=[]
for j,c in enumerate(cl): rows+=[j]*len(c); cols+=list(c)
Ac=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(cl),n5))
def getN(v): return np.array([u5map[int(i)] for i in np.nonzero(A[v])[0] if int(i) in u5map],dtype=np.int64)
def solve_forb(forb):
    ub=np.ones(n5); ub[forb]=0.0
    r=linprog(-np.ones(n5),A_ub=Ac,b_ub=np.ones(len(cl)),bounds=np.stack([np.zeros(n5),ub],1),method='highs')
    return float(-r.fun) if r.status==0 else float('nan')
def work(v):
    return int(v), len(getN(v)), solve_forb(getN(v))
if __name__=='__main__':
    t0=time.time()
    with Pool(8) as p: out=p.map(work, V6.tolist())
    print('sweep done %.1fs'%(time.time()-t0), flush=True)
    vals=np.array([x[2] for x in out]); print('min',vals.min(),'max',vals.max(),'mean',vals.mean())
    print('count 1+LP<=367:',int((1+vals<=367+1e-9).sum()),' <=367.5:',int((vals<=366.5).sum()))
    print('lowest 20:', sorted([(round(x[2],3),x[0]) for x in out])[:20])
    json.dump([{'v':int(a),'d':int(b),'lp':float(c)} for a,b,c in out], open(R+'/results/lp_remove_v_sweep.json','w'))