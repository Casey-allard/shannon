#!/usr/bin/env python3
"""Round 4: LP(U5 - N(v) - N(w)) for random pairs of V6; see if |A|+LP drops to <=367 for |A|=2."""
import numpy as np, itertools, time, json
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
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
Nof={int(v):np.array([u5map[int(i)] for i in np.nonzero(A[v])[0] if int(i) in u5map],dtype=np.int64) for v in V6}
# precompute N as boolean masks
def solve_forb(forb):
    ub=np.ones(n5); ub[forb]=0.0
    r=linprog(-np.ones(n5),A_ub=Ac,b_ub=np.ones(len(cl)),bounds=np.stack([np.zeros(n5),ub],1),method='highs')
    return float(-r.fun) if r.status==0 else float('nan')
rng=np.random.default_rng(11); pairs=[(int(rng.choice(V6)),int(rng.choice(V6))) for _ in range(24)]
pairs=[(a,b) for a,b in pairs if a!=b]
t0=time.time(); res=[]
for a,b in pairs:
    forb=np.union1d(Nof[a],Nof[b]); val=solve_forb(forb); res.append((a,b,len(forb),round(val,3),round(2+val,3)))
    print(res[-1], flush=True)
print('elapsed',time.time()-t0)
vals=np.array([r[3] for r in res]); print('min/max',vals.min(),vals.max(),'count 2+LP<=367',int((2+vals<=367).sum()),'of',len(res))
json.dump(res, open(R+'/results/lp_pair_sample.json','w'))