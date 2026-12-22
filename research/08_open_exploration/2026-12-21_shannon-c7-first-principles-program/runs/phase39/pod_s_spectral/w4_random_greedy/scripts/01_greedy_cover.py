#!/usr/bin/env python3
"""Phase39/w4: systematic bad-set greedy cover and local search for n21 7D hitting K."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_greedy_cover.json';P=7
Bvals=[0,1,2,5,6]
A=np.array([x for x in itertools.product(Bvals,repeat=7) if x!=(0,)*7],dtype=np.int16)
print('bad set',A.shape,flush=True)
rng=np.random.default_rng(393939);t0=time.time()
# generate candidate column pool: random + sparse small entries
def candidates(nrand=300):
    C=[]
    # random F7^7
    C.append(rng.integers(0,7,size=(nrand,7),dtype=np.int16))
    # sparse 0,+-1 random nonzeros maybe 100
    C.append(rng.integers(-1,2,size=(80,7),dtype=np.int16))
    return np.vstack([c for c in C if len(c)])
def greedy_trial(ncand=300,seed=0):
    rng2=np.random.default_rng(seed);unc=np.ones(len(A),dtype=bool);cols=[];hist=[]
    for step in range(14):
        idx=np.where(unc)[0]
        # fresh candidate pool
        C=np.vstack([rng2.integers(0,7,size=(ncand,7),dtype=np.int16),rng2.integers(-1,2,size=(80,7),dtype=np.int16)])
        dots=(A[idx]@C.T)%7;hit=(dots==3)|(dots==4)
        cnt=hit.sum(axis=0);j=int(np.argmax(cnt));c=C[j].copy()
        cols.append(c.tolist());unc[idx[hit[:,j]]]=False
        hist.append({'step':step+1,'uncovered':int(unc.sum()),'newly_covered':int(cnt[j]),'best_count':int(cnt[j])})
        if unc.sum()==0:break
    return cols,hist,int(unc.sum())
trials=[]
for seed in range(2):
    cols,hist,res=greedy_trial(250,seed);trials.append({'seed':seed,'columns':cols,'history':hist,'residual_bad':res});print('trial',seed,'residual',res,'steps',len(cols),'wall',time.time()-t0,flush=True)
# local search from best random C14 minimizing residual bad (single entry changes random)
def residual(C):
    dots=(A@C.T)%7;hit=np.any((dots==3)|(dots==4),axis=1);return int((~hit).sum()),hit
bestC=None
for tr in trials:
    C=np.array(tr['columns'],dtype=np.int16);r,_=residual(C)
    if bestC is None or r<bestC[0]:bestC=(r,C)
r,C=bestC
print('local start residual',r,flush=True)
for it in range(200):
    C2=C.copy();i=rng.integers(0,14);j=rng.integers(0,7);C2[i,j]=(C2[i,j]+rng.integers(1,7))%7
    # only recompute full residual occasionally; cheap 78k*14
    r2,_=residual(C2)
    if r2<=r:C=C2;r=r2
    if it%20==0:print('local it',it,'res',r,'wall',time.time()-t0,flush=True)
# try column replacement random at residual
for it in range(80):
    C2=C.copy();i=rng.integers(0,14);C2[i]=rng.integers(0,7,size=7,dtype=np.int16);r2,_=residual(C2)
    if r2<=r:C=C2;r=r2
    if r2==0:break
out={'bad_set_size':len(A),'greedy_trials':trials,'local_best_residual':r,'local_columns':C.tolist(),'wall':time.time()-t0,
     'note':'systematic I7 +14 columns; bad a have first7 coords in {0,1,2,5,6}. Random greedy may not reach zero; known hitting K21 evaluated separately in Phase36/38.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('FINAL residual',r,'wall',time.time()-t0);print('wrote',OUT)
