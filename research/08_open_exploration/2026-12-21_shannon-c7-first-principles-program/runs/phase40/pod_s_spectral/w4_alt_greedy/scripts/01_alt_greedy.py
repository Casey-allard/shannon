#!/usr/bin/env python3
"""Phase40/w4: alternative large-pool greedy systematic hitting cover search."""
import itertools,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_alt_greedy.json';P=7
Bvals=np.array([0,1,2,5,6],dtype=np.int8)
A=np.array(list(itertools.product(Bvals,repeat=7)),dtype=np.int8);A=A[np.any(A!=0,axis=1)]
print('bad set',A.shape,flush=True)
def build_pool(seed,nrand=10000,nstruct=1500):
    rng=np.random.default_rng(seed);pool=[rng.integers(0,7,size=(nrand,7),dtype=np.int16)]
    for k in [1,2,3,4]:
        arr=np.zeros((nstruct,7),dtype=np.int16)
        for t in range(nstruct):
            idx=rng.choice(7,size=k,replace=False);arr[t,idx]=rng.integers(1,7,size=k)
        pool.append(arr)
    return np.vstack(pool)
def cover_counts(U,C,chunk=256):
    counts=np.zeros(len(C),dtype=np.int32);N=len(U)
    for a in range(0,len(C),chunk):
        Cb=C[a:a+chunk];val=(U.astype(np.int16)@Cb.T)%7
        counts[a:a+len(Cb)]=np.sum((val==3)|(val==4),axis=0)
    return counts
def greedy_trial(seed,nrand,nstruct):
    t0=time.time();C=build_pool(seed,nrand,nstruct);print('pool',C.shape,flush=True);U=A.copy();chosen=[];hist=[]
    for step in range(14):
        cnt=cover_counts(U,C);best=int(np.argmax(cnt));c=C[best].copy();val=(U.astype(np.int16)@c)%7;mask=(val==3)|(val==4);U=U[~mask];chosen.append(c.tolist())
        hist.append({'step':step+1,'best_count':int(cnt[best]),'remaining':int(len(U)),'col':c.tolist(),'seconds':round(time.time()-t0,2)})
        print('step',step+1,'cov',int(cnt[best]),'remaining',len(U),'col',c.tolist(),'time',round(time.time()-t0,2),flush=True)
        if len(U)==0:break
    return {'seed':seed,'pool_size':int(len(C)),'chosen':chosen,'residual_counts':[h['remaining'] for h in hist],'history':hist,'seconds':time.time()-t0}
t0=time.time();trials=[]
for seed,nrand,nstruct in [(20261240,10000,1500),(20261241,11000,1500)]:
    tr=greedy_trial(seed,nrand,nstruct);trials.append(tr)
    if tr['residual_counts'][-1]==0:
        print('FOUND residual0 seed',seed,'wall',time.time()-t0,flush=True);break
out={'A_size':len(A),'trials':trials,'best_residual':min(t['residual_counts'][-1] for t in trials),'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('best residual',out['best_residual'],'wrote',OUT)
