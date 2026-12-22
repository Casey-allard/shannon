import sys, numpy as np, random, time
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import n21_lib as L
K21=np.array([
[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
D,wt=L.buildD(K21)
dig=np.where(D==6,2,D).astype(np.int64)
m=len(D); n=21
print('m',m, 'numpy',np.__version__, hasattr(np,'bitwise_count'))
enc=np.zeros(m,dtype=np.uint64)
for c in range(n): enc |= dig[:,c].astype(np.uint64) << np.uint64(3*c)
mind=99; hist={}
counts=np.zeros(30,dtype=np.int64)
for i in range(m-1):
    x=enc[i]^enc[i+1:]
    hd=np.bitwise_count(x).astype(np.int64)//2
    mind=min(mind,int(hd.min()))
    bc=np.bincount(hd,minlength=30)
    counts[:len(bc)]+=bc
print('min hamming distance', mind)
print('pair distance histogram counts (d:count) for d<=12:', {d:int(counts[d]) for d in range(1,13) if counts[d]})
print('weight distribution of D:', {int(w):int((wt==w).sum()) for w in sorted(set(wt.tolist()))})

def partition_metrics(S):
    if len(S)==0:
        keys=np.zeros(m,dtype=np.int64)
    else:
        keys=np.zeros(m,dtype=np.int64)
        for c in S:
            keys=keys*3+dig[:,c]
    u,inv,cnt=np.unique(keys,return_inverse=True,return_counts=True)
    act=int(cnt[cnt>1].sum())
    return len(u),int((cnt>1).sum()),act

rng=np.random.default_rng(12345)
for d in [1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,18,20]:
    ns=60 if d<=10 else 200
    active=[]; ng=[]
    for _ in range(ns):
        S=rng.choice(21,size=d,replace=False)
        u,ngt,act=partition_metrics(S.tolist())
        active.append(act); ng.append(ngt)
    arr=np.array(active)
    print(f'd={d:2d} samples={ns} nonzero_active={int((arr>0).sum())}/{ns} mean_active={arr.mean():.2f} max_active={arr.max()} mean_nonsinglegroups={np.mean(ng):.2f}')
