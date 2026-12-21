import json, itertools, time
import numpy as np
from collections import defaultdict, Counter
W="../../../../round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
with open(W) as f: data=json.load(f)
pts=[tuple(p) for p in data["points"]]
M=len(pts); print("M",M)
# natural prefix k=5 bucket hist
b=defaultdict(list)
for p in pts: b[p[:5]].append(p[5:])
print("distinct X(0..4):",len(b),"size hist:",Counter(len(v) for v in b.values()))
print("distinct Y(5..9):",len(set(p[5:] for p in pts)))
# distinct fibers
fib=defaultdict(list)
for x,ys in b.items():
    fib[tuple(sorted(ys))].append(x)
print("distinct fibers:",len(fib))
for i,(fy,xs) in enumerate(sorted(fib.items(), key=lambda kv:-len(kv[0]))):
    print(i,"fiber size",len(fy),"class size",len(xs), "first x",xs[0])
# check all y in fiber are distinct and full rectangle: already by construction each x fiber exactly set
# Factor packings: check each RC_i and F_i packing in d5
def close(a,b):
    return all(min((a[t]-b[t])%7,(b[t]-a[t])%7)<2 for t in range(len(a)))
fibs=sorted(fib.items(), key=lambda kv:-len(kv[0]))
for i,(fy,xs) in enumerate(fibs):
    # check x set packing, y set packing
    cx=0
    for a in range(len(xs)):
        for bb in range(a+1,len(xs)):
            if close(xs[a],xs[bb]): cx+=1
    cy=0
    for a in range(len(fy)):
        for bb in range(a+1,len(fy)):
            if close(fy[a],fy[bb]): cy+=1
    print("rect",i,"sizes",len(xs),len(fy),"xconf",cx,"yconf",cy)
# cross compatibility matrix: does X halves separate or Y halves separate?
n=len(fibs)
print("cross matrix: Xsep? Ysep? both? neither?")
for i in range(n):
    for j in range(i+1,n):
        xi,yi=fibs[i]; xj,yj=fibs[j]
        xsep=not any(close(a,b) for a in xi for b in xj)
        ysep=not any(close(a,b) for a in yi for b in yj)
        if not (xsep or ysep):
            print("NEITHER",i,j,len(xi),len(yi),len(xj),len(yj),"xconf",sum(close(a,b) for a in xi for b in xj),"yconf",sum(close(a,b) for a in yi for b in yj))
print("cross matrix done")
# k=8,9 stats maybe memory moderate
def stats(coords):
    k=len(coords); sub=pts_arr[:,coords]
    codes=np.zeros(M,dtype=np.int64)
    for j in range(k): codes=codes*7+sub[:,j]
    N=7**k
    arr=np.bincount(codes,minlength=N).astype(np.int64).reshape((7,)*k)
    nb=arr.copy()
    for ax in range(k): nb=nb+np.roll(nb,1,axis=ax)+np.roll(nb,-1,axis=ax)
    S=int(np.sum(arr*nb)); cand=(S-M)//2
    same=int(np.sum(arr*(arr-1)//2))
    nz=arr[arr>0]
    return dict(k=k,coords=list(coords),buckets=int(nz.size),max_bucket=int(nz.max()),same=same,cross=cand-same,cand=cand)
pts_arr=np.array(pts,dtype=np.int64)
t=time.time()
for k in [8]:
    print(stats(list(range(k))), "time",time.time()-t)
