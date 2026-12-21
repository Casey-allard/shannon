import json, itertools, sys, time
import numpy as np
W="../../../../round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
with open(W) as f:
    data=json.load(f)
pts=np.array(data["points"],dtype=np.int64)
M=len(pts); d=data["d"]
print("M",M,"d",d,"claimed",data["claimed_M"],"shape",pts.shape,"uniq",len(set(map(tuple,pts.tolist()))))
def stats(coords):
    k=len(coords)
    sub=pts[:,coords]
    codes=np.zeros(M,dtype=np.int64)
    for j in range(k):
        codes=codes*7+sub[:,j]
    N=7**k
    arr=np.bincount(codes,minlength=N).astype(np.int64).reshape((7,)*k)
    # cyclic neighbor sum over each axis (delta in {-1,0,1})
    nb=arr.copy()
    for ax in range(k):
        nb = nb + np.roll(nb,1,axis=ax) + np.roll(nb,-1,axis=ax)
    S=int(np.sum(arr*nb))
    cand=(S-M)//2
    same=int(np.sum(arr*(arr-1)//2))
    nz=arr[arr>0]
    return {"k":k,"coords":list(coords),"buckets":int(nz.size),"max_bucket":int(nz.max()) if nz.size else 0,
            "same_bucket_pairs":same,"cross_bucket_point_pairs":cand-same,"candidate_pairs":cand}

t0=time.time()
print("natural prefixes:")
for k in range(1,8):
    r=stats(list(range(k)))
    print(r)
print("done in",time.time()-t0)
print("other orders k=5:")
for coords in [[5,6,7,8,9],[0,1,2,3,4],[0,1,5,6,7],[0,5,6,7,8,9],[0,1,2,5,6,7],[0,1,2,3,5,6]]:
    print(stats(coords))
