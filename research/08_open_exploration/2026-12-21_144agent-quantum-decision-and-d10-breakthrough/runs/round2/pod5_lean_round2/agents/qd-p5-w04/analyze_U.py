import json, itertools, time
import numpy as np
from collections import defaultdict, Counter
W="../../../../round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
with open(W) as f: data=json.load(f)
pts=[tuple(p) for p in data["points"]]
b=defaultdict(list)
for p in pts: b[p[:5]].append(p[5:])
fib=defaultdict(list)
for x,ys in b.items(): fib[tuple(sorted(ys))].append(x)
fibs=sorted(fib.items(), key=lambda kv:-len(kv[0]))
Xs=[set(xs) for fy,xs in fibs]; Ys=[set(fy) for fy,xs in fibs]
U=sorted(set().union(*Xs))
print("U size",len(U), "allfac subset U", all(s<=set(U) for s in Xs+Ys))
idx={p:i for i,p in enumerate(U)}
def close(a,b,k=5):
    return all(min((a[t]-b[t])%7,(b[t]-a[t])%7)<2 for t in range(k))
# constraint groups: 0..8 X packings, 9..17 Y packings, then 36 separation unions
groups=[]
group_names=[]
for i in range(9): groups.append(Xs[i]); group_names.append(("X",i))
for i in range(9): groups.append(Ys[i]); group_names.append(("Y",i))
sepchoices=[]
for i in range(9):
    for j in range(i+1,9):
        xsep=not any(close(a,b) for a in Xs[i] for b in Xs[j])
        ysep=not any(close(a,b) for a in Ys[i] for b in Ys[j])
        assert xsep or ysep
        if xsep:
            groups.append(Xs[i]|Xs[j]); sepchoices.append(("X",i,j)); group_names.append(("Xsep",i,j))
        else:
            groups.append(Ys[i]|Ys[j]); sepchoices.append(("Y",i,j)); group_names.append(("Ysep",i,j))
print("groups",len(groups), "sep choices X/Y", sum(1 for s in sepchoices if s[0]=="X"), sum(1 for s in sepchoices if s[0]=="Y"))
masks=[]
for p in U:
    m=0
    for gi,g in enumerate(groups):
        if p in g: m |= (1<<gi)
    masks.append(m)
print("mask bitcount hist",Counter(m.bit_count() for m in masks))
# verify all close pairs in U have mask intersection zero
pairs=0; bad=0
for i in range(len(U)):
    for j in range(i+1,len(U)):
        if close(U[i],U[j]):
            pairs+=1
            if masks[i]&masks[j]: bad+=1
print("close pairs in U",pairs,"bad mask intersections",bad)
# Also list conflict pairs within same group? none expected
# trie stats for U
arrU=np.array(U,dtype=np.int64); M=len(U)
def stats(coords):
    k=len(coords); sub=arrU[:,coords]; codes=np.zeros(M,dtype=np.int64)
    for j in range(k): codes=codes*7+sub[:,j]
    N=7**k; arr=np.bincount(codes,minlength=N).astype(np.int64).reshape((7,)*k)
    nb=arr.copy()
    for ax in range(k): nb=nb+np.roll(nb,1,axis=ax)+np.roll(nb,-1,axis=ax)
    S=int(np.sum(arr*nb)); cand=(S-M)//2; same=int(np.sum(arr*(arr-1)//2)); nz=arr[arr>0]
    return dict(k=k,coords=list(coords),buckets=int(nz.size),max_bucket=int(nz.max()),same=same,cross=cand-same,cand=cand)
for k in [1,2,3,4]:
    best=[]
    for sub in itertools.combinations(range(5),k):
        best.append(stats(sub))
    best.sort(key=lambda r:r["cand"])
    print("k",k,"best:",best[0], "worst cand",best[-1]["cand"])
# candidate counts for each factor set individually for k=4 (prefix 4 coords, suffix coord)
# and separation groups maybe
# print masks distribution summary
print("U first",U[:3])
print("num groups",len(groups))
# save analysis metadata
out={"U": [list(p) for p in U], "masks":masks, "groups":len(groups), "sepchoices":sepchoices,
     "group_names":group_names, "close_pairs_U":pairs, "bad":bad}
with open("analyze_U.json","w") as f: json.dump(out,f)
