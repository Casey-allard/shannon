import json, hashlib, itertools
from collections import defaultdict, Counter
import numpy as np
W="../../../../round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
with open(W,"rb") as f: raw=f.read()
sha=hashlib.sha256(raw).hexdigest()
data=json.loads(raw)
pts=[tuple(p) for p in data["points"]]
M=len(pts)
assert sha=="661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94"
assert M==134753 and data["d"]==10 and data["claimed_M"]==134753
assert len(set(pts))==M
b=defaultdict(list)
for p in pts: b[p[:5]].append(p[5:])
fib=defaultdict(list)
for x,ys in b.items(): fib[tuple(sorted(ys))].append(x)
fibs=sorted(fib.items(), key=lambda kv:-len(kv[0]))
Xs=[set(xs) for fy,xs in fibs]; Ys=[set(fy) for fy,xs in fibs]
assert len(Xs)==9 and len(Ys)==9
assert [len(x) for x in Xs]==[32,327,3,5,5,3,290,26,19]
assert [len(y) for y in Ys]==[367,359,348,341,26,19,8,8,8]
assert sum(len(x)*len(y) for x,y in zip(Xs,Ys))==M
U=sorted(set().union(*Xs))
assert len(U)==710 and all(s<=set(U) for s in Xs+Ys)
def close(a,b,k=5):
    return all(min((a[t]-b[t])%7,(b[t]-a[t])%7)<2 for t in range(k))
groups=[]; meta=[]
for i in range(9): groups.append(Xs[i]); meta.append({"kind":"X","i":i})
for i in range(9): groups.append(Ys[i]); meta.append({"kind":"Y","i":i})
sepchoices=[]
for i in range(9):
    for j in range(i+1,9):
        xsep=not any(close(a,b) for a in Xs[i] for b in Xs[j])
        ysep=not any(close(a,b) for a in Ys[i] for b in Ys[j])
        assert xsep or ysep
        if xsep:
            assert not (Xs[i]&Xs[j])
            groups.append(Xs[i]|Xs[j]); sepchoices.append({"i":i,"j":j,"half":"X","bit":len(groups)-1}); meta.append({"kind":"Xsep","i":i,"j":j})
        else:
            assert not (Ys[i]&Ys[j]), (i,j)
            groups.append(Ys[i]|Ys[j]); sepchoices.append({"i":i,"j":j,"half":"Y","bit":len(groups)-1}); meta.append({"kind":"Ysep","i":i,"j":j})
assert len(groups)==54
masks=[sum((1<<gi) for gi,g in enumerate(groups) if p in g) for p in U]
# verify close pairs in U mask-disjoint
close_pairs_U=0; bad=0
for i in range(len(U)):
    for j in range(i+1,len(U)):
        if close(U[i],U[j]):
            close_pairs_U+=1
            if masks[i]&masks[j]: bad+=1
assert bad==0
# verify factor subsets from mask bits equal Xs/Ys
for b_idx in range(18):
    fac={U[t] for t,m in enumerate(masks) if (m>>b_idx)&1}
    expected=Xs[b_idx] if b_idx<9 else Ys[b_idx-9]
    assert fac==expected, b_idx
# verify inclusion implications for sep bits
incl=[]
for sc in sepchoices:
    b=sc["bit"]; i=sc["i"]; j=sc["j"]
    src=(i,j) if sc["half"]=="X" else (9+i,9+j)
    for a in src:
        for m in masks:
            if (m>>a)&1: assert (m>>b)&1, (a,b)
        incl.append([a,b])
# X/Y factor group disjointness / nonzero masks
assert all(m!=0 for m in masks)
for i in range(9):
    for j in range(i+1,9):
        assert all(not(((m>>i)&1) and ((m>>j)&1)) for m in masks) # X disjoint
# build trie T4: root key coord4, then coords3,2,1; leaf entries (coord0, mask)
root={}
for p,m in zip(U,masks):
    d=root
    for c in [4,3,2,1]:
        d=d.setdefault(p[c],{})
    d.setdefault("leaves",[]).append((p[0],m))
for d in []: pass
def finalize(d):
    cs=sorted(k for k in d if k!="leaves")
    if not cs:
        d["leaves"]=sorted(d.get("leaves",[]))
    else:
        for k in cs: finalize(d[k])
finalize(root)
# stats
node_counts=defaultdict(int); leaf_hist=Counter()
def build_stats(d,level):
    cs=sorted(k for k in d if k!="leaves")
    if not cs:
        leaf_hist[len(d.get("leaves",[]))]+=1; return
    node_counts[level]+=1
    for k in cs: build_stats(d[k],level+1)
build_stats(root,0)
# candidate prefix stats via numpy for subset 1,2,3,4 (T4 convention suffix0)
arrU=np.array(U,dtype=np.int64)
def stats(coords):
    k=len(coords); sub=arrU[:,coords]; codes=np.zeros(len(U),dtype=np.int64)
    for j in range(k): codes=codes*7+sub[:,j]
    N=7**k; arr=np.bincount(codes,minlength=N).astype(np.int64).reshape((7,)*k)
    nb=arr.copy()
    for ax in range(k): nb=nb+np.roll(nb,1,axis=ax)+np.roll(nb,-1,axis=ax)
    S=int(np.sum(arr*nb)); cand=(S-len(U))//2; same=int(np.sum(arr*(arr-1)//2)); nz=arr[arr>0]
    return dict(k=k,coords=list(coords),buckets=int(nz.size),max_bucket=int(nz.max()),same=same,cross=cand-same,cand=cand)
chosen_stats=stats([1,2,3,4])
# simulate checker close calls on T4 with masks
counts={"close_calls":0,"okPairsM_close_calls":0,"okCrossLeafM_close_calls":0,"crossOneM_pair_tests":0,"crossTwoM_node_pair_tests":0,"mask_and_tests":0}
def okpair_nat(a,b):
    # (sfx,mask)
    counts["close_calls"]+=1; counts["okPairsM_close_calls"]+=1
    if close([a[0]],[b[0]],1):
        counts["mask_and_tests"]+=1
        if (a[1]&b[1])!=0: return False
    return True
def checkWM(d,level):
    if level==4:
        ls=sorted(d.get("leaves",[]))
        for i in range(len(ls)):
            for j in range(i+1,len(ls)):
                if not okpair_nat(ls[i],ls[j]): return False
        return True
    cs=[(k,d[k]) for k in sorted(k for k in d if k!="leaves")]
    ok=True
    for v,t in cs:
        if not checkWM(t,level+1): ok=False
    for i in range(len(cs)):
        v,t=cs[i]
        for j in range(i+1,len(cs)):
            w,u=cs[j]
            counts["crossOneM_pair_tests"]+=1; counts["close_calls"]+=1
            if close([v],[w],1):
                if not checkCM(t,u,level+1): ok=False
    return ok
def checkCM(t,u,level):
    if level==4:
        a=sorted(t.get("leaves",[])); b=sorted(u.get("leaves",[]))
        for x in a:
            for y in b:
                if not okpair_nat(x,y): return False
        return True
    ts=[(k,t[k]) for k in sorted(k for k in t if k!="leaves")]
    us=[(k,u[k]) for k in sorted(k for k in u if k!="leaves")]
    ok=True
    for v,a in ts:
        for w,b in us:
            counts["crossTwoM_node_pair_tests"]+=1; counts["close_calls"]+=1
            if close([v],[w],1):
                if not checkCM(a,b,level+1): ok=False
    return ok
assert checkWM(root,0)
out={"witness_sha256":sha,"M":M,"d":10,"U_size":len(U),
     "class_sizes":[len(x) for x in Xs],"fiber_sizes":[len(y) for y in Ys],
     "num_groups":len(groups),"separation_choices":sepchoices,
     "U_close_pairs":close_pairs_U,"bad_mask_intersections":bad,
     "mask_bitcount_histogram":{str(k):v for k,v in sorted(Counter(m.bit_count() for m in masks).items())},
     "trie_depth":4,"trie_leaf_entries":len(U),
     "internal_nodes_by_depth":{str(k):v for k,v in sorted(node_counts.items())},
     "leaf_size_histogram":{str(k):v for k,v in sorted(leaf_hist.items())},
     "candidate_stats_k4_prefix1234":chosen_stats,
     "all_factor_trie_candidate_stats":{str(k):min((stats(list(sub)) for sub in itertools.combinations(range(5),k)), key=lambda r:r["cand"]) for k in [1,2,3,4]},
     "checker_workload_simulation":counts,
     "factor_lengths_X":[len(x) for x in Xs],"factor_lengths_Y":[len(y) for y in Ys],
     "sum_products":sum(len(x)*len(y) for x,y in zip(Xs,Ys)),
     "note":"This is a compressed rectangle-decomposition certificate; full 134753 points are reconstructed in Lean as union of 9 products RC_i x F_i from the 710-point labeled universe U."}
# sanitize sepchoices already fine
with open("stats.json","w") as f: json.dump(out,f,indent=2)
print(json.dumps({k:v for k,v in out.items() if k!="separation_choices"},indent=2))
# save data for generator
with open("d10_cert_data.json","w") as f:
    json.dump({"U":[list(p) for p in U],"masks":masks,"sepchoices":sepchoices,"class_sizes":[len(x) for x in Xs],"fiber_sizes":[len(y) for y in Ys],
               "factor_points":[[list(p) for p in sorted(x)] for x in Xs]+[[list(p) for p in sorted(y)] for y in Ys]},f)
