import json
from collections import defaultdict
with open("../../../../../seeds/d6_M1120.json") as f:
    seed=json.load(f)
pts=[tuple(p) for p in seed["points"]]
M=len(pts)
assert M==1120 and seed["d"]==6 and seed["claimed_M"]==1120
assert len(set(pts))==M
def cyc(a,b):
    d=(a-b)%7
    return min(d,7-d)
def close(a,b): return cyc(a,b)<2

# naive
conf=0
for i in range(M):
    for j in range(i+1,M):
        if all(close(pts[i][c],pts[j][c]) for c in range(6)): conf+=1
assert conf==0
naive_pairs=M*(M-1)//2

# flat statistics for original prefix (0..k-1)
flat={}
for k in [1,2,3,4,5]:
    b=defaultdict(list)
    for p in pts: b[p[:k]].append(p)
    keys=sorted(b)
    same=sum(len(v)*(len(v)-1)//2 for v in b.values())
    bpair=0; cross=0
    for i in range(len(keys)):
        for j in range(i+1,len(keys)):
            if all(close(keys[i][t],keys[j][t]) for t in range(k)):
                bpair+=1; cross+=len(b[keys[i]])*len(b[keys[j]])
    flat[k]={"buckets_nonempty":len(keys),"max_bucket":max(len(v) for v in b.values()),
             "same_bucket_pairs":same,"close_bucket_pairs":bpair,"cross_bucket_point_pairs":cross,"candidate_pairs":same+cross}

# subset search summary (all subsets)
import itertools
subsets={}
for k in [3,4,5]:
    rows=[]
    for sub in itertools.combinations(range(6),k):
        b=defaultdict(list)
        for p in pts: b[tuple(p[c] for c in sub)].append(p)
        keys=sorted(b)
        same=sum(len(v)*(len(v)-1)//2 for v in b.values())
        bpair=0; cross=0
        for i in range(len(keys)):
            for j in range(i+1,len(keys)):
                if all(close(keys[i][t],keys[j][t]) for t in range(k)):
                    bpair+=1; cross+=len(b[keys[i]])*len(b[keys[j]])
        rows.append({"subset":list(sub),"buckets_nonempty":len(keys),"max_bucket":max(len(v) for v in b.values()),
                     "same_bucket_pairs":same,"close_bucket_pairs":bpair,"cross_bucket_point_pairs":cross,"candidate_pairs":same+cross})
    rows.sort(key=lambda r:(r["candidate_pairs"],r["close_bucket_pairs"],r["buckets_nonempty"]))
    subsets[k]=rows

# chosen trie: order coordinates 5,4,3,2,1; suffix 0
# build actual nested list mapping
root={}
for p in pts:
    d=root
    for c in [5,4,3,2,1]:
        d=d.setdefault(p[c], {})
    d.setdefault("sfx",[]).append(p[0])
node_counts=defaultdict(int)
leaf_sizes=defaultdict(int)
def build_stats(d, level):
    cs=sorted(k for k in d if k!="sfx")
    if not cs:
        leaf_sizes[len(d.get("sfx",[]))]+=1
        return
    node_counts[level]+=1
    for k in cs: build_stats(d[k], level+1)
build_stats(root,0)

# simulate checker close-call counts and node visits
counts={"close_calls":0,"okPairs_close_calls":0,"okCrossLeaf_close_calls":0,"crossOne_pair_tests":0,"crossTwo_node_pair_tests":0}
def closec(a,b):
    counts["close_calls"]+=1
    return close(a,b)
def okPairs_nat(xs):
    for i in range(len(xs)):
        for j in range(i+1,len(xs)):
            counts["close_calls"]+=1; counts["okPairs_close_calls"]+=1
            if close(xs[i],xs[j]): return False
    return True
def okCross_nat(xs,ys):
    for x in xs:
        for y in ys:
            counts["close_calls"]+=1; counts["okCrossLeaf_close_calls"]+=1
            if close(x,y): return False
    return True
def checkW(d, level):
    # d is node dict if level<5, or leaf dict with sfx
    if level==5:
        return okPairs_nat(sorted(d.get("sfx",[])))
    cs=[(k,d[k]) for k in sorted(k for k in d if k!="sfx")]
    ok=True
    for v,t in cs:
        if not checkW(t,level+1): ok=False
    for i in range(len(cs)):
        v,t=cs[i]
        for j in range(i+1,len(cs)):
            w,u=cs[j]
            counts["crossOne_pair_tests"]+=1
            counts["close_calls"]+=1
            if close(v,w):
                if not checkC(t,u,level+1): ok=False
    return ok
def checkC(t,u,level):
    if level==5:
        return okCross_nat(sorted(t.get("sfx",[])), sorted(u.get("sfx",[])))
    ts=[(k,t[k]) for k in sorted(k for k in t if k!="sfx")]
    us=[(k,u[k]) for k in sorted(k for k in u if k!="sfx")]
    ok=True
    for v,a in ts:
        for w,b in us:
            counts["close_calls"]+=1; counts["crossTwo_node_pair_tests"]+=1
            if close(v,w):
                if not checkC(a,b,level+1): ok=False
    return ok
ok=checkW(root,0)
assert ok

# verify flatten equals seed points in generated order
def flatten(d, path):
    cs=sorted(k for k in d if k!="sfx")
    if not cs:
        for s in sorted(d.get("sfx",[])):
            yield tuple(path+[s])
    else:
        for k in cs:
            yield from flatten(d[k], path+[k])
# path is coords 5,4,3,2,1 -> reverse to get 1,2,3,4,5 then suffix 0
flat_trie=[(p[-1],)+tuple(reversed(p[:-1])) for p in flatten(root,[])]
assert sorted(flat_trie)==sorted(pts), (len(flat_trie), len(pts))
# check our cvToPoint coordinate order: root key=coord5,...,leaf coord0 -> full vector [coord0,coord1,...,coord5]
# In flatten path order [c5,c4,c3,c2,c1], suffix appended -> p=[c5,c4,c3,c2,c1,c0]; full = [c0,c1,c2,c3,c4,c5] = p reversed
flat_pts=[tuple(reversed(p)) for p in flatten(root,[])]
assert sorted(flat_pts)==sorted(pts)

out={
 "seed_path":"seeds/d6_M1120.json",
 "seed_sha256":"ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7",
 "M":M,"d":6,"naive_unordered_pairs":naive_pairs,"naive_conflicts":conf,
 "flat_prefix_0_to_k_minus_1":{str(k):v for k,v in flat.items()},
 "subset_search":{str(k):rows[:8] for k,rows in subsets.items()},
 "chosen":{"prefix_order":[5,4,3,2,1],"suffix_coordinate":0,
           "buckets_nonempty":sum(leaf_sizes.values()),"max_bucket":max(leaf_sizes),
           "leaf_size_histogram":{str(k):v for k,v in sorted(leaf_sizes.items())},
           "internal_nodes_by_depth":{str(k):v for k,v in sorted(node_counts.items())},
           "candidate_pairs":sum(len(d.get("sfx",[]))*(len(d.get("sfx",[]))-1)//2 for d in [] ) if False else None},
 "checker_workload_simulation":counts
}
# compute chosen candidate pairs from flat k=5 subset (1,2,3,4,5)
row=[r for r in subsets[5] if r["subset"]==[1,2,3,4,5]][0]
out["chosen"]["candidate_pairs"]=row["candidate_pairs"]
out["chosen"]["same_bucket_pairs"]=row["same_bucket_pairs"]
out["chosen"]["cross_bucket_point_pairs"]=row["cross_bucket_point_pairs"]
out["chosen"]["close_bucket_pairs"]=row["close_bucket_pairs"]
with open("stats.json","w") as f: json.dump(out,f,indent=2)
print("naive",naive_pairs,"conf",conf)
for k,v in flat.items(): print("flat",k,v)
print("chosen",out["chosen"])
print("leaf histogram",dict(leaf_sizes))
print("internal nodes",dict(node_counts))
print("checker workload",counts)
