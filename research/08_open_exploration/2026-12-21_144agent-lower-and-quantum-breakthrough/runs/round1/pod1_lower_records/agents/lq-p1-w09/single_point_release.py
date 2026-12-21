"""Exact single-point exchange test on the d6 M=1118 seed.

For each r in S, remove r and ask whether the unlocked candidates
(vertices whose unique blocker in S is r, plus r itself) contain an
independent set of size >= 2.  If yes, M >= 1119 (intermediate record)."""
import itertools, json, os
import numpy as np
import common

D6=6; N=7**6; W=(7**np.arange(D6)).astype(np.int64)
OFFS=np.array(list(itertools.product((-1,0,1),repeat=D6)),dtype=np.int64)
DIG=np.empty((N,D6),dtype=np.int8)
for j in range(D6): DIG[:,j]=(np.arange(N)//(7**j))%7
def nbrs(v): return (((DIG[v].astype(np.int64)+OFFS)%7)@W)

def conflict(a,b):
    return bool(np.all(np.minimum((DIG[a]-DIG[b])%7, (DIG[b]-DIG[a])%7)<=1))

def mis_small(verts):
    """exact MIS on a tiny vertex list via branch and bound"""
    n=len(verts)
    if n==0: return []
    adj=[0]*n
    for i in range(n):
        for j in range(i+1,n):
            if conflict(verts[i],verts[j]):
                adj[i]|=1<<j; adj[j]|=1<<i
    best=[0]
    def rec(i, avail_mask, cur):
        # simple branch on first available vertex
        if avail_mask==0:
            if len(cur)>len(best): best[:]=cur[:]
            return
        if len(cur)+avail_mask.bit_count()<=len(best): return
        # pick lowest bit
        v=(avail_mask & -avail_mask).bit_length()-1
        # include v
        rec(v+1, avail_mask & ~(1<<v) & ~adj[v], cur+[verts[v]])
        # exclude v
        rec(v+1, avail_mask & ~(1<<v), cur)
    rec(0,(1<<n)-1,[])
    return best

def main():
    pts=common.load_seed(6)
    idx=[int(v) for v in common.point_index(pts,6)]
    S=set(idx)
    count=np.zeros(N,dtype=np.int16)
    for v in idx: count[nbrs(v)]+=1
    # vertices with count==1
    ones=np.nonzero(count==1)[0]
    unique=[int(u) for u in ones if int(u) not in S]
    print("count==1 vertices:",len(ones)," in S:",len(ones)-len(unique)," unique non-S:",len(unique))
    # map each unique u to its unique blocker r in S
    owner={}
    for u in unique:
        # find S point in N(u)
        nb=set(int(x) for x in nbrs(u))
        rs=[r for r in nb if r in S]
        assert len(rs)==1,(u,rs)
        owner.setdefault(rs[0],[]).append(u)
    print("blockers with >=1 unique vertex:",len(owner)," max unique per blocker:",max((len(v) for v in owner.values()),default=0))
    from collections import Counter
    print("unique-per-blocker histogram:",dict(sorted(Counter(len(v) for v in owner.values()).items())))
    improved=[]
    maxgain=0
    for r,us in owner.items():
        if len(us)<1: continue
        verts=[r]+us
        mm=mis_small(verts)
        gain=len(mm)-1
        if gain>maxgain: maxgain=gain
        if gain>0:
            improved.append((r,us,len(mm)))
            print("IMPROVEMENT blocker",r,"unique",len(us),"MIS size",len(mm))
    # also test blockers with 0 unique: no gain possible
    print("max gain",maxgain,"num improving blockers",len(improved))
    with open(os.path.join(common.ROOT,"output","single_point_release.json"),"w") as f:
        json.dump({"count1_total":int(len(ones)),"unique_nons":len(unique),"blockers_with_unique":len(owner),
                   "hist":dict(sorted(Counter(len(v) for v in owner.values()).items())),
                   "max_gain":int(maxgain),"improving":[list(map(int,x)) for x in improved]},f,indent=1)
    if improved:
        r,us,_=improved[0]
        # build witness: S minus r plus MIS result
        verts=[r]+us
        mm=mis_small(verts)
        keep=[v for v in idx if v!=r]
        full=keep+mm
        assert len(full)==1118+len(mm)-1
        fpts=common.DIG[np.array(full,dtype=np.int64)].astype(np.int64).tolist()
        v=common.verify_two_methods(fpts,6); assert v["both_ok"]
        print("candidate M",len(full),"sha",v["sha256"][:16])

if __name__=="__main__":
    main()
