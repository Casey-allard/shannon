"""Exact ball-exchange search around the d6 M=1118 seed.

Group every vertex u of Z7^6 by its blocker set  B(u) = { r in S : u in N[r] }.
For a vertex v, let R = B(v).  Removing R from S leaves exactly the vertices
free whose blocker set is a non-empty subset of R; the maximum gain of the
ball(v) neighbourhood is  alpha(free) - |R|.  We solve alpha(free) exactly
by branch and bound (free sets are tiny) for every v in the chosen blocker
count classes.  Any alpha > |R| gives a verified d6 witness with M > 1118.
"""
import itertools, json, os, sys, time
from collections import defaultdict
import numpy as np
import common

D6=6; N=7**6; W=(7**np.arange(D6)).astype(np.int64)
OFFS=np.array(list(itertools.product((-1,0,1),repeat=D6)),dtype=np.int64)
DIG=np.empty((N,D6),dtype=np.int16)
for j in range(D6): DIG[:,j]=(np.arange(N)//(7**j))%7

def nbrs(v): return (((DIG[v].astype(np.int64)+OFFS)%7)@W)

def mis_bnb(verts, out):
    """Exact MIS of verts (list of global vertex ids). out=[best list]."""
    n=len(verts)
    if n==0: return []
    V=np.array(verts,dtype=np.int64)
    # adjacency bitmasks
    adj=[0]*n
    for i in range(n):
        d=np.abs(DIG[V[i]]-DIG[V])
        dc=np.minimum(d,7-d)
        conf=np.all(dc<=1,axis=1)
        m=0
        for j in np.nonzero(conf)[0]:
            if j!=i: m|=1<<int(j)
        adj[i]=m
    best=[0]; bestset=[[]]
    # greedy bitset coloring upper bound (Tomita-style simple)
    def expand(cand_mask, cur):
        if cand_mask==0:
            if len(cur)>len(bestset[0]):
                bestset[0]=cur[:]
            return
        if len(cur)+cand_mask.bit_count()<=len(bestset[0]): return
        # choose vertex with max degree in cand
        # simple: loop bits
        m=cand_mask
        bestv=-1; bestd=-1
        while m:
            lsb=m & -m; v=lsb.bit_length()-1; m-=lsb
            d=(adj[v]&cand_mask).bit_count()
            if d>bestd: bestd=d; bestv=v
        v=bestv
        # include v
        expand(cand_mask & ~(1<<v) & ~adj[v], cur+[verts[v]])
        # exclude v
        expand(cand_mask & ~(1<<v), cur)
    expand((1<<n)-1, [])
    return bestset[0]

def main():
    cmax = int(sys.argv[1]) if len(sys.argv)>1 else 8
    cmin = int(sys.argv[2]) if len(sys.argv)>2 else 2
    pts=common.load_seed(6)
    idx=[int(v) for v in common.point_index(pts,6)]
    S=set(idx)
    t0=time.time()
    # blockers per vertex
    block=[[] for _ in range(N)]
    for r in sorted(S):
        nb=nbrs(r)
        for u in nb:
            block[int(u)].append(r)
    print("built blocker lists",time.time()-t0,flush=True)
    count=np.array([len(b) for b in block],dtype=np.int16)
    groups=defaultdict(list)
    for u in range(N):
        b=block[u]
        if b:
            groups[tuple(b)].append(u)
    print("groups",len(groups),"time",time.time()-t0,flush=True)
    # vertices to test: not in S, count in range
    targets=[u for u in range(N) if u not in S and cmin<=count[u]<=cmax]
    print("targets",len(targets),flush=True)
    improved=[]
    maxgain=0
    tested=0
    for ii,v in enumerate(targets):
        R=block[v]
        c=len(R)
        free=[]
        for k in range(1,c+1):
            for comb in itertools.combinations(R,k):
                g=groups.get(comb)
                if g: free.extend(g)
        if len(free)<=c:
            continue
        # quick upper bound: greedy? just B&B
        mm=mis_bnb(free,None)
        gain=len(mm)-c
        if gain>maxgain: maxgain=gain
        if gain>0:
            improved.append((v,R,len(mm),mm))
            print("IMPROVEMENT v",v,"|R|",c,"free",len(free),"MIS",len(mm),"gain",gain,flush=True)
            # build witness
            Rset=set(R)
            keep=[r for r in idx if r not in Rset]
            full=keep+mm
            fpts=DIG[np.array(full,dtype=np.int64)].astype(np.int64).tolist()
            ver=common.verify_two_methods(fpts,6)
            assert ver["both_ok"]
            fn=os.path.join(common.ROOT,"output",f"ball_M{len(full)}_v{v}.txt")
            np.savetxt(fn,np.array(fpts,dtype=np.int64),fmt="%d")
            print("  saved",fn,"M",len(full),"sha",ver["sha256"][:16],flush=True)
            if gain>=2:
                print("  multi-gain!",flush=True)
        tested+=1
        if ii%2000==0:
            print(f"  progress {ii}/{len(targets)} tested {tested} maxgain {maxgain} t={time.time()-t0:.1f}",flush=True)
    print("DONE tested",tested,"maxgain",maxgain,"improvements",len(improved),"time",time.time()-t0,flush=True)
    with open(os.path.join(common.ROOT,"output",f"ball_exact_{cmin}_{cmax}.json"),"w") as f:
        json.dump({"cmin":cmin,"cmax":cmax,"tested":tested,"maxgain":maxgain,
                   "improvements":[[int(v),list(map(int,R)),int(sz)] for v,R,sz,mm in improved]},f,indent=1)

if __name__=="__main__":
    main()
