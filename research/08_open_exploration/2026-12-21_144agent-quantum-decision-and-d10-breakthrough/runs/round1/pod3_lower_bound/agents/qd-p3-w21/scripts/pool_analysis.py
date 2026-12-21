"""Enumerate closed deletion sets R (unions of low-blocker sets) of small size
for a factor seed, compute Q(R) = {v: C(v) subset R} (includes R), the exact
alpha of the induced conflict graph, and graph-type invariants."""
import json, pickle, sys, time, itertools
from pathlib import Path
from collections import defaultdict, Counter

HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"

def conflict(a,b):
    return all(min(abs(x-y),7-abs(x-y))<=1 for x,y in zip(a,b))

def graph_from_pts(qpts):
    n=len(qpts)
    adj=[0]*n
    for i in range(n):
        for j in range(i+1,n):
            if conflict(qpts[i],qpts[j]):
                adj[i]|=1<<j; adj[j]|=1<<i
    return adj

def alpha_bb(adj):
    n=len(adj)
    if n==0: return 0
    # branch and bound max independent
    best=0
    def rec(cand, cur):
        nonlocal best
        if cur+cand.bit_count()<=best: return
        if cand==0:
            if cur>best: best=cur
            return
        # pick vertex with max degree in cand
        c=cand; v=-1; md=-1
        while c:
            lb=c&-c; i=lb.bit_length()-1
            d=(adj[i]&cand).bit_count()
            if d>md: md=d; v=i
            c^=lb
        rec(cand & ~adj[v] & ~(1<<v), cur+1)
        rec(cand & ~(1<<v), cur)
    rec((1<<n)-1,0)
    return best

def has_induced_odd_hole_5_7(adj):
    """Return True if induced C5 or C7 exists (enough to certify non-perfect for small graphs)."""
    n=len(adj)
    if n<5: return False
    for k in (5,7):
        if n<k: continue
        for comb in itertools.combinations(range(n),k):
            # count induced edges
            idx={v:i for i,v in enumerate(comb)}
            m=0; deg=[0]*k
            for i in range(k):
                for j in range(i+1,k):
                    if (adj[comb[i]]>>comb[j])&1:
                        m+=1; deg[i]+=1; deg[j]+=1
            if m==k and all(d==2 for d in deg):
                # connected? cycle of length k with k edges and all deg2 -> union cycles; check connected
                seen={0}; st=[0]
                pos={v:i for i,v in enumerate(comb)}
                while st:
                    u=st.pop()
                    for j in range(k):
                        if j not in seen and ((adj[comb[u]]>>comb[j])&1):
                            seen.add(j); st.append(j)
                if len(seen)==k:
                    return True
    return False

def enumerate_r12(groups, pts, rmax=2):
    """Yield (R_tuple, Q_pts) for all r=1,2 closed deletion sets that can have |Q|>=3."""
    gkeys=list(groups.keys())
    sing=[k for k in gkeys if len(k)==1]
    sing_set=set(sing)
    res=[]
    # r=1: any singleton group
    for k in sing:
        q=tuple(pts[i] for i in k) + tuple(tuple(x) for x in groups[k])
        res.append((k,q,1))
    # r=2 candidates
    seen=set()
    # (a) size-2 blocker groups
    for k in gkeys:
        if len(k)==2:
            if k in seen: continue
            seen.add(k)
            subs=[(k[0],),(k[1],),k]
            extra=[]
            for s in subs:
                extra+=groups.get(s,[])
            q=tuple(pts[i] for i in k)+tuple(tuple(x) for x in extra)
            res.append((k,q,2))
    # (b) pairs of singleton blocker groups
    for i in range(len(sing)):
        a=sing[i][0]
        for j in range(i+1,len(sing)):
            b=sing[j][0]
            k=(a,b) if a<b else (b,a)
            if k in seen: continue
            seen.add(k)
            subs=[(k[0],),(k[1],),k]
            extra=[]
            for s in subs:
                extra+=groups.get(s,[])
            q=tuple(pts[i] for i in k)+tuple(tuple(x) for x in extra)
            res.append((k,q,2))
    return res

def analyze_factor(d, rmax=2, limit=None):
    path=OUT/f"factor_pools_d{d}_c{5 if d<=6 else 4}.pkl"
    with open(path,'rb') as f: data=pickle.load(f)
    pts=[tuple(p) for p in data['pts']]
    groups=data['groups']
    t0=time.time()
    entries=enumerate_r12(groups,pts,rmax)
    print(f"d={d} enumerated R sets: {len(entries)} time {time.time()-t0:.1f}",flush=True)
    if limit: entries=entries[:limit]
    types=Counter()
    type_rep={}
    qsize_hist=Counter()
    alpha_gt=0
    nonperf=Counter()
    r_hist=Counter()
    reps=[]
    for idx,(R,qpts,r) in enumerate(entries):
        n=len(qpts)
        qsize_hist[(r,n)]+=1
        adj=graph_from_pts(qpts)
        al=alpha_bb(adj)
        if al>r:
            alpha_gt+=1
            print("FACTOR GAIN CANDIDATE",d,R,al,r,flush=True)
        # invariants
        deg=tuple(sorted(x.bit_count() for x in adj))
        m=sum(deg)//2
        sig=(r,n,m,deg,al)
        types[sig]+=1
        if sig not in type_rep:
            odd=has_induced_odd_hole_5_7(adj)
            type_rep[sig]={"adj":adj,"qpts":qpts,"R":R,"odd":odd}
            if odd: nonperf[(r,n,m)]+=1
        if idx%10000==0 and idx>0:
            print(" progress",idx,time.time()-t0,flush=True)
    print(json.dumps({
        "d":d,"num_R":len(entries),"qsize_hist":{f"r{r}_n{n}":c for (r,n),c in sorted(qsize_hist.items())},
        "num_types":len(types),"alpha_gt_r":alpha_gt,
        "nonperfect_by_sig":{str(k):v for k,v in nonperf.items()},
    },indent=1),flush=True)
    return {"d":d,"entries":len(entries),"types":types,"type_rep":type_rep,"alpha_gt":alpha_gt}

if __name__=="__main__":
    ds=[int(x) for x in sys.argv[1:]] or [4,5,6]
    allout={}
    for d in ds:
        allout[d]=analyze_factor(d)
        # save summary only (adj arrays pickled separately optional)
    # report types with largest n
    for d,res in allout.items():
        print("=== d",d,"types",len(res["types"]))
        ts=sorted(res["types"].items(), key=lambda kv:(-kv[0][1],-res["types"][kv[0]]))[:20]
        for sig,c in ts:
            rep=res["type_rep"][sig]
            print(" ",sig,"count",c,"odd",rep["odd"])
