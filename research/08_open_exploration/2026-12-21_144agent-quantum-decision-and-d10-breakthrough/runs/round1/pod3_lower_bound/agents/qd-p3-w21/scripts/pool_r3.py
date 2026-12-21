"""Enumerate all closed deletion sets R of size 3 (unions of blocker sets) for
factors d4,d5,d6; compute Q(R), alpha, and odd hole/antihole detection."""
import json, pickle, sys, time, itertools
from pathlib import Path
from collections import Counter
from pool_analysis import conflict, graph_from_pts, alpha_bb, OUT

def odd_cycle(adj, k):
    n=len(adj)
    if n<k: return False
    for comb in itertools.combinations(range(n),k):
        m=0; deg=[0]*k
        for i in range(k):
            ai=adj[comb[i]]
            for j in range(i+1,k):
                if (ai>>comb[j])&1:
                    m+=1; deg[i]+=1; deg[j]+=1
        if m==k and all(d==2 for d in deg):
            # connected check
            seen={0}; st=[0]
            while st:
                u=st.pop()
                for j in range(k):
                    if j not in seen and ((adj[comb[u]]>>comb[j])&1):
                        seen.add(j); st.append(j)
            if len(seen)==k: return True
    return False

def nonperfect_cert(adj):
    n=len(adj)
    if odd_cycle(adj,5) or odd_cycle(adj,7): return "odd_hole"
    full=(1<<n)-1
    comp=[full & ~(adj[i]|(1<<i)) for i in range(n)]
    if odd_cycle(comp,5) or odd_cycle(comp,7): return "odd_antihole"
    return None

def q_for_R(groups, pts, R):
    R=tuple(sorted(R)); extra=[]
    r=len(R)
    for mask in range(1,1<<r):
        sub=tuple(R[i] for i in range(r) if (mask>>i)&1)
        vs=groups.get(sub)
        if vs: extra.extend(vs)
    return tuple(pts[i] for i in R)+tuple(tuple(x) for x in extra)

def closed_R2_all(groups, pts, M):
    """All closed R of size 1 or 2 with nonempty outside pool."""
    gkeys=list(groups.keys())
    res=set()
    for k in gkeys:
        if len(k)<=2: res.add(tuple(sorted(k)))
    sing=[k[0] for k in gkeys if len(k)==1]
    for i in range(len(sing)):
        for j in range(i+1,len(sing)):
            a,b=sing[i],sing[j]
            res.add((a,b) if a<b else (b,a))
    return res

def analyze(d):
    path=OUT/f"factor_pools_d{d}_c{5 if d<=6 else 4}.pkl"
    with open(path,'rb') as f: data=pickle.load(f)
    pts=[tuple(p) for p in data['pts']]; groups=data['groups']; M=len(pts)
    t0=time.time()
    R2=closed_R2_all(groups,pts,M)
    print(f"d={d} R2 closed {len(R2)}",flush=True)
    R3=set()
    gkeys=list(groups.keys())
    # size3 groups directly
    for k in gkeys:
        if len(k)==3: R3.add(k)
    # expand R2 by group T with union size 3
    # index groups by size <=3
    small=[k for k in gkeys if len(k)<=3]
    # for efficiency, map each element to groups containing it? For each R2 and c not in R2 look up
    # groups that are subsets of R2 U {c} and include c.
    groupset=set(gkeys)
    for R in R2:
        if len(R)!=2: continue
        a,b=R
        # candidate c: elements of any group T with T subset R U {c}; loop over groups T of size2 or3 that contain one of a,b? Better:
        # T must be subset R U {c} and contain c. So T\{c} is a nonempty subset of R.
        for c in range(M):
            if c==a or c==b: continue
            ok=False
            for sub in ((a,),(b,),(a,b)):
                key=tuple(sorted(sub+(c,)))
                if key in groupset: ok=True; break
            if ok:
                R3.add(tuple(sorted((a,b,c))))
    print(f"d={d} R3 closed {len(R3)} time {time.time()-t0:.1f}",flush=True)
    stats=Counter(); types=Counter(); reps={}; alpha_gt=0; nonperf=Counter()
    t1=time.time()
    for idx,R in enumerate(sorted(R3)):
        q=q_for_R(groups,pts,R)
        n=len(q)
        adj=graph_from_pts(q)
        al=alpha_bb(adj)
        if al>3:
            alpha_gt+=1; print("FACTOR GAIN",d,R,al,flush=True)
        deg=tuple(sorted(x.bit_count() for x in adj)); m=sum(deg)//2
        sig=(n,m,deg,al)
        types[sig]+=1
        if sig not in reps:
            reps[sig]={"adj":adj,"q":q,"R":R,"nonperf":nonperfect_cert(adj)}
            if reps[sig]["nonperf"]: nonperf[reps[sig]["nonperf"]]+=1
        stats[(n,)]+=1
        if idx%100000==0 and idx>0: print(" progress",idx,time.time()-t1,flush=True)
    print(json.dumps({"d":d,"n_R3":len(R3),"qsize_hist":{str(k[0]):v for k,v in sorted(stats.items())},
        "num_types":len(types),"alpha_gt_3":alpha_gt,"nonperfect_types":sum(nonperf.values()),"nonperf":dict(nonperf),
        "time_s":round(time.time()-t1,1)},indent=1),flush=True)
    # show top types by n and nonperfect
    for sig,c in sorted(types.items(), key=lambda kv:(-kv[0][0],-kv[1]))[:15]:
        print("  type n,m,deg,alpha",sig,"count",c,"nonperf",reps[sig]["nonperf"])
    # save nonperfect reps
    nps={str(i):{"R":reps[s]["R"],"q":reps[s]["q"],"adj":reps[s]["adj"],"kind":reps[s]["nonperf"]}
         for i,s in enumerate(reps) if reps[s]["nonperf"]}
    with open(OUT/f"nonperfect_r3_d{d}.json","w") as f:
        json.dump(nps,f,indent=1)

if __name__=="__main__":
    for d in [int(x) for x in sys.argv[1:]] or [4,5]:
        analyze(d)
