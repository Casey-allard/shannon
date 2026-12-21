"""Collect non-perfect (C5/C7-bearing) deletion pools Q(R) in factors."""
import json, pickle, sys, time, random, itertools
from pathlib import Path
from collections import Counter
from pool_analysis import graph_from_pts, alpha_bb, OUT
from random_pools import q_of_R, has_c5_or_c7, is_bipartite

def collect(d, trials=2000, rmax=12, nmax=28, max_saved=30, seed=20261221):
    with open(OUT/f"factor_fullpools_d{d}.pkl","rb") as f: data=pickle.load(f)
    pts=[tuple(p) for p in data["pts"]]; groups=data["groups"]
    keys=list(groups.keys())
    rng=random.Random(seed+d)
    saved=[]; seen_R=set(); t0=time.time(); stats=Counter()
    for it in range(trials):
        R=set(); target=rng.choice([3,4,5,6,7,8,9,10,11,12])
        tries=0
        while len(R)<target and tries<25:
            tries+=1
            k=keys[rng.randrange(len(keys))]
            if len(k)>rmax: continue
            new=R|set(k)
            if len(new)<=rmax: R=new
        if len(R)<2: continue
        Rt=tuple(sorted(R))
        if Rt in seen_R: continue
        seen_R.add(Rt)
        q,r=q_of_R(groups,pts,Rt)
        n=len(q)
        if n>nmax: continue
        adj=graph_from_pts(q)
        # quick bipartite filter
        if is_bipartite(adj):
            stats["bip"]+=1; continue
        c5=has_c5_or_c7(adj)
        if not c5:
            stats["nonbip_nohole"]+=1; continue
        al=alpha_bb(adj)
        rec={"d":d,"r":r,"n":n,"alpha":al,"R":list(Rt),"q":[list(p) for p in q],"hole_indices":list(c5)}
        saved.append(rec); stats["c5"]+=1
        print("saved",d,"it",it,"r",r,"n",n,"alpha",al,"hole",len(c5),"time",round(time.time()-t0,1),flush=True)
        if len(saved)>=max_saved: break
        if it%100==0: print(" progress",d,it,time.time()-t0,dict(stats),flush=True)
    with open(OUT/f"c5_pools_d{d}.json","w") as f:
        json.dump({"d":d,"saved":saved,"stats":dict(stats),"trials":it+1,"time_s":round(time.time()-t0,1)},f,indent=1)
    print("DONE",d,"saved",len(saved),"stats",dict(stats),"time",round(time.time()-t0,1),flush=True)

if __name__=="__main__":
    d=int(sys.argv[1]); trials=int(sys.argv[2]) if len(sys.argv)>2 else 2000
    collect(d,trials=trials)
