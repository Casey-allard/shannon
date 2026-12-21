"""Incremental collector of small non-perfect deletion pools Q(R) with r<=10."""
import json, pickle, sys, time, random
from pathlib import Path
from pool_analysis import graph_from_pts, alpha_bb, OUT
from random_pools import q_of_R, has_c5_or_c7, is_bipartite

def collect(d, trials=500, rmax=10, nmax=24, seed=20261221):
    with open(OUT/f"factor_fullpools_d{d}.pkl","rb") as f: data=pickle.load(f)
    pts=[tuple(p) for p in data["pts"]]; groups=data["groups"]
    keys=list(groups.keys())
    # bias to small blocker sets: collect keys of size<=4 only? Not necessary; mix
    smallkeys=[k for k in keys if len(k)<=3]
    rng=random.Random(seed+d)
    outpath=OUT/f"c5_small_d{d}.jsonl"
    nfound=0; t0=time.time()
    for it in range(trials):
        R=set(); target=rng.randint(3,rmax)
        if rng.random()<0.7 and smallkeys:
            pool=smallkeys
        else:
            pool=keys
        tries=0
        while len(R)<target and tries<30:
            tries+=1
            k=pool[rng.randrange(len(pool))]
            new=R|set(k)
            if len(new)<=rmax: R=new
        if len(R)<2: continue
        Rt=tuple(sorted(R))
        q,r=q_of_R(groups,pts,Rt)
        if len(q)>nmax: continue
        adj=graph_from_pts(q)
        if is_bipartite(adj): continue
        hole=has_c5_or_c7(adj)
        if not hole: continue
        al=alpha_bb(adj)
        rec={"d":d,"r":r,"n":len(q),"alpha":al,"R":list(Rt),"q":[list(p) for p in q],
             "hole_indices":list(hole),"hole_len":len(hole)}
        with open(outpath,"a") as f: f.write(json.dumps(rec)+"\n")
        nfound+=1
        print("saved",d,"r",r,"n",len(q),"alpha",al,"hole",len(hole),"it",it,"time",round(time.time()-t0,1),flush=True)
        if nfound>=20: break
    print("DONE",d,"found",nfound,"time",round(time.time()-t0,1),flush=True)

if __name__=="__main__":
    d=int(sys.argv[1]); trials=int(sys.argv[2]) if len(sys.argv)>2 else 500
    collect(d,trials=trials)
