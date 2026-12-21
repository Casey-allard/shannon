"""Randomized exploration of closed deletion pools Q(R) in factors d5,d6,d7
(used as component pools for high-d rectangular domain-wall swaps)."""
import json, pickle, sys, time, random, itertools, hashlib
from pathlib import Path
from collections import Counter
from pool_analysis import conflict, graph_from_pts, alpha_bb, OUT

def load_full(d):
    with open(OUT/f"factor_fullpools_d{d}.pkl","rb") as f:
        return pickle.load(f)

def q_of_R(groups, pts, R):
    R=tuple(sorted(R)); r=len(R)
    if r>16: return None
    q=[pts[i] for i in R]
    # enumerate all nonempty subsets of R; bitmask loop
    for mask in range(1,1<<r):
        sub=tuple(R[i] for i in range(r) if (mask>>i)&1)
        vs=groups.get(sub)
        if vs: q.extend(tuple(v) for v in vs)
    return q, r

def is_bipartite(adj):
    n=len(adj); color=[-1]*n
    for s in range(n):
        if color[s]!=-1: continue
        color[s]=0; st=[s]
        while st:
            u=st.pop()
            bits=adj[u]
            while bits:
                lb=bits&-bits; v=lb.bit_length()-1; bits^=lb
                if color[v]==-1:
                    color[v]=1-color[u]; st.append(v)
                elif color[v]==color[u]:
                    return False
    return True

def has_c5(adj):
    n=len(adj)
    if n<5: return None
    for comb in itertools.combinations(range(n),5):
        m=0; d0=0; ok=True
        # induced C5 check
        for i in range(5):
            ai=adj[comb[i]]; di=0
            for j in range(5):
                if i!=j and ((ai>>comb[j])&1): di+=1
            if di!=2: ok=False; break
        if ok:
            # connected automatically if 5 vertices all deg2 and not disjoint C3+C2 impossible
            return comb
    return None

def has_c5_or_c7(adj):
    for k in (5,7):
        n=len(adj)
        if n<k: continue
        for comb in itertools.combinations(range(n),k):
            ok=True
            for i in range(k):
                ai=adj[comb[i]]; di=0
                for j in range(k):
                    if i!=j and ((ai>>comb[j])&1): di+=1
                if di!=2: ok=False; break
            if ok:
                # check connected
                seen={0}; st=[0]
                while st:
                    u=st.pop()
                    for j in range(k):
                        if j not in seen and ((adj[comb[u]]>>comb[j])&1):
                            seen.add(j); st.append(j)
                if len(seen)==k: return comb
    return None

def sample(d, trials=2000, rmax=12, seed=20261221):
    data=load_full(d)
    pts=[tuple(p) for p in data["pts"]]; groups=data["groups"]; M=len(pts)
    # list of (key, #verts) for weighted choice
    keys=list(groups.keys())
    # deterministic RNG
    rng=random.Random(seed+d)
    stats=Counter(); best_gain=-99; best_rec=None
    nonbip=0; c5hits=0; alpha_gt=0; recs=[]
    t0=time.time()
    for it in range(trials):
        # build R from union of 1..3 random blocker sets (weighted toward smaller keys)
        R=set()
        target=rng.choice([2,3,4,5,6,8,10,12])
        tries=0
        while len(R)<target and tries<20:
            tries+=1
            k=keys[rng.randrange(len(keys))]
            if len(k)>rmax: continue
            new=R|set(k)
            if len(new)<=rmax: R=new
        if len(R)<2: continue
        res=q_of_R(groups,pts,tuple(sorted(R)))
        if res is None: continue
        q,r=res
        n=len(q)
        if n>60: continue
        adj=graph_from_pts(q)
        al=alpha_bb(adj)
        g=al-r
        if g>best_gain:
            best_gain=g; best_rec={"d":d,"r":r,"n":n,"alpha":al,"R":sorted(R),"q":q,
                                   "bipartite":is_bipartite(adj),"c5":bool(has_c5(adj))}
        if g>0:
            alpha_gt+=1
            print("FACTOR GAIN",d,r,n,al,sorted(R),flush=True)
        bip=is_bipartite(adj)
        if not bip:
            nonbip+=1
            c5=has_c5(adj)
            if c5:
                c5hits+=1
                print("C5 POOL",d,"r",r,"n",n,"alpha",al,"R",sorted(R),flush=True)
                recs.append({"d":d,"r":r,"n":n,"alpha":al,"R":sorted(R),"q":q,"c5":c5})
        stats[(r,n,al,bip)]+=1
        if (it+1)%200==0:
            print(f"d={d} it={it+1} nonbip={nonbip} c5={c5hits} best_gain={best_gain} time={time.time()-t0:.1f}",flush=True)
    print(json.dumps({"d":d,"trials":trials,"rmax":rmax,"best_gain":best_gain,"best":best_rec,
                      "alpha_gt_r":alpha_gt,"nonbipartite_count":nonbip,"c5_count":c5hits,
                      "time_s":round(time.time()-t0,1)}),flush=True)
    return {"d":d,"best_gain":best_gain,"best":best_rec,"alpha_gt_r":alpha_gt,
            "nonbipartite_count":nonbip,"c5_count":c5hits}

if __name__=="__main__":
    ds=[int(x) for x in sys.argv[1:]] or [5,6]
    out={}
    for d in ds:
        out[str(d)]=sample(d)
        with open(OUT/f"random_pools_d{d}.json","w") as f:
            json.dump(out[str(d)],f,indent=1)
