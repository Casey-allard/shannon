import os, sys, time, random, json, math
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from catalyst_model import *
SEED=os.path.normpath(os.path.join(HERE,"..","..","..","..","..","seeds","d8_M12143.txt"))
model=build_model()
comp_bits=model["comp_bits"]; weights=model["weights"]; n=model["neigh"]; K=len(weights); ALL=(1<<K)-1
def recalc_allowed(u,arr,bits=None):
    if bits is None: bits=ALL
    for v in n[u]: bits &= comp_bits[arr[v]]
    return bits
def recalc_neighbors(u,arr,allowed):
    for v in n[u]: allowed[v]=recalc_allowed(v,arr)
def best_allowed(bits,cur=-1):
    best=-1; bw=-1
    bb=bits
    while bb:
        lsb=bb&-bb; idx=lsb.bit_length()-1; bb^=lsb
        w=weights[idx]
        if w>bw or (w==bw and idx==cur): bw=w; best=idx
    return best,bw
def objective(arr): return sum(weights[a] for a in arr)
def greedy_on(D, arr, allowed, rng, noise=False):
    # set D already cleared, arr/allowed consistent
    order=list(D); rng.shuffle(order)
    for _ in range(4):
        changed=False
        for u in order:
            bits=allowed[u]
            cand=[]; bb=bits
            while bb:
                lsb=bb&-bb; cand.append(lsb.bit_length()-1); bb^=lsb
            if noise:
                mx=max(weights[c] for c in cand)
                pool=[c for c in cand if weights[c]>=mx-15]
                b=rng.choice(pool)
            else:
                b=cand[0]
                for c in cand[1:]:
                    if weights[c]>weights[b]: b=c
            if weights[b]>weights[arr[u]]:
                arr[u]=b; changed=True
                recalc_neighbors(u,arr,allowed)
        if not changed: break
    return arr
def run(seed=1, iters=20000, save=None):
    rng=random.Random(seed)
    arr0,_=seed_assignment(model,SEED)
    arr=arr0[:]
    allowed=[recalc_allowed(u,arr) for u in range(343)]
    obj=objective(arr); best=arr[:]; bobj=obj
    t0=time.time()
    for it in range(iters):
        # choose destroy set
        typ=rng.random()
        if typ<0.5:
            # ball radius 1 around random center
            c=(rng.randrange(7),rng.randrange(7),rng.randrange(7))
            D=[]
            for dx in (-1,0,1):
                for dy in (-1,0,1):
                    for dz in (-1,0,1):
                        D.append(((c[0]+dx)%7)*49+((c[1]+dy)%7)*7+((c[2]+dz)%7))
        elif typ<0.8:
            k=rng.randrange(8,30)
            D=rng.sample(range(343),k)
        else:
            # ball radius 2 axis-sparse: points with <=? use 5x5x5 sample subsample
            c=(rng.randrange(7),rng.randrange(7),rng.randrange(7))
            D=[]
            for dx in range(-2,3):
                for dy in range(-2,3):
                    for dz in range(-2,3):
                        if rng.random()<0.25:
                            D.append(((c[0]+dx)%7)*49+((c[1]+dy)%7)*7+((c[2]+dz)%7))
        D=list(dict.fromkeys(D))
        # save state on D and neighbor allowed
        base=arr[:]
        oldc=sum(weights[arr[u]] for u in D)
        # clear D
        for u in D: arr[u]=0
        for u in D: recalc_neighbors(u,arr,allowed)
        # recompute allowed for D (neighbors in D cleared already so order matters: recalc all allowed for D)
        for u in D: allowed[u]=recalc_allowed(u,arr)
        # run few randomized greedy rebuilds, keep best
        bestD=None; bestDobj=-1
        for rep in range(3):
            arrt=arr[:]  # copy (small)
            allowedt=allowed[:]
            greedy_on(D,arrt,allowedt,rng,noise=(rep>0))
            o=sum(weights[arrt[u]] for u in D)
            if o>bestDobj: bestDobj=o; bestD=arrt
        # accept if improves (or SA)
        T=max(1.0, 40.0*(1-it/iters))
        delta=bestDobj-oldc
        if delta>=0 or rng.random()<math.exp(delta/T):
            arr=bestD
            allowed=[recalc_allowed(u,arr) for u in range(343)]
        else:
            arr=base
            allowed=[recalc_allowed(u,arr) for u in range(343)]
        obj=objective(arr)
        if obj>bobj:
            bobj=obj; best=arr[:]
            print(f"[lns seed {seed}] it {it} new best {bobj} t={time.time()-t0:.1f}s", flush=True)
    print("DONE seed",seed,"best",bobj,"feasible",assignment_feasible(model,best),"t",time.time()-t0)
    if save:
        with open(save,"w") as f: json.dump({"seed":seed,"objective":bobj,"masks":model["masks"],"assignment":best,"prefix_coords":[list(model["pt"](i)) for i in range(343)]},f)
    return best,bobj
if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument("--seed",type=int,default=1); ap.add_argument("--iters",type=int,default=3000); ap.add_argument("--save",default="")
    a=ap.parse_args()
    run(a.seed,a.iters,a.save)
