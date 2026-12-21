import os, sys, time, random, json, math
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from catalyst_model import *
SEED=os.path.normpath(os.path.join(HERE,"..","..","..","..","..","seeds","d8_M12143.txt"))
model=build_model()
comp_bits=model["comp_bits"]; weights=model["weights"]; n=model["neigh"]; comp=model["comp"]
K=len(weights); ALL=(1<<K)-1
NW=[len(n[u]) for u in range(343)]
# candidate masks by weight for choosing among allowed
def best_mask(u,arr):
    bits=ALL if False else None
    bits=ALL
    for v in n[u]: bits &= comp_bits[arr[v]]
    cur=arr[u]; best=cur; bw=weights[cur]
    bb=bits
    while bb:
        lsb=bb&-bb; idx=lsb.bit_length()-1; bb^=lsb
        w=weights[idx]
        if w>bw or (w==bw and idx==cur): bw=w; best=idx
    return best,bw,bits

def coord_ascent(arr, rng=None):
    order=list(range(343))
    changed=True
    while changed:
        changed=False
        if rng is not None: rng.shuffle(order)
        for u in order:
            b,bw,bits=best_mask(u,arr)
            if weights[b]>weights[arr[u]]:
                arr[u]=b; changed=True
    return arr

def objective(arr): return sum(weights[a] for a in arr)

def sa(arr, rng, steps=200000, T0=300.0, T1=0.5, out=None):
    arr=arr[:]
    # maintain allowed bits for each u
    allowed=[ALL]*343
    for u in range(343):
        bits=ALL
        for v in n[u]: bits &= comp_bits[arr[v]]
        allowed[u]=bits
    obj=objective(arr)
    best=arr[:]; bobj=obj
    for step in range(steps):
        T=T0*(T1/T0)**(step/steps)
        u=rng.randrange(343)
        bits=allowed[u]
        # enumerate allowed masks
        # choose among allowed masks with probability proportional to exp(w/T)? Simpler uniform
        cand=[]
        bb=bits
        while bb:
            lsb=bb&-bb; cand.append(lsb.bit_length()-1); bb^=lsb
        old=arr[u]
        new=cand[rng.randrange(len(cand))]
        if new==old: continue
        delta=weights[new]-weights[old]
        if delta>=0 or rng.random()<math.exp(delta/T):
            arr[u]=new; obj+=delta
            # update allowed for neighbors (and u? allowed[u] depends only on neighbors, unchanged)
            for v in n[u]:
                bits2=ALL
                for w in n[v]: bits2 &= comp_bits[arr[w]]
                allowed[v]=bits2
            if obj>bobj:
                best=arr[:]; bobj=obj
                if out: out(best,bobj)
    return best,bobj

if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--steps", type=int, default=300000)
    ap.add_argument("--T0", type=float, default=300.0)
    ap.add_argument("--T1", type=float, default=0.5)
    ap.add_argument("--restarts", type=int, default=1)
    ap.add_argument("--save", default="")
    a=ap.parse_args()
    arr0,pts=seed_assignment(model,SEED)
    rng=random.Random(a.seed)
    gbest=arr0[:]; gbobj=objective(arr0)
    rec=dict(seed=a.seed, objective=gbobj, masks=model["masks"], assignment=gbest)
    def callback(b,bo):
        global gbest,gbobj
        pass
    t0=time.time()
    for r in range(a.restarts):
        start=gbest[:]
        # random kick for restarts>0
        if r>0:
            for _ in range(rng.randrange(0,12)):
                u=rng.randrange(343)
                bits=ALL
                for v in n[u]: bits &= comp_bits[start[v]]
                cand=[]
                bb=bits
                while bb:
                    lsb=bb&-bb; cand.append(lsb.bit_length()-1); bb^=lsb
                start[u]=cand[rng.randrange(len(cand))]
        def out_cb(b,bo):
            global gbest,gbobj
            if bo>gbobj:
                gbest=b[:]; gbobj=bo
                print(f"  [seed {a.seed}] new best {bo} at t={time.time()-t0:.1f}s", flush=True)
        b,bo=sa(start,rng,steps=a.steps,T0=a.T0,T1=a.T1,out=out_cb)
        b=coord_ascent(b,rng)
        bo=objective(b)
        if bo>gbobj:
            gbest=b[:]; gbobj=bo
            print(f"  [seed {a.seed}] restart {r} best {bo}", flush=True)
        print(f"  [seed {a.seed}] restart {r} done {bo} (global {gbobj}) t={time.time()-t0:.1f}s", flush=True)
    print("FINAL seed",a.seed,"objective",gbobj,"feasible",assignment_feasible(model,gbest))
    from collections import Counter
    print("counts", Counter(gbest))
    if a.save:
        with open(a.save,"w") as f:
            json.dump({"seed":a.seed,"objective":gbobj,"masks":model["masks"],
                       "assignment":list(gbest),"prefix_coords":[list(model["pt"](i)) for i in range(343)]}, f)
