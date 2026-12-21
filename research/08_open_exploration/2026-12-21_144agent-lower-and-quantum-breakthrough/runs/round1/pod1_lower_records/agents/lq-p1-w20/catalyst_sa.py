import os, sys, time, random, json
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from catalyst_model import *
SEED=os.path.normpath(os.path.join(HERE,"..","..","..","..","..","seeds","d8_M12143.txt"))
model=build_model()
arr,pts=seed_assignment(model,SEED)
print("model: #masks",len(model["masks"]),"weights",model["weights"])
for m,w in zip(model["masks"],model["weights"]): print("  mask",m,w)
print("seed objective",assignment_objective(model,arr),"feasible",assignment_feasible(model,arr))
comp_bits=model["comp_bits"]; weights=model["weights"]; n=model["neigh"]
ALL=(1<<len(weights))-1
def best_mask_for(u,arr):
    bits=ALL
    for v in n[u]: bits &= comp_bits[arr[v]]
    # find max weight among bits
    best=-1; bw=-1; cur=arr[u]
    bb=bits
    # prefer current on ties
    while bb:
        lsb=bb & -bb; idx=lsb.bit_length()-1; bb^=lsb
        w=weights[idx]
        if w>bw or (w==bw and idx==cur):
            bw=w; best=idx
    return best,bw,bits
def coord_ascent(arr, rng=None, order=None):
    if order is None: order=list(range(343))
    changed=True; it=0
    while changed:
        changed=False; it+=1
        if rng: rng.shuffle(order)
        for u in order:
            b,bw,bits=best_mask_for(u,arr)
            if bw>weights[arr[u]]:
                arr[u]=b; changed=True
    return arr

# test coordinate ascent from seed
a2=arr[:]
t0=time.time()
coord_ascent(a2)
print("after coordinate ascent objective:",assignment_objective(model,a2),"feasible",assignment_feasible(model,a2)[0],"time",time.time()-t0)
from collections import Counter
print("mask counts", Counter(a2))
