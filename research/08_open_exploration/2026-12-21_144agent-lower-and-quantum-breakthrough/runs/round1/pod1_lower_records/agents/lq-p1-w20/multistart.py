import os, sys, time, random
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from catalyst_model import *
model=build_model()
comp_bits=model["comp_bits"]; weights=model["weights"]; n=model["neigh"]; K=len(weights); ALL=(1<<K)-1
from collections import Counter
def greedy_random(rng, noise=False):
    arr=[0]*343
    order=list(range(343)); rng.shuffle(order)
    # iterate a few passes
    for rep in range(20):
        changed=False
        for u in order:
            bits=ALL
            for v in n[u]: bits &= comp_bits[arr[v]]
            cand=[]; bb=bits
            while bb:
                lsb=bb&-bb; cand.append(lsb.bit_length()-1); bb^=lsb
            if noise:
                # choose randomly from masks with weight >= some fraction
                mx=max(weights[c] for c in cand)
                pool=[c for c in cand if weights[c]>=mx-20]
                b=rng.choice(pool)
            else:
                b=cand[0]
                for c in cand[1:]:
                    if weights[c]>weights[b]: b=c
            if weights[b]>weights[arr[u]]:
                arr[u]=b; changed=True
        if not changed: break
    return arr
rng=random.Random(12345)
best=-1; besta=None
t0=time.time()
vals=[]
for trial in range(40):
    a=greedy_random(rng, noise=(trial%2==1))
    o=sum(weights[x] for x in a)
    vals.append(o)
    if o>best: best=o; besta=a[:]
    if trial<10 or o>best*0.9: print(trial, o, Counter(a))
print("best",best,"time",time.time()-t0)
print("vals", sorted(vals, reverse=True)[:15])
