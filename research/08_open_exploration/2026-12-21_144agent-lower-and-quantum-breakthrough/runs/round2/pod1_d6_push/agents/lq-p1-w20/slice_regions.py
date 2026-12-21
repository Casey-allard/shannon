import os, json, itertools, random, time
from collections import defaultdict
HERE=os.path.dirname(os.path.abspath(__file__))
START=os.path.normpath(os.path.join(HERE,"..","..","START_d6_M1120.json"))
with open(START) as f: d=json.load(f)
pts=[tuple(int(x) for x in p) for p in d["points"]]
slices=[set() for _ in range(7)]
for p in pts: slices[p[0]].add(p[1:])
ALL5=list(itertools.product(range(7),repeat=5))
# build conflict neighborhood function via tuples
def N_of(U):
    out=set()
    for u in U:
        for a in (-1,0,1):
          for b in (-1,0,1):
            for c in (-1,0,1):
              for e in (-1,0,1):
                for g in (-1,0,1):
                  out.add(((u[0]+a)%7,(u[1]+b)%7,(u[2]+c)%7,(u[3]+e)%7,(u[4]+g)%7))
    return out
for a in range(7):
    N=N_of(slices[(a-1)%7]|slices[(a+1)%7])
    A=[t for t in ALL5 if t not in N]
    print(f"slice {a}: |T_a|={len(slices[a])} |allowed A_a|={len(A)} fraction={len(A)/16807:.3f} T_subset={slices[a] <= set(A)}")
