import os, itertools
from collections import defaultdict
SEED = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..","..","..","..","..","seeds","d8_M12143.txt"))
pts=[]
with open(SEED) as f:
    for line in f:
        s=line.strip()
        if s and not s.startswith('#'): pts.append(tuple(int(t) for t in s.split()))
g=defaultdict(list)
for p in pts: g[p[:3]].append(p[3:])
byset=defaultdict(list)
for k,v in g.items(): byset[tuple(sorted(v))].append(k)
items=sorted(byset.items(), key=lambda kv:-len(kv[0]))
Ts=[set(ts) for ts,_ in items]; Ps=[set(prefs) for _,prefs in items]
W=[len(P) for P in Ps]
def cyc(a,b):
    z=(a-b)%7; return z if z<=3 else 7-z
def close(a,b): return all(cyc(x,y)<=1 for x,y in zip(a,b))
pc=[[sum(1 for a in Ps[i] for b in Ps[j] if close(a,b)) for j in range(6)] for i in range(6)]
tc=[[sum(1 for a in Ts[i] for b in Ts[j] if close(a,b)) for j in range(6)] for i in range(6)]
ALL3=list(itertools.product(range(7), repeat=3))
Pall=set().union(*Ps)
confP=[set(p for p in ALL3 if any(close(p,q) for q in Ps[j])) for j in range(6)]
notin=[p for p in ALL3 if p not in Pall]
print("group i: W, |T|, need avoid j with tc>0, #addable")
for i in range(6):
    need=[j for j in range(6) if tc[i][j]>0]
    cand=[p for p in notin if all(p not in confP[j] for j in need)]
    print(i,"W",W[i],"|T|",len(Ts[i]),"need",need,"addable",len(cand), cand)
    # max independent subset among cand (brute via networkx-free backtracking or DP)
# also what about removing a group entirely and repartitioning its prefixes?
