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
# prefix adjacency counts
pc=[[sum(1 for a in Ps[i] for b in Ps[j] if close(a,b)) for j in range(6)] for i in range(6)]
tc=[[sum(1 for a in Ts[i] for b in Ts[j] if close(a,b)) for j in range(6)] for i in range(6)]
print("W=",W, "sum W|T|=",sum(W[i]*len(Ts[i]) for i in range(6)))
print("pc",pc); print("tc",tc)
adj=[[pc[i][j]>0 for j in range(6)] for i in range(6)]
for i in range(6): adj[i][i]=True
print("closed neighs:", [[j for j in range(6) if adj[i][j]] for i in range(6)])
ALL3=list(itertools.product(range(7), repeat=3))
Pall=set().union(*Ps)
# prefixes conflicting with each P_j
confP=[]
for j in range(6):
    s=set()
    for p in ALL3:
        if any(close(p,q) for q in Ps[j]): s.add(p)
    confP.append(s)
safe3=[p for p in ALL3 if all(p not in confP[j] for j in range(6))]
print("safe prefixes (nonconflicting with ALL 67):", len(safe3), safe3[:40])
notin=[p for p in ALL3 if p not in Pall]
feas={}
for i in range(6):
    fs=[p for p in notin if all(p not in confP[j] for j in range(6) if adj[i][j])]
    feas[i]=fs
    print("group",i,"W",W[i],"|T|",len(Ts[i]),"addable prefixes:",len(fs), fs[:15])
# also check whether existing prefixes of other groups could move
# Tail candidates: for each i, t in Z7^5 \ T_i nonconflicting with union closed-neighbor tails
print("computing tail candidates...")
ALL5count=7**5
# build forbidden sets fast
for i in range(6):
    U=set()
    for j in range(6):
        if adj[i][j]: U |= Ts[j]
    forb=set()
    for u in U:
        # neighborhood of u in Z7^5
        for d0 in (-1,0,1):
          for d1 in (-1,0,1):
            for d2 in (-1,0,1):
              for d3 in (-1,0,1):
                for d4 in (-1,0,1):
                    forb.add(((u[0]+d0)%7,(u[1]+d1)%7,(u[2]+d2)%7,(u[3]+d3)%7,(u[4]+d4)%7))
    cand=[t for t in itertools.product(range(7),repeat=5) if t not in forb]
    print("group",i,"|T|",len(Ts[i]),"forbidden size",len(forb),"tail candidates:",len(cand), cand[:10])
