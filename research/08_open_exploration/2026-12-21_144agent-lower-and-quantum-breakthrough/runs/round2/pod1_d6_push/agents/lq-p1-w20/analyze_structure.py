import os, json, hashlib, itertools
from collections import Counter, defaultdict
HERE=os.path.dirname(os.path.abspath(__file__))
START=os.path.normpath(os.path.join(HERE,"..","..","START_d6_M1120.json"))
with open(START,"rb") as f: raw=f.read()
d=json.loads(raw); pts=[tuple(int(x) for x in p) for p in d["points"]]
D=6; M=len(pts)
def cyc(a,b):
    z=(a-b)%7; return z if z<=3 else 7-z
def close(a,b): return all(cyc(x,y)<=1 for x,y in zip(a,b))
# exact bitmask verification (method A)
B=7**D; full=(1<<B)-1
S=0
for p in pts:
    idx=0; mul=1
    for x in p: idx+=x*mul; mul*=7
    S|=1<<idx
U=S
for j in range(D):
    s=7**j
    geom=full//((1<<(7*s))-1)
    mask6=(((1<<s)-1)<<(6*s))*geom
    mask0=((1<<s)-1)*geom
    up=((U&(full^mask6))<<s)|((U&mask6)>>(6*s))
    down=((U&(full^mask0))>>s)|((U&mask0)<<(6*s))
    U=U|up|down
print("Method A popcounts",S.bit_count(),(S&U).bit_count())
# method B direct
conf=0
for i in range(M):
    for j in range(i+1,M):
        if close(pts[i],pts[j]): conf+=1
print("Method B conflicts",conf)
# k=1 slices
g1=defaultdict(set)
for p in pts: g1[p[0]].add(p[1:])
print("k=1 slice sizes",[len(g1[a]) for a in range(7)])
ads=[len(g1[a])+len(g1[(a+1)%7]) for a in range(7)]
print("adjacent slice sums",ads)
def neigh5(U):
    out=set()
    for u in U:
        for dd in itertools.product((-1,0,1),repeat=5):
            out.add(tuple((u[k]+dd[k])%7 for k in range(5)))
    return out
ALL5=set(itertools.product(range(7),repeat=5))
print("single-point additions per coord0 slice (relative to prev/self/next):")
cand_counts=[]
for a in range(7):
    U=set(g1[(a-1)%7])|set(g1[a])|set(g1[(a+1)%7])
    cand=ALL5-neigh5(U)
    cand_counts.append(len(cand))
    print("  slice",a,"candidates",len(cand),sorted(cand)[:5])
# k=2 prefixes
g2=defaultdict(set)
for p in pts: g2[p[:2]].add(p[2:])
print("k=2 prefixes occupied",len(g2),"all 49?",len(g2)==49)
# candidate additions per prefix u in Z7^2
ALL2=[(a,b) for a in range(7) for b in range(7)]
def maybeigh4(U):
    out=set()
    for u in U:
        for dd in itertools.product((-1,0,1),repeat=4):
            out.add(tuple((u[k]+dd[k])%7 for k in range(4)))
    return out
ALL4=set(itertools.product(range(7),repeat=4))
tot_cand={}
for u in ALL2:
    U=set()
    for da in (-1,0,1):
        for db in (-1,0,1):
            v=((u[0]+da)%7,(u[1]+db)%7)
            U|=g2.get(v,set())
    # candidate tail t: new point (u,t) must not conflict with any point of prefix v conflicting u => t not in N(U)
    cand=ALL4-maybeigh4(U)
    tot_cand[u]=len(cand)
print("k=2 single-tail addition candidates: total",sum(tot_cand.values()),"nonzero prefixes",sum(1 for v in tot_cand.values() if v>0),"max",max(tot_cand.values()))
print(" sample",[(u,c) for u,c in sorted(tot_cand.items(), key=lambda kv:-kv[1])[:8]])
# k=1 tail sets conflict counts etc
