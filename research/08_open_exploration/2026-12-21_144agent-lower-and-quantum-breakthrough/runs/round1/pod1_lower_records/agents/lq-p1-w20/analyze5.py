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
for k,v in g.items():
    byset[tuple(sorted(v))].append(k)
items=sorted(byset.items(), key=lambda kv:-len(kv[0]))
Ts=[set(ts) for ts,_ in items]
Ps=[set(prefs) for _,prefs in items]
names=["T0_367","T1_359","T2_341","T3_26","T4_8a","T5_8b"]
def cyc(a,b): 
    z=(a-b)%7
    return min(z,7-z)
def close(a,b,dim):
    return all(cyc(x,y)<=1 for x,y in zip(a[:dim] if False else a,b))
print("tail sets independence in Z7^5:")
for i,T in enumerate(Ts):
    L=sorted(T); ok=True; bad=None
    for a in range(len(L)):
        for b in range(a+1,len(L)):
            if all(cyc(x,y)<=1 for x,y in zip(L[a],L[b])): ok=False; bad=(L[a],L[b]); break
        if not ok: break
    print(names[i], len(T), ok, bad)
print("prefix sets independence in Z7^3:")
for i,P in enumerate(Ps):
    L=sorted(P); ok=True; bad=None
    for a in range(len(L)):
        for b in range(a+1,len(L)):
            if all(cyc(x,y)<=1 for x,y in zip(L[a],L[b])): ok=False; bad=(L[a],L[b]); break
        if not ok: break
    print("P"+str(i), sorted(P), ok, bad)
print("inclusions tails:")
for i in range(6):
    for j in range(6):
        if i!=j and Ts[i]<=Ts[j]: print(names[i],"subset of",names[j], "extra:", sorted(Ts[j]-Ts[i])[:6])
print("prefix conflict graph:")
adj=[[0]*6 for _ in range(6)]
for i in range(6):
    for j in range(6):
        cnt=sum(1 for a in Ps[i] for b in Ps[j] if all(cyc(x,y)<=1 for x,y in zip(a,b)))
        adj[i][j]=cnt
        if i!=j: print(f"  P{i}-P{j}: {cnt} conflicts" + ("  EDGE" if cnt>0 else ""))
print("tail cross-conflict counts (ordered, incl self):")
for i in range(6):
    row=[]
    for j in range(6):
        c=sum(1 for a in Ts[i] for b in Ts[j] if all(cyc(x,y)<=1 for x,y in zip(a,b)))
        row.append(c)
    print(names[i], row)
