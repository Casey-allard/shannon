import os, json, hashlib
from collections import Counter, defaultdict
HERE=os.path.dirname(os.path.abspath(__file__))
START=os.path.normpath(os.path.join(HERE,"..","..","START_d6_M1120.json"))
with open(START,"rb") as f: raw=f.read()
print("START sha256", hashlib.sha256(raw).hexdigest())
d=json.loads(raw)
pts=[tuple(int(x) for x in p) for p in d["points"]]
D=len(pts[0]); M=len(pts)
print("d",D,"M",M,"distinct",len(set(pts)),"range ok", all(len(p)==D and all(0<=x<=6 for x in p) for p in pts))
print("claimed",d["claimed_M"],"witness_id",d["witness_id"])
for j in range(D):
    c=Counter(p[j] for p in pts)
    print("coord",j,[c.get(v,0) for v in range(7)],"min/max",min(c.values()),max(c.values()))
def cyc(a,b):
    z=(a-b)%7; return z if z<=3 else 7-z
def close(a,b): return all(cyc(x,y)<=1 for x,y in zip(a,b))
for k in [1,2,3,4]:
    g=defaultdict(list)
    for p in pts: g[p[:k]].append(p[k:])
    bytail=defaultdict(list)
    for u,t in g.items(): bytail[tuple(sorted(t))].append(u)
    sizes=Counter(len(t) for t in g.values())
    print(f"prefix k={k}: distinct prefixes={len(g)} group-size dist={dict(sorted(sizes.items()))} distinct tail sets={len(bytail)}")
    if len(bytail)<=12:
        for ts,us in sorted(bytail.items(), key=lambda kv:-len(kv[0])):
            # check tail independence
            L=list(ts); ok=True
            for a in range(len(L)):
                for b in range(a+1,len(L)):
                    if close(L[a],L[b]): ok=False; break
                if not ok: break
            print(f"   |T|={len(ts)} #prefixes={len(us)} tail_indep={ok} prefixes_sample={sorted(us)[:6]}")
