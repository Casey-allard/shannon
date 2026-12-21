import itertools, json, time
from qh_common import *
B=B_LINES[0]; S0set=S0(B); verts=verts2(); idx={v:i for i,v in enumerate(verts)}
S=set(x for x in S0set if x!=(0,0))
adj=[0]*49
for i,g in enumerate(verts):
    for s in S: adj[i]|=1<<idx[((g[0]+s[0])%7,(g[1]+s[1])%7)]
cl=[]
t=time.time()
for comb in itertools.combinations(range(49),5):
    m=0
    ok=True
    for i in range(5):
        for j in range(i+1,5):
            if not ((adj[comb[i]]>>comb[j])&1): ok=False; break
        if not ok: break
    if ok:
        mask=0
        for v in comb: mask|=1<<v
        cl.append(mask)
print("5-cliques",len(cl),"time",time.time()-t)
print("first",cl[:3])
with open('outputs/qh_5cliques.json','w') as f: json.dump({'count':len(cl),'masks':cl},f)
