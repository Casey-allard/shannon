import itertools, json, math, collections
from qh_common import *
out=[]
for B in B_LINES:
    S=set(S0(B)); V=verts2(); adj={v:[] for v in V}
    for v in V:
        for w in V:
            if v==w: continue
            d=((w[0]-v[0])%7,(w[1]-v[1])%7)
            if d in S: adj[v].append(w)
    # BFS from 0
    dist={ (0,0):0}; q=collections.deque([(0,0)])
    while q:
        u=q.popleft()
        for v in adj[u]:
            if v not in dist: dist[v]=dist[u]+1; q.append(v)
    out.append({'H':list(B),'n':49,'degree':len(adj[(0,0)]),'connected':len(dist)==49,'diameter':max(dist.values()) if len(dist)==49 else None,'nonzero_S':len(S)})
    print(B,'degree',out[-1]['degree'],'connected',out[-1]['connected'],'diam',out[-1]['diameter'])
with open('outputs/qh_basic.json','w') as f: json.dump(out,f,indent=1)
print("all same degree etc:",len({(x['degree'],x['connected'],x['diameter']) for x in out})==1)
