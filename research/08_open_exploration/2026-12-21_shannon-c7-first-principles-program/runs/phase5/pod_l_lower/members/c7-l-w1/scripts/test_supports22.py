import sys, json, time
sys.path.insert(0,'scripts')
from csp_fast import solve
import random
supports=[
[0,3,5,8,9,11,13,18,20,22,23,24,26,28,32,36,37,39,41,42,45,47],
]
for S in supports:
    t=time.time(); res=solve(S); dt=time.time()-t
    print("support",S,"len",len(S),"->",("SAT" if res is not None else "UNSAT"),"time",round(dt,3),flush=True)
    if res is not None:
        from qh_common import *
        B=B_LINES[0]; S0set=set(S0(B)); verts=verts2()
        pts=[(verts[S[i]],verts[res[i]]) for i in range(len(S))]
        ok=all(not ( ((pts[j][0][0]-pts[i][0][0])%7,(pts[j][0][1]-pts[i][0][1])%7) in S0set and ((pts[j][1][0]-pts[i][1][0])%7,(pts[j][1][1]-pts[i][1][1])%7) in S0set ) for i in range(len(pts)) for j in range(i+1,len(pts)))
        print("verified22",ok)
        with open('outputs/size22_witness.json','w') as f: json.dump({'support':S,'assignment':res,'points':[[list(a),list(b)] for a,b in pts],'verified':ok},f,indent=1)
