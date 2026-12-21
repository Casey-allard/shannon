import sys, time, random, json
sys.path.insert(0,'.')
from lattice_torus import eval_B, det_int
rng=random.Random(20261221)
t0=time.time()
# timing
import numpy as np
B=[[3,1,0,-1,0],[1,3,1,0,-1],[0,1,3,1,0],[-1,0,1,3,1],[0,-1,0,1,3]]
print('det',det_int(B),'eval',eval_B(B))
t=time.time()
for _ in range(100): eval_B(B)
print('per eval ms',(time.time()-t)*10)
# random 3I+S
best=[]; acc=0; n=20000
t=time.time()
for it in range(n):
    B=[[0]*5 for _ in range(5)]
    for i in range(5):
        for j in range(5):
            if i==j: B[i][j]=3
            else: B[i][j]=rng.choice([-1,0,1])
    d=det_int(B)
    if not (368<=abs(d)<=525): continue
    acc+=1
    r=eval_B(B)
    t_=r['t'] if r['t'] else 0
    best.append((7.0*t_/r['M'], r['M'], t_, B))
    if len(best)>40: best.sort(key=lambda x:-x[0]); best=best[:40]
print('samples',n,'acc',acc,'sec',time.time()-t)
best.sort(key=lambda x:-x[0])
for x in best[:12]: print(round(x[0],4), x[1], x[2], x[3])
json.dump([{'rmin7':a,'M':b,'t':c,'B':d} for a,b,c,d in best], open('explore_3I_S.json','w'), indent=1)
