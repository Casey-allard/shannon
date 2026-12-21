import math, time, json, random, numpy as np
from vbp_core import *
V,A=conflict_matrix(2)
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); th2=theta*theta
code=[(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)]
ci=[V.index(c) for c in code]
def build(blocks):
    blocks=[b for b in blocks if b]; s=len(blocks); w=[len(b) for b in blocks]
    e=[]
    for i in range(s):
        for j in range(i+1,s):
            if any(A[x,y] for x in blocks[i] for y in blocks[j]): e.append((i,j))
    return w,e
def run(name,blocks,tol=1e-8):
    w,e=build(blocks)
    t=time.time(); val,st,_=theta_w(w,e,tol=tol); dt=time.time()-t
    n1,_=mwis_milp(len(w),w,e)
    r={'name':name,'s':len(w),'w':w,'edges':len(e),'theta_w':val,'theta_root':math.sqrt(val) if val else None,
       'alpha_w':n1,'N1_root':math.sqrt(n1) if n1 else None,'diff_th2':val-th2,'time':dt}
    print(f"{name}: s={len(w)} maxw={max(w)} theta={val:.9f} root={math.sqrt(val):.9f} diff={val-th2:+.4e} alpha_w={n1} t={dt:.1f}s",flush=True)
    return r
rows=[]
print("== merge k-subset of a 10-code into one block, rest singletons ==",flush=True)
for k in [1,2,4,6,7,8,9]:
    merged=ci[:k]
    blocks=[[x] for x in range(49) if x not in merged]+[merged]
    rows.append(run(f"merge k={k} subset of 10-code",blocks))
print("== partitions of a 10-code (plus 39 singletons) ==",flush=True)
shapes=[[2,2,2,2,2],[2,2,3,3],[4,4,2],[5,5],[3,7],[2,8],[3,3,4],[2,2,2,4],[6,4]]
for sh in shapes:
    pos=0; parts=[]
    for t in sh:
        parts.append(ci[pos:pos+t]); pos+=t
    blocks=[[x] for x in range(49) if x not in ci]+parts
    rows.append(run("partition "+str(sh),blocks))
with open('outputs/code_partitions.json','w') as f: json.dump(rows,f,indent=1)
