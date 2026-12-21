import json, math, time, numpy as np
from vbp_core import *
V,A=conflict_matrix(2)
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); th2=theta*theta
codes=json.load(open('outputs/found_10codes.json'))
def build(blocks):
    blocks=[list(b) for b in blocks if b]; s=len(blocks); w=[len(b) for b in blocks]
    e=[]
    for i in range(s):
        for j in range(i+1,s):
            if any(A[x,y] for x in blocks[i] for y in blocks[j]): e.append((i,j))
    return w,e
rows=[]
for ci in [0,3,5,7]:
    C=[V.index(tuple(p)) for p in codes[ci]]
    for name,blocks in [
        ('merged_whole', [[x] for x in range(49) if x not in C]+[C]),
        ('five_pairs', [[x] for x in range(49) if x not in C]+[[C[2*t],C[2*t+1]] for t in range(5)]),
        ('merge4', [[x] for x in range(49) if x not in C[:4]]+[C[:4]])]:
        w,e=build(blocks); t=time.time(); val,st,_=theta_w(w,e,tol=1e-8); dt=time.time()-t
        rows.append({'code_idx':ci,'kind':name,'s':len(w),'theta_w':val,'root':math.sqrt(val),'diff':val-th2,'time':dt})
        print(f"code{ci} {name}: theta={val:.9f} root={math.sqrt(val):.9f} diff={val-th2:+.4e} t={dt:.1f}s",flush=True)
with open('outputs/alt_codes_theta.json','w') as f: json.dump(rows,f,indent=1)
