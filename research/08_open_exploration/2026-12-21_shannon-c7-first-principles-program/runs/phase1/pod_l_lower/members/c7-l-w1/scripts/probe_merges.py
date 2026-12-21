import math, time, numpy as np
from vbp_core import *
V,A=conflict_matrix(2)
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); th2=theta*theta
code=[(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)]
ci=[V.index(c) for c in code]
def eval_blocks(blocks,tol=1e-8):
    blocks=[b for b in blocks if b]; s=len(blocks); w=[len(b) for b in blocks]
    e=[]
    for i in range(s):
        for j in range(i+1,s):
            if any(A[x,y] for x in blocks[i] for y in blocks[j]): e.append((i,j))
    t=time.time(); val,st,_=theta_w(w,e,tol=tol); dt=time.time()-t
    return val,dt,w,e
def show(name,blocks):
    val,dt,w,e=eval_blocks(blocks)
    print(f"{name}: s={len(w)} sizes={w if len(w)<=12 else str(w[:12])+'...'} edges={len(e)} theta={val:.9f} sqrt={math.sqrt(max(val,0)):.9f} th2diff={val-th2:+.3e} time={dt:.1f}s")
    return val
base=[[k] for k in range(49)]
# 1 two pairs
b=[[k] for k in range(49) if k not in (3,26,1,30)]+[[3,26],[1,30]]
show("two merged pairs",b)
# 2 triple from code
b=[[k] for k in range(49) if k not in ci[:3]]+[ci[:3]]
show("merged code triple",b)
# 3 5-subset
b=[[k] for k in range(49) if k not in ci[:5]]+[ci[:5]]
show("merged code 5-subset",b)
# 4 whole 10-code
b=[[k] for k in range(49) if k not in ci]+[ci]
show("merged whole 10-code",b)
# 5 five pairs from code
b=[[k] for k in range(49) if k not in ci]+[[ci[2*t],ci[2*t+1]] for t in range(5)]
show("5 pairs from 10-code + 39 singletons",b)
# 6 partition 10-code into 2 halves 5,5
b=[[k] for k in range(49) if k not in ci]+[ci[:5],ci[5:]]
show("10-code split 5+5 + 39 singletons",b)
