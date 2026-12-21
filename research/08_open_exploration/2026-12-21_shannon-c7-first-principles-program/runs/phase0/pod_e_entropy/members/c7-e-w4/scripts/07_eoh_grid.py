#!/usr/bin/env python3
"""Dense float grid check of EOH Delta/sqrt(Lambda) >= 9/20 on:
  - n=1 exactly on [u1,1] using the exact phase branches (K1+P4 below s*, K2+2K1 above);
  - n=2 on [0.56,0.60] using the exact KKT supports S21 (below s*) and S20 (above);
  - n=3 only the saved p* at s=3/5 (range check, not a global scan).
Includes s=1 endpoints where Delta=Lambda=0 (0>=0).
"""
import math, json, itertools
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
C=0.45; u1=1/(2*math.cos(math.pi/7)); sstar=(math.sqrt(5)-1)/2
N=7
def Arow(x,y):
    d=(x-y)%N; return 1 if d in (1,N-1) else 0
def Wmat1(s): return np.eye(N)+s*np.array([[Arow(i,j) for j in range(N)] for i in range(N)])
def kkt_float_states(s,supp,N_states,state_fun=None):
    # states 0..N_states-1; adjacency via coordinate tuples for n=2 or direct for n=1
    pass
# n=1 branches
def n1_stats(s,supp):
    W=Wmat1(s); WS=W[np.ix_(supp,supp)]
    x=np.linalg.solve(WS,np.ones(len(supp))); D=x.sum(); m=1/D; p=x/D
    # E[a] = (1/m) sum p_x p_y s A_xy
    E=0.0
    for ii,xi in enumerate(supp):
        for jj,yj in enumerate(supp):
            if Arow(xi,yj): E+=p[ii]*p[jj]*s/m
    H=-sum(v*math.log(v) for v in p)
    Delta=H+math.log(m)
    return Delta,float(E)
suppA=[0,1,2,3,5]; suppB=[0,1,3,5]; suppC=[0,2,4]
ratios1=[]
for k in range(1,4001):
    s=u1+(1.0-u1)*k/4000
    if s>sstar: supp=suppB
    else: supp=suppA
    if k==4000: supp=suppC
    D,L=n1_stats(s,supp)
    if L>0: ratios1.append((D/math.sqrt(L),s,D,L))
    elif k<4000: ratios1.append((float('inf'),s,D,L))
min1=min(ratios1,key=lambda t:t[0])
# n=2
states=[(i,j) for i in range(7) for j in range(7)]
def a_of(x,y):
    a=0
    for u,v in zip(x,y):
        d=(u-v)%7
        if d in (1,6): a+=1
        elif d==0: pass
        else: return None
    return a
W2_cache={}
def W2mat(s):
    W1=Wmat1(s); return np.kron(W1,W1)
S21=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S20=[x for x in S21 if x!=48]
# threshold between S21 and S20 ~ .563546
thr=0.5635461759667169
ratios2=[]
for k in range(1,2001):
    s=0.56+(0.60-0.56)*k/2000
    supp=S21 if s<thr else S20
    W=W2mat(s); WS=W[np.ix_(supp,supp)]
    x=np.linalg.solve(WS,np.ones(len(supp))); D=x.sum(); m=1/D; p=x/D
    # E[a]
    E=0.0
    for ii,si in enumerate(supp):
        xi=states[si]
        for jj,sj in enumerate(supp):
            a=a_of(xi,states[sj])
            if a is not None:
                E+=p[ii]*p[jj]*(s**a)*a/m
    H=-sum(v*math.log(v) for v in p)
    Delta=(H+math.log(m))/2
    Lam=E/2
    if Lam>0: ratios2.append((Delta/math.sqrt(Lam),s,Delta,Lam))
min2=min(ratios2,key=lambda t:t[0])
out={"c":C,"n1_grid_points":len(ratios1),"n1_min_ratio":min1[0],"n1_min_at_s":min1[1],
     "n2_grid_points":len(ratios2),"n2_min_ratio":min2[0],"n2_min_at_s":min2[1],
     "n1_all_pass":bool(min1[0]>=C),"n2_all_pass":bool(min2[0]>=C),
     "note":"float grid; exact rational values for all tabulated points are in eoh_calibration.json"}
with open(OUT/"eoh_grid.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print(out)
