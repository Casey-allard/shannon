#!/usr/bin/env python3
r"""Compute Gibbs/CE bound M(p)=sum p h_bin(t)-nLambda ln(1/u1) on feasible P3/P1 points."""
import itertools, json, math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); th=7/(1+2*u1)
def build_A(n):
    N=7**n; coords=list(itertools.product(range(7),repeat=n)); B=[0,1,2,5,6]
    freqs=[f for f in itertools.product(B,repeat=n) if any(f)]
    seen=set(); pairs=[]
    for f in freqs:
        neg=tuple((-x)%7 for x in f); key=tuple(sorted([f,neg]))
        if key in seen: continue
        seen.add(key); pairs.append(f)
    rows=[[1.0]*N]
    for k in pairs:
        cr=np.empty(N); sr=np.empty(N)
        for i,c in enumerate(coords):
            ang=2*math.pi*sum(k[j]*c[j] for j in range(n))/7
            cr[i]=math.cos(ang); sr[i]=math.sin(ang)
        rows.append(cr); rows.append(sr)
    return np.array(rows),np.array([1.0]+[0.0]*(len(rows)-1)),coords
def Wn(n):
    M=np.zeros((7,7))
    for i in range(7): M[i,i]=1; M[i,(i+1)%7]=u1; M[i,(i-1)%7]=u1
    W=np.array([[1.0]])
    for _ in range(n): W=np.kron(W,M)
    return W
def hbin(t):
    t=np.clip(t,0,1); out=np.zeros_like(t); mask=(t>0)&(t<1); x=t[mask]
    out[mask]=-x*np.log(x)-(1-x)*np.log(1-x); return out
def stats(p,W,Aadj,n):
    m=float(p@W@p); H=-float(np.sum(p[p>0]*np.log(p[p>0]))); Lam=float(p@((W*Aadj)@p))/m/n; t=th**n*p
    M=float(np.sum(p*hbin(t))-n*Lam*math.log(1/u1))
    return {"H":H,"m":m,"Lambda":Lam,"tmax":float(t.max()),"M":M,"collision":float(np.sum(p*p))}
out={}
n=3; A,b,coords=build_A(n); N=343; W=Wn(n); Aadj=np.zeros((N,N))
for x in range(N):
    for y in range(N):
        if W[x,y]>0 and x!=y:
            cx=coords[x]; cy=coords[y]; Aadj[x,y]=sum(1 for j in range(n) if (cy[j]-cx[j])%7 in (1,6))
H=[i for i,c in enumerate(coords) if (c[0]+2*c[1]+3*c[2])%7==0]; pH=np.zeros(N); pH[H]=1/49
out["n3_pH_hyperplane"]=stats(pH,W,Aadj,n)
c=np.zeros(N); c[0]=1.0; res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method="highs"); p0=res.x; p0[p0<1e-12]=0
out["n3_max_atom_vertex"]=stats(p0,W,Aadj,n)
rng=np.random.default_rng(0); c=rng.normal(size=N); res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method="highs"); pr=res.x; pr[pr<1e-12]=0
out["n3_random_LP_vertex"]=stats(pr,W,Aadj,n)
# n1 p1
A1,b1,coords1=build_A(1); W1=Wn(1); Aadj1=np.zeros((7,7))
for x in range(7):
    for y in range(7):
        if W1[x,y]>0 and x!=y: Aadj1[x,y]=1
den=5-u1-u1*u1; a=1/den; bb=(1-u1)/den; cc=(1+u1-u1*u1)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,bb,bb,a,cc]
out["n1_p1_extreme"]=stats(p1,W1,Aadj1,1)
with open(OUT/"01_ce_bound_test.json","w") as f: json.dump(out,f,indent=2)
print(json.dumps(out,indent=1))
