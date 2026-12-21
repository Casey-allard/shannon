#!/usr/bin/env python3
"""Known s=u1 face points: p1 (support5 K1+P4) and p2 (support21 from
operation_c7_crash/p2_fine_grid.json first row), and their tensor products.
All p in M_n are global minimizers at u1. Compute TRMI beta, entropy floor
Delta>=ln(theta)/8, collision floor q_x<=theta^{-n/8}, RENYI(3/2), RENYI-LP.
"""
import json, math, itertools
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
ROOT=HERE.parents[4].parents[3]
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%N]=1; A[i,(i-1)%N]=1
W1=np.eye(N)+u1*A
def applyW(p,r,n):
    x=np.asarray(p,float).reshape((N,)*n); W=np.eye(N)+r*A
    for ax in range(n): x=np.moveaxis(np.tensordot(W,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def kkt(S,n):
    states=list(itertools.product(range(7),repeat=n)); k=len(S)
    W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,np.eye(7)+u1*A)
    WS=W[np.ix_(S,S)]
    Aa=np.zeros((k+1,k+1)); b=np.zeros(k+1); Aa[:k,:k]=WS; Aa[:k,k]=-1; Aa[k,:k]=1; b[k]=1
    sol=np.linalg.solve(Aa,b); p=np.zeros(7**n); p[S]=sol[:k]
    m=sol[k]; Wp=W@p
    return p,m,float(np.max(np.abs(Wp[S]-m))),float(np.min(Wp[[i for i in range(7**n) if i not in S]]-m))
# p1
S1=[0,1,2,3,5]
p1,m1,on1,off1=kkt(S1,1)
print("p1 m",m1,"theta^-1",1/theta,"on",on1,"off",off1,"H",-sum(v*math.log(v) for v in p1 if v>0))
# p2 from p2_fine_grid first row
with open(ROOT/'research/07_mechanism_campaigns/operation_c7_crash/phase2/entropy-mechanism/p2_fine_grid.json') as f: grid=json.load(f)
S2=grid[0]['supplist']
p2,m2,on2,off2=kkt(S2,2)
print("p2 m",m2,"theta^-2",theta**-2,"on",on2,"off",off2,"H",-sum(v*math.log(v) for v in p2 if v>0),"prior H",grid[0]['H'])
def stats(p,n):
    p=np.asarray(p,float); m=float(p@applyW(p,u1,n)); H=-sum(v*math.log(v) for v in p if v>0)
    # q dense via kron
    W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    # adjacency count matrix
    states=list(itertools.product(range(7),repeat=n)); Nn=7**n; Ac=np.zeros((Nn,Nn))
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=0; ok=True
            for uu,vv in zip(x,y):
                d=(uu-vv)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok: Ac[i,j]=a
    q=(p[:,None]*p[None,:]*W)/m; qpos=q[q>1e-300]; Hq=-float(np.sum(qpos*np.log(qpos)))
    qx=float(np.sum(p*p))/m; I=2*H-Hq; Delta=(H+math.log(m))/n; beta=Delta/(I/n)
    Lam=float(p@(W*Ac)@p)/m/n
    r=u1**1.5; fr=float(p@applyW(p,r,n)); D=2*math.log(fr/(m**1.5)); ren=8*n*Delta/D
    eta=1-qx; Ln=-math.log(m)
    if n==1: F=qx+eta*math.sqrt(u1)
    else:
        th=(n*Lam/eta-1)/(n-1); F=qx+eta*((1-th)*math.sqrt(u1)+th*u1**(n/2))
    B=Ln+2*math.log(F); lp=8*n*Delta-B
    return {"n":n,"m":m,"H":H,"Delta":Delta,"qx":qx,"Lambda":Lam,"I_over_n":I/n,"beta":beta,
            "D32":D,"RENYI32_ratio":ren,"LP_margin":lp,
            "floor_Delta":math.log(theta)/8,"floor_qx":theta**(-n/8.0),
            "Delta_ge_floor":bool(Delta>=math.log(theta)/8),"qx_le_floor":bool(qx<=theta**(-n/8.0)),
            "TRMI_pass":bool(beta>=0.125),"RENYI32_pass":bool(ren>=1),"LP_pass":bool(lp>=0)}
rows=[]
for nm,p,n in [("p1",p1,1),("p2",p2,2),("p1xp1",np.kron(p1,p1),2),("p1xp2",np.kron(p1,p2),3),("p2xp2",np.kron(p2,p2),4)]:
    st=stats(p,n); st["label"]=nm; rows.append(st)
    print(nm,{k:round(v,6) if isinstance(v,float) else v for k,v in st.items() if k in ("n","Delta","qx","beta","RENYI32_ratio","LP_margin","TRMI_pass","RENYI32_pass","LP_pass","Delta_ge_floor","qx_le_floor")})
with open(OUT/"u1_known_products.json","w") as f: f.write(json.dumps({"rows":rows,"u1":u1,"theta":theta,
    "p1":p1.tolist(),"p2":p2.tolist(),"S1":S1,"S2":S2},indent=2)+"\n")
