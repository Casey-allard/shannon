import math, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
from arith_common import *
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
reps,Ds,rows0,rhs0=build_system(3)
NR=len(reps); NS=NR*3; NV=NS*3
A_zero=np.array(rows0[:len(Ds)*3],dtype=float)
Asum=np.zeros((3,NV))
for i in range(NR):
    for r in range(3):
        for c in range(3): Asum[c, 9*i+3*r+c]=1.0
Aeq=np.vstack([A_zero,Asum])
def sigma2(a,b,c): return (a-c, -c, b-c)
def sigma4(a,b,c): return (a-b, c-b, -b)
sym=[]
for i in range(NR):
    base=9*i; a,b,c=base,base+1,base+2
    for (tgt,fun) in (([base+3,base+4,base+5],sigma2),([base+6,base+7,base+8],sigma4)):
        for outk in range(3):
            row=np.zeros(NV); row[tgt[outk]]=1.0
            row[a]-=fun(1,0,0)[outk]; row[b]-=fun(0,1,0)[outk]; row[c]-=fun(0,0,1)[outk]
            sym.append(row)
sym=np.array(sym)
def run(M, mu, useQ, usepos, tlim=300):
    beq=np.zeros(Aeq.shape[0]); beq[len(Ds)*3+0]=-2*M*M; beq[-3]=343*M-M*M
    blocks=[Aeq, sym]; lbs=[beq, np.zeros(sym.shape[0])]; ubs=[beq, np.zeros(sym.shape[0])]
    nv=NV+NR
    Aeq2=np.hstack([Aeq, np.zeros((Aeq.shape[0],NR))]); Asym2=np.hstack([sym,np.zeros((sym.shape[0],NR))])
    blocks=[Aeq2,Asym2]; lbs=[beq, np.zeros(sym.shape[0])]; ubs=[beq, np.zeros(sym.shape[0])]
    if useQ:
        Atr=np.zeros((NR,nv))
        for i in range(NR): Atr[i,9*i]=3; Atr[i,9*i+1]=-1; Atr[i,9*i+2]=-1
        Atr[:,NV:]= -7*np.eye(NR)
        blocks.append(Atr); lbs.append(np.full(NR,-M*M)); ubs.append(np.full(NR,-M*M))
    Apos=np.zeros((NS,nv))
    for i in range(NR):
        for r in range(3):
            j=9*i+3*r; Apos[3*i+r,j]=1; Apos[3*i+r,j+1]=e1; Apos[3*i+r,j+2]=e2
    if usepos: blocks.append(Apos); lbs.append(np.full(NS,2*mu)); ubs.append(np.full(NS,2*M*M))
    Aall=np.vstack(blocks); lball=np.concatenate(lbs); uball=np.concatenate(ubs)
    lbv=np.r_[np.zeros(NV), np.full(NR, math.ceil(M*M/7) if useQ else 0)]
    ubv=np.r_[np.full(NV,2*M*M), np.full(NR,M*M)]
    integ=np.r_[np.zeros(NV), np.ones(NR) if useQ else np.zeros(NR)]
    res=milp(np.zeros(nv), constraints=LinearConstraint(Aall,lball,uball), integrality=integ, bounds=Bounds(lbv,ubv), options={"time_limit":tlim, "mip_rel_gap":0})
    return res.status, str(res.message)[:60]

for M in (36,35):
    T=np.loadtxt(f"/tmp/triples_{M}.txt",dtype=np.int64)
    lams=np.array([(T[j,0]+T[j,1]*e1+T[j,2]*e2)/2 for j in range(T.shape[0])])
    mu=lams[lams>1e-9].min(); print("M",M,"mu",mu)
    for useQ,usepos in [(False,False),(True,False),(False,True),(True,True)]:
        print("  useQ",useQ,"usepos",usepos, run(M,mu,useQ,usepos,tlim=300), flush=True)