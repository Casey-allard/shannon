import math, numpy as np, time
from scipy.optimize import milp, LinearConstraint, Bounds
from arith_common import *
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
def sigma2(a,b,c): return (a-c, -c, b-c)
def sigma4(a,b,c): return (a-b, c-b, -b)

def setup(n):
    reps,Ds,rows0,rhs0=build_system(n)
    NR=len(reps); NS=NR*3; NV=NS*3
    nD=len(Ds)
    A_zero=np.array(rows0[:nD*3],dtype=float)
    Asum=np.zeros((3,NV))
    for i in range(NR):
        for r in range(3):
            for c in range(3): Asum[c,9*i+3*r+c]=1.0
    Aeq=np.vstack([A_zero,Asum])
    sym=[]
    for i in range(NR):
        base=9*i; a,b,c=base,base+1,base+2
        for (tgt,fun) in (([base+3,base+4,base+5],sigma2),([base+6,base+7,base+8],sigma4)):
            for outk in range(3):
                row=np.zeros(NV); row[tgt[outk]]=1.0
                row[a]-=fun(1,0,0)[outk]; row[b]-=fun(0,1,0)[outk]; row[c]-=fun(0,0,1)[outk]
                sym.append(row)
    sym=np.array(sym)
    return NR,nD,Aeq,sym

def rhs_for(n,nD,M):
    beq=np.zeros(3*nD+3)
    for di in range(nD): beq[di*3]=-2.0*M*M
    beq[3*nD]=7**n*M-M*M
    return beq

def qlp(n, M, tlim=1200, useQ=True, usepos=False, mu=0.0):
    NR,nD,Aeq,sym=setup(n); NS=NR*3; NV=NS*3
    beq=rhs_for(n,nD,M)
    nv=NV+NR
    Aeq2=np.hstack([Aeq,np.zeros((Aeq.shape[0],NR))]); Asym2=np.hstack([sym,np.zeros((sym.shape[0],NR))])
    blocks=[Aeq2,Asym2]; lbs=[beq,np.zeros(sym.shape[0])]; ubs=[beq,np.zeros(sym.shape[0])]
    if useQ:
        Atr=np.zeros((NR,nv))
        for i in range(NR): Atr[i,9*i]=3; Atr[i,9*i+1]=-1; Atr[i,9*i+2]=-1
        Atr[:,NV:]= -7*np.eye(NR)
        blocks.append(Atr); lbs.append(np.full(NR,-M*M)); ubs.append(np.full(NR,-M*M))
    if usepos:
        Apos=np.zeros((NS,nv))
        for i in range(NR):
            for r in range(3):
                j=9*i+3*r; Apos[3*i+r,j]=1; Apos[3*i+r,j+1]=e1; Apos[3*i+r,j+2]=e2
        blocks.append(Apos); lbs.append(np.full(NS,2*mu)); ubs.append(np.full(NS,2*M*M))
    Aall=np.vstack(blocks); lball=np.concatenate(lbs); uball=np.concatenate(ubs)
    lbv=np.r_[np.full(NV,-2.0*M*M), np.full(NR, math.ceil(M*M/7) if useQ else 0)]
    ubv=np.r_[np.full(NV,2.0*M*M), np.full(NR,M*M)]
    integ=np.r_[np.zeros(NV), np.ones(NR) if useQ else np.zeros(NR)]
    t0=time.time()
    res=milp(np.zeros(nv), constraints=LinearConstraint(Aall,lball,uball), integrality=integ, bounds=Bounds(lbv,ubv), options={"time_limit":tlim, "mip_rel_gap":0})
    print("n",n,"M",M,"NR",NR,"useQ",useQ,"usepos",usepos,"status",res.status,str(res.message)[:60],"time",round(time.time()-t0,1),flush=True)
    return res

if __name__=="__main__":
    import sys
    mode=sys.argv[1] if len(sys.argv)>1 else "n2"
    if mode=="n2":
        for M in (11,10): qlp(2,M,300)
    elif mode=="n1":
        for M in (4,3): qlp(1,M,120)
    elif mode=="n3":
        for M in (36,35): qlp(3,M,600)
    elif mode=="n4":
        for M in (121,120,119,118): qlp(4,M,1200)