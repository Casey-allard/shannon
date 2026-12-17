import itertools, math, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from arith_common import *

e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
def lam_real(x): return (x[0] + x[1]*e1 + x[2]*e2)/2.0
reps,Ds,rows0,rhs0=build_system(3)
NR=len(reps); NS=NR*3; NV=NS*3
A_zero=np.array(rows0[:len(Ds)*3],dtype=float)
Asum=np.zeros((3,NV))
for i in range(NR):
    for r in range(3):
        for c in range(3): Asum[c, 9*i+3*r+c]=1.0
Aeq=np.vstack([A_zero,Asum])
beq=np.zeros(Aeq.shape[0])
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

def solve_milp(M, mu, tlim=1800, withQ=True):
    beq2=beq.copy(); beq2[len(Ds)*3+0]=-2*M*M; beq2[-3]=343*M-M*M
    nv=NV+NR  # q_i integer
    Aeq2=np.hstack([Aeq, np.zeros((Aeq.shape[0],NR))])
    Asym2=np.hstack([sym, np.zeros((sym.shape[0],NR))])
    Atr=np.zeros((NR,nv))
    for i in range(NR):
        Atr[i,9*i+0]=3; Atr[i,9*i+1]=-1; Atr[i,9*i+2]=-1
        if withQ:
            Atr[i,NV+i]=-7
        # rhs -M^2: set lb/ub to -M^2 for trace row
    Apos=np.zeros((NS,nv))
    for i in range(NR):
        for r in range(3):
            j=9*i+3*r; Apos[3*i+r,j]=1; Apos[3*i+r,j+1]=e1; Apos[3*i+r,j+2]=e2
    Aall=np.vstack([Aeq2,Asym2,Atr,Apos])
    trb=np.full(NR,-M*M)
    lball=np.r_[beq2, np.zeros(sym.shape[0]), trb, np.full(NS,2*mu)]
    uball=np.r_[beq2, np.zeros(sym.shape[0]), trb, np.full(NS,2*M*M)]
    lbv=np.r_[np.zeros(NV), np.full(NR, math.ceil(M*M/7))]
    ubv=np.r_[np.full(NV,2*M*M), np.full(NR,M*M)]
    integ=np.r_[np.zeros(NV), np.ones(NR)]
    print("M",M,"mu",mu,"withQ",withQ,"vars",nv,"rows",Aall.shape[0],flush=True)
    res=milp(np.zeros(nv), constraints=LinearConstraint(Aall,lball,uball), integrality=integ, bounds=Bounds(lbv,ubv), options={"time_limit":tlim, "mip_rel_gap":0})
    print("M",M,"status",res.status,str(res.message)[:100],flush=True)
    if res.x is not None:
        X=res.x[:NV].reshape(NR,9); q=res.x[NV:]
        bad=0; bade3=0; badq=0
        for i in range(NR):
            v=[lam_real(X[i,3*r:3*r+3]) for r in range(3)]
            e2v=v[0]*v[1]+v[1]*v[2]+v[2]*v[0]; e3v=v[0]*v[1]*v[2]
            if abs(e2v-round(e2v))>1e-4: bad+=1
            if abs(e3v-round(e3v))>1e-4: bade3+=1
        print("  nonintegral e2 blocks",bad,"e3 blocks",bade3, "q sample",np.round(q[:12],2))
        np.save(f"/tmp/n3_traceQ_M{M}.npy", res.x)
    return res

for M in (36,35):
    T=np.loadtxt(f"/tmp/triples_{M}.txt",dtype=np.int64)
    lams=np.array([lam_real(T[j,0:3]) for j in range(T.shape[0])])
    pos=lams[lams>1e-9]; mu=pos.min()
    print("M",M,"min positive lambda",mu,flush=True)
    solve_milp(M, mu, tlim=1800)