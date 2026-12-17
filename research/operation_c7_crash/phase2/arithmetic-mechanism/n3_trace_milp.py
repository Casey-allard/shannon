import itertools, math, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from arith_common import *

e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
def lam_real(x): return (x[0] + x[1]*e1 + x[2]*e2)/2.0

reps,Ds,rows0,rhs0=build_system(3)
NR=len(reps); NS=NR*3; NV=NS*3  # 513 coords
print("orbits",NR,"D",len(Ds),"eq rows",len(rows0), "vars",NV)

# zero-equation block from build_system (length NS*3=513)
A_zero=np.array(rows0[:len(Ds)*3],dtype=float)  # 39 x 513
# sum rule rows rebuilt: sum all first coords etc
Asum=np.zeros((3,NV))
for i in range(NR):
    for r in range(3):
        for c in range(3): Asum[c, 9*i+3*r+c]=1.0
Aeq=np.vstack([A_zero,Asum])
beq=np.zeros(Aeq.shape[0])
for di in range(len(Ds)): beq[di*3+0] = -2*0.0  # set per M below
beq[-3]=1.0  # placeholder set per M

def sigma2(a,b,c): return (a-c, -c, b-c)
def sigma4(a,b,c): return (a-b, c-b, -b)

# symmetry rows: X_{i,2}=sigma2(X_{i,1}), X_{i,4}=sigma4(X_{i,1})
sym=[]
for i in range(NR):
    base=9*i
    a,b,c=[base+0,base+1,base+2]
    for (tgt,fun) in (([base+3,base+4,base+5],sigma2),([base+6,base+7,base+8],sigma4)):
        # X_tgt - fun(X1)=0 expressed linearly in coords; fun is linear: evaluate columns
        for outk in range(3):
            row=np.zeros(NV)
            row[tgt[outk]]=1.0
            ca=fun(1,0,0)[outk]; cb=fun(0,1,0)[outk]; cc=fun(0,0,1)[outk]
            row[a]-=ca; row[b]-=cb; row[c]-=cc
            sym.append(row)
sym=np.array(sym)
print("sym rows",sym.shape)

def solve_milp(M, mu, tlim=900):
    beq2=beq.copy(); beq2[len(Ds)*3+0]=-2*M*M; beq2[-3]=343*M-M*M
    # vars: X coords (513) + t_i (57 integer)
    nv=NV+NR
    Aeq2=np.hstack([Aeq, np.zeros((Aeq.shape[0],NR))])
    Asym2=np.hstack([sym, np.zeros((sym.shape[0],NR))])
    # trace: Tr(X_{i,1})=3a-b-c = t_i
    Atr=np.zeros((NR,nv))
    for i in range(NR):
        Atr[i,9*i+0]=3; Atr[i,9*i+1]=-1; Atr[i,9*i+2]=-1; Atr[i,NV+i]=-1
    # positivity for each block: a + b e1 + c e2 >= 2 mu ; block 1 only enough with symmetry (use all to be safe)
    Apos=np.zeros((NS,nv));
    for i in range(NR):
        for r in range(3):
            j=9*i+3*r
            Apos[3*i+r,j]=1; Apos[3*i+r,j+1]=e1; Apos[3*i+r,j+2]=e2
    Aall=np.vstack([Aeq2,Asym2,Atr,Apos])
    lball=np.r_[beq2, np.zeros(sym.shape[0]), np.zeros(NR), np.full(NS,2*mu)]
    uball=np.r_[beq2, np.zeros(sym.shape[0]), np.zeros(NR), np.full(NS,2*M*M)]
    lbv=np.r_[np.zeros(NV), np.full(NR,-M*M)]
    ubv=np.r_[np.full(NV,2*M*M), np.full(NR,M*M)]
    integ=np.r_[np.zeros(NV), np.ones(NR)]
    print("M",M,"mu",mu,"MILP vars",nv,"rows",Aall.shape[0],flush=True)
    res=milp(np.zeros(nv), constraints=LinearConstraint(Aall,lball,uball), integrality=integ, bounds=Bounds(lbv,ubv), options={"time_limit":tlim, "mip_rel_gap":0})
    print("M",M,"status",res.status,str(res.message)[:90],flush=True)
    if res.x is not None:
        X=res.x[:NV].reshape(NR,9); t=res.x[NV:]
        # check e2/e3 integrality per orbit block
        bad=0; bade3=0
        for i in range(NR):
            v=[lam_real(X[i,3*r:3*r+3]) for r in range(3)]
            e2v=v[0]*v[1]+v[1]*v[2]+v[2]*v[0]; e3v=v[0]*v[1]*v[2]
            if abs(e2v-round(e2v))>1e-4: bad+=1
            if abs(e3v-round(e3v))>1e-4: bade3+=1
        print("  nonintegral e2 blocks",bad,"e3 blocks",bade3, "t sample",np.round(t[:12],2))
        np.save(f"/tmp/n3_trace_M{M}.npy", res.x)
    return res

for M in (36,35):
    T=np.loadtxt(f"/tmp/triples_{M}.txt",dtype=np.int64)
    lams=np.array([lam_real(T[j,0:3]) for j in range(T.shape[0])])
    pos=lams[lams>1e-9]; mu=pos.min()
    print("M",M,"min positive lambda",mu,"2mu",2*mu,flush=True)
    solve_milp(M, mu, tlim=900)