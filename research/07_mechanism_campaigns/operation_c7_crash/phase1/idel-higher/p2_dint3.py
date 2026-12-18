import itertools, time, sys, json
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog

n=3; Q=7; N=Q**n
allt=list(itertools.product(range(Q),repeat=n))
inB=lambda t: all(x in (0,1,Q-1) for x in t)
D=[t for t in allt if not inB(t)]
reps=[]; seen=set()
for t in D:
    if t in seen: continue
    neg=tuple((-x)%Q for x in t); reps.append(t); seen.add(t); seen.add(neg)
nv=len(reps)
A=np.zeros((N,nv))
for r,xi in enumerate(allt):
    for j,t in enumerate(reps):
        v=sum(xi[i]*t[i] for i in range(n))%Q
        A[r,j]=2*np.cos(2*np.pi*v/Q)
print("nv",nv,flush=True)

TARGET=lambda C:(C*C-C)//2

def lp_ge(C, maximize_sum=False):
    c=np.zeros(nv) if not maximize_sum else -np.ones(nv)
    res=linprog(c, A_ub=-A, b_ub=np.full(N,float(C)),
                A_ub2=None) if False else None
    A_ub=np.vstack([-A, -np.ones((1,nv))])
    b_ub=np.r_[np.full(N,float(C)), -float(TARGET(C))]
    res=linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(0,C)]*nv, method="highs")
    return res

def sa_ge(C, seconds=60, seed=0, x0=None):
    rng=np.random.default_rng(seed)
    tar=TARGET(C)
    if x0 is None:
        res=lp_ge(C, True); x=np.round(res.x).astype(int) if res.success else np.zeros(nv,int)
    else: x=np.array(x0,dtype=int)
    def viol(x):
        h=C+A@x
        return float(np.maximum(0,-h).sum() + max(0,tar-int(x.sum())))
    f=viol(x); best=f; bestx=x.copy()
    t0=time.time(); it=0
    while time.time()-t0<seconds:
        it+=1
        j=int(rng.integers(nv)); d=1 if rng.random()<0.5 else -1
        if x[j]+d<0 or x[j]+d>C: continue
        x[j]+=d
        f2=viol(x)
        T= max(0.02, 20*(1-(time.time()-t0)/seconds))
        if f2<=f or rng.random()<np.exp(-(f2-f)/T): f=f2
        else: x[j]-=d
        if f<best: best=f; bestx=x.copy(); print("  SA C=%d it=%d best=%.1f sum=%d"%(C,it,best,bestx.sum()),flush=True)
        if best<=1e-9: break
    return best,bestx

if __name__=="__main__":
    mode=sys.argv[1] if len(sys.argv)>1 else "sa"
    C=int(sys.argv[2]) if len(sys.argv)>2 else 34
    if mode=="sa":
        for seed in range(6):
            t0=time.time(); best,bx=sa_ge(C, 30, seed)
            print("seed",seed,"best",best,"sum",bx.sum(),"max",bx.max(),"time",round(time.time()-t0,1),flush=True)
            if best<=1e-9:
                np.save(f"ge_witness_C{C}.npy", bx); json.dump({"C":C,"x":bx.tolist()},open(f"ge_witness_C{C}.json","w")); print("FOUND WITNESS"); break
    elif mode=="milp":
        tl=float(sys.argv[3]) if len(sys.argv)>3 else 600
        cons=[LinearConstraint(A, -float(C), np.inf), LinearConstraint(np.ones((1,nv)), float(TARGET(C)), np.inf)]
        t0=time.time()
        res=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.full(nv,float(C))), constraints=cons, options={"time_limit":tl,"disp":True,"mip_rel_gap":0.0})
        print("MILP C=",C,"status",res.status,"success",res.success,"msg",str(res.message)[:120],"time",round(time.time()-t0,1),flush=True)
        if res.x is not None:
            x=np.round(res.x).astype(int); print("round sum",x.sum(),"viol", np.maximum(0,-(C+A@x)).sum(), "max",x.max())
            np.save(f"milp_ge_C{C}_x.npy", res.x)
            if res.success: json.dump({"C":C,"x":x.tolist()},open(f"milp_ge_C{C}_witness.json","w")); print("WITNESS")
