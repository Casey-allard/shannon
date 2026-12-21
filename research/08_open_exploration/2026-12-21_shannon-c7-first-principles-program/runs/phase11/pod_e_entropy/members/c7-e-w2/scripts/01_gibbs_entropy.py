"""Phase 11: evaluate M(p)=sum p_x h_bin(p_x/m)-n Lambda ln(1/s) on u1 face
vertices/known points/products, and h1 ambiguity version."""
import itertools, json, math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln7=ln(7); lntheta=ln(theta)

def W1(s=u):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def build_WM(n,s=u):
    W=W1(s); D=np.zeros((7,7))
    for i in range(7): D[i,(i+1)%7]=s; D[i,(i-1)%7]=s
    for _ in range(n-1): W=np.kron(W,W1(s))
    M1=np.zeros_like(W)
    for site in range(n):
        mats=[D if j==site else W1(s) for j in range(n)]
        M=mats[0]
        for j in range(1,n): M=np.kron(M,mats[j])
        M1+=M
    return W,M1
def hbin(t):
    if t<=0 or t>=1: return 0.0
    return -t*math.log(t)-(1-t)*math.log(1-t)
def h1(t):
    return -t*math.log(t) if t>0 else 0.0
def eval_p(p,n,s=u,kind=""):
    W,M1=build_WM(n,s); p=np.maximum(np.asarray(p,float),0); p/=p.sum()
    m=float(p@(W@p))
    E=float(p@(M1@p))/m; Lam=E/n
    pp=p[p>0]; H=float(-np.sum(pp*np.log(pp)))
    r=p/m
    hb=float(np.sum(p*np.array([hbin(t) for t in r])))
    hh=float(np.sum(p*np.array([h1(t) for t in r])))
    shift=n*Lam*ln(1/s)
    M=hb-shift; M1v=hh-shift
    return {"n":n,"s":s,"kind":kind,"H":H,"L":-math.log(m),"gap_H_minus_L":H+math.log(m),
            "m":m,"Lambda":Lam,"shift_nLambda_ln1_s":shift,"sum_p_hbin":hb,"sum_p_h1":hh,
            "M_bin":M,"c_bin":M/n,"M_h1":M1v,"c_h1":M1v/n,
            "M_bin_le_0":bool(M<=0),"max_r":float(r.max()),"min_r":float(r.min()),"support":int(np.sum(p>0))}

out={"u1":u,"theta":theta,"points":{}}
# n1 vertices
n=1; W,M1=build_WM(1); A=W-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
p0=np.ones(7)/7; d=null.shape[1]; Csum=np.ones(7)@null; uu,ss,vv=np.linalg.svd(Csum.reshape(1,d)); Bf=null@vv[np.sum(ss>1e-12):].T; fdim=Bf.shape[1]
rows1=[]
for Z in itertools.combinations(range(7),fdim):
    Zl=list(Z)
    if fdim>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); p=p0+Bf@t
    else: p=p0.copy()
    if p.min()>-1e-10:
        p=np.maximum(p,0); p/=p.sum()
        if not any(np.max(np.abs(p-r["_p"]))<1e-8 for r in rows1):
            st=eval_p(p,1,kind="n1_vertex"); st["_p"]=p; rows1.append(st)
for r in rows1: r.pop("_p",None)
out["points"]["n1"]=rows1
# p2 known
n2dat=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
cand=min(n2dat,key=lambda e:abs(e["s"]-u)); p2=np.array(cand["p"],float)
stp2=eval_p(p2,2,kind="p2_known"); out["points"]["n2_known"]=[stp2]
# n2 60 LP vertices
n=2; W,M1=build_WM(2); N=49; Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-2)),[1.0]])
rng=np.random.default_rng(4242); rows2=[]; seen=set()
for t in range(60):
    res=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if not res.success: continue
    p=np.maximum(res.x,0); p/=p.sum()
    if np.max(np.abs(W@p-theta**(-2)))>1e-7: continue
    key=tuple(np.round(p,5))
    if key in seen: continue
    seen.add(key); rows2.append(eval_p(p,2,kind=f"n2_LP_{t}"))
out["points"]["n2_LP"]=rows2
# n3 hyperplanes + uniform + 30 LP
n=3; W,M1=build_WM(3); N=343; Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-3)),[1.0]])
lines3=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
rows3=[]
for k in lines3:
    for cval in range(7):
        p=np.array([1/49 if sum(k[t]*((x//(7**(2-t)))%7) for t in range(3))%7==cval else 0.0 for x in range(343)])
        if p.sum()>0: rows3.append(eval_p(p,3,kind=f"hyperplane_{k}_c{cval}"))
rows3.append(eval_p(np.ones(343)/343,3,kind="uniform"))
rng=np.random.default_rng(5252); seen3=set()
for t in range(30):
    res=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if not res.success: continue
    p=np.maximum(res.x,0); p/=p.sum()
    if np.max(np.abs(W@p-theta**(-3)))>1e-7: continue
    key=tuple(np.round(p,5))
    if key in seen3: continue
    seen3.add(key); rows3.append(eval_p(p,3,kind=f"n3_LP_{t}"))
out["points"]["n3"]=rows3
# Hdef at s=.6
s6=0.6
p=np.array([1/49 if sum([1,2,3][t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)])
out["points"]["Hdef_s0_6"]=[eval_p(p,3,s=s6,kind="Hdef_s0.6")]
# products: need p1 (min-H n1 vertex) and p2 arrays
bestp=None; bestst=None
for Z in itertools.combinations(range(7),fdim):
    Zl=list(Z)
    if fdim>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); pp=p0+Bf@t
    else: pp=p0.copy()
    if pp.min()>-1e-10:
        pp=np.maximum(pp,0); pp/=pp.sum(); st=eval_p(pp,1,kind="a")
        if bestst is None or st["H"]<bestst["H"]: bestst=st; bestp=pp
p1=bestp
def kr(*arrs):
    r=arrs[0]
    for a in arrs[1:]: r=np.kron(r,a)
    return r
prods=[("p1^2",kr(p1,p1)),("p1^3",kr(p1,p1,p1)),("p1^4",kr(p1,p1,p1,p1)),("p1_x_p2",kr(p1,p2)),("p2^2",kr(p2,p2))]
prow=[]
for kind,parr in prods:
    prow.append(eval_p(parr, int(round(math.log(len(parr),7))), kind=kind))
out["points"]["products"]=prow
allrows=rows1+out["points"]["n2_known"]+rows2+rows3+out["points"]["Hdef_s0_6"]+prow
def minrow(key):
    return min(allrows,key=lambda r:r[key])
out["summary"]={
 "n1_min_M_bin":min(r["M_bin"] for r in rows1),"n1_min_c_bin":min(r["c_bin"] for r in rows1),
 "n2_LP_min_M_bin":min(r["M_bin"] for r in rows2),"n2_LP_min_c_bin":min(r["c_bin"] for r in rows2),
 "n2_p2_M_bin":stp2["M_bin"],"n2_p2_c_bin":stp2["c_bin"],
 "n3_min_M_bin":min(r["M_bin"] for r in rows3),"n3_min_c_bin":min(r["c_bin"] for r in rows3),
 "n3_hyperplane_M_bin":next(r["M_bin"] for r in rows3 if r["kind"].startswith("hyperplane")),
 "Hdef_s0_6_M_bin":out["points"]["Hdef_s0_6"][0]["M_bin"],
 "products_min_M_bin":min(r["M_bin"] for r in prow),"products_min_c_bin":min(r["c_bin"] for r in prow),
 "min_M_bin_over_all":min(r["M_bin"] for r in allrows),"min_c_bin_over_all":min(r["c_bin"] for r in allrows),
 "argmin_M_bin":minrow("M_bin"),
 "any_M_bin_le_0":any(r["M_bin_le_0"] for r in allrows),
 "any_M_h1_le_0":any(r["M_h1"]<=0 for r in allrows),
 "h1_fails_at_hyperplane":next(r for r in rows3 if r["kind"].startswith("hyperplane"))["M_h1"],
 "note":"binary h is main target; h1 version fails at hyperplane as expected."}
(OUT/"01_gibbs_entropy.json").write_text(json.dumps(out,indent=2,default=str))
print("summary",{k:out["summary"][k] for k in ["n1_min_M_bin","n2_LP_min_M_bin","n2_p2_M_bin","n3_min_M_bin","n3_hyperplane_M_bin","Hdef_s0_6_M_bin","products_min_M_bin","min_M_bin_over_all","min_c_bin_over_all","any_M_bin_le_0","any_M_h1_le_0","h1_fails_at_hyperplane"]},flush=True)
print("argmin",out["summary"]["argmin_M_bin"]["kind"],out["summary"]["argmin_M_bin"]["n"],out["summary"]["argmin_M_bin"]["M_bin"],flush=True)
