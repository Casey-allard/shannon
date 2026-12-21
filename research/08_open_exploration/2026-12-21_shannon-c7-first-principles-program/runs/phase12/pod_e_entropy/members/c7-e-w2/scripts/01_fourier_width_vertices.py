"""Phase 12: verify p1,p2,p1^3,p1x p2 are vertices by box-character rank;
compute H2(q) for them/products and for sampled n=3 LP vertices."""
import itertools, json, math, cmath, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln7=ln(7)

def W1(s=u):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W

def dft_h2(p,n):
    arr=np.asarray(p,float).reshape([7]*n)
    phat=np.fft.fftn(arr)
    mag2=np.abs(phat)**2
    norm=float(mag2.sum())
    q=mag2/norm if norm>0 else mag2
    q2=float(np.sum(q*q))
    H2q=-math.log(q2) if q2>0 else float('inf')
    normp=float(np.sum(p*p)); H2p=-math.log(normp)
    return {"H2q":H2q,"sum_q2":q2,"q_support":int(np.sum(q>1e-12)),"norm2":normp,"H2p":H2p,
            "H2p_plus_H2q":H2p+H2q,"Renyi_uncertainty_ge_nln7":bool(H2p+H2q>=n*ln7-1e-8),
            "target_n_over_3_ln7":(n/3)*ln7,"H2q_le_target":bool(H2q<=(n/3)*ln7+1e-8),
            "H2q_excess":H2q-(n/3)*ln7,"collision_norm_le_7_-2n/3":bool(normp<=7**(-2*n/3)+1e-10)}

# p1: min-H n1 face vertex
n=1; W=W1(); A=W-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
p0=np.ones(7)/7; d=null.shape[1]; Csum=np.ones(7)@null; uu,ss,vv=np.linalg.svd(Csum.reshape(1,d)); Bf=null@vv[np.sum(ss>1e-12):].T; fdim=Bf.shape[1]
p1=None; st1=None
for Z in itertools.combinations(range(7),fdim):
    Zl=list(Z)
    if fdim>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); pp=p0+Bf@t
    else: pp=p0.copy()
    if pp.min()>-1e-10:
        pp=np.maximum(pp,0); pp/=pp.sum(); H=float(-np.sum(pp[pp>0]*np.log(pp[pp>0])))
        if st1 is None or H<st1: st1=H; p1=pp
assert p1 is not None
# p2 from phase0 w1
n2dat=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
cand=min(n2dat,key=lambda e:abs(e["s"]-u)); p2=np.array(cand["p"],float); p2=np.maximum(p2,0); p2/=p2.sum()
def kron(*arrs):
    r=arrs[0]
    for a in arrs[1:]: r=np.kron(r,a)
    return r
pts={
 "p1":(p1,1),"p2":(p2,2),"p1^2":(kron(p1,p1),2),"p1^3":(kron(p1,p1,p1),3),
 "p1^4":(kron(p1,p1,p1,p1),4),"p1_x_p2":(kron(p1,p2),3),"p2^2":(kron(p2,p2),4),
 "hyperplane_n3":(np.array([1/49 if sum([1,2,3][t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)]),3),
 "uniform_n3":(np.ones(343)/343,3),
}
# box-character rank criterion V rows B^n\{0}
B={0,1,2,5,6}
zeta=np.exp(2j*math.pi/7)
def freqs_list(n):
    return [tuple(v) for v in itertools.product(B,repeat=n) if any(x!=0 for x in v)]
def check_vertex(p,n):
    supp=np.where(p>1e-10)[0]; T=len(supp)
    frows=freqs_list(n)
    V=np.empty((len(frows),T),dtype=complex)
    for r,fr in enumerate(frows):
        for c,x in enumerate(supp):
            xf=[(x//(7**(n-1-t)))%7 for t in range(n)]
            dot=sum(fr[t]*xf[t] for t in range(n))%7
            V[r,c]=zeta**dot
    # rank via singular values
    sv=np.linalg.svd(V,compute_uv=False)
    tol=1e-8*max(1,sv[0] if len(sv) else 1)
    rank=int(np.sum(sv>tol))
    nullity=T-rank
    res=float(np.max(np.abs(V@p[supp])))
    return {"support_T":T,"B_rows":len(frows),"rank_V":rank,"nullity":nullity,
            "expected_rank_T_minus_1":T-1,"vertex_rank_criterion":bool(rank==T-1 and nullity==1),
            "max_Vp_residual":res,"min_support_value":float(p[supp].min()),"all_support_positive":bool(p[supp].min()>0)}
res={"u1":u,"theta":theta,"ln7":ln7,"points":{}}
for name,(p,n) in pts.items():
    h=dft_h2(p,n); rk=check_vertex(p,n) if name not in ("p1^4","p2^2") else {"note":"rank not computed (large); product support size %d; vertex rank criterion tensor product not checked here"%int(np.sum(p>1e-10))}
    res["points"][name]={"n":n,**h,"vertex_check":rk,"support_size":int(np.sum(p>1e-10))}
    print(name,"H2q %.8f target %.8f excess %+.6f vertex %s support %d"%(h["H2q"],h["target_n_over_3_ln7"],h["H2q_excess"],rk.get("vertex_rank_criterion"),int(np.sum(p>1e-10))),flush=True)

# tensor factorization checks
fac={"H2q_p1^2":(pts["p1^2"][0],2,2*res["points"]["p1"]["H2q"]),
     "H2q_p1^3":(pts["p1^3"][0],3,3*res["points"]["p1"]["H2q"]),
     "H2q_p1^4":(pts["p1^4"][0],4,4*res["points"]["p1"]["H2q"]),
     "H2q_p1_x_p2":(pts["p1_x_p2"][0],3,res["points"]["p1"]["H2q"]+res["points"]["p2"]["H2q"]),
     "H2q_p2^2":(pts["p2^2"][0],4,2*res["points"]["p2"]["H2q"])}
res["tensor_factorization"]={}
for k,(p,n,addval) in fac.items():
    h=dft_h2(p,n); res["tensor_factorization"][k]={"H2q_direct":h["H2q"],"H2q_sum_factors":addval,
       "diff":h["H2q"]-addval,"sum_q2":h["sum_q2"],"additive":bool(abs(h["H2q"]-addval)<1e-8)}
print("tensor", {k:(v["H2q_direct"],v["H2q_sum_factors"],v["diff"]) for k,v in res["tensor_factorization"].items()},flush=True)

# n=3 LP vertices sample + all hyperplane cosets
n=3; W=W1(); W=W
for _ in range(2): W=np.kron(W,W1())
N=343; Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-3)),[1.0]])
sample=[]; seen=set(); rng=np.random.default_rng(20261227)
def add(p,tag):
    p=np.maximum(np.asarray(p,float),0); p/=p.sum()
    if np.max(np.abs(W@p-theta**(-3)))>1e-7: return
    key=tuple(np.round(p,5))
    if key in seen: return
    seen.add(key); h=dft_h2(p,3); h["tag"]=tag; sample.append(h)
for k in [(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]:
    for cval in range(7):
        p=np.array([1/49 if sum(k[t]*((x//(7**(2-t)))%7) for t in range(3))%7==cval else 0.0 for x in range(343)])
        if p.sum()>0: add(p,f"coset_{k}_{cval}")
for t in range(80):
    rr=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if rr.success: add(rr.x,f"LP_{t}")
passes=[r for r in sample if r["H2q"]<=ln7+1e-8]; fails=[r for r in sample if r["H2q"]>ln7+1e-8]
mx=max(sample,key=lambda r:r["H2q"])
res["n3_LP_sample"]={"count":len(sample),"pass_count":len(passes),"fail_count":len(fails),
    "max_H2q":mx["H2q"],"max_H2q_tag":mx["tag"],"max_H2q_excess":mx["H2q"]-ln7,
    "min_H2q":min(r["H2q"] for r in sample),
    "top10":sorted(sample,key=lambda r:-r["H2q"])[:10],
    "known_products": {k:res["points"][k]["H2q"] for k in ["p1^3","p1_x_p2"]},
    "any_above_p1^3":any(r["H2q"]>res["points"]["p1^3"]["H2q"] for r in sample),
    "any_above_p1_x_p2":any(r["H2q"]>res["points"]["p1_x_p2"]["H2q"] for r in sample),
    "any_above_ln7":any(r["H2q"]>ln7+1e-8 for r in sample)}
print("n3 sample",{k:res["n3_LP_sample"][k] for k in ["count","pass_count","fail_count","max_H2q","max_H2q_tag","min_H2q","any_above_p1^3","any_above_p1_x_p2"]},flush=True)
(OUT/"01_fourier_width_vertices.json").write_text(json.dumps(res,indent=2,default=str))
print("wrote",OUT/"01_fourier_width_vertices.json")
