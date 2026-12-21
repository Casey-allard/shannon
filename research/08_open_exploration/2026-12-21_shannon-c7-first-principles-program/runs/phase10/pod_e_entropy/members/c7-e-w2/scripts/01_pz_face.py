"""Phase 10 (1)-(3): PZ second-moment data E2/D for u1 face points, Hdef,
known p1,p2 products; two-moment LP bound; quadratic norm ascent on face n=2,3."""
import itertools, json, math, time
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
def build_ops(n,s=u):
    W=W1(s); D=np.zeros((7,7))
    for i in range(7): D[i,(i+1)%7]=s; D[i,(i-1)%7]=s
    for _ in range(n-1): W=np.kron(W,W1(s))
    M1=np.zeros_like(W)
    # M2 = sum_site D_site + 2 sum_{i<j} D_i D_j
    Dmats=[]
    for site in range(n):
        mats=[D if j==site else W1(s) for j in range(n)]
        M=mats[0]
        for j in range(1,n): M=np.kron(M,mats[j])
        Dmats.append(M)
    M1=sum(Dmats)
    M2=M1.copy()
    # a(a-1) term: D at sites i,j, W at all other sites (Kronecker, not
    # matrix product of full operators D_i D_j).
    for i in range(n):
        for j in range(i+1,n):
            mats=[D if t in (i,j) else W1(s) for t in range(n)]
            M=mats[0]
            for t in range(1,n): M=np.kron(M,mats[t])
            M2=M2+2*M
    return W,M1,M2

def lp_twomoment(q0max,n,mu,E2):
    # maximize q0 s.t. sum q=1, E[a]=mu, E[a^2]=E2, q>=0, a=0..n
    c=np.zeros(n+1); c[0]=-1.0
    Aeq=np.vstack([np.ones(n+1), np.arange(n+1,dtype=float), np.arange(n+1,dtype=float)**2])
    beq=np.array([1.0,mu,E2])
    res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*(n+1),method="highs")
    return float(res.x[0]) if res.success else None

def moments(p,n,W,M1,M2,m):
    p=np.maximum(np.asarray(p,float),0); p/=p.sum()
    E=float(p@(M1@p))/m; E2=float(p@(M2@p))/m
    mu=E; qx=float(np.sum(p*p))/m; thr=m**(1/16)
    PZ=1.0-mu*mu/E2 if E2>1e-15 else 1.0
    LP=lp_twomoment(0,n,mu,E2)
    E2max=mu*mu/(1.0-thr) if 1.0-thr>1e-15 else float('inf')
    D=n*E-E2; Dmin=n*E-E2max
    pp=p[p>1e-14]; H=float(-np.sum(pp*np.log(pp)))
    return {"n":n,"H":H,"norm2":float(np.sum(p*p)),"m":m,"q_x":qx,"mu":mu,"E2":E2,"deficit_D":D,
            "PZ_bound":PZ,"LP_bound":LP,"m_1_16":thr,"PZ_margin_to_thr":thr-PZ,
            "PZ_pass":bool(PZ<=thr+1e-12),"E2max":E2max,"E2_pass":bool(E2<=E2max+1e-12),
            "Dmin":Dmin,"D_pass":bool(D>=Dmin-1e-12),"E2_margin":E2max-E2,
            "D_margin":D-Dmin}

def metrics_from(p,n,kind,s=u):
    W,M1,M2=build_ops(n,s); m=theta**(-n) if abs(s-u)<1e-14 else None
    if m is None:
        # compute m for s=.6 p_H
        m=float(p@(W@p))
    st=moments(p,n,W,M1,M2,m); st.update({"kind":kind,"s":s,"support":int(np.sum(np.asarray(p)>1e-12))})
    return st

# product stats helper for u1 face points
def prod_stats(parts,kind):
    ntot=sum(p["n"] for p in parts)
    H=sum(p["H"] for p in parts); norm2=np.prod([p["norm2"] for p in parts]); m=theta**(-ntot)
    E=sum(p["mu"] for p in parts)
    E2=sum(p["E2"] for p in parts)+2*sum(p["mu"]*q["mu"] for i,p in enumerate(parts) for q in parts[i+1:])
    qx=norm2/m; thr=m**(1/16); PZ=1-E*E/E2 if E2>1e-15 else 1.0
    LP=lp_twomoment(0,ntot,E,E2); E2max=E*E/(1-thr)
    return {"kind":kind,"n":ntot,"H":H,"norm2":norm2,"m":m,"q_x":qx,"mu":E,"E2":E2,"deficit_D":ntot*E-E2,
            "PZ_bound":PZ,"LP_bound":LP,"m_1_16":thr,"PZ_margin_to_thr":thr-PZ,"PZ_pass":bool(PZ<=thr+1e-12),
            "E2max":E2max,"E2_pass":bool(E2<=E2max+1e-12),"Dmin":ntot*E-E2max,"D_pass":bool(ntot*E-E2>=ntot*E-E2max-1e-12),
            "E2_margin":E2max-E2,"D_margin":(ntot*E-E2)-(ntot*E-E2max),"support":None,"s":u}

out={"u1":u,"theta":theta,"points":{}}
# n1 all vertices (recreate simple from phase9 output? solve polytope directly)
n=1; W,m1,m2=build_ops(1); A=W-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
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
            st=metrics_from(p,1,"n1_vertex"); st["_p"]=p; rows1.append(st)
for r in rows1: r.pop("_p",None)
out["points"]["n1"]=rows1
# known p2 from phase0 w1
n2dat=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
cand=min(n2dat,key=lambda e:abs(e["s"]-u)); p2=np.array(cand["p"],float)
stp2=metrics_from(p2,2,"p2_known"); stp2["norm2"]=float(np.sum(p2*p2)); out["points"]["n2_known"]=[stp2]
# n2: 60 random LP vertices plus known p2
n=2; W,m1,m2=build_ops(2); N=49; Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-2)),[1.0]])
rng=np.random.default_rng(4242); rows2=[]; seen=set()
for t in range(60):
    res=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if not res.success: continue
    p=np.maximum(res.x,0); p/=p.sum()
    if np.max(np.abs(W@p-theta**(-2)))>1e-7: continue
    key=tuple(np.round(p,5))
    if key in seen: continue
    seen.add(key); rows2.append(metrics_from(p,2,f"n2_LP_{t}"))
out["points"]["n2_LP"]=rows2
# n3 hyperplane cosets + uniform + 30 random LP
n=3; W,m1,m2=build_ops(3); N=343; Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-3)),[1.0]])
lines3=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
rows3=[]
for k in lines3:
    for cval in range(7):
        p=np.array([1/49 if sum(k[t]*((x//(7**(2-t)))%7) for t in range(3))%7==cval else 0.0 for x in range(343)])
        if p.sum()>0: rows3.append(metrics_from(p,3,f"hyperplane_{k}_c{cval}"))
rows3.append(metrics_from(np.ones(343)/343,3,"uniform"))
rng=np.random.default_rng(5252); seen3=set()
for t in range(30):
    res=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if not res.success: continue
    p=np.maximum(res.x,0); p/=p.sum()
    if np.max(np.abs(W@p-theta**(-3)))>1e-7: continue
    key=tuple(np.round(p,5))
    if key in seen3: continue
    seen3.add(key); rows3.append(metrics_from(p,3,f"n3_LP_{t}"))
out["points"]["n3"]=rows3
# Hdef at s=.6 (p_H support49)
s6=0.6; p=np.array([1/49 if sum([1,2,3][t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)])
out["points"]["Hdef_s0_6"]=[metrics_from(p,3,"Hdef_s0.6",s=s6)]
# products n1^n, p1 x p2, p1^3, p1^4, p2^2
parts1=[metrics_from(r["_p"],1,"n1") for r in []]  # placeholder
# reconstruct p1 stats from rows1 (need p; rows1 stripped _p; recompute first vertex hist mins)
# use min H n1 stats as p1-like: take rows1[0] cannot reproduce p; recompute one p
# generate one n1 vertex by re-solving with stored Bf
p1=None
for Z in itertools.combinations(range(7),fdim):
    Zl=list(Z)
    if fdim>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); pp=p0+Bf@t
    else: pp=p0.copy()
    if pp.min()>-1e-10:
        pp=np.maximum(pp,0); pp/=pp.sum()
        if p1 is None or abs(metrics_from(pp,1,"a")["H"]-rows1[0]["H"])<1e-12 and False: pass
        p1=pp; break
# choose vertex with min H for products to match phase7 (p1 minH); compute all stats and pick minH vertex
bestp=None; bestst=None
for Z in itertools.combinations(range(7),fdim):
    Zl=list(Z)
    if fdim>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); pp=p0+Bf@t
    else: pp=p0.copy()
    if pp.min()>-1e-10:
        pp=np.maximum(pp,0); pp/=pp.sum(); st=metrics_from(pp,1,"a")
        if bestst is None or st["H"]<bestst["H"]: bestst=st; bestp=pp
p1s=bestst
print("p1 H",p1s["H"],"support",int(np.sum(bestp>1e-12)),flush=True)
products=[]
products.append(prod_stats([p1s,p1s],"p1^2"))
products.append(prod_stats([p1s,p1s,p1s],"p1^3"))
products.append(prod_stats([p1s,p1s,p1s,p1s],"p1^4"))
products.append(prod_stats([p1s,stp2],"p1_x_p2"))
products.append(prod_stats([stp2,stp2],"p2^2"))
out["points"]["products"]=products
# stress/aggregate
allrows=rows1+out["points"]["n2_known"]+rows2+rows3+out["points"]["Hdef_s0_6"]+products
def best_by(key,fn=max):
    return fn(allrows,key=lambda r:r[key])
out["summary"]={
 "n1_min_PZ_margin":min(r["PZ_margin_to_thr"] for r in rows1),"n1_min_E2_margin":min(r["E2_margin"] for r in rows1),
 "n2_LP_min_PZ_margin":min(r["PZ_margin_to_thr"] for r in rows2),"n2_LP_min_E2_margin":min(r["E2_margin"] for r in rows2),
 "n2_known_PZ_margin":stp2["PZ_margin_to_thr"],
 "n3_min_PZ_margin":min(r["PZ_margin_to_thr"] for r in rows3),"n3_min_E2_margin":min(r["E2_margin"] for r in rows3),
 "n3_hyperplane_PZ_margin":next(r["PZ_margin_to_thr"] for r in rows3 if r["kind"].startswith("hyperplane")),
 "Hdef_s0_6_PZ_margin":out["points"]["Hdef_s0_6"][0]["PZ_margin_to_thr"],
 "Hdef_s0_6_E2_margin":out["points"]["Hdef_s0_6"][0]["E2_margin"],
 "min_PZ_margin_over_all":min(r["PZ_margin_to_thr"] for r in allrows),
 "min_E2_margin_over_all":min(r["E2_margin"] for r in allrows),
 "any_PZ_fail":any(not r["PZ_pass"] for r in allrows),
 "any_E2_fail":any(not r["E2_pass"] for r in allrows),
 "any_D_fail":any(not r["D_pass"] for r in allrows),
 "note":"E2max=mu^2/(1-m^{1/16}); Dmin=nE-E2max. Hyperplane/Hdef have a in {0,n} => D=0 and PZ bound=q_x tight."}
# quadratic norm ascent on n=2,3 faces (Frank-Wolfe for convex norm)
asc={}
for n,nstart,niter,seed in [(2,8,10,111),(3,5,8,222)]:
    W=build_ops(n)[0]; N=7**n; Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-n)),[1.0]])
    rng=np.random.default_rng(seed); bestp=None; bestnorm=-1; hist=[]
    for st in range(nstart):
        # start from a random LP vertex
        res=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
        if not res.success: continue
        p=np.maximum(res.x,0); p/=p.sum()
        for it in range(niter):
            norm=float(np.sum(p*p))
            if norm>bestnorm: bestnorm=norm; bestp=p.copy()
            res=linprog(-p,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
            if not res.success: break
            pn=np.maximum(res.x,0); pn/=pn.sum()
            if np.max(np.abs(pn-p))<1e-9: break
            p=pn
    asc[str(n)]={"best_norm2":bestnorm,"threshold_7_minus_2n_over_3":7**(-2*n/3),"ratio_to_threshold":bestnorm/(7**(-2*n/3)),
                 "violates":bool(bestnorm>7**(-2*n/3)+1e-12)}
out["quadratic_ascent"]=asc
(OUT/"01_pz_face.json").write_text(json.dumps(out,indent=2,default=str))
print("summary",out["summary"],flush=True)
print("ascent",asc,flush=True)
