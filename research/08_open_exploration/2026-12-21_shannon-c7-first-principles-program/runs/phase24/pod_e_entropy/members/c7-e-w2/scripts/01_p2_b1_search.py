"""Phase 24: targeted B1 search on n=2 u1 face P2 (dim24)."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog,minimize
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
def W1(s=u):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
W=W1(); W2=np.kron(W,W); N=49
D=np.zeros((7,7))
for i in range(7): D[i,(i+1)%7]=u; D[i,(i-1)%7]=u
M1_2=np.kron(D,W1())+np.kron(W1(),D)
digs=np.array([[(x//(7**(1-t)))%7 for t in range(2)] for x in range(N)],dtype=np.int8)
row_entries=[[(y,float(W2[x,y])) for y in range(N) if W2[x,y]!=0] for x in range(N)]
def ev(p):
    p=np.maximum(np.asarray(p,float),0); p/=p.sum(); m=float(p@(W2@p))
    E=float(p@(M1_2@p))/m; Lam=E/2; target=2*Lam*ln(1/u)
    supp=np.where(p>1e-14)[0]; EC=np.zeros(2)
    for x in supp:
        px=float(p[x]); ent=[(y,float(p[y])*w) for y,w in row_entries[x] if p[y]>1e-14]; rs=sum(v for y,v in ent)
        if rs<=0: continue
        row=[(y,v/rs) for y,v in ent]
        def rec(i,pref,prob):
            groups={}
            for y,v in row:
                if i==0 or tuple(int(t) for t in digs[y][:i])==pref: groups[int(digs[y][i])]=groups.get(int(digs[y][i]),0.0)+v
            tot=sum(groups.values())
            if tot<=0: return
            C=sum((val/tot)**2 for val in groups.values()); EC[i]+=px*prob*C
            if i==0:
                for a,val in groups.items():
                    if val>0: rec(1,pref+(a,),val)
        rec(0,(),1.0)
    B1=float(2-EC[0]-EC[1]-target)
    z=1-EC; B2=float(np.sum(z+z*z/2)-target); RJ=float(-np.sum(np.log(EC))-target)
    return {"B1":B1,"B2":B2,"R_J":RJ,"EC":EC,"target":target,"Lambda":Lam,"support":int(len(supp)),"min_p":float(p.min())}
# reconstruct p1,p2
A=W-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
p0=np.ones(7)/7; fdim=null.shape[1]; Csum=np.ones(7)@null; uu,ss,vv=np.linalg.svd(Csum.reshape(1,fdim)); Bf=null@vv[np.sum(ss>1e-12):].T; fdim2=Bf.shape[1]
p1=None; hbest=None
for Z in itertools.combinations(range(7),fdim2):
    Zl=list(Z)
    if fdim2>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim2: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); pp=p0+Bf@t
    else: pp=p0.copy()
    if pp.min()>-1e-10:
        pp=np.maximum(pp,0); pp/=pp.sum(); H=float(-np.sum(pp[pp>0]*np.log(pp[pp>0])))
        if hbest is None or H<hbest: hbest=H; p1=pp
n2dat=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
p2=np.array(min(n2dat,key=lambda e:abs(e["s"]-u))["p"],float); p2/=p2.sum(); p1sq=np.kron(p1,p1); unif=np.ones(N)/N
out={"u1":u,"theta":theta,"points":[],"base":{}}
for name,p in [("p2",p2),("p1^2",p1sq),("uniform",unif)]:
    st=ev(p); st["kind"]="base_"+name; out["base"][name]=st; out["points"].append(st); print(name,st["B1"],st["EC"],flush=True)
# S20 s=.6 B1 check using s=.6 W (not in P2)
s6=.6; Ws=W1(s6); W2s=np.kron(Ws,Ws); Ds=np.zeros((7,7))
for i in range(7): Ds[i,(i+1)%7]=s6; Ds[i,(i-1)%7]=s6
M1s=np.kron(Ds,W1(s6))+np.kron(W1(s6),Ds)
def evs(p,s):
    p=np.maximum(np.asarray(p,float),0); p/=p.sum(); m=float(p@(W2s@p)); E=float(p@(M1s@p))/m; Lam=E/2; target=2*Lam*ln(1/s); EC=np.zeros(2)
    for x in np.where(p>1e-14)[0]:
        px=float(p[x]); ent=[(y,float(p[y])*W2s[x,y]) for y in range(N) if W2s[x,y]!=0 and p[y]>1e-14]; rs=sum(v for y,v in ent)
        if rs<=0: continue
        row=[(y,v/rs) for y,v in ent]
        def rec(i,pref,prob):
            groups={}
            for y,v in row:
                if i==0 or tuple(int(t) for t in digs[y][:i])==pref: groups[int(digs[y][i])]=groups.get(int(digs[y][i]),0.0)+v
            tot=sum(groups.values())
            if tot<=0: return
            C=sum((val/tot)**2 for val in groups.values()); EC[i]+=px*prob*C
            if i==0:
                for a,val in groups.items():
                    if val>0: rec(1,pref+(a,),val)
        rec(0,(),1.0)
    return float(2-EC[0]-EC[1]-target),EC
cand20=min(n2dat,key=lambda e:abs(e["s"]-s6)); out["S20_B1_check"],out["S20_EC"]=evs(np.array(cand20["p"],float),s6); print("S20 B1",out["S20_B1_check"],flush=True)
# generate LP vertices varying objectives
Aeq=np.vstack([W2,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-2)),[1.0]])
rng=np.random.default_rng(2424); lp=[]; tags=[]
def try_lp(c,tag):
    rr=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if rr.success:
        p=np.maximum(rr.x,0); p/=p.sum()
        if np.max(np.abs(W2@p-theta**(-2)))<1e-7: lp.append(p); tags.append(tag)
for t in range(120): try_lp(rng.normal(size=N),f"gauss_{t}")
for k in [1,2,3,5,8,12,20,30,49]:
    for t in range(10):
        c=np.zeros(N); idx=rng.choice(N,size=min(k,N),replace=False); c[idx]=rng.normal(size=len(idx)); try_lp(c,f"sparse_k{k}_{t}")
for t in range(80):
    i=int(rng.integers(N)); c=np.zeros(N); c[i]=-1.0; try_lp(c,f"maxatom_{t}")
# duplicates? keep all accepted
for j,p in enumerate(lp):
    st=ev(p); st["kind"]=f"LP_{j}"; st["tag"]=tags[j]; out["points"].append(st)
lp_rows=[x for x in out["points"] if x["kind"].startswith("LP_")]
print("LP count",len(lp),"minB1",min(x["B1"] for x in lp_rows),"supports",sorted(set(x["support"] for x in lp_rows)),flush=True)
# edges between selected vertices: min-B1 vertex + p2 + first 8 LP + maybe random pairs
idx_sorted=sorted(range(len(lp)),key=lambda j:ev(lp[j])["B1"])
sel=[i for i in idx_sorted[:8]]
pairs=set()
for a in sel:
    for b in range(min(12,len(lp))):
        if a!=b: pairs.add(tuple(sorted((a,b))))
# random pairs 20
for _ in range(20):
    a,b=map(int,rng.choice(len(lp),size=2,replace=False)); pairs.add(tuple(sorted((a,b))))
edge_points=0; edge_min=1e9
for a,b in pairs:
    for t in [0.1,0.25,0.5,0.75,0.9]:
        p=(1-t)*lp[a]+t*lp[b]; st=ev(p); st["kind"]=f"edge_{a}_{b}_t{t}"; out["points"].append(st); edge_points+=1
print("edges",len(pairs),edge_points,"minB1 so far",min(x["B1"] for x in out["points"]),flush=True)
# convex mixtures random 120
pool=[p2,p1sq,unif]+lp
for t in range(120):
    k=int(rng.integers(2,6)); idx=rng.choice(len(pool),size=k,replace=False); w=rng.dirichlet(np.ones(k)); p=sum(w[j]*pool[idx[j]] for j in range(k)); st=ev(p); st["kind"]=f"mix_{t}"; out["points"].append(st)
# deformed directions from p2 and from min vertex toward uniform/LP
minidx=idx_sorted[0]; pmin=lp[minidx]
for base_name,base in [("p2",p2),("minLP",pmin)]:
    qs=[("uniform",unif),("p1^2",p1sq)]+[(f"LP_{j}",lp[j]) for j in range(min(4,len(lp)))]
    for qname,q in qs:
        for tt in [1e-4,1e-3,0.01,0.05,0.1,0.2,0.4,0.7]:
            p=(1-tt)*base+tt*q; st=ev(p); st["kind"]=f"deform_{base_name}_to_{qname}_t{tt:g}"; out["points"].append(st)
# boundary rays from uniform in nullspace: p=uniform+t*v with v null W2, t max to keep nonnegative
Ua,sv2,Vt2=np.linalg.svd(W2); r2=int(np.sum(sv2>1e-9)); Nul=Vt2[r2:].T
ray_points=0; ray_min=1e9
for t in range(80):
    v=Nul[:,int(rng.integers(Nul.shape[1]))]*rng.normal()
    # choose t range so p>=0: uniform + t v; max positive/negative
    tv=np.where(v>=0, (1.0 if False else np.inf), (0.0))
    # simpler: normalize v scale then find tmax for nonneg
    v=v/max(1e-12,np.max(np.abs(v)))
    up=np.where(v>1e-14,(1.0/N-1e-12)/np.maximum(v,1e-30),np.inf); dn=np.where(v<-1e-14,(1.0/N-1e-12)/np.maximum(-v,1e-30),np.inf)
    tmax=min(float(np.min(up)),float(np.min(dn)))
    if not np.isfinite(tmax) or tmax<=0: continue
    for frac in [0.1,0.3,0.5,0.8,1.0]:
        p=unif+frac*tmax*v; st=ev(p); st["kind"]=f"ray_from_uniform_{t}_f{frac}"; out["points"].append(st); ray_points+=1
print("rays",ray_points,"minB1 so far",min(x["B1"] for x in out["points"]),flush=True)
# SLSQP/Powell convex hull softmax over p2,p1sq,uniform+lowest LP 8
selp=[p2,p1sq,unif]+[lp[i] for i in idx_sorted[:8]]; V=np.array(selp)
def makeP(z):
    z=np.asarray(z,float); z-=np.max(z); e=np.exp(z); w=e/e.sum(); p=w@V; p=np.maximum(p,0); p/=p.sum(); return p
def obj(z): return ev(makeP(z))["B1"]
z0=np.zeros(len(selp)); z0[0]=1.0
opts=[]
for name,method in [("SLSQP_1","SLSQP"),("SLSQP_2","SLSQP"),("Powell_1","Powell"),("Powell_2","Powell")]:
    rng2=np.random.default_rng(3000+len(opts)); zz=z0 if len(opts)<2 else z0+rng2.normal(scale=0.5,size=len(selp))
    try:
        r=minimize(obj,zz,method=method,options=({"maxiter":40,"ftol":1e-10} if method=="SLSQP" else {"maxiter":3,"xtol":1e-4,"ftol":1e-8}))
        st=ev(makeP(r.x)); st["kind"]=name; st["opt_success"]=bool(r.success); out["points"].append(st)
        opts.append({"name":name,"B1":st["B1"],"success":bool(r.success),"fun":float(r.fun),"support":st["support"]}); print(name,st["B1"],r.success,flush=True)
    except Exception as e: print(name,"fail",e,flush=True)
out["optimization"]=opts
# slopes at p2 toward uniform,p1sq,LP selected
slopes=[]
for qname,q in [("uniform",unif),("p1^2",p1sq)]+[(f"LP_{j}",lp[j]) for j in range(min(4,len(lp)))]:
    tt=1e-4; st=ev((1-tt)*p2+tt*q); slopes.append({"dir":qname,"t":tt,"slope_B1":(st["B1"]-out["base"]["p2"]["B1"])/tt})
out["slopes_at_p2"]=slopes
print("slopes",[(s["dir"],s["slope_B1"]) for s in slopes],flush=True)
# rankings: lowest 15 LP vertices and all vertices incl p2 etc
allrows=out["points"]
def rank(rows):
    return sorted([{ "kind":r["kind"],"B1":r["B1"],"support":r["support"],"EC":r["EC"]} for r in rows],key=lambda x:x["B1"])[:15]
out["ranking_lowest_B1_vertices"]=rank(lp_rows)
out["ranking_lowest_B1_all"]=rank(allrows)
minall=min(allrows,key=lambda x:x["B1"]); minLP=min(lp_rows,key=lambda x:x["B1"])
out["summary"]={"count":len(allrows),"LP_count":len(lp),"edge_pairs":len(pairs),"edge_points":edge_points,"ray_points":ray_points,
 "min_B1":minall,"min_LP_B1":minLP,"any_B1_le_0":any(x["B1"]<=0 for x in allrows),
 "min_slope_B1":min(s["slope_B1"] for s in slopes),"max_slope_B1":max(s["slope_B1"] for s in slopes),
 "p2_B1":out["base"]["p2"]["B1"],"p1sq_B1":out["base"]["p1^2"]["B1"],"uniform_B1":out["base"]["uniform"]["B1"],
 "supports_LP":sorted(set(x["support"] for x in lp_rows)),
 "counts_below_p2":sum(1 for x in allrows if x["B1"]<out["base"]["p2"]["B1"]-1e-9),
 "counts_below_prior_min":sum(1 for x in allrows if x["B1"]<0.17877708-1e-9)}
(OUT/"01_p2_b1_search.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY count",len(allrows),"minB1",(minall["kind"],minall["B1"],minall["support"]),"minLP",(minLP["kind"],minLP["B1"],minLP["support"]),"anyneg",out["summary"]["any_B1_le_0"],"belowPriorMin",out["summary"]["counts_below_prior_min"],"supports",out["summary"]["supports_LP"],flush=True)
