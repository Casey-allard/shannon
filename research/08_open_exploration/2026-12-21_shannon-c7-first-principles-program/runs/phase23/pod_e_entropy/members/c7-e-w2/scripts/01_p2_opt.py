"""Phase 23: direct search/optimization of R_J and B2 on n=2 u1 face P2 (dim24)."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog,minimize
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln7=ln(7)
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
        px=float(p[x]); ent=[(y,float(p[y])*w) for y,w in row_entries[x] if p[y]>1e-14]
        rs=sum(v for y,v in ent)
        if rs<=0: continue
        row=[(y,v/rs) for y,v in ent]
        def rec(i,pref,prob):
            groups={}
            for y,v in row:
                if i==0 or tuple(int(t) for t in digs[y][:i])==pref:
                    a=int(digs[y][i]); groups[a]=groups.get(a,0.0)+v
            tot=sum(groups.values())
            if tot<=0: return
            C=sum((val/tot)**2 for val in groups.values()); EC[i]+=px*prob*C
            if i==0:
                for a,val in groups.items():
                    if val>0: rec(1,pref+(a,),val)
        rec(0,(),1.0)
    z=1-EC; B2=float(np.sum(z+z*z/2)-target)
    RJ=float(-np.sum(np.log(EC))-target)
    return {"R_J":RJ,"B2":B2,"EC":EC,"z":z,"target":target,"Lambda":Lam,"m":m,"support":int(len(supp)),"min_p":float(p.min())}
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
p2=np.array(min(n2dat,key=lambda e:abs(e["s"]-u))["p"],float); p2/=p2.sum()
p1sq=np.kron(p1,p1); unif=np.ones(N)/N
out={"u1":u,"theta":theta,"points":[],"base":{}}
for name,p in [("p2",p2),("p1^2",p1sq),("uniform_n2",unif)]:
    st=ev(p); st["kind"]="base_"+name; out["base"][name]=st; out["points"].append(st)
    print(name,"RJ %.9f B2 %.9f EC %s"%(st["R_J"],st["B2"],[round(x,6) for x in st["EC"]]),flush=True)
# S20 s=.6 check (not u1 P2, separate evaluator needed; skip using s=.6 function) -- implement separate quick at s=.6
def evs(p,s):
    Ws=W1(s); W2s=np.kron(Ws,Ws); Ds=np.zeros((7,7))
    for i in range(7): Ds[i,(i+1)%7]=s; Ds[i,(i-1)%7]=s
    M=np.kron(Ds,W1(s))+np.kron(W1(s),Ds); p=np.maximum(np.asarray(p,float),0); p/=p.sum(); m=float(p@(W2s@p)); E=float(p@(M@p))/m; Lam=E/2; target=2*Lam*ln(1/s); supp=np.where(p>1e-14)[0]; EC=np.zeros(2)
    for x in supp:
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
    z=1-EC; return {"kind":"n2_S20_s0.6","R_J":float(-np.sum(np.log(EC))-target),"B2":float(np.sum(z+z*z/2)-target),"EC":EC}
cand20=min(n2dat,key=lambda e:abs(e["s"]-.6)); out["S20_check"]=evs(np.array(cand20["p"],float),.6); print("S20",out["S20_check"],flush=True)
# LP vertices n2
Aeq=np.vstack([W2,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-2)),[1.0]])
rng=np.random.default_rng(2323); lp=[]
for t in range(150):
    rr=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if rr.success:
        p=np.maximum(rr.x,0); p/=p.sum()
        if np.max(np.abs(W2@p-theta**(-2)))<1e-7: lp.append(p)
for j,p in enumerate(lp):
    st=ev(p); st["kind"]=f"LP_{j}"; out["points"].append(st)
print("LP count",len(lp),"min RJ",min(s["R_J"] for s in out["points"][-len(lp):]),"min B2",min(s["B2"] for s in out["points"][-len(lp):]),flush=True)
# random mixtures of base+LP
pool=[p2,p1sq,unif]+lp
for t in range(120):
    k=int(rng.integers(2,6)); idx=rng.choice(len(pool),size=k,replace=False); w=rng.dirichlet(np.ones(k)); p=sum(w[j]*pool[idx[j]] for j in range(k)); st=ev(p); st["kind"]=f"mix_{t}"; out["points"].append(st)
# deformed directions from p2
for name,q in [("uniform",unif),("p1^2",p1sq)]+[(f"LP_{j}",lp[j]) for j in range(min(5,len(lp)))]:
    for tt in [1e-4,1e-3,1e-2,0.05,0.1,0.2,0.4,0.7,1.0]:
        p=(1-tt)*p2+tt*q; st=ev(p); st["kind"]=f"deform_p2_to_{name}_t{tt:g}"; out["points"].append(st)
# slopes at p2 toward q t=1e-4
slopes=[]
R0=out["base"]["p2"]
for name,q in [("uniform",unif),("p1^2",p1sq)]+[(f"LP_{j}",lp[j]) for j in range(min(3,len(lp)))]:
    tt=1e-4; st=ev((1-tt)*p2+tt*q)
    slopes.append({"dir":name,"t":tt,"slope_RJ":(st["R_J"]-R0["R_J"])/tt,"slope_B2":(st["B2"]-R0["B2"])/tt})
out["slopes_at_p2"]=slopes
print("slopes",[(s["dir"],s["slope_RJ"],s["slope_B2"]) for s in slopes],flush=True)
# SLSQP/Powell convex hull softmax over base+selected LP
sel=[p2,p1sq,unif]+lp[:7]; V=np.array(sel)
def makeP(z):
    z=np.asarray(z,float); z=z-np.max(z); e=np.exp(z); w=e/e.sum(); p=w@V; p=np.maximum(p,0); p/=p.sum(); return p
def objRJ(z): return ev(makeP(z))["R_J"]
def objB2(z): return ev(makeP(z))["B2"]
z0=np.zeros(len(sel)); z0[0]=2.0
opt=[]
for name,obj in [("SLSQP_RJ",objRJ),("SLSQP_B2",objB2),("Powell_RJ",objRJ),("Powell_B2",objB2)]:
    try:
        if name.startswith("SLSQP"): r=minimize(obj,z0,method="SLSQP",options={"maxiter":40,"ftol":1e-10})
        else: r=minimize(obj,z0,method="Powell",options={"maxiter":3,"xtol":1e-4,"ftol":1e-8})
        st=ev(makeP(r.x)); st["kind"]=name; st["success"]=bool(r.success); st["fun"]=float(r.fun); out["points"].append(st); opt.append({"name":name,"fun":float(r.fun),"success":bool(r.success),"R_J":st["R_J"],"B2":st["B2"],"EC":[float(x) for x in st["EC"]],"message":str(getattr(r,"message",""))})
        print(name,r.fun,r.success,flush=True)
    except Exception as e: print(name,"fail",e,flush=True)
out["optimization"]=opt
rows=out["points"]
mnRJ=min(rows,key=lambda x:x["R_J"]); mnB2=min(rows,key=lambda x:x["B2"])
out["summary"]={"count":len(rows),"min_R_J":mnRJ,"min_B2":mnB2,
 "any_RJ_le_0":any(x["R_J"]<=0 for x in rows),"any_B2_le_0":any(x["B2"]<=0 for x in rows),
 "below_p2_RJ":any(x["R_J"]<out["base"]["p2"]["R_J"]-1e-9 for x in rows),
 "below_p2_B2":any(x["B2"]<out["base"]["p2"]["B2"]-1e-9 for x in rows),
 "min_slope_RJ":min(s["slope_RJ"] for s in slopes),"min_slope_B2":min(s["slope_B2"] for s in slopes),
 "p2_base":out["base"]["p2"],"p1sq_base":out["base"]["p1^2"],"uniform_base":out["base"]["uniform_n2"]}
(OUT/"01_p2_opt.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY",out["summary"]["count"],"minRJ",(mnRJ["kind"],mnRJ["R_J"]),"minB2",(mnB2["kind"],mnB2["B2"]),"belowp2RJ",out["summary"]["below_p2_RJ"],"belowp2B2",out["summary"]["below_p2_B2"],"hits",out["summary"]["any_RJ_le_0"],out["summary"]["any_B2_le_0"],flush=True)
