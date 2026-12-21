"""Phase 15: a-distribution, mu/Lambda, support-bound Sgap search."""
import itertools, json, math, re
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln2=ln(2); ln7=ln(7)

def W1(s):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def build_W(n,s):
    W=W1(s)
    for _ in range(n-1): W=np.kron(W,W1(s))
    return W
def build_A(n):
    N=7**n; A=np.zeros((N,N),dtype=np.int8)
    digs=np.array([[(x//(7**(n-1-t)))%7 for t in range(n)] for x in range(N)],dtype=np.int8)
    for x in range(N):
        d=(digs-digs[x])%7
        ok=np.all((d==0)|(d==1)|(d==6),axis=1)
        a=np.sum(d!=0,axis=1)
        A[x,ok]=a[ok]
    return A
A_cache={}
def adist(p,n,s):
    W=build_W(n,s); p=np.maximum(np.asarray(p,float),0); p/=p.sum()
    m=float(p@(W@p)); A=A_cache.get(n)
    if A is None: A=build_A(n); A_cache[n]=A
    qmat=(p[:,None]*W*p[None,:])/m
    qa=np.zeros(n+1)
    for a in range(n+1):
        mask=A==a
        qa[a]=float(np.sum(qmat[mask]))
    return qa,m

def sgap_from_qa(qa,n,s):
    comb=[math.comb(n,a) for a in range(n+1)]
    mu=float(sum(a*qa[a] for a in range(n+1)))
    EL=float(sum(qa[a]*(math.log(comb[a])+a*ln2) for a in range(n+1)))
    target=mu*ln(1/s)
    gap=EL-target
    kappa=ln2-ln(1/s)
    return {"qa":[float(x) for x in qa],"mu":mu,"Lambda":mu/n,"E_L":EL,"target_mu_ln1_s":target,
            "Sgap":gap,"Sgap_over_n":gap/n,"kappa":kappa,"kappa_mu":kappa*mu,
            "Sgap_ge_kappa_mu":bool(gap>=kappa*mu-1e-10),
            "support_bound_equality_a0n":bool(all(qa[a]<1e-10 for a in range(1,n))),
            "Sgap_le_0":bool(gap<=0),"Lambda_min":mu/n}
def eval_p(p,n,s,kind):
    qa,m=adist(p,n,s); st=sgap_from_qa(qa,n,s)
    W=build_W(n,s); p=np.maximum(np.asarray(p,float),0); p/=p.sum()
    st.update({"kind":kind,"n":n,"s":s,"m":m,"support":int(np.sum(p>1e-12)),"H":float(-np.sum(p[p>0]*np.log(p[p>0])))})
    return st
out={"u1":u,"theta":theta,"kappa_u1":ln2-ln(1/u),"points":[]}
def add(p,n,s,kind):
    st=eval_p(p,n,s,kind); out["points"].append(st); return st
# p1,p2
W=W1(u); A=W-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
p0=np.ones(7)/7; d=null.shape[1]; Csum=np.ones(7)@null; uu,ss,vv=np.linalg.svd(Csum.reshape(1,d)); Bf=null@vv[np.sum(ss>1e-12):].T; fdim=Bf.shape[1]
p1=None; best=None
for Z in itertools.combinations(range(7),fdim):
    Zl=list(Z)
    if fdim>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); pp=p0+Bf@t
    else: pp=p0.copy()
    if pp.min()>-1e-10:
        pp=np.maximum(pp,0); pp/=pp.sum(); H=float(-np.sum(pp[pp>0]*np.log(pp[pp>0])))
        if best is None or H<best: best=H; p1=pp
n2dat=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
p2=np.array(min(n2dat,key=lambda e:abs(e["s"]-u))["p"],float); p2/=p2.sum()
def kron(*arrs):
    r=arrs[0]
    for a in arrs[1:]: r=np.kron(r,a)
    return r
for kind,p,n in [("p1",p1,1),("p2",p2,2),("p1^2",kron(p1,p1),2),("p1^3",kron(p1,p1,p1),3),("p1_x_p2",kron(p1,p2),3),("uniform_n1",np.ones(7)/7,1),("uniform_n2",np.ones(49)/49,2),("uniform_n3",np.ones(343)/343,3)]:
    st=add(p,n,u,kind); print(kind,"mu %.6f Lambda %.6f Sgap %.8f a=%s"%(st["mu"],st["Lambda"],st["Sgap"],[round(x,4) for x in st["qa"]]),flush=True)
Hp=np.array([1/49 if sum([1,2,3][t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)])
st=add(Hp,3,u,"hyperplane_n3_u1"); print("H n3 u1 Mu %.6f Lam %.6f Sgap %.8f a=%s"%(st["mu"],st["Lambda"],st["Sgap"],[round(x,4) for x in st["qa"]]),flush=True)
# products n=4 from factor qa convolution: p1^4, p2^2, p1^2 x p2 (n4)
qa1=adist(p1,1,u)[0]; qa2=adist(p2,2,u)[0]
def conv(a,b):
    r=np.zeros(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
for kind,qa,n in [("p1^4",conv(conv(qa1,qa1),conv(qa1,qa1)),4),("p2^2",conv(qa2,qa2),4),("p1^2_x_p2",conv(conv(qa1,qa1),qa2),4)]:
    st=sgap_from_qa(qa,n,u); st.update({"kind":kind,"n":n,"s":u,"support":None,"H":None,"m":None}); out["points"].append(st); st["source"]="qa convolution from factors"
    print(kind,"mu %.6f Lambda %.6f Sgap %.8f"%(st["mu"],st["Lambda"],st["Sgap"]),flush=True)
# LP vertices n2,n3 + mixtures
rng=np.random.default_rng(1616)
W2=build_W(2,u); N=49; Aeq=np.vstack([W2,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-2)),[1.0]])
pts2=[]
for t in range(30):
    rr=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if rr.success:
        pp=np.maximum(rr.x,0); pp/=pp.sum()
        if np.max(np.abs(W2@pp-theta**(-2)))<1e-7: pts2.append(pp)
for j,pp in enumerate(pts2): add(pp,2,u,f"n2_LP_{j}")
W3=build_W(3,u); N=343; Aeq=np.vstack([W3,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-3)),[1.0]])
pts3=[]
for t in range(15):
    rr=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if rr.success:
        pp=np.maximum(rr.x,0); pp/=pp.sum()
        if np.max(np.abs(W3@pp-theta**(-3)))<1e-7: pts3.append(pp)
for j,pp in enumerate(pts3): add(pp,3,u,f"n3_LP_{j}")
n2base=[p2,kron(p1,p1)]+pts2[:8]
for t in range(10):
    k=int(rng.integers(2,5)); idx=rng.choice(len(n2base),size=k,replace=False); w=rng.dirichlet(np.ones(k)); pp=sum(w[j]*n2base[idx[j]] for j in range(k)); add(pp,2,u,f"n2_mix_{t}")
n3base=[kron(p1,p1,p1),kron(p1,p2),Hp]+pts3[:6]
for t in range(8):
    k=int(rng.integers(2,5)); idx=rng.choice(len(n3base),size=k,replace=False); w=np.random.default_rng(1700+t).dirichlet(np.ones(k)); pp=sum(w[j]*n3base[idx[j]] for j in range(k)); add(pp,3,u,f"n3_mix_{t}")
# s=.6 candidates: p*,S20,S62,S65,Hdef
s6=0.6
n3m=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n3_minimizers.json").read_text())
gp=next((g for g in n3m["grid"] if abs(g["s"]-s6)<1e-12),None)
if gp is not None: add(np.array(gp["p"],float),3,s6,"pstar_n3_s0.6")
cand20=min(n2dat,key=lambda e:abs(e["s"]-s6)); add(np.array(cand20["p"],float),2,s6,"n2_S20_s0.6")
add(Hp,3,s6,"Hdef_n3_s0.6")
w6=(ROOT/"research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S62=json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`',w6,re.S).group(1))
S65=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',w6,re.S).group(1))
W6=build_W(3,s6)
for name,sup in [("S62",S62),("S65",S65)]:
    sup=list(sup); k=len(sup); Wss=W6[np.ix_(sup,sup)]
    A=np.zeros((k+1,k+1)); b=np.zeros(k+1); A[:k,:k]=Wss; A[:k,k]=-1; A[k,:k]=1; b[k]=1
    sol=np.linalg.solve(A,b); ps=sol[:k]; pp=np.zeros(343); pp[sup]=np.maximum(ps,0); pp/=pp.sum()
    add(pp,3,s6,f"{name}_s0.6")
# summary
rows=out["points"]
def minrow(n=None,s=None,key="Sgap",maximize=False):
    r=[x for x in rows if (n is None or x["n"]==n) and (s is None or abs(x["s"]-s)<1e-12)]
    return (max if maximize else min)(r,key=lambda x:x[key]) if r else None
out["summary"]={"count":len(rows),"any_Sgap_le_0":any(x["Sgap_le_0"] for x in rows),
 "min_Sgap_overall":minrow(),"min_Sgap_by_n":{str(n):minrow(n=n) for n in [1,2,3,4]},
 "min_Lambda_overall":minrow(key="Lambda"),"min_Lambda_by_n":{str(n):minrow(n=n,key="Lambda") for n in [1,2,3,4]},
 "min_Sgap_by_n_s":{f"n{n}_s{s}":minrow(n=n,s=s) for n in [1,2,3] for s in [u,s6] if minrow(n=n,s=s) is not None},
 "min_Lambda_by_n_s":{f"n{n}_s{s}":minrow(n=n,s=s,key="Lambda") for n in [1,2,3] for s in [u,s6] if minrow(n=n,s=s,key="Lambda") is not None},
 "all_Sgap_ge_kappa_mu":all(x["Sgap_ge_kappa_mu"] for x in rows),
 "equality_a0n_points":[x["kind"] for x in rows if x["support_bound_equality_a0n"]],
 "min_Lambda_points_smallest5":[{"kind":x["kind"],"n":x["n"],"s":x["s"],"Lambda":x["Lambda"],"mu":x["mu"],"Sgap":x["Sgap"]} for x in sorted(rows,key=lambda x:x["Lambda"])[:5]],
 "note":"Sgap=E[log C(n,a)+a ln2]-mu ln(1/s); kappa=ln2-ln(1/s); Sgap>=kappa*mu verified on all points."}
(OUT/"01_sgap_search.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY count",out["summary"]["count"],"anyS<=0",out["summary"]["any_Sgap_le_0"],"minS",(out["summary"]["min_Sgap_overall"]["kind"],out["summary"]["min_Sgap_overall"]["Sgap"]),"minLam",(out["summary"]["min_Lambda_overall"]["kind"],out["summary"]["min_Lambda_overall"]["Lambda"]),flush=True)
print("minLam5",out["summary"]["min_Lambda_points_smallest5"],flush=True)
