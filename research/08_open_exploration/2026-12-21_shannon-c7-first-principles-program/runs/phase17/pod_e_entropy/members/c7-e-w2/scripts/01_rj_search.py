"""Phase 17: compute R_J=sum -ln(E C_i)-target and Rrep/R2/Rphi/EH on candidates."""
import itertools, json, math, re
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
phi_cache={}
def phi(C):
    if C<=1.0/7+1e-14: return math.log(7)
    if C>=1-1e-14: return 0.0
    key=round(C,13)
    if key in phi_cache: return phi_cache[key]
    best=float('inf')
    for m in range(2,8):
        if m*C<1-1e-12: continue
        for k in range(1,m):
            d2=(m*C-1.0)/(k*(m-k))
            if d2<-1e-12: continue
            d=math.sqrt(max(0.0,d2)); a=(1.0-k*d)/m; b=a+d
            if a<-1e-12 or b>1+1e-12: continue
            a=max(a,0.0); b=min(b,1.0); H=0.0
            if k>0 and b>0: H-=k*b*ln(b)
            if m-k>0 and a>0: H-=(m-k)*a*ln(a)
            if H<best: best=H
    if best==float('inf'): best=-ln(C)
    phi_cache[key]=best; return best

def W1(s):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def build_W(n,s):
    W=W1(s)
    for _ in range(n-1): W=np.kron(W,W1(s))
    return W
def compute(p,n,s,kind):
    p=np.maximum(np.asarray(p,float),0); p/=p.sum(); W=build_W(n,s); m=float(p@(W@p))
    D1=np.zeros((7,7))
    for i in range(7): D1[i,(i+1)%7]=s; D1[i,(i-1)%7]=s
    M1=np.zeros_like(W)
    for site in range(n):
        mats=[D1 if j==site else W1(s) for j in range(n)]
        M=mats[0]
        for j in range(1,n): M=np.kron(M,mats[j])
        M1+=M
    mu=float(p@(M1@p))/m; Lam=mu/n; target=n*Lam*ln(1/s)
    supp=np.where(p>1e-13)[0]
    def digits(x): return tuple((x//(7**(n-1-t)))%7 for t in range(n))
    EC=[0.0]*n; Elog=[0.0]*n; Ephi=[0.0]*n; EH=[0.0]*n; EZ=0.0; ElogZ=0.0
    for x in supp:
        dx=digits(x); wx={}
        for y in supp:
            dy=digits(y); ok=True; a=0
            for t in range(n):
                d=(dy[t]-dx[t])%7
                if d==0: pass
                elif d in (1,6): a+=1
                else: ok=False; break
            if ok: wx[int(y)]=float(p[y])*(s**a)
        rs=sum(wx.values())
        if rs<=0: continue
        row={y:v/rs for y,v in wx.items()}
        def rec(i,pref,prob,prod,neglog):
            if i==n: return prob*prod, prob*neglog
            groups={}
            for y,v in row.items():
                if i==0 or digits(y)[:i]==pref:
                    di=digits(y); groups[di[i]]=groups.get(di[i],0.0)+v
            tot=sum(groups.values())
            if tot<=0: return 0.0,0.0
            C=sum((val/tot)**2 for val in groups.values())
            qv={a:val/tot for a,val in groups.items() if val>0}
            Hq=-sum(val*ln(val) for val in qv.values() if val>0)
            px=float(p[x])
            EC[i]+=px*prob*C; Elog[i]+=px*prob*(-ln(C)); Ephi[i]+=px*prob*phi(C); EH[i]+=px*prob*Hq
            z=0.0; l=0.0
            for a,val in groups.items():
                if val<=0: continue
                z1,l1=rec(i+1,pref+(a,),val,prod*C,neglog-ln(C)); z+=z1; l+=l1
            return z,l
        zx,lx=rec(0,(),1.0,1.0,0.0); EZ+=float(p[x])*zx; ElogZ+=float(p[x])*lx
    RJ=sum(-ln(v) for v in EC)-target
    R2=sum(Elog)-target
    Rphi=sum(Ephi)-target
    Rrep=-ln(EZ)-target
    return {"kind":kind,"n":n,"s":s,"m":m,"mu":mu,"Lambda":Lam,"target":target,
      "EC":EC,"ElogC":Elog,"Ephi":Ephi,"EH":EH,"E_Z":EZ,
      "R_J":RJ,"R_J_over_n":RJ/n,"R2":R2,"R_phi":Rphi,"R_rep":Rrep,
      "EH_minus_target":sum(EH)-target,
      "R_J_le_0":bool(RJ<=0),"R2_le_0":bool(R2<=0),"R_phi_le_0":bool(Rphi<=0),"R_rep_le_0":bool(Rrep<=0),
      "R_J_le_R2":bool(RJ<=R2+1e-9),"R_rep_le_R2":bool(Rrep<=R2+1e-9),"R2_le_Rphi":bool(R2<=Rphi+1e-9),
      "support":int(len(supp)),"min_EC":min(EC),"max_EC":max(EC)}
out={"u1":u,"theta":theta,"points":[]}
def add(p,n,s,kind):
    st=compute(p,n,s,kind); out["points"].append(st); return st
# p1/p2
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
    st=add(p,n,u,kind); print(kind,"RJ %.8f Rrep %.8f R2 %.8f Rphi %.8f EC %s"%(st["R_J"],st["R_rep"],st["R2"],st["R_phi"],[round(x,6) for x in st["EC"]]),flush=True)
Hp=np.array([1/49 if sum([1,2,3][t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)])
st=add(Hp,3,u,"hyperplane_n3_u1"); print("H u1 RJ %.8f EC %s"%(st["R_J"],st["EC"]),flush=True)
# LP and mixtures
W2=build_W(2,u); N=49; Aeq=np.vstack([W2,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-2)),[1.0]])
rng=np.random.default_rng(1616); pts2=[]
for t in range(20):
    rr=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if rr.success:
        pp=np.maximum(rr.x,0); pp/=pp.sum()
        if np.max(np.abs(W2@pp-theta**(-2)))<1e-7: pts2.append(pp)
for j,pp in enumerate(pts2): add(pp,2,u,f"n2_LP_{j}")
W3=build_W(3,u); N=343; Aeq=np.vstack([W3,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-3)),[1.0]])
pts3=[]
for t in range(10):
    rr=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if rr.success:
        pp=np.maximum(rr.x,0); pp/=pp.sum()
        if np.max(np.abs(W3@pp-theta**(-3)))<1e-7: pts3.append(pp)
for j,pp in enumerate(pts3): add(pp,3,u,f"n3_LP_{j}")
n2base=[p2,kron(p1,p1)]+pts2[:5]
for t in range(5):
    k=int(rng.integers(2,4)); idx=rng.choice(len(n2base),size=k,replace=False); w=rng.dirichlet(np.ones(k)); pp=sum(w[j]*n2base[idx[j]] for j in range(k)); add(pp,2,u,f"n2_mix_{t}")
n3base=[kron(p1,p1,p1),kron(p1,p2),Hp]+pts3[:4]
for t in range(4):
    k=int(rng.integers(2,4)); idx=rng.choice(len(n3base),size=k,replace=False); w=np.random.default_rng(1700+t).dirichlet(np.ones(k)); pp=sum(w[j]*n3base[idx[j]] for j in range(k)); add(pp,3,u,f"n3_mix_{t}")
# s=.6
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
rows=out["points"]
def minrow(key="R_J",n=None,s=None):
    r=[x for x in rows if (n is None or x["n"]==n) and (s is None or abs(x["s"]-s)<1e-12)]
    return min(r,key=lambda x:x[key]) if r else None
out["summary"]={"count":len(rows),
 "any_R_J_le_0":any(x["R_J_le_0"] for x in rows),"any_R2_le_0":any(x["R2_le_0"] for x in rows),
 "any_Rphi_le_0":any(x["R_phi_le_0"] for x in rows),"any_Rrep_le_0":any(x["R_rep_le_0"] for x in rows),
 "all_RJ_le_R2":all(x["R_J_le_R2"] for x in rows),"all_Rrep_le_R2":all(x["R_rep_le_R2"] for x in rows),"all_R2_le_Rphi":all(x["R2_le_Rphi"] for x in rows),
 "min_R_J_overall":minrow(),"min_R_J_by_n":{str(n):minrow(n=n) for n in [1,2,3]},
 "min_R_J_by_n_s":{f"n{n}_s{s}":minrow(n=n,s=s) for n in [1,2,3] for s in [u,s6] if minrow(n=n,s=s) is not None},
 "min_R2_overall":minrow("R2"),"min_Rrep_overall":minrow("R_rep"),"min_Rphi_overall":minrow("R_phi")}
(OUT/"01_rj_search.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY count",out["summary"]["count"],"anyRJ<=0",out["summary"]["any_R_J_le_0"],"anyR2<=0",out["summary"]["any_R2_le_0"],"anyRphi<=0",out["summary"]["any_Rphi_le_0"],"anyRrep<=0",out["summary"]["any_Rrep_le_0"],"minRJ",(out["summary"]["min_R_J_overall"]["kind"],out["summary"]["min_R_J_overall"]["R_J"]),"allRJ<=R2",out["summary"]["all_RJ_le_R2"],flush=True)
