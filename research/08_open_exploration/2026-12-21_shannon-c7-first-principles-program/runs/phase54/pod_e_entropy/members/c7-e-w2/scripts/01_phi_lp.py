"""Phase54: phi(C), g=alpha(-lnC)+beta(1-C), candidate feasibility, crystal G margins, LP optimize alpha/beta."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
ln=math.log; u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u)
def phi(C):
    if C>=1-1e-15: return 0.0
    if C<=1/7+1e-15: return ln(7)
    best=float('inf')
    for m in range(2,8):
        if m*C<1-1e-12: continue
        for k in range(1,m):
            d2=(m*C-1)/(k*(m-k))
            if d2<-1e-12: continue
            d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
            if a<-1e-12 or b>1+1e-12: continue
            a=max(a,0); b=min(b,1); H=0
            if b>0: H-=k*b*ln(b)
            if a>0: H-=(m-k)*a*ln(a)
            if H<best: best=H
    return best
# candidate
alpha0=-0.8025; beta0=2.4934
# grid dense
Cs=set()
for j in range(1,20001): Cs.add(1/7+(1-1/7)*j/20000)
for m in range(2,8):
    cm=1/m
    for d in [-1e-7,-1e-8,-1e-9,0,1e-9,1e-8,1e-7]:
        v=cm+d
        if 1/7<=v<=1: Cs.add(v)
for d in [1e-10,1e-9,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3]: Cs.add(1-d)
Cs=sorted(Cs); phis=np.array([phi(c) for c in Cs]); a=np.array([-ln(c) for c in Cs]); b=np.array([1-c for c in Cs])
def marg(alpha,beta): return phis-(alpha*a+beta*b)
m0=marg(alpha0,beta0); imin=int(np.argmin(m0))
out={"candidate":{"alpha":alpha0,"beta":beta0,"min_margin":float(m0.min()),"argmin_C":Cs[imin],"grid_size":len(Cs),"feasible_grid":bool(m0.min()>=-1e-12),"feasible_margin_neg_count":int(np.sum(m0<-1e-12))},"lp":{},"crystals":{}}
print("CAND margin",out["candidate"],flush=True)
# LP helpers grid constraints
Aineq=np.column_stack([a,b]); bineq=phis
# 1 maximize worst margin t: alpha a+beta b+t<=phi; t free
# vars [alpha,beta,t]
cobj=np.array([0,0,-1.0]); Aub=np.column_stack([a,b,np.ones(len(Cs))]); bub=phis
bounds=[(None,None),(None,None),(None,None)]
res=linprog(cobj,A_ub=Aub,b_ub=bub,bounds=bounds,method='highs')
out["lp"]["max_worst_margin"]={"status":int(res.status),"success":bool(res.success),"alpha":float(res.x[0]),"beta":float(res.x[1]),"min_margin":float(res.x[2])}
print("LP worst",out["lp"]["max_worst_margin"],flush=True)
# 2 maximize alpha+beta subject pointwise constraints
def lp2(obj,label,bounds=[(None,None),(None,None)]):
    try:
        r=linprog(np.array(obj,dtype=float),A_ub=Aineq,b_ub=bineq,bounds=bounds,method='highs')
        out["lp"][label]={"status":int(r.status),"success":bool(r.success),"message":str(r.message),"alpha":float(r.x[0]) if r.x is not None else None,"beta":float(r.x[1]) if r.x is not None else None,"objective":float(r.fun) if r.fun is not None else None}
    except Exception as e: out["lp"][label]={"error":repr(e)}
    print("LP",label,out["lp"][label],flush=True)
lp2([-1,-1.0],"max_alpha_plus_beta")
lp2([-1,0],"max_alpha",bounds=[(-10,10),(-10,10)])
lp2([1,0],"min_alpha",bounds=[(-10,10),(-10,10)])
lp2([0,-1],"max_beta",bounds=[(-10,10),(-10,10)])
lp2([0,1],"min_beta",bounds=[(-10,10),(-10,10)])
lp2([1,0],"max_negative_alpha_10",bounds=[(-10,10),(-10,10)])
# ---- crystals: compute EC and target for small planes; load n12 best EC
def stats_from_D(D,n):
    w=np.array([x[2] for x in D]); z=w.sum(); q=w/z
    Ea=float((q*np.array([x[1] for x in D])).sum()); target=Ea*ln(1/u)
    leaves=[(x[0],x[2]/z,x[1]) for x in D]
    EC=[0.0]*n; Elog=[0.0]*n; Ephi=[0.0]*n
    def rec(i,idxs,prob):
        if i==n: return
        groups={}
        for j in idxs: groups.setdefault(leaves[j][0][i],[]).append(j)
        ws={a:sum(leaves[j][1] for j in ids) for a,ids in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((x/tot)**2 for x in ws.values()); EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<n-1:
            for a,ids in groups.items():
                x=ws[a]
                if x>0: rec(i+1,ids,prob*x/tot)
    rec(0,list(range(len(leaves))),1.0)
    return {"EC":EC,"target":target,"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"Elog_sum":sum(Elog),"Ea":Ea}
def kernel(rows):
    n=len(rows[0]); out=[]
    for d in itertools.product((-1,0,1),repeat=n):
        if all(sum(rows[t][i]*d[i] for i in range(n))%7==0 for t in range(len(rows))):
            wt=sum(1 for x in d if x!=0); out.append((d,wt,u**wt))
    return out
crys={}
# n3 line
st=stats_from_D(kernel([[1,2,3]]),3); crys["n3_line"]=st
# n6 planes
n6Rphi=[[1,0,3,4,6,2],[0,1,0,3,2,0]]; n6R2=[[1,0,5,6,4,2],[0,1,6,2,4,0]]; n6Kstar=[[4,2,1,4,3,0],[4,3,1,1,0,2]]; n6lead=[[1,1,2,4,6,4],[5,3,2,1,5,6]]
for nm,K in [("n6_Rphimin",n6Rphi),("n6_R2min",n6R2),("n6_Kstar",n6Kstar),("n6_leadK",n6lead)]:
    crys[nm]=stats_from_D(kernel(K),6)
# n9 C1 and n9best
n9C1=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]; n9b=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]
crys["n9_C1_Rphimin"]=stats_from_D(kernel(n9C1),9); crys["n9best_R2min"]=stats_from_D(kernel(n9b),9)
# n12 D141 best order EC from Phase47 validation
p47=Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase47/pod_s_spectral/w1_n12_Rphi/outputs/03_validate_Rphi_best.json")
d47=json.loads(p47.read_text()); bs=d47["best_stats"]
crys["n12_D141_bestorder"]={"EC":bs["EC"],"target":bs["target"],"R2":bs["R2"],"R_phi":bs["R_phi"],"Elog_sum":bs["R2"]+bs["target"]}
# negative-R2 Witness A EC/target from Phase46 02_verify_neg.json
p46=Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase46/pod_e_entropy/members/c7-e-w2/outputs/02_verify_neg.json")
d46=json.loads(p46.read_text()); crys["n12_D171_witnessA_negR2"]={"EC":d46["EC"],"target":d46["target"],"R2":d46["R2"],"R_phi":d46["R_phi"],"Elog_sum":d46["R2"]+d46["target"]}
# Witness B D149 recompute
K_B=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]
crys["n12_D149_witnessB_negR2"]=stats_from_D(kernel(K_B),12)
# products via EC concatenation
def concat(names,newname):
    parts=[crys[n] for n in names]; EC=sum([p["EC"] for p in parts],[]); target=sum(p["target"] for p in parts); R2=sum(p["R2"] for p in parts); Rp=sum(p["R_phi"] for p in parts); crys[newname]={"EC":EC,"target":target,"R2":R2,"R_phi":Rp,"Elog_sum":R2+target}
concat(["n12_D141_bestorder","n3_line"],"n15_record_D141_line")
concat(["n9_C1_Rphimin","n9_C1_Rphimin"],"n18_record_C1_sq")
concat(["n9_C1_Rphimin","n9_C1_Rphimin","n3_line"],"n21_old_C1sq_line")
concat(["n12_D141_bestorder","n9_C1_Rphimin"],"n21_new_D141_C1")
# compute G for alpha,beta function
def eval_G(alpha,beta):
    rows=[]
    for nm,c in crys.items():
        EC=np.array(c["EC"]); Elog=c["R2"]+c["target"]; S=float(np.sum(1-EC)); G=alpha*Elog+beta*S-c["target"]
        rows.append({"name":nm,"n":len(EC),"R2":c["R2"],"R_phi":c["R_phi"],"target":c["target"],"Elog_sum":Elog,"S_one_minus_EC":S,"G":float(G),"margin_Rphi_minus_G":float(c["R_phi"]-G),"g_minus_phi_pointwise":None})
    return rows
out["crystals_candidate"]=eval_G(alpha0,beta0)
print("crystal G candidate:")
for r in out["crystals_candidate"]: print(r["name"],"Rphi",round(r["R_phi"],6),"G",round(r["G"],6),"margin",round(r["margin_Rphi_minus_G"],6),flush=True)
# LP maximize min_i G_i subject pointwise constraints over grid
# vars [alpha,beta,z]; z - alpha Elog_i - beta S_i <= -target_i? G_i=alpha E_i+beta S_i-target_i >= z => z-alphaE-betaS <= -target
m=len(crys); nC=len(Cs)
A=[]; b=[]
for c in crys.values():
    Elog=c["R2"]+c["target"]; S=float(np.sum(1-np.array(c["EC"])))
    row=np.zeros(3); row[0]=-Elog; row[1]=-S; row[2]=1; A.append(row); b.append(-c["target"])
for j in range(nC):
    A.append([a[j],b[j],0.0]); b.append(phis[j])
A=np.array(A); b=np.array(b)
cobj=np.array([0,0,-1.0])
res3=linprog(cobj,A_ub=A,b_ub=b,bounds=[(None,None),(None,None),(None,None)],method='highs')
out["lp"]["max_min_G_crystals"]={"success":bool(res3.success),"alpha":float(res3.x[0]) if res3.success else None,"beta":float(res3.x[1]) if res3.success else None,"z":float(res3.x[2]) if res3.success else None}
print("LP max min G",out["lp"]["max_min_G_crystals"],flush=True)
if res3.success:
    out["crystals_optG"]=eval_G(float(res3.x[0]),float(res3.x[1]))
# pointwise feasibility of LP candidate at denser check grid
if res3.success:
    al,be=float(res3.x[0]),float(res3.x[1]); Cchk=np.linspace(1/7,1,2000001); ph=np.array([phi(float(c)) for c in Cchk[::200] ]); # sample
    Csub=Cchk[::10]; # 200001 pts
    mm=np.array([phi(float(c))-(al*(-ln(float(c)))+be*(1-float(c))) for c in Csub])
    out["lp"]["optG_pointwise_min_margin_200k"]=float(mm.min()); out["lp"]["optG_pointwise_argmin"]=float(Csub[int(np.argmin(mm))])
# candidate feasibility on finer grid
Cchk=np.linspace(1/7,1,200001); mm=np.array([phi(float(c))-(alpha0*(-ln(float(c)))+beta0*(1-float(c))) for c in Cchk])
out["candidate"]["min_margin_200k"]=float(mm.min()); out["candidate"]["argmin_200k"]=float(Cchk[int(np.argmin(mm))])
# symmetry of result
out["summary"]={"candidate":{"alpha":alpha0,"beta":beta0,"feasible_dense":bool(out["candidate"]["min_margin_200k"]>=-1e-10),"min_margin":out["candidate"]["min_margin_200k"],"argmin_C":out["candidate"]["argmin_200k"]},"lp_max_min_G":out["lp"]["max_min_G_crystals"],"min_candidate_G":min(r["G"] for r in out["crystals_candidate"]),"min_candidate_margin":min(r["margin_Rphi_minus_G"] for r in out["crystals_candidate"]),"n_crystals":len(crys)}
(OUT/"01_phi_lp.json").write_text(json.dumps(out,indent=2))
print("SUMMARY",out["summary"],flush=True)
