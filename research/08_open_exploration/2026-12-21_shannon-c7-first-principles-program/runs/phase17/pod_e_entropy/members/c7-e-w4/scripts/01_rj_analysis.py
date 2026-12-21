#!/usr/bin/env python3
"""Phase-17: R_J=sum_i -ln(E C_i)-target, per-coordinate drifts, prefix/martingale
test, R_J<=R2<=Rphi<=H-L, KKT residuals; actual E C_i by chain rule."""
import json, math, itertools, re, functools
import numpy as np
from fractions import Fraction as Fr
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P0=RUNS/"phase0/pod_e_entropy/members/c7-e-w4/outputs"; P5=RUNS/"phase5/pod_e_entropy/members/c7-e-w4/outputs"; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"; P16=RUNS/"phase16/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
@functools.lru_cache(maxsize=None)
def phi(C):
    if C>=1: return 0.0
    if C<=1/7: return math.log(7)
    best=1e9
    for m in range(1,8):
        mu=1.0/m; V=C-1.0/m
        if V<-1e-14: continue
        V=max(0.0,V)
        for k in range(1,m):
            db=math.sqrt(V*(m-k)/(k*m)); da=math.sqrt(V*k/((m-k)*m))
            b=mu+db; a=mu-da
            if a<-1e-12: continue
            a=max(0.0,a)
            ent=-k*(b*math.log(b) if b>0 else 0.0)-(m-k)*(a*math.log(a) if a>0 else 0.0)
            if ent<best: best=ent
    return best
import functools
_c={}
def Wdense(n,s):
    key=(n,s)
    if key in _c: return _c[key]
    W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    _c[key]=W; return W
def events(n):
    states=list(itertools.product(range(7),repeat=n)); NV=7**n
    Ac=np.zeros((NV,NV),dtype=np.int8)
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=0; ok=True
            for u,v in zip(x,y):
                d=(u-v)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok: Ac[i,j]=a
    return states,Ac
def analyze(p,n,s,label):
    p=np.asarray(p,float); p=p/p.sum(); W=Wdense(n,s); states,Ac=events(n)
    S=[i for i,v in enumerate(p) if v>1e-13]; P=p[S]; xs=[states[i] for i in S]; k=len(S)
    WS=W[np.ix_(S,S)]; m=float(P@WS@P); H=-sum(float(v)*math.log(float(v)) for v in P if v>0)
    L=-math.log(m); gap=H-L; E=float(P@(WS*Ac[np.ix_(S,S)])@P)/m; target=E*math.log(1/s)
    K=(P[None,:]*WS)/m
    # per-coordinate E[a_i] from q
    Eai=[]
    for i in range(n):
        val=0.0
        for a in range(k):
            for b in range(k):
                d=(xs[a][i]-xs[b][i])%N
                if d in (1,6): val+=P[a]*P[b]*WS[a,b]/m
        Eai.append(val)
    # sequential rows
    perEC=[]; perEH=[]; perEphi=[]; allC=[]
    for i in range(n):
        eci=ehi=ephi=0.0
        for xi in range(k):
            groups={}
            for yj in range(k):
                pref=xs[yj][:i]; arr=groups.get(pref)
                if arr is None: arr=np.zeros(7); groups[pref]=arr
                arr[xs[yj][i]]+=K[xi,yj]
            for pref,mass in groups.items():
                mm=float(mass.sum())
                if mm<=1e-15: continue
                qrow=mass/mm; C=float(np.sum(qrow*qrow)); prob=float(P[xi]*mm)
                Hrow=-sum(float(v)*math.log(float(v)) for v in qrow if v>1e-300)
                eci+=prob*C; ehi+=prob*Hrow; ephi+=prob*phi(round(C,15)); allC.append(C)
        perEC.append(eci); perEH.append(ehi); perEphi.append(ephi)
    R2=sum(perEH)-target  # E[sum -ln C_i] equals EH? since H row >= -ln C; actually R2 = sum E[-ln C_i]-target
    ElnC=0.0
    # compute ElnC per level exactly from allC would need per-level arrays; recompute quick storing
    perElnC=[]
    for i in range(n):
        el=0.0
        for xi in range(k):
            groups={}
            for yj in range(k):
                pref=xs[yj][:i]; arr=groups.get(pref)
                if arr is None: arr=np.zeros(7); groups[pref]=arr
                arr[xs[yj][i]]+=K[xi,yj]
            for pref,mass in groups.items():
                mm=float(mass.sum())
                if mm<=1e-15: continue
                qrow=mass/mm; C=float(np.sum(qrow*qrow)); el-=float(P[xi]*mm)*math.log(C)
        perElnC.append(el)
    R2=sum(perElnC)-target; Rphi=sum(perEphi)-target; RJ=sum(-math.log(x) for x in perEC)-target
    target_shares=[e*math.log(1/s) for e in Eai]
    rJ_levels=[-math.log(x) for x in perEC]
    drifts=[rJ_levels[i]-target_shares[i] for i in range(n)]
    pref=np.cumsum(drifts).tolist()
    # KKT check
    Wp_full=W@np.asarray(p); mask=np.ones(7**n,bool); mask[S]=False
    on_res=float(np.max(np.abs(Wp_full[S]-m))); off_slack=float(np.min(Wp_full[mask]-m)) if np.any(mask) else float('inf')
    return {"label":label,"n":n,"s":s,"m":m,"H":H,"L":L,"gap_H_minus_L":gap,"E":E,"target":target,
        "E_C_per_level":perEC,"E_a_i":Eai,"target_share_i":target_shares,"rJ_level_i":rJ_levels,"drift_i":drifts,
        "prefix_drift":pref,"min_prefix_drift":min(pref),"all_prefix_positive":bool(min(pref)>0),
        "all_drift_positive":bool(min(drifts)>0),"R_J":RJ,"R2":R2,"Rphi":Rphi,"R2_minus_RJ":R2-RJ,
        "R_J_minus_Rphi":RJ-Rphi,"E_neg_lnC":-sum(perElnC),"R_J_positive":bool(RJ>0),
        "KKT_on_residual":on_res,"KKT_off_slack":off_slack,"KKT_valid":bool(on_res<1e-8 and off_slack>-1e-8),
        "C_min":min(allC),"C_max":max(allC),"support_size":k}
def prod(*arrs):
    out=np.array([1.0])
    for a in arrs: out=np.kron(out,a)
    return out
rows=[]
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"])
pH=np.zeros(343)
for i,x in enumerate(itertools.product(range(7),repeat=3)):
    if (x[0]+2*x[1]+3*x[2])%7==0: pH[i]=1/49
rows.append(analyze(p1,1,u1,"p1 n1 u1")); rows.append(analyze(p2,2,u1,"p2 n2 u1")); rows.append(analyze(prod(p1,p1),2,u1,"p1^2 n2 u1")); rows.append(analyze(prod(p1,p1,p1),3,u1,"p1^3 n3 u1")); rows.append(analyze(prod(p1,p2),3,u1,"p1xp2 n3 u1")); rows.append(analyze(pH,3,u1,"H n3 u1"))
for n in [1,2,3]: rows.append(analyze(np.ones(7**n)/7**n,n,u1,"uniform n%d u1"%n))
rows.append(analyze(prod(p1,p1,p1,p1),4,u1,"p1^4 n4 u1")); rows.append(analyze(prod(p1,p1,p2),4,u1,"p1^2xp2 n4 u1")); rows.append(analyze(prod(p2,p2),4,u1,"p2^2 n4 u1"))
# product-factor rows
def factor_row(base,n_mult,label):
    r=dict(base); rr={k:v for k,v in r.items()}
    rr["label"]=label; rr["n"]=base["n"]*n_mult; rr["s"]=base["s"]; rr["m"]=base["m"]**n_mult; rr["H"]=base["H"]*n_mult; rr["L"]=base["L"]*n_mult
    rr["gap_H_minus_L"]=base["gap_H_minus_L"]*n_mult; rr["E"]=base["E"]*n_mult; rr["target"]=base["target"]*n_mult
    for key in ("E_C_per_level","E_a_i","target_share_i","rJ_level_i","drift_i","prefix_drift"):
        rr[key]=base[key]*n_mult if isinstance(base[key],list) else base[key]
    rr["E_C_per_level"]=base["E_C_per_level"]*n_mult; rr["E_a_i"]=base["E_a_i"]*n_mult; rr["target_share_i"]=base["target_share_i"]*n_mult
    rr["rJ_level_i"]=base["rJ_level_i"]*n_mult
    rr["R_J"]=base["R_J"]*n_mult; rr["R2"]=base["R2"]*n_mult; rr["Rphi"]=base["Rphi"]*n_mult; rr["E_neg_lnC"]=base["E_neg_lnC"]*n_mult
    rr["R2_minus_RJ"]=base["R2_minus_RJ"]*n_mult; rr["R_J_minus_Rphi"]=base["R_J_minus_Rphi"]*n_mult
    rr["R_J_positive"]=bool(rr["R_J"]>0); rr["KKT_valid"]=None
    return rr
rows.append(factor_row(next(r for r in rows if r["label"]=="H n3 u1"),2,"HxH n6 u1 (factorized)"))
# s=.6
def solve_support(S,s,n=3):
    W=Wdense(n,s); k=len(S); WS=W[np.ix_(S,S)]; M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=WS; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(7**n); p[S]=np.clip(sol[:k],0,None); return p/p.sum()
ROOT=RUNS.parents[3]; txt=(ROOT/"research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S65o=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
with open(P5/"exact_kkt_verify.json") as f: d5=json.load(f)
with open(P0/"n3_pstar_exact.json") as f: dp=json.load(f)
pstar=np.zeros(343); pstar[dp["support"]]=np.array([float(Fr(w)) for w in dp["weights"]])
with open(P0/"n2_exact.json") as f: d2=json.load(f)
for r in d2["results"]:
    if r["name"]=="n2_s_3over5":
        p20=np.zeros(49); p20[r["support"]]=np.array(r["weights_float"]); break
with open(P0/"n1_exact.json") as f: d1=json.load(f)
for r in d1["results"]:
    if abs(r["s_float"]-.6)<1e-12:
        mm=r["minimizers"][0]; p1b=np.zeros(7); p1b[mm["support"]]=np.array(mm["weights_float"]); break
for nm,S in [("S62",next(x["support"] for x in d5["n3"] if x["label"]=="S62")),("S65-search",next(x["support"] for x in d5["n3"] if x["label"]=="S65")),("S65-original",S65o)]:
    p=solve_support(S,.6); rows.append(analyze(p,3,.6,"n3 %s s=.6"%nm))
rows.append(analyze(pstar,3,.6,"n3 p* s=.6")); rows.append(analyze(pH,3,.6,"n3 H s=.6 (Hdef)")); rows.append(analyze(p20,2,.6,"n2 S20 s=.6")); rows.append(analyze(prod(p20,p20),4,.6,"n4 S20xS20 s=.6")); rows.append(analyze(p1b,1,.6,"n1 BranchA s=.6"))
# factorized adds p1^5 and S20^2 from scaling (already brute; p1^5 not yet)
rows.append(factor_row(next(r for r in rows if r["label"]=="p1 n1 u1"),5,"p1^5 n5 u1 (factorized)"))
out={"rows":rows,"min_RJ":min(rows,key=lambda r:r["R_J"]),"any_RJ_le_zero":[r["label"] for r in rows if r["R_J"]<=0],
     "min_R2":min(rows,key=lambda r:r["R2"]),"min_Rphi":min(rows,key=lambda r:r["Rphi"]),
     "all_RJ_le_R2":all(r["R_J"]<=r["R2"]+1e-10 for r in rows),
     "rows_prefix_nonpositive":[r["label"] for r in rows if not r["all_prefix_positive"]],
     "rows_individual_drift_negative":[r["label"] for r in rows if not r["all_drift_positive"]]}
with open(OUT/"rj_analysis.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("rows",len(rows),"min RJ",out["min_RJ"]["label"],out["min_RJ"]["R_J"],"any<=0",out["any_RJ_le_zero"],"all RJ<=R2",out["all_RJ_le_R2"])
print("prefix nonpositive",out["rows_prefix_nonpositive"]); print("individual negative drift",len(out["rows_individual_drift_negative"]))
for r in rows:
    print("%-25s n=%d s=%-4s EC=%s target=%.6f RJ=%.8f R2=%.8f Rphi=%.8f minpref=%.6f KKTon=%.1e off=%.2e"%(
        r["label"],r["n"],("u1" if abs(r["s"]-u1)<1e-12 else str(r["s"])),[round(x,5) for x in r["E_C_per_level"]],r["target"],r["R_J"],r["R2"],r["Rphi"],r["min_prefix_drift"],r["KKT_on_residual"],r["KKT_off_slack"]))
