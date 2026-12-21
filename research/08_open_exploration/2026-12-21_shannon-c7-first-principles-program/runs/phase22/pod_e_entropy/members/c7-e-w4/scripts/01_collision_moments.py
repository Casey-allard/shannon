#!/usr/bin/env python3
"""Phase-22: sequential collision moments E C_i, E C_i^2, Var, Cov, E[(1-C)^k],
R_J and truncated series lower bounds (R_J mean series vs R2 moment series)."""
import json, math, itertools, re, time
import numpy as np
from fractions import Fraction as Fr
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P0=RUNS/"phase0/pod_e_entropy/members/c7-e-w4/outputs"; P5=RUNS/"phase5/pod_e_entropy/members/c7-e-w4/outputs"; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
KMAX=10
def Wdense(n,s):
    W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    return W
def moments(p,n,s,label):
    p=np.asarray(p,float); p/=p.sum(); states=list(itertools.product(range(7),repeat=n)); NV=7**n
    W=Wdense(n,s); Ac=np.zeros((NV,NV),dtype=np.int8)
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=0; ok=True
            for u,v in zip(x,y):
                d=(u-v)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok: Ac[i,j]=a
    S=[i for i,v in enumerate(p) if v>1e-13]; P=p[S]; xs=[states[i] for i in S]; k=len(S)
    WS=W[np.ix_(S,S)]; m=float(P@WS@P); K=(P[None,:]*WS)/m
    E=float(P@(WS*Ac[np.ix_(S,S)])@P)/m; target=E*math.log(1/s)
    mean=np.zeros(n); second=np.zeros(n); yk=np.zeros((KMAX,n)); cross=np.zeros((n,n))
    for xi in range(k):
        groups=[{} for _ in range(n)]
        for yj in range(k):
            for lev in range(n):
                pref=xs[yj][:lev]; arr=groups[lev].get(pref)
                if arr is None: arr=np.zeros(7); groups[lev][pref]=arr
                arr[xs[yj][lev]]+=K[xi,yj]
        # state map prefix -> (prob, hist list)
        path={(): (float(P[xi]),[])}
        for i in range(n):
            new={}
            for pref,(prob,hist) in path.items():
                if prob<=1e-16: continue
                mass=groups[i].get(pref)
                if mass is None: continue
                mm=float(mass.sum())
                if mm<=1e-16: continue
                q=mass/mm; C=float(np.sum(q*q))
                mean[i]+=prob*C; second[i]+=prob*C*C
                for kk in range(1,KMAX+1): yk[kk-1,i]+=prob*(1-C)**kk
                for j in range(i): cross[j,i]+=prob*hist[j]*C
                for sym,qq in enumerate(q):
                    if qq<=1e-16: continue
                    new[pref+(sym,)]=(prob*float(qq),hist+[C])
            path=new
    for i in range(n):
        cross[i,i]=second[i]
        for j in range(i): cross[i,j]=cross[j,i]
    cov=cross-np.outer(mean,mean)
    mu=1-mean
    R_J=float(np.sum(-np.log(mean))-target); R2=float(np.sum(yk.sum(axis=1)/np.arange(1,KMAX+1))-target)
    seriesRJ=np.array([np.sum(np.array([mu[i]**k for k in range(1,K+1)])/np.arange(1,K+1))-target for K in [0]]) if False else None
    sb=[]
    for K in range(1,KMAX+1):
        rj=float(np.sum([mu[i]**k/k for i in range(n) for k in range(1,K+1)])-target)
        r2=float(np.sum([yk[k-1,i]/k for i in range(n) for k in range(1,K+1)])-target)
        sb.append({"K":K,"RJ_series_lower":rj,"R2_moment_lower":r2})
    kminRJ=next((x["K"] for x in sb if x["RJ_series_lower"]>0),None)
    kminR2=next((x["K"] for x in sb if x["R2_moment_lower"]>0),None)
    return {"label":label,"n":n,"s":s,"target":target,"R_J":R_J,"R2_from_moments":R2,
            "E_C":[float(x) for x in mean],"E_C2":[float(x) for x in second],"Var_C":[float(x) for x in np.diag(cov)],
            "Cov":cov.tolist(),"E_y_k":[[float(yk[k,i]) for i in range(n)] for k in range(KMAX)],
            "series_bounds":sb,"kmin_RJ":kminRJ,"kmin_R2":kminR2}
def prod(*arrs):
    out=np.array([1.0])
    for a in arrs: out=np.kron(out,a)
    return out
rows=[]
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"]); pH=np.zeros(343)
for i,x in enumerate(itertools.product(range(7),repeat=3)):
    if (x[0]+2*x[1]+3*x[2])%7==0: pH[i]=1/49
rows.append(moments(p1,1,u1,"p1 n1 u1")); rows.append(moments(p2,2,u1,"p2 n2 u1"))
rows.append(moments(prod(p1,p1,p1),3,u1,"p1^3 n3 u1")); rows.append(moments(prod(p1,p2),3,u1,"p1xp2 n3 u1")); rows.append(moments(pH,3,u1,"H n3 u1")); rows.append(moments(np.ones(343)/343,3,u1,"uniform n3 u1"))
# s=.6 n3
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
rows.append(moments(solve_support(next(x["support"] for x in d5["n3"] if x["label"]=="S62"),.6),3,.6,"S62 s=.6"))
rows.append(moments(solve_support(S65o,.6),3,.6,"S65-orig s=.6"))
rows.append(moments(pstar,3,.6,"p* s=.6")); rows.append(moments(pH,3,.6,"Hdef s=.6")); rows.append(moments(p20,2,.6,"S20 s=.6"))
# n4 products
rows.append(moments(prod(p2,p2),4,u1,"p2^2 n4 u1")); rows.append(moments(prod(p20,p20),4,.6,"S20^2 n4 s=.6")); rows.append(moments(prod(p1,p1,p1,p1),4,u1,"p1^4 n4 u1"))
# analytic HxH and p1^6 moments: deterministic/independent factors
# H C=[.587847,1,1] constant across x -> C sequence repeated deterministic
Hrow=next(r for r in rows if r["label"]=="H n3 u1")
EC=Hrow["E_C"]; EC=EC+EC; n=6
mean=np.array(EC); second=mean*mean; cov=np.zeros((6,6)); mu=1-mean
yk=np.array([[ (1-mean[i])**k for i in range(6)] for k in range(1,KMAX+1)])
target=2*Hrow["target"]; R_J=float(np.sum(-np.log(mean))-target)
sb=[]
for K in range(1,KMAX+1):
    rj=float(np.sum([mu[i]**k/k for i in range(6) for k in range(1,K+1)])-target)
    r2=float(np.sum([yk[k-1,i]/k for i in range(6) for k in range(1,K+1)])-target)
    sb.append({"K":K,"RJ_series_lower":rj,"R2_moment_lower":r2})
rows.append({"label":"HxH n6 u1 (analytic)","n":6,"s":u1,"target":target,"R_J":R_J,"R2_from_moments":R_J,
  "E_C":[float(x) for x in mean],"E_C2":[float(x) for x in second],"Var_C":[0.0]*6,"Cov":cov.tolist(),"E_y_k":[[float(yk[k,i]) for i in range(6)] for k in range(KMAX)],
  "series_bounds":sb,"kmin_RJ":next((x["K"] for x in sb if x["RJ_series_lower"]>0),None),"kmin_R2":next((x["K"] for x in sb if x["R2_moment_lower"]>0),None)})
# p1^6 analytic: iid C distribution from p1 n1; derive C_x values
W1=np.eye(7)+u1*A; S1=[i for i,v in enumerate(p1) if v>1e-14]; m=float(p1@W1@p1); Cx=[]
for xi in S1:
    row=p1*W1[xi,:]/m; row=row/row.sum(); Cx.append(float(np.sum(row*row)))
# moments per level from distribution Cx with weights p1[S1]
mean_c=float(np.sum(p1[S1]*np.array(Cx))); second_c=float(np.sum(p1[S1]*np.array(Cx)**2)); var_c=second_c-mean_c**2
# E[(1-C)^k] from distribution
yk1=[float(np.sum(p1[S1]*(1-np.array(Cx))**k)) for k in range(1,KMAX+1)]
mean=np.array([mean_c]*6); second=np.array([second_c]*6); cov=np.zeros((6,6)); # independent across coords => zero covariance
mu=1-mean; target=6*0.23411318061389405*math.log(1/u1); R_J=6*(-math.log(mean_c))-target
sb=[]
for K in range(1,KMAX+1):
    rj=float(np.sum([mu[i]**k/k for i in range(6) for k in range(1,K+1)])-target)
    r2=float(np.sum([yk1[k-1]/k for i in range(6) for k in range(1,K+1)])-target)
    sb.append({"K":K,"RJ_series_lower":rj,"R2_moment_lower":r2})
rows.append({"label":"p1^6 n6 u1 (analytic)","n":6,"s":u1,"target":target,"R_J":R_J,"R2_from_moments":R_J,
  "E_C":[float(x) for x in mean],"E_C2":[float(x) for x in second],"Var_C":[float(var_c)]*6,"Cov":cov.tolist(),
  "E_y_k":[[float(yk1[k]) for _ in range(6)] for k in range(KMAX)],"series_bounds":sb,
  "kmin_RJ":next((x["K"] for x in sb if x["RJ_series_lower"]>0),None),"kmin_R2":next((x["K"] for x in sb if x["R2_moment_lower"]>0),None)})
out={"KMAX":KMAX,"rows":rows,"min_RJ":min(rows,key=lambda r:r["R_J"]),
     "any_RJ_le_zero":[r["label"] for r in rows if r["R_J"]<=0],
     "linear_RJ_bound_negative":[r["label"] for r in rows if r["series_bounds"][0]["RJ_series_lower"]<=0],
     "K2_RJ_bound_negative":[r["label"] for r in rows if r["series_bounds"][1]["RJ_series_lower"]<=0],
     "kmin_RJ_max":max(r["kmin_RJ"] or 99 for r in rows),"kmin_R2_max":max(r["kmin_R2"] or 99 for r in rows)}
with open(OUT/"collision_moments.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("rows",len(rows),"min RJ",out["min_RJ"]["label"],out["min_RJ"]["R_J"])
print("linear RJ neg",out["linear_RJ_bound_negative"]); print("K2 RJ neg",out["K2_RJ_bound_negative"]); print("kmin max",out["kmin_RJ_max"],out["kmin_R2_max"])
for r in rows:
    sb=r["series_bounds"]
    print("%-22s n=%d EC=%s VarC=%s Covnon0=%s RJ=%.8f K1=%.6f K2=%.6f kmin=%s R2mom=%.8f"%(r["label"],r["n"],[round(x,5) for x in r["E_C"]],[round(x,5) for x in r["Var_C"]],
      [(i,j,round(r["Cov"][i][j],6)) for i in range(r["n"]) for j in range(i+1,r["n"]) if abs(r["Cov"][i][j])>1e-10],r["R_J"],sb[0]["RJ_series_lower"],sb[1]["RJ_series_lower"],r["kmin_RJ"],r["R2_from_moments"]))
