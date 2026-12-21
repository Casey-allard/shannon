#!/usr/bin/env python3
"""Phase-19: exact prefix multipliers M_i(pi)=E[C_{i+1}C_{i+2}C_{i+3}|pi],
ratio to rho3=exp(-3 Lambda ln(1/s)-3c), c=.02708374, V=1 test; Csuf and
expected remaining product potentials; prefix distribution/count>1."""
import json, math, itertools, re, functools
import numpy as np
from fractions import Fraction as Fr
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P0=RUNS/"phase0/pod_e_entropy/members/c7-e-w4"/"outputs"; P5=RUNS/"phase5/pod_e_entropy/members/c7-e-w4"/"outputs"; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4"/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); c=.02708374; A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wdense(n,s):
    W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    return W
def direct_prefix_stats(p,n,s,label):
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
    E=float(P@(WS*Ac[np.ix_(S,S)])@P)/m; target=E*math.log(1/s); Lam=E/n
    rho3=math.exp(-3*Lam*math.log(1/s)-3*c); rho0=math.exp(-3*Lam*math.log(1/s))
    rec=[]
    for i in range(n-2):
        rec.append({"i":i+1,"weighted_mean":0.0,"min":1e9,"max":-1e9,"samples":[],"Q_mean":0.0,"Q_min":1e9,"Q_max":-1e9,"Q_samples":[]})
    for xi in range(k):
        # groups per level
        groups=[{} for _ in range(n)]
        for yj in range(k):
            for lev in range(n):
                pref=xs[yj][:lev]; arr=groups[lev].get(pref)
                if arr is None: arr=np.zeros(7); groups[lev][pref]=arr
                arr[xs[yj][lev]]+=K[xi,yj]
        # transitions/cache
        memo={}
        def get_mass(i,prefix):
            return groups[i].get(prefix)
        @functools.lru_cache(maxsize=None)
        def csuf(i,prefix):
            if i==n: return 1.0
            mass=groups[i].get(prefix)
            if mass is None: return 0.0
            mm=float(mass.sum())
            if mm<=1e-16: return 0.0
            q=mass/mm
            return sum(float(q[s])**2 * csuf(i+1,prefix+(s,)) for s in range(7) if q[s]>1e-16)
        @functools.lru_cache(maxsize=None)
        def Qcoll(i,prefix,r):
            if r<=0 or i>=n: return 1.0
            mass=groups[i].get(prefix)
            if mass is None: return 0.0
            mm=float(mass.sum())
            if mm<=1e-16: return 0.0
            q=mass/mm
            if r==1: return float(np.sum(q*q))
            return sum(float(q[s])**2 * Qcoll(i+1,prefix+(s,),r-1) for s in range(7) if q[s]>1e-16)
        @functools.lru_cache(maxsize=None)
        def F(i,prefix,r):
            if r<=0 or i>=n: return 1.0
            mass=groups[i].get(prefix)
            if mass is None: return 0.0
            mm=float(mass.sum())
            if mm<=1e-16: return 0.0
            q=mass/mm; C=float(np.sum(q*q))
            if r==1: return C
            return C*sum(float(q[s])*F(i+1,prefix+(s,),r-1) for s in range(7) if q[s]>1e-16)
        @functools.lru_cache(maxsize=None)
        def Vprod(i,prefix):
            if i>=n: return 1.0
            mass=groups[i].get(prefix)
            if mass is None: return 0.0
            mm=float(mass.sum())
            if mm<=1e-16: return 0.0
            q=mass/mm; C=float(np.sum(q*q))
            return C*sum(float(q[s])*Vprod(i+1,prefix+(s,)) for s in range(7) if q[s]>1e-16)
        states_cur={(): float(P[xi])}
        for i in range(n):
            if i<=n-3:
                for prefix,pr in states_cur.items():
                    if pr<=1e-16: continue
                    M=F(i,prefix,3); cs=csuf(i,prefix); vp=Vprod(i,prefix); Q=Qcoll(i,prefix,3)
                    r=rec[i]; r["weighted_mean"]+=pr*M
                    r["min"]=min(r["min"],M); r["max"]=max(r["max"],M)
                    r["Q_mean"]+=pr*Q; r["Q_min"]=min(r["Q_min"],Q); r["Q_max"]=max(r["Q_max"],Q); r["Q_samples"].append((Q,pr))
                    if len(r["samples"])<200000:
                        r["samples"].append((M,pr,ratio_c:=M/rho3 if rho3>0 else float('inf'),cs,vp,prefix))
            # advance
            if i==n-1: break
            nxt={}
            for prefix,pr in states_cur.items():
                if pr<=1e-16: continue
                mass=groups[i].get(prefix)
                if mass is None: continue
                mm=float(mass.sum())
                if mm<=1e-16: continue
                q=mass/mm
                for sym,qq in enumerate(q):
                    if qq<=1e-16: continue
                    nxt[prefix+(sym,)]=nxt.get(prefix+(sym,),0.0)+pr*float(qq)
            states_cur=nxt
    levels=[]
    for r in rec:
        Mvals=sorted(x[0] for x in r["samples"]); weights=[x[1] for x in sorted(r["samples"],key=lambda z:z[0])]
        # weighted quantiles
        cum=np.cumsum(weights); qs={}
        for qq in [.01,.1,.5,.9,.99]:
            idx=np.searchsorted(cum,qq*cum[-1]); qs[str(qq)]=Mvals[min(idx,len(Mvals)-1)]
        maxrec=max(r["samples"],key=lambda x:x[0]); maxrat=max(r["samples"],key=lambda x:x[2])
        exceed=[(x[0],x[1],x[2],list(x[5])) for x in r["samples"] if x[2]>1+1e-9]
        levels.append({"i":r["i"],"n_states":len(r["samples"]),"weighted_mean":r["weighted_mean"],
            "M_min":r["min"],"M_max":r["max"],"quantiles":qs,"max_ratio_c":maxrat[2],"rho3_c":rho3,"rho3_c0":rho0,
            "count_gt_rho3":len(exceed),"prob_mass_gt_rho3":sum(x[1] for x in r["samples"] if x[2]>1+1e-9),
            "top_exceed":exceed[:10],
            "Csuf_at_Mmax":maxrec[3],"Vprod_at_Mmax":maxrec[4],
            "max_M_over_Csuf":max(x[0]/x[3] if x[3]>0 else float('inf') for x in r["samples"]),
            "max_M_over_Vprod":max(x[0]/x[4] if x[4]>0 else float('inf') for x in r["samples"]),
            "Vprod_identity_max_rel_err":None,
            "Q3_mean":r["Q_mean"],"Q3_min":r["Q_min"],"Q3_max":r["Q_max"],
            "Q3_max_ratio_c":r["Q_max"]/rho3 if rho3>0 else None,
            "Q3_count_gt_rho3":sum(1 for Q,pr in r["Q_samples"] if Q/rho3>1+1e-8),
            "Q3_prob_gt_rho3":sum(pr for Q,pr in r["Q_samples"] if Q/rho3>1+1e-8) if rho3>0 else None})
    return {"label":label,"n":n,"s":s,"m":m,"E":E,"Lambda":Lam,"target":target,"rho3":rho3,"rho3_c0":rho0,
            "levels":levels,"R_full":None}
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
# n3 direct
rows.append(direct_prefix_stats(pH,3,u1,"H n3 u1"))
rows.append(direct_prefix_stats(prod(p1,p1,p1),3,u1,"p1^3 n3 u1"))
rows.append(direct_prefix_stats(prod(p1,p2),3,u1,"p1xp2 n3 u1"))
rows.append(direct_prefix_stats(np.ones(343)/343,3,u1,"uniform n3 u1"))
# s=.6 n3
def solve_support(S,s,n=3):
    W=Wdense(n,s); k=len(S); WS=W[np.ix_(S,S)]; M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=WS; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(7**n); p[S]=np.clip(sol[:k],0,None); return p/p.sum()
ROOT=RUNS.parents[3]; txt=(ROOT/"research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S65o=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
with open(P5/"exact_kkt_verify.json") as f: d5=json.load(f)
for nm,S in [("S62",next(x["support"] for x in d5["n3"] if x["label"]=="S62")),("S65-orig",S65o)]:
    p=solve_support(S,.6); rows.append(direct_prefix_stats(p,3,.6,"n3 %s s=.6"%nm))
with open(P0/"n3_pstar_exact.json") as f: dp=json.load(f)
pstar=np.zeros(343); pstar[dp["support"]]=np.array([float(Fr(w)) for w in dp["weights"]])
rows.append(direct_prefix_stats(pstar,3,.6,"n3 p* s=.6")); rows.append(direct_prefix_stats(pH,3,.6,"n3 Hdef s=.6"))
# n2 S20: 2-step analogue
with open(P0/"n2_exact.json") as f: d2=json.load(f)
for r in d2["results"]:
    if r["name"]=="n2_s_3over5":
        p20=np.zeros(49); p20[r["support"]]=np.array(r["weights_float"]); break
# direct n4 candidates
rows.append(direct_prefix_stats(prod(p1,p1,p1,p1),4,u1,"p1^4 n4 u1"))
rows.append(direct_prefix_stats(prod(p2,p2),4,u1,"p2^2 n4 u1"))
rows.append(direct_prefix_stats(prod(p20,p20),4,.6,"n4 S20^2 s=.6"))
# HxH analytic: verify H M0 constant from H row
Hrow=rows[0]; Hmin=Hrow["levels"][0]["M_min"]; Hmax=Hrow["levels"][0]["M_max"]
HxH_levels=[]
for i in range(1,5):
    HxH_levels.append({"i":i,"n_states":1,"weighted_mean":Hrow["levels"][0]["weighted_mean"],"M_min":Hmin,"M_max":Hmax,
        "quantiles":{str(q):Hrow["levels"][0]["quantiles"][str(q)] for q in [.01,.1,.5,.9,.99]},
        "max_ratio_c":Hrow["levels"][0]["max_ratio_c"],"rho3_c":Hrow["levels"][0]["rho3_c"],"rho3_c0":Hrow["levels"][0]["rho3_c0"],
        "count_gt_rho3":0,"prob_mass_gt_rho3":0.0,"top_exceed":[],"Csuf_at_Mmax":Hrow["levels"][0]["Csuf_at_Mmax"],
        "Vprod_at_Mmax":Hrow["levels"][0]["Vprod_at_Mmax"],"max_M_over_Csuf":Hrow["levels"][0]["max_M_over_Csuf"],
        "max_M_over_Vprod":Hrow["levels"][0]["max_M_over_Vprod"],
        "Q3_mean":Hrow["levels"][0]["Q3_mean"],"Q3_min":Hrow["levels"][0]["Q3_min"],"Q3_max":Hrow["levels"][0]["Q3_max"],
        "Q3_max_ratio_c":Hrow["levels"][0]["Q3_max_ratio_c"],"Q3_count_gt_rho3":0,"Q3_prob_gt_rho3":0.0,
        "note":"HxH product: each 3-window contains one H-block C1=.587847, other C=1; distribution constant"})
rows.append({"label":"HxH n6 u1 (factorized)","n":6,"s":u1,"m":theta**-6,"E":2*Hrow["E"],"Lambda":Hrow["Lambda"],
             "target":2*Hrow["target"],"rho3":Hrow["rho3"],"rho3_c0":Hrow["rho3_c0"],"levels":HxH_levels})
# p1^6 analytic: q product, C_j depends only x_j via n1 C_x
# compute n1 p1 q conditional C_x and distribution over x
xstates=list(range(7)); P1=p1; W1=np.eye(7)+u1*A; S1=[i for i,v in enumerate(P1) if v>1e-13]
p1c={}
for xi in S1:
    row=P1[None,:]*W1[xi,:]/float(P1@W1[xi,:])  # K row; sum P_y W/m; m1=w? use normalize
    row=row/row.sum(); p1c[xi]=float(np.sum(row*row))
# enumerate x in support^6 independent p1 weights (5^6=15625)
vals=[]
for tup in itertools.product(S1,repeat=6):
    pr=float(np.prod([P1[i] for i in tup]))
    Mi=[p1c[tup[i]]*p1c[tup[i+1]]*p1c[tup[i+2]] for i in range(4)]
    vals.append((pr,Mi))
levels=[]
for i in range(4):
    arr=sorted((Mi[i],pr) for pr,Mi in vals); weights=np.cumsum([w for _,w in arr]); total=weights[-1]
    wm=sum(M*w for M,w in arr)/total
    qs={str(q):arr[min(np.searchsorted(weights,q*total),len(arr)-1)][0] for q in [.01,.1,.5,.9,.99]}
    # rho using Lambda p1
    Lam=p1c and float(P1@(W1*1)@P1) # not used
    rho=math.exp(-3*0.23411318061389405*math.log(1/u1)-3*c)
    mx=max(M for M,w in arr); ratio=mx/rho
    levels.append({"i":i+1,"n_states":len(arr),"weighted_mean":wm,"M_min":arr[0][0],"M_max":mx,"quantiles":qs,
       "max_ratio_c":ratio,"rho3_c":rho,"count_gt_rho3":sum(1 for M,w in arr if M>rho*(1+1e-9)),
       "prob_mass_gt_rho3":sum(w for M,w in arr if M>rho*(1+1e-9)),"top_exceed":[],
       "Csuf_at_Mmax":None,"Vprod_at_Mmax":None,"max_M_over_Csuf":None,"max_M_over_Vprod":None,
       "Q3_mean":wm,"Q3_min":arr[0][0],"Q3_max":mx,"Q3_max_ratio_c":ratio,"Q3_count_gt_rho3":sum(1 for M,w in arr if M>rho*(1+1e-8)),"Q3_prob_gt_rho3":sum(w for M,w in arr if M>rho*(1+1e-8)),"note":"for pure p1 powers Q3=M3"})
rows.append({"label":"p1^6 n6 u1 (analytic product)","n":6,"s":u1,"m":theta**-6,"E":6*float(P1@(W1)@P1)*0 or 6*0.23411318061389405,"Lambda":0.23411318061389405,
             "target":6*0.23411318061389405*math.log(1/u1),"rho3":levels[0]["rho3_c"],"levels":levels})
out={"c":c,"rows":rows,"any_ratio_gt1_c":[ (r["label"],L["i"],L["max_ratio_c"]) for r in rows for L in r["levels"] if L["max_ratio_c"]>1+1e-8],
     "max_ratio_c":max((L["max_ratio_c"],r["label"],L["i"]) for r in rows for L in r["levels"]),
     "any_ratio_gt1_c0":max((L["max_ratio_c"] for r in rows for L in r["levels"]))}
with open(OUT/"prefix_multipliers.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("rows",len(rows),"c",c,"any ratio>1 at c",out["any_ratio_gt1_c"],"max ratio c",out["max_ratio_c"])
for r in rows:
    for L in r["levels"]:
        print("%-26s n=%d i=%d mean=%.6f min=%.6f max=%.6f maxratio=%.6f count>1=%d prob=%.4g"%(
            r["label"],r["n"],L["i"],L["weighted_mean"],L["M_min"],L["M_max"],L["max_ratio_c"],L["count_gt_rho3"],L["prob_mass_gt_rho3"]))
