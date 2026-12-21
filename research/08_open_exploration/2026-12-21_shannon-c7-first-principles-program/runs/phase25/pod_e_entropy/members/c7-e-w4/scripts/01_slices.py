#!/usr/bin/env python3
"""Phase-25: first-coordinate slices p_a, face membership/energy/slack at u1,
slice R_J/R2/B2 and slicing decomposition residuals for known candidates."""
import json, math, itertools, re
import numpy as np
from fractions import Fraction as Fr
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P0=RUNS/"phase0/pod_e_entropy/members/c7-e-w4/outputs"; P5=RUNS/"phase5/pod_e_entropy/members/c7-e-w4/outputs"; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wdense(n,s):
    W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    return W
def apply_op_slice(p,n,s):
    x=np.asarray(p,float).reshape((7,)*n); W1=np.eye(7)+s*A
    for ax in range(n): x=np.moveaxis(np.tensordot(W1,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def chain_metrics(p,n,s):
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
    EC=[]; ElnC=0.0; eai=[]
    for i in range(n):
        val=0.0
        for a in range(k):
            for b in range(k):
                d=(xs[a][i]-xs[b][i])%N
                if d in (1,6): val+=P[a]*P[b]*WS[a,b]/m
        eai.append(val)
    for i in range(n):
        e=0.0; el=0.0
        for xi in range(k):
            groups={}
            for yj in range(k):
                pref=xs[yj][:i]; arr=groups.get(pref)
                if arr is None: arr=np.zeros(7); groups[pref]=arr
                arr[xs[yj][i]]+=K[xi,yj]
            for pref,mass in groups.items():
                mm=float(mass.sum())
                if mm<=1e-15: continue
                q=mass/mm; C=float(np.sum(q*q)); prob=float(P[xi]*mm)
                e+=prob*C; el-=prob*math.log(C)
        EC.append(e); ElnC+=el
    z=[1-x for x in EC]; B2=sum(zi+zi*zi/2 for zi in z)-target
    R_J=sum(-math.log(x) for x in EC)-target; R2=ElnC-target
    return {"m":m,"E":E,"target":target,"E_C":EC,"E_a_i":eai,"B2":B2,"R_J":R_J,"R2":R2,"support_size":k}
def analyze_slices(p,n,s,label,do_slice_chain=True):
    p=np.asarray(p,float); p/=p.sum(); chunk=7**(n-1) if n>=1 else 1
    use_dense=(2<=n<=3)
    Wn1=Wdense(n-1,s) if use_dense else None; mref=theta**(-(n-1))
    out=[]; wsum=0.0; w_rj=0.0; w_r2=0.0; w_b2=0.0
    for a in range(7):
        sl=p[a*chunk:(a+1)*chunk].copy(); w=float(sl.sum())
        if w<=1e-13: continue
        ps=sl/w; nsm=n-1
        if n>=2:
            if use_dense:
                e=float(ps@Wn1@ps); Wp=Wn1@ps; comp=float(np.max(np.abs(Wp-mref)))
            else:
                Wp=apply_op_slice(ps,n-1,s); e=float(ps@Wp); comp=float(np.max(np.abs(Wp-mref)))
        else:
            e=1.0; comp=0.0
        rec={"a":a,"weight":w,"support_size":int((ps>1e-13).sum()),"energy":e,"target_theta_minus":mref,
             "energy_minus_theta":e-mref,"max_residual_Wp_minus_ref":comp,"is_face_u1":bool(abs(e-mref)<1e-7 and comp<1e-7)}
        if do_slice_chain and nsm>=1 and nsm<=3:
            mm=chain_metrics(ps,nsm,s)
            rec.update({"R_J":mm["R_J"],"R2":mm["R2"],"B2":mm["B2"],"E_C":mm["E_C"],"target":mm["target"]})
            w_rj+=w*mm["R_J"]; w_r2+=w*mm["R2"]; w_b2+=w*mm["B2"]
        wsum+=w; out.append(rec)
    total=None
    if n>=2 and n<=3:
        tm=chain_metrics(p,n,s); E1=tm["E_a_i"][0]; EC1=tm["E_C"][0]
        firstRJ=-math.log(EC1)-E1*math.log(1/s)
        # weighted slice target total
        wt=sum(r["weight"]*r.get("target",0.0) for r in out)
        total={"R_J":tm["R_J"],"R2":tm["R2"],"B2":tm["B2"],"E":tm["E"],"target":tm["target"],"E_a_i":tm["E_a_i"],"E_C":tm["E_C"],
               "weighted_slice_RJ":w_rj,"weighted_slice_R2":w_r2,"weighted_slice_B2":w_b2,
               "first_level_RJ":firstRJ,"naive_induction_gap":tm["R_J"]-(firstRJ+w_rj),
               "no_first_gap":tm["R_J"]-w_rj,"weighted_slice_target":wt,
               "target_residual":tm["target"]-(E1*math.log(1/s)+wt)}
    return {"label":label,"n":n,"s":s,"slices":out,"weight_sum":wsum,"total":total,"n_slices":len(out)}
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"])
def prod(*arrs):
    out=np.array([1.0])
    for a in arrs: out=np.kron(out,a)
    return out
pH=np.zeros(343)
for i,x in enumerate(itertools.product(range(7),repeat=3)):
    if (x[0]+2*x[1]+3*x[2])%7==0: pH[i]=1/49
rows=[]
rows.append(analyze_slices(p2,2,u1,"p2 n2 u1"))
rows.append(analyze_slices(prod(p1,p1),2,u1,"p1^2 n2 u1"))
rows.append(analyze_slices(prod(p1,p1,p1),3,u1,"p1^3 n3 u1"))
rows.append(analyze_slices(prod(p1,p2),3,u1,"p1xp2 n3 u1"))
rows.append(analyze_slices(pH,3,u1,"H n3 u1"))
rows.append(analyze_slices(np.ones(343)/343,3,u1,"uniform n3 u1"))
rows.append(analyze_slices(prod(pH,pH),6,u1,"HxH n6 u1",do_slice_chain=False))
# s=.6 candidates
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
for nm,p in [("S62",solve_support(next(x["support"] for x in d5["n3"] if x["label"]=="S62"),.6)),("S65orig",solve_support(S65o,.6)),("p*",pstar),("Hdef",pH),("S20",p20)]:
    rows.append(analyze_slices(p,3 if nm!="S20" else 2,.6,"%s s=.6"%nm))
out={"rows":rows,"note":"u1 face membership test energy=theta^{-(n-1)} and Wp residual; s=.6 slices compared to same reference only (not face); numeric."}
with open(OUT/"slices.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
for r in rows:
    print("\n==",r["label"],"n",r["n"],"s",r["s"],"n_slices",r["n_slices"],"wsum",r["weight_sum"])
    for sl in r["slices"][:8]:
        print(" a",sl["a"],"w",round(sl["weight"],5),"supp",sl["support_size"],"energy",round(sl["energy"],6),"ref",round(sl["target_theta_minus"],6),"res",round(sl["max_residual_Wp_minus_ref"],4),"face",sl["is_face_u1"],"RJ",round(sl.get("R_J",float("nan")),5))
    if r["total"]: print(" total RJ",r["total"]["R_J"],"weighted slice RJ",r["total"]["weighted_slice_RJ"],"first RJ",r["total"]["first_level_RJ"],"naive gap",r["total"]["naive_induction_gap"],"target resid",r["total"]["target_residual"])
