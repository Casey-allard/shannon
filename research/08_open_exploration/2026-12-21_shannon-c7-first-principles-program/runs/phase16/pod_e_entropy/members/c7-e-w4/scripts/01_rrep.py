#!/usr/bin/env python3
"""Phase-16: actual E_q[Z] with Z=prod_i C_i, R_rep=-ln E Z - n Lambda ln(1/s),
R2=E[-ln Z]-target, candidate formula E Z_cand=m^-2 sum p_x p_y^2 W_xy^2."""
import json, math, itertools
import numpy as np
from fractions import Fraction as Fr
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P0=RUNS/"phase0/pod_e_entropy/members/c7-e-w4/outputs"; P5=RUNS/"phase5/pod_e_entropy/members/c7-e-w4/outputs"; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"; P7=RUNS/"phase7/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
_c={}
def Wdense(n,s):
    key=(n,s)
    if key in _c: return _c[key]
    W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    _c[key]=W; return W
def Acdense(n):
    key=('A',n)
    if key in _c: return _c[key]
    states=list(itertools.product(range(7),repeat=n)); NV=7**n; Ac=np.zeros((NV,NV),dtype=np.int8)
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=0; ok=True
            for u,v in zip(x,y):
                d=(u-v)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok: Ac[i,j]=a
    _c[key]=Ac; return Ac
def rrep(p,n,s,label):
    p=np.asarray(p,float); p=p/p.sum(); W=Wdense(n,s); Ac=Acdense(n); states=list(itertools.product(range(7),repeat=n))
    S=[i for i,v in enumerate(p) if v>1e-13]; P=p[S]; xs=[states[i] for i in S]; k=len(S)
    WS=W[np.ix_(S,S)]; m=float(P@WS@P)
    K=(P[None,:]*WS)/m
    E=float((P@(WS*Ac[np.ix_(S,S)])@P)/m)
    target=E*math.log(1/s)
    EZ=0.0; ElnZ=0.0; allC=[]; minC=1.0; maxC=0.0
    for xi in range(k):
        # path states: dict prefix -> (prob,Z,logZ)
        path={(): (float(P[xi]),1.0,0.0)}
        for i in range(n):
            groups={}
            for yj in range(k):
                pref=xs[yj][:i]; arr=groups.get(pref)
                if arr is None: arr=np.zeros(7); groups[pref]=arr
                arr[xs[yj][i]]+=K[xi,yj]
            newpath={}
            for pref,(prob,Zprod,logZ) in path.items():
                mass=groups.get(pref)
                if mass is None: continue
                mm=float(mass.sum())
                if mm<=1e-16: continue
                qrow=mass/mm
                C=float(np.sum(qrow*qrow)); allC.append(C); minC=min(minC,C); maxC=max(maxC,C)
                for sym,qq in enumerate(qrow):
                    if qq<=1e-16: continue
                    np_=pref+(sym,); prob2=prob*qq
                    newpath[np_]=(prob2,Zprod*C,logZ+math.log(C))
            path=newpath
        for pref,(prob,Zprod,logZ) in path.items():
            EZ+=prob*Zprod; ElnZ+=prob*logZ
    # candidate formula
    cand=float(np.sum((p[:,None]*p[None,:]**2)*(W**2)))/(m*m)
    R2=-ElnZ-target; Rrep=-math.log(EZ)-target; loss=ElnZ-(-math.log(EZ))
    return {"label":label,"n":n,"s":s,"m":m,"E":E,"target":target,"H_minus_L":None,
            "EZ":EZ,"E_neg_lnZ":-ElnZ,"R2":R2,"R_rep":Rrep,"Jensen_gap_R2_minus_Rrep":R2-Rrep,
            "EZ_candidate":cand,"candidate_minus_actual":cand-EZ,"identity_holds":bool(abs(cand-EZ)<1e-9),
            "C_min":minC,"C_max":maxC,"C_mean":float(np.mean(allC)),"support_size":k,
            "R_rep_positive":bool(Rrep>0),"R2_positive":bool(R2>0)}
def prod(*arrs):
    out=np.array([1.0])
    for a in arrs: out=np.kron(out,a)
    return out
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"])
pH=np.zeros(343)
for i,x in enumerate(itertools.product(range(7),repeat=3)):
    if (x[0]+2*x[1]+3*x[2])%7==0: pH[i]=1/49
rows=[]
rows.append(rrep(p1,1,u1,"p1 n1 u1")); rows.append(rrep(p2,2,u1,"p2 n2 u1")); rows.append(rrep(prod(p1,p1),2,u1,"p1^2 n2 u1")); rows.append(rrep(prod(p1,p1,p1),3,u1,"p1^3 n3 u1")); rows.append(rrep(prod(p1,p2),3,u1,"p1xp2 n3 u1")); rows.append(rrep(pH,3,u1,"H n3 u1"))
for n in [1,2,3]: rows.append(rrep(np.ones(7**n)/7**n,n,u1,"uniform n%d u1"%n))
rows.append(rrep(prod(p1,p1,p1,p1),4,u1,"p1^4 n4 u1")); rows.append(rrep(prod(p1,p1,p2),4,u1,"p1^2xp2 n4 u1")); rows.append(rrep(prod(p2,p2),4,u1,"p2^2 n4 u1"))
# HxH factorized
Hrow=next(r for r in rows if r["label"]=="H n3 u1")
rows.append({"label":"HxH n6 u1 (factorized)","n":6,"s":u1,"m":Hrow["m"]**2,"E":2*Hrow["E"],"target":2*Hrow["target"],
    "EZ":Hrow["EZ"]**2,"E_neg_lnZ":2*Hrow["E_neg_lnZ"],"R2":2*Hrow["R2"],"R_rep":2*Hrow["R_rep"],
    "Jensen_gap_R2_minus_Rrep":2*Hrow["Jensen_gap_R2_minus_Rrep"],"EZ_candidate":None,"candidate_minus_actual":None,
    "identity_holds":None,"C_min":Hrow["C_min"],"C_max":Hrow["C_max"],"C_mean":Hrow["C_mean"],"support_size":2401,
    "R_rep_positive":bool(2*Hrow["R_rep"]>0),"R2_positive":bool(2*Hrow["R2"]>0),"note":"E[Z] multiplicative, R_rep additive"})
# s=.6
def solve_support(S,s,n=3):
    W=Wdense(n,s); k=len(S); WS=W[np.ix_(S,S)]; M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=WS; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(7**n); p[S]=np.clip(sol[:k],0,None); return p/p.sum()
R=rrep
import re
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
    p=solve_support(S,.6); rows.append(R(p,3,.6,"n3 %s s=.6"%nm))
rows.append(R(pstar,3,.6,"n3 p* s=.6")); rows.append(R(pH,3,.6,"n3 H s=.6 (Hdef)")); rows.append(R(p20,2,.6,"n2 S20 s=.6")); rows.append(R(prod(p20,p20),4,.6,"n4 S20xS20 s=.6")); rows.append(R(p1b,1,.6,"n1 BranchA s=.6"))
# Kperp n4 u1
states4=list(itertools.product(range(7),repeat=4)); inds4=[i for i,x in enumerate(states4) if (x[0]+2*x[1]+3*x[2]+3*x[3])%7==0]
pK4=np.zeros(2401); pK4[inds4]=1/len(inds4); rows.append(R(pK4,4,u1,"K^perp n4 u1"))
win=rows
out={"rows":rows,"min_Rrep":min(rows,key=lambda r:r["R_rep"]),"min_R2":min(rows,key=lambda r:r["R2"] if r["R2"] is not None else 1e9),
     "negative_Rrep":[r["label"] for r in rows if r["R_rep"]<=0],"any_Rrep_le_zero":any(r["R_rep"]<=0 for r in rows),
     "identity_failures":[r["label"] for r in rows if r["identity_holds"] is False],
     "note":"actual E[Z] by nested sequential conditional enumeration; candidate formula only equals row-collision expectation, generally != E[Z]."}
with open(OUT/"rrep_table.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("rows",len(rows),"min Rrep",out["min_Rrep"]["label"],out["min_Rrep"]["R_rep"],"any<=0",out["negative_Rrep"])
print("identity failures",len(out["identity_failures"]),out["identity_failures"])
for r in rows:
    print("%-25s n=%d s=%-4s EZ=%.8f cand=%.8f diff=%+.6g Rrep=%.8f R2=%.8f gap=%.6f C[%.4f,%.4f]"%(
        r["label"],r["n"],("u1" if abs(r["s"]-u1)<1e-12 else str(r["s"])),r["EZ"],(r["EZ_candidate"] if r["EZ_candidate"] is not None else float('nan')),(r["candidate_minus_actual"] if r["candidate_minus_actual"] is not None else float('nan')),r["R_rep"],r["R2"],r["Jensen_gap_R2_minus_Rrep"],r["C_min"],r["C_max"]))
