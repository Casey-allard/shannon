#!/usr/bin/env python3
"""Phase-20: finite-DAG Bellman harmonic roots for A(R_rep)/B(R_full), nonconstant
V ranges for n3 candidates, explicit TV residuals, c targets cH=.02708374 and
search n6 hyperplane-product mixtures for lower R_full/n (c=cH only)."""
import json, math, itertools, time
import numpy as np
from fractions import Fraction as Fr
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P0=RUNS/"phase0/pod_e_entropy/members/c7-e-w4/outputs"; P5=RUNS/"phase5/pod_e_entropy/members/c7-e-w4/outputs"; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"; P19=RUNS/"phase19/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); cH=.02708374; A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def apply_op(p,n,s):
    x=np.asarray(p,float).reshape((7,)*n); W1=np.eye(7)+s*A
    for ax in range(n): x=np.moveaxis(np.tensordot(W1,x,axes=([1],[ax])),0,ax)
    return x.ravel()
known={
 "H n3 u1":(3,3*0.25474932103706677*0+0.45003704700571734,0.08125121108865319,0.08125121108865319),
 "Hdef s=.6":(3,0.46231145838039384,0.16662105735405813,0.16662105735405813),
 "HxH n6 u1":(6,0.900074094011435,0.16250242217735533,0.16250242217735533),
 "p1 n1 u1":(1,0.13786050,0.2049999034,0.2049999034),
 "p2 n2 u1":(2,0.22851885825987991,0.26091467561281056,0.25355816),
 "p1^2 n2 u1":(2,0.275720997,0.40999981,0.40999981),
 "p1^3 n3 u1":(3,0.4135814927383569,0.6149997102,0.6149997102),
 "p1xp2 n3 u1":(3,0.36637935583933234,0.4659145790128112,0.45855807),
 "uniform n3 u1":(3,0.9293091786581115,2.110798232354851,2.110798232354851),
 "S62 s=.6":(3,0.257818507748202,0.24157123059856112,0.23303594),
 "S65-orig s=.6":(3,0.2684875584628405,0.25948500164215366,0.25151389),
 "p* s=.6":(3,0.19864021750662536,0.23834819081119368,0.22822529),
 "S20 s=.6":(2,0.15314999385991862,0.21028498184529315,0.20374654),
 "p2^2 n4 u1":(4,0.4570377165197591,0.5218293512256216,0.50711632),
 "p1^2xp2 n4 u1":(4,0.5042398534187843,0.6709144824128116,0.66355797),
 "S20xS20 s=.6":(4,0.30629998771983785,0.42056996369058747,0.40749308),
 "p1^4 n4 u1":(4,0.5514419903178096,0.8199996136000023,0.8199996136000023),
 "nonproduct_mix_H_H2 n6":(6,1.206808258268987,0.403201620267,None),
}
rows=[]
for lab,(n,target,Rfull,Rrep) in known.items():
    row={"label":lab,"n":n,"target":target,"R_full":Rfull,"R_rep":Rrep,"c_Rfull":Rfull/n}
    row["rootB_cH"]=math.exp(n*cH-Rfull) if Rfull is not None else None
    row["rootA_cH"]=math.exp(n*cH-Rrep) if Rrep is not None else None
    rows.append(row)
# nonconstant V ranges for n3 (A from phase19 M0; B from C_x)
with open(P19/"prefix_multipliers.json") as f: d19=json.load(f)
# candidate p loaders for B C_x
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"])
pH=np.zeros(343)
for i,x in enumerate(itertools.product(range(7),repeat=3)):
    if (x[0]+2*x[1]+3*x[2])%7==0: pH[i]=1/49
def prod(*arrs):
    out=np.array([1.0])
    for a in arrs: out=np.kron(out,a)
    return out
def solve_support(S,s,n=3):
    W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    k=len(S); WS=W[np.ix_(S,S)]; M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=WS; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(7**n); p[S]=np.clip(sol[:k],0,None); return p/p.sum()
import re
ROOT=RUNS.parents[3]; txt=(ROOT/"research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S65o=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
with open(P5/"exact_kkt_verify.json") as f: d5=json.load(f)
with open(P0/"n3_pstar_exact.json") as f: dp=json.load(f)
pstar=np.zeros(343); pstar[dp["support"]]=np.array([float(Fr(w)) for w in dp["weights"]])
p_dict={"H u1":pH,"p1^3":prod(p1,p1,p1),"p1xp2":prod(p1,p2),"uniform n3":np.ones(343)/343,
        "S62 s=.6":solve_support(next(x["support"] for x in d5["n3"] if x["label"]=="S62"),.6),
        "S65orig s=.6":solve_support(S65o,.6),"p* s=.6":pstar,"Hdef s=.6":pH}
def Cx_stats(p,n,s):
    p=np.asarray(p,float); W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    S=np.where(p>1e-13)[0]; P=p[S]; WS=W[np.ix_(S,S)]; m=float(P@WS@P); K=(P[None,:]*WS)/m
    Cx=np.sum(K*K,axis=1)
    return {"Cx_min":float(Cx.min()),"Cx_max":float(Cx.max()),"Cx_mean":float(P@Cx),"Cx_weighted_mean":float(P@Cx)}
vrows=[]
for lab,p in p_dict.items():
    s=.6 if "s=.6" in lab else u1; n=3
    # A M0 distribution from prefix JSON
    kmap={"H u1":"H n3 u1","p1^3":"p1^3 n3 u1","p1xp2":"p1xp2 n3 u1","uniform n3":"uniform n3 u1","S62 s=.6":"n3 S62 s=.6","S65orig s=.6":"n3 S65-orig s=.6","p* s=.6":"n3 p* s=.6","Hdef s=.6":"n3 Hdef s=.6"}
    key=kmap.get(lab)
    row={"label":lab,"n":3}
    if key:
        rr=next(r for r in d19["rows"] if r["label"]==key); L=rr["levels"][0]
        rho=L["rho3_c"]; rho = math.exp(-rr["target"]-3*cH) # consistent
        row.update({"VA_min":L["M_min"]/rho,"VA_max":L["M_max"]/rho,"VA_weighted_mean":L["weighted_mean"]/rho,
                    "QA_min":L["Q3_min"]/rho,"QA_max":L["Q3_max"]/rho,"QA_weighted_mean":L["Q3_mean"]/rho})
    cx=Cx_stats(p,3,s); rho=math.exp(- (known.get(key if key else "",(None,None))[1] if False else 0)) if False else None
    # compute rho and root consistent from R_full row
    labmap={"H u1":"H n3 u1","Hdef s=.6":"Hdef s=.6","p* s=.6":"p* s=.6","S62 s=.6":"S62 s=.6","p1^3":"p1^3 n3 u1","p1xp2":"p1xp2 n3 u1","uniform n3":"uniform n3 u1"}
    # Hdef row label in known is "Hdef s=.6"; S65orig map
    lookup={"H u1":"H n3 u1","Hdef s=.6":"Hdef s=.6","p* s=.6":"p* s=.6","S62 s=.6":"S62 s=.6","p1^3":"p1^3 n3 u1","p1xp2":"p1xp2 n3 u1","uniform n3":"uniform n3 u1","S65orig s=.6":"S65-orig s=.6"}
    kk=lookup.get(lab)
    if kk and kk in known:
        n_,target,Rfull,Rrep=known[kk]; rho=math.exp(-(target+3*cH))
        row.update({"VB_min":cx["Cx_min"]/rho,"VB_max":cx["Cx_max"]/rho,"VB_weighted_mean":cx["Cx_weighted_mean"]/rho,
                    "rootB":math.exp(3*cH-Rfull)})
    vrows.append(row)
# search n6 mixture lambda for H,H2 pair
def hyperplane_uniform(normal,n):
    st=list(itertools.product(range(7),repeat=n)); v=np.zeros(7**n)
    for i,x in enumerate(st):
        if sum(a*b for a,b in zip(normal,x))%7==0: v[i]=1.0
    return v/v.sum()
HH=prod(hyperplane_uniform([1,2,3],3),hyperplane_uniform([1,2,3],3))
H2H2=prod(hyperplane_uniform([1,2,4],3),hyperplane_uniform([1,2,4],3))
def Rfull_of(p):
    p=np.asarray(p,float); p=p/p.sum(); m=float(p@apply_op(p,6,u1)); Cf=float(p@apply_op(p*p,6,u1*u1))/(m*m)
    h=1e-6; mp=float(p@apply_op(p,6,u1+h)); mm=float(p@apply_op(p,6,u1-h)); E=u1*(mp-mm)/(2*h)/m
    tar=E*math.log(1/u1); return -math.log(Cf)-tar,Cf,E,tar
search=[]
for lam in [0.0,.1,.2,.3,.4,.5,.6,.7,.75,.78,.8,.82,.85,.9,1.0]:
    p=(1-lam)*HH+lam*H2H2; Rf,Cf,E,tar=Rfull_of(p); search.append({"lambda":lam,"R_full":Rf,"R_full_per_n":Rf/6,"c":Rf/6})
out={"cH":cH,"rows":rows,"v_rows":vrows,"mixture_search":search,
     "min_mixture_search":min(search,key=lambda x:x["c"]),"min_Rfull_n_known":min(rows,key=lambda r:r["c_Rfull"]),
     "roots_gt1_cH":[ (r["label"],r["rootB_cH"]) for r in rows if r["rootB_cH"] and r["rootB_cH"]>1+1e-8]}
with open(OUT/"bellman_roots.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("cH",cH,"min cap known",out["min_Rfull_n_known"])
print("root>1 at cH",out["roots_gt1_cH"])
print("mixture search min",out["min_mixture_search"])
for r in rows: print("%-25s n=%d Rfull=%.8f Rrep=%s c=%.8f rootB_cH=%.8f rootA_cH=%s"%(r["label"],r["n"],r["R_full"],("%.8f"%r["R_rep"] if r["R_rep"] else "NA"),r["c_Rfull"],r["rootB_cH"],("%.8f"%r["rootA_cH"] if r["rootA_cH"] else "NA")))
print("vrows")
for r in vrows: print(r["label"],{k:round(v,5) if isinstance(v,float) else v for k,v in r.items() if k!="label"})
