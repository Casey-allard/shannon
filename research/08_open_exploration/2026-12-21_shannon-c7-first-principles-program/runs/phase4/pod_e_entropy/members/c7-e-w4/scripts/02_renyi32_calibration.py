#!/usr/bin/env python3
"""RENYI(3/2) test: D_{3/2}=2 log(p^T W_{s^{3/2}}^{tensor n}p / m^{3/2}),
ratio=8 n Delta/D_{3/2} (RENYI(3/2) <=> ratio>=1; stronger than TRMI(1/8)).
Points: n=1 exact, n=2 exact phase0 + exact branches S16/S20 + certified crystal,
n=3 p*, n=3 refined candidates (solved from saved supports), n=3 S62/S65,
n=4 p2xtensor2 product.  Numeric unless marked exact weights.
"""
import json, math, itertools, re
from fractions import Fraction as F
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
PH0=RUNS/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH1=RUNS/"phase1"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
N=7; A=np.zeros((N,N))
for i in range(N): A[i,(i+1)%N]=1; A[i,(i-1)%N]=1
def applyW(p,s,n):
    x=np.asarray(p,float).reshape((N,)*n); W=np.eye(N)+s*A
    for ax in range(n): x=np.moveaxis(np.tensordot(W,x,axes=([1],[ax])),0,ax)
    return x.ravel()
rows=[]
def add(label,n,s,p,status):
    p=np.asarray(p,float); p=p/p.sum()
    m=float(p@applyW(p,s,n)); H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    Delta=(H+math.log(m))/n; r=s**1.5; fr=float(p@applyW(p,r,n))
    D=2.0*math.log(fr/(m**1.5)); ratio=8*n*Delta/D if D>0 else None
    rows.append({"label":label,"n":n,"s":s,"m":m,"Delta":Delta,"D_32":D,"ratio_8nDelta_over_D":ratio,
                 "RENYI32_pass":bool(ratio is not None and ratio>=1.0),"status":status})
    print("%-30s n=%d s=%.4f ratio=%s %s"%(label,n,s,"%.6f"%ratio if ratio else None,"PASS" if ratio and ratio>=1 else "FAIL"))
def kkt_from_support(S,s,n):
    S=list(S); k=len(S)
    def Wv(v):
        x=np.zeros(N**n); x[S]=v; return applyW(x,s,n)[S]
    M=np.column_stack([Wv(np.eye(k)[j]) for j in range(k)])
    Aa=np.zeros((k+1,k+1)); b=np.zeros(k+1); Aa[:k,:k]=M; Aa[:k,k]=-1; Aa[k,:k]=1; b[k]=1
    sol=np.linalg.solve(Aa,b); p=np.zeros(N**n); p[S]=sol[:k]
    return p
# n=1 exact
with open(PH0/"n1_exact.json") as f: d=json.load(f)
for r in d["results"]:
    o=r["minimizers"][0]; p=np.zeros(7); p[o["support"]]=o["weights_float"]
    add("n1 s=%s"%r["s"],1,r["s_float"],p,"exact global")
# n=2 phase0 exact
with open(PH0/"n2_exact.json") as f: d=json.load(f)
for o in d["results"]:
    p=np.zeros(49)
    for idx,w in zip(o["support"],o["weights_float"]): p[idx]=w
    add(o["name"],2,o["s_float"],p,"exact KKT candidate")
# n=2 exact branch map (phase1)
with open(PH1/"n2_branches_exact.json") as f: d=json.load(f)
for o in d["rows"]:
    s=o["s_float"]; p=kkt_from_support(o["support"],s,2)
    add("n2 branch s=%.2f"%s,2,s,p,"exact strict-local KKT")
# n=2 crystal certified global
with open(PH1/"n2_crystal_exact.json") as f: d=json.load(f)
for o in d["results"]:
    S=o["support"]; p=np.zeros(49)
    # reconstruct KKT at s
    p=kkt_from_support(S,o["s_float"],2)
    add("n2 crystal s=%.2f"%o["s_float"],2,o["s_float"],p,"CERTIFIED GLOBAL")
# n=3 p*
with open(PH0/"n3_pstar_exact.json") as f: d=json.load(f)
p=np.zeros(343)
for idx,w in zip(d["support"],d["weights"]): p[idx]=float(F(w))
add("n3 p* s=3/5",3,.6,p,"exact KKT candidate; global open")
# n=3 refined candidates from saved supports
with open(PH1/"n3_refine.json") as f: d=json.load(f)
for o in d["rows"]:
    if "refined_support" in o:
        s=o["s"]; p=kkt_from_support(o["refined_support"],s,3)
        add("n3 refined s=%.2f"%s,3,s,p,"numeric strict-local KKT")
# n=3 S62/S65 recompute from exact supports in W6_C1
ROOT=RUNS.parents[3]
txt=(ROOT/'research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md').read_text()
S62=json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
S65=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
for nm,S in [("S62",S62),("S65",S65)]:
    p=kkt_from_support(S,.6,3); add("n3 local KKT %s"%nm,3,.6,p,"exact strict-local KKT")
# n=4 p2 tensor p2
with open(PH0/"n2_exact.json") as f: d=json.load(f)
for o in d["results"]:
    if o["name"]=="n2_s_3over5":
        p2=np.zeros(49)
        for idx,w in zip(o["support"],o["weights_float"]): p2[idx]=w
p4=np.kron(p2,p2); add("n4 p2 tensor p2",4,.6,p4,"numeric product candidate")
out={"rows":rows,"note":"RENYI(3/2): 8 n Delta >= D_{3/2}; D_{3/2}=2 ln(p^T W_{s^{3/2}}^{tensor n}p/m^{3/2})."}
with open(OUT/"renyi32_calibration.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
fails=[r for r in rows if not r["RENYI32_pass"]]
print("FAILS:",[(r["label"],r["s"],r["ratio_8nDelta_over_D"]) for r in fails])
