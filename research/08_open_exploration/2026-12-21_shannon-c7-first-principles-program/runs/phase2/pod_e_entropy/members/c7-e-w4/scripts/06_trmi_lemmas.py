#!/usr/bin/env python3
"""TRMI(1/8) algebraic checks:
 (T1) equivalent forms: TRMI <=> 8H + 9 ln m - E_q[a] ln s >= 0
      <=> Delta >= I/(8n), I/n = Lambda ln s + (1/n) ln(1/m).
 (T2) product stability: under tensor products Delta and I/n are size-weighted
      averages (Delta=(nD1+kD2)/(n+k), I/n=(n r1+k r2)/(n+k)), so TRMI beta is
      preserved/weighted-averaged under products.
 (T3) Rényi-2 (H>=ln(1/m)-ln q_x) is insufficient: it gives n Delta >= R - ln? ...
      we tabulate the deficit n*(I/(8n) - (-ln q_x/n)) = I/8 + ln q_x.
 (T4) linear bound Delta>=Lambda/n is far below TRMI RHS.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
PH0=HERE.parents[4]/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH1=HERE.parents[4]/"phase1"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
rows=[]
def add(label,n,s,m,D,L,qx):
    if isinstance(m,str): m=F(m)
    m=float(m); D=float(D); L=float(L); qx=float(qx)
    R=math.log(1/m); I= L*math.log(s)*n + R  # I_q, n*(I/n)
    Renyi=n*D >= -math.log(qx)  # nD >= -ln qx
    deficit=(I/8.0 + math.log(qx))/n   # (I/8 - (-ln qx))/n ; positive => Renyi lower < TRMI RHS
    rows.append({"label":label,"n":n,"s":s,"Delta":D,"Lambda":L,"q_x":qx,
                 "R":R,"I":I,"I_over_n":I/n,"TRMI_RHS_I_over_8n":I/(8*n),
                 "Renyi_Delta_lower":-math.log(qx)/n,"Renyi_deficit_per_n":deficit,
                 "linear_Delta_lower":L/n,
                 "Shannon_minus_Renyi2_gap":n*D+math.log(qx),
                 "required_gap_I_over_8_plus_lnqx":I/8.0+math.log(qx),
                 "TRMI_beta":D/(I/n),"TRMI_holds":D>=I/(8*n)-1e-15})
# p* exact
with open(PH0/"n3_pstar_exact.json") as f: d=json.load(f)
add("n3 p* s=3/5",3,0.6,d["m"],d["Delta"],d["Lambda_float"],d["qx_float"])
# n=2 s=.6
with open(PH0/"n2_exact.json") as f: d=json.load(f)
for o in d["results"]:
    if o["name"]=="n2_s_3over5":
        add("n2 s=3/5",2,0.6,o["m"],o["Delta"],o["Lambda_float"],o["qx_float"])
# S62/S65
with open(PH1/"qx_renyi.json") as f: d=json.load(f)
with open(PH0/"kkt_counterexample_eoh.json") as f: dk=json.load(f)
for r in d["rows"]:
    if "S62" in r["label"]:
        add(r["label"],3,0.6,dk["S62"]["m_float"], r["Delta"], r["Lambda"], r["qx"])
    if "S65" in r["label"]:
        add(r["label"],3,0.6,dk["S65"]["m_float"], r["Delta"], r["Lambda"], r["qx"])
# n=2 crystal points: qx from phase1 outputs? recompute quick from m and weights file
with open(PH1/"n2_crystal_exact.json") as f: dc=json.load(f)
for r in dc["results"]:
    m=r["m_float"]; qx=sum(w*w for w in r["weights_float"])/m
    add("n2 crystal s=%s"%r["s"],2,r["s_float"],m,r["Delta"],r["Lambda"],qx)
# product betas at .6
betas={"n1":0.310747,"n2":0.163601,"n3":0.145288}
prod=[]
for parts in [("n2","n2"),("n2","n3"),("n3","n3")]:
    ns={"n1":1,"n2":2,"n3":3}; tot=sum(ns[p] for p in parts)
    # beta of product = weighted avg of beta_i with weights n_i? Delta weighted avg, I/n weighted avg
    b=sum(ns[p]*betas[p] for p in parts)/tot
    prod.append({"factors":parts,"beta_weighted":b})
out={"rows":rows,"products_beta_at_s=3over5":prod,
     "note":"S62/S65 qx from phase-1 qx_renyi; their m not needed for T3."}
with open(OUT/"trmi_lemmas.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
for r in rows: print(r)
print("products",prod)
