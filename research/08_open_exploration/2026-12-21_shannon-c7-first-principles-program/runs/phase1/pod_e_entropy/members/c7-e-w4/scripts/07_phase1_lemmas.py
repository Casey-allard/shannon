#!/usr/bin/env python3
"""Phase-1 exact checks of simple all-n lemmas and product-stability of EOH.

Proved all-n for every KKT minimizer:
  (L1) Lambda_n <= eta_n = 1-q_x    (since E[a]<=n*Pr[X!=Y]);
  (L2) Delta_n >= -ln(q_x)/n >= eta_n/n >= Lambda_n/n  (Renyi-2 + L1).
Tensorization stability: for product laws p (length n), r (length k):
  Delta(p x r) = (n Delta(p)+k Delta(r))/(n+k),
  Lambda(p x r) = (n Lambda(p)+k Lambda(r))/(n+k),
hence EOH(c,1/2) at both factors implies it at the product.
Also tabulates product candidates p2^2, p2 x p*, p*^2 at s=3/5.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
PH0=HERE.parents[4]/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
rows=[]
with open(PH0/"n1_exact.json") as f: d1=json.load(f)
for r in d1["results"]:
    o=r["minimizers"][0]; D=o["H"]+math.log(float(F(r["m"])))
    rows.append(("n1 s=%s"%r["s"],1,D,o["Lambda"],o["qd"]))
with open(PH0/"n2_exact.json") as f: d2=json.load(f)
for o in d2["results"]:
    rows.append((o["name"],2,o["Delta"],o["Lambda_float"],o["qx_float"]))
with open(PH0/"n3_pstar_exact.json") as f: d3=json.load(f)
rows.append(("n3 p* s=3/5",3,d3["Delta"],d3["Lambda_float"],d3["qx_float"]))
with open(OUT/"n2_crystal_exact.json") as f: dc=json.load(f)
for r in dc["results"]:
    m=r["m_float"]; qx=sum(w*w for w in r["weights_float"])/m
    rows.append(("n2 crystal s=%s"%r["s"],2,r["Delta"],r["Lambda"],qx))
# S62/S65 from phase0 output
with open(PH0/"kkt_counterexample_eoh.json") as f: dk=json.load(f)
# no qx stored there; skip for linear check or approximate from qx_renyi
with open(OUT/"qx_renyi.json") as f: dqr=json.load(f)
for rr in dqr["rows"]:
    if "S62" in rr["label"] or "S65" in rr["label"]:
        rows.append((rr["label"],3,rr["Delta"],rr["Lambda"],rr["qx"]))
checks=[]
for label,n,D,L,qx in rows:
    eta=1-qx
    entry={"label":label,"n":n,"Delta":D,"Lambda":L,"q_x":qx,"eta":eta,
           "Lambda_le_eta":L<=eta+1e-12,
           "Delta_ge_Renyi":D>=-math.log(qx)/n-1e-12 if qx>0 else True,
           "Delta_ge_Lambda_over_n":D>=L/n-1e-12,
           "ratio_Delta_sqrtLambda":D/math.sqrt(L) if L>0 else None}
    checks.append(entry)
# product candidates at s=3/5
basic={"n1":(1,0.330530804066,0.229958480015),"n2":(2,0.181535178115,0.149904377086),
       "n3":(3,0.162790202898,0.129620368977)}
prods=[]
def prod(parts):
    n=sum(basic[p][0] for p in parts); D=sum(basic[p][0]*basic[p][1] for p in parts)/n; L=sum(basic[p][0]*basic[p][2] for p in parts)/n
    return {"factors":parts,"n":n,"Delta":D,"Lambda":L,"ratio":D/math.sqrt(L)}
for parts in [("n1","n1"),("n1","n2"),("n2","n2"),("n1","n1","n2"),("n2","n3"),("n3","n3")]:
    prods.append(prod(parts))
out={"all_linear_and_renyi_checks":checks,"all_pass":all(c["Lambda_le_eta"] and c["Delta_ge_Renyi"] and c["Delta_ge_Lambda_over_n"] for c in checks),
     "product_candidates_s_3over5":prods,
     "tensorization_identity":"Delta(p x r)=(n Delta(p)+k Delta(r))/(n+k), Lambda(p x r)=(n Lambda(p)+k Lambda(r))/(n+k); sqrt concavity gives EOH stability"}
with open(OUT/"phase1_lemmas.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("all simple checks pass:",out["all_pass"])
for p in prods: print(p)
