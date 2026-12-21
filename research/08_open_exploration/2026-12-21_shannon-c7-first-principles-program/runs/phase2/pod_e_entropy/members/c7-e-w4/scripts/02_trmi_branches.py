#!/usr/bin/env python3
"""TRMI(1/8) sharp-ratio scan on all exact/lab branches available from phase 0/1.

TRMI: Delta_n(s;p) >= (1/8) I_q/n with I_q/n = Lambda_n log s + (1/n) log(1/m_n).
We compute beta = Delta / (I_q/n), so TRMI(1/8) <=> beta >= 1/8.
Includes n=1 exact window points, n=2 exact branch map + crystal, n=3 refined
candidates + p*, and n=4 numeric products.  Reports the interior-window minimum,
where local branches cross 1/8 outside the window, and certified-global failures.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
PH0=HERE.parents[4]/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH1=HERE.parents[4]/"phase1"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
rows=[]
def add(scope,label,n,s,m,D,L,status):
    m=float(m); D=float(D); L=float(L)
    I_per_n=L*math.log(s)+math.log(1.0/m)/n
    beta=D/I_per_n if I_per_n>0 else None
    rows.append({"scope":scope,"label":label,"n":n,"s":s,"m":m,"Delta":D,"Lambda":L,
                 "I_over_n":I_per_n,"beta":beta,"TRMI_1_8":bool(beta is not None and beta>=0.125),
                 "status":status})
# n=1 exact
with open(PH0/"n1_exact.json") as f: d=json.load(f)
for r in d["results"]:
    o=r["minimizers"][0]; m=F(r["m"]); D=o["H"]+math.log(float(m))
    add("n1_exact", "n1 s=%s"%r["s"],1,r["s_float"],m,D,o["Lambda"],"exact global (n=1)")
# n=2 exact window points from phase0
with open(PH0/"n2_exact.json") as f: d=json.load(f)
for o in d["results"]:
    add("n2_phase0",o["name"],2,o["s_float"],F(o["m"]),o["Delta"],o["Lambda_float"],"exact KKT candidate")
# n=2 branch map (phase1 exact)
with open(PH1/"n2_branches_exact.json") as f: d=json.load(f)
for o in d["rows"]:
    add("n2_branch_map",o["s_float"],2,o["s_float"],F(o["m"]),o["Delta"],o["Lambda"],"exact strict-local KKT (phase diagram; global not certified)")
# n=2 crystal certified global
with open(PH1/"n2_crystal_exact.json") as f: d=json.load(f)
for o in d["results"]:
    add("n2_crystal",o["s_float"],2,o["s_float"],F(o["m"]),o["Delta"],o["Lambda"],"CERTIFIED GLOBAL (Stage 30 at .70-.95)")
# n=3 refined numeric
with open(PH1/"n3_refine.json") as f: d=json.load(f)
for o in d["rows"]:
    add("n3_refine",o["s"],3,o["s"],o["refined_m"],o["refined_Delta"],o["refined_Lambda"],"numeric strict-local KKT")
# n=3 p*
with open(PH0/"n3_pstar_exact.json") as f: d=json.load(f)
add("n3_pstar","n3 p* s=3/5",3,0.6,F(d["m"]),d["Delta"],d["Lambda_float"],"exact KKT; global open")
# n=3 local KKT S62/S65
with open(PH0/"kkt_counterexample_eoh.json") as f: d=json.load(f)
for nm,o in d.items():
    add("n3_local",nm,3,0.6,float(o["m_float"]),o["Delta"],o["Lambda"],"exact strict-local KKT (not global)")
# n=4 numeric
with open(PH1/"n4_deeper.json") as f: d=json.load(f)
for o in d["rows"]:
    add("n4_numeric",o["start"],4,o["s"],o["m"],o["Delta"],o["Lambda"],"numeric candidate")
# products at s=.6 (n=4,5,6)
for parts in [("n1","n2"),("n2","n2"),("n2","n3"),("n3","n3")]:
    # load basic n1,n2,n3 at .6
    pass
# save sorted by scope
for scope in ["n1_exact","n2_phase0","n2_branch_map","n2_crystal","n3_refine","n3_pstar","n3_local","n4_numeric"]:
    sub=[r for r in rows if r["scope"]==scope]
    if not sub: continue
    print("===",scope)
    for r in sorted(sub,key=lambda x:x["s"]):
        if r["beta"] is not None:
            print("  %-28s n=%d s=%.6f beta=%.6f %s"%(r["label"],r["n"],r["s"],r["beta"],"PASS" if r["TRMI_1_8"] else "FAIL"))
# summaries
inside=[r for r in rows if r["beta"] is not None and 14/25-1e-12<=r["s"]<=3/5+1e-12 and r["n"] in (1,2,3,4)]
mn=min(inside,key=lambda r:r["beta"])
print("window min beta:",mn)
fails_window=[r for r in inside if not r["TRMI_1_8"]]
print("window fails:",len(fails_window))
fails_all=[r for r in rows if r["beta"] is not None and not r["TRMI_1_8"]]
print("all fails:",[(r["label"],r["s"],round(r["beta"],5),r["status"][:40]) for r in fails_all])
out={"rows":rows,"window_min_beta":mn,"window_fails":fails_window,"all_fails":fails_all,
     "TRMI_beta_threshold":0.125}
with open(OUT/"trmi_branches.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
