#!/usr/bin/env python3
"""Phase-7 task 3: known global-candidate entropy H/n and Delta table; test
H>=(2/3)n ln7 and Delta>=delta0=(2/3)ln7-ln theta=.0980115451 on all known
window candidates and outside-window crystals (which fail).  Also include
n=3 hyperplane H (exact u1 global minimizer) and direct-sum n=6.
"""
import json, math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
PH0=RUNS/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH1=RUNS/"phase1"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH6=RUNS/"phase6"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); ln7=math.log(7); lnth=math.log(theta)
H_thr=(2/3)*ln7; delta0=H_thr-lnth
rows=[]
def add(label,n,s,status,H,Delta,beta=None):
    hpn=H/n
    rows.append({"label":label,"n":n,"s":s,"status":status,"H":H,"H_per_n":hpn,"Delta":Delta,
                 "beta":beta,"H_ge_2over3ln7":bool(hpn>=H_thr-1e-12),"Delta_ge_delta0":bool(Delta>=delta0-1e-12)})
# phase1/6 u1 known products
d=json.load(open(PH6/"u1_known_products.json"))
for r in d["rows"]:
    if r["label"] in ("p1","p2","p1xp1","p1xp2","p2xp2"):
        add("u1 "+r["label"],r["n"],"u1 (face sample)", "global at u1 (face)",r["H"],r["Delta"],r["beta"])
add("u1 hyperplane H (support49)",3,"u1","global at u1 (exact face)",math.log(49),delta0,0.09341109195)
add("u1 H tensor H (direct sum n=6)",6,"u1","global at u1 (exact face)",2*math.log(49),delta0,0.09341109195)
# n=1 exact rational points
d=json.load(open(PH0/"n1_exact.json"))
for r in d["results"]:
    if 0.55<r["s_float"]<=0.60+1e-12:
        m=r["minimizers"][0]
        add("n1 s=%.2f"%r["s_float"],1,r["s_float"],"exact global",m["H"],m["Delta"],m.get("beta") or m.get("TRMI_ratio"))
# n=2 exact rational points
d=json.load(open(PH0/"n2_exact.json"))
for r in d["results"]:
    if 0.55<r["s_float"]<=0.60+1e-12:
        add("n2 "+r["name"],2,r["s_float"],"exact global (certified within branch)",r["H"],r["Delta"],r.get("beta") or r.get("TRMI_ratio"))
# n=3 refined candidates
d=json.load(open(PH1/"n3_refine.json"))
for r in d["rows"]:
    add("n3 refined s=%.2f"%r["s"],3,r["s"],"strict-local KKT / global candidate (not certified)",r["refined_H"],r["refined_Delta"],r["refined_ratio"])
# S62/S65 local KKT
d=json.load(open(PH0/"kkt_counterexample_eoh.json"))
for k,v in d.items(): add("n3 %s s=3/5"%k,3,.6,"exact strict-local KKT (not global)",v["H"],v["Delta"],v.get("beta") or v.get("TRMI_ratio"))
# n=4 products
H20=2.7354657600710635; D20=.18153517811535447; b20=.16360081431188347
Hp2=2.846534263141329; Dp2=.2240052439906135; bp2=.2064559782754672
add("n4 S20 tensor S20 s=3/5",4,.6,"product of n=2 global candidates",2*H20,D20,b20)
add("n4 p2 tensor p2 u1",4,"u1","global at u1 (face)",2*Hp2,Dp2,bp2)
# crystals outside window
d=json.load(open(PH1/"n2_crystal_exact.json"))
for r in d["results"]:
    add("n2 crystal s=%.2f"%r["s_float"],2,r["s_float"],"certified global OUTSIDE window",r["H"],r["Delta"],r.get("beta") or r.get("TRMI_ratio"))
# s=1 codes
add("n2 s=1 10-code",2,1.0,"certified global, crystal",math.log(10),0.0,None)
add("n3 s=1 33-code",3,1.0,"certified global, crystal",math.log(33),0.0,None)
out={"u1":u1,"theta":theta,"H_threshold":H_thr,"delta0":delta0,"ln_theta":lnth,"rows":rows}
with open(OUT/"candidate_table.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("thresholds H/n>=%.9f Delta>=%.9f"%(H_thr,delta0))
win_failH=[r["label"] for r in rows if r["H_ge_2over3ln7"] is False and (r["status"].startswith("exact global") or r["status"].startswith("global") or "candidate" in r["status"] or "product" in r["status"]) and r["status"].find("OUTSIDE")<0 and r["s"]!=1.0]
print("window known/candidate failures H:",win_failH)
print("window known/candidate failures Delta:",[r["label"] for r in rows if not r["Delta_ge_delta0"] and "OUTSIDE" not in r["status"] and r["s"]!=1.0])
for r in rows: print("%-32s n=%d s=%-5s H/n=%.6f Delta=%.6f Hpass=%s Dpass=%s"%(r["label"],r["n"],str(r["s"]),r["H_per_n"],r["Delta"],r["H_ge_2over3ln7"],r["Delta_ge_delta0"]))
