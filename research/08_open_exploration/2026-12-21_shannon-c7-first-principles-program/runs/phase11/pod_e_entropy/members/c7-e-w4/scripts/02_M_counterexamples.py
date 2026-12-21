#!/usr/bin/env python3
"""Explicit verification of M_bin<=0 at known global minimizers at u1:
uniform n=2,3; K^perp n=4,5; direct sum HxH n=6.  All p are uniform on a
subgroup in ker R_n∩Delta and hence exact global minimizers at u1 with m=theta^-n.
M = h_bin(r) - E ln(1/u1), r=1/(K m)=theta^n/K."""
import json, math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
def hbin(t): return 0.0 if (t<=0 or t>=1) else -t*math.log(t)-(1-t)*math.log(1-t)
rows=[]
def add(label,n,K,E):
    m=theta**(-n); r=1/(K*m); ln=math.log(1/u1); M=hbin(r)-E*ln
    rows.append({"label":label,"n":n,"support_size":K,"m":m,"r_p_over_m":r,"E":E,
                 "h_bin_r":hbin(r),"E_ln_1overu1":E*ln,"M_bin":M,"c_bin":M/n,
                 "exact_global_at_u1":True,"M_le_zero":bool(M<=0)})
# uniform n=1..8: K=7^n; E=n*2u1/(1+2u1)
for n in range(1,9):
    add("u1 uniform n=%d"%n,n,7**n,n*2*u1/(1+2*u1))
# p1^4: product of four p1(u1) weights; m=theta^-4; E=4*E1
import numpy as np
with open(HERE.parents[4]/"phase6/pod_e_entropy/members/c7-e-w4/outputs/u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p4=np.kron(np.kron(p1,p1),np.kron(p1,p1)); m=theta**(-4); E=4*0.23411318061389405
r=p4/m; M=float(sum(float(pi)*hbin(float(ri)) for pi,ri in zip(p4,r) if pi>0))-E*math.log(1/u1)
rows.append({"label":"u1 p1^4 (nonuniform)","n":4,"support_size":int((p4>0).sum()),"m":m,"r_p_over_m":None,
             "E":E,"h_bin_r":None,"E_ln_1overu1":E*math.log(1/u1),"M_bin":M,"c_bin":M/4,
             "exact_global_at_u1":True,"M_le_zero":bool(M<=0),"note":"product p1^4; nonuniform on support"})
# Kperp n4,n5 and HxH n6 from phase7 structured stats
with open(HERE.parents[4]/"phase7/pod_e_entropy/members/c7-e-w4/outputs/structured_subgroups.json") as f: d=json.load(f)
for r in d["subgroups"]:
    if r["n"] in (4,5,6):
        add("u1 "+("Kperp n=%d"%r["n"] if r["n"]<6 else "HxH n=6"),r["n"],r["K"],r["E"])
with open(OUT/"M_counterexamples.json","w") as f: f.write(json.dumps({"u1":u1,"theta":theta,"rows":rows},indent=2)+"\n")
for r in rows: print(r["label"],"K",r["support_size"],"r",r["r_p_over_m"],"M",r["M_bin"],"c",r["c_bin"])
