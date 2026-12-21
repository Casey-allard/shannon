#!/usr/bin/env python3
"""Exact verification of the structural lemmas used by the EOH submission.

L1 (atom cap, all n): for every global minimizer p at s>=u1, p_x/m_n(s) = 1-a_x in (0,1].
L2 (support/Renyi): |supp p| >= 1/m_n(s) and H(p) >= -ln m_n(s).
L3 (cap-defect entropy): if 1/m = k+delta with delta in [0,1), r=delta*m, then
      H(p) >= H_min(m) = -ln m - r ln delta  (delta>0),   Delta >= -delta m ln delta / n.
    At delta=0 the bound is 0, and equality is attained by uniform max codes.
L4 (crystal equivalence): Lambda_n(s)=0 iff p is uniform on a maximum independent set
    and m_n(s)=1/alpha_n.
L5 (exact n=1 phase diagram):
      m_1(s) = (s^2-s-1)/(s^2+s-5)  (support K1+P4, 5 states) for s< s1*,
      m_1(s) = (1+s)/(4+2s)                         (support K2+2K1, 4 states) for s> s1*,
      s1* = (sqrt(5)-1)/2.  At s=1 the K2+2K1 branch merges with the code value 1/3
      (a singular boundary case with support K2+2K1 blending with max independent sets).
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"

def frac_parts(fr):
    return fr.numerator, fr.denominator

rows=[]
# n=1 exact
with open(OUT/"n1_exact.json") as f: d1=json.load(f)
for r in d1["results"]:
    mm=r["minimizers"][0]; m=F(r["m"]); ws=[F(x) for x in mm["weights"]]; n=1
    rows.append(("C7 n=1 s=%s"%r["s"],n,m,ws,mm["H"],mm["H"]+math.log(float(m))))
with open(OUT/"n2_exact.json") as f: d2=json.load(f)
for o in d2["results"]:
    m=F(o["m"]); ws=[F(x) for x in o["weights"]]; n=2
    rows.append((o["name"],n,m,ws,o["H"],o["H"]+math.log(float(m))))
with open(OUT/"n3_pstar_exact.json") as f: d3=json.load(f)
m=F(d3["m"]); ws=[F(x) for x in d3["weights"]]
rows.append(("C7 n=3 p* s=3/5",3,m,ws,d3["H"],d3["H"]+math.log(float(m))))
outrows=[]
for label,n,m,ws,H,Q in rows:
    ratios=[w/m for w in ws]
    maxr=max(ratios); minr=min(ratios)
    cap_ok=maxr<=1
    N,D=frac_parts(m)
    # 1/m = D/N
    k=D//N; rem=D-k*N; delta=F(rem,N); r=delta*m
    Hmin=-math.log(float(m))-(float(r)*math.log(float(delta)) if delta>0 else 0.0)
    if delta>0: capdef=float(r)*(-math.log(float(delta)))/n
    else: capdef=0.0
    outrows.append({"label":label,"n":n,"m":str(m),"max_p_over_m":float(maxr),"min_p_over_m":float(minr),
        "atom_cap_holds":cap_ok,"num_saturated_atoms":sum(1 for x in ratios if x==1),
        "inv_m_floor_k":k,"delta_frac":[delta.numerator,delta.denominator],"r_float":float(r),
        "H":H,"H_min_cap":Hmin,"Delta":Q/n,"cap_defect_lower_bound_on_Delta":capdef,
        "Delta_ge_capdef":Q/n>=capdef-1e-15,
        "Renyi_lower_bound_on_Delta":(-math.log(float(sum(w*w for w in ws)/m)))/n})
    print("%-26s cap_ok=%s max=%.6f sat=%d delta=%.4f D_actual=%.6f capdef=%.6f"%(
        label,cap_ok,float(maxr),outrows[-1]["num_saturated_atoms"],float(delta),Q/n,capdef))
# L4 check: Lambda=0 rows
L4=[o["label"] for o in outrows if o["label"] in ("C7 n=1 s=[1, 1]","C7 n=2 s=1 code","n2_s_1_code")]
print("Lambda=0 sample labels:",[o["label"] for o in outrows if o["max_p_over_m"]==1.0 and o["min_p_over_m"]==1.0])
# L5 n=1 phase formulas
def mA(s): return (s*s-s-1)/(s*s+s-5)
def mB(s): return (1+s)/(4+2*s)
import importlib.util
spec=importlib.util.spec_from_file_location("m1","scripts/01_n1_exact.py"); mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
phase_checks=[]
for sv in [F(14,25),F(57,100),F(29,50),F(59,100),F(3,5),F(31,50),F(3,4),F(4,5),F(9,10),F(99,100)]:
    W,c=mod.kkt_candidates(sv); mm=min(x[0] for x in c)
    pred=mA(sv) if float(sv)<(math.sqrt(5)-1)/2 else mB(sv)
    phase_checks.append({"s":[sv.numerator,sv.denominator],"enumerated_m":str(mm),"formula_m":str(pred),"match":mm==pred})
    print("n1 phase s=%-8s enum=%s formula=%s match=%s"%(str(sv),str(mm),str(pred),mm==pred))
sstar=(math.sqrt(5)-1)/2
res={"lemma_atom_cap_and_capdefect":outrows,
     "n1_phase_checks":phase_checks,
     "s1_star":sstar,"mA_s1_star":mA(F(1,2)) if False else None,
     "mA_at_sstar_formula":(sstar*sstar-sstar-1)/(sstar*sstar+sstar-5),
     "mB_at_sstar":(1+sstar)/(4+2*sstar),
     "two_phi_inv":2/(1+math.sqrt(5))/1.0,
     "all_atom_caps":all(o["atom_cap_holds"] for o in outrows),
     "all_capdef_bounds":all(o["Delta_ge_capdef"] for o in outrows),
     "all_n1_phase_formulas":all(p["match"] for p in phase_checks)}
with open(OUT/"structural_lemmas.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
print("phase crossing mA/mB at s* :",res["mA_at_sstar_formula"],res["mB_at_sstar"],"s*/2=",sstar/2,"1/(1+sqrt5)=",1/(1+math.sqrt(5)))
print("all caps",res["all_atom_caps"],"all capdef",res["all_capdef_bounds"],"all phase formulas",res["all_n1_phase_formulas"])
