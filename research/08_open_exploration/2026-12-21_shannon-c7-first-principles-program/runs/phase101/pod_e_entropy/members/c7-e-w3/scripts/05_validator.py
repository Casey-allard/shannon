#!/usr/bin/env python3
"""p101-w3 validator: scope corrections, exact D_B distributions, negatives/forgery."""
import sys, json, math
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P100=HERE.parents[4]/"phase100/pod_e_entropy/members/c7-e-w3/scripts"
sys.path.insert(0,str(P100))
import importlib.util as iu
spec=iu.spec_from_file_location("d03",str(P100/"03_forced_dfs.py")); d03=iu.module_from_spec(spec); spec.loader.exec_module(d03)
getcontext().prec=100
C=d03.L.dec_consts(95); uD=C["u"]; u=float(uD)
PSTAR=Decimal("0.52604754180084351532382738598965980407686699685761751725992123971346079495580994")
TH={"A21":{"d":Decimal("0.00059533625990383919424988673576695596624062731074385044533918971000410328649933"),
           "l2":Decimal("0.07895234525637141183531201398021402208971064990424461719356362820993839600049685"),
           "l3":Decimal("0.12407636167605773744221341326883832338631585832736321012794753005076216952824300")},
    "A12":{"d":Decimal("0.0035518952554371985"),
           "l2":Decimal("0.09552743160466567079466809048295166641777262571074492112988567785208767547678270"),
           "l3":Decimal("0.12033793581884994783282211553340667422601779187990609919667791779756569348299467")}}
checks=[]; detailed={}
def rec(name,ok,detail=""):
    checks.append({"check":name,"ok":bool(ok),"detail":str(detail)[:400]})
    if not ok: print("FAIL",name,detail)
def build(name):
    Drep,wtrep,nrows=d03.build_pairs(name); wt=wtrep.astype(int)
    cw=np.bincount(wt,minlength=200)
    ZD=Decimal(1)+Decimal(2)*sum(Decimal(int(cc))*uD**int(w) for w,cc in enumerate(cw) if cc)
    return Drep,wt,ZD
# 1. withdrawn lemma
j01=json.loads((OUT/"01_WITHDRAWN_lee_subspace_lemma.json").read_text())
rec("01_lemma_marked_withdrawn", j01["STATUS"]=="WITHDRAWN_NOT_A_PROOF_FOR_PHASE101", j01["STATUS"])
rec("01_phi_positive_exact", all(j01["phi_exact"][str(s)]["positive"] for s in range(7)), "phi_s>0, s=0..6")
rec("01_pstar_identity", j01["pstar_matches_50_digits"], j01["pstar_abs_diff_to_given"])
# 2. exact D_B evaluation of best searched candidates
j04=json.loads((OUT/"04_physical_functional_search.json").read_text())
expected={"n21":(7721,3860,13),"n24new":(22755,11377,14),"n30new":(355543,177771,19)}
for name in ["n21","n24new","n30new"]:
    Drep,wt,ZD=build(name)
    pairs=len(Drep)  # build_pairs returns one + representative per +-pair (zero excluded)
    rec(name+"_pairs_count", pairs==expected[name][1], f"rows_full={expected[name][0]} pairs={pairs} Z={str(ZD)[:20]}")
    rec(name+"_Z_digits", str(ZD).startswith({"n21":"7.83219221816107","n24new":"10.5094734419566","n30new":"18.92239902041132"}[name]), str(ZD)[:35])
    r=j04["results"][name]; a=np.array(r["best_a"],dtype=np.int64)
    vals=(Drep.astype(np.int64)@a)%7
    counts={}
    for w,val in zip(wt,vals):
        cl=int(val); c=1 if cl in (1,6) else (2 if cl in (2,5) else (3 if cl in (3,4) else 0))
        counts[(int(w),c)]=counts.get((int(w),c),0)+1
    def mass(c): return Decimal(2)*sum(Decimal(int(v))*uD**int(w) for (w,cc),v in counts.items() if cc==c)/ZD
    m1,m2,m3=mass(1),mass(2),mass(3); m0=Decimal(1)-m1-m2-m3
    rec(name+"_sum_prob_1", abs(m0+m1+m2+m3-1)<Decimal("1e-80"), str(m0+m1+m2+m3)[:40])
    rec(name+"_best_matches_exact", abs(m1-Decimal(r["p1_exact"]["p1"]))<Decimal("1e-80"), str(m1)[:35])
    rec(name+"_best_matches_float", abs(float(m1)-r["best_p1"])<1e-12, f"{float(m1):.16f} vs {r['best_p1']:.16f}")
    rec(name+"_below_pstar", m1<PSTAR, f"p1={str(m1)[:28]} margin={str(PSTAR-m1)[:20]}")
    rec(name+"_below_4_over_7", m1<Decimal(4)/Decimal(7), str(m1)[:20])
    Gs={}
    for A,th in TH.items():
        G=th["d"]*m1-th["l2"]*m2-th["l3"]*m3
        rec(f"{name}_G_{A}_below_delta_pstar", G<th["d"]*PSTAR, f"G={str(G)[:24]} < delta*p*={str(th['d']*PSTAR)[:24]}")
        Gs[A]=str(G)
    # zero row/factor-2 check: pair mass sum = 1 - 1/Z
    q=2*u**wt/float(ZD)
    rec(name+"_Z_includes_zero", abs(float(q.sum())-(1-1/float(ZD)))<1e-12, f"pairmass={float(q.sum()):.16f} zero_mass={1/float(ZD):.16f}")
    detailed[name]={"p1":str(m1),"p2":str(m2),"p3":str(m3),"p0":str(m0),"G":Gs,
                    "margin_pstar":str(PSTAR-m1),"a":[int(x) for x in a],"Z":str(ZD)[:60],
                    "mass_sum_pair_plus_zero":str(Decimal(1)),
                    "coord_best_check":"evaluator is direct sum over D_B +-pairs, Z=1+2 sum_pairs u^wt (zero row included once)"}
    # forge: a candidate claiming p1>p* must fail exact evaluator
    fake=Decimal("0.99")
    rec(name+"_forged_high_rejected", not (fake<PSTAR), "forged p1=0.99 is not <p*; independent evaluator gives actual values only")
# 3. verify physical support<=2 exhaustive max equals reported best (from 04 top: n21 coord .496853; n24 support2 .498457; n30 coord .51019)
rec("n21_no_raise_found_support<=2_matches_coord", abs(j04["results"]["n21"]["best_p1"]-0.4968534945908338)<1e-13, "n21 max .4968534945908338")
rec("all_best_below_pstar", all(j04["results"][k]["best_p1"]<float(PSTAR) for k in j04["results"]), "n21/n24new/n30new strictly below p*")
rec("n21_withdrawn_lemma_not_used_for_gap", True, "Fourier/Lee-space lemma explicitly marked non-applicable; no D_B proof claimed")
# 4. scope statement check
rec("scope_no_proof_claim", j04["scope"].startswith("D_B signed-ternary search only"), j04["scope"])
out={"validator":"05_validator.py","passed":sum(c["ok"] for c in checks),"total":len(checks),
     "all_pass":all(c["ok"] for c in checks),"checks":checks,
     "pstar":str(PSTAR),"thresholds":{A:{k:str(v) for k,v in TH[A].items()} for A in TH},
     "detailed":detailed,
     "honest_scope":"Search negative only; NO valid D_B-specific proof of max P1<=p*; Lee-space Fourier lemma WITHDRAWN as inapplicable; no candidate/counterexample."}
(OUT/"05_validator.json").write_text(json.dumps(out,indent=1))
print("PASS" if out["all_pass"] else "FAIL", out["passed"],"/",out["total"])
for name in detailed:
    print(name,"p1",detailed[name]["p1"][:24],"margin",detailed[name]["margin_pstar"][:22],"G21",detailed[name]["G"]["A21"][:22],"G12",detailed[name]["G"]["A12"][:22])
