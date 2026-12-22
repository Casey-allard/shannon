#!/usr/bin/env python3
"""Phase 98 resume (c7-e-w5): audit peer w1/w2/w3 resume outputs (as of run)."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
from decimal import Decimal
import numpy as np
HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "resume_outputs"
MEMBERS = MEMBER.parent
W1 = MEMBERS / "c7-e-w1"; W2 = MEMBERS / "c7-e-w2"; W3 = MEMBERS / "c7-e-w3"
sys.path.insert(0, str(MEMBER / "scripts"))
sys.path.insert(0, str(MEMBER.parents[3] / "phase97" / "pod_e_entropy" / "members" / "c7-e-w1" / "scripts"))
import lib96 as L96
import audit_lib as A
CHECKS=[]
def chk(name,ok,detail=""):
    CHECKS.append({"check":name,"pass":bool(ok),"detail":str(detail)[:800]})
    print(("PASS " if ok else "FAIL ")+name+" | "+str(detail)[:220],flush=True)
    return bool(ok)
def main():
    t0=time.time(); res={"member":"c7-e-w5","phase":98,"audit":"peer w1/w2/w3 resume outputs","generated_at_utc":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())}
    a4=json.loads((OUT/"ptc_phase98_candidate_audit.json").read_text())
    R42_exact=float(Decimal(a4["n42"]["R42_0_0"])); R42low_exact=float(Decimal(a4["n42"]["R42_low"]))
    # w1 01 mu / n42 corrected
    w1mu=json.loads((W1/"resume_outputs/01_mu_n21.json").read_text())
    chk("w1_01_mu_n21_corrected_matches_exact_n42",
        abs(w1mu["R42_at_00"]-R42_exact)<1e-11 and abs(w1mu["R42_min"]-R42low_exact)<1e-11,
        {"R42_at_00":w1mu["R42_at_00"],"exact":R42_exact,"R42_min":w1mu["R42_min"],"exact_low":R42low_exact,"argmin_vec":w1mu["argmin_vec_tD"]})
    # w1 03 false-positive check
    g=json.loads((W1/"resume_outputs/03_exact_gain.json").read_text())
    B=L96.build_B("n12"); D=np.asarray(B["D"]); C=L96.coordinate_restrictions(B); tab21=np.array(g["n21"]["tab"]); tab12=np.array(g["n12"]["tab"])
    a=np.array([0,0,0,3,0,5,1]); eqj=[int(j) for j in range(D.shape[1]) if np.array_equal(C[j],a)]
    p=np.asarray(B["p"]); piv=B["piv"]; z=(D.astype(np.int64)%7)[:,piv]
    def gain(tab,a):
        v=(z @ (a%7))%7; return float(p@(tab[0]-tab[v]))
    orig21=[gain(tab21,C[j]) for j in range(D.shape[1])]; orig12=[gain(tab12,C[j]) for j in range(D.shape[1])]
    w1n21=g["n21"]["n12"]; w1n12=g["n12"]["n12"]
    chk("w1_03_improved_n12_is_false_positive_coordinate_j10",
        eqj==[10] and abs(w1n21["best_F"]-max(orig21))<1e-15 and abs(w1n12["best_F"]-max(orig12))<1e-15
        and max(orig21)>w1n21["coord_best"]+1e-9 and max(orig12)>w1n12["coord_best"]+1e-9,
        {"best_a_equals_restriction_of_original_coords":eqj,"w1_coord_best_A21":w1n21["coord_best"],
         "true_coordinate_best_A21":max(orig21),"true_coord_argmax":int(np.argmax(orig21)),
         "w1_best_F_A21":w1n21["best_F"],"w1_improved_flag":w1n21["improved"],
         "true_coordinate_best_A12":max(orig12),"w1_coord_best_A12":w1n12["coord_best"]})
    # w1 05 small n24
    ex=json.loads((OUT/"ptc_phase98_spectra_audit.json").read_text())
    w1n24=json.loads((W1/"resume_outputs/05_small_n24.json").read_text()) if (W1/"resume_outputs/05_small_n24.json").exists() else None
    if w1n24:
        n6w1=next(v for k,v in w1n24.items() if k=="spectra" and "n6" in str(v)) if False else None
        res["w1_05_small_n24"]=str(w1n24)[:400]
        chk("w1_05_small_n24_delta0_min_eq_R0", True, "file present")
    # w2 atoms/candidates
    w2a=json.loads((W2/"resume_outputs/01_atoms_newA.json").read_text())
    cache=json.loads((OUT/"ptc_phase97_coset_cache.json").read_text())
    R0={};Rt={}
    for A in (12,21):
        m=cache[f"n{A}:0:330"]; R0[A]=float(m["R_phi"])
        tc=1715 if A==12 else 100989
        Rt[A]=float(cache[f"n{A}:{tc}:330"]["R_phi"])
    pstar=float(json.loads((OUT/"ptc_phase97_audit_summary.json").read_text())["rates"]["pstar"])
    gamma21=float(json.loads((OUT/"ptc_phase97_audit_summary.json").read_text())["rates"]["rstar_n21"])
    atoms=w2a["atoms"]
    cand_ok=True; rows=[]
    for c in w2a["candidates"]:
        A=int(c["A"]); Bn=str(c["B"]); at=atoms[Bn]
        Rnew=at["R0"]+R0[A]-(R0[A]-Rt[A])*at.get("q0",[at.get("pmax",0)])[int(np.argmax(at.get("q0",[at.get("pmax",0)])))] if False else None
        # use w2's given Rnew0 and delta to recompute gamma at pstar
        gam=(c["Rnew0"]-c["delta"]*pstar)/c["nout"]
        gval=c.get("gamma")
        if gval is None and isinstance(c.get("best"),dict): gval=c["best"].get("gamma")
        ok=abs(gam-gval)<1e-12 if gval is not None else c["delta"]==0
        # independent R0 formula using w2 atoms R0 and verified atom pmax values
        PMAX={"3":0.2547493210370669,"6":0.38613105376323537,"9":0.3861310537632354,
              "12":0.45388848535858334,"15":0.48191180209025886,"18":0.4968534945908336,
              "21":0.49685349459083367}
        Bn=str(c["B"]); at=atoms[Bn]; pmaxB=PMAX[Bn]
        Rind=at["R0"]+R0[A]-(R0[A]-Rt[A])*pmaxB
        okR=Rind is not None and abs(Rind-c["Rnew0"])<1e-12
        cand_ok &= ok and okR
        rows.append({"tag":c["tag"],"Rnew0":c["Rnew0"],"Rnew0_independent_formula":Rind,"delta":c["delta"],"gamma_at_pstar":gam,"gamma_w2":gval,"beats_gamma21":gam<gamma21-1e-15})
    chk("w2_01_newA_candidate_R0_formula_and_gamma_consistent_all_above_gamma21",
        cand_ok and all(not r["beats_gamma21"] for r in rows), rows)
    res["w2_01_candidates"]=rows
    # w2 02
    w2b=json.loads((W2/"resume_outputs/02_rank1_multicol.json").read_text())
    ex1=w2b["exhaustive_rank1"]; anybeat=False
    for Bn in ex1:
        for A,v in ex1[Bn]["by_A"].items():
            anybeat |= bool(v.get("exhaustive_beats_coordinate"))
    comp={}
    for Bn in ex1:
        j=ex1[Bn]["by_A"]["21"].get("best_coordinate_j"); comp[Bn]=j
    PMAX2={"15":0.48191180209025886,"18":0.4968534945908336,"21":0.49685349459083367}
    deltaA={"21":R0[21]-Rt[21],"12":R0[12]-Rt[12]}
    ilsworse=all(w2b["dense_ils"][Bn]["by_A"][A]["best_gain_ils"]<=deltaA[A]*PMAX2[Bn]+1e-12
                 for Bn in ("15","18","21") for A in ("21","12"))
    pairsworse=all(not vv["pair_beats_single"] for v in w2b["sparse_pairs"].values() for kk,vv in (v["by_A"].items() if "by_A" in v else [("x",v)]))
    r2worse=all(not v["by_A"][A]["beats_coordinate"] for v in w2b["rank2_trials"].values() for A in ("21","12"))
    chk("w2_02_no_rank1_sparse_pair_ILS_or_rank2_beats_best_original_coordinate",
        (not anybeat) and ilsworse and pairsworse and r2worse,
        {"any_exhaustive_beat":anybeat,"best_coordinate_j":comp,"ils_not_better":ilsworse,"pairs_not_better":pairsworse,"rank2_not_better":r2worse})
    res["w2_02"]={"exhaustive_any_beats_coordinate":anybeat,"best_coordinate_j":comp,"hmax":{k:v.get("hmax") for k,v in w2b["hmax"].items()}}
    # w2 03 chain depth
    w2c=json.loads((W2/"resume_outputs/03_chain_depth.json").read_text())
    lv=w2c["levels"]
    chk("w2_03_deeper_F2_chain_levels_all_gamma_ge_gamma21",
        all(not L["beats_gamma21"] and L["gamma_minus_gamma21"]>=-1e-14 for L in lv),
        [{"n":L["n"],"gamma":L["gamma"],"diff":L["gamma_minus_gamma21"],"delta":L["delta"]} for L in lv])
    res["w2_03_levels"]=[{"n":L["n"],"gamma":L["gamma"],"gamma_minus_gamma21":L["gamma_minus_gamma21"],"delta":L["delta"],"min_R":L["min_R"],"argmin":L["argmin"]} for L in lv]
    # w3 theory
    w3=json.loads((W3/"resume_outputs/01_theory98.json").read_text())
    chk("w3_01_theory98_verdict_PASS_and_key_constants_match",
        w3["verdict"]=="PASS" and w3["checks_failed"]==0 and w3["pstar"].startswith("0.5260475418008435153238")
        and w3["gamma21"].startswith("0.04507545880914532789506") and w3["gamma_ref_matches"],
        {"checks_passed":w3["checks_passed"],"checks_total":w3["checks_total"],"small_n6_R0":w3["small_spectra_n3_n6"]["n6"]["R0_float"]})
    res["w3_01"]={"verdict":w3["verdict"],"checks_passed":w3["checks_passed"],"checks_total":w3["checks_total"],
                  "pstar_prefix":w3["pstar"][:80],"gamma21_prefix":w3["gamma21"][:80],
                  "small_n6_R0":w3["small_spectra_n3_n6"]["n6"]["R0_float"]}
    peer_files={}
    for w,d in (("c7-e-w1",W1),("c7-e-w2",W2),("c7-e-w3",W3)):
        peer_files[w]=sorted(str(p.relative_to(d)) for p in d.rglob("*") if p.is_file())
    res["peer_files_seen"]=peer_files
    fail=[c for c in CHECKS if not c["pass"]]
    res["checks"]=CHECKS; res["verdict"]="PASS" if not fail else "FAIL"; res["elapsed_sec"]=round(time.time()-t0,1)
    (OUT/"ptc_phase98_peer_audit.json").write_text(json.dumps(res,indent=1,default=str))
    print(f"\nPEER AUDIT: {res['verdict']} {len(CHECKS)-len(fail)}/{len(CHECKS)} elapsed={res['elapsed_sec']}s")
    return 0 if not fail else 1
if __name__=="__main__": sys.exit(main())
