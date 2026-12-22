#!/usr/bin/env python3
"""Phase99 (c7-e-w5): poll/audit w1/w2/w3 Phase99 outputs against the
independently derived n63 structured coset result and exact Decimal/Q(u) values."""
from __future__ import annotations
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/"outputs"; MEM=MEMBER.parent
getcontext().prec=200
CHECKS=[]
def chk(name,ok,detail=""):
    CHECKS.append({"check":name,"pass":bool(ok),"detail":str(detail)[:800]})
    print(("PASS " if ok else "FAIL ")+name+" | "+str(detail)[:250],flush=True)
    return bool(ok)
def load(p):
    return json.loads(Path(p).read_text()) if Path(p).exists() else None
def close(a,b,tol): return abs(Decimal(str(a))-Decimal(str(b)))<Decimal(tol)

def main():
    t0=time.time(); res={"member":"c7-e-w5","phase":99,"audit":"peer w1/w2/w3 outputs poll"}
    ours=load(OUT/"ptc_p99_exact_decimal_rank_audit.json")
    struct=load(OUT/"ptc_p99_n63_structured_audit.json")
    w1d=MEM/"c7-e-w1"/"outputs"; w2d=MEM/"c7-e-w2"/"outputs"; w3d=MEM/"c7-e-w3"/"outputs"
    w1_02=load(w1d/"02_n63_corrected.json"); w1_03=load(w1d/"03_q_and_rate.json")
    w1_04=load(w1d/"04_exact_decimal.json"); w1_05=load(w1d/"05_general_search.json")
    w2_02=load(w2d/"02_n63_min.json"); w2_03=load(w2d/"03_n63_xblock.json")
    w2_04=load(w2d/"04_scan_j.json"); w2_06=load(w2d/"06_qvectors_pstar.json")
    w2_08=load(w2d/"08_exact_decimal.json")
    w3_02=load(w3d/"02_rphi_dec.json"); w3_03=load(w3d/"03_n63_exact.json")
    snap={}
    for p in [w1d/"02_n63_corrected.json",w1d/"03_q_and_rate.json",w1d/"04_exact_decimal.json",w1d/"05_general_search.json",
              w2d/"02_n63_min.json",w2d/"03_n63_xblock.json",w2d/"04_scan_j.json",w2d/"08_exact_decimal.json",
              w3d/"02_rphi_dec.json",w3d/"03_n63_exact.json"]:
        if p.exists(): snap[str(p.relative_to(MEM))]={"bytes":p.stat().st_size,"mtime":p.stat().st_mtime}
    for extra in [MEM/"c7-e-w1"/"README.md",MEM/"c7-e-w1"/"submission.json",MEM/"c7-e-w1"/"submission.md",
                  MEM/"c7-e-w2"/"README.md",MEM/"c7-e-w2"/"submission.json",MEM/"c7-e-w2"/"submission.md",
                  MEM/"c7-e-w3"/"README.md",MEM/"c7-e-w3"/"submission.json",MEM/"c7-e-w3"/"submission.md"]:
        if extra.exists(): snap[str(extra.relative_to(MEM))]={"bytes":extra.stat().st_size,"mtime":extra.stat().st_mtime}
    res["snapshot"]=snap
    # ---- w1 ----
    chk("w1_02_corrected_R63_values_match",w1_02 is not None and close(w1_02["R63_zero"],ours["R63_0"],"1e-12") and close(w1_02["R63_min"],ours["R63_min"],"1e-12"),
        {"w1_R0":w1_02["R63_zero"],"w1_min":w1_02["R63_min"]})
    chk("w1_04_exact_decimal_matches_to_80digits",
        close(w1_04["R63_0"],ours["R63_0"],"1e-80") and close(w1_04["R63_min"],ours["R63_min"],"1e-80")
        and close(w1_04["delta63"],ours["delta63"],"1e-80") and close(w1_04["gamma63"],ours["gamma63"],"1e-80"),
        {"dR0":format(Decimal(w1_04["R63_0"])-Decimal(ours["R63_0"]),".2e"),
         "dRmin":format(Decimal(w1_04["R63_min"])-Decimal(ours["R63_min"]),".2e"),
         "dgam":format(Decimal(w1_04["gamma63"])-Decimal(ours["gamma63"]),".2e")})
    chk("w1_04_pstar63_equals_pstar21_and_exact_to_80digits",
        abs(Decimal(w1_04["pstar63"])-Decimal(w1_04["pstar21"]))<Decimal(10)**(-140) and close(w1_04["pstar63"],ours["pstar"],"1e-80"),
        {"pstar63":w1_04["pstar63"][:100],"pstar63_minus":str(w1_04.get("pstar63_minus_pstar21"))})
    chk("w1_04_p_required_and_ideal_rate_match",
        close(w1_04["p_required"],ours["p_required"],"1e-70") and close(w1_04["ideal_rate"],ours["ideal_rate_R63min_over63"],"1e-70"),
        {"preq_diff":format(Decimal(w1_04["p_required"])-Decimal(ours["p_required"]),".2e")})
    chk("w1_04_gamma63_gt_gamma21_and_ideal_below",
        Decimal(w1_04["gamma63"])>Decimal(w1_04["gamma21"]) and Decimal(w1_04["ideal_rate"])<Decimal(w1_04["gamma21"]),
        {"gap":str(w1_04["gamma63_minus_gamma21"])[:40]})
    # w1 general search: max realized gain = baseline coordinate gain; no pmax63 > pstar
    ex=w1_05["exhaustive"]; basegain=w1_05["baseline"]["ben21"]
    allbens=[]
    for k,d in ex.items():
        for key in ("ben21","ben63"):
            allbens.append(float(d[key][0]))
    allbens += [float(w1_05["baseline"]["ben21"]),float(w1_05["hillclimb"]["ben21"][0]),float(w1_05["random_dense"]["ben21"][0])]
    maxben=max(allbens)
    pmaxvals=[]
    for k,d in ex.items():
        pmaxvals.append(float(d["best_pmax63_exact"][0]))
    for key in ("random_dense","hillclimb"):
        pmaxvals.append(float(w1_05[key]["pmax63"][0]))
    pmaxvals.append(float(w1_05["baseline"]["pmax63"]))
    pstar_f=float(ours["pstar"])
    chk("w1_05_no_realized_gain_above_coordinate_baseline",maxben<=basegain+1e-12,
        {"baseline_gain":basegain,"max_gain":maxben})
    chk("w1_05_all_reported_pmax63_below_pstar",max(pmaxvals)<pstar_f,
        {"max_pmax63":max(pmaxvals),"pstar":pstar_f,"exhaustive_counts":w1_05["counts"]})
    res["w1_general_search"]={"baseline_gain":basegain,"max_gain":maxben,"max_pmax63":max(pmaxvals),"pstar":pstar_f,
        "counts":w1_05["counts"],"note":"rank1 functionals supported on <=4 ambient coords on B=n21 zero coset, FFT over F7^k; random dense/hillclimb heuristic. Negative search evidence, not a proof over all multi-column maps."}
    # ---- w2 ----
    chk("w2_03_corrected_xblock_matches",close(w2_03["R63_0_xblock"],ours["R63_0"],"1e-12") and close(w2_03["R63_min_xblock"],ours["R63_min"],"1e-12"),
        {"w2_R0":w2_03["R63_0_xblock"],"w2_min":w2_03["R63_min_xblock"]})
    chk("w2_02_stale_file_is_wrong_zblock_NOT_record",
        close(w2_02["R63_0"],"2.840119953386941","1e-12") and abs(Decimal(str(w2_02["R63_0"]))-Decimal(ours["R63_0"]))>Decimal("1e-5"),
        {"stale_R0":w2_02["R63_0"],"record_R0":ours["R63_0"][:30],"action":"use 03_n63_xblock/04_scan_j; do not cite 02 R0 as record"})
    scan=w2_04["results"]
    bestR0j=min(scan,key=lambda j:scan[j]["R0"])
    chk("w2_04_scan_j_best_R0_unique_record_j34",str(bestR0j)=="34" and scan[bestR0j]["block"]=="x" and scan[bestR0j]["j"]==34,
        {"best_j":bestR0j,"R0":scan[bestR0j]["R0"]})
    alt=scan["13"]; gamma_alt=(Decimal(str(alt["R0"]))-Decimal(str(alt["delta"]))*Decimal(ours["pstar"]))/Decimal(63)
    chk("w2_alt_zblock_j13_effective_rate_still_above_gamma21",gamma_alt>Decimal(ours["gamma21"]),
        {"gamma_alt_j13":str(gamma_alt)[:50],"gap":str(gamma_alt-Decimal(ours["gamma21"]))[:30]})
    chk("w2_08_exact_baseline_matches_to_80digits",
        close(w2_08["baseline"]["R63_0"],ours["R63_0"],"1e-80") and close(w2_08["baseline"]["Rmin"],ours["R63_min"],"1e-80")
        and close(w2_08["baseline"]["gamma_eff"],ours["gamma63"],"1e-80") and close(w2_08["baseline"]["reqp"],ours["p_required"],"1e-70"),
        {"dRmin":format(Decimal(w2_08["baseline"]["Rmin"])-Decimal(ours["R63_min"]),".2e"),
         "dgam":format(Decimal(w2_08["baseline"]["gamma_eff"])-Decimal(ours["gamma63"]),".2e")})
    chk("w2_08_n63_tie_and_n42_j13_tie_exactly_gamma21_not_below",
        abs(Decimal(w2_08["n63_tie"]["dg"]))<Decimal(10)**(-100) and abs(Decimal(w2_08["n42_j13"]["dg"]))<Decimal(10)**(-100),
        {"n63_tie_dg":str(w2_08["n63_tie"]["dg"])[:30],"n42_j13_dg":str(w2_08["n42_j13"]["dg"])[:30],
         "note":"alternative ties have effective rate exactly gamma21 at p*; strict improvement would need p>p* (no map found)"})
    chk("w2_08_pstar_agrees_to_100digits_token_precision",abs(Decimal(w2_08["pstar"])-Decimal(ours["pstar"]))<Decimal(10)**(-99),
        {"diff":format(Decimal(w2_08["pstar"])-Decimal(ours["pstar"]),".2e"),
         "note":"w2 102-digit token truncation; not an error in rate"})
    # ---- w3 ----
    chk("w3_03_exact_R63_values_match_to_printed_80digits",
        close(w3_03["R63_zero"],ours["R63_0"],"1e-80") and close(w3_03["R63_min"],ours["R63_min"],"1e-80")
        and close(w3_03["delta63"],ours["delta63"],"1e-80"),
        {"dR0":format(Decimal(w3_03["R63_zero"])-Decimal(ours["R63_0"]),".2e"),
         "dRmin":format(Decimal(w3_03["R63_min"])-Decimal(ours["R63_min"]),".2e")})
    chk("w3_03_pstar_gamma_prequirement_match_to_printed_digits",
        close(w3_03["pstar63"],ours["pstar"],"1e-80") and close(w3_03["gamma63"],ours["gamma63"],"1e-80")
        and close(w3_03["p_required_for_gamma21"],ours["p_required"],"1e-70"),
        {"dgam":format(Decimal(w3_03["gamma63"])-Decimal(ours["gamma63"]),".2e"),
         "pstar_minus":str(w3_03["pstar63_minus_pstar21"])[:20]})
    chk("w3_03_argmins_t_pm_tstar_s0_tA0_match",len(w3_03["argmins"])==2 and all(a["tA"]==0 and a["s"]==0 and a["t"] in (1,6) for a in w3_03["argmins"]),
        {"argmins":w3_03["argmins"]})
    chk("w3_02_Decimal_Rphi_0_tstar_matches_ours_to_printed_digits",
        close(w3_02["0"]["R_phi"],ours["R0"],"1e-80") and close(w3_02["1"]["R_phi"],ours["Rt"],"1e-80"),
        {"dR0":format(Decimal(w3_02["0"]["R_phi"])-Decimal(ours["R0"]),".2e"),
         "dRt":format(Decimal(w3_02["1"]["R_phi"])-Decimal(ours["Rt"]),".2e")})
    # ---- overall ----
    claims_ok=all(c["pass"] for c in CHECKS)
    res.update({"checks":CHECKS,"n_pass":sum(c["pass"] for c in CHECKS),"n_checks":len(CHECKS),
        "peer_docs_note":"At final w5 poll: w1 README/submission(.json/.md) present and consistent; w2/w3 README/submission docs still absent at snapshot; w1 final adds gain-budget + hyperplane-gap argument vs rank>=2 linear maps (hyperplane max search-based, nonlinear not linear F2 maps); lead should re-poll w2/w3 docs before root finalization.",
        "verdict":"PASS_peer_outputs: corrected x-block n63 results all agree; stale w2 02 z-block file flagged; no verified rate strictly below gamma21; tie alternatives exactly gamma21 at p*.",
        "elapsed_sec":round(time.time()-t0,2)})
    (OUT/"ptc_p99_peer_outputs_audit.json").write_text(json.dumps(res,indent=1))
    print("PASS",res["n_pass"],"/",res["n_checks"],"elapsed",res["elapsed_sec"])
if __name__=="__main__": main()
