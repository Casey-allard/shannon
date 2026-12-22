#!/usr/bin/env python3
"""c7-e-w5 Phase 73: independent audit of w3 order-search best candidate.

Reads c7-e-w3/outputs/03_order_search.json (read-only).  Takes
permuted_code_candidate.K_permuted_RREF and its order, then audits that
n21 matrix from scratch with our own code:
  * K_input equals canonical RREF; independent reconstruction K[:,order]
    RREFs to the same rows
  * rank/pivots, exhaustive hitting over all 7^7 words
  * D by MITM at splits 9,10,11,12; all lex-equal; equals D(K)[:,order]
  * independent nullspace enumeration over 3^14 free assignments
  * independent full-syndrome DP weight histogram over F7^7
  * float64 + Decimal70 trie; pure-Python recursive evaluator cross-check
  * compare Decimal80 claimed metrics (common-prefix tolerance) and float
  * compare against n21 D7317 baseline Decimal70 R_phi/R2 and record delta.

Writes outputs/ptc_phase73_w3_order_audit.json.
"""
from __future__ import annotations

import importlib.util
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
MEMBERS = ROOT.parent
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "p73_cand_audit", str(HERE / "05_audit_candidates.py"))
pa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pa)

DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def main():
    t0 = time.time()
    src = MEMBERS / "c7-e-w3" / "outputs" / "03_order_search.json"
    g = json.loads(src.read_text())
    cand = g["permuted_code_candidate"]
    order = [int(x) for x in cand["order"]]
    K_claim = cand["K_permuted_RREF"]
    BASE = al.PHASE73_BASELINE_INFO["n21"]
    K = np.array(al.K21_D7317, dtype=np.int64)
    # independent reconstruction from baseline + order
    Kp_raw = K[:, order].tolist()
    Kp_rref, piv_re = al.rref_mod7(Kp_raw)
    reconstruct_ok = (Kp_rref == [[int(v) % 7 for v in r] for r in K_claim])
    print(f"order={order}", flush=True)
    print(f"independent reconstruction RREF matches w3 K_permuted_RREF: {reconstruct_ok} "
          f"pivots={piv_re}", flush=True)

    rec, td = pa.audit_candidate(Kp_rref, "w3_best_order_candidate", do_dp=True)
    print(f"rank={rec['rank']} pivots={rec['pivots']} K_is_RREF={rec['K_is_RREF']} "
          f"hitting bad={rec['hitting']['bad_nonzero']}/{rec['hitting']['nonzero_words']} "
          f"D={rec['D']} splits={rec['D_splits']} equal={rec['D_splits_all_equal_lex']} "
          f"enum_eq={rec['D_nullspace_enum_equals_mitm_lex']} "
          f"dp_match={rec['D_weight_histogram_dp_matches_mitm']}", flush=True)

    # independent D relationship: D(K') == D(K)[:, order] as lex sets
    R0, _ = al.rref_mod7(al.K21_D7317)
    D0 = al.build_D_mitm(R0, split_left=10)
    Dp = al.build_D_mitm(rec["K_rref"], split_left=10)
    Drel = D0[:, order]
    d_relabel_ok = al.D_sets_equal_lex(Dp, Drel)
    print(f"D(K') == D(K)[:,order] lex: {d_relabel_ok}", flush=True)

    # compare w3 Decimal80 claims against our Decimal70 (common prefix)
    claimed = cand
    dec_cmp = {}
    ok_dec = True
    for key, wkey in [("R_phi", "R_phi_decimal80"), ("R2", "R2_decimal80"),
                      ("R_J", "R_J_decimal80"), ("R_full", "R_full_decimal80")]:
        if wkey in claimed:
            c = Decimal(claimed[wkey])
            d = td[key]
            diff = abs(d - c)
            passed = bool(diff < Decimal("1e-60"))
            dec_cmp[key] = {"w3_decimal80": claimed[wkey],
                            "our_decimal70": al.dec_to_str(d),
                            "abs_diff": al.dec_to_str(diff), "agree_1e-60": passed}
            ok_dec = ok_dec and passed
    # best_decimal80 in hillclimb block too
    hill = g.get("hillclimb", {})
    best_float_claim = hill.get("best_R_phi_float")
    float_agree = best_float_claim is not None and abs(rec["stats_float"]["R_phi"] - best_float_claim) <= 1e-11
    delta_rphi = Decimal(BASE["R_phi_decimal70"]) - td["R_phi"]
    delta_r2 = Decimal(BASE["R2_decimal70"]) - td["R2"]

    structural = {
        "reconstruction_matches_w3_K_rref": bool(reconstruct_ok),
        "rank7": rec["rank"] == 7,
        "hitting_bad0_of_823542": bool(rec["hitting"]["bad_nonzero"] == 0 and
                                       rec["hitting"]["nonzero_words"] == 823542),
        "D_7317": rec["D"] == 7317,
        "D_splits_all_equal_lex": rec["D_splits_all_equal_lex"],
        "D_nullspace_enum_equals_mitm": rec["D_nullspace_enum_equals_mitm_lex"],
        "D_dp_histogram_matches_mitm": rec["D_weight_histogram_dp_matches_mitm"],
        "D_valid": rec["D_validity"]["all_valid"],
        "D_equals_baseline_relabel_by_order": bool(d_relabel_ok),
        "recursive_eval_agrees": rec["crosscheck_recursive"]["all_agree_1e-11"],
        "float_agrees_w3": bool(float_agree),
        "decimal_metrics_agree_w3_1e-60": bool(ok_dec),
    }
    out = {
        "auditor": "c7-e-w5 (p73-w5)", "phase": 73,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "source": str(src.relative_to(MEMBERS)),
        "order": order,
        "K_baseline_columns_permuted_RREF": rec["K_rref"],
        "K_is_RREF": rec["K_is_RREF"],
        "fixed_points_of_order": [i for i in range(21) if order[i] == i],
        "rank": rec["rank"], "pivots": rec["pivots"],
        "hitting": rec["hitting"],
        "D": rec["D"], "D_splits": rec["D_splits"],
        "D_splits_all_equal_lex": rec["D_splits_all_equal_lex"],
        "D_nullspace_enum_size": rec["D_nullspace_enum_size"],
        "D_nullspace_enum_equals_mitm_lex": rec["D_nullspace_enum_equals_mitm_lex"],
        "D_weight_histogram_dp_matches_mitm": rec["D_weight_histogram_dp_matches_mitm"],
        "D_weight_histogram": rec["D_weight_histogram"],
        "D_validity": rec["D_validity"],
        "D_equals_baseline_relabel_by_order": bool(d_relabel_ok),
        "stats_float": rec["stats_float"],
        "stats_decimal70": rec["stats_decimal70"],
        "recursive_crosscheck_all_agree": rec["crosscheck_recursive"]["all_agree_1e-11"],
        "w3_decimal80_comparison": dec_cmp,
        "w3_best_R_phi_float": best_float_claim,
        "w3_best_R_phi_decimal80": hill.get("best_R_phi_decimal80"),
        "vs_baseline": {
            "baseline_R_phi_decimal70": BASE["R_phi_decimal70"],
            "candidate_R_phi_decimal70": al.dec_to_str(td["R_phi"]),
            "improvement_baseline_minus_candidate": al.dec_to_str(delta_rphi),
            "strictly_better": bool(delta_rphi > Decimal("1e-50")),
            "baseline_R2_decimal70": BASE["R2_decimal70"],
            "candidate_R2_decimal70": al.dec_to_str(td["R2"]),
            "improvement_R2_baseline_minus_candidate": al.dec_to_str(delta_r2),
            "R2_strictly_better": bool(delta_r2 > Decimal("1e-50")),
            "candidate_R_phi_le_0": bool(td["R_phi"] <= 0),
        },
        "checks_structural": structural,
        "verdict": "PASS" if all(structural.values()) else "FAIL",
        "wall_seconds": round(time.time() - t0, 3),
    }
    outp = OUT / "ptc_phase73_w3_order_audit.json"
    outp.write_text(json.dumps(out, indent=1,
                               default=lambda o: format(o, "f") if isinstance(o, Decimal) else o))
    print("\n-- claims vs w3 decimal80 --", flush=True)
    for k, v in dec_cmp.items():
        print(f"  {k}: agree={v['agree_1e-60']} diff={v['abs_diff']}", flush=True)
    print("-- Decimal70 --", flush=True)
    for k in DEC_KEYS:
        print(f"  {k} = {out['stats_decimal70'][k]}", flush=True)
    print("-- float --", flush=True)
    for k in DEC_KEYS:
        print(f"  {k} = {rec['stats_float'][k]!r}", flush=True)
    print("-- vs baseline --", flush=True)
    print(json.dumps(out["vs_baseline"], indent=1), flush=True)
    print("-- structural --", flush=True)
    print(json.dumps(structural, indent=1), flush=True)
    print("\nVERDICT:", out["verdict"], "wall", out["wall_seconds"], "s", flush=True)
    print("wrote", outp, flush=True)
    return 0 if out["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
