#!/usr/bin/env python3
"""Phase 69 w1: confirm the n15 D563 baseline record exactly.

Checks (all reused evaluators from phase67 w1 / phase65):
  * canonical identity-order RREF rows from PHASE69_BRIEF => rank 5, RREF.
  * brute hitting bad=0/16806 via both n15eval and fast15 HittingMasks.
  * D via (7,8) MITM, (8,7) MITM and RREF MITM; sets identical; D=563.
  * stats via phase65 n15eval and fast15; compare with the brief values.
  * 60-digit Decimal R_phi; compare with brief exact decimal.
  * also evaluate the raw phase67 search representation + its coordinate order.
Writes outputs/00_verify_baseline.json and prints a short log.
"""
from __future__ import annotations
import json, sys, time, math
from decimal import Decimal
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15eval as E
import fast15 as F
import p67_validate_lib as V

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)

# canonical identity-order RREF record from PHASE69_BRIEF / PHASE67_SYNTHESIS
K15_D563 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]
PIVOTS = [0, 1, 2, 5, 9]
BRIEF = {
    "R_phi": 0.6874849560509868,
    "R2": 0.42503544806341464,
    "R_J": 0.30796384157479,
    "R_full": -0.2749749750577495,
    "HminusL": 1.4701731768522612,
    "Ea": 5.228641366336081,
    "target": 3.0789513795739736,
    "D": 563,
}
BRIEF_DEC = "0.68748495605098631939"

# raw phase67 search representation with its non-identity coordinate order
K15_D563_RAW = [
    [1, 0, 3, 0, 4, 0, 1, 0, 2, 1, 0, 0, 0, 0, 0],
    [0, 1, 2, 0, 0, 0, 3, 0, 0, 1, 0, 0, 0, 0, 6],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 2, 0, 5, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 4, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 5, 3, 0, 0],
]
ORDER_PI = [0, 1, 3, 2, 4, 7, 10, 6, 11, 14, 8, 12, 9, 13, 5]


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def main():
    t0 = time.time()
    out = {"phase": 69, "worker": "c7-pod-e/p69-w1", "brief_R_phi": BRIEF["R_phi"]}
    K = [[int(x) for x in r] for r in K15_D563]
    key = E.rref_key(K, 15, 5)
    out["is_rref"] = (key == tuple(tuple(r) for r in K))
    out["rank"] = int(E.rank_mod7(K))
    out["pivots"] = [int(np.argmax(np.array(r) != 0)) for r in K]
    out["pivots_match_brief"] = (out["pivots"] == PIVOTS)
    out["bad_n15eval"] = int(E.bad_count(K))
    hm = F.HittingMasks()
    out["bad_mask"] = int(hm.bad_count(K))
    out["hitting_nonzero_total"] = 16806
    out["hitting_ok"] = (out["bad_n15eval"] == 0 and out["bad_mask"] == 0)

    D1, wt1, w1 = E.build_D_fast(np.asarray(key, dtype=np.int16), 15, (7, 8), return_weights=True)
    D2, wt2 = E.build_D_fast(np.asarray(key, dtype=np.int16), 15, (8, 7))
    D3, wt3 = F.build_D_rref(key, 15)
    s1 = set(map(tuple, D1.tolist())); s2 = set(map(tuple, D2.tolist()))
    s3 = set(map(tuple, D3.tolist()))
    out["D_size_mitm_7_8"] = len(D1)
    out["D_size_mitm_8_7"] = len(D2)
    out["D_size_rref_mitm"] = len(D3)
    out["D_sets_equal"] = (s1 == s2 == s3)
    out["D_equals_brief_563"] = (len(D1) == BRIEF["D"])
    out["D_weight_histogram"] = {str(i): int(c) for i, c in enumerate(np.bincount(wt1))}

    r_ref = E.Evaluator().eval_key(key, order=list(range(15)), want_levels=True)
    r_fast = F.FastEval().eval_key(key, order=list(range(15)), want_levels=True)
    metrics = ["D_size", "Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"]
    out["n15eval_ref"] = {k: r_ref[k] for k in metrics}
    out["fast15"] = {k: r_fast[k] for k in metrics}
    out["max_abs_diff_fast_vs_n15eval"] = max(abs(r_fast[k] - r_ref[k]) for k in metrics)
    out["diff_vs_brief"] = {k: float(r_ref[k] - BRIEF[k]) for k in BRIEF if k in r_ref}
    out["matches_brief_float"] = all(abs(out["diff_vs_brief"][k]) < 1e-12 for k in out["diff_vs_brief"])
    out["R_phi_repr"] = repr(float(r_ref["R_phi"]))
    out["R_phi_brief_repr"] = repr(BRIEF["R_phi"])

    # high precision Decimal (60 digits)
    t = time.time()
    dec = V.decimal_stats(key, list(range(15)), 60)
    out["decimal_60"] = {k: str(v) for k, v in dec.items()}
    out["decimal_wall_s"] = time.time() - t
    out["R_phi_decimal_str"] = str(dec["R_phi"])
    # the brief reports the exact Decimal .68748495605098631939... and the
    # search float 0.6874849560509868; float accumulation differs by ~4e-16.
    out["R_phi_decimal_matches_brief_exact"] = str(dec["R_phi"]).startswith(BRIEF_DEC)
    out["R_phi_float_close_to_brief"] = abs(BRIEF["R_phi"] - float(dec["R_phi"])) < 1e-15
    out["R_phi_decimal_matches_brief"] = (out["R_phi_decimal_matches_brief_exact"] and
                                          out["R_phi_float_close_to_brief"])

    # raw search representation at its non-identity coordinate order
    kraw = E.rref_key(K15_D563_RAW, 15, 5)
    out["raw_is_rref"] = (kraw == tuple(tuple(r) for r in K15_D563_RAW))
    out["raw_rank"] = int(E.rank_mod7(K15_D563_RAW))
    out["raw_bad_n15eval"] = int(E.bad_count(K15_D563_RAW))
    r_raw_fast = F.FastEval().eval_key(kraw, order=ORDER_PI)
    r_raw_ref = E.Evaluator().eval_key(kraw, order=ORDER_PI)
    out["raw_order_pi"] = ORDER_PI
    out["raw_R_phi_fast"] = r_raw_fast["R_phi"]
    out["raw_R_phi_ref"] = r_raw_ref["R_phi"]
    out["raw_D_size"] = r_raw_fast["D_size"]
    out["raw_matches_canonical"] = (abs(r_raw_fast["R_phi"] - r_ref["R_phi"]) < 1e-13
                                    and r_raw_fast["D_size"] == 563)
    # permuting columns by ORDER_PI in the searching representation canonicalizes
    # to the brief identity-order record.
    Kperm = [[K15_D563_RAW[r][ORDER_PI[j]] for j in range(15)] for r in range(5)]
    out["permuted_raw_rref_equals_canonical"] = (E.rref_key(Kperm, 15, 5) == key)

    out["all_checks_ok"] = bool(
        out["is_rref"] and out["rank"] == 5 and out["pivots_match_brief"] and
        out["hitting_ok"] and out["D_sets_equal"] and out["D_equals_brief_563"] and
        out["matches_brief_float"] and out["R_phi_decimal_matches_brief"] and
        out["raw_is_rref"] and out["raw_bad_n15eval"] == 0 and
        out["raw_matches_canonical"] and out["permuted_raw_rref_equals_canonical"])
    out["wall_s"] = time.time() - t0
    (OUT / "00_verify_baseline.json").write_text(json.dumps(clean(out), indent=1))
    print("BASELINE n15 D563")
    print("  rank", out["rank"], "rref", out["is_rref"], "pivots", out["pivots"])
    print("  bad n15eval", out["bad_n15eval"], "bad mask", out["bad_mask"], "/ 16806")
    print("  D sizes", len(D1), len(D2), len(D3), "set-equal", out["D_sets_equal"])
    print("  R_phi ref  %.17g  fast %.17g  brief %.17g" % (r_ref["R_phi"], r_fast["R_phi"], BRIEF["R_phi"]))
    print("  R2   %.17g  (brief %.17g)" % (r_ref["R2"], BRIEF["R2"]))
    print("  R_J  %.17g  R_full %.17g  H-L %.17g" % (r_ref["R_J"], r_ref["R_full"], r_ref["HminusL"]))
    print("  max |fast-ref|", out["max_abs_diff_fast_vs_n15eval"])
    print("  Decimal60 R_phi", out["R_phi_decimal_str"])
    print("  Decimal matches brief:", out["R_phi_decimal_matches_brief"])
    print("  raw-order repr R_phi fast %.17g ref %.17g D %d" %
          (r_raw_fast["R_phi"], r_raw_ref["R_phi"], r_raw_fast["D_size"]))
    print("  all_checks_ok", out["all_checks_ok"], "wall", round(out["wall_s"], 2))


if __name__ == "__main__":
    main()
