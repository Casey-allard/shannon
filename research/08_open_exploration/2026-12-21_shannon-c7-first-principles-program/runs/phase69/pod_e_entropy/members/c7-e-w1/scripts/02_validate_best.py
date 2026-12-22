#!/usr/bin/env python3
"""Phase 69 w1: independent exact validation of the best n15 candidate.

Auto-selects the lowest-R_phi candidate across outputs/01*_deep_search_results.json
and outputs/03_order_sa_best.json (or --candidate JSON).  Checks:
  * rank/RREF over F7; hitting brute over all 7^5-1=16806 nonzero codewords
    (two implementations: phase65 n15eval + fast15 HittingMasks).
  * D by (7,8) and (8,7) MITM, RREF MITM, and direct 3^15 enumeration.
  * stats by phase65 n15eval, phase66 w2 lib_eval (independent recursion),
    fast15, and high-precision 60-digit Decimal.
  * compare Decimal R_phi against the exact baseline Decimal
    .687484956050986319391373981148873460695794098531819743712886993026237.
Writes outputs/02_validate_best.json.
"""
from __future__ import annotations
import argparse, glob, json, sys, time
from decimal import Decimal
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15eval as E
import fast15 as F
import p67_validate_lib as V

OUT = HERE.parent / "outputs"
L2 = V.L2
BASELINE_RPHI = 0.6874849560509868
BASELINE_DEC = Decimal("0.687484956050986319391373981148873460695794098531819743712886993026237")
BASELINE_K = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return o


def collect_candidates():
    cands = []
    for fp in sorted(glob.glob(str(OUT / "01*_deep_search_results.json"))):
        try:
            r = json.loads(Path(fp).read_text())
        except Exception:
            continue
        b = r.get("best")
        if b:
            cands.append({"source": fp, "key": b["key"], "order": b["order"],
                          "reported_R_phi": b.get("R_phi"),
                          "reported_D": b.get("D"), "tag": b.get("tag")})
    osa = OUT / "03_order_sa_best.json"
    if osa.exists():
        try:
            r = json.loads(osa.read_text())
            bo = r.get("order_SA", {}).get("best", {})
            if "order" in bo:
                cands.append({"source": str(osa), "key": r["key"],
                              "order": bo["order"],
                              "reported_R_phi": bo.get("R_phi"),
                              "reported_D": None, "tag": "order_sa_best"})
        except Exception:
            pass
    return cands


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", type=str, default=None)
    ap.add_argument("--out", type=str, default="02_validate_best.json")
    args = ap.parse_args()
    t0 = time.time()
    cands = ([json.loads(Path(args.candidate).read_text())] if args.candidate
             else collect_candidates())
    if not cands:
        raise SystemExit("no candidates")
    # rank by independently evaluated fast15 R_phi
    fe = F.FastEval()
    for cd in cands:
        k = tuple(tuple(int(x) for x in row) for row in cd["key"])
        cd["_fast"] = fe.eval_key(k, order=[int(x) for x in cd["order"]])["R_phi"]
    cands.sort(key=lambda d: d["_fast"])
    cand = cands[0]
    K = [[int(x) for x in r] for r in cand["key"]]
    order = [int(x) for x in cand["order"]]
    out = {"phase": 69, "worker": "c7-pod-e/p69-w1", "candidate_source": cand["source"],
           "candidate_tag": cand.get("tag"), "K": K, "order": order,
           "n_candidates_compared": len(cands),
           "search_reported_R_phi": cand.get("reported_R_phi"),
           "search_reported_D": cand.get("reported_D"),
           "baseline_R_phi_float": BASELINE_RPHI,
           "baseline_R_phi_exact_decimal": str(BASELINE_DEC)}
    key = E.rref_key(K, 15, 5)
    out["rref"] = [list(r) for r in key]
    out["is_rref"] = (key == tuple(tuple(r) for r in K))
    out["rank"] = int(E.rank_mod7(K))
    out["bad_n15eval"] = int(E.bad_count(K))
    out["bad_mask"] = int(F.HittingMasks().bad_count(K))
    out["hitting_nonzero_total"] = 16806
    out["hitting_ok"] = (out["bad_n15eval"] == 0 and out["bad_mask"] == 0)
    D1, wt1, w1 = E.build_D_fast(np.asarray(key, dtype=np.int16), 15, (7, 8), return_weights=True)
    D2, wt2 = E.build_D_fast(np.asarray(key, dtype=np.int16), 15, (8, 7))
    D3, wt3 = F.build_D_rref(key, 15)
    out["D_size_mitm_7_8"] = len(D1)
    out["D_size_mitm_8_7"] = len(D2)
    out["D_size_rref_mitm"] = len(D3)
    s1 = set(map(tuple, D1.tolist())); s2 = set(map(tuple, D2.tolist()))
    s3 = set(map(tuple, D3.tolist()))
    out["D_sets_equal_7_8_vs_8_7_vs_rref"] = (s1 == s2 == s3)
    out["D_weight_histogram"] = {str(i): int(c) for i, c in enumerate(np.bincount(wt1))}
    # direct 3^15 enumeration
    t = time.time()
    Dd, wtd = V.direct_signed_kernel(key)
    out["D_direct_3^15_size"] = len(Dd)
    out["D_direct_equals_mitm"] = (set(map(tuple, Dd.tolist())) == s1)
    out["D_direct_wall_s"] = time.time() - t
    # stats: phase65 evaluator, fast15, independent lib_eval
    ev = E.Evaluator()
    r_ref = ev.eval_key(key, order=order, want_levels=True)
    r_fast = fe.eval_key(key, order=order, want_levels=True)
    D_l2 = L2.signed_kernel_mitm([list(r) for r in key], split=7)
    if order != list(range(15)):
        D_l2o = [(tuple(d[c] for c in order), w) for d, w in D_l2]
    else:
        D_l2o = D_l2
    st2 = L2.sequential_stats(D_l2o, n=15)
    out["lib_eval_independent"] = {k: st2[k] for k in
                                   ("D_size", "Z", "E_a", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")}
    metrics = ("D_size", "Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")
    out["n15eval_ref"] = {k: r_ref[k] for k in metrics}
    out["fast15"] = {k: r_fast[k] for k in metrics}
    out["max_abs_diff_fast_vs_n15eval"] = max(abs(r_fast[k] - r_ref[k]) for k in
                                              ("Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"))
    k2 = {"Ea": "E_a"}
    out["max_abs_diff_libeval_vs_n15eval"] = max(abs(st2[k2.get(k, k)] - r_ref[k]) for k in
                                                  ("Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"))
    # 60-digit Decimal for candidate and baseline key
    t = time.time()
    dcand = V.decimal_stats(key, order, 60)
    dbase = V.decimal_stats(E.rref_key(BASELINE_K, 15, 5), list(range(15)), 60)
    out["decimal_60"] = {
        "candidate": {k: str(v) for k, v in dcand.items()},
        "baseline": {k: str(v) for k, v in dbase.items()},
        "candidate_R_phi_float": float(dcand["R_phi"]),
        "baseline_R_phi_float": float(dbase["R_phi"]),
        "baseline_matches_hardcoded_exact": abs(dbase["R_phi"] - BASELINE_DEC) < Decimal("1e-58"),
        "wall_s": time.time() - t,
    }
    d = out["decimal_60"]
    out["candidate_below_baseline_decimal"] = bool(Decimal(d["candidate"]["R_phi"]) < dbase["R_phi"])
    out["candidate_minus_baseline_decimal"] = str(Decimal(d["candidate"]["R_phi"]) - dbase["R_phi"])
    out["candidate_le_zero"] = bool(Decimal(d["candidate"]["R_phi"]) <= 0)
    out["candidate_equals_baseline_within_float_noise"] = bool(
        abs(float(dcand["R_phi"]) - float(dbase["R_phi"])) < 1e-13)
    # normalized identity-order RREF record (permute columns by evaluation order)
    Kn_raw = [[K[r][order[j]] for j in range(15)] for r in range(5)]
    keyn = E.rref_key(Kn_raw, 15, 5)
    out["normalized_RREF_rows_identity_order"] = [list(r) for r in keyn] if keyn else None
    out["normalized_rank"] = int(E.rank_mod7(Kn_raw))
    out["normalized_bad_n15eval"] = int(E.bad_count(Kn_raw))
    out["normalized_is_hitting"] = (out["normalized_bad_n15eval"] == 0)
    rn_ref = ev.eval_key(keyn, order=list(range(15))) if keyn is not None else None
    rn_fast = fe.eval_key(keyn, order=list(range(15))) if keyn is not None else None
    dn = V.decimal_stats(keyn, list(range(15)), 60) if keyn is not None else None
    out["normalized_identity_metrics"] = {
        "n15eval": {k: rn_ref[k] for k in metrics} if rn_ref else None,
        "fast15": {k: rn_fast[k] for k in metrics} if rn_fast else None,
        "decimal_R_phi_str": str(dn["R_phi"]) if dn else None,
        "R_phi_matches_permuted_decimal": bool(
            dn is not None and abs(dn["R_phi"] - dcand["R_phi"]) < Decimal("1e-45")),
    }
    out["all_validation_checks_ok"] = bool(
        out["rank"] == 5 and out["is_rref"] and out["hitting_ok"] and
        out["D_sets_equal_7_8_vs_8_7_vs_rref"] and out["D_direct_equals_mitm"] and
        out["max_abs_diff_fast_vs_n15eval"] < 1e-11 and
        out["max_abs_diff_libeval_vs_n15eval"] < 1e-11 and
        d["baseline_matches_hardcoded_exact"] and
        out["normalized_rank"] == 5 and out["normalized_is_hitting"] and
        out["normalized_identity_metrics"]["R_phi_matches_permuted_decimal"])
    out["wall_s"] = time.time() - t0
    (OUT / args.out).write_text(json.dumps(clean(out), indent=1))
    print("source", cand["source"], "tag", cand.get("tag"))
    print("rank", out["rank"], "is_rref", out["is_rref"], "bad", out["bad_n15eval"],
          "/16806", "D", len(D1), "Ddirect", len(Dd), "Ddirect==MITM", out["D_direct_equals_mitm"])
    print("R_phi ref %.17g fast %.17g" % (r_ref["R_phi"], r_fast["R_phi"]))
    print("R2 %.17g RJ %.17g Rfull %.17g H-L %.17g" %
          (r_ref["R2"], r_ref["R_J"], r_ref["R_full"], r_ref["HminusL"]))
    print("Decimal60 candidate R_phi", d["candidate"]["R_phi"])
    print("Decimal60 baseline  R_phi", d["baseline"]["R_phi"])
    print("candidate - baseline (Decimal):", out["candidate_minus_baseline_decimal"])
    print("below baseline:", out["candidate_below_baseline_decimal"],
          "<=0:", out["candidate_le_zero"])
    print("max diffs fast/ref %.3g lib/ref %.3g" %
          (out["max_abs_diff_fast_vs_n15eval"], out["max_abs_diff_libeval_vs_n15eval"]))
    print("normalized identity RREF:", out["normalized_RREF_rows_identity_order"])
    print("all_validation_checks_ok", out["all_validation_checks_ok"], "wall", round(out["wall_s"], 2))


if __name__ == "__main__":
    main()
