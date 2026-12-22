#!/usr/bin/env python3
"""c7-e-w5 Phase 74 independent PTC audit: current n21 ordered D7317 baseline.

Independent implementation (own audit_lib.py + crosscheck.py; no w1/w2/w3 code):
  * F7 RREF / rank / pivots; verify K is canonical RREF
  * exhaustive hitting over all 7^7 = 823543 coefficient tuples (bad 0/823542)
  * exact D = ker(K) cap {-1,0,1}^21 by MITM at six splits (all lex-equal)
  * independent exact D by nullspace enumeration over 3^14 free assignments
  * independent exact weight-histogram DP over the full syndrome group F7^7
  * float64 and Decimal70 sequential prefix-trie metrics (+ per-level)
  * separate pure-Python recursive PTC evaluator cross-check
  * comparison against PHASE74_BRIEF-pinned Decimal70 and float claims
  * check of the permuted Phase73 D7317 baseline and its one-entry RREF variant
  * exact improvement over the original-order Phase73 D7317 baseline.

Writes only under members/c7-e-w5/outputs/.
"""
from __future__ import annotations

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
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402
import crosscheck as xcheck  # noqa: E402

NUM_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
DEC_KEYS = NUM_KEYS + ["H", "lnZ", "pi", "u", "theta"]

PHASE73_ORIGINAL = {
    "R_phi": "0.969450504132569365983096215693777508963289393326413803514678032092362",
    "R2": "0.610968499083767203078104455065716654542623080765226625270470733703365",
    "R_J": "0.448792456565708201327888878236924887160111683110394774017902509109311",
    "R_full": "-0.419082599290450171642647637737714910408120834064333623340635187083362",
}


def dec_abs_diff(a: str, b: str) -> str:
    getcontext().prec = 80
    return al.dec_to_str(abs(Decimal(a) - Decimal(b)))


def main():
    t0 = time.time()
    report = {
        "auditor": "c7-e-w5 (p74-w5)",
        "phase": 74,
        "pod": "pod_e_entropy",
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "independence": ("own F7 RREF, exhaustive hitting, box/MITM D at six "
                         "splits, nullspace-enumeration D over 3^14 free "
                         "assignments, full-syndrome DP weight histogram, float "
                         "trie, Decimal70 trie, pure-Python recursive evaluator; "
                         "no w1/w2/w3 search code"),
    }
    print("== Phase 74 c7-e-w5 independent PTC baseline audit (n21 ordered D7317) ==", flush=True)
    print("python", sys.version.split()[0], "numpy", np.__version__, flush=True)

    claim = dict(al.PHASE74_BASELINE_CLAIMS["n21_ordered_D7317"])
    K = [[int(v) % al.P for v in row] for row in al.K21_ORDERED]
    rref, piv = al.rref_mod7(K)
    n = len(K[0])
    rec = {
        "name": "n21_ordered_D7317", "n": n, "K_input": K, "K_rref": rref,
        "rank": len(rref), "pivots": piv, "K_is_RREF": rref == K,
    }
    print(f"  n={n} rank={len(rref)} pivots={piv} K_is_RREF={rec['K_is_RREF']}", flush=True)

    # --- permutation-equivalence with Phase73 D7317 baseline ---------------
    Kold_perm = [[row[j] for j in al.ORDERED_PERM] for row in al.K21_D7317]
    Rperm, pperm = al.rref_mod7(Kold_perm)
    diffs = []
    for i in range(len(rref)):
        for j in range(n):
            if Rperm[i][j] != rref[i][j]:
                diffs.append({"row": i, "col": j, "rref_permuted_phase73": Rperm[i][j],
                              "brief_pinned_ordered": rref[i][j]})
    rec["phase73_permutation_check"] = {
        "perm": al.ORDERED_PERM,
        "rref_of_phase73_K_columns_permuted_equals_brief_K": bool(Rperm == rref),
        "pivots_equal": bool(pperm == piv),
        "differences": diffs,
        "interpretation": ("permuted Phase73 K RREF equals brief-pinned ordered row "
                           "except row 5 col 11 (1 vs 6); Phase73 records this as the "
                           "w2 sign-flip-equivalent copy with R_phi ...081021 vs ...081022"),
    }
    print(f"  perm check: equal={Rperm == rref} diffs={diffs}", flush=True)

    # --- exhaustive hitting over all 7^rank words -------------------------
    th = time.time()
    hit = al.hitting_brute(rref)
    rec["hitting"] = hit
    print(f"  hitting: bad={hit['bad_nonzero']}/{hit['nonzero_words']} "
          f"(total {hit['total_words']}) in {time.time()-th:.2f}s", flush=True)

    # --- D by MITM at several splits --------------------------------------
    splits = [10, 11, 9, 12, 8, 13]
    Ds = {}
    for sp in splits:
        Ds[sp] = al.build_D_mitm(rref, split_left=sp)
    base = Ds[splits[0]]
    rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(base, D) for D in Ds.values())
    rec["D_digest_lex"] = al.D_digest_lex(base)
    rec["D_digest_lex_by_split"] = {str(sp): al.D_digest_lex(D) for sp, D in Ds.items()}
    rec["D"] = int(len(base))
    rec["D_validity"] = al.D_valid(rref, base)
    wh = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
    rec["D_weight_histogram"] = wh
    print(f"  D_mitm: size={rec['D']} splits={rec['D_splits']} "
          f"all_equal={rec['D_splits_all_equal_lex']} digest={rec['D_digest_lex']}", flush=True)
    print(f"  D_valid: {rec['D_validity']}", flush=True)

    # --- independent D by nullspace enumeration over 3^14 assignments ----
    te = time.time()
    Dbr = al.build_D_nullspace_enum(rref)
    rec["D_nullspace_enum_size"] = int(len(Dbr))
    rec["D_nullspace_enum_equals_mitm_lex"] = al.D_sets_equal_lex(base, Dbr)
    rec["D_nullspace_enum_digest_lex"] = al.D_digest_lex(Dbr)
    rec["D_nullspace_enum_valid"] = al.D_valid(rref, Dbr)
    rec["nullspace_enum_wall_seconds"] = round(time.time() - te, 3)
    print(f"  D_enum: size={rec['D_nullspace_enum_size']} "
          f"equals_mitm={rec['D_nullspace_enum_equals_mitm_lex']} "
          f"valid={rec['D_nullspace_enum_valid']['all_valid']} "
          f"wall={rec['nullspace_enum_wall_seconds']}s", flush=True)

    # --- independent exact weight-histogram DP over F7^7 -----------------
    tdp = time.time()
    dp_hist = al.weight_hist_dp_dense(rref, verbose=True)
    rec["D_weight_histogram_dp"] = {str(k): v for k, v in dp_hist.items()}
    rec["D_weight_histogram_dp_matches_mitm"] = (dp_hist == al.weight_hist(base))
    rec["D_size_dp"] = int(sum(dp_hist.values()))
    rec["D_size_dp_matches_mitm"] = rec["D_size_dp"] == rec["D"]
    rec["dp_wall_seconds"] = round(time.time() - tdp, 3)
    print(f"  DP: size={rec['D_size_dp']} hist_matches={rec['D_weight_histogram_dp_matches_mitm']} "
          f"wall={rec['dp_wall_seconds']}s", flush=True)

    # --- float64 trie ------------------------------------------------
    st = al.trie_float(base, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    rec["levels_float"] = levels

    # --- Decimal70 trie ---------------------------------------------
    td = al.trie_decimal(base, prec=70)
    rec["stats_decimal70"] = {k: al.dec_to_str(td[k]) for k in DEC_KEYS}

    # --- independent pure-Python recursive evaluator ----------------
    xl = xcheck.recursive_eval_levels(base)
    xd = {
        "R_phi": abs(xl["R_phi"] - st["R_phi"]),
        "R2": abs(xl["R2"] - st["R2"]),
        "R_J": abs(xl["R_J"] - st["R_J"]),
        "R_full": abs(xl["R_full"] - st["R_full"]),
        "sum_EH_vs_H": abs(xl["sum_EH"] - xl["H"]),
        "max_level_EC_diff_vs_trie": float(np.max(np.abs(np.array(xl["EC"]) - np.array(levels["EC"])))),
        "max_level_EH_diff_vs_trie": float(np.max(np.abs(np.array(xl["EH"]) - np.array(levels["EH"])))),
    }
    rec["crosscheck_recursive"] = {
        "R_phi": xl["R_phi"], "R2": xl["R2"], "R_J": xl["R_J"],
        "abs_diffs_vs_trie_float": xd,
        "all_agree_1e-11": bool(all(v <= 1e-11 for v in xd.values())),
    }

    # --- compare brief Decimal70 and float claims ------------------------
    cc = {}
    okc = True
    for k in ("R_phi", "R2", "R_J", "R_full"):
        claim_s = claim[k + "_decimal70"]
        comp_s = rec["stats_decimal70"][k]
        diff_s = dec_abs_diff(claim_s, comp_s)
        # allow only rounding in the last ~2 digits of a 69-digit Decimal
        passed = bool(Decimal(diff_s) <= Decimal("1e-66"))
        cc[k + "_decimal70"] = {"claimed": claim_s, "computed": comp_s,
                                "abs_diff": diff_s, "tol": "1e-66", "agree": passed}
        okc = okc and passed

    def chk_range(name, lo, hi, computed, tol=1e-12):
        nonlocal okc
        cf = float(computed)
        passed = bool(lo - tol <= cf <= hi + tol)
        cc[name] = {"claimed_range": [lo, hi], "computed_float": cf,
                    "tol": tol, "in_range": passed}
        okc = okc and passed

    chk_range("R_phi_brief_range", claim["R_phi_brief_low"], claim["R_phi_brief_high"], st["R_phi"])
    chk_range("R2_brief_range", claim["R2_brief_low"], claim["R2_brief_high"], st["R2"])
    chk_range("R_J_brief_range", claim["R_J_brief_low"], claim["R_J_brief_high"], st["R_J"])

    def chk(name, claimed, computed, tol):
        nonlocal okc
        diff = abs(float(computed) - float(claimed))
        passed = bool(diff <= tol)
        cc[name] = {"claimed": claimed, "computed": float(computed),
                    "abs_diff": diff, "tol": tol, "agree": passed}
        okc = okc and passed

    chk("R_full_brief", claim["R_full_brief"], st["R_full"], 1e-12)
    chk("Ea_brief", claim["Ea_brief"], st["Ea"], 1e-11)
    chk("target_brief", claim["target_brief"], st["target"], 1e-11)
    chk("C_full_brief", claim["C_full_brief"], st["C_full"], 1e-13)
    chk("Z_brief", claim["Z_brief"], st["Z"], 1e-11)
    rec["claims_float"] = cc

    structural = {
        "n": n == claim["n"],
        "rank": len(rref) == claim["rank"],
        "pivots": piv == claim["pivots"],
        "D": rec["D"] == claim["D"],
        "bad": hit["bad_nonzero"] == claim["bad"],
        "nonzero_words": hit["nonzero_words"] == claim["nonzero_words"],
        "K_is_RREF": rec["K_is_RREF"],
        "D_valid": rec["D_validity"]["all_valid"],
        "D_splits_equal": rec["D_splits_all_equal_lex"],
        "D_nullspace_enum_equals_mitm": rec["D_nullspace_enum_equals_mitm_lex"],
        "D_nullspace_enum_valid": rec["D_nullspace_enum_valid"]["all_valid"],
        "D_dp_histogram_matches": rec["D_weight_histogram_dp_matches_mitm"],
        "D_dp_size_matches": rec["D_size_dp_matches_mitm"],
        "recursive_eval_agrees": rec["crosscheck_recursive"]["all_agree_1e-11"],
        "brief_decimal70_and_float_claims_agree": bool(okc),
    }
    rec["claims_structural"] = structural

    # --- exact improvement vs original-order Phase73 D7317 baseline ------
    getcontext().prec = 70
    delta = Decimal(PHASE73_ORIGINAL["R_phi"]) - td["R_phi"]
    rec["vs_original_order_phase73"] = {
        "original_R_phi_decimal70": PHASE73_ORIGINAL["R_phi"],
        "ordered_R_phi_decimal70": al.dec_to_str(td["R_phi"]),
        "improvement_original_minus_ordered": al.dec_to_str(delta),
        "strictly_better": bool(delta > Decimal("1e-50")),
        "float_improvement": float(delta),
        "original_R2_decimal70": PHASE73_ORIGINAL["R2"],
        "delta_R2_original_minus_ordered": al.dec_to_str(Decimal(PHASE73_ORIGINAL["R2"]) - td["R2"]),
        "R2_worse_than_original": bool(td["R2"] > Decimal(PHASE73_ORIGINAL["R2"])),
        "original_R_J_decimal70": PHASE73_ORIGINAL["R_J"],
        "delta_RJ_original_minus_ordered": al.dec_to_str(Decimal(PHASE73_ORIGINAL["R_J"]) - td["R_J"]),
        "original_R_full_decimal70": PHASE73_ORIGINAL["R_full"],
        "delta_Rfull_original_minus_ordered": al.dec_to_str(Decimal(PHASE73_ORIGINAL["R_full"]) - td["R_full"]),
    }

    # --- Phase73 hillclimb RREF variant (row 5 col 11 = 1) check ----------
    tvar = time.time()
    Kvar = [row[:] for row in K]
    Kvar[5][11] = 1
    Rvar, pvar = al.rref_mod7(Kvar)
    Dvar = al.build_D_mitm(Rvar, split_left=10)
    whvar = al.weight_hist(Dvar)
    stvar = al.trie_float(Dvar)
    tdvar = al.trie_decimal(Dvar, prec=70)
    rec["phase73_hillclimb_variant_row5_col11_1"] = {
        "K": Kvar, "K_is_RREF": bool(Rvar == Kvar), "pivots": pvar,
        "hitting_bad_nonzero": al.hitting_brute(Rvar)["bad_nonzero"],
        "D": int(len(Dvar)),
        "D_digest_lex": al.D_digest_lex(Dvar),
        "D_weight_histogram_equals_brief_K": bool(whvar == al.weight_hist(base)),
        "stats_float": stvar,
        "stats_decimal70": {k: al.dec_to_str(tdvar[k]) for k in DEC_KEYS},
        "R_phi_difference_vs_brief_K": dec_abs_diff(
            rec["stats_decimal70"]["R_phi"], al.dec_to_str(tdvar["R_phi"])),
        "D_digest_equals_brief_K": bool(al.D_digest_lex(Dvar) == rec["D_digest_lex"]),
        "wall_seconds": round(time.time() - tvar, 3),
    }

    all_ok = bool(all(structural.values()))
    rec["all_claims_agree"] = all_ok
    rec["verdict"] = "PASS" if all_ok else "FAIL"
    rec["wall_seconds"] = round(time.time() - t0, 3)
    report["baseline_n21_ordered_D7317"] = rec
    report["overall_pass"] = all_ok
    report["wall_seconds"] = round(time.time() - t0, 3)

    outp = OUT / "ptc_phase74_baseline_audit.json"
    outp.write_text(json.dumps(report, indent=1,
                               default=lambda o: format(o, "f") if isinstance(o, Decimal) else o))
    print("\n-- claims --", flush=True)
    for k, v in cc.items():
        print(f"  {k}: {v}", flush=True)
    print("  structural:", json.dumps(structural), flush=True)
    print("\n-- decimal70 --", flush=True)
    for k in DEC_KEYS:
        print(f"  {k} = {rec['stats_decimal70'][k]}", flush=True)
    print("-- float --", flush=True)
    for k in NUM_KEYS:
        print(f"  {k} = {st[k]!r}", flush=True)
    print("-- vs original-order Phase73 D7317 --", flush=True)
    print(json.dumps(rec["vs_original_order_phase73"], indent=1), flush=True)
    print("-- Phase73 hillclimb variant row5 col11=1 --", flush=True)
    vv = rec["phase73_hillclimb_variant_row5_col11_1"]
    print("  D=%s D_digest_eq=%s hist_eq=%s R_phi_dec70_diff=%s" % (
        vv["D"], vv["D_digest_equals_brief_K"], vv["D_weight_histogram_equals_brief_K"],
        vv["R_phi_difference_vs_brief_K"]), flush=True)
    print("\nOVERALL_BASELINE:", "PASS" if report["overall_pass"] else "FAIL",
          "wall", report["wall_seconds"], "s", flush=True)
    print("wrote", outp, flush=True)
    return 0 if report["overall_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
