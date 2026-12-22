#!/usr/bin/env python3
"""c7-e-w5 Phase 73 independent PTC audit: n21 D7317 baseline.

Independent implementation (own audit_lib.py + crosscheck.py; no w1/w2 code):
  * F7 RREF / rank / pivots; verify K is canonical RREF
  * exhaustive hitting over all 7^7 = 823543 coefficient tuples (bad 0/823542)
  * exact D = ker(K) cap {-1,0,1}^21 by MITM at six splits (all lex-equal)
  * independent exact D by nullspace enumeration over 3^14 free assignments
  * independent exact weight-histogram DP over the full syndrome group F7^7
  * float64 and Decimal70 sequential prefix-trie metrics (+ per-level)
  * separate pure-Python recursive PTC evaluator cross-check
  * comparison against PHASE73_BRIEF-pinned baseline values and Phase72 w1
    candidate-validation float64 renders
  * exact improvement over prior n21 D6207 product baseline.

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


def main():
    t0 = time.time()
    report = {
        "auditor": "c7-e-w5 (p73-w5)",
        "phase": 73,
        "pod": "pod_e_entropy",
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "independence": ("own F7 RREF, exhaustive hitting, box/MITM D at six "
                         "splits, nullspace-enumeration D over 3^14 free "
                         "assignments, full-syndrome DP weight histogram, float "
                         "trie, Decimal70 trie, pure-Python recursive evaluator; "
                         "no w1/w2 search code"),
    }
    print("== Phase 73 c7-e-w5 independent PTC baseline audit (n21 D7317) ==", flush=True)
    print("python", sys.version.split()[0], "numpy", np.__version__, flush=True)

    claim = dict(al.PHASE73_BASELINE_CLAIMS["n21_D7317"])
    K = [[int(v) % al.P for v in row] for row in al.K21_D7317]
    rref, piv = al.rref_mod7(K)
    n = len(K[0])
    rec = {
        "name": "n21_D7317", "n": n, "K_input": K, "K_rref": rref,
        "rank": len(rref), "pivots": piv, "K_is_RREF": rref == K,
    }
    print(f"  n={n} rank={len(rref)} pivots={piv} K_is_RREF={rec['K_is_RREF']}", flush=True)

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

    # --- compare brief / w1 claims --------------------------------------
    cc = {}
    okc = True

    def chk(name, claimed, computed, tol):
        nonlocal okc
        diff = abs(float(computed) - float(claimed))
        passed = bool(diff <= tol)
        cc[name] = {"claimed": claimed, "computed": float(computed),
                    "abs_diff": diff, "tol": tol, "agree": passed}
        okc = okc and passed

    # R_phi: brief gives a range [lower, upper]; w1 float render is lower.
    lo, hi = claim["R_phi_lower"], claim["R_phi_upper"]
    rf = float(st["R_phi"])
    in_range = bool(lo - 1e-12 <= rf <= hi + 1e-12)
    cc["R_phi_brief_range"] = {"claimed_range": [lo, hi], "computed_float": rf,
                               "computed_decimal70": al.dec_to_str(td["R_phi"]),
                               "in_range_plus_1e-12": in_range}
    okc = okc and in_range
    chk("R_phi_w1", claim["R_phi_w1"], st["R_phi"], 1e-10)
    chk("R2_brief", claim["R2_brief"], st["R2"], 1e-11)
    chk("R2_w1", claim["R2_w1"], st["R2"], 1e-10)
    chk("R_J_brief", claim["R_J_brief"], st["R_J"], 1e-11)
    chk("R_J_w1", claim["R_J_w1"], st["R_J"], 1e-10)
    chk("R_full_brief", claim["R_full_brief"], st["R_full"], 1e-11)
    chk("R_full_w1", claim["R_full_w1"], st["R_full"], 1e-10)
    chk("Ea_brief", claim["Ea_brief"], st["Ea"], 1e-11)
    chk("Ea_w1", claim["Ea_w1"], st["Ea"], 1e-10)
    chk("target_brief", claim["target_brief"], st["target"], 1e-11)
    chk("target_w1", claim["target_w1"], st["target"], 1e-10)
    chk("C_full_brief", claim["C_full_brief"], st["C_full"], 1e-13)
    chk("C_full_w1", claim["C_full_w1"], st["C_full"], 1e-10)
    chk("Z_brief", claim["Z_brief"], st["Z"], 1e-11)
    chk("Z_w1", claim["Z_w1"], st["Z"], 1e-10)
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
        "brief_and_w1_float_claims_agree": bool(okc),
    }
    rec["claims_structural"] = structural

    # --- exact improvement vs prior n21 D6207 product baseline -----------
    getcontext().prec = 70
    old = Decimal(al.OLD_N21_R_PHI_DEC70)
    delta = old - td["R_phi"]
    rec["vs_prior_n21_D6207"] = {
        "old_R_phi_decimal70": al.OLD_N21_R_PHI_DEC70,
        "new_R_phi_decimal70": al.dec_to_str(td["R_phi"]),
        "improvement_old_minus_new": al.dec_to_str(delta),
        "strictly_better": bool(delta > Decimal("1e-50")),
        "brief_claimed_improvement": 0.003188862481,
        "float_improvement": float(delta),
        "delta_R2_old_minus_new": al.dec_to_str(
            Decimal("0.602259567593624873056207582478115411071384964887474165478092817839151") - td["R2"]),
        "R2_worse_than_old": bool(td["R2"] > Decimal("0.6022595675936300")),
    }

    all_ok = bool(all(structural.values()))
    rec["all_claims_agree"] = all_ok
    rec["verdict"] = "PASS" if all_ok else "FAIL"
    rec["wall_seconds"] = round(time.time() - t0, 3)
    report["baseline_n21_D7317"] = rec
    report["overall_pass"] = all_ok
    report["wall_seconds"] = round(time.time() - t0, 3)

    outp = OUT / "ptc_phase73_baseline_audit.json"
    outp.write_text(json.dumps(report, indent=1,
                               default=lambda o: format(o, "f") if isinstance(o, Decimal) else o))
    print("\n-- claims --", flush=True)
    for k, v in cc.items():
        if isinstance(v, dict) and "agree" in v:
            print(f"  {k}: agree={v['agree']} claimed={v['claimed']} computed={v.get('computed', v.get('computed_float'))} diff={v['abs_diff']:.3e}", flush=True)
        else:
            print(f"  {k}: {v}", flush=True)
    print("  structural:", json.dumps(structural), flush=True)
    print("\n-- decimal70 --", flush=True)
    for k in DEC_KEYS:
        print(f"  {k} = {rec['stats_decimal70'][k]}", flush=True)
    print("-- float --", flush=True)
    for k in NUM_KEYS:
        print(f"  {k} = {st[k]!r}", flush=True)
    print("-- vs prior n21 D6207 --", flush=True)
    print(json.dumps(rec["vs_prior_n21_D6207"], indent=1), flush=True)
    print("\nOVERALL_BASELINE:", "PASS" if report["overall_pass"] else "FAIL",
          "wall", report["wall_seconds"], "s", flush=True)
    print("wrote", outp, flush=True)
    return 0 if report["overall_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
