#!/usr/bin/env python3
"""Phase 80 c7-pod-e/p80-w5 independent PTC audit: n21 D7721 baseline.

Independent implementation (own audit_lib.py + crosscheck.py; no w1/w2/w3 code):
  * F7 RREF / rank / pivots; verify K is canonical RREF
  * exhaustive hitting over all 7^7=823543 coefficient tuples (bad 0/823542)
  * exact D = ker(K) cap {-1,0,1}^21 by MITM at six splits
  * independent exact D by nullspace enumeration over 3^14 free assignments
  * independent exact weight-histogram DP over full syndrome group F7^7
  * float64 and Decimal100 sequential prefix-trie metrics
  * separate pure-Python recursive PTC evaluator cross-check
  * compare against PHASE80_BRIEF-pinned claims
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
import p80_lib as p80  # noqa: E402

NUM_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
DEC_KEYS = NUM_KEYS + ["H", "lnZ", "pi", "u", "theta"]


def main():
    t0 = time.time()
    report = {
        "auditor": "c7-pod-e/p80-w5 (c7-e-w5)",
        "phase": 80,
        "pod": "pod_e_entropy",
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "independence": ("own F7 RREF, exhaustive hitting, box/MITM D at six "
                         "splits, nullspace-enumeration D, full-syndrome DP "
                         "weight histogram, float trie, Decimal100 trie, "
                         "pure-Python recursive evaluator; no w1/w2/w3 search code"),
    }
    print("== Phase 80 p80-w5 independent PTC baseline audit (n21 D7721) ==", flush=True)
    print("python", sys.version.split()[0], "numpy", np.__version__, flush=True)
    claim = dict(p80.PHASE80_BASELINE_CLAIMS["n21_D7721"])
    K = [[int(v) % al.P for v in row] for row in p80.K21_D7721]
    rref, piv = al.rref_mod7(K)
    n = len(K[0])
    rec = {
        "name": "n21_D7721", "n": n, "K_input": K, "K_rref": rref,
        "rank": len(rref), "pivots": piv, "K_is_RREF": rref == K,
    }
    print(f"  n={n} rank={len(rref)} pivots={piv} K_is_RREF={rec['K_is_RREF']}", flush=True)

    th = time.time()
    hit = al.hitting_brute(rref)
    rec["hitting"] = hit
    print(f"  hitting: bad={hit['bad_nonzero']}/{hit['nonzero_words']} "
          f"(total {hit['total_words']}) in {time.time()-th:.2f}s", flush=True)

    splits = [10, 11, 9, 12, 8, 13]
    Ds = {}
    for sp in splits:
        Ds[sp] = al.build_D_mitm(rref, split_left=sp)
    base = Ds[splits[0]]
    rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(base, D) for D in Ds.values())
    rec["D_digest_lex"] = al.D_digest_lex(base)
    rec["D"] = int(len(base))
    rec["D_validity"] = al.D_valid(rref, base)
    wh = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
    rec["D_weight_histogram"] = wh
    print(f"  D_mitm: size={rec['D']} splits={rec['D_splits']} "
          f"all_equal={rec['D_splits_all_equal_lex']} digest={rec['D_digest_lex']}", flush=True)
    print(f"  D_valid: {rec['D_validity']}", flush=True)

    te = time.time()
    Dbr = al.build_D_nullspace_enum(rref)
    rec["D_nullspace_enum_size"] = int(len(Dbr))
    rec["D_nullspace_enum_equals_mitm_lex"] = al.D_sets_equal_lex(base, Dbr)
    rec["D_nullspace_enum_digest_lex"] = al.D_digest_lex(Dbr)
    rec["D_nullspace_enum_valid"] = al.D_valid(rref, Dbr)
    rec["nullspace_enum_wall_seconds"] = round(time.time() - te, 3)
    print(f"  D_enum: size={rec['D_nullspace_enum_size']} "
          f"equals_mitm={rec['D_nullspace_enum_equals_mitm_lex']} "
          f"valid={rec['D_nullspace_enum_valid']['all_valid']} wall={rec['nullspace_enum_wall_seconds']}s", flush=True)

    tdp = time.time()
    dp_hist = al.weight_hist_dp_dense(rref, verbose=False)
    rec["D_weight_histogram_dp"] = {str(k): v for k, v in dp_hist.items()}
    rec["D_weight_histogram_dp_matches_mitm"] = (dp_hist == al.weight_hist(base))
    rec["D_size_dp"] = int(sum(dp_hist.values()))
    rec["D_size_dp_matches_mitm"] = rec["D_size_dp"] == rec["D"]
    rec["dp_wall_seconds"] = round(time.time() - tdp, 3)
    print(f"  DP: size={rec['D_size_dp']} hist_matches={rec['D_weight_histogram_dp_matches_mitm']} "
          f"wall={rec['dp_wall_seconds']}s", flush=True)

    st = al.trie_float(base, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    rec["levels_float"] = levels

    td = al.trie_decimal(base, prec=100)
    rec["stats_decimal100"] = {k: al.dec_to_str(td[k]) for k in DEC_KEYS}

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

    getcontext().prec = 120
    cc = {}
    okc = True
    claim_dec = Decimal(claim["R_phi_decimal100"])
    diff = abs(td["R_phi"] - claim_dec)
    passed = bool(diff <= Decimal("1e-90"))
    cc["R_phi_brief_decimal100"] = {
        "claimed": claim["R_phi_decimal100"], "computed": al.dec_to_str(td["R_phi"]),
        "abs_diff": al.dec_to_str(diff), "tol": "1e-90", "agree": passed}
    okc = okc and passed
    claim_dec80 = Decimal(claim["R_phi_decimal80"])
    diff80 = abs(td["R_phi"] - claim_dec80)
    passed80 = bool(diff80 <= Decimal("1e-60"))
    cc["R_phi_brief_decimal80"] = {
        "claimed": claim["R_phi_decimal80"], "computed": al.dec_to_str(td["R_phi"]),
        "abs_diff": al.dec_to_str(diff80), "tol": "1e-60", "agree": passed80}
    okc = okc and passed80
    claim_r2 = Decimal(claim["R2_decimal100"])
    diff_r2 = abs(td["R2"] - claim_r2)
    passed_r2 = bool(diff_r2 <= Decimal("1e-90"))
    cc["R2_brief_decimal100"] = {
        "claimed": claim["R2_decimal100"], "computed": al.dec_to_str(td["R2"]),
        "abs_diff": al.dec_to_str(diff_r2), "tol": "1e-90", "agree": passed_r2}
    okc = okc and passed_r2

    def chk(name, claimed, computed, tol):
        nonlocal okc
        diff = abs(float(computed) - float(claimed))
        passed = bool(diff <= tol)
        cc[name] = {"claimed": claimed, "computed": float(computed),
                    "abs_diff": diff, "tol": tol, "agree": passed}
        okc = okc and passed

    chk("R_phi_brief_float", claim["R_phi"], st["R_phi"], 1e-12)
    chk("R2_brief", claim["R2"], st["R2"], 1e-12)
    chk("R_J_brief", claim["R_J"], st["R_J"], 1e-12)
    chk("R_full_brief", claim["R_full"], st["R_full"], 1e-12)
    chk("Ea_brief", claim["Ea"], st["Ea"], 1e-11)
    chk("target_brief", claim["target"], st["target"], 1e-11)
    chk("C_full_brief", claim["C_full"], st["C_full"], 1e-13)
    chk("Z_brief", claim["Z"], st["Z"], 1e-11)
    in_range = bool(claim["R_phi_float_low"] <= st["R_phi"] <= claim["R_phi_float_high"])
    cc["R_phi_float_in_brief_range"] = {
        "computed": st["R_phi"], "low": claim["R_phi_float_low"],
        "high": claim["R_phi_float_high"], "agree": in_range}
    okc = okc and in_range
    rec["claims_float_and_decimal"] = cc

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
        "brief_decimal_and_float_claims_agree": bool(okc),
    }
    rec["claims_structural"] = structural

    old_dec = Decimal(p80.PRIOR["n21_D7577_phase77"]["R_phi"])
    rec["vs_prior_distinct_objective"] = {
        "D7577_R_phi": str(old_dec),
        "D7721_better": bool(td["R_phi"] < old_dec),
        "R_phi_positive": bool(td["R_phi"] > 0),
        "R2_positive": bool(td["R2"] > 0),
    }

    all_ok = bool(all(structural.values()))
    rec["all_claims_agree"] = all_ok
    rec["verdict"] = "PASS" if all_ok else "FAIL"
    rec["wall_seconds"] = round(time.time() - t0, 3)
    report["baseline_n21_D7721"] = rec
    report["overall_pass"] = all_ok
    report["wall_seconds"] = round(time.time() - t0, 3)

    outp = OUT / "ptc_phase80_baseline_D7721_audit.json"
    outp.write_text(json.dumps(report, indent=1,
                               default=lambda o: format(o, "f") if isinstance(o, Decimal) else o))
    print("\n-- claims --", flush=True)
    for k, v in cc.items():
        print(f"  {k}: {v}", flush=True)
    print("  structural:", json.dumps(structural), flush=True)
    print("\n-- decimal100 --", flush=True)
    for k in DEC_KEYS:
        print(f"  {k} = {rec['stats_decimal100'][k]}", flush=True)
    print("-- float --", flush=True)
    for k in NUM_KEYS:
        print(f"  {k} = {st[k]!r}", flush=True)
    print("\nOVERALL_BASELINE:", "PASS" if report["overall_pass"] else "FAIL",
          "wall", report["wall_seconds"], "s", flush=True)
    print("wrote", outp, flush=True)
    return 0 if report["overall_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
