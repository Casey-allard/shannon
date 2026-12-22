#!/usr/bin/env python3
"""Phase 83 c7-pod-e/p83-w5 independent PTC audit: n27 D84931 baseline.

Independent implementation (own ptc83_lib.py + ptc83_crosscheck.py; no
w1/w2/w3 search code):
  * parse K27 verbatim from PHASE83_BRIEF.md (right-pad the 7 short rows)
  * F7 RREF / rank / pivots; verify K is canonical RREF
  * exhaustive hitting over all 7^9 = 40,353,607 coefficient tuples (bad 0)
  * exact D = ker(K) cap {-1,0,1}^27 directly by full MITM at split 13/14
  * independent exact D by block product D21 x D6 (D21 verified by six MITM
    splits + nullspace enumeration + dense F7^7 DP; D6 by direct brute /
    MITM splits); lex-equal and digest compare
  * D validity (syndrome zero, box, uniqueness), weight histogram
  * float64 and Decimal160 sequential prefix-trie metrics
  * separate pure-Python recursive PTC evaluator cross-check
  * compare against PHASE83_BRIEF-pinned claims and Phase-81 w5 Decimal120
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
import ptc83_lib as al  # noqa: E402
import ptc83_crosscheck as xcheck  # noqa: E402
import p83_lib as p83  # noqa: E402

NUM_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
DEC_KEYS = NUM_KEYS + ["H", "lnZ", "pi", "u", "theta"]


def main():
    t0 = time.time()
    rep = {
        "auditor": "c7-pod-e/p83-w5 (c7-e-w5)",
        "phase": 83,
        "pod": "pod_e_entropy",
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "phase81_tolerance_note": ("Phase-81 w5 naive Decimal120 trie accumulates ~1e-115 rounding noise; agreement required to 1e-110 on all 10 fields"),
        "independence": ("own F7 RREF, exhaustive hitting, full-n27 MITM D at "
                         "split 13/14, block-product D from independently verified "
                         "D21 x D6, float trie, Decimal160 trie, pure-Python "
                         "recursive evaluator; no w1/w2/w3 search code"),
        "brief_matrix_note": ("PHASE83_BRIEF prints rows 0..6 of K27 with 24 "
                              "entries (3 trailing block zeros omitted) and rows "
                              "7..8 with 27; right-padding rows 0..6 recovers "
                              "blockdiag(K21 D7721, K6best) = the Phase-81-pinned "
                              "canonical RREF; all claims agree"),
    }
    print("== Phase 83 p83-w5 independent PTC audit: n27 baseline ==", flush=True)
    print("python", sys.version.split()[0], "numpy", np.__version__, flush=True)
    claim = dict(p83.STRUCT_CLAIMS)
    claim.update(p83.PHASE83_FLOAT_CLAIMS)
    K = [[int(v) % al.P for v in row] for row in p83.K27_BASELINE]
    rref, piv = al.rref_mod7(K)
    n = len(K[0])
    rec = {
        "name": "n27_baseline_blockdiag_D7721_x_D6best",
        "n": n, "K_input": K, "K_rref": rref,
        "rank": len(rref), "pivots": piv, "K_is_RREF": rref == K,
    }
    print(f"  n={n} rank={len(rref)} pivots={piv} K_is_RREF={rec['K_is_RREF']}", flush=True)

    th = time.time()
    hit = al.hitting_brute(rref)
    rec["hitting"] = hit
    print(f"  hitting: bad={hit['bad_nonzero']}/{hit['nonzero_words']} "
          f"(total {hit['total_words']}) in {time.time()-th:.2f}s", flush=True)

    # ---- block product D21 x D6, each component independently verified ----
    K21 = p83.K21_D7721
    K6 = p83.K6_BEST
    r21, _ = al.rref_mod7(K21)
    r6, _ = al.rref_mod7(K6)
    D21s = {sp: al.build_D_mitm(r21, split_left=sp) for sp in (10, 11, 9, 12, 8, 13)}
    D21 = D21s[10]
    rec["D21"] = {
        "size": int(len(D21)),
        "splits": {str(sp): int(len(d)) for sp, d in D21s.items()},
        "splits_equal_lex": all(al.D_sets_equal_lex(D21, d) for d in D21s.values()),
        "digest_lex": al.D_digest_lex(D21),
        "valid": al.D_valid(r21, D21),
    }
    D21_enum = al.build_D_nullspace_enum(r21)
    rec["D21"]["nullspace_enum_size"] = int(len(D21_enum))
    rec["D21"]["nullspace_enum_equal_lex"] = al.D_sets_equal_lex(D21, D21_enum)
    dp21 = al.weight_hist_dp_dense(r21)
    rec["D21"]["dp_weight_hist_matches"] = (dp21 == al.weight_hist(D21))
    rec["D21"]["dp_size"] = int(sum(dp21.values()))
    print(f"  D21: size={len(D21)} splits_equal={rec['D21']['splits_equal_lex']} "
          f"enum={rec['D21']['nullspace_enum_equal_lex']} "
          f"dp_hist={rec['D21']['dp_weight_hist_matches']} valid={rec['D21']['valid']['all_valid']}", flush=True)

    D6s = {sp: al.build_D_mitm(r6, split_left=sp) for sp in (3, 2, 4)}
    D6 = D6s[3]
    D6b = al.build_D_direct(r6)
    rec["D6"] = {
        "size": int(len(D6)),
        "splits": {str(sp): int(len(d)) for sp, d in D6s.items()},
        "splits_equal_lex": all(al.D_sets_equal_lex(D6, d) for d in D6s.values()),
        "direct_brute_equal_lex": al.D_sets_equal_lex(D6, D6b),
        "direct_brute_size": int(len(D6b)),
        "digest_lex": al.D_digest_lex(D6),
        "valid": al.D_valid(r6, D6),
    }
    print(f"  D6: size={len(D6)} splits_equal={rec['D6']['splits_equal_lex']} "
          f"brute_equal={rec['D6']['direct_brute_equal_lex']} valid={rec['D6']['valid']['all_valid']}", flush=True)

    tprod = time.time()
    Dprod = al.cartesian_D(D21, D6)
    rec["D_block_product"] = {
        "size": int(len(Dprod)), "D21_times_D6": int(len(D21) * len(D6)),
        "digest_lex": al.D_digest_lex(Dprod),
        "valid": al.D_valid(rref, Dprod),
        "weight_histogram": {str(k): v for k, v in sorted(al.weight_hist(Dprod).items())},
        "wall_seconds": round(time.time() - tprod, 3),
    }
    print(f"  D_block_product: size={len(Dprod)} valid={rec['D_block_product']['valid']['all_valid']}", flush=True)

    # ---- direct full n27 MITM at split 13/14 (independent of block structure) ----
    tmiss = time.time()
    D_full = al.build_D_mitm_chunked(rref, 13)
    rec["D_full_mitm"] = {
        "split_left": 13,
        "size": int(len(D_full)),
        "digest_lex": al.D_digest_lex(D_full),
        "valid": al.D_valid(rref, D_full),
        "equals_block_product_lex": al.D_sets_equal_lex(D_full, Dprod),
        "equals_product_digest": al.D_digest_lex(D_full) == al.D_digest_lex(Dprod),
        "wall_seconds": round(time.time() - tmiss, 3),
    }
    print(f"  D_full_mitm: size={len(D_full)} equals_block={rec['D_full_mitm']['equals_block_product_lex']} "
          f"valid={rec['D_full_mitm']['valid']['all_valid']} in {rec['D_full_mitm']['wall_seconds']}s", flush=True)
    base = D_full

    rec["D"] = int(len(base))
    rec["D_digest_lex"] = al.D_digest_lex(base)
    rec["D_validity"] = al.D_valid(rref, base)
    rec["D_weight_histogram"] = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
    h21 = al.weight_hist(D21)
    h6 = al.weight_hist(D6)
    hconv = {}
    for a, ca in h21.items():
        for b, cb in h6.items():
            hconv[a + b] = hconv.get(a + b, 0) + ca * cb
    rec["weight_histogram_convolution_matches"] = (hconv == al.weight_hist(base))
    print(f"  D: size={rec['D']} digest={rec['D_digest_lex']} "
          f"valid={rec['D_validity']['all_valid']} hist_conv={rec['weight_histogram_convolution_matches']}", flush=True)

    # ---- float64 trie ----
    st = al.trie_float(base, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    rec["levels_float"] = levels
    print("  float trie done:", {k: st[k] for k in NUM_KEYS}, flush=True)

    # ---- Decimal160 trie (direct, naive) ----
    td = al.trie_decimal(base, prec=160)
    rec["stats_decimal160"] = {k: al.dec_to_str(td[k]) for k in DEC_KEYS}
    print("  Decimal160 trie done", flush=True)

    # ---- recursive pure-Python crosscheck on full D ----
    tx = time.time()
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
        "wall_seconds": round(time.time() - tx, 3),
    }

    # ---- compare claims ----
    getcontext().prec = 170
    cc = {}
    okc = True
    brief_dec = Decimal(p83.R_PHI_DEC160_BRIEF)
    diff_brief = abs(td["R_phi"] - brief_dec)
    dec_places = len(p83.R_PHI_DEC160_BRIEF.split(".")[1])
    tol_brief = Decimal(10) ** (-dec_places)
    comp_str = al.dec_to_str(td["R_phi"])
    prefix_match = comp_str.startswith(p83.R_PHI_DEC160_BRIEF)
    cc["R_phi_brief_decimal160"] = {
        "claimed": p83.R_PHI_DEC160_BRIEF, "computed": comp_str,
        "abs_diff": al.dec_to_str(diff_brief), "tol": al.dec_to_str(tol_brief),
        "dec_places": dec_places, "prefix_match": bool(prefix_match),
        "agree": bool(diff_brief <= tol_brief)}
    okc = okc and bool(diff_brief <= tol_brief) and prefix_match

    # phase81 Decimal120 agreement on all 10 fields
    p81 = {}
    ok81 = True
    for k, v in p83.PHASE81_DEC120.items():
        d = abs(td[k] - Decimal(v))
        ok = bool(d <= Decimal(10) ** (-110))
        p81[k] = {"phase81_dec120": v, "computed": al.dec_to_str(td[k]),
                  "abs_diff": al.dec_to_str(d), "agree_1e-110": ok}
        ok81 = ok81 and ok
    cc["phase81_dec120_agreement"] = p81
    okc = okc and ok81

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
    chk("HminusL_brief", claim["HminusL"], st["HminusL"], 1e-11)
    chk("Ea_brief", claim["Ea"], st["Ea"], 1e-11)
    chk("target_brief", claim["target"], st["target"], 1e-11)
    chk("C_full_brief", claim["C_full"], st["C_full"], 1e-13)
    chk("Z_brief", claim["Z"], st["Z"], 1e-11)
    rec["claims_float_and_decimal"] = cc

    structural = {
        "n": n == claim["n"],
        "rank": len(rref) == claim["rank"],
        "pivots": piv == claim["pivots"],
        "D": rec["D"] == claim["D"],
        "bad": hit["bad_nonzero"] == claim["bad"],
        "nonzero_words": hit["nonzero_words"] == claim["nonzero_words"],
        "total_words": hit["total_words"] == claim["total_words"],
        "K_is_RREF": rec["K_is_RREF"],
        "D_valid": rec["D_validity"]["all_valid"],
        "D_block_product_valid": rec["D_block_product"]["valid"]["all_valid"],
        "D_block_product_size": rec["D_block_product"]["size"] == claim["D"],
        "D21_size": rec["D21"]["size"] == claim["D21"],
        "D6_size": rec["D6"]["size"] == claim["D6"],
        "D21_checks": bool(rec["D21"]["splits_equal_lex"] and rec["D21"]["nullspace_enum_equal_lex"]
                           and rec["D21"]["dp_weight_hist_matches"] and rec["D21"]["valid"]["all_valid"]),
        "D6_checks": bool(rec["D6"]["splits_equal_lex"] and rec["D6"]["direct_brute_equal_lex"]
                          and rec["D6"]["valid"]["all_valid"]),
        "D_full_mitm_equals_product": bool(rec["D_full_mitm"]["equals_block_product_lex"]),
        "weight_hist_convolution": rec["weight_histogram_convolution_matches"],
        "recursive_eval_agrees": rec["crosscheck_recursive"]["all_agree_1e-11"],
        "brief_decimal_and_float_claims_agree": bool(okc),
        "phase81_dec120_agree": bool(ok81),
    }
    rec["claims_structural"] = structural
    all_ok = bool(all(structural.values()))
    rec["all_claims_agree"] = all_ok
    rec["verdict"] = "PASS" if all_ok else "FAIL"
    rec["R_phi_positive"] = bool(td["R_phi"] > 0)
    rec["R2_positive"] = bool(td["R2"] > 0)
    rec["wall_seconds"] = round(time.time() - t0, 3)
    rep["baseline_n27"] = rec
    rep["overall_pass"] = all_ok
    rep["wall_seconds"] = round(time.time() - t0, 3)

    outp = OUT / "ptc_phase83_baseline_n27_audit.json"
    outp.write_text(json.dumps(rep, indent=1,
                               default=lambda o: format(o, "f") if isinstance(o, Decimal) else o))
    print("\n-- claims --", flush=True)
    for k, v in cc.items():
        if k == "phase81_dec120_agreement":
            print("  phase81_dec120_agreement all_ok:", all(x["agree_1e-110"] for x in v.values()), flush=True)
        else:
            print(f"  {k}: {v}", flush=True)
    print("  structural:", json.dumps(structural), flush=True)
    print("\n-- decimal160 --", flush=True)
    for k in DEC_KEYS:
        print(f"  {k} = {rec['stats_decimal160'][k]}", flush=True)
    print("-- float --", flush=True)
    for k in NUM_KEYS:
        print(f"  {k} = {st[k]!r}", flush=True)
    print("\nOVERALL_BASELINE:", rec["verdict"], "wall", rep["wall_seconds"], "s", flush=True)
    print("wrote", outp, flush=True)
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
