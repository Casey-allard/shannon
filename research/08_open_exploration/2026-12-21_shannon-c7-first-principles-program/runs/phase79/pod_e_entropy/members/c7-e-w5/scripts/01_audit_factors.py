#!/usr/bin/env python3
"""Phase 79 p79-w5 independent PTC audit: all six factor baselines.

Own implementation (audit_lib.py + crosscheck.py, copied from my own Phase-78
audit; no w1/w2/w3 search code):
  * provenance check of the pinned factor rows against Phase-77 records
  * F7 RREF / rank / pivots; K is canonical RREF
  * exhaustive hitting over all 7^rank coefficient words
  * exact D = ker(K) cap {-1,0,1}^n by MITM at several splits
  * independent D by nullspace enumeration over 3^(n-rank) free assignments
  * independent exact weight histogram by dense F7^r syndrome DP
  * direct 3^n box enumeration where n<=15
  * float64 and Decimal100 prefix-trie metrics; recursive crosscheck
  * compare against PHASE79_BRIEF-pinned float / Decimal claims
"""
from __future__ import annotations

import ast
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
import p79_lib as p79  # noqa: E402

DEC_KEYS = p79.NUM_KEYS + ["H", "lnZ", "pi", "u", "theta"]

SPLITS = {
    "n21_D7721": [10, 11, 9, 12],
    "n18_D2069": [9, 8, 10],
    "n15_D563": [7, 6, 8],
    "n12_D153": [6, 5, 7],
    "n6_K6": [3, 4, 2],
    "line_123": [1, 2],
}
DIRECT_MAX_N = {"n15_D563", "n12_D153", "n6_K6", "line_123"}
TOL = {"R_phi": 1e-9, "R2": 1e-9, "R_J": 1e-9, "R_full": 1e-9,
       "HminusL": 1e-9, "Ea": 1e-9, "target": 1e-9, "Z": 1e-9,
       "C_full": 1e-11}


def provenance_check():
    """Read-only AST parse of Phase-77 w1 search_util factor definitions."""
    prov = {}
    sp = (HERE / p79.PHASE77_SEARCH_UTIL_REL).resolve()
    tree = ast.parse(sp.read_text())
    vals = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            try:
                vals[node.targets[0].id] = ast.literal_eval(node.value)
            except Exception:
                pass
    for name, var in p79.PROVENANCE_VARS.items():
        K = p79.FACTORS[name]["K"]
        if var is None:
            prov[name] = {"checked_against": "phase77 PHASE77_RESULTS.json new_best.K"}
        else:
            prov[name] = {
                "phase77_search_util_var": var,
                "present": var in vals,
                "equal": bool(var in vals and vals[var] == K),
            }
    # n21 D7721 exact K against the Phase-77 root results new_best.K
    pr = (HERE / "../../../../../phase77/pod_e_entropy/PHASE77_RESULTS.json").resolve()
    pj = json.loads(pr.read_text())
    prov["n21_D7721"] = {
        "phase77_results": str(pr.name),
        "equal_new_best_K": pj["new_best"]["K"] == p79.K21_D7721,
        "new_best_D": pj["new_best"].get("D"),
        "new_best_pivots": pj["new_best"].get("pivots"),
        "new_best_rank": pj["new_best"].get("rank"),
    }
    return prov


def audit_factor(name, f):
    K = [[int(v) % al.P for v in row] for row in f["K"]]
    n = len(K[0])
    t0 = time.time()
    rec = {"name": name, "n": n, "K_input": K}
    rref, piv = al.rref_mod7(K)
    rec.update({"K_rref": rref, "rank": len(rref), "pivots": piv, "K_is_RREF": rref == K})
    print(f"  {name}: n={n} rank={len(rref)} piv={piv} is_RREF={rec['K_is_RREF']}", flush=True)

    th = time.time()
    hit = al.hitting_brute(rref)
    rec["hitting"] = hit
    print(f"    hitting bad={hit['bad_nonzero']}/{hit['nonzero_words']} ({time.time()-th:.2f}s)", flush=True)

    Ds = {}
    for sp in SPLITS[name]:
        Ds[sp] = al.build_D_mitm(rref, split_left=sp)
    base = Ds[SPLITS[name][0]]
    rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(base, D) for D in Ds.values())
    rec["D"] = int(len(base))
    rec["D_digest_lex"] = al.D_digest_lex(base)
    rec["D_validity"] = al.D_valid(rref, base)
    rec["D_weight_histogram"] = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
    print(f"    D mitm={rec['D']} splits={rec['D_splits']} eq={rec['D_splits_all_equal_lex']} valid={rec['D_validity']['all_valid']}", flush=True)

    te = time.time()
    Dbr = al.build_D_nullspace_enum(rref)
    rec["D_nullspace_enum_size"] = int(len(Dbr))
    rec["D_nullspace_enum_equals_mitm_lex"] = al.D_sets_equal_lex(base, Dbr)
    rec["D_nullspace_enum_digest_lex"] = al.D_digest_lex(Dbr)
    rec["D_nullspace_enum_valid"] = al.D_valid(rref, Dbr)
    rec["nullspace_enum_wall_seconds"] = round(time.time() - te, 3)
    print(f"    D nullspace={rec['D_nullspace_enum_size']} eq={rec['D_nullspace_enum_equals_mitm_lex']} valid={rec['D_nullspace_enum_valid']['all_valid']} ({rec['nullspace_enum_wall_seconds']}s)", flush=True)

    tdp = time.time()
    dp_hist = al.weight_hist_dp_dense(rref, verbose=False)
    rec["D_weight_histogram_dp"] = {str(k): v for k, v in dp_hist.items()}
    rec["D_weight_histogram_dp_matches_mitm"] = dp_hist == al.weight_hist(base)
    rec["D_size_dp"] = int(sum(dp_hist.values()))
    rec["D_size_dp_matches_mitm"] = rec["D_size_dp"] == rec["D"]
    rec["dp_wall_seconds"] = round(time.time() - tdp, 3)
    print(f"    DP size={rec['D_size_dp']} hist_eq={rec['D_weight_histogram_dp_matches_mitm']} ({rec['dp_wall_seconds']}s)", flush=True)

    if name in DIRECT_MAX_N:
        tdr = time.time()
        Ddir = al.build_D_direct(rref)
        rec["D_direct_3pow_n_size"] = int(len(Ddir))
        rec["D_direct_3pow_n_equals_mitm_lex"] = al.D_sets_equal_lex(base, Ddir)
        rec["D_direct_3pow_n_valid"] = al.D_valid(rref, Ddir)
        rec["direct_wall_seconds"] = round(time.time() - tdr, 3)
        print(f"    direct 3^n: size={len(Ddir)} eq={rec['D_direct_3pow_n_equals_mitm_lex']} ({rec['direct_wall_seconds']}s)", flush=True)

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
        "R_phi": xl["R_phi"], "R2": xl["R2"], "R_J": xl["R_J"], "R_full": xl["R_full"],
        "abs_diffs_vs_trie_float": xd,
        "all_agree_1e-11": bool(all(v <= 1e-11 for v in xd.values())),
    }

    # ---- claim comparisons ----
    cc = {}
    okc = True
    for k, claimed in f["float"].items():
        if k not in st:
            cc[k] = {"claimed": claimed, "computed": None, "agree": False, "note": "missing metric"}
            okc = False
            continue
        diff = abs(float(st[k]) - float(claimed))
        passed = bool(diff <= TOL.get(k, 1e-9))
        cc[k] = {"claimed": claimed, "computed_float": float(st[k]),
                 "computed_decimal100": rec["stats_decimal100"][k],
                 "abs_diff": diff, "tol": TOL.get(k, 1e-9), "agree": passed}
        okc = okc and passed
    # Decimal claims
    if "brief_R_phi_decimal80" in f:
        getcontext().prec = 130
        dcl = Decimal(f["brief_R_phi_decimal80"])
        diff = abs(td["R_phi"] - dcl)
        passed = bool(diff <= Decimal("1e-60"))
        cc["R_phi_brief_decimal80"] = {
            "claimed": f["brief_R_phi_decimal80"],
            "computed_decimal100": rec["stats_decimal100"]["R_phi"],
            "abs_diff": al.dec_to_str(diff), "tol": "1e-60", "agree": passed}
        okc = okc and passed
    for k, s in f.get("brief_other_decimals", {}).items():
        getcontext().prec = 130
        dcl = Decimal(s)
        diff = abs(td[k] - dcl)
        passed = bool(diff <= Decimal("1e-55"))
        cc[k + "_brief_decimal"] = {
            "claimed": s, "computed_decimal100": rec["stats_decimal100"][k],
            "abs_diff": al.dec_to_str(diff), "tol": "1e-55", "agree": passed}
        okc = okc and passed
    rec["claims_compare"] = cc

    structural = {
        "n": n == f["n"],
        "rank": len(rref) == f["rank"],
        "pivots": piv == f["pivots"],
        "K_is_RREF": rec["K_is_RREF"],
        "D": rec["D"] == f["D"],
        "bad": hit["bad_nonzero"] == 0,
        "nonzero_words": hit["nonzero_words"] == f["nonzero_words"],
        "hitting_ok": bool(hit["hitting_ok"]),
        "D_valid": rec["D_validity"]["all_valid"],
        "D_splits_equal": rec["D_splits_all_equal_lex"],
        "D_nullspace_enum_equals": rec["D_nullspace_enum_equals_mitm_lex"],
        "D_nullspace_enum_valid": rec["D_nullspace_enum_valid"]["all_valid"],
        "D_dp_histogram_matches": rec["D_weight_histogram_dp_matches_mitm"],
        "D_dp_size_matches": rec["D_size_dp_matches_mitm"],
        "recursive_eval_agrees": rec["crosscheck_recursive"]["all_agree_1e-11"],
        "claims_float_and_decimal_agree": bool(okc),
    }
    if name in DIRECT_MAX_N:
        structural["D_direct_equals_mitm"] = rec["D_direct_3pow_n_equals_mitm_lex"]
        structural["D_direct_valid"] = rec["D_direct_3pow_n_valid"]["all_valid"]
    rec["claims_structural"] = structural
    rec["all_claim_checks_true"] = bool(all(structural.values()))
    rec["verdict"] = "PASS" if rec["all_claim_checks_true"] else "FAIL"
    rec["R_phi_positive"] = bool(td["R_phi"] > 0)
    rec["R2_positive"] = bool(td["R2"] > 0)
    rec["HminusL_equals_lnZ"] = bool(abs(td["HminusL"] - td["Z"].ln()) < Decimal("1e-80"))
    rec["wall_seconds"] = round(time.time() - t0, 3)
    print(f"    verdict={rec['verdict']} wall={rec['wall_seconds']}s", flush=True)
    return rec


def main():
    t0 = time.time()
    report = {
        "auditor": "c7-pod-e/p79-w5 (c7-e-w5)",
        "phase": 79, "pod": "pod_e_entropy",
        "python": sys.version.split()[0], "numpy": np.__version__,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "independence": ("own F7 RREF, exhaustive hitting, MITM D at multiple splits, "
                         "nullspace-enumeration D, full-syndrome F7^r DP weight histogram, "
                         "direct 3^n box enumeration (n<=15), float trie, Decimal100 trie, "
                         "pure-Python recursive evaluator; no w1/w2/w3 search code"),
    }
    print("== Phase 79 p79-w5 independent factor PTC audit ==", flush=True)
    report["provenance"] = provenance_check()
    print("provenance:", json.dumps(report["provenance"], indent=1)[:2000], flush=True)
    recs = {}
    for name, f in p79.FACTORS.items():
        recs[name] = audit_factor(name, f)
    report["factors"] = recs
    # Overall pass: every factor PASS and provenance all true
    prov_ok = True
    for name, pv in report["provenance"].items():
        if "equal" in pv:
            prov_ok = prov_ok and pv["present"] and pv["equal"]
        if "equal_new_best_K" in pv:
            prov_ok = prov_ok and pv["equal_new_best_K"]
    report["provenance_ok"] = bool(prov_ok)
    report["overall_factor_pass"] = bool(prov_ok and all(r["verdict"] == "PASS" for r in recs.values()))
    report["wall_seconds"] = round(time.time() - t0, 3)

    outp = OUT / "ptc_phase79_factor_audits.json"
    outp.write_text(json.dumps(report, indent=1,
                               default=lambda o: format(o, "f") if isinstance(o, Decimal) else o))
    for name, rec in recs.items():
        print(f"  {name}: {rec['verdict']} R_phi={rec['stats_decimal100']['R_phi'][:52]}...", flush=True)
    print("\nOVERALL_FACTORS:", "PASS" if report["overall_factor_pass"] else "FAIL",
          "wall", report["wall_seconds"], "s", flush=True)
    print("wrote", outp, flush=True)
    return 0 if report["overall_factor_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
