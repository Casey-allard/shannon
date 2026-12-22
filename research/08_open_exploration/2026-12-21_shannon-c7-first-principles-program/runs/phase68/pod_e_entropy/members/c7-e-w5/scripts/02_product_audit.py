#!/usr/bin/env python3
r"""c7-e-w5 Phase-68 audit #2: independent construction/audit of the block
diagonal products n21 = n15(D563) (+) K6_Rphimin and n24 = n15(D563) (+) n9 C1,
plus exact additive ledger, old-record reproduction and new-record comparison.

Checks per product:
  * rank/pivots vs PHASE68_BRIEF
  * exhaustive hitting over all 7^r-1 nonzero words (brute)
  * D by exact MITM with two different splits; equality with the cartesian
    product of independently built factor D sets (D15 x D6 / D15 x D9)
  * float64 and 70-digit Decimal Rphi/R2/RJ/Rfull/H-L/Ea/target/Cfull/Z
  * agreement with PHASE68_BRIEF predictions
  * additivity: product stats vs sum/product of factor stats, including
    per-level prefix-trie expectations (EP, EL, EC, EH)
Old records n21 = D153 (+) n9C1 and n24 = D153^2 are also independently
recomputed (float + Decimal where feasible) from the Phase-63 matrices.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as A  # noqa: E402

T0 = time.time()
CHECKS = []


def check(cid, ok, detail=""):
    ok = bool(ok)
    CHECKS.append({"id": cid, "pass": ok, "detail": detail})
    print(("PASS " if ok else "FAIL ") + cid + (" :: " + str(detail)[:400] if detail else ""), flush=True)


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol


def dclose(a, b, tol):
    return abs(Decimal(str(a)) - Decimal(str(b))) <= Decimal(str(tol))


print("python", sys.version.split()[0], "numpy", np.__version__, flush=True)

# --- build factor D sets independently (same library as factor audit) -----
FACTOR_MATS = {"n15": A.K15_D563, "k6": A.K6MIN, "n9": A.K9C1, "d153": A.K12_D153}
FD = {}
FSTATS_D = {}
FLEVELS = {}
for name, K in FACTOR_MATS.items():
    t = time.time()
    D = A.build_D_mitm(K)
    FD[name] = D
    FSTATS_D[name] = A.trie_decimal(D, prec=70, want_levels=True)
    FLEVELS[name] = FSTATS_D[name]["levels"]
    print(f"  factor {name}: D={len(D)} decimal stats in {time.time()-t:.2f}s", flush=True)

report = {"phase": 68, "member": "c7-e-w5", "script": "02_product_audit.py",
          "python": sys.version.split()[0], "numpy": np.__version__,
          "products": {}, "old_records": {}, "factor_stats_decimal_70": {}}

for name in ["n15", "k6", "n9", "d153"]:
    s = FSTATS_D[name]
    report["factor_stats_decimal_70"][name] = {
        k: (str(v) if isinstance(v, Decimal) else v)
        for k, v in s.items() if not isinstance(v, dict)
    }

SPECS = [
    ("n21", A.K21, "n15", "k6", A.K21_OLD, A.OLD_N21_RECORD),
    ("n24", A.K24, "n15", "n9", A.K24_OLD, A.OLD_N24_RECORD),
]

PREFIX = ["EP", "EL", "EC", "EH"]

for name, K, f1, f2, Kold, old_claim in SPECS:
    print(f"=== product {name} audit ===", flush=True)
    claim = A.CLAIMS[name]
    n = len(K[0])
    R, piv = A.rref_mod7(K)
    rec = {
        "n": n, "K_constructed_blockdiag": K,
        "rank": len(R), "pivots": piv, "K_rref": R,
        "factor_block_sizes": [len(FACTOR_MATS[f1][0]), len(FACTOR_MATS[f2][0])],
        "factor_pivots": [A.rref_mod7(FACTOR_MATS[f1])[1], A.rref_mod7(FACTOR_MATS[f2])[1]],
    }
    # rows are RREF and pivots are the union of shifted factor pivots
    p1 = A.rref_mod7(FACTOR_MATS[f1])[1]
    p2 = [p + len(FACTOR_MATS[f1][0]) for p in A.rref_mod7(FACTOR_MATS[f2])[1]]
    check(f"{name}.rows_RREF_and_blockdiag",
          R == [[int(v) % 7 for v in row] for row in K]
          and len(R) == claim["rank"]
          and piv == sorted(p1 + p2),
          {"rank": len(R), "pivots": piv, "claimed_rank": claim["rank"],
           "claimed_pivots": claim["pivots"], "union_pivots": sorted(p1 + p2)})
    check(f"{name}.rank_claim", len(R) == claim["rank"], {"rank": len(R), "claimed": claim["rank"]})
    check(f"{name}.pivots_claim", piv == claim["pivots"], {"pivots": piv, "claimed": claim["pivots"]})

    t = time.time()
    h = A.hitting_brute(K)
    print(f"  {name} brute hitting {h['nonzero_words']} in {time.time()-t:.2f}s", flush=True)
    rec["hitting"] = h
    check(f"{name}.hitting_bad0_all_nonzero",
          h["bad_nonzero"] == 0 and h["nonzero_words"] == claim["nonzero_words"]
          and h["total_words"] == 7 ** claim["rank"],
          {"bad_nonzero": h["bad_nonzero"], "nonzero_words": h["nonzero_words"],
           "total_words": h["total_words"], "exhaustive": h["exhaustive"]})

    t = time.time()
    D1 = A.build_D_mitm(K, split_left=n // 2)
    print(f"  {name} MITM split {n//2}+{n-n//2}: D={len(D1)} in {time.time()-t:.2f}s", flush=True)
    t = time.time()
    alt = n // 2 + 1
    D2 = A.build_D_mitm(K, split_left=alt)
    print(f"  {name} MITM split {alt}+{n-alt}: D={len(D2)} in {time.time()-t:.2f}s", flush=True)
    Dcart = A.cartesian_D(FD[f1], FD[f2])
    rec["D_mitm_size"] = int(len(D1))
    rec["D_alt_size"] = int(len(D2))
    rec["D_cartesian_size"] = int(len(Dcart))
    check(f"{name}.D_count_claim", len(D1) == claim["D"], {"D": len(D1), "claimed": claim["D"]})
    check(f"{name}.D_two_mitm_splits_agree", A.D_sets_equal(D1, D2),
          {"digest_splitA": A.D_digest(D1), "digest_splitB": A.D_digest(D2)})
    check(f"{name}.D_mitm_eq_factor_cartesian", A.D_sets_equal(D1, Dcart),
          {"size": len(D1), "cartesian_size": len(Dcart),
           "digest_mitm": A.D_digest(D1), "digest_cartesian": A.D_digest(Dcart)})
    rec["D_digest"] = A.D_digest(D1)

    t = time.time()
    sf = A.trie_float(D1)
    print(f"  {name} float trie in {time.time()-t:.2f}s", flush=True)
    t = time.time()
    sd = A.trie_decimal(D1, prec=70, want_levels=True)
    print(f"  {name} Decimal70 trie in {time.time()-t:.2f}s", flush=True)
    rec["stats_float"] = sf
    rec["stats_decimal_70"] = {k: (str(v) if isinstance(v, Decimal) else v)
                               for k, v in sd.items() if not isinstance(v, dict)}
    for key in ["R_phi", "R2", "R_J", "R_full", "HminusL"]:
        check(f"{name}.{key}_float_claim", close(sf[key], claim[key], 1e-11),
              {"computed": sf[key], "claimed": claim[key], "delta": float(sf[key] - claim[key])})
        check(f"{name}.{key}_float_eq_decimal", abs(float(sd[key]) - sf[key]) <= 1e-11,
              {"float": sf[key], "decimal_float": float(sd[key]), "delta": float(sd[key]) - sf[key]})
    check(f"{name}.HminusL_eq_lnZ_dec", abs(sd["HminusL"] - sd["lnZ"]) < Decimal("1e-60"),
          {"HminusL": A.dec_to_str(sd["HminusL"])[:45], "lnZ": A.dec_to_str(sd["lnZ"])[:45]})
    check(f"{name}.Rphi_positive_and_R2_positive",
          sd["R_phi"] > 0 and sd["R2"] > 0,
          {"R_phi": A.dec_to_str(sd["R_phi"])[:45], "R2": A.dec_to_str(sd["R2"])[:45]})

    # ---- additivity (Decimal arithmetic carried out at 90 digits) ----
    s1, s2 = FSTATS_D[f1], FSTATS_D[f2]
    add = {}
    with localcontext() as ctx:
        ctx.prec = 90
        tol = Decimal("1e-62")
        for key in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "lnZ", "H"]:
            add[key] = abs(sd[key] - (s1[key] + s2[key]))
            check(f"{name}.additive.{key}", add[key] <= tol,
                  {"product": A.dec_to_str(sd[key])[:56], "sum": A.dec_to_str(s1[key] + s2[key])[:56],
                   "abs_delta": str(add[key])})
        for key, prodval in [("Z", sd["Z"]), ("C_full", sd["C_full"])]:
            d = abs(prodval - s1[key] * s2[key])
            add[key + "_multiplicative"] = d
            check(f"{name}.multiplicative.{key}", d <= Decimal("1e-60"),
                  {"product": A.dec_to_str(prodval)[:56],
                   "factors_product": A.dec_to_str(s1[key] * s2[key])[:56], "abs_delta": str(d)})
    rec["additivity_abs_delta"] = {k: str(v) for k, v in add.items()}

    # ---- per-level prefix-trie structure: factor1 levels then factor2 levels ----
    n1 = len(FACTOR_MATS[f1][0])
    lv = sd["levels"]
    lev_report = {}
    for key in PREFIX:
        maxdev = Decimal(0)
        with localcontext() as ctx:
            ctx.prec = 90
            for i in range(n):
                want = s1["levels"][key][i] if i < n1 else s2["levels"][key][i - n1]
                dev = abs(lv[key][i] - want)
                if dev > maxdev:
                    maxdev = dev
        lev_report[key] = str(maxdev)
        check(f"{name}.levels.{key}_factor_blockwise", maxdev <= Decimal("1e-62"),
              {"max_abs_delta": str(maxdev)})
    rec["additivity_levels_max_abs_delta"] = lev_report

    # ---- predicted improvements vs old records ----
    old_float = sf["R_phi"]
    rec["old_record_claim"] = old_claim
    rec["improvement_predicted_in_brief"] = claim["predicted_improvement"]
    rec["improvement_vs_brief_old_claim"] = old_claim - old_float
    check(f"{name}.beats_brief_old_record", old_float < old_claim - 1e-4,
          {"new_Rphi": old_float, "brief_old_record": old_claim,
           "improvement": old_claim - old_float})
    check(f"{name}.improvement_matches_brief_prediction",
          abs((old_claim - old_float) - claim["predicted_improvement"]) < 1e-8,
          {"computed_improvement": old_claim - old_float,
           "brief_predicted": claim["predicted_improvement"]})

    # ---- old record matrix: independently recompute ----
    print(f"  {name} old record {Kold and (len(Kold), len(Kold[0]))} audit ...", flush=True)
    t = time.time()
    h_old = A.hitting_brute(Kold)
    Dold = A.build_D_mitm(Kold)
    print(f"  old {name}: hitting bad {h_old['bad_nonzero']}, D={len(Dold)} in {time.time()-t:.2f}s", flush=True)
    t = time.time()
    oldf = A.trie_float(Dold)
    print(f"  old {name} float trie in {time.time()-t:.2f}s", flush=True)
    oldrec = {"K_old": Kold, "hitting_bad_nonzero": h_old["bad_nonzero"],
              "hitting_nonzero_words": h_old["nonzero_words"],
              "D_size": int(len(Dold)), "stats_float": oldf,
              "brief_old_record": old_claim}
    check(f"{name}.old_record_hitting_bad0", h_old["bad_nonzero"] == 0, h_old)
    check(f"{name}.old_record_reproduced_float", close(oldf["R_phi"], old_claim, 1e-11),
          {"computed_Rphi": oldf["R_phi"], "brief_old_record": old_claim,
           "delta": oldf["R_phi"] - old_claim})
    # additive recomputation of old record from factors (exact identity)
    if name == "n21":
        old_add = FSTATS_D["d153"]["R_phi"] + FSTATS_D["n9"]["R_phi"]
    else:
        old_add = FSTATS_D["d153"]["R_phi"] * 2
    oldrec["additive_factor_recomputation_R_phi"] = A.dec_to_str(old_add)
    check(f"{name}.old_record_eq_factor_sum_dec",
          abs(oldf["R_phi"] - float(old_add)) <= 1e-12,
          {"float": oldf["R_phi"], "factor_sum": A.dec_to_str(old_add)[:48]})
    report["old_records"][name] = oldrec

    rec["checks"] = [c for c in CHECKS if c["id"].startswith(name + ".")]
    report["products"][name] = rec

# additional cross-check: D153 factor is consistent with old record claims
sd153 = FSTATS_D["d153"]
check("d153.rank_and_D", len(A.rref_mod7(A.K12_D153)[0]) == 4 and len(FD["d153"]) == 153,
      {"rank": len(A.rref_mod7(A.K12_D153)[0]), "D": len(FD["d153"])})
check("d153.Rphi_above_n9", sd153["R_phi"] > FSTATS_D["n9"]["R_phi"],
      {"Rphi_d153": A.dec_to_str(sd153["R_phi"])[:45],
       "Rphi_n9": A.dec_to_str(FSTATS_D["n9"]["R_phi"])[:45]})

report["checks"] = CHECKS
report["n_checks"] = len(CHECKS)
report["n_failed"] = sum(1 for c in CHECKS if not c["pass"])
report["status"] = "PASS" if report["n_failed"] == 0 else "FAIL"
report["elapsed_s"] = round(time.time() - T0, 2)

with open(OUT / "02_product_audit.json", "w") as f:
    json.dump(report, f, indent=1, default=str)
print(f"\nPRODUCT AUDIT: {report['status']} ({report['n_checks']} checks, {report['n_failed']} failed, {report['elapsed_s']}s)", flush=True)
