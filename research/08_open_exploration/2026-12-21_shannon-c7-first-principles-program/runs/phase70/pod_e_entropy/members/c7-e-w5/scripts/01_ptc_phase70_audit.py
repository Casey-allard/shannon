#!/usr/bin/env python3
"""c7-e-w5 Phase 70 independent PTC audit.

Audits (from scratch, own F7 / MITM / trie / Decimal70 implementation):
  factors  : n18 D2069 (Phase 69 w2 final), line (1,2,3), K6min (brief rows)
  products : n21 = n18(D2069) (+) line, n24 = n18(D2069) (+) K6min
  checks   : rank / RREF / pivots / exhaustive hitting / D (MITM, product,
             validity, histogram, digest) / R_phi / R2 / R_J / R_full / Ea /
             target / Z / C_full / H-L / additivity / new-record claims
             against incumbent n21 = n15_D563 (+) K6min and
             n24 = n15_D563 (+) n9C1 (reconstructed from Phase 68 w1 output).

Read-only inputs: PHASE70_BRIEF constants (embedded), Phase 68 w1 products
JSON for incumbent factor matrices.  Writes only under this member directory.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
RUNS = ROOT.parents[3]
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402

P68_INCUMBENT = RUNS / "phase68/pod_s_spectral/w1_products/outputs/02_final_n15D563_products.json"
PHASE69_BEST = RUNS / "phase69/pod_e_entropy/members/c7-e-w2/outputs/best_known.json"


def jenc(o):
    if isinstance(o, Decimal):
        return format(o, "f")
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def compare_claims(stats, claim, keys, abs_tol=1e-10):
    out = {}
    ok = True
    for k in keys:
        if k not in claim:
            continue
        v = float(stats[k])
        c = float(claim[k])
        diff = abs(v - c)
        passed = bool(diff <= abs_tol)
        out[k] = {"claimed": c, "computed": v, "abs_diff": diff, "agree": passed}
        ok = ok and passed
    return out, ok


NUM_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H", "lnZ"]
ADD_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "H", "lnZ"]


def factor_audit(name, K, claim, splits, extra_direct=False):
    t0 = time.time()
    Kmod = [[int(v) % al.P for v in row] for row in K]
    rref, piv = al.rref_mod7(Kmod)
    n = len(Kmod[0])
    rec = {
        "name": name,
        "n": n,
        "K_input": Kmod,
        "K_rref": rref,
        "rank": len(rref),
        "pivots": piv,
        "K_is_RREF": rref == Kmod,
    }
    # exhaustive hitting over all F7^rank coefficient tuples
    hit = al.hitting_brute(rref)
    rec["hitting"] = hit
    # D by several MITM splits (+ optional direct 3^n enumeration)
    Ds = {}
    for sp in splits:
        Ds[sp] = al.build_D_mitm(rref, split_left=sp)
    rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    base = Ds[splits[0]]
    rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(base, D) for D in Ds.values())
    rec["D_digest_lex"] = al.D_digest_lex(base)
    rec["D_digest_lex_by_split"] = {str(sp): al.D_digest_lex(D) for sp, D in Ds.items()}
    if extra_direct:
        Dbr = al.build_D_direct(rref)
        rec["D_direct_bruteforce_size"] = int(len(Dbr))
        rec["D_direct_equals_mitm_lex"] = al.D_sets_equal_lex(base, Dbr)
        rec["D_digest_lex_direct"] = al.D_digest_lex(Dbr)
    rec["D"] = int(len(base))
    rec["D_validity"] = al.D_valid(rref, base)
    rec["D_weight_histogram"] = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
    # float trie
    st = al.trie_float(base, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    rec["levels_float"] = levels
    # Decimal70 trie
    td = al.trie_decimal(base, prec=70)
    rec["stats_decimal70"] = {k: al.dec_to_str(td[k]) for k in DEC_KEYS + ["pi", "u", "theta"]}
    # claims
    cc, ok = compare_claims(st, claim, NUM_KEYS, abs_tol=1e-10)
    rec["claims_float"] = cc
    structural = {
        "n": rec["n"] == claim.get("n", rec["n"]),
        "rank": rec["rank"] == claim.get("rank", rec["rank"]),
        "pivots": rec["pivots"] == claim.get("pivots", rec["pivots"]),
        "D": rec["D"] == claim.get("D", rec["D"]),
        "bad": hit["bad_nonzero"] == claim.get("bad", 0),
        "nonzero_words": hit["nonzero_words"] == claim.get("nonzero_words", hit["nonzero_words"]),
        "K_is_RREF": rec["K_is_RREF"],
    }
    rec["claims_structural"] = structural
    ok = ok and all(structural.values())
    if "R_phi_decimal70" in claim:
        c = Decimal(claim["R_phi_decimal70"])
        d = td["R_phi"]
        rec["claims_decimal70_R_phi"] = {
            "claimed_str": claim["R_phi_decimal70"],
            "computed_str": al.dec_to_str(d),
            "abs_diff": al.dec_to_str(abs(d - c)),
            "agree": bool(abs(d - c) < Decimal("1e-66")),
        }
        ok = ok and rec["claims_decimal70_R_phi"]["agree"]
    rec["claims_all_agree"] = bool(ok)
    rec["wall_seconds"] = round(time.time() - t0, 3)
    return rec, base, td


def product_audit(name, K, claim, splits, Df1, Df2, dec1, dec2, f1_levels, f1_n, f2_levels, f2_n):
    t0 = time.time()
    Kmod = [[int(v) % al.P for v in row] for row in K]
    rref, piv = al.rref_mod7(Kmod)
    n = len(Kmod[0])
    rec = {
        "name": name, "n": n, "K_input": Kmod, "K_rref": rref,
        "rank": len(rref), "pivots": piv, "K_is_RREF": rref == Kmod,
    }
    hit = al.hitting_brute(rref)
    rec["hitting"] = hit
    # D via MITM splits
    Ds = {}
    for sp in splits:
        Ds[sp] = al.build_D_mitm(rref, split_left=sp)
    base = Ds[splits[0]]
    rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(base, D) for D in Ds.values())
    rec["D_digest_lex"] = al.D_digest_lex(base)
    rec["D_digest_lex_by_split"] = {str(sp): al.D_digest_lex(D) for sp, D in Ds.items()}
    Dcart = al.cartesian_D(Df1, Df2)
    rec["D_cartesian_factor_product_size"] = int(len(Dcart))
    rec["D_equals_cartesian_factor_product_lex"] = al.D_sets_equal_lex(base, Dcart)
    rec["D"] = int(len(base))
    rec["D_validity"] = al.D_valid(rref, base)
    rec["D_validity_cartesian"] = al.D_valid(rref, Dcart)
    rec["D_weight_histogram"] = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
    # float trie + levels
    st = al.trie_float(base, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    # Decimal70 trie
    td = al.trie_decimal(base, prec=70)
    rec["stats_decimal70"] = {k: al.dec_to_str(td[k]) for k in DEC_KEYS + ["pi", "u", "theta"]}
    # claims
    cc, okc = compare_claims(st, claim, NUM_KEYS, abs_tol=1e-10)
    rec["claims_float"] = cc
    structural = {
        "n": rec["n"] == claim.get("n", rec["n"]),
        "rank": rec["rank"] == claim.get("rank", rec["rank"]),
        "pivots": rec["pivots"] == claim.get("pivots", rec["pivots"]),
        "D": rec["D"] == claim.get("D", rec["D"]),
        "bad": hit["bad_nonzero"] == claim.get("bad", 0),
        "nonzero_words": hit["nonzero_words"] == claim.get("nonzero_words", hit["nonzero_words"]),
        "K_is_RREF": rec["K_is_RREF"],
        "D_equals_cartesian": rec["D_equals_cartesian_factor_product_lex"],
        "D_valid": rec["D_validity"]["all_valid"],
        "D_splits_equal": rec["D_splits_all_equal_lex"],
    }
    rec["claims_structural"] = structural
    ok = okc and all(structural.values())
    # exact additivity at Decimal70
    getcontext().prec = 70
    add = {}
    ok_add = True
    for k in ADD_KEYS:
        target = td[k] - (dec1[k] + dec2[k])
        passed = bool(abs(target) < Decimal("1e-55"))
        add[k] = {"product": al.dec_to_str(td[k]),
                  "factor_sum": al.dec_to_str(dec1[k] + dec2[k]),
                  "residual": al.dec_to_str(target), "agree": passed}
        ok_add = ok_add and passed
    for k, kind in [("Z", "mul"), ("C_full", "mul")]:
        val = td[k] - (dec1[k] * dec2[k])
        passed = bool(abs(val) < Decimal("1e-55"))
        add[k] = {"product": al.dec_to_str(td[k]),
                  "factor_product": al.dec_to_str(dec1[k] * dec2[k]),
                  "residual": al.dec_to_str(val), "agree": passed}
        ok_add = ok_add and passed
    rec["additivity_decimal70"] = add
    rec["additivity_all_agree"] = bool(ok_add)
    ok = ok and ok_add
    # float level-wise structural additivity
    lv = {}
    # levels 0..f1_n-1 must equal factor1 levels
    for key in ["EP", "EL", "EC", "EH"]:
        a = np.array(levels[key][:f1_n], dtype=float)
        b = np.array(f1_levels[key], dtype=float)
        lv["block1_" + key] = {"max_abs_diff": float(np.max(np.abs(a - b)))}
        # levels f1_n+1 .. n-1 correspond to factor2 levels 1..f2_n-1
        c = np.array(levels[key][f1_n + 1:], dtype=float)
        d = np.array(f2_levels[key][1:], dtype=float)
        lv["block2_after_junction_" + key] = {"max_abs_diff": float(np.max(np.abs(c - d))) if len(c) else 0.0}
    rec["levelwise_float_additivity"] = lv
    ok_lv = all(v["max_abs_diff"] <= 1e-12 for v in lv.values())
    rec["levelwise_all_agree"] = bool(ok_lv)
    ok = ok and ok_lv
    # float level sums reconstruct totals
    rec["float_level_sum_check"] = {
        "sum_EP_minus_target_minus_Rphi": float(np.sum(levels["EP"]) - st["target"] - st["R_phi"]),
        "sum_EL_minus_target_minus_R2": float(np.sum(levels["EL"]) - st["target"] - st["R2"]),
        "sum_EH_minus_HminusL": float(np.sum(levels["EH"]) - st["HminusL"]),
        "levels_EP": [float(x) for x in levels["EP"]],
        "levels_EL": [float(x) for x in levels["EL"]],
        "levels_EC": [float(x) for x in levels["EC"]],
        "levels_EH": [float(x) for x in levels["EH"]],
    }
    rec["claims_all_agree"] = bool(ok)
    rec["wall_seconds"] = round(time.time() - t0, 3)
    return rec, base, td, levels


def main():
    t_start = time.time()
    OUT.mkdir(exist_ok=True)
    report = {
        "auditor": "c7-e-w5 (p70-w5)",
        "phase": 70,
        "pod": "pod_e_entropy",
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "independence": "own F7 RREF, exhaustive hitting, box/MITM D enumeration, float trie and Decimal70 trie; no code shared with w1/w2/w3",
    }
    print("== Phase 70 c7-e-w5 independent PTC audit ==")
    print("python", sys.version.split()[0], "numpy", np.__version__)

    # ---------------- factors ----------------
    print("\n-- factors --", flush=True)
    factors = {}
    factor_ctx = {}
    factor_inputs = [
        ("n18_D2069", al.K18_D2069, al.FACTOR_CLAIMS["n18_D2069"], [9, 8, 10], False),
        ("line_123", al.LINE3, al.FACTOR_CLAIMS["line_123"], [1], True),
        ("K6min", al.K6MIN, al.FACTOR_CLAIMS["K6min"], [3], True),
    ]
    for name, K, claim, splits, direct in factor_inputs:
        rec, D, td = factor_audit(name, K, claim, splits, extra_direct=direct)
        factors[name] = rec
        factor_ctx[name] = (D, td, rec["levels_float"])
        print(f"  {name}: n={rec['n']} rank={rec['rank']} piv={rec['pivots']} RREF={rec['K_is_RREF']} "
              f"D={rec['D']} splits={rec['D_splits']} hit_bad={rec['hitting']['bad_nonzero']}/{rec['hitting']['nonzero_words']} "
              f"claims={rec['claims_all_agree']} wall={rec['wall_seconds']}s", flush=True)
        print(f"     dec70 R_phi={rec['stats_decimal70']['R_phi']}", flush=True)
        print(f"     dec70 R2={rec['stats_decimal70']['R2']}", flush=True)
        print(f"     dec70 R_J={rec['stats_decimal70']['R_J']}", flush=True)
        print(f"     dec70 R_full={rec['stats_decimal70']['R_full']}", flush=True)
    report["factors"] = factors

    # Check phase69 provenance of n18 rows vs phase69 w2 best_known.json (read-only)
    prov = {"phase69_best_known_path": str(PHASE69_BEST), "exists": PHASE69_BEST.exists()}
    if PHASE69_BEST.exists():
        pj = json.loads(PHASE69_BEST.read_text())
        prov["phase69_best_known_sha256"] = hashlib.sha256(PHASE69_BEST.read_bytes()).hexdigest()
        K69 = pj.get("K") or pj.get("K_rows") or pj.get("rows")
        prov["phase69_K_found"] = K69 is not None
        if K69 is not None:
            prov["rows_equal_brief_K18_D2069"] = ([[int(v) % 7 for v in r] for r in K69] == al.K18_D2069)
    prov["brief_K18_D2069_rref_equals_input"] = factors["n18_D2069"]["K_is_RREF"]
    report["n18_provenance"] = prov
    print("  provenance:", json.dumps(prov), flush=True)

    # ---------------- products ----------------
    print("\n-- products --", flush=True)
    D18, td18, lv18 = factor_ctx["n18_D2069"]
    Dline, tdline, lvline = factor_ctx["line_123"]
    DK6, tdK6, lvK6 = factor_ctx["K6min"]
    K21 = al.blockdiag([al.K18_D2069, al.LINE3])
    K24 = al.blockdiag([al.K18_D2069, al.K6MIN])
    products = {}
    prod_ctx = {}
    for name, K, claim, splits, pair in [
        ("n21", K21, al.PRODUCT_CLAIMS["n21"], [10, 11], ((D18, td18, lv18, 18), (Dline, tdline, lvline, 3))),
        ("n24", K24, al.PRODUCT_CLAIMS["n24"], [12, 11, 13], ((D18, td18, lv18, 18), (DK6, tdK6, lvK6, 6))),
    ]:
        (D1, dec1, lv1, n1), (D2, dec2, lv2, n2) = pair
        rec, D, td, levels = product_audit(name, K, claim, splits, D1, D2, dec1, dec2, lv1, n1, lv2, n2)
        products[name] = rec
        prod_ctx[name] = (td, levels)
        print(f"  {name}: n={rec['n']} rank={rec['rank']} piv={rec['pivots']} RREF={rec['K_is_RREF']} "
              f"D={rec['D']} splits={rec['D_splits']} cart={rec['D_cartesian_factor_product_size']} "
              f"D_cart_eq={rec['D_equals_cartesian_factor_product_lex']} "
              f"hit_bad={rec['hitting']['bad_nonzero']}/{rec['hitting']['nonzero_words']} "
              f"claims={rec['claims_all_agree']} add={rec['additivity_all_agree']} lv={rec['levelwise_all_agree']} "
              f"wall={rec['wall_seconds']}s", flush=True)
        print(f"     dec70 R_phi={rec['stats_decimal70']['R_phi']}", flush=True)
        print(f"     dec70 R2={rec['stats_decimal70']['R2']}", flush=True)
        print(f"     dec70 R_J={rec['stats_decimal70']['R_J']}", flush=True)
        print(f"     dec70 R_full={rec['stats_decimal70']['R_full']}", flush=True)
        print(f"     dec70 H-L={rec['stats_decimal70']['HminusL']}  Ea={rec['stats_decimal70']['Ea']}", flush=True)
        print(f"     dec70 target={rec['stats_decimal70']['target']}  Z={rec['stats_decimal70']['Z']}  Cfull={rec['stats_decimal70']['C_full']}", flush=True)
        print(f"     float claims diffs: " + ", ".join(f"{k}:{v['abs_diff']:.2e}" for k, v in rec['claims_float'].items()), flush=True)
        print(f"     additivity max |res|: " + ", ".join(f"{k}:{v['residual']}" for k, v in rec['additivity_decimal70'].items()), flush=True)
    report["products"] = products

    # ---------------- incumbents / record comparison ----------------
    print("\n-- incumbent records (Phase 68 w1 factors, read-only) --", flush=True)
    inc = {}
    if P68_INCUMBENT.exists():
        p68 = json.loads(P68_INCUMBENT.read_text())
        inc["phase68_source_path"] = str(P68_INCUMBENT)
        inc["phase68_source_sha256"] = hashlib.sha256(P68_INCUMBENT.read_bytes()).hexdigest()
        f68 = p68["factors"]
        K15o = [[int(v) % 7 for v in r] for r in f68["n15finalD563"]["K"]]
        K6o = [[int(v) % 7 for v in r] for r in f68["K6min"]["K"]]
        K9o = [[int(v) % 7 for v in r] for r in f68["n9C1"]["K"]]
        K12o = [[int(v) % 7 for v in r] for r in f68["n12new"]["K"]]
        inc["factor_shapes"] = {"K15_old": [len(K15o), len(K15o[0])], "K6min_old": [len(K6o), len(K6o[0])],
                                "K9C1": [len(K9o), len(K9o[0])], "K12new": [len(K12o), len(K12o[0])]}
        inc["factor_rows"] = {"K15_old": K15o, "K6min_old": K6o, "K9C1": K9o, "K12new": K12o}
        # small factors via direct brute D + Decimal
        fdec = {}
        fD = {}
        for nm, KK in [("K15old", K15o), ("K6min_old", K6o), ("K9C1", K9o), ("K12new", K12o)]:
            R, pv = al.rref_mod7(KK)
            Dd = al.build_D_direct(R) if len(KK[0]) <= 12 else al.build_D_mitm(R)
            hitf = al.hitting_brute(R)
            stf = al.trie_float(Dd)
            tdf = al.trie_decimal(Dd, prec=70)
            fD[nm] = Dd
            fdec[nm] = tdf
            inc["factor_" + nm] = {
                "rank": len(R), "pivots": pv, "D": int(len(Dd)),
                "hitting_bad": hitf["bad_nonzero"], "nonzero_words": hitf["nonzero_words"],
                "stats_decimal70": {k: al.dec_to_str(tdf[k]) for k in DEC_KEYS},
                "stats_float": stf,
            }
            print(f"  factor {nm}: rank={len(R)} D={len(Dd)} hit_bad={hitf['bad_nonzero']}/{hitf['nonzero_words']} "
                  f"dec70 R_phi={al.dec_to_str(tdf['R_phi'])}", flush=True)
        # reconstruct old products
        for nm, Kold, mk in [
            ("n21_incumbent", al.blockdiag([K15o, K6o]), "n21"),
            ("n24_incumbent", al.blockdiag([K15o, K9o]), "n24"),
        ]:
            t0 = time.time()
            R, pv = al.rref_mod7(Kold)
            n = len(Kold[0])
            splits = [10, 11] if n == 21 else [12]
            Dm = {sp: al.build_D_mitm(R, split_left=sp) for sp in splits}
            Db = Dm[splits[0]]
            stf = al.trie_float(Db)
            tdf = al.trie_decimal(Db, prec=70)
            rec = {
                "n": n, "K_input": Kold, "rank": len(R), "pivots": pv, "K_is_RREF": R == Kold,
                "D": int(len(Db)), "D_splits": {str(sp): int(len(D)) for sp, D in Dm.items()},
                "D_validity": al.D_valid(R, Db),
                "D_weight_histogram": {str(k): v for k, v in sorted(al.weight_hist(Db).items())},
                "stats_float": stf,
                "stats_decimal70": {k: al.dec_to_str(tdf[k]) for k in DEC_KEYS},
                "wall_seconds": round(time.time() - t0, 3),
            }
            inc[nm] = rec
            print(f"  {nm}: rank={len(R)} D={len(Db)} dec70 R_phi={al.dec_to_str(tdf['R_phi'])} "
                  f"float Rphi={stf['R_phi']:.16f} wall={rec['wall_seconds']}s", flush=True)
        # additive old absolute references (D153 (+) n9C1 ; D153^2)
        getcontext().prec = 70
        old_abs = {
            "n21_abs_n12new_oplus_n9C1_R_phi": al.dec_to_str(fdec["K12new"]["R_phi"] + fdec["K9C1"]["R_phi"]),
            "n24_abs_n12new_sq_R_phi": al.dec_to_str(fdec["K12new"]["R_phi"] * 2),
        }
        inc["additive_absolute_references"] = old_abs
        print("  additive absolute references:", old_abs, flush=True)

        # record comparison
        cmp = {}
        for nm, prod_nm in [("n21_incumbent", "n21"), ("n24_incumbent", "n24")]:
            old = inc[nm]["stats_decimal70"]
            old_f = inc[nm]["stats_float"]
            new = products[prod_nm]["stats_decimal70"]
            new_f = products[prod_nm]["stats_float"]
            brief = al.INCUMBENT_BRIEF[prod_nm]
            imp_dec = Decimal(old["R_phi"]) - Decimal(new["R_phi"])
            imp_f = old_f["R_phi"] - new_f["R_phi"]
            brief_old = Decimal(str(brief["R_phi"]))
            brief_imp = brief_old - Decimal(new["R_phi"])
            metrics = {}
            for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]:
                d_new = float(new_f[k]) if k in new_f else None
                delta = float(old_f[k]) - float(new_f[k])
                metrics[k] = {"incumbent_float": float(old_f[k]), "new_float": float(new_f[k]),
                              "new_minus_old_float": float(new_f[k]) - float(old_f[k]),
                              "improvement_old_minus_new_float": delta,
                              "lower_is_better": k in ("R_phi", "R2", "R_J", "R_full")}
            cmp[prod_nm] = {
                "incumbent_construction": brief["construction"],
                "incumbent_brief_R_phi": brief["R_phi"],
                "incumbent_recomputed_float_R_phi": old_f["R_phi"],
                "incumbent_recomputed_dec70_R_phi": old["R_phi"],
                "brief_minus_recomputed_incumbent_float": float(brief_old - Decimal(str(old_f["R_phi"]))),
                "new_float_R_phi": new_f["R_phi"],
                "new_dec70_R_phi": new["R_phi"],
                "improvement_dec70": al.dec_to_str(imp_dec),
                "improvement_float": imp_f,
                "brief_implied_improvement": str(brief["improvement_claimed"]),
                "brief_implied_improvement_vs_our_new": al.dec_to_str(brief_imp),
                "improvement_agree_with_brief": bool(abs(imp_dec - Decimal(str(brief["improvement_claimed"]))) < Decimal("1e-9")),
                "new_strictly_better_R_phi": bool(imp_dec > 0),
                "new_is_lower_than_n9_best": bool(Decimal(new["R_phi"]) > Decimal(str(al.N9_BEST))),
                "new_R_phi_positive": bool(Decimal(new["R_phi"]) > 0),
                "metrics": metrics,
            }
            print(f"  record {prod_nm}: old={old_f['R_phi']:.16f} new={new_f['R_phi']:.16f} "
                  f"improvement={al.dec_to_str(imp_dec)} (brief {brief['improvement_claimed']}) "
                  f"NEW_RECORD={cmp[prod_nm]['new_strictly_better_R_phi']} agree={cmp[prod_nm]['improvement_agree_with_brief']}", flush=True)
            for k, mv in metrics.items():
                print(f"     {k}: old={mv['incumbent_float']:.12f} new={mv['new_float']:.12f} "
                      f"improvement(old-new)={mv['improvement_old_minus_new_float']:+.6e}", flush=True)
        inc["record_comparison"] = cmp
    else:
        inc["error"] = "phase68 incumbent source missing"
    report["incumbents"] = inc

    # ---------------- overall verdict ----------------
    all_ok = True
    v = {}
    for nm, rec in factors.items():
        v["factor_" + nm] = rec["claims_all_agree"]
        all_ok = all_ok and rec["claims_all_agree"]
    for nm, rec in products.items():
        okp = rec["claims_all_agree"] and rec["D_validity"]["all_valid"] and rec["D_equals_cartesian_factor_product_lex"]
        v["product_" + nm] = okp
        all_ok = all_ok and okp
    if "record_comparison" in inc:
        for nm in ["n21", "n24"]:
            rc = inc["record_comparison"][nm]
            okr = rc["new_strictly_better_R_phi"] and rc["improvement_agree_with_brief"]
            v["new_record_" + nm] = okr
            all_ok = all_ok and okr
    report["verdicts"] = v
    report["overall_pass"] = bool(all_ok)
    report["wall_seconds"] = round(time.time() - t_start, 3)

    outp = OUT / "ptc_phase70_audit.json"
    outp.write_text(json.dumps(report, indent=1, default=jenc))
    print("\n== VERDICT ==")
    for k, vv in v.items():
        print(f"  {k}: {'PASS' if vv else 'FAIL'}")
    print("OVERALL:", "PASS" if all_ok else "FAIL", "wall", report["wall_seconds"], "s")
    print("wrote", outp)
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
