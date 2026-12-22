#!/usr/bin/env python3
"""Phase 68 c7-e-w3 — direct-sum theory, constructed n21/n24, additive predictions.

Theory verified here (and numerically on the actual factors):
  K = K1 (+) K2 is block-diagonal (r1+n2 rows/cols), rank r=r1+r2.
  * Nonzero codewords of K are (c1 K1, c2 K2) for (c1,c2) != (0,0).
    A word is "bad" iff it has no coordinate in {3,4} mod 7.  The zero word
    is bad under this literal definition, so
        bad_nonzero(K1 (+) K2) + 1 = (bad_nonzero(K1)+1)(bad_nonzero(K2)+1).
    Hence hitting (bad_nonzero=0) iff BOTH factors hit.  Verified for the real
    factors and on explicit non-hitting counterexamples.
  * K^perp = K1^perp (+) K2^perp, therefore
        D(K) = D(K1) x D(K2),   |D| = |D1| |D2|,
    weight histogram = convolution of factor histograms.
  * p(d1,d2) = p1(d1) p2(d2), so Z, C_full multiply; Ea, target, H add;
    the sequential-trie conditional collisions at block-1 levels depend only
    on factor 1 and at block-2 levels only on factor 2, hence
        R_phi, R2, R_J, R_full, HminusL  are ADDITIVE.
  * Explicit actual constructions K21 = K15 (+) K6min and K24 = K15 (+) C1:
    rank/pivots/RREF, MITM D vs Cartesian product, DP/convolution histogram,
    brute hitting over ALL nonzero codewords, direct full-product Decimal-80
    and float tries vs factor sums, level-by-level collision identities.

Record comparisons use the prior records quoted in PHASE68_BRIEF /
PHASE63_RESULTS.json (n21 Phase63 D153 (+) C1 .9887710714387481; n24 Phase63
D153^2 1.1181765605792284).  Only the stated finite-n R_phi residual is
compared; no global-optimality or asymptotic Theta claim is made.

Outputs: outputs/02_additivity_predictions.json and .log
"""
import json
import os
import sys
import time
from decimal import Decimal, getcontext

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import own_lib as L

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

K15 = np.array([
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
], dtype=np.int64)
K6 = np.array([[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]], dtype=np.int64)
K9 = np.array([
    [1, 0, 4, 3, 5, 1, 0, 6, 0],
    [0, 1, 2, 0, 0, 4, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 1, 2, 3],
], dtype=np.int64)
KBAD = np.array([[1]], dtype=np.int64)  # n=1 line: 4 of 6 nonzero multiples bad

checks = []


def chk(name, cond, detail=None):
    checks.append({"name": name, "ok": bool(cond), "detail": detail})
    if not cond:
        raise AssertionError("%s failed: %r" % (name, detail))


def dstr(x, digits=60):
    return format(x, ".%dg" % digits)


def dec_abs(x):
    return -x if x < 0 else x


# ---------------------------------------------------------------------------
# chunked brute hitting over all nonzero codewords (works for 7^8-1 rows)
# ---------------------------------------------------------------------------
def coeff_chunk(start, stop, r):
    """Coefficient rows for indices in [start, stop) (base-7 digits)."""
    idx = np.arange(start, stop, dtype=np.int64)
    out = np.empty((len(idx), r), dtype=np.int64)
    z = idx.copy()
    for j in range(r - 1, -1, -1):
        out[:, j] = z % 7
        z //= 7
    return out


def hitting_brute_chunked(K, chunk=131072, progress=False):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    total = 7 ** r - 1
    bad = 0
    hitsum = 0
    hitmin = n + 1
    hitmax = -1
    hist = np.zeros(n + 1, dtype=np.int64)
    t0 = time.time()
    done = 0
    for start in range(1, total + 1, chunk):
        stop = min(start + chunk, total + 1)
        c = coeff_chunk(start, stop, r)
        V = (c @ K) % 7
        hits = ((V == 3) | (V == 4)).sum(axis=1)
        bad += int(np.sum(hits == 0))
        hitsum += int(hits.sum())
        hitmin = min(hitmin, int(hits.min()))
        hitmax = max(hitmax, int(hits.max()))
        hist += np.bincount(hits, minlength=n + 1)
        done += stop - start
        if progress and done % (chunk * 10) < chunk:
            print("    chunked hitting %d/%d bad=%d t=%.1fs" % (
                done, total, bad, time.time() - t0), flush=True)
    return {
        "n_nonzero_codewords": int(total),
        "bad": int(bad),
        "hit_min": int(hitmin),
        "hit_max": int(hitmax),
        "hit_mean": float(hitsum / total),
        "hit_exact_sum": int(hitsum),
        "hit_hist": {int(i): int(hist[i]) for i in range(len(hist)) if hist[i]},
        "wall_s": time.time() - t0,
    }


def block_diag(K1, K2):
    r1, n1 = K1.shape
    r2, n2 = K2.shape
    out = np.zeros((r1 + r2, n1 + n2), dtype=np.int64)
    out[:r1, :n1] = K1 % 7
    out[r1:, n1:] = K2 % 7
    return out


def main():
    t0 = time.time()
    getcontext().prec = 80
    results = {}

    # ------------------------------------------------------------------
    # 1. Factor values (recomputed here, independent of script 01)
    # ------------------------------------------------------------------
    factors = {}
    for name, K in (("n15", K15), ("n6", K6), ("n9", K9)):
        D, w = L.mitm_D(K, return_weights=True)
        tf = L.trie_float(D)
        td = L.trie_decimal(D, prec=80)
        factors[name] = {"K": K, "D": D, "w": w, "tf": tf, "td": td}
        print("factor", name, "D", len(D), "bad", L.hitting_brute(K)["bad"],
              "Rphi", dstr(td["R_phi"], 30), flush=True)

    # ------------------------------------------------------------------
    # 2. Theory: hitting iff both (explicit non-hitting counterexamples)
    # ------------------------------------------------------------------
    bad_K1 = L.hitting_brute(KBAD)
    Kbad6 = block_diag(KBAD, K6)
    bad_bad6 = L.hitting_brute(Kbad6)
    Kbadbad = block_diag(KBAD, KBAD)
    bad_badbad = L.hitting_brute(Kbadbad)
    theory_hitting = {
        "statement": "bad_nonzero(K1 (+) K2)+1 = (bad1+1)(bad2+1); "
                     "hence hitting iff both factors hit",
        "KBAD_n1": {"rows": KBAD.tolist(), "bad": bad_K1["bad"],
                    "nonzero": bad_K1["n_nonzero_codewords"]},
        "KBAD_bad__K6_hits": {"bad_actual": bad_bad6["bad"],
                              "bad_predicted": (bad_K1["bad"] + 1) * (0 + 1) - 1,
                              "note": "KBAD is NOT hitting; product is NOT hitting although K6 hits"},
        "KBAD_bad__KBAD_bad": {"bad_actual": bad_badbad["bad"],
                               "bad_predicted": (bad_K1["bad"] + 1) * (bad_K1["bad"] + 1) - 1},
        "K6_bad": int(L.hitting_brute(K6)["bad"]),
    }
    chk("theory_badfactor_x_hitting_is_bad",
        bad_bad6["bad"] == (bad_K1["bad"] + 1) * (0 + 1) - 1 and bad_bad6["bad"] > 0,
        [bad_bad6["bad"], bad_K1["bad"]])
    chk("theory_bad_x_bad_formula",
        bad_badbad["bad"] == (bad_K1["bad"] + 1) ** 2 - 1 and bad_badbad["bad"] > 0,
        [bad_badbad["bad"]])
    chk("theory_kbad_not_hitting", bad_K1["bad"] > 0, bad_K1["bad"])
    results["theory_hitting"] = theory_hitting

    # ------------------------------------------------------------------
    # 3. Explicit constructed products K21 = K15 (+) K6, K24 = K15 (+) K9
    # ------------------------------------------------------------------
    K21 = block_diag(K15, K6)
    K24 = block_diag(K15, K9)
    results["products_input"] = {"K21_rows": K21.tolist(), "K24_rows": K24.tolist()}

    prod = {}
    for tag, K, f1, f2, nsplit, old_rec in (
        ("n21", K21, factors["n15"], factors["n6"], (10, 11),
         {"name": "Phase63 D153 (+) n9C1", "rank": 7, "D": 6273,
          "R_phi": 0.9887710714387481, "R2": 0.5955178546304474,
          "R_J": 0.45442414058967895, "R_full": -0.19154912281076086}),
        ("n24", K24, factors["n15"], factors["n9"], (12, 12),
         {"name": "Phase63 D153^2", "rank": 8, "D": 23409,
          "R_phi": 1.1181765605792284, "R2": 0.6681327339579282,
          "R_J": 0.5035891349066128, "R_full": -0.28880936058040696}),
    ):
        r1, n1 = f1["K"].shape
        r2, n2 = f2["K"].shape
        r, n = r1 + r2, n1 + n2
        print("=== product", tag, "shape", K.shape, flush=True)
        p = {"K_shape": [int(r), int(n)], "blocks": [n1, n2],
             "expected_rank": int(r), "expected_D": int(len(f1["D"]) * len(f2["D"])),
             "expected_nonzero_codewords": int(7 ** r - 1)}
        # RREF / rank / pivots
        is_r, piv = L.is_rref(K)
        p["is_rref"] = bool(is_r)
        p["rank"] = int(len(piv))
        p["pivots"] = [int(x) for x in piv]
        chk(tag + "_block_diag_is_rref", is_r)
        chk(tag + "_rank_sum", len(piv) == r, len(piv))
        chk(tag + "_pivots_concat",
            [int(x) for x in piv] == [int(x) for x in L.is_rref(f1["K"])[1]] +
            [int(x) + n1 for x in L.is_rref(f2["K"])[1]], p["pivots"])
        # MITM D directly on the product
        t = time.time()
        Dp, wp = L.mitm_D(K, split=nsplit, return_weights=True)
        p["D_mitm_size"] = int(len(Dp))
        p["D_mitm_wall_s"] = time.time() - t
        chk(tag + "_D_mitm_size", len(Dp) == p["expected_D"],
            [len(Dp), p["expected_D"]])
        # Cartesian product factor D
        Dcart = L.cartesian_D(f1["D"], f2["D"])
        p["D_cartesian_size"] = int(len(Dcart))
        p["D_keys_sorted"] = bool(np.array_equal(
            np.sort(L.row_keys_int(Dp)), np.sort(L.row_keys_int(Dcart))))
        p["D_set_equal_mitm_vs_cartesian"] = bool(
            L.set_equal_rows(Dp, Dcart))
        chk(tag + "_D_equals_cartesian_product", p["D_set_equal_mitm_vs_cartesian"])
        p["D_rows_equal_mitm_vs_cartesian_sorted"] = bool(
            np.array_equal(Dp.astype(np.int8), Dcart.astype(np.int8)))
        chk(tag + "_D_rows_equal_sorted", p["D_rows_equal_mitm_vs_cartesian_sorted"])
        # weight histogram convolution
        h1 = np.bincount(np.asarray(f1["w"], dtype=np.int64), minlength=n1 + 1)
        h2 = np.bincount(np.asarray(f2["w"], dtype=np.int64), minlength=n2 + 1)
        hconv = np.convolve(h1, h2)
        hprod = np.bincount(np.asarray(wp, dtype=np.int64), minlength=n + 1)
        p["D_weight_histogram"] = {int(i): int(c) for i, c in enumerate(hprod) if c}
        p["weight_hist_equals_convolution"] = bool(np.array_equal(hconv, hprod))
        chk(tag + "_weight_histogram_convolution", p["weight_hist_equals_convolution"])
        p["weight_sum"] = int(wp.sum())
        # brute hitting over ALL nonzero codewords
        print("  brute hitting over", p["expected_nonzero_codewords"], "codewords", flush=True)
        hb = hitting_brute_chunked(K, chunk=131072, progress=True)
        p["hitting_brute"] = hb
        p["hitting_brute_bad_formula"] = int(
            (L.hitting_brute(f1["K"])["bad"] + 1) * (L.hitting_brute(f2["K"])["bad"] + 1) - 1)
        chk(tag + "_hitting_brute_bad_zero", hb["bad"] == 0, hb["bad"])
        chk(tag + "_hitting_nonzero_7^r-1",
            hb["n_nonzero_codewords"] == 7 ** r - 1, hb["n_nonzero_codewords"])
        chk(tag + "_hitting_formula_equals_brute",
            hb["bad"] == p["hitting_brute_bad_formula"],
            [hb["bad"], p["hitting_brute_bad_formula"]])
        # direct full-product float metrics
        tf = L.trie_float(Dcart)
        # direct full-product Decimal-80 metrics
        t = time.time()
        td = L.trie_decimal(Dcart, prec=80)
        p["direct_decimal_wall_s"] = time.time() - t
        tf1, tf2 = f1["tf"], f2["tf"]
        td1, td2 = f1["td"], f2["td"]
        base = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target")
        add = {k: td1[k] + td2[k] for k in base}
        add["Z"] = td1["Z"] * td2["Z"]
        add["C_full"] = td1["C_full"] * td2["C_full"]
        p["factor_decimal"] = {
            "n15": {k: dstr(td1[k], 60) for k in base + ("Z", "C_full")},
            "second": {k: dstr(td2[k], 60) for k in base + ("Z", "C_full")},
        }
        p["additive_predicted_decimal"] = {k: dstr(add[k], 60) for k in base + ("Z", "C_full")}
        p["direct_decimal"] = {k: dstr(td[k], 60) for k in base + ("Z", "C_full")}
        p["direct_float"] = {k: tf[k] for k in base + ("Z", "C_full")}
        p["additive_predicted_float_mirror"] = {k: float(add[k]) for k in base + ("Z", "C_full")}
        # Decimal direct-vs-additive differences
        dd = {}
        for k in base + ("Z", "C_full"):
            dd[k] = dstr(td[k] - add[k], 12)
        p["direct_minus_additive_decimal"] = dd
        # numeric absolute differences via Decimal
        absdd = {k: dec_abs(td[k] - add[k]) for k in base + ("Z", "C_full")}
        p["max_abs_direct_minus_additive_decimal"] = dstr(max(absdd.values()), 12)
        chk(tag + "_direct_equals_additive_decimal_within_1e-60",
            max(absdd.values()) < Decimal(10) ** -60,
            {k: dstr(v, 12) for k, v in absdd.items()})
        # float direct vs float additive sums
        fadd = {k: tf1[k] + tf2[k] for k in base}
        fadd["Z"] = tf1["Z"] * tf2["Z"]
        fadd["C_full"] = tf1["C_full"] * tf2["C_full"]
        fd = {k: abs(tf[k] - fadd[k]) for k in base + ("Z", "C_full")}
        p["float_direct_minus_additive"] = {
            k: tf[k] - fadd[k] for k in base + ("Z", "C_full")}
        p["max_abs_float_direct_minus_additive"] = max(fd.values())
        chk(tag + "_direct_equals_additive_float_within_1e-12",
            max(fd.values()) < 1e-12, max(fd.values()))
        # level-by-level collision identities
        lev = {}
        for key, dkey in (("EC", "EC"), ("EL", "EL_levels"),
                          ("EP", "Ephi_levels"), ("EH", "EH_levels")):
            a = td[dkey][:n1]
            b = td1[dkey]
            c = td[dkey][n1:]
            e = td2[dkey]
            d1 = max((dec_abs(x - y) for x, y in zip(a, b)), default=Decimal(0))
            d2 = max((dec_abs(x - y) for x, y in zip(c, e)), default=Decimal(0))
            lev[key] = {"max_abs_block1_vs_factor1": dstr(d1, 12),
                        "max_abs_block2_vs_factor2": dstr(d2, 12),
                        "equal_within_1e-60": bool(d1 < Decimal(10) ** -60 and
                                                   d2 < Decimal(10) ** -60)}
            chk(tag + "_level_" + key + "_block_identity", lev[key]["equal_within_1e-60"],
                lev[key])
        p["level_identities"] = lev
        p["direct_level_nodes"] = [int(x) for x in tf["nodes"]]
        # record comparison
        rec = {"prior_record": old_rec,
               "prior_record_brief_note": (
                   "PHASE68_BRIEF quotes .9887710714387481 for n21; PHASE63_RESULTS.json "
                   "has Rphi .9887710714387481 / R2 .5955178546304474 / RJ .45442414058967895 / "
                   "Rfull -.19154912281076086 for D153 (+) n9C1 rank7 D6273."
                   if tag == "n21" else
                   "PHASE68_BRIEF quotes 1.1181765605792 (rounded); PHASE63_RESULTS.json "
                   "has Rphi 1.1181765605792284 / R2 .6681327339579282 / RJ .5035891349066128 / "
                   "Rfull -.28880936058040696 for D153^2 rank8 D23409."),
               "comparison": {}}
        for k in ("R_phi", "R2", "R_J", "R_full"):
            newv = float(td[k])
            oldv = old_rec[k]
            delta = newv - oldv
            rec["comparison"][k] = {
                "predicted_exact_decimal": dstr(td[k], 60),
                "predicted_float_mirror": newv,
                "prior_record_value": oldv,
                "delta_predicted_minus_prior": delta,
                "abs_delta": abs(delta),
                "direction": ("lower" if delta < 0 else "higher"),
            }
        rec["R_phi_improvement"] = -rec["comparison"]["R_phi"]["delta_predicted_minus_prior"]
        rec["R_phi_improves_prior_record"] = bool(
            rec["comparison"]["R_phi"]["delta_predicted_minus_prior"] < 0)
        rec["all_four_metrics_improve"] = bool(all(
            rec["comparison"][k]["delta_predicted_minus_prior"] < 0
            for k in ("R_phi", "R2", "R_J", "R_full")))
        chk(tag + "_Rphi_strictly_lower_than_prior_record",
            rec["R_phi_improves_prior_record"], rec["R_phi_improvement"])
        p["record_comparison"] = rec
        prod[tag] = p
        print("  rank", p["rank"], "D", p["D_mitm_size"],
              "bad", hb["bad"], "/", hb["n_nonzero_codewords"],
              "Rphi", dstr(td["R_phi"], 30), flush=True)
        print("  additive Rphi", dstr(add["R_phi"], 30),
              "| direct-additive max", p["max_abs_direct_minus_additive_decimal"], flush=True)
        print("  R_phi improvement vs prior record:",
              rec["R_phi_improvement"], flush=True)
        print("  deltas R2/RJ/Rfull:",
              [rec["comparison"][k]["delta_predicted_minus_prior"]
               for k in ("R2", "R_J", "R_full")], flush=True)

    results["products"] = prod

    # ------------------------------------------------------------------
    # 4. Brief-predicted float strings vs exact additive Decimal
    # ------------------------------------------------------------------
    brief_pred = {
        "n21": {"R_phi": 0.984332360392345, "R2": 0.596990238012978,
                "R_J": 0.453854861024855, "R_full": -0.226803863979203,
                "HminusL": 2.058242447593166},
        "n24": {"R_phi": 1.117167747200118, "R2": 0.686486935714896,
                "R_J": 0.510593414712461, "R_full": -0.322119417578307,
                "HminusL": 2.352277082963618},
    }
    bp = {}
    for tag in ("n21", "n24"):
        bp[tag] = {}
        for k, v in brief_pred[tag].items():
            ours = float(prod[tag]["additive_predicted_float_mirror"][k])
            bp[tag][k] = {"brief_predicted_float": v,
                          "our_exact_additive_float_mirror": ours,
                          "brief_minus_ours": v - ours,
                          "abs_diff": abs(v - ours)}
        mx = max(x["abs_diff"] for x in bp[tag].values())
        bp[tag]["max_abs_diff"] = mx
        chk(tag + "_brief_predicted_within_1e-12_of_exact_additive", mx < 1e-12, mx)
    results["brief_predicted_comparison"] = bp

    # ------------------------------------------------------------------
    # 5. Honesty / scope notes
    # ------------------------------------------------------------------
    results["scope_and_limits"] = [
        "Finite n=21 and n=24 explicit block-diagonal codes only; identity "
        "contiguous coordinate order (n15 block first, then new factor).",
        "Direct-sum values are predicted exactly by the product theorem and "
        "confirmed here by direct full-product Decimal-80 tries and brute "
        "hitting over all nonzero codewords; w1/w2 independently construct/audit.",
        "R_phi (lower is the residual-record objective in this program) is "
        "strictly lower than the quoted prior n21/n24 records; R2, R_J, R_full "
        "do not all move in the same direction (see record_comparison).",
        "No claim of global optimality over n21/n24 codes, no order/interleaving "
        "optimization, no asymptotic Theta(C7) claim; corridor unchanged; EOH out of scope.",
    ]

    out = {
        "phase": 68, "member": "c7-pod-e/p68-w3",
        "script": "02_additivity_predictions.py",
        "python": sys.version.split()[0], "numpy": np.__version__,
        "precision": "Decimal prec=80; 60 significant digits in output strings",
        "theory": {
            "rank": "rank(K1 (+) K2) = rank(K1) + rank(K2) (block columns disjoint)",
            "hitting": "bad_nonzero(K)+1 = (bad1+1)(bad2+1); "
                       "hitting(K) iff hitting(K1) and hitting(K2)",
            "D": "K^perp = K1^perp (+) K2^perp; D(K) = D(K1) x D(K2); "
                 "|D| = |D1| |D2|; weight histogram = convolution",
            "metrics": "p(d1,d2)=p1(d1)p2(d2); Z and C_full multiply, Ea/target/H add; "
                       "sequential trie collision levels split by block, hence "
                       "R_phi,R2,R_J,R_full,HminusL additive",
        },
        "theory_hitting": theory_hitting,
        "products": prod,
        "brief_predicted_comparison": bp,
        "scope_and_limits": results["scope_and_limits"],
        "checks_total": len(checks),
        "checks_passed": sum(1 for c in checks if c["ok"]),
        "all_checks_ok": all(c["ok"] for c in checks),
        "checks": checks,
        "wall_s": time.time() - t0,
    }
    with open(os.path.join(OUT, "02_additivity_predictions.json"), "w") as f:
        json.dump(out, f, indent=1)
    with open(os.path.join(OUT, "02_additivity_predictions.log"), "w") as f:
        f.write("Phase68 c7-e-w3 02_additivity_predictions CHECK=%d/%d wall=%.3fs\n" % (
            out["checks_passed"], out["checks_total"], out["wall_s"]))
        f.write("K21 rows=%s\nK24 rows=%s\n" % (K21.tolist(), K24.tolist()))
        for tag in ("n21", "n24"):
            p = prod[tag]
            f.write("[%s] shape=%s rank=%s pivots=%s is_rref=%s\n" % (
                tag, p["K_shape"], p["rank"], p["pivots"], p["is_rref"]))
            f.write("  D_mitm=%d D_cartesian=%d set_equal=%s hist_conv=%s\n" % (
                p["D_mitm_size"], p["D_cartesian_size"],
                p["D_set_equal_mitm_vs_cartesian"], p["weight_hist_equals_convolution"]))
            hb = p["hitting_brute"]
            f.write("  hitting brute bad=%d / %d (formula=%d) hit_min=%d hit_max=%d\n" % (
                hb["bad"], hb["n_nonzero_codewords"], p["hitting_brute_bad_formula"],
                hb["hit_min"], hb["hit_max"]))
            f.write("  additive predicted (Decimal-80, 60 sig digits):\n")
            for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"):
                f.write("    %-8s %s\n" % (k, p["additive_predicted_decimal"][k]))
            f.write("  direct full-product (Decimal-80):\n")
            for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"):
                f.write("    %-8s %s\n" % (k, p["direct_decimal"][k]))
            f.write("  max |direct - additive| (Decimal) = %s ; float = %.3g\n" % (
                p["max_abs_direct_minus_additive_decimal"],
                p["max_abs_float_direct_minus_additive"]))
            f.write("  direct float: R_phi=%r R2=%r R_J=%r R_full=%r HminusL=%r\n" % (
                p["direct_float"]["R_phi"], p["direct_float"]["R2"],
                p["direct_float"]["R_J"], p["direct_float"]["R_full"],
                p["direct_float"]["HminusL"]))
            r = p["record_comparison"]
            f.write("  prior record: %s\n" % r["prior_record"])
            for k in ("R_phi", "R2", "R_J", "R_full"):
                c = r["comparison"][k]
                f.write("    %-6s prior=%.17g predicted=%.17g delta=%+.17g (%s)\n" % (
                    k, c["prior_record_value"], c["predicted_float_mirror"],
                    c["delta_predicted_minus_prior"], c["direction"]))
            f.write("  R_phi_improvement=%.17g all_four_improve=%s\n" % (
                r["R_phi_improvement"], r["all_four_metrics_improve"]))
            f.write("  level identities: %s\n" % json.dumps(p["level_identities"]))
        for tag in ("n21", "n24"):
            f.write("[brief predicted %s] max|brief-ours|=%.3g\n" % (
                tag, bp[tag]["max_abs_diff"]))
        f.write("ALL_CHECKS_OK=%s\n" % out["all_checks_ok"])
    print("ALL_CHECKS_OK", out["all_checks_ok"], "checks", out["checks_passed"],
          "/", out["checks_total"], "wall %.2fs" % out["wall_s"])


if __name__ == "__main__":
    main()
