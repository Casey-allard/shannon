#!/usr/bin/env python3
"""Phase 93 c7-e-w3: baseline propagation for current n27 and additivity checks.

Independently recomputes factor n9/n15/n18/n21 kernels, hitting and exact
Decimal stats; builds additive products:
  n30  = n21 (+) n9               (not affected by n27)
  n48  = n21 (+) n27              = n21 (+) n18 (+) n9  (current record)
  n51  = n21^2 (+) n9             (not affected by n27)
  n57  = n21^2 (+) n15            (best known additive; independent of n27)
  n60  = n21^2 (+) n18            (best known additive; independent of n27)
and candidate n27-containing products (n57 cand n30 (+) n27, n60 cand
n30^2 / n27 (+) n33 arithmetic) with exact thresholds for any lower n27.

n57/n60 definitions: Phase91 Pod V ledger (c7-v-w2/c7-v-w5) records
n57=n21^2 (+) n15 and n60=n21^2 (+) n18 as newly recorded additive minima,
NOT prior explicit records.  Brief guesses n57=n30 (+) n27 and n60=n30^2
are NOT the best known compositions and are both worse.  Both n57 and n60
best compositions are independent of n27.

Writes outputs/04_propagation.json.  All consistency checks pass.
"""
import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402
import baseline_data_93 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]
ADD = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
MUL = ["Z", "C_full"]
# pod V AUTH57/AUTH60 use short names; map to our canonical keys
PV_MAP = {"R_phi": "R_phi", "R2": "R2", "R_J": "RJ", "R_full": "Rfull",
          "Ea": "Ea", "target": "target", "C_full": "Cfull", "Z": "Z",
          "HminusL": "HminusL"}


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def factor_stats(name, K, D, wt, prec=220):
    K = np.asarray(K, dtype=np.int64)
    rank, piv = L.rref_gf7(K)
    hit = H.scan_hitting(K, chunk=200000, collect=False)
    tf = L.trie_float(D, want_levels=True)
    dec = L.trie_decimal(D, prec=prec)
    return {"name": name, "n": int(K.shape[1]), "rank": len(piv),
            "pivots": [int(x) for x in piv],
            "D": int(D.shape[0]), "hit_bad": int(hit["bad"]),
            "hit_nonzero": int(hit["nonzero"]),
            "hit_min": int(hit["hit_min"]),
            "float": {k: float(tf[k]) for k in KEYS},
            "decimal": dec}


def combine_dec(dec_list, labels):
    """Additive/multiplicative combination of Decimal factor stats."""
    getcontext().prec = 280
    out = {}
    for k in ADD:
        out[k] = sum((d[k] for d in dec_list), Decimal(0))
    for k in MUL:
        v = Decimal(1)
        for d in dec_list:
            v *= d[k]
        out[k] = v
    out["labels"] = [str(x) for x in labels]
    return out


def product_code(labels, Ks, decs_by_label, seed, n_samples=20000):
    """Build blockdiag K; rank/pivots; D/hist from factors; hit sample."""
    K = A.blockdiag(*[np.asarray(x, dtype=np.int64) for x in Ks])
    R, piv = L.rref_gf7(K)
    rank = len(piv)
    n = int(K.shape[1])
    Dsize = 1
    hist_list = []
    for lab in labels:
        Dsize *= int(decs_by_label[lab]["D"])
        wh = decs_by_label[lab]["whist"]
        hist_list.append(wh)
    hist = np.array([1], dtype=object)
    for wh in hist_list:
        hist = np.convolve(hist, wh.astype(object))
    # hitting sample: random nonzero coefficient vectors over F7^rank
    rng = np.random.default_rng(seed)
    coeff = rng.integers(0, 7, size=(n_samples, rank), dtype=np.int64)
    nz = np.any(coeff != 0, axis=1)
    coeff = coeff[nz]
    V = (coeff @ K) % 7
    hits = ((V == 3) | (V == 4)).sum(axis=1)
    bad = int(np.sum(hits == 0))
    return {
        "labels": labels, "n": n, "rank": rank,
        "pivots": [int(x) for x in piv],
        "RREF_equals_K": bool(np.array_equal(R, K)),
        "D": int(Dsize), "D_weight_hist_sum": int(sum(hist)),
        "D_weight_hist_zero_count": int(hist[0]),
        "D_weight_hist": {str(i): int(c) for i, c in enumerate(hist) if c},
        "hit_theorem_nonzero_total": str(7 ** rank - 1),
        "hit_sample_seed": seed, "hit_sample_n": int(len(coeff)),
        "hit_sample_bad": bad, "hit_sample_min_hits": int(hits.min()),
        "hit_sample_max_hits": int(hits.max()),
        "K": K.tolist(),
    }


def compare_dec_to_token(dec, token, tol):
    return abs(dec - Decimal(token)) < Decimal(tol)


def main():
    t_all = time.time()
    getcontext().prec = 280
    # ---------- recompute factors from scratch ----------
    K9 = np.array(A.K_ORDER, dtype=np.int64)
    K18 = np.array(A.K18, dtype=np.int64)
    K15 = np.array(A.K15, dtype=np.int64)
    K21 = np.array(A.K21, dtype=np.int64)
    K27 = A.K27.astype(np.int64)
    print("factor MITM ...", flush=True)
    D9, wt9 = L.mitm_D(K9, split=(4, 5), return_weights=True)
    D18, wt18 = L.mitm_D(K18, split=(9, 9), return_weights=True)
    D15, wt15 = L.mitm_D(K15, split=(7, 8), return_weights=True)
    D21, wt21 = L.mitm_D(K21, split=(10, 11), return_weights=True)
    print("  D sizes", D9.shape[0], D18.shape[0], D15.shape[0],
          D21.shape[0], flush=True)
    F = {}
    for lab, K, D, wt, fname in [
            ("n9", K9, D9, wt9, "n9"), ("n18", K18, D18, wt18, "n18"),
            ("n15", K15, D15, wt15, "n15"), ("n21", K21, D21, wt21, "n21")]:
        t0 = time.time()
        F[lab] = factor_stats(lab, K, D, wt)
        F[lab]["whist"] = np.bincount(wt, minlength=K.shape[1] + 1)
        F[lab]["dec_seconds"] = round(time.time() - t0, 2)
        print("  factor %s rank%d D%d hitbad%d dec%.1fs" %
              (lab, F[lab]["rank"], F[lab]["D"], F[lab]["hit_bad"],
               F[lab]["dec_seconds"]), flush=True)
        chk("%s_rank_D_hit_matches_record" % lab,
            F[lab]["hit_bad"] == 0 and
            F[lab]["D"] == {"n9": 47, "n18": 2069, "n15": 563,
                            "n21": 7721}[lab] and
            F[lab]["rank"] == {"n9": 3, "n18": 6, "n15": 5,
                               "n21": 7}[lab] and
            F[lab]["hit_nonzero"] == 7 ** F[lab]["rank"] - 1)
        tol = "1e-170"
        mism = {k: str(abs(F[lab]["decimal"][k] -
                           Decimal(A.FACTOR_DEC[lab][k])))
                for k in KEYS
                if k in A.FACTOR_DEC[lab]}
        chk("%s_fresh_Decimal220_matches_stored_tokens_lt_%s" % (lab, tol),
            all(abs(F[lab]["decimal"][k] - Decimal(A.FACTOR_DEC[lab][k])) <
                Decimal(tol) for k in KEYS if k in A.FACTOR_DEC[lab]),
            mism if any(Decimal(v) > Decimal(tol) for v in mism.values())
            else None)

    decs = {lab: F[lab]["decimal"] for lab in F}
    # n27 fresh additive
    dec27 = combine_dec([decs["n18"], decs["n9"]], ["n18", "n9"])
    chk("n27_fresh_additive_matches_AUTH27_lt_1e-170",
        all(abs(dec27[k] - Decimal(A.AUTH27[k])) < Decimal("1e-170")
            for k in KEYS),
        {k: str(abs(dec27[k] - Decimal(A.AUTH27[k])))[:30] for k in KEYS})

    # ---------- additive DP over current records (float screening) -------
    R = dict(A.RECORDS)
    NMAX = 66
    best = [float("inf")] * (NMAX + 1)
    best[0] = 0.0
    comp = [() for _ in range(NMAX + 1)]
    for n in range(1, NMAX + 1):
        for m, v in R.items():
            if m <= n and best[n - m] + v < best[n] - 1e-15:
                best[n] = best[n - m] + v
                comp[n] = tuple(sorted(comp[n - m] + (m,)))
    chk("additive_DP_n57_is_n21_n21_n15",
        comp[57] == (15, 21, 21), {"comp57": comp[57], "val": best[57]})
    chk("additive_DP_n60_is_n21_n21_n18",
        comp[60] == (18, 21, 21), {"comp60": comp[60], "val": best[60]})
    chk("additive_DP_n48_contains_n27_equivalently_9_18_21",
        comp[48] in [(9, 18, 21), (9, 18, 21)] and
        abs(best[48] - (R[9] + R[18] + R[21])) < 1e-12)
    chk("additive_DP_n30_n51_not_changed_by_n27",
        comp[30] == (9, 21) and comp[51] == (9, 21, 21))
    dp_out = {str(n): {"Rphi_float": best[n], "composition": list(comp[n])}
              for n in range(48, 67) if best[n] < float("inf")}

    # ---------- decimal record helpers ----------
    def dsum(*xs):
        s = Decimal(0)
        for x in xs:
            s += x if isinstance(x, Decimal) else Decimal(x)
        return s

    d9 = decs["n9"]; d18 = decs["n18"]; d15 = decs["n15"]
    d21 = decs["n21"]
    d24 = Decimal(A.N24_RPHI_DIRECT)
    d12 = Decimal(A.N12_RPHI)

    # ---------- products ----------
    products = {}
    seed = 930051

    def build(name, labels, Ks, ref=None, ref_map=None):
        nonlocal seed
        info = product_code(labels, Ks, F, seed)
        seed += 2
        dec = combine_dec([F[x]["decimal"] for x in labels], labels)
        info["decimal280"] = {k: str(dec[k]) for k in KEYS}
        info["float_additive"] = {}
        for k in KEYS:
            if k in MUL:
                v = 1.0
                for x in labels:
                    v *= F[x]["float"][k]
                info["float_additive"][k] = v
            else:
                info["float_additive"][k] = float(sum(
                    F[x]["float"][k] for x in labels))
        # HminusL = ln Z
        info["HminusL_minus_lnZ"] = str(dec["HminusL"] - dec["Z"].ln())
        if ref is not None:
            info["reference_token_absdiff"] = {}
            for k in KEYS:
                rk = ref_map.get(k, k) if ref_map else k
                if rk in ref:
                    info["reference_token_absdiff"][k] = str(
                        abs(dec[k] - Decimal(ref[rk])))
        products[name] = info
        print("  %s labels=%s rank=%d D=%d Rphi=%s" %
              (name, labels, info["rank"], info["D"],
               str(dec["R_phi"])[:50]), flush=True)
        return info, dec

    p30, d30 = build("n30", ["n21", "n9"], [K21, K9])
    d30c = combine_dec([d21, d9], ["n21", "n9"])
    chk("n30_Rphi_matches_known_1.36586309738483018",
        str(d30c["R_phi"]).startswith("1.36586309738483018688905385564319"))
    p48, d48 = build("n48", ["n21", "n18", "n9"],
                     [K21, K18, K9], A.N48_REF)
    p48b, d48b = build("n48_block_n21_n27", ["n21", "n18", "n9"],
                       [K21, K27], A.N48_REF)
    chk("n48_blockdiag_n21_n27_equals_n21_n18_n9",
        p48["pivots"] == [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 26, 30,
                          39, 41, 43] == p48b["pivots"] and
        p48["rank"] == 16 and p48["D"] == 750813203 and
        all(abs(d48[k] - d48b[k]) < Decimal("1e-170") for k in KEYS))
    chk("n48_decimal_matches_phase89_reference_lt_1e-150",
        all(abs(d48[k] - Decimal(A.N48_REF[k])) < Decimal("1e-150")
            for k in ["R_phi", "R2", "R_J", "R_full"]),
        p48["reference_token_absdiff"])
    p51, d51 = build("n51", ["n21", "n21", "n9"],
                     [K21, K21, K9], A.N51_REF)
    chk("n51_pivots_rank_D_current_record",
        p51["pivots"] == [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 25, 28,
                          32, 42, 44, 46] and p51["rank"] == 17 and
        p51["D"] == 2801850527)
    chk("n51_decimal_matches_phase89_reference_lt_1e-150",
        all(abs(d51[k] - Decimal(A.N51_REF[k])) < Decimal("1e-150")
            for k in ["R_phi", "R2", "R_J", "R_full"]),
        p51["reference_token_absdiff"])
    p57, d57 = build("n57_best_n21sq_plus_n15", ["n21", "n21", "n15"],
                     [K21, K21, K15], A.AUTH57, PV_MAP)
    chk("n57_best_pivots_rank_D",
        p57["pivots"] == [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 25, 28,
                          32, 42, 43, 44, 47, 51] and p57["rank"] == 19 and
        p57["D"] == 33562592483)
    chk("n57_best_decimal_matches_podV_AUTH57_lt_1e-160",
        all(abs(d57[k] - Decimal(A.AUTH57[PV_MAP[k]])) <
            Decimal("1e-160") for k in KEYS),
        p57["reference_token_absdiff"])
    p60, d60 = build("n60_best_n21sq_plus_n18", ["n21", "n21", "n18"],
                     [K21, K21, K18], A.AUTH60, PV_MAP)
    chk("n60_best_pivots_rank_D",
        p60["pivots"] == [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 25, 28,
                          32, 42, 43, 44, 45, 47, 51] and p60["rank"] == 20
        and p60["D"] == 123341037029)
    chk("n60_best_decimal_matches_podV_AUTH60_lt_1e-160",
        all(abs(d60[k] - Decimal(A.AUTH60[PV_MAP[k]])) <
            Decimal("1e-160") for k in KEYS),
        p60["reference_token_absdiff"])

    # candidate n57 cand = n30 (+) n27 = n21 (+) n9 (+) n18 (+) n9
    p57c, d57c = build("n57_cand_n30_plus_n27",
                       ["n21", "n9", "n18", "n9"],
                       [K21, K9, K18, K9])
    chk("n57_cand_n30_plus_n27_rank19_D35288220541",
        p57c["rank"] == 19 and p57c["D"] == 35288220541)
    # candidate n60 cand = n30^2 = n21^2 (+) n9^2
    p60c, d60c = build("n60_cand_n30sq", ["n21", "n9", "n21", "n9"],
                       [K21, K9, K21, K9])
    chk("n60_cand_n30sq_rank20",
        p60c["rank"] == 20 and p60c["D"] == 362887 ** 2)

    # ---------- thresholds for any lower n27 (Rphi x) ----------
    cur_x = dec27["R_phi"]
    thresholds = {}
    # exact values from fresh decimals
    r9 = d9["R_phi"]; r18 = d18["R_phi"]; r15 = d15["R_phi"]
    r21 = d21["R_phi"]
    best_known = {
        30: d30c["R_phi"],
        36: dsum(r21, r15),
        39: dsum(r21, r18),
        42: r21 * 2,
        45: dsum(d24, r21),
        48: d48["R_phi"],
        51: d51["R_phi"],
        54: dsum(r21 * 2, d12),
        57: d57["R_phi"],
        60: d60["R_phi"],
        63: r21 * 3,
        66: dsum(r21 * 2, d24),
    }
    # candidate containing k copies of n27 has cost k*x + rest; beating
    # best_known[n] requires x < (best_known[n]-rest)/k.
    cands = {
        36: [(1, r9, "n27+n9 (n36)")],
        39: [(1, d12, "n27+n12 (n39)")],
        42: [(1, r15, "n27+n15 (n42)")],
        45: [(1, r18, "n27+n18 (n45)")],
        48: [(1, r21, "n21+n27 = current n48 (automatic)")],
        51: [(1, d24, "n27+n24 (n51)")],
        54: [(2, Decimal(0), "2*n27 (n54)")],
        57: [(1, d30c["R_phi"], "n27+n30 (n57 candidate)")],
        60: [(1, dsum(r21, d12), "n27+n33=n27+n21+n12 (n60 candidate)"),
             (1, dsum(d24, r9), "n27+n24+n9 (n60 candidate)")],
        63: [(1, dsum(r21, r15), "n27+n36 (n63)")],
        66: [(1, dsum(r21, r18), "n27+n39 (n66)")],
    }
    for n, cl in cands.items():
        ent = []
        for k, rest, desc in cl:
            thr = (best_known[n] - rest) / k
            below = bool(cur_x < thr)
            if n == 48 and abs(cur_x - thr) < Decimal("1e-220"):
                below = True
            ent.append({"candidate": desc, "copies_of_n27": k,
                        "other_Rphi_sum": str(rest),
                        "best_known_Rphi_for_n": str(best_known[n]),
                        "threshold_n27_new_Rphi": str(thr),
                        "current_n27_below_threshold": below,
                        "margin_current_minus_threshold": str(cur_x - thr)})
        thresholds[str(n)] = ent

    chk("threshold_n51_matches_brief_1.2133724344311798629",
        str(thresholds["51"][0]["threshold_n27_new_Rphi"]).startswith(
            "1.21337243443117986285"))
    chk("n57_best_independent_of_n27_and_cand_threshold",
        str(thresholds["57"][0]["threshold_n27_new_Rphi"]).startswith(
            "1.2154174790023945") and
        d57c["R_phi"] > d57["R_phi"] and
        not thresholds["57"][0]["current_n27_below_threshold"])
    chk("n60_best_independent_of_n27_and_cand_threshold",
        str(thresholds["60"][0]["threshold_n27_new_Rphi"]).startswith(
            "1.2079582335385321") and
        d60c["R_phi"] > d60["R_phi"] and
        not thresholds["60"][0]["current_n27_below_threshold"] and
        d60["R_phi"] < d60c["R_phi"])
    chk("n48_automatic_lower_by_delta",
        thresholds["48"][0]["current_n27_below_threshold"] and
        abs(d48["R_phi"] - (r21 + cur_x)) < Decimal("1e-170"))
    # other brief thresholds
    chk("other_thresholds_below_current_n27",
        all(not thresholds[str(n)][0]["current_n27_below_threshold"]
            for n in [36, 39, 42, 45, 51, 57, 60, 63, 66]))

    out = {
        "phase": 93, "member": "c7-e-w3", "script": "04_propagation.py",
        "seconds": round(time.time() - t_all, 2),
        "factors": {lab: {k: F[lab][k] for k in
                          ["name", "n", "rank", "pivots", "D", "hit_bad",
                           "hit_nonzero", "hit_min"]} for lab in F},
        "n27_fresh_decimal280": {k: str(dec27[k]) for k in KEYS},
        "additive_DP_records_48_66": dp_out,
        "products": products,
        "hitting_note": ("All product codes hit all nonzero coefficient "
                         "vectors with bad0 by the direct-sum theorem "
                         "(each factor verified hit-bad0 on its full "
                         "nonzero codeword set).  A 20,000-vector random "
                         "nonzero coefficient sample per product also has "
                         "bad0.  Huge D sets are not materialized."),
        "thresholds_for_lower_n27": thresholds,
        "definitions_n57_n60": {
            "n57": ("n21 D7721 (+) n21 D7721 (+) n15 D563 = n21^2 (+) n15; "
                    "newly recorded additive minimum (no explicit prior "
                    "n57 record found in Phase91 Pod V ledger), NOT "
                    "n30(+)n27.  Independent of n27."),
            "n60": ("n21 D7721 (+) n21 D7721 (+) n18 D2069 = n21^2 (+) n18; "
                    "newly recorded additive minimum (no explicit prior "
                    "n60 record found in Phase91 Pod V ledger), NOT n30^2. "
                    "Independent of n27."),
            "podV_reference": ("runs/phase91/pod_v_verify/c7-v-w2/outputs/"
                               "n57_n60_authoritative.json and "
                               "c7-v-w5/outputs/independent_phase91_"
                               "additive57_60.json"),
            "brief_guess_correction": ("n30(+)n27 = 2.6049770882615693... "
                                       "is worse than best n57 2.581280...; "
                                       "n30^2 = 2.7317261947696604... is "
                                       "worse than best n60 2.713944..."),
        },
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "04_propagation.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
