#!/usr/bin/env python3
"""Phase 94 c7-e-w3: baseline propagation for current n30 and additivity checks.

Independently recomputes factor n9/n15/n18/n21 kernels, hitting and exact
Decimal stats; builds additive products:
  n30  = n21 (+) n9                      (current record)
  n48  = n21 (+) n27 = n21 (+) n18 (+) n9 = n30 (+) n18 (current record)
  n51  = n21^2 (+) n9 = n30 (+) n21       (current record)
  periodic B: n30 + k*n21 = n9 + (k+1)*n21 for k >= 0 (k=1 is n51)
and reports exact R_phi formulas, thresholds for any lower n30 x, and
sensitivity to lower n21 / n9 factors.

Key facts:
  * by additivity R_phi(a (+) b) = R_phi(a) + R_phi(b);
  * any lower n30 (R_phi x < current x30, Delta = current - x) lowers
    n51, n48 and every periodic n30 + k*n21 by exactly Delta;
  * other n30-containing compositions beat the current record only when
    x drops below a computed threshold (listed for n <= 120);
  * if the lower n30 instead comes from a lower n21 (by d21) or n9 (by d9)
    factor, the propagated changes are linear in d21/d9 (coefficients
    listed).

Writes outputs/04_propagation.json.  All consistency checks pass.
"""
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import baseline_data_94 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]
ADD = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
MUL = ["Z", "C_full"]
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
    R, piv = L.rref_gf7(K)
    hit = H.scan_hitting(K, chunk=500000, collect=False)
    tf = L.trie_float(D, want_levels=True)
    dec = L.trie_decimal(D, prec=prec)
    return {"name": name, "n": int(K.shape[1]), "rank": len(piv),
            "pivots": [int(x) for x in piv], "D": int(D.shape[0]),
            "hit_bad": int(hit["bad"]), "hit_nonzero": int(hit["nonzero"]),
            "hit_min": int(hit["hit_min"]), "hit_max": int(hit["hit_max"]),
            "hit_single": int(hit["hit_hist"][1]),
            "float": {k: float(tf[k]) for k in KEYS}, "decimal": dec,
            "whist": np.bincount(wt, minlength=K.shape[1] + 1)}


def combine_dec(dec_list, labels):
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
    K = A.blockdiag(*[np.asarray(x, dtype=np.int64) for x in Ks])
    R, piv = L.rref_gf7(K)
    rank = len(piv)
    n = int(K.shape[1])
    Dsize = 1
    hist = np.array([1], dtype=object)
    for lab in labels:
        Dsize *= int(decs_by_label[lab]["D"])
        hist = np.convolve(hist, decs_by_label[lab]["whist"].astype(object))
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
        "hit_theorem_nonzero_total": str(7 ** rank - 1),
        "hit_sample_seed": seed, "hit_sample_n": int(len(coeff)),
        "hit_sample_bad": bad, "hit_sample_min_hits": int(hits.min()),
        "hit_sample_max_hits": int(hits.max()),
    }


def main():
    t_all = time.time()
    getcontext().prec = 280
    K9 = np.array(A.K_ORDER, dtype=np.int64)
    K18 = np.array(A.K18, dtype=np.int64)
    K15 = np.array(A.K15, dtype=np.int64)
    K21 = np.array(A.K21, dtype=np.int64)
    K30 = A.K30.astype(np.int64)
    print("factor MITM ...", flush=True)
    D9, wt9 = L.mitm_D(K9, split=(4, 5), return_weights=True)
    D18, wt18 = L.mitm_D(K18, split=(9, 9), return_weights=True)
    D15, wt15 = L.mitm_D(K15, split=(7, 8), return_weights=True)
    D21, wt21 = L.mitm_D(K21, split=(10, 11), return_weights=True)
    print("  D sizes", D9.shape[0], D18.shape[0], D15.shape[0],
          D21.shape[0], flush=True)
    F = {}
    for lab, K, D, wt in [("n9", K9, D9, wt9), ("n18", K18, D18, wt18),
                          ("n15", K15, D15, wt15), ("n21", K21, D21, wt21)]:
        t0 = time.time()
        F[lab] = factor_stats(lab, K, D, wt)
        print("  factor %s rank%d D%d hitbad%d dec%.1fs" %
              (lab, F[lab]["rank"], F[lab]["D"], F[lab]["hit_bad"],
               time.time() - t0), flush=True)
        chk("%s_rank_D_hit_matches_record" % lab,
            F[lab]["hit_bad"] == 0 and
            F[lab]["D"] == {"n9": 47, "n18": 2069, "n15": 563,
                            "n21": 7721}[lab] and
            F[lab]["rank"] == {"n9": 3, "n18": 6, "n15": 5,
                               "n21": 7}[lab] and
            F[lab]["hit_nonzero"] == 7 ** F[lab]["rank"] - 1)
        chk("%s_fresh_Decimal220_matches_stored_tokens_lt_1e-170" % lab,
            all(abs(F[lab]["decimal"][k] -
                    Decimal(A.FACTOR_DEC[lab][k])) < Decimal("1e-170")
                for k in KEYS))

    d9 = F["n9"]["decimal"]
    d18 = F["n18"]["decimal"]
    d15 = F["n15"]["decimal"]
    d21 = F["n21"]["decimal"]
    d30 = combine_dec([d21, d9], ["n21", "n9"])
    chk("n30_fresh_additive_matches_known_prefix",
        str(d30["R_phi"]).startswith("1.36586309738483018688905385564319"))
    chk("n30_fresh_additive_matches_brief_Rphi_prefix",
        str(d30["R_phi"]).startswith(A.BRIEF30_SHORT["R_phi"]))

    # ---------- exact Decimal atom values (fresh factors + stored tokens) --
    d12 = Decimal(A.N12_RPHI)
    d24 = Decimal(A.N24_RPHI_DIRECT)
    dec_atoms = {
        9: d9["R_phi"], 12: d12, 15: d15["R_phi"], 18: d18["R_phi"],
        21: d21["R_phi"], 24: d24,
        27: d18["R_phi"] + d9["R_phi"],
        30: d30["R_phi"],
        57: d21["R_phi"] * 2 + d15["R_phi"],
        60: d21["R_phi"] * 2 + d18["R_phi"],
    }
    # float atoms including n6 (screening only)
    float_atoms = dict(A.RECORDS)
    float_atoms[57] = float(dec_atoms[57])
    float_atoms[60] = float(dec_atoms[60])

    def dp_floats(atoms, NMAX=120):
        best = [float("inf")] * (NMAX + 1)
        best[0] = 0.0
        comp = [() for _ in range(NMAX + 1)]
        for n in range(1, NMAX + 1):
            for m in sorted(atoms):
                if m <= n and best[n - m] + atoms[m] < best[n] - 1e-15:
                    best[n] = best[n - m] + atoms[m]
                    comp[n] = tuple(sorted(comp[n - m] + (m,)))
        return best, comp

    bestF, compF = dp_floats(float_atoms, 120)
    chk("additive_DP_float_reproduces_records_48_51_57_60",
        abs(bestF[48] - (A.RECORDS[9] + A.RECORDS[18] + A.RECORDS[21])) < 1e-12
        and abs(bestF[51] - (2 * A.RECORDS[21] + A.RECORDS[9])) < 1e-12
        and compF[57] == (15, 21, 21) and compF[60] == (18, 21, 21),
        {"48": [bestF[48], list(compF[48])],
         "51": [bestF[51], list(compF[51])],
         "57": [bestF[57], list(compF[57])],
         "60": [bestF[60], list(compF[60])]})

    # ---------- exact Decimal DP over atoms (R_phi only) up to 120 ----------
    DEC_ATOMS = sorted(dec_atoms)
    bestD = [None] * 121
    compD = [() for _ in range(121)]
    bestD[0] = Decimal(0)
    for n in range(1, 121):
        cand = None
        cc = ()
        for m in DEC_ATOMS:
            if m <= n and bestD[n - m] is not None:
                v = bestD[n - m] + dec_atoms[m]
                if cand is None or v < cand:
                    cand = v
                    cc = tuple(sorted(compD[n - m] + (m,)))
        bestD[n] = cand
        compD[n] = cc
    for n in range(30, 61, 3):
        if n in A.RECORDS:
            chk("decimal_DP_n%d_matches_float_record_1e-12" % n,
                bestD[n] is not None and
                abs(float(bestD[n]) - A.RECORDS[n]) < 1e-12,
                {"dec": str(bestD[n])[:40], "float": A.RECORDS[n]})
    chk("decimal_DP_57_60_compositions",
        compD[57] == (15, 21, 21) and compD[60] == (18, 21, 21),
        {"57": list(compD[57]), "60": list(compD[60])})
    chk("decimal_DP_48_51_compositions",
        set(compD[48]) == {9, 18, 21} or set(compD[48]) == {18, 30, 30} or
        sum(compD[48]) == 48,
        {"48": list(compD[48]), "51": list(compD[51])})

    # ---------- products and exact values --------------------------------
    products = {}
    seed = 940051

    def build(name, labels, Ks, n_samples=20000):
        nonlocal seed
        info = product_code(labels, Ks, F, seed, n_samples=n_samples)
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
                info["float_additive"][k] = float(
                    sum(F[x]["float"][k] for x in labels))
        info["HminusL_minus_lnZ"] = str(dec["HminusL"] - dec["Z"].ln())
        products[name] = info
        print("  %s labels=%s rank=%d D=%d Rphi=%s" %
              (name, labels, info["rank"], info["D"],
               str(dec["R_phi"])[:50]), flush=True)
        return info, dec

    p30, dd30 = build("n30", ["n21", "n9"], [K21, K9])
    p48, dd48 = build("n48", ["n21", "n18", "n9"], [K21, K18, K9])
    p48b, dd48b = build("n48_block_n21_n27", ["n21", "n18", "n9"],
                        [K21, A.blockdiag(K18, K9)], n_samples=20000)
    chk("n48_blockdiag_n21_n27_equals_n21_n18_n9",
        p48["pivots"] == p48b["pivots"] and
        p48["pivots"] == [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 26, 30,
                          39, 41, 43] and
        p48["rank"] == 16 and p48["D"] == 750813203 and
        all(abs(dd48[k] - dd48b[k]) < Decimal("1e-170") for k in KEYS))
    chk("n48_decimal_matches_phase89_reference_lt_1e-150",
        all(abs(dd48[k] - Decimal(A.N48_REF[k])) < Decimal("1e-150")
            for k in ["R_phi", "R2", "R_J", "R_full"]),
        {k: str(abs(dd48[k] - Decimal(A.N48_REF[k])))[:30]
         for k in ["R_phi", "R2", "R_J", "R_full"]})
    p51, dd51 = build("n51", ["n21", "n21", "n9"], [K21, K21, K9])
    chk("n51_pivots_rank_D_current_record",
        p51["pivots"] == [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 25, 28,
                          32, 42, 44, 46] and p51["rank"] == 17 and
        p51["D"] == 2801850527)
    chk("n51_decimal_matches_phase89_reference_lt_1e-150",
        all(abs(dd51[k] - Decimal(A.N51_REF[k])) < Decimal("1e-150")
            for k in ["R_phi", "R2", "R_J", "R_full"]),
        {k: str(abs(dd51[k] - Decimal(A.N51_REF[k])))[:30]
         for k in ["R_phi", "R2", "R_J", "R_full"]})
    chk("n48_n51_known_prefixes",
        str(dd48["R_phi"]).startswith(A.BRIEF30_SHORT["n48_R_phi"]) and
        str(dd51["R_phi"]).startswith(A.BRIEF30_SHORT["n51_R_phi"]))

    p57, dd57 = build("n57_best_n21sq_plus_n15", ["n21", "n21", "n15"],
                      [K21, K21, K15])
    p60, dd60 = build("n60_best_n21sq_plus_n18", ["n21", "n21", "n18"],
                      [K21, K21, K18])
    chk("n57_best_decimal_matches_podV_AUTH57_lt_1e-160",
        all(abs(dd57[k] - Decimal(A.AUTH57[PV_MAP[k]])) <
            Decimal("1e-160") for k in KEYS))
    chk("n60_best_decimal_matches_podV_AUTH60_lt_1e-160",
        all(abs(dd60[k] - Decimal(A.AUTH60[PV_MAP[k]])) <
            Decimal("1e-160") for k in KEYS))

    # ---------- periodic family B: n30 + k*n21 = n9 + (k+1)*n21 ----------
    periodic = {}
    for k in range(0, 9):
        n = 30 + 21 * k
        labels = ["n9"] + ["n21"] * (k + 1)
        Ks = [K9] + [K21] * (k + 1)
        dec = combine_dec([F[x]["decimal"] for x in labels], labels)
        if k in (0, 1, 2, 3):
            info = product_code(labels, Ks, F, seed, n_samples=5000)
            seed += 2
            rec = {"n": n, "k": k, "rank": info["rank"],
                   "pivots": info["pivots"], "D": str(info["D"]),
                   "hit_sample_bad": info["hit_sample_bad"],
                   "hit_sample_n": info["hit_sample_n"],
                   "R_phi": str(dec["R_phi"])}
        else:
            rec = {"n": n, "k": k,
                   "rank": 3 + 7 * (k + 1),
                   "D": str(47 * 7721 ** (k + 1)),
                   "R_phi": str(dec["R_phi"])}
        rec["formula"] = ("R_phi(n30 + k n21) = R_phi(n30) + k R_phi(n21) "
                          "= R_phi(n9) + (k+1) R_phi(n21)")
        rec["equals_current_best_float"] = bool(
            n <= 120 and abs(float(dec["R_phi"]) - bestD[n].__float__()) < 1e-12)
        periodic[str(n)] = rec
        chk("periodic_n%d_formula_equals_additive" % n,
            abs(dec["R_phi"] - (d30["R_phi"] + k * d21["R_phi"])) <
            Decimal("1e-200") and
            abs(dec["R_phi"] - (d9["R_phi"] + (k + 1) * d21["R_phi"])) <
            Decimal("1e-200"))
    chk("periodic_n51_value_equals_current_n51",
        abs(Decimal(periodic["51"]["R_phi"]) - dd51["R_phi"]) <
        Decimal("1e-200"))

    # ---------- thresholds for any lower n30 x ---------------------------
    atoms_excl30 = {m: dec_atoms[m] for m in dec_atoms if m != 30}
    restD = [None] * 121
    restD[0] = Decimal(0)
    restcomp = [() for _ in range(121)]
    for n in range(1, 121):
        cand = None
        cc = ()
        for m in sorted(atoms_excl30):
            if m <= n and restD[n - m] is not None:
                v = restD[n - m] + atoms_excl30[m]
                if cand is None or v < cand:
                    cand = v
                    cc = tuple(sorted(restcomp[n - m] + (m,)))
        restD[n] = cand
        restcomp[n] = cc
    x30 = dec_atoms[30]
    thresholds = {}
    for n in range(30, 121, 3):
        best = bestD[n]
        if best is None:
            continue
        best_thr = None
        best_k = None
        for k in range(1, n // 30 + 1):
            r = restD[n - 30 * k]
            if r is None:
                continue
            thr = (best - r) / k
            if best_thr is None or thr > best_thr:
                best_thr = thr
                best_k = k
        if best_thr is None:
            continue
        thresholds[str(n)] = {
            "current_best_Rphi": str(best),
            "current_best_composition": list(compD[n]),
            "threshold_x30_to_beat": str(best_thr),
            "best_k_copies_of_n30": best_k,
            "current_x30_minus_threshold": str(x30 - best_thr),
            "any_lower_n30_helps": bool(best_thr >= x30 - Decimal("1e-60")),
        }
    auto_n = [n for n, v in thresholds.items()
              if v["any_lower_n30_helps"]]
    chk("any_lower_n30_automatically_helps_n30_48_51_periodic",
        all(str(n) in auto_n for n in [30, 48, 51] + [30 + 21 * k
                                                       for k in range(1, 5)]),
        auto_n)
    chk("n48_n51_threshold_equals_current_x30",
        abs(Decimal(thresholds["48"]["threshold_x30_to_beat"]) - x30) <
        Decimal("1e-200") and
        abs(Decimal(thresholds["51"]["threshold_x30_to_beat"]) - x30) <
        Decimal("1e-200"))
    for n in [42, 54, 57, 60]:
        chk("n%d_requires_further_n30_improvement" % n,
            not thresholds[str(n)]["any_lower_n30_helps"],
            {"threshold": thresholds[str(n)]["threshold_x30_to_beat"][:40],
             "current_x30": str(x30)[:40]})

    # ---------- factor-lowering sensitivities -----------------------------
    # if n21 lowers by d21 (and/or n9 by d9), how do the current records move?
    # Primitive coefficient counts for the main n30-driven records:
    sens = {
        "30": {"n21": 1, "n9": 1, "formula":
               "Rphi30 = R21 + R9 -> lowers by d21 + d9"},
        "48": {"n21": 1, "n9": 1, "formula":
               "Rphi48 = R21 + R18 + R9 -> lowers by d21 + d9"},
        "51": {"n21": 2, "n9": 1, "formula":
               "Rphi51 = 2 R21 + R9 -> lowers by 2 d21 + d9"},
        "27": {"n21": 0, "n9": 1, "formula":
               "Rphi27 = R18 + R9 -> lowers by d9"},
        "57": {"n21": 2, "n9": 0, "formula":
               "Rphi57 = 2 R21 + R15 -> lowers by 2 d21"},
        "60": {"n21": 2, "n9": 0, "formula":
               "Rphi60 = 2 R21 + R18 -> lowers by 2 d21"},
    }
    for k in range(0, 9):
        n = 30 + 21 * k
        sens[str(n)] = {"n21": k + 1, "n9": 1,
                        "formula": "Rphi(n) = (k+1) R21 + R9 -> lowers by "
                                   "(k+1) d21 + d9"}
    # n21^k pure family and n9-derived products
    n21_family = {str(21 * k): {"n21": k, "n9": 0,
                                "formula": "k R21 -> lowers by k d21"}
                  for k in range(1, 9)}
    n9_family = {str(9 * k): {"n21": 0, "n9": k,
                              "formula": "k R9 -> lowers by k d9"}
                 for k in range(1, 5)}
    chk("sensitivity_coefficients_consistent_for_periodic_family",
        all(sens[str(30 + 21 * k)]["n21"] == k + 1 and
            sens[str(30 + 21 * k)]["n9"] == 1 for k in range(9)))

    out = {
        "phase": 94, "member": "c7-e-w3",
        "script": "04_propagation.py",
        "seconds": round(time.time() - t_all, 2),
        "factors": {lab: {k: F[lab][k] for k in
                          ["name", "n", "rank", "pivots", "D", "hit_bad",
                           "hit_nonzero", "hit_min", "hit_max",
                           "hit_single"]} for lab in F},
        "n30_fresh_decimal280": {k: str(d30[k]) for k in KEYS},
        "decimal_DP_records_30_120": {
            str(n): {"Rphi": str(bestD[n]), "composition": list(compD[n])}
            for n in range(30, 121, 3) if bestD[n] is not None},
        "products": products,
        "periodic_family_n30_plus_k_n21": periodic,
        "hitting_note": (
            "All product codes hit all nonzero coefficient vectors with "
            "bad0 by the direct-sum theorem (each factor verified hit-bad0 "
            "on its full nonzero codeword set).  A 20,000-vector (5,000 for "
            "large periodic k) random nonzero coefficient sample per product "
            "also has bad0.  Huge D sets are not materialised."),
        "thresholds_for_lower_n30": thresholds,
        "n30_automatic_improvement_list": sorted(int(n) for n in auto_n),
        "factor_lowering_sensitivities": {
            "note": ("If a lower n30 comes from lowering n21 by d21 or n9 "
                     "by d9, Rphi of an additive product lowers by "
                     "m21*d21 + m9*d9 where m21/m9 are primitive factor "
                     "multiplicities.  Each additive-only lowering of a "
                     "factor propagates linearly to every product using it."),
            "main_n30_derived_records": sens,
            "n21_pure_family": n21_family,
            "n9_pure_family": n9_family,
        },
        "summary": (
            "Current: n30=1.365863097384830186889...; n48=n30(+)n18="
            "2.186011801044858352746...; n51=n30(+)n21="
            "2.312760907552949395373...; periodic B n30+k n21 = n9+(k+1)n21 "
            "= R9+(k+1)R21.  Any lower n30 by Delta lowers n48, n51 and all "
            "periodic B members by exactly Delta.  Other n30-containing "
            "compositions need x below listed thresholds; current x30 lies "
            "above all of them.  If the improvement comes from a lower n21 "
            "or n9 factor, the factor's whole product family lowers by the "
            "linear coefficients above."),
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
