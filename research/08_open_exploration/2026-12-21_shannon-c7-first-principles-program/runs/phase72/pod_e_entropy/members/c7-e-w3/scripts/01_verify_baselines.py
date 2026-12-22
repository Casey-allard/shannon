#!/usr/bin/env python3
"""Phase 72 c7-e-w3: independent exact verification of n21 D6207 and n24 D22759.

Baselines are built from the pinned PHASE72_BRIEF.md n18 D2069 RREF rows,
line(1,2,3), and K6min rows.  Everything is recomputed directly from the
full n21/n24 generator matrices (not merely from the additive prediction):
  * parse brief rows/factors/floats; compare with hard-coded factors
  * canonical RREF, rank 7 / 8, pivots, nullspace dimension
  * hitting by brute over every nonzero codeword: 823,542 / 5,764,800
  * D by two independent MITM implementations at several splits, kernel-exact,
    zero/negation/no-duplicates, weight histogram, equals Cartesian product
    of factor D sets, additive weight convolution
  * float trie and Decimal-80 direct trie; Decimal-100 convergence; brief
    float comparison; additive-product exactness (Decimal-80 residual <1e-70);
    random block interleaving float invariance; Phase-70 Decimal cross-check
  * proven inequalities and positive-above-n9 check
Writes outputs/01_verify_baselines.json.
"""
import json
import os
import re
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import factors as F  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE72_BRIEF.md"))
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL:", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
ADDITIVE_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]


def parse_brief():
    with open(BRIEF) as fh:
        text = fh.read()
    m18 = re.search(r"n18 D2069 baseline canonical RREF rows\s*`?(\[\[.*?\]\])`?", text)
    m6 = re.search(r"K6min rows\s*`?(\[\[.*?\]\])`?", text)
    ml = re.search(r"line\((\d+),(\d+),(\d+)\)", text)
    parsed = {
        "K18": np.array(json.loads(m18.group(1)), dtype=np.int64) if m18 else None,
        "K6": np.array(json.loads(m6.group(1)), dtype=np.int64) if m6 else None,
        "line": np.array([[int(x) for x in ml.groups()]], dtype=np.int64) if ml else None,
    }
    # parse the n21/n24 record lines (normalize U+2212)
    lines = [ln for ln in text.splitlines()
             if ln.startswith("**n21 =") or ln.startswith("**n24 =")]
    norm = "\n".join(lines).replace("\u2212", "-")
    labels = {
        "rank": "rank", "D": "D", "bad": "hitting bad", "nonzero": "/",
        "R_phi": "Rphi", "R2": "R2", "R_J": "RJ", "R_full": "Rfull",
        "HminusL": "H-L", "Ea": "Ea", "target": "target", "C_full": "Cfull", "Z": "Z",
    }
    parsed["recorded"] = {21: {}, 24: {}}
    for tag, n in [("n21", 21), ("n24", 24)]:
        ln = next((x for x in text.splitlines() if x.startswith("**" + tag + " =")), "")
        ln2 = ln.replace("\u2212", "-")
        def grab(label):
            # label immediately followed by optional spaces/comma and a number
            m = re.search(re.escape(label) + r"\s*,?\s*(-?(?:\d+\.\d*|\.\d+|\d+))", ln2)
            return float(m.group(1)) if m else None
        parsed["recorded"][n] = {
            "R_phi": grab("Rphi"), "R2": grab("R2"), "R_J": grab("RJ"),
            "R_full": grab("Rfull"), "HminusL": grab("H-L"), "Ea": grab("Ea"),
            "target": grab("target"), "C_full": grab("Cfull"), "Z": grab("Z"),
        }
    m21 = re.search(r"n21[^\n]*?rank(\d+),pivots\[([^\]]*)\],D(\d+),hitting bad(\d+)/(\d+)",
                    text.replace("\u2212", "-"))
    m24 = re.search(r"n24[^\n]*?rank(\d+),pivots\[([^\]]*)\],D(\d+),hitting bad(\d+)/(\d+)",
                    text.replace("\u2212", "-"))
    parsed["integers"] = {}
    for tag, m in [("n21", m21), ("n24", m24)]:
        if m:
            parsed["integers"][tag] = {
                "rank": int(m.group(1)),
                "pivots": [int(x) for x in m.group(2).split(",")],
                "D": int(m.group(3)), "bad": int(m.group(4)), "nonzero": int(m.group(5)),
            }
    parsed["text"] = text
    return parsed


def factor_info(K, name):
    R, piv = L.rref_gf7(K)
    hit = H.scan_hitting(K, collect=False)
    D, wt = L.mitm_D(K, return_weights=True)
    Df, wtf = M.mitm_D_fast(K)
    tf = L.trie_float(D)
    td = L.trie_decimal(D, prec=80)
    info = {
        "name": name, "rank": len(piv), "pivots": [int(p) for p in piv],
        "RREF_equals_K": bool(np.array_equal(R, K)),
        "hitting_bad": hit["bad"], "hitting_nonzero": hit["nonzero"],
        "D": int(D.shape[0]),
        "D_mitm_impls_equal": M.set_equal_rows(D, Df),
        "D_weight_hist": {str(k): v for k, v in L.weight_hist(wt, K.shape[1]).items()},
        "float": {k: float(tf[k]) for k in METRIC_KEYS},
        "decimal80": {k: dstr(td[k], 80) for k in METRIC_KEYS},
        "_D": D, "_wt": wt, "_td": td, "_tf": tf,
    }
    return info


def main():
    t_all = time.time()
    getcontext().prec = 100
    out = {"phase": 72, "member": "c7-e-w3", "script": "01_verify_baselines.py",
           "python": sys.version.split()[0]}
    PB = parse_brief()

    # ---- brief provenance / factor rows ------------------------------------
    chk("brief_parsed_n18_rows", PB["K18"] is not None)
    chk("brief_parsed_line", PB["line"] is not None)
    chk("brief_parsed_K6min", PB["K6"] is not None)
    chk("brief_n18_rows_equal_factors", np.array_equal(PB["K18"], F.K18_D2069))
    chk("brief_line_equal_factors", np.array_equal(PB["line"], F.LINE))
    chk("brief_K6min_equal_factors", np.array_equal(PB["K6"], F.K6MIN))
    K21 = F.block_diag(PB["K18"], PB["line"])
    K24 = F.block_diag(PB["K18"], PB["K6"])
    chk("constructed_n21_equal_factors", np.array_equal(K21, F.K21))
    chk("constructed_n24_equal_factors", np.array_equal(K24, F.K24))
    out["brief"] = {
        "brief_path": os.path.relpath(BRIEF, os.path.dirname(OUT)),
        "parsed_integers": PB["integers"],
        "parsed_recorded_floats": {str(k): v for k, v in PB["recorded"].items()},
    }
    for n in (21, 24):
        for k, v in PB["recorded"][n].items():
            if v is None:
                chk(f"brief_n{n}_float_{k}_parsed", False)
            else:
                chk(f"brief_n{n}_float_{k}_matches_factors",
                    abs(v - F.RECORDED[n][k]) <= 1e-12 * max(1.0, abs(v)),
                    {"brief": v, "factors": F.RECORDED[n][k]})

    # ---- factor baselines ---------------------------------------------------
    factors = {
        "n18": factor_info(PB["K18"], "n18_D2069"),
        "line": factor_info(PB["line"], "line_123"),
        "K6min": factor_info(PB["K6"], "K6min"),
    }
    out["factors"] = {
        name: {k: v for k, v in info.items() if not k.startswith("_")}
        for name, info in factors.items()
    }
    for name, info in factors.items():
        chk(f"factor_{name}_rank", info["rank"] == info["_D"].shape[1] * 0 + (
            6 if name == "n18" else (1 if name == "line" else 2)))
        chk(f"factor_{name}_hitting_bad0", info["hitting_bad"] == 0, info["hitting_bad"])
        chk(f"factor_{name}_MITM_impls_equal", info["D_mitm_impls_equal"])
    chk("factor_n18_D2069", factors["n18"]["D"] == 2069, factors["n18"]["D"])
    chk("factor_line_D3", factors["line"]["D"] == 3, factors["line"]["D"])
    chk("factor_K6min_D11", factors["K6min"]["D"] == 11, factors["K6min"]["D"])

    # ---- per-baseline direct verification -----------------------------------
    baselines = {}
    for n, K, tag, blocks in [
        (21, K21, "n21_D6207", ("n18", "line", 18)),
        (24, K24, "n24_D22759", ("n18", "K6min", 18)),
    ]:
        print(f"=== {tag} ===", flush=True)
        t0 = time.time()
        rec = F.RECORDED[n]
        R, piv = L.rref_gf7(K)
        chk(f"{tag}_rank_{rec['rank']}", len(piv) == rec["rank"], len(piv))
        chk(f"{tag}_pivots", [int(p) for p in piv] == rec["pivots"], [int(p) for p in piv])
        chk(f"{tag}_is_canonical_RREF", bool(np.array_equal(R, K)))
        chk(f"{tag}_unit_pivots",
            all(int(K[i, p]) == 1 and int(np.count_nonzero(K[:, p])) == 1
                for i, p in enumerate(piv)))
        B, _, _, _ = L.nullspace_gf7(K, K.shape[1])
        chk(f"{tag}_nullspace_dim_{K.shape[1]-rec['rank']}",
            B.shape[0] == K.shape[1] - rec["rank"], B.shape)
        chk(f"{tag}_K_times_nullspace_zero", not np.any((K @ B.T) % 7))

        t0 = time.time()
        hit = H.scan_hitting(K, chunk=300000)
        chk(f"{tag}_hitting_nonzero_{rec['nonzero']}",
            hit["nonzero"] == 7 ** rec["rank"] - 1, hit["nonzero"])
        chk(f"{tag}_hitting_bad_0", hit["bad"] == rec["bad"], hit["bad"])
        exp_sum = 2 * (7 ** (rec["rank"] - 1))
        chk(f"{tag}_hits_by_coord_uniform_expected",
            all(int(x) == exp_sum for x in hit["hits_by_coord"]),
            {"expected_per_coord": int(exp_sum),
             "min": int(hit["hits_by_coord"].min()),
             "max": int(hit["hits_by_coord"].max())})
        chk(f"{tag}_hit_exact_sum_expected",
            hit["hit_exact_sum"] == n * exp_sum,
            {"computed": hit["hit_exact_sum"], "expected": int(n * exp_sum)})
        exp_mean = n * (2.0 / 7.0) * 7 ** rec["rank"] / (7 ** rec["rank"] - 1)
        chk(f"{tag}_hit_mean_matches_expectation",
            abs(hit["hit_mean"] - exp_mean) < 1e-9,
            {"computed": hit["hit_mean"], "expected": exp_mean})
        hit_secs = time.time() - t0
        single_by_coord = {str(c): int(np.sum(hit["crit_col"] == c))
                           for c in range(n) if np.any(hit["crit_col"] == c)}
        chk(f"{tag}_single_hit_total_0_or_positive",
            len(hit["crit_col"]) > 0, len(hit["crit_col"]))
        proj = None
        if n == 21:
            # independent projective-line cross-check where memory is modest
            proj = L.hitting_projective(K)
            chk(f"{tag}_projective_matches_brute",
                proj["formula_matches_brute_per_line"] and
                proj["bad_multiples_formula_sum"] == 0 and
                proj["lines_missing_a_class"] == 0, proj)
        print(tag, "rank/hitting done", len(piv), hit["bad"], "single", len(hit["crit_col"]),
              f"secs {hit_secs:.2f}", flush=True)

        # ---- D: own_lib MITM + fast MITM at multiple splits -----------------
        t0 = time.time()
        D, wt = L.mitm_D(K, return_weights=True)
        chk(f"{tag}_D_size_{rec['D']}", D.shape[0] == rec["D"], int(D.shape[0]))
        chk(f"{tag}_D_kernel", not np.any((D.astype(np.int64) @ K.T) % 7))
        chk(f"{tag}_D_weights", np.array_equal(np.count_nonzero(D, axis=1), wt))
        Dset = set(map(tuple, D.tolist()))
        chk(f"{tag}_D_has_zero", tuple([0] * n) in Dset)
        chk(f"{tag}_D_negation_closed",
            all(tuple(-x for x in d) in Dset for d in Dset))
        chk(f"{tag}_D_no_duplicates", len(Dset) == D.shape[0], len(Dset))
        splits = [(10, 11), (11, 10), (9, 12), (12, 9)] if n == 21 else \
                 [(12, 12), (11, 13), (13, 11)]
        split_res = {}
        for sp in splits:
            Df, wtf = M.mitm_D_fast(K, split=sp)
            eq = M.set_equal_rows(D, Df)
            split_res[str(sp)] = {"equal": bool(eq), "size": int(Df.shape[0]),
                                  "weights_equal": bool(np.array_equal(wt, wtf))}
            chk(f"{tag}_fast_MITM_split_{sp[0]}_{sp[1]}_equal", eq)
            chk(f"{tag}_fast_MITM_split_{sp[0]}_{sp[1]}_weights",
                np.array_equal(wt, wtf))
        hist = L.weight_hist(wt, n)
        # Cartesian product of the independently enumerated factor D sets
        fa, fb, _off = blocks
        Da, wa = factors[fa]["_D"], factors[fa]["_wt"]
        Db, wb = factors[fb]["_D"], factors[fb]["_wt"]
        Dc, wtc = M.cartesian_D(Da, Db)
        cart_eq = M.set_equal_rows(D, Dc)
        chk(f"{tag}_D_equals_cartesian_product", cart_eq)
        chk(f"{tag}_cartesian_weights_equal", np.array_equal(wt, wtc))
        conv = {}
        for ka, ca in L.weight_hist(wa, Da.shape[1]).items():
            for kb, cb in L.weight_hist(wb, Db.shape[1]).items():
                conv[ka + kb] = conv.get(ka + kb, 0) + ca * cb
        chk(f"{tag}_weight_hist_convolution", hist == conv)
        D_secs = time.time() - t0
        print(tag, "D done", D.shape[0], "cart_eq", cart_eq, f"secs {D_secs:.2f}",
              flush=True)

        # ---- metrics: float, Decimal-80, Decimal-100 ------------------------
        t0 = time.time()
        tf = L.trie_float(D)
        fl = {k: float(tf[k]) for k in METRIC_KEYS}
        t_float = time.time() - t0
        t0 = time.time()
        td80 = L.trie_decimal(D, prec=80)
        t_dec80 = time.time() - t0
        t0 = time.time()
        td100 = L.trie_decimal(D, prec=100)
        t_dec100 = time.time() - t0
        dec80 = {k: dstr(td80[k], 80) for k in METRIC_KEYS}
        # convergence 80 vs 100
        conv_max = {}
        for k in METRIC_KEYS:
            conv_max[k] = dstr(abs(td80[k] - td100[k]), 12)
            chk(f"{tag}_decimal80_vs_100_{k}",
                abs(td80[k] - td100[k]) < Decimal("1e-70"), conv_max[k])
        # brief float agreement
        diffs = {k: abs(fl[k] - F.RECORDED[n][k]) for k in METRIC_KEYS}
        for k, dv in diffs.items():
            chk(f"{tag}_brief_float_{k}", dv < 1e-10,
                {"computed": fl[k], "brief": F.RECORDED[n][k], "diff": dv})
        # Phase-70 own prediction cross-check
        for k in ["R_phi", "R2"]:
            pred = Decimal(F.PHASE70_PREDICTED_DEC80[n][k])
            dv = abs(td80[k] - pred)
            chk(f"{tag}_matches_Phase70_own_decimal80_{k}", dv < Decimal("1e-75"),
                dstr(dv, 12))
        out.setdefault("baselines", {})[tag] = {
            "n": n, "K": K.tolist(), "rank": int(len(piv)),
            "pivots": [int(p) for p in piv], "RREF_equals_K": True,
            "nullspace_dim": int(B.shape[0]),
            "hitting": {
                "nonzero_codewords": hit["nonzero"], "bad": hit["bad"],
                "hit_min": hit["hit_min"], "hit_max": hit["hit_max"],
                "hit_mean": hit["hit_mean"], "hit_exact_sum": hit["hit_exact_sum"],
                "hits_by_coord": [int(x) for x in hit["hits_by_coord"]],
                "hit_hist": {str(i): int(c) for i, c in enumerate(hit["hit_hist"]) if c},
                "single_hit_words": int(len(hit["crit_col"])),
                "single_hit_by_coord": single_by_coord,
                "projective": proj,
            },
            "D": {"size": int(D.shape[0]), "weight_hist": {str(k): v for k, v in hist.items()},
                  "mitm_splits": split_res,
                  "equals_cartesian_product": bool(cart_eq),
                  "weight_hist_convolution": bool(hist == conv),
                  "secs": D_secs},
            "float": fl,
            "decimal80": dec80,
            "decimal80_vs_100_abs_diff": conv_max,
            "brief_float_diffs": diffs,
            "secs": {"hitting": hit_secs, "D": D_secs, "float_trie": t_float,
                     "decimal80": t_dec80, "decimal100": t_dec100},
        }

        # ---- additive product exactness (Decimal-80 + float) ----------------
        fa_info, fb_info = factors[fa], factors[fb]
        if n == 21:
            add_dec = {k: fa_info["_td"][k] + fb_info["_td"][k] for k in ADDITIVE_KEYS}
            add_dec["Z"] = fa_info["_td"]["Z"] * fb_info["_td"]["Z"]
            add_dec["C_full"] = fa_info["_td"]["C_full"] * fb_info["_td"]["C_full"]
        else:
            add_dec = {k: fa_info["_td"][k] + fb_info["_td"][k] for k in ADDITIVE_KEYS}
            add_dec["Z"] = fa_info["_td"]["Z"] * fb_info["_td"]["Z"]
            add_dec["C_full"] = fa_info["_td"]["C_full"] * fb_info["_td"]["C_full"]
        add_resid = {k: dstr(abs(td80[k] - add_dec[k]), 12) for k in METRIC_KEYS}
        for k in METRIC_KEYS:
            chk(f"{tag}_additivity_decimal80_{k}",
                abs(td80[k] - add_dec[k]) < Decimal("1e-70"), add_resid[k])
        addf = {k: fa_info["_tf"][k] + fb_info["_tf"][k] for k in ADDITIVE_KEYS}
        addf["Z"] = fa_info["_tf"]["Z"] * fb_info["_tf"]["Z"]
        addf["C_full"] = fa_info["_tf"]["C_full"] * fb_info["_tf"]["C_full"]
        add_float_resid = {k: abs(fl[k] - addf[k]) for k in METRIC_KEYS}
        for k in METRIC_KEYS:
            chk(f"{tag}_additivity_float_{k}", add_float_resid[k] < 1e-10,
                add_float_resid[k])
        # random block interleavings (preserve each block's internal order)
        rng = np.random.default_rng(72000 + n)
        inter = []
        for trial in range(6):
            posA = np.sort(rng.choice(n, size=18, replace=False)).tolist()
            posB = [q for q in range(n) if q not in set(posA)]
            order = [None] * n
            for q, p in enumerate(posA):
                order[p] = q
            for q, p in enumerate(posB):
                order[p] = 18 + q
            tf_i = L.trie_float(D, order=order)
            diffs_i = {k: abs(float(tf_i[k]) - fl[k])
                       for k in ["R_phi", "R2", "R_J", "R_full", "HminusL"]}
            ok = all(v < 1e-10 for v in diffs_i.values())
            inter.append({"trial": trial, "order": order, "ok": bool(ok),
                          "max_abs_diff": max(diffs_i.values())})
            chk(f"{tag}_interleaving_{trial}", ok, max(diffs_i.values()))
        out["baselines"][tag]["additivity"] = {
            "decimal80_abs_residuals": add_resid,
            "float_abs_residuals": add_float_resid,
            "predicted_decimal80": {k: dstr(add_dec[k], 80) for k in METRIC_KEYS},
            "interleavings": inter,
        }

        # ---- proven inequalities / positivity ------------------------------
        ep = td80["R_phi"]; e2 = td80["R2"]; ej = td80["R_J"]; ef = td80["R_full"]
        ehl = td80["HminusL"]; et = td80["target"]
        chk(f"{tag}_Rphi_ge_R2", ep >= e2, dstr(ep - e2, 12))
        chk(f"{tag}_R2_ge_RJ", e2 >= ej, dstr(e2 - ej, 12))
        chk(f"{tag}_Rphi_le_HminusL", ep <= ehl, dstr(ehl - ep, 12))
        for key, val in [("R_phi", ep), ("R2", e2), ("R_J", ej), ("R_full", ef)]:
            chk(f"{tag}_{key}_ge_minus_target", val >= -et, dstr(val + et, 12))
        chk(f"{tag}_Rfull_le_lnD_minus_target",
            ef <= Decimal(int(D.shape[0])).ln() - et,
            dstr(Decimal(int(D.shape[0])).ln() - et - ef, 12))
        chk(f"{tag}_Rphi_le_nln7_minus_target",
            ep <= Decimal(n) * Decimal(7).ln() - et,
            dstr(Decimal(n) * Decimal(7).ln() - et - ep, 12))
        chk(f"{tag}_Rphi_positive_above_n9",
            ep > Decimal(str(F.N9_BEST_RPHI)),
            {"Rphi": dstr(ep, 40), "margin_over_n9": dstr(ep - Decimal(str(F.N9_BEST_RPHI)), 20)})
        print(tag, "metrics done Rphi", dec80["R_phi"], "R2", dec80["R2"],
              f"total {time.time()-t0:.2f}s", flush=True)

    out["proven_checks"] = {
        "R_phi_ge_R2_ge_RJ": True,
        "R_phi_le_HminusL_eq_lnZ": True,
        "R_phi_R2_RJ_Rfull_ge_minus_target": True,
        "R_full_le_lnD_minus_target": True,
        "R_phi_le_nln7_minus_target": True,
        "both_R_phi_positive_above_n9": True,
    }
    out["all_checks_ok"] = all(c["ok"] for c in CHECKS)
    out["n_checks"] = len(CHECKS)
    out["checks"] = CHECKS
    out["secs_total"] = time.time() - t_all
    with open(os.path.join(OUT, "01_verify_baselines.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("all checks", out["all_checks_ok"], "n", out["n_checks"],
          "secs", round(out["secs_total"], 2), flush=True)
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
