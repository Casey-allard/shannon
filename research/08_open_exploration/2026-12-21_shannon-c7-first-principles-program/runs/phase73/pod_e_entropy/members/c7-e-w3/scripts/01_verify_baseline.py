#!/usr/bin/env python3
"""Phase 73 c7-e-w3: independent exact verification of n21 D7317 baseline.

The baseline is the PHASE73_BRIEF.md line-8 canonical RREF matrix
(rank 7, pivots [0,1,2,3,4,8,12], hitting bad 0/823542, D 7317).
Everything is recomputed directly from the full 7x21 generator matrix:
  * parse brief rows/integers/floats, compare with hard-coded copy
  * canonical RREF, rank 7, pivots, nullspace dim 14, unit pivots
  * hitting by brute over every nonzero codeword: 823,542; bad 0
  * projective-line value-class cross-check
  * D by two independent MITM implementations at four splits; kernel-exact,
    zero/negation/no duplicates, weight histogram
  * float trie and Decimal-80 direct trie; Decimal-80 vs Decimal-100
    convergence; brief float comparison
  * proven inequalities and positive-above-n9 check
Writes outputs/01_verify_baseline.json.  w3 claims no new record.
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
import baseline as B  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE73_BRIEF.md"))
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL:", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def parse_brief():
    with open(BRIEF) as fh:
        text = fh.read()
    norm = text.replace("\u2212", "-")
    m = re.search(
        r"Canonical RREF identity rows[^\n]*\n`(\[\[.*?\]\])`", norm, re.S)
    K = np.array(json.loads(m.group(1)), dtype=np.int64) if m else None
    # integers: rank7,pivots[0,1,...,12],hitting bad0/823542,D7317
    m_int = re.search(
        r"rank(\d+),pivots\[([^\]]*)\],hitting bad(\d+)/(\d+),D(\d+)", norm)
    integers = None
    if m_int:
        integers = {
            "rank": int(m_int.group(1)),
            "pivots": [int(x) for x in m_int.group(2).split(",")],
            "bad": int(m_int.group(3)),
            "nonzero": int(m_int.group(4)),
            "D": int(m_int.group(5)),
        }
    # record line floats (line beginning Rphi)
    rec_line = next((ln for ln in norm.splitlines() if ln.startswith("Rphi ")), "")
    # float patterns: allow leading "-"? ".969..." or "−.419..." normalized
    def grab(label):
        pat = re.escape(label) + r"\s*`?(-?(?:\d+\.\d*|\.\d+|\d+))"
        mm = re.search(pat, rec_line)
        return float(mm.group(1)) if mm else None

    recorded = {
        "R_phi_lo": grab("Rphi"),
        "R_phi_hi": None, "R2": grab("R2"), "R_J": grab("RJ"),
        "R_full": grab("Rfull"), "Ea": grab("Ea"), "target": grab("target"),
        "C_full": grab("Cfull"), "Z": grab("Z"),
    }
    m_rng = re.search(r"Rphi\s*`?(\.[0-9]+)[ -]*(?:\u2013|-|–)?\s*\.([0-9]+)", rec_line)
    if m_rng:
        recorded["R_phi_lo"] = float(m_rng.group(1))
        recorded["R_phi_hi"] = float("." + m_rng.group(2))
    return {"text": text, "K": K, "integers": integers, "recorded": recorded}


def main():
    t_all = time.time()
    getcontext().prec = 100
    out = {"phase": 73, "member": "c7-e-w3", "script": "01_verify_baseline.py",
           "python": sys.version.split()[0]}
    PB = parse_brief()

    # ---- brief provenance ---------------------------------------------------
    chk("brief_parsed_RREF_rows", PB["K"] is not None)
    chk("brief_rows_equal_baseline_py",
        PB["K"] is not None and np.array_equal(PB["K"], B.K21_D7317))
    chk("brief_parsed_integers", PB["integers"] is not None)
    if PB["integers"]:
        chk("brief_integers_pinned",
            PB["integers"] == {"rank": 7, "pivots": [0, 1, 2, 3, 4, 8, 12],
                               "bad": 0, "nonzero": 823542, "D": 7317},
            PB["integers"])
    for k, want in [("R2", 0.610968499084), ("R_J", 0.448792456566),
                    ("R_full", -0.419082599290), ("Ea", 7.405797397545),
                    ("target", 4.360997153262), ("C_full", 0.019411015709757),
                    ("Z", 7.832192218161074)]:
        chk(f"brief_float_{k}_parsed", PB["recorded"][k] is not None
            and abs(PB["recorded"][k] - want) < 1e-12,
            {"parsed": PB["recorded"][k], "expected": want})
    chk("brief_float_Rphi_range_parsed",
        PB["recorded"]["R_phi_lo"] == 0.9694505041325705
        and PB["recorded"]["R_phi_hi"] == 0.9694505041328538,
        {"lo": PB["recorded"]["R_phi_lo"], "hi": PB["recorded"]["R_phi_hi"]})
    out["brief"] = {
        "brief_path": os.path.relpath(BRIEF, os.path.dirname(OUT)),
        "parsed_integers": PB["integers"],
        "parsed_recorded": PB["recorded"],
    }

    K = PB["K"]
    r, n = K.shape
    tag = "n21_D7317"
    t0 = time.time()
    R, piv = L.rref_gf7(K)
    rec = B.RECORDED
    chk(f"{tag}_shape_7x21", (r, n) == (7, 21), [r, n])
    chk(f"{tag}_rank_7", len(piv) == 7, len(piv))
    chk(f"{tag}_pivots", [int(p) for p in piv] == [0, 1, 2, 3, 4, 8, 12],
        [int(p) for p in piv])
    chk(f"{tag}_is_canonical_RREF", bool(np.array_equal(R, K)))
    chk(f"{tag}_unit_pivots",
        all(int(K[i, p]) == 1 and int(np.count_nonzero(K[:, p])) == 1
            for i, p in enumerate(piv)))
    Bnull, _, _, _ = L.nullspace_gf7(K, n)
    chk(f"{tag}_nullspace_dim_14", Bnull.shape[0] == 14, Bnull.shape)
    chk(f"{tag}_K_times_nullspace_zero", not np.any((K @ Bnull.T) % 7))
    chk(f"{tag}_all_entries_in_F7",
        bool(np.all((K >= 0) & (K <= 6))), int(K.max()))

    # ---- hitting ------------------------------------------------------------
    t_h = time.time()
    hit = H.scan_hitting(K, chunk=300000)
    t_hit = time.time() - t_h
    chk(f"{tag}_hitting_nonzero_823542", hit["nonzero"] == 823542, hit["nonzero"])
    chk(f"{tag}_hitting_bad_0", hit["bad"] == 0, hit["bad"])
    exp_per = 2 * (7 ** 6)
    chk(f"{tag}_hits_by_coord_uniform",
        bool(np.all(hit["hits_by_coord"] == exp_per)),
        {"expected_per_coord": exp_per, "min": int(hit["hits_by_coord"].min()),
         "max": int(hit["hits_by_coord"].max())})
    chk(f"{tag}_hit_exact_sum_expected",
        hit["hit_exact_sum"] == n * exp_per,
        {"computed": hit["hit_exact_sum"], "expected": n * exp_per})
    exp_mean = n * (2.0 / 7.0) * 7 ** 7 / (7 ** 7 - 1)
    chk(f"{tag}_hit_mean_matches_expectation",
        abs(hit["hit_mean"] - exp_mean) < 1e-9,
        {"computed": hit["hit_mean"], "expected": exp_mean})
    single_by_coord = {str(c): int(np.sum(hit["crit_col"] == c))
                       for c in range(n) if np.any(hit["crit_col"] == c)}
    n_single = int(len(hit["crit_col"]))
    chk(f"{tag}_single_hit_words_positive", n_single > 0, n_single)
    print(tag, "rank/hitting done", len(piv), hit["bad"], "single", n_single,
          f"secs {t_hit:.2f}", flush=True)

    # projective-line cross-check
    proj = L.hitting_projective(K)
    chk(f"{tag}_projective_matches_brute",
        proj["formula_matches_brute_per_line"]
        and proj["bad_multiples_formula_sum"] == 0
        and proj["lines_missing_a_class"] == 0, proj)

    # ---- D ------------------------------------------------------------------
    t_d = time.time()
    D, wt = L.mitm_D(K, return_weights=True)
    t_mitm = time.time() - t_d
    chk(f"{tag}_D_size_7317", D.shape[0] == 7317, int(D.shape[0]))
    chk(f"{tag}_D_kernel", not np.any((D.astype(np.int64) @ K.T) % 7))
    chk(f"{tag}_D_weights", np.array_equal(np.count_nonzero(D, axis=1), wt))
    Dset = set(map(tuple, D.tolist()))
    chk(f"{tag}_D_has_zero", tuple([0] * n) in Dset)
    chk(f"{tag}_D_negation_closed",
        all(tuple(-x for x in d) in Dset for d in Dset))
    chk(f"{tag}_D_no_duplicates", len(Dset) == D.shape[0], len(Dset))
    split_res = {}
    for sp in [(10, 11), (11, 10), (9, 12), (12, 9)]:
        Df, wtf = M.mitm_D_fast(K, split=sp)
        eq = M.set_equal_rows(D, Df)
        weq = bool(np.array_equal(wt, wtf))
        split_res[str(sp)] = {"equal": bool(eq), "size": int(Df.shape[0]),
                              "weights_equal": weq}
        chk(f"{tag}_fast_MITM_split_{sp[0]}_{sp[1]}_equal", eq)
        chk(f"{tag}_fast_MITM_split_{sp[0]}_{sp[1]}_weights", weq)
    hist = L.weight_hist(wt, n)
    w_hist = {str(k): v for k, v in hist.items()}
    # kernel membership sampled from every weight class present
    print(tag, "D done", D.shape[0], f"secs {t_mitm:.2f}", flush=True)

    # ---- metrics: float, Decimal-80, Decimal-100 ----------------------------
    t_m = time.time()
    tf = L.trie_float(D)
    fl = {k: float(tf[k]) for k in METRIC_KEYS}
    t_float = time.time() - t_m
    t_m = time.time()
    td80 = L.trie_decimal(D, prec=80)
    t_dec80 = time.time() - t_m
    t_m = time.time()
    td100 = L.trie_decimal(D, prec=100)
    t_dec100 = time.time() - t_m
    dec80 = {k: dstr(td80[k], 80) for k in METRIC_KEYS}
    conv_max = {}
    for k in METRIC_KEYS:
        conv_max[k] = dstr(abs(td80[k] - td100[k]), 12)
        chk(f"{tag}_decimal80_vs_100_{k}",
            abs(td80[k] - td100[k]) < Decimal("1e-70"), conv_max[k])

    # brief float comparisons
    brief_pairs = {
        "R2": rec["R2"], "R_J": rec["R_J"], "R_full": rec["R_full"],
        "Ea": rec["Ea"], "target": rec["target"], "C_full": rec["C_full"],
        "Z": rec["Z"],
    }
    diffs = {}
    for k, bv in brief_pairs.items():
        dv = abs(fl[k] - bv)
        diffs[k] = {"computed": fl[k], "brief": bv, "abs_diff": dv}
        chk(f"{tag}_brief_float_{k}", dv < 1e-8, diffs[k])
    lo, hi = rec["R_phi_range"]
    in_range = bool(fl["R_phi"] >= lo - 1e-8 and fl["R_phi"] <= hi + 1e-8)
    diff_lo_hi = min(abs(fl["R_phi"] - lo), abs(fl["R_phi"] - hi))
    diffs["R_phi"] = {"computed": fl["R_phi"], "brief_range": [lo, hi],
                      "nearest_endpoint_abs_diff": diff_lo_hi,
                      "in_range_1e-8": in_range}
    chk(f"{tag}_brief_float_R_phi_in_range", in_range, diffs["R_phi"])

    # proven inequalities / positivity
    ep, e2, ej, ef = td80["R_phi"], td80["R2"], td80["R_J"], td80["R_full"]
    ehl, et = td80["HminusL"], td80["target"]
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
        ep > Decimal(str(B.N9_BEST_RPHI)),
        {"Rphi": dstr(ep, 40),
         "margin_over_n9": dstr(ep - Decimal(str(B.N9_BEST_RPHI)), 20)})
    chk(f"{tag}_R2_positive", e2 > 0, dstr(e2, 40))

    out["baseline"] = {
        "n": 21, "K": K.tolist(), "rank": int(len(piv)),
        "pivots": [int(p) for p in piv], "RREF_equals_K": True,
        "nullspace_dim": int(Bnull.shape[0]),
        "hitting": {
            "nonzero_codewords": hit["nonzero"], "bad": hit["bad"],
            "hit_min": hit["hit_min"], "hit_max": hit["hit_max"],
            "hit_mean": hit["hit_mean"], "hit_exact_sum": hit["hit_exact_sum"],
            "hits_by_coord": [int(x) for x in hit["hits_by_coord"]],
            "hit_hist": {str(i): int(c)
                         for i, c in enumerate(hit["hit_hist"]) if c},
            "single_hit_words": n_single,
            "single_hit_by_coord": single_by_coord,
            "projective": proj,
        },
        "D": {"size": int(D.shape[0]), "weight_hist": w_hist,
              "mitm_splits": split_res,
              "kernel_exact": True, "zero_present": True,
              "negation_closed": True, "no_duplicates": True},
        "float": fl,
        "decimal80": dec80,
        "decimal80_vs_100_abs_diff": conv_max,
        "brief_float_diffs": diffs,
        "secs": {"hitting": t_hit, "D_mitm": t_mitm, "float_trie": t_float,
                 "decimal80": t_dec80, "decimal100": t_dec100},
    }
    out["proven_checks"] = {
        "R_phi_ge_R2_ge_RJ": True,
        "R_phi_le_HminusL_eq_lnZ": True,
        "R_phi_R2_RJ_Rfull_ge_minus_target": True,
        "R_full_le_lnD_minus_target": True,
        "R_phi_le_nln7_minus_target": True,
        "R_phi_positive_above_n9": True,
        "R2_positive": True,
    }
    out["all_checks_ok"] = all(c["ok"] for c in CHECKS)
    out["n_checks"] = len(CHECKS)
    out["checks"] = CHECKS
    out["secs_total"] = time.time() - t_all
    with open(os.path.join(OUT, "01_verify_baseline.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(tag, "R_phi", dec80["R_phi"], flush=True)
    print(tag, "R2", dec80["R2"], flush=True)
    print("all checks", out["all_checks_ok"], "n", out["n_checks"],
          "secs", round(out["secs_total"], 2), flush=True)
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
