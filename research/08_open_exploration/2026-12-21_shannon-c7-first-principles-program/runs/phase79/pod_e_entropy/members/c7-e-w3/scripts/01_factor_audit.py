#!/usr/bin/env python3
"""Phase 79 c7-e-w3: independent audit of the six additive factors.

For each factor: canonical RREF/rank/pivots/nullspace, prior-K provenance,
full hitting over all nonzero coefficient vectors, full-kernel D (MITM with
multiple splits, DP weight histogram where cheap, full 3^n scan where cheap),
weight histogram, negation closure, float trie metrics and Decimal-80 trie
metrics; comparison against recorded values.
"""
from __future__ import annotations
import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PROG = os.path.abspath(os.path.join(ROOT, "..", "..", "..", "..", ".."))
sys.path.insert(0, HERE)

import own_lib as oL  # noqa: E402
import factors_data as FD  # noqa: E402

PREC = 80
DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
FLOAT_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def dec_str(x, digits=80):
    return format(x, "." + str(digits) + "g")


def normalized_text(path):
    with open(path, "r", encoding="utf-8") as f:
        return "".join(f.read().split()).lower()


def row_text_present(path, K):
    txt = normalized_text(path)
    missing = []
    for row in K:
        s = ",".join(str(int(v)) for v in row)
        if s not in txt:
            missing.append(s)
    return missing


def main():
    t0 = time.time()
    getcontext().prec = PREC
    u_dec = oL.dec_u(PREC)
    report = {
        "worker": "c7-pod-e/p79-w3",
        "phase": 79,
        "script": "01_factor_audit.py",
        "write_scope": "runs/phase79/pod_e_entropy/members/c7-e-w3/",
        "precision": PREC,
        "pinned_python": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error (CUDA_VISIBLE_DEVICES='', PYTHONDONTWRITEBYTECODE=1)",
        "factors": {},
        "checks": [],
        "timings": {},
    }

    def chk(name, cond, detail=None):
        report["checks"].append({"check": name, "ok": bool(cond), "detail": detail})
        return bool(cond)

    for fname, F in FD.FACTORS.items():
        tf = time.time()
        K = np.asarray(F["K"], dtype=np.int64) % 7
        n = F["n"]
        rec = {}
        rec["n"] = n
        rec["K"] = F["K"]

        # ---- canonical RREF / rank / pivots / nullspace
        isr, piv = oL.is_rref(K)
        R, piv2 = oL.rref_gf7(K)
        B, free = oL.nullspace_from_rref(R, piv2, n)
        rec["rank"] = int(len(piv2))
        rec["pivots"] = [int(p) for p in piv2]
        rec["is_canonical_rref"] = bool(isr)
        rec["nullity"] = int(n - len(piv2))
        rec["nullspace_basis_rows"] = int(B.shape[0])
        rec["nullspace_dim_matches"] = bool(B.shape[0] == n - len(piv2))
        chk(f"{fname}: canonical RREF", isr, piv2)
        chk(f"{fname}: rank", len(piv2) == F["rank"], [len(piv2), F["rank"]])
        chk(f"{fname}: pivots", [int(p) for p in piv2] == F["pivots"], [int(p) for p in piv2])
        chk(f"{fname}: nullspace dim", B.shape[0] == n - len(piv2))

        # ---- prior K provenance
        prior = np.asarray(
            FD.PRIOR_K21_PHASE78_BRIEF if fname == "n21" else
            FD.PRIOR_K6_PHASE70_FACTORS if fname == "n6" else
            FD.PRIOR_K12_PHASE61_W1 if fname == "n12" else
            FD.PRIOR_K15_PHASE70_FACTORS if fname == "n15" else
            FD.PRIOR_K18_PHASE70_FACTORS if fname == "n18" else
            FD.PRIOR_KLINE_PHASE70_FACTORS, dtype=np.int64) % 7
        Rp, pivp = oL.rref_gf7(prior)
        if F["prior_kind"] == "exact":
            prior_ok = bool(prior.shape == K.shape and np.array_equal(prior, K))
        else:
            prior_ok = bool(Rp.shape == R.shape and np.array_equal(Rp, R) and pivp == piv2)
        rec["prior_path"] = F["prior_path"]
        rec["prior_kind"] = F["prior_kind"]
        rec["prior_K_equal_or_rref_equal"] = prior_ok
        prior_file = os.path.join(PROG, F["prior_path"])
        missing = row_text_present(prior_file, K) if os.path.exists(prior_file) else ["FILE_MISSING"]
        rec["prior_file_exists"] = os.path.exists(prior_file)
        rec["prior_row_texts_missing"] = missing if isinstance(missing, list) else []
        chk(f"{fname}: prior K provenance", prior_ok)
        chk(f"{fname}: prior rows quoted in prior file", len(rec["prior_row_texts_missing"]) == 0,
            rec["prior_row_texts_missing"][:2])

        # ---- hitting (full over all nonzero coefficient vectors)
        hb = oL.hitting_brute(K)
        hp = oL.hitting_projective(K)
        rec["hitting"] = {"rank": hb["n_nonzero_codewords"], "bad": hb["bad"],
                          "nonzero_expected": 7 ** int(len(piv2)) - 1,
                          "hit_min": hb["hit_min"], "hit_max": hb["hit_max"],
                          "hit_mean": hb["hit_mean"], "hit_exact_sum": hb["hit_exact_sum"],
                          "projective": hp}
        chk(f"{fname}: hitting count equals rank", hb["n_nonzero_codewords"] == 7 ** int(len(piv2)) - 1)
        chk(f"{fname}: hitting bad==0", hb["bad"] == 0, hb["bad"])
        chk(f"{fname}: projective formula matches brute",
            hp["formula_matches_brute_per_line"] and hp["bad_multiples_formula_sum"] == hb["bad"])

        # ---- full-kernel D
        tD = time.time()
        if n <= 12:
            D_full = oL.full_scan_D(K, chunk=400000)
            D, wt = oL.mitm_D(K, return_weights=True)
            rec["D_mitm_size"] = int(len(D))
            rec["D_fullscan_size"] = int(len(D_full))
            rec["D_mitm_equals_fullscan"] = oL.set_equal_rows(
                np.asarray(D, dtype=np.int64), np.asarray(D_full, dtype=np.int64))
            chk(f"{fname}: full 3^n scan size == D", len(D_full) == F["D"], len(D_full))
            chk(f"{fname}: MITM D set == full 3^n scan D set", rec["D_mitm_equals_fullscan"])
            dp_hist = oL.dp_D_hist(K)
            rec["dp_hist_matches_mitm"] = bool(
                np.array_equal(np.asarray(dp_hist, dtype=np.int64),
                               np.bincount(wt, minlength=n + 1)))
            chk(f"{fname}: DP weight histogram == MITM histogram", rec["dp_hist_matches_mitm"])
            rec["dp_hist"] = [int(x) for x in dp_hist]
            rec["D_splits"] = {"fullscan_vs_mitm": True}
        elif fname == "n21":
            hist0 = None
            splits_ok = True
            split_info = {}
            for sp in [(10, 11), (11, 10), (9, 12), (12, 9)]:
                Ds, wts = oL.mitm_D(K, split=sp, return_weights=True)
                hcur = np.bincount(wts, minlength=n + 1).astype(np.int64)
                split_info["%d+%d" % sp] = {"D": int(len(Ds)), "hist": [int(x) for x in hcur]}
                if hist0 is None:
                    hist0 = hcur
                    D, wt = Ds, wts
                else:
                    if not np.array_equal(hcur, hist0) or len(Ds) != len(D):
                        splits_ok = False
            rec["D_mitm_size"] = int(len(D))
            rec["D_split_histograms_equal"] = bool(splits_ok)
            rec["D_splits"] = split_info
            rec["dp_hist_matches_mitm"] = None  # DP deliberately skipped at rank 7 (memory/time)
            chk(f"{fname}: MITM splits (10+11,11+10,9+12,12+9) agree", splits_ok)
            rec["D_mitm_equals_fullscan"] = None
        else:
            D, wt = oL.mitm_D(K, split=(n // 2, n - n // 2), return_weights=True)
            rec["D_mitm_size"] = int(len(D))
            rec["D_splits"] = {"%d+%d" % (n // 2, n - n // 2): {"D": int(len(D))}}
            # DP cross-check for r<=6 (cheap)
            dp_hist = oL.dp_D_hist(K)
            rec["dp_hist_matches_mitm"] = bool(
                np.array_equal(np.asarray(dp_hist, dtype=np.int64),
                               np.bincount(wt, minlength=n + 1)))
            chk(f"{fname}: DP weight histogram == MITM histogram", rec["dp_hist_matches_mitm"])
            rec["dp_hist"] = [int(x) for x in dp_hist]
            rec["D_mitm_equals_fullscan"] = None
        rec["D_time_s"] = round(time.time() - tD, 3)
        chk(f"{fname}: D size == recorded", len(D) == F["D"], [len(D), F["D"]])

        D64 = D.astype(np.int64)
        chk(f"{fname}: D rows satisfy K d = 0", bool(np.all((D64 @ K.T) % 7 == 0)))
        zero_present = bool(np.any(np.all(D64 == 0, axis=1)))
        chk(f"{fname}: zero in D", zero_present)
        keys = oL.row_keys_int(D64)
        chk(f"{fname}: no duplicate D rows", len(np.unique(keys)) == len(D))
        neg = oL.row_keys_int(-D64)
        chk(f"{fname}: D negation-closed", bool(np.array_equal(np.sort(keys), np.sort(neg))))
        wth = [int(x) for x in np.bincount(wt, minlength=n + 1)]
        rec["D_weight_hist"] = wth
        rec["D_even_zero_plus_pairs"] = bool(wth[0] == 1 and (len(D) - 1) % 2 == 0)
        chk(f"{fname}: weight 0 count 1", wth[0] == 1)
        chk(f"{fname}: D count check sum(hist)==D", sum(wth) == len(D))

        # ---- float sequential trie (identity coordinate order)
        tf0 = time.time()
        tfstats = oL.trie_float(D64)
        rec["float"] = {k: tfstats[k] for k in FLOAT_KEYS}
        rec["float"]["EC"] = tfstats["EC"]
        rec["float"]["nodes"] = tfstats["nodes"]

        # ---- Decimal-80 sequential trie (identity order)
        td0 = time.time()
        tdstats = oL.trie_decimal(D64, prec=PREC, u_dec=u_dec)
        rec["decimal80"] = {k: dec_str(tdstats[k], 80) for k in DEC_KEYS}
        rec["decimal80_float_mirror"] = {k: float(tdstats[k]) for k in DEC_KEYS}
        rec["decimal80_EC"] = [dec_str(x, 40) for x in tdstats["EC"]]
        rec["decimal_time_s"] = round(time.time() - td0, 3)
        rec["float_time_s"] = round(time.time() - tf0, 3)

        # float trie vs Decimal mirror (float precision)
        max_fd = 0.0
        for k in DEC_KEYS:
            max_fd = max(max_fd, abs(rec["float"][k] - rec["decimal80_float_mirror"][k]))
        rec["float_vs_decimal_mirror_max_abs"] = max_fd
        chk(f"{fname}: float trie vs Decimal mirror <= 1e-12", max_fd <= 1e-12, max_fd)

        # ---- compare against recorded tokens
        rec["recorded_comparison"] = {}
        for k, vals in F["recorded"].items():
            own_dec = tdstats[k]
            own_float = float(tdstats[k])
            rows = []
            for v in vals:
                if isinstance(v, str):
                    rv = Decimal(v)
                    high = len(v.replace("-", "").replace(".", "")) >= 25
                else:
                    rv = Decimal(str(v))
                    high = False
                diff = abs(own_dec - rv)
                rows.append({"recorded": v, "abs_diff_decimal": float(diff) if diff != 0 else 0.0,
                             "high_precision_token": high,
                             "abs_diff_float": abs(own_float - float(v))})
            rec["recorded_comparison"][k] = rows
            tol = Decimal(10) ** (-60) if any(r["high_precision_token"] for r in rows) else Decimal("1e-12")
            ok = all((abs(own_dec - (Decimal(v) if isinstance(v, str) else Decimal(str(v)))) <=
                      (Decimal(10) ** (-60) if (isinstance(v, str) and len(v.replace("-", "").replace(".", "")) >= 25) else Decimal("1e-12")))
                     for v in vals)
            chk(f"{fname}: recorded {k} agrees (decimal tolerance)", ok,
                {"own": float(own_dec), "diffs": [r["abs_diff_decimal"] for r in rows]})

        rec["factor_time_s"] = round(time.time() - tf, 3)
        report["factors"][fname] = rec
        print("[factor]", fname, "D", len(D), "Rphi_dec", rec["decimal80"]["R_phi"],
              "time", rec["factor_time_s"], flush=True)

    report["timings"]["total_s"] = round(time.time() - t0, 3)
    report["all_checks_ok"] = all(c["ok"] for c in report["checks"])
    report["n_checks"] = len(report["checks"])
    report["n_checks_failed"] = sum(1 for c in report["checks"] if not c["ok"])
    report["failed_checks"] = [c for c in report["checks"] if not c["ok"]]
    out = os.path.join(ROOT, "outputs", "01_factor_audit.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=1)
    print("all_checks_ok", report["all_checks_ok"], "checks", report["n_checks"],
          "failed", report["n_checks_failed"], "time", report["timings"]["total_s"])
    if report["failed_checks"]:
        for c in report["failed_checks"]:
            print("FAIL", c["check"], c.get("detail"))
        sys.exit(1)


if __name__ == "__main__":
    main()
