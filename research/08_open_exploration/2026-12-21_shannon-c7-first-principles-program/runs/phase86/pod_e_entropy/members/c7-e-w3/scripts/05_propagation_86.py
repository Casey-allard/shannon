#!/usr/bin/env python3
"""Phase 86 c7-e-w3: validate propagation formulas/baselines for n33.

Conditional propagation ONLY from a genuinely lower n12 D153 record:
  * n33 = n21 D7721 (+) n12         (rank 11, D = 7721*D12, hit product)
  * n33 baseline: rank 11, D = 7721*153 = 1,181,313, pivots
    [0,1,2,3,4,7,11,21,22,23,24], Rphi 1.505986090457734414..., record float
    1.5059860904577344.
  * No other current record uses n12 (n24 = n12 (+) n12 is old/not current;
    n36 = n21 D7721 (+) n15 uses n15, not n12).

This script validates the CURRENT n33 baseline and the additive formulas:
  * n21 D7721 current record: K from PHASE80_BRIEF.md, rank7, pivots
    [0,1,2,3,4,7,11], hitting bad0/823542, D=7721 (own MITM 10+11, second
    vectorized MITM, weight hist, SHA-256), float + Decimal 80/120/160
    metrics and prior Decimal100 agreement.
  * n12 D153 current record: re-parsed from PHASE86_BRIEF.md; rank4, pivots
    [0,1,2,3], bad0/2400, D=153 (MITM 6+6, full 3^12 scan), Decimal160.
  * n33 baseline: K33 = blockdiag(K21, K12); rank11, pivots as above;
    D33 = D21 x D12 (1,181,313 rows) exact kernel, duplicate-free, weight
    histogram = convolution; hitting count 7^11-1 = 1,977,326,742 by exact
    direct-sum theorem + block counting + deterministic random full-word
    samples (the 1.977e9 words are NOT materialized).  Float trie on the
    full D33 product confirms additive metrics; exact Decimal additive
    formulas are assembled from the converged Decimal-160 factor values and
    compared with the prior Phase81 Decimal79 witness.
  * records: n33 baseline 1.5059860904577344; prior Decimal79
    1.5059860904577344141471524940455882911851170689301027727379036351985...
  * conditional propagation if a strictly lower valid n12 is found.

Writes outputs/05_propagation.json.  No new n12 record is claimed here:
propagation is a validated conditional formula only.
"""
import hashlib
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
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402
import baseline_data_12 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
BRIEF86 = os.path.join(CAMPAIGN, "runs", "phase86", "pod_e_entropy", "PHASE86_BRIEF.md")
BRIEF80 = os.path.join(CAMPAIGN, "runs", "phase80", "pod_e_entropy", "PHASE80_BRIEF.md")
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=170):
    return format(x, "." + str(digits) + "g")


def hash_rows(D):
    D = np.asarray(D, dtype=np.int64)
    o = np.argsort(L.row_keys_int(D), kind="stable")
    text = "\n".join(" ".join(str(int(x)) for x in row) for row in D[o])
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def parse_brief_K(path, pattern):
    with open(path, "r", encoding="utf-8") as fh:
        txt = fh.read()
    m = re.search(pattern, txt, re.S | re.I)
    assert m is not None, "could not parse matrix from " + path
    return np.array(json.loads(m.group(1)), dtype=np.int64), txt


def main():
    t_all = time.time()
    getcontext().prec = 200
    # ---------- parse both current records from their briefs ----------
    K12, txt86 = parse_brief_K(
        BRIEF86, r"K12 canonical RREF[^`]*`(\[\[.*?\]\])`")
    K21, txt80 = parse_brief_K(
        BRIEF80, r"Canonical RREF identity K[^`]*`(\[\[.*?\]\])`")
    K12 = K12 % 7
    K21 = K21 % 7
    chk("n12_brief_matrix_equals_pin",
        bool(np.array_equal(K12, np.array(A.K12, dtype=np.int64))))
    chk("n21_brief_matrix_equals_pin",
        bool(np.array_equal(K21, np.array(A.K21, dtype=np.int64))))
    chk("briefs_contain_expected_record_tokens",
        ("D153" in txt86 and "bad0/2400" in txt86 and "7721" in txt86 and
         "1181313" in txt86 and "1.5059860904577344" in txt86 and
         "rank11" in txt86 and "nti" in txt86 and
         "7721" in txt80 and "D7721" in txt80 and "823542" in txt80))

    # ================= A. n21 D7721 factor verification =================
    t0 = time.time()
    E21 = A.EXPECTED21
    R21, piv21 = L.rref_gf7(K21)
    isr21, piv21b = L.is_rref(K21)
    chk("n21_canonical_RREF", bool(isr21 and np.array_equal(R21, K21)))
    chk("n21_rank7_pivots",
        len(piv21) == 7 and [int(x) for x in piv21] == E21["pivots"],
        [int(x) for x in piv21])
    hb21 = L.hitting_brute(K21)
    hs21 = H.scan_hitting(K21, chunk=200000, collect=False)
    chk("n21_hitting_bad0_all_823542",
        hb21["bad"] == 0 and hs21["bad"] == 0 and
        int(hb21["n_nonzero_codewords"]) == 823542 and
        int(hs21["nonzero"]) == 823542,
        [int(hb21["bad"]), int(hs21["bad"]), int(hb21["n_nonzero_codewords"])])
    chk("n21_hit_hist_equals_pinned",
        {int(k): int(v) for k, v in hb21["hit_hist"].items()} ==
        {int(k): int(v) for k, v in E21["hit_hist"].items()},
        [int(x) for x in hs21["hit_hist"]])
    chk("n21_two_hitting_impl_hist_agree",
        {int(k): int(v) for k, v in enumerate(hs21["hit_hist"]) if v} ==
        {int(k): int(v) for k, v in hb21["hit_hist"].items()})
    D21, wt21 = L.mitm_D(K21, split=(10, 11), return_weights=True)
    D21f, wt21f = M.mitm_D_fast(K21, split=(10, 11))
    chk("n21_D_7721_own_mitm", D21.shape == (7721, 21), list(D21.shape))
    chk("n21_D_second_impl_equals",
        L.set_equal_rows(D21, D21f) and bool(np.array_equal(wt21, wt21f)))
    chk("n21_D_kernel_exact",
        bool(np.all((D21.astype(np.int64) @ K21.T) % 7 == 0)))
    chk("n21_D_weight_hist_equals_pinned",
        L.weight_hist(wt21, 21) ==
        {int(k): int(v) for k, v in E21["D_weight_hist"].items()})
    D21_sha = hash_rows(D21)
    chk("n21_D_sha256_equals_pinned",
        D21_sha == E21["D_sha256_sorted_rows"], D21_sha)
    K21_sha = hashlib.sha256(json.dumps(K21.tolist()).encode("ascii")).hexdigest()
    chk("n21_K_sha256_equals_pinned", K21_sha == E21["K_sha256"], K21_sha)
    tf21 = L.trie_float(D21, want_levels=True)
    dec21 = {}
    for prec in [80, 120, 160]:
        getcontext().prec = prec
        dec21[prec] = L.trie_decimal(D21, prec=prec)
    base21 = dec21[160]
    chk("n21_decimal_converged_80_120_160",
        all(abs(dec21[80][k] - dec21[160][k]) < Decimal("1e-75") and
            abs(dec21[120][k] - dec21[160][k]) < Decimal("1e-115") for k in KEYS))
    prior21 = {k: Decimal(v) for k, v in E21["prior_decimal100"].items()}
    chk("n21_prior_decimal100_agrees",
        all(abs(base21[k] - prior21[k]) < Decimal("1e-95") for k in prior21),
        {k: str(abs(base21[k] - prior21[k])) for k in prior21})
    chk("n21_float_metrics_match_prior_reference",
        all(abs(float(tf21[k]) - float(v)) < 1e-10
            for k, v in E21["prior_reference_float"].items()
            if k in tf21),
        {k: abs(float(tf21[k]) - float(v))
         for k, v in E21["prior_reference_float"].items() if k in tf21})
    chk("n21_decimal_positive_Rphi_R2_RJ",
        base21["R_phi"] > 0 and base21["R2"] > 0 and base21["R_J"] > 0)
    chk("n21_Rphi_within_brief_float_range",
        E21["brief_float_range_Rphi"][0] - 1e-9 <= float(base21["R_phi"]) <=
        E21["brief_float_range_Rphi"][1] + 1e-9,
        {"base21_Rphi_as_float": float(base21["R_phi"]),
         "brief_range": E21["brief_float_range_Rphi"]})
    print("n21 factor verified t=%.1fs (D=%d)" %
          (time.time() - t0, D21.shape[0]), flush=True)

    # ================= B. n12 factor (re-derived here) =================
    t0 = time.time()
    E12 = A.EXPECTED12
    isr12, piv12 = L.is_rref(K12)
    chk("n12_canonical_RREF_rank4_pivots",
        bool(isr12) and [int(x) for x in piv12] == [0, 1, 2, 3],
        [int(x) for x in piv12])
    hb12 = L.hitting_brute(K12)
    chk("n12_hitting_bad0_all_2400",
        hb12["bad"] == 0 and int(hb12["n_nonzero_codewords"]) == 2400 and
        hb12["hit_hist"] == {int(k): int(v) for k, v in E12["hit_hist"].items()})
    D12, wt12 = M.mitm_D_fast(K12, split=(6, 6))
    D12b = L.mitm_D(K12, split=(6, 6))
    D12full = L.full_scan_D(K12)
    chk("n12_D_153_two_impl_and_full_scan_equal",
        D12.shape == (153, 12) and L.set_equal_rows(D12, D12b) and
        L.set_equal_rows(D12, D12full))
    chk("n12_D_kernel_exact_and_weight_hist",
        bool(np.all((D12.astype(np.int64) @ K12.T) % 7 == 0)) and
        L.weight_hist(wt12, 12) ==
        {int(k): int(v) for k, v in E12["D_weight_hist"].items()})
    tf12 = L.trie_float(D12, want_levels=True)
    getcontext().prec = 160
    base12 = L.trie_decimal(D12, prec=160)
    brief_dec12 = Decimal(E12["brief_decimal_rphi_prefix"])
    chk("n12_decimal160_matches_brief_prefix",
        abs(base12["R_phi"] - brief_dec12) < Decimal("1e-30"),
        {"base12_Rphi": dstr(base12["R_phi"]),
         "brief_prefix": E12["brief_decimal_rphi_prefix"]})
    with open(os.path.join(OUT, "01_verify_baseline.json"), "r") as fh:
        b01 = json.load(fh)
    diff12_01 = abs(base12["R_phi"] -
                    Decimal(b01["baseline"]["R_phi_decimal160"]))
    chk("n12_decimal160_Rphi_matches_pinned_Phase86_01",
        diff12_01 < Decimal("1e-150"), str(diff12_01))
    chk("n12_Rphi_above_n9",
        float(base12["R_phi"]) > E12["n9_best_rphi_float"])
    print("n12 factor re-derived t=%.1fs (D=%d)" %
          (time.time() - t0, D12.shape[0]), flush=True)

    # ================= C. n33 = n21 D7721 (+) n12 ========================
    t0 = time.time()
    K33 = L.block_diag_product(K21, K12)
    R33, piv33 = L.rref_gf7(K33)
    isr33, _ = L.is_rref(K33)
    chk("n33_blockdiag_RREF_rank11_pivots",
        bool(isr33) and len(piv33) == 11 and
        [int(x) for x in piv33] == A.PROPAGATION["n33_record"]["pivots"],
        [int(x) for x in piv33])
    D33 = L.cartesian_D(D21, D12)
    D33m, wt33m = M.cartesian_D(D21, D12)
    chk("n33_D_size_7721x153_1181313",
        D33.shape == (7721 * 153, 33) and 7721 * 153 == 1181313,
        list(D33.shape))
    chk("n33_D_two_cartesian_impl_equal", L.set_equal_rows(D33, D33m))
    keys33 = L.row_keys_int(D33)
    chk("n33_D_no_duplicates", len(np.unique(keys33)) == 7721 * 153)
    ker_ok = True
    for s in range(0, len(D33), 200000):
        blk = D33[s:s + 200000].astype(np.int64)
        if np.any((blk @ K33.T) % 7):
            ker_ok = False
            break
    chk("n33_D_kernel_exact", ker_ok)
    chk("n33_D_contains_zero_and_negation_closed",
        bool(np.any(np.all(D33 == 0, axis=1))) and
        bool(np.array_equal(np.sort(keys33),
                            np.sort(L.row_keys_int(-D33.astype(np.int64))))))
    wh33 = L.weight_hist(np.count_nonzero(D33, axis=1), 33)
    w21 = np.bincount(wt21.astype(np.int64), minlength=22)
    w12 = np.bincount(wt12.astype(np.int64), minlength=13)
    conv33 = np.convolve(w21, w12)
    chk("n33_D_weight_hist_equals_factor_convolution",
        [int(x) for x in conv33] == [int(wh33.get(k, 0)) for k in range(34)])
    chk("n33_D_weight_hist_matches_second_impl",
        bool(np.array_equal(np.bincount(wt33m.astype(np.int64), minlength=34),
                            np.bincount(np.count_nonzero(D33, axis=1),
                                        minlength=34))))
    # direct-sum hitting count
    C7 = L.coefficient_vectors(7).astype(np.int64)
    C4 = L.coefficient_vectors(4).astype(np.int64)
    V21 = (C7 @ K21) % 7
    hm21 = (V21 == 3) | (V21 == 4)
    hit21 = np.zeros(7 ** 7, dtype=np.int64)
    hit21[1:] = hm21.any(axis=1).astype(np.int64)
    V12 = (C4 @ K12) % 7
    hm12 = (V12 == 3) | (V12 == 4)
    hit12 = np.zeros(7 ** 4, dtype=np.int64)
    hit12[1:] = hm12.any(axis=1).astype(np.int64)
    nohit21 = int(np.sum(hit21 == 0))
    nohit12 = int(np.sum(hit12 == 0))
    nz33 = 7 ** 11 - 1
    bad_pairs_all = nohit21 * nohit12
    bad33 = bad_pairs_all - 1                 # exclude the zero pair
    hit33 = 7 ** 11 - bad_pairs_all
    chk("n33_direct_sum_hitting_count_1977326742",
        int(hit21[1:].sum()) == 7 ** 7 - 1 == 823542 and
        int(hit12[1:].sum()) == 7 ** 4 - 1 == 2400 and
        nohit21 == 1 and nohit12 == 1 and
        bad33 == 0 and hit33 == nz33 == 1977326742,
        {"nohit21": nohit21, "nohit12": nohit12, "bad33": int(bad33),
         "hit33": int(hit33), "nonzero33": int(nz33)})
    rng = np.random.default_rng(np.random.PCG64(860051))
    Cs = rng.integers(0, 7, size=(100000, 11), dtype=np.int64)
    Cs = Cs[np.any(Cs != 0, axis=1)]
    Vs33 = (Cs @ K33) % 7
    chk("n33_100k_random_nonzero_words_all_hit",
        bool(np.all(np.any((Vs33 == 3) | (Vs33 == 4), axis=1))), int(len(Cs)))
    print("n33 D/hitting verified size=%d t=%.1fs" %
          (D33.shape[0], time.time() - t0), flush=True)

    # float full-product trie
    t0 = time.time()
    tf33 = L.trie_float(D33, want_levels=True)
    print("n33 full product trie done t=%.1fs" % (time.time() - t0), flush=True)
    keys_add = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
    add33 = {k: tf21[k] + tf12[k] for k in keys_add}
    add33["Z"] = tf21["Z"] * tf12["Z"]
    add33["C_full"] = tf21["C_full"] * tf12["C_full"]
    diff33 = {k: float(tf33[k] - add33[k]) for k in KEYS}
    chk("n33_full_product_trie_close_to_additive_float",
        all(abs(v) < 1e-9 for v in diff33.values()), diff33)
    chk("n33_EC_levels_concatenate",
        max(abs(a - b) for a, b in
            zip(tf33["EC"], tf21["EC"] + tf12["EC"])) < 1e-9)
    chk("n33_Ephi_levels_concatenate",
        max(abs(a - b) for a, b in
            zip(tf33["Ephi_levels"], tf21["Ephi_levels"] + tf12["Ephi_levels"]))
        < 1e-9)
    dec33 = {}
    for k in KEYS:
        if k in ("Z", "C_full"):
            dec33[k] = base21[k] * base12[k]
        else:
            dec33[k] = base21[k] + base12[k]
    chk("n33_decimal_additive_close_to_full_product_float",
        all(abs(float(dec33[k]) - float(tf33[k])) < 1e-8 for k in KEYS),
        {k: abs(float(dec33[k]) - float(tf33[k])) for k in KEYS})
    f33 = float(dec33["R_phi"])
    rec33 = A.PROPAGATION["n33_record"]
    chk("n33_baseline_float_matches_record_1.5059860904577344",
        abs(f33 - rec33["record_Rphi_float"]) < 2e-15,
        {"decimal160_to_float": f33,
         "record": rec33["record_Rphi_float"],
         "diff": f33 - rec33["record_Rphi_float"]})
    prior33 = Decimal(rec33["record_Rphi_decimal79"])
    diff33dec = abs(dec33["R_phi"] - prior33)
    chk("n33_Rphi_decimal160_matches_prior_decimal79",
        diff33dec < Decimal("1e-75"), str(diff33dec))
    chk("n33_baseline_positive_Rphi_R2_RJ",
        dec33["R_phi"] > 0 and dec33["R2"] > 0 and dec33["R_J"] > 0)
    print("n33 propagation validated t=%.1fs" % (time.time() - t0), flush=True)

    out = {
        "phase": 86, "member": "c7-e-w3",
        "script": "05_propagation_86.py",
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "n12_factor": {
            "K": K12.tolist(), "D": 153, "rank": 4,
            "pivots": [0, 1, 2, 3], "hitting_bad0": 2400,
            "float": {k: float(tf12[k]) for k in KEYS},
            "decimal160": {k: dstr(base12[k]) for k in KEYS},
        },
        "n21_factor": {
            "K": K21.tolist(), "D": 7721, "rank": 7,
            "pivots": [0, 1, 2, 3, 4, 7, 11], "hitting_bad0": 823542,
            "D_sha256_sorted_rows": D21_sha, "K_sha256": K21_sha,
            "float": {k: float(tf21[k]) for k in KEYS},
            "decimal160": {k: dstr(base21[k]) for k in KEYS},
            "prior_decimal100_max_absdiff": str(max(
                abs(base21[k] - prior21[k]) for k in prior21)),
        },
        "n33_n21D7721_plus_n12_baseline": {
            "K_rows": K33.tolist(),
            "rank": 11, "pivots": [int(x) for x in piv33],
            "D": int(D33.shape[0]),
            "D_formula": "D21 x D12 = 7721*153 = 1181313",
            "D_weight_hist": {str(k): int(v) for k, v in wh33.items()},
            "hitting_nonzero": 1977326742,
            "hitting_formula": (
                "direct-sum theorem: n21 block hits all 823542 nonzero and n12 "
                "block hits all 2400 nonzero; every nonzero 33-word has a nonzero "
                "block; block-exact count = 7^11-1 = 1,977,326,742, bad=0; NOT "
                "materialized word-by-word"),
            "hitting_random_100k_sample_bad": 0,
            "float_full_product_trie": {k: float(tf33[k]) for k in KEYS},
            "float_additive_formula": add33,
            "float_full_vs_additive_diff": diff33,
            "decimal160_additive": {k: dstr(dec33[k]) for k in KEYS},
            "record_Rphi_float_carried": rec33["record_Rphi_float"],
            "record_Rphi_float_from_decimal160": f33,
            "record_Rphi_decimal160": dstr(dec33["R_phi"]),
            "prior_decimal79_Rphi_absdiff": str(diff33dec),
            "record_note": (
                "current n33 record IS n21 D7721 (+) n12; any strictly lower "
                "valid n12 with Rphi_new lowers n33 Rphi by Delta and improves "
                "the record automatically (all additive metrics add the new n12 "
                "metrics; Z and C_full multiply by new n12 values; "
                "D=7721*Dnew; rank11)"),
        },
        "propagation_formulas_conditional": {
            "Delta_definition": "Delta = R_phi12_baseline - R_phi12_new > 0",
            "n33": {
                "K": "blockdiag(K21_D7721, K12_new)",
                "rank": 11, "D": "7721*D12_new",
                "R_phi": "R_phi21_baseline + R_phi12_new = baseline - Delta",
                "R2_RJ_Rfull_HminusL_Ea_target": "add factor values",
                "Z_C_full": "multiply factor values",
                "hitting": ("all 7^11-1=1,977,326,742 nonzero words (direct-sum "
                            "theorem)"),
            },
            "other_records_unaffected": (
                "No other current record uses n12: n24 = n12 (+) n12 is old/not "
                "current; n36 = n21 D7721 (+) n15 uses n15, not n12."),
        },
        "no_new_n12_record_claimed": True,
        "checked_in_this_member": (
            "Only baseline verification, feasibility/guidance, order-DP, and "
            "exact probes around the current n12 record; no strictly lower n12 "
            "candidate was found by w3, so the n33 baseline is unchanged."),
        "checks": CHECKS,
    }
    with open(os.path.join(OUT, "05_propagation.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS  all_ok=%s  seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
