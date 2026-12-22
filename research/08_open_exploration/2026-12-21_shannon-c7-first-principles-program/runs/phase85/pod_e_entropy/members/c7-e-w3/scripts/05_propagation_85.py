#!/usr/bin/env python3
"""Phase 85 c7-e-w3: validate propagation formulas/baselines for n30 and n36.

Conditional propagation ONLY from a genuinely lower n15 D563 record:
  * n30 = n15^2                      (rank 10, D = D15^2, hit product)
  * n36 = n21 D7721 (+) n15          (rank 12, D = 7721*D15, hit product)
  * n45 = n24 (+) n21 does NOT use n15 and is never touched here.

This script validates the CURRENT baselines and the additive formulas:
  * n21 D7721 current record: K from PHASE80_BRIEF.md, rank7, pivots
    [0,1,2,3,4,7,11], hitting bad0/823,542, D=7721 (own MITM split 10+11,
    second vectorized MITM, weight hist, SHA-256), float + Decimal
    80/120/160 metrics and prior Decimal100 agreement.
  * n15 D563 current record: re-parsed from PHASE85_BRIEF.md; factor D,
    hitting and Decimal-160 metrics re-derived.
  * n30 baseline: K30 = blockdiag(K15,K15); rank10, pivots
    [0,1,2,5,9,15,16,17,20,24]; D30 = D15 x D15 (316,969 rows) exact kernel,
    duplicate-free, weight histogram = convolution; hitting count
    7^10-1 = 282,475,248 by exact direct-sum theorem + block counting +
    deterministic random full-word samples (the 282M words are NOT
    materialized).  Float trie on the full D30 product confirms additive
    metrics; exact Decimal additive formulas are assembled from the
    converged Decimal-160 factor values.
  * n36 baseline: K36 = blockdiag(K21,K15); rank12, pivots
    [0,1,2,3,4,7,11,21,22,23,26,30]; D36 = D21 x D15 (4,346,923 rows)
    exact kernel, duplicate-free, weight histogram = convolution; hitting
    count 7^12-1 = 13,841,287,200 by exact direct-sum theorem + block
    counting + deterministic random full-word samples (NOT enumerated).
    Full D36 float trie confirms additive metrics (with float roundoff
    ~1e-11 at 4.35M rows); exact Decimal additive formulas use Decimal-160.
  * records: n30 baseline 1.3749699121019736 (twice n15 float pin);
    n36 baseline 1.6343827662191055 (Decimal additive to float =
    1.63438276621910552787..., prior float evaluator 1.6343827662191206);
    old n36 additive ref 1.6402974073200598.
    n45 = n24 (+) n21 does NOT use n15 and is unaffected.

Writes outputs/05_propagation.json.  No new n15 record is claimed here:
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
import baseline_data_85 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
BRIEF85 = os.path.join(CAMPAIGN, "runs", "phase85", "pod_e_entropy", "PHASE85_BRIEF.md")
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
    K15, txt85 = parse_brief_K(
        BRIEF85, r"K15 canonical RREF[^`]*`(\[\[.*?\]\])`")
    K21, txt80 = parse_brief_K(
        BRIEF80, r"Canonical RREF identity K[^`]*`(\[\[.*?\]\])`")
    K15 = K15 % 7
    K21 = K21 % 7
    chk("n15_brief_matrix_equals_pin",
        bool(np.array_equal(K15, np.array(A.K15, dtype=np.int64))))
    chk("n21_brief_matrix_equals_pin",
        bool(np.array_equal(K21, np.array(A.K21, dtype=np.int64))))
    chk("briefs_contain_expected_record_tokens",
        ("D563" in txt85 and "bad0/16806" in txt85 and "7721" in txt80 and
         "D7721" in txt80 and "6343827662191055" in txt85 and
         "3749699121019736" in txt85))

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
    chk("n21_Rphi_le_21ln7_minus_target",
        base21["R_phi"] <= Decimal(21) * Decimal(7).ln() - base21["target"])
    print("n21 factor verified t=%.1fs (D=%d)" %
          (time.time() - t0, D21.shape[0]), flush=True)

    # ================= B. n15 factor (re-derived here) =================
    t0 = time.time()
    isr15, piv15 = L.is_rref(K15)
    chk("n15_canonical_RREF_rank5_pivots",
        bool(isr15) and [int(x) for x in piv15] == [0, 1, 2, 5, 9],
        [int(x) for x in piv15])
    hb15 = L.hitting_brute(K15)
    chk("n15_hitting_bad0_all_16806",
        hb15["bad"] == 0 and int(hb15["n_nonzero_codewords"]) == 16806)
    D15, wt15 = L.mitm_D(K15, split=(7, 8), return_weights=True)
    D15f, wt15f = M.mitm_D_fast(K15, split=(7, 8))
    chk("n15_D_563_two_impl_equal",
        D15.shape == (563, 15) and L.set_equal_rows(D15, D15f) and
        bool(np.array_equal(wt15, wt15f)))
    tf15 = L.trie_float(D15, want_levels=True)
    getcontext().prec = 160
    dec15 = L.trie_decimal(D15, prec=160)
    base15 = dec15
    chk("n15_decimal_matches_passed_baseline_Rphi",
        abs(base15["R_phi"] - Decimal(
            "0.6874849560509863193913739811488734606957940985318197437128869930262447344346427"))
        < Decimal("1e-73"))
    print("n15 factor re-derived t=%.1fs (D=%d)" %
          (time.time() - t0, D15.shape[0]), flush=True)

    # ================= C. n30 = n15^2 ====================================
    t0 = time.time()
    K30 = L.block_diag_product(K15, K15)
    R30, piv30 = L.rref_gf7(K30)
    chk("n30_blockdiag_RREF_rank10_pivots",
        L.is_rref(K30)[0] and [int(x) for x in piv30] ==
        [0, 1, 2, 5, 9, 15, 16, 17, 20, 24], [int(x) for x in piv30])
    D30 = L.cartesian_D(D15, D15)
    D30m = M.cartesian_D(D15, D15)[0]
    chk("n30_D_size_563_squared_316969",
        D30.shape == (563 * 563, 30), list(D30.shape))
    chk("n30_D_two_cartesian_impl_equal", L.set_equal_rows(D30, D30m))
    keys30 = L.row_keys_int(D30)
    chk("n30_D_no_duplicates", len(np.unique(keys30)) == 563 * 563)
    ker_ok = True
    for s in range(0, len(D30), 60000):
        blk = D30[s:s + 60000].astype(np.int64)
        if np.any((blk @ K30.T) % 7):
            ker_ok = False
            break
    chk("n30_D_kernel_exact", ker_ok)
    chk("n30_D_contains_zero_and_negation_closed",
        bool(np.any(np.all(D30 == 0, axis=1))) and
        bool(np.array_equal(np.sort(L.row_keys_int(-D30.astype(np.int64))),
                            np.sort(keys30))))
    wh30 = L.weight_hist(np.count_nonzero(D30, axis=1), 30)
    w15 = np.bincount(wt15.astype(np.int64), minlength=16)
    conv15 = np.convolve(w15, w15)
    chk("n30_D_weight_hist_equals_factor_convolution",
        [int(x) for x in conv15] == [int(wh30.get(k, 0)) for k in range(31)])
    C5 = L.coefficient_vectors(5).astype(np.int64)
    hit1 = np.zeros(7 ** 5, dtype=np.int64)
    V15 = (C5 @ K15) % 7
    hm15 = (V15 == 3) | (V15 == 4)
    hit1[1:] = hm15.any(axis=1).astype(np.int64)
    nz15 = 7 ** 5 - 1
    chk("n30_factor_block_hitting_all_nonzero",
        int(hit1[1:].sum()) == nz15 and int(hit1[0]) == 0)
    bad_pairs_all = int(np.sum(hit1 == 0)) ** 2  # includes (0,0)
    bad_pairs = bad_pairs_all - 1                  # nonzero coefficients only
    hit_pairs = (7 ** 5) ** 2 - bad_pairs_all
    chk("n30_direct_sum_hitting_count_282475248",
        bad_pairs == 0 and hit_pairs == 7 ** 10 - 1 == 282475248,
        {"hit_pairs": int(hit_pairs), "bad_nonzero": int(bad_pairs)})
    rng = np.random.default_rng(np.random.PCG64(850051))
    Csamp = rng.integers(0, 7, size=(100000, 10), dtype=np.int64)
    Csamp = Csamp[np.any(Csamp != 0, axis=1)]
    Vs = (Csamp @ K30) % 7
    chk("n30_100k_random_nonzero_words_all_hit",
        bool(np.all(np.any((Vs == 3) | (Vs == 4), axis=1))), int(len(Csamp)))
    tf30 = L.trie_float(D30, want_levels=True)
    add30 = {
        "R_phi": 2 * tf15["R_phi"], "R2": 2 * tf15["R2"],
        "R_J": 2 * tf15["R_J"], "R_full": 2 * tf15["R_full"],
        "HminusL": 2 * tf15["HminusL"], "Ea": 2 * tf15["Ea"],
        "target": 2 * tf15["target"], "Z": tf15["Z"] ** 2,
        "C_full": tf15["C_full"] ** 2,
    }
    diff30 = {k: float(tf30[k] - add30[k]) for k in KEYS}
    chk("n30_full_product_trie_equals_additive_float",
        all(abs(v) < 1e-10 for v in diff30.values()), diff30)
    chk("n30_EC_levels_concatenate",
        max(abs(a - b) for a, b in
            zip(tf30["EC"], tf15["EC"] + tf15["EC"])) < 1e-10)
    chk("n30_Ephi_levels_concatenate",
        max(abs(a - b) for a, b in
            zip(tf30["Ephi_levels"], tf15["Ephi_levels"] + tf15["Ephi_levels"]))
        < 1e-10)
    dec30 = {}
    for k in KEYS:
        if k in ("Z", "C_full"):
            dec30[k] = base15[k] * base15[k]
        else:
            dec30[k] = 2 * base15[k]
    chk("n30_decimal_additive_close_to_full_product_float",
        all(abs(float(dec30[k]) - float(tf30[k])) < 1e-9 for k in KEYS),
        {k: abs(float(dec30[k]) - float(tf30[k])) for k in KEYS})
    print("n30 validated t=%.1fs" % (time.time() - t0), flush=True)

    # ================= D. n36 = n21 (+) n15 ==============================
    t0 = time.time()
    K36 = L.block_diag_product(K21, K15)
    R36, piv36 = L.rref_gf7(K36)
    isr36, _ = L.is_rref(K36)
    chk("n36_blockdiag_RREF_rank12_pivots",
        bool(isr36) and len(piv36) == 12 and
        [int(x) for x in piv36] ==
        [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 26, 30],
        [int(x) for x in piv36])
    D36 = L.cartesian_D(D21, D15)
    D36m = M.cartesian_D(D21, D15)[0]
    chk("n36_D_size_7721x563_4346923",
        D36.shape == (7721 * 563, 36) and 7721 * 563 == 4346923,
        list(D36.shape))
    chk("n36_D_two_cartesian_impl_equal", L.set_equal_rows(D36, D36m))
    keys36 = L.row_keys_int(D36)
    chk("n36_D_no_duplicates", len(np.unique(keys36)) == 7721 * 563)
    ker_ok = True
    for s in range(0, len(D36), 300000):
        blk = D36[s:s + 300000].astype(np.int64)
        if np.any((blk @ K36.T) % 7):
            ker_ok = False
            break
    chk("n36_D_kernel_exact", ker_ok)
    chk("n36_D_contains_zero_and_negation_closed",
        bool(np.any(np.all(D36 == 0, axis=1))) and
        bool(np.array_equal(np.sort(keys36),
                            np.sort(L.row_keys_int(-D36.astype(np.int64))))))
    wh36 = L.weight_hist(np.count_nonzero(D36, axis=1), 36)
    w21 = np.bincount(wt21.astype(np.int64), minlength=22)
    conv36 = np.convolve(w21, w15)
    chk("n36_D_weight_hist_equals_factor_convolution",
        [int(x) for x in conv36] == [int(wh36.get(k, 0)) for k in range(37)])
    C7 = L.coefficient_vectors(7).astype(np.int64)
    hit21 = np.zeros(7 ** 7, dtype=np.int64)
    V21 = (C7 @ K21) % 7
    hm21 = (V21 == 3) | (V21 == 4)
    hit21[1:] = hm21.any(axis=1).astype(np.int64)
    nz21 = 7 ** 7 - 1
    nz36 = 7 ** 12 - 1
    bad36_all = int(np.sum(hit21 == 0)) * int(np.sum(hit1 == 0))
    bad36 = bad36_all - 1                          # exclude (0,0)
    hit36 = 7 ** 7 * 7 ** 5 - bad36_all
    chk("n36_direct_sum_hitting_count_13841287200",
        int(hit21[1:].sum()) == nz21 == 823542 and
        bad36 == 0 and hit36 == nz36 == 13841287200,
        {"hit36": int(hit36), "bad36": int(bad36)})
    Cs = rng.integers(0, 7, size=(100000, 12), dtype=np.int64)
    Cs = Cs[np.any(Cs != 0, axis=1)]
    Vs36 = (Cs @ K36) % 7
    chk("n36_100k_random_nonzero_words_all_hit",
        bool(np.all(np.any((Vs36 == 3) | (Vs36 == 4), axis=1))), int(len(Cs)))
    tf36 = L.trie_float(D36, want_levels=True)
    add36 = {
        "R_phi": tf21["R_phi"] + tf15["R_phi"],
        "R2": tf21["R2"] + tf15["R2"],
        "R_J": tf21["R_J"] + tf15["R_J"],
        "R_full": tf21["R_full"] + tf15["R_full"],
        "HminusL": tf21["HminusL"] + tf15["HminusL"],
        "Ea": tf21["Ea"] + tf15["Ea"],
        "target": tf21["target"] + tf15["target"],
        "Z": tf21["Z"] * tf15["Z"],
        "C_full": tf21["C_full"] * tf15["C_full"],
    }
    diff36 = {k: float(tf36[k] - add36[k]) for k in KEYS}
    chk("n36_full_product_trie_close_to_additive_float",
        all(abs(v) < 1e-9 for v in diff36.values()), diff36)
    chk("n36_EC_levels_concatenate",
        max(abs(a - b) for a, b in
            zip(tf36["EC"], tf21["EC"] + tf15["EC"])) < 1e-9)
    dec36 = {}
    for k in KEYS:
        if k in ("Z", "C_full"):
            dec36[k] = base21[k] * base15[k]
        else:
            dec36[k] = base21[k] + base15[k]
    chk("n36_decimal_additive_close_to_full_product_float",
        all(abs(float(dec36[k]) - float(tf36[k])) < 1e-8 for k in KEYS),
        {k: abs(float(dec36[k]) - float(tf36[k])) for k in KEYS})
    print("n36 validated t=%.1fs" % (time.time() - t0), flush=True)

    # ================= E. baseline comparison + formulas ================
    P = A.PROPAGATION
    f30 = float(dec30["R_phi"])
    f36 = float(dec36["R_phi"])
    chk("n30_baseline_float_matches_carried_record_within_2e-15",
        abs(f30 - P["n30_baseline_float_Rphi"]) < 2e-15,
        {"decimal160_to_float": f30,
         "carried_float": P["n30_baseline_float_Rphi"],
         "diff": f30 - P["n30_baseline_float_Rphi"]})
    chk("n36_baseline_matches_brief_and_prior_evaluator",
        abs(f36 - 1.6343827662191055) < 1e-14 and
        abs(f36 - P["n36_baseline_own_w5_float_Rphi"]) < 1e-12,
        {"decimal160_to_float": f36,
         "brief": 1.6343827662191055,
         "prior_own_w5_float": P["n36_baseline_own_w5_float_Rphi"]})
    chk("n36_improves_old_additive_ref",
        f36 < P["n36_record"]["old_additive_ref_Rphi"],
        {"gain_vs_old_ref": P["n36_record"]["old_additive_ref_Rphi"] - f36})
    chk("baseline_records_positive",
        dec30["R_phi"] > 0 and dec30["R2"] > 0 and
        dec36["R_phi"] > 0 and dec36["R2"] > 0)

    out = {
        "phase": 85, "member": "c7-e-w3",
        "script": "05_propagation_85.py",
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "n15_factor": {
            "K": K15.tolist(), "D": 563, "rank": 5,
            "pivots": [0, 1, 2, 5, 9], "hitting_bad0": 16806,
            "float": {k: float(tf15[k]) for k in KEYS},
            "decimal160": {k: dstr(base15[k]) for k in KEYS},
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
        "n30_n15_squared_baseline": {
            "K_rows": K30.tolist(),
            "rank": 10, "pivots": [int(x) for x in piv30],
            "D": int(D30.shape[0]),
            "D_formula": "D15 x D15 = 563^2 = 316969",
            "D_weight_hist": {str(k): int(v) for k, v in wh30.items()},
            "hitting_nonzero": 282475248,
            "hitting_formula": (
                "direct-sum theorem: every nonzero coefficient pair has a nonzero "
                "block, whose codeword hits; block-exact count = 7^10-1 = "
                "282,475,248, bad=0; NOT materialized word-by-word"),
            "hitting_random_100k_sample_bad": 0,
            "float_full_product_trie": {k: float(tf30[k]) for k in KEYS},
            "float_additive_formula": add30,
            "float_full_vs_additive_diff": diff30,
            "decimal160_additive": {k: dstr(dec30[k]) for k in KEYS},
            "record_Rphi_float_carried": P["n30_baseline_float_Rphi"],
            "record_Rphi_float_from_decimal160": f30,
            "record_Rphi_decimal160": dstr(dec30["R_phi"]),
            "record_note": (
                "current n30 record IS n15^2; any strictly lower valid n15 with "
                "Rphi_new lowers n30 Rphi by 2*Delta and improves the record "
                "automatically"),
        },
        "n36_n21D7721_plus_n15_baseline": {
            "K_rows": K36.tolist(),
            "rank": 12, "pivots": [int(x) for x in piv36],
            "D": int(D36.shape[0]),
            "D_formula": "D21 x D15 = 7721*563 = 4346923",
            "D_weight_hist": {str(k): int(v) for k, v in wh36.items()},
            "hitting_nonzero": 13841287200,
            "hitting_formula": (
                "direct-sum theorem: n21 block hits all 823542 nonzero and n15 "
                "block hits all 16806 nonzero; every nonzero 36-word has a nonzero "
                "block; block-exact count = 7^12-1 = 13,841,287,200, bad=0; NOT "
                "materialized"),
            "hitting_random_100k_sample_bad": 0,
            "float_full_product_trie": {k: float(tf36[k]) for k in KEYS},
            "float_additive_formula": add36,
            "float_full_vs_additive_diff": diff36,
            "decimal160_additive": {k: dstr(dec36[k]) for k in KEYS},
            "record_Rphi_float_carried_brief": 1.6343827662191055,
            "record_Rphi_float_prior_own_w5": P["n36_baseline_own_w5_float_Rphi"],
            "record_Rphi_float_from_decimal160": f36,
            "record_Rphi_decimal160": dstr(dec36["R_phi"]),
            "old_additive_ref_Rphi": P["n36_record"]["old_additive_ref_Rphi"],
            "gain_vs_old_additive_ref":
                P["n36_record"]["old_additive_ref_Rphi"] - f36,
            "record_note": (
                "current n36 record IS n21 D7721 (+) n15; any strictly lower "
                "valid n15 with Rphi_new lowers n36 Rphi by Delta (all additive "
                "metrics add the new n15 metrics; Z and C_full multiply by new "
                "n15 values; D=7721*Dnew; rank12) and improves the record "
                "automatically"),
        },
        "propagation_formulas_conditional": {
            "Delta_definition": "Delta = R_phi15_baseline - R_phi15_new > 0",
            "n30": {
                "K": "blockdiag(K15_new, K15_new)",
                "rank": 10, "D": "D15_new^2",
                "R_phi": "2*R_phi15_new = baseline - 2*Delta",
                "R2_RJ_Rfull_HminusL_Ea_target": "twice factor values",
                "Z_C_full": "squares of factor values",
                "hitting": "all 7^10-1=282475248 nonzero words (direct-sum theorem)",
            },
            "n36": {
                "K": "blockdiag(K21_D7721, K15_new)",
                "rank": 12, "D": "7721*D15_new",
                "R_phi": "R_phi21_baseline + R_phi15_new = baseline - Delta",
                "R2_RJ_Rfull_HminusL_Ea_target": "add factor values",
                "Z_C_full": "multiply factor values",
                "hitting": "all 7^12-1=13841287200 nonzero words (direct-sum theorem)",
            },
            "n45_unaffected": (
                "n45 = n24 (+) n21 does not use n15; do NOT propagate any n15 "
                "change there"),
        },
        "no_new_n15_record_claimed": True,
        "checked_in_this_member": (
            "Only baseline verification, feasibility/guidance, and exact probes "
            "around the current n15 record; no strictly lower n15 candidate was "
            "found by w3, so baselines n30/n36 are unchanged."),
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
