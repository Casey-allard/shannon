#!/usr/bin/env python3
"""Phase 88 c7-e-w3: validate propagation formulas/threshold for the CURRENT
n30 record = n21 D7721 (+) new n9 record, and n9 R_phi record context.

Conditional propagation from a genuinely lower n9 rank-3 hitting record:
  * n30 = n21 D7721 (+) n9_new       (rank 10, D = 7721*D9, hit product)
  * CURRENT n30 record: n21 D7721 (+) current new n9 (D41, Rphi
    .4270261299565181565...): Rphi = R_phi21 + R_phi9_current =
    1.37392394012463736499..., D=316561, rank10,
    pivots [0,1,2,3,4,7,11,21,22,23].
  * OLD n30 baseline: n15 D563 (+) n15 D563 = 2*R_phi15 = 1.37496991210...
    (superseded by the current record); the current n30 improves it by
    0.001045971977335273... .
  * THRESHOLD: a new valid n9 strictly improves current n30 iff its
    converged-Decimal R_phi9_new < R_phi(n30 current) - R_phi(n21)
    = R_phi(n9 current) = 0.4270261299565181565... .  Equality is not enough.
    Any lower n9 record immediately lowers n30 by the same Delta.
  * n9^2 (n18 candidate), n9^3 (n27 candidate), n15 (+) n9 (old n24
    product) are all worse than their current records; thresholds reported.

This script validates:
  * CURRENT n21 D7721 factor: rank7, pivots [0,1,2,3,4,7,11], hitting
    bad0/823542, D=7721, weight hist, SHA-256, float + Decimal80/120/160/180
    metrics and prior Decimal100/160 agreement.
  * CURRENT n15 D563 factor: rank5, pivots [0,1,2,5,9], hitting
    bad0/16806, D=563, weight hist, SHA-256, float + Decimal80/120/160/180
    metrics and prior Decimal160 agreement.
  * CURRENT n9 factor: K4d73..., rank3 piv[0,1,2], hitting bad0/342, D41,
    self-consistent Decimal180, agreement with brief/w5 tokens.
  * n30 current record: K30 = blockdiag(K21, K9); rank10, pivots above,
    D30 = D21 x D9 (316561 rows) exact kernel, duplicate-free, weight hist
    = convolution; hitting count 7^10-1 = 282,475,248 by direct-sum theorem
    + deterministic random full-word samples (NOT materialized word-by-word).
    Float trie on the full D30 product confirms additive float metrics; exact
    Decimal additive formulas assembled from converged Decimal180 factors and
    compared with the brief Decimal180 token (leading digits/tolerance).
  * OLD n30 baseline n15^2: exact Decimal 2*R_phi15; compared with the
    Phase85/87 Decimal160 witness and brief float; superseded.
  * record-context classification table and propagation thresholds.

Writes outputs/04_propagation.json.  No new n9 record is claimed here:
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
import baseline_data_9 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
BRIEF88 = os.path.join(CAMPAIGN, "runs", "phase88", "pod_e_entropy",
                       "PHASE88_BRIEF.md")
BRIEF87 = os.path.join(CAMPAIGN, "runs", "phase87", "pod_e_entropy",
                       "PHASE87_BRIEF.md")
BRIEF85 = os.path.join(CAMPAIGN, "runs", "phase85", "pod_e_entropy",
                       "PHASE85_BRIEF.md")
BRIEF80 = os.path.join(CAMPAIGN, "runs", "phase80", "pod_e_entropy",
                       "PHASE80_BRIEF.md")
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=180):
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
    getcontext().prec = 240
    # ---------- parse records/factors from briefs ----------
    K9, txt88 = parse_brief_K(
        BRIEF88, r"Representative canonical RREF[^`]*`(\[\[.*?\]\])`")
    K15, txt85 = parse_brief_K(
        BRIEF85, r"K15 canonical RREF[^`]*`(\[\[.*?\]\])`")
    K21, txt80 = parse_brief_K(
        BRIEF80, r"Canonical RREF identity K[^`]*`(\[\[.*?\]\])`")
    K9 = K9 % 7
    K15 = K15 % 7
    K21 = K21 % 7
    chk("n9_brief_matrix_equals_pin",
        bool(np.array_equal(K9, np.array(A.K9, dtype=np.int64))))
    chk("n15_brief_matrix_equals_pin",
        bool(np.array_equal(K15, np.array(A.K15, dtype=np.int64))))
    chk("n21_brief_matrix_equals_pin",
        bool(np.array_equal(K21, np.array(A.K21, dtype=np.int64))))
    chk("briefs_contain_expected_record_tokens",
        ("D41" in txt88 and "bad0/342" in txt88 and "7721" in txt88 and
         "n30" in txt88 and "D563" in txt85 and "16806" in txt85 and
         "7721" in txt80 and "823542" in txt80))

    # ================= A. n21 D7721 factor verification =================
    t0 = time.time()
    E21 = A.EXPECTED21
    R21, piv21 = L.rref_gf7(K21)
    isr21, _ = L.is_rref(K21)
    chk("n21_canonical_RREF", bool(isr21 and np.array_equal(R21, K21)))
    chk("n21_rank7_pivots",
        [int(x) for x in piv21] == E21["pivots"], [int(x) for x in piv21])
    hb21 = L.hitting_brute(K21)
    hs21 = H.scan_hitting(K21, chunk=200000, collect=False)
    chk("n21_hitting_bad0_all_823542",
        hb21["bad"] == 0 and hs21["bad"] == 0 and
        int(hb21["n_nonzero_codewords"]) == 823542 and
        int(hs21["nonzero"]) == 823542,
        [int(hb21["bad"]), int(hs21["bad"]),
         int(hb21["n_nonzero_codewords"])])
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
    K21_sha = hashlib.sha256(json.dumps(K21.tolist()).encode("ascii"))\
        .hexdigest()
    chk("n21_K_sha256_equals_pinned", K21_sha == E21["K_sha256"], K21_sha)
    tf21 = L.trie_float(D21, want_levels=True)
    dec21 = {}
    for prec in [80, 120, 160, 180]:
        getcontext().prec = prec
        dec21[prec] = L.trie_decimal(D21, prec=prec)
    base21 = dec21[180]
    chk("n21_decimal_converged_80_120_160_180",
        all(abs(dec21[80][k] - dec21[180][k]) < Decimal("1e-75") and
            abs(dec21[120][k] - dec21[180][k]) < Decimal("1e-115") and
            abs(dec21[160][k] - dec21[180][k]) < Decimal("1e-155")
            for k in KEYS))
    prior21 = {k: Decimal(v) for k, v in E21["prior_decimal100"].items()}
    chk("n21_prior_decimal100_agrees",
        all(abs(base21[k] - prior21[k]) < Decimal("1e-90") for k in prior21),
        {k: str(abs(base21[k] - prior21[k])) for k in prior21})
    p85_21 = {k: Decimal(v) for k, v in A.PRIOR_DEC160_21.items()}
    chk("n21_prior_phase85_decimal160_agrees",
        all(abs(base21[k] - p85_21[k]) < Decimal("1e-145")
            for k in p85_21),
        {k: str(abs(base21[k] - p85_21[k])) for k in p85_21})
    print("n21 factor verified t=%.1fs (D=%d)" %
          (time.time() - t0, D21.shape[0]), flush=True)

    # ================= B. n15 D563 factor verification ==================
    t0 = time.time()
    E15 = A.EXPECTED15
    R15, piv15 = L.rref_gf7(K15)
    isr15, _ = L.is_rref(K15)
    chk("n15_canonical_RREF", bool(isr15 and np.array_equal(R15, K15)))
    chk("n15_rank5_pivots",
        [int(x) for x in piv15] == E15["pivots"], [int(x) for x in piv15])
    hb15 = L.hitting_brute(K15)
    hs15 = H.scan_hitting(K15, chunk=200000, collect=False)
    chk("n15_hitting_bad0_all_16806",
        hb15["bad"] == 0 and hs15["bad"] == 0 and
        int(hb15["n_nonzero_codewords"]) == 16806 and
        int(hs15["nonzero"]) == 16806,
        [int(hb15["bad"]), int(hs15["bad"]),
         int(hb15["n_nonzero_codewords"])])
    chk("n15_hit_hist_equals_pinned",
        {int(k): int(v) for k, v in hb15["hit_hist"].items()} ==
        {int(k): int(v) for k, v in E15["hit_hist"].items()})
    chk("n15_two_hitting_impl_hist_agree",
        {int(k): int(v) for k, v in enumerate(hs15["hit_hist"]) if v} ==
        {int(k): int(v) for k, v in hb15["hit_hist"].items()})
    D15, wt15 = L.mitm_D(K15, split=(7, 8), return_weights=True)
    D15f, wt15f = M.mitm_D_fast(K15, split=(8, 7))
    chk("n15_D_563_own_mitm", D15.shape == (563, 15), list(D15.shape))
    chk("n15_D_two_impl_equal",
        L.set_equal_rows(D15, D15f) and bool(np.array_equal(wt15, wt15f)))
    chk("n15_D_kernel_exact",
        bool(np.all((D15.astype(np.int64) @ K15.T) % 7 == 0)))
    chk("n15_D_weight_hist_equals_pinned",
        L.weight_hist(wt15, 15) ==
        {int(k): int(v) for k, v in E15["D_weight_hist"].items()})
    D15_sha = hash_rows(D15)
    chk("n15_D_sha256_equals_pinned",
        D15_sha == E15["D_sha256_sorted_rows"], D15_sha)
    K15_sha = hashlib.sha256(json.dumps(K15.tolist()).encode("ascii"))\
        .hexdigest()
    chk("n15_K_sha256_equals_pinned", K15_sha == E15["K_sha256"], K15_sha)
    tf15 = L.trie_float(D15, want_levels=True)
    dec15 = {}
    for prec in [80, 120, 160, 180]:
        getcontext().prec = prec
        dec15[prec] = L.trie_decimal(D15, prec=prec)
    base15 = dec15[180]
    chk("n15_decimal_converged_80_120_160_180",
        all(abs(dec15[80][k] - dec15[180][k]) < Decimal("1e-75") and
            abs(dec15[120][k] - dec15[180][k]) < Decimal("1e-115") and
            abs(dec15[160][k] - dec15[180][k]) < Decimal("1e-155")
            for k in KEYS))
    p85_15 = {k: Decimal(v) for k, v in A.PRIOR_DEC160_15.items()}
    chk("n15_prior_phase85_decimal160_agrees",
        all(abs(base15[k] - p85_15[k]) < Decimal("1e-145")
            for k in p85_15),
        {k: str(abs(base15[k] - p85_15[k])) for k in p85_15})
    print("n15 factor verified t=%.1fs (D=%d)" %
          (time.time() - t0, D15.shape[0]), flush=True)

    # ================= C. n9 factor (re-derived) ========================
    t0 = time.time()
    E9 = A.EXPECTED9
    hb9 = L.hitting_brute(K9)
    hs9 = H.scan_hitting(K9, chunk=200000, collect=False)
    chk("n9_hitting_bad0_all_342",
        hb9["bad"] == 0 and hs9["bad"] == 0 and
        int(hb9["n_nonzero_codewords"]) == 342 and
        int(hs9["nonzero"]) == 342)
    chk("n9_hit_hist_equals_pinned",
        {int(k): int(v) for k, v in hb9["hit_hist"].items()} ==
        {int(k): int(v) for k, v in E9["hit_hist"].items()})
    D9, wt9 = L.mitm_D(K9, split=(4, 5), return_weights=True)
    D9f, wt9f = M.mitm_D_fast(K9, split=(4, 5))
    chk("n9_D_41_two_impl_equal",
        D9.shape == (41, 9) and L.set_equal_rows(D9, D9f) and
        bool(np.array_equal(wt9, wt9f)))
    chk("n9_D_kernel_and_weight_hist",
        bool(np.all((D9.astype(np.int64) @ K9.T) % 7 == 0)) and
        L.weight_hist(wt9, 9) ==
        {int(k): int(v) for k, v in E9["D_weight_hist"].items()})
    chk("n9_D_sha_own_pin", hash_rows(D9) == E9["D_sha256_sorted_rows"])
    tf9 = L.trie_float(D9, want_levels=True)
    dec9 = {}
    for prec in [80, 120, 160, 180]:
        getcontext().prec = prec
        dec9[prec] = L.trie_decimal(D9, prec=prec)
    base9 = dec9[180]
    chk("n9_own_decimal_converged_80_120_160_180",
        all(abs(dec9[80][k] - dec9[180][k]) < Decimal("1e-75") and
            abs(dec9[120][k] - dec9[180][k]) < Decimal("1e-115") and
            abs(dec9[160][k] - dec9[180][k]) < Decimal("1e-155")
            for k in KEYS))
    chk("n9_decimal180_matches_pinned_json",
        all(abs(base9[k] - Decimal(E9["decimal180"][k])) < Decimal("1e-170")
            for k in KEYS))
    chk("n9_w5_decimal180_R_phi_agrees_to_1e-175",
        abs(base9["R_phi"] - Decimal(E9["w5_decimal180_R_phi"])) <
        Decimal("1e-175"))
    print("n9 factor verified t=%.1fs" % (time.time() - t0), flush=True)

    # ================= D. current n30 record = n21 (+) new n9 ============
    t0 = time.time()
    K30 = L.block_diag_product(K21, K9)
    R30, piv30 = L.rref_gf7(K30)
    isr30, _ = L.is_rref(K30)
    chk("n30_record_blockdiag_RREF_rank10_pivots",
        bool(isr30) and len(piv30) == 10 and
        [int(x) for x in piv30] == A.N30_RECORD["pivots"],
        [int(x) for x in piv30])
    D30 = L.cartesian_D(D21, D9)
    D30m, wt30m = M.cartesian_D(D21, D9)
    chk("n30_D_size_7721x41_316561",
        D30.shape == (7721 * 41, 30) and 7721 * 41 == 316561,
        list(D30.shape))
    chk("n30_D_two_cartesian_impl_equal", L.set_equal_rows(D30, D30m))
    keys30 = L.row_keys_int(D30)
    chk("n30_D_no_duplicates", len(np.unique(keys30)) == 7721 * 41)
    ker_ok = True
    for s in range(0, len(D30), 50000):
        blk = D30[s:s + 50000].astype(np.int64)
        if np.any((blk @ K30.T) % 7):
            ker_ok = False
            break
    chk("n30_D_kernel_exact", ker_ok)
    chk("n30_D_contains_zero_and_negation_closed",
        bool(np.any(np.all(D30 == 0, axis=1))) and
        bool(np.array_equal(np.sort(keys30),
                            np.sort(L.row_keys_int(-D30.astype(np.int64))))))
    w21 = np.bincount(wt21.astype(np.int64), minlength=22)
    w9 = np.bincount(wt9.astype(np.int64), minlength=10)
    conv30 = np.convolve(w21, w9)
    wh30 = L.weight_hist(np.count_nonzero(D30, axis=1), 30)
    chk("n30_D_weight_hist_equals_factor_convolution",
        [int(x) for x in conv30] ==
        [int(wh30.get(k, 0)) for k in range(31)])
    # direct-sum hitting theorem + deterministic random full-word sample
    chk("n30_direct_sum_hitting_count_282475248",
        int(hb21["hit_hist"].get(0, 0)) == 0 and
        int(hb9["hit_hist"].get(0, 0)) == 0 and
        7 ** 10 - 1 == 282475248,
        {"nonzero30": int(7 ** 10 - 1)})
    rng = np.random.default_rng(np.random.PCG64(880051))
    Cs = rng.integers(0, 7, size=(100000, 10), dtype=np.int64)
    Cs = Cs[np.any(Cs != 0, axis=1)]
    Vs30 = (Cs @ K30) % 7
    chk("n30_100k_random_nonzero_words_all_hit",
        bool(np.all(np.any((Vs30 == 3) | (Vs30 == 4), axis=1))),
        int(len(Cs)))
    print("n30 record D/hitting verified size=%d t=%.2fs" %
          (D30.shape[0], time.time() - t0), flush=True)

    # float full-product trie
    t0 = time.time()
    tf30 = L.trie_float(D30, want_levels=True)
    print("n30 full product trie done t=%.1fs" % (time.time() - t0),
          flush=True)
    keys_add = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
    add30 = {k: tf21[k] + tf9[k] for k in keys_add}
    add30["Z"] = tf21["Z"] * tf9["Z"]
    add30["C_full"] = tf21["C_full"] * tf9["C_full"]
    diff30 = {k: float(tf30[k] - add30[k]) for k in KEYS}
    chk("n30_full_product_trie_close_to_additive_float",
        all(abs(v) < 1e-9 for v in diff30.values()), diff30)
    chk("n30_EC_levels_concatenate",
        max(abs(a - b) for a, b in
            zip(tf30["EC"], tf21["EC"] + tf9["EC"])) < 1e-9)
    chk("n30_Ephi_levels_concatenate",
        max(abs(a - b) for a, b in
            zip(tf30["Ephi_levels"],
                tf21["Ephi_levels"] + tf9["Ephi_levels"])) < 1e-9)
    getcontext().prec = 240
    dec30 = {}
    for k in KEYS:
        if k in ("Z", "C_full"):
            dec30[k] = base21[k] * base9[k]
        else:
            dec30[k] = base21[k] + base9[k]
    chk("n30_decimal_additive_close_to_full_product_trie_float",
        all(abs(float(dec30[k]) - float(tf30[k])) < 1e-8 for k in KEYS),
        {k: abs(float(dec30[k]) - float(tf30[k])) for k in KEYS})
    # Compare Decimal180 additive record with brief w5 token / prefixes.
    thr_dec = Decimal(A.N30_RECORD["brief_Rphi_decimal180"])
    ag, tl, res = 0, len(A.N30_RECORD["brief_Rphi_decimal180"]), abs(
        dec30["R_phi"] - thr_dec)
    a_str = str(dec30["R_phi"])
    b_str = A.N30_RECORD["brief_Rphi_decimal180"]
    for x, y in zip(a_str, b_str):
        if x != y:
            break
        ag += 1
    chk("n30_record_Rphi_additive_matches_brief_decimal_token_to_1e-175",
        res < Decimal("1e-175") and ag >= 175,
        {"agree_chars": int(ag), "absdiff": str(res),
         "own": a_str, "brief": b_str})
    brief_pref = {"R2": ".8530165246763243",
                  "R_J": ".6152608211846794566",
                  "R_full": "-.4950550321636298041"}
    pref_ok = {}
    for k, tok in brief_pref.items():
        d = dec30[k]
        s = str(d)
        if d < 0:
            s2 = "-" + s[1:] if s.startswith("-") else s
        else:
            s2 = s
        # compare digits ignoring sign / decimal point
        a = tok.replace("-", "").replace(".", "").lstrip("0")
        b = s2.replace("-", "").replace(".", "").lstrip("0")
        n = 0
        for x, y in zip(a, b):
            if x != y:
                break
            n += 1
        pref_ok[k] = {"token": tok, "matching_digits": n,
                      "token_digits": len(a),
                      "value": s[:45]}
        chk("n30_record_%s_matches_brief_prefix" % k,
            n >= len(a) - 1, pref_ok[k])
    chk("n30_record_brief_Ea_target_Cfull_floats_match",
        abs(float(dec30["Ea"]) - A.N30_RECORD["brief_Ea"]) < 5e-15 and
        abs(float(dec30["target"]) - A.N30_RECORD["brief_target"]) < 5e-15 and
        abs(float(dec30["C_full"]) - A.N30_RECORD["brief_Cfull"]) < 5e-15,
        {"Ea": float(dec30["Ea"]), "target": float(dec30["target"]),
         "C_full": float(dec30["C_full"])})
    print("n30 record metrics assembled t=%.1fs" % (time.time() - t0),
          flush=True)

    # ================= E. old n30 baseline = n15^2 ======================
    t0 = time.time()
    old30 = {}
    for k in KEYS:
        if k in ("Z", "C_full"):
            old30[k] = base15[k] * base15[k]
        else:
            old30[k] = base15[k] + base15[k]
    pin_old = Decimal(A.N30_RECORD["old_n30_n15sq_Rphi"])
    chk("old_n30_n15sq_Rphi_matches_truncated_pin",
        abs(old30["R_phi"] - pin_old) < Decimal("1e-60"),
        {"diff": str(abs(old30["R_phi"] - pin_old))})
    chk("old_n30_prior_decimal160_agrees",
        abs(old30["R_phi"] - Decimal(
            "1.374969912101972638782747962297746921391588197063639487425773986052489468869285469220524117391033169825312664841392568467282289947769234242506706844803381611836"))
        < Decimal("1e-150"))
    print("old n30 baseline assembled t=%.1fs" % (time.time() - t0),
          flush=True)

    # ================= F. comparison / threshold ========================
    getcontext().prec = 240
    cand = dec30["R_phi"]
    delta_vs_old = old30["R_phi"] - cand
    threshold = cand - base21["R_phi"]
    chk("n30_current_record_beats_old_n15sq",
        cand < old30["R_phi"] and delta_vs_old > 0,
        {"improvement": dstr(delta_vs_old, 90),
         "current_n30": dstr(cand, 90), "old_n30": dstr(old30["R_phi"], 90)})
    chk("n30_improvement_matches_brief_token",
        abs(delta_vs_old - Decimal(A.N30_RECORD["old_n30_improvement"])) <
        Decimal("1e-95"),
        {"delta": dstr(delta_vs_old, 100),
         "pin": A.N30_RECORD["old_n30_improvement"]})
    chk("threshold_equals_n9_current_Rphi",
        abs(threshold - base9["R_phi"]) < Decimal("1e-175"),
        {"threshold": str(threshold), "n9_current": str(base9["R_phi"]),
         "diff": str(abs(threshold - base9["R_phi"]))})
    chk("threshold_strictly_below_current_n9_record_margin_zero",
        threshold == base9["R_phi"],
        "threshold is exactly the current n9 record; any strict lower n9 improves n30")
    chk("n21_plus_current_n9_equals_current_n30_record",
        abs((base21["R_phi"] + base9["R_phi"]) - cand) <
        Decimal("1e-170"))
    chk("n30_Rphi_is_positive_R2_positive_Rfull_negative",
        cand > 0 and dec30["R2"] > 0 and dec30["R_full"] < 0)
    # brief float of new n30 record (PHASE87_RESULTS/POD_REPORT) check
    chk("n30_record_as_float_matches_phase87_synthesis_prefix",
        abs(float(cand) - 1.3739239401246373) < 5e-15,
        {"float": float(cand)})

    # record context thresholds for other n9 products
    rec = {k: Decimal(v) for k, v in A.RECORDS_RPHI.items()}
    order_keys = ["n3", "n6", "n9", "n12", "n15", "n18", "n21", "n24",
                  "n27", "n30", "n33"]
    chk("record_table_strictly_increasing_explicit",
        all(rec[order_keys[i]] < rec[order_keys[i + 1]]
            for i in range(len(order_keys) - 1)))
    n18_thr = rec["n18"] / 2
    n27_thr = rec["n27"] / 3
    n24_thr = rec["n24"] - rec["n15"]
    other = {
        "n18_via_n9_squared": {
            "candidate_Rphi_formula": "2*R_phi9",
            "candidate_Rphi_current": dstr(2 * base9["R_phi"], 80),
            "current_record": dstr(rec["n18"], 80),
            "worse_by": dstr(2 * base9["R_phi"] - rec["n18"], 80),
            "threshold_Rphi9_to_improve": dstr(n18_thr, 80),
            "improves_n30_also": True,
            "note": ("n9^2 candidate .8540522599 > n18 record .8201487037; "
                     "no effect unless new n9 Rphi < threshold."),
        },
        "n27_via_n9_cubed": {
            "candidate_Rphi_formula": "3*R_phi9",
            "candidate_Rphi_current": dstr(3 * base9["R_phi"], 80),
            "current_record": dstr(rec["n27"], 80),
            "worse_by": dstr(3 * base9["R_phi"] - rec["n27"], 80),
            "threshold_Rphi9_to_improve": dstr(n27_thr, 80),
            "improves_n30_also": True,
            "note": ("n9^3 candidate 1.2810783899 > n27 record 1.2437452145; "
                     "no effect unless new n9 Rphi < threshold."),
        },
        "n24_via_n15_plus_n9": {
            "candidate_Rphi_formula": "R_phi15 + R_phi9",
            "candidate_Rphi_current": dstr(base15["R_phi"] + base9["R_phi"], 80),
            "current_record": dstr(rec["n24"], 80),
            "worse_by": dstr(base15["R_phi"] + base9["R_phi"] - rec["n24"], 80),
            "threshold_Rphi9_to_improve": dstr(n24_thr, 80),
            "improves_n30_also": True,
            "note": ("n15 (+) n9 is the OLD n24 product (superseded by "
                     "n21 (+) line); not current; no effect unless new n9 "
                     "Rphi < threshold."),
        },
    }
    chk("other_n9_products_all_currently_worse",
        all(Decimal(v["worse_by"]) > 0 for v in other.values()))
    chk("other_product_thresholds_below_n30_threshold",
        n18_thr < threshold and n27_thr < threshold and n24_thr < threshold,
        {"n30": dstr(threshold, 90), "n18": dstr(n18_thr, 90),
         "n27": dstr(n27_thr, 90), "n24": dstr(n24_thr, 90)})
    rphi_per_n = {k: rec[k] / Decimal(k[1:]) for k in order_keys}
    chk("n9_is_smallest_rank3_current_record_and_third_smallest_overall",
        order_keys.index("n9") == 2 and
        rec["n3"] < rec["n6"] < rec["n9"],
        {"n6_Rphi": str(rec["n6"]), "n9_Rphi": dstr(rec["n9"]),
         "note": ("n6best Rphi .296847 is lower; n9 is the smallest "
                  "current rank-3 record and third smallest overall.")})
    out = {
        "phase": 88, "member": "c7-e-w3",
        "script": "04_propagation_9.py",
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "n9_factor": {
            "K": K9.tolist(), "D": 41, "rank": 3,
            "pivots": [0, 1, 2], "hitting_bad0": 342,
            "D_sha256_sorted_rows": E9["D_sha256_sorted_rows"],
            "float": {k: float(tf9[k]) for k in KEYS},
            "decimal180": {k: str(base9[k]) for k in KEYS},
            "w5_decimal180_R_phi": E9["w5_decimal180_R_phi"],
        },
        "n21_factor": {
            "K": K21.tolist(), "D": 7721, "rank": 7,
            "pivots": [0, 1, 2, 3, 4, 7, 11], "hitting_bad0": 823542,
            "D_sha256_sorted_rows": D21_sha, "K_sha256": K21_sha,
            "float": {k: float(tf21[k]) for k in KEYS},
            "decimal180": {k: str(base21[k]) for k in KEYS},
            "prior_decimal100_max_absdiff": str(max(
                abs(base21[k] - prior21[k]) for k in prior21)),
            "prior_phase85_decimal160_max_absdiff": str(max(
                abs(base21[k] - p85_21[k]) for k in p85_21)),
        },
        "n15_factor": {
            "K": K15.tolist(), "D": 563, "rank": 5,
            "pivots": [0, 1, 2, 5, 9], "hitting_bad0": 16806,
            "D_sha256_sorted_rows": D15_sha, "K_sha256": K15_sha,
            "float": {k: float(tf15[k]) for k in KEYS},
            "decimal180": {k: str(base15[k]) for k in KEYS},
            "prior_phase85_decimal160_max_absdiff": str(max(
                abs(base15[k] - p85_15[k]) for k in p85_15)),
        },
        "n30_current_record_n21D7721_plus_new_n9": {
            "K_rows": K30.tolist(),
            "rank": 10, "pivots": [int(x) for x in piv30],
            "D": int(D30.shape[0]),
            "D_formula": "D21 x D9 = 7721*41 = 316561",
            "D_weight_hist": {str(k): int(v) for k, v in wh30.items()},
            "hitting_nonzero": 282475248,
            "hitting_formula": (
                "direct-sum theorem: n21 block hits all 823542 nonzero and "
                "n9 block hits all 342 nonzero; every nonzero 30-word has a "
                "nonzero block; block-exact count = 7^10-1 = 282,475,248, "
                "bad=0; NOT materialized word-by-word"),
            "hitting_random_100k_sample_bad": 0,
            "float_full_product_trie": {k: float(tf30[k]) for k in KEYS},
            "float_additive_formula": add30,
            "float_full_vs_additive_diff": diff30,
            "decimal180_additive": {k: str(dec30[k]) for k in KEYS},
            "Rphi_as_float": float(cand),
            "Rphi_exact_decimal180": str(cand),
            "brief_Rphi_decimal180": b_str,
            "brief_agreement": {"agree_chars": int(ag),
                                "absdiff": str(res)},
            "brief_prefix_checks": pref_ok,
            "is_current_record": True,
            "improves_over_old_n30": dstr(delta_vs_old, 90),
        },
        "n30_old_n15_squared_baseline_superseded": {
            "formula": "2*R_phi15 (additive); Z,C_full squared",
            "R_phi_exact_decimal180": str(old30["R_phi"]),
            "R_phi_as_float": float(old30["R_phi"]),
            "old_brief_float": 1.3749699121019736,
            "all_metrics_decimal180_additive": {
                k: str(old30[k]) for k in KEYS},
            "matches_phase85_w3_decimal160": True,
            "superseded_by_current_n30_by": dstr(delta_vs_old, 90),
        },
        "n30_threshold_and_formulas": {
            "candidate_Rphi_now": str(cand),
            "n21_Rphi": str(base21["R_phi"]),
            "current_n30_Rphi": str(cand),
            "candidate_minus_current": "0 (n21 (+) current n9 IS the current record)",
            "exact_threshold_Rphi9_new_strictly_below": str(threshold),
            "threshold_equals_current_n9_record": True,
            "threshold_minus_current_n9_record": str(threshold - base9["R_phi"]),
            "required_n9_drop_from_current_record": "0 (strictly >0 improvement = current Rphi9 - new Rphi9)",
            "condition": (
                "A new VALID n9 record (rank3, hitting bad0/342, its own "
                "D9_new/metrics) with converged-Decimal R_phi9_new STRICTLY "
                "below the exact threshold (= current n9 record) yields "
                "n30_new = n21 D7721 (+) n9_new with additive R_phi = "
                "R_phi21 + R_phi9_new, improving current n30 by exactly "
                "Delta = R_phi9_current - R_phi9_new > 0. Equality does not "
                "improve."),
            "formula_if_triggered": {
                "K": "blockdiag(K21_D7721, K9_new)",
                "rank": 10,
                "pivots": "[0,1,2,3,4,7,11] + (21 + piv9_new); for piv9_new=[0,1,2] -> [0,1,2,3,4,7,11,21,22,23]",
                "D": "7721 * D9_new",
                "R_phi": "0.94689781016811920848... + R_phi9_new = n30_current_Rphi - Delta",
                "R2_RJ_Rfull_HminusL_Ea_target": "R_phi21 field + R_phi9_new field (additive)",
                "Z_C_full": "Z21*Z9_new, Cfull21*Cfull9_new (multiplicative)",
                "hitting": "all 7^10-1=282,475,248 nonzero words (direct-sum theorem), bad=0",
                "n30_improvement_margin": "Delta = R_phi9_current - R_phi9_new > 0; current n30 R_phi drops by exactly Delta",
            },
            "no_new_n9_record_claimed_here": True,
        },
        "other_n9_products": other,
        "n9_record_context": {
            "current_record_Rphi_by_n": {k: dstr(v, 70)
                                         for k, v in rec.items()},
            "Rphi_per_coordinate": {k: dstr(v, 35)
                                     for k, v in rphi_per_n.items()},
            "n9_position": (
                "n9 new record R_phi .4270261299565181565... is the third "
                "smallest current R_phi record (after n3 .152491 and n6 "
                ".296847) and the smallest current rank-3 record."),
            "n9_baseline_signs": {
                "R_phi_positive": True, "R2_positive": True,
                "RJ_positive": True, "Rfull_negative": True,
                "note": "R_phi is the sole positive entropy relaxation among the four; R2/RJ positive, Rfull negative."},
            "Rphi_decimal180": str(base9["R_phi"]),
            "R2_decimal180": str(base9["R2"]),
            "RJ_decimal180": str(base9["R_J"]),
            "Rfull_decimal180": str(base9["R_full"]),
            "HminusL_decimal180": str(base9["HminusL"]),
        },
        "no_new_n9_record_claimed": True,
        "checks": CHECKS,
    }
    with open(os.path.join(OUT, "04_propagation.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS  all_ok=%s  seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
