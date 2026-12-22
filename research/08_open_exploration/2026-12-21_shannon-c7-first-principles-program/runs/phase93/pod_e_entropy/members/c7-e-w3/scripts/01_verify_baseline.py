#!/usr/bin/env python3
"""Phase 93 c7-e-w3: independent verification of CURRENT n27 baseline
K27 = blockdiag(K18 D2069, K_ORDER D47), rank 9, pivots
[0,1,2,3,5,9,18,20,22], D=97243, hitting all 7^9-1=40,353,606 nonzero
codewords (bad 0), exact Decimal R_phi/R2/R_J/R_full etc.

Independent path: own_lib/hit_lib/mitm_lib (this member's Phase67-90 lineage),
no peer Phase91 code imported.  Writes outputs/01_verify_baseline.json.
All checks must pass.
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
import baseline_data_93 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(
    HERE, "..", "..", "..", "PHASE93_BRIEF.md"))
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]
ADD_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
MUL_KEYS = ["Z", "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def hash_rows(D):
    D = np.asarray(D, dtype=np.int64)
    o = np.argsort(L.row_keys_int(D), kind="stable")
    text = "\n".join(" ".join(str(int(x)) for x in row) for row in D[o])
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def digest_lex(D):
    Ac = np.ascontiguousarray(np.asarray(D, dtype=np.int8))
    vv = Ac.view(np.dtype((np.void, Ac.dtype.itemsize * Ac.shape[1]))).ravel()
    v = Ac[np.argsort(vv, kind="stable")]
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(v).tobytes())
    h.update(str(v.shape).encode())
    return h.hexdigest()


def parse_brief_k27():
    with open(BRIEF, "r", encoding="utf-8") as fh:
        txt = fh.read()
    # Phase 93 brief format: K18=[[...]] and KORDER=[[...]] on one line each.
    m = re.search(r"K18=(\[\[.*?\]\])", txt, re.S)
    assert m is not None, "K18 not found in brief"
    K18b = json.loads(m.group(1))
    m9 = re.search(r"KORDER=(\[\[.*?\]\])", txt, re.S)
    assert m9 is not None, "KORDER not found in brief"
    K9b = json.loads(m9.group(1))
    K27b = [list(r) + [0] * 9 for r in K18b] + [[0] * 18 + r for r in K9b]
    return np.array(K27b, dtype=np.int64), np.array(K18b, dtype=np.int64), \
        np.array(K9b, dtype=np.int64), txt


def parse_brief_tokens(txt):
    """Extract the printed Decimal tokens from the Phase93 brief."""
    out = {}
    pats = {
        "R_phi": r"Rphi \*\*([0-9.]+)\*\*",
        "R2": r"R2 ([0-9.]+)>",
        "R_J": r"RJ ([0-9.]+)",
        "R_full": r"Rfull ([-\u2212][0-9.]+)",
        "Ea": r"Ea([0-9.]+)",
        "target": r"target([0-9.]+)",
        "C_full": r"Cfull ([0-9.]+)",
        "Z": r"Z([0-9.]+)",
        "HminusL": r"HminusL([0-9.]+)",
    }
    for k, p in pats.items():
        m = re.search(p, txt)
        if m:
            v = m.group(1).replace("\u2212", "-")
            if v.startswith("."):
                v = "0" + v
            elif v.startswith("-."):
                v = "-0." + v[2:]
            out[k] = v
    return out


def decimal_full(D, precs, label):
    """Fresh Decimal trie metrics at several precisions."""
    dec = {}
    for prec in precs:
        t0 = time.time()
        dec[prec] = L.trie_decimal(D, prec=prec)
        print("  %s Decimal prec=%d %.2fs Rphi=%s" %
              (label, prec, time.time() - t0, str(dec[prec]["R_phi"])[:40]),
              flush=True)
    return dec


def additive_dec(d1, d2):
    out = {}
    getcontext().prec = 260
    for k in ADD_KEYS:
        out[k] = d1[k] + d2[k]
    for k in MUL_KEYS:
        out[k] = d1[k] * d2[k]
    return out


def main():
    t_all = time.time()
    getcontext().prec = 260
    K27 = A.K27.astype(np.int64)
    K18 = np.array(A.K18, dtype=np.int64)
    K9 = np.array(A.K_ORDER, dtype=np.int64)
    r, n = K27.shape

    # ---------------- brief parse / pin cross-checks --------------------
    K27b, K18b, K9b, txt = parse_brief_k27()
    chk("brief_K18_equals_pin", bool(np.array_equal(K18b, K18)))
    chk("brief_KORDER_equals_pin", bool(np.array_equal(K9b, K9)))
    chk("brief_K27_blockdiag_equals_pin", bool(np.array_equal(K27b, K27)))
    chk("K27_is_blockdiag_K18_KORDER",
        bool(np.array_equal(K27, A.blockdiag(K18, K9))))
    chk("brief_mentions_rank9_D97243_hit40353606",
        "rank9" in txt.replace(" ", "") and "D97243" in txt and
        "40353606" in txt and "bad0" in txt.replace(" ", ""))
    Ksha = hashlib.sha256(
        "\n".join(",".join(map(str, row)) for row in K27.tolist()).encode()
    ).hexdigest()

    # ---------------- RREF / rank / pivots / nullspace ----------------
    R, piv = L.rref_gf7(K27)
    isr, piv2 = L.is_rref(K27)
    chk("K27_is_canonical_RREF", bool(isr and np.array_equal(R, K27)))
    chk("K27_rank9_pivots_pin",
        len(piv) == 9 and [int(x) for x in piv] == A.PIV27,
        [int(x) for x in piv])
    chk("K18_rank6_piv019_and_K9_rank3_piv024",
        L.rref_gf7(K18)[1] == [0, 1, 2, 3, 5, 9] and
        L.rref_gf7(K9)[1] == [0, 2, 4])
    nB, _, _, free = L.nullspace_gf7(K27, n)
    chk("K27_nullspace_dim18_free_cols",
        nB.shape == (18, 27) and len(free) == 18 and
        bool(np.all((nB @ K27.T) % 7 == 0)),
        [int(x) for x in free])
    chk("K27_rows_span_dim9", int(L.rank_gf7(K27)) == 9)

    # ---------------- hitting: factors + full 40.35M scan ------------
    hit9 = H.scan_hitting(K9, chunk=200000, collect=False)
    hit18 = H.scan_hitting(K18, chunk=200000, collect=False)
    chk("n9_factor_hitting_bad0_342",
        hit9["bad"] == 0 and int(hit9["nonzero"]) == 342)
    chk("n18_factor_hitting_bad0_117648",
        hit18["bad"] == 0 and int(hit18["nonzero"]) == 117648)
    t0 = time.time()
    hit27 = H.scan_hitting(K27, chunk=500000, collect=False)
    t_scan = time.time() - t0
    print("  full n27 hitting scan %.2fs nonzero=%d bad=%d" %
          (t_scan, hit27["nonzero"], hit27["bad"]), flush=True)
    chk("n27_full_hitting_bad0_all_40353606",
        hit27["bad"] == 0 and int(hit27["nonzero"]) == A.NONZERO27 and
        int(hit27["hit_min"]) == 1 and int(hit27["hit_max"]) == 18,
        {"bad": hit27["bad"], "nonzero": int(hit27["nonzero"]),
         "hit_min": int(hit27["hit_min"]),
         "hit_max": int(hit27["hit_max"]), "seconds": round(t_scan, 2)})
    # direct-sum prediction: hit histogram = factor hist convolution
    h9 = np.concatenate([[1], hit9["hit_hist"][1:]]).astype(object)
    h18 = np.concatenate([[1], hit18["hit_hist"][1:]]).astype(object)
    pred = np.convolve(h9, h18)
    got = hit27["hit_hist"]
    chk("n27_hit_hist_equals_factor_convolution_plus_zero_word",
        len(got) == len(pred) and int(got[0]) == 0 and int(pred[0]) == 1 and
        all(int(got[k]) == int(pred[k]) for k in range(1, len(pred))) and
        int(sum(got[1:])) == 7 ** 9 - 1 and int(sum(pred)) == 7 ** 9,
        {"len_got": len(got), "len_pred": len(pred),
         "got0": int(got[0]), "pred0": int(pred[0])})
    # single-hit words of n27 are exactly the single-hit words of one factor
    # with zero coefficient vector on the other factor.
    chk("n27_hit_min1_from_factor_single_hit_words",
        int(hit27["hit_min"]) == 1 and int(hit18["hit_min"]) == 1 and
        int(hit9["hit_min"]) == 1 and
        int(got[1]) == int(h18[1]) + int(h9[1]))

    # ---------------- D via factor MITM + Cartesian product -----------
    D18, wt18 = L.mitm_D(K18, split=(9, 9), return_weights=True)
    D9, wt9 = L.mitm_D(K9, split=(4, 5), return_weights=True)
    chk("D18_2069_kernel_whist",
        D18.shape == (2069, 18) and
        bool(np.all((D18.astype(np.int64) @ K18.T) % 7 == 0)) and
        L.weight_hist(wt18, 18) == {
            0: 1, 3: 2, 4: 4, 5: 12, 6: 16, 7: 38, 8: 68, 9: 100,
            10: 152, 11: 184, 12: 274, 13: 412, 14: 414, 15: 262,
            16: 104, 17: 24, 18: 2})
    chk("D9_47_kernel_whist",
        D9.shape == (47, 9) and
        bool(np.all((D9.astype(np.int64) @ K9.T) % 7 == 0)) and
        L.weight_hist(wt9, 9) == {0: 1, 3: 2, 4: 2, 5: 4, 6: 10,
                                  7: 18, 8: 10})
    # second implementation of factor MITM
    D18f, wt18f = M.mitm_D_fast(K18, split=(9, 9))
    D9f, wt9f = M.mitm_D_fast(K9, split=(4, 5))
    chk("factor_MITM_two_impl_equal",
        L.set_equal_rows(D18, D18f) and L.set_equal_rows(D9, D9f))

    Dprod, wtprod = M.cartesian_D(D18, D9)
    chk("D27_cartesian_97243_kernel",
        Dprod.shape == (A.D27, 27) and
        bool(np.all((Dprod.astype(np.int64) @ K27.T) % 7 == 0)),
        list(Dprod.shape))
    chk("D27_cartesian_unique_zero_negclosed",
        len(np.unique(L.row_keys_int(Dprod))) == A.D27 and
        bool(np.any(np.all(Dprod == 0, axis=1))) and
        bool(np.array_equal(np.sort(L.row_keys_int(-Dprod.astype(np.int64))),
                            np.sort(L.row_keys_int(Dprod)))))
    # exact weight histogram = convolution (our own check using integer conv)
    w18 = np.bincount(wt18, minlength=19)
    w9 = np.bincount(wt9, minlength=10)
    wpred = np.convolve(w18, w9)
    chk("D27_weight_hist_equals_factor_convolution",
        np.array_equal(np.bincount(wtprod, minlength=28), wpred),
        {"sum": int(wpred.sum()), "len": len(wpred)}) 

    # direct MITM on full K27 from two different splits (independent of
    # Cartesian-product construction; establishes completeness of D27)
    t0 = time.time()
    D27a, wt27a = L.mitm_D(K27, split=(13, 14), return_weights=True)
    t_mitm1 = time.time() - t0
    t0 = time.time()
    D27b, wt27b = L.mitm_D(K27, split=(14, 13), return_weights=True)
    t_mitm2 = time.time() - t0
    print("  direct MITM K27 splits 13/14 %.2fs 14/13 %.2fs shapes %s %s" %
          (t_mitm1, t_mitm2, D27a.shape, D27b.shape), flush=True)
    chk("D27_direct_MITM_13_14_and_14_13_equal_cartesian",
        D27a.shape == (A.D27, 27) and D27b.shape == (A.D27, 27) and
        L.set_equal_rows(D27a, Dprod) and L.set_equal_rows(D27b, Dprod) and
        bool(np.array_equal(wt27a, wtprod)) and
        bool(np.array_equal(wt27b, wtprod)))
    chk("D27_direct_MITM_weight_hist_convolution",
        np.array_equal(np.bincount(wt27a, minlength=28), wpred))
    D = Dprod
    Dsha_rows = hash_rows(D)
    Ddig = digest_lex(D)
    print("  D27 sha_rows_own=%s" % Dsha_rows, flush=True)
    print("  D27 sha_digest_lex=%s" % Ddig, flush=True)

    # ---------------- float sequential trie metrics --------------------
    t0 = time.time()
    tf = L.trie_float(D, want_levels=True)
    print("  full n27 float trie %.2fs Rphi=%.15f" %
          (time.time() - t0, tf["R_phi"]), flush=True)
    tf18 = L.trie_float(D18, want_levels=True)
    tf9 = L.trie_float(D9, want_levels=True)
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
        chk("float_n27_%s_additive_within_1e-9" % k,
            abs(float(tf[k]) - (float(tf18[k]) + float(tf9[k]))) < 1e-9,
            {"n27": float(tf[k]),
             "add": float(tf18[k]) + float(tf9[k])})
    chk("float_n27_Z_Cfull_multiplicative_within_1e-9",
        abs(tf["Z"] - tf18["Z"] * tf9["Z"]) < 1e-9 and
        abs(tf["C_full"] - tf18["C_full"] * tf9["C_full"]) < 1e-9)
    chk("float_trie_nodes_profile",
        [int(x) for x in tf["nodes"]][:18] ==
        [3, 9, 27, 81, 243, 729, 1053, 1743, 2069] + [2069] * 9,
        [int(x) for x in tf["nodes"]])

    # ---------------- exact Decimal metrics ---------------------------
    # fresh Decimal factor runs at precision 220 (independent of stored tokens)
    dec18 = decimal_full(D18, [220], "n18")
    dec9 = decimal_full(D9, [220], "n9")
    d18 = dec18[220]
    d9 = dec9[220]
    dadd = additive_dec(d18, d9)

    # optional direct full-D Decimal at 120 digits as an independent check
    t0 = time.time()
    dd120 = L.trie_decimal(D, prec=120)
    t_dec120 = time.time() - t0
    print("  direct n27 Decimal120 %.2fs Rphi=%s" %
          (t_dec120, str(dd120["R_phi"])[:50]), flush=True)
    chk("direct_Decimal120_n27_matches_additive_lt_1e-105",
        all(abs(dd120[k] - dadd[k]) < Decimal("1e-105") for k in KEYS),
        {k: str(abs(dd120[k] - dadd[k]))[:30] for k in KEYS})

    # compare against pod V authoritative n27 tokens and brief prefixes
    auth_diff = {k: str(abs(dadd[k] - Decimal(v)))
                 for k, v in A.AUTH27.items()}
    chk("n27_exact_additive_matches_podV_AUTH27_lt_1e-170",
        all(abs(dadd[k] - Decimal(v)) < Decimal("1e-170")
            for k, v in A.AUTH27.items()), auth_diff)
    # Phase93 brief tokens: the long R_phi/R2 tokens were printed from a
    # lower-precision (about 180-digit) computation, so their final 1-2
    # decimals differ from the exact value.  Compare digit-by-digit and
    # record exact common-prefix lengths instead of silently tolerating it.
    btok = parse_brief_tokens(txt)
    brief_info = {}
    for k, v in btok.items():
        exact = str(dadd[k])
        i = 0
        while i < min(len(exact), len(v)) and exact[i] == v[i]:
            i += 1
        # decimals matched: chars before the index are "intpart." + matched
        matched_dec = max(0, i - exact.index(".") - 1)
        brief_info[k] = {
            "brief_token": v,
            "exact_token_prefix": exact[:min(len(exact), len(v))],
            "matched_decimals": int(matched_dec),
            "brief_decimals": int(len(v.split(".")[1])),
            "absdiff": str(abs(dadd[k] - Decimal(v)))[:40],
            "exact_starts_with_brief": exact.startswith(v),
        }
    chk("brief_Rphi_matches_exact_first_178_decimals",
        brief_info["R_phi"]["matched_decimals"] >= 178,
        brief_info["R_phi"])
    chk("brief_R2_matches_exact_first_177_decimals",
        brief_info["R2"]["matched_decimals"] >= 177,
        brief_info["R2"])
    short_keys = ("R_J", "R_full", "Ea", "target", "C_full", "Z",
                  "HminusL")
    chk("brief_short_tokens_match_except_last_rounding_digit",
        all(brief_info[k]["matched_decimals"] >=
            brief_info[k]["brief_decimals"] - 2 and
            brief_info[k]["matched_decimals"] >= 15
            for k in short_keys),
        {k: [brief_info[k]["matched_decimals"],
             brief_info[k]["brief_decimals"]] for k in short_keys})
    chk("brief_long_token_tail_discrepancy_is_last_1_or_2_decimals",
        brief_info["R_phi"]["brief_decimals"] -
        brief_info["R_phi"]["matched_decimals"] <= 1 and
        brief_info["R2"]["brief_decimals"] -
        brief_info["R2"]["matched_decimals"] <= 2,
        {"R_phi_matched": brief_info["R_phi"]["matched_decimals"],
         "R_phi_brief_dec": brief_info["R_phi"]["brief_decimals"],
         "R2_matched": brief_info["R2"]["matched_decimals"],
         "R2_brief_dec": brief_info["R2"]["brief_decimals"],
         "note": ("brief long tokens are ~180-digit values; exact AUTH27 / "
                  "fresh Decimal220 value continues ...43454621346368... "
                  "and ...70629126508461..., so brief final digits 5 / 24 "
                  "are lower-precision artifacts, not exact digits.")})
    # backward-compatible short prefix token from Phase91 data pin
    brief_diff = {k: str(abs(dadd[k] - Decimal(v)))
                  for k, v in A.BRIEF27.items()}
    def _brief_ok(k, v):
        digs = len(v.split(".")[1])
        return abs(dadd[k] - Decimal(v)) < Decimal(10) ** (-(digs - 1))
    chk("n27_exact_additive_matches_phase91_short_prefix_tokens",
        all(_brief_ok(k, v) for k, v in A.BRIEF27.items()), brief_diff)
    # factor exact values agree with stored Phase90 w3 factor tokens
    chk("factor_Decimal220_matches_stored_Phase90_factor_tokens_lt_1e-160",
        all(abs(d18[k] - Decimal(A.FACTOR_DEC["n18"][k])) <
            Decimal("1e-160") and
            abs(d9[k] - Decimal(A.FACTOR_DEC["n9"][k])) <
            Decimal("1e-160") for k in KEYS),
        {k: [str(abs(d18[k] - Decimal(A.FACTOR_DEC["n18"][k])))[:24],
             str(abs(d9[k] - Decimal(A.FACTOR_DEC["n9"][k])))[:24]]
         for k in KEYS})
    # identities
    getcontext().prec = 240
    u240 = L.dec_u(240)
    chk("identity_Rphi_plus_target_equals_sum_Ephi_levels",
        abs((dadd["R_phi"] + dadd["target"]) -
            (sum(d18["Ephi_levels"]) + sum(d9["Ephi_levels"]))) <
        Decimal("1e-160"))
    chk("identity_HminusL_equals_lnZ",
        abs(dadd["HminusL"] - dadd["Z"].ln()) < Decimal("1e-160"))
    chk("positivity_Rphi_R2_RJ_positive_Rfull_negative",
        dadd["R_phi"] > 0 and dadd["R2"] > 0 and dadd["R_J"] > 0 and
        dadd["R_full"] < 0)
    chk("ordering_Rphi_ge_R2_ge_RJ_ge0_and_Rphi_ge_Rfull",
        dadd["R_phi"] >= dadd["R2"] >= dadd["R_J"] >= 0 and
        dadd["R_phi"] >= dadd["R_full"])
    chk("Rphi_le_n_ln7_minus_target",
        dadd["R_phi"] <= Decimal(27) * Decimal(7).ln() - dadd["target"])

    # old n27 archive value and strict improvement
    old27 = Decimal("1.24374521450947723254340422972370701946694620926202771671489840924906060680251687810200696657591728")
    chk("n27_new_strictly_below_old_n21xor6_archive",
        dadd["R_phi"] < old27,
        {"new": str(dadd["R_phi"])[:50], "old": str(old27)[:50],
         "delta": str(dadd["R_phi"] - old27)[:50]})

    out = {
        "phase": 93, "member": "c7-e-w3", "script": "01_verify_baseline.py",
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "K27_rows": K27.tolist(),
        "K27_sha256_own": Ksha,
        "rank": 9, "pivots": [int(x) for x in piv], "n": 27,
        "free_columns": [int(x) for x in free],
        "D": {
            "size": A.D27, "factor_sizes": [2069, 47],
            "weight_hist": {str(i): int(c) for i, c in
                            enumerate(np.bincount(wtprod, minlength=28)) if c},
            "weight_sum": int(wtprod.sum()),
            "sha256_rows_own": Dsha_rows,
            "sha256_digest_lex_own": Ddig,
            "direct_MITM_splits_1314_1413_equal_cartesian": True,
            "direct_MITM_seconds": [round(t_mitm1, 2), round(t_mitm2, 2)],
        },
        "hitting": {
            "n_nonzero": A.NONZERO27, "bad": 0,
            "hit_min": int(hit27["hit_min"]), "hit_max": int(hit27["hit_max"]),
            "hit_exact_sum": int(hit27["hit_exact_sum"]),
            "hit_hist": {str(i): int(c) for i, c in
                         enumerate(hit27["hit_hist"]) if c},
            "full_scan_seconds": round(t_scan, 2),
            "factor_hits": {"n18": int(hit18["nonzero"]),
                            "n9": int(hit9["nonzero"])},
        },
        "float_trie": {k: float(tf[k]) for k in KEYS},
        "float_trie_nodes_by_level": [int(x) for x in tf["nodes"]],
        "float_factor": {
            "n18": {k: float(tf18[k]) for k in KEYS},
            "n9": {k: float(tf9[k]) for k in KEYS},
        },
        "decimal220_additive": {k: str(dadd[k]) for k in KEYS},
        "decimal120_direct_D27": {k: str(dd120[k]) for k in KEYS},
        "decimal120_direct_seconds": round(t_dec120, 2),
        "decimal220_factor_n18": {k: str(d18[k]) for k in KEYS},
        "decimal220_factor_n9": {k: str(d9[k]) for k in KEYS},
        "auth27_abs_diff": auth_diff,
        "brief_tokens_abs_diff": brief_diff,
        "phase93_brief_token_analysis": brief_info,
        "old_n27_Rphi_archive": str(old27),
        "delta_vs_old_n27_Rphi": str(dadd["R_phi"] - old27),
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "01_verify_baseline.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
