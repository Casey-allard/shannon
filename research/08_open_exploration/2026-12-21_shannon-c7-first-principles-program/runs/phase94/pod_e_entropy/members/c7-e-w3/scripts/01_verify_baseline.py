#!/usr/bin/env python3
"""Phase 94 c7-e-w3: independent verification of CURRENT n30 baseline
K30 = blockdiag(K21 D7721, K_ORDER n9 D47), rank 10, pivots
[0,1,2,3,4,7,11,21,23,25], D = 7721*47 = 362,887, hitting all
7^10-1 = 282,475,248 nonzero codewords (bad 0), exact Decimal
R_phi/R2/R_J/R_full etc.

Independent path: own_lib/hit_lib/mitm_lib/mitm30_lib (this member's own
Phase67-93 lineage + a Phase94 chunked MITM for the 15/15 cube).
Writes outputs/01_verify_baseline.json.  All checks must pass.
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
import mitm_lib as ML  # noqa: E402
import mitm30_lib as MC  # noqa: E402
import baseline_data_94 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE94_BRIEF.md"))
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


def parse_brief_k30():
    with open(BRIEF, "r", encoding="utf-8") as fh:
        txt = fh.read()
    m = re.search(r"K21=(\[\[.*?\]\])", txt, re.S)
    assert m is not None, "K21 not found in brief"
    K21b = json.loads(m.group(1))
    m9 = re.search(r"KORDER=(\[\[.*?\]\])", txt, re.S)
    assert m9 is not None, "KORDER not found in brief"
    K9b = json.loads(m9.group(1))
    K30b = ([list(r) + [0] * 9 for r in K21b] +
            [[0] * 21 + r for r in K9b])
    return (np.array(K30b, dtype=np.int64),
            np.array(K21b, dtype=np.int64),
            np.array(K9b, dtype=np.int64), txt)


def parse_brief_tokens(txt):
    """Extract the printed Decimal tokens from the Phase94 brief."""
    out = {}
    pats = {
        "R_phi": r"Rphi \*\*([0-9.]+)\*\*",
        "R2": r"R2 ([0-9.]+)>",
        "R_J": r"RJ ([0-9.]+)",
        "R_full": r"Rfull ([\-\u2212][0-9.]+)",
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


def add_combine(ds):
    getcontext().prec = 280
    out = {}
    for k in ADD_KEYS:
        out[k] = sum((d[k] for d in ds), Decimal(0))
    for k in MUL_KEYS:
        v = Decimal(1)
        for d in ds:
            v *= d[k]
        out[k] = v
    return out


def main():
    t_all = time.time()
    getcontext().prec = 280
    K30 = A.K30.astype(np.int64)
    K21 = np.array(A.K21, dtype=np.int64)
    K9 = np.array(A.K_ORDER, dtype=np.int64)
    r, n = K30.shape

    # ---------------- brief parse / pin cross-checks --------------------
    K30b, K21b, K9b, txt = parse_brief_k30()
    chk("brief_K21_equals_pin", bool(np.array_equal(K21b, K21)))
    chk("brief_KORDER_equals_pin", bool(np.array_equal(K9b, K9)))
    chk("brief_K30_blockdiag_equals_pin", bool(np.array_equal(K30b, K30)))
    chk("K30_is_blockdiag_K21_KORDER",
        bool(np.array_equal(K30, A.blockdiag(K21, K9))))
    chk("brief_mentions_rank10_D362887_hit282475248_bad0",
        "rank10" in txt.replace(" ", "") and "D362887" in txt and
        "282475248" in txt and "bad0" in txt.replace(" ", ""))
    Ksha = hashlib.sha256(
        "\n".join(",".join(map(str, row)) for row in K30.tolist()).encode()
    ).hexdigest()

    # ---------------- RREF / rank / pivots / nullspace ----------------
    R, piv = L.rref_gf7(K30)
    isr, piv2 = L.is_rref(K30)
    chk("K30_is_canonical_RREF", bool(isr and np.array_equal(R, K30)))
    chk("K30_rank10_pivots_pin",
        len(piv) == 10 and [int(x) for x in piv] == A.PIV30,
        [int(x) for x in piv])
    chk("K21_rank7_piv_and_K9_rank3_piv",
        L.rref_gf7(K21)[1] == [0, 1, 2, 3, 4, 7, 11] and
        L.rref_gf7(K9)[1] == [0, 2, 4])
    nB, _, _, free = L.nullspace_gf7(K30, n)
    chk("K30_nullspace_dim20_free_cols",
        nB.shape == (20, 30) and len(free) == 20 and
        bool(np.all((nB @ K30.T) % 7 == 0)),
        [int(x) for x in free])
    chk("K30_rows_span_dim10", int(L.rank_gf7(K30)) == 10)

    # ---------------- hitting: factors + full 282.475M scan -----------
    t0 = time.time()
    hit9 = H.scan_hitting(K9, chunk=200000, collect=False)
    hit21 = H.scan_hitting(K21, chunk=500000, collect=False)
    chk("n9_factor_hitting_bad0_342",
        hit9["bad"] == 0 and int(hit9["nonzero"]) == 342)
    chk("n21_factor_hitting_bad0_823542",
        hit21["bad"] == 0 and int(hit21["nonzero"]) == 823542)
    t0 = time.time()
    hit30 = H.scan_hitting(K30, chunk=1 << 20, collect=False)
    t_scan = time.time() - t0
    print("  full n30 hitting scan %.2fs nonzero=%d bad=%d min=%d max=%d" %
          (t_scan, hit30["nonzero"], hit30["bad"], hit30["hit_min"],
           hit30["hit_max"]), flush=True)
    chk("n30_full_hitting_bad0_all_282475248",
        hit30["bad"] == 0 and int(hit30["nonzero"]) == A.NONZERO30 and
        int(hit30["hit_min"]) == 1,
        {"bad": hit30["bad"], "nonzero": int(hit30["nonzero"]),
         "hit_min": int(hit30["hit_min"]),
         "hit_max": int(hit30["hit_max"]), "seconds": round(t_scan, 2)})
    # direct-sum prediction: hit histogram = factor hist convolution + zero
    h9 = np.concatenate([[1], hit9["hit_hist"][1:]]).astype(object)
    h21 = np.concatenate([[1], hit21["hit_hist"][1:]]).astype(object)
    pred = np.convolve(h9, h21)
    got = hit30["hit_hist"]
    chk("n30_hit_hist_equals_factor_convolution_plus_zero_word",
        len(got) == len(pred) and int(got[0]) == 0 and int(pred[0]) == 1 and
        all(int(got[k]) == int(pred[k]) for k in range(1, len(pred))) and
        int(sum(got[1:])) == 7 ** 10 - 1 and int(sum(pred)) == 7 ** 10,
        {"len_got": len(got), "len_pred": len(pred),
         "got0": int(got[0]), "pred0": int(pred[0])})
    chk("n30_hit_min1_from_factor_single_hit_words",
        int(hit30["hit_min"]) == 1 and int(hit21["hit_min"]) == 1 and
        int(hit9["hit_min"]) == 1 and
        int(got[1]) == int(h21[1]) + int(h9[1]),
        {"n30_single_hit": int(got[1]), "n21_single_hit": int(h21[1]),
         "n9_single_hit": int(h9[1])})

    # ---------------- D via factor MITM + Cartesian product -----------
    D21, wt21 = L.mitm_D(K21, split=(10, 11), return_weights=True)
    D9, wt9 = L.mitm_D(K9, split=(4, 5), return_weights=True)
    chk("D21_7721_kernel_whist",
        D21.shape == (7721, 21) and
        bool(np.all((D21.astype(np.int64) @ K21.T) % 7 == 0)) and
        int(np.count_nonzero(wt21 == 0)) == 1)
    chk("D9_47_kernel_whist",
        D9.shape == (47, 9) and
        bool(np.all((D9.astype(np.int64) @ K9.T) % 7 == 0)) and
        L.weight_hist(wt9, 9) == {0: 1, 3: 2, 4: 2, 5: 4, 6: 10,
                                  7: 18, 8: 10})
    D21f, wt21f = ML.mitm_D_fast(K21, split=(10, 11))
    D9f, wt9f = ML.mitm_D_fast(K9, split=(4, 5))
    chk("factor_MITM_two_impl_equal",
        L.set_equal_rows(D21, D21f) and L.set_equal_rows(D9, D9f))

    Dprod = L.cartesian_D(D21, D9)
    wtprod = np.count_nonzero(Dprod, axis=1).astype(np.int16)
    chk("D30_cartesian_362887_kernel",
        Dprod.shape == (A.D30, 30) and
        bool(np.all((Dprod.astype(np.int64) @ K30.T) % 7 == 0)),
        list(Dprod.shape))
    chk("D30_cartesian_unique_zero_negclosed",
        len(np.unique(L.row_keys_int(Dprod))) == A.D30 and
        bool(np.any(np.all(Dprod == 0, axis=1))) and
        bool(np.array_equal(np.sort(L.row_keys_int(-Dprod.astype(np.int64))),
                            np.sort(L.row_keys_int(Dprod)))))
    w21 = np.bincount(wt21, minlength=22)
    w9 = np.bincount(wt9, minlength=10)
    wpred = np.convolve(w21, w9)
    chk("D30_weight_hist_equals_factor_convolution",
        np.array_equal(np.bincount(wtprod, minlength=31), wpred),
        {"sum": int(wpred.sum()), "len": len(wpred)})

    # direct chunked MITM on full K30, split 15/15 (independent of product)
    t0 = time.time()
    D30a, wt30a, minfo = MC.mitm_D_chunked(K30, split=(15, 15),
                                            chunk=1 << 20, progress=False)
    t_mitm = time.time() - t0
    print("  direct chunked MITM K30 split 15/15 %.2fs shape %s" %
          (t_mitm, D30a.shape), flush=True)
    chk("D30_direct_MITM_15_15_equals_cartesian",
        D30a.shape == (A.D30, 30) and
        L.set_equal_rows(D30a, Dprod) and
        bool(np.array_equal(wt30a, wtprod)),
        {"shape": list(D30a.shape), "seconds": round(t_mitm, 2)})
    chk("D30_direct_MITM_weight_hist_convolution",
        np.array_equal(np.bincount(wt30a, minlength=31), wpred))
    D = Dprod
    Dsha_rows = hash_rows(D)
    Ddig = digest_lex(D)
    print("  D30 sha_rows_own=%s" % Dsha_rows, flush=True)
    print("  D30 sha_digest_lex=%s" % Ddig, flush=True)
    chk("D30_digest_lex_matches_brief_w5_digest",
        Ddig == A.BRIEF30_D_DIGEST_W5,
        {"own": Ddig, "brief_w5": A.BRIEF30_D_DIGEST_W5})

    # ---------------- float sequential trie metrics --------------------
    t0 = time.time()
    tf = L.trie_float(D, want_levels=True)
    print("  full n30 float trie %.2fs Rphi=%.15f" %
          (time.time() - t0, tf["R_phi"]), flush=True)
    tf21 = L.trie_float(D21, want_levels=True)
    tf9 = L.trie_float(D9, want_levels=True)
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
        chk("float_n30_%s_additive_within_1e-9" % k,
            abs(float(tf[k]) - (float(tf21[k]) + float(tf9[k]))) < 1e-9,
            {"n30": float(tf[k]),
             "add": float(tf21[k]) + float(tf9[k])})
    chk("float_n30_Z_Cfull_multiplicative_within_1e-9",
        abs(tf["Z"] - tf21["Z"] * tf9["Z"]) < 1e-9 and
        abs(tf["C_full"] - tf21["C_full"] * tf9["C_full"]) < 1e-9)

    # ---------------- exact Decimal metrics ---------------------------
    t0 = time.time()
    d21 = L.trie_decimal(D21, prec=220)
    t_d21 = time.time() - t0
    t0 = time.time()
    d9 = L.trie_decimal(D9, prec=220)
    t_d9 = time.time() - t0
    dadd = add_combine([d21, d9])
    print("  factor Decimal220 n21 %.1fs n9 %.1fs" %
          (t_d21, t_d9), flush=True)

    # optional direct full-D Decimal at 120 digits as independent check
    t0 = time.time()
    dd120 = L.trie_decimal(D, prec=120)
    t_dec120 = time.time() - t0
    print("  direct n30 Decimal120 %.2fs Rphi=%s" %
          (t_dec120, str(dd120["R_phi"])[:50]), flush=True)
    chk("direct_Decimal120_n30_matches_additive_lt_1e-105",
        all(abs(dd120[k] - dadd[k]) < Decimal("1e-105") for k in KEYS),
        {k: str(abs(dd120[k] - dadd[k]))[:30] for k in KEYS})

    # compare against stored factor Decimal180 tokens
    chk("factor_Decimal220_matches_stored_factor_tokens_lt_1e-160",
        all(abs(d21[k] - Decimal(A.FACTOR_DEC["n21"][k])) <
            Decimal("1e-160") and
            abs(d9[k] - Decimal(A.FACTOR_DEC["n9"][k])) <
            Decimal("1e-160") for k in KEYS),
        {k: [str(abs(d21[k] - Decimal(A.FACTOR_DEC["n21"][k])))[:24],
             str(abs(d9[k] - Decimal(A.FACTOR_DEC["n9"][k])))[:24]]
         for k in KEYS})

    # Phase94 brief tokens: compare digit-by-digit, record common prefix
    btok = parse_brief_tokens(txt)
    brief_info = {}
    for k, v in btok.items():
        exact = str(dadd[k])
        i = 0
        while i < min(len(exact), len(v)) and exact[i] == v[i]:
            i += 1
        matched_dec = max(0, i - exact.index(".") - 1)
        brief_info[k] = {
            "brief_token": v,
            "exact_token_prefix": exact[:min(len(exact), len(v))],
            "matched_decimals": int(matched_dec),
            "brief_decimals": int(len(v.split(".")[1])),
            "absdiff": str(abs(dadd[k] - Decimal(v)))[:40],
            "exact_starts_with_brief": exact.startswith(v),
        }
    chk("brief_Rphi_matches_exact_on_almost_all_printed_decimals",
        brief_info["R_phi"]["matched_decimals"] >=
        brief_info["R_phi"]["brief_decimals"] - 4,
        brief_info["R_phi"])
    chk("brief_R2_RJ_Rfull_match_exact_except_tail_artifacts",
        all(brief_info[k]["matched_decimals"] >=
            brief_info[k]["brief_decimals"] - 4
            for k in ("R2", "R_J", "R_full")),
        {k: [brief_info[k]["matched_decimals"],
             brief_info[k]["brief_decimals"]] for k in ("R2", "R_J", "R_full")})
    chk("brief_short_HminusL_matches_except_last_rounding_digit",
        brief_info["HminusL"]["matched_decimals"] >= 17,
        brief_info["HminusL"])

    # identities
    getcontext().prec = 240
    u240 = L.dec_u(240)
    chk("identity_Rphi_plus_target_equals_sum_Ephi_levels",
        abs((dadd["R_phi"] + dadd["target"]) -
            (sum(d21["Ephi_levels"]) + sum(d9["Ephi_levels"]))) <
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
        dadd["R_phi"] <= Decimal(30) * Decimal(7).ln() - dadd["target"])

    out = {
        "phase": 94, "member": "c7-e-w3", "script": "01_verify_baseline.py",
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "K30_rows": K30.tolist(),
        "K30_sha256_own": Ksha,
        "rank": 10, "pivots": [int(x) for x in piv], "n": 30,
        "free_columns": [int(x) for x in free],
        "D": {
            "size": A.D30, "factor_sizes": [7721, 47],
            "weight_hist": {str(i): int(c) for i, c in
                            enumerate(np.bincount(wtprod, minlength=31)) if c},
            "weight_sum": int(wtprod.sum()),
            "sha256_rows_own": Dsha_rows,
            "sha256_digest_lex_own": Ddig,
            "matches_brief_w5_digest": bool(Ddig == A.BRIEF30_D_DIGEST_W5),
            "direct_MITM_split_15_15_equal_cartesian": True,
            "direct_MITM_seconds": round(t_mitm, 2),
        },
        "hitting": {
            "n_nonzero": A.NONZERO30, "bad": 0,
            "hit_min": int(hit30["hit_min"]), "hit_max": int(hit30["hit_max"]),
            "hit_exact_sum": int(hit30["hit_exact_sum"]),
            "hit_hist": {str(i): int(c) for i, c in
                         enumerate(hit30["hit_hist"]) if c},
            "full_scan_seconds": round(t_scan, 2),
            "factor_hits": {"n21": int(hit21["nonzero"]),
                            "n9": int(hit9["nonzero"]),
                            "n21_single_hit": int(hit21["hit_hist"][1]),
                            "n9_single_hit": int(hit9["hit_hist"][1]),
                            "n30_single_hit": int(hit30["hit_hist"][1])},
            "factor_hit_hists": {
                "n21": {str(i): int(c) for i, c in
                        enumerate(hit21["hit_hist"]) if c},
                "n9": {str(i): int(c) for i, c in
                       enumerate(hit9["hit_hist"]) if c},
            },
        },
        "float_trie": {k: float(tf[k]) for k in KEYS},
        "float_trie_nodes_by_level": [int(x) for x in tf["nodes"]],
        "float_factor": {
            "n21": {k: float(tf21[k]) for k in KEYS},
            "n9": {k: float(tf9[k]) for k in KEYS},
        },
        "decimal220_additive": {k: str(dadd[k]) for k in KEYS},
        "decimal120_direct_D30": {k: str(dd120[k]) for k in KEYS},
        "decimal120_direct_seconds": round(t_dec120, 2),
        "decimal220_factor_n21": {k: str(d21[k]) for k in KEYS},
        "decimal220_factor_n9": {k: str(d9[k]) for k in KEYS},
        "phase94_brief_token_analysis": brief_info,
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
