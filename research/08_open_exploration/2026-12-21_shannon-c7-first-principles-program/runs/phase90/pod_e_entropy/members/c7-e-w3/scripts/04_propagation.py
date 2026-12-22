#!/usr/bin/env python3
"""Phase 90 c7-e-w3: baseline verification of n30, n48, n51 propagation
formulas and current records.

Independent from-scratch recomputation (own_lib/hit_lib/mitm_lib lineage):
  * n21 D7721 factor: rank7, piv [0,1,2,3,4,7,11], bad0/823542, D=7721,
    digest b10ed897...6ad05c, Decimal80/120/160/180.
  * n15 D563 factor: rank5, piv [0,1,2,5,9], bad0/16806, D=563, Decimal180.
  * n18 D2069 factor: rank6, piv [0,1,2,3,5,9], bad0/117648, D=2069,
    digest 7bb31764...1d, Decimal80/120/160/180.
  * n9 K_ORDER factor: rank3, piv [0,2,4], bad0/342, D=47, Decimal180.
  * n30 = n21 (+) K_ORDER: blockdiag rank10 piv[0,1,2,3,4,7,11,21,23,25],
    D=7721*47=362887 materialized via Cartesian, weight hist convolution,
    direct-sum hitting + 100k sample, full-product float trie vs additive,
    Decimal180 additive matches brief full token.
  * n48 = n21 (+) n18 (+) K_ORDER: blockdiag rank16 piv
    [0,1,2,3,4,7,11,21,22,23,24,26,30,39,41,43], D=7721*2069*47=750813203
    (Cartesian theorem; not materialized), weight hist convolution, direct-sum
    hitting + 100k sample, sampled kernel rows, additive Decimal180 R_phi /
    R2 / RJ / Rfull / Ea / target / Z / Cfull vs brief prefixes and external
    full-precision reference; improvement vs old n48.
  * n51 = n21^2 (+) K_ORDER = n21 (+) K_ORDER (+) n21 = n30 (+) n21:
    blockdiag rank17 piv[0,1,2,3,4,7,11,21,22,23,24,25,28,32,42,44,46],
    D=7721^2*47=2801850527, weight hist convolution, direct-sum hitting +
    100k sample, sampled kernel rows, additive Decimal180 records vs brief
    prefixes and external full-precision reference, improvement vs old DP min.
  * General propagation for any new n9 candidate: strict improvement iff
    R_phi9_new < current R_phi9 = 0.4189652872167109784...; same R_phi delta
    propagates to n30, n48 and n51. Other products at current n9 (n9^2 vs n18,
    n9^3 vs n27, n15 (+) n9 vs n24, n15^2 vs n30) remain worse.

All checks must pass. Finite, exact-at-stated-scope candidate / propagation
verification only: no global proof, no all-n bound, no unconditional Theta.
Writes outputs/04_propagation.json.
"""
import hashlib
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
import mitm_lib as M  # noqa: E402
import baseline_data_90 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]
ADD_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]
SEEDS = {"n30_sample": 900051, "n48_sample": 900052,
         "n51_sample": 900053, "kernel_sample": 900054}

# Phase-87 n30 record (n21 D7721 (+) old n9 D41 Rphi .427026129956518...).
OLD_N30_RPHI = (
    "1.37392394012463736499567552421208563648867188797191336012699232796926183582315919089089981866830496096307829659160994561164255728384122427229016520933190128299559564862922157860774")
OLD_N9_RPHI = (
    "0.42702612995651815651159562035543824959627220119363333280537210421679943030226182713199595116589108872945361492302966589775223118242564673726610787677307142782066162810232358655023")
OLD_N30_N15SQ = (
    "1.374969912101972638782747962297746921391588197063639487425773986052")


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


def normalize_pref(p):
    if p.startswith("-."):
        return "-0" + p[1:]
    if p.startswith("."):
        return "0" + p
    return p


def near_pref(x, pref, extra=2):
    """True iff Decimal x agrees with pref to at least the printed digits."""
    pref = normalize_pref(pref)
    p = Decimal(pref)
    nd = len(pref.split(".")[1]) if "." in pref else 0
    tol = Decimal(10) ** (-max(1, nd - extra))
    return abs(x - p) < tol


def blockdiag3(K1, K2, K3):
    return L.block_diag_product(L.block_diag_product(K1, K2), K3)


def verify_factor(name, K, E, split1, split2):
    t0 = time.time()
    R, piv = L.rref_gf7(K)
    isr, _ = L.is_rref(K)
    chk("%s_canonical_RREF_rank_pivots" % name,
        bool(isr and np.array_equal(R, K)) and
        len(piv) == E["rank"] and [int(x) for x in piv] == E["pivots"],
        [int(x) for x in piv])
    hb = L.hitting_brute(K)
    chk("%s_hitting_bad0_all_words" % name,
        hb["bad"] == 0 and hb["n_nonzero_codewords"] == E["nonzero"] and
        hb["hit_hist"] == E["hit_hist"] and
        hb["hit_min"] == E["hit_min"] and hb["hit_max"] == E["hit_max"] and
        (("hit_exact_sum" not in E) or
         hb["hit_exact_sum"] == E["hit_exact_sum"]),
        {"bad": hb["bad"], "nonzero": hb["n_nonzero_codewords"],
         "hit_exact_sum": hb["hit_exact_sum"]})
    hs = H.scan_hitting(K, chunk=100000, collect=False)
    chk("%s_two_hitting_impls_agree" % name,
        hs["bad"] == 0 and int(hs["nonzero"]) == E["nonzero"] and
        {int(k): int(v) for k, v in enumerate(hs["hit_hist"]) if v} ==
        E["hit_hist"])
    D, wt = L.mitm_D(K, split=split1, return_weights=True)
    Df, wtf = M.mitm_D_fast(K, split=split2)
    chk("%s_D_size_and_second_impl_equal" % name,
        D.shape == (E["D_size"], E["n"]) and
        L.set_equal_rows(D, Df) and bool(np.array_equal(wt, wtf)),
        list(D.shape))
    chk("%s_D_weight_hist_equals_pinned" % name,
        L.weight_hist(wt, E["n"]) == E["D_weight_hist"],
        {str(k): int(v) for k, v in L.weight_hist(wt, E["n"]).items()})
    chk("%s_D_kernel_exact" % name,
        bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
    chk("%s_D_digest_and_zero_negation" % name,
        hash_rows(D) == E["D_sha_rows_own"] and
        bool(np.any(np.all(D == 0, axis=1))) and
        bool(np.array_equal(np.sort(L.row_keys_int(-D.astype(np.int64))),
                            np.sort(L.row_keys_int(D)))),
        hash_rows(D))
    dec = {}
    for prec in [80, 120, 160, 180]:
        getcontext().prec = prec
        dec[prec] = L.trie_decimal(D, prec=prec)
    conv = all(
        abs(dec[80][k] - dec[180][k]) < Decimal("1e-75") and
        abs(dec[120][k] - dec[180][k]) < Decimal("1e-115") and
        abs(dec[160][k] - dec[180][k]) < Decimal("1e-155") for k in KEYS)
    chk("%s_decimal_converged_80_120_160_180" % name, conv)
    tf = L.trie_float(D, want_levels=True)
    chk("%s_float_trie_close_to_decimal180" % name,
        all(abs(float(tf[k]) - float(dec[180][k])) < 1e-8 for k in KEYS))
    print("%s factor verified D=%d bad=%d t=%.1fs" %
          (name, D.shape[0], hb["bad"], time.time() - t0), flush=True)
    return {"K": K.tolist(), "rank": int(E["rank"]),
            "pivots": [int(x) for x in piv], "bad": 0,
            "nonzero": int(E["nonzero"]), "D": int(D.shape[0]),
            "D_weight_hist": {str(k): int(v) for k, v in
                              L.weight_hist(wt, E["n"]).items()},
            "D_sha256_rows_own": hash_rows(D),
            "hit_hist": {str(k): int(v) for k, v in
                         E["hit_hist"].items()},
            "hit_exact_sum": int(E.get("hit_exact_sum",
                                       hb["hit_exact_sum"])),
            "trie_nodes": [int(x) for x in tf["nodes"]],
            "decimal80": {k: str(dec[80][k]) for k in KEYS},
            "decimal120": {k: str(dec[120][k]) for k in KEYS},
            "decimal160": {k: str(dec[160][k]) for k in KEYS},
            "decimal180": {k: str(dec[180][k]) for k in KEYS},
            "float_trie": {k: float(tf[k]) for k in KEYS},
            "secs": round(time.time() - t0, 2)}, D, wt


def additive_decimal(labels, decs):
    """Exact additive/multiplicative combination of factor Decimal180 stats."""
    getcontext().prec = 240
    out = {}
    for k in KEYS:
        if k == "Z" or k == "C_full":
            v = Decimal(1)
            for lab in labels:
                v *= decs[lab][k]
            out[k] = v
        else:
            v = Decimal(0)
            for lab in labels:
                v += decs[lab][k]
            out[k] = v
    return out


def sample_hitting(Kblocks, dims, rank, seed, sample=100000):
    """Sample nonzero block coefficient vectors; check direct-sum hitting."""
    rng = np.random.default_rng(np.random.PCG64(seed))
    C = rng.integers(0, 7, size=(sample, rank), dtype=np.int64)
    C = C[np.any(C != 0, axis=1)]
    hits_global = np.zeros(len(C), dtype=bool)
    block_ok = True
    off = 0
    for Kb, d in zip(Kblocks, dims):
        Cb = C[:, off:off + d]
        off += d
        W = (Cb @ Kb) % 7
        hb = ((W == 3) | (W == 4)).any(axis=1)
        # every nonzero block coefficient vector must hit
        nz = np.any(Cb != 0, axis=1)
        if not bool(np.all(hb[nz])):
            block_ok = False
        hits_global |= hb
    return {"sample": int(len(C)), "all_global_hit": bool(np.all(hits_global)),
            "every_nonzero_block_hits": bool(block_ok),
            "expected_nonzero_total": int(7 ** rank - 1)}


def main():
    t_all = time.time()
    getcontext().prec = 240
    K21 = np.array(A.K21, dtype=np.int64)
    K15 = np.array(A.K15, dtype=np.int64)
    K18 = np.array(A.K18, dtype=np.int64)
    K9 = np.array(A.K_ORDER, dtype=np.int64)
    E21, E15, E18, E9 = (A.EXPECTED21, A.EXPECTED15, A.EXPECTED18,
                         A.EXPECTED9)

    # ============ A-D. factors from scratch ==============================
    F21, D21, wt21 = verify_factor("n21_D7721", K21, E21, (10, 11), (10, 11))
    F15, D15, wt15 = verify_factor("n15_D563", K15, E15, (7, 8), (8, 7))
    F18, D18, wt18 = verify_factor("n18_D2069", K18, E18, (9, 9), (8, 10))
    F9, D9, wt9 = verify_factor("n9_K_ORDER_D47", K9, E9, (4, 5), (5, 4))
    dec = {lab: {k: Decimal(v) for k, v in F["decimal180"].items()}
           for lab, F in [("n21", F21), ("n15", F15), ("n18", F18),
                          ("n9", F9)]}

    chk("n21_decimal180_matches_record_prefix",
        near_pref(dec["n21"]["R_phi"], A.RECORDS_RPHI["n21"], 4) and
        dec["n21"]["R_phi"] > 0 and dec["n21"]["R2"] > 0 and
        dec["n21"]["R_J"] > 0)
    chk("n15_decimal180_matches_record_prefix",
        near_pref(dec["n15"]["R_phi"], A.RECORDS_RPHI["n15"], 4))
    chk("n18_decimal180_matches_record_prefix",
        dec["n18"]["R_phi"] > 0 and dec["n18"]["R2"] > 0 and
        dec["n18"]["R_J"] > 0 and
        near_pref(dec["n18"]["R_phi"], A.RECORDS_RPHI["n18"], 4))
    chk("n9_K_ORDER_decimal180_matches_brief",
        abs(dec["n9"]["R_phi"] -
            Decimal(E9["brief_decimal180"]["R_phi"])) <
        Decimal("1e-170") and
        abs(dec["n9"]["R2"] -
            Decimal(E9["brief_decimal180"]["R2"])) <
        Decimal("1e-170"))

    w21 = np.bincount(wt21.astype(np.int64), minlength=22)
    w15 = np.bincount(wt15.astype(np.int64), minlength=16)
    w18 = np.bincount(wt18.astype(np.int64), minlength=19)
    w9 = np.bincount(wt9.astype(np.int64), minlength=10)

    # ============ E. n30 = n21 D7721 (+) K_ORDER =========================
    K30 = L.block_diag_product(K21, K9)
    R30, piv30 = L.rref_gf7(K30)
    isr30, _ = L.is_rref(K30)
    chk("n30_blockdiag_RREF_rank10_pivots",
        bool(isr30 and np.array_equal(R30, K30)) and len(piv30) == 10 and
        [int(x) for x in piv30] == A.N30_RECORD["pivots"],
        [int(x) for x in piv30])
    D30 = L.cartesian_D(D21, D9)
    D30m, wt30m = M.cartesian_D(D21, D9)
    chk("n30_D_size_7721x47_362887_two_impl_equal",
        D30.shape == (A.N30_RECORD["D"], 30) and
        7721 * 47 == 362887 and L.set_equal_rows(D30, D30m),
        list(D30.shape))
    keys30 = L.row_keys_int(D30)
    chk("n30_D_no_duplicates_zero_negation_closed",
        len(np.unique(keys30)) == A.N30_RECORD["D"] and
        bool(np.any(np.all(D30 == 0, axis=1))) and
        bool(np.array_equal(np.sort(keys30),
                            np.sort(L.row_keys_int(-D30.astype(np.int64))))))
    ker_ok = True
    for s in range(0, len(D30), 50000):
        blk = D30[s:s + 50000].astype(np.int64)
        if np.any((blk @ K30.T) % 7):
            ker_ok = False
            break
    chk("n30_D_kernel_exact_stride_scan", ker_ok)
    conv30 = np.convolve(w21, w9)
    wh30 = L.weight_hist(np.count_nonzero(D30, axis=1), 30)
    chk("n30_D_weight_hist_factor_convolution",
        [int(x) for x in conv30] == [int(wh30.get(k, 0)) for k in range(31)],
        {"sum": int(sum(conv30))})
    s30 = sample_hitting([K21, K9], [7, 3], 10, SEEDS["n30_sample"])
    chk("n30_hitting_direct_sum_theorem_and_100k_sample",
        7 ** 10 - 1 == 282475248 and s30["all_global_hit"] and
        s30["every_nonzero_block_hits"], s30)
    tf21 = L.trie_float(D21, want_levels=True)
    tf9 = L.trie_float(D9, want_levels=True)
    t0 = time.time()
    tf30 = L.trie_float(D30, want_levels=True)
    print("n30 full-product trie done t=%.1fs" % (time.time() - t0),
          flush=True)
    add_f = {k: float(tf21[k]) + float(tf9[k]) for k in ADD_KEYS}
    add_f["Z"] = float(tf21["Z"]) * float(tf9["Z"])
    add_f["C_full"] = float(tf21["C_full"]) * float(tf9["C_full"])
    diff30 = {k: float(tf30[k]) - add_f[k] for k in KEYS}
    chk("n30_full_product_trie_close_to_additive_float",
        all(abs(v) < 1e-9 for v in diff30.values()), diff30)
    chk("n30_Ephi_EC_levels_concatenate_by_factor",
        all(abs(float(a) - float(b)) < 1e-9 for a, b in zip(
            list(tf30["Ephi_levels"]),
            list(tf21["Ephi_levels"]) + list(tf9["Ephi_levels"]))) and
        all(abs(float(a) - float(b)) < 1e-9 for a, b in zip(
            list(tf30["EC"]), list(tf21["EC"]) + list(tf9["EC"]))))
    # Reversed block order full-product trie supports factor-order symmetry.
    D30rev = L.cartesian_D(D9, D21)
    tf30rev = L.trie_float(D30rev, want_levels=True)
    diff30rev = {k: float(tf30rev[k]) - add_f[k] for k in KEYS}
    chk("n30_reversed_block_order_trie_additive_same",
        all(abs(v) < 1e-9 for v in diff30rev.values()), diff30rev)

    dec30 = additive_decimal(["n21", "n9"], dec)
    chk("n30_decimal_additive_close_to_full_product_trie_float",
        all(abs(float(dec30[k]) - float(tf30[k])) < 1e-8 for k in KEYS),
        {k: abs(float(dec30[k]) - float(tf30[k])) for k in KEYS})
    briefR30 = Decimal(A.N30_RECORD["brief_Rphi_decimal180"])
    chk("n30_additive_Rphi_matches_brief_full_token_to_1e-170",
        abs(dec30["R_phi"] - briefR30) < Decimal("1e-170"),
        {"abs_diff": str(abs(dec30["R_phi"] - briefR30))})
    for k, pref in A.N30_RECORD["brief_prefixes"].items():
        chk("n30_additive_%s_matches_brief_prefix" % k,
            near_pref(dec30[k], pref, 4),
            {"own": str(dec30[k])[:60], "brief": pref})
    chk("n30_Rphi_positive_R2_RJ_positive_Rfull_negative",
        dec30["R_phi"] > 0 and dec30["R2"] > 0 and dec30["R_J"] > 0 and
        dec30["R_full"] < 0)
    old30 = Decimal(OLD_N30_RPHI)
    old9 = Decimal(OLD_N9_RPHI)
    old30sq = Decimal(OLD_N30_N15SQ)
    delta_old = old30 - dec30["R_phi"]
    chk("n30_additive_improves_phase87_n30_by_exact_n9_drop",
        delta_old > 0 and
        abs(delta_old - (old9 - dec["n9"]["R_phi"])) < Decimal("1e-170"),
        {"delta": str(delta_old)})
    chk("n30_delta_expected_prefix_0.0080608427398071781",
        str(delta_old).startswith("0.0080608427398071781"),
        str(delta_old)[:50])
    chk("n30_additive_beats_old_n15sq_record",
        dec30["R_phi"] < old30sq,
        {"improvement": str(old30sq - dec30["R_phi"])[:50]})

    # ============ F. n48 = n21 D7721 (+) n18 D2069 (+) K_ORDER ===========
    K48 = blockdiag3(K21, K18, K9)
    R48, piv48 = L.rref_gf7(K48)
    isr48, _ = L.is_rref(K48)
    chk("n48_blockdiag_RREF_rank16_pivots",
        bool(isr48 and np.array_equal(R48, K48)) and len(piv48) == 16 and
        [int(x) for x in piv48] == A.N48_RECORD["pivots"] and
        len(K48[0]) == 48,
        [int(x) for x in piv48])
    chk("n48_D_size_predicted_product_750813203",
        7721 * 2069 * 47 == 750813203 == A.N48_RECORD["D"] and
        len(D21) * len(D18) * len(D9) == 750813203,
        {"D21": int(len(D21)), "D18": int(len(D18)),
         "D9": int(len(D9))})
    conv48 = np.convolve(np.convolve(w21, w18), w9)
    chk("n48_D_weight_hist_factor_convolution",
        len(conv48) == 49 and int(conv48.sum()) == 750813203 and
        int(conv48[0]) == 1 and
        [int(x) for x in conv48] == A.N48_RECORD.get("weight_hist", conv48.tolist()),
        {"hist": [int(x) for x in conv48]})
    rng = np.random.default_rng(np.random.PCG64(SEEDS["kernel_sample"]))
    i21 = rng.integers(0, len(D21), size=2000)
    i18 = rng.integers(0, len(D18), size=2000)
    i9 = rng.integers(0, len(D9), size=2000)
    S48 = np.concatenate([D21[i21], D18[i18], D9[i9]], axis=1)
    chk("n48_sampled_Cartesian_rows_in_kernel",
        bool(np.all((S48.astype(np.int64) @ K48.T) % 7 == 0)),
        {"sample": 2000})
    s48 = sample_hitting([K21, K18, K9], [7, 6, 3], 16,
                         SEEDS["n48_sample"])
    chk("n48_hitting_direct_sum_theorem_and_100k_sample",
        7 ** 16 - 1 == 33232930569600 and s48["all_global_hit"] and
        s48["every_nonzero_block_hits"], s48)
    dec48 = additive_decimal(["n21", "n18", "n9"], dec)
    chk("n48_additive_Rphi_matches_brief_prefix",
        near_pref(dec48["R_phi"], A.N48_RECORD["brief_prefix_Rphi"], 1),
        str(dec48["R_phi"])[:40])
    chk("n48_additive_Rphi_matches_external_full_reference",
        abs(dec48["R_phi"] -
            Decimal(A.N48_RECORD["external_full_R_phi"])) <
        Decimal("1e-150"),
        {"abs_diff": str(abs(dec48["R_phi"] -
                                Decimal(A.N48_RECORD["external_full_R_phi"])))})
    for k, key in [("R2", "external_R2_prefix"),
                   ("R_J", "external_RJ_prefix"),
                   ("R_full", "external_Rfull_prefix"),
                   ("Ea", "external_Ea_prefix"),
                   ("target", "external_target_prefix"),
                   ("C_full", "external_Cfull_prefix")]:
        chk("n48_additive_%s_matches_external_prefix" % k,
            near_pref(dec48[k], A.N48_RECORD[key], 3),
            {"own": str(dec48[k])[:55], "ref": A.N48_RECORD[key]})
    chk("n48_Rphi_positive_R2_RJ_positive_Rfull_negative",
        dec48["R_phi"] > 0 and dec48["R2"] > 0 and dec48["R_J"] > 0 and
        dec48["R_full"] < 0)
    old48 = Decimal(A.N48_RECORD["old_n48_Rphi_float"])
    imp48 = old48 - dec48["R_phi"]
    chk("n48_improves_old_record_by_expected_delta",
        imp48 > 0 and str(imp48).startswith("0.004631223632738"),
        {"improvement": str(imp48)[:50]})

    # ============ G. n51 = n21^2 (+) K_ORDER = n30 (+) n21 ===============
    K51 = blockdiag3(K21, K21, K9)
    R51, piv51 = L.rref_gf7(K51)
    isr51, _ = L.is_rref(K51)
    chk("n51_blockdiag_RREF_rank17_pivots",
        bool(isr51 and np.array_equal(R51, K51)) and len(piv51) == 17 and
        [int(x) for x in piv51] == A.N51_RECORD["pivots"] and
        len(K51[0]) == 51,
        [int(x) for x in piv51])
    chk("n51_D_size_predicted_product_2801850527",
        7721 * 7721 * 47 == 2801850527 == A.N51_RECORD["D"] and
        len(D21) * len(D21) * len(D9) == 2801850527,
        {"D21": int(len(D21)), "D9": int(len(D9))})
    conv51 = np.convolve(np.convolve(w21, w21), w9)
    chk("n51_D_weight_hist_factor_convolution",
        len(conv51) == 52 and int(conv51.sum()) == 2801850527 and
        int(conv51[0]) == 1,
        {"hist": [int(x) for x in conv51]})
    i21a = rng.integers(0, len(D21), size=2000)
    i21b = rng.integers(0, len(D21), size=2000)
    i9b = rng.integers(0, len(D9), size=2000)
    S51 = np.concatenate([D21[i21a], D21[i21b], D9[i9b]], axis=1)
    chk("n51_sampled_Cartesian_rows_in_kernel",
        bool(np.all((S51.astype(np.int64) @ K51.T) % 7 == 0)),
        {"sample": 2000})
    s51 = sample_hitting([K21, K21, K9], [7, 7, 3], 17,
                         SEEDS["n51_sample"])
    chk("n51_hitting_direct_sum_theorem_and_100k_sample",
        7 ** 17 - 1 == 232630513987206 and s51["all_global_hit"] and
        s51["every_nonzero_block_hits"], s51)
    dec51 = additive_decimal(["n21", "n21", "n9"], dec)
    chk("n51_additive_Rphi_matches_brief_prefix",
        near_pref(dec51["R_phi"], A.N51_RECORD["brief_prefix_Rphi"], 1),
        str(dec51["R_phi"])[:40])
    chk("n51_additive_Rphi_matches_external_full_reference",
        abs(dec51["R_phi"] -
            Decimal(A.N51_RECORD["external_full_R_phi"])) <
        Decimal("1e-150"),
        {"abs_diff": str(abs(dec51["R_phi"] -
                                Decimal(A.N51_RECORD["external_full_R_phi"])))})
    for k, key in [("R2", "external_R2_prefix"),
                   ("R_J", "external_RJ_prefix"),
                   ("R_full", "external_Rfull_prefix"),
                   ("Ea", "external_Ea_prefix"),
                   ("target", "external_target_prefix"),
                   ("C_full", "external_Cfull_prefix")]:
        chk("n51_additive_%s_matches_external_prefix" % k,
            near_pref(dec51[k], A.N51_RECORD[key], 3),
            {"own": str(dec51[k])[:55], "ref": A.N51_RECORD[key]})
    chk("n51_Rphi_positive_R2_RJ_positive_Rfull_negative",
        dec51["R_phi"] > 0 and dec51["R2"] > 0 and dec51["R_J"] > 0 and
        dec51["R_full"] < 0)
    old51 = Decimal(A.N51_RECORD["old_additive_DP_min_Rphi_float"])
    imp51 = old51 - dec51["R_phi"]
    chk("n51_improves_old_additive_DP_min_by_expected_delta",
        imp51 > 0 and str(imp51).startswith("0.009106814717143"),
        {"improvement": str(imp51)[:50]})
    # n51 equivalently n30 (+) n21: coordinate-permutation / block regrouping.
    K51b = L.block_diag_product(K30, K21)  # blocks [n21, n9, n21]
    R51b, piv51b = L.rref_gf7(K51b)
    perm = list(range(21)) + list(range(42, 51)) + list(range(21, 42))
    rowperm = list(range(7)) + list(range(14, 17)) + list(range(7, 14))
    chk("n51_equals_n30_plus_n21_by_row_coordinate_permutation_rank17",
        K51b.shape == K51.shape and
        bool(np.array_equal(K51b, K51[np.ix_(rowperm, perm)])) and
        len(piv51b) == 17 and len(R51b) == 17,
        {"piv51b": [int(x) for x in piv51b]})
    dec51b = additive_decimal(["n21", "n9", "n21"], dec)
    chk("n51_n30_plus_n21_additive_metrics_identical",
        all(dec51[k] == dec51b[k] for k in KEYS))

    # ============ H. general propagation formulas and thresholds =========
    rec = {k: Decimal(v) for k, v in A.RECORDS_RPHI.items()}
    r9 = dec["n9"]["R_phi"]
    n21r = dec["n21"]["R_phi"]
    n18r = dec["n18"]["R_phi"]
    n15r = dec["n15"]["R_phi"]
    n30r = dec30["R_phi"]
    n48r = dec48["R_phi"]
    n51r = dec51["R_phi"]
    prop = {
        "new_n9_delta_definitions": (
            "Let K9_new be any verified hitting rank-3 n9 candidate with "
            "R_phi_new and R2_new/RJ_new/Rfull_new from its own kernel D. "
            "All three records use exactly one n9 factor, so their R_phi "
            "all drop by the same Delta = R_phi_current - R_phi_new "
            "(strict improvement iff R_phi_new < R_phi_current). Other "
            "additive metrics change by (factor metric new - current); "
            "Z and C_full change by multiplicative ratio."),
        "n30_from_any_new_n9": {
            "formula": ("K30' = blockdiag(K21, K9_new): rank = 7 + rank(K9_new) "
                        "(=10 if rank 3); pivots = [0,1,2,3,4,7,11] union "
                        "{21 + p : p in pivots(K9_new)}; "
                        "D30' = D21 x D9_new (Cartesian), |D30'| = 7721*|D9_new|; "
                        "weight enumerator = convolution of factor histograms; "
                        "hitting all 7^10-1 = 282,475,248 nonzero words by "
                        "direct-sum theorem."),
            "current_Rphi": str(n30r),
            "threshold_Rphi9_new": str(r9),
            "strict_improvement_iff": "R_phi9_new < " + str(r9),
            "improvement_Rphi_delta": "R_phi9_current - R_phi9_new (same in n30)",
        },
        "n48_from_any_new_n9": {
            "formula": ("K48' = blockdiag(K21, K18, K9_new): rank = 13 + "
                        "rank(K9_new) (=16 if rank 3); pivots = "
                        "[0,1,2,3,4,7,11] union {21+p: p in pivots(K18)} "
                        "union {39+p: p in pivots(K9_new)}; "
                        "D48' = D21 x D18 x D9_new, |D48'| = "
                        "7721*2069*|D9_new|; weight hist = convolution; "
                        "hitting all 7^16-1 = 33,232,930,569,600 nonzero "
                        "words by direct-sum theorem. Equals n39 (+) K9_new "
                        "and n30' (+) n18."),
            "current_Rphi": str(n48r),
            "threshold_Rphi9_new": str(r9),
            "strict_improvement_iff": "R_phi9_new < " + str(r9),
            "improvement_Rphi_delta": "R_phi9_current - R_phi9_new (same in n48)",
        },
        "n51_from_any_new_n9": {
            "formula": ("K51' = blockdiag(K21, K21, K9_new): rank = 14 + "
                        "rank(K9_new) (=17 if rank 3); pivots = "
                        "[0,1,2,3,4,7,11] union {21+p: p in pivots(K21)} "
                        "union {42+p: p in pivots(K9_new)}; "
                        "D51' = D21 x D21 x D9_new, |D51'| = "
                        "7721^2*|D9_new|; weight hist = convolution; "
                        "hitting all 7^17-1 = 232,630,513,987,207 nonzero "
                        "words by direct-sum theorem. Equals n30' (+) n21."),
            "current_Rphi": str(n51r),
            "threshold_Rphi9_new": str(r9),
            "strict_improvement_iff": "R_phi9_new < " + str(r9),
            "improvement_Rphi_delta": "R_phi9_current - R_phi9_new (same in n51)",
        },
        "all_three_improve_together_for_any_lower_valid_n9": {
            "r30_delta": str(n30r - (n21r + r9)),
            "r48_delta": str(n48r - (n21r + n18r + r9)),
            "r51_delta": str(n51r - (2 * n21r + r9)),
            "same_delta": bool(
                abs((n30r - n21r - r9)) < Decimal("1e-170") and
                abs((n48r - n21r - n18r - r9)) < Decimal("1e-170") and
                abs((n51r - 2 * n21r - r9)) < Decimal("1e-170")),
            "caveat": ("Candidate must itself be a valid hitting n9 code; "
                       "check rank, bad=0/342, R2/RJ positivity and Rfull "
                       "sign of the candidate and of the propagated products "
                       "(R2/RJ/Rfull are additive, so a large drop could "
                       "change their signs). D, rank and pivots formulas "
                       "above assume rank(K9_new)=3."),
        },
        "other_products_at_current_K_ORDER": {
            "n18_via_n9_squared": {
                "candidate_Rphi": str(2 * r9),
                "record_n18": str(rec["n18"]),
                "worse_by": str(2 * r9 - rec["n18"]),
                "needs_Rphi9_below": str(rec["n18"] / 2),
                "improves_now": bool(2 * r9 < rec["n18"]),
            },
            "n27_via_n9_cubed": {
                "candidate_Rphi": str(3 * r9),
                "record_n27": str(rec["n27"]),
                "worse_by": str(3 * r9 - rec["n27"]),
                "needs_Rphi9_below": str(rec["n27"] / 3),
                "improves_now": bool(3 * r9 < rec["n27"]),
            },
            "n24_via_n15_plus_n9": {
                "candidate_Rphi": str(n15r + r9),
                "record_n24": str(rec["n24"]),
                "worse_by": str(n15r + r9 - rec["n24"]),
                "needs_Rphi9_below": str(rec["n24"] - n15r),
                "improves_now": bool(n15r + r9 < rec["n24"]),
            },
            "n30_via_n15_squared": {
                "candidate_Rphi": str(2 * n15r),
                "record_n30": str(rec["n30"]),
                "worse_by": str(2 * n15r - rec["n30"]),
                "improves_now": bool(2 * n15r < rec["n30"]),
            },
        },
        "summary": ("Any verified n9 candidate with R_phi below "
                    "0.4189652872167109784... improves n30, n48 and n51 "
                    "simultaneously by the same R_phi delta. At the current "
                    "n9 all other additive products (n9^2 vs n18, n9^3 vs "
                    "n27, n15+n9 vs n24, n15^2 vs n30) remain worse."),
    }
    chk("propagation_same_Rphi_delta_n30_n48_n51",
        prop["all_three_improve_together_for_any_lower_valid_n9"]["same_delta"])
    chk("propagation_current_records_consistent_with_additivity",
        abs(n30r - (n21r + r9)) < Decimal("1e-170") and
        abs(n48r - (n21r + n18r + r9)) < Decimal("1e-170") and
        abs(n51r - (2 * n21r + r9)) < Decimal("1e-170"))
    chk("propagation_only_other_products_worse_at_current_n9",
        all(not v["improves_now"] for v in
            prop["other_products_at_current_K_ORDER"].values()))
    chk("propagation_thresholds_order_n24_lt_n18_lt_n27_lt_current",
        Decimal(prop["other_products_at_current_K_ORDER"]
                ["n24_via_n15_plus_n9"]["needs_Rphi9_below"]) >
        Decimal(prop["other_products_at_current_K_ORDER"]
                ["n18_via_n9_squared"]["needs_Rphi9_below"]) and
        Decimal(prop["other_products_at_current_K_ORDER"]
                ["n24_via_n15_plus_n9"]["needs_Rphi9_below"]) <
        Decimal(prop["other_products_at_current_K_ORDER"]
                ["n27_via_n9_cubed"]["needs_Rphi9_below"]) < r9)

    out = {
        "phase": 90, "member": "c7-e-w3",
        "script": "04_propagation.py",
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "seeds": SEEDS,
        "factors": {"n21": F21, "n15": F15, "n18": F18, "n9": F9},
        "n30": {
            "formula": "n30 = n21 D7721 (+) K_ORDER",
            "rank": 10, "pivots": [int(x) for x in piv30],
            "D": int(D30.shape[0]), "D_formula": "7721*47 = 362887",
            "D_weight_hist": {str(k): int(v) for k, v in wh30.items()},
            "hitting_nonzero": 282475248,
            "hitting_sample": s30,
            "float_full_product_trie": {k: float(tf30[k]) for k in KEYS},
            "float_additive_formula": add_f,
            "float_full_vs_additive_diff": diff30,
            "float_reversed_block_order_diff": diff30rev,
            "decimal180_additive": {k: str(dec30[k]) for k in KEYS},
            "brief_Rphi_token_abs_diff": str(abs(dec30["R_phi"] - briefR30)),
            "old_n30_record_Rphi": OLD_N30_RPHI,
            "delta_vs_old_n30_record": str(delta_old),
            "old_n30_n15sq_Rphi": OLD_N30_N15SQ,
            "improvement_vs_old_n15sq": str(old30sq - dec30["R_phi"]),
            "is_current_n30_record_candidate": True,
            "note": ("Verified additive candidate; direct-sum hitting theorem "
                     "+ 100k sample; materialized n30 D and full-product "
                     "float trie. Finite, not a proof."),
        },
        "n48": {
            "formula": "n48 = n21 D7721 (+) n18 D2069 (+) K_ORDER",
            "rank": 16, "pivots": [int(x) for x in piv48],
            "D": 750813203, "D_formula": "7721*2069*47 = 750813203",
            "D_weight_hist_convolution": [int(x) for x in conv48],
            "D_materialized": False,
            "D_note": ("D48 not materialized (750,813,203 rows); cardinality "
                       "from Cartesian product of verified factor D sets, "
                       "kernel/kernel-consistency checked analytically and "
                       "on sampled Cartesian rows."),
            "hitting_nonzero": 33232930569600,
            "hitting_sample": s48,
            "decimal180_additive": {k: str(dec48[k]) for k in KEYS},
            "brief_prefix_Rphi": A.N48_RECORD["brief_prefix_Rphi"],
            "brief_prefix_match": bool(
                near_pref(dec48["R_phi"],
                          A.N48_RECORD["brief_prefix_Rphi"], 1)),
            "external_full_R_phi_ref": A.N48_RECORD["external_full_R_phi"],
            "external_full_R_phi_abs_diff": str(abs(
                dec48["R_phi"] -
                Decimal(A.N48_RECORD["external_full_R_phi"]))),
            "old_n48_record_Rphi": A.N48_RECORD["old_n48_Rphi_float"],
            "improvement_vs_old_n48": str(imp48),
            "is_current_n48_record_candidate": True,
            "note": ("Additive candidate verified by direct-sum theorem + "
                     "100k sample; huge D not materialized. Finite, not a proof."),
        },
        "n51": {
            "formula": "n51 = n21^2 (+) K_ORDER = n30 (+) n21",
            "rank": 17, "pivots": [int(x) for x in piv51],
            "D": 2801850527, "D_formula": "7721^2*47 = 2801850527",
            "D_weight_hist_convolution": [int(x) for x in conv51],
            "D_materialized": False,
            "D_note": ("D51 not materialized (2,801,850,527 rows); cardinality "
                       "from Cartesian product of verified factor D sets, "
                       "kernel/kernel-consistency checked analytically and "
                       "on sampled Cartesian rows."),
            "hitting_nonzero": 232630513987206,
            "hitting_sample": s51,
            "decimal180_additive": {k: str(dec51[k]) for k in KEYS},
            "brief_prefix_Rphi": A.N51_RECORD["brief_prefix_Rphi"],
            "brief_prefix_match": bool(
                near_pref(dec51["R_phi"],
                          A.N51_RECORD["brief_prefix_Rphi"], 1)),
            "external_full_R_phi_ref": A.N51_RECORD["external_full_R_phi"],
            "external_full_R_phi_abs_diff": str(abs(
                dec51["R_phi"] -
                Decimal(A.N51_RECORD["external_full_R_phi"]))),
            "equivalence_n30_plus_n21_coordinate_permutation": True,
            "equivalence_check_pivots_n30_plus_n21": [int(x) for x in piv51b],
            "old_additive_DP_min_Rphi": A.N51_RECORD[
                "old_additive_DP_min_Rphi_float"],
            "improvement_vs_old_DP_min": str(imp51),
            "is_current_n51_record_candidate": True,
            "note": ("Additive candidate verified by direct-sum theorem + "
                     "100k sample + coordinate-permutation equivalence with "
                     "n30 (+) n21; huge D not materialized. Finite, not a proof."),
        },
        "propagation_formulas_and_thresholds": prop,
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
