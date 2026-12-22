#!/usr/bin/env python3
"""Phase 87 c7-e-w3: independent verification of the CURRENT n9 K9 D41 record.

Brief: runs/phase87/pod_e_entropy/PHASE87_BRIEF.md:
  K9 canonical RREF (rank3, pivots [0,1,6], n=9, hitting bad0/342 = 7^3-1
  nonzero, D41), Rphi float .429682791149131, R2 .2614514876514813,
  RJ .20262957313767127, Rfull -.047144442520557384, HminusL .8821039061113567.

Independent path: own_lib/hit_lib/mitm_lib are this member's own
from-scratch Phase67-86 lineage library; no w1/w2/w5 Phase87 code imported.
  * parse brief + compare with hard-coded transcript;
  * RREF / rank / pivots / nullspace;
  * hitting of all 343 coefficient vectors (342 nonzero) by THREE independent
    enumerations + projective-line analysis; rank-3 line-class theorem
    (every projective line covers all 3 value classes) re-derives the hit
    histogram from class sizes;
  * exact single-hit (critical) word reconstruction checks;
  * D = K^perp cap {0,+-1}^9 by MITM at splits (4,5),(5,4),(3,6),(6,3),
    a second vectorized MITM implementation, exact syndrome-DP weight
    histogram, and a full 3^9=19683 scan;
  * exact Decimal-80/120/160 trie metrics, convergence, brief-token residuals;
  * natural-order trie node/level profile.

Writes outputs/01_verify_baseline.json and outputs/critical_words.json.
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
import baseline_data_9 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE87_BRIEF.md"))
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=100):
    return format(x, "." + str(digits) + "g")


def parse_brief():
    with open(BRIEF, "r", encoding="utf-8") as fh:
        txt = fh.read()
    m = re.search(r"K9 canonical RREF[^`]*`(\[\[.*?\]\])`", txt, re.S | re.I)
    assert m is not None, "could not parse K9 from brief"
    raw = json.loads(m.group(1))
    return np.array(raw, dtype=np.int64), txt


def all_coeffs(m):
    idx = np.arange(7 ** m, dtype=np.int64)
    out = np.empty((len(idx), m), dtype=np.int64)
    z = idx.copy()
    for j in range(m - 1, -1, -1):
        out[:, j] = z % 7
        z //= 7
    return out


def hitting_halfsplit(K, h=1):
    """Independent exact hitting enumeration: split coefficients h + (r-h)."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    CA = all_coeffs(h)
    CB = all_coeffs(r - h)
    VA = (CA @ K[:h] % 7).astype(np.int16)
    VB = (CB @ K[h:] % 7).astype(np.int16)
    V = (VA[:, None, :] + VB[None, :, :]) % 7
    hm = (V == 3) | (V == 4)
    hs = hm.sum(axis=2, dtype=np.int16).ravel()
    hist = np.bincount(hs, minlength=n + 1)[: n + 1]
    zero = int(hist[0])
    hist[0] -= 1
    zero -= 1
    hits_by_coord = hm.sum(axis=(0, 1), dtype=np.int64)
    total = len(VA) * len(VB) - 1
    assert total == 7 ** r - 1
    return {"bad": zero, "hist": hist, "hits_by_coord": hits_by_coord,
            "hit_exact_sum": int(hs.sum()), "total": int(total)}


def line_class_histogram(K):
    """Rank-3 line theorem: every projective line L=<v> has 6 multiples cv;
    for each nonzero value class P among v's coordinates, hits(cv)=n_P for
    the two c sending P to {+-3}; the other c are bad (0 hits).  Hitting all
    342 words iff every line covers all 3 value classes.  Return class masks
    and reconstructed hit histogram."""
    K = np.asarray(K, dtype=np.int64) % 7
    coeffs = L.coefficient_vectors(3)
    first = np.argmax(coeffs != 0, axis=1)
    invf = np.array([L._inv7(int(x)) for x in
                     coeffs[np.arange(len(coeffs)), first]], dtype=np.int64)
    rep = (coeffs * invf[:, None]) % 7
    u = np.unique(rep, axis=0)
    cls = {1: 1, 6: 1, 2: 2, 5: 2, 3: 3, 4: 3}
    hist = {}
    masks = []
    for row in u:
        v = (row @ K) % 7
        counts = {1: 0, 2: 0, 3: 0}
        for x in v:
            if x:
                counts[cls[int(x)]] += 1
        mask = 0
        for c in (1, 2, 3):
            if counts[c] > 0:
                mask |= 1 << (c - 1)
                hist[counts[c]] = hist.get(counts[c], 0) + 2
        masks.append(mask)
    masks = np.array(masks, dtype=np.int64)
    return {"n_lines": int(len(u)), "masks": masks,
            "all_cover_3_classes": bool(np.all(masks == 0b111)),
            "reconstructed_hit_hist": hist}


def prefix_agree(token, ref_dec):
    bd = token.replace("-", "").replace(".", "").lstrip("0")
    rd = format(ref_dec.copy_abs(), "f").replace(".", "").lstrip("0")
    n = 0
    for x, y in zip(bd, rd):
        if x != y:
            break
        n += 1
    return n, len(bd), abs(Decimal(token) - ref_dec)


def hash_rows(D):
    D = np.asarray(D, dtype=np.int64)
    keys = L.row_keys_int(D)
    o = np.argsort(keys, kind="stable")
    text = "\n".join(" ".join(str(int(x)) for x in row) for row in D[o])
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def main():
    t_all = time.time()
    getcontext().prec = 220
    raw, brief_txt = parse_brief()
    K = raw % 7
    K0 = np.array(A.K9, dtype=np.int64)
    E = A.EXPECTED9
    chk("brief_matrix_row_lengths_all_9",
        [len(r) for r in raw.tolist()] == [9] * 3,
        [len(r) for r in raw.tolist()])
    chk("parsed_brief_matrix_equals_hardcoded_K9",
        bool(np.array_equal(K, K0)), {"shape": list(K.shape)})
    chk("matrix_shape_3x9", K.shape == (3, 9), list(K.shape))
    chk("entries_in_F7", bool(np.all((K >= 0) & (K < 7))))
    chk("brief_text_has_expected_tokens",
        all(tok in brief_txt for tok in
            ["K9 canonical RREF", "rank3,pivots[0,1,6]", "bad0/342", "D41",
             ".429682791149131", ".2614514876514813", ".20262957313767127",
             ".047144442520557384", "Decimal", "7721", "n30", "n15"]),
        "tokens checked")

    # ---------------- rank / RREF / nullspace ----------------------------
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    chk("canonical_RREF", bool(isr and np.array_equal(R, K)))
    chk("rank_3", len(piv) == 3, int(len(piv)))
    chk("pivots_0_1_6",
        [int(p) for p in piv] == [0, 1, 6], [int(p) for p in piv])
    nB, R2m, pivB, free = L.nullspace_gf7(K, 9)
    chk("nullspace_dim_6", nB.shape == (6, 9), list(nB.shape))
    chk("nullspace_basis_kernel", bool(np.all((nB @ K.T) % 7 == 0)))
    chk("nullspace_rank_6", L.rank_gf7(nB, 9) == 6)
    chk("free_columns_pinned", [int(c) for c in free] == [2, 3, 4, 5, 7, 8],
        [int(c) for c in free])
    chk("K_rows_distinct_nonzero",
        len({tuple(int(x) for x in r) for r in K.tolist()}) == 3 and
        bool(np.all(np.any(K != 0, axis=1))))
    chk("K_sha256_equals_pinned",
        hashlib.sha256(json.dumps(K.tolist()).encode("ascii")).hexdigest() ==
        E["K_sha256"])

    # ---------------- hitting (three full implementations) ---------------
    hit = H.scan_hitting(K, chunk=200000, collect=True)
    hb = L.hitting_brute(K)
    hs = hitting_halfsplit(K, h=1)
    hp = L.hitting_projective(K)
    lc = line_class_histogram(K)
    chk("hitting_hit_lib_bad_0", hit["bad"] == 0, int(hit["bad"]))
    chk("hitting_ownlib_brute_bad_0", hb["bad"] == 0, int(hb["bad"]))
    chk("hitting_halfsplit_bad_0", hs["bad"] == 0, int(hs["bad"]))
    chk("hitting_nonzero_342",
        int(hit["nonzero"]) == 342 and int(hs["total"]) == 342 and
        int(hb["n_nonzero_codewords"]) == 342,
        [int(hit["nonzero"]), int(hs["total"]),
         int(hb["n_nonzero_codewords"])])
    chk("hitting_three_impl_hist_agree",
        [int(x) for x in hit["hit_hist"]] ==
        [int(x) for x in hs["hist"][: len(hit["hit_hist"])]] and
        {int(k): int(v) for k, v in hb["hit_hist"].items()} ==
        {int(k): int(v) for k, v in enumerate(hit["hit_hist"]) if v},
        {"sum": int(hit["hit_hist"].sum())})
    chk("hitting_hit_hist_equals_pinned",
        {int(k): int(v) for k, v in enumerate(hit["hit_hist"]) if v} ==
        {int(k): int(v) for k, v in E["hit_hist"].items()},
        [int(x) for x in hit["hit_hist"]])
    chk("hitting_two_impl_hits_by_coord_agree",
        bool(np.array_equal(hit["hits_by_coord"], hs["hits_by_coord"])))
    chk("hitting_hits_by_coord_all_98",
        bool(np.all(hs["hits_by_coord"] == 2 * 7 ** 2)),
        [int(x) for x in hs["hits_by_coord"]])
    chk("hitting_three_impl_hit_sum_882",
        int(hit["hit_exact_sum"]) == int(hs["hit_exact_sum"]) ==
        int(hb["hit_exact_sum"]) == 882,
        int(hs["hit_exact_sum"]))
    chk("hitting_hit_min_1_hit_max_6",
        hit["hit_min"] == 1 and hit["hit_max"] == 6,
        [int(hit["hit_min"]), int(hit["hit_max"])])
    chk("projective_lines_57_all_cover_3_classes",
        hp["n_lines"] == (7 ** 3 - 1) // 6 == 57 and
        hp["line_sizes_all_6"] and hp["lines_missing_a_class"] == 0 and
        hp["bad_multiples_formula_sum"] == 0 and
        hp["bad_multiples_brute_sum"] == 0 and
        hp["formula_matches_brute_per_line"], hp)
    chk("rank3_line_class_theorem_rederives_hit_hist",
        lc["n_lines"] == 57 and lc["all_cover_3_classes"] and
        lc["reconstructed_hit_hist"] == E["hit_hist"],
        lc["reconstructed_hit_hist"])

    # ---------------- critical (single-hit) words ------------------------
    crit_coeff = np.asarray(hit["crit_coeff"], dtype=np.int64)
    crit_val = np.asarray(hit["crit_val"], dtype=np.int64)
    crit_col = np.asarray(hit["crit_col"], dtype=np.int64)
    ncrit = len(crit_col)
    Vcrit = (crit_coeff @ K) % 7
    hitmask_c = (Vcrit == 3) | (Vcrit == 4)
    chk("critical_single_hit_words_60", ncrit == 60, int(ncrit))
    chk("critical_each_has_exactly_one_hit",
        bool(np.all(hitmask_c.sum(axis=1) == 1)))
    chk("critical_each_hit_coord_and_value_match",
        bool(np.array_equal(np.argmax(hitmask_c, axis=1), crit_col)) and
        bool(np.array_equal(Vcrit[np.arange(ncrit), crit_col], crit_val)))
    chk("critical_values_in_3_4",
        bool(np.all((crit_val == 3) | (crit_val == 4))))
    cby = {int(j): int(np.sum(crit_col == j)) for j in range(9)}
    chk("critical_by_coord_equals_pinned",
        cby == {int(k): int(v) for k, v in E["critical_by_coord"].items()},
        cby)
    chk("critical_3_4_split_30_30",
        int(np.sum(crit_val == 3)) == 30 and
        int(np.sum(crit_val == 4)) == 30)
    chk("critical_overlap_with_two_hit_hist",
        int(hit["hit_hist"][1]) == 60 and int(hit["hit_hist"][2]) == 102,
        [int(hit["hit_hist"][1]), int(hit["hit_hist"][2])])
    chk("critical_coefficients_unique_nonzero",
        len({tuple(int(x) for x in r) for r in crit_coeff.tolist()}) == ncrit
        and bool(np.all(np.any(crit_coeff != 0, axis=1))))
    ranks = []
    for j in range(9):
        sel = crit_col == j
        B, pv = L.rref_gf7(crit_coeff[sel])
        ranks.append(int(len(pv)))
    chk("critical_Ej_ranks_pinned", ranks == E["critical_ranks"], ranks)

    # ---------------- D = K^perp cap {0,+-1}^9 ----------------------------
    Ds = {}
    t0 = time.time()
    for split in [(4, 5), (5, 4), (3, 6), (6, 3)]:
        Dm, wtm = L.mitm_D(K, split=split, return_weights=True)
        Ds[split] = Dm
        chk("mitm_split_%d_%d_size_41" % split, Dm.shape == (41, 9),
            list(Dm.shape))
        chk("mitm_split_%d_%d_kernel_exact" % split,
            bool(np.all((Dm.astype(np.int64) @ K.T) % 7 == 0)))
        chk("mitm_split_%d_%d_weight_hist_equals_pinned" % split,
            L.weight_hist(wtm, 9) ==
            {int(k): int(v) for k, v in E["D_weight_hist"].items()},
            L.weight_hist(wtm, 9))
    D0, wt0 = L.mitm_D(K, split=(4, 5), return_weights=True)
    for split in [(5, 4), (3, 6), (6, 3)]:
        chk("mitm_split_%d_%d_set_equals_4_5" % split,
            L.set_equal_rows(D0, Ds[split]))
    Dfast, wtfast = M.mitm_D_fast(K, split=(4, 5))
    chk("mitm_second_impl_set_equals_ownlib", L.set_equal_rows(D0, Dfast))
    chk("mitm_second_impl_weights_equal", bool(np.array_equal(wt0, wtfast)))
    hdp = L.dp_D_hist(K)
    chk("syndrome_DP_weight_hist_equals_MITM",
        [int(x) for x in hdp] ==
        [int(c) for c in np.bincount(wt0.astype(np.int64), minlength=10)],
        [int(x) for x in hdp])
    tfs = time.time()
    Dfull = L.full_scan_D(K)
    chk("full_3pow9_scan_size_41_set_equals_MITM",
        Dfull.shape == (41, 9) and L.set_equal_rows(D0, Dfull),
        {"seconds": round(time.time() - tfs, 2)})
    D = D0
    chk("D_size_41", D.shape == (41, 9), list(D.shape))
    chk("D_no_duplicate_rows", len(np.unique(L.row_keys_int(D))) == 41)
    chk("D_contains_zero_row", bool(np.any(np.all(D == 0, axis=1))))
    negcode = L.row_keys_int(-D.astype(np.int64))
    chk("D_negation_closed", bool(np.array_equal(np.sort(negcode),
                                                 np.sort(L.row_keys_int(D)))))
    chk("D_kernel_exact", bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
    wh = L.weight_hist(wt0, 9)
    chk("D_weight_hist_equals_pinned",
        wh == {int(k): int(v) for k, v in E["D_weight_hist"].items()}, wh)
    chk("D_weight_sum_256",
        int(sum(int(k) * v for k, v in wh.items())) == 256 == int(wt0.sum()),
        int(wt0.sum()))
    D_sha = hash_rows(D)
    chk("D_sha256_equals_pinned", D_sha == E["D_sha256_sorted_rows"], D_sha)
    print("D done size=%d sha=%s t=%.2fs" %
          (D.shape[0], D_sha[:16], time.time() - t0), flush=True)

    # ---------------- exact Decimal trie metrics -------------------------
    t0 = time.time()
    dec = {}
    for prec in [80, 120, 160]:
        getcontext().prec = prec
        dec[prec] = L.trie_decimal(D, prec=prec)
    base = dec[160]
    prec_conv = {}
    for k in KEYS:
        d80_160 = abs(dec[80][k] - dec[160][k])
        d120_160 = abs(dec[120][k] - dec[160][k])
        prec_conv[k] = {"absdiff_80_vs_160": d80_160,
                        "absdiff_120_vs_160": d120_160}
        chk("decimal_converged_%s" % k,
            d80_160 < Decimal("1e-76") and d120_160 < Decimal("1e-116"),
            {"d80_160": str(d80_160), "d120_160": str(d120_160)})
    # pinned Decimal160 from baseline_data_9
    pin_diff = {k: str(abs(base[k] - Decimal(E["decimal160"][k])))
                for k in KEYS}
    chk("decimal160_all_keys_match_pinned_exactly",
        all(abs(base[k] - Decimal(E["decimal160"][k])) < Decimal("1e-150")
            for k in KEYS), pin_diff)
    # float trie metrics
    tf = L.trie_float(D, want_levels=True)
    chk("float_metrics_vs_decimal_within_1e-14",
        all(abs(float(tf[k]) - float(base[k])) < 1e-14 for k in KEYS),
        {k: abs(float(tf[k]) - float(base[k])) for k in KEYS})
    # brief float tokens: residual against exact Decimal conversion
    brief_cmp = {}
    for k, bv in E["brief_float"].items():
        exact_dec = base[k]
        resid = abs(Decimal(repr(bv)) - exact_dec)
        brief_cmp[k] = {
            "brief_float": bv,
            "decimal160_as_float": float(exact_dec),
            "absdiff_brief_vs_decimal": float(resid),
            "own_float_trie": float(tf[k]),
            "absdiff_brief_vs_own_float_trie": abs(bv - float(tf[k])),
        }
    chk("brief_floats_within_5e-15_of_decimal",
        all(v["absdiff_brief_vs_decimal"] < 5e-15
            for v in brief_cmp.values()),
        {k: v["absdiff_brief_vs_decimal"] for k, v in brief_cmp.items()})
    chk("own_float_trie_within_2e-15_of_decimal",
        all(abs(float(tf[k]) - float(base[k])) < 2e-15
            for k in ["R_phi", "R2", "R_J", "R_full"]),
        {k: abs(float(tf[k]) - float(base[k])) for k in
         ["R_phi", "R2", "R_J", "R_full"]})
    agree, toklen, resid = prefix_agree(E["brief_decimal_rphi_prefix"],
                                        base["R_phi"])
    chk("brief_decimal_token_matches_leading_digits",
        agree >= 10 and abs(resid) < Decimal("1e-14"),
        {"matching_leading_digits": agree, "token_digits": toklen,
         "abs_residual": str(resid)})

    # identities and proven bounds (Decimal)
    target = base["target"]
    chk("identity_Rphi_plus_target_equals_sum_Ephi",
        abs((base["R_phi"] + target) - sum(base["Ephi_levels"])) <
        Decimal("1e-145"),
        str(base["R_phi"] + target - sum(base["Ephi_levels"])))
    chk("identity_R2_plus_target_equals_sum_EL",
        abs((base["R2"] + target) - sum(base["EL_levels"])) <
        Decimal("1e-145"))
    chk("identity_Rphi_le_HminusL_equals_lnZ",
        base["R_phi"] < base["HminusL"] and
        abs(base["HminusL"] - base["Z"].ln()) < Decimal("1e-145"))
    chk("order_Rphi_ge_R2_ge_RJ_ge_0",
        base["R_phi"] >= base["R2"] >= base["R_J"] >= 0)
    chk("Rfull_negative", base["R_full"] < 0)
    chk("all_metrics_ge_minus_target",
        all(base[k] >= -target for k in ["R_phi", "R2", "R_J", "R_full"]))
    chk("Rphi_le_9ln7_minus_target",
        base["R_phi"] <= Decimal(9) * Decimal(7).ln() - target)
    u160 = L.dec_u(160)
    chk("Ea_target_consistent",
        abs(base["target"] - base["Ea"] * (-u160.ln())) < Decimal("1e-145"))
    nodes = [int(x) for x in tf["nodes"]]
    chk("trie_nodes_profile_pinned", nodes == E["trie_nodes"], nodes)
    ephi = [float(x) for x in tf["Ephi_levels"]]
    elv = [float(x) for x in tf["EL_levels"]]
    chk("trie_Ephi_positive_levels_0_to_4_zero_5_to_8",
        all(ephi[i] > 1e-6 for i in range(5)) and
        all(abs(x) < 1e-13 for x in ephi[5:]), ephi)
    chk("trie_EL_positive_levels_0_to_4_zero_5_to_8",
        all(elv[i] > 1e-6 for i in range(5)) and
        all(abs(x) < 1e-13 for x in elv[5:]), elv)
    chk("trie_sum_Ephi_equals_Rphi_plus_target_float",
        abs(sum(ephi) - (float(tf["R_phi"]) + float(tf["target"]))) < 1e-12)

    out = {
        "phase": 87, "member": "c7-e-w3",
        "script": "01_verify_baseline_9.py",
        "brief_path": BRIEF,
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "baseline": {
            "K": K.tolist(),
            "K_sha256": E["K_sha256"],
            "is_canonical_RREF": bool(isr),
            "rank": int(len(piv)),
            "pivots": [int(x) for x in piv],
            "nullspace_dim": int(nB.shape[0]),
            "free_columns": [int(x) for x in free],
            "hitting_bad": 0,
            "hitting_nonzero_codewords": 342,
            "hit_hist": {str(int(i)): int(v)
                         for i, v in enumerate(hit["hit_hist"]) if v},
            "hit_min": 1, "hit_max": 6,
            "hit_mean": 882 / 342,
            "hits_by_coord": [98] * 9,
            "hit_exact_sum": 882,
            "projective_lines": 57,
            "rank3_line_class_theorem_all_lines_cover_3_classes": True,
            "rank3_line_class_theorem_rederives_hit_hist": True,
            "critical_single_hit_words": 60,
            "critical_by_coord": {str(k): int(v) for k, v in cby.items()},
            "critical_values_3_4": [30, 30],
            "critical_Ej_ranks": ranks,
            "D": 41,
            "D_weight_hist": {str(int(k)): int(v) for k, v in wh.items()},
            "D_weight_sum": 256,
            "D_sha256_sorted_rows": D_sha,
            "D_mitm_splits": ["(4,5)", "(5,4)", "(3,6)", "(6,3)"],
            "D_full_3pow9_scan_equal": True,
            "D_DP_hist_equal": True,
            "R_phi_decimal160": dstr(base["R_phi"], 170),
            "R2_decimal160": dstr(base["R2"], 170),
            "R_J_decimal160": dstr(base["R_J"], 170),
            "R_full_decimal160": dstr(base["R_full"], 170),
            "HminusL_decimal160": dstr(base["HminusL"], 170),
            "Ea_decimal160": dstr(base["Ea"], 170),
            "target_decimal160": dstr(base["target"], 170),
            "Z_decimal160": dstr(base["Z"], 170),
            "C_full_decimal160": dstr(base["C_full"], 170),
            "decimal80": {k: dstr(dec[80][k], 90) for k in KEYS},
            "decimal120": {k: dstr(dec[120][k], 130) for k in KEYS},
            "precision_convergence": {
                k: {"absdiff_80_vs_160": str(v["absdiff_80_vs_160"]),
                    "absdiff_120_vs_160": str(v["absdiff_120_vs_160"])}
                for k, v in prec_conv.items()},
            "float_trie": {k: float(tf[k]) for k in KEYS},
            "decimal160_as_float": {k: float(base[k]) for k in KEYS},
            "brief_float_comparison": brief_cmp,
            "brief_decimal_token_agreement": {
                "matching_leading_digits": int(agree),
                "token_digits": int(toklen),
                "abs_residual": str(resid)},
            "trie_nodes_by_level": nodes,
            "first_injective_level": 4,
            "Ephi_levels_float": ephi,
            "EL_levels_float": elv,
            "EC_float": [float(x) for x in tf["EC"]],
            "Ephi_positive_levels": [0, 1, 2, 3, 4],
            "Ephi_zero_levels": [5, 6, 7, 8],
        },
        "checks": CHECKS,
    }
    with open(os.path.join(OUT, "01_verify_baseline.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    with open(os.path.join(OUT, "critical_words.json"), "w") as fh:
        json.dump({
            "phase": 87, "member": "c7-e-w3",
            "note": ("Every nonzero coefficient vector a in F7^3 with exactly "
                     "one coordinate of aK in {3,4}; (coeff, col, val)."),
            "n": int(ncrit),
            "coeff": crit_coeff.astype(int).tolist(),
            "col": crit_col.astype(int).tolist(),
            "val": crit_val.astype(int).tolist(),
            "count_by_col": {str(k): int(v) for k, v in cby.items()},
        }, fh)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS  all_ok=%s  seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
