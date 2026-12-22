#!/usr/bin/env python3
"""Phase 86 c7-e-w3: independent verification of the CURRENT n12 D153 record.

Brief: runs/phase86/pod_e_entropy/PHASE86_BRIEF.md:
  K12 canonical RREF (rank4, pivots [0,1,2,3], n=12, hitting bad0/2400=7^4-1
  nonzero, D153), Rphi float ~.5590882802896195/.5590882802896152 (brief
  record .5590882802896151), converged Decimal
  .5590882802896152056630725901889..., R2 .3340663669789712,
  RJ .25179456745263584, Rfull -.14440468029020392.

Independent path: own_lib/hit_lib/mitm_lib are this member's own
from-scratch Phase83/84/85 lineage library; no w1/w2/w5 Phase86 code
imported.
  * parse brief + compare with hard-coded transcript;
  * RREF/rank/pivots/nullspace;
  * hitting of all 7^4-1 = 2400 nonzero codewords by THREE independent
    enumerations: (a) own_lib.hitting_brute direct matrix product,
    (b) hit_lib chunked coefficient scan (collects single-hit words),
    (c) 2+2 coefficient half-split broadcast; plus projective-line analysis;
  * exact single-hit (critical) word reconstruction checks;
  * D = K^perp cap {0,+-1}^12 by MITM at splits (6,6),(5,7),(7,5),(4,8),
    (8,4),(3,9),(9,3), a second vectorized MITM implementation, exact
    syndrome-DP histogram, and a fourth full 3^12 scan;
  * exact Decimal-80/120/160 trie metrics, convergence, brief/prior
    agreement (prior = Phase81 c7-e-w3 Decimal102 witness);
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
import baseline_data_12 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE86_BRIEF.md"))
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
    m = re.search(r"K12 canonical RREF[^`]*`(\[\[.*?\]\])`", txt, re.S | re.I)
    assert m is not None, "could not parse K12 from brief"
    raw = json.loads(m.group(1))
    mdec = re.search(r"converged Decimal\s+([0-9.]+)", txt)
    dec = mdec.group(1) if mdec else None
    return np.array(raw, dtype=np.int64), dec, txt


def all_coeffs(m):
    idx = np.arange(7 ** m, dtype=np.int64)
    out = np.empty((len(idx), m), dtype=np.int64)
    z = idx.copy()
    for j in range(m - 1, -1, -1):
        out[:, j] = z % 7
        z //= 7
    return out


def hitting_halfsplit(K, h=2, batch=64):
    """Independent exact hitting enumeration: split coefficients h + (r-h)."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    CA = all_coeffs(h)
    CB = all_coeffs(r - h)
    VA = (CA @ K[:h] % 7).astype(np.int16)
    VB = (CB @ K[h:] % 7).astype(np.int16)
    hist = np.zeros(n + 1, dtype=np.int64)
    hits_by_coord = np.zeros(n, dtype=np.int64)
    zero = 0
    hsum = 0
    for start in range(0, len(VA), batch):
        V = (VA[start:start + batch, None, :] + VB[None, :, :]) % 7
        hm = (V == 3) | (V == 4)
        hs = hm.sum(axis=2, dtype=np.int16)
        hist += np.bincount(hs.ravel(), minlength=n + 1)[: n + 1]
        zero += int(np.sum(hs == 0))
        hsum += int(hs.sum())
        hits_by_coord += hm.sum(axis=(0, 1), dtype=np.int64)
    hist[0] -= 1
    zero -= 1
    total = int(len(VA)) * int(len(VB)) - 1
    assert total == 7 ** r - 1
    return {"bad": int(zero), "hist": hist, "hits_by_coord": hits_by_coord,
            "hit_exact_sum": int(hsum), "total": total}


def prefix_agree(token, ref_dec):
    """Leading significant decimal digits of token equal ref_dec."""
    bd = token.replace("-", "").replace(".", "").lstrip("0")
    rd = format(ref_dec.copy_abs(), "f").replace(".", "").lstrip("0")
    n = 0
    for x, y in zip(bd, rd):
        if x != y:
            break
        n += 1
    return n, len(bd), abs(Decimal(token) - ref_dec)


def hash_rows(D):
    """Stable SHA-256 of sorted signed-integer rows (newline-joined)."""
    D = np.asarray(D, dtype=np.int64)
    keys = L.row_keys_int(D)
    o = np.argsort(keys, kind="stable")
    text = "\n".join(" ".join(str(int(x)) for x in row) for row in D[o])
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def main():
    t_all = time.time()
    getcontext().prec = 220
    raw, brief_dec_token, brief_txt = parse_brief()
    K = raw % 7
    K0 = np.array(A.K12, dtype=np.int64)
    chk("brief_matrix_row_lengths_all_12",
        [len(r) for r in raw.tolist()] == [12] * 4,
        [len(r) for r in raw.tolist()])
    chk("parsed_brief_matrix_equals_hardcoded_K12",
        bool(np.array_equal(K, K0)), {"shape": list(K.shape)})
    chk("matrix_shape_4x12", K.shape == (4, 12), list(K.shape))
    chk("entries_in_F7", bool(np.all((K >= 0) & (K < 7))))
    chk("brief_text_has_expected_tokens",
        all(tok in brief_txt for tok in
            ["K12 canonical RREF", "rank4", "pivots[0,1,2,3]",
             "bad0/2400", "D153", ".5590882802896152056630725901889",
             ".3340663669789712", ".25179456745263584",
             ".14440468029020392", "Decimal", "7721", "1181313",
             "1.5059860904577344"]),
        "tokens checked")

    # ---------------- rank / RREF / nullspace ----------------------------
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    chk("canonical_RREF", bool(isr and np.array_equal(R, K)))
    chk("rank_4", len(piv) == 4, int(len(piv)))
    chk("pivots_0_1_2_3",
        [int(p) for p in piv] == [0, 1, 2, 3], [int(p) for p in piv])
    nB, R2m, pivB, free = L.nullspace_gf7(K, 12)
    chk("nullspace_dim_8", nB.shape == (8, 12), list(nB.shape))
    chk("nullspace_basis_kernel", bool(np.all((nB @ K.T) % 7 == 0)))
    chk("nullspace_rank_8", L.rank_gf7(nB, 12) == 8)
    chk("free_columns_4_to_11", len(free) == 8 and
        [int(c) for c in free] == [4, 5, 6, 7, 8, 9, 10, 11],
        [int(c) for c in free])
    chk("K_rows_distinct_nonzero",
        len({tuple(int(x) for x in r) for r in K.tolist()}) == 4 and
        bool(np.all(np.any(K != 0, axis=1))))

    # ---------------- hitting (three full implementations) ---------------
    hit = H.scan_hitting(K, chunk=200000, collect=True)
    print("hit_lib done bad=%d nonzero=%d crit=%d t=%.1fs" %
          (hit["bad"], hit["nonzero"], len(hit["crit_col"]), hit["secs"]), flush=True)
    hb = L.hitting_brute(K)
    hs = hitting_halfsplit(K, h=2, batch=64)
    hp = L.hitting_projective(K)
    E = A.EXPECTED12
    chk("hitting_hit_lib_bad_0", hit["bad"] == 0, int(hit["bad"]))
    chk("hitting_ownlib_brute_bad_0", hb["bad"] == 0, int(hb["bad"]))
    chk("hitting_halfsplit_bad_0", hs["bad"] == 0, int(hs["bad"]))
    chk("hitting_nonzero_2400",
        int(hit["nonzero"]) == 2400 and int(hs["total"]) == 2400 and
        int(hb["n_nonzero_codewords"]) == 2400,
        [int(hit["nonzero"]), int(hs["total"]), int(hb["n_nonzero_codewords"])])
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
        bool(np.array_equal(hit["hits_by_coord"], hs["hits_by_coord"])),
        [int(x) for x in hs["hits_by_coord"]])
    chk("hitting_two_impl_hit_sum_agree",
        int(hit["hit_exact_sum"]) == int(hs["hit_exact_sum"]) ==
        int(hb["hit_exact_sum"]) == int(E["hit_exact_sum"]),
        int(hs["hit_exact_sum"]))
    chk("hitting_hit_min_1_hit_max_7",
        hit["hit_min"] == 1 and hit["hit_max"] == 7,
        [int(hit["hit_min"]), int(hit["hit_max"])])
    chk("hitting_hits_by_coord_all_uniform_686",
        bool(np.all(hs["hits_by_coord"] == 2 * 7 ** 3)),
        [int(x) for x in hs["hits_by_coord"]])
    chk("projective_lines_400_all_cover_3_classes",
        hp["n_lines"] == (7 ** 4 - 1) // 6 == 400 and
        hp["line_sizes_all_6"] and hp["lines_missing_a_class"] == 0 and
        hp["bad_multiples_formula_sum"] == 0 and
        hp["bad_multiples_brute_sum"] == 0 and
        hp["formula_matches_brute_per_line"], hp)

    # ---------------- critical (single-hit) words ------------------------
    crit_coeff = np.asarray(hit["crit_coeff"], dtype=np.int64)
    crit_val = np.asarray(hit["crit_val"], dtype=np.int64)
    crit_col = np.asarray(hit["crit_col"], dtype=np.int64)
    ncrit = len(crit_col)
    chk("critical_single_hit_words_142", ncrit == 142, int(ncrit))
    Vcrit = (crit_coeff @ K) % 7
    hitmask_c = (Vcrit == 3) | (Vcrit == 4)
    chk("critical_each_has_exactly_one_hit",
        bool(np.all(hitmask_c.sum(axis=1) == 1)))
    chk("critical_each_hit_coord_and_value_match",
        bool(np.array_equal(np.argmax(hitmask_c, axis=1), crit_col)) and
        bool(np.array_equal(Vcrit[np.arange(ncrit), crit_col], crit_val)))
    chk("critical_values_in_3_4",
        bool(np.all((crit_val == 3) | (crit_val == 4))))
    cby = {int(j): int(np.sum(crit_col == j)) for j in range(12)}
    chk("critical_by_coord_equals_pinned",
        cby == {int(k): int(v) for k, v in E["single_hit_by_coord"].items()},
        cby)
    chk("critical_3_4_split_71_71",
        int(np.sum(crit_val == 3)) == 71 and int(np.sum(crit_val == 4)) == 71)
    chk("critical_overlap_with_two_hit_hist",
        int(hit["hit_hist"][1]) == 142 and int(hit["hit_hist"][2]) == 438,
        [int(hit["hit_hist"][1]), int(hit["hit_hist"][2])])
    chk("critical_coefficients_unique_nonzero",
        len({tuple(int(x) for x in r) for r in crit_coeff.tolist()}) == ncrit and
        bool(np.all(np.any(crit_coeff != 0, axis=1))))

    # ---------------- D = K^perp cap {0,+-1}^12 --------------------------
    Ds = {}
    t0 = time.time()
    for split in [(6, 6), (5, 7), (7, 5), (4, 8), (8, 4), (3, 9), (9, 3)]:
        Dm, wtm = L.mitm_D(K, split=split, return_weights=True)
        Ds[split] = Dm
        chk("mitm_split_%d_%d_size_153" % split, Dm.shape == (153, 12),
            list(Dm.shape))
        chk("mitm_split_%d_%d_kernel_exact" % split,
            bool(np.all((Dm.astype(np.int64) @ K.T) % 7 == 0)))
        chk("mitm_split_%d_%d_weight_hist_equals_pinned" % split,
            L.weight_hist(wtm, 12) == {int(k): int(v) for k, v in
                                       E["D_weight_hist"].items()},
            L.weight_hist(wtm, 12))
    D0, wt0 = L.mitm_D(K, split=(6, 6), return_weights=True)
    for split in [(5, 7), (7, 5), (4, 8), (8, 4), (3, 9), (9, 3)]:
        chk("mitm_split_%d_%d_set_equals_6_6" % split,
            L.set_equal_rows(D0, Ds[split]))
    Dfast, wtfast = M.mitm_D_fast(K, split=(6, 6))
    chk("mitm_second_impl_set_equals_ownlib", L.set_equal_rows(D0, Dfast))
    chk("mitm_second_impl_weights_equal", bool(np.array_equal(wt0, wtfast)))
    hdp = L.dp_D_hist(K)
    chk("syndrome_DP_weight_hist_equals_MITM",
        [int(x) for x in hdp] ==
        [int(c) for c in np.bincount(wt0.astype(np.int64), minlength=13)],
        [int(x) for x in hdp])
    tfs = time.time()
    Dfull = L.full_scan_D(K)
    chk("full_3pow12_scan_size_153_set_equals_MITM",
        Dfull.shape == (153, 12) and L.set_equal_rows(D0, Dfull),
        {"seconds": round(time.time() - tfs, 2)})
    D = D0
    chk("D_size_153", D.shape == (153, 12), list(D.shape))
    chk("D_no_duplicate_rows", len(np.unique(L.row_keys_int(D))) == 153)
    chk("D_contains_zero_row", bool(np.any(np.all(D == 0, axis=1))))
    negcode = L.row_keys_int(-D.astype(np.int64))
    chk("D_negation_closed", bool(np.array_equal(np.sort(negcode),
                                                 np.sort(L.row_keys_int(D)))))
    chk("D_kernel_exact", bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
    wh = L.weight_hist(wt0, 12)
    chk("D_weight_hist_equals_pinned",
        wh == {int(k): int(v) for k, v in E["D_weight_hist"].items()}, wh)
    chk("D_weight_sum_153", int(sum(int(k) * v for k, v in wh.items())) ==
        int(wt0.sum()), int(wt0.sum()))
    D_sha = hash_rows(D)
    chk("D_sha256_equals_pinned", D_sha == E["D_sha256_sorted_rows"], D_sha)
    K_sha = hashlib.sha256(json.dumps(K.tolist()).encode("ascii")).hexdigest()
    chk("K_sha256_equals_pinned", K_sha == E["K_sha256"], K_sha)
    print("D done size=%d sha=%s t=%.1fs" %
          (D.shape[0], D_sha[:16], time.time() - t0), flush=True)

    # ---------------- exact Decimal trie metrics -------------------------
    t0 = time.time()
    dec = {}
    for prec in [80, 120, 160]:
        getcontext().prec = prec
        td = L.trie_decimal(D, prec=prec)
        dec[prec] = td
        print("decimal prec=%d done t=%.1fs" % (prec, time.time() - t0), flush=True)
    base = dec[160]
    prec_conv = {}
    for k in KEYS:
        d80_160 = abs(dec[80][k] - dec[160][k])
        d120_160 = abs(dec[120][k] - dec[160][k])
        prec_conv[k] = {"absdiff_80_vs_160": d80_160, "absdiff_120_vs_160": d120_160}
        chk("decimal_converged_%s" % k,
            d80_160 < Decimal("1e-76") and d120_160 < Decimal("1e-116"),
            {"d80_160": str(d80_160), "d120_160": str(d120_160)})
    # compare with prior independent Decimal102 witness (Phase81 w3)
    prior_cmp = {}
    for k, pv in E["prior_decimal102"].items():
        prior = Decimal(pv)
        diff = abs(base[k] - prior)
        prior_cmp[k] = str(diff)
        chk("prior_decimal102_agrees_%s" % k, diff < Decimal("1e-100"), str(diff))
    # brief Decimal token
    agree, toklen, resid = prefix_agree(brief_dec_token, base["R_phi"])
    chk("brief_decimal_token_matches_leading_digits",
        agree >= toklen - 1 and toklen >= 30,
        {"matching_leading_digits": agree, "token_digits": toklen,
         "abs_residual": str(resid)})
    chk("brief_decimal_token_residual_below_1e-29", resid < Decimal("1e-29"),
        str(resid))

    # float trie metrics
    tf = L.trie_float(D, want_levels=True)
    chk("float_metrics_vs_decimal_within_1e-11",
        all(abs(float(tf[k]) - float(base[k])) < 1e-11 for k in KEYS),
        {k: abs(float(tf[k]) - float(base[k])) for k in KEYS})
    brief_cmp = {}
    for k, bv in E["brief_float"].items():
        kk = "R_phi" if k.startswith("R_phi") else k
        exactf = float(base[kk])
        brief_cmp[k] = {
            "brief_float": bv,
            "decimal160_as_float": exactf,
            "absdiff_brief_vs_decimal": abs(bv - exactf),
            "own_float_trie": float(tf[kk]),
            "absdiff_brief_vs_own_float_trie": abs(bv - float(tf[kk])),
        }
    chk("brief_floats_within_3e-13_of_decimal",
        all(v["absdiff_brief_vs_decimal"] < 3e-13 for v in brief_cmp.values()),
        {k: v["absdiff_brief_vs_decimal"] for k, v in brief_cmp.items()})
    chk("own_float_trie_within_3e-13_of_decimal",
        all(abs(float(tf[k]) - float(base[k])) < 3e-13
            for k in ["R_phi", "R2", "R_J", "R_full"]),
        {k: abs(float(tf[k]) - float(base[k])) for k in
         ["R_phi", "R2", "R_J", "R_full"]})

    # identities and proven bounds (Decimal)
    target = base["target"]
    chk("identity_Rphi_plus_target_equals_sum_Ephi",
        abs((base["R_phi"] + target) - sum(base["Ephi_levels"])) <
        Decimal("1e-145"), str(base["R_phi"] + target - sum(base["Ephi_levels"])))
    chk("identity_R2_plus_target_equals_sum_EL",
        abs((base["R2"] + target) - sum(base["EL_levels"])) < Decimal("1e-145"))
    chk("identity_Rphi_le_HminusL_equals_lnZ",
        base["R_phi"] < base["HminusL"] and
        abs(base["HminusL"] - base["Z"].ln()) < Decimal("1e-145"))
    chk("order_Rphi_ge_R2_ge_RJ_ge_0",
        base["R_phi"] >= base["R2"] >= base["R_J"] >= 0)
    chk("Rfull_negative", base["R_full"] < 0)
    chk("Rphi_above_n9_0.429682791149",
        float(base["R_phi"]) > E["n9_best_rphi_float"],
        float(base["R_phi"]) - E["n9_best_rphi_float"])
    chk("all_metrics_ge_minus_target",
        all(base[k] >= -target for k in ["R_phi", "R2", "R_J", "R_full"]))
    chk("Rphi_le_12ln7_minus_target",
        base["R_phi"] <= Decimal(12) * Decimal(7).ln() - target)
    chk("Ea_target_consistent",
        abs(base["target"] - base["Ea"] * (-L.dec_u(160).ln())) <
        Decimal("1e-145"))
    nodes = [int(x) for x in tf["nodes"]]
    chk("trie_nodes_profile_first_injective_level_7",
        nodes == [int(x) for x in E["trie_nodes"]], nodes)
    ephi = [float(x) for x in tf["Ephi_levels"]]
    elv = [float(x) for x in tf["EL_levels"]]
    chk("trie_Ephi_zero_at_level_6_and_from_level_8_on",
        abs(ephi[6]) < 1e-13 and all(abs(x) < 1e-13 for x in ephi[8:]) and
        all(x > 1e-6 for x in ephi[:6]) and ephi[7] > 1e-6, ephi)
    chk("trie_EL_zero_at_level_6_and_from_level_8_on",
        abs(elv[6]) < 1e-13 and all(abs(x) < 1e-13 for x in elv[8:]) and
        all(x > 1e-6 for x in elv[:6]) and elv[7] > 1e-6, elv)
    chk("trie_sum_Ephi_equals_Rphi_plus_target_float",
        abs(sum(ephi) - (float(tf["R_phi"]) + float(tf["target"]))) < 1e-10)

    # ---------------- write outputs --------------------------------------
    dec_str = {k: dstr(base[k], 165) for k in KEYS}
    out = {
        "phase": 86, "member": "c7-e-w3", "script": "01_verify_baseline_86.py",
        "brief_path": BRIEF,
        "seconds": round(time.time() - t_all, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "baseline": {
            "K": K.tolist(),
            "K_sha256": K_sha,
            "is_canonical_RREF": bool(isr),
            "rank": int(len(piv)),
            "pivots": [int(x) for x in piv],
            "nullspace_dim": int(nB.shape[0]),
            "free_columns": [int(x) for x in free],
            "hitting_bad": int(hit["bad"]),
            "hitting_nonzero_codewords": int(hit["nonzero"]),
            "hit_hist": {str(int(i)): int(v) for i, v in enumerate(hit["hit_hist"]) if v},
            "hit_min": int(hit["hit_min"]),
            "hit_max": int(hit["hit_max"]),
            "hit_mean": float(hit["hit_mean"]),
            "hits_by_coord": [int(x) for x in hs["hits_by_coord"]],
            "hit_exact_sum": int(hit["hit_exact_sum"]),
            "projective_lines": int(hp["n_lines"]),
            "projective_all_lines_cover_3_classes": bool(hp["lines_missing_a_class"] == 0),
            "critical_single_hit_words": int(ncrit),
            "critical_by_coord": {str(k): int(v) for k, v in cby.items()},
            "critical_values_3_4": [int(np.sum(crit_val == 3)),
                                    int(np.sum(crit_val == 4))],
            "D": int(D.shape[0]),
            "D_weight_hist": {str(int(k)): int(v) for k, v in wh.items()},
            "D_sha256_sorted_rows": D_sha,
            "D_mitm_splits": ["(6,6)", "(5,7)", "(7,5)", "(4,8)", "(8,4)",
                              "(3,9)", "(9,3)"],
            "D_full_3pow12_scan_equal": True,
            "D_mitm_splits_all_equal": True,
            "D_DP_hist_equal": True,
            "R_phi_decimal160": dec_str["R_phi"],
            "R2_decimal160": dec_str["R2"],
            "R_J_decimal160": dec_str["R_J"],
            "R_full_decimal160": dec_str["R_full"],
            "HminusL_decimal160": dec_str["HminusL"],
            "Ea_decimal160": dec_str["Ea"],
            "target_decimal160": dec_str["target"],
            "Z_decimal160": dec_str["Z"],
            "C_full_decimal160": dec_str["C_full"],
            "decimal80": {k: dstr(dec[80][k], 90) for k in KEYS},
            "decimal120": {k: dstr(dec[120][k], 130) for k in KEYS},
            "precision_convergence": {
                k: {"absdiff_80_vs_160": str(v["absdiff_80_vs_160"]),
                    "absdiff_120_vs_160": str(v["absdiff_120_vs_160"])}
                for k, v in prec_conv.items()},
            "float_trie": {k: float(tf[k]) for k in KEYS},
            "brief_float_comparison": brief_cmp,
            "brief_decimal_token_agreement": {
                "matching_leading_digits": int(agree),
                "token_digits": int(toklen),
                "abs_residual": str(resid)},
            "prior_decimal102_abs_diffs": prior_cmp,
            "trie_nodes_by_level": nodes,
            "Ephi_levels_float": ephi,
            "EL_levels_float": elv,
            "EC_float": [float(x) for x in tf["EC"]],
            "trie_Ephi_positive_levels": [0, 1, 2, 3, 4, 5, 7],
            "trie_Ephi_zero_levels": [6, 8, 9, 10, 11],
            "first_injective_level": 7,
        },
        "checks": CHECKS,
    }
    with open(os.path.join(OUT, "01_verify_baseline.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    with open(os.path.join(OUT, "critical_words.json"), "w") as fh:
        json.dump({
            "phase": 86, "member": "c7-e-w3",
            "note": ("Every nonzero coefficient vector a in F7^4 with exactly one "
                     "coordinate of aK in {3,4}; (coeff, col, val) with val=aK[col]."),
            "n": int(ncrit),
            "coeff": crit_coeff.astype(int).tolist(),
            "col": crit_col.astype(int).tolist(),
            "val": crit_val.astype(int).tolist(),
            "count_by_col": {str(k): int(v) for k, v in cby.items()},
        }, fh)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS  all_ok=%s  seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS), time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
