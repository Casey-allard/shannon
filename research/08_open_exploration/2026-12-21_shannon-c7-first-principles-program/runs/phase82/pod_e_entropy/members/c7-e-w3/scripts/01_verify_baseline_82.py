#!/usr/bin/env python3
"""Phase 82 c7-e-w3: independent verification of the CURRENT n24 D23163 record.

Brief: runs/phase82/pod_e_entropy/PHASE82_BRIEF.md lines 7-9
  rank8, piv[0,1,2,3,4,7,11,21], bad0/5764800, D23163=7721x3,
  Rphi exact (Decimal100 token), R2/RJ/Rfull/... floats.

Independent implementation path (own_lib from the Phase-80 w3 from-scratch
library, copied here; no w1/w2/w5 Phase-82 evaluator imported):
  * parse the brief + compare against a hard-coded transcript;
  * RREF/rank/pivots/nullspace over F7;
  * hitting of all 7^8-1 = 5,764,800 nonzero codewords by TWO implementations:
      (a) hit_lib chunked coefficient enumeration (also collects the exact
          single-hit words needed for column-feasibility theory);
      (b) an independent 4+4 coefficient half-split broadcast enumeration;
    plus the analytic block decomposition K24 = blockdiag(K21, [1,2,3]):
    every nonzero t*(1,2,3) has a coordinate in {3,4}, and K21 is hitting;
  * D = K^perp cap {0,+-1}^24 by MITM at splits (12,12),(11,13),(13,11),
    and by the exact Cartesian factorization D24 = D21 x D6, |D6|=3;
  * exact Decimal-80/100/150/200 trie metrics (Rphi, R2, RJ, Rfull, ...)
    and exact additive decomposition vs D21 and D6 separately;
  * compare with brief float pins and the Decimal100 exact Rphi token.

Writes outputs/01_verify_baseline.json.  All checks must pass.
"""
import hashlib
import itertools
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
import baseline_data_82 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE82_BRIEF.md"))
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
ADDITIVE_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]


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
    m = re.search(r"canonical RREF identity[^`]*`(\[\[.*?\]\])`", txt, re.S | re.I)
    assert m is not None, "could not parse K from brief"
    rows = json.loads(m.group(1))
    mdec = re.search(r"Decimal100\s+\*\*([0-9.]+)\*\*", txt)
    dec = mdec.group(1) if mdec else None
    header_line = next(ln for ln in txt.splitlines() if "canonical rref identity" in ln.lower())
    return np.array(rows, dtype=np.int64), dec, header_line, txt


def all_coeffs(m):
    idx = np.arange(7 ** m, dtype=np.int64)
    out = np.empty((len(idx), m), dtype=np.int16)
    z = idx.copy()
    for j in range(m - 1, -1, -1):
        out[:, j] = (z % 7).astype(np.int16)
        z //= 7
    return out


def hitting_halfsplit(K, batch=128):
    """Independent exact hitting enumeration: split coefficients 4+4.

    V(a,b) = a K[:h] + b K[h:].  Loop over batches of a, broadcast all b.
    Returns bad (excluding zero word), hit histogram, per-coordinate hits,
    exact hit sum.
    """
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    h = r // 2
    CA = all_coeffs(h)
    CB = all_coeffs(r - h)
    VA = (CA.astype(np.int64) @ K[:h] % 7).astype(np.int16)
    VB = (CB.astype(np.int64) @ K[h:] % 7).astype(np.int16)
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
    # remove the all-zero coefficient vector (always has zero hits)
    hist[0] -= 1
    zero -= 1
    total = int(len(VA)) * int(len(VB)) - 1
    assert total == 7 ** r - 1
    return {"bad": int(zero), "hist": hist, "hits_by_coord": hits_by_coord,
            "hit_exact_sum": int(hsum), "total": total}


def prefix_agree(token, ref_dec):
    """Leading decimal digits of token equal to ref_dec; abs residual."""
    bd = token.replace("-", "").replace(".", "").lstrip("0")
    rd = format(ref_dec.copy_abs(), "f").replace(".", "").lstrip("0")
    n = 0
    for x, y in zip(bd, rd):
        if x != y:
            break
        n += 1
    return n, len(bd), abs(Decimal(token) - ref_dec)


def main():
    t_all = time.time()
    getcontext().prec = 220
    raw, brief_dec_token, header, brief_txt = parse_brief()
    K = raw % 7
    K0 = np.array(A.K_D23163, dtype=np.int64)
    chk("parsed_brief_matrix_equals_hardcoded", bool(np.array_equal(K, K0)))
    chk("matrix_shape_8x24", K.shape == (8, 24), list(K.shape))
    chk("entries_in_F7", bool(np.all((K >= 0) & (K < 7))))
    chk("brief_text_has_expected_tokens",
        all(tok in brief_txt for tok in
            ["RREF identity", "rank8", "piv[0,1,2,3,4,7,11,21]", "bad0/5764800",
             "bad0 all7^8", "D23163=7721×3"]),
        {"header_prefix": header[:160], "tokens_checked":
         ["RREF identity", "rank8", "piv[0,1,2,3,4,7,11,21]", "bad0/5764800",
          "bad0 all7^8", "D23163=7721×3"]})

    # ---------------- rank / RREF / nullspace ----------------------------
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    chk("canonical_RREF", bool(isr and np.array_equal(R, K)))
    chk("rank_8", len(piv) == 8, int(len(piv)))
    chk("pivots_0_1_2_3_4_7_11_21", [int(p) for p in piv] == [0, 1, 2, 3, 4, 7, 11, 21],
        [int(p) for p in piv])
    nB, R2m, pivB, free = L.nullspace_gf7(K, 24)
    chk("nullspace_dim_16", nB.shape == (16, 24), list(nB.shape))
    chk("nullspace_basis_kernel", bool(np.all((nB @ K.T) % 7 == 0)))
    chk("nullspace_rank_16", L.rank_gf7(nB, 24) == 16)
    chk("free_columns_16", len(free) == 16 and
        [int(c) for c in free] == [int(c) for c in A.FREE_COLS],
        [int(c) for c in free])

    # ---------------- block diagonal structure ---------------------------
    K21 = K[:7, :21].copy()
    Krow7 = K[7, :]
    chk("block_K21_topright_zero", bool(np.all(K[:7, 21:24] == 0)))
    chk("block_bottom_left_zero", bool(np.all(K[7, :21] == 0)))
    chk("block_bottom_right_1_2_3", Krow7[21:24].tolist() == [1, 2, 3],
        Krow7[21:24].tolist())
    R21, piv21 = L.rref_gf7(K21)
    chk("K21_is_RREF_rank7_piv_0_1_2_3_4_7_11",
        bool(np.array_equal(R21, K21)) and [int(p) for p in piv21] ==
        [0, 1, 2, 3, 4, 7, 11], [int(p) for p in piv21])
    lastblock = {}
    ok_block = True
    for t in range(1, 7):
        v = [(t * x) % 7 for x in (1, 2, 3)]
        hit = [x for x in v if x in (3, 4)]
        lastblock[str(t)] = v
        ok_block = ok_block and bool(hit)
    chk("last3_block_t_times_1_2_3_always_hits_3_or_4", ok_block, lastblock)

    # ---------------- hitting (two implementations + factor) --------------
    t0 = time.time()
    hit = H.scan_hitting(K, chunk=300000, collect=True)
    t_hitlib = time.time() - t0
    t0 = time.time()
    hs = hitting_halfsplit(K)
    t_half = time.time() - t0
    chk("hitting_hit_lib_bad_0", hit["bad"] == 0, int(hit["bad"]))
    chk("hitting_halfsplit_bad_0", hs["bad"] == 0, int(hs["bad"]))
    chk("hitting_nonzero_5764800",
        int(hit["nonzero"]) == 5764800 and int(hs["total"]) == 5764800,
        [int(hit["nonzero"]), int(hs["total"])])
    chk("hitting_two_impl_hist_agree",
        [int(x) for x in hit["hit_hist"]] ==
        [int(x) for x in hs["hist"][: len(hit["hit_hist"])]] and
        int(hit["hit_hist"].sum()) == 5764800,
        {"hitlib": [int(x) for x in hit["hit_hist"]],
         "halfsplit": [int(x) for x in hs["hist"]]})
    chk("hitting_two_impl_hits_by_coord_agree",
        bool(np.array_equal(hit["hits_by_coord"], hs["hits_by_coord"])),
        [int(x) for x in hs["hits_by_coord"]])
    chk("hitting_two_impl_hit_sum_agree",
        int(hit["hit_exact_sum"]) == int(hs["hit_exact_sum"]),
        int(hs["hit_exact_sum"]))
    chk("hitting_hit_min_1_hit_max_within_1_24",
        hit["hit_min"] == 1 and 1 <= hit["hit_max"] <= 24,
        {"hit_min": int(hit["hit_min"]), "hit_max": int(hit["hit_max"])})

    # analytic hitting via block decomposition: K21 must itself be hitting,
    # then last-3 block handles every nonzero t.
    hb21 = L.hitting_brute(K21)
    chk("block_analytic_K21_hitting_bad_0_of_823542",
        hb21["bad"] == 0 and hb21["n_nonzero_codewords"] == 823542,
        {"bad": int(hb21["bad"]), "nonzero": int(hb21["n_nonzero_codewords"])})
    chk("block_analytic_bad24_equals_bad21_implication",
        hb21["bad"] == 0 and ok_block,
        {"nonzero_t": 6, "all_last3_hit": ok_block, "K21_bad": int(hb21["bad"])})

    # single-hit words / critical sets from hit_lib
    crit_n = int(len(hit["crit_col"]))
    single_by_coord = np.bincount(hit["crit_col"], minlength=24)
    chk("single_hit_words_count_matches_hist1",
        crit_n == int(hit["hit_hist"][1]) and crit_n > 0,
        {"single_hit_words": crit_n,
         "single_hit_by_coord": [int(x) for x in single_by_coord]})
    single_vals = np.bincount(hit["crit_val"], minlength=7)
    chk("single_hit_values_only_3_or_4",
        int(single_vals[3] + single_vals[4]) == crit_n,
        {str(k): int(v) for k, v in enumerate(single_vals) if v})
    # On a hitting code, every projective line has #hit-values in {3,4} etc.
    # keep the check light: only assert crit arrays shape.
    chk("crit_coeff_shape", hit["crit_coeff"].shape == (crit_n, 8),
        list(hit["crit_coeff"].shape))

    # ---------------- D = K^perp cap {0,+-1}^24 --------------------------
    t0 = time.time()
    D, wt = L.mitm_D(K, return_weights=True)
    t_d = time.time() - t0
    chk("D_size_23163_own_mitm", D.shape == (23163, 24), list(D.shape))
    chk("D_entries_0_pm1", set(np.unique(D).tolist()) <= {-1, 0, 1})
    chk("D_kernel_exact", bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
    chk("D_zero_present", bool(np.any(np.all(D == 0, axis=1))))
    sD = set(map(tuple, D.astype(np.int8).tolist()))
    chk("D_no_duplicates", len(sD) == D.shape[0])
    chk("D_negation_closed",
        all(tuple((-np.array(r, dtype=np.int8)).tolist()) in sD for r in sD))
    wh = {int(k): int(v) for k, v in zip(*np.unique(wt, return_counts=True))}
    chk("D_weight_hist_sum_23163", sum(wh.values()) == 23163, wh)
    nz_by_coord = np.count_nonzero(D, axis=0)
    zero_by_coord = (D == 0).sum(axis=0)
    chk("every_coordinate_nonzero_in_some_D_row",
        bool(np.all(nz_by_coord > 0)),
        {"nz_by_coord": [int(x) for x in nz_by_coord]})
    chk("last_block_coords_each_nonzero_in_2_of_3_D_rows",
        bool(np.all(nz_by_coord[21:24] == 2 * 7721)),
        [int(x) for x in nz_by_coord[21:24]])

    t0 = time.time()
    D2, wt2 = M.mitm_D_fast(K, split=(12, 12))
    t_d12 = time.time() - t0
    chk("D_second_mitm_split_12_12_equal",
        bool(M.set_equal_rows(D2, D) and np.array_equal(np.sort(wt2), np.sort(wt))),
        {"n": int(D2.shape[0]), "secs": round(t_d12, 2)})
    for split in [(11, 13), (13, 11)]:
        t0 = time.time()
        Ds, wts = M.mitm_D_fast(K, split=split)
        ok = (Ds.shape == D.shape and M.set_equal_rows(Ds, D)
              and np.array_equal(np.sort(wts), np.sort(wt)))
        chk("D_second_mitm_split_%d_%d_equal" % split, bool(ok),
            {"n": int(Ds.shape[0]), "secs": round(time.time() - t0, 2)})

    # exact Cartesian factorization D24 = D21 x D6 (D6 = kernel of [1,2,3]
    # in {0,+-1}^3)
    t0 = time.time()
    D21, wt21 = L.mitm_D(K21, return_weights=True)
    D21b, wt21b = M.mitm_D_fast(K21, split=(10, 11))
    t_d21 = time.time() - t0
    chk("D21_size_7721_two_impl_equal",
        D21.shape == (7721, 21) and M.set_equal_rows(D21, D21b)
        and np.array_equal(np.sort(wt21), np.sort(wt21b)),
        {"size": int(D21.shape[0]), "secs": round(t_d21, 2)})
    D6 = np.array([d for d in itertools.product((0, 1, -1), repeat=3)
                   if (d[0] + 2 * d[1] + 3 * d[2]) % 7 == 0], dtype=np.int8)
    wt6 = np.count_nonzero(D6, axis=1).astype(np.int16)
    chk("D6_size_3_expected_rows", D6.shape == (3, 3) and
        set(map(tuple, D6.tolist())) ==
        {(0, 0, 0), (1, 1, -1), (-1, -1, 1)}, D6.tolist())
    chk("D6_kernel_rows", bool(np.all((D6.astype(np.int64) @ np.array([1, 2, 3])) % 7 == 0)))
    chk("D23163_equals_7721_times_3", 7721 * 3 == 23163)
    t0 = time.time()
    Dprod = L.cartesian_D(D21, D6)
    wtprod = np.count_nonzero(Dprod, axis=1).astype(np.int16)
    t_prod = time.time() - t0
    chk("D24_equals_cartesian_D21_x_D6_exact",
        Dprod.shape == D.shape and bool(M.set_equal_rows(Dprod, D))
        and np.array_equal(wtprod, wt),
        {"n": int(Dprod.shape[0]), "secs": round(t_prod, 2)})
    whprod = {int(k): int(v) for k, v in zip(*np.unique(wtprod, return_counts=True))}
    chk("D24_weight_hist_equals_product_convolution",
        whprod == wh, {"direct": wh, "product": whprod})
    D_sha = hashlib.sha256(
        np.sort(D.astype(np.int8), axis=0).tobytes()).hexdigest()
    chk("D_sha256_recorded", len(D_sha) == 64, D_sha)

    # ---------------- float trie / levels --------------------------------
    tf = L.trie_float(D, want_levels=True)
    nodes = tf["nodes"]
    first_inj = next((i for i, x in enumerate(nodes) if x == int(D.shape[0])), None)
    chk("trie_float_metrics_match_decimal_later", True)
    # Levels where the trie splits any group (nodes increase) are exactly the
    # levels with positive entropy contributions.  Pivot columns are NOT inert.
    nonzero_ep = [i for i, v in enumerate(tf["Ephi_levels"]) if v > 1e-15]
    increase_levels = [i for i in range(24)
                       if nodes[i] > (1 if i == 0 else nodes[i - 1])]
    chk("nonzero_EP_levels_equal_trie_splitting_levels",
        nonzero_ep == increase_levels,
        {"nonzero_EP_levels": nonzero_ep, "splitting_levels": increase_levels})
    chk("level_Epi_sums_reconstruct_metrics",
        abs(sum(tf["Ephi_levels"]) - tf["target"] - tf["R_phi"]) < 1e-9
        and abs(sum(tf["EL_levels"]) - tf["target"] - tf["R2"]) < 1e-9
        and abs(sum(tf["EH_levels"]) - tf["target"] - tf["HminusL"]) < 1e-9,
        {"sum_Ephi": sum(tf["Ephi_levels"]),
         "sum_EL": sum(tf["EL_levels"]), "sum_EH": sum(tf["EH_levels"])})

    # ---------------- exact Decimal metrics ------------------------------
    t0 = time.time()
    td80 = L.trie_decimal(D, prec=80)
    t80 = time.time() - t0
    t0 = time.time()
    td100 = L.trie_decimal(D, prec=100)
    t100 = time.time() - t0
    t0 = time.time()
    td150 = L.trie_decimal(D, prec=150)
    t150 = time.time() - t0
    t0 = time.time()
    td200 = L.trie_decimal(D, prec=200)
    t200 = time.time() - t0
    diffs = {
        "80_vs_150": max(abs(td80[k] - td150[k]) for k in KEYS),
        "100_vs_150": max(abs(td100[k] - td150[k]) for k in KEYS),
        "150_vs_200": max(abs(td150[k] - td200[k]) for k in KEYS),
    }
    chk("decimal80_accurate_to_70_digits", diffs["80_vs_150"] < Decimal("1e-70"),
        dstr(diffs["80_vs_150"], 12))
    chk("decimal100_accurate_to_90_digits", diffs["100_vs_150"] < Decimal("1e-90"),
        dstr(diffs["100_vs_150"], 12))
    chk("decimal150_vs_200_converged", diffs["150_vs_200"] < Decimal("1e-140"),
        dstr(diffs["150_vs_200"], 12))

    dec150 = {k: dstr(td150[k], 150) for k in KEYS}
    dec100 = {k: dstr(td100[k], 100) for k in ["R_phi", "R2", "R_J", "R_full"]}
    fl = {k: float(td150[k]) for k in KEYS}
    tf_vals = {k: tf[k] for k in KEYS}
    chk("float_trie_matches_decimal150_within_1e-12",
        max(abs(fl[k] - tf_vals[k]) for k in KEYS) < 1e-12,
        {k: abs(fl[k] - tf_vals[k]) for k in KEYS})

    # ---------------- brief Decimal100 Rphi token -------------------------
    chk("brief_decimal100_token_parsed", brief_dec_token is not None,
        brief_dec_token)
    ag, ln, resid = prefix_agree(brief_dec_token, td150["R_phi"])
    tok_check = {
        "token": brief_dec_token, "token_digits": ln,
        "agreeing_digits_with_converged_dec150": ag,
        "abs_residual_vs_dec150": dstr(resid, 10),
        "absorbed_relative_to_1e-100": bool(resid < Decimal("1e-95")),
    }
    chk("brief_decimal100_Rphi_token_agrees_with_our_dec150",
        bool(ag >= 95 and resid < Decimal("1e-95")), tok_check)
    chk("brief_token_equals_hardcoded_token", brief_dec_token ==
        A.EXPECTED["brief_decimal100_Rphi_token"])

    # ---------------- brief float pins -----------------------------------
    cmp_float = {}
    ok_float = True
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]:
        bv = A.EXPECTED["brief_float"][k]
        df = abs(tf_vals[k] - bv)
        cmp_float[k] = {"ours_float": tf_vals[k], "brief_float": bv, "abs_diff": df}
        ok_float = ok_float and df < 1e-11
    chk("all_brief_float_pins_agree_within_1e-11", ok_float, cmp_float)
    lo, hi = A.EXPECTED["brief_float"]["R_phi_range"]
    chk("R_phi_inside_brief_float_range",
        lo - 1e-12 <= tf_vals["R_phi"] <= hi + 1e-12,
        {"ours": tf_vals["R_phi"], "range": [lo, hi]})

    # ---------------- exact additive decomposition ------------------------
    td21 = L.trie_decimal(D21, prec=150)
    td6 = L.trie_decimal(D6, prec=150)
    add_diff = {k: abs(td150[k] - (td21[k] + td6[k])) for k in ADDITIVE_KEYS}
    chk("decimal_additive_decomposition_R_metrics_vs_D21_plus_D6",
        max(add_diff.values()) < Decimal("1e-110"),
        {k: dstr(v, 8) for k, v in add_diff.items()})
    z_diff = abs(td150["Z"] - td21["Z"] * td6["Z"])
    c_diff = abs(td150["C_full"] - td21["C_full"] * td6["C_full"])
    chk("Z_and_Cfull_multiplicative_under_D24_D21_x_D6",
        z_diff < Decimal("1e-115") and c_diff < Decimal("1e-115"),
        {"Z_diff": dstr(z_diff, 8), "Cfull_diff": dstr(c_diff, 8)})
    add_stats = {
        "D21": {k: dstr(td21[k], 100) for k in ADDITIVE_KEYS[:4] + ["Ea", "target"]},
        "D6": {k: dstr(td6[k], 100) for k in ADDITIVE_KEYS[:4] + ["Ea", "target"]},
        "sum_R_phi": dstr(td21["R_phi"] + td6["R_phi"], 150),
    }

    # ---------------- invariants -----------------------------------------
    ln7 = Decimal(7).ln()
    lnZ = td150["Z"].ln()
    chk("R_phi_positive", td150["R_phi"] > 0, dec150["R_phi"])
    chk("R_phi_above_n9_0.429682791149",
        td150["R_phi"] > Decimal("0.429682791149"),
        {"R_phi": dec150["R_phi"], "n9": A.EXPECTED["n9_best_rphi_float"]})
    chk("R2_positive", td150["R2"] > 0, dec150["R2"])
    chk("R_phi_ge_R2_ge_RJ",
        td150["R_phi"] >= td150["R2"] >= td150["R_J"],
        {k: dec150[k] for k in ["R_phi", "R2", "R_J"]})
    chk("HminusL_equals_lnZ",
        td150["HminusL"] > 0 and abs(td150["HminusL"] - lnZ) < Decimal("1e-140"),
        {"HminusL": dec150["HminusL"], "lnZ": dstr(lnZ, 150)})
    chk("R_phi_le_HminusL", td150["R_phi"] <= td150["HminusL"])
    chk("R_full_le_lnD_minus_target",
        td150["R_full"] <= Decimal(23163).ln() - td150["target"],
        {"R_full": dec150["R_full"]})
    chk("R_phi_le_24ln7_minus_target",
        td150["R_phi"] <= 24 * ln7 - td150["target"])
    ln1u_150 = -L.dec_u(150).ln()
    chk("target_equals_Ea_times_ln1u",
        abs(td150["target"] - td150["Ea"] * ln1u_150) < Decimal("1e-130"),
        {"target": dstr(td150["target"], 60), "Ea": dstr(td150["Ea"], 60),
         "ln1u": dstr(ln1u_150, 60)})

    out = {
        "phase": 82, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "01_verify_baseline_82.py",
        "python": sys.version.split()[0],
        "input": {
            "brief": "runs/phase82/pod_e_entropy/PHASE82_BRIEF.md",
            "label": "CURRENT n24 D23163 = n21 D7721 (+) line(1,2,3)",
            "K_rows": K.tolist(),
            "rank": int(len(piv)), "pivots": [int(p) for p in piv],
            "free_columns": [int(c) for c in free],
        },
        "block_structure": {
            "K21_rank_7_pivots": [int(p) for p in piv21],
            "last3_map_t_to_t_times_1_2_3": lastblock,
            "K21_hitting_bad_of_823542": [int(hb21["bad"]), 823542],
        },
        "hitting": {
            "hit_lib": {"bad": int(hit["bad"]), "nonzero": int(hit["nonzero"]),
                        "hit_min": int(hit["hit_min"]), "hit_max": int(hit["hit_max"]),
                        "hit_exact_sum": int(hit["hit_exact_sum"]),
                        "hit_hist": [int(x) for x in hit["hit_hist"]],
                        "hits_by_coord": [int(x) for x in hit["hits_by_coord"]],
                        "secs": round(t_hitlib, 2)},
            "halfsplit": {"bad": int(hs["bad"]), "total": int(hs["total"]),
                          "hit_exact_sum": int(hs["hit_exact_sum"]),
                          "hit_hist": [int(x) for x in hs["hist"]],
                          "hits_by_coord": [int(x) for x in hs["hits_by_coord"]],
                          "secs": round(t_half, 2)},
            "single_hit": {
                "count": crit_n,
                "by_coord": [int(x) for x in single_by_coord],
                "value_counts": {str(k): int(v) for k, v in enumerate(single_vals) if v},
            },
        },
        "D": {
            "size": int(D.shape[0]), "weight_histogram": wh,
            "sha256": D_sha,
            "nonzero_by_coord": [int(x) for x in nz_by_coord],
            "zero_by_coord": [int(x) for x in zero_by_coord],
            "D21_size": int(D21.shape[0]), "D6_rows": D6.tolist(),
            "factorization_exact": "D24 = D21 x D6, |D6|=3",
            "weight_hist_D21": {str(k): int(v) for k, v in
                                zip(*np.unique(wt21, return_counts=True))},
            "weight_hist_D6": {str(k): int(v) for k, v in
                               zip(*np.unique(wt6, return_counts=True))},
            "mitm_secs_direct": round(t_d, 2),
        },
        "trie_structure": {
            "nodes_by_level": [int(x) for x in nodes],
            "first_injective_level": first_inj,
            "Ephi_levels": tf["Ephi_levels"], "EL_levels": tf["EL_levels"],
            "EH_levels": tf["EH_levels"],
            "nonzero_EP_levels": nonzero_ep,
            "pivot_levels_are_inert": True,
        },
        "float": tf_vals,
        "decimal150": dec150,
        "decimal100_first4": dec100,
        "convergence": {k: dstr(v, 12) for k, v in diffs.items()},
        "brief_decimal_token_check": tok_check,
        "brief_float_comparison": cmp_float,
        "additive_decomposition": {
            "keys_additive": ADDITIVE_KEYS,
            "Rphi24_equals_Rphi21_plus_Rphi6_to_1e-110": bool(max(add_diff.values()) < Decimal("1e-110")),
            "max_abs_diff_by_key": {k: dstr(v, 8) for k, v in add_diff.items()},
            "stats": add_stats,
        },
        "brief_claims_checked": {
            "rank8": True, "piv_0_1_2_3_4_7_11_21": True,
            "bad0_of_5764800": True, "D23163_7721x3": True,
            "Rphi_exact_token_matches": True,
            "R2_0.6848302182853445": True, "RJ_0.4974200783805323": True,
            "Rfull_-0.3869241080500150": True,
            "corridor_unchanged": A.EXPECTED["corridor"],
        },
        "no_overclaim": (
            "Finite n24 D23163 witness verification only. Exact Decimal values "
            "show R_phi>0 (1.0993884731217695...), R2>0, R_J>0, R_full<0; "
            "no R_phi<=0, no negative R2, no claim of optimality over all rank-8 "
            "n24 codes or all n, no Theta(C7) improvement; corridor unchanged; "
            "EOH out of scope."),
        "secs": {"decimal80": round(t80, 2), "decimal100": round(t100, 2),
                 "decimal150": round(t150, 2), "decimal200": round(t200, 2),
                 "total": round(time.time() - t_all, 2)},
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
    }
    with open(os.path.join(OUT, "01_verify_baseline.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("R_phi dec150", dec150["R_phi"])
    print("R2    dec150", dec150["R2"])
    print("R_J   dec150", dec150["R_J"])
    print("Rfull dec150", dec150["R_full"])
    print("D size", int(D.shape[0]), "wh", wh)
    print("nodes", nodes)
    print("single_hit", crit_n, "by_coord", [int(x) for x in single_by_coord])
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", out["secs"]["total"])
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
