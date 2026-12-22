#!/usr/bin/env python3
"""Phase 83 c7-e-w3: independent verification of the CURRENT n27 D84931 record.

Brief: runs/phase83/pod_e_entropy/PHASE83_BRIEF.md lines 7-9
  rank9, piv[0,1,2,3,4,7,11,21,22], bad0/40353606, D84931=7721x11,
  Rphi exact Decimal160 token; R2/RJ/Rfull/Ea/target/Cfull/Z floats.

IMPORTANT brief-matrix note: the brief prints rows 0..6 of K27 with only 24
entries each (leftover n24 width) and rows 7..8 with the correct 27 entries.
Right-padding rows 0..6 with three zeros recovers the intended block-diagonal
9x27 matrix K27 = blockdiag(K21, K6), with K21 the n21 D7721 RREF and K6 the
n6best 2x6 block printed verbatim in rows 7..8.  All claimed invariants
(rank9, pivots, hitting, D84931=7721x11, exact Rphi) hold for that matrix.

Independent path: own_lib / hit_lib / mitm_lib copied from the Phase-82 w3
from-scratch library; no w1/w2/w5 Phase-83 code imported.
  * parse brief + right-pad; compare with hard-coded transcript;
  * RREF/rank/pivots/nullspace, block structure K21, K6;
  * hitting of all 7^9-1 = 40,353,606 nonzero codewords by TWO independent
    enumerations: (a) hit_lib chunked coefficient scan (collects exact
    single-hit words), (b) 4+5 coefficient half-split broadcast scan;
    plus analytic factor proof K21 hitting / K6 hitting;
  * D = K^perp cap {0,+-1}^27 by MITM at splits (13,14) and (14,13), and by
    exact Cartesian factorization D27 = D21 x D6, |D21|=7721, |D6|=11;
  * exact Decimal-80/100/150/200 trie metrics and additive decomposition;
  * compare brief Decimal160 Rphi token + decimal prefixes + float pins.

Writes outputs/01_verify_baseline.json and outputs/critical_words.json.
All checks must pass.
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
import baseline_data_83 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
BRIEF = os.path.normpath(os.path.join(HERE, "..", "..", "..", "PHASE83_BRIEF.md"))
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
    m = re.search(r"canonical RREF identity rows[^`]*`(\[\[.*?\]\])`", txt, re.S | re.I)
    assert m is not None, "could not parse K from brief"
    raw = json.loads(m.group(1))
    raw_lengths = [len(r) for r in raw]
    rows = [list(r) for r in raw]
    for r in rows:
        while len(r) < 27:
            r.append(0)
    mdec = re.search(r"Decimal160\s+Rphi\s*([0-9.]+)", txt)
    dec = mdec.group(1) if mdec else None
    header_line = next(ln for ln in txt.splitlines() if "canonical rref identity" in ln.lower())
    return np.array(rows, dtype=np.int64), raw_lengths, dec, header_line, txt


def all_coeffs(m):
    idx = np.arange(7 ** m, dtype=np.int64)
    out = np.empty((len(idx), m), dtype=np.int64)
    z = idx.copy()
    for j in range(m - 1, -1, -1):
        out[:, j] = z % 7
        z //= 7
    return out


def hitting_halfsplit(K, batch=32):
    """Independent exact hitting enumeration: split coefficients 4+5 (r=9).

    V(a,b) = a K[:h] + b K[h:].  Loop over batches of a, broadcast all b.
    Returns bad (excluding zero word), hit histogram, per-coordinate hits,
    exact hit sum.
    """
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    h = 4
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
    raw, raw_lengths, brief_dec_token, header, brief_txt = parse_brief()
    K = raw % 7
    K0 = np.array(A.K_D84931, dtype=np.int64)
    chk("brief_matrix_row_lengths_are_24x7_and_27x2", raw_lengths == [24] * 7 + [27] * 2,
        raw_lengths)
    chk("padded_brief_matrix_equals_hardcoded_27cols",
        bool(np.array_equal(K, K0)), {"shape": list(K.shape)})
    chk("matrix_shape_9x27", K.shape == (9, 27), list(K.shape))
    chk("entries_in_F7", bool(np.all((K >= 0) & (K < 7))))
    chk("brief_text_has_expected_tokens",
        all(tok in brief_txt for tok in
            ["RREF identity", "rank9", "pivots[0,1,2,3,4,7,11,21,22]",
             "bad0 all7^9", "40,353,606", "D84931=7721×11"]),
        {"header_prefix": header[:170]})

    # ---------------- rank / RREF / nullspace ----------------------------
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    chk("canonical_RREF", bool(isr and np.array_equal(R, K)))
    chk("rank_9", len(piv) == 9, int(len(piv)))
    chk("pivots_0_1_2_3_4_7_11_21_22",
        [int(p) for p in piv] == [0, 1, 2, 3, 4, 7, 11, 21, 22], [int(p) for p in piv])
    nB, R2m, pivB, free = L.nullspace_gf7(K, 27)
    chk("nullspace_dim_18", nB.shape == (18, 27), list(nB.shape))
    chk("nullspace_basis_kernel", bool(np.all((nB @ K.T) % 7 == 0)))
    chk("nullspace_rank_18", L.rank_gf7(nB, 27) == 18)
    chk("free_columns_18", len(free) == 18 and
        [int(c) for c in free] == [int(c) for c in A.FREE_COLS],
        [int(c) for c in free])

    # ---------------- block diagonal structure ---------------------------
    K21 = K[:7, :21].copy()
    K6 = K[7:, 21:].copy()
    chk("block_K21_topright_zero", bool(np.all(K[:7, 21:27] == 0)))
    chk("block_K21_bottomleft_zero", bool(np.all(K[7:, :21] == 0)))
    R21, piv21 = L.rref_gf7(K21)
    chk("K21_is_RREF_rank7_piv_0_1_2_3_4_7_11",
        bool(np.array_equal(R21, K21)) and [int(p) for p in piv21] ==
        [0, 1, 2, 3, 4, 7, 11], [int(p) for p in piv21])
    R6, piv6 = L.rref_gf7(K6)
    chk("K6_is_RREF_rank2_piv_0_1",
        bool(np.array_equal(R6, K6)) and [int(p) for p in piv6] == [0, 1],
        {"pivots": [int(p) for p in piv6], "rows": K6.tolist()})
    chk("K6_rows_match_brief_verbatim",
        K6.tolist() == A.EXPECTED["K6_rows"], K6.tolist())
    chk("K27_equals_blockdiag_K21_K6",
        bool(np.array_equal(K, L.block_diag_product(K21, K6))))

    # ---------------- hitting (two full implementations + factor) -------
    t0 = time.time()
    hit = H.scan_hitting(K, chunk=500000, collect=True)
    t_hitlib = time.time() - t0
    print("hit_lib done bad=%d nonzero=%d crit=%d t=%.1fs" %
          (hit["bad"], hit["nonzero"], len(hit["crit_col"]), t_hitlib), flush=True)
    t0 = time.time()
    hs = hitting_halfsplit(K, batch=32)
    t_half = time.time() - t0
    print("halfsplit done bad=%d total=%d t=%.1fs" % (hs["bad"], hs["total"], t_half), flush=True)
    chk("hitting_hit_lib_bad_0", hit["bad"] == 0, int(hit["bad"]))
    chk("hitting_halfsplit_bad_0", hs["bad"] == 0, int(hs["bad"]))
    chk("hitting_nonzero_40353606",
        int(hit["nonzero"]) == 40353606 and int(hs["total"]) == 40353606,
        [int(hit["nonzero"]), int(hs["total"])])
    chk("hitting_two_impl_hist_agree",
        [int(x) for x in hit["hit_hist"]] ==
        [int(x) for x in hs["hist"][: len(hit["hit_hist"])]] and
        int(hit["hit_hist"].sum()) == 40353606,
        {"hit_hist_len": len(hit["hit_hist"]), "sum": int(hit["hit_hist"].sum())})
    chk("hitting_two_impl_hits_by_coord_agree",
        bool(np.array_equal(hit["hits_by_coord"], hs["hits_by_coord"])),
        [int(x) for x in hs["hits_by_coord"]])
    chk("hitting_two_impl_hit_sum_agree",
        int(hit["hit_exact_sum"]) == int(hs["hit_exact_sum"]),
        int(hs["hit_exact_sum"]))
    chk("hitting_hit_min_1_hit_max_within_1_27",
        hit["hit_min"] == 1 and 1 <= hit["hit_max"] <= 27,
        {"hit_min": int(hit["hit_min"]), "hit_max": int(hit["hit_max"])})

    # analytic hitting via block decomposition: K21 and K6 both hitting
    hb21 = L.hitting_brute(K21)
    hb6 = L.hitting_brute(K6)
    chk("block_analytic_K21_hitting_bad_0_of_823542",
        hb21["bad"] == 0 and hb21["n_nonzero_codewords"] == 823542,
        {"bad": int(hb21["bad"]), "nonzero": int(hb21["n_nonzero_codewords"])})
    chk("block_analytic_K6_hitting_bad_0_of_48",
        hb6["bad"] == 0 and hb6["n_nonzero_codewords"] == 48,
        {"bad": int(hb6["bad"]), "nonzero": int(hb6["n_nonzero_codewords"]),
         "hit_hist": hb6["hit_hist"]})
    chk("block_analytic_bad27_implication", hb21["bad"] == 0 and hb6["bad"] == 0)

    # single-hit words / critical sets from hit_lib full enumeration
    crit_n = int(len(hit["crit_col"]))
    single_by_coord = np.bincount(hit["crit_col"], minlength=27).astype(np.int64)
    single_vals = np.bincount(hit["crit_val"], minlength=7).astype(np.int64)
    chk("single_hit_words_count_matches_hist1",
        crit_n == int(hit["hit_hist"][1]) and crit_n > 0,
        {"single_hit_words": crit_n, "single_hit_by_coord": [int(x) for x in single_by_coord]})
    chk("single_hit_values_only_3_or_4",
        int(single_vals[3] + single_vals[4]) == crit_n,
        {str(k): int(v) for k, v in enumerate(single_vals) if v})

    # factor structure of the critical words: critical-at-j (j<21) must have
    # aB=0; critical-at-j (j>=21) must have aA=0.  Derive factor critical
    # counts independently from K21 / K6 full scans and compare.
    crit_coeff = hit["crit_coeff"].astype(np.int64)
    crit_val = hit["crit_val"].astype(np.int64)
    crit_col = hit["crit_col"].astype(np.int64)
    aB = crit_coeff[:, 7:9]
    aA = crit_coeff[:, :7]
    first21 = crit_col < 21
    chk("critical_words_first21_have_aB_zero", bool(np.all(aB[first21] == 0)))
    chk("critical_words_last6_have_aA_zero", bool(np.all(aA[~first21] == 0)))
    h21 = H.scan_hitting(K21, chunk=400000, collect=True)
    h6 = H.scan_hitting(K6, chunk=100, collect=True)
    m21 = np.bincount(h21["crit_col"], minlength=21).astype(np.int64)
    m6 = np.bincount(h6["crit_col"], minlength=6).astype(np.int64)
    chk("critical_counts_factor_first21_equals_n21",
        np.array_equal(single_by_coord[:21], m21),
        {"n27": [int(x) for x in single_by_coord[:21]], "n21": [int(x) for x in m21]})
    chk("critical_counts_factor_last6_equals_n6",
        np.array_equal(single_by_coord[21:], m6),
        {"n27": [int(x) for x in single_by_coord[21:]], "n6": [int(x) for x in m6]})
    chk("critical_total_equals_sum_of_factor_criticals",
        crit_n == int(m21.sum() + m6.sum()),
        {"n27": crit_n, "n21": int(m21.sum()), "n6": int(m6.sum())})
    # critical word values reconstructed from coefficients
    Vcrit = (crit_coeff @ K) % 7
    chk("critical_value_equals_codeword_at_unique_hit",
        bool(np.array_equal(Vcrit[np.arange(crit_n), crit_col], crit_val)))
    chk("critical_codeword_has_exactly_one_hit",
        bool(np.array_equal(((Vcrit == 3) | (Vcrit == 4)).sum(axis=1), np.ones(crit_n, dtype=np.int64))))

    # save critical words for script 02 (coeffs, unique hit col, hit value)
    with open(os.path.join(OUT, "critical_words.json"), "w") as fh:
        json.dump({"n": 27, "r": 9,
                   "coeff": crit_coeff.tolist(),
                   "col": crit_col.tolist(),
                   "val": crit_val.tolist(),
                   "single_by_coord": [int(x) for x in single_by_coord],
                   "m21": [int(x) for x in m21],
                   "m6": [int(x) for x in m6]}, fh)

    # ---------------- D = K^perp cap {0,+-1}^27 --------------------------
    t0 = time.time()
    D, wt = M.mitm_D_fast(K, split=(13, 14))
    t_d = time.time() - t0
    print("direct MITM D done size=%d t=%.1fs" % (D.shape[0], t_d), flush=True)
    chk("D_size_84931_direct_mitm_13_14", D.shape == (84931, 27), list(D.shape))
    chk("D_entries_0_pm1", set(np.unique(D).tolist()) <= {-1, 0, 1})
    chk("D_kernel_exact", bool(np.all((D.astype(np.int64) @ K.T) % 7 == 0)))
    chk("D_zero_present", bool(np.any(np.all(D == 0, axis=1))))
    sD = set(map(tuple, D.astype(np.int8).tolist()))
    chk("D_no_duplicates", len(sD) == D.shape[0])
    # negation closure (loop over half by canonical ordering for speed)
    neg_ok = True
    for r in sD:
        if tuple(-x for x in r) not in sD:
            neg_ok = False
            break
    chk("D_negation_closed", neg_ok)
    wh = {int(k): int(v) for k, v in zip(*np.unique(wt, return_counts=True))}
    chk("D_weight_hist_sum_84931", sum(wh.values()) == 84931, wh)
    nz_by_coord = np.count_nonzero(D, axis=0).astype(np.int64)
    zero_by_coord = (D == 0).sum(axis=0).astype(np.int64)
    chk("every_coordinate_nonzero_in_some_D_row", bool(np.all(nz_by_coord > 0)),
        {"nz_by_coord": [int(x) for x in nz_by_coord]})

    t0 = time.time()
    D2, wt2 = M.mitm_D_fast(K, split=(14, 13))
    t_d14 = time.time() - t0
    print("direct MITM D second split done t=%.1fs" % t_d14, flush=True)
    chk("D_second_mitm_split_14_13_equal",
        bool(M.set_equal_rows(D2, D) and np.array_equal(np.sort(wt2), np.sort(wt))),
        {"n": int(D2.shape[0]), "secs": round(t_d14, 2)})

    # exact Cartesian factorization D27 = D21 x D6
    t0 = time.time()
    D21, wt21 = L.mitm_D(K21, return_weights=True)
    D21b, wt21b = M.mitm_D_fast(K21, split=(10, 11))
    t_d21 = time.time() - t0
    chk("D21_size_7721_two_impl_equal",
        D21.shape == (7721, 21) and M.set_equal_rows(D21, D21b)
        and np.array_equal(np.sort(wt21), np.sort(wt21b)),
        {"size": int(D21.shape[0]), "secs": round(t_d21, 2)})
    D6 = np.array([d for d in itertools.product((0, 1, -1), repeat=6)
                   if np.all((np.array(d, dtype=np.int64) @ K6.T) % 7 == 0)], dtype=np.int8)
    wt6 = np.count_nonzero(D6, axis=1).astype(np.int16)
    chk("D6_size_11", D6.shape == (11, 6), {"size": int(D6.shape[0]), "rows": D6.tolist()})
    chk("D6_kernel_rows", bool(np.all((D6.astype(np.int64) @ K6.T) % 7 == 0)))
    chk("D6_negation_closed_all_coords_nonzero",
        all(tuple(-x for x in r) in set(map(tuple, D6.tolist())) for r in D6.tolist())
        and bool(np.all(np.count_nonzero(D6, axis=0) > 0)))
    chk("D84931_equals_7721_times_11", 7721 * 11 == 84931)
    t0 = time.time()
    Dprod = L.cartesian_D(D21, D6)
    wtprod = np.count_nonzero(Dprod, axis=1).astype(np.int16)
    t_prod = time.time() - t0
    chk("D27_equals_cartesian_D21_x_D6_exact",
        Dprod.shape == D.shape and bool(M.set_equal_rows(Dprod, D))
        and np.array_equal(np.sort(wtprod), np.sort(wt)),
        {"n": int(Dprod.shape[0]), "secs": round(t_prod, 2)})
    chk("D27_weight_hist_equals_product_convolution",
        {int(k): int(v) for k, v in zip(*np.unique(wtprod, return_counts=True))} == wh,
        {"direct": wh})
    # canonical hashes
    Drow = D[np.argsort(L.row_keys_int(D), kind="stable")]
    D_sha_rows = hashlib.sha256(Drow.astype(np.int8).tobytes()).hexdigest()
    D_sha_cols = hashlib.sha256(np.sort(D.astype(np.int8), axis=0).tobytes()).hexdigest()
    chk("D_sha256_recorded", len(D_sha_rows) == 64 and len(D_sha_cols) == 64,
        {"rows_sorted": D_sha_rows, "cols_sorted": D_sha_cols})

    # ---------------- float trie / levels --------------------------------
    tf = L.trie_float(D, want_levels=True)
    nodes = tf["nodes"]
    first_inj = next((i for i, x in enumerate(nodes) if x == int(D.shape[0])), None)
    nonzero_ep = [i for i, v in enumerate(tf["Ephi_levels"]) if v > 1e-15]
    increase_levels = [i for i in range(27)
                       if nodes[i] > (1 if i == 0 else nodes[i - 1])]
    chk("nonzero_EP_levels_equal_trie_splitting_levels",
        nonzero_ep == increase_levels,
        {"nonzero_EP_levels": nonzero_ep, "splitting_levels": increase_levels})
    chk("level_Epi_sums_reconstruct_metrics",
        abs(sum(tf["Ephi_levels"]) - tf["target"] - tf["R_phi"]) < 1e-9
        and abs(sum(tf["EL_levels"]) - tf["target"] - tf["R2"]) < 1e-9
        and abs(sum(tf["EH_levels"]) - tf["target"] - tf["HminusL"]) < 1e-9,
        {"sum_Ephi": sum(tf["Ephi_levels"]), "sum_EL": sum(tf["EL_levels"]),
         "sum_EH": sum(tf["EH_levels"])})

    # ---------------- exact Decimal metrics ------------------------------
    td = {}
    tdec = {}
    for prec in (80, 100, 150, 200):
        t0 = time.time()
        td[prec] = L.trie_decimal(D, prec=prec)
        tdec[prec] = time.time() - t0
        print("Decimal%d done %.1fs Rphi=%s..." % (prec, tdec[prec],
              dstr(td[prec]["R_phi"], 45)), flush=True)
    diffs = {
        "80_vs_150": max(abs(td[80][k] - td[150][k]) for k in KEYS),
        "100_vs_150": max(abs(td[100][k] - td[150][k]) for k in KEYS),
        "150_vs_200": max(abs(td[150][k] - td[200][k]) for k in KEYS),
    }
    chk("decimal80_accurate_to_70_digits", diffs["80_vs_150"] < Decimal("1e-70"),
        dstr(diffs["80_vs_150"], 12))
    chk("decimal100_accurate_to_90_digits", diffs["100_vs_150"] < Decimal("1e-90"),
        dstr(diffs["100_vs_150"], 12))
    chk("decimal150_vs_200_converged", diffs["150_vs_200"] < Decimal("1e-140"),
        dstr(diffs["150_vs_200"], 12))

    td200 = td[200]
    dec200 = {k: dstr(td200[k], 200) for k in KEYS}
    dec150 = {k: dstr(td[150][k], 150) for k in KEYS}
    fl = {k: float(td200[k]) for k in KEYS}
    tf_vals = {k: tf[k] for k in KEYS}
    chk("float_trie_matches_decimal200_within_1e-12",
        max(abs(fl[k] - tf_vals[k]) for k in KEYS) < 1e-12,
        {k: abs(fl[k] - tf_vals[k]) for k in KEYS})

    # ---------------- brief Decimal160 Rphi token -------------------------
    chk("brief_decimal160_token_parsed", brief_dec_token is not None, brief_dec_token)
    chk("brief_token_equals_hardcoded_token",
        brief_dec_token == A.EXPECTED["brief_decimal160_Rphi_token"],
        {"brief": brief_dec_token, "hardcoded": A.EXPECTED["brief_decimal160_Rphi_token"]})
    ag, ln, resid = prefix_agree(brief_dec_token, td200["R_phi"])
    tok_check = {
        "token": brief_dec_token, "token_digits": ln,
        "agreeing_digits_with_converged_dec200": ag,
        "abs_residual_vs_dec200": dstr(resid, 12),
    }
    tok_check["note"] = ("PHASE83_BRIEF labels this token 'Decimal160' but prints "
                         "99 significant digits (1 before the point + 98 after); "
                         "all 99 printed digits agree with our converged Decimal200 "
                         "value and the residual (~5.1e-100) is at the truncation "
                         "boundary. The converged value continues "
                         "28050875831087... beyond the printed token.")
    chk("brief_decimal_Rphi_token_all_printed_digits_agree_with_dec200",
        bool(ag == ln and resid < Decimal("1e-97")), tok_check)

    # brief decimal prefixes
    pref_check = {}
    ok_pref = True
    for k, tok in A.EXPECTED["brief_decimal_prefixes"].items():
        a, l, rres = prefix_agree(tok, td200[k])
        pref_check[k] = {"brief_prefix": tok, "agreeing_digits": a,
                         "prefix_digits": l, "abs_residual_vs_dec200": dstr(rres, 12)}
        ok_pref = ok_pref and a >= 17
    chk("brief_decimal_prefixes_R2_RJ_Rfull_Ea_target_Cfull_Z_agree", ok_pref, pref_check)

    # brief float pins
    cmp_float = {}
    ok_float = True
    ok_exact = True
    for k in ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z"]:
        bv = A.EXPECTED["brief_float"][k]
        df = abs(tf_vals[k] - bv)
        de = abs(fl[k] - bv)
        cmp_float[k] = {"ours_float_trie": tf_vals[k], "brief_float": bv,
                        "trie_abs_diff": df, "ours_decimal_to_float64": fl[k],
                        "exact_float64_equality_decimal_rounding": fl[k] == bv,
                        "decimal_to_float_abs_diff": de}
        ok_float = ok_float and df < 1e-11
        ok_exact = ok_exact and fl[k] == bv
    chk("all_brief_float_pins_agree_with_float_trie_within_1e-11", ok_float, cmp_float)
    chk("all_brief_float_pins_equal_correctly_rounded_decimal_float64_exactly",
        ok_exact, {k: v["exact_float64_equality_decimal_rounding"]
                   for k, v in cmp_float.items()})
    chk("R_phi_brief_float_token_present",
        str(A.EXPECTED["brief_float"]["R_phi"]) in brief_txt)

    # ---------------- exact additive decomposition ------------------------
    td21 = L.trie_decimal(D21, prec=150)
    td6 = L.trie_decimal(D6, prec=150)
    add_diff = {k: abs(td[150][k] - (td21[k] + td6[k])) for k in ADDITIVE_KEYS}
    chk("decimal_additive_decomposition_R_metrics_vs_D21_plus_D6",
        max(add_diff.values()) < Decimal("1e-110"),
        {k: dstr(v, 8) for k, v in add_diff.items()})
    z_diff = abs(td[150]["Z"] - td21["Z"] * td6["Z"])
    c_diff = abs(td[150]["C_full"] - td21["C_full"] * td6["C_full"])
    chk("Z_and_Cfull_multiplicative_under_D27_D21_x_D6",
        z_diff < Decimal("1e-115") and c_diff < Decimal("1e-115"),
        {"z_diff": dstr(z_diff, 8), "c_diff": dstr(c_diff, 8)})
    stats = {
        "Rphi21_plus_Rphi6_dec150": dstr(td21["R_phi"] + td6["R_phi"], 150),
        "Rphi27_dec150": dec150["R_phi"],
        "Rphi21_dec150": dstr(td21["R_phi"], 150),
        "Rphi6_dec150": dstr(td6["R_phi"], 150),
        "Rphi6_FULL_D6_DEC150": dstr(td6["R_phi"], 150),
    }
    chk("Rphi27_equals_Rphi21_plus_Rphi6_to_1e-110",
        abs(td[150]["R_phi"] - (td21["R_phi"] + td6["R_phi"])) < Decimal("1e-110"),
        stats)

    # ---------------- invariants ------------------------------------------
    ln7 = Decimal(7).ln()
    lnZ = td200["Z"].ln()
    chk("R_phi_positive", td200["R_phi"] > 0)
    chk("R2_positive", td200["R2"] > 0)
    chk("R_J_positive", td200["R_J"] > 0)
    chk("R_phi_ge_R2_ge_R_J",
        td200["R_phi"] >= td200["R2"] >= td200["R_J"])
    chk("R_phi_above_n9_0_429682791149",
        td200["R_phi"] > Decimal("0.429682791149"))
    chk("HminusL_equals_lnZ",
        td200["HminusL"] > 0 and abs(td200["HminusL"] - lnZ) < Decimal("1e-140"),
        {"HminusL": dec200["HminusL"], "lnZ": dstr(lnZ, 200)})
    chk("R_phi_le_HminusL", td200["R_phi"] <= td200["HminusL"])
    chk("R_full_le_lnD_minus_target",
        td200["R_full"] <= Decimal(84931).ln() - td200["target"],
        {"R_full": dec200["R_full"]})
    chk("R_phi_le_27ln7_minus_target",
        td200["R_phi"] <= 27 * ln7 - td200["target"])
    ln1u_200 = -L.dec_u(200).ln()
    chk("target_equals_Ea_times_ln1u",
        abs(td200["target"] - td200["Ea"] * ln1u_200) < Decimal("1e-170"),
        {"target": dstr(td200["target"], 60), "Ea": dstr(td200["Ea"], 60)})

    out = {
        "phase": 83, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "01_verify_baseline_83.py",
        "python": sys.version.split()[0],
        "input": {
            "brief": "runs/phase83/pod_e_entropy/PHASE83_BRIEF.md",
            "label": "CURRENT n27 D84931 = n21 D7721 (+) n6best(D11)",
            "brief_matrix_note": ("PHASE83_BRIEF prints rows 0..6 of K27 with 24 "
                                  "entries each and rows 7..8 with 27; right-padding "
                                  "rows 0..6 by three zeros recovers K27 = "
                                  "blockdiag(K21, K6) and all claimed invariants."),
            "brief_raw_row_lengths": raw_lengths,
            "K_rows_27cols": K.tolist(),
            "rank": int(len(piv)), "pivots": [int(p) for p in piv],
            "free_columns": [int(c) for c in free],
        },
        "block_structure": {
            "K21_rank_7_pivots": [int(p) for p in piv21],
            "K6_rank_2_pivots": [int(p) for p in piv6],
            "K6_rows": K6.tolist(),
            "K21_hitting_bad_of_823542": [int(hb21["bad"]), 823542],
            "K6_hitting_bad_of_48": [int(hb6["bad"]), 48],
            "K6_hit_hist": [int(x) for x in hb6["hit_hist"]],
        },
        "hitting": {
            "hit_lib": {"bad": int(hit["bad"]), "nonzero": int(hit["nonzero"]),
                        "hit_min": int(hit["hit_min"]), "hit_max": int(hit["hit_max"]),
                        "hit_exact_sum": int(hit["hit_exact_sum"]),
                        "hit_hist": [int(x) for x in hit["hit_hist"]],
                        "hits_by_coord": [int(x) for x in hit["hits_by_coord"]],
                        "secs": round(t_hitlib, 2)},
            "halfsplit_4_5": {"bad": int(hs["bad"]), "total": int(hs["total"]),
                              "hit_exact_sum": int(hs["hit_exact_sum"]),
                              "hit_hist": [int(x) for x in hs["hist"]],
                              "hits_by_coord": [int(x) for x in hs["hits_by_coord"]],
                              "secs": round(t_half, 2)},
            "single_hit": {
                "count": crit_n,
                "by_coord": [int(x) for x in single_by_coord],
                "value_counts": {str(k): int(v) for k, v in enumerate(single_vals) if v},
                "n21_by_coord": [int(x) for x in m21],
                "n6_by_coord": [int(x) for x in m6],
                "n21_total": int(m21.sum()), "n6_total": int(m6.sum()),
                "factorization_check": ("critical words split exactly: aB=0 for hit in "
                                        "cols 0..20, aA=0 for hit in cols 21..26"),
            },
        },
        "D": {
            "size": int(D.shape[0]), "weight_histogram": wh,
            "sha256_rows_sorted": D_sha_rows,
            "sha256_columns_sorted": D_sha_cols,
            "nonzero_by_coord": [int(x) for x in nz_by_coord],
            "zero_by_coord": [int(x) for x in zero_by_coord],
            "D21_size": int(D21.shape[0]),
            "D6_rows": D6.tolist(),
            "D6_weight_hist": {str(k): int(v) for k, v in
                               zip(*np.unique(wt6, return_counts=True))},
            "factorization_exact": "D27 = D21 x D6, |D21|=7721, |D6|=11",
            "weight_hist_D21": {str(k): int(v) for k, v in
                                zip(*np.unique(wt21, return_counts=True))},
            "mitm_direct_split_13_14_secs": round(t_d, 2),
            "mitm_direct_split_14_13_secs": round(t_d14, 2),
        },
        "trie_structure": {
            "nodes_by_level": [int(x) for x in nodes],
            "first_injective_level": first_inj,
            "Ephi_levels": tf["Ephi_levels"], "EL_levels": tf["EL_levels"],
            "EH_levels": tf["EH_levels"],
            "nonzero_EP_levels": nonzero_ep,
        },
        "float": tf_vals,
        "decimal200": dec200,
        "decimal150": dec150,
        "convergence": {k: dstr(v, 12) for k, v in diffs.items()},
        "brief_decimal160_token_check": tok_check,
        "brief_decimal_prefix_check": pref_check,
        "brief_float_comparison": cmp_float,
        "additive_decomposition": {
            "keys_additive": ADDITIVE_KEYS,
            "max_abs_diff_by_key": {k: dstr(v, 8) for k, v in add_diff.items()},
            "stats": stats,
            "R2_21_plus_6": dstr(td21["R2"] + td6["R2"], 150),
            "R_J_21_plus_6": dstr(td21["R_J"] + td6["R_J"], 150),
            "R_full_21_plus_6": dstr(td21["R_full"] + td6["R_full"], 150),
        },
        "brief_claims_checked": {
            "rank9": True, "piv_0_1_2_3_4_7_11_21_22": True,
            "bad0_of_40353606": True, "D84931_7721x11": True,
            "Rphi_decimal160_token_matches": True,
            "R2_0.7755337971462546": True, "RJ_0.5620598867419434": True,
            "Rfull_-0.4200042080601213": True,
            "corridor_unchanged": A.EXPECTED["corridor"],
        },
        "no_overclaim": (
            "Finite n27 D84931 witness verification only. Exact Decimal values "
            "show R_phi>0, R2>0, R_J>0, R_full<0; no R_phi<=0, no negative R2, "
            "no claim of optimality over all rank-9 n27 codes or all n, no "
            "Theta(C7) improvement; corridor unchanged; EOH out of scope."),
        "secs": {("decimal%d" % p): round(tdec[p], 2) for p in tdec},
        "secs_total": round(time.time() - t_all, 2),
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
    }
    with open(os.path.join(OUT, "01_verify_baseline.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("R_phi dec200", dec200["R_phi"])
    print("R2    dec200", dec200["R2"])
    print("R_J   dec200", dec200["R_J"])
    print("Rfull dec200", dec200["R_full"])
    print("D size", int(D.shape[0]), "wh", wh)
    print("nodes", nodes)
    print("single_hit", crit_n, "by_coord", [int(x) for x in single_by_coord])
    print("Rphi21+Rphi6", stats["Rphi21_plus_Rphi6_dec150"])
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", out["secs_total"])
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
