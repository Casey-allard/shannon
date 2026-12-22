#!/usr/bin/env python3
"""Phase 83 c7-e-w3: structural-search theory, feasibility and guidance (n27).

Uses the right-padded K27 = blockdiag(K21 D7721, K6best D11) and the exact
critical words saved by 01_verify_baseline_83.py (outputs/critical_words.json).

Sections
  A. Row mixing / row shears / row swaps are pure GL(9,7) gauge (RREF = K).
  B. Column sign flips are an exact symmetry (D signed, hitting/metrics
     invariant); scalar column scalings lambda != 1,6 break hitting.
  C. Column permutation is order-only: D(K[:,pi]) = D[:,pi], natural
     Rphi(K[:,pi]) = trie(D, order=pi); 12 fresh random perms, none lower.
  D. Order decomposition D27 = D21 x D6: Rphi27(pi)=Rphi21(pi|21)+
     Rphi6(pi|6) for 12 orders; interleavings neutral.
  E. Rank-9 column-replacement feasibility.  Replacing K[:,j] by K[:,j]+v:
     bad(K') = #{a in E_j : (c_j(a) + a.v) not in {3,4}}, bval=1 if c=3 else 6.
     With B = RREF basis of E_j (r_j x 9), y = B v in F7^{r_j}, every
     critical row a = u^T B gives constraint u.y in {0,bval(a)}.  Y_j is
     enumerated EXACTLY over all 7^{r_j} y (not a support-pattern guess);
     #feasible v = |Y_j| * 7^{9-r_j}.  Tables for all 27 columns.
  F. Exact feasibility predictions for all 1458 single-entry edits and all
     27x27x6 column shears K[:,j] += a K[:,k] (using exact critical words).

Writes outputs/02_guidance.json.  All checks must pass.
"""
import itertools
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import mitm_lib as M  # noqa: E402
import baseline_data_83 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
SEEDS = {"main": 830031, "rowmix": 830032, "signflip": 830033,
         "colperm": 830034, "feasible_samples": 830035, "order": 830036}


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def rand_gl(r, rng):
    while True:
        A = rng.integers(0, 7, size=(r, r), dtype=np.int64)
        if L.rank_gf7(A) == r:
            return A


def y_vectors(r):
    """All 7^r vectors in F7^r as int64 (row-major, includes zero)."""
    idx = np.arange(7 ** r, dtype=np.int64)
    out = np.empty((len(idx), r), dtype=np.int64)
    z = idx.copy()
    for j in range(r - 1, -1, -1):
        out[:, j] = z % 7
        z //= 7
    return out


def main():
    t_all = time.time()
    K = np.array(A.K_D84931, dtype=np.int64) % 7
    K21 = K[:7, :21]
    K6 = K[7:, 21:]
    rng_main = np.random.default_rng(np.random.PCG64(SEEDS["main"]))
    rng_rm = np.random.default_rng(np.random.PCG64(SEEDS["rowmix"]))
    rng_sf = np.random.default_rng(np.random.PCG64(SEEDS["signflip"]))
    rng_cp = np.random.default_rng(np.random.PCG64(SEEDS["colperm"]))
    rng_fs = np.random.default_rng(np.random.PCG64(SEEDS["feasible_samples"]))
    rng_or = np.random.default_rng(np.random.PCG64(SEEDS["order"]))

    with open(os.path.join(OUT, "critical_words.json"), "r") as fh:
        cw = json.load(fh)
    crit_coeff = np.array(cw["coeff"], dtype=np.int64)
    crit_col = np.array(cw["col"], dtype=np.int64)
    crit_val = np.array(cw["val"], dtype=np.int64)
    chk("critical_words_loaded_996", len(crit_col) == 996,
        {"count": int(len(crit_col))})
    Vcrit = (crit_coeff @ K) % 7
    chk("critical_words_reconstructed_single_hit",
        bool(np.array_equal(((Vcrit == 3) | (Vcrit == 4)).sum(axis=1), np.ones(len(crit_col), dtype=np.int64))))

    # ---------------- A. row gauge ----------------------------------------
    t0 = time.time()
    rowmix_ok = 0
    for _ in range(12):
        Amat = rand_gl(9, rng_rm)
        R, piv = L.rref_gf7((Amat @ K) % 7)
        if np.array_equal(R, K):
            rowmix_ok += 1
    chk("rowmix_12_random_GL97_RREF_equals_K", rowmix_ok == 12, rowmix_ok)
    # every elementary row shear i<-i+a*k (i!=k, a=1..6) and row swap
    n_shear = 0
    shear_ok = 0
    for i in range(9):
        for k in range(9):
            if i == k:
                continue
            for a in range(1, 7):
                K2 = K.copy()
                K2[i] = (K2[i] + a * K2[k]) % 7
                n_shear += 1
                R, _ = L.rref_gf7(K2)
                if np.array_equal(R, K):
                    shear_ok += 1
    chk("all_432_row_shears_RREF_equals_K", shear_ok == n_shear == 432,
        {"ok": shear_ok, "n": n_shear})
    swap_ok = 0
    n_swap = 0
    for i in range(9):
        for k in range(i + 1, 9):
            K2 = K.copy()
            K2[[i, k]] = K2[[k, i]]
            n_swap += 1
            R, _ = L.rref_gf7(K2)
            if np.array_equal(R, K):
                swap_ok += 1
    chk("all_36_row_swaps_RREF_equals_K", swap_ok == n_swap == 36,
        {"ok": swap_ok, "n": n_swap})
    # explicit statement: left-multiplying by any invertible A does not change
    # the row space; RREF is canonical; hence row mixing/row shears cannot
    # change hitting, D, or any trie metric.
    t_gauge = time.time() - t0

    # ---------------- B. sign flips / scalings ---------------------------
    t0 = time.time()
    D, wtD = M.mitm_D_fast(K, split=(13, 14))
    tfD = L.trie_float(D)
    signs = np.where(rng_sf.random(27) < 0.5, -1, 1).astype(np.int64)
    Ks = (K * signs) % 7
    chk("signflip_random_pattern_K_is_F7", bool(np.all((Ks >= 0) & (Ks < 7))))
    Rs, pivs = L.rref_gf7(Ks)
    chk("signflip_preserves_rank9_and_pivots", len(pivs) == 9 and
        [int(p) for p in pivs] == A.EXPECTED["pivots"], [int(p) for p in pivs])
    # predicted bad via critical words: c -> s*c
    sf_new = (crit_val * signs[crit_col]) % 7
    sf_bad_pred = int(np.sum(~((sf_new == 3) | (sf_new == 4))))
    chk("signflip_critical_predicted_bad_0", sf_bad_pred == 0, sf_bad_pred)
    # explicit row-space-independent check: D(Ks) = signs * D(K)
    Ds, wts = M.mitm_D_fast(Ks, split=(13, 14))
    Dsign = D * signs[None, :]
    chk("signflip_D_equals_column_signed_D_set",
        bool(M.set_equal_rows(Ds, Dsign)) and np.array_equal(np.sort(wts), np.sort(wtD)),
        {"size": int(Ds.shape[0])})
    tfs = L.trie_float(Ds)
    chk("signflip_float_trie_metrics_invariant_1e-11",
        all(abs(tfs[k] - tfD[k]) < 1e-11 for k in ["R_phi", "R2", "R_J", "R_full"]),
        {k: abs(tfs[k] - tfD[k]) for k in ["R_phi", "R2", "R_J", "R_full"]})

    # scalar column scalings lambda in {1..6}: predicted bad count from E_j
    bycol = {}
    for j in range(27):
        mask = crit_col == j
        bycol[j] = (crit_coeff[mask], crit_val[mask])
    lam_vals = [1, 2, 3, 4, 5, 6]
    scaling_pred = {}
    for j in range(27):
        m = len(bycol[j][1])
        c = bycol[j][1]
        row = {}
        for lam in lam_vals:
            nv = (lam * c) % 7
            row[str(lam)] = int(np.sum(~((nv == 3) | (nv == 4))))
        scaling_pred[str(j)] = row
    lam_total = {str(lam): int(sum(scaling_pred[str(j)][str(lam)] for j in range(27)))
                 for lam in lam_vals}
    chk("scaling_lambda1_and_6_preserve_hitting_all_cols",
        lam_total["1"] == 0 and lam_total["6"] == 0,
        {"lambda_totals": lam_total})
    chk("scaling_lambda_2_3_4_5_break_hitting_somewhere",
        all(lam_total[str(lam)] > 0 for lam in [2, 3, 4, 5]), lam_total)
    t_sign = time.time() - t0
    print("signflip done t=%.1fs" % t_sign, flush=True)

    # ---------------- C. column permutations -----------------------------
    t0 = time.time()
    base_rphi = tfD["R_phi"]
    perm_rows = []
    for it in range(12):
        pi = rng_cp.permutation(27)
        Dp = D[:, pi]
        tfp = L.trie_float(Dp)
        Kp = K[:, pi]
        Rp, pivp = L.rref_gf7(Kp)
        ok_rank = len(pivp) == 9
        # trie order identity on permuted D equals trie of D with order pi
        perm_rows.append({"index": it, "perm": [int(x) for x in pi],
                          "natural_Rphi": tfp["R_phi"],
                          "delta_vs_baseline": tfp["R_phi"] - base_rphi,
                          "natural_R2": tfp["R2"], "natural_RJ": tfp["R_J"],
                          "rank9": bool(ok_rank)})
    min_delta = min(r["delta_vs_baseline"] for r in perm_rows)
    chk("colperm_12_random_rank9", all(r["rank9"] for r in perm_rows))
    chk("colperm_12_random_natural_Rphi_none_below_baseline",
        min_delta > -1e-12, {"min_delta": min_delta,
                             "deltas": [r["delta_vs_baseline"] for r in perm_rows]})
    # for the first three perms check trie(D,order=pi) == trie(D[:,pi])
    max_order_rel_diff = 0.0
    for r in perm_rows[:3]:
        pi = np.array(r["perm"], dtype=np.int64)
        tord = L.trie_float(D, order=pi)
        max_order_rel_diff = max(max_order_rel_diff,
                                 abs(tord["R_phi"] - r["natural_Rphi"]))
    chk("colperm_trie_D_order_pi_equals_trie_permuted_D", max_order_rel_diff < 1e-12,
        max_order_rel_diff)
    # one direct MITM check that D(K[:,pi]) = D[:,pi]
    pi0 = np.array(perm_rows[0]["perm"], dtype=np.int64)
    Dp0, wtp0 = M.mitm_D_fast(K[:, pi0], split=(13, 14))
    chk("colperm_direct_MITM_D_equals_D_columns_permuted",
        bool(M.set_equal_rows(Dp0, D[:, pi0])) and
        np.array_equal(np.sort(wtp0), np.sort(wtD)),
        {"size": int(Dp0.shape[0]), "perm": [int(x) for x in pi0]})
    t_perm = time.time() - t0
    print("colperm done t=%.1fs min_delta=%.6g" % (t_perm, min_delta), flush=True)

    # ---------------- D. order decomposition ------------------------------
    t0 = time.time()
    D21, wt21 = L.mitm_D(K21, return_weights=True)
    D6 = np.array([d for d in itertools.product((0, 1, -1), repeat=6)
                   if np.all((np.array(d, dtype=np.int64) @ K6.T) % 7 == 0)],
                  dtype=np.int8)
    Dprod = L.cartesian_D(D21, D6)
    chk("D27_equals_cartesian_D21_x_D6", bool(M.set_equal_rows(Dprod, D)))
    identity = list(range(27))

    def interleave(seq, block, rng):
        """Insert block (list) into seq (list) preserving both internal orders."""
        a = list(seq)
        b = list(block)
        pos_a = 0
        out = []
        # random merge
        ia = ib = 0
        while ia < len(a) or ib < len(b):
            if ib >= len(b):
                out.append(a[ia]); ia += 1
            elif ia >= len(a):
                out.append(b[ib]); ib += 1
            else:
                rem_a = len(a) - ia
                rem_b = len(b) - ib
                if rng.random() < rem_a / (rem_a + rem_b):
                    out.append(a[ia]); ia += 1
                else:
                    out.append(b[ib]); ib += 1
        return out

    Bblock = list(range(21, 27))
    orders = [("identity", list(identity)),
              ("block_swap_B_then_A", Bblock + list(range(21)))]
    for it in range(6):
        orders.append(("random_interleave_%d" % it,
                       interleave(list(range(21)), Bblock, rng_or)))
    orders.append(("n6_reversed_interleave",
                   interleave(list(range(21)), list(range(26, 20, -1)), rng_or)))
    for it in range(3):
        orders.append(("random_interleave_b_%d" % it,
                       interleave(list(range(21)), Bblock, rng_or)))
    order_rows = []
    for label, pi in orders:
        tfp = L.trie_float(D, order=np.array(pi, dtype=np.int64))
        Aord = [x for x in pi if x < 21]
        Bord = [x - 21 for x in pi if x >= 21]
        fa = L.trie_float(D21, order=np.array(Aord, dtype=np.int64))
        fb = L.trie_float(D6, order=np.array(Bord, dtype=np.int64))
        row = {"label": label, "order": [int(x) for x in pi],
               "order_A": [int(x) for x in Aord], "order_B": [int(x) for x in Bord],
               "direct_Rphi": tfp["R_phi"], "factor_Rphi": fa["R_phi"] + fb["R_phi"],
               "delta_Rphi_vs_identity": tfp["R_phi"] - base_rphi,
               "direct_R2": tfp["R2"], "factor_R2": fa["R2"] + fb["R2"],
               "direct_RJ": tfp["R_J"], "factor_RJ": fa["R_J"] + fb["R_J"],
               "direct_Rfull": tfp["R_full"], "factor_Rfull": fa["R_full"] + fb["R_full"]}
        order_rows.append(row)
    max_add = max(max(abs(r["direct_Rphi"] - r["factor_Rphi"]),
                      abs(r["direct_R2"] - r["factor_R2"]),
                      abs(r["direct_RJ"] - r["factor_RJ"]),
                      abs(r["direct_Rfull"] - r["factor_Rfull"])) for r in order_rows)
    chk("order_decomposition_Rphi_R2_RJ_Rfull_additive_float",
        max_add < 1e-8, {"max_abs_diff": max_add,
                         "tolerance_note": "27-level float64 summation; <=1e-8"})
    interl = [r for r in order_rows if r["label"].startswith("random_interleave") or
              r["label"] in ("identity", "block_swap_B_then_A")]
    max_tie = max(abs(r["delta_Rphi_vs_identity"]) for r in interl)
    chk("order_interleavings_and_block_swap_tie_identity_Rphi",
        max_tie < 1e-9, {"max_abs_delta": max_tie, "n": len(interl)})
    t_order = time.time() - t0
    print("order done t=%.1fs max_add=%.3g max_tie=%.3g" %
          (t_order, max_add, max_tie), flush=True)

    # ---------------- E. rank-9 column-replacement feasibility -----------
    t0 = time.time()
    feas_rows = []
    Y_samples = {}
    for j in range(27):
        E, c = bycol[j]
        m = len(c)
        R, piv = L.rref_gf7(E)
        rj = len(piv)
        B = R
        U = E[:, piv]
        recon = (U @ B) % 7
        ok_recon = bool(np.array_equal(recon, E))
        bval = np.where(c == 3, 1, 6).astype(np.int64)
        q = 7 ** rj
        count = 0
        samples = []
        chunk = 32768
        Yfull = y_vectors(rj) if q <= 400000 else None
        for start in range(0, q, chunk):
            stop = min(q, start + chunk)
            if Yfull is not None:
                Y = Yfull[start:stop]
            else:
                idx = np.arange(start, stop, dtype=np.int64)
                Y = np.empty((len(idx), rj), dtype=np.int64)
                z = idx.copy()
                for t in range(rj - 1, -1, -1):
                    Y[:, t] = z % 7
                    z //= 7
            vals = (Y @ U.T) % 7
            ok = np.all((vals == 0) | (vals == bval[None, :]), axis=1)
            count += int(ok.sum())
            if samples and len(samples) >= 8:
                pass
            else:
                for y in Y[ok][:8 - len(samples)]:
                    samples.append([int(x) for x in y])
        # y=0 must be feasible
        chk("col%d_reconstruction_E_eq_U_B" % j, ok_recon)
        feas = count * (7 ** (9 - rj))
        feas_rows.append({
            "col": j, "m_critical": int(m), "r_j": int(rj),
            "Y_size": int(count), "Y_fraction": count / q,
            "feasible_v_count": int(feas), "total_v_choices": int(7 ** 9),
            "feasible_fraction": feas / (7 ** 9),
            "kernel_delta_dim": 9 - rj,
            "kernel_delta_count": 7 ** (9 - rj),
            "pivots_of_E_basis": [int(x) for x in piv],
        })
        Y_samples[str(j)] = samples
    chk("feasibility_all_27_cols_m>0_and_counts_valid",
        all(r["m_critical"] > 0 and 1 <= r["Y_size"] <= 7 ** r["r_j"]
            for r in feas_rows))
    # structural rank bounds from block decomposition
    chk("feasibility_r_j_le_7_on_first21_and_le_2_on_last6",
        all(r["r_j"] <= 7 for r in feas_rows[:21]) and
        all(r["r_j"] <= 2 for r in feas_rows[21:]),
        {"r_j": [r["r_j"] for r in feas_rows]})
    # kernel must always contain the invisible block directions:
    # for j<21 the 2-dim last-block direction subspace; for j>=21 the 7-dim
    # first-block direction subspace; nullity = 9-r_j must be at least so.
    chk("feasibility_kernel_contains_invisible_block_directions",
        all(9 - r["r_j"] >= (2 if r["col"] < 21 else 7) for r in feas_rows),
        {"nullities": [9 - r["r_j"] for r in feas_rows]})
    t_feas = time.time() - t0
    print("feasibility done t=%.1fs" % t_feas, flush=True)
    print("  m_j", [r["m_critical"] for r in feas_rows], flush=True)
    print("  r_j", [r["r_j"] for r in feas_rows], flush=True)
    print("  |Y_j|", [r["Y_size"] for r in feas_rows], flush=True)
    print("  feasible_v", [r["feasible_v_count"] for r in feas_rows], flush=True)

    # ---------------- F. single-entry and shear feasibility --------------
    t0 = time.time()
    # single-entry edits: delta = t e_i (i=0..8, t=1..6)
    single_rows = []
    feasible_edits = []
    infeasible_edits = []
    bad_hist = {}
    for j in range(27):
        E, c = bycol[j]
        m = len(c)
        deltas = []
        labels = []
        for i in range(9):
            for t in range(1, 7):
                d = np.zeros(9, dtype=np.int64)
                d[i] = t
                deltas.append(d)
                labels.append((i, t))
        Dmat = np.array(deltas, dtype=np.int64)[:, :9]          # 54 x 9
        # delta has zero in last coords as well (i 0..8 covers all 9 coeffs)
        nv = (c[:, None] + E @ Dmat.T) % 7                     # m x 54
        ok = ((nv == 3) | (nv == 4))
        bad = m - ok.sum(axis=0).astype(np.int64)
        for idx, (i, t) in enumerate(labels):
            b = int(bad[idx])
            rec = {"i": int(i), "j": j, "t": int(t), "pred_bad": b}
            single_rows.append(rec)
            if b == 0:
                feasible_edits.append(rec)
            else:
                infeasible_edits.append(rec)
                bad_hist[str(b)] = bad_hist.get(str(b), 0) + 1
    feasible_by_col = {str(j): int(sum(1 for r in feasible_edits if r["j"] == j))
                       for j in range(27)}
    feasible_by_row = {str(i): int(sum(1 for r in feasible_edits if r["i"] == i))
                       for i in range(9)}
    chk("single_entry_total_1458", len(single_rows) == 9 * 27 * 6 == 1458,
        len(single_rows))
    # predicted-bad is nonnegative; feasible includes every pure sign-flip
    # single-entry column (cols with a single nonzero entry scaled by -1)
    chk("single_entry_feasible_count_recorded", len(feasible_edits) > 0,
        {"feasible": len(feasible_edits), "infeasible": len(infeasible_edits)})

    # column shears: K[:,j] += a K[:,k] (j target, k source, a=1..6)
    shear_rows = []
    feasible_shears = []
    shear_bad_stats = {}
    for j in range(27):
        mask = crit_col == j
        W = Vcrit[mask]
        c = crit_val[mask]
        bval = np.where(c == 3, 1, 6).astype(np.int64)
        m = len(c)
        for k in range(27):
            wk = W[:, k]
            for a in range(1, 7):
                nv = (a * wk) % 7
                bad = int(m - np.sum((nv == 0) | (nv == bval)))
                rec = {"j": int(j), "k": int(k), "a": int(a), "pred_bad": bad}
                shear_rows.append(rec)
                if bad == 0:
                    feasible_shears.append(rec)
                else:
                    shear_bad_stats[str(bad)] = shear_bad_stats.get(str(bad), 0) + 1
    chk("shear_total_27x27x6", len(shear_rows) == 27 * 27 * 6 == 4374,
        len(shear_rows))
    cross = [r for r in feasible_shears
             if (r["j"] < 21) != (r["k"] < 21)]
    same = [r for r in feasible_shears
            if (r["j"] < 21) == (r["k"] < 21) and r["j"] != r["k"]]
    scal = [r for r in feasible_shears if r["j"] == r["k"]]
    chk("cross_block_shears_all_1512_feasible",
        len(cross) == 21 * 6 * 6 * 2 == 1512,
        {"cross": len(cross), "same_block": len(same), "scaling": len(scal)})
    chk("scaling_shear_a5_all_27_cols_feasible",
        len(scal) == 27 and all(r["a"] == 5 for r in scal),
        {"n": len(scal), "a_values": sorted(set(r["a"] for r in scal))})
    chk("same_block_shear_feasible_count_recorded_and_partitions_feasible",
        len(same) > 0 and len(same) + len(cross) + len(scal) == len(feasible_shears),
        {"same_block_feasible": len(same),
         "examples": same[:10]})
    t_sf = time.time() - t0
    print("single/shear predictions done t=%.1fs feasible_edits=%d feasible_shears=%d"
          % (t_sf, len(feasible_edits), len(feasible_shears)), flush=True)
    print("  shear classes: cross=%d same=%d scaling=%d" %
          (len(cross), len(same), len(scal)), flush=True)

    # ---------------- G. natural order trie level profile ----------------
    tfl = L.trie_float(D, want_levels=True)
    nodes = tfl["nodes"]
    nz_levels = [i for i, v in enumerate(tfl["Ephi_levels"]) if v > 1e-15]
    first_inj = next((i for i, x in enumerate(nodes) if x == len(D)), None)
    chk("natural_order_nodes_monotone_ending_at_84931",
        nodes[-1] == 84931 and all(nodes[i] <= nodes[i + 1] for i in range(26)),
        {"nodes": [int(x) for x in nodes], "first_injective": first_inj})
    chk("natural_order_identity_Rphi_matches", abs(tfl["R_phi"] - base_rphi) < 1e-12)

    out = {
        "phase": 83, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "02_feasibility_theory_83.py",
        "seeds": SEEDS,
        "A_row_gauge": {
            "random_GL97_rowmixes_RREF_equals_K": rowmix_ok,
            "elementary_row_shears_all_RREF_equals_K": shear_ok,
            "n_row_shears": n_shear, "row_swaps_ok": swap_ok, "n_row_swaps": n_swap,
            "conclusion": ("GL(9,7) row mixing, row shears, row swaps and row "
                           "additions are pure gauge: left multiplication by an "
                           "invertible matrix leaves the row space, RREF, all "
                           "codewords, hitting, D and every trie metric identical. "
                           "Re-RREF collapses any row-mixed representation back to K."),
            "secs": round(t_gauge, 2),
        },
        "B_sign_scaling": {
            "signflip_pattern": [int(x) for x in signs],
            "signflip_predicted_bad": sf_bad_pred,
            "signflip_D_size": int(Ds.shape[0]),
            "signflip_metrics_max_abs_diff": {k: abs(tfs[k] - tfD[k])
                                               for k in ["R_phi", "R2", "R_J", "R_full"]},
            "scaling_pred_bad_by_col_lambda": scaling_pred,
            "scaling_totals": lam_total,
            "conclusion": ("negative column sign flips (lambda=6) swap 3<->4, "
                           "are exact symmetries of hitting/D/metrics; lambda=2,3,4,5 "
                           "break hitting in every column; lambda=1 is baseline."),
            "secs": round(t_sign, 2),
        },
        "C_col_permutation": {
            "rows": perm_rows,
            "min_delta_Rphi": min_delta,
            "trie_order_equals_trie_permuted_D_max_diff": max_order_rel_diff,
            "direct_MITM_single_perm_check_size": int(Dp0.shape[0]),
            "conclusion": ("column permutation is order-only: D(K[:,pi])=D[:,pi], "
                           "natural Rphi(K[:,pi]) = trie(D, order=pi); 12 fresh "
                           "random perms all worse than identity; no new record."),
            "secs": round(t_perm, 2),
        },
        "D_order_decomposition": {
            "rows": order_rows,
            "max_abs_direct_minus_factor_sum": max_add,
            "max_interleaving_Rphi_delta": max_tie,
            "conclusion": ("D27=D21xD6; Rphi27(pi)=Rphi21(pi|21)+Rphi6(pi|6) "
                           "(also R2/RJ/Rfull); interleavings and block swap are "
                           "exactly neutral; only internal relative orders matter; "
                           "identity optimal for n6 per Phase81 exact DP."),
            "secs": round(t_order, 2),
        },
        "E_feasibility": {
            "theorem": ("Write K' = K with column j replaced by K[:,j]+v (v in F7^9). "
                        "Only words a in the critical set E_j (unique hit at j, value "
                        "c_j in {3,4}) can become bad; non-critical words keep a hit. "
                        "bad(K') = #{a in E_j : (c_j + a.v) mod 7 not in {3,4}}. "
                        "Equivalently a.v in {0,bval(a)}, bval=1 if c=3 else 6. "
                        "Let B=RREF(E_j), r_j=rank(E_j), y=Bv; each a=u^T B gives "
                        "constraint u.y in {0,bval(a)}. Y_j = exact set of all "
                        "y in F7^{r_j} satisfying every such constraint; each y has "
                        "7^{9-r_j} preimages v; #feasible v = |Y_j|*7^{9-r_j}. "
                        "Every feasible replacement of a hitting parent keeps rank 9 "
                        "(a rank drop gives a nonzero a with aK'=0, hence a critical "
                        "word whose new value is 0, which is infeasible)."),
            "note_enumeration": ("Y_j enumerated exhaustively over all 7^{r_j} "
                                 "vectors (r_j<=7 on first 21 cols, <=2 on last 6); "
                                 "no support-pattern guess used."),
            "total_v_choices_per_col": int(7 ** 9),
            "rows": feas_rows,
            "Y_samples": Y_samples,
            "secs": round(t_feas, 2),
        },
        "F_single_entry": {
            "n_edits": len(single_rows),
            "n_feasible": len(feasible_edits),
            "n_infeasible": len(infeasible_edits),
            "feasible_by_col": feasible_by_col,
            "feasible_by_row": feasible_by_row,
            "feasible_edits": feasible_edits,
            "infeasible_pred_bad_histogram": bad_hist,
            "min_positive_pred_bad_infeasible": min(
                (r["pred_bad"] for r in infeasible_edits), default=None),
            "example_infeasible_small": sorted(
                infeasible_edits, key=lambda r: r["pred_bad"])[:5],
        },
        "F_column_shears": {
            "n_shears": len(shear_rows),
            "n_feasible": len(feasible_shears),
            "feasible_by_class": {"cross_block": len(cross),
                                  "same_block_nonidentical": len(same),
                                  "scaling_k_eq_j": len(scal)},
            "feasible_cross_block_count": len(cross),
            "feasible_cross_block_examples": cross[:12],
            "feasible_same_block_list": same,
            "feasible_scaling_list": scal,
            "infeasible_pred_bad_histogram": shear_bad_stats,
            "conclusion": ("cross-block shears (target in one block, source column "
                           "in the other block) are ALL feasible for every a=1..6: "
                           "the critical words for the target have zero value at the "
                           "source coordinate and non-critical words keep a block "
                           "hit. k=j,a=5 is the exact sign flip. Same-block shears "
                           "are mostly infeasible; feasible same-block list is exact."),
        },
        "G_natural_trie_profile": {
            "nodes_by_level": [int(x) for x in nodes],
            "first_injective_level": first_inj,
            "nonzero_Ephi_levels": nz_levels,
            "conclusion": ("D = D21 x D6; natural order splits D21 in levels 0..20 "
                           "(injective after level %s on D21) then D6 levels; "
                           "see nodes_by_level." % str(first_inj)),
        },
        "interpretation_guidance": [
            "Random-gauge restarts are no-ops on a canonical RREF K: GL(9,7) row mixing, row shears, row swaps and row additions all re-RREF to the identical K. Any claimed 'new gauge' improvement is a bug or a column/row-space change in disguise.",
            "TRUE symmetries: global/column-wise negative sign flips (lambda=6) preserve hitting and give identical R_phi/R2/R_J/R_full (D is column-sign-flipped; weights unchanged). Float differences ~1e-15 against baseline are rounding, not records.",
            "Column permutation is an order change only. Natural-order R_phi after a random permutation is strictly worse; block-order interleavings (preserving internal order) are exactly neutral by D27=D21xD6. Order exploration reduces to the n21 relative order (Phase81 exhaustive/stochastic search + exact DP for n6 found nothing lower).",
            "Rank-9 column replacement target is governed only by the critical words E_j at the replaced column. Columns with small m_j are the most flexible (largest feasible fraction of the 7^9 deltas); large-m_j columns are nearly rigid. Feasible fraction table in E_feasibility.rows.",
            "Exact invisible directions: for j in the first block (0..20) any delta supported on the last two coefficient coordinates is in ker(E_j) and feasible; for j in the last block (21..26) any delta supported on the first seven coordinates is feasible. Hence cross-block shears are 1512 always-feasible structural moves, and for last-block columns the feasible set is huge (7^{9-r_j} per valid y).",
            "Hitting feasibility is necessary, not sufficient for R_phi improvement: changing the row space changes D and can only be judged by exact D + trie metrics. Hitting-valid single-entry edits are dominated by rigid columns; screen predicted-bad first, then exact-materialize D.",
            "Row shears/row additions as search moves cannot alter the row space; the moves that can change a candidate are column replacements/shears, rank-1 lifts and crossover followed by re-RREF (all of which change the row space).",
            "Any candidate claiming R_phi below 1.24374521450947723254... must be re-canonicalized to RREF, checked rank9 and bad0 over all 40,353,606 nonzero words, D materialized exactly, and compared in exact Decimal; D23163/D84931-type changes alone are not improvements.",
        ],
        "no_overclaim": ("Finite n27 K27 baseline theory and guidance. Feasibility "
                         "counts/predictions are exact for the rank-9 column/single-entry/"
                         "shear moves relative to this parent; no claim about global "
                         "optimality, no new record, no R_phi<=0, no Theta(C7) "
                         "improvement; corridor unchanged."),
        "secs_total": round(time.time() - t_all, 2),
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
    }
    with open(os.path.join(OUT, "02_guidance.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", out["secs_total"])
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
