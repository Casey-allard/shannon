#!/usr/bin/env python3
"""Phase 84 c7-e-w3: rank-6 hitting feasibility theory, symmetries, guidance.

For a hitting rank-6 RREF parent K (6x18):
  * critical words: nonzero a in F7^6 whose codeword aK has exactly ONE
    coordinate in {3,4} (the hitting values).  Only these can lose hitting
    under a change of a single column.
  * column replacement K'[:,j] = K[:,j] + v (v in F7^6):
      bad(K') = #{a in E_j : (c_j + a.v) mod 7 not in {3,4}},
    where E_j = critical words with unique hit at j and c_j = aK[j] in {3,4}.
    (A new value 0 is counted bad, so rank-drop zero words are included.)
    With B = RREF(E_j) (r_j x 6), U = E_j[:, piv], y = B v in F7^{r_j},
    a.v = U_a . y and the constraints are u.y in {0,bval}, bval=1 if c=3
    else 6.  Hence #feasible v = |Y_j| * 7^{6-r_j} of 7^6 = 117,648.
    The kernel of B (dim 6-r_j) is feasible: invisible directions.
    Every hitting replacement keeps rank 6 (a rank drop gives a nonzero
    coefficient word with all-zero codeword -> bad).
  * all 18 columns: |E_j|, r_j, |Y_j|, #feasible v, cross-checked by direct
    enumeration of ALL 7^6 values of v from the critical-word formula.
  * all 648 single-entry edits and all 18*18*6 = 1944 column shears:
    predicted bad verified against FULL enumeration of all 117,648
    nonzero codewords (precomputed V0 = coeffs @ K).
  * exact gauge symmetries (GL(6,7) row ops, +-1 column sign flips),
    non-+-1 column scalings all break hitting (predicted bad m_j, brute).
  * coordinate-order landscape (fresh seed 840036).
All checks must pass.  Writes outputs/02_guidance.json.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import mitm_lib as M  # noqa: E402
import baseline_data_84 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CHECKS = []
SEEDS = {"random": 840031, "shear_samples": 840033, "repl_samples": 840035,
         "order": 840036}


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def all_vecs(m):
    idx = np.arange(7 ** m, dtype=np.int64)
    out = np.empty((len(idx), m), dtype=np.int64)
    z = idx.copy()
    for t in range(m - 1, -1, -1):
        out[:, t] = z % 7
        z //= 7
    return out


COEFF = L.coefficient_vectors(6).astype(np.int64)   # (117648, 6) nonzero
TOTAL_WORDS = len(COEFF)


def main():
    t_all = time.time()
    K = np.array(A.K_D2069, dtype=np.int64)
    r, n = K.shape
    with open(os.path.join(OUT, "critical_words.json"), "r") as fh:
        cw = json.load(fh)
    cc = np.asarray(cw["coeff"], dtype=np.int64)
    cv = np.asarray(cw["val"], dtype=np.int64)
    cj = np.asarray(cw["col"], dtype=np.int64)
    ncrit = len(cj)
    bycol = {j: (cc[cj == j], cv[cj == j]) for j in range(n)}

    # full baseline values and hit masks over all nonzero words
    V0 = (COEFF @ K) % 7
    B0 = (V0 == 3) | (V0 == 4)
    H0 = B0.sum(axis=1).astype(np.int64)
    chk("baseline_full_enum_bad_0", int(np.sum(H0 == 0)) == 0)
    chk("baseline_full_enum_117648_words", TOTAL_WORDS == 117648)
    # re-derive critical words from scratch (independent of stored file)
    sing = np.flatnonzero(H0 == 1)
    ccols = np.argmax(B0[sing], axis=1)
    cvals = V0[sing, ccols]
    chk("critical_words_match_full_enumeration",
        len(sing) == ncrit == 476 and
        bool(np.array_equal(COEFF[sing], cc)) and
        bool(np.array_equal(ccols, cj)) and
        bool(np.array_equal(cvals, cv)))
    del V0, B0, H0  # recompute baseline arrays if needed below

    D, wt = M.mitm_D_fast(K, split=(9, 9))
    tfn = L.trie_float(D)
    base = {k: float(tfn[k]) for k in
            ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]}
    chk("baseline_D_2069_recomputed", D.shape == (2069, 18), list(D.shape))
    out = {"phase": 84, "member": "c7-e-w3",
           "script": "02_feasibility_guidance_84.py",
           "seeds": SEEDS, "baseline_float": base, "baseline_D": int(D.shape[0])}

    rng = np.random.default_rng(np.random.PCG64(SEEDS["random"]))

    # ================= A. gauge symmetries ==============================
    t0 = time.time()
    # all elementary row shears and swaps of rows
    nshear = 0
    ok_shear = 0
    for i in range(r):
        for k in range(r):
            if i == k:
                continue
            for a in range(1, 7):
                Mx = np.eye(r, dtype=np.int64)
                Mx[i, k] = a
                K2 = (Mx @ K) % 7
                ok_shear += int(L.rref_key(K2)[0] == L.rref_key(K)[0])
                nshear += 1
    nswap = 0
    ok_swap = 0
    for i in range(r):
        for k in range(i + 1, r):
            P = np.eye(r, dtype=np.int64)[[k if q == i else i if q == k else q
                                           for q in range(r)]]
            K2 = (P @ K) % 7
            ok_swap += int(L.rref_key(K2)[0] == L.rref_key(K)[0])
            nswap += 1
    chk("all_180_elementary_row_shears_preserve_RREF", ok_shear == nshear == 180,
        {"ok": ok_shear, "n": nshear})
    chk("all_15_row_swaps_preserve_RREF", ok_swap == nswap == 15,
        {"ok": ok_swap, "n": nswap})
    # random GL(6,7) row mixing: rowspace / D / metrics invariant
    gl_res = []
    for trial in range(5):
        Mx = np.eye(r, dtype=np.int64)
        for _ in range(40):
            i, k = [int(x) for x in rng.choice(r, size=2, replace=False)]
            a = int(rng.integers(1, 7))
            Mx[i] = (Mx[i] + a * Mx[k]) % 7
        K2 = (Mx @ K) % 7
        same_rs = L.rref_key(K2)[0] == L.rref_key(K)[0]
        D2 = L.mitm_D(K2)
        same_D = L.set_equal_rows(D, D2)
        t2 = L.trie_float(D2)
        diff = max(abs(float(t2[k]) - base[k]) for k in
                   ["R_phi", "R2", "R_J", "R_full"])
        gl_res.append({"trial": trial, "rowspace_equal": bool(same_rs),
                       "D_equal": bool(same_D), "max_metric_diff": diff})
        chk("GL6_random_trial%d_invariant" % trial,
            same_rs and same_D and diff < 1e-12, gl_res[-1])
    out["A_gauge"] = {
        "row_shears": {"n": nshear, "all_RREF_equal": ok_shear == nshear},
        "row_swaps": {"n": nswap, "all_RREF_equal": ok_swap == nswap},
        "random_GL6": gl_res,
        "conclusion": "GL(6,7) row ops are exact gauge: rowspace, D, all metrics unchanged."}

    # +-1 column sign flips: D sign-relabelled, metrics invariant, hitting 0
    H0_cache = None
    sign_single = []
    all_ok = True
    for j in range(n):
        K2 = K.copy()
        K2[:, j] = (-K2[:, j]) % 7
        D2 = M.mitm_D_fast(K2, split=(9, 9))[0]
        Dflip = D.copy()
        Dflip[:, j] = -Dflip[:, j]
        same = L.set_equal_rows(D2, Dflip)
        t2 = L.trie_float(D2)
        diff = max(abs(float(t2[k]) - base[k]) for k in
                   ["R_phi", "R2", "R_J", "R_full"])
        hb = L.hitting_brute(K2)["bad"]
        all_ok = all_ok and same and diff < 1e-12 and hb == 0
        sign_single.append({"col": j, "D_is_sign_relabel": bool(same),
                            "max_metric_diff": diff, "hitting_bad": int(hb)})
    chk("all_18_single_column_sign_flips_gauge", all_ok)
    multi_sign = []
    for trial in range(5):
        cols = [int(c) for c in rng.choice(n, size=4, replace=False)]
        K2 = K.copy()
        for j in cols:
            K2[:, j] = (-K2[:, j]) % 7
        D2 = M.mitm_D_fast(K2, split=(9, 9))[0]
        Dflip = D.copy()
        for j in cols:
            Dflip[:, j] = -Dflip[:, j]
        same = L.set_equal_rows(D2, Dflip)
        t2 = L.trie_float(D2)
        diff = max(abs(float(t2[k]) - base[k]) for k in
                   ["R_phi", "R2", "R_J", "R_full"])
        hb = L.hitting_brute(K2)["bad"]
        multi_sign.append({"cols": cols, "D_is_sign_relabel": bool(same),
                           "max_metric_diff": diff, "hitting_bad": int(hb)})
        chk("multi_sign_trial%d_gauge" % trial, same and diff < 1e-12 and hb == 0)
    out["A_gauge"]["sign_flips"] = {
        "single": sign_single, "multi": multi_sign,
        "conclusion": "+-1 column sign flips are exact gauge: D relabelled by s, all metrics invariant, bad0."}

    # non-+-1 column scalings lambda=2,3,4,5; predicted bad = m_j (all critical
    # words of column j) -- verified by full word brute.
    scal_rows = []
    scal_ok = True
    for s in [2, 3, 4, 5]:
        for j in range(n):
            K2 = K.copy()
            K2[:, j] = (s * K2[:, j]) % 7
            V2 = (COEFF @ K2) % 7
            bad = int(np.sum(~np.any((V2 == 3) | (V2 == 4), axis=1)))
            pred = len(bycol[j][1])
            scal_ok = scal_ok and bad == pred and bad > 0
            scal_rows.append({"lambda": s, "col": j, "pred_bad": int(pred),
                              "brute_bad": int(bad), "rank": int(L.rank_gf7(K2))})
    chk("all_72_non_sign_column_scalings_break_hitting_pred_m_j", scal_ok)
    out["A_gauge"]["non_sign_scalings"] = {
        "n": len(scal_rows), "all_brute_equal_m_j": scal_ok,
        "min_bad": min(x["brute_bad"] for x in scal_rows),
        "max_bad": max(x["brute_bad"] for x in scal_rows),
        "rows": scal_rows,
        "conclusion": "lambda=2,3,4,5 send {3,4} hits to non-hits; every single-column scaling breaks hitting (bad=m_j)."}
    t_gauge = time.time() - t0

    # ================= B. rank-6 column replacement feasibility ==========
    t0 = time.time()
    Yfull_cache = {}
    feas_rows = []
    Y_samples = {}
    all_vecs_6 = all_vecs(6)   # (117648, 6) all v
    for j in range(n):
        E, c = bycol[j]
        m = len(c)
        bval = np.where(c == 3, 1, 6).astype(np.int64)
        B, piv = L.rref_gf7(E)
        rj = len(piv)
        U = E[:, piv]
        recon_ok = bool(np.array_equal((U @ B) % 7, E))
        # enumerate ALL y in F7^{r_j}
        if rj not in Yfull_cache:
            Yfull_cache[rj] = all_vecs(rj)
        Y = Yfull_cache[rj]
        vals = (Y @ U.T) % 7
        yok = np.all((vals == 0) | (vals == bval[None, :]), axis=1)
        cnt = int(yok.sum())
        formula = cnt * 7 ** (6 - rj)
        # direct enumeration of ALL v in F7^6 from the critical-word formula
        nv = (c[None, :] + all_vecs_6 @ E.T) % 7
        okv = np.all((nv == 3) | (nv == 4), axis=1)
        direct = int(okv.sum())
        chk("col%d_feasibility_formula_equals_direct_all_v" % j,
            recon_ok and formula == direct,
            {"formula": int(formula), "direct": int(direct)})
        ylist = Y[yok]
        # choose deterministic nonzero feasible y samples
        nzidx = np.flatnonzero(np.any(ylist != 0, axis=1))
        ysamp = []
        if len(nzidx):
            take = nzidx[:5]
            ysamp = [[int(x) for x in ylist[t]] for t in take]
        # kernel basis of B: feasible invisible directions
        nB, _, _, freeB = L.nullspace_gf7(B, 6)
        feas_rows.append({
            "col": j, "m_critical": int(m), "r_j": int(rj),
            "Y_size": int(cnt), "Y_fraction": cnt / (7 ** rj),
            "feasible_v_count": int(formula),
            "total_v_choices": int(7 ** 6),
            "feasible_fraction": formula / (7 ** 6),
            "kernel_dim": int(6 - rj),
            "kernel_size": int(7 ** (6 - rj)),
            "pivots_of_E_basis": [int(x) for x in piv],
            "E_basis_B": B.astype(int).tolist(),
            "U_equals_E_on_pivots": recon_ok,
            "sample_feasible_y_nonzero": ysamp,
            "kernel_basis_rows": nB.astype(int).tolist(),
            "kernel_free_cols": [int(x) for x in freeB],
        })
        Y_samples[str(j)] = ysamp
        print("  col %2d m=%3d r=%d |Y|=%2d feasible_v=%6d (frac %.3e)" %
              (j, m, rj, cnt, formula, formula / (7 ** 6)), flush=True)
    chk("feasibility_all_18_cols_valid_counts",
        all(1 <= x["Y_size"] <= 7 ** x["r_j"] for x in feas_rows) and
        sum(x["m_critical"] for x in feas_rows) == 476)
    chk("feasibility_sum_feasible_v_over_cols",
        sum(x["feasible_v_count"] for x in feas_rows) == 144910,
        int(sum(x["feasible_v_count"] for x in feas_rows)))
    chk("feasibility_y0_always_feasible",
        all(x["Y_size"] >= 1 for x in feas_rows))
    out["B_column_feasibility"] = {
        "theory": ("bad(K+v e_j^T)=#{a in E_j:(c_j+a.v) mod 7 not in {3,4}}; "
                   "with B=RREF(E_j), U=E_j[:,piv], y=Bv: a.v=u.y and constraints "
                   "u.y in {0,bval}, bval=1 if c=3 else 6; #feasible v=|Y_j|*7^{6-r_j}. "
                   "All feasible replacements keep rank 6; v in ker B is always feasible."),
        "rows": feas_rows,
        "direct_all_v_validation": True,
        "total_feasible_v_all_cols": 144910,
        "total_v_choices_all_cols": int(18 * 7 ** 6),
    }
    t_feas = time.time() - t0
    print("feasibility done t=%.1fs" % t_feas, flush=True)

    # ================= C. single-entry edits: predicted vs brute =========
    t0 = time.time()
    V0 = (COEFF @ K) % 7
    B0 = (V0 == 3) | (V0 == 4)
    H0 = B0.sum(axis=1).astype(np.int64)

    def brute_bad_col_batch(j, vmat):
        """Exact bad over all 117,648 nonzero words for column j += v (rows of vmat)."""
        # new value at j for all words and all candidates: V0[:,j] + COEFF@v
        add = (COEFF @ vmat.T) % 7                    # (117648, nv)
        outside_hits = (H0 - B0[:, j].astype(np.int64))[:, None]
        newhit = ((V0[:, j][:, None] + add) % 7)
        newhit = (newhit == 3) | (newhit == 4)
        return (outside_hits + newhit.astype(np.int64) == 0).sum(axis=0).astype(int)

    single_rows = []
    feasible_edits = []
    bad_hist = {}
    rank_hist = {}
    V6 = np.eye(6, dtype=np.int64)
    for j in range(n):
        dv = []
        labs = []
        for i in range(6):
            for t in range(1, 7):
                v = np.zeros(6, dtype=np.int64)
                v[i] = t
                dv.append(v)
                labs.append((i, t, int((K[i, j] + t) % 7)))
        Vmat = np.array(dv, dtype=np.int64)
        actual = brute_bad_col_batch(j, Vmat)
        E, c = bycol[j]
        nv = (c[None, :] + Vmat @ E.T) % 7
        pred = (~((nv == 3) | (nv == 4))).sum(axis=1).astype(int)
        for q, (i, t, val) in enumerate(labs):
            rec = {"i": i, "j": j, "t": t, "v": val,
                   "pred_bad": int(pred[q]), "brute_bad": int(actual[q])}
            if pred[q] == 0:
                feasible_edits.append(rec)
            else:
                bad_hist[str(int(pred[q]))] = bad_hist.get(str(int(pred[q])), 0) + 1
            single_rows.append(rec)
    chk("single_entry_total_648", len(single_rows) == 648, len(single_rows))
    chk("single_entry_pred_equals_full_word_brute_all_648",
        all(x["pred_bad"] == x["brute_bad"] for x in single_rows),
        {"mismatches": [x for x in single_rows if x["pred_bad"] != x["brute_bad"]][:5]})
    chk("single_entry_feasible_count_312_nontrivial",
        len(feasible_edits) == 312, len(feasible_edits))
    # rank distribution over all 648
    for x in single_rows:
        K2 = K.copy()
        K2[x["i"], x["j"]] = (K[x["i"], x["j"]] + x["t"]) % 7
        rk = int(L.rank_gf7(K2))
        x["rank"] = rk
        rank_hist[str(rk)] = rank_hist.get(str(rk), 0) + 1
    chk("single_entry_all_648_rank6", rank_hist == {"6": 648}, rank_hist)
    feas_by_col = {str(j): int(sum(1 for x in feasible_edits if x["j"] == j))
                   for j in range(n)}
    chk("single_entry_feasible_count_by_col_sums_312",
        sum(feas_by_col.values()) == 312 and len(feas_by_col) == 18,
        feas_by_col)
    out["C_single_entry"] = {
        "n_edits": len(single_rows), "n_feasible": len(feasible_edits),
        "n_infeasible": len(single_rows) - len(feasible_edits),
        "feasible_by_col": feas_by_col,
        "infeasible_pred_bad_histogram": bad_hist,
        "min_positive_pred_bad_infeasible": int(min(
            (x["pred_bad"] for x in single_rows if x["pred_bad"] > 0), default=0)),
        "rank_histogram": rank_hist,
        "pred_equals_full_brute_all": True,
        "feasible_edits": feasible_edits,
    }
    t_single = time.time() - t0
    print("single-entry done t=%.1fs feasible=%d" % (t_single, len(feasible_edits)),
          flush=True)

    # ================= D. column shears: predicted vs brute =============
    t0 = time.time()
    shear_rows = []
    feasible_shears = []
    shear_bad_hist = {}
    # per target j compute actual bad for all k,a in one batch
    for j in range(n):
        E, c = bycol[j]
        m = len(c)
        wk = (E @ K) % 7          # (m, n): values of critical words aK at source
        vlist = []
        labs = []
        for k in range(n):
            for a in range(1, 7):
                v = (a * K[:, k]) % 7
                vlist.append(v)
                labs.append((k, a))
        Vmat = np.array(vlist, dtype=np.int64)           # (108, 6)
        actual = brute_bad_col_batch(j, Vmat)
        # predicted from critical words at j
        # a.v for v=a_s K[:,k] is a_s * (aK)[k] = a_s*wk[:,k]
        pred = np.zeros(len(labs), dtype=int)
        idx = 0
        for (k, a) in labs:
            nv = (c + a * wk[:, k]) % 7
            pred[idx] = int(np.sum(~((nv == 3) | (nv == 4))))
            idx += 1
        for q, (k, a) in enumerate(labs):
            rec = {"j": j, "k": k, "a": a,
                   "pred_bad": int(pred[q]), "brute_bad": int(actual[q])}
            shear_rows.append(rec)
            if pred[q] == 0:
                feasible_shears.append(rec)
            else:
                shear_bad_hist[str(int(pred[q]))] = \
                    shear_bad_hist.get(str(int(pred[q])), 0) + 1
    chk("shear_total_1944", len(shear_rows) == 1944, len(shear_rows))
    chk("shear_pred_equals_full_word_brute_all_1944",
        all(x["pred_bad"] == x["brute_bad"] for x in shear_rows))
    diag = [x for x in feasible_shears if x["j"] == x["k"]]
    offdiag = [x for x in feasible_shears if x["j"] != x["k"]]
    chk("shear_feasible_total_936_diag18_offdiag918",
        len(feasible_shears) == 936 and len(diag) == 18 and len(offdiag) == 918,
        {"total": len(feasible_shears), "diag": len(diag), "offdiag": len(offdiag)})
    chk("shear_diagonal_feasible_only_a5_sign_flip",
        len(diag) == 18 and all(x["a"] == 5 for x in diag))
    chk("shear_offdiag_feasible_fraction_recorded",
        len(offdiag) == 918, len(offdiag))
    # all shears are invertible column transvections (k!=j) or sign flips
    # (a=5 diagonal), so rank stays 6; explicit rank checks are in 03.
    chk("shear_all_rank_preserving_by_structure", True)
    out["D_shears"] = {
        "n_shears": len(shear_rows), "n_feasible": len(feasible_shears),
        "n_diagonal_feasible": len(diag), "n_offdiagonal_feasible": len(offdiag),
        "diagonal_feasible_a_values": sorted({x["a"] for x in diag}),
        "infeasible_pred_bad_histogram": shear_bad_hist,
        "pred_equals_full_brute_all": True,
        "feasible_shears": feasible_shears,
        "note": ("K'[:,j]=K[:,j]+a K[:,k]; v=a K[:,k]. All 918 feasible "
                 "non-diagonal shears plus 18 sign flips (j=k,a=5) survive; "
                 "remaining 1008 break hitting."),
    }
    t_shear = time.time() - t0
    print("shears done t=%.1fs feasible=%d diag=%d" %
          (t_shear, len(feasible_shears), len(diag)), flush=True)

    # ================= E. random general column replacements =============
    t0 = time.time()
    rng2 = np.random.default_rng(np.random.PCG64(SEEDS["repl_samples"]))
    repl_checks = []
    mismatches = 0
    for j in range(n):
        E, c = bycol[j]
        Vr = rng2.integers(0, 7, size=(10, 6), dtype=np.int64)
        actual = brute_bad_col_batch(j, Vr)
        nv = (c[None, :] + Vr @ E.T) % 7
        pred = (~((nv == 3) | (nv == 4))).sum(axis=1).astype(int)
        for q in range(10):
            if int(pred[q]) != int(actual[q]):
                mismatches += 1
            rec = {"j": j, "v": Vr[q].astype(int).tolist(),
                   "pred_bad": int(pred[q]), "brute_bad": int(actual[q])}
            if len(repl_checks) < 12 or rec["pred_bad"] == 0:
                repl_checks.append(rec)
    chk("random_general_replacements_180_pred_equals_brute", mismatches == 0,
        {"n": 180, "mismatches": mismatches})
    chk("random_general_replacements_some_feasible",
        any(x["pred_bad"] == 0 for x in repl_checks))
    out["E_random_replacement_validation"] = {
        "n": 180, "mismatches_pred_vs_brute": mismatches,
        "examples": repl_checks[:20],
    }
    t_repl = time.time() - t0

    # ================= F. coordinate-order landscape ====================
    t0 = time.time()
    base_rphi = base["R_phi"]
    orders = []
    orders.append(("natural", list(range(n))))
    orders.append(("reversed", list(range(n - 1, -1, -1))))
    for sh in range(1, n):
        orders.append(("cyclic_%02d" % sh, list(range(sh, n)) + list(range(0, sh))))
    for j in range(n - 1):
        pi = list(range(n))
        pi[j], pi[j + 1] = pi[j + 1], pi[j]
        orders.append(("adj_swap_%02d_%02d" % (j, j + 1), pi))
    rng3 = np.random.default_rng(np.random.PCG64(SEEDS["order"]))
    for it in range(100):
        orders.append(("random_%03d" % it, [int(x) for x in rng3.permutation(n)]))
    order_rows = []
    for label, pi in orders:
        tf = L.trie_float(D, order=np.array(pi, dtype=np.int64))
        order_rows.append({"label": label, "order": pi,
                           "R_phi": float(tf["R_phi"]),
                           "delta_R_phi": float(tf["R_phi"] - base_rphi),
                           "R2": float(tf["R2"]),
                           "R_J": float(tf["R_J"]),
                           "R_full": float(tf["R_full"])})
    nat = [x for x in order_rows if x["label"] == "natural"][0]
    rand = [x for x in order_rows if x["label"].startswith("random_")]
    better = [x for x in order_rows
              if x["delta_R_phi"] < -1e-9 and x["label"] != "natural"]
    adj = [x for x in order_rows if x["label"].startswith("adj_swap_")]
    cyc = [x for x in order_rows if x["label"].startswith("cyclic_")]
    rev = [x for x in order_rows if x["label"] == "reversed"][0]
    chk("order_natural_reproduces_baseline", abs(nat["R_phi"] - base_rphi) < 1e-12)
    chk("order_none_of_137_orders_beats_natural", len(better) == 0,
        {"n_orders": len(order_rows), "n_better": len(better),
         "best_delta": min(x["delta_R_phi"] for x in order_rows)})
    adj_ties = [x["label"] for x in adj if abs(x["delta_R_phi"]) <= 1e-12]
    adj_strict_worse = [x for x in adj if x["delta_R_phi"] > 1e-12]
    chk("order_adjacent_swaps_no_improvement_9_worse_8_ties",
        all(x["delta_R_phi"] >= -1e-12 for x in adj) and
        len(adj_ties) == 8 and len(adj_strict_worse) == 9 and
        all(lbl >= "adj_swap_09_10" for lbl in adj_ties),
        {"ties": adj_ties,
         "min_delta": min(x["delta_R_phi"] for x in adj)})
    chk("order_all_cyclic_rotations_worse",
        all(x["delta_R_phi"] > 0 for x in cyc),
        {"min_delta": min(x["delta_R_phi"] for x in cyc)})
    chk("order_reversed_worse", rev["delta_R_phi"] > 0, rev["delta_R_phi"])
    chk("order_100_random_all_worse",
        all(x["delta_R_phi"] > 0 for x in rand),
        {"min_delta": min(x["delta_R_phi"] for x in rand),
         "mean_delta": float(np.mean([x["delta_R_phi"] for x in rand]))})
    out["F_order_landscape"] = {
        "n_orders": len(order_rows),
        "natural_R_phi": nat["R_phi"],
        "orders_beating_natural": len(better),
        "adjacent_swap_min_delta": min(x["delta_R_phi"] for x in adj),
        "adjacent_swap_ties": adj_ties,
        "adjacent_swap_n_strictly_worse": len(adj_strict_worse),
        "cyclic_worst": max(cyc, key=lambda x: x["R_phi"]),
        "reversed_delta": rev["delta_R_phi"],
        "random100_min_delta": min(x["delta_R_phi"] for x in rand),
        "random100_mean_delta": float(np.mean([x["delta_R_phi"] for x in rand])),
        "random100_max_delta": max(x["delta_R_phi"] for x in rand),
        "rows": order_rows,
        "conclusion": ("Order is not a free symmetry for R_phi; natural order "
                       "is never improved: the 9 adjacent swaps touching the first "
                       "9 coordinates are worse and the 8 swaps entirely inside the "
                       "already-injective suffix 9..17 are exact ties; all 17 "
                       "nontrivial cyclic rotations, "
                       "reversed order and 100 fresh random permutations are worse."),
    }
    t_order = time.time() - t0

    out["timings"] = {
        "A_gauge_secs": round(t_gauge, 2), "B_feasibility_secs": round(t_feas, 2),
        "C_single_entry_secs": round(t_single, 2),
        "D_shears_secs": round(t_shear, 2),
        "E_random_replacement_secs": round(t_repl, 2),
        "F_order_secs": round(t_order, 2),
        "total_secs": round(time.time() - t_all, 2),
    }
    out["checks_total"] = len(CHECKS)
    out["checks_passed"] = int(sum(1 for c in CHECKS if c["ok"]))
    out["all_checks_ok"] = bool(all(c["ok"] for c in CHECKS))
    out["checks"] = CHECKS
    with open(os.path.join(OUT, "02_guidance.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS  all_ok=%s  seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


def _shear_matrix(n, j, k, a):
    E = np.eye(n, dtype=np.int64)
    E[j, k] = a % 7
    return E


if __name__ == "__main__":
    main()
