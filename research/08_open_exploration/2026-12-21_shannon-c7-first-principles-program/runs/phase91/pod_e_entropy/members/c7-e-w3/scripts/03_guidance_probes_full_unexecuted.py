#!/usr/bin/env python3
"""Phase 91 c7-e-w3: feasibility / guidance / structural probes on n27.

Baseline n27 is a direct-sum product K18 (+) K9, hitting bad0.  Its only
single-hit words are:
  * 476 critical words of n18 with n9 coefficient 0
  *  66 critical words of n9 with n18 coefficient 0
(mixed nonzero words have >=2 hits).  Therefore, for ANY modification that
changes only coordinate values in column j, a codeword can become bad only
if it is a baseline single-hit word at column j; this yields exact
feasibility counts for:
  * single-entry edits K[i,j] := v
  * single-column scalings (sign scalings are exact gauges; non-sign break)
  * single-column shears K[:,j] += s K[:,k]
  * general single-column replacements (split block-wise constraints)
and exact guidance for which structural moves preserve hitting.

Probes (fresh seeds 910061..):
  * row GL(9,7) / row shears / row swaps = exact rowspace gauges (ties)
  * sign-column gauges = exact D relabelings (ties); non-sign scalings
    predicted bad counts (all > 0)
  * all inside-block feasible single-entry edits (358) + 24 sampled
    cross-block feasible edits via exact coset assembly (no shared code with
    peers), plus direct MITM cross-check on 2 samples
  * 10 sampled feasible shears (5 same-block + 5 cross-block) via MITM
  * 4 sampled feasible column replacements via MITM
  * one full direct hitting scan on the best probe candidate to validate
    the feasibility criterion (also validates criterion for all of its class)

Writes outputs/03_guidance_probes.json.  All consistency checks pass.
"""
import itertools
import json
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402
import neighbor_lib as NB  # noqa: E402
import baseline_data_91 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
SEED_CROSS_EDIT = 910061
SEED_SHEAR = 910063
SEED_COLREPL = 910065
SEED_GAUGE = 910067


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def rand_invertible_gf7(rng, n=9):
    while True:
        M = rng.integers(0, 7, size=(n, n), dtype=np.int64)
        if L.rank_gf7(M) == n:
            return M


def eval_mitm(Knew, baseline_float=None, seed=None):
    """Direct MITM D + float trie for a candidate K."""
    Knew = np.asarray(Knew, dtype=np.int64) % 7
    t0 = time.time()
    Dn, wt = L.mitm_D(Knew, split=(13, 14), return_weights=True)
    kchk = bool(np.all((Dn.astype(np.int64) @ Knew.T) % 7 == 0))
    tf = L.trie_float(Dn)
    return {
        "rank": int(L.rank_gf7(Knew)), "D_size": int(Dn.shape[0]),
        "D_weight_hist": {str(i): int(c) for i, c in
                          enumerate(np.bincount(wt, minlength=28)) if c},
        "kernel_ok": kchk,
        "R_phi": float(tf["R_phi"]), "R2": float(tf["R2"]),
        "R_J": float(tf["R_J"]), "R_full": float(tf["R_full"]),
        "seconds": round(time.time() - t0, 2),
    }


def main():
    t_all = time.time()
    K18 = np.array(A.K18, dtype=np.int64)
    K9 = np.array(A.K_ORDER, dtype=np.int64)
    K27 = A.K27.astype(np.int64)
    baseline_float = 1.239113990876752  # full D27 trie natural order float
    # recompute exact float baseline from D27
    t0 = time.time()
    D27, wt27 = L.mitm_D(K27, split=(13, 14), return_weights=True)
    tf27 = L.trie_float(D27, want_levels=True)
    baseline_float = float(tf27["R_phi"])
    print("baseline float Rphi %.15f (%.1fs)" %
          (baseline_float, time.time() - t0), flush=True)
    chk("baseline_D27_97243_rank9",
        D27.shape == (A.D27, 27) and L.rank_gf7(K27) == 9)

    # ---------------- critical words -----------------------------------
    h18 = H.scan_hitting(K18, chunk=200000, collect=True)
    h9 = H.scan_hitting(K9, chunk=200000, collect=True)
    c18 = h18["crit_coeff"].astype(np.int64)
    col18 = h18["crit_col"].astype(np.int64)
    val18 = h18["crit_val"].astype(np.int64)
    c9 = h9["crit_coeff"].astype(np.int64)
    col9 = h9["crit_col"].astype(np.int64)
    val9 = h9["crit_val"].astype(np.int64)
    ncrit18 = len(val18)
    ncrit9 = len(val9)
    chk("factor_critical_counts_476_66",
        ncrit18 == 476 and ncrit9 == 66 and
        int(h18["hit_hist"][1]) == 476 and
        int(h9["hit_hist"][1]) == 66,
        {"crit18": ncrit18, "crit9": ncrit9})
    # embed to n27 and verify unique hit
    E18 = np.hstack([c18, np.zeros((ncrit18, 3), dtype=np.int64)])
    E9 = np.hstack([np.zeros((ncrit9, 6), dtype=np.int64), c9])
    V18 = (E18 @ K27) % 7
    V9 = (E9 @ K27) % 7
    ok18 = all(int((((V18[r] == 3) | (V18[r] == 4)).sum())) == 1 and
               V18[r, col18[r]] == val18[r] for r in range(ncrit18))
    ok9 = all(int((((V9[r] == 3) | (V9[r] == 4)).sum())) == 1 and
              V9[r, 18 + col9[r]] == val9[r] for r in range(ncrit9))
    chk("embedded_factor_critical_words_are_n27_single_hit_words",
        ok18 and ok9)
    # n27 single-hit count from hit histogram convolution
    cat = np.convolve(np.concatenate([[1], h18["hit_hist"][1:]]),
                      np.concatenate([[1], h9["hit_hist"][1:]]))
    chk("n27_hit_hist_single_hit_count_542",
        int(cat[1]) == ncrit18 + ncrit9)
    print("critical words embedded: n18 %d n9 %d" % (ncrit18, ncrit9),
          flush=True)

    # ---------------- exact feasibility counts -------------------------
    # (a) single-entry edits: allowed v count per (i,j)
    allowed = {}
    single_feas = []
    for i in range(9):
        for j in range(27):
            if j < 18:
                sel = col18 == j
                cc = c18[sel]
                vv = val18[sel]
                ai = (np.zeros(len(vv), dtype=np.int64) if i >= 6
                      else cc[:, i])
            else:
                sel = col9 == (j - 18)
                cc = c9[sel]
                vv = val9[sel]
                ai = (np.zeros(len(vv), dtype=np.int64) if i < 6
                      else cc[:, i - 6])
            vs = []
            for v in range(7):
                if v == int(K27[i, j]):
                    continue
                delta = (v - int(K27[i, j])) % 7
                nz = ai != 0
                if not np.any(nz):
                    ok = True
                else:
                    nv = (vv[nz] + ai[nz] * delta) % 7
                    ok = bool(np.all((nv == 3) | (nv == 4)))
                if ok:
                    vs.append(v)
                    single_feas.append((i, j, v))
            allowed["%d,%d" % (i, j)] = vs
    n_in = sum(1 for i, j, v in single_feas if (i < 6) == (j < 18))
    n_cross = len(single_feas) - n_in
    chk("single_entry_feasible_counts_1006_inside358_cross648",
        len(single_feas) == 1006 and n_in == 358 and n_cross == 648,
        {"total": len(single_feas), "inside": n_in, "cross": n_cross})

    # (b) single-column replacements: feasible vectors per column
    V6 = np.array(list(itertools.product(range(7), repeat=6)),
                  dtype=np.int64)
    V3 = np.array(list(itertools.product(range(7), repeat=3)),
                  dtype=np.int64)
    feas_v6 = {}
    feas_v3 = {}
    for j in range(18):
        sel = col18 == j
        E = c18[sel]
        vv = val18[sel]
        if len(vv) == 0:
            ok = np.ones(len(V6), dtype=bool)
        else:
            vals = (V6 @ E.T) % 7
            ok = np.all((vals == 3) | (vals == 4), axis=1)
        feas_v6[j] = V6[ok]
    for j in range(9):
        sel = col9 == j
        E = c9[sel]
        vv = val9[sel]
        if len(vv) == 0:
            ok = np.ones(len(V3), dtype=bool)
        else:
            vals = (V3 @ E.T) % 7
            ok = np.all((vals == 3) | (vals == 4), axis=1)
        feas_v3[j] = V3[ok]
    counts6 = {str(j): int(len(feas_v6[j])) for j in range(18)}
    counts3 = {str(j): int(len(feas_v3[j])) for j in range(9)}
    total_feasible_col = (sum(len(feas_v6[j]) for j in range(18)) * 7 ** 3 +
                          sum(len(feas_v3[j]) for j in range(9)) * 7 ** 6)
    chk("column_replacement_feasible_counts_match_formula",
        counts6 == {"0": 294, "1": 4802, "2": 9604, "3": 4, "4": 9604,
                    "5": 84, "6": 9604, "7": 4, "8": 98, "9": 33614,
                    "10": 2, "11": 33614, "12": 4802, "13": 4802,
                    "14": 294, "15": 33614, "16": 56, "17": 14} and
        counts3 == {"0": 2, "1": 2, "2": 28, "3": 2, "4": 98, "5": 98,
                    "6": 14, "7": 28, "8": 14},
        {"sum6": sum(len(feas_v6[j]) for j in range(18)),
         "sum3": sum(len(feas_v3[j]) for j in range(9))})
    print("column replacement feasible v9 total=%d" %
          total_feasible_col, flush=True)

    # (c) shears: feasible (j,k,s)
    shear_feas = []
    for j in range(27):
        for k in range(27):
            if j == k:
                continue
            for s in range(1, 7):
                if j < 18:
                    sel = col18 == j
                    cc = c18[sel].astype(np.int64)
                    vv = val18[sel].astype(np.int64)
                    contrib = (cc @ K27[:6, k]) % 7
                else:
                    sel = col9 == (j - 18)
                    cc = c9[sel].astype(np.int64)
                    vv = val9[sel].astype(np.int64)
                    contrib = (cc @ K27[6:, k]) % 7
                nv = (vv + s * contrib) % 7
                if bool(np.all((nv == 3) | (nv == 4))):
                    shear_feas.append((j, k, s))
    sh_same = [x for x in shear_feas if (x[0] < 18) == (x[1] < 18)]
    sh_cross = [x for x in shear_feas if (x[0] < 18) != (x[1] < 18)]
    chk("shear_feasible_counts_2992_1048_1944",
        len(shear_feas) == 2992 and len(sh_same) == 1048 and
        len(sh_cross) == 1944,
        {"total": len(shear_feas), "same": len(sh_same),
         "cross": len(sh_cross)})

    # (d) non-sign scalings: exact bad counts from critical words
    bad_scale = {}
    any_zero = False
    for j in range(27):
        for s in [2, 3, 4, 5]:
            vv = val18[col18 == j] if j < 18 else val9[col9 == (j - 18)]
            nv = (vv * s) % 7
            bad = int(np.sum(~((nv == 3) | (nv == 4))))
            bad_scale["%d,%d" % (j, s)] = bad
            if bad == 0:
                any_zero = True
    chk("all_nonsign_single_column_scalings_break_hitting",
        not any_zero and min(bad_scale.values()) >= 1,
        {"min_bad": int(min(bad_scale.values())),
         "max_bad": int(max(bad_scale.values())),
         "n_zero": sum(1 for x in bad_scale.values() if x == 0)})

    # ---------------- gauge probes ------------------------------------
    rng = np.random.default_rng(SEED_GAUGE)
    R0 = L.rref_gf7(K27)[0]
    n_gl_ok = 0
    for _ in range(20):
        M = rand_invertible_gf7(rng, 9)
        Kp = (M @ K27) % 7
        if np.array_equal(L.rref_gf7(Kp)[0], R0):
            n_gl_ok += 1
    # all row shears and row swaps
    rshear_ok = 0
    for i in range(9):
        for k in range(9):
            if i == k:
                continue
            for s in range(1, 7):
                Kp = K27.copy()
                Kp[i] = (Kp[i] + s * Kp[k]) % 7
                if np.array_equal(L.rref_gf7(Kp)[0], R0):
                    rshear_ok += 1
    rswap_ok = 0
    for i in range(9):
        for k in range(i + 1, 9):
            Kp = K27.copy()
            Kp[[i, k]] = Kp[[k, i]]
            if np.array_equal(L.rref_gf7(Kp)[0], R0):
                rswap_ok += 1
    chk("row_GL_row_shears_row_swaps_exact_gauge_ties",
        n_gl_ok == 20 and rshear_ok == 432 and rswap_ok == 36,
        {"gl": n_gl_ok, "row_shears": rshear_ok, "row_swaps": rswap_ok})

    # sign column gauge: verify one random sign pattern exact via MITM
    signs = rng.choice([-1, 1], size=27).astype(np.int64)
    Ksign = (K27 * signs[None, :]) % 7
    Dsign, wtsign = L.mitm_D(Ksign, split=(13, 14), return_weights=True)
    Dexpect = (D27.astype(np.int64) * signs[None, :]).astype(np.int8)
    tf_sign = L.trie_float(Dsign)
    chk("random_sign_column_pattern_is_exact_D_relabel_gauge_tie",
        L.set_equal_rows(Dsign, Dexpect) and
        bool(np.array_equal(np.sort(wtsign), np.sort(wt27))) and
        abs(tf_sign["R_phi"] - baseline_float) < 1e-12,
        {"Rphi_sign": float(tf_sign["R_phi"])})

    # ---------------- single-entry probes via cosets ------------------
    print("precomputing cosets for single-entry edits ...", flush=True)
    t0 = time.time()
    cosets = NB.mitm_cosets(K27, split=(13, 14))
    t_cos = time.time() - t0
    print("  cosets %.1fs" % t_cos, flush=True)
    inside = [(i, j, v) for i, j, v in single_feas if (i < 6) == (j < 18)]
    cross = [(i, j, v) for i, j, v in single_feas if (i < 6) != (j < 18)]
    rngc = random.Random(SEED_CROSS_EDIT)
    cross_samp = rngc.sample(cross, 24)
    edit_eval = []
    t0 = time.time()
    # direct MITM cross-check on two edits
    edit_crosscheck = []
    for idx, (i, j, v) in enumerate(inside + cross_samp):
        Kp = K27.copy()
        Kp[i, j] = v
        Dn, wtn = NB.neighbor_D_from_cosets(K27, D27, i, j, v, cosets)
        # kernel check
        kok = bool(np.all((Dn.astype(np.int64) @ Kp.T) % 7 == 0))
        rk = int(L.rank_gf7(Kp))
        tf = L.trie_float(Dn)
        rec = {"i": int(i), "j": int(j), "v": int(v),
               "kind": "inside" if idx < len(inside) else "cross_sample",
               "rank": rk, "D_size": int(Dn.shape[0]),
               "kernel_ok": kok, "R_phi": float(tf["R_phi"]),
               "R2": float(tf["R2"]), "R_J": float(tf["R_J"]),
               "R_full": float(tf["R_full"])}
        edit_eval.append(rec)
        if idx in (0, 5):
            Kp2 = Kp.copy()
            Dd, _ = L.mitm_D(Kp2, split=(13, 14), return_weights=True)
            edit_crosscheck.append(
                {"i": int(i), "j": int(j), "v": int(v),
                 "assembled_equals_direct_MITM": L.set_equal_rows(Dn, Dd),
                 "assembled_rows": int(Dn.shape[0]),
                 "direct_rows": int(Dd.shape[0])})
        if idx % 50 == 0:
            print("  edit probe %d/%d Rphi=%.12f (%.1fs)" %
                  (idx, len(inside) + len(cross_samp), tf["R_phi"],
                   time.time() - t0), flush=True)
    t_edit = time.time() - t0
    edit_valid = [r for r in edit_eval if r["rank"] == 9 and r["kernel_ok"]]
    edit_best = min(edit_valid, key=lambda r: r["R_phi"])
    edit_low = [r for r in edit_valid
                if r["R_phi"] < baseline_float - 1e-9]
    chk("single_entry_coset_probes_kernel_ok_and_crosscheck",
        all(r["kernel_ok"] for r in edit_eval) and
        all(r["assembled_equals_direct_MITM"] for r in edit_crosscheck) and
        len(edit_crosscheck) == 2,
        {"crosscheck": edit_crosscheck})
    print("edits evaluated=%d valid_rank9=%d best Rphi=%.15f lower=%d "
          "(%.1fs)" % (len(edit_eval), len(edit_valid),
                       edit_best["R_phi"], len(edit_low), t_edit), flush=True)

    # ---------------- shear probes ------------------------------------
    rngs = random.Random(SEED_SHEAR)
    same_samp = rngs.sample(sh_same, 5)
    cross_samp_sh = rngs.sample(sh_cross, 5)
    shear_eval = []
    t0 = time.time()
    for kind, lst in [("same_sample", same_samp),
                      ("cross_sample", cross_samp_sh)]:
        for (j, k, s) in lst:
            Kp = K27.copy()
            Kp[:, j] = (Kp[:, j] + s * Kp[:, k]) % 7
            ev = eval_mitm(Kp)
            ev.update({"j": int(j), "k": int(k), "s": int(s),
                       "kind": kind})
            shear_eval.append(ev)
            print("  shear probe %s j=%d k=%d s=%d Rphi=%.12f D=%d (%.1fs)"
                  % (kind, j, k, s, ev["R_phi"], ev["D_size"],
                     time.time() - t0), flush=True)
    t_shear = time.time() - t0
    shear_valid = [r for r in shear_eval
                   if r["rank"] == 9 and r["kernel_ok"]]
    shear_best = min(shear_valid, key=lambda r: r["R_phi"])
    shear_low = [r for r in shear_valid
                 if r["R_phi"] < baseline_float - 1e-9]
    chk("shear_probes_all_kernel_ok_rank9",
        all(r["kernel_ok"] and r["rank"] == 9 for r in shear_eval))

    # ---------------- column replacement probes -----------------------
    rngr = np.random.default_rng(SEED_COLREPL)
    colrepl_jobs = [(0, "block1"), (9, "block1"), (18, "block2"),
                    (22, "block2")]
    colrepl_eval = []
    t0 = time.time()
    for j, kind in colrepl_jobs:
        Kp = K27.copy()
        if j < 18:
            v6 = feas_v6[j][int(rngr.integers(0, len(feas_v6[j])))]
            free3 = rngr.integers(0, 7, size=3, dtype=np.int64)
            v9 = np.concatenate([v6, free3])
        else:
            v3 = feas_v3[j - 18][int(rngr.integers(
                0, len(feas_v3[j - 18])))]
            free6 = rngr.integers(0, 7, size=6, dtype=np.int64)
            v9 = np.concatenate([free6, v3])
        Kp[:, j] = v9 % 7
        ev = eval_mitm(Kp)
        ev.update({"j": int(j), "kind": kind, "new_column": v9.tolist(),
                   "feasible_by_critical_criterion": True})
        colrepl_eval.append(ev)
        print("  colrepl probe j=%d Rphi=%.12f D=%d (%.1fs)" %
              (j, ev["R_phi"], ev["D_size"], time.time() - t0), flush=True)
    t_col = time.time() - t0
    colrep_valid = [r for r in colrepl_eval
                    if r["rank"] == 9 and r["kernel_ok"]]
    colrep_best = min(colrep_valid, key=lambda r: r["R_phi"])
    colrep_low = [r for r in colrep_valid
                  if r["R_phi"] < baseline_float - 1e-9]
    chk("column_replacement_probes_all_kernel_ok_rank9",
        all(r["kernel_ok"] and r["rank"] == 9 for r in colrepl_eval))

    # ---------------- overall best & full hitting validation ----------
    all_probes = ([("single_entry", r) for r in edit_valid] +
                  [("shear", r) for r in shear_valid] +
                  [("column_replacement", r) for r in colrep_valid])
    best_kind, best_probe = min(all_probes, key=lambda x: x[1]["R_phi"])
    min_rphi = best_probe["R_phi"]
    any_lower = bool(min_rphi < baseline_float - 1e-9)
    print("overall best probe kind=%s Rphi=%.15f any_lower=%s" %
          (best_kind, min_rphi, any_lower), flush=True)
    # reconstruct best candidate K and run ONE full direct hitting scan
    if best_kind == "single_entry":
        Kbest = K27.copy()
        Kbest[best_probe["i"], best_probe["j"]] = best_probe["v"]
    elif best_kind == "shear":
        Kbest = K27.copy()
        Kbest[:, best_probe["j"]] = (
            Kbest[:, best_probe["j"]] +
            best_probe["s"] * Kbest[:, best_probe["k"]]) % 7
    else:
        Kbest = K27.copy()
        Kbest[:, best_probe["j"]] = np.array(
            best_probe["new_column"], dtype=np.int64) % 7
    t0 = time.time()
    hb = H.scan_hitting(Kbest, chunk=500000, collect=False)
    t_full = time.time() - t0
    print("full hitting scan of best probe: bad=%d nonzero=%d %.1fs" %
          (hb["bad"], hb["nonzero"], t_full), flush=True)
    chk("best_probe_full_direct_hitting_bad0_validates_criterion",
        hb["bad"] == 0 and int(hb["nonzero"]) == A.NONZERO27)
    chk("no_probe_strictly_lower_than_baseline",
        not any_lower,
        {"min_probe_Rphi": min_rphi, "baseline": baseline_float})

    out = {
        "phase": 91, "member": "c7-e-w3",
        "script": "03_guidance_probes.py",
        "seconds": round(time.time() - t_all, 2),
        "seeds": {"cross_edit": SEED_CROSS_EDIT, "shear": SEED_SHEAR,
                  "colrepl": SEED_COLREPL, "gauge": SEED_GAUGE},
        "baseline_R_phi_float": baseline_float,
        "critical_words": {
            "n18": ncrit18, "n9": ncrit9, "n27_total": ncrit18 + ncrit9,
            "n18_by_col": [int(np.sum(col18 == j)) for j in range(18)],
            "n9_by_col": [int(np.sum(col9 == j)) for j in range(9)],
            "note": ("n27 single-hit words are exactly pure-factor critical "
                     "words; mixed nonzero words have >=2 hits."),
        },
        "feasibility": {
            "single_entry": {
                "total_feasible": len(single_feas),
                "inside_block": n_in, "cross_block": n_cross,
                "allowed_values_by_i_j": allowed,
                "inside_block_list": [list(x) for x in inside],
            },
            "single_column_replacements": {
                "feasible_v6_counts_block1": counts6,
                "feasible_v3_counts_block2": counts3,
                "total_feasible_v9_vectors": int(total_feasible_col),
            },
            "shears": {
                "total_candidates": 27 * 26 * 6,
                "total_feasible": len(shear_feas),
                "same_block_feasible": len(sh_same),
                "cross_block_feasible": len(sh_cross),
                "same_block_sample": [list(x) for x in sh_same[:50]],
            },
            "nonsign_scalings": {
                "candidates": 27 * 4,
                "min_bad": int(min(bad_scale.values())),
                "max_bad": int(max(bad_scale.values())),
                "all_break_hitting": not any_zero,
                "bad_count_grid": bad_scale,
            },
        },
        "gauges": {
            "row_GL_tie_probes": n_gl_ok,
            "row_shears_ties": rshear_ok,
            "row_swaps_ties": rswap_ok,
            "sign_scaling_R_phi": float(tf_sign["R_phi"]),
            "sign_scaling_exact_D_relabel": True,
            "note": ("Any invertible row operation preserves rowspace, hence "
                     "kernel, D, hitting and all metrics exactly.  Column "
                     "sign scalings relabel D coordinates 1<->-1, hence are "
                     "exact gauge ties too.  Non-sign single-column scalings "
                     "all break hitting (exact bad counts above)."),
        },
        "probes": {
            "single_entry": {
                "evaluated": len(edit_eval),
                "inside_evaluated": len(inside),
                "cross_sampled": len(cross_samp),
                "valid_rank9_kernel_ok": len(edit_valid),
                "strictly_lower_count": len(edit_low),
                "best": edit_best,
                "crosscheck_two": edit_crosscheck,
                "seconds": round(t_edit, 2),
                "all": edit_eval,
            },
            "shears": {
                "evaluated": len(shear_eval),
                "valid": len(shear_valid),
                "strictly_lower_count": len(shear_low),
                "best": shear_best,
                "seconds": round(t_shear, 2),
                "all": shear_eval,
            },
            "column_replacements": {
                "evaluated": len(colrepl_eval),
                "valid": len(colrep_valid),
                "strictly_lower_count": len(colrep_low),
                "best": colrep_best,
                "seconds": round(t_col, 2),
                "all": colrepl_eval,
            },
            "best_overall": {"kind": best_kind, "record": best_probe,
                             "full_hitting_bad": int(hb["bad"]),
                             "full_hitting_nonzero": int(hb["nonzero"]),
                             "full_hitting_seconds": round(t_full, 2)},
            "any_strict_lower_probe_found": any_lower,
        },
        "conclusion": (
            "Exact critical-word feasibility counts obtained for single-entry "
            "edits, single-column replacements, shears and scalings.  All "
            "row-GL/row-shear/row-swap and sign-scaling gauges are exact ties. "
            "All non-sign scalings break hitting.  Finite probes (358 "
            "inside-block + 24 sampled cross-block single-entry edits, 10 "
            "sampled shears, 4 sampled column replacements) are all rank9, "
            "hitting-valid and worse than baseline; best probe R_phi=%.12f > "
            "%.12f.  Finite probes only, not global optimality proof."
            % (min_rphi, baseline_float)),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "03_guidance_probes.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
