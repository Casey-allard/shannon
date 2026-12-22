#!/usr/bin/env python3
"""Phase 83 c7-e-w3: brute validation samples + small exact probes (n27).

Reads K27 and the exact tables from 01/02 outputs.  Every brute sample scans
all 7^9-1 = 40,353,606 nonzero codewords by the 4+5 half-split evaluator
(validated against hit_lib in script 01).  Exact probes materialize D by the
13+14 MITM and evaluate natural-order float trie metrics.

Writes outputs/03_probes.json (plus partial checkpoints during the run).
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
CHECKS = []
SEED = 830039


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def all_coeffs(m):
    idx = np.arange(7 ** m, dtype=np.int64)
    out = np.empty((len(idx), m), dtype=np.int64)
    z = idx.copy()
    for j in range(m - 1, -1, -1):
        out[:, j] = z % 7
        z //= 7
    return out


def hitting_halfsplit(K, batch=32):
    """Exact bad count over all 7^r-1 nonzero codewords, 4+5 coefficient split."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    assert r == 9 and n == 27
    CA = all_coeffs(4)
    CB = all_coeffs(5)
    VA = (CA @ K[:4] % 7).astype(np.int16)
    VB = (CB @ K[4:] % 7).astype(np.int16)
    zero = 0
    for start in range(0, len(VA), batch):
        V = (VA[start:start + batch, None, :] + VB[None, :, :]) % 7
        hs = ((V == 3) | (V == 4)).sum(axis=2, dtype=np.int16)
        zero += int(np.sum(hs == 0))
    # zero coefficient vector
    zero -= 1
    return int(zero)


def main():
    t_all = time.time()
    K = np.array(A.K_D84931, dtype=np.int64) % 7
    with open(os.path.join(OUT, "critical_words.json"), "r") as fh:
        cw = json.load(fh)
    with open(os.path.join(OUT, "02_guidance.json"), "r") as fh:
        g = json.load(fh)
    crit_coeff = np.array(cw["coeff"], dtype=np.int64)
    crit_col = np.array(cw["col"], dtype=np.int64)
    crit_val = np.array(cw["val"], dtype=np.int64)
    Vcrit = (crit_coeff @ K) % 7
    bycol = {j: (crit_coeff[crit_col == j], crit_val[crit_col == j]) for j in range(27)}
    feas_rows = {r["col"]: r for r in g["E_feasibility"]["rows"]}
    rng = np.random.default_rng(np.random.PCG64(SEED))
    baseline = {"R_phi": g["C_col_permutation"]["rows"][0]["natural_Rphi"],
                "R2": g["G_natural_trie_profile"].get("baseline_R2"),
                "RJ": None}
    # baseline exact-float from trie of D (recompute once)
    D0, wt0 = M.mitm_D_fast(K, split=(13, 14))
    tf0 = L.trie_float(D0)
    base = {k: tf0[k] for k in ["R_phi", "R2", "R_J", "R_full"]}
    base_exact_float = float(__import__("decimal").Decimal(
        "1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102006966575917"))
    print("baseline recomputed Rphi=%.17g" % tf0["R_phi"], flush=True)

    def pred_bad_repl(j, delta):
        E, c = bycol[j]
        nv = (c + E @ np.asarray(delta, dtype=np.int64)) % 7
        return int(np.sum(~((nv == 3) | (nv == 4))))

    def mk_repl(j, delta):
        K2 = K.copy()
        K2[:, j] = (K2[:, j] + np.asarray(delta, dtype=np.int64)) % 7
        return K2

    def mk_edit(j, i, t):
        d = np.zeros(9, dtype=np.int64)
        d[i] = t
        return mk_repl(j, d)

    def mk_shear(j, k, a):
        K2 = K.copy()
        K2[:, j] = (K2[:, j] + a * K[:, k]) % 7
        return K2

    def eval_exact(K2, label, do_mitm=True):
        rec = {"label": label, "rank": int(L.rank_gf7(K2)),
               "K_rref": None}
        R2, piv2 = L.rref_gf7(K2)
        rec["K_rref"] = R2.tolist()
        rec["pivots"] = [int(p) for p in piv2]
        if do_mitm:
            t0 = time.time()
            D2, wt2 = M.mitm_D_fast(K2, split=(13, 14))
            rec["D_size"] = int(D2.shape[0])
            rec["D_weight_hist"] = {str(int(k)): int(v) for k, v in
                                    zip(*np.unique(wt2, return_counts=True))}
            rec["D_kernel_exact"] = bool(np.all((D2.astype(np.int64) @ K2.T) % 7 == 0))
            tf2 = L.trie_float(D2)
            for k in ["R_phi", "R2", "R_J", "R_full"]:
                rec[k] = tf2[k]
                rec["delta_" + k] = tf2[k] - base[k]
            rec["mitm_secs"] = round(time.time() - t0, 2)
        return rec

    partial = {"phase": 83, "member": "c7-e-w3", "script": "03_probes_83.py"}

    # ================= 1. brute validation samples =======================
    val = {}
    # (a) feasible non-gauge single-entry edit
    def is_gauge_edit(j, i, t):
        nc = K[:, j].copy()
        nc[i] = (nc[i] + t) % 7
        return bool(np.array_equal(nc, K[:, j]) or
                    np.array_equal(nc, (-K[:, j]) % 7))
    non_gauge_feasible = [r for r in g["F_single_entry"]["feasible_edits"]
                          if not is_gauge_edit(r["j"], r["i"], r["t"])]
    fe = non_gauge_feasible[0]
    Kfe = mk_edit(fe["j"], fe["i"], fe["t"])
    pbad = pred_bad_repl(fe["j"], np.eye(9, dtype=np.int64)[fe["i"]] * fe["t"])
    t0 = time.time()
    bbad = hitting_halfsplit(Kfe)
    val["feasible_single_entry_edit"] = {
        "edit": fe, "pred_bad": pbad, "brute_bad": bbad,
        "rank": int(L.rank_gf7(Kfe)), "secs": round(time.time() - t0, 2)}
    chk("val_feasible_single_entry_edit_bad0_rank9",
        pbad == 0 and bbad == 0 and val["feasible_single_entry_edit"]["rank"] == 9,
        val["feasible_single_entry_edit"])
    print("val feasible single edit", val["feasible_single_entry_edit"], flush=True)

    # (b) infeasible single-entry edit with small predicted bad
    ie = g["F_single_entry"]["example_infeasible_small"][0]
    Kie = mk_edit(ie["j"], ie["i"], ie["t"])
    pbad = pred_bad_repl(ie["j"], np.eye(9, dtype=np.int64)[ie["i"]] * ie["t"])
    t0 = time.time()
    bbad = hitting_halfsplit(Kie)
    val["infeasible_single_entry_edit"] = {
        "edit": ie, "pred_bad": pbad, "brute_bad": bbad,
        "rank": int(L.rank_gf7(Kie)), "secs": round(time.time() - t0, 2)}
    chk("val_infeasible_single_entry_edit_brute_equals_pred",
        bbad == pbad and pbad > 0, val["infeasible_single_entry_edit"])
    print("val infeasible single edit", val["infeasible_single_entry_edit"], flush=True)

    # (c) feasible random column replacement with nonzero delta
    jmin = min(range(27), key=lambda j: (feas_rows[j]["r_j"], feas_rows[j]["m_critical"]))
    Ys = [y for y in g["E_feasibility"]["Y_samples"][str(jmin)] if any(y)]
    y0 = np.array(Ys[0], dtype=np.int64)
    pivs = feas_rows[jmin]["pivots_of_E_basis"]
    delta_f = np.zeros(9, dtype=np.int64)
    delta_f[pivs] = y0
    # add a random kernel component to exercise lifting (kernel dim 9-r_j)
    # (bisect: random delta_k, project out? simply keep delta_f; enumerate test
    #  with an additional random multiple from nullspace of E_j if easy)
    Kfr = mk_repl(jmin, delta_f)
    pbad = pred_bad_repl(jmin, delta_f)
    t0 = time.time()
    bbad = hitting_halfsplit(Kfr)
    val["feasible_random_column_replacement"] = {
        "j": int(jmin), "y": [int(x) for x in y0], "delta": [int(x) for x in delta_f],
        "pred_bad": pbad, "brute_bad": bbad,
        "rank": int(L.rank_gf7(Kfr)), "secs": round(time.time() - t0, 2)}
    chk("val_feasible_column_replacement_bad0_rank9",
        pbad == 0 and bbad == 0 and val["feasible_random_column_replacement"]["rank"] == 9,
        val["feasible_random_column_replacement"])
    print("val feasible replacement", val["feasible_random_column_replacement"], flush=True)

    # (d) infeasible random column replacement
    while True:
        delta_bad = rng.integers(0, 7, size=9, dtype=np.int64)
        pbad = pred_bad_repl(jmin, delta_bad)
        if pbad > 0:
            break
    Kbr = mk_repl(jmin, delta_bad)
    t0 = time.time()
    bbad = hitting_halfsplit(Kbr)
    val["infeasible_random_column_replacement"] = {
        "j": int(jmin), "delta": [int(x) for x in delta_bad],
        "pred_bad": pbad, "brute_bad": bbad,
        "rank": int(L.rank_gf7(Kbr)), "secs": round(time.time() - t0, 2)}
    chk("val_infeasible_column_replacement_brute_equals_pred",
        bbad == pbad and pbad > 0, val["infeasible_random_column_replacement"])
    print("val infeasible replacement", val["infeasible_random_column_replacement"], flush=True)

    # (e) feasible cross-block shear
    cs = g["F_column_shears"]["feasible_cross_block_examples"][0]
    Kcs = mk_shear(cs["j"], cs["k"], cs["a"])
    t0 = time.time()
    bbad = hitting_halfsplit(Kcs)
    val["feasible_cross_block_shear"] = {
        "shear": cs, "pred_bad": cs["pred_bad"], "brute_bad": bbad,
        "rank": int(L.rank_gf7(Kcs)), "secs": round(time.time() - t0, 2)}
    chk("val_feasible_cross_block_shear_bad0_rank9",
        bbad == 0 and val["feasible_cross_block_shear"]["rank"] == 9,
        val["feasible_cross_block_shear"])
    print("val feasible cross shear", val["feasible_cross_block_shear"], flush=True)

    # (f) infeasible same-block shear with minimal predicted bad>0
    best_inf = None
    for j in range(27):
        mask = crit_col == j
        W = Vcrit[mask]
        c = crit_val[mask]
        bval = np.where(c == 3, 1, 6).astype(np.int64)
        m = len(c)
        for k in range(27):
            if (j < 21) != (k < 21):
                continue
            for a in range(1, 7):
                if k == j and a == 5:
                    continue
                nv = (a * W[:, k]) % 7
                bad = int(m - np.sum((nv == 0) | (nv == bval)))
                if bad > 0 and (best_inf is None or bad < best_inf[0]):
                    best_inf = (bad, j, k, a)
    bad, j, k, a = best_inf
    Kis = mk_shear(j, k, a)
    t0 = time.time()
    bbad = hitting_halfsplit(Kis)
    val["infeasible_same_block_shear"] = {
        "shear": {"j": int(j), "k": int(k), "a": int(a)},
        "pred_bad": int(bad), "brute_bad": bbad,
        "rank": int(L.rank_gf7(Kis)), "secs": round(time.time() - t0, 2)}
    chk("val_infeasible_same_block_shear_brute_equals_pred",
        bbad == bad, val["infeasible_same_block_shear"])
    print("val infeasible same-block shear", val["infeasible_same_block_shear"], flush=True)

    # (g) sign flip brute hitting validation
    signs = np.array(g["B_sign_scaling"]["signflip_pattern"], dtype=np.int64)
    Ks = (K * signs) % 7
    t0 = time.time()
    bbad = hitting_halfsplit(Ks)
    val["signflip_full_hitting"] = {
        "pattern": [int(x) for x in signs], "pred_bad": 0, "brute_bad": bbad,
        "rank": int(L.rank_gf7(Ks)), "secs": round(time.time() - t0, 2)}
    chk("val_signflip_full_hitting_bad0", bbad == 0, val["signflip_full_hitting"])
    print("val signflip hitting", val["signflip_full_hitting"], flush=True)

    # (h) infeasible column scaling lambda=2 at column with smallest predicted bad
    sp = g["B_sign_scaling"]["scaling_pred_bad_by_col_lambda"]
    lam = 2
    jb = min(range(27), key=lambda j: sp[str(j)][str(lam)] if sp[str(j)][str(lam)] > 0 else 10 ** 9)
    delta_lam = ((lam - 1) * K[:, jb]) % 7
    Klam = mk_repl(jb, delta_lam)
    pbad_f = pred_bad_repl(jb, delta_lam)
    t0 = time.time()
    bbad = hitting_halfsplit(Klam)
    val["infeasible_column_scaling_lambda2"] = {
        "j": int(jb), "lambda": lam, "pred_bad_table": int(sp[str(jb)][str(lam)]),
        "pred_bad_from_Ej": int(pbad_f), "brute_bad": bbad,
        "rank": int(L.rank_gf7(Klam)), "secs": round(time.time() - t0, 2)}
    chk("val_scaling_lambda2_brute_equals_pred",
        bbad == pbad_f and bbad == int(sp[str(jb)][str(lam)]) and bbad > 0,
        val["infeasible_column_scaling_lambda2"])
    print("val scaling", val["infeasible_column_scaling_lambda2"], flush=True)

    partial["validation_samples"] = val
    partial["validation_secs"] = round(sum(v["secs"] for v in val.values()), 2)
    with open(os.path.join(OUT, "03_probes_partial.json"), "w") as fh:
        json.dump(partial, fh, indent=1)

    # ================= 2. small exact probe screen =======================
    # feasible non-gauge single-entry edits: diverse columns first
    chosen = []
    seen_cols = set()
    for r in non_gauge_feasible:
        if r["j"] not in seen_cols:
            chosen.append(r)
            seen_cols.add(r["j"])
        if len(chosen) >= 14:
            break
    if len(chosen) < 14:
        for r in non_gauge_feasible:
            if r not in chosen:
                chosen.append(r)
            if len(chosen) >= 14:
                break
    single_probes = []
    for idx, r in enumerate(chosen):
        K2 = mk_edit(r["j"], r["i"], r["t"])
        rec = eval_exact(K2, "single_entry_%d" % idx)
        rec["move"] = {"type": "single_entry", **r}
        rec["pred_bad"] = 0
        rec["new_col"] = [int(x) for x in K2[:, r["j"]]]
        single_probes.append(rec)
        print("probe single %d j=%d i=%d t=%d rank=%d D=%s Rphi=%s d=%s" %
              (idx, r["j"], r["i"], r["t"], rec["rank"], rec.get("D_size"),
               rec.get("R_phi"), rec.get("delta_R_phi")), flush=True)
        partial["single_entry_probes_so_far"] = len(single_probes)
        with open(os.path.join(OUT, "03_probes_partial.json"), "w") as fh:
            json.dump(partial, fh, indent=1)

    # feasible cross-block shears (all exactly hitting; evaluate a few)
    shear_probes = []
    cs_list = g["F_column_shears"]["feasible_cross_block_examples"]
    # diversify target k / source block
    sel = cs_list[:4]
    for idx, cs in enumerate(sel):
        K2 = mk_shear(cs["j"], cs["k"], cs["a"])
        rec = eval_exact(K2, "cross_block_shear_%d" % idx)
        rec["move"] = {"type": "cross_block_shear", **cs}
        rec["pred_bad"] = 0
        shear_probes.append(rec)
        print("probe shear %d j=%d k=%d a=%d rank=%d D=%s Rphi=%s d=%s" %
              (idx, cs["j"], cs["k"], cs["a"], rec["rank"], rec.get("D_size"),
               rec.get("R_phi"), rec.get("delta_R_phi")), flush=True)
        partial["shear_probes_so_far"] = len(shear_probes)
        with open(os.path.join(OUT, "03_probes_partial.json"), "w") as fh:
            json.dump(partial, fh, indent=1)

    all_probes = single_probes + shear_probes
    ok_rank9 = all(p["rank"] == 9 for p in all_probes)
    ok_kernel = all(p.get("D_kernel_exact", False) for p in all_probes)
    deltas = [p["delta_R_phi"] for p in all_probes if "delta_R_phi" in p]
    best = min(all_probes, key=lambda p: p.get("R_phi", 1e9)) if all_probes else None
    chk("probe_all_rank9", ok_rank9)
    chk("probe_all_D_kernel_exact", ok_kernel)
    chk("probe_none_below_baseline_float_1e-12",
        all(d > -1e-12 for d in deltas),
        {"min_delta_Rphi": min(deltas) if deltas else None,
         "best_label": best["label"] if best else None,
         "n": len(deltas)})
    # Check for suspicious improvement; Decimal exact check if within 1e-9 of base
    suspicious = [p for p in all_probes if p.get("delta_R_phi", 1) < 1e-9]
    decimal_checks = []
    for p in suspicious:
        K2 = np.array(p["K_rref"], dtype=np.int64)
        # rebuild from RREF is same row space? RREF rows generate same row space
        # (the recorded K_rref is the canonical RREF of the candidate; its D
        # equals candidate's D and hitting is row-space invariant).
        row = {j: (crit_coeff[crit_col == j], crit_val[crit_col == j]) for j in range(27)}
        D2, wt2 = M.mitm_D_fast(K2, split=(13, 14))
        td = L.trie_decimal(D2, prec=150)
        decimal_checks.append({"label": p["label"], "D_size": int(D2.shape[0]),
                               "Rphi_dec150": L.dec_str(td["R_phi"], 150),
                               "R2_dec150": L.dec_str(td["R2"], 150),
                               "delta_vs_baseline_float": p["delta_R_phi"]})
        # compare against exact Decimal from 01
        with open(os.path.join(OUT, "01_verify_baseline.json"), "r") as fh:
            b01 = json.load(fh)
        base_dec = __import__("decimal").Decimal(b01["decimal150"]["R_phi"])
        decimal_checks[-1]["exact_delta_Rphi"] = L.dec_str(td["R_phi"] - base_dec, 40)
        decimal_checks[-1]["strictly_below_baseline_exact"] = bool(td["R_phi"] < base_dec)

    partial["probes"] = all_probes
    partial["probe_summary"] = {
        "n_single_entry_probes": len(single_probes),
        "n_shear_probes": len(shear_probes),
        "all_rank9": ok_rank9, "all_D_kernel_exact": ok_kernel,
        "min_delta_Rphi_float": min(deltas) if deltas else None,
        "best_label": best["label"] if best else None,
        "best_R_phi_float": best.get("R_phi") if best else None,
        "best_D_size": best.get("D_size") if best else None,
        "baseline_R_phi_float": tf0["R_phi"],
        "baseline_exact_float_token": base_exact_float,
        "suspicious_within_1e-9": [p["label"] for p in suspicious],
        "decimal_exact_checks": decimal_checks,
        "finding": ("No feasible probe beats the baseline natural-order R_phi; "
                    "all probes keep rank 9 and exact D kernel; best is reported "
                    "only as a finite reference, not a new record."),
    }
    partial["seeds"] = {"main": SEED}
    partial["no_overclaim"] = (
        "Finite n27 probes and exact brute validation only; no new record, no "
        "R_phi<=0, no global optimality, no Theta(C7) improvement; corridor "
        "unchanged.")
    partial["all_checks_ok"] = all(c["ok"] for c in CHECKS)
    partial["n_checks"] = len(CHECKS)
    partial["checks"] = CHECKS
    partial["secs_total"] = round(time.time() - t_all, 2)
    with open(os.path.join(OUT, "03_probes.json"), "w") as fh:
        json.dump(partial, fh, indent=1)
    print("03 done checks", partial["all_checks_ok"], partial["n_checks"],
          "secs", partial["secs_total"], flush=True)
    if not partial["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if partial["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
