#!/usr/bin/env python3
"""Phase 67 c7-e-w3, script 02: exact invariance theory + coordinate-order
analysis (and order search) for the n15 and n18 records.

  A. GL(r,7) row operations: same row space, same D, same metrics.
  B. sign flips of columns (sigma in {+-1}^n): D relabels sign-equivariantly,
     all metrics (incl. sequential) invariant.
  C. coordinate permutations: D relabels, weight-preserving; Z/Ea/target/
     Cfull/Rfull/HminusL invariant; R2/Rphi/RJ depend on prefix order;
     Rphi(K[:,pi], identity) == Rphi(D, order=pi).
  D. non-sign column scalings: not symmetries (hitting/D/metrics change).
  E. D does NOT determine K: span(D) < dual dim for both records; explicit
     second code K15 (+) [1,4,5] at n18 with the same D (=D15 x D3), same
     metrics and same hitting.
  F. order search: adjacent swaps / all transpositions / random orders /
     hill climbing / anneal for n15, and direct + product-theorem checks
     for n18.  Any candidate below the recorded R_phi is re-checked in
     Decimal-80 before any claim.
"""
import itertools
import json
import math
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import own_lib as L  # noqa: E402

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)
LOGLINES = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOGLINES.append(s)


K15 = np.array([
    [1, 0, 0, 3, 0, 0, 3, 6, 0, 1, 0, 4, 0, 2, 5],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 2, 0, 1, 0],
    [0, 0, 1, 0, 0, 0, 6, 2, 2, 5, 0, 6, 0, 3, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 5, 2, 3, 0, 0],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0],
], dtype=np.int64)
LINE = np.array([[1, 2, 3]], dtype=np.int64)
K18 = L.block_diag_product(K15, LINE)

# exact recorded values (Decimal-80 verified in script 01)
EXACT_RPHI_N15 = Decimal("0.70194617290368315341440171601832602847061828089471")
EXACT_RPHI_N18 = Decimal("0.85443683585733347744852189701104919037086477468902")

METRICS_ALL = ["Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"]
ORDER_INDEP = ["Z", "Ea", "target", "C_full", "R_full", "HminusL"]
ORDER_DEP = ["R2", "R_phi", "R_J"]


def maxdiff(a, b, keys):
    return max(abs(float(a[k]) - float(b[k])) for k in keys)


def random_row_ops(K, rng, steps=25):
    A = np.array(K, dtype=np.int64) % 7
    r, n = A.shape
    for _ in range(steps):
        op = int(rng.integers(0, 3))
        if op == 0:
            i, k = rng.choice(r, size=2, replace=False)
            lam = int(rng.integers(1, 7))
            A[i] = (A[i] + lam * A[k]) % 7
        elif op == 1:
            i = int(rng.integers(0, r))
            lam = int(rng.integers(1, 7))
            A[i] = (A[i] * lam) % 7
        else:
            i, k = rng.choice(r, size=2, replace=False)
            A[[i, k]] = A[[k, i]]
    return A


def main():
    t0 = time.time()
    rng = np.random.default_rng(67302)
    out = {"member": "c7-e-w3", "phase": 67, "script": "02_invariance_order.py"}
    assertions = {}

    D15, wt15 = L.mitm_D(K15, return_weights=True)
    D18, wt18 = L.mitm_D(K18, return_weights=True)
    D3, wt3 = L.mitm_D(LINE, return_weights=True)
    base15 = L.trie_float(D15)
    base18 = L.trie_float(D18)
    base3 = L.trie_float(D3)
    dec15 = L.trie_decimal(D15, prec=80)
    dec18 = L.trie_decimal(D18, prec=80)
    out["baselines"] = {
        "n15": {k: base15[k] for k in METRICS_ALL},
        "n18": {k: base18[k] for k in METRICS_ALL},
        "line3": {k: base3[k] for k in METRICS_ALL},
    }

    # =====================================================================
    # A. GL(r,7) row operations
    # =====================================================================
    row_res = {}
    for label, K, D, base, wt in (("n15", K15, D15, base15, wt15),
                                  ("n18", K18, D18, base18, wt18)):
        key0, piv0 = L.rref_key(K)
        coeff = L.coefficient_vectors(K.shape[0])
        bad0 = L.hitting_brute(K, coeff)["bad"]
        trials = []
        ok = True
        for t in range(8):
            Kp = random_row_ops(K, rng, steps=25)
            keyp, pivp = L.rref_key(Kp)
            Dp, wtp = L.mitm_D(Kp, return_weights=True)
            bp = L.hitting_brute(Kp, coeff)
            fp = L.trie_float(Dp)
            same_rref = (keyp == key0 and pivp == piv0)
            same_D = L.set_equal_rows(Dp, D)
            same_w = bool(np.array_equal(np.sort(wtp), np.sort(wt)))
            same_hit = (bp["bad"] == bad0)
            md = maxdiff(fp, base, METRICS_ALL)
            trials.append({"trial": t, "same_rref": same_rref, "same_D": same_D,
                           "same_weight_hist": same_w, "same_hitting_bad": same_hit,
                           "max_metric_abs_diff": md,
                           "D_size": int(len(Dp)), "pivots": pivp})
            ok = ok and same_rref and same_D and same_w and same_hit and md <= 1e-13
        row_res[label] = {
            "n_trials": len(trials), "steps_per_trial": 25,
            "input_rref_pivots": list(piv0), "row_operations_leave_all_invariants": bool(ok),
            "trials": trials,
        }
        assertions[f"{label}_row_GL_invariance"] = bool(ok)
    out["A_row_GL"] = row_res
    log("A row GL: n15", row_res["n15"]["row_operations_leave_all_invariants"],
        "n18", row_res["n18"]["row_operations_leave_all_invariants"])

    # =====================================================================
    # B. sign flips of columns
    # =====================================================================
    sign_res = {}
    for label, K, D, base, dec in (("n15", K15, D15, base15, dec15),
                                   ("n18", K18, D18, base18, dec18)):
        n = K.shape[1]
        coeff = L.coefficient_vectors(K.shape[0])
        bad0 = L.hitting_brute(K, coeff)["bad"]
        trials = []
        ok = True
        for t in range(8):
            eps = rng.choice([-1, 1], size=n).astype(np.int64)
            Kp = (K * eps[None, :]) % 7
            Dp, wtp = L.mitm_D(Kp, return_weights=True)
            expected = (D * eps[None, :]).astype(np.int64)
            fp = L.trie_float(Dp)
            bp = L.hitting_brute(Kp, coeff)
            same_D = L.set_equal_rows(Dp, expected)
            same_hit = (bp["bad"] == bad0)
            md = maxdiff(fp, base, METRICS_ALL)
            trials.append({"trial": t, "eps": eps.tolist(),
                           "D_equals_sign_relabel_of_D": same_D,
                           "weight_hist_preserved": bool(np.array_equal(np.sort(wtp), np.sort(wt15 if label == "n15" else wt18))),
                           "same_hitting_bad": same_hit, "max_metric_abs_diff": md})
            ok = ok and same_D and same_hit and md <= 1e-13
        # Decimal exact check on one nontrivial sign pattern
        eps = np.ones(n, dtype=np.int64)
        eps[::2] = -1
        Kp = (K * eps[None, :]) % 7
        Dp, _ = L.mitm_D(Kp, return_weights=True)
        decp = L.trie_decimal(Dp, prec=80)
        dec_md = max(abs(float(decp[k] - dec[k])) for k in METRICS_ALL)
        sign_res[label] = {
            "n_trials": len(trials), "sign_flip_invariance": bool(ok),
            "decimal_exact_max_abs_metric_diff": dec_md,
            "trials": trials,
        }
        assertions[f"{label}_sign_flip_invariance"] = bool(ok and dec_md < 1e-70)
    out["B_sign_flips"] = sign_res
    log("B sign flips: n15", sign_res["n15"]["sign_flip_invariance"],
        "dec diff", sign_res["n15"]["decimal_exact_max_abs_metric_diff"],
        "| n18", sign_res["n18"]["sign_flip_invariance"],
        "dec diff", sign_res["n18"]["decimal_exact_max_abs_metric_diff"])

    # =====================================================================
    # C. coordinate permutations
    # =====================================================================
    perm_res = {}
    for label, K, D, base, dec in (("n15", K15, D15, base15, dec15),
                                   ("n18", K18, D18, base18, dec18)):
        n = K.shape[1]
        trials = []
        ok = True
        for t in range(20):
            pi = rng.permutation(n)
            Kp = K[:, pi]
            Dp, wtp = L.mitm_D(Kp, return_weights=True)
            expected = D[:, pi]
            same_D = L.set_equal_rows(Dp, expected)
            fp = L.trie_float(Dp)                  # permuted code, identity order
            f_ord = L.trie_float(D, order=pi)      # original D, order pi
            d_indep = maxdiff(fp, base, ORDER_INDEP)
            d_identity = maxdiff(fp, f_ord, METRICS_ALL)
            trials.append({
                "trial": t, "perm": pi.tolist(),
                "D_equals_relabel": same_D,
                "max_diff_order_independent_vs_base": d_indep,
                "max_diff_permutedK_identity_vs_original_order_pi": d_identity,
                "R_phi_permuted_identity": fp["R_phi"],
                "R_phi_original_order_pi": f_ord["R_phi"],
                "R2_permuted_identity": fp["R2"],
                "R_J_permuted_identity": fp["R_J"],
                "R_full_permuted_identity": fp["R_full"],
            })
            ok = ok and same_D and d_indep <= 1e-12 and d_identity <= 1e-11
        # Decimal exact for 2 permutations
        dec_checks = []
        for t in range(2):
            pi = rng.permutation(n)
            Kp = K[:, pi]
            Dp, _ = L.mitm_D(Kp, return_weights=True)
            decp = L.trie_decimal(Dp, prec=80)
            deco = L.trie_decimal(D, order=pi, prec=80)
            dd = max(abs(float(decp[k] - deco[k])) for k in METRICS_ALL)
            di = max(abs(float(decp[k] - dec[k])) for k in ORDER_INDEP)
            dec_checks.append({"perm": pi.tolist(),
                               "max_abs_diff_permuted_identity_vs_original_order_pi_dec": dd,
                               "max_abs_diff_order_independent_dec": di,
                               "R_phi_value_dec": format(decp["R_phi"], ".30g")})
            ok = ok and dd < 1e-70 and di < 1e-70
        perm_res[label] = {"n_trials": len(trials), "permutation_theorem_checks": bool(ok),
                           "trials": trials, "decimal_checks": dec_checks}
        assertions[f"{label}_permutation_relabel_and_order_identity"] = bool(ok)
    out["C_permutations"] = perm_res
    log("C permutations: n15", perm_res["n15"]["permutation_theorem_checks"],
        "n18", perm_res["n18"]["permutation_theorem_checks"])

    # =====================================================================
    # D. non-sign column scalings are not symmetries
    # =====================================================================
    scale_res = {}
    for label, K, D in (("n15", K15, D15), ("n18", K18, D18)):
        r, n = K.shape
        coeff = L.coefficient_vectors(r)
        bad0 = L.hitting_brute(K, coeff)["bad"]
        base = L.trie_float(D)
        total = 0
        rank_bad = 0
        hit_bad = 0
        D_size_changed = 0
        Rphi_changed = 0
        examples = []
        for j in range(n):
            for lam in (2, 3, 4, 5, 6):
                total += 1
                Kp = K.copy()
                Kp[:, j] = (Kp[:, j] * lam) % 7
                rk = L.rank_gf7(Kp)
                if rk != r:
                    rank_bad += 1
                    continue
                hb = L.hitting_brute(Kp, coeff)
                Dp, wtp = L.mitm_D(Kp, return_weights=True)
                fp = L.trie_float(Dp)
                broken = hb["bad"] != 0
                if broken:
                    hit_bad += 1
                if len(Dp) != len(D):
                    D_size_changed += 1
                if abs(fp["R_phi"] - base["R_phi"]) > 1e-12:
                    Rphi_changed += 1
                if len(examples) < 12 and (broken or abs(fp["R_phi"] - base["R_phi"]) > 1e-9):
                    examples.append({
                        "col": j, "lambda": lam, "rank": rk, "bad": hb["bad"],
                        "D_size": int(len(Dp)), "D_size_original": int(len(D)),
                        "R_phi": fp["R_phi"], "R_phi_original": base["R_phi"],
                        "R2": fp["R2"], "R_J": fp["R_J"], "R_full": fp["R_full"],
                    })
        scale_res[label] = {
            "total_trials": total, "rank_failures": rank_bad,
            "hitting_broken": hit_bad, "D_size_changed": D_size_changed,
            "R_phi_changed": Rphi_changed, "examples": examples,
        }
        assertions[f"{label}_nonsign_scaling_not_symmetry"] = bool(
            hit_bad > 0 or D_size_changed > 0 or Rphi_changed > 0)
    out["D_nonsign_scalings"] = scale_res
    log("D non-sign scalings n15:", {k: scale_res["n15"][k] for k in
        ["total_trials", "rank_failures", "hitting_broken", "D_size_changed", "R_phi_changed"]},
        "| n18:", {k: scale_res["n18"][k] for k in
        ["total_trials", "rank_failures", "hitting_broken", "D_size_changed", "R_phi_changed"]})

    # =====================================================================
    # E. D does not determine K
    # =====================================================================
    # enumerate all 57 projective lines in F7^3, group by D (as set)
    lines = []
    for row in itertools.product(range(7), repeat=3):
        if row == (0, 0, 0):
            continue
        first = next(i for i, x in enumerate(row) if x)
        if row[first] != 1:
            continue
        Lm = np.array([row], dtype=np.int64)
        Dl, wtl = L.mitm_D(Lm, return_weights=True)
        hb = L.hitting_brute(Lm)
        lines.append({"row": list(row), "D_size": int(len(Dl)),
                      "D_keys": L.row_keys_int(Dl).tolist(), "bad": hb["bad"]})
    d3_keys = L.row_keys_int(D3).tolist()
    same_as_D3 = [x for x in lines if x["D_keys"] == d3_keys]
    dsize_dist = {}
    for x in lines:
        dsize_dist[str(x["D_size"])] = dsize_dist.get(str(x["D_size"]), 0) + 1
    K18_alt = L.block_diag_product(K15, np.array([[1, 4, 5]], dtype=np.int64))
    D18_alt, _ = L.mitm_D(K18_alt, return_weights=True)
    key18, piv18 = L.rref_key(K18)
    key18_alt, piv18_alt = L.rref_key(K18_alt)
    hit_alt = L.hitting_brute(K18_alt)
    f_alt = L.trie_float(D18_alt)
    d18_alt_eq = L.set_equal_rows(D18_alt, D18)
    out["E_D_does_not_determine_K"] = {
        "n15_spanD_rank": L.rank_gf7(D15.astype(np.int64), 15),
        "n15_dual_dim": 10,
        "n18_spanD_rank": L.rank_gf7(D18.astype(np.int64), 18),
        "n18_dual_dim": 12,
        "line_codes_total": len(lines),
        "line_D_size_distribution": dsize_dist,
        "lines_with_D_equal_to_D3": [
            {"row": x["row"], "D_size": x["D_size"], "hitting_bad": x["bad"]}
            for x in same_as_D3],
        "alternative_n18_code": {
            "rows_last_block": [1, 4, 5],
            "rref_key_differs_from_record": bool(key18_alt != key18),
            "pivots_record": list(piv18), "pivots_alt": list(piv18_alt),
            "D_equal_to_record": bool(d18_alt_eq),
            "D_size": int(len(D18_alt)),
            "hitting_bad": hit_alt["bad"],
            "hitting_total_nonzero": hit_alt["n_nonzero_codewords"],
            "all_metrics_float_equal": bool(maxdiff(f_alt, base18, METRICS_ALL) <= 1e-13),
            "R_phi_alt": f_alt["R_phi"],
            "R_phi_record": base18["R_phi"],
        },
        "conclusion": "D = K^perp cap {0,+-1}^n does not determine K: span(D) has rank 9<10 (n15) "
                      "and 10<12 (n18); explicitly K15 (+) [1,4,5] != K15 (+) [1,2,3] as row spaces "
                      "yet both have exactly the same D18 = D15 x D3, the same all metrics, and both "
                      "hit (bad 0/117648). No claim is made about whether D determines hitting in general.",
    }
    assertions["E_D_not_determining_K_explicit"] = bool(
        key18_alt != key18 and d18_alt_eq and hit_alt["bad"] == 0
        and maxdiff(f_alt, base18, METRICS_ALL) <= 1e-13)
    assertions["E_only_two_lines_share_D3_and_both_hit"] = bool(
        len(same_as_D3) == 2 and all(x["bad"] == 0 for x in same_as_D3))
    log("E D not determining K: alt rows [1,4,5] same D18", d18_alt_eq,
        "bad", hit_alt["bad"], "different rref", key18_alt != key18,
        "lines sharing D3", [(x["row"], x["bad"]) for x in same_as_D3])

    # =====================================================================
    # F. coordinate order analysis and search
    # =====================================================================
    t_ord = time.time()
    order_res = {}

    # F1. n15 baseline order and all adjacent transpositions / all transpositions
    base_order15 = list(range(15))
    adj15 = []
    for i in range(14):
        o = list(range(15))
        o[i], o[i + 1] = o[i + 1], o[i]
        r = L.trie_float(D15, order=o)
        adj15.append({"swap": [i, i + 1], "R_phi": r["R_phi"], "R2": r["R2"], "R_J": r["R_J"]})
    trans15 = []
    for i in range(15):
        for j in range(i + 1, 15):
            o = list(range(15))
            o[i], o[j] = o[j], o[i]
            r = L.trie_float(D15, order=o)
            trans15.append({"swap": [i, j], "R_phi": r["R_phi"], "R2": r["R2"], "R_J": r["R_J"]})
    base_rphi = base15["R_phi"]
    tol = 1e-12

    def summarize_order(rows, name):
        rh = sorted(x["R_phi"] for x in rows)
        return {
            "name": name, "count": len(rows),
            "below_baseline_by_1e-12": int(sum(1 for x in rh if x < base_rphi - tol)),
            "below_baseline_by_1e-9": int(sum(1 for x in rh if x < base_rphi - 1e-9)),
            "min_R_phi": rh[0] if rh else None,
            "p05_R_phi": rh[max(0, int(0.05 * len(rh)))] if rh else None,
            "median_R_phi": rh[len(rh) // 2] if rh else None,
            "max_R_phi": rh[-1] if rh else None,
        }

    # F2. random permutations n15 + hill climb + SA
    rand15 = []
    best_ord = base_order15
    best_val = base_rphi
    n_random15 = 3000
    for _ in range(n_random15):
        o = rng.permutation(15).tolist()
        r = L.trie_float(D15, order=o)
        rand15.append({"R_phi": r["R_phi"], "R2": r["R2"], "R_J": r["R_J"]})
        if r["R_phi"] < best_val:
            best_val = r["R_phi"]
            best_ord = o
    rand15_summary = summarize_order(rand15, "random_permutations_n15")

    def greedy_adjacent(D, start_order, max_steps=100):
        """Best-improvement hill climb over adjacent swaps."""
        order = list(start_order)
        cur = L.trie_float(D, order=order)["R_phi"]
        steps = 0
        evals = 1
        while steps < max_steps:
            best_local = cur
            best_move = None
            for i in range(len(order) - 1):
                o2 = list(order)
                o2[i], o2[i + 1] = o2[i + 1], o2[i]
                v = L.trie_float(D, order=o2)["R_phi"]
                evals += 1
                if v < best_local - 1e-15:
                    best_local = v
                    best_move = i
            if best_move is None:
                break
            order[best_move], order[best_move + 1] = order[best_move + 1], order[best_move]
            cur = best_local
            steps += 1
        return order, cur, steps, evals

    def greedy_transpositions(D, start_order, max_steps=40):
        order = list(start_order)
        cur = L.trie_float(D, order=order)["R_phi"]
        n = len(order)
        steps = 0
        evals = 1
        while steps < max_steps:
            best_local = cur
            best_move = None
            for i in range(n):
                for j in range(i + 1, n):
                    o2 = list(order)
                    o2[i], o2[j] = o2[j], o2[i]
                    v = L.trie_float(D, order=o2)["R_phi"]
                    evals += 1
                    if v < best_local - 1e-15:
                        best_local = v
                        best_move = (i, j)
            if best_move is None:
                break
            i, j = best_move
            order[i], order[j] = order[j], order[i]
            cur = best_local
            steps += 1
        return order, cur, steps, evals

    hc_adj_order, hc_adj_val, hc_adj_steps, hc_adj_evals = greedy_adjacent(D15, base_order15)
    hc_tr_order, hc_tr_val, hc_tr_steps, hc_tr_evals = greedy_transpositions(D15, base_order15)
    # multi-start hill climb from random orders (adjacent swaps) + transposition polish
    hc_runs = []
    total_hc_evals = hc_adj_evals + hc_tr_evals
    for s in range(10):
        start = rng.permutation(15).tolist()
        o1, v1, st1, ev1 = greedy_adjacent(D15, start)
        o2, v2, st2, ev2 = greedy_transpositions(D15, o1, max_steps=10)
        total_hc_evals += ev1 + ev2
        hc_runs.append({"start": start, "after_adjacent": o1, "R_phi_after_adjacent": v1,
                        "steps_adj": st1, "after_transpositions": o2, "R_phi_final": v2,
                        "steps_trans": st2})
        if v2 < best_val:
            best_val = v2
            best_ord = o2
    # SA on n15: swap proposals
    sa_runs = []
    SA_T0, SA_T1 = 0.02, 0.0005
    total_sa_evals = 0
    for restart in range(10):
        order = rng.permutation(15).tolist()
        cur = L.trie_float(D15, order=order)["R_phi"]
        local_best = cur
        local_best_order = list(order)
        total_sa_evals += 1
        n_steps = 250
        for step in range(n_steps):
            T = SA_T0 * (SA_T1 / SA_T0) ** (step / max(1, n_steps - 1))
            i, j = rng.choice(15, size=2, replace=False)
            o2 = list(order)
            o2[i], o2[j] = o2[j], o2[i]
            v = L.trie_float(D15, order=o2)["R_phi"]
            total_sa_evals += 1
            if v < cur or rng.random() < math.exp(-(v - cur) / T):
                order = o2
                cur = v
                if v < local_best:
                    local_best = v
                    local_best_order = list(o2)
        # final greedy polish
        o3, v3, st3, ev3 = greedy_adjacent(D15, local_best_order)
        total_sa_evals += ev3
        sa_runs.append({"restart": restart, "best_R_phi": v3, "best_order": o3,
                        "steps_polish": st3,
                        "start_R_phi_baseline": base_rphi})
        if v3 < best_val:
            best_val = v3
            best_ord = o3

    # any candidate: compare in float vs baseline (tolerance 1e-11), Decimal verify best
    candidate15 = bool(best_val < base_rphi - 1e-11)
    dec_best15 = L.trie_decimal(D15, order=best_ord, prec=80)
    genuine_improve15 = bool(dec_best15["R_phi"] < EXACT_RPHI_N15 - Decimal("1e-45"))

    order_res["n15"] = {
        "baseline_order": base_order15, "baseline_R_phi_float": base_rphi,
        "baseline_R_phi_decimal": format(dec15["R_phi"], ".50g"),
        "n_evaluations": 2 + 14 + 105 + n_random15 + total_hc_evals + total_sa_evals,
        "adjacent_transpositions": {"count": len(adj15), **summarize_order(adj15, "adjacent_swaps_n15"),
                                    "R2_min": min(x["R2"] for x in adj15),
                                    "R_J_min": min(x["R_J"] for x in adj15)},
        "all_transpositions": {"count": len(trans15), **summarize_order(trans15, "all_transpositions_n15"),
                               "R2_min": min(x["R2"] for x in trans15),
                               "R_J_min": min(x["R_J"] for x in trans15)},
        "random_permutations": rand15_summary,
        "hill_climb_adjacent_from_identity": {"order": hc_adj_order, "R_phi": hc_adj_val,
                                             "steps": hc_adj_steps, "evals": hc_adj_evals},
        "hill_climb_transpositions_from_identity": {"order": hc_tr_order, "R_phi": hc_tr_val,
                                                    "steps": hc_tr_steps, "evals": hc_tr_evals},
        "multi_start_hill_climb": hc_runs,
        "simulated_annealing": {"restarts": len(sa_runs), "steps_per_restart": 250,
                                "T0": SA_T0, "T1": SA_T1, "runs": sa_runs,
                                "evals": total_sa_evals},
        "best_order_found": best_ord,
        "best_R_phi_float": best_val,
        "best_R_phi_decimal": format(dec_best15["R_phi"], ".50g"),
        "best_R2_decimal": format(dec_best15["R2"], ".50g"),
        "best_R_J_decimal": format(dec_best15["R_J"], ".50g"),
        "best_minus_record_R_phi_float": best_val - base_rphi,
        "best_minus_record_R_phi_decimal": format(dec_best15["R_phi"] - EXACT_RPHI_N15, ".8e"),
        "float_candidate_below_baseline_by_1e-11": candidate15,
        "genuine_decimal_improvement_below_record": genuine_improve15,
    }
    assertions["n15_order_search_record_verified_decimal"] = bool(
        not genuine_improve15 or candidate15)
    log("F n15 order: evals", order_res["n15"]["n_evaluations"],
        "adj below", order_res["n15"]["adjacent_transpositions"]["below_baseline_by_1e-12"],
        "trans below", order_res["n15"]["all_transpositions"]["below_baseline_by_1e-12"],
        "random below", rand15_summary["below_baseline_by_1e-12"],
        "hc_adj", hc_adj_val, "hc_tr", hc_tr_val, "best", best_val,
        "decimal best", order_res["n15"]["best_R_phi_decimal"][:34],
        "genuine improve", genuine_improve15)

    # F3. n18: direct order checks + product theorem
    base_order18 = list(range(18))
    adj18 = []
    for i in range(17):
        o = list(range(18))
        o[i], o[i + 1] = o[i + 1], o[i]
        r = L.trie_float(D18, order=o)
        adj18.append({"swap": [i, i + 1], "R_phi": r["R_phi"], "R2": r["R2"], "R_J": r["R_J"]})
    trans18 = []
    for i in range(18):
        for j in range(i + 1, 18):
            o = list(range(18))
            o[i], o[j] = o[j], o[i]
            r = L.trie_float(D18, order=o)
            trans18.append({"swap": [i, j], "R_phi": r["R_phi"], "R2": r["R2"], "R_J": r["R_J"]})
    rand18 = []
    n_random18 = 500
    base_rphi18 = base18["R_phi"]
    for _ in range(n_random18):
        o = rng.permutation(18).tolist()
        r = L.trie_float(D18, order=o)
        rand18.append({"R_phi": r["R_phi"], "R2": r["R2"], "R_J": r["R_J"]})

    def summarize_order18(rows, name, base):
        rh = sorted(x["R_phi"] for x in rows)
        return {"name": name, "count": len(rows),
                "below_baseline_by_1e-12": int(sum(1 for x in rh if x < base - tol)),
                "min_R_phi": rh[0] if rh else None,
                "median_R_phi": rh[len(rh) // 2] if rh else None,
                "max_R_phi": rh[-1] if rh else None}

    # product theorem: direct R(pi) on D18 == R15(rel order) + R3(rel order)
    interleave_checks = []
    ok_inter = True
    for t in range(16):
        pi = rng.permutation(18).tolist()
        direct = L.trie_float(D18, order=pi)
        rel15 = [j for j in pi if j < 15]
        rel3 = [j - 15 for j in pi if j >= 15]
        r15 = L.trie_float(D15, order=rel15)
        r3 = L.trie_float(D3, order=rel3)
        diffs = {
            "R_phi": direct["R_phi"] - (r15["R_phi"] + r3["R_phi"]),
            "R2": direct["R2"] - (r15["R2"] + r3["R2"]),
            "R_J": direct["R_J"] - (r15["R_J"] + r3["R_J"]),
            "R_full": direct["R_full"] - (r15["R_full"] + r3["R_full"]),
            "HminusL": direct["HminusL"] - (r15["HminusL"] + r3["HminusL"]),
        }
        md = max(abs(v) for v in diffs.values())
        ok_inter = ok_inter and md <= 1e-11
        interleave_checks.append({"perm": pi, "diffs_direct_minus_factor_sum": diffs,
                                  "max_abs_diff": md, "rel15": rel15, "rel3": rel3})
    # all 6 internal orders of the line block have the same metrics
    line_order_vals = []
    for pi in itertools.permutations(range(3)):
        r = L.trie_float(D3, order=list(pi))
        line_order_vals.append({"order": list(pi), "R_phi": r["R_phi"], "R2": r["R2"],
                                "R_J": r["R_J"]})
    line_order_spread = max(x["R_phi"] for x in line_order_vals) - min(
        x["R_phi"] for x in line_order_vals)
    assertions["n18_order_metric_product_theorem"] = bool(ok_inter)
    assertions["line3_internal_order_independent"] = bool(line_order_spread < 1e-12)

    # If n15 order improved, the associated n18 order gives best15 + line exactly.
    derived18_order = list(best_ord) + [15, 16, 17]
    derived18_float = L.trie_float(D18, order=derived18_order)
    predicted_derived = best_val + base3["R_phi"]
    derived18_dec = L.trie_decimal(D18, order=derived18_order, prec=80)
    genuine_improve18 = bool(derived18_dec["R_phi"] < EXACT_RPHI_N18 - Decimal("1e-45"))
    # decimal verify baseline identity order for exact record
    dec_best18_direct = L.trie_decimal(D18, order=derived18_order, prec=80)

    order_res["n18"] = {
        "baseline_order": base_order18, "baseline_R_phi_float": base_rphi18,
        "baseline_R_phi_decimal": format(dec18["R_phi"], ".50g"),
        "n_direct_evaluations": 1 + 17 + 153 + n_random18 + len(interleave_checks),
        "adjacent_transpositions": {"count": len(adj18), **summarize_order18(adj18, "adjacent_swaps_n18", base_rphi18)},
        "all_transpositions": {"count": len(trans18), **summarize_order18(trans18, "all_transpositions_n18", base_rphi18)},
        "random_permutations": summarize_order18(rand18, "random_permutations_n18", base_rphi18),
        "product_theorem_interleaving_checks": {
            "n_checks": len(interleave_checks), "all_match_to_1e-11": bool(ok_inter),
            "max_abs_diff": max(x["max_abs_diff"] for x in interleave_checks),
            "checks": interleave_checks,
        },
        "line3_internal_orders": line_order_vals,
        "line3_order_spread": line_order_spread,
        "derived_best_order_from_n15": derived18_order,
        "derived_best_R_phi_float": derived18_float["R_phi"],
        "predicted_best15_plus_line_float": predicted_derived,
        "derived_best_R_phi_decimal": format(derived18_dec["R_phi"], ".50g"),
        "derived_best_R2_decimal": format(derived18_dec["R2"], ".50g"),
        "derived_best_minus_record_float": derived18_float["R_phi"] - base_rphi18,
        "derived_best_minus_record_decimal": format(derived18_dec["R_phi"] - EXACT_RPHI_N18, ".8e"),
        "genuine_decimal_improvement_below_record": genuine_improve18,
    }
    assertions["n18_order_search_record_verified_decimal"] = bool(
        not genuine_improve18 or derived18_float["R_phi"] < base_rphi18 - 1e-11)
    log("F n18 order: direct evals", order_res["n18"]["n_direct_evaluations"],
        "adj below", order_res["n18"]["adjacent_transpositions"]["below_baseline_by_1e-12"],
        "trans below", order_res["n18"]["all_transpositions"]["below_baseline_by_1e-12"],
        "random below", order_res["n18"]["random_permutations"]["below_baseline_by_1e-12"],
        "interleave theorem", ok_inter, "max diff", order_res["n18"]["product_theorem_interleaving_checks"]["max_abs_diff"],
        "derived best", derived18_float["R_phi"], "genuine improve", genuine_improve18)
    order_res["wall_seconds"] = round(time.time() - t_ord, 2)
    out["F_order_search"] = order_res

    # =====================================================================
    # summary + assertions
    # =====================================================================
    out["assertions"] = assertions
    out["all_assertions_true"] = bool(all(assertions.values()))
    out["n_assertions"] = len(assertions)
    out["wall_seconds"] = round(time.time() - t0, 2)
    out["log"] = LOGLINES
    log("assertions", sum(assertions.values()), "/", len(assertions),
        "all_true", out["all_assertions_true"], "wall", out["wall_seconds"], "s")

    with open(OUT / "02_invariance_order.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    with open(OUT / "02_invariance_order.log", "w") as f:
        f.write("\n".join(LOGLINES) + "\n")
    if not out["all_assertions_true"]:
        failed = [k for k, v in assertions.items() if not v]
        raise SystemExit("FAILED assertions: %s" % failed)


if __name__ == "__main__":
    main()
