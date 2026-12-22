#!/usr/bin/env python3
"""Phase 76 c7-e-w3: prefix-focused order search from the ordered n21 D7633
record (identity order).

Guidance (02) found that at the identity order the last 10 positions (11..20)
form an exact 10! tie plateau and position 10 is a strict completing slot at
the fixed first-10 prefix [0..9].  This script therefore:
  1. checks all 3-cycles inside the first 11 positions (330 cycles);
  2. one full wide one-move pass (transpositions + insertions, 630 moves);
  3. 6 seeded simulated-annealing chains x 500 evals with prefix-aware moves
     (prefix transpositions, prefix/later coordinate swaps, insertions,
     prefix reversals) from the baseline, random starts and near-baseline
     prefix perturbations;
  4. if any order beats the Decimal baseline by >1e-12 (float screen), performs
     full candidate verification: canonical RREF, rank 7, pivots, direct
     hitting brute 0/823542, D via own MITM (size 7633), Decimal-80 metrics
     and inequalities; otherwise records no-improvement explicitly.
Writes outputs/03_order_search.json.
"""
import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext
from itertools import combinations

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import baseline76 as B  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
METRIC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]

BASELINE_DEC80 = (
    "0.9606797317418040396411121408238187008414296847184380401800204474696411078558741"
)


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


def main():
    t_all = time.time()
    getcontext().prec = 100
    n = 21
    K = B.K_BRIEF
    D = L.mitm_D(K)
    base_order = list(range(n))
    cache = {}

    def rphi(order):
        key = tuple(int(x) for x in order)
        v = cache.get(key)
        if v is None:
            v = float(L.trie_float(D, order=list(key))["R_phi"])
            cache[key] = v
        return v

    base = rphi(base_order)
    baseline_dec80 = BASELINE_DEC80
    _p01 = os.path.join(OUT, "01_verify_baseline.json")
    if os.path.exists(_p01):
        with open(_p01) as _fh:
            baseline_dec80 = json.load(_fh).get("decimal80", {}).get("R_phi", baseline_dec80)
    print("baseline float R_phi", base, "baseline_dec80", baseline_dec80[:50], flush=True)

    # Guidance constants from 02: first-10 prefix [0..9] matters, position 10 is
    # the completing slot, last 10 positions form the exact plateau.
    PREFIX_ACTIVE = 11   # positions 0..10 can change R_phi
    PLATEAU_START = 11   # positions 11..20 are an exact plateau

    # ---- 1. all 3-cycles inside the first 11 positions -------------------
    t0 = time.time()
    cyc_rows = []
    for a, b, c in combinations(range(PREFIX_ACTIVE), 3):
        for perm in [(b, c, a), (c, a, b)]:
            o = base_order[:]
            o[a], o[b], o[c] = base_order[perm[0]], base_order[perm[1]], base_order[perm[2]]
            cyc_rows.append({"cycle_abc": [a, b, c], "R_phi": rphi(o), "order": o})
    t_cyc = time.time() - t0
    cyc_best = min(cyc_rows, key=lambda r: r["R_phi"])
    cyc_imp = [r for r in cyc_rows if r["R_phi"] < base - 1e-12]
    chk("prefix_3cycles_330_no_improvement",
        len(cyc_rows) == 330 and len(cyc_imp) == 0,
        {"n": len(cyc_rows), "best": cyc_best["R_phi"], "delta": cyc_best["R_phi"] - base})
    print("3-cycles", len(cyc_rows), "best delta", cyc_best["R_phi"] - base,
          "secs", round(t_cyc, 1), flush=True)

    # ---- 2. one wide one-move steepest-descent pass ----------------------
    t0 = time.time()
    wide = []
    for i in range(n):
        for j in range(i + 1, n):
            o = base_order[:]
            o[i], o[j] = o[j], o[i]
            wide.append(o)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            o = base_order[:]
            x = o.pop(i)
            o.insert(j, x)
            if o != base_order:
                wide.append(o)
    wide_vals = [rphi(o) for o in wide]
    wide_best = min(wide_vals)
    wide_best_idx = int(np.argmin(wide_vals))
    t_wide = time.time() - t0
    chk("wide_one_move_pass_no_improvement", wide_best >= base - 1e-12,
        {"n": len(wide), "best": wide_best, "best_order": wide[wide_best_idx]})
    print("wide pass", len(wide), "best delta", wide_best - base,
          "secs", round(t_wide, 1), flush=True)

    # ---- 3. prefix-aware simulated annealing chains ----------------------
    def prefix_move(order, rng):
        o = list(order)
        typ = rng.random()
        if typ < 0.35:
            i, j = rng.choice(PREFIX_ACTIVE, size=2, replace=False)
            i, j = int(i), int(j)
            o[i], o[j] = o[j], o[i]
        elif typ < 0.60:
            i = int(rng.integers(0, PREFIX_ACTIVE))
            j = int(rng.integers(PLATEAU_START, n))
            o[i], o[j] = o[j], o[i]
        elif typ < 0.88:
            if rng.random() < 0.5:
                i = int(rng.integers(0, PREFIX_ACTIVE))
                j = int(rng.integers(0, n))
            else:
                i = int(rng.integers(0, n))
                j = int(rng.integers(0, PREFIX_ACTIVE + 1))
            if i == j:
                j = (j + 1) % n
            x = o.pop(i)
            o.insert(j, x)
        else:
            i = int(rng.integers(0, PREFIX_ACTIVE))
            j = int(rng.integers(i + 1, min(i + 8, n) + 1))
            o[i:j] = o[i:j][::-1]
        return o

    starts = []
    for ci in range(6):
        rng = np.random.default_rng(7600 + ci)
        if ci == 0:
            start = base_order[:]
        elif ci <= 2:
            start = rng.permutation(n).tolist()
        else:
            start = base_order[:]
            for _ in range(ci):
                i, j = rng.choice(PREFIX_ACTIVE, size=2, replace=False)
                start[int(i)], start[int(j)] = start[int(j)], start[int(i)]
        starts.append(start)

    chains = []
    overall_best = base_order[:]
    overall_val = base
    for ci in range(6):
        rng = np.random.default_rng(7610 + ci)
        cur = starts[ci][:]
        cur_v = rphi(cur)
        best_o = cur[:]
        best_v = cur_v
        trace = [(0, cur_v)]
        n_steps = 500
        T0, T1 = 0.02, 1e-5
        t0 = time.time()
        for step in range(1, n_steps + 1):
            T = T0 * (T1 / T0) ** ((step - 1) / (n_steps - 1))
            cand = prefix_move(cur, rng)
            v = rphi(cand)
            delta = v - cur_v
            if delta < 0 or rng.random() < math.exp(-delta / T):
                cur, cur_v = cand, v
            if cur_v < best_v:
                best_v, best_o = cur_v, cur[:]
            if step % 50 == 0:
                trace.append((step, best_v))
            if cur_v < overall_val - 1e-12:
                overall_val, overall_best = cur_v, cur[:]
        chains.append({"chain": ci, "start_order": starts[ci],
                       "start_R_phi": rphi(starts[ci]),
                       "best_R_phi": best_v, "best_order": best_o,
                       "final_R_phi": cur_v, "trace_every100": trace,
                       "secs": round(time.time() - t0, 1)})
        if best_v < overall_val - 1e-12:
            overall_val, overall_best = best_v, best_o[:]
        print("chain", ci, "start", round(rphi(starts[ci]), 9), "best", best_v,
              "final", cur_v, "elapsed", round(time.time() - t_all, 1), flush=True)
    t_sa = time.time() - t_all
    chk("sa_best_not_above_baseline", overall_val <= base + 1e-12,
        {"overall_best": overall_val, "baseline": base})

    # ---- 4. exact verification of the best found order -------------------
    new_best = overall_val < base - 1e-12
    t0 = time.time()
    td_best = L.trie_decimal(D, order=overall_best, prec=80)
    t_dec = time.time() - t0
    chk("best_decimal80_float_consistent",
        abs(float(td_best["R_phi"]) - overall_val) < 1e-9,
        float(td_best["R_phi"]) - overall_val)
    cand = None
    if new_best:
        tp = time.time()
        Kp = K[:, overall_best]
        Rp, pivp = L.rref_gf7(Kp)
        chk("new_best_rank7", len(pivp) == 7, [int(p) for p in pivp])
        hit = H.scan_hitting(Kp, chunk=300000, collect=False)
        chk("new_best_hitting_bad0", hit["bad"] == 0, int(hit["bad"]))
        chk("new_best_hitting_nonzero_823542", hit["nonzero"] == 823542, int(hit["nonzero"]))
        Dp = L.mitm_D(Kp)
        chk("new_best_D_size_7633", Dp.shape[0] == 7633, int(Dp.shape[0]))
        Drel = D[:, overall_best]
        chk("new_best_D_equals_column_relabel",
            bool(M_equal := np.array_equal(np.sort(L.row_keys_int(Dp)),
                                           np.sort(L.row_keys_int(Drel)))))
        td_rel = L.trie_decimal(Drel, prec=80)
        chk("new_best_D_relabel_decimal_matches_order_trie",
            abs(td_rel["R_phi"] - td_best["R_phi"]) < Decimal("1e-70"),
            dstr(td_rel["R_phi"] - td_best["R_phi"], 12))
        chk("new_best_below_baseline_decimal",
            td_best["R_phi"] < Decimal(baseline_dec80),
            dstr(td_best["R_phi"], 40))
        chk("new_best_positive_Rphi", td_best["R_phi"] > 0)
        cand = {
            "order": [int(x) for x in overall_best],
            "K_permuted_raw": Kp.tolist(), "K_RREF": Rp.tolist(),
            "pivots": [int(p) for p in pivp], "rank": 7,
            "hitting_bad": int(hit["bad"]), "hitting_nonzero": int(hit["nonzero"]),
            "D_size": int(Dp.shape[0]),
            "D_equals_baseline_D_relabelled": True,
            "decimal80": {k: dstr(td_best[k], 80) for k in METRIC_KEYS},
            "delta_R_phi_vs_baseline": dstr(td_best["R_phi"] -
                                            Decimal(baseline_dec80), 40),
            "verification_secs": round(time.time() - tp, 2),
        }
    else:
        chk("no_new_best_found_by_search", True,
            {"overall_best": overall_val, "baseline": base,
             "delta": overall_val - base})

    out = {
        "phase": 76, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "03_order_search.py", "python": sys.version.split()[0],
        "baseline": {"order": base_order, "R_phi_float": base,
                     "R_phi_decimal80": baseline_dec80},
        "searches": {
            "prefix_3cycles_in_first11": {"n": len(cyc_rows), "n_improving": len(cyc_imp),
                                          "best_R_phi": cyc_best["R_phi"],
                                          "best_delta": cyc_best["R_phi"] - base,
                                          "secs": round(t_cyc, 2)},
            "wide_one_move_pass": {"n": len(wide), "best_R_phi": wide_best,
                                   "best_delta": wide_best - base,
                                   "best_order": wide[wide_best_idx],
                                   "secs": round(t_wide, 2)},
            "anneal_chains": chains,
            "n_orders_evaluated_unique": len(cache),
            "sa_secs": round(t_sa, 2),
            "best_order": [int(x) for x in overall_best],
            "best_R_phi_float": overall_val,
        },
        "new_best_found": bool(new_best),
        "best_R_phi_decimal80": dstr(td_best["R_phi"], 80),
        "best_decimal80": {k: dstr(td_best[k], 80) for k in METRIC_KEYS},
        "candidate": cand,
        "secs": {"decimal80_best": round(t_dec, 2),
                 "total": round(time.time() - t_all, 2)},
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
        "no_overclaim": ("Order search is heuristic (fixed seeded chains); no "
                         "global optimum over S_21 is claimed.  Any better order "
                         "would be the same D=7633 code under a coordinate "
                         "permutation; no new generator/D, no all-n proof, no "
                         "Theta claim."),
    }
    with open(os.path.join(OUT, "03_order_search.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("NEW BEST", new_best, "best_order", overall_best,
          "R_phi", dstr(td_best["R_phi"], 60))
    print("unique orders", len(cache), "checks", out["all_checks_ok"],
          out["n_checks"], "secs", round(time.time() - t_all, 2))
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
