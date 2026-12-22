#!/usr/bin/env python3
"""Phase 78 c7-e-w3: bounded independent order search from the current n21
D7721 identity order.

  1. exhaustive 3-cycles inside the active prefix positions 0..last_split
     (D7721 identity order: first injective level 11 -> 12 active coords,
     C(12,3)*2 = 440 3-cycles);
  2. 3 seeded prefix-aware SA chains x 200 evaluations, objective R_phi;
  3. short greedy steepest-descent on R2 (transpositions, up to 3 steps) to
     probe the R2 landscape (R2 is order-sensitive; see 02_guidance).
Any float order below the baseline is exact-checked (Decimal-80, rank, hitting,
D via MITM == D[:,order]); guidance output only otherwise. Heuristic + finite
exhaustive sets, no global optimality over S_21 is claimed.
Writes outputs/04_order_search.json.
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
import baseline_data as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dstr(x, digits=80):
    return format(x, "." + str(digits) + "g")


def main():
    t_all = time.time()
    getcontext().prec = 110
    n = 21
    K = np.array(A.K_D7721, dtype=np.int64) % 7
    D = L.mitm_D(K)
    base_order = list(range(n))
    cache = {}
    KEY4 = ["R_phi", "R2", "R_J", "R_full"]

    def metrics(order):
        key = tuple(int(x) for x in order)
        v = cache.get(key)
        if v is None:
            tv = L.trie_float(D, order=list(key))
            v = {k: float(tv[k]) for k in KEY4}
            cache[key] = v
        return v

    def rphi(order):
        return metrics(order)["R_phi"]

    base = rphi(base_order)
    base_m = metrics(base_order)
    # baseline Decimal-80 (from verified 01 output if present, else recompute)
    p01 = os.path.join(OUT, "01_verify_baseline.json")
    if os.path.exists(p01):
        with open(p01) as fh:
            baseline_dec80 = json.load(fh)["decimal80"]["R_phi"]
    else:
        baseline_dec80 = dstr(L.trie_decimal(D, prec=80)["R_phi"], 80)
    # active prefix = last splitting level from verified node structure:
    # for D7721 identity order last_split = 11 (first injective level index 11)
    nodes = L.trie_float(D, want_levels=True)["nodes"]
    last_split = max(i for i in range(n)
                     if nodes[i] > (nodes[i - 1] if i > 0 else 1))
    PREFIX = last_split + 1
    print("baseline float R_phi", base, "last_split", last_split,
          "PREFIX", PREFIX, "D", D.shape[0], flush=True)

    # ---- 1. all 3-cycles inside the active prefix -------------------------
    t0 = time.time()
    cyc_rows = []
    for a, b, c in combinations(range(PREFIX), 3):
        for perm in [(b, c, a), (c, a, b)]:
            o = base_order[:]
            o[a], o[b], o[c] = base_order[perm[0]], base_order[perm[1]], base_order[perm[2]]
            cyc_rows.append({"cycle_abc": [a, b, c], "R_phi": rphi(o), "order": o})
    t_cyc = time.time() - t0
    cyc_best = min(cyc_rows, key=lambda r: r["R_phi"])
    cyc_imp = [r for r in cyc_rows if r["R_phi"] < base - 1e-12]
    chk("prefix_3cycles_no_Rphi_improvement",
        len(cyc_rows) == 2 * len(list(combinations(range(PREFIX), 3)))
        and len(cyc_imp) == 0,
        {"n": len(cyc_rows), "best": cyc_best["R_phi"],
         "delta": cyc_best["R_phi"] - base, "prefix": PREFIX})
    print("3-cycles", len(cyc_rows), "best delta", cyc_best["R_phi"] - base,
          "secs", round(t_cyc, 1), flush=True)

    # ---- 2. prefix-aware SA chains on R_phi -------------------------------
    def prefix_move(order, rng):
        o = list(order)
        typ = rng.random()
        if typ < 0.35:
            i, j = rng.choice(PREFIX, size=2, replace=False)
            i, j = int(i), int(j)
            o[i], o[j] = o[j], o[i]
        elif typ < 0.60:
            i = int(rng.integers(0, PREFIX))
            j = int(rng.integers(PREFIX, n))
            o[i], o[j] = o[j], o[i]
        elif typ < 0.88:
            if rng.random() < 0.5:
                i = int(rng.integers(0, PREFIX))
                j = int(rng.integers(0, n))
            else:
                i = int(rng.integers(0, n))
                j = int(rng.integers(0, PREFIX + 1))
            if i == j:
                j = (j + 1) % n
            x = o.pop(i)
            o.insert(j, x)
        else:
            i = int(rng.integers(0, PREFIX))
            j = int(rng.integers(i + 1, min(i + 8, n) + 1))
            o[i:j] = o[i:j][::-1]
        return o

    n_chains = 3
    n_steps = 200
    starts = []
    for ci in range(n_chains):
        rng = np.random.default_rng(7800 + ci)
        if ci == 0:
            start = base_order[:]
        elif ci == 1:
            start = rng.permutation(n).tolist()
        else:
            start = base_order[:]
            for _ in range(ci):
                i, j = rng.choice(PREFIX, size=2, replace=False)
                start[int(i)], start[int(j)] = start[int(j)], start[int(i)]
        starts.append(start)

    chains = []
    overall_best = base_order[:]
    overall_val = base
    for ci in range(n_chains):
        rng = np.random.default_rng(7810 + ci)
        cur = starts[ci][:]
        cur_v = rphi(cur)
        best_o = cur[:]
        best_v = cur_v
        trace = [(0, cur_v)]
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
                       "final_R_phi": cur_v, "trace_every50": trace,
                       "secs": round(time.time() - t0, 1)})
        print("chain", ci, "start", round(rphi(starts[ci]), 9), "best", best_v,
              "final", cur_v, "elapsed", round(time.time() - t_all, 1), flush=True)
    t_sa = time.time() - t_all
    chk("sa_best_not_above_baseline", overall_val <= base + 1e-12,
        {"overall_best": overall_val, "baseline": base})

    # ---- 3. short greedy descent on R2 ------------------------------------
    t0 = time.time()
    cur = base_order[:]
    cur_m = metrics(cur)
    r2_steps = []
    for step in range(3):
        best_o = None
        best_v = cur_m["R2"]
        for i in range(n):
            for j in range(i + 1, n):
                o = cur[:]
                o[i], o[j] = o[j], o[i]
                v = metrics(o)["R2"]
                if v < best_v - 1e-12:
                    best_v = v
                    best_o = o
        if best_o is None:
            break
        cur = best_o
        cur_m = metrics(cur)
        r2_steps.append({"step": step, "order": cur, "R2": cur_m["R2"],
                         "R_phi": cur_m["R_phi"], "R_J": cur_m["R_J"],
                         "R_full": cur_m["R_full"]})
        print("R2 greedy step", step, "R2", cur_m["R2"], "R_phi", cur_m["R_phi"],
              flush=True)
    r2_greedy = {"start_R2": base_m["R2"], "steps": r2_steps,
                 "final_order": cur, "final_metrics": cur_m,
                 "improved_R2": bool(cur_m["R2"] < base_m["R2"] - 1e-12)}
    t_r2 = time.time() - t0
    print("R2 greedy", r2_greedy["improved_R2"], "final", cur_m["R2"],
          "secs", round(t_r2, 1), flush=True)

    # ---- 4. exact verification of best R_phi order found ------------------
    new_best_float = overall_val < base - 1e-12
    td_best = L.trie_decimal(D, order=overall_best, prec=80)
    chk("best_decimal80_float_consistent",
        abs(float(td_best["R_phi"]) - overall_val) < 1e-9,
        float(td_best["R_phi"]) - overall_val)
    if not new_best_float:
        chk("best_decimal80_equals_baseline_when_no_float_improvement",
            dstr(td_best["R_phi"], 80) == baseline_dec80,
            {"best": dstr(td_best["R_phi"], 80), "baseline": baseline_dec80})
    new_best_exact = td_best["R_phi"] < Decimal(baseline_dec80)
    cand = None
    if new_best_exact:
        tp = time.time()
        Kp = K[:, overall_best]
        Rp, pivp = L.rref_gf7(Kp)
        chk("new_best_rank7", len(pivp) == 7, [int(p) for p in pivp])
        hit = H.scan_hitting(Kp, chunk=300000, collect=False)
        chk("new_best_hitting_bad0", hit["bad"] == 0, int(hit["bad"]))
        chk("new_best_hitting_nonzero_823542", hit["nonzero"] == 823542, int(hit["nonzero"]))
        Dp = L.mitm_D(Kp)
        Drel = D[:, overall_best]
        chk("new_best_D_equals_column_relabel",
            bool(np.array_equal(np.sort(L.row_keys_int(Dp)),
                                np.sort(L.row_keys_int(Drel)))))
        chk("new_best_D_size", Dp.shape[0] == 7721, int(Dp.shape[0]))
        chk("new_best_below_baseline_decimal",
            td_best["R_phi"] < Decimal(baseline_dec80), dstr(td_best["R_phi"], 40))
        chk("new_best_positive_Rphi", td_best["R_phi"] > 0)
        cand = {
            "order": [int(x) for x in overall_best],
            "K_permuted_raw": Kp.tolist(), "K_RREF": Rp.tolist(),
            "pivots": [int(p) for p in pivp], "rank": 7,
            "hitting_bad": int(hit["bad"]), "hitting_nonzero": int(hit["nonzero"]),
            "D_size": int(Dp.shape[0]),
            "D_equals_baseline_D_relabelled": True,
            "decimal80": {k: dstr(td_best[k], 80) for k in KEYS},
            "delta_R_phi_vs_baseline": dstr(td_best["R_phi"] - Decimal(baseline_dec80), 40),
            "verification_secs": round(time.time() - tp, 2),
        }
    else:
        chk("no_new_best_found_by_Rphi_search", True,
            {"overall_best_float": overall_val, "baseline_float": base,
             "best_decimal80": dstr(td_best["R_phi"], 80),
             "baseline_decimal80": baseline_dec80})

    out = {
        "phase": 78, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "04_order_search.py", "python": sys.version.split()[0],
        "baseline": {"order": base_order, "R_phi_float": base,
                     "R2_float": base_m["R2"], "R_J_float": base_m["R_J"],
                     "R_full_float": base_m["R_full"],
                     "R_phi_decimal80": baseline_dec80},
        "searches": {
            "active_prefix_length": PREFIX,
            "prefix_3cycles": {"n": len(cyc_rows),
                               "n_improving_Rphi": len(cyc_imp),
                               "best_R_phi": cyc_best["R_phi"],
                               "best_delta": cyc_best["R_phi"] - base,
                               "secs": round(t_cyc, 2)},
            "anneal_chains_R_phi": chains,
            "n_orders_evaluated_unique": len(cache),
            "sa_secs": round(t_sa, 2),
            "best_order_R_phi": [int(x) for x in overall_best],
            "best_R_phi_float": overall_val,
            "R2_greedy_transpositions": r2_greedy,
            "R2_greedy_secs": round(t_r2, 2),
        },
        "new_best_found": bool(new_best_exact),
        "best_R_phi_decimal80": dstr(td_best["R_phi"], 80),
        "best_decimal80": {k: dstr(td_best[k], 80) for k in KEYS},
        "candidate": cand,
        "secs": {"total": round(time.time() - t_all, 2)},
        "corridor": A.CORRIDOR,
        "no_overclaim": ("Order search is heuristic (fixed seeded chains + 440 "
                         "prefix 3-cycles + short R2 greedy); no global optimum over "
                         "S_21 is claimed. Any better order would be the same D7721 "
                         "code under a coordinate permutation (no new generator/D); "
                         "no all-n proof, no Theta claim."),
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
    }
    with open(os.path.join(OUT, "04_order_search.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("NEW BEST EXACT", new_best_exact, "best_order", overall_best)
    print("R_phi", dstr(td_best["R_phi"], 60))
    print("unique orders", len(cache), "checks", out["all_checks_ok"],
          out["n_checks"], "secs", round(time.time() - t_all, 2))
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
