#!/usr/bin/env python3
"""Phase 76 c7-e-w3: refinement of the new n21 D7633 order record found by 03.

03_order_search found the order
  order_new = [0,1,2,3,4,5,19,8,17,9,15,11,14,6,10,16,13,12,18,7,20]
on the SAME D=7633 code with R_phi Decimal80
  0.9594114929005699532261769820302845518244489518622456092255690806293326477308866
(delta -0.0012682388412340864 vs the previous .9606797317418040 record).

At order_new the trie becomes injective only at level 13 (positions 0..11 are
the active prefix; positions 13..20 plus some ties form a plateau), and a full
630-move one-move pass finds 0 improving moves (the new order is a strict
one-move local optimum).

This script runs a short second-stage prefix-aware SA from order_new (active
prefix positions 0..12) with 4 chains x 450 evaluations, verifies any improved
candidate exactly (rank 7, exhaustive hitting, own MITM D, Decimal-80 metrics),
and writes outputs/05_refine_order.json.  It does NOT overwrite 03.
"""
import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext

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
    with open(os.path.join(OUT, "03_order_search.json")) as fh:
        s03 = json.load(fh)
    start_order = [int(x) for x in s03["searches"]["best_order"]]
    start_dec = s03["best_R_phi_decimal80"]
    cache = {}

    def rphi(order):
        key = tuple(int(x) for x in order)
        v = cache.get(key)
        if v is None:
            v = float(L.trie_float(D, order=list(key))["R_phi"])
            cache[key] = v
        return v

    start_float = rphi(start_order)
    print("refine start float", start_float, "dec80", start_dec[:60], flush=True)

    # active prefix at order_new: trie nodes show first injective level 13
    PREFIX_ACTIVE = 13
    PLATEAU_START = 13

    def prefix_move(order, rng):
        o = list(order)
        typ = rng.random()
        if typ < 0.40:
            i, j = rng.choice(PREFIX_ACTIVE, size=2, replace=False)
            i, j = int(i), int(j)
            o[i], o[j] = o[j], o[i]
        elif typ < 0.62:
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

    starts = [start_order[:]]
    for ci in range(3):
        rng = np.random.default_rng(7650 + ci)
        st = start_order[:]
        for _ in range(2 + ci):
            i, j = rng.choice(PREFIX_ACTIVE, size=2, replace=False)
            st[int(i)], st[int(j)] = st[int(j)], st[int(i)]
        starts.append(st)

    chains = []
    overall_best = start_order[:]
    overall_val = start_float
    for ci in range(len(starts)):
        rng = np.random.default_rng(7660 + ci)
        cur = starts[ci][:]
        cur_v = rphi(cur)
        best_o = cur[:]
        best_v = cur_v
        trace = [(0, cur_v)]
        n_steps = 450
        T0, T1 = 0.01, 1e-6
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
        print("chain", ci, "start", rphi(starts[ci]), "best", best_v,
              "elapsed", round(time.time() - t_all, 1), flush=True)

    improved = overall_val < start_float - 1e-12
    t0 = time.time()
    td_best = L.trie_decimal(D, order=overall_best, prec=80)
    t_dec = time.time() - t0
    chk("best_decimal80_float_consistent",
        abs(float(td_best["R_phi"]) - overall_val) < 1e-9,
        float(td_best["R_phi"]) - overall_val)
    cand = None
    if improved:
        tp = time.time()
        Kp = K[:, overall_best]
        Rp, pivp = L.rref_gf7(Kp)
        chk("improved_rank7", len(pivp) == 7, [int(p) for p in pivp])
        hit = H.scan_hitting(Kp, chunk=300000, collect=False)
        chk("improved_hitting_bad0", hit["bad"] == 0, int(hit["bad"]))
        chk("improved_hitting_nonzero_823542", hit["nonzero"] == 823542,
            int(hit["nonzero"]))
        Dp = L.mitm_D(Kp)
        chk("improved_D_size_7633", Dp.shape[0] == 7633, int(Dp.shape[0]))
        Drel = D[:, overall_best]
        chk("improved_D_equals_column_relabel",
            bool(np.array_equal(np.sort(L.row_keys_int(Dp)),
                                np.sort(L.row_keys_int(Drel)))))
        td_rel = L.trie_decimal(Drel, prec=80)
        chk("improved_D_relabel_decimal_matches_order_trie",
            abs(td_rel["R_phi"] - td_best["R_phi"]) < Decimal("1e-70"),
            dstr(td_rel["R_phi"] - td_best["R_phi"], 12))
        chk("improved_below_03_best_decimal",
            td_best["R_phi"] < Decimal(start_dec),
            dstr(td_best["R_phi"] - Decimal(start_dec), 40))
        chk("improved_positive_Rphi", td_best["R_phi"] > 0)
        cand = {
            "order": [int(x) for x in overall_best],
            "K_permuted_raw": Kp.tolist(), "K_RREF": Rp.tolist(),
            "pivots": [int(p) for p in pivp], "rank": 7,
            "hitting_bad": int(hit["bad"]), "hitting_nonzero": int(hit["nonzero"]),
            "D_size": int(Dp.shape[0]),
            "D_equals_baseline_D_relabelled": True,
            "decimal80": {k: dstr(td_best[k], 80) for k in METRIC_KEYS},
            "delta_R_phi_vs_03_best": dstr(td_best["R_phi"] -
                                           Decimal(start_dec), 40),
            "verification_secs": round(time.time() - tp, 2),
        }
    else:
        chk("no_further_improvement_found", True,
            {"overall_best": overall_val, "start": start_float})

    out = {
        "phase": 76, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "05_refine_order.py", "python": sys.version.split()[0],
        "start_order": start_order, "start_R_phi_decimal80": start_dec,
        "start_R_phi_float": start_float,
        "chains": chains,
        "n_orders_evaluated_unique": len(cache),
        "improved": bool(improved),
        "best_order": [int(x) for x in overall_best],
        "best_R_phi_float": overall_val,
        "best_R_phi_decimal80": dstr(td_best["R_phi"], 80),
        "best_decimal80": {k: dstr(td_best[k], 80) for k in METRIC_KEYS},
        "candidate": cand,
        "secs": {"decimal80": round(t_dec, 2), "total": round(time.time() - t_all, 2)},
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
        "no_overclaim": ("Refinement heuristic only; any improvement is the same "
                         "finite n21 D=7633 code under a coordinate permutation; "
                         "no new generator/D, no all-n proof, no Theta claim."),
    }
    with open(os.path.join(OUT, "05_refine_order.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("IMPROVED", improved, "best order", overall_best,
          "R_phi", dstr(td_best["R_phi"], 60))
    print("checks", out["all_checks_ok"], out["n_checks"],
          "secs", round(time.time() - t_all, 2))
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
