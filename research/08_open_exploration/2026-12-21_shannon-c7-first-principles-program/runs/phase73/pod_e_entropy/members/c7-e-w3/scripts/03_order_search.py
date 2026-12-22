#!/usr/bin/env python3
"""Phase 73 c7-e-w3: order/coordinate-permutation search on n21 D7317.

The Phase73 brief explicitly lists order SA/hillclimb and column swaps as
moves.  Coordinate permutation is a symmetry of the ambient graph C7^n (and
preserves rank, row weight, hitting and |D|), but it is NOT a symmetry of the
natural-order trie value R_phi.  For K' = K[:, order], D' = D[:, order] and
  R_phi(trie on D' at natural order) == R_phi(trie on D at `order`).
So an improving order is a concrete improved witness with the same |D|.

This script:
  1. evaluates natural order and the best adjacent swap;
  2. adjacent-swap steepest descent from natural order;
  3. wide hillclimb (all transpositions + all single-element insertions);
  4. 3 seeded random starts with adjacent + wide descent;
  5. exact Decimal-80 verification of the best order (and of the (4,5) swap),
     including R_phi/R2/R_J/R_full/HminusL/Ea/target/Z/C_full;
  6. constructs the coordinate-permuted canonical RREF K', verifies rank 7,
     pivots, hitting 0/823542 directly, and D' by direct MITM.
Writes outputs/03_order_search.json.  w3 reports this as an order-move
candidate, not as a new generator/D; independent audit still required.
"""
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import baseline as B  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402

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
    getcontext().prec = 80
    n = 21
    K = B.K21_D7317
    r = K.shape[0]
    D, wt = L.mitm_D(K, return_weights=True)
    tf = L.trie_float(D)
    base = float(tf["R_phi"])
    td_base = L.trie_decimal(D, prec=80)
    cache = {}

    def rphi(order):
        key = tuple(int(x) for x in order)
        v = cache.get(key)
        if v is None:
            v = float(L.trie_float(D, order=list(key))["R_phi"])
            cache[key] = v
        return v

    def best_improvement(order, neighbors, tol=1e-11):
        cur = rphi(order)
        best = None
        for nb in neighbors(order):
            v = rphi(nb)
            if v < (best[0] if best else cur - tol):
                best = (v, nb)
        return best

    def adjacent_neighbors(order):
        for i in range(n - 1):
            o = list(order)
            o[i], o[i + 1] = o[i + 1], o[i]
            yield o

    def wide_neighbors(order):
        o0 = list(order)
        for i in range(n - 1):
            for j in range(i + 1, n):
                o = list(o0)
                o[i], o[j] = o[j], o[i]
                yield o
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                o = list(o0)
                x = o.pop(i)
                o.insert(j, x)
                if o != o0:
                    yield o

    def descend(order, neighbor_fn, max_steps=100, tol=1e-11):
        order = list(order)
        trace = [{"order": order, "R_phi": rphi(order)}]
        steps = 0
        while steps < max_steps:
            bi = best_improvement(order, neighbor_fn, tol=tol)
            if bi is None:
                break
            order = bi[1]
            steps += 1
            trace.append({"order": list(order), "R_phi": bi[0]})
        return order, trace

    t0 = time.time()
    natural = list(range(n))
    adj_order, adj_trace = descend(natural, adjacent_neighbors)
    t_adj = time.time() - t0
    wide_order, wide_trace = descend(adj_order, wide_neighbors)
    t_wide = time.time() - t0 - t_adj
    best_order = list(wide_order)
    best_val = rphi(best_order)
    print("natural", base, "adj->", rphi(adj_order), "wide->", best_val,
          f"adj {t_adj:.1f}s wide {t_wide:.1f}s", flush=True)

    # seeded random starts
    starts = []
    for seed in [7301, 7302, 7303]:
        rng = np.random.default_rng(seed)
        start = rng.permutation(n).tolist()
        oa, ta = descend(start, adjacent_neighbors)
        ow, tw = descend(oa, wide_neighbors)
        rec = {"seed": seed, "start_R_phi": rphi(start),
               "after_adjacent": rphi(oa), "after_wide": rphi(ow),
               "order_after_wide": ow, "adj_steps": len(ta) - 1,
               "wide_steps": len(tw) - 1}
        starts.append(rec)
        if rphi(ow) < best_val - 1e-11:
            best_val = rphi(ow)
            best_order = list(ow)
        print("random start", seed, rec["start_R_phi"], "->", rec["after_wide"],
              flush=True)
    t_rand = time.time() - t0 - t_adj - t_wide

    # exact Decimal-80 for interesting orders
    swap45 = natural.copy()
    swap45[4], swap45[5] = swap45[5], swap45[4]
    swap12 = natural.copy()
    swap12[1], swap12[2] = swap12[2], swap12[1]
    exact = {}
    for name, order in [("baseline_natural", natural), ("adjacent_swap_1_2", swap12),
                        ("adjacent_swap_4_5", swap45), ("best_order", best_order)]:
        td = L.trie_decimal(D, order=order, prec=80)
        exact[name] = {
            "order": [int(x) for x in order],
            "float_R_phi": rphi(order),
            "decimal80": {k: dstr(td[k], 80) for k in METRIC_KEYS},
            "delta_R_phi_vs_baseline": dstr(td["R_phi"] - td_base["R_phi"], 30),
            "delta_R2_vs_baseline": dstr(td["R2"] - td_base["R2"], 30),
            "delta_RJ_vs_baseline": dstr(td["R_J"] - td_base["R_J"], 30),
            "delta_Rfull_vs_baseline": dstr(td["R_full"] - td_base["R_full"], 30),
        }
        chk(f"order_decimal80_float_consistency_{name}",
            abs(float(td["R_phi"]) - rphi(order)) < 1e-9,
            {"decimal_float": float(td["R_phi"]), "float": rphi(order)})
    best_dec = L.trie_decimal(D, order=best_order, prec=80)
    best_R_phi_dec = best_dec["R_phi"]
    chk("best_order_strictly_below_brief_record",
        best_R_phi_dec < Decimal("0.9694505041325705"),
        {"best_R_phi": dstr(best_R_phi_dec, 80),
         "brief_lo": "0.9694505041325705"})
    chk("best_order_strictly_below_natural",
        best_R_phi_dec < td_base["R_phi"],
        {"delta": dstr(best_R_phi_dec - td_base["R_phi"], 30)})

    # coordinate-permuted code verification
    Kp = K[:, best_order]
    Rp, pivp = L.rref_gf7(Kp)
    chk("permuted_code_rank_7", len(pivp) == 7, len(pivp))
    # Raw K[:, best_order] need not be in canonical RREF; its RREF Rp is.
    _Rp2, _pivp2 = L.rref_gf7(Rp)
    chk("permuted_code_RREF_is_canonical",
        bool(np.array_equal(_Rp2, Rp)) and [int(p) for p in _pivp2] == [int(p) for p in pivp],
        {"pivots": [int(p) for p in pivp]})
    chk("permuted_code_pivots",
        len(pivp) == 7, [int(p) for p in pivp])
    # hitting direct brute on Kp
    t_v0 = time.time()
    t_h0 = time.time()
    hitp = H.scan_hitting(Kp, chunk=300000, collect=False)
    t_h = time.time() - t_h0
    chk("permuted_code_hitting_bad0", hitp["bad"] == 0, hitp["bad"])
    chk("permuted_code_hitting_nonzero", hitp["nonzero"] == 823542, hitp["nonzero"])
    # D' by direct MITM equals D[:, best_order] set
    t_d0 = time.time()
    Dp = L.mitm_D(Kp)
    t_d = time.time() - t_d0
    Drelabel = D[:, best_order]
    chk("permuted_code_D_size_7317", Dp.shape[0] == 7317, int(Dp.shape[0]))
    # compare sets via sorted base-3 row keys
    ka = np.sort(L.row_keys_int(Dp))
    kb = np.sort(L.row_keys_int(Drelabel))
    chk("permuted_code_D_equals_column_relabel", bool(np.array_equal(ka, kb)))
    # decimal on relabelled D at natural order must equal trie(D, order)
    td_rel = L.trie_decimal(Drelabel, prec=80)
    chk("permuted_code_D_decimal80_matches_order_trie",
        abs(td_rel["R_phi"] - best_dec["R_phi"]) < Decimal("1e-70"),
        dstr(td_rel["R_phi"] - best_dec["R_phi"], 12))
    t_v = time.time() - t_v0

    # trace of best order
    best_trace = wide_trace if rphi(wide_order) <= min(rphi(s["order_after_wide"])
                                                          for s in starts) + 1e-11 else None
    out = {
        "phase": 73, "member": "c7-e-w3", "script": "03_order_search.py",
        "python": sys.version.split()[0],
        "baseline": {
            "R_phi_full_decimal80": dstr(td_base["R_phi"], 80),
            "R_phi_float": base,
            "R2_decimal80": dstr(td_base["R2"], 80),
            "R_J_decimal80": dstr(td_base["R_J"], 80),
            "R_full_decimal80": dstr(td_base["R_full"], 80),
        },
        "exact_by_order": exact,
        "hillclimb": {
            "natural_order": natural,
            "adjacent_descent_Tf": t_adj,
            "adjacent_descent_steps": len(adj_trace) - 1,
            "adjacent_descent_trace": adj_trace,
            "wide_descent_Tf": t_wide,
            "wide_descent_steps": len(wide_trace) - 1,
            "wide_descent_trace": wide_trace,
            "random_starts": starts,
            "random_starts_Tf": t_rand,
            "n_orders_evaluated_unique": len(cache),
            "best_order": [int(x) for x in best_order],
            "best_R_phi_float": best_val,
            "best_R_phi_decimal80": dstr(best_R_phi_dec, 80),
            "best_decimal80": {k: dstr(best_dec[k], 80) for k in METRIC_KEYS},
        },
        "permuted_code_candidate": {
            "description": ("canonical RREF of K[:, best_order]; coordinate "
                            "permutation of baseline, same D size 7317, hitting "
                            "verified directly; natural-order R_phi equals baseline "
                            "trie at best_order."),
            "order": [int(x) for x in best_order],
            "K_permuted_raw": Kp.tolist(),
            "K_permuted_RREF": Rp.tolist(),
            "RREF_equals_raw_permuted": bool(np.array_equal(Rp, Kp)),
            "rank": int(len(pivp)),
            "pivots": [int(p) for p in pivp],
            "hitting_bad": int(hitp["bad"]),
            "hitting_nonzero": int(hitp["nonzero"]),
            "D_size": int(Dp.shape[0]),
            "D_equals_column_relabel": True,
            "R_phi_decimal80": dstr(td_rel["R_phi"], 80),
            "R2_decimal80": dstr(td_rel["R2"], 80),
            "R_J_decimal80": dstr(td_rel["R_J"], 80),
            "R_full_decimal80": dstr(td_rel["R_full"], 80),
        },
        "secs": {"adjacent": t_adj, "wide": t_wide, "random": t_rand,
                 "permuted_verify": t_v, "total": time.time() - t_all},
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS),
        "checks": CHECKS,
        "no_overclaim": ("Coordinate permutation preserves rank/hitting/|D| but "
                         "changes the natural-order trie value.  w3 reports this as "
                         "an order-move improvement candidate for w1/w2/w5 audit; no "
                         "new generator/D is claimed and no all-n or Theta claim is made."),
    }
    with open(os.path.join(OUT, "03_order_search.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("BEST ORDER", best_order, "R_phi", dstr(best_R_phi_dec, 60))
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", round(time.time() - t_all, 2))
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
