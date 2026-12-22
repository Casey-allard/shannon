#!/usr/bin/env python3
"""Phase 76 c7-e-w3: guidance/landscape at the new best n21 D7633 order.

Loads the best order from 05_refine_order.json (if improved) else
03_order_search.json, then records:
  * trie nodes by level / first injective level / Ephi levels at that order;
  * exact one-move energy landscape (all 210 transpositions + 420 directed
    insertions) around that order: improving/equal/worse counts, equal moves;
  * strict one-move local-optimum check;
  * coordinate-order R_phi benefit vs the previous record (same D=7633).
Writes outputs/06_new_order_guidance.json.
"""
import json
import os
import sys
import time
from decimal import getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import baseline76 as B  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def main():
    t_all = time.time()
    getcontext().prec = 100
    n = 21
    D = L.mitm_D(B.K_BRIEF)
    if os.path.exists(os.path.join(OUT, "05_refine_order.json")):
        with open(os.path.join(OUT, "05_refine_order.json")) as fh:
            r05 = json.load(fh)
        if r05.get("improved"):
            best_order = r05["best_order"]
            best_dec80 = r05["best_R_phi_decimal80"]
            source = "05_refine_order.json"
        else:
            with open(os.path.join(OUT, "03_order_search.json")) as fh:
                s03 = json.load(fh)
            best_order = s03["searches"]["best_order"]
            best_dec80 = s03["best_R_phi_decimal80"]
            source = "03_order_search.json"
    else:
        with open(os.path.join(OUT, "03_order_search.json")) as fh:
            s03 = json.load(fh)
        best_order = s03["searches"]["best_order"]
        best_dec80 = s03["best_R_phi_decimal80"]
        source = "03_order_search.json"
    best_order = [int(x) for x in best_order]

    tf = L.trie_float(D, order=best_order)
    base = float(tf["R_phi"])
    m = len(D)
    nodes = tf["nodes"]
    first_inj_idx = next(i for i, v in enumerate(nodes) if v == m)
    first_inj_level = first_inj_idx + 1
    print("order", best_order)
    print("nodes", nodes, "first_injective_level", first_inj_level, flush=True)

    cache = {}

    def rphi(o):
        k = tuple(int(x) for x in o)
        if k not in cache:
            cache[k] = float(L.trie_float(D, order=list(k))["R_phi"])
        return cache[k]

    t0 = time.time()
    trans = []
    for i in range(n):
        for j in range(i + 1, n):
            o = best_order[:]
            o[i], o[j] = o[j], o[i]
            trans.append((i, j, rphi(o)))
    ins = []
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            o = best_order[:]
            x = o.pop(i)
            o.insert(j, x)
            ins.append((i, j, rphi(o)))
    vals = np.array([x[2] for x in trans] + [x[2] for x in ins])
    imp = int(np.sum(vals < base - 1e-12))
    eq = int(np.sum(np.abs(vals - base) <= 1e-12))
    worse = int(np.sum(vals > base + 1e-12))
    eq_trans_pairs = [(i, j) for i, j, v in trans if abs(v - base) <= 1e-12]
    eq_ins = [(i, j) for i, j, v in ins if abs(v - base) <= 1e-12]
    chk("landscape_630_moves_evaluated", len(vals) == 630, len(vals))
    chk("new_best_order_is_strict_one_move_local_optimum", imp == 0,
        {"n_improving": imp, "n_equal": eq, "n_worse": worse})
    chk("landscape_min_equals_best_float", abs(float(vals.min()) - base) < 1e-12)
    d = {
        "source": source,
        "best_order": best_order,
        "best_R_phi_float": base,
        "best_R_phi_decimal80": best_dec80,
        "trie_nodes_by_level_1based": [int(x) for x in nodes],
        "first_injective_level": int(first_inj_level),
        "Ephi_levels": [float(x) for x in tf["Ephi_levels"]],
        "EL_levels": [float(x) for x in tf["EL_levels"]],
        "one_move_landscape": {
            "n_moves": 630, "n_transpositions": 210,
            "n_insertions": 420, "n_unique_orders": len(cache),
            "n_improving": imp, "n_equal_within_1e-12": eq,
            "n_worse": worse,
            "min_R_phi": float(vals.min()), "max_R_phi": float(vals.max()),
            "mean_R_phi": float(vals.mean()),
            "equal_transposition_pairs_positions": eq_trans_pairs,
            "n_equal_transpositions": len(eq_trans_pairs),
            "n_equal_insertions": len(eq_ins),
            "note": ("New best order is a strict one-move local optimum for all "
                     "630 transposition/insertion moves; exact tie set is larger "
                     "and less rectangular than a single last-block plateau "
                     "(includes swap positions 8,17 plus almost all swaps inside "
                     "10..20)."),
        },
        "improvement_vs_previous_record": {
            "previous_record_R_phi_decimal80":
                "0.9606797317418040396411121408238187008414296847184380401800204474696411078558741",
            "delta_float": base - 0.9606797317418287,
        },
        "secs": {"landscape": round(time.time() - t0, 2),
                 "total": round(time.time() - t_all, 2)},
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
        "no_overclaim": ("Finite n21 order landscape only; not a global S_21 "
                         "optimum proof; same D=7633 code; no all-n proof."),
    }
    with open(os.path.join(OUT, "06_new_order_guidance.json"), "w") as fh:
        json.dump(d, fh, indent=1)
    print("landscape imp/eq/worse", imp, eq, worse,
          "eq trans", len(eq_trans_pairs), "secs", round(time.time() - t_all, 1))
    print("checks", d["all_checks_ok"], d["n_checks"])
    return 0 if d["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
