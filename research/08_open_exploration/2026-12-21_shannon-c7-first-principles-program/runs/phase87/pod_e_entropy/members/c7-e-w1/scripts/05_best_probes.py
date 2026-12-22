#!/usr/bin/env python3
"""Phase 87 w1: quick exhaustive local-neighborhood probes around the new
n9 best found by csA (D41 R_phi .4270261299565181565...), plus exact order
DP.  Establishes no single-column/single-entry/shear/swap improvement and
that identity is the exact global order optimum for this D."""
from __future__ import annotations
import importlib.util
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib87 as L
import fast9 as F

getcontext().prec = 300
OUT = HERE.parent / "outputs"


def load(name):
    with open(OUT / name) as f:
        return json.load(f)


def main():
    t0 = time.time()
    s = load("04_summary.json")
    K = s["new_best"]["K"]
    best_dec = Decimal(s["new_best"]["decimal200_R_phi"])
    ev = L.Eval87()
    hm = ev.hm; trans = L.transpose_masks(hm); ALL = hm.ALL
    base = ev.eval_K(K)[0]
    base_f = base["R_phi"]
    assert base["D"] == 41
    cm = L.col_masks(hm, K)
    below = []
    per_col = {}
    for j in range(9):
        u = 0
        for k in range(9):
            if k != j:
                u |= cm[k]
        U = ALL ^ u
        allowed = L.allowed_bits(trans, U)
        vs = L.bits_to_list(allowed)
        bestj = None; evals = 0; bad_rank = 0
        for v in vs:
            K2 = [row[:] for row in K]
            for i in range(3):
                K2[i][j] = (v // (7 ** i)) % 7
            rec, info = ev.eval_K(K2, check_hit=False)
            if rec is None:
                bad_rank += 1
                continue
            evals += 1
            if bestj is None or rec["R_phi"] < bestj["R_phi"]:
                bestj = rec
            if rec["R_phi"] < base_f - 1e-12:
                below.append(("colrepl", j, v, rec["K"]))
        per_col[str(j)] = {"mark_covering_vectors": len(vs),
                           "feasible": evals, "rank_fail": bad_rank,
                           "best_float": bestj["R_phi"] if bestj else None,
                           "best_D": bestj["D"] if bestj else None}
    edits = {"tested": 0, "feasible": 0}
    for i in range(3):
        for j in range(9):
            for d in range(1, 7):
                K2 = [row[:] for row in K]
                K2[i][j] = (K2[i][j] + d) % 7
                edits["tested"] += 1
                rec, info = ev.eval_K(K2)
                if rec is not None:
                    edits["feasible"] += 1
                    if rec["R_phi"] < base_f - 1e-12:
                        below.append(("entry", i, j, d, rec["K"]))
    shears = {"tested": 0, "feasible": 0}
    for j in range(9):
        for k in range(9):
            if j == k:
                continue
            for a in range(1, 7):
                K2 = [row[:] for row in K]
                for i in range(3):
                    K2[i][j] = (K2[i][j] + a * K2[i][k]) % 7
                shears["tested"] += 1
                rec, info = ev.eval_K(K2)
                if rec is not None:
                    shears["feasible"] += 1
                    if rec["R_phi"] < base_f - 1e-12:
                        below.append(("shear", j, k, a, rec["K"]))
    swaps = {"tested": 0, "feasible": 0}
    for a in range(9):
        for b in range(a + 1, 9):
            K2 = [row[:] for row in K]
            for i in range(3):
                K2[i][a], K2[i][b] = K2[i][b], K2[i][a]
            swaps["tested"] += 1
            rec, info = ev.eval_K(K2)
            if rec is not None:
                swaps["feasible"] += 1
                if rec["R_phi"] < base_f - 1e-12:
                    below.append(("swap", a, b, rec["K"]))
    # exact order DP
    spec = importlib.util.spec_from_file_location("odp", HERE / "02c_order_dp.py")
    odp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(odp)
    order = odp.order_dp(K, prec=80)
    # exact decimal audit of top distinct candidates
    checks = []
    for rec in sorted(ev.cache.values(), key=lambda r: r["R_phi"])[:200]:
        if rec is None:
            continue
        if len(checks) >= 20:
            break
        b = (int(rec["D"]), round(rec["R_phi"], 12))
        if any(c["bucket"] == b for c in checks):
            continue
        ds = L.decimal_stats(rec["K"], prec=160)
        delta = ds["R_phi"] - best_dec
        checks.append({"bucket": b, "D": rec["D"], "float": rec["R_phi"],
                       "decimal_R_phi": L.dec_to_str(ds["R_phi"]),
                       "delta_vs_new_best": L.dec_to_str(delta),
                       "strictly_better_than_new_best": bool(delta < Decimal("-1e-60")),
                       "K": [[int(x) for x in r] for r in rec["K"]]})
    out = {
        "phase": 87, "worker": "c7-pod-e/p87-w1", "kind": "best_local_probes",
        "K_new_best": K, "D": 41, "best_float": base_f, "best_decimal": str(best_dec),
        "single_column_replacements": per_col,
        "single_entry_edits": edits,
        "column_shears": shears,
        "coordinate_swaps": swaps,
        "float_below_new_best_count": len(below),
        "decimal_checks": checks,
        "any_strictly_better_than_new_best": bool(
            below or any(c["strictly_better_than_new_best"] for c in checks)),
        "order_dp": order,
        "seconds": round(time.time() - t0, 2),
    }
    (OUT / "05_best_probes.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in (
        "D", "best_float", "single_entry_edits", "column_shears",
        "coordinate_swaps", "float_below_new_best_count",
        "any_strictly_better_than_new_best", "seconds")}, indent=1), flush=True)
    print("order_dp identity optimal:", order["order_opt_strictly_better_than_identity"],
          "min", order["decimal_dp_min_R_phi"][:66], flush=True)


if __name__ == '__main__':
    main()
