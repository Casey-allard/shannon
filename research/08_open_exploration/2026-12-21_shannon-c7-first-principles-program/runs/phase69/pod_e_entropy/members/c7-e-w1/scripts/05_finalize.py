#!/usr/bin/env python3
"""Phase 69 w1: finalize stopped search snapshots into results/summary JSON.

The two wave-1 processes (01a, 01b) were stopped at the parent's request after
47 and 46 completed chains at ~328 s each (budget 480 s).  Each process saves
its checkpoint at every chain end; this script converts those checkpoints into
the same results schema the in-run finish() would have written and produces a
combined summary.  Exact best metrics are recomputed with fast15 and phase65
n15eval.
"""
from __future__ import annotations
import json, sys, time
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15eval as E
import fast15 as F
import p67_validate_lib as V

OUT = HERE.parent / "outputs"
BASELINE_RPHI = 0.6874849560509868
BASELINE_DEC = Decimal("0.687484956050986319391373981148873460695794098531819743712886993026237")
K15_D563 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return o


def detailed_metrics(key_l, order):
    fe = F.FastEval()
    key = E.rref_key(key_l, 15, 5)
    rf = fe.eval_key(key, order=order, want_levels=True)
    Dn, wtn, wn = E.build_D_fast(np.asarray(key, dtype=np.int16), 15, (7, 8), return_weights=True)
    rn = E.stats_from_D(Dn, wtn, 15, order=order, weights=wn)
    D3, wt3 = F.build_D_rref(key, 15)
    metrics = ("D_size", "Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")
    return {
        "fast": rf,
        "ref_n15eval": {k: rn[k] for k in metrics},
        "D_equal_rref_vs_(7,8)": set(map(tuple, D3.tolist())) == set(map(tuple, Dn.tolist())),
        "bad_brute": int(E.bad_count([list(r) for r in key])),
        "rank": int(E.rank_mod7([list(r) for r in key])),
        "max_abs_diff_fast_vs_ref": max(abs(rf[k] - rn[k]) for k in metrics),
    }


def main():
    t0 = time.time()
    prefixes = ["01a", "01b"]
    all_counts = defaultdict(float)
    all_moves = defaultdict(lambda: {"attempts": 0, "feasible": 0, "accepted": 0,
                                     "eval": 0, "best": None})
    combined_chains = []
    combined_history = []
    combined_archive = []
    per_run = {}
    best_overall = None
    wall_total = 0.0
    actual_wall = 0.0
    for pref in prefixes:
        c = json.loads((OUT / f"{pref}_checkpoint.json").read_text())
        counts = {k: float(v) for k, v in c["counts"].items()}
        counts["below_baseline_evals"] = float(c["counts"].get("below_baseline_evals", 0.0))
        best = c["best"]
        det = detailed_metrics(best["key"], [int(x) for x in best["order"]])
        chains = c["chain_log"]
        wall = float(c["cum_wall_s"])
        d = Decimal(str(det["fast"]["R_phi"])) if False else None
        improved = bool(best["R_phi"] < BASELINE_RPHI - 1e-9)
        res = {
            "phase": 69, "worker": "c7-pod-e/p69-w1", "prefix": pref,
            "task": "n15 rank5 deep multi-start anneal/evolution from D563 baseline",
            "status": "stopped at parent request after completed chains; snapshot finalized from checkpoint",
            "baseline_R_phi": BASELINE_RPHI,
            "baseline_R_phi_exact_decimal": str(BASELINE_DEC),
            "best": best, "best_detailed": det,
            "improved_vs_baseline": improved,
            "improvement": BASELINE_RPHI - best["R_phi"],
            "below_baseline_evals": int(counts["below_baseline_evals"]),
            "counts": counts,
            "move_stats": c["move_stats"],
            "archive_top30": c["archive"][:30],
            "archive_size": len(c["archive"]),
            "parent_pool_size": len(c["parents"]),
            "chain_log": chains,
            "best_history": c["best_history"],
            "restart_index": c["restart_index"],
            "wall_s": wall,
            "evals_per_s": counts.get("evals", 0) / max(wall, 1e-9),
            "seed": c.get("rng_state", {}).get("state", {}).get("state") and None,
            "conclusion": ("NO improvement below baseline " + str(BASELINE_RPHI) +
                           " (stochastic search only; not a global proof)"),
        }
        res["seed"] = 69001 if pref == "01a" else 69002
        (OUT / f"{pref}_deep_search_results.json").write_text(json.dumps(clean(res), indent=1))
        # merge
        wall_total += wall
        actual_wall = max(actual_wall, wall)
        for k, v in counts.items():
            all_counts[k] += v
        for name, ms in c["move_stats"].items():
            tgt = all_moves[name]
            for kk in ("attempts", "feasible", "accepted", "eval"):
                tgt[kk] += int(ms.get(kk, 0))
            if "below_baseline" in ms:
                tgt["below_baseline"] = tgt.get("below_baseline", 0) + int(ms["below_baseline"])
            b = ms.get("best")
            if b is not None and (tgt["best"] is None or b < tgt["best"]):
                tgt["best"] = b
        for cl in chains:
            cl2 = dict(cl); cl2["run"] = pref
            combined_chains.append(cl2)
        for h in c["best_history"]:
            h2 = dict(h); h2["run"] = pref
            combined_history.append(h2)
        for i, a in enumerate(c["archive"]):
            a2 = dict(a); a2["run"] = pref; a2["archive_rank"] = i
            combined_archive.append(a2)
        per_run[pref] = {
            "seed": res["seed"], "wall_s": wall,
            "completed_chains": len(chains), "evals": int(counts.get("evals", 0)),
            "proposals": int(counts.get("proposals", 0)),
            "accepted": int(counts.get("accepted", 0)),
            "best_R_phi": best["R_phi"], "best_D": best["D"],
            "best_tag": best["tag"], "best_key": best["key"],
            "best_order": best["order"],
            "below_baseline_evals": int(counts["below_baseline_evals"]),
            "repairs_attempted": int(counts.get("repairs_attempted", 0)),
            "repairs_succeeded": int(counts.get("repairs_succeeded", 0)),
            "repair_steps": int(counts.get("repair_steps", 0)),
            "order_polish_evals": int(counts.get("order_polish_evals", 0)),
        }
        if best_overall is None or best["R_phi"] < best_overall["R_phi"]:
            best_overall = dict(best); best_overall["run"] = pref
    combined_archive.sort(key=lambda e: e["R_phi"])
    # exact decimal of stored best plateau key and canonical baseline key
    tb = time.time()
    key_stored = E.rref_key(best_overall["key"], 15, 5)
    d_stored = V.decimal_stats(key_stored, [int(x) for x in best_overall["order"]], 60)
    key_base = E.rref_key(K15_D563, 15, 5)
    d_base = V.decimal_stats(key_base, list(range(15)), 60)
    # baseline canonical metrics via fast15/n15eval are in 00_verify_baseline.json
    exact = {
        "stored_best_key": [list(r) for r in key_stored],
        "stored_best_order": [int(x) for x in best_overall["order"]],
        "stored_best_R_phi_fast": best_overall["R_phi"],
        "stored_best_decimal_R_phi": str(d_stored["R_phi"]),
        "baseline_canonical_rows": K15_D563,
        "baseline_decimal_R_phi": str(d_base["R_phi"]),
        "stored_minus_baseline_decimal": str(d_stored["R_phi"] - d_base["R_phi"]),
        "stored_below_baseline_decimal": bool(d_stored["R_phi"] < d_base["R_phi"]),
        "meaningful_improvement": bool(d_stored["R_phi"] < d_base["R_phi"] - Decimal("1e-12")),
        "stored_key_equals_baseline_key": bool(key_stored == key_base),
        "note": ("stored best is the first feasible single-entry polish neighbor "
                 "(a phase67-style plateau key) equal to the baseline R_phi to "
                 "float noise; canonical brief record rows remain the reported record"),
        "wall_s": time.time() - tb,
    }
    summary = {
        "phase": 69, "worker": "c7-pod-e/p69-w1",
        "task": "n15 rank5 deep multi-start anneal/evolution from D563 baseline .6874849560509868",
        "status": "stopped at parent request; 2 concurrent runs finalized from chain-end checkpoints",
        "baseline_confirmation": json.loads((OUT / "00_verify_baseline.json").read_text()),
        "baseline_R_phi_float": BASELINE_RPHI,
        "baseline_R_phi_exact_decimal": str(BASELINE_DEC),
        "baseline_rows": K15_D563,
        "best_found": {
            "R_phi": best_overall["R_phi"], "D": best_overall["D"],
            "run": best_overall.get("run"), "tag": best_overall.get("tag"),
            "key": best_overall["key"], "order": best_overall["order"],
            "improved_below_baseline": False,
        },
        "exact_comparison": exact,
        "per_run": per_run,
        "combined_counts": {
            "runs": 2,
            "completed_chains": len(combined_chains),
            "sum_wall_s_two_processes": wall_total,
            "max_process_wall_s": actual_wall,
            "evals": int(all_counts.get("evals", 0)),
            "proposals": int(all_counts.get("proposals", 0)),
            "accepted": int(all_counts.get("accepted", 0)),
            "infeasible": int(all_counts.get("infeasible", 0)),
            "polish_evals": int(all_counts.get("polish_evals", 0)),
            "order_polish_evals": int(all_counts.get("order_polish_evals", 0)),
            "repairs_attempted": int(all_counts.get("repairs_attempted", 0)),
            "repairs_succeeded": int(all_counts.get("repairs_succeeded", 0)),
            "repairs_failed": int(all_counts.get("repair_failed", 0)),
            "repair_steps": int(all_counts.get("repair_steps", 0)),
            "below_baseline_evals": int(all_counts.get("below_baseline_evals", 0)),
        },
        "combined_move_stats": dict(all_moves),
        "best_history": sorted(combined_history, key=lambda h: h.get("t_wall", 0)),
        "archive_top20_distinct_value": combined_archive[:20],
        "conclusion": ("No candidate with R_phi below the n15 D563 baseline "
                       "0.6874849560509868 (exact Decimal ...631939...) and no "
                       "R_phi <= 0 was found.  Stored best is a plateau key equal "
                       "to baseline within float roundoff; stochastic search only, "
                       "not a global optimality proof; corridor unchanged."),
        "wall_s_finalize": time.time() - t0,
    }
    (OUT / "summary.json").write_text(json.dumps(clean(summary), indent=1))
    (OUT / "final_best.json").write_text(json.dumps(clean({
        "record": "n15 D563 baseline (unchanged)",
        "rows": K15_D563, "order": list(range(15)),
        "rank": 5, "bad": "0/16806", "D": 563,
        "R_phi_float_brief": BASELINE_RPHI,
        "R_phi_exact_decimal": str(d_base["R_phi"]),
        "R2": float(json.loads((OUT / "00_verify_baseline.json").read_text())["n15eval_ref"]["R2"]),
        "exact_comparison_stored_best": exact,
    }), indent=1))
    print("finalized. chains", len(combined_chains), "evals", int(all_counts.get("evals", 0)),
          "proposals", int(all_counts.get("proposals", 0)))
    print("best stored", best_overall["R_phi"], "D", best_overall["D"], "tag", best_overall["tag"])
    print("stored decimal", str(d_stored["R_phi"]))
    print("baseline decimal", str(d_base["R_phi"]))
    print("stored-baseline", exact["stored_minus_baseline_decimal"],
          "meaningful_improvement", exact["meaningful_improvement"])
    print("wall_s", time.time() - t0)


if __name__ == "__main__":
    main()
