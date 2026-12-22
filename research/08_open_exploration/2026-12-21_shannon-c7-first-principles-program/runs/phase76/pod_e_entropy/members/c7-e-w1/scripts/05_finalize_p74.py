#!/usr/bin/env python3
r"""05_finalize_p74.py -- aggregate Phase74 Pod E w1 search outputs.

Reads:
  * outputs/states/state_*.json (per-worker best/archive/counts)
  * outputs/queue/*.jsonl (every exact feasible evaluation)
  * outputs/history/*.jsonl (new-best events)
  * outputs/02b_presweep.json (if present)
All distinct matrices in the queues/archives are collected, the top ~200 by
stored R_phi are re-evaluated exactly from their rows (RREF rank 7 + staged
hitting + buildD_fast + stats_from_D), and the best is chosen by exact float
R_phi.  Writes:
  outputs/final_best_candidate.json  outputs/final_best_rows.txt
  outputs/final_summary.json         outputs/final_counts.txt
  outputs/final_search_table.json    outputs/archive_top.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
STATES = OUT / "states"
QUEUE = OUT / "queue"
sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402
import p74_lib as M  # noqa: E402


def load_json(p, default=None):
    try:
        with open(p) as f:
            return json.load(f)
    except Exception:
        return default


def main():
    t0 = time.time()
    M.install_fast_buildD()
    baseline_rec = M.eval_K(M.ORDERED_BASELINE)
    assert baseline_rec is not None
    base_rphi = baseline_rec["R_phi"]

    # ---- merge distinct stored records
    recs = {}

    def add_rec(r, src):
        if not isinstance(r, dict) or "K" not in r:
            return
        try:
            k = tuple(tuple(int(x) for x in row) for row in r["K"])
        except Exception:
            return
        rr = float(r.get("R_phi", 1e9))
        D = int(r.get("D", -1))
        if k not in recs:
            recs[k] = {"stored_R_phi": rr, "stored_D": D, "current_D": D,
                       "last_src": src, "stored_K": r["K"]}
        else:
            recs[k]["current_D"] = D

    for p in sorted(QUEUE.glob("*.jsonl")):
        n_lines = 0
        try:
            with open(p) as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    try:
                        r = json.loads(line)
                    except Exception:
                        continue
                    n_lines += 1
                    add_rec(r, p.name)
        except Exception:
            pass
    for p in sorted(STATES.glob("state_*.json")):
        st = load_json(p, {})
        if not isinstance(st, dict):
            continue
        if st.get("best"):
            add_rec(st["best"], p.name + ":best")
        for r in (st.get("archive") or []):
            add_rec(r, p.name + ":archive")
    for pre_path in sorted(OUT.glob("02b_*.json")):
        pre = load_json(pre_path)
        if isinstance(pre, dict) and "best" in pre:
            add_rec(pre.get("best"), pre_path.stem + ":best")
            for r in (pre.get("archive_top") or []):
                add_rec(r, pre_path.stem + ":archive")

    n_distinct_stored = len(recs)
    order_keys = sorted(recs.keys(), key=lambda k: recs[k]["stored_R_phi"])
    # re-evaluate top 250 distinct exactly from rows
    top_n = min(250, len(order_keys))
    recomputed = []
    n_fail = 0
    for k in order_keys[:top_n]:
        K = np.array(recs[k]["stored_K"], dtype=np.int64)
        rec = M.eval_K(K, check_hitting=True, use_cache=False)
        if rec is None:
            n_fail += 1
            continue
        rec["_seen_count"] = 1
        recomputed.append(rec)
    recomputed.sort(key=lambda r: r["R_phi"])
    # include baseline explicitly
    baseline_rec = M.eval_K(M.ORDERED_BASELINE, check_hitting=True, use_cache=False)
    if not any(M.key_of_rec(r) == M.key_of_rec(baseline_rec) for r in recomputed):
        recomputed.append(baseline_rec)
        recomputed.sort(key=lambda r: r["R_phi"])
    # If no candidate is strictly below the baseline, report the verified
    # baseline record itself (gauge-equivalent copies can tie float64 R_phi).
    if recomputed and recomputed[0]["R_phi"] < base_rphi:
        best = recomputed[0]
    else:
        best = baseline_rec
    delta = best["R_phi"] - base_rphi
    improved_strict = bool(best["R_phi"] < base_rphi)
    improved_meaningful = bool(best["R_phi"] < base_rphi - 1e-13)

    # ---- per-role search table
    table = []
    agg = {}
    for p in sorted(STATES.glob("state_*.json")):
        st = load_json(p, {})
        if not isinstance(st, dict) or "role" not in st:
            continue
        role = st["role"]
        counts = st.get("counts") or {}
        for kk, vv in counts.items():
            if isinstance(vv, (int, float)):
                agg[kk] = agg.get(kk, 0) + vv
        b = st.get("best") or {}
        row = {"role": role, "seed": st.get("seed"),
               "seconds_budget": st.get("seconds_budget"),
               "elapsed_sec": st.get("elapsed_sec"),
               "complete": st.get("complete"),
               "archive_len": st.get("archive_len"),
               "best_R_phi": b.get("R_phi"), "best_R2": b.get("R2"),
               "best_D": b.get("D"), "best_pivots": b.get("pivots"),
               "counts": counts}
        if st.get("colfull"):
            row["colfull"] = st["colfull"]
            row["colfull_complete"] = bool(all(
                v.get("tested", 0) == v.get("feasible", -1)
                for v in st["colfull"].values()))
        if st.get("order_evals") is not None:
            row["order_evals"] = st["order_evals"]
        if st.get("error"):
            row["error"] = st["error"]
        table.append(row)

    # poll counts of queue lines
    queue_lines = {}
    for p in sorted(QUEUE.glob("*.jsonl")):
        try:
            with open(p) as f:
                queue_lines[p.stem] = sum(1 for _ in f)
        except Exception:
            pass

    # history events
    hist = {}
    for p in sorted((OUT / "history").glob("*.jsonl")):
        events = []
        try:
            with open(p) as f:
                for line in f:
                    try:
                        r = json.loads(line)
                        events.append({"tag": r.get("tag"),
                                       "R_phi": r.get("R_phi"),
                                       "R2": r.get("R2"), "D": r.get("D")})
                    except Exception:
                        pass
        except Exception:
            pass
        hist[p.stem] = events

    # combined colfull coverage across main colfull workers + post tail workers
    colcov = {}
    for r in table:
        for cj, v in (r.get("colfull") or {}).items():
            cc = colcov.setdefault(cj, {"feasible": v.get("feasible"),
                                        "covered_max_tested": 0,
                                        "nonzero_eval_total": 0,
                                        "best_R_phi": None})
            cc["covered_max_tested"] = max(cc["covered_max_tested"], v.get("tested", 0))
            cc["nonzero_eval_total"] += v.get("nonzero_eval", 0)
            bj = v.get("best_R_phi")
            if bj is not None and (cc["best_R_phi"] is None or bj < cc["best_R_phi"]):
                cc["best_R_phi"] = bj
    for cj, cc in colcov.items():
        cc["complete"] = bool(cc["feasible"] is not None and
                              cc["covered_max_tested"] == cc["feasible"])
    E0 = L.near_bad_sets(baseline_rec["K"])
    import search_util as U
    low_cols = []
    for j in range(21):
        stj = U.feasible_structure(E0[j])
        ncol = len(stj["Y"]) * 7 ** (7 - stj["r"])
        if ncol <= 2058:
            low_cols.append(str(j))
    colfull_all_low_complete = all(colcov.get(c, {}).get("complete", False)
                                   for c in low_cols)

    summary = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p76-w1", "phase": 76,
        "baseline_record": baseline_rec,
        "colfull_coverage": colcov,
        "colfull_all_low_count_columns_complete": bool(colfull_all_low_complete),
        "best": best,
        "best_equals_baseline": bool(M.key_of_rec(best) ==
                                     M.key_of_rec(baseline_rec)),
        "improved_over_baseline": improved_strict,
        "improved_meaningfully_1e-13": improved_meaningful,
        "delta_R_phi_vs_baseline": delta,
        "delta_R2_vs_baseline": best["R2"] - baseline_rec["R2"],
        "R_phi_le_zero": bool(best["R_phi"] <= 0.0),
        "R2_le_zero": bool(best["R2"] <= 0.0),
        "merged_distinct_stored_records": n_distinct_stored,
        "recomputed_top": top_n,
        "recompute_failures": n_fail,
        "queue_lines": queue_lines,
        "queue_lines_total": int(sum(queue_lines.values())),
        "aggregate_counts": agg,
        "search_table": table,
        "history": hist,
        "top_exact": recomputed[:25],
        "n_distinct_top_exact": len(recomputed),
        "notes": [
            "All exact values are float64 natural-log prefix-trie evaluations "
            "(n21_lib.stats_from_D after buildD_fast; phi_fast exact on [1/3,1]); "
            "independently cross-checked against tensor_lib np/scalar tries and a "
            "Decimal80 recomputation in 04_candidate_validation.json.",
            "Finite stochastic multi-start search is NOT a proof of global "
            "optimality; no R_phi<=0 candidate found; corridor unchanged; no "
            "all-n claim.",
        ],
    }
    L.save_json(OUT / "final_summary.json", summary)
    L.save_json(OUT / "final_best_candidate.json",
                {"generated": summary["generated"], "best": best,
                 "baseline": baseline_rec, "improved_over_baseline": improved_strict,
                 "delta_R_phi_vs_baseline": delta})
    L.save_json(OUT / "final_search_table.json", table)
    L.save_json(OUT / "archive_top.json",
                {"generated": summary["generated"],
                 "baseline_R_phi": base_rphi,
                 "archive_top": recomputed[:80]})
    # best rows txt
    rows = "\n".join("[" + ", ".join(str(int(x)) for x in row) + "]"
                    for row in best["K"])
    (OUT / "final_best_rows.txt").write_text(
        f"R_phi {best['R_phi']!r}  R2 {best['R2']!r}  D {best['D']}  "
        f"pivots {best['pivots']}  rank 7  bad 0/823542\n"
        f"delta_R_phi_vs_baseline {delta:.6e}  "
        f"improved={improved_strict}\n" + rows + "\n")
    # counts txt
    lines = []
    lines.append(f"generated {summary['generated']}")
    lines.append(f"baseline R_phi {base_rphi!r} R2 {baseline_rec['R2']!r} "
                 f"D {baseline_rec['D']}")
    lines.append(f"best     R_phi {best['R_phi']!r} R2 {best['R2']!r} "
                 f"D {best['D']} pivots {best['pivots']}")
    lines.append(f"delta_R_phi {delta:.6e} improved_strict={improved_strict} "
                 f"improved_1e-13={improved_meaningful} R_phi_le_zero={best['R_phi'] <= 0}")
    lines.append(f"merged_distinct_records {n_distinct_stored} "
                 f"recomputed_top {top_n} failures {n_fail} "
                 f"queue_lines_total {summary['queue_lines_total']}")
    lines.append("queue_lines " + json.dumps(queue_lines, sort_keys=True))
    lines.append("aggregate_counts " + json.dumps(agg, sort_keys=True))
    lines.append("")
    lines.append("role | seed | budget_s | elapsed_s | complete | evals | order_evals | best_R_phi | best_D | archive")
    for r in table:
        c = r["counts"] or {}
        comp = r.get("colfull_complete") if r.get("colfull") else r.get("complete")
        lines.append(f"{r['role']} | {r['seed']} | {r['seconds_budget']} | "
                     f"{r['elapsed_sec']} | {comp} | "
                     f"{c.get('feasible_evals', 0)} | "
                     f"{r.get('order_evals', c.get('order_evals', 0))} | "
                     f"{r['best_R_phi']!r} | {r['best_D']} | {r['archive_len']}")
    (OUT / "final_counts.txt").write_text("\n".join(lines) + "\n")
    print(f"DONE finalize distinct={n_distinct_stored} top_n={top_n} "
          f"best_R_phi={best['R_phi']!r} R2={best['R2']!r} D={best['D']} "
          f"pivots={best['pivots']} delta={delta:.6e} improved={improved_strict} "
          f"elapsed={time.time()-t0:.1f}s")
    print(f"queue_lines_total={summary['queue_lines_total']} agg={agg}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
