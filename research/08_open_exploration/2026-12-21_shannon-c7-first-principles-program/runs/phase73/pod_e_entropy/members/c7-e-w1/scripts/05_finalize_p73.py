#!/usr/bin/env python3
r"""05_finalize_p73.py -- aggregate Phase73 w1 outputs into concise final files.

NOTE (honesty): the 9 workers were launched at 01:11:27 and terminated by the
parent's "FINALIZE NOW" order at 01:11:43 (exit 143); each ran only 13-16 s of
its planned 300 s budget.  All counts below are PARTIAL, workers are NOT
complete, and no worker produced a new best (best stays the exact D7317
baseline 0.9694505041325705).  No global/R_phi<=0 claim is made.
"""
from __future__ import annotations

import glob
import json
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402
import search_util as U  # noqa: E402

BASE_RPHI = 0.9694505041325705
BASE_R2 = 0.6109684990837678
PEER_NEW_BEST = 0.9689125033620027


def main():
    baseline_ver = json.load(open(OUT / "01_baseline_verification.json"))
    states = {}
    archive_union = {}
    aggregate = {}
    for p in sorted(glob.glob(str(OUT / "states" / "state_*.json"))):
        name = Path(p).stem.replace("state_", "")
        st = json.load(open(p))
        states[name] = st
        for k, v in (st.get("counts") or {}).items():
            if isinstance(v, (int, float)):
                aggregate[k] = aggregate.get(k, 0) + v
        for r in st.get("archive") or []:
            key = tuple(tuple(int(x) for x in row) for row in r["K"])
            if key not in archive_union:
                archive_union[key] = {
                    "K": r["K"], "pivots": r.get("pivots"), "D": r["D"],
                    "R_phi": r["R_phi"], "R2": r["R2"], "R_J": r["R_J"],
                    "R_full": r["R_full"], "E_a": r["E_a"],
                    "target": r["target"], "C_full": r["C_full"], "Z": r["Z"],
                    "seen_in": [name],
                }
            elif name not in archive_union[key]["seen_in"]:
                archive_union[key]["seen_in"].append(name)

    arch_sorted = sorted(archive_union.values(), key=lambda r: r["R_phi"])
    role_summary = []
    for name in sorted(states):
        st = states[name]
        best = st.get("best") or {}
        row = {
            "role": name, "seed": st.get("seed"),
            "seconds_budget": st.get("seconds_budget"),
            "elapsed_sec": st.get("elapsed_sec"),
            "complete": bool(st.get("complete")),
            "terminated_by_parent_finalize": not bool(st.get("complete")),
            "best_R_phi": best.get("R_phi"), "best_D": best.get("D"),
            "best_pivots": best.get("pivots"),
            "archive_len": st.get("archive_len"),
            "counts": st.get("counts"),
        }
        if "sweep1" in st:
            row["sweep1"] = {k: v for k, v in st["sweep1"].items() if k != "best_K"}
        if "colfull" in st:
            row["colfull"] = st["colfull"]
        role_summary.append(row)

    best_rec = {
        "K": baseline_ver["baseline"]["K"], "rank": 7,
        "pivots": baseline_ver["baseline"]["pivots"],
        "hit_bad": 0, "nonzero_total": 823542,
        "D": baseline_ver["baseline"]["D"],
        "R_phi": baseline_ver["baseline"]["R_phi"],
        "R2": baseline_ver["baseline"]["R2"],
        "R_J": baseline_ver["baseline"]["R_J"],
        "R_full": baseline_ver["baseline"]["R_full"],
        "E_a": baseline_ver["baseline"]["E_a"],
        "target": baseline_ver["baseline"]["target"],
        "C_full": baseline_ver["baseline"]["C_full"],
        "Z": baseline_ver["baseline"]["Z"],
    }
    # Check whether any archived record beats the D7317 baseline.
    new_best = arch_sorted[0] if arch_sorted and arch_sorted[0]["R_phi"] < BASE_RPHI - 1e-11 else None
    if new_best is not None:
        rec = U.eval_R(np.array(new_best["K"], dtype=np.int64))
        best_rec = L.compact(rec)

    L.save_json(OUT / "final_best_candidate.json", {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "is_baseline_record": bool(new_best is None),
        "new_best_found": bool(new_best is not None),
        "best": best_rec,
    })
    L.save_json(OUT / "archive_top.json", {
        "n_distinct": len(arch_sorted),
        "note": "union of partial worker archives (13-16 s of search)",
        "records": arch_sorted[:120],
    })
    L.save_json(OUT / "final_search_table.json", {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "roles": role_summary, "aggregate_counts": aggregate,
    })

    val_path = OUT / "04_candidate_validation.json"
    validation = json.load(open(val_path)) if val_path.exists() else None

    summary = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p73-w1",
        "phase": 73,
        "status": "interrupted_by_parent_finalize_now",
        "baseline": {
            "name": "n21_D7317 (Phase72 late w1 witness)",
            "K": baseline_ver["baseline"]["K"],
            "rank": 7, "pivots": [0, 1, 2, 3, 4, 8, 12],
            "hit_bad": 0, "nonzero_total": 823542,
            "D": 7317, "R_phi": BASE_RPHI, "R2": BASE_R2,
            "R_J": baseline_ver["baseline"]["R_J"],
            "R_full": baseline_ver["baseline"]["R_full"],
            "E_a": baseline_ver["baseline"]["E_a"],
            "target": baseline_ver["baseline"]["target"],
            "C_full": baseline_ver["baseline"]["C_full"],
            "Z": baseline_ver["baseline"]["Z"],
            "verification": {
                "all_pass": baseline_ver["all_pass"],
                "n_pass": baseline_ver["n_pass"],
                "n_checks": baseline_ver["n_checks"],
                "checks_path": "outputs/01_baseline_verification.json",
            },
        },
        "best": best_rec,
        "new_best_found_in_own_search": bool(new_best is not None),
        "best_equals_baseline": bool(new_best is None),
        "improved_over_baseline": bool(new_best is not None),
        "r_phi_le_zero_found": False,
        "search": {
            "planned_budget_sec_per_worker": 300.0,
            "workers": 9,
            "workers_complete": 0,
            "interrupted": True,
            "interruption_reason": "parent c7-pod-e FINALIZE NOW message at 01:11:41; workers SIGTERM at 01:11:43 (exit 143)",
            "launched": "2026-12-22 01:11:27 EST",
            "terminated": "2026-12-22 01:11:43 EST",
            "aggregate_counts": aggregate,
            "roles": role_summary,
        },
        "methodology_finding": {
            "phase72_feasible_structure_bug": "Phase72 w1 feasible_structure used bval=3-cj for every E_j row; for cj==3 rows this allowed only a.v=0 instead of a.v in {0,1} (the true hitting-preserving condition is cj+t in {3,4}, t in {0,1} for cj=3 and {0,6} for cj=4). Phase72 colsa therefore sampled only a restricted subset of feasible column replacements. Validity was unaffected (every candidate was re-checked by exact column_replace_bad/hitting_bad), only coverage was.",
            "phase73_fix": "bval = where(cj==3, 1, 6); enumerate_feasible_columns added; exact feasible counts verified against exhaustive bool_ok_column for counts<=2500 and enumeration lengths for all 21 columns (31/31 baseline verification PASS).",
            "true_feasible_counts_D7317": [2058, 8, 33614, 588, 67228, 6, 67228, 67228, 28, 686, 14, 98, 235298, 235298, 2058, 392, 28, 33614, 33614, 235298, 2],
            "old_restricted_counts_D7317": [343, 1, 16807, 49, 16807, 1, 16807, 16807, 7, 343, 7, 49, 117649, 117649, 343, 49, 7, 16807, 16807, 117649, 1],
        },
        "peer_context": {
            "reported_by_parent": "w3/w5 found order-swap new best 0.9689125033620027 D7317 over baseline 0.9694505041325705",
            "w5_audit_seen": "members/c7-e-w5/outputs/ptc_phase73_order_probe_audit.json shows order [0,1,2,3,5,4,6,...] R_phi 0.9689125033620027 (swap columns 4,5 of the same D7317 code); not produced or validated by this member.",
        },
        "caveats": [
            "Own search is a PARTIAL snapshot: workers were terminated ~14 s into a planned 300 s budget by the parent's FINALIZE NOW order.",
            "No new best, no R_phi<=0, no global proof; corridor unchanged.",
            "Finite stochastic search is never a proof of optimality.",
            "The Phase72 feasible_structure coverage bug is a search-coverage finding only; all reported/validated matrices were always checked by exact hitting_bad/column_replace_bad paths.",
        ],
        "outputs": {
            "baseline_verification": "outputs/01_baseline_verification.json",
            "candidate_validation": "outputs/04_candidate_validation.json" if validation else None,
            "final_summary": "outputs/final_summary.json",
            "final_best_candidate": "outputs/final_best_candidate.json",
            "final_best_rows": "outputs/final_best_rows.txt",
            "final_counts": "outputs/final_counts.txt",
            "final_search_table": "outputs/final_search_table.json",
            "archive_top": "outputs/archive_top.json",
            "partial_snapshot": "outputs/partial_snapshot_011144.json",
        },
    }
    L.save_json(OUT / "final_summary.json", summary)

    # concise text files
    rows_txt = "\n".join("[" + ",".join(str(x) for x in row) + "]" for row in best_rec["K"])
    best_txt = "\n".join([
        "P73 Pod E w1 (n21 rank7 hitting) -- final concise report",
        "STATUS: PARTIAL search interrupted by parent FINALIZE NOW (~14 s of planned 300 s per worker); no new best.",
        f"baseline/current record: rank 7, pivots {[0,1,2,3,4,8,12]}, hitting bad 0/823542, D 7317, R_phi {BASE_RPHI!r}, R2 {BASE_R2!r}",
        f"R_J {best_rec['R_J']!r}, R_full {best_rec['R_full']!r}, E_a {best_rec['E_a']!r}, target {best_rec['target']!r}, C_full {best_rec['C_full']!r}, Z {best_rec['Z']!r}",
        "new best found in own search: False; R_phi<=0 found: False",
        "baseline verification: 31/31 PASS (staged+brute hitting bad 0/823542, MITM D==3^14 enum D=7317, 3 stats paths agree <=1.4e-12)",
        "partial actual counts (sum over 9 workers, ~13-16 s each): " + json.dumps(aggregate, sort_keys=True),
        "peer context: parent reports w3/w5 order-swap new best 0.9689125033620027 D7317; W5 audit confirms order [0,1,2,3,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20] R_phi 0.9689125033620027 (not produced by this member).",
        "methodology finding: Phase72 feasible_structure bval=3-cj bug restricted colsa coverage; fixed to where(cj==3,1,6); true D7317 feasible single-column counts verified.",
        "best K rows (canonical RREF, unchanged baseline):",
        rows_txt,
        "",
    ])
    (OUT / "final_best_rows.txt").write_text(best_txt)
    (OUT / "final_counts.txt").write_text(best_txt)

    sub = {
        "member": "c7-pod-e/p73-w1",
        "phase": 73,
        "task": "verify current n21 D7317 baseline; deep multi-start anneal/evolution/order/wide-neighborhood search from D7317; seek below .9694505041325705 or Rphi<=0; exact validate any candidate",
        "status": "interrupted_by_parent_finalize_now_partial_snapshot",
        "baseline_verified": {
            "R_phi": BASE_RPHI, "R2": BASE_R2, "D": 7317,
            "pivots": [0, 1, 2, 3, 4, 8, 12], "rank": 7,
            "hit_bad": 0, "nonzero_total": 823542,
            "verification_checks": "31/31 PASS",
            "verification_file": "outputs/01_baseline_verification.json",
        },
        "best": best_rec,
        "new_best_found": bool(new_best is not None),
        "best_equals_baseline": bool(new_best is None),
        "r_phi_le_zero_found": False,
        "search_snapshot": {
            "planned_seconds_per_worker": 300.0,
            "workers_launched": 9, "workers_complete": 0,
            "terminated_by_parent_finalize_now": True,
            "aggregate_counts": aggregate,
            "roles": role_summary,
        },
        "candidate_validation": validation,
        "methodology_finding": summary["methodology_finding"],
        "peer_context": summary["peer_context"],
        "caveats": summary["caveats"],
        "outputs": summary["outputs"],
        "corridor_unchanged": True,
        "no_all_n_claim": True,
    }
    L.save_json(MEMBER / "submission.json", sub)
    print("finalize done; new_best_found=", new_best is not None,
          "aggregate proposals=", aggregate.get("proposals"),
          "feasible_evals=", aggregate.get("feasible_evals"),
          "arch distinct=", len(arch_sorted),
          "validation=", (validation or {}).get("all_pass"))


if __name__ == "__main__":
    main()
