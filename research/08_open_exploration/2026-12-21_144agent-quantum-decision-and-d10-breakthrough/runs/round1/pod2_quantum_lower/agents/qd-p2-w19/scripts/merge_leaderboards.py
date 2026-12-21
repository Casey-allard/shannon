#!/usr/bin/env python3
"""Merge the main F2 screen leaderboard (17 cells, full budget) with the
wrap-up fast-completion leaderboard (remaining 18 cells, reduced budget) into
a single authoritative outputs/leaderboard.json."""
from __future__ import annotations

import os
import shutil

import searchlib as S


def main():
    main_p = S.OUT / "leaderboard.json"
    fin_p = S.OUT / "leaderboard_finish.json"
    with open(main_p) as f:
        import json
        main_lb = json.load(f)
    with open(fin_p) as f:
        fin_lb = json.load(f)
    # preserve the partial main leaderboard
    shutil.copyfile(main_p, S.OUT / "leaderboard_main17.json")
    cells = dict(main_lb["cells"])
    cells.update(fin_lb["cells"])
    # dedupe global candidates by npz
    cands = {}
    for c in main_lb.get("global_candidates", []) + fin_lb.get("global_candidates", []):
        cands[c["npz"]] = c
    cand_list = sorted(cands.values(), key=lambda x: x["residual_metric"])
    # order cells
    ordered = {}
    for d in (7, 8, 9, 10, 11):
        for r in range(3, min(d, 12) + 1):
            ctag = f"d{d}_r{r}"
            if ctag in cells:
                ordered[ctag] = cells[ctag]
    all_fos = [c["Fo_best"] for c in ordered.values()]
    out = {
        "agent": "qd-p2-w19", "pod": "pod2_quantum_lower",
        "assignment": "Global multi-start basin-hopping screen across d=7..11",
        "merged": True,
        "merge_note": ("17 cells d7_r3..d9_r8 used the full screen budget "
                       "(screen-steps=35, polish-steps=55, hops=2, hop-steps=35); "
                       "the remaining 18 cells (d9_r9 and d10_*/d11_*) were "
                       "completed under the campaign round-1 wrap-up with a reduced "
                       "budget (screen-steps=12, polish-steps=15, hops=1, hop-steps=8). "
                       "Per-cell step counts are recorded in the per-cell records/logs."),
        "engine": main_lb["engine"],
        "args_main17": main_lb.get("args"),
        "args_finish18": fin_lb.get("args"),
        "grid": {"d": [7, 8, 9, 10, 11], "r": "3..min(d,12)", "n_cells": 35},
        "n_cells_done": len(ordered),
        "cells": ordered,
        "best_Fo_overall": float(min(all_fos)) if all_fos else None,
        "best_Fo_overall_note": "Fo_* keys store the F2 squared-Frobenius objective value",
        "prior_baseline_by_rank": main_lb.get("prior_baseline_by_rank",
                                               fin_lb.get("prior_baseline_by_rank")),
        "global_candidates_top20": cand_list[:20],
        "n_global_candidates": len(cand_list),
        "best_official_candidate": cand_list[0] if cand_list else None,
        "best_residual_metric_overall": (cand_list[0]["residual_metric"]
                                         if cand_list else None),
        "any_feasible_numeric_1e-12": any(
            c.get("feasible_numeric_1e-12") for c in cand_list),
        "claim_status": ("numerical screen only; no candidate with all residuals "
                         "< 1e-12; no m=11 code claimed; alpha*(C7^2) not decided"),
        "honesty_note": ("All residuals are float64 numerical screens. A residual <1e-12 "
                         "would only be a numerical survivor and would still require an exact "
                         "algebraic/Q(zeta7) lift. The K=1/K=2 seeds are restricted ansatze "
                         "unless lifted to K=r; K=r seeds/prior warm starts sample the general "
                         "PSD beta chart."),
    }
    S.write_json(S.OUT / "leaderboard_final.json", out)
    S.write_json(main_p, out)
    # merge jsonl restart logs for convenience
    combined = S.OUT / "screen_restarts_all.jsonl"
    with open(combined, "w") as fo:
        for name in ("screen_restarts.jsonl", "screen_restarts_finish.jsonl"):
            p = S.OUT / name
            if p.exists():
                with open(p) as fi:
                    for line in fi:
                        fo.write(line)
    print("merged cells:", len(ordered))
    print("best official:", out["best_residual_metric_overall"])
    if cand_list:
        b = cand_list[0]
        print("best:", b["cell"], b["family"], b["tag"], b["npz"])
    # per-cell table
    for d in (7, 8, 9, 10, 11):
        row = []
        for r in range(3, min(d, 12) + 1):
            ctag = f"d{d}_r{r}"
            c = ordered[ctag]
            o = c["top3_official"][0]["official_residual"]["residual_metric"]
            row.append(f"r{r}:{o:.2e}")
        print(f"d={d}: " + " ".join(row))


if __name__ == "__main__":
    main()
