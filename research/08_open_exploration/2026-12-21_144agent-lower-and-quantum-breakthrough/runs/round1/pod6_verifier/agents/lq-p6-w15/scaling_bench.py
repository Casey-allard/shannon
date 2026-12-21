#!/usr/bin/env python3
"""Dedicated scaling benchmark for w15 (min of 21 process_time_ns samples).

Uses the exact valid shifted {0,1,2}^d grid point sets for d=14 and d=5 and
reports per-M median/min CPU time of each exact method, exact candidate-pair
counts, and least-squares log-log slopes (runtime ~ M^p).

Writes scaling_bench.json and scaling_bench.md next to this script.
"""
from __future__ import annotations

import json
import math
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rational_torus_checker as rtc  # noqa: E402
import selftest_and_bench as sb  # noqa: E402

METHODS = ("sweep", "grid", "naive")
REPEAT = 21


def fit_slope(xs, ys):
    """Least-squares slope of log(y) vs log(x); returns (slope, r2)."""
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    n = len(xs)
    mx = sum(lx) / n
    my = sum(ly) / n
    num = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    den = sum((a - mx) ** 2 for a in lx)
    slope = num / den
    intercept = my - slope * mx
    ss_res = sum((b - (intercept + slope * a)) ** 2 for a, b in zip(lx, ly))
    ss_tot = sum((b - my) ** 2 for b in ly)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return slope, r2


def main():
    rng = random.Random(20261224)
    plans = {
        "d14_valid": (14, [16, 32, 64, 96, 128, 160, 192, 224, 256]),
        "d5_valid": (5, [16, 32, 64, 96, 128, 160, 192, 224, 243]),
    }
    out = {"agent": "lq-p6-w15", "repeat": REPEAT,
           "clock": "time.process_time_ns min/median", "series": {}}
    md = ["# w15 dedicated scaling benchmark (exact Fractions; min of 21 CPU-time samples)", ""]
    md.append("| scenario | M | method | min_ms | median_ms | sweep candidates | sweep coord-cmp | grid cell candidates |")
    md.append("|---|---:|---|---:|---:|---:|---:|---:|")
    for name, (d, ms) in plans.items():
        rows = []
        for m in ms:
            pts = sb.make_valid_grid_points(d, m, rng)
            witness = {
                "witness_id": f"scaling-{name}-M{m}",
                "kind": "continuous_torus", "d": d, "claimed_M": m,
                "points": [sb.point_to_json(p) for p in pts],
            }
            row = {"M": m}
            verify_cache = {}
            for method in METHODS:
                samples = []
                res = None
                for _ in range(REPEAT):
                    t0 = time.process_time_ns()
                    res = rtc.verify_torus_witness(witness, method=method)
                    t1 = time.process_time_ns()
                    samples.append(t1 - t0)
                samples.sort()
                row[f"{method}_min_ns"] = samples[0]
                row[f"{method}_median_ns"] = samples[len(samples) // 2]
                row[f"{method}_samples_ns"] = samples
                assert res["ok"] and res["reason"] == "valid", (name, m, method, res)
                verify_cache[method] = res
            # exact operation counts (identical across repeats; from sweep and grid results)
            sw = verify_cache["sweep"]
            gr = verify_cache["grid"]
            row["sweep_candidate_pairs_pivot"] = sw["candidate_pairs_pivot"]
            row["sweep_coordinate_comparisons"] = sw["coordinate_comparisons"]
            row["grid_cell_candidates"] = gr["cell_candidates"]
            # naive pair-check count is all pairs tested until none conflict:
            row["naive_pairs_tested"] = m * (m - 1) // 2
            rows.append(row)
            for method in METHODS:
                md.append(
                    f"| {name} | {m} | {method} | {row[f'{method}_min_ns']/1e6:.4f} | "
                    f"{row[f'{method}_median_ns']/1e6:.4f} | "
                    f"{row.get('sweep_candidate_pairs_pivot', '')} | "
                    f"{row.get('sweep_coordinate_comparisons', '')} | "
                    f"{row.get('grid_cell_candidates', '')} |"
                )
        fits = {}
        ms_x = [r["M"] for r in rows]
        for method in METHODS:
            slope, r2 = fit_slope(ms_x, [r[f"{method}_min_ns"] for r in rows])
            fits[method] = {"runtime_slope": slope, "runtime_r2": r2}
        # exact operation-count slopes
        slope_s, r2_s = fit_slope(ms_x, [r["sweep_candidate_pairs_pivot"] for r in rows])
        fits["sweep_candidate_count"] = {"slope": slope_s, "r2": r2_s}
        slope_g, r2_g = fit_slope(ms_x, [r["grid_cell_candidates"] for r in rows])
        fits["grid_cell_candidates"] = {"slope": slope_g, "r2": r2_g}
        slope_n, r2_n = fit_slope(ms_x, [r["naive_pairs_tested"] for r in rows])
        fits["naive_pairs_tested"] = {"slope": slope_n, "r2": r2_n}
        out["series"][name] = {"d": d, "fits": fits, "rows": rows}
        md.append("")
        md.append(f"## {name} regression")
        md.append("")
        md.append("```json")
        md.append(json.dumps(fits, indent=2, sort_keys=True))
        md.append("```")
        md.append("")
    (HERE / "scaling_bench.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    (HERE / "scaling_bench.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("scaling benchmark complete")
    for name, data in out["series"].items():
        print(name, json.dumps(data["fits"], sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
