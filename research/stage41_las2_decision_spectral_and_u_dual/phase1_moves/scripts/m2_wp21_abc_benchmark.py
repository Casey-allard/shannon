#!/usr/bin/env python3
"""Stage 41 Move 2 - WP 2.1:
Equal-Compute Causal-vs-Symptom A/B/C Regularised-Search Benchmark (Opus §3.4 & #23).
Compiles m2_wp21_abc_engine.cpp into scratch/, runs >=30 seeds/arm on:
  1. Gate G1: C_5^4 (opt=25) and C_5^5
  2. Target d=5: C_7^5 (target >=368, calibrated vs B343 linear & I_tandon 367)
     - Equal-wall-clock (1500 ms/seed, 30 seeds/arm, beta=1.0)
     - Equal-epoch (300 epochs/seed, 30 seeds/arm, beta=1.0)
     - High-beta sensitivity check (beta=4.0, 1500 ms/seed, 30 seeds/arm)
  3. Target d=6: C_7^6 (target >=1,198, 30 seeds/arm, 3000 ms/seed equal-wall-clock)
Computes Mann-Whitney U & paired Wilcoxon signed-rank tests, exact hit rates,
linearity index, R_glob(3,3,3), R_glob(wd_pure), and deletes compiled binary on exit.

Outputs JSON receipt: m2_wp21_abc_benchmark.json
"""

from __future__ import annotations

import json
import os
import pathlib
import subprocess
import time
from typing import Any

import numpy as np
from scipy import stats


SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
CPP_SRC = SCRIPT_DIR / "m2_wp21_abc_engine.cpp"
SCRATCH_DIR = pathlib.Path("/home/callard/shannon/research/stage26_theta_c7/scratch")
BIN_PATH = SCRATCH_DIR / "m2_wp21_abc_bin"
OUT_JSON = SCRIPT_DIR / "m2_wp21_abc_benchmark.json"

ARM_NAMES = {0: "ArmA_Control", 1: "ArmB_LawM3D1_333", 2: "ArmC_L4Bragg_AntiLin"}


def compile_engine() -> None:
    cmd = [
        "g++", "-O3", "-march=native", "-fopenmp", "-std=c++20",
        "-Wall", "-Wextra",
        str(CPP_SRC), "-o", str(BIN_PATH),
    ]
    env = os.environ.copy()
    env["TMPDIR"] = str(SCRATCH_DIR)
    subprocess.run(cmd, check=True, env=env)


def run_benchmark(
    q: int,
    d: int,
    n_seeds: int,
    time_ms: float,
    max_epochs: int,
    beta_reg: float,
    ruin_pct: int,
    threads: int = 5,
    arms_csv: str = "0,1,2",
) -> list[dict[str, Any]]:
    cmd = [
        str(BIN_PATH),
        str(q), str(d), str(n_seeds),
        f"{time_ms:.1f}", str(max_epochs),
        f"{beta_reg:.3f}", str(ruin_pct),
        str(threads), arms_csv,
    ]
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["OMP_NUM_THREADS"] = str(threads)
    proc = subprocess.run(cmd, check=True, capture_output=True, text=True, env=env)
    return json.loads(proc.stdout)


def summarize_experiment(
    rows: list[dict[str, Any]],
    hit_thresholds: list[int],
) -> dict[str, Any]:
    by_arm: dict[int, list[dict[str, Any]]] = {}
    for r in rows:
        by_arm.setdefault(int(r["arm"]), []).append(r)
    for k in by_arm:
        by_arm[k].sort(key=lambda x: int(x["seed"]))

    summary: dict[str, Any] = {"arms": {}, "rank_tests_vs_ArmA": {}}
    for arm, lst in sorted(by_arm.items()):
        sizes = np.array([x["best_size"] for x in lst], dtype=np.float64)
        hits = {f"ge_{t}": int(np.sum(sizes >= t)) for t in hit_thresholds}
        summary["arms"][ARM_NAMES[arm]] = {
            "n_seeds": len(lst),
            "max_size": int(sizes.max()),
            "min_size": int(sizes.min()),
            "mean_size": round(float(sizes.mean()), 3),
            "median_size": round(float(np.median(sizes)), 2),
            "std_size": round(float(sizes.std(ddof=1)), 3) if len(sizes) > 1 else 0.0,
            "hits": hits,
            "mean_elapsed_ms": round(float(np.mean([x["elapsed_ms"] for x in lst])), 1),
            "mean_epochs": round(float(np.mean([x["epochs"] for x in lst])), 1),
            "mean_swaps_12": round(float(np.mean([x["swaps_12"] for x in lst])), 1),
            "mean_stop_band_frac": round(float(np.mean([x["stop_band_frac"] for x in lst])), 5),
            "mean_w12_frac": round(float(np.mean([x["w12_frac"] for x in lst])), 5),
            "mean_linearity_index": round(float(np.mean([x["linearity_index"] for x in lst])), 5),
            "max_linearity_index": round(float(np.max([x["linearity_index"] for x in lst])), 5),
            "n_near_linear_ge_090": int(sum(1 for x in lst if x["linearity_index"] >= 0.90)),
            "mean_r_glob_333": round(float(np.mean([x["r_glob_333"] for x in lst])), 4),
            "mean_r_glob_wd_pure": round(float(np.mean([x["r_glob_wd_pure"] for x in lst])), 4),
            "mean_eff_bragg_modes": round(float(np.mean([x["eff_bragg_modes"] for x in lst])), 1),
            "all_sizes": [int(x) for x in sizes],
        }

    if 0 in by_arm:
        a_sizes = np.array([x["best_size"] for x in by_arm[0]], dtype=np.float64)
        for arm in sorted(by_arm):
            if arm == 0:
                continue
            b_sizes = np.array([x["best_size"] for x in by_arm[arm]], dtype=np.float64)
            mw_two = stats.mannwhitneyu(b_sizes, a_sizes, alternative="two-sided")
            mw_gt = stats.mannwhitneyu(b_sizes, a_sizes, alternative="greater")
            diff = b_sizes - a_sizes
            if np.all(diff == 0):
                w_p_two = 1.0
                w_p_gt = 0.5
            else:
                w_two = stats.wilcoxon(diff, alternative="two-sided", zero_method="wilcox")
                w_gt = stats.wilcoxon(diff, alternative="greater", zero_method="wilcox")
                w_p_two = float(w_two.pvalue)
                w_p_gt = float(w_gt.pvalue)
            summary["rank_tests_vs_ArmA"][ARM_NAMES[arm]] = {
                "mean_diff_B_minus_A": round(float(diff.mean()), 3),
                "median_diff_B_minus_A": round(float(np.median(diff)), 2),
                "wins_ties_losses": [
                    int(np.sum(diff > 0)),
                    int(np.sum(diff == 0)),
                    int(np.sum(diff < 0)),
                ],
                "mannwhitney_U": float(mw_two.statistic),
                "mannwhitney_p_twosided": float(mw_two.pvalue),
                "mannwhitney_p_greater": float(mw_gt.pvalue),
                "wilcoxon_p_twosided": w_p_two,
                "wilcoxon_p_greater": w_p_gt,
            }
    return summary


def print_summary(label: str, s: dict[str, Any]) -> None:
    print(f"\n=== {label} ===")
    for aname, d in s["arms"].items():
        print(
            f"  {aname:20s}: max={d['max_size']:4d} mean={d['mean_size']:7.2f} med={d['median_size']:6.1f} "
            f"std={d['std_size']:5.2f} hits={d['hits']} | ep={d['mean_epochs']:6.1f} "
            f"lin={d['mean_linearity_index']:.3f}(max {d['max_linearity_index']:.3f}) "
            f"R333={d['mean_r_glob_333']:.3f} Rwd={d['mean_r_glob_wd_pure']:.3f} effM={d['mean_eff_bragg_modes']:.1f}"
        )
    for aname, t in s["rank_tests_vs_ArmA"].items():
        print(
            f"  vs ArmA [{aname}]: diff={t['mean_diff_B_minus_A']:+.3f} (W/T/L={t['wins_ties_losses']}) "
            f"MW p_2s={t['mannwhitney_p_twosided']:.4g} p_gt={t['mannwhitney_p_greater']:.4g} "
            f"Wilcox p_2s={t['wilcoxon_p_twosided']:.4g}"
        )


def main() -> None:
    t0 = time.perf_counter()
    try:
        compile_engine()
        print("Compiled m2_wp21_abc_engine.cpp cleanly.", flush=True)

        experiments = [
            # Gate G1 calibrations (30 seeds/arm)
            ("G1_C5_d4_eqtime", 5, 4, 30, 150.0, 0, 1.0, 18, [24, 25]),
            ("G1_C5_d5_eqtime", 5, 5, 30, 400.0, 0, 1.0, 16, [50, 52, 54, 55]),
            # Target d=5 C_7^5: equal-wall-clock (30 seeds/arm, 1500 ms/seed = 27s total across 5T)
            ("C7_d5_eqtime_b1", 7, 5, 30, 1500.0, 0, 1.0, 14, [343, 355, 367, 368]),
            # Target d=5 C_7^5: equal-epoch (150 epochs/seed, 30 seeds/arm) — isolates algorithm from FFT overhead
            ("C7_d5_eqepoch_b1", 7, 5, 30, 0.0, 150, 1.0, 14, [343, 355, 367, 368]),
            # Target d=5 C_7^5: stronger spectral coupling beta=4.0 (30 seeds/arm, 1500 ms/seed)
            ("C7_d5_eqtime_b4", 7, 5, 30, 1500.0, 0, 4.0, 14, [343, 355, 367, 368]),
            # Target d=6 C_7^6: equal-wall-clock (30 seeds/arm, 3000 ms/seed = 54s total across 5T)
            ("C7_d6_eqtime_b1", 7, 6, 30, 3000.0, 0, 1.0, 12, [1000, 1109, 1118, 1198]),
        ]

        out: dict[str, Any] = {"experiments": {}}
        for label, q, d, n_seeds, time_ms, max_ep, beta, ruin, hits in experiments:
            t_e = time.perf_counter()
            rows = run_benchmark(q, d, n_seeds, time_ms, max_ep, beta, ruin, threads=5)
            summ = summarize_experiment(rows, hits)
            summ["config"] = {
                "q": q, "d": d, "n_seeds": n_seeds,
                "time_ms": time_ms, "max_epochs": max_ep,
                "beta_reg": beta, "ruin_pct": ruin,
                "wall_s": round(time.perf_counter() - t_e, 2),
            }
            out["experiments"][label] = summ
            print_summary(label, summ)
            print(f"  [completed in {summ['config']['wall_s']}s]", flush=True)

        out["total_elapsed_s"] = round(time.perf_counter() - t0, 2)
        OUT_JSON.write_text(json.dumps(out, indent=2))
        print(f"\n=== Saved {OUT_JSON} in {out['total_elapsed_s']}s ===")
    finally:
        if BIN_PATH.exists():
            BIN_PATH.unlink()
            print(f"Deleted temporary binary {BIN_PATH}")


if __name__ == "__main__":
    main()
