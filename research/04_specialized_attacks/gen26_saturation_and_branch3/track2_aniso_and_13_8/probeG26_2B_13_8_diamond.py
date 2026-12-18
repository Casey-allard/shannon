#!/usr/bin/env python3
"""
Gen 26 Track 2 — Probe G26-2B:
  Exact [13, 8]_7 Sidon / Subset-Sum-Distinct Search with 100% Lossless
  Arithmetic-Diamond Pruning (Depth-5 |F_5| >= 20 + Depth-6 Zero-Branching Diamond Check).

Steps:
  1. Compile sidon_13_8_diamond_prune.cpp into SCR_DIR with -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror.
  2. Run Bit-Exact Self-Test Gate on 50,000 random depth-6 states + synthetic |F_6|=6 collinear & |F_6|=8 indep cases.
     Abort if ANY discrepancy != 0!
  3. Run Exact Symmetry-Broken DFS with Diamond Pruning (240s strict cap, 14T CPU).
  4. Save probeG26_2B_out.json and delete compiled binary from SCR_DIR.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "14")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "14")

WORK_DIR = "/home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track2_aniso_and_13_8"
SCR_DIR = "/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch"
CPP_SRC = os.path.join(WORK_DIR, "sidon_13_8_diamond_prune.cpp")
BIN_PATH = os.path.join(SCR_DIR, "sidon_13_8_diamond_prune")
OUT_PATH = os.path.join(WORK_DIR, "probeG26_2B_out.json")

# Gen 25 Track 1 baseline for exact speedup comparison
GEN25_BRANCHES = 408
GEN25_TOTAL = 27943
GEN25_ELAPSED_S = 145.0


def main() -> None:
    t0 = time.perf_counter()
    os.makedirs(SCR_DIR, exist_ok=True)

    # 1. Compile strictly with -Wall -Wextra -Werror into SCR_DIR
    cmd_compile = [
        "g++", "-O3", "-march=native", "-fopenmp", "-std=c++17",
        "-Wall", "-Wextra", "-Werror",
        CPP_SRC, "-o", BIN_PATH,
    ]
    print("[G26-2B] Compiling:", " ".join(cmd_compile), flush=True)
    subprocess.run(cmd_compile, check=True)

    try:
        # 2. Bit-Exact Self-Test Gate (50,000 random depth-6 states)
        print("[G26-2B] Running Bit-Exact Self-Test Gate (50,000 random depth-6 states, 14T)...", flush=True)
        out_st = subprocess.check_output([BIN_PATH, "selftest", "50000", "14"], text=True)
        selftest = json.loads(out_st)
        print(
            f"  [SELFTEST] tested={selftest['n_random_depth6_tested']:,}, "
            f"discrepancies={selftest['discrepancies']}, "
            f"syn_pass={selftest['synthetic_all_pass']}, "
            f"random_max_F6={selftest['random_max_F6_seen']}, "
            f"elapsed={selftest['elapsed_s']:.2f}s",
            flush=True,
        )
        assert selftest["discrepancies"] == 0, f"Self-test failed: {selftest['discrepancies']} discrepancies!"
        assert selftest["synthetic_all_pass"] is True, "Synthetic collinear/independent gate failed!"

        # 3. Exact Symmetry-Broken DFS with Diamond Pruning (240s strict cap, 14T)
        print("[G26-2B] Running Exact Symmetry-Broken DFS with Diamond Pruning (cap=240.0s, 14T)...", flush=True)
        out_dfs = subprocess.check_output([BIN_PATH, "exact_dfs", "240.0", "14"], text=True)
        dfs = json.loads(out_dfs)

        gen25_rate = GEN25_BRANCHES / GEN25_ELAPSED_S
        g26_rate = dfs["completed_top_branches"] / max(dfs["elapsed_s"], 1e-6)
        speedup = g26_rate / gen25_rate

        print(
            f"  [EXACT DFS] completed={dfs['completed_top_branches']:,}/{dfs['total_top_branches']:,} "
            f"({100.0 * dfs['branch_coverage_frac']:.2f}%) in {dfs['elapsed_s']:.2f}s | "
            f"rate={g26_rate:.2f} br/s vs Gen25 {gen25_rate:.2f} br/s ({speedup:.2f}x speedup) | "
            f"max_F6={dfs['max_F6_seen']} | found_13_8={dfs['found_13_8']} | "
            f"exhaustive_unsat={dfs['exhaustive_unsat_dmax_12']}",
            flush=True,
        )

        res = {
            "selftest_gate": selftest,
            "exact_dfs_diamond": dfs,
            "benchmark_vs_gen25": {
                "gen25_completed_branches": GEN25_BRANCHES,
                "gen25_total_branches": GEN25_TOTAL,
                "gen25_elapsed_s": GEN25_ELAPSED_S,
                "gen25_branches_per_sec": round(gen25_rate, 4),
                "gen26_completed_branches": dfs["completed_top_branches"],
                "gen26_elapsed_s": dfs["elapsed_s"],
                "gen26_branches_per_sec": round(g26_rate, 4),
                "branch_throughput_speedup_x": round(speedup, 3),
            },
            "runtime_sec": round(time.perf_counter() - t0, 3),
        }
        with open(OUT_PATH, "w", encoding="utf-8") as f:
            json.dump(res, f, indent=2)
        print(f"[DONE] Probe G26-2B saved -> {OUT_PATH}", flush=True)
    finally:
        if os.path.exists(BIN_PATH):
            os.remove(BIN_PATH)


if __name__ == "__main__":
    main()
