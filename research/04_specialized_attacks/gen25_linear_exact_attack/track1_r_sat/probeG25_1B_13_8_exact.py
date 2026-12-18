#!/usr/bin/env python3
"""
Gen 25 Track 1 — Probe G25-1B: Exact [13, 8]_7 Sidon / Subset-Sum-Distinct Decision
===================================================================================
Compiles and executes sidon_13_8_exact.cpp (C++17 + OpenMP, 14T CPU-only) in SCR_DIR,
calibrates on 18,000+ [12, 7]_7 codes (15,000 cold + 3,000 min-expansion), runs exact
B_5 x Stab(c_1) symmetry-broken DFS with a strict 145s cap, independently verifies
witnesses in pure Python, and writes probeG25_1B_out.json.
"""

import json
import os
import subprocess
import time
import numpy as np

TRACK_DIR = "/home/callard/shannon/research/04_specialized_attacks/gen25_linear_exact_attack/track1_r_sat"
SCR_DIR = "/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch"
CPP_SRC = os.path.join(TRACK_DIR, "sidon_13_8_exact.cpp")
BIN_PATH = os.path.join(SCR_DIR, "sidon_13_8_exact")
OUT_JSON = os.path.join(TRACK_DIR, "probeG25_1B_out.json")


def verify_edge_free_python(cols):
    """Independent pure-Python zero-trust verifier: checks all 2^(5+t) subset sums are distinct in F_7^5."""
    if not cols:
        return False
    t = len(cols)
    n = 5 + t
    H = np.zeros((5, n), dtype=np.int64)
    H[:, :5] = np.eye(5, dtype=np.int64)
    for j, col in enumerate(cols):
        H[:, 5 + j] = np.array(col, dtype=np.int64) % 7
    # Generate all 2^n binary vectors
    masks = np.arange(1 << n, dtype=np.int64)
    bits = ((masks[:, None] >> np.arange(n, dtype=np.int64)[None, :]) & 1)
    sums = (bits @ H.T) % 7
    st5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    enc = sums @ st5
    return int(len(np.unique(enc))) == (1 << n)


def main():
    t0 = time.time()
    os.makedirs(SCR_DIR, exist_ok=True)
    env = os.environ.copy()
    env["TMPDIR"] = SCR_DIR
    env["OMP_NUM_THREADS"] = "14"
    env["OPENBLAS_NUM_THREADS"] = "14"

    # 1. Compile C++17 + OpenMP engine into SCR_DIR
    cmd_compile = [
        "g++", "-O3", "-march=native", "-fopenmp", "-std=c++17",
        "-Wall", "-Wextra", "-Werror", CPP_SRC, "-o", BIN_PATH
    ]
    print("Compiling:", " ".join(cmd_compile), flush=True)
    subprocess.run(cmd_compile, env=env, check=True)

    # 2. Calibration: 15,000 cold + 3,000 min-expansion [12, 7]_7 codes
    print("Running calibration (15,000 cold + 3,000 min-expansion)...", flush=True)
    res_cal = subprocess.run(
        [BIN_PATH, "calibrate", "15000", "3000", "14"],
        env=env, check=True, capture_output=True, text=True
    )
    cal_data = json.loads(res_cal.stdout)
    py_ver_12_7 = verify_edge_free_python(cal_data["sample_12_7"])
    assert py_ver_12_7, "Python independent verification of sample [12, 7]_7 FAILED!"
    cal_data["python_verified_sample_12_7"] = py_ver_12_7
    if cal_data["witness_13_8"]:
        cal_data["python_verified_13_8"] = verify_edge_free_python(cal_data["witness_13_8"])
    else:
        cal_data["python_verified_13_8"] = False
    print(f"Calibration done in {cal_data['elapsed_s']:.2f}s: "
          f"cold={cal_data['cold']['n_12_7_found']:,} (max_free7={cal_data['cold']['max_free_after_7']}), "
          f"minexp={cal_data['min_expansion']['n_12_7_found']:,} (max_free7={cal_data['min_expansion']['max_free_after_7']}), "
          f"py_ver_12_7={py_ver_12_7}", flush=True)

    # 3. Exact symmetry-broken DFS (145s cap)
    print("Running exact symmetry-broken DFS (cap=145s, 14T)...", flush=True)
    res_dfs = subprocess.run(
        [BIN_PATH, "exact_dfs", "145.0", "14"],
        env=env, check=True, capture_output=True, text=True
    )
    dfs_data = json.loads(res_dfs.stdout)
    if dfs_data["witness_13_8"]:
        dfs_data["python_verified_13_8"] = verify_edge_free_python(dfs_data["witness_13_8"])
    else:
        dfs_data["python_verified_13_8"] = False
    print(f"Exact DFS done in {dfs_data['elapsed_s']:.2f}s: "
          f"branches={dfs_data['completed_top_branches']:,}/{dfs_data['total_top_branches']:,} "
          f"({100*dfs_data['branch_coverage_frac']:.2f}%), "
          f"t7_nodes={dfs_data['depth_stats'][6]['nodes']:,}, "
          f"max_free7={dfs_data['max_free_after_7']}, "
          f"found_13_8={dfs_data['found_13_8']}, exhaustive={dfs_data['exhaustive_unsat_dmax_12']}", flush=True)

    # 4. Save structured JSON
    out = {
        "probe": "G25-1B",
        "target": "[13, 8]_7 Sidon / Subset-Sum-Distinct Decision (d_max(5) in {12, 13})",
        "total_elapsed_s": round(time.time() - t0, 3),
        "threads": 14,
        "calibrate": cal_data,
        "exact_dfs": dfs_data,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
