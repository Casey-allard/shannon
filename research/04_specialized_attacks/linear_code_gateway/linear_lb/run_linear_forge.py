#!/usr/bin/env python3
"""
run_linear_forge.py
Orchestrates Track B (linear_lb/):
  1. Compiles linear_code_swar_forge.cpp into SCR with -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror
  2. Runs bit-exact self-test gate
  3. Runs cold calibration gate on [5,3]_7, [10,6]_7, [12,7]_7 + exact Python verification
  4. Runs exact matroid / direct-sum indecomposability study on [10,6]_7, [12,7]_7, [15,9]_7
  5. Runs calibration sanity strike on [13,8]_7 (20s)
  6. Runs Frontier Strike 1 on [18,11]_7 (180s)
  7. Runs Frontier Strike 2 on [23,14]_7 (120s)
  8. Independently verifies ALL best matrices in Python over all (3^k-1)/2 projective vectors
  9. Cleans up compiled binary & scratch files and writes linear_forge_out.json
"""

import json
import math
import os
import subprocess
import sys
import time
from collections import Counter, deque
from pathlib import Path

import numpy as np

BASE_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/linear_code_gateway/linear_lb")
SCR_DIR = Path("/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch")
CPP_SRC = BASE_DIR / "linear_code_swar_forge.cpp"
BIN_PATH = SCR_DIR / "linear_code_swar_forge"


def run_cmd(cmd, env=None):
    print(f"$ {' '.join(map(str, cmd))}", flush=True)
    res = subprocess.run(cmd, env=env, text=True, capture_output=False)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed with exit code {res.returncode}: {cmd}")


def verify_exact_python(A_list):
    """
    Exact independent Python/NumPy verification of ALL (3^k - 1)/2 projective ternary vectors
    delta in {-1, 0, +1}^k \\ {0} / {+-1} for matrix A (r x k) over F_7.
    Returns (n_bad, min_bad_cw_wt, min_bad_delta_wt, n_proj_checked).
    """
    A = np.array(A_list, dtype=np.int16) % 7
    r, k = A.shape
    total_checked = 0
    total_bad = 0
    min_cw = None
    min_dw = None

    # Chunk over first_nz in 0..k-1
    # For k=14, max 3^(k-1) = 1,594,323; process in chunks of 200,000 to keep RAM tiny.
    CHUNK = 200_000
    for first_nz in range(k):
        rem = k - 1 - first_nz
        n_sub = 3 ** rem
        # Build A[:, first_nz:] as (r, rem+1)
        A_sub = A[:, first_nz:]  # shape (r, rem+1)
        for start in range(0, n_sub, CHUNK):
            end = min(n_sub, start + CHUNK)
            m = end - start
            idx = np.arange(start, end, dtype=np.int64)
            deltas = np.empty((m, rem + 1), dtype=np.int16)
            deltas[:, 0] = 1
            tmp = idx.copy()
            for j in range(1, rem + 1):
                d = tmp % 3
                tmp //= 3
                # 0 -> 0, 1 -> +1, 2 -> -1 (mod 7 => 6)
                deltas[:, j] = np.where(d == 2, -1, d)

            # Compute v = (deltas @ A_sub.T) % 7, shape (m, r)
            v = (deltas @ A_sub.T) % 7
            good = (v >= 2) & (v <= 5)
            is_bad = ~np.any(good, axis=1)
            nb = int(np.sum(is_bad))
            total_bad += nb
            total_checked += m

            if nb > 0:
                bad_deltas = deltas[is_bad]
                bad_v = v[is_bad]
                dw = np.sum(bad_deltas != 0, axis=1)
                cw = dw + np.sum(bad_v != 0, axis=1)
                cur_min_dw = int(np.min(dw))
                cur_min_cw = int(np.min(cw))
                if min_dw is None or cur_min_dw < min_dw:
                    min_dw = cur_min_dw
                if min_cw is None or cur_min_cw < min_cw:
                    min_cw = cur_min_cw

    expected_proj = (3 ** k - 1) // 2
    assert total_checked == expected_proj, f"Checked {total_checked} != {expected_proj}"
    return total_bad, (min_cw if min_cw is not None else -1), (min_dw if min_dw is not None else -1), total_checked


def matroid_direct_sum_decomposition(A_list):
    """
    Exact matroid connectivity / direct-sum decomposability test for H = ker([I_r | A]).
    Theorem (Tutte/Oxley): H is direct-sum indecomposable iff the fundamental bipartite graph
    G_B(P) on rows {0..r-1} U cols {0..k-1} with edge (i, j) iff A[i, j] != 0 is connected!
    Returns sorted list of component parameters [(d_c, k_c), ...] and bool is_indecomposable.
    """
    A = np.array(A_list, dtype=np.int16) % 7
    r, k = A.shape
    visited_r = [False] * r
    visited_c = [False] * k
    comps = []

    for start_r in range(r):
        if visited_r[start_r]:
            continue
        q = deque([("r", start_r)])
        visited_r[start_r] = True
        rc, kc = 0, 0
        while q:
            kind, u = q.popleft()
            if kind == "r":
                rc += 1
                for j in range(k):
                    if A[u, j] != 0 and not visited_c[j]:
                        visited_c[j] = True
                        q.append(("c", j))
            else:
                kc += 1
                for i in range(r):
                    if A[i, u] != 0 and not visited_r[i]:
                        visited_r[i] = True
                        q.append(("r", i))
        comps.append((rc + kc, kc))

    for j in range(k):
        if not visited_c[j]:
            comps.append((1, 1))

    comps.sort(reverse=True)
    return comps, (len(comps) == 1)


def main():
    SCR_DIR.mkdir(parents=True, exist_ok=True)
    BASE_DIR.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "16"
    env["OPENBLAS_NUM_THREADS"] = "16"
    env["TMPDIR"] = str(SCR_DIR)

    summary = {
        "hardware": "AMD Ryzen 9 9950X (16 cores, AVX-512, CPU-only)",
        "selftest_passed": False,
        "calibrations": {},
        "indecomposability": {},
        "sanity_13_8": {},
        "frontier_18_11": {},
        "frontier_23_14": {},
        "world_record_breakthrough": False,
    }

    try:
        # 1. Compile with strict flags
        print("\n=== STEP 1: COMPILE C++17+OpenMP SIMD/SWAR FORGE ===", flush=True)
        run_cmd([
            "g++", "-O3", "-march=native", "-fopenmp", "-std=c++17",
            "-Wall", "-Wextra", "-Werror",
            str(CPP_SRC), "-o", str(BIN_PATH)
        ], env=env)

        # 2. Bit-exact self-test
        print("\n=== STEP 2: BIT-EXACT SELF-TEST GATE ===", flush=True)
        run_cmd([str(BIN_PATH), "--mode", "selftest"], env=env)
        summary["selftest_passed"] = True

        # 3. Cold calibration gate
        print("\n=== STEP 3: COLD CALIBRATION GATE ([5,3]_7, [10,6]_7, [12,7]_7) ===", flush=True)
        for d, k, sec, seed in [(5, 3, 5, 1001), (10, 6, 15, 1002), (12, 7, 20, 1003)]:
            out_p = BASE_DIR / f"cal_{d}_{k}.json"
            run_cmd([
                str(BIN_PATH), "--mode", "search",
                "--d", str(d), "--k", str(k),
                "--seconds", str(sec), "--threads", "16",
                "--init", "0", "--seed", str(seed),
                "--out", str(out_p)
            ], env=env)
            data = json.loads(out_p.read_text())
            nb, mcw, mdw, nchk = verify_exact_python(data["A"])
            assert nb == data["n_bad"] == 0, f"Calibration [{d},{k}]_7 failed: n_bad={nb}"
            comps, indep = matroid_direct_sum_decomposition(data["A"])
            data["python_verified_n_bad"] = nb
            data["python_verified_proj_count"] = nchk
            data["matroid_components"] = comps
            data["is_indecomposable"] = indep
            out_p.write_text(json.dumps(data, indent=2) + "\n")
            summary["calibrations"][f"{d}_{k}"] = {
                "n_bad": nb,
                "n_proj_checked": nchk,
                "elapsed_sec": data["elapsed_sec"],
                "dual_dmin": data["dual_dmin"],
                "matroid_components": comps,
                "is_indecomposable": indep,
            }
            print(f"  [VERIFIED] [{d},{k}]_7: n_bad=0 ({nchk} proj deltas), dual_dmin={data['dual_dmin']}, "
                  f"comps={comps}, indecomposable={indep}", flush=True)

        # 4. Indecomposability Diagnostic
        print("\n=== STEP 4: INDECOMPOSABILITY DIAGNOSTIC ([10,6]_7, [12,7]_7, [15,9]_7) ===", flush=True)
        for d, k, n_runs, sec_per, seed in [(10, 6, 30, 3.0, 2001), (12, 7, 30, 4.0, 2002), (15, 9, 10, 6.0, 2003)]:
            col_p = SCR_DIR / f"collect_{d}_{k}.json"
            run_cmd([
                str(BIN_PATH), "--mode", "collect",
                "--d", str(d), "--k", str(k),
                "--runs", str(n_runs), "--seconds", str(sec_per),
                "--threads", "16", "--seed", str(seed),
                "--out", str(col_p)
            ], env=env)
            cdata = json.loads(col_p.read_text())
            decomp_hist = Counter()
            n_indep = 0
            n_decomp = 0
            sample_indep_A = None
            for sol in cdata["solutions"]:
                nb, _, _, _ = verify_exact_python(sol["A"])
                assert nb == 0, f"Collected solution [{d},{k}]_7 had n_bad={nb}!"
                comps, indep = matroid_direct_sum_decomposition(sol["A"])
                key = " + ".join(f"[{dc},{kc}]" for dc, kc in comps)
                decomp_hist[key] += 1
                if indep:
                    n_indep += 1
                    if sample_indep_A is None:
                        sample_indep_A = sol["A"]
                else:
                    n_decomp += 1
            summary["indecomposability"][f"{d}_{k}"] = {
                "n_runs": n_runs,
                "n_found": len(cdata["solutions"]),
                "n_indecomposable": n_indep,
                "n_decomposable": n_decomp,
                "decomposition_histogram": dict(decomp_hist),
                "has_indecomposable": (n_indep > 0),
            }
            print(f"  [{d},{k}]_7: {len(cdata['solutions'])}/{n_runs} cold n_bad=0 | "
                  f"indecomposable={n_indep}, decomposable={n_decomp} | hist={dict(decomp_hist)}", flush=True)
            col_p.unlink(missing_ok=True)

        # 5. Calibration Sanity Strike: [13, 8]_7 (20s)
        print("\n=== STEP 5: CALIBRATION SANITY STRIKE [13, 8]_7 (20s) ===", flush=True)
        out_13_8 = BASE_DIR / "best_13_8.json"
        run_cmd([
            str(BIN_PATH), "--mode", "search",
            "--d", "13", "--k", "8",
            "--seconds", "20", "--threads", "16",
            "--init", "-1", "--seed", "3001",
            "--t-min", "0.02", "--t-max", "1.6",
            "--out", str(out_13_8)
        ], env=env)
        d13 = json.loads(out_13_8.read_text())
        nb, mcw, mdw, nchk = verify_exact_python(d13["A"])
        assert nb == d13["n_bad"], f"[13,8]_7 mismatch: py={nb} vs cpp={d13['n_bad']}"
        comps, indep = matroid_direct_sum_decomposition(d13["A"])
        d13["python_verified_n_bad"] = nb
        d13["python_verified_min_bad_wt"] = mcw
        d13["python_verified_min_bad_delta_wt"] = mdw
        d13["matroid_components"] = comps
        d13["is_indecomposable"] = indep
        out_13_8.write_text(json.dumps(d13, indent=2) + "\n")
        summary["sanity_13_8"] = {
            "n_bad": nb, "min_bad_wt": mcw, "min_bad_delta_wt": mdw,
            "dual_dmin": d13["dual_dmin"], "evals_per_sec": d13["evals_per_sec"],
            "total_evals": d13["total_evals"], "elapsed_sec": d13["elapsed_sec"],
            "family_best_bad": d13["family_best_bad"],
            "is_indecomposable": indep, "matroid_components": comps,
        }
        print(f"  [VERIFIED] [13,8]_7: n_bad={nb}, min_bad_wt={mcw} (delta_wt={mdw}), "
              f"dual_dmin={d13['dual_dmin']}, speed={d13['evals_per_sec']/1e6:.2f} M/s", flush=True)

        # 6. Frontier Strike 1: [18, 11]_7 (180s)
        print("\n=== STEP 6: FRONTIER STRIKE 1 [18, 11]_7 (180s, 16 threads, 4 families) ===", flush=True)
        out_18_11 = BASE_DIR / "best_18_11.json"
        run_cmd([
            str(BIN_PATH), "--mode", "search",
            "--d", "18", "--k", "11",
            "--seconds", "180", "--threads", "16",
            "--init", "-1", "--seed", "4001",
            "--t-min", "0.02", "--t-max", "2.2", "--soft-w", "5e-5",
            "--out", str(out_18_11)
        ], env=env)
        d18 = json.loads(out_18_11.read_text())
        nb, mcw, mdw, nchk = verify_exact_python(d18["A"])
        assert nb == d18["n_bad"], f"[18,11]_7 mismatch: py={nb} vs cpp={d18['n_bad']}"
        comps, indep = matroid_direct_sum_decomposition(d18["A"])
        d18["python_verified_n_bad"] = nb
        d18["python_verified_proj_count"] = nchk
        d18["python_verified_min_bad_wt"] = mcw
        d18["python_verified_min_bad_delta_wt"] = mdw
        d18["matroid_components"] = comps
        d18["is_indecomposable"] = indep
        out_18_11.write_text(json.dumps(d18, indent=2) + "\n")
        summary["frontier_18_11"] = {
            "n_bad": nb, "min_bad_wt": mcw, "min_bad_delta_wt": mdw,
            "dual_dmin": d18["dual_dmin"], "E_Lov": d18["E_Lov"],
            "evals_per_sec": d18["evals_per_sec"], "total_evals": d18["total_evals"],
            "elapsed_sec": d18["elapsed_sec"], "best_family": d18["best_family"],
            "family_best_bad": d18["family_best_bad"],
            "is_indecomposable": indep, "matroid_components": comps,
            "n_proj_checked": nchk,
        }
        if nb == 0:
            summary["world_record_breakthrough"] = True
            print("  *** [WORLD RECORD BREAKTHROUGH] [18,11]_7 n_bad == 0 VERIFIED OVER ALL 88,573 VECTORS! ***", flush=True)
        else:
            print(f"  [VERIFIED] [18,11]_7: n_bad={nb}, min_bad_wt={mcw} (delta_wt={mdw}), "
                  f"dual_dmin={d18['dual_dmin']}, speed={d18['evals_per_sec']/1e6:.2f} M/s, "
                  f"fam_best={d18['family_best_bad']}", flush=True)

        # 7. Frontier Strike 2: [23, 14]_7 (120s)
        print("\n=== STEP 7: FRONTIER STRIKE 2 [23, 14]_7 (120s, 16 threads, 4 families) ===", flush=True)
        out_23_14 = BASE_DIR / "best_23_14.json"
        run_cmd([
            str(BIN_PATH), "--mode", "search",
            "--d", "23", "--k", "14",
            "--seconds", "120", "--threads", "16",
            "--init", "-1", "--seed", "5001",
            "--t-min", "0.05", "--t-max", "3.0", "--soft-w", "1e-5",
            "--out", str(out_23_14)
        ], env=env)
        d23 = json.loads(out_23_14.read_text())
        nb, mcw, mdw, nchk = verify_exact_python(d23["A"])
        assert nb == d23["n_bad"], f"[23,14]_7 mismatch: py={nb} vs cpp={d23['n_bad']}"
        comps, indep = matroid_direct_sum_decomposition(d23["A"])
        d23["python_verified_n_bad"] = nb
        d23["python_verified_proj_count"] = nchk
        d23["python_verified_min_bad_wt"] = mcw
        d23["python_verified_min_bad_delta_wt"] = mdw
        d23["matroid_components"] = comps
        d23["is_indecomposable"] = indep
        out_23_14.write_text(json.dumps(d23, indent=2) + "\n")
        summary["frontier_23_14"] = {
            "n_bad": nb, "min_bad_wt": mcw, "min_bad_delta_wt": mdw,
            "dual_dmin": d23["dual_dmin"], "E_Lov": d23["E_Lov"],
            "evals_per_sec": d23["evals_per_sec"], "total_evals": d23["total_evals"],
            "elapsed_sec": d23["elapsed_sec"], "best_family": d23["best_family"],
            "family_best_bad": d23["family_best_bad"],
            "is_indecomposable": indep, "matroid_components": comps,
            "n_proj_checked": nchk,
        }
        if nb == 0:
            summary["world_record_breakthrough"] = True
            print("  *** [WORLD RECORD BREAKTHROUGH] [23,14]_7 n_bad == 0 VERIFIED OVER ALL 2,391,484 VECTORS! ***", flush=True)
        else:
            print(f"  [VERIFIED] [23,14]_7: n_bad={nb}, min_bad_wt={mcw} (delta_wt={mdw}), "
                  f"dual_dmin={d23['dual_dmin']}, speed={d23['evals_per_sec']/1e3:.2f} k/s, "
                  f"fam_best={d23['family_best_bad']}", flush=True)

        # Save consolidated summary
        out_summary = BASE_DIR / "linear_forge_out.json"
        out_summary.write_text(json.dumps(summary, indent=2) + "\n")
        print(f"\n=== ALL STEPS COMPLETE -> {out_summary} ===", flush=True)

    finally:
        # Strict cleanup of compiled binary & scratch files
        if BIN_PATH.exists():
            BIN_PATH.unlink()
            print(f"[CLEANUP] Deleted compiled binary {BIN_PATH}", flush=True)
        for p in SCR_DIR.glob("collect_*.json"):
            p.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
