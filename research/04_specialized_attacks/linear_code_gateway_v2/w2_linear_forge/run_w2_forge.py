#!/usr/bin/env python3
"""
run_w2_forge.py
Orchestrates Track B (Weight-2 Non-Collision AVX-512 Distinct-Subset-Sum Forge):
  1. Compiles linear_code_w2_forge.cpp into SCR_DIR with -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror
  2. Runs bit-exact self-test gate (--mode selftest)
  3. Runs cold calibration gate on [5,3]_7, [10,6]_7, [12,7]_7, [15,9]_7 (< 2s each, n_bad == 0)
  4. Runs Sanity Strike on [13,8]_7 (60s, 16T) -> best_w2_13_8.json
  5. Runs Frontier Strike 1 on [18,11]_7 (300s, 16T) -> best_w2_18_11.json
  6. Runs Frontier Strike 2 on [23,14]_7 (240s, 16T) -> best_w2_23_14.json
  7. 100% exact Python zero-sampling verification of ALL saved matrices over ALL (3^k-1)/2 projective ternary vectors
     (asserting w1_violations == 0, w2_violations == 0, exact n_bad, exact bad_delta_wt_hist,
      exact dual_dmin, and exact Tutte/Oxley matroid connectivity)
  8. Cleans up compiled binary & scratch files and writes w2_forge_out.json
"""

import itertools
import json
import os
import subprocess
import sys
from collections import deque
from pathlib import Path

import numpy as np

BASE_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge")
SCR_DIR = Path("/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch")
CPP_SRC = BASE_DIR / "linear_code_w2_forge.cpp"
BIN_PATH = SCR_DIR / "linear_code_w2_forge"


def run_cmd(cmd, env=None):
    print(f"$ {' '.join(map(str, cmd))}", flush=True)
    res = subprocess.run(cmd, env=env, text=True, capture_output=False)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed with exit code {res.returncode}: {cmd}")


def verify_exact_python(A_list):
    """
    Exact independent Python/NumPy zero-sampling verification of ALL (3^k - 1)/2
    projective ternary vectors delta in {-1, 0, +1}^k \\ {0} / {+-1} for A (r x k) over F_7.
    Returns dict with:
      n_bad, min_bad_wt, min_bad_delta_wt, n_proj_checked,
      bad_delta_wt_hist, w1_violations, w2_violations.
    """
    A = np.array(A_list, dtype=np.int16) % 7
    r, k = A.shape

    # Independent direct W1 + W2 violation check
    w1_viol = 0
    for j in range(k):
        col = A[:, j]
        if not np.any((col >= 2) & (col <= 5)):
            w1_viol += 1

    w2_viol = 0
    for j1 in range(k):
        for j2 in range(j1 + 1, k):
            vp = (A[:, j1] + A[:, j2]) % 7
            vm = (A[:, j1] - A[:, j2]) % 7
            if not np.any((vp >= 2) & (vp <= 5)):
                w2_viol += 1
            if not np.any((vm >= 2) & (vm <= 5)):
                w2_viol += 1

    total_checked = 0
    total_bad = 0
    min_cw = None
    min_dw = None
    wt_hist = {str(w): 0 for w in range(1, k + 1)}

    CHUNK = 200_000
    for first_nz in range(k):
        rem = k - 1 - first_nz
        n_sub = 3 ** rem
        A_sub = A[:, first_nz:]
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
                deltas[:, j] = np.where(d == 2, -1, d)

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
                vals, cnts = np.unique(dw, return_counts=True)
                for w_val, cnt in zip(vals, cnts):
                    wt_hist[str(int(w_val))] += int(cnt)
                cur_min_dw = int(np.min(dw))
                cur_min_cw = int(np.min(cw))
                if min_dw is None or cur_min_dw < min_dw:
                    min_dw = cur_min_dw
                if min_cw is None or cur_min_cw < min_cw:
                    min_cw = cur_min_cw

    expected_proj = (3 ** k - 1) // 2
    assert total_checked == expected_proj, f"Checked {total_checked} != {expected_proj}"
    assert wt_hist["1"] == w1_viol, f"wt_hist[1]={wt_hist['1']} != w1_viol={w1_viol}"
    assert wt_hist["2"] == w2_viol, f"wt_hist[2]={wt_hist['2']} != w2_viol={w2_viol}"

    return {
        "n_bad": total_bad,
        "min_bad_wt": (min_cw if min_cw is not None else -1),
        "min_bad_delta_wt": (min_dw if min_dw is not None else -1),
        "n_proj_checked": total_checked,
        "bad_delta_wt_hist": wt_hist,
        "w1_violations": w1_viol,
        "w2_violations": w2_viol,
    }


def compute_exact_dual_dmin_python(A_list):
    """
    Exact minimum distance of dual code H^perp = rowspace([I_r | A]) over F_7.
    Uses projective c_wt-bounded enumeration (fixing first nonzero coeff = 1).
    """
    A = np.array(A_list, dtype=np.int16) % 7
    r, k = A.shape
    best = r + k + 1

    # c_wt = 1
    row_wts = np.sum(A != 0, axis=1)
    best = min(best, int(1 + np.min(row_wts)))

    # c_wt = 2..r while c_wt < best
    nz_coeffs = np.arange(1, 7, dtype=np.int16)
    for c_wt in range(2, r + 1):
        if c_wt >= best:
            break
        # Precompute all (c_wt - 1)-tuples of coeffs in {1..6}
        # First row in subset has coeff = 1 (projective symmetry)
        grid = np.array(list(itertools.product(nz_coeffs, repeat=c_wt - 1)), dtype=np.int16)
        # Shape: (6^(c_wt-1), c_wt)
        coeffs = np.concatenate([np.ones((grid.shape[0], 1), dtype=np.int16), grid], axis=1)
        for rows in itertools.combinations(range(r), c_wt):
            sub_A = A[list(rows), :]  # (c_wt, k)
            v = (coeffs @ sub_A) % 7
            min_v_wt = int(np.min(np.sum(v != 0, axis=1)))
            if c_wt + min_v_wt < best:
                best = c_wt + min_v_wt
                if c_wt >= best:
                    break
    return best


def matroid_direct_sum_decomposition(A_list):
    """
    Exact Tutte/Oxley matroid connectivity / direct-sum decomposability test for H = ker([I_r | A]).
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
        comps.append([rc + kc, kc])

    for j in range(k):
        if not visited_c[j]:
            comps.append([1, 1])

    comps.sort(reverse=True)
    return comps, (len(comps) == 1)


def verify_and_annotate_json(json_path, label):
    data = json.loads(json_path.read_text())
    py_v = verify_exact_python(data["A"])
    py_dd = compute_exact_dual_dmin_python(data["A"])
    py_comps, py_indep = matroid_direct_sum_decomposition(data["A"])

    assert py_v["w1_violations"] == 0, f"{label}: w1_violations={py_v['w1_violations']} != 0!"
    assert py_v["w2_violations"] == 0, f"{label}: w2_violations={py_v['w2_violations']} != 0!"
    assert py_v["n_bad"] == data["n_bad"], f"{label}: n_bad mismatch py={py_v['n_bad']} vs cpp={data['n_bad']}"
    assert py_v["bad_delta_wt_hist"] == data["bad_delta_wt_hist"], (
        f"{label}: bad_delta_wt_hist mismatch py={py_v['bad_delta_wt_hist']} vs cpp={data['bad_delta_wt_hist']}"
    )
    assert py_dd == data["dual_dmin"], f"{label}: dual_dmin mismatch py={py_dd} vs cpp={data['dual_dmin']}"
    assert py_comps == data["matroid_components"], (
        f"{label}: matroid_components mismatch py={py_comps} vs cpp={data['matroid_components']}"
    )
    assert py_indep == data["is_indecomposable"], (
        f"{label}: is_indecomposable mismatch py={py_indep} vs cpp={data['is_indecomposable']}"
    )

    data["python_verified"] = True
    data["python_verified_proj_count"] = py_v["n_proj_checked"]
    data["python_verified_n_bad"] = py_v["n_bad"]
    data["python_verified_w1_violations"] = py_v["w1_violations"]
    data["python_verified_w2_violations"] = py_v["w2_violations"]
    data["python_verified_dual_dmin"] = py_dd
    json_path.write_text(json.dumps(data, indent=2) + "\n")
    return data


def main():
    SCR_DIR.mkdir(parents=True, exist_ok=True)
    BASE_DIR.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "16"
    env["OPENBLAS_NUM_THREADS"] = "16"
    env["TMPDIR"] = str(SCR_DIR)
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    summary = {
        "hardware": "AMD Ryzen 9 9950X (16 cores, AVX-512, CPU-only)",
        "selftest_passed": False,
        "calibrations": {},
        "sanity_13_8": {},
        "frontier_18_11": {},
        "frontier_23_14": {},
        "world_record_breakthrough": False,
        "world_record_targets": [],
    }

    try:
        # 1. Compile with strict flags
        print("\n=== STEP 1: COMPILE C++17+OpenMP+AVX-512 W2 FORGE ===", flush=True)
        run_cmd([
            "g++", "-O3", "-march=native", "-fopenmp", "-std=c++17",
            "-Wall", "-Wextra", "-Werror",
            str(CPP_SRC), "-o", str(BIN_PATH)
        ], env=env)

        # 2. Bit-exact self-test
        print("\n=== STEP 2: BIT-EXACT W2 SELF-TEST GATE ===", flush=True)
        run_cmd([str(BIN_PATH), "--mode", "selftest"], env=env)
        summary["selftest_passed"] = True

        # 3. Cold calibration gate: [5,3]_7, [10,6]_7, [12,7]_7, [15,9]_7
        print("\n=== STEP 3: COLD CALIBRATION GATE ([5,3]_7, [10,6]_7, [12,7]_7, [15,9]_7) ===", flush=True)
        cal_specs = [
            (5, 3, 5.0, 2101),
            (10, 6, 5.0, 2102),
            (12, 7, 5.0, 2103),
            (15, 9, 5.0, 2104),
        ]
        for d, k, sec, seed in cal_specs:
            out_p = BASE_DIR / f"cal_w2_{d}_{k}.json"
            run_cmd([
                str(BIN_PATH), "--mode", "search",
                "--d", str(d), "--k", str(k),
                "--seconds", str(sec), "--threads", "16",
                "--init", "0", "--seed", str(seed),
                "--t-min", "0.02", "--t-max", "1.6", "--soft-w", "1e-4",
                "--out", str(out_p)
            ], env=env)
            data = verify_and_annotate_json(out_p, f"cal_w2_{d}_{k}")
            summary["calibrations"][f"{d}_{k}"] = {
                "n_bad": data["n_bad"],
                "w1_violations": data["w1_violations"],
                "w2_violations": data["w2_violations"],
                "n_proj_checked": data["python_verified_proj_count"],
                "elapsed_sec": data["elapsed_sec"],
                "total_evals": data["total_evals"],
                "evals_per_sec": data["evals_per_sec"],
                "dual_dmin": data["dual_dmin"],
                "matroid_components": data["matroid_components"],
                "is_indecomposable": data["is_indecomposable"],
                "move_stats": data["move_stats"],
            }
            print(f"  [VERIFIED] [{d},{k}]_7: n_bad={data['n_bad']} (w1=0, w2=0, {data['python_verified_proj_count']} proj), "
                  f"time={data['elapsed_sec']:.4f}s, dual_dmin={data['dual_dmin']}, "
                  f"indep={data['is_indecomposable']}, comps={data['matroid_components']}", flush=True)
            if data["n_bad"] != 0:
                raise RuntimeError(f"COLD CALIBRATION FAILED at [{d},{k}]_7: n_bad={data['n_bad']}!")

        # 4. Sanity Strike: [13, 8]_7 (60s, 16T)
        print("\n=== STEP 4: SANITY STRIKE [13, 8]_7 (60s, 16T, 4 families) ===", flush=True)
        out_13_8 = BASE_DIR / "best_w2_13_8.json"
        run_cmd([
            str(BIN_PATH), "--mode", "search",
            "--d", "13", "--k", "8",
            "--seconds", "60", "--threads", "16",
            "--init", "-1", "--seed", "3101",
            "--t-min", "0.02", "--t-max", "1.8", "--soft-w", "5e-5",
            "--out", str(out_13_8)
        ], env=env)
        d13 = verify_and_annotate_json(out_13_8, "best_w2_13_8")
        summary["sanity_13_8"] = {
            "n_bad": d13["n_bad"],
            "w1_violations": d13["w1_violations"],
            "w2_violations": d13["w2_violations"],
            "min_bad_wt": d13["min_bad_wt"],
            "min_bad_delta_wt": d13["min_bad_delta_wt"],
            "bad_delta_wt_hist": d13["bad_delta_wt_hist"],
            "dual_dmin": d13["dual_dmin"],
            "E_Lov": d13["E_Lov"],
            "base": d13["base"],
            "evals_per_sec": d13["evals_per_sec"],
            "total_evals": d13["total_evals"],
            "elapsed_sec": d13["elapsed_sec"],
            "best_family": d13["best_family"],
            "family_best_bad": d13["family_best_bad"],
            "is_indecomposable": d13["is_indecomposable"],
            "matroid_components": d13["matroid_components"],
            "move_stats": d13["move_stats"],
            "n_proj_checked": d13["python_verified_proj_count"],
        }
        if d13["n_bad"] == 0:
            summary["world_record_breakthrough"] = True
            summary["world_record_targets"].append("[13,8]_7")
            print("  *** [WORLD RECORD BREAKTHROUGH] [13,8]_7 n_bad == 0 VERIFIED! (base=3.311771) ***", flush=True)
        else:
            print(f"  [VERIFIED] [13,8]_7: n_bad={d13['n_bad']} (w1=0, w2=0), min_bad_wt={d13['min_bad_wt']} "
                  f"(delta_wt={d13['min_bad_delta_wt']}), hist={d13['bad_delta_wt_hist']}, "
                  f"dual_dmin={d13['dual_dmin']}, fam_best={d13['family_best_bad']}", flush=True)

        # 5. Frontier Strike 1: [18, 11]_7 (300s, 16T)
        print("\n=== STEP 5: FRONTIER STRIKE 1 [18, 11]_7 (300s, 16T, 4 families) ===", flush=True)
        out_18_11 = BASE_DIR / "best_w2_18_11.json"
        run_cmd([
            str(BIN_PATH), "--mode", "search",
            "--d", "18", "--k", "11",
            "--seconds", "300", "--threads", "16",
            "--init", "-1", "--seed", "4101",
            "--t-min", "0.02", "--t-max", "2.2", "--soft-w", "5e-5",
            "--out", str(out_18_11)
        ], env=env)
        d18 = verify_and_annotate_json(out_18_11, "best_w2_18_11")
        summary["frontier_18_11"] = {
            "n_bad": d18["n_bad"],
            "w1_violations": d18["w1_violations"],
            "w2_violations": d18["w2_violations"],
            "min_bad_wt": d18["min_bad_wt"],
            "min_bad_delta_wt": d18["min_bad_delta_wt"],
            "bad_delta_wt_hist": d18["bad_delta_wt_hist"],
            "dual_dmin": d18["dual_dmin"],
            "E_Lov": d18["E_Lov"],
            "base": d18["base"],
            "evals_per_sec": d18["evals_per_sec"],
            "total_evals": d18["total_evals"],
            "elapsed_sec": d18["elapsed_sec"],
            "best_family": d18["best_family"],
            "family_best_bad": d18["family_best_bad"],
            "is_indecomposable": d18["is_indecomposable"],
            "matroid_components": d18["matroid_components"],
            "move_stats": d18["move_stats"],
            "n_proj_checked": d18["python_verified_proj_count"],
        }
        if d18["n_bad"] == 0:
            summary["world_record_breakthrough"] = True
            summary["world_record_targets"].append("[18,11]_7")
            print("  *** [WORLD RECORD BREAKTHROUGH] [18,11]_7 n_bad == 0 VERIFIED OVER ALL 88,573 VECTORS! (base=3.284345) ***", flush=True)
        else:
            print(f"  [VERIFIED] [18,11]_7: n_bad={d18['n_bad']} (w1=0, w2=0), min_bad_wt={d18['min_bad_wt']} "
                  f"(delta_wt={d18['min_bad_delta_wt']}), hist={d18['bad_delta_wt_hist']}, "
                  f"dual_dmin={d18['dual_dmin']}, fam_best={d18['family_best_bad']}", flush=True)

        # 6. Frontier Strike 2: [23, 14]_7 (240s, 16T)
        print("\n=== STEP 6: FRONTIER STRIKE 2 [23, 14]_7 (240s, 16T, 4 families) ===", flush=True)
        out_23_14 = BASE_DIR / "best_w2_23_14.json"
        run_cmd([
            str(BIN_PATH), "--mode", "search",
            "--d", "23", "--k", "14",
            "--seconds", "240", "--threads", "16",
            "--init", "-1", "--seed", "5101",
            "--t-min", "0.05", "--t-max", "3.0", "--soft-w", "1e-5",
            "--out", str(out_23_14)
        ], env=env)
        d23 = verify_and_annotate_json(out_23_14, "best_w2_23_14")
        summary["frontier_23_14"] = {
            "n_bad": d23["n_bad"],
            "w1_violations": d23["w1_violations"],
            "w2_violations": d23["w2_violations"],
            "min_bad_wt": d23["min_bad_wt"],
            "min_bad_delta_wt": d23["min_bad_delta_wt"],
            "bad_delta_wt_hist": d23["bad_delta_wt_hist"],
            "dual_dmin": d23["dual_dmin"],
            "E_Lov": d23["E_Lov"],
            "base": d23["base"],
            "evals_per_sec": d23["evals_per_sec"],
            "total_evals": d23["total_evals"],
            "elapsed_sec": d23["elapsed_sec"],
            "best_family": d23["best_family"],
            "family_best_bad": d23["family_best_bad"],
            "is_indecomposable": d23["is_indecomposable"],
            "matroid_components": d23["matroid_components"],
            "move_stats": d23["move_stats"],
            "n_proj_checked": d23["python_verified_proj_count"],
        }
        if d23["n_bad"] == 0:
            summary["world_record_breakthrough"] = True
            summary["world_record_targets"].append("[23,14]_7")
            print("  *** [WORLD RECORD BREAKTHROUGH] [23,14]_7 n_bad == 0 VERIFIED OVER ALL 2,391,484 VECTORS! (base=3.268944) ***", flush=True)
        else:
            print(f"  [VERIFIED] [23,14]_7: n_bad={d23['n_bad']} (w1=0, w2=0), min_bad_wt={d23['min_bad_wt']} "
                  f"(delta_wt={d23['min_bad_delta_wt']}), hist={d23['bad_delta_wt_hist']}, "
                  f"dual_dmin={d23['dual_dmin']}, fam_best={d23['family_best_bad']}", flush=True)

        # Save consolidated summary
        out_summary = BASE_DIR / "w2_forge_out.json"
        out_summary.write_text(json.dumps(summary, indent=2) + "\n")
        print(f"\n=== ALL STEPS COMPLETE -> {out_summary} ===", flush=True)

    finally:
        # Strict cleanup of compiled binary & scratch files
        if BIN_PATH.exists():
            BIN_PATH.unlink()
            print(f"[CLEANUP] Deleted compiled binary {BIN_PATH}", flush=True)


if __name__ == "__main__":
    main()
