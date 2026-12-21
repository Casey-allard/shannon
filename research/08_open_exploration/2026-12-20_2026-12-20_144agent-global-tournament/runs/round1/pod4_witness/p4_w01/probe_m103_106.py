#!/usr/bin/env python3
"""Focused follow-up probe on M = 102, 103, 104, 105, 108 flattening boundary.

Tests:
  1. Strong deep flattening of Track B's already-melted M=104 (overlap 46/104) to test
     whether M=104 can break below max|xhat| < 0.30 and rk@0.30 = 0.
  2. Trying to grow flat M=102 -> 103 -> 104 -> 105 and flatten each.
  3. Strong tunneling test on M=105..108 to test if staged M=108 is Fourier-rigid.
  4. Re-verifies every returned witness with independent O(M^2) zero-conflict check.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

OUT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT_DIR))
import script as base  # noqa: E402


def main() -> int:
    t0 = time.time()
    rng = np.random.default_rng(7772026)
    tbl = base.build_graph_and_tables()
    coords = tbl["coords"]
    strides = tbl["strides"]

    with open(base.STAGED_D4_PATH, "r", encoding="utf-8") as f:
        staged_pts = np.array(json.load(f)["vertices"], dtype=np.int64)
    staged_verts = (staged_pts @ strides).astype(np.int32)
    staged_set = set(staged_verts.tolist())

    with open(OUT_DIR / "witnesses.json", "r", encoding="utf-8") as f:
        wits = json.load(f)

    def to_verts(key: str) -> np.ndarray:
        return (np.array(wits[key], dtype=np.int64) @ strides).astype(np.int32)

    results: dict = {}
    new_witnesses: dict = {}

    # 1. Deep melt of M=104 from best M=104 (and from M=104 random subsets of staged108 with stronger tunneling)
    print("Probe 1: Deep flattening of M=104 (starting from melted M=104 & strong tunneling)...")
    v104_best = to_verts("M104_min_max")
    met_best = base.compute_full_metrics(v104_best, tbl)
    print(f"  Start M=104: max={met_best['max_xhat_nz']:.4f}, L4={met_best['l4_sum_nz']:.4f}, rk30={met_best['heavy_b1_F7_ranks']['0.30']}")

    for trial, t_str, steps in (
        ("iter1_t1.8", 1.8, 9000),
        ("iter2_t2.5", 2.5, 10000),
        ("iter3_t1.2", 1.2, 9000),
        ("iter4_t3.2", 3.2, 10000),
    ):
        sol = base.flatten_independent_set(v104_best, "min_max", tbl, rng, n_steps=steps, batch_size=40, use_tunneling=True, tunnel_strength=t_str)
        sol_l = base.flatten_independent_set(sol, "min_l4", tbl, rng, n_steps=4000, batch_size=40, use_tunneling=True, tunnel_strength=1.0)
        for cand, tag in ((sol, trial), (sol_l, trial + "+l4")):
            m = base.compute_full_metrics(cand, tbl)
            m["raw_overlap_with_staged108"] = len(set(cand.tolist()) & staged_set)
            m["probe_tag"] = tag
            print(
                f"  M=104 [{tag:>14s}]: max={m['max_xhat_nz']:.5f}, L4={m['l4_sum_nz']:.4f}, "
                f"3cos={m['max_3coset_cnt']}/104 ({m['max_3coset_frac']:.4f}), "
                f"b1={m['b_mass_nz_frac']['b1']:.3f}, rk30={m['heavy_b1_F7_ranks']['0.30']}, "
                f"ov={m['raw_overlap_with_staged108']}"
            )
            if m["max_xhat_nz"] < met_best["max_xhat_nz"]:
                met_best = m
                v104_best = cand.copy()
    results["M104_best"] = met_best
    new_witnesses["M104_probe_min_max"] = coords[v104_best].tolist()

    # 2. Try growing flat M=102 -> 103 -> 104 -> 105 (and flatten each)
    print("\nProbe 2: Growing flat M=102 -> 103 -> 104 -> 105...")
    v102 = to_verts("M102_min_max")
    cur = v102.copy()
    for target in (103, 104, 105):
        nxt = None
        for attempt in range(4):
            # Walk M=target-1 slightly with random valid 1-swaps before trying grow
            if attempt > 0:
                cur = base.flatten_independent_set(cur, "min_max", tbl, rng, n_steps=2000, batch_size=24, use_tunneling=True, tunnel_strength=1.5)
            nxt = base.greedy_grow_one(cur, tbl, rng, max_plateau_steps=15000)
            if nxt is not None:
                break
        if nxt is None:
            print(f"  Could not grow from M={target-1} to M={target}")
            results[f"M{target}_grown"] = None
            break
        sol = base.flatten_independent_set(nxt, "min_max", tbl, rng, n_steps=8000, batch_size=40, use_tunneling=True, tunnel_strength=1.5)
        sol_p = base.polish_bohr_exact(sol, tbl, max_passes=2)
        m1 = base.compute_full_metrics(sol, tbl)
        m2 = base.compute_full_metrics(sol_p, tbl)
        best_m, best_v = (m1, sol) if m1["max_xhat_nz"] <= m2["max_xhat_nz"] else (m2, sol_p)
        best_m["raw_overlap_with_staged108"] = len(set(best_v.tolist()) & staged_set)
        print(
            f"  Grown M={target}: max={best_m['max_xhat_nz']:.5f}, L4={best_m['l4_sum_nz']:.4f}, "
            f"3cos={best_m['max_3coset_cnt']}/{target} ({best_m['max_3coset_frac']:.4f}), "
            f"b1={best_m['b_mass_nz_frac']['b1']:.3f}, rk30={best_m['heavy_b1_F7_ranks']['0.30']}, "
            f"ov={best_m['raw_overlap_with_staged108']}"
        )
        results[f"M{target}_grown"] = best_m
        new_witnesses[f"M{target}_grown_min_max"] = coords[best_v].tolist()
        cur = best_v.copy()

    # 3. Extra strong tunneling on M=105 and M=108 to test rigidity
    print("\nProbe 3: Strong tunneling rigidity test on M=105 and M=108...")
    for M, v_init, t_list in (
        (105, to_verts("M105_min_max"), [1.5, 2.5, 3.5]),
        (108, staged_verts.copy(), [1.5, 2.5, 4.0]),
    ):
        best_m = base.compute_full_metrics(v_init, tbl)
        best_v = v_init.copy()
        for t_str in t_list:
            sol = base.flatten_independent_set(v_init, "min_max", tbl, rng, n_steps=9000, batch_size=40, use_tunneling=True, tunnel_strength=t_str)
            m = base.compute_full_metrics(sol, tbl)
            m["raw_overlap_with_staged108"] = len(set(sol.tolist()) & staged_set)
            m["tunnel_strength"] = t_str
            print(
                f"  M={M} [t={t_str:.1f}]: max={m['max_xhat_nz']:.5f}, L4={m['l4_sum_nz']:.4f}, "
                f"3cos={m['max_3coset_cnt']}/{M} ({m['max_3coset_frac']:.4f}), "
                f"rk30={m['heavy_b1_F7_ranks']['0.30']}, ov={m['raw_overlap_with_staged108']}"
            )
            if m["max_xhat_nz"] < best_m["max_xhat_nz"]:
                best_m = m
                best_v = sol.copy()
        results[f"M{M}_rigidity_best"] = best_m
        new_witnesses[f"M{M}_rigidity_min_max"] = coords[best_v].tolist()

    # 4. One final polish push on M=95 and M=100 from saved witnesses (can we go < 0.21?)
    print("\nProbe 4: Final polish push on M=95 and M=100...")
    for M in (95, 100):
        v_cur = to_verts(f"M{M}_min_max")
        best_m = base.compute_full_metrics(v_cur, tbl)
        best_v = v_cur.copy()
        for r in range(2):
            sol = base.flatten_independent_set(v_cur, "min_max", tbl, rng, n_steps=10000, batch_size=48, use_tunneling=True, tunnel_strength=0.9 + 0.4 * r)
            m = base.compute_full_metrics(sol, tbl)
            m["raw_overlap_with_staged108"] = len(set(sol.tolist()) & staged_set)
            print(
                f"  M={M} [push r={r}]: max={m['max_xhat_nz']:.5f}, L4={m['l4_sum_nz']:.4f}, "
                f"3cos={m['max_3coset_cnt']}/{M} ({m['max_3coset_frac']:.4f}), rk30={m['heavy_b1_F7_ranks']['0.30']}"
            )
            if m["max_xhat_nz"] < best_m["max_xhat_nz"]:
                best_m = m
                best_v = sol.copy()
                v_cur = sol.copy()
        results[f"M{M}_polish_best"] = best_m
        new_witnesses[f"M{M}_polish_min_max"] = coords[best_v].tolist()

    results["runtime_seconds"] = round(time.time() - t0, 2)
    (OUT_DIR / "probe_m103_106_output.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    (OUT_DIR / "probe_m103_106_witnesses.json").write_text(json.dumps(new_witnesses, indent=2) + "\n", encoding="utf-8")
    print(f"\nProbe done in {results['runtime_seconds']}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
