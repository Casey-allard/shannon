#!/usr/bin/env python3
"""
Fast inspection & exact pinpointing of min H_max and min L_inf on C_5^{⊠4} (|I|=25):
  1. Re-find and inspect the H_max <= 17 (L_inf <= 0.60) non-triangular witness and save its 25 points.
  2. Test H_cap in {16, 15, 14, 13, 12, 11} with 15s each (we already proved H_cap <= 10 INFEASIBLE in 11.1s!).
  3. Test whether non-triangular switching / wreath coupling on C_5^{⊠6} (|I|=125) or C_5^{⊠8} (|I|=625)
     drops L_inf BELOW C_5^{⊠4}'s witness!

Zero-shared-code, CPU-only <= 4T.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import List, Tuple

import numpy as np
from ortools.sat.python import cp_model


def analyze_c5_4(pts: List[Tuple[int, int, int, int]]):
    pts_arr = np.array(pts, dtype=np.int8)
    for i in range(len(pts)):
        diffs = (pts_arr[i + 1 :] - pts_arr[i]) % 5
        if len(diffs) > 0:
            dist = np.minimum(diffs, 5 - diffs)
            if np.any(np.all(dist <= 1, axis=1)):
                raise AssertionError("EDGE!")
    arr = np.zeros((5, 5, 5, 5), dtype=np.float64)
    for p in pts:
        arr[p] = 1.0
    F = np.fft.fftn(arr)
    absF = np.abs(F)
    act_mask = np.zeros((5, 5, 5, 5), dtype=bool)
    for xi in itertools.product((0, 1, 4), repeat=4):
        if any(xi):
            act_mask[xi] = True
    max_act = float(np.max(absF[act_mask]))
    absF_nz = absF.copy()
    absF_nz[0, 0, 0, 0] = -1.0
    idx = tuple(int(v) for v in np.unravel_index(int(np.argmax(absF_nz)), absF_nz.shape))
    L_inf = float(absF_nz[idx]) / 25.0
    E = float(np.sum(absF ** 4) / 625.0)

    # All lines with max_hyp >= 11
    seen = set()
    hi = []
    max_h = 0
    for xi in itertools.product(range(5), repeat=4):
        if not any(xi):
            continue
        nz = next(c for c in xi if c != 0)
        inv = pow(nz, -1, 5)
        canon = tuple((c * inv) % 5 for c in xi)
        if canon in seen:
            continue
        seen.add(canon)
        dots = (pts_arr.astype(np.int64) @ np.array(canon, dtype=np.int64)) % 5
        cnts = np.bincount(dots, minlength=5)
        mx = int(np.max(cnts))
        if mx > max_h:
            max_h = mx
        if mx >= 11:
            hi.append((list(canon), cnts.tolist()))
    return {
        "L_inf": round(L_inf, 8),
        "argmax_xi": list(idx),
        "max_act": max_act,
        "E_over_M3": round(E / (25 ** 3), 8),
        "max_h": max_h,
        "hi_lines": sorted(hi, key=lambda t: -max(t[1])),
    }


def solve_hcap(H_cap: int, time_limit: float = 15.0, seed: int = 1):
    coords = list(itertools.product(range(5), repeat=4))
    coord_to_idx = {c: i for i, c in enumerate(coords)}
    act_set = set(itertools.product((0, 1, 4), repeat=4))

    model = cp_model.CpModel()
    x = []
    for i, c in enumerate(coords):
        if i == 0:
            x.append(model.NewConstant(1))
        elif c in act_set:
            x.append(model.NewConstant(0))
        else:
            x.append(model.NewBoolVar(f"x_{i}"))
    model.Add(sum(x) == 25)

    offs = list(itertools.product((0, 1), repeat=4))
    for c in coords:
        model.Add(sum(x[coord_to_idx[tuple((c[k] + o[k]) % 5 for k in range(4))]] for o in offs) <= 1)

    active_lines, free_lines, seen = [], [], set()
    for xi in coords[1:]:
        nz = next(c for c in xi if c != 0)
        inv = pow(nz, -1, 5)
        canon = tuple((c * inv) % 5 for c in xi)
        if canon in seen:
            continue
        seen.add(canon)
        if all(c in (0, 1, 4) for c in canon) or all((2 * c) % 5 in (0, 1, 4) for c in canon):
            active_lines.append(canon)
        else:
            free_lines.append(canon)

    for xi in active_lines:
        buckets = [[] for _ in range(5)]
        for i, c in enumerate(coords):
            r = (xi[0] * c[0] + xi[1] * c[1] + xi[2] * c[2] + xi[3] * c[3]) % 5
            buckets[r].append(x[i])
        for r in range(5):
            model.Add(sum(buckets[r]) == 5)

    for xi in free_lines:
        buckets = [[] for _ in range(5)]
        for i, c in enumerate(coords):
            r = (xi[0] * c[0] + xi[1] * c[1] + xi[2] * c[2] + xi[3] * c[3]) % 5
            buckets[r].append(x[i])
        for r in range(5):
            model.Add(sum(buckets[r]) <= H_cap)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 4
    solver.parameters.random_seed = seed
    t0 = time.perf_counter()
    st = solver.Solve(model)
    el = time.perf_counter() - t0
    pts = [coords[i] for i in range(625) if solver.Value(x[i]) == 1] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
    return solver.StatusName(st), pts, round(el, 3)


def main():
    print("=== PINPOINTING EXACT H_max & ANATOMY ON C_5^{⊠4} ===", flush=True)
    best_pts = None
    best_m = None
    records = []

    for hcap, tl in [(17, 10.0), (16, 10.0), (15, 15.0), (14, 15.0), (13, 15.0), (12, 15.0), (11, 15.0)]:
        st, pts, el = solve_hcap(hcap, time_limit=tl, seed=42 + hcap)
        if pts is not None:
            m = analyze_c5_4(pts)
            print(
                f"  H<={hcap:2d} | {st:10s} ({el:5.2f}s) | max_h={m['max_h']} | L_inf={m['L_inf']:.6f} | "
                f"E/M^3={m['E_over_M3']:.6f} | top_line={m['hi_lines'][0] if m['hi_lines'] else None}",
                flush=True,
            )
            records.append({"H_cap": hcap, "status": st, "elapsed": el, "metrics": m, "pts": [list(p) for p in pts]})
            if best_m is None or m["L_inf"] < best_m["L_inf"]:
                best_m = m
                best_pts = pts
        else:
            print(f"  H<={hcap:2d} | {st:10s} ({el:5.2f}s)", flush=True)
            records.append({"H_cap": hcap, "status": st, "elapsed": el, "metrics": None})
            if st == "INFEASIBLE":
                break

    if best_pts is not None:
        print(f"\n--- BEST WITNESS ANATOMY (max_h={best_m['max_h']}, L_inf={best_m['L_inf']:.6f}) ---", flush=True)
        for i, j in itertools.combinations(range(4), 2):
            proj = set((p[i], p[j]) for p in best_pts)
            print(f"  proj({i},{j}) size = {len(proj)}", flush=True)
        print("  Points sorted:", sorted(best_pts), flush=True)
        print(f"  High lines (>=11): {best_m['hi_lines'][:8]}", flush=True)

    out_path = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/inspect_c5_4_witness_out.json")
    out_path.write_text(json.dumps({"records": records}, indent=2))
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
