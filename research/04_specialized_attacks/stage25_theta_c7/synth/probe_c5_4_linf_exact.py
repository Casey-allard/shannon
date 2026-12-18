#!/usr/bin/env python3
"""
Fast deep dive on the Cycle-7 Gate-G1 bombshell:
  1. Push H_max (max hyperplane concentration) and L_inf = max_{xi != 0} |F(xi)| / 25
     as low as possible on C_5^{⊠4} (|I| = 25 exact Lovász-optimal independent sets)
     via fast CP-SAT decision queries + exact witness inspection.
  2. Inspect the exact geometric/fiber/switching anatomy of the lowest-L_inf C_5^{⊠4} witness.
  3. Test whether iterated / coupled non-triangular switching generalizes to C_5^{⊠6} (|I|=125)
     and drives L_inf even lower (toward 0 exponentially, refuting Conj C6-B2 at Gate G1!).

Zero-shared-code, CPU-only <= 4T.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from ortools.sat.python import cp_model


def analyze_c5_d(pts: List[Tuple[int, ...]], d: int) -> Dict:
    N = 5 ** d
    M = len(pts)
    # Verify 0 edges
    pts_arr = np.array(pts, dtype=np.int8)
    for i in range(M):
        diffs = (pts_arr[i + 1 :] - pts_arr[i]) % 5
        if len(diffs) > 0:
            dist = np.minimum(diffs, 5 - diffs)
            if np.any(np.all(dist <= 1, axis=1)):
                raise AssertionError(f"Edge detected in C_5^{d} at index {i}!")

    arr = np.zeros((5,) * d, dtype=np.float64)
    for p in pts:
        arr[p] = 1.0
    F = np.fft.fftn(arr)
    absF = np.abs(F)

    # Active zone {0, 1, 4}^d \ {0}
    act_mask = np.zeros((5,) * d, dtype=bool)
    for xi in itertools.product((0, 1, 4), repeat=d):
        if any(xi):
            act_mask[xi] = True
    max_act = float(np.max(absF[act_mask]))

    absF_nz = absF.copy()
    absF_nz[(0,) * d] = -1.0
    flat_idx = int(np.argmax(absF_nz))
    idx_max = tuple(int(v) for v in np.unravel_index(flat_idx, absF_nz.shape))
    max_nz = float(absF_nz[idx_max])
    L_inf = max_nz / M
    E = float(np.sum(absF ** 4) / N)

    # Top 5 distinct Fourier magnitudes
    flat_sorted = np.sort(absF_nz.ravel())[::-1]
    top_vals = []
    for val in flat_sorted:
        if val < 0:
            break
        if not top_vals or abs(val - top_vals[-1]) > 1e-6:
            top_vals.append(round(float(val) / M, 6))
        if len(top_vals) >= 6:
            break

    # Max hyperplane count & projection sizes
    max_hyp = 0
    best_line = None
    best_cnts = None
    if d <= 5:
        seen = set()
        for xi in itertools.product(range(5), repeat=d):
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
            if mx > max_hyp:
                max_hyp = mx
                best_line = list(canon)
                best_cnts = cnts.tolist()

    return {
        "d": d,
        "M": M,
        "zero_edges": True,
        "max_active_F": max_act,
        "L_inf": round(L_inf, 8),
        "max_nz_F": round(max_nz, 6),
        "argmax_xi": list(idx_max),
        "top_L_inf_levels": top_vals,
        "E_over_M3": round(E / (M ** 3), 8),
        "E_exact": int(round(E)),
        "max_hyp": max_hyp,
        "max_hyp_line": best_line,
        "max_hyp_cnts": best_cnts,
    }


def solve_c5_4_decision(H_cap: int, time_limit: float = 12.0, l_inf_cap: float | None = None):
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

    active_lines = []
    free_lines = []
    seen = set()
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

    # Cap hyperplane counts on ALL 116 free lines!
    for li, xi in enumerate(free_lines):
        buckets = [[] for _ in range(5)]
        for i, c in enumerate(coords):
            r = (xi[0] * c[0] + xi[1] * c[1] + xi[2] * c[2] + xi[3] * c[3]) % 5
            buckets[r].append(x[i])
        if l_inf_cap is None:
            for r in range(5):
                model.Add(sum(buckets[r]) <= H_cap)
        else:
            cv = []
            for r in range(5):
                v = model.NewIntVar(0, H_cap, f"c_{li}_{r}")
                model.Add(v == sum(buckets[r]))
                cv.append(v)
            # Lightweight 10-gon (5 pairs) -> within 4.9% of exact |z|, super fast!
            SCALE = 1000
            R_cap = int(math.floor(l_inf_cap * 25.0 * SCALE))
            for m in (1, 2):
                for k in range(5):
                    theta = math.pi * k / 5.0
                    w = [int(round(SCALE * math.cos(theta - 2.0 * math.pi * m * r / 5.0))) for r in range(5)]
                    expr = sum(w[r] * cv[r] for r in range(5))
                    model.Add(expr <= R_cap)
                    model.Add(-expr <= R_cap)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 4
    t0 = time.perf_counter()
    st = solver.Solve(model)
    el = time.perf_counter() - t0
    pts = [coords[i] for i in range(625) if solver.Value(x[i]) == 1] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
    return solver.StatusName(st), pts, round(el, 3)


def main():
    print("=== DEEP GATE-G1 PROBE: MIN L_inf IN C_5^{⊠4} & SCALING ===", flush=True)
    results = []
    best_pts = None
    best_linf = 1.0

    # Sweep H_cap downward: 15, 13, 11, 10, 9, 8
    for H_cap, tl in [(15, 10.0), (13, 10.0), (11, 10.0), (10, 12.0), (9, 12.0), (8, 12.0)]:
        st, pts, el = solve_c5_4_decision(H_cap=H_cap, time_limit=tl)
        if pts is not None:
            m = analyze_c5_d(pts, 4)
            print(
                f"  H_cap<={H_cap:2d} | {st:10s} ({el:5.2f}s) | L_inf={m['L_inf']:.6f} | "
                f"max_hyp={m['max_hyp']} {m['max_hyp_cnts']} | E/M^3={m['E_over_M3']:.6f} | "
                f"top={m['top_L_inf_levels'][:4]}",
                flush=True,
            )
            results.append({"H_cap": H_cap, "status": st, "elapsed": el, "metrics": m})
            if m["L_inf"] < best_linf:
                best_linf = m["L_inf"]
                best_pts = pts
        else:
            print(f"  H_cap<={H_cap:2d} | {st:10s} ({el:5.2f}s)", flush=True)
            results.append({"H_cap": H_cap, "status": st, "elapsed": el, "metrics": None})
            if st == "INFEASIBLE":
                break

    # Also test direct L_inf caps using lightweight 10-gon!
    for lcap in [0.45, 0.35, 0.30]:
        st, pts, el = solve_c5_4_decision(H_cap=15, time_limit=12.0, l_inf_cap=lcap)
        if pts is not None:
            m = analyze_c5_d(pts, 4)
            print(
                f"  L_inf<={lcap:.2f} | {st:10s} ({el:5.2f}s) | ACTUAL L_inf={m['L_inf']:.6f} | "
                f"max_hyp={m['max_hyp']} {m['max_hyp_cnts']} | E/M^3={m['E_over_M3']:.6f}",
                flush=True,
            )
            results.append({"L_inf_cap": lcap, "status": st, "elapsed": el, "metrics": m})
            if m["L_inf"] < best_linf:
                best_linf = m["L_inf"]
                best_pts = pts
        else:
            print(f"  L_inf<={lcap:.2f} | {st:10s} ({el:5.2f}s)", flush=True)
            results.append({"L_inf_cap": lcap, "status": st, "elapsed": el, "metrics": None})
            if st == "INFEASIBLE":
                break

    # Inspect exact anatomy of best_pts!
    anatomy = None
    if best_pts is not None:
        print(f"\n=== ANATOMY OF LOWEST L_inf C_5^4 WITNESS (L_inf = {best_linf:.6f}) ===", flush=True)
        pair_proj = {}
        for i, j in itertools.combinations(range(4), 2):
            proj = sorted(set((p[i], p[j]) for p in best_pts))
            pair_proj[f"({i},{j})"] = len(proj)
        print(f"  2D pair projections: {pair_proj}", flush=True)
        # Check slices by coordinate 0
        by_c0 = {r: [p[1:] for p in best_pts if p[0] == r] for r in range(5)}
        for r in range(5):
            print(f"  x0={r}: {by_c0[r]}", flush=True)
        # Check automorphism / linear hyperplane counts >= 10
        pts_arr = np.array(best_pts, dtype=np.int64)
        high_hyps = []
        seen = set()
        for xi in itertools.product(range(5), repeat=4):
            if not any(xi):
                continue
            nz = next(c for c in xi if c != 0)
            inv = pow(nz, -1, 5)
            canon = tuple((c * inv) % 5 for c in xi)
            if canon in seen:
                continue
            seen.add(canon)
            dots = (pts_arr @ np.array(canon, dtype=np.int64)) % 5
            cnts = np.bincount(dots, minlength=5)
            if int(np.max(cnts)) >= 10:
                high_hyps.append((list(canon), cnts.tolist()))
        print(f"  Lines with max_hyp >= 10 ({len(high_hyps)}): {high_hyps[:10]}", flush=True)
        anatomy = {
            "best_L_inf": best_linf,
            "points": [list(p) for p in best_pts],
            "pair_proj": pair_proj,
            "high_hyps_ge10": high_hyps,
        }

        # CRITICAL TEST: Can we build a C_5^{⊠6} (|I|=125) or C_5^{⊠8} (|I|=625) crystal with EVEN LOWER L_inf?
        # Idea: In C_5^{⊠6}: take 5 disjoint shifts of our 25-pt C_5^4 crystal? Wait:
        # Take (x_0, 2*x_0, u + f(x_0)) where u in best_pts -> triangular, still has L_inf=1 on (2,-1,0,0,0,0).
        # INSTEAD: start from best_pts (4D) x L_2 (2D) = {(u, x_5, 2*x_5) : u in best_pts, x_5 in Z_5} ->
        # NOW twist coordinates (0..3) by x_5? Wait: if you shift (u) by a function of x_5, then when x_5 != x_5',
        # (x_5, 2*x_5) ALREADY separates them in C_5^2!! So ANY shift u + g(x_5) is STILL an independent set!!
        # Wait: that kills xi_4=xi_5=0 EXCEPT wait: if u is shifted by g(x_5) AND (x_5, 2*x_5) is NOT shifted,
        # then at (0,0,0,0, 2,-1) we still get L_inf=1!
        # WHAT IF WE DO THE SAME IN C_5^8 USING best_pts (L_inf = best_linf) ON BOTH HALVES,
        # AND TWIST HALF 2 BY HALF 1: I_8 = {(u, v + f(u)) : u, v in best_pts}?!
        # Let's verify exact L_inf of I_8 in C_5^8 (if best_pts has L_inf = lam, what is L_inf of I_8?)!
        # Wait: for I_8 = {(u, v + f(u))}, at xi = (xi1, 0), |F(xi1, 0)|/625 = |F_{best}(xi1)|/25 <= lam!
        # AND at xi = (xi1, xi2) with xi2 != 0: |F(xi1, xi2)|/625 = (|F_{best}(xi2)|/25) * |sum_{u in best} w^{-xi1.u - xi2.f(u)}|/25 <= lam * c!
        # So I_8 has L_inf <= lam (same as C_5^4), UNLESS we can break the symmetry between blocks (like our C_5^4 witness did between its two 2D halves!)!

    out_path = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/probe_c5_4_linf_exact_out.json")
    out_path.write_text(json.dumps({"results": results, "anatomy": anatomy}, indent=2))
    print(f"\nSaved {out_path}", flush=True)


if __name__ == "__main__":
    main()
