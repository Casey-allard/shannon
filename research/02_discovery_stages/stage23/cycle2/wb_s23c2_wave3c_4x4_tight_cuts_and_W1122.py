#!/usr/bin/env python3
"""
Stage 23 Cycle 2 — Wedge B (Wave 3C: Ultra-Tight 4x4 (<=38) & 6x2 (<=29) Even-by-Even Cuts on 686v Waveguides!):
Key Discovery from Wave 3B:
  Even-by-even cross-slices avoid the odd-band boundary burst:
    - On W_{(1,2,3,-1)}({0,3}): 4x4 (ax=2, ax=1, 224v) = 38 OPT (2.17s) => slashes LP(W_{0123}) from 78.4 -> 66.5!
    - On W_{(1,2,3,-1)}({0,3}): 6x2 (ax=2, ax=1, 168v) = 29 OPT (1.44s) => alpha(6-band) <= 101!
Here we:
  1. Test 6x2 (168v) and 4x4 (224v) on W_{(1,1,2,2)}({0,4}) (ax=2, ax=3 both have coeff 2!) to push <= 115 -> <= 112/114!
  2. Test 2x6 (ax=2, ax=1) and 4x6 (ax=2, ax=1, 336v, WITH 4x4<=38 cuts injected!) on W_{(1,2,3,-1)}({0,3}):
     note alpha(4x6) <= 53 immediately proves alpha(4-band) <= 61 => alpha(W) <= 106 (killing M=108 & M=107)!
  3. Strike 4-band [16, 15, 16, 15] on W_{(1,2,3,-1)}({0,3}) with ALL tight even-by-even cuts
     (4x4(e_1)<=38, 4x4(e_0,e_3)<=40, 4x2(e_0,e_1,e_3)<=20, 2-band(e_2)<=31) in CP-SAT + HiGHS!
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


BOX4 = list(product((0, 1), repeat=4))


def c7_adj(a, b):
    return a != b and all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(4))


def box4_cliques(pts):
    si = {p: i for i, p in enumerate(pts)}
    clqs = sorted({tuple(sorted(si[q] for b in BOX4 for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in si))
                   for p in product(range(7), repeat=4)} - {()})
    return [c for c in clqs if len(c) >= 2]


def solve_sub_with_cuts(sub, cuts=None, pin_slices=None, gswap=False, target_min=None, tl=45.0):
    clqs = box4_cliques(sub)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(sub))]
    for c in clqs: m.AddAtMostOne(x[u] for u in c)
    if cuts:
        for idxs, ub in cuts:
            if len(idxs) > ub:
                m.Add(sum(x[i] for i in idxs) <= ub)
    if pin_slices:
        for sl, req in pin_slices.items():
            m.Add(sum(x[i] for i, p in enumerate(sub) if p[2] == sl) == req)
    if gswap:
        m.Add(sum(p[0]*x[i] for i, p in enumerate(sub) if p[2] == 0) <= sum(((-p[3])%7)*x[i] for i, p in enumerate(sub) if p[2] == 0))
    if target_min is not None:
        m.Add(sum(x) >= target_min)
    else:
        m.Maximize(sum(x))
    s = cp_model.CpSolver(); s.parameters.num_search_workers = 8; s.parameters.max_time_in_seconds = tl
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue())) if (target_min is None and st in (cp_model.OPTIMAL, cp_model.FEASIBLE)) else -1
    ub = int(math.floor(s.BestObjectiveBound() + 1e-6)) if (target_min is None and st in (cp_model.OPTIMAL, cp_model.FEASIBLE)) else -1
    return s.StatusName(st), val, ub, round(s.WallTime(), 2)


def main():
    t0 = time.time()
    out = {}

    # 1. W_{(1,1,2,2)}({0,4}) EVEN x EVEN cross-slices (pushing <= 115 -> <= 112/114!)
    print("=== 1. W_{(1,1,2,2)}({0,4}) EVEN x EVEN CROSS-SLICES (ax=3 x ax=2) ===", flush=True)
    W1122 = [p for p in product(range(7), repeat=4) if (p[0] + p[1] + 2*p[2] + 2*p[3]) % 7 in (0, 4)]
    res1122 = []
    for k3, k2, tl in [(6, 2, 20.0), (4, 4, 25.0), (6, 4, 40.0)]:
        sub = [p for p in W1122 if p[3] < k3 and p[2] < k2]
        # Inject smaller cuts if k3=6, k2=4 (inject 4x4 and 6x2 shifts!)
        cuts = []
        if k3 == 6 and k2 == 4:
            ub62 = next(r["ub"] for r in res1122 if r["k3"] == 6 and r["k2"] == 2)
            ub44 = next(r["ub"] for r in res1122 if r["k3"] == 4 and r["k2"] == 4)
            for s2 in range(3): cuts.append(([i for i, p in enumerate(sub) if p[2] in (s2, s2+1)], ub62))
            for s3 in range(3): cuts.append(([i for i, p in enumerate(sub) if p[3] in (s3, s3+1, s3+2, s3+3)], ub44))
        st, val, ub, sec = solve_sub_with_cuts(sub, cuts=cuts, tl=tl)
        imp_k3 = (7 * ub) // k2 if ub > 0 else -1
        imp_W = (7 * imp_k3) // k3 if imp_k3 > 0 else -1
        print(f"  [W_1122_04 {k3}x{k2} n={len(sub):3d}] {st:8s} val={val:2d}, ub={ub:2d} => alpha({k3}-band)<={imp_k3:2d} => alpha(W)<={imp_W:3d} ({sec}s)", flush=True)
        res1122.append({"k3": k3, "k2": k2, "n": len(sub), "status": st, "val": val, "ub": ub, "implied_W": imp_W, "sec": sec})
    out["W_1122_04_even_even"] = res1122

    # 2. W_{(1,2,3,-1)}({0,3}): 4x6 (ax=2 x ax=1, 336v) WITH 4x4<=38 & 4x2<=20 cuts injected!
    print("\n=== 2. W_{(1,2,3,-1)}({0,3}) 4x6 (336v) & 4x4-REINFORCED 4-BAND [16,15,16,15] ===", flush=True)
    W = [p for p in product(range(7), repeat=4) if (p[0] + 2*p[1] + 3*p[2] - p[3]) % 7 in (0, 3)]
    # First certify 4x4 (ax=2, ax=1) = 38 OPT, 4x2 (ax=2, ax=1) = 20 OPT, 4x4 (ax=2, ax=0) = 40 OPT, 4x2 (ax=2, ax=0) = 20 OPT
    # Now build 4x6: p[2] in 0..3, p[1] in 0..5 (336v)!
    sub46 = [p for p in W if p[2] < 4 and p[1] < 6]
    cuts46 = []
    # Inject 4x4 <= 38 on p[1] in {0..3}, {1..4}, {2..5}
    for s1 in range(3):
        cuts46.append(([i for i, p in enumerate(sub46) if s1 <= p[1] < s1 + 4], 38))
    # Inject 4x2 <= 20 on p[1] in {s1, s1+1} for s1=0..4, AND on p[0], p[3] mod 7!
    for s1 in range(5):
        cuts46.append(([i for i, p in enumerate(sub46) if p[1] in (s1, s1 + 1)], 20))
    for ax in (0, 3):
        for sh in range(7):
            cuts46.append(([i for i, p in enumerate(sub46) if p[ax] in (sh, (sh + 1) % 7)], 20))
    # Inject 2x6 <= 29 on p[2] in {0,1}, {1,2}, {2,3}! Wait: 2x6 (p[2] in {0,1}, p[1] in 0..5) <= alpha(2-band)=31 (and let's check exact 2x6 <= 29? Wait: 6x2 was p[2]<6, p[1]<2 = 29, NOT p[2]<2, p[1]<6! Check exact 2x6 first!)
    sub26 = [p for p in W if p[2] < 2 and p[1] < 6]
    st26, v26, ub26, s26 = solve_sub_with_cuts(sub26, tl=20.0)
    print(f"  [W_123m1_03 2x6 (p2<2, p1<6) n={len(sub26)}] {st26:8s} val={v26}, ub={ub26} ({s26}s)", flush=True)
    for s2 in range(3):
        cuts46.append(([i for i, p in enumerate(sub46) if p[2] in (s2, s2 + 1)], ub26))
    st46, v46, ub46, s46 = solve_sub_with_cuts(sub46, cuts=cuts46, tl=60.0)
    imp4_46 = (7 * ub46) // 6 if ub46 > 0 else -1
    impW_46 = (7 * imp4_46) // 4 if imp4_46 > 0 else -1
    print(f"  [W_123m1_03 4x6 (p2<4, p1<6) n={len(sub46)} + {len(cuts46)} cuts] {st46:8s} val={v46}, ub={ub46} => alpha(4-band)<={imp4_46} => alpha(W)<={impW_46} ({s46}s)", flush=True)

    # 3. 4-band [16, 15, 16, 15] (376v) WITH ALL 4x4 (<=38 on ax=1, <=40 on ax=0,3) + 4x2 (<=20) + 2x6 (<=ub26) cuts!
    sub4 = [p for p in W if p[2] < 4 and p != (0, 0, 0, 0) and not c7_adj(p, (0, 0, 0, 0))]
    cuts4 = []
    # 4x4 <= 38 on ax=1 (7 shifts) and <= 40 on ax=0, 3 (14 shifts)
    for ax, ub44 in [(1, 38), (0, 40), (3, 40)]:
        for sh in range(7):
            Bs = {(sh + k) % 7 for k in range(4)}
            idxs = [i for i, p in enumerate(sub4) if p[ax] in Bs]
            cuts4.append((idxs, ub44 - (1 if 0 in Bs else 0)))
    # 4x2 <= 20 on ax=0, 1, 3 (21 shifts)
    for ax in (0, 1, 3):
        for sh in range(7):
            Bs = {sh, (sh + 1) % 7}
            idxs = [i for i, p in enumerate(sub4) if p[ax] in Bs]
            cuts4.append((idxs, 20 - (1 if 0 in Bs else 0)))
    # 4x6 <= ub46 on ax=1 (7 shifts)
    if ub46 > 0:
        for sh in range(7):
            Bs = {(sh + k) % 7 for k in range(6)}
            idxs = [i for i, p in enumerate(sub4) if p[1] in Bs]
            cuts4.append((idxs, ub46 - (1 if 0 in Bs else 0)))
    st_f, _, _, s_f = solve_sub_with_cuts(sub4, cuts=cuts4, pin_slices={0: 15, 1: 15, 2: 16, 3: 15}, gswap=True, tl=90.0)
    print(f"  [W_123m1_03 4-band [16,15,16,15] + {len(cuts4)} EVEN-EVEN CUTS (LP<=66.5!)] -> {st_f} ({s_f}s)", flush=True)

    out["W_123m1_03_even_even"] = {
        "b_2x6": {"status": st26, "val": v26, "ub": ub26, "sec": s26},
        "b_4x6": {"status": st46, "val": v46, "ub": ub46, "implied_4band": imp4_46, "implied_W": impW_46, "sec": s46},
        "pinned_4band_reinforced": {"status": st_f, "n_cuts": len(cuts4), "sec": s_f},
    }

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_wave3c_4x4_tight_cuts_and_W1122.json"
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 3C in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
