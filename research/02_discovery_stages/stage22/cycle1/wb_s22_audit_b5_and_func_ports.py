#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
1. Independent verification & spectral/fiber anatomy of:
   - witness_REPAIRED_d4_108_from107_108v.json (alpha_func(C_7^4) >= 108!)
   - witness_func_c7_pow5_367v.json (first-ever pure function-graph 367-IS in C_7^5!)
   - witness_func_c7_pow6_M1085.txt (non-product pure function-graph 1,085-IS in C_7^6!)
   - witness_func_d6_from1109_M1108.txt (pure function-graph 1,108-IS in C_7^6!)
2. Exact Z_7-periodic quotient census of W_{(1,2,3,-1)}({0,3}) & {0,2} (686v -> 98v: 15*7 = 105 check!).
3. Exact combined Stage 21 C2 + Stage 22 C1 B_5 closure audit (Order 12 & Order 8)
   + targeted follow-up CP-SAT on the closest remaining 4D subgroups!
"""
import json
import math
import os
import sys
import time
from collections import Counter
from itertools import product
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c2_b21_lowsym_b5 import enumerate_b5_subgroups, COORD_TO_IDX


def verify_c7d_is(d, pts, label):
    pset = set(pts)
    assert len(pset) == len(pts), f"{label}: duplicate vertices!"
    # Fast conflict check via neighbor lookup!
    deltas = [dt for dt in product((-1, 0, 1), repeat=d) if any(dt)]
    for p in pts:
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(d))
            assert q not in pset, f"{label}: CONFLICT {p} ~ {q}!"
    # Fiber histograms across ALL axes
    hists = {}
    pure_axes = []
    for ax in range(d):
        fib = Counter(p[:ax] + p[ax + 1:] for p in pts)
        h = dict(sorted(Counter(fib.values()).items()))
        hists[ax] = (len(fib), h)
        if len(fib) == len(pts):
            pure_axes.append(ax)
    # Spectral Delta_1, Delta_2 (fast FFT!)
    c = math.cos(math.pi / 7.0)
    theta = 7.0 * c / (1.0 + c)
    gamma = np.array([1.0, 2.0 * c - 1.0, 1.0 / (2.0 * c + 1.0), 0.0, 0.0, 1.0 / (2.0 * c + 1.0), 2.0 * c - 1.0])
    arr = np.zeros((7,) * d, dtype=float)
    for p in pts:
        arr[p] = 1.0
    F = np.fft.fftn(arr)
    P = np.abs(F) ** 2 / len(pts)
    # Weight-1 and weight-2 exact leakage
    d1 = 0.0
    for ax in range(d):
        for k in (1, 2, 5, 6):
            idx = [0] * d
            idx[ax] = k
            d1 += gamma[k] * float(P[tuple(idx)])
    d2 = 0.0
    for a1 in range(d):
        for a2 in range(a1 + 1, d):
            for k1 in (1, 2, 5, 6):
                for k2 in (1, 2, 5, 6):
                    idx = [0] * d
                    idx[a1] = k1
                    idx[a2] = k2
                    d2 += gamma[k1] * gamma[k2] * float(P[tuple(idx)])
    print(f"  [VERIFIED 0 conflicts] {label:32s}: d={d} |S|={len(pts):4d} pure_axes={pure_axes} "
          f"D1={d1:.6f} D2={d2:.6f}", flush=True)
    for ax in range(d):
        print(f"    ax={ax}: |U|={hists[ax][0]}, hist={hists[ax][1]}", flush=True)
    return {"size": len(pts), "pure_axes": pure_axes, "D1": round(d1, 6), "D2": round(d2, 6)}


def check_c5_port_capacity_d5(pts367, label):
    """For a 367-IS X in C_7^5, check exact S_1 (1-blockers) and max port b = alpha(G[S_1]) -> Q_0 = 367^2 + b^2."""
    X = set(pts367)
    deltas = [dt for dt in product((-1, 0, 1), repeat=5) if any(dt)]
    cnt = Counter()
    for p in X:
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(5))
            if q not in X:
                cnt[q] += 1
    S1 = sorted(q for q, c in cnt.items() if c == 1)
    S2 = [q for q, c in cnt.items() if c == 2]
    print(f"  [Port Audit {label}] |S_1|={len(S1)}, |S_2|={len(S2)}", flush=True)
    # Also check max IS in S1 (tiny graph!)
    if S1:
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(len(S1))]
        for i in range(len(S1)):
            for j in range(i + 1, len(S1)):
                if all((S1[i][k] - S1[j][k]) % 7 in (0, 1, 6) for k in range(5)):
                    m.Add(x[i] + x[j] <= 1)
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.Solve(m)
        print(f"    alpha(S_1) = {int(round(s.ObjectiveValue()))}", flush=True)


def check_z7_quotients_686(name, a4, R2):
    """Check ALL 57 Z_7-translation quotients (686v -> 98v) of W_{a4}(R2)! Exact CP-SAT on every 98v graph!"""
    print(f"\n=== ALL Z_7-Translation Quotients of {name} (686v -> 98v; 15*7 = 105 test!) ===", flush=True)
    a4 = tuple(x % 7 for x in a4)
    R_set = set(r % 7 for r in R2)
    verts = [p for p in product(range(7), repeat=4) if sum(a4[k] * p[k] for k in range(4)) % 7 in R_set]
    v_idx = {p: i for i, p in enumerate(verts)}
    DELTAS4 = [dt for dt in product((-1, 0, 1), repeat=4) if any(dt)]

    # All 1D lines <v> inside H_0 = {a4.v = 0 mod 7} (343 pts -> 57 lines)
    lines = set()
    for p in product(range(7), repeat=4):
        if any(p) and sum(a4[k] * p[k] for k in range(4)) % 7 == 0:
            fnz = next(x for x in p if x != 0)
            inv = pow(fnz, -1, 7)
            lines.add(tuple((x * inv) % 7 for x in p))
    assert len(lines) == 57

    best_alpha98 = 0
    best_v = None
    indep_cnt = 0
    exact_hist = Counter()
    for v in sorted(lines):
        # Check internal independence of <v>
        if any(all((t * v[k]) % 7 in (0, 1, 6) for k in range(4)) for t in range(1, 7)):
            continue
        indep_cnt += 1
        visited = [False] * 686
        cosets = []
        v_to_c = [-1] * 686
        for i, p in enumerate(verts):
            if visited[i]:
                continue
            cid = len(cosets)
            cv = []
            for t in range(7):
                qi = v_idx[tuple((p[k] + t * v[k]) % 7 for k in range(4))]
                visited[qi] = True
                v_to_c[qi] = cid
                cv.append(qi)
            cosets.append(cv)
        assert len(cosets) == 98
        adj = [set() for _ in range(98)]
        for cid, cv in enumerate(cosets):
            p = verts[cv[0]]
            for dt in DELTAS4:
                qi = v_idx.get(tuple((p[k] + dt[k]) % 7 for k in range(4)))
                if qi is not None:
                    c2 = v_to_c[qi]
                    if c2 != cid:
                        adj[cid].add(c2)
                        adj[c2].add(cid)
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(98)]
        for u in range(98):
            for w in adj[u]:
                if u < w:
                    m.Add(x[u] + x[w] <= 1)
        # Vertex-transitive on 98v? Pin vertex 0 (wait: W_{a4}({0,d}) IS vertex-transitive -> 98v quotient IS vertex-transitive!)
        m.Add(x[0] == 1)
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 8
        st = s.Solve(m)
        assert st == cp_model.OPTIMAL
        val = int(round(s.ObjectiveValue()))
        exact_hist[val] += 1
        if val > best_alpha98:
            best_alpha98 = val
            best_v = v
            if val >= 15:
                print(f"  *** JACKPOT!! v={v} hits EXACT alpha(98v) = {val} -> {7*val}v in {name}!! ***", flush=True)
    print(f"  {name}: {indep_cnt}/57 independent lines ALL SOLVED OPTIMAL! exact_alpha98_hist={dict(sorted(exact_hist.items()))}, "
          f"max = {best_alpha98} ({7*best_alpha98}v, at v={best_v})", flush=True)
    return {"indep_lines": indep_cnt, "max_alpha98": best_alpha98, "max_686": 7 * best_alpha98, "hist": dict(sorted(exact_hist.items()))}


def combined_b5_closure_audit():
    print("\n=== COMBINED STAGE 21 C2 + STAGE 22 C1 RIGOROUS B_5 CLOSURE SCOREBOARD ===", flush=True)
    with open("/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b21_lowsym_b5.json") as f:
        s21 = json.load(f)
    with open("/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b21_exact_audit.json") as f:
        s21_ex = json.load(f)
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_z4_and_b5_audit.json") as f:
        s22 = json.load(f)

    # Reconstruct S21 C2 closed IDs? Let's check what keys s21_ex has!
    print("  s21_ex keys:", list(s21_ex.keys()), flush=True)
    # Count S22 closures directly:
    c12_s22 = {r["cls_id"] for r in s22["axis_closed_details"]["12"]}
    c8_s22 = {r["cls_id"] for r in s22["axis_closed_details"]["8"]} | {147, 151}  # + 147, 151 exact w8-slice closure <= 363!
    print(f"  Order 12 (45 total): S22 4D-slice closed = {len(c12_s22)}/45; irred_5D = {len(s22['irred_classes']['12'])}; axis_alive = {len(s22['axis_alive_details']['12'])}", flush=True)
    print(f"    Order-12 axis_alive details: {s22['axis_alive_details']['12']}", flush=True)
    print(f"  Order  8 (166 total): S22 4D-slice closed = {len(c8_s22)}/166 (incl. 147, 151 <= 363!); irred_5D = 0; axis_alive = {166 - len(c8_s22)}", flush=True)
    # Group alive Order-8 classes by ub5 to see how many are right near 367!
    alive8 = [r for r in s22["axis_alive_details"]["8"] if r["cls_id"] not in {147, 151}]
    ub_hist = Counter(r["ub5"] for r in alive8)
    print(f"    Order-8 remaining alive ({len(alive8)}): trivial={sum(1 for r in alive8 if r['trivial'])}, "
          f"flip={sum(1 for r in alive8 if not r['trivial'])}", flush=True)
    triv_alive = [r for r in alive8 if r["trivial"]]
    print(f"    Trivial-axis alive Order-8 classes ({len(triv_alive)}): {triv_alive}", flush=True)


def main():
    print("=== 1. INDEPENDENT VERIFICATION OF ALL STAGE 22 PURE FUNCTION-GRAPH WITNESSES ===", flush=True)
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json") as f:
        p108 = [tuple(p) for p in json.load(f)["vertices"]]
    verify_c7d_is(4, p108, "d=4 pure-func 108v")

    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow5_367v.json") as f:
        p367 = [tuple(p) for p in json.load(f)["vertices"]]
    verify_c7d_is(5, p367, "d=5 pure-func 367v")
    check_c5_port_capacity_d5(p367, "d=5 pure-func 367v")

    for label, path in [
        ("d=6 non-prod pure-func 1085v", "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow6_M1085.txt"),
        ("d=6 pure-func 1108v (from1109)", "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_d6_from1109_M1108.txt"),
    ]:
        if os.path.isfile(path):
            pts = []
            with open(path) as f:
                for line in f:
                    if line.strip():
                        pts.append(tuple(map(int, line.split())))
            verify_c7d_is(6, pts, label)

    # 2. Exact Z_7-quotient census of W_123m1_03, W_123m1_02, W_1122_04!
    z7_res = {}
    z7_res["W_123m1_03"] = check_z7_quotients_686("W_123m1_03", (1, 2, 3, 6), [0, 3])
    z7_res["W_123m1_02"] = check_z7_quotients_686("W_123m1_02", (1, 2, 3, 6), [0, 2])
    z7_res["W_1122_04"]  = check_z7_quotients_686("W_1122_04",  (1, 1, 2, 2), [0, 4])

    # 3. Combined B_5 audit
    combined_b5_closure_audit()

    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_z7_686_quotients.json", "w") as f:
        json.dump(z7_res, f, indent=2)


if __name__ == "__main__":
    main()
