#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
CLOSED-CYCLE SLICE-WINDOW BOOTSTRAP for Exact-Theta Waveguides:
  - W_{(1,2,3,-1)}({0,3}) (686v, [99, 108]; proving <= 104 => alpha(H_{(1,1,2,2,3)}) <= 364 < 367!)
  - W_{(1,2,3,-1)}({0,2}) (686v, [100, 108])

Key Exact Algebraic Lemma:
  For any IS S of size M on the 7-cycle of slices s_0,...,s_6 with 2-band cap b2 = 31:
    - M = s_t + (s_{t+1}+s_{t+2}) + (s_{t+3}+s_{t+4}) + (s_{t+5}+s_{t+6}) <= s_t + 3*b2  =>  s_t >= M - 93!
    - M = s_t + s_{t+1} + (s_{t+2}+s_{t+3}) + (s_{t+4}+s_{t+5}) + s_{t+6} <= s_t + 2*(b2 - s_t) + 2*b2 = 4*b2 - s_t  =>  s_t <= 124 - M!
  So M >= 105 IMMEDIATELY forces EVERY slice s_t in [12, 19]!
  This completely destroys the open-band loophole (which packed [28, 0, 28] = 56 on B_3 and [28, 3, 3, 28] = 62 on B_4)!
  Even stronger: ANY k-band (k=2,3,4,5,6) of S satisfies:
    sum_{j=0}^{k-1} s_{t+j} <= alpha_{[lo,hi]}(B_k)  AND  sum_{j=0}^{k-1} s_{t+j} >= M - alpha_{[lo,hi]}(B_{7-k})!
  We iterate this exact bootstrap on B_3 (294v), B_4 (392v), B_5 (490v), B_6 (588v) for target M = 105 (and 104..101)!
"""
import json
import time
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


def build_waveguide(d, a, R):
    a = tuple(x % 7 for x in a)
    R_set = set(r % 7 for r in R)
    verts = [p for p in product(range(7), repeat=d) if sum(a[k] * p[k] for k in range(d)) % 7 in R_set]
    n = len(verts)
    v_idx = {p: i for i, p in enumerate(verts)}
    adj = [set() for _ in range(n)]
    deltas = [dt for dt in product((-1, 0, 1), repeat=d) if any(dt)]
    for i, p in enumerate(verts):
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(d))
            j = v_idx.get(q)
            if j is not None and j > i:
                adj[i].add(j)
                adj[j].add(i)
    return verts, v_idx, adj


def enumerate_maximal_cliques(adj):
    n = len(adj)
    adj_bits = [0] * n
    for u in range(n):
        b = 0
        for v in adj[u]:
            b |= (1 << v)
        adj_bits[u] = b
    cliques = []

    def bk(R_list, P, X):
        if P == 0 and X == 0:
            if len(R_list) >= 2:
                cliques.append(tuple(sorted(R_list)))
            return
        PX = P | X
        best_u, best_c = -1, -1
        tmp = PX
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            c = (P & adj_bits[u]).bit_count()
            if c > best_c:
                best_c = c
                best_u = u
        cand = P & ~adj_bits[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            bk(R_list + [v], P & adj_bits[v], X & adj_bits[v])
            P &= ~lsb
            X |= lsb

    bk([], (1 << n) - 1, 0)
    return cliques


def solve_windowed_band(verts, adj, special_ax, width, s_lo, s_hi, cap2=31, extra_band_bounds=None, max_time=45.0, workers=8):
    """Exact CP-SAT for max IS on width consecutive slices x_{special_ax} in {0..width-1}
    subject to s_lo <= |S cap slice_r| <= s_hi for EVERY r in 0..width-1,
    AND s_r + s_{r+1} <= cap2, AND optional (w, lo_w, hi_w) sub-band bounds!"""
    sub = [i for i, p in enumerate(verts) if p[special_ax] < width]
    g2l = {v: i for i, v in enumerate(sub)}
    n = len(sub)
    sub_adj = [set() for _ in range(n)]
    for i, u in enumerate(sub):
        for v in adj[u]:
            j = g2l.get(v)
            if j is not None:
                sub_adj[i].add(j)
    cliques = enumerate_maximal_cliques(sub_adj)

    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    for cl in cliques:
        m.AddAtMostOne([x[i] for i in cl])

    slices = [[] for _ in range(width)]
    for i, u in enumerate(sub):
        slices[verts[u][special_ax]].append(x[i])

    for r in range(width):
        m.Add(sum(slices[r]) >= s_lo)
        m.Add(sum(slices[r]) <= s_hi)
    for r in range(width - 1):
        m.Add(sum(slices[r]) + sum(slices[r + 1]) <= cap2)
    if extra_band_bounds:
        for w, b_lo, b_hi in extra_band_bounds:
            if w < width:
                for r in range(width - w + 1):
                    expr = sum(v for k in range(w) for v in slices[r + k])
                    if b_lo is not None:
                        m.Add(expr >= b_lo)
                    if b_hi is not None:
                        m.Add(expr <= b_hi)

    # Also add other-axis 2-band caps <= 32 inside sub? Let's keep model pure & fast first (add only if needed).
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = max_time
    st = s.Solve(m)
    sn = s.StatusName(st)
    val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(np.floor(s.BestObjectiveBound() + 1e-6)) if st != cp_model.INFEASIBLE else -1
    prof = [sum(s.Value(v) for v in slices[r]) for r in range(width)] if val >= 0 else []
    return {"status": sn, "val": val, "ub": ub, "time": round(s.WallTime(), 3), "profile": prof}


def bootstrap_waveguide(name, a4, R2, special_ax, M_target=105):
    print(f"\n============================================================", flush=True)
    print(f"CLOSED-CYCLE BOOTSTRAP: {name}  testing |S| >= {M_target}", flush=True)
    print(f"============================================================", flush=True)
    verts, _, adj = build_waveguide(4, a4, R2)
    cap2 = 31

    # Exact linear bounds on slice sizes from M_target & cap2 = 31:
    s_lo = M_target - 3 * cap2   # 105 - 93 = 12
    s_hi = 4 * cap2 - M_target   # 124 - 105 = 19
    print(f"  Exact 7-cycle slice bounds for M >= {M_target} (cap2={cap2}): s_t in [{s_lo}, {s_hi}]", flush=True)

    # Exact lower bound on any 2-band: M = B_2(0,1) + B_2(2,3) + B_2(4,5) + s_6 <= B_2(0,1) + 62 + s_hi
    # => B_2 >= M - 62 - s_hi = 2*M - 186! For M=105: B_2 >= 24!
    b2_lo = M_target - 2 * cap2 - s_hi
    print(f"  Exact 2-band window: [{b2_lo}, {cap2}]", flush=True)

    extra = [(2, b2_lo, cap2)]
    results = {"name": name, "M_target": M_target, "s_lo": s_lo, "s_hi": s_hi, "bands": {}}

    # Test B_3 (294v), B_4 (392v), B_5 (490v)!
    for w, tlim in [(3, 45.0), (4, 60.0), (5, 60.0)]:
        r = solve_windowed_band(verts, adj, special_ax, w, s_lo, s_hi, cap2=cap2, extra_band_bounds=extra, max_time=tlim, workers=8)
        imp_g = (7 * r["ub"]) // w if r["ub"] >= 0 else -1
        print(f"  [Windowed {w}-band, s in [{s_lo},{s_hi}]] {r['status']} val={r['val']} ub={r['ub']} "
              f"prof={r['profile']} (t={r['time']}s) -> implied global <= {imp_g}", flush=True)
        results["bands"][w] = r
        results["bands"][w]["implied_global_ub"] = imp_g
        if imp_g >= 0 and imp_g < M_target:
            print(f"  *** BOOM!! CONTRADICTION AT {w}-BAND!! PROVES alpha({name}) <= {M_target - 1}!! ***", flush=True)
            results["PROVEN_UB"] = M_target - 1
            return results
        if r["ub"] >= 0:
            # Also update s_lo / s_hi if w=3 gives tighter bound!
            # Wait: M = s_0 + B_3(1,2,3) + B_3(4,5,6) <= s_0 + 2*B3_ub => s_0 >= M - 2*B3_ub!
            if w == 3:
                new_slo = max(s_lo, M_target - 2 * r["ub"])
                if new_slo > s_lo:
                    print(f"    -> Tightened s_lo: {s_lo} -> {new_slo}!", flush=True)
                    s_lo = new_slo
            extra.append((w, None, r["ub"]))

    # Also test FULL CLOSED 7-CYCLE 686v CP-SAT directly with exact forced slice window s_t in [s_lo, s_hi]
    # + ALL maximal cliques + ALL 2-band/3-band/4-band cuts + symmetry breaking (pin slice 0 to be max slice s_0 >= s_t)!
    print(f"\n  Testing FULL CLOSED 7-CYCLE 686v CP-SAT for |S| >= {M_target} with forced s_t in [{s_lo}, {s_hi}]...", flush=True)
    cliques = enumerate_maximal_cliques(adj)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(686)]
    for cl in cliques:
        m.AddAtMostOne([x[i] for i in cl])
    slices = [[x[i] for i, p in enumerate(verts) if p[special_ax] == r] for r in range(7)]
    s_vars = [m.NewIntVar(s_lo, s_hi, f"s{r}") for r in range(7)]
    for r in range(7):
        m.Add(s_vars[r] == sum(slices[r]))
    for r in range(7):
        m.Add(s_vars[r] + s_vars[(r + 1) % 7] <= cap2)
        m.Add(s_vars[r] + s_vars[(r + 1) % 7] >= b2_lo)
    # Add windowed 3-band & 4-band cuts
    for w in [3, 4, 5]:
        if w in results["bands"] and results["bands"][w]["ub"] >= 0:
            uw = results["bands"][w]["ub"]
            for r in range(7):
                m.Add(sum(s_vars[(r + k) % 7] for k in range(w)) <= uw)
    # Symmetry break on the 7-cycle: s_0 >= s_r for all r, and s_1 >= s_6!
    for r in range(1, 7):
        m.Add(s_vars[0] >= s_vars[r])
    m.Add(s_vars[1] >= s_vars[6])
    # Also add other-axis 2-band cuts <= 32!
    for ax in range(4):
        if ax == special_ax:
            continue
        for r in range(7):
            sv = [x[i] for i, p in enumerate(verts) if p[ax] in (r, (r + 1) % 7)]
            m.Add(sum(sv) <= 32)
    m.Add(sum(s_vars) >= M_target)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = 60.0
    st = s.Solve(m)
    print(f"  [Full 686v Closed-Cycle CP-SAT 60s] status={s.StatusName(st)} (t={s.WallTime():.2f}s)", flush=True)
    results["full_686_status"] = s.StatusName(st)
    results["full_686_time"] = round(s.WallTime(), 3)
    if st == cp_model.INFEASIBLE:
        print(f"  *** BREAKTHROUGH!! CERTIFIED alpha({name}) <= {M_target - 1}!! ***", flush=True)
        results["PROVEN_UB"] = M_target - 1
    return results


def main():
    res = {}
    res["W_123m1_03_M105"] = bootstrap_waveguide("W_123m1_03", (1, 2, 3, 6), [0, 3], special_ax=2, M_target=105)
    # If M=105 is proven infeasible, try tightening even further (104, 103, ...)!
    if res["W_123m1_03_M105"].get("PROVEN_UB") == 104:
        for mt in [104, 103, 102, 101]:
            r = bootstrap_waveguide("W_123m1_03", (1, 2, 3, 6), [0, 3], special_ax=2, M_target=mt)
            res[f"W_123m1_03_M{mt}"] = r
            if r.get("PROVEN_UB") != mt - 1:
                break
    res["W_123m1_02_M105"] = bootstrap_waveguide("W_123m1_02", (1, 2, 3, 6), [0, 2], special_ax=1, M_target=105)
    out = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_waveguide_bootstrap.json"
    with open(out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSAVED -> {out}", flush=True)


if __name__ == "__main__":
    main()
