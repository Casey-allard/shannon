#!/usr/bin/env python3
r"""
Cycle 2 Breakthrough Probe:
1. Test pointwise Box-Cross-Correlation bound (B_d f)(z) = sum_{q in {0,1}^d} f(z - q) <= 1
   in Delsarte LP across C_7^{1..5} and C_5^{2..4} (with & without slabs, + G_V >= 0)!
   (Proved sound: (B_d f)(z) = (1/M) sum_{x in I} S(x+z) <= 1 for EVERY indep set I!)
2. Test 343-variable 1D-line integer projection L_{t,a,b} in {0..3} on C_7^4!
"""

import json
import math
import os
import time
from itertools import product

import highspy
import numpy as np
from ortools.sat.python import cp_model

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def build_orbit_system(n, d):
    orbits = {}
    orb_pts = []
    pt_to_orb = {}
    for pt in product(range(n), repeat=d):
        sig = tuple(sorted(min(x, n - x) for x in pt))
        if sig not in orbits:
            orbits[sig] = len(orb_pts)
            orb_pts.append([])
        oid = orbits[sig]
        orb_pts[oid].append(pt)
        pt_to_orb[pt] = oid
    sigs = [None] * len(orb_pts)
    for sig, oid in orbits.items():
        sigs[oid] = sig
    mults = np.array([len(ps) for ps in orb_pts], dtype=np.int32)
    m = len(sigs)
    K = np.zeros((m, m), dtype=np.float64)
    for o_xi in range(m):
        xi = orb_pts[o_xi][0]
        for o_z in range(m):
            s = 0.0
            for z in orb_pts[o_z]:
                dot = sum(xi[k] * z[k] for k in range(d)) % n
                s += math.cos(2.0 * math.pi * dot / n)
            K[o_xi, o_z] = s
    return sigs, orb_pts, pt_to_orb, mults, K


def test_box_cross_corr(n, d, a_by_k=None, use_void=True):
    """
    Solve Delsarte LP with (B_d f)(z) <= 1 for ALL z in Z_n^d!
    Notice: (B_d f)(z) = sum_{q in {0,1}^d} f(z - q).
    Because f is invariant under permutations of coordinates, z only needs sorted z in {0..n-1}^d!
    (Even better: sorted z has only C(n+d-1, d) distinct tuples: for n=7, d=4 -> C(10,4)=210 tuples!)
    """
    t0 = time.perf_counter()
    sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(n, d)
    m = len(sigs)
    is_edge = np.array([all(c <= 1 for c in sig) and sig != (0,) * d for sig in sigs], dtype=bool)
    N_tot = n ** d
    two_d = 2 ** d

    # Unique sorted z in {0..n-1}^d (S_d invariant!)
    z_sorted = [z for z in product(range(n), repeat=d) if tuple(sorted(z)) == z]
    q_list = list(product((0, 1), repeat=d))
    bf_rows = []
    seen_rows = set()
    for z in z_sorted:
        coef = np.zeros(m, dtype=np.float64)
        for q in q_list:
            u = tuple((z[i] - q[i]) % n for i in range(d))
            coef[pt_to_orb[u]] += 1.0
        key = tuple(coef.tolist())
        if key not in seen_rows:
            seen_rows.add(key)
            bf_rows.append((z, coef))

    # Also build B_mat for G_V >= 0
    B_mat = np.zeros((m, m), dtype=np.float64)
    Kd = {}
    for w in product((-1, 0, 1), repeat=d):
        val = 1
        for c in w:
            if c == 0: val *= 2
        Kd[w] = val
    for oz in range(m):
        z0 = orb_pts[oz][0]
        for w, kval in Kd.items():
            u = tuple((z0[i] - w[i]) % n for i in range(d))
            B_mat[oz, pt_to_orb[u]] += float(kval)

    slab_rows = []
    if a_by_k is not None:
        for k in range(1, d):
            rhs = float(a_by_k[k])
            coef = np.array([sum(1.0 for pt in orb_pts[o] if all(pt[i] in (0, 1) for i in range(k))) for o in range(m)])
            slab_rows.append((coef, rhs))

    def solve_lp(with_bf=True, with_slabs=False, fixed_M=None):
        h = highspy.Highs()
        h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1); h.setOptionValue("solver", "simplex")
        h.setOptionValue("primal_feasibility_tolerance", 1e-10)
        lb = np.zeros(m); ub = np.ones(m)
        for o in range(m):
            if sigs[o] == (0,) * d: lb[o] = 1.0
            elif is_edge[o]: ub[o] = 0.0
        h.addCols(m, mults.astype(np.float64), lb, ub, 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        starts, idxs, vals, lo, hi = [], [], [], [], []
        for r in range(m):
            starts.append(len(idxs))
            for c in range(m):
                if abs(K[r, c]) > 1e-13: idxs.append(c); vals.append(K[r, c])
            lo.append(0.0); hi.append(highspy.kHighsInf)
        if with_bf:
            for z, coef in bf_rows:
                starts.append(len(idxs))
                for c in range(m):
                    if abs(coef[c]) > 1e-13: idxs.append(c); vals.append(coef[c])
                lo.append(-highspy.kHighsInf); hi.append(1.0)
        if with_slabs:
            for coef, rhs in slab_rows:
                starts.append(len(idxs))
                for c in range(m):
                    if abs(coef[c]) > 1e-13: idxs.append(c); vals.append(coef[c])
                lo.append(-highspy.kHighsInf); hi.append(rhs)
        if fixed_M is not None:
            starts.append(len(idxs))
            for c in range(m): idxs.append(c); vals.append(float(mults[c]))
            lo.append(float(fixed_M)); hi.append(float(fixed_M))
            if use_void:
                lo_gs = 2.0 * two_d - float(N_tot) / float(fixed_M)
                for oz in range(m):
                    starts.append(len(idxs))
                    for c in range(m):
                        if abs(B_mat[oz, c]) > 1e-13: idxs.append(c); vals.append(B_mat[oz, c])
                    lo.append(lo_gs); hi.append(float(two_d))
        h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs),
                  np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
        h.run()
        st = h.modelStatusToString(h.getModelStatus())
        if "Optimal" not in st:
            return None
        sol = np.array(h.getSolution().col_value)
        return float(np.dot(mults, sol))

    v_base = solve_lp(with_bf=False, with_slabs=False)
    v_bf = solve_lp(with_bf=True, with_slabs=False)
    v_bf_slabs = solve_lp(with_bf=True, with_slabs=True) if a_by_k is not None else None

    # Binary search with G_V >= 0 + (B_d f <= 1) (NO slabs!)
    lo_m, hi_m = 1.0, (v_bf if v_bf else v_base) + 0.01
    for _ in range(25):
        mid = 0.5 * (lo_m + hi_m)
        if solve_lp(with_bf=True, with_slabs=False, fixed_M=mid) is not None:
            lo_m = mid
        else:
            hi_m = mid

    v_bf_void_slabs = None
    if a_by_k is not None:
        lo_s, hi_s = 1.0, v_bf_slabs + 0.01
        for _ in range(25):
            mid = 0.5 * (lo_s + hi_s)
            if solve_lp(with_bf=True, with_slabs=True, fixed_M=mid) is not None:
                lo_s = mid
            else:
                hi_s = mid
        v_bf_void_slabs = lo_s

    print(f"  C_{n}^{d} ({len(bf_rows):3d} Bf-rows, {time.perf_counter()-t0:.2f}s): base={v_base:10.6f} -> +Bf<=1={v_bf:10.6f} -> +Bf+GV={lo_m:10.6f}" +
          (f" | +slabs+Bf={v_bf_slabs:10.6f} -> +slabs+Bf+GV={v_bf_void_slabs:10.6f}" if v_bf_slabs is not None else ""), flush=True)
    return {
        "n": n, "d": d, "base": v_base, "bf_only": v_bf, "bf_gv": lo_m,
        "bf_slabs": v_bf_slabs, "bf_slabs_gv": v_bf_void_slabs,
    }


def test_343_line_tensor_c7_4():
    """Solve 343-variable 1D-line integer projection L_{t,a,b} in {0,1,2,3} on C_7^4."""
    t0 = time.perf_counter()
    m = cp_model.CpModel()
    L = [[[m.NewIntVar(0, 3, f"L_{t}_{a}_{b}") for b in range(7)] for a in range(7)] for t in range(7)]
    # 2x2x2 <= 3
    for t, a, b in product(range(7), repeat=3):
        m.Add(sum(L[(t+dt)%7][(a+da)%7][(b+db)%7] for dt, da, db in product((0,1), repeat=3)) <= 3)
    # 2x2x7 <= 10
    for t, a in product(range(7), repeat=2):
        m.Add(sum(L[(t+dt)%7][(a+da)%7][b] for dt in (0,1) for da in (0,1) for b in range(7)) <= 10)
    for t, b in product(range(7), repeat=2):
        m.Add(sum(L[(t+dt)%7][a][(b+db)%7] for dt in (0,1) for db in (0,1) for a in range(7)) <= 10)
    for a, b in product(range(7), repeat=2):
        m.Add(sum(L[t][(a+da)%7][(b+db)%7] for da in (0,1) for db in (0,1) for t in range(7)) <= 10)
    # 2x7x7 <= 33
    for t in range(7):
        m.Add(sum(L[(t+dt)%7][a][b] for dt in (0,1) for a in range(7) for b in range(7)) <= 33)
        m.Add(sum(L[a][(t+dt)%7][b] for dt in (0,1) for a in range(7) for b in range(7)) <= 33)
        m.Add(sum(L[a][b][(t+dt)%7] for dt in (0,1) for a in range(7) for b in range(7)) <= 33)

    m.Maximize(sum(L[t][a][b] for t, a, b in product(range(7), repeat=3)))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 4
    s.parameters.max_time_in_seconds = 5.0
    st = s.Solve(m)
    print(f"\n=== 2. C_7^4 343-VAR 1D-LINE INTEGER TENSOR ({time.perf_counter()-t0:.2f}s) ===", flush=True)
    print(f"  status={s.StatusName(st)}, lb={int(round(s.ObjectiveValue()))}, ub={int(math.floor(s.BestObjectiveBound()))}", flush=True)


def main():
    print("=== 1. DELSARTE + POINTWISE BOX-CROSS-CORRELATION (B_d f)(z) <= 1 ===", flush=True)
    test_box_cross_corr(5, 2, {1: 2})
    test_box_cross_corr(5, 3, {1: 5, 2: 2})
    test_box_cross_corr(5, 4, {1: 10, 2: 5, 3: 2})
    test_box_cross_corr(7, 1, None)
    test_box_cross_corr(7, 2, {1: 3})
    test_box_cross_corr(7, 3, {1: 10, 2: 3})
    test_box_cross_corr(7, 4, {1: 33, 2: 10, 3: 3})
    test_box_cross_corr(7, 5, {1: 108, 2: 33, 3: 10, 4: 3})
    test_343_line_tensor_c7_4()


if __name__ == "__main__":
    main()
