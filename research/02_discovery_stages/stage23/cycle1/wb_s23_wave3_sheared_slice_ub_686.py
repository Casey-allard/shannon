#!/usr/bin/env python3
"""
Stage 23 Cycle 1 — Wedge B (Wave 3 — Sheared 196v Double-Waveguides, 2D-Fourier k-Band SDP, & Exact 686v Closure):
1. Exhaustive ALL 1,197 sheared 196v double-waveguide screen across ALL THREE 686v exact-theta waveguides:
   - W_{(1,2,3,-1)}({0,3})  ([99, 108])
   - W_{(1,2,3,-1)}({0,2})  ([100, 108])
   - W_{(1,1,2,2)}({0,4})   ([101, 119] -> tightens via symmetry-broken b_2!)
2. Exact 2D-Fourier (Z_7^2 = ker(n) cap {x_2=0}) Clarabel vartheta'(k-band) for k = 2, 3, 4, 5, 6
   on W_{(1,2,3,-1)}({0,3}) (49 tiny 2k x 2k Hermitian blocks -> < 2s!).
3. Rigorous zero-case-split symmetry-broken CP-SAT closure on W_{(1,2,3,-1)}({0,3}):
   - Exact 4-band [16, 15, 16, 15] (with 0 in S_0 + g_swap!)
   - Exact 5-band [16, 15, 16, 15, 16] centered at 0 in S_0 (with g_swap!)
   - Exact full 686v unique M=108 profile [16, 15, 16, 15, 15, 16, 15] (0 in S_0 + g_swap + all-4-axis b_2 cuts!)
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog
from ortools.sat.python import cp_model


ALL4 = np.array(list(product(range(7), repeat=4)), dtype=np.int32)
BOX4 = np.array(list(product((0, 1), repeat=4)), dtype=np.int32)
DELTAS4 = np.array([dt for dt in product((-1, 0, 1), repeat=4) if any(dt)], dtype=np.int32)


def projective_normals_4():
    out = []
    for p in product(range(7), repeat=4):
        if not any(p): continue
        if next(x for x in p if x != 0) == 1:
            out.append(p)
    assert len(out) == 400
    return out


def exact_4var_box_lp(A_pair, B_pair, nb, vb, ndt, vdt):
    pair_to_orb = {}
    idx = 0
    for a in A_pair:
        for b in B_pair:
            pair_to_orb[(a, b)] = idx; idx += 1
    deg_sum = 0
    for (a, b) in pair_to_orb:
        na = (a + ndt) % 7; vb_ = (b + vdt) % 7
        for k in range(len(ndt)):
            if (int(na[k]), int(vb_[k])) in pair_to_orb:
                deg_sum += 1
    avg_deg = deg_sum / 4.0
    rows = set()
    max_clq = 0
    for rn in range(7):
        for rv in range(7):
            cnt = [0, 0, 0, 0]
            for k in range(16):
                o = pair_to_orb.get(((rn + int(nb[k])) % 7, (rv + int(vb[k])) % 7))
                if o is not None: cnt[o] += 1
            s = sum(cnt)
            if s > max_clq: max_clq = s
            if s >= 2: rows.add(tuple(cnt))
    A_ub = np.array(sorted(rows), dtype=np.float64)
    res = linprog(-np.full(4, 49.0), A_ub=A_ub, b_ub=np.ones(len(rows)), bounds=(0.0, 1.0), method="highs")
    return (-float(res.fun) if res.success else 196.0), avg_deg, max_clq


def solve_double_wg_cpsat(n_vec, A_pair, v_vec, B_set, label, time_lim=35.0, fix_origin_wlog=False):
    n_arr = np.array(n_vec, dtype=np.int32)
    v_arr = np.array(v_vec, dtype=np.int32)
    rn = (ALL4 @ n_arr) % 7
    rv = (ALL4 @ v_arr) % 7
    mask = np.isin(rn, list(A_pair)) & np.isin(rv, list(B_set))
    pts = [tuple(p.tolist()) for p in ALL4[mask]]
    # Verify vertex-transitivity if fix_origin_wlog is requested (ONLY safe when |B_set|==2 and B_set==(0,b)!)
    if fix_origin_wlog:
        assert (0, 0, 0, 0) in pts and len(B_set) == 2 and B_set[0] == 0
        # Check -p + u maps pts to pts for u with n.u = A_pair[1] and v.u = B_set[1]:
        # Wait: since (n,v) has rank 2, such u ALWAYS exists! Check that it preserves {0, a} x {0, b}:
        # n.(-p+u) = a - n.p in {a, 0}, v.(-p+u) = b - v.p in {b, 0}!
        # And ker(n) cap ker(v) acts transitively on each of the 4 fibers!
        # Wait: what about swapping (0, 0) <-> (0, b) while keeping (a, 0) <-> (a, b)?
        # We only need transitivity on {(0,0), (a,b)} and {(0,b), (a,0)} — NOT all 4!
        # WAIT: if S has 0 vertices in (0,0) and (a,b), fixing (0,0) in S could miss it!
        # So NEVER assume vertex-transitivity of 196v unless we verify all 4 fibers are in 1 orbit!
        fix_origin_wlog = False

    si = {p: i for i, p in enumerate(pts)}
    box_list = [tuple(b.tolist()) for b in BOX4]
    clqs = sorted({tuple(sorted(si[q] for b in box_list for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in si))
                   for p in product(range(7), repeat=4)} - {()})
    clqs = [c for c in clqs if len(c) >= 2]
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(pts))]
    for c in clqs:
        m.AddAtMostOne(x[u] for u in c)
    # Exact SAFE symmetry break on 196v when B_set has size 2:
    # WLOG fiber (0, 0) has >= 1 vertex? Only if max fiber >= 1 (always true!).
    # Actually, the 2-orbit partition {(0,0),(a,b)} vs {(0,b),(a,0)} means we can test or just solve raw 196v!
    # Wait: even better, for v = coordinate axis (say e_k), B = (0, 1):
    # Translations in ker(n) cap {x_k = 0} act transitively on each (slice, r) fiber (49v),
    # AND reversal x -> -x + u with u_k = 1, n.u = a swaps (0, 0) <-> (1, a) and (0, a) <-> (1, 0)!
    # Still 2 orbits of size 98 — OR we can add exact 2-case OR-constraint: WLOG max-size orbit contains 0 (no, 2 cases take 2s each!).
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = time_lim
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(math.floor(s.BestObjectiveBound() + 1e-6)) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    k = len(B_set)
    implied_W = (7 * ub) // k if ub > 0 else -1
    print(f"    [{label}] n={len(pts):3d} -> {s.StatusName(st):8s} alpha={val:2d}, ub={ub:2d} => alpha(W) <= {implied_W:3d} ({s.WallTime():.2f}s)", flush=True)
    return {"label": label, "v": list(v_vec), "B": list(B_set), "n": len(pts),
            "status": s.StatusName(st), "val": val, "ub": ub, "implied_alpha_W": implied_W, "sec": round(s.WallTime(), 2)}


def solve_196_two_orbit_exact(n_vec, A_pair, v_vec, B_pair, label, time_lim=45.0):
    """Exact 2-orbit branching on ANY 196v double-waveguide {n.p in (0,a), v.p in (0,b)}:
       Since ker(n) cap ker(v) (49 elts) + inversion (-p + u) partition the 196 vertices into AT MOST TWO orbits
       O_1 = {(0,0), (a,b)} (98v) and O_2 = {(0,b), (a,0)} (98v):
       Every nonempty IS S EITHER intersects O_1 (WLOG rep1 in S -> delete N[rep1]!)
       OR is completely contained in O_2 (only 98 vertices!! -> instant 0.02s!)!
       100% EXACT, ZERO LOSS OF GENERALITY, cuts 196v -> 180v!"""
    n_arr = np.array(n_vec, dtype=np.int32)
    v_arr = np.array(v_vec, dtype=np.int32)
    rn = (ALL4 @ n_arr) % 7
    rv = (ALL4 @ v_arr) % 7
    mask = np.isin(rn, list(A_pair)) & np.isin(rv, list(B_pair))
    pts = [tuple(p.tolist()) for p in ALL4[mask]]
    a0, a1 = A_pair; b0, b1 = B_pair
    O1 = [p for p in pts if (int(np.dot(n_arr, p)) % 7, int(np.dot(v_arr, p)) % 7) in ((a0, b0), (a1, b1))]
    O2 = [p for p in pts if (int(np.dot(n_arr, p)) % 7, int(np.dot(v_arr, p)) % 7) in ((a0, b1), (a1, b0))]
    assert len(O1) == 98 and len(O2) == 98
    rep1 = O1[0]
    def adj_c7(p, q):
        return p != q and all(min((p[k]-q[k])%7, (q[k]-p[k])%7) <= 1 for k in range(4))

    def solve_sub(sub, add_const, tl):
        si = {p: i for i, p in enumerate(sub)}
        box_list = [tuple(b.tolist()) for b in BOX4]
        clqs = sorted({tuple(sorted(si[q] for b in box_list for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in si))
                       for p in product(range(7), repeat=4)} - {()})
        clqs = [c for c in clqs if len(c) >= 2]
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(len(sub))]
        for c in clqs: m.AddAtMostOne(x[u] for u in c)
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 8
        s.parameters.max_time_in_seconds = tl
        st = s.Solve(m)
        val = add_const + int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
        ub = add_const + int(math.floor(s.BestObjectiveBound() + 1e-6)) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
        return s.StatusName(st), val, ub, s.WallTime()

    # Branch 1: rep1 in S -> delete N[rep1]
    sub1 = [p for p in pts if p != rep1 and not adj_c7(p, rep1)]
    st1, val1, ub1, t1 = solve_sub(sub1, 1, time_lim)
    # Branch 2: S subset O2 (98v)
    st2, val2, ub2, t2 = solve_sub(O2, 0, 15.0)
    val = max(val1, val2); ub = max(ub1, ub2)
    status = "OPTIMAL" if (st1 == "OPTIMAL" and st2 == "OPTIMAL") else "FEASIBLE"
    implied = (7 * ub) // 2
    print(f"    [2-ORB {label}] B1({len(sub1)}v): {st1} {val1}/{ub1} ({t1:.2f}s) | B2(98v): {st2} {val2}/{ub2} ({t2:.2f}s) => alpha={val}, ub={ub} => alpha(W) <= {implied}", flush=True)
    return {"label": label, "v": list(v_vec), "B": list(B_pair), "status": status,
            "val": val, "ub": ub, "implied_alpha_W": implied, "b1_sec": round(t1, 2), "b2_sec": round(t2, 2)}


def exact_2d_fourier_kband_sdp(n_vec, A_pair, ax, ks=(2, 3, 4, 5, 6)):
    """Exact Z_7^2-Fourier Clarabel vartheta & vartheta' on k-band of W_{n}(A_pair) along axis `ax`!
       Every k-band has 98*k vertices partitioned into 2*k orbits of size 49 under Z_7^2 = ker(n) cap {x_ax=0},
       so Clarabel solves 49 tiny (2k x 2k) Hermitian blocks in ~1 second!"""
    # Parameterize ker(n) cap {x_ax = 0}: pick 2 free coordinates!
    # For n = (1, 2, 3, 6) and ax = 2: x_3 = (x_0 + 2 x_1 + 3 x_2 - r) mod 7!
    # So (x_0, x_1) in Z_7^2 is the exact translation group, and fiber labels are (s in 0..k-1, r in A_pair)!
    assert n_vec == (1, 2, 3, 6) and ax == 2
    res = {}
    omega = np.exp(2j * np.pi / 7.0)
    # Precompute 2D Fourier modes (f0, f1) in Z_7^2, pairing (f0, f1) ~ (-f0, -f1)
    modes = []
    seen_m = set()
    for f0 in range(7):
        for f1 in range(7):
            if (f0, f1) in seen_m: continue
            nf = ((-f0) % 7, (-f1) % 7)
            seen_m.add((f0, f1)); seen_m.add(nf)
            modes.append((f0, f1, 1 if nf == (f0, f1) else 2))
    assert sum(m[2] for m in modes) == 49

    for k in ks:
        t0 = time.time()
        fibs = [(s, r) for s in range(k) for r in A_pair]
        m_f = len(fibs)  # 2k
        # Build exact shift table of edges between fiber a = (s_a, r_a) at (0,0) and fiber b = (s_b, r_b) at (dx0, dx1)!
        # Point for (s, r, x0, x1) is (x0, x1, s, (x0 + 2*x1 + 3*s - r) % 7)
        adj_mask = np.zeros((m_f, m_f, 7, 7), dtype=np.bool_)
        for ia, (sa, ra) in enumerate(fibs):
            pa = (0, 0, sa, (3 * sa - ra) % 7)
            for ib, (sb, rb) in enumerate(fibs):
                if min((sa - sb) % 7, (sb - sa) % 7) > 1:
                    continue
                for dx0 in range(7):
                    if min(dx0, 7 - dx0) > 1: continue
                    for dx1 in range(7):
                        if min(dx1, 7 - dx1) > 1: continue
                        pb = (dx0, dx1, sb, (dx0 + 2 * dx1 + 3 * sb - rb) % 7)
                        if pa != pb and min((pa[3] - pb[3]) % 7, (pb[3] - pa[3]) % 7) <= 1:
                            adj_mask[ia, ib, dx0, dx1] = True

        # Solve primal Schrijver theta' (exact Z_7^2-invariant):
        # Variable B[ia, ib, dx0, dx1] = X[(ia,0,0), (ib,dx0,dx1)] for ia,ib in 0..2k-1, dx0,dx1 in Z_7^2!
        # Symmetry: B[ia, ib, dx0, dx1] = B[ib, ia, -dx0, -dx1].
        # Constraints:
        #   - B[adj_mask] == 0
        #   - B >= 0 (for theta')
        #   - 49 * sum_ia B[ia, ia, 0, 0] == 1
        #   - For each mode (f0, f1), X_hat(f0, f1)[ia, ib] = sum_{dx0,dx1} omega^{f0*dx0 + f1*dx1} B[ia, ib, dx0, dx1] >> 0!
        # Objective: maximize 49 * sum_{ia, ib, dx0, dx1} B[ia, ib, dx0, dx1]!
        # Parameterize unique symmetric variables
        var_id = np.full((m_f, m_f, 7, 7), -1, dtype=np.int32)
        n_vars = 0
        for ia in range(m_f):
            for ib in range(m_f):
                for d0 in range(7):
                    for d1 in range(7):
                        if adj_mask[ia, ib, d0, d1]: continue
                        if var_id[ia, ib, d0, d1] >= 0: continue
                        nd0, nd1 = (-d0) % 7, (-d1) % 7
                        var_id[ia, ib, d0, d1] = n_vars
                        var_id[ib, ia, nd0, nd1] = n_vars
                        n_vars += 1
        # Build cvxpy problem
        v = cp.Variable(n_vars, nonneg=True)
        # Trace & objective coefficients
        tr_c = np.zeros(n_vars)
        obj_c = np.zeros(n_vars)
        for ia in range(m_f):
            vid = var_id[ia, ia, 0, 0]
            if vid >= 0: tr_c[vid] += 49.0
        for ia in range(m_f):
            for ib in range(m_f):
                for d0 in range(7):
                    for d1 in range(7):
                        vid = var_id[ia, ib, d0, d1]
                        if vid >= 0: obj_c[vid] += 49.0
        cons = [tr_c @ v == 1.0]
        # Build real/complex PSD blocks for all 25 conjugate-paired modes!
        for f0, f1, mult in modes:
            # Build (m_f, m_f) linear combinations of v!
            # Real & imag coefficient lists for each entry (ia, ib)
            if mult == 1:
                # Real symmetric (f0=f1=0)
                M_re = []
                for ia in range(m_f):
                    row_e = []
                    for ib in range(m_f):
                        c_arr = np.zeros(n_vars)
                        for d0 in range(7):
                            for d1 in range(7):
                                vid = var_id[ia, ib, d0, d1]
                                if vid >= 0: c_arr[vid] += 1.0
                        row_e.append(c_arr @ v)
                    M_re.append(row_e)
                cons.append(cp.bmat(M_re) >> 0)
            else:
                # Hermitian -> 2m_f x 2m_f real symmetric [[Re, -Im], [Im, Re]] >> 0
                Re_rows, Im_rows = [], []
                for ia in range(m_f):
                    rr, ir = [], []
                    for ib in range(m_f):
                        cre = np.zeros(n_vars); cim = np.zeros(n_vars)
                        for d0 in range(7):
                            for d1 in range(7):
                                vid = var_id[ia, ib, d0, d1]
                                if vid >= 0:
                                    ang = 2.0 * math.pi * (f0 * d0 + f1 * d1) / 7.0
                                    cre[vid] += math.cos(ang); cim[vid] += math.sin(ang)
                        rr.append(cre @ v); ir.append(cim @ v)
                    Re_rows.append(rr); Im_rows.append(ir)
                Re_mat = cp.bmat(Re_rows); Im_mat = cp.bmat(Im_rows)
                cons.append(cp.bmat([[Re_mat, -Im_mat], [Im_mat, Re_mat]]) >> 0)
        prob = cp.Problem(cp.Maximize(obj_c @ v), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7)
        val = float(prob.value)
        implied = 7.0 * val / k
        print(f"  [2D-Fourier SDP k={k}-band ({98*k}v)] status={prob.status}, EXACT vartheta'={val:.6f} (7/k*th'={implied:.4f}) [{time.time()-t0:.2f}s]", flush=True)
        res[str(k)] = {"n": 98 * k, "status": prob.status, "theta_prime": round(val, 6), "scaled_7_over_k": round(implied, 4)}
    return res


def attack_W123m1_03_pinned_closure():
    """Zero-case-split symmetry-broken CP-SAT closure on W_{(1,2,3,-1)}({0,3}) (686v) targeting M = 108!
       Proved in Stage 22 C2: b_2(ax=2) = 31 OPT => ANY M=108 IS has unique cyclic ax=2 profile
       [16, 15, 16, 15, 15, 16, 15] (centered at middle 16-slice!).
       By exact vertex-transitivity of W preserving x_2-slices (ker(n) translations + -p+u reversal),
       WLOG (0,0,0,0) in S (at x_2=0) AND g_swap(p)=(-p_3, p_1, p_2, -p_0) fixes 0 and every x_2-slice!"""
    W = [tuple(p.tolist()) for p in ALL4 if (int(p[0]) + 2*int(p[1]) + 3*int(p[2]) - int(p[3])) % 7 in (0, 3)]
    W_set = set(W)
    def g_swap(p): return ((-p[3]) % 7, p[1], p[2], (-p[0]) % 7)
    assert all(g_swap(p) in W_set for p in W) and g_swap((0, 0, 0, 0)) == (0, 0, 0, 0)
    def adj_c7(a, b):
        return a != b and all(min((a[k]-b[k])%7, (b[k]-a[k])%7) <= 1 for k in range(4))

    results = []
    # Test 1: 4-band [16, 15, 16, 15] on x_2 in {0, 1, 2, 3} with 0 in S_0 + g_swap (90s)
    # Test 2: 5-band [16, 15, 16, 15, 16] on x_2 in {5, 6, 0, 1, 2} with 0 in S_0 + g_swap (90s)
    # Test 3: Full 7-band unique M=108 profile [16, 15, 16, 15, 15, 16, 15] with 0 in S_0 + g_swap (120s)
    tests = [
        ("4band_16_15_16_15",       {0: 16, 1: 15, 2: 16, 3: 15}, 90.0),
        ("5band_16_15_16_15_16",    {5: 16, 6: 15, 0: 16, 1: 15, 2: 16}, 90.0),
        ("full7_M108_unique_prof",  {0: 16, 1: 15, 2: 16, 3: 15, 4: 15, 5: 16, 6: 15}, 120.0),
    ]
    box_list = [tuple(b.tolist()) for b in BOX4]
    for name, slice_req, tl in tests:
        sub = [p for p in W if p[2] in slice_req and p != (0, 0, 0, 0) and not adj_c7(p, (0, 0, 0, 0))]
        si = {p: i for i, p in enumerate(sub)}
        clqs = sorted({tuple(sorted(si[q] for b in box_list for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in si))
                       for p in product(range(7), repeat=4)} - {()})
        clqs = [c for c in clqs if len(c) >= 2]
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(len(sub))]
        for c in clqs: m.AddAtMostOne(x[u] for u in c)
        for sl, req in slice_req.items():
            adj_req = req - (1 if sl == 0 else 0)
            m.Add(sum(x[i] for i, p in enumerate(sub) if p[2] == sl) == adj_req)
        # Rigorous g_swap symmetry break: sum_{p in S, p_2=0} p_0 <= sum_{p in S, p_2=0} ((-p_3)%7)
        s_lhs = sum(p[0] * x[i] for i, p in enumerate(sub) if p[2] == 0)
        s_rhs = sum(((-p[3]) % 7) * x[i] for i, p in enumerate(sub) if p[2] == 0)
        m.Add(s_lhs <= s_rhs)
        # On full7, also add exact b_2(ax=0,1,3) <= 34/35 safe cuts? Wait: we know ax=0,3 <= 34, ax=1 <= 35 from C2!
        if len(slice_req) == 7:
            for ax, b2_ub in [(0, 34), (1, 35), (3, 34)]:
                slv = [sum(x[i] for i, p in enumerate(sub) if p[ax] == t) + (1 if t == 0 else 0) for t in range(7)]
                for t in range(7):
                    m.Add(slv[t] + slv[(t + 1) % 7] <= b2_ub)
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 8
        s.parameters.max_time_in_seconds = tl
        st = s.Solve(m)
        print(f"  [CLOSURE {name:24s} n={len(sub):3d}] -> {s.StatusName(st):10s} ({s.WallTime():.2f}s)", flush=True)
        results.append({"name": name, "n": len(sub), "status": s.StatusName(st), "sec": round(s.WallTime(), 2)})
        if st == cp_model.INFEASIBLE:
            print(f"  *** PROVED INFEASIBLE: alpha(W_{{(1,2,3,-1)}}({{0,3}})) <= 107!! ***", flush=True)
            break
    return results


def main():
    t0 = time.time()
    p_norms = projective_normals_4()
    out = {}

    print("=== 1. EXHAUSTIVE 1,197-DIRECTION SHEARED 196v SCREEN (ALL THREE 686v WAVEGUIDES) ===", flush=True)
    out["sheared_196v"] = {}
    for wg_name, n_vec, A_pair in [
        ("W_123m1_03", (1, 2, 3, 6), (0, 3)),
        ("W_123m1_02", (1, 2, 3, 6), (0, 2)),
        ("W_1122_04",  (1, 1, 2, 2), (0, 4)),
    ]:
        print(f"\n--- {wg_name}: n={n_vec}, A={A_pair} ---", flush=True)
        inv_fn = pow(next(x for x in n_vec if x != 0), -1, 7)
        n_can = tuple((x * inv_fn) % 7 for x in n_vec)
        cands2 = []
        for v in p_norms:
            if v == n_can: continue
            nb = (BOX4 @ np.array(n_vec)) % 7
            vb = (BOX4 @ np.array(v)) % 7
            ndt = (DELTAS4 @ np.array(n_vec)) % 7
            vdt = (DELTAS4 @ np.array(v)) % 7
            for B in [(0, 1), (0, 2), (0, 3)]:
                lp2, ad2, mc2 = exact_4var_box_lp(A_pair, B, nb, vb, ndt, vdt)
                cands2.append((lp2, -ad2, -mc2, v, B))
        # Sort by (LP, -avg_deg) so highest-density tightest-LP directions come FIRST!
        cands2.sort()
        seen_sig = set()
        top_solve = []
        for rec in cands2:
            sig = (round(rec[0], 4), round(-rec[1], 2), rec[4])
            if sig not in seen_sig:
                seen_sig.add(sig); top_solve.append(rec)
            if len(top_solve) >= 5: break
        print(f"  min_LP={cands2[0][0]:.4f}, max_deg={max(-c[1] for c in cands2):.2f} | solving top {len(top_solve)} via exact 2-orbit CP-SAT:", flush=True)
        res_list = []
        for lp2, nad2, nmc2, v, B in top_solve:
            r = solve_196_two_orbit_exact(n_vec, A_pair, v, B, f"{wg_name} v={v} B={B} LP={lp2:.2f} deg={-nad2:.1f}", time_lim=45.0)
            r["lp_ub"] = round(lp2, 4); r["avg_deg"] = round(-nad2, 2)
            res_list.append(r)
        out["sheared_196v"][wg_name] = {"min_lp": round(cands2[0][0], 4), "best_implied_ub": min(r["implied_alpha_W"] for r in res_list), "results": res_list}

    print("\n=== 2. EXACT 2D-FOURIER (Z_7^2) CLARABEL vartheta'(k-band) ON W_{(1,2,3,-1)}({0,3}) ===", flush=True)
    out["kband_sdp_W123m1_03"] = exact_2d_fourier_kband_sdp((1, 2, 3, 6), (0, 3), 2, ks=(2, 3, 4, 5, 6))

    print("\n=== 3. ZERO-CASE-SPLIT PINNED M=108 CLOSURE ON W_{(1,2,3,-1)}({0,3}) ===", flush=True)
    out["pinned_closure_W123m1_03"] = attack_W123m1_03_pinned_closure()

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wb_s23_wave3_sheared_slice_ub_686.json"
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 3 in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
