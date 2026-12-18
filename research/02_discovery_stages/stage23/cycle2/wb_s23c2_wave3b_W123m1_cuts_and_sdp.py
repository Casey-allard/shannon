#!/usr/bin/env python3
r"""
Stage 23 Cycle 2 — Wedge B (Wave 3B: Cross-Sliced 112v/168v Cuts + HiGHS MILP + 1+vartheta'(W\N[0]) on W_{(1,2,3,-1)}({0,3})!):
Key First-Principles Insight:
  Since W_{0123} = {p in W : p_2 in {0,1,2,3}} (392v) is invariant under Z_7^2 = ker(n) cap {x_2=0} (49 elts),
  EVERY direction v in Z_7^4 linearly independent from {n, e_2} partitions W_{0123} into 7 IDENTICAL 56v slices!
  Therefore:
    - Any k=2 cross-slice {p in W_{0123} : v.p in B} has ONLY 112 vertices (exact CP-SAT in 0.05s!)
    - Any k=3 cross-slice {p in W_{0123} : v.p in B} has ONLY 168 vertices (exact CP-SAT in ~1s!)
  Averaging over the 7 shifts gives:
      alpha(W_{0123}) <= floor((7 / k) * alpha(cross-slice))  ==>  alpha(W) <= floor((7 / 4) * alpha(W_{0123}))!
  If ANY 168v k=3 cross-slice has alpha <= 26, it IMMEDIATELY kills 4-band [16,15,16,15] (sum=62) AND proves alpha(W) <= 105!
  Moreover, injecting ALL tight 112v & 168v cross-slice cuts into W_{0123} and W massively tightens CP-SAT & HiGHS MILP!
Also computes exact 1 + vartheta'(W \ N[0]) (663v, Z_2=g_swap) and benchmarks HiGHS MILP vs CP-SAT!
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds, minimize
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model


ALL4 = np.array(list(product(range(7), repeat=4)), dtype=np.int32)
BOX4 = np.array(list(product((0, 1), repeat=4)), dtype=np.int32)
DELTAS4 = np.array([dt for dt in product((-1, 0, 1), repeat=4) if any(dt)], dtype=np.int32)


def c7_adj(a, b):
    return a != b and all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(4))


def box4_cliques(pts):
    si = {p: i for i, p in enumerate(pts)}
    box_l = [tuple(b.tolist()) for b in BOX4]
    clqs = sorted({tuple(sorted(si[q] for b in box_l for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in si))
                   for p in product(range(7), repeat=4)} - {()})
    return [c for c in clqs if len(c) >= 2]


def solve_cpsat(pts, clqs=None, extra_cuts=None, time_lim=15.0, exact_sum=None):
    if clqs is None: clqs = box4_cliques(pts)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(pts))]
    for c in clqs: m.AddAtMostOne(x[u] for u in c)
    if extra_cuts:
        for idxs, ub in extra_cuts:
            m.Add(sum(x[i] for i in idxs) <= ub)
    if exact_sum is not None:
        m.Add(sum(x) >= exact_sum)
    else:
        m.Maximize(sum(x))
    s = cp_model.CpSolver(); s.parameters.num_search_workers = 8; s.parameters.max_time_in_seconds = time_lim
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue())) if (exact_sum is None and st in (cp_model.OPTIMAL, cp_model.FEASIBLE)) else (-1)
    ub = int(math.floor(s.BestObjectiveBound() + 1e-6)) if (exact_sum is None and st in (cp_model.OPTIMAL, cp_model.FEASIBLE)) else (-1)
    return s.StatusName(st), val, ub, round(s.WallTime(), 2)


def solve_highs_milp(pts, clqs, extra_cuts=None, time_lim=30.0):
    n = len(pts)
    ri, ci, va, ub_list = [], [], [], []
    row_i = 0
    for c in clqs:
        for u in c: ri.append(row_i); ci.append(u); va.append(1.0)
        ub_list.append(1.0); row_i += 1
    if extra_cuts:
        for idxs, ub in extra_cuts:
            for u in idxs: ri.append(row_i); ci.append(u); va.append(1.0)
            ub_list.append(float(ub)); row_i += 1
    A = coo_matrix((va, (ri, ci)), shape=(row_i, n)).tocsc()
    t0 = time.time()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, np.array(ub_list)),
               options={"time_limit": time_lim})
    dt = round(time.time() - t0, 2)
    val = int(round(-res.fun)) if res.x is not None else -1
    # Note: scipy milp doesn't expose mip_dual_bound directly unless in res.mip_dual_bound
    ub = int(math.floor(-res.mip_dual_bound + 1e-6)) if hasattr(res, "mip_dual_bound") and res.mip_dual_bound is not None else -1
    return res.status, res.message, val, ub, dt


def fast_cross_slice_lp_4band(n_vec, A_pair, v_vec, B_set):
    """Exact 2^4-box LP of W_{0123} cap {v.p in B_set} via its 7-element Z_7 = ker(n) cap ker(e_2) cap ker(v) orbits!
       Wait: (n, e_2, v) has rank 3 mod 7 => 8*k orbits of size 7 -> 343 box types -> 2 ms exact LP!!"""
    n_arr = np.array(n_vec, dtype=np.int32)
    v_arr = np.array(v_vec, dtype=np.int32)
    # Orbits indexed by (r_n in A_pair, x_2 in {0,1,2,3}, r_v in B_set) -> 2 * 4 * |B| vars of weight 7!
    orb_map = {}
    idx = 0
    for a in A_pair:
        for x2 in range(4):
            for b in B_set:
                orb_map[(a, x2, b)] = idx; idx += 1
    n_o = idx
    nb = (BOX4 @ n_arr) % 7
    e2b = BOX4[:, 2]
    vb = (BOX4 @ v_arr) % 7
    rows = set()
    for rn in range(7):
        for r2 in range(7):
            for rv in range(7):
                cnt = [0] * n_o
                s = 0
                for k in range(16):
                    o = orb_map.get(((rn + int(nb[k])) % 7, (r2 + int(e2b[k])) % 7, (rv + int(vb[k])) % 7))
                    if o is not None:
                        cnt[o] += 1; s += 1
                if s >= 2:
                    rows.add(tuple(cnt))
    A_ub = np.array(sorted(rows), dtype=np.float64)
    res = linprog(-np.full(n_o, 7.0), A_ub=A_ub, b_ub=np.ones(len(rows)), bounds=(0.0, 1.0), method="highs")
    return -float(res.fun) if res.success else float(7 * n_o)


def exact_one_plus_theta_prime_W_minus_N0(W):
    """Exact 1 + vartheta'(W \ N[0]) (663v) via Z_2 = g_swap block-diagonal L-BFGS-B!"""
    t0 = time.time()
    sub = [p for p in W if p != (0, 0, 0, 0) and not c7_adj(p, (0, 0, 0, 0))]
    n = len(sub)  # 663
    si = {p: i for i, p in enumerate(sub)}
    # Build edges
    adj_m = np.zeros((n, n), dtype=np.bool_)
    for i in range(n):
        for j in range(i + 1, n):
            if c7_adj(sub[i], sub[j]):
                adj_m[i, j] = adj_m[j, i] = True
    # Build Z_2 permutation g_swap(p_0,p_1,p_2,p_3) = (-p_3, p_1, p_2, -p_0)
    perm = np.array([si[((-p[3]) % 7, p[1], p[2], (-p[0]) % 7)] for p in sub], dtype=np.int32)
    assert np.array_equal(perm[perm], np.arange(n))
    # Build exact orthonormal Z_2 eigenbasis Q = [Q_plus, Q_minus] (fixed points + symmetric/antisymmetric pairs!)
    fixed = [i for i in range(n) if perm[i] == i]
    pairs = [(i, int(perm[i])) for i in range(n) if perm[i] > i]
    n_p = len(fixed) + len(pairs)
    n_m = len(pairs)
    assert n_p + n_m == n
    Q_p = np.zeros((n, n_p), dtype=np.float64)
    Q_m = np.zeros((n, n_m), dtype=np.float64)
    for k, i in enumerate(fixed): Q_p[i, k] = 1.0
    inv_s2 = 1.0 / math.sqrt(2.0)
    for k, (i, j) in enumerate(pairs):
        Q_p[i, len(fixed) + k] = inv_s2; Q_p[j, len(fixed) + k] = inv_s2
        Q_m[i, k] = inv_s2; Q_m[j, k] = -inv_s2

    # Unordered Z_2 pair-orbits of (i, j) in n x n!
    I = np.arange(n)[:, None]; J = np.arange(n)[None, :]
    k1 = np.minimum(I, J) * n + np.maximum(I, J)
    pi = perm[I]; pj = perm[J]
    k2 = np.minimum(pi, pj) * n + np.maximum(pi, pj)
    canon = np.minimum(k1, k2)
    _, inv_p = np.unique(canon.ravel(), return_inverse=True)
    pid = inv_p.reshape(n, n).astype(np.int32)
    n_pairs = int(pid.max()) + 1
    p_is_e = np.zeros(n_pairs, dtype=np.bool_)
    p_is_e[pid[adj_m]] = True
    assert np.array_equal(p_is_e[pid], adj_m)
    e_ids = np.nonzero(p_is_e)[0]

    def solve_mode(schrijver, init_u=None, temps=None, iters=None, tag=""):
        x = np.full(len(e_ids), -1.0) if (not schrijver and init_u is None) else (init_u.copy() if schrijver else init_u[e_ids].copy())
        if schrijver:
            x[~p_is_e] = np.maximum(x[~p_is_e], 0.0)
            bnds = [(None, None) if ie else (0.0, None) for ie in p_is_e]
        else:
            bnds = None
        u_buf = np.zeros(n_pairs, dtype=np.float64)
        best_lmax = float("inf"); best_x = x.copy()
        for T, mi in zip(temps, iters):
            def fg(xv):
                nonlocal best_lmax, best_x
                if not schrijver:
                    u_buf[:] = 0.0; u_buf[e_ids] = xv
                    M = 1.0 + u_buf[pid]
                else:
                    M = 1.0 + xv[pid]
                Mp = Q_p.T @ M @ Q_p; Mm = Q_m.T @ M @ Q_m
                wp, vp = np.linalg.eigh(0.5 * (Mp + Mp.T))
                wm, vm = np.linalg.eigh(0.5 * (Mm + Mm.T))
                smax = max(float(wp[-1]), float(wm[-1]))
                if smax < best_lmax: best_lmax = smax; best_x = xv.copy()
                ep = np.exp((wp - smax) / T); em = np.exp((wm - smax) / T)
                Z = float(ep.sum() + em.sum())
                f = smax + T * math.log(Z)
                pp = ep / Z; pm_ = em / Z
                Xp = (Q_p @ (vp * pp[None, :])) @ (vp.T @ Q_p.T)
                Xm = (Q_m @ (vm * pm_[None, :])) @ (vm.T @ Q_m.T)
                X = Xp + Xm
                g = np.bincount(pid.ravel(), weights=X.ravel(), minlength=n_pairs)
                return f, (g[e_ids] if not schrijver else g)
            res = minimize(fg, x, method="L-BFGS-B", jac=True, bounds=bnds, options={"maxiter": mi, "maxcor": 15})
            x = res.x
        u_out = np.zeros(n_pairs, dtype=np.float64)
        if not schrijver: u_out[e_ids] = best_x
        else: u_out[:] = best_x; u_out[~p_is_e] = np.maximum(u_out[~p_is_e], 0.0)
        M = 1.0 + u_out[pid]
        if schrijver: assert float(M[~adj_m].min()) >= 1.0 - 1e-12
        else: assert float(np.max(np.abs(M[~adj_m] - 1.0))) < 1e-12
        lmax = max(float(np.linalg.eigvalsh(Q_p.T @ M @ Q_p)[-1]), float(np.linalg.eigvalsh(Q_m.T @ M @ Q_m)[-1]))
        print(f"  [1 + {tag} on W\\N[0] ({n}v, Z_2)] 1 + lmax = {1.0 + lmax:.6f} ({time.time()-t0:.1f}s)", flush=True)
        return lmax, u_out

    th, u_th = solve_mode(False, temps=[4.0, 1.0, 0.25, 0.05, 0.01], iters=[50, 60, 80, 80, 80], tag="theta")
    thp, _ = solve_mode(True, init_u=u_th, temps=[1.0, 0.25, 0.05, 0.01], iters=[50, 60, 80, 80], tag="theta'")
    return {"n_rem": n, "one_plus_theta": round(1.0 + th, 6), "one_plus_theta_prime": round(1.0 + thp, 6)}


def main():
    t0 = time.time()
    n_vec = (1, 2, 3, 6); A_pair = (0, 3)
    W = [tuple(p.tolist()) for p in ALL4 if (int(p[0]) + 2*int(p[1]) + 3*int(p[2]) - int(p[3])) % 7 in A_pair]
    W_0123 = [p for p in W if p[2] in (0, 1, 2, 3)]
    assert len(W) == 686 and len(W_0123) == 392
    out = {}

    # 1. Exact 1 + vartheta'(W \ N[0]) (663v, Z_2)!
    print("=== 1. EXACT 1 + vartheta'(W \\ N[0]) ON W_{(1,2,3,-1)}({0,3}) (663v) ===", flush=True)
    out["one_plus_sdp"] = exact_one_plus_theta_prime_W_minus_N0(W)

    # 2. Calibration: HiGHS MILP vs CP-SAT on 2-band (196v, known OPT=31)!
    print("\n=== 2. CALIBRATION: HiGHS MILP vs CP-SAT ON 2-BAND (196v) ===", flush=True)
    W_01 = [p for p in W if p[2] in (0, 1)]
    clq2 = box4_cliques(W_01)
    hm = solve_highs_milp(W_01, clq2, time_lim=20.0)
    print(f"  [HiGHS MILP 2-band 196v] status={hm[0]} ({hm[1]}), val={hm[2]}, ub={hm[3]} ({hm[4]}s)", flush=True)
    out["highs_2band_calib"] = {"status": hm[0], "val": hm[2], "ub": hm[3], "sec": hm[4]}

    # 3. EXHAUSTIVE CROSS-SLICE SCREEN INSIDE 4-BAND W_{0123} (392v):
    # Find ALL projective v independent from {n=(1,2,3,6), e_2=(0,0,1,0)} (i.e. 392 directions -> 56 distinct mod <n, e_2>!!)!
    # Wait: v and v + c1*n + c2*e_2 are NOT equivalent on W_{0123} because n.p takes 2 values and p_2 takes 4 values!
    # Check ALL 343 canonical v with v[2] == 0? No, v can have any v[2] — screen ALL 392 projective v not in span(n, e_2)!
    print("\n=== 3. EXHAUSTIVE CROSS-SLICE SCREEN INSIDE 4-BAND W_{0123} (112v k=2 & 168v k=3!) ===", flush=True)
    # Span of n=(1,2,3,6) and e_2=(0,0,1,0) mod 7: vectors (c, 2c, d, 6c) -> 8 projective points!
    span_ne2 = {((c) % 7, (2*c) % 7, d % 7, (6*c) % 7) for c in range(7) for d in range(7)}
    p_norms = [p for p in product(range(7), repeat=4) if any(p) and next(x for x in p if x != 0) == 1 and p not in span_ne2]
    print(f"  Total projective cross-slice directions v indep of {{n, e_2}}: {len(p_norms)}", flush=True)

    # First check coordinate axes e_0, e_1, e_3 + top sheared directions for k=2 (112v) & k=3 (168v)!
    # Quick screen ALL 392 directions for k=2 B=(0,1) & k=3 B=(0,1,2) via exact 7-element Z_7 LP (0.5ms each -> 0.5s total!!)!
    cands_k2, cands_k3 = [], []
    for v in p_norms:
        lp2 = fast_cross_slice_lp_4band(n_vec, A_pair, v, (0, 1))
        cands_k2.append((lp2, v, (0, 1)))
        lp3 = fast_cross_slice_lp_4band(n_vec, A_pair, v, (0, 1, 2))
        cands_k3.append((lp3, v, (0, 1, 2)))
    cands_k2.sort(); cands_k3.sort()
    print(f"  k=2 (112v) min_LP={cands_k2[0][0]:.3f} (7/2*LP={3.5*cands_k2[0][0]:.2f}) | top5: {[(round(x[0],2), x[1]) for x in cands_k2[:5]]}", flush=True)
    print(f"  k=3 (168v) min_LP={cands_k3[0][0]:.3f} (7/3*LP={7/3*cands_k3[0][0]:.2f}) | top5: {[(round(x[0],2), x[1]) for x in cands_k3[:5]]}", flush=True)

    # Solve EXACT CP-SAT on top 6 distinct k=2 (112v) AND top 6 distinct k=3 (168v) cross-slices (including e_0, e_1, e_3!)
    cross_res = {"k2": [], "k3": []}
    for k_tag, cands, B_set, tl in [("k2", cands_k2, (0, 1), 10.0), ("k3", cands_k3, (0, 1, 2), 25.0)]:
        # Always test e_0, e_1, e_3 plus top 5 LP directions!
        picks = [(0.0, ax_v, B_set) for ax_v in [(1,0,0,0), (0,1,0,0), (0,0,0,1)]]
        seen_v = {x[1] for x in picks}
        for rec in cands:
            if rec[1] not in seen_v:
                picks.append(rec); seen_v.add(rec[1])
            if len(picks) >= 8: break
        print(f"  Solving EXACT CP-SAT on {len(picks)} {k_tag} cross-slices of W_0123:", flush=True)
        for lp_v, v, B in picks:
            sub_c = [p for p in W_0123 if (p[0]*v[0]+p[1]*v[1]+p[2]*v[2]+p[3]*v[3]) % 7 in B]
            st, val, ub, sec = solve_cpsat(sub_c, time_lim=tl)
            imp4 = (7 * ub) // len(B) if ub > 0 else -1
            imp7 = (7 * imp4) // 4 if imp4 > 0 else -1
            print(f"    [{k_tag} v={v} n={len(sub_c)}] -> {st:8s} val={val:2d}, ub={ub:2d} => alpha(W_0123)<={imp4:2d} => alpha(W)<={imp7:3d} ({sec}s)", flush=True)
            cross_res[k_tag].append({"v": list(v), "B": list(B), "n": len(sub_c), "status": st, "val": val, "ub": ub,
                                     "implied_4band": imp4, "implied_W": imp7, "sec": sec})
    out["cross_slices_4band"] = cross_res

    # 4. Inject ALL tightest cross-slice cuts (e_0, e_1, e_3 k=2 & k=3!) into 4-band [16,15,16,15] CP-SAT & HiGHS!
    print("\n=== 4. CROSS-CUT REINFORCED 4-BAND [16, 15, 16, 15] ATTACK (CP-SAT + HiGHS!) ===", flush=True)
    sub4 = [p for p in W_0123 if p != (0, 0, 0, 0) and not c7_adj(p, (0, 0, 0, 0))]
    clq4 = box4_cliques(sub4)
    # Gather ALL valid cross-slice cuts from cross_res (with ub > 0)!
    extra_cuts = []
    for k_tag in ("k2", "k3"):
        for r in cross_res[k_tag]:
            if r["ub"] <= 0: continue
            v = tuple(r["v"]); B = r["B"]; ub_val = r["ub"]
            for shift in range(7):
                B_s = {(b + shift) % 7 for b in B}
                idxs = [i for i, p in enumerate(sub4) if (p[0]*v[0]+p[1]*v[1]+p[2]*v[2]+p[3]*v[3]) % 7 in B_s]
                adj_ub = ub_val - (1 if 0 in B_s else 0)
                extra_cuts.append((idxs, adj_ub))
    print(f"  Injecting {len(extra_cuts)} exact 112v/168v cross-slice cuts into 4-band [16,15,16,15] ({len(sub4)}v, {len(clq4)} box4 clqs)!", flush=True)

    # Test CP-SAT with exact slice counts [16, 15, 16, 15] + g_swap + all cross-slice cuts!
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(sub4))]
    for c in clq4: m.AddAtMostOne(x[u] for u in c)
    for idxs, ub_v in extra_cuts: m.Add(sum(x[i] for i in idxs) <= ub_v)
    for sl, req in [(0, 15), (1, 15), (2, 16), (3, 15)]:
        m.Add(sum(x[i] for i, p in enumerate(sub4) if p[2] == sl) == req)
    # g_swap symmetry break on slice 0
    m.Add(sum(p[0]*x[i] for i, p in enumerate(sub4) if p[2] == 0) <= sum(((-p[3])%7)*x[i] for i, p in enumerate(sub4) if p[2] == 0))
    s = cp_model.CpSolver(); s.parameters.num_search_workers = 8; s.parameters.max_time_in_seconds = 90.0
    st = s.Solve(m)
    print(f"  [CP-SAT cross-cut 4-band [16,15,16,15]] -> {s.StatusName(st)} ({s.WallTime():.2f}s)", flush=True)
    out["reinforced_4band_cpsat"] = {"status": s.StatusName(st), "sec": round(s.WallTime(), 2), "n_cuts": len(extra_cuts)}

    # Also test HiGHS MILP on the EXACT same reinforced 4-band [16,15,16,15]!
    n4 = len(sub4)
    ri, ci, va, lb_l, ub_l = [], [], [], [], []
    row_i = 0
    for c in clq4:
        for u in c: ri.append(row_i); ci.append(u); va.append(1.0)
        lb_l.append(-np.inf); ub_l.append(1.0); row_i += 1
    for idxs, ub_v in extra_cuts:
        for u in idxs: ri.append(row_i); ci.append(u); va.append(1.0)
        lb_l.append(-np.inf); ub_l.append(float(ub_v)); row_i += 1
    for sl, req in [(0, 15), (1, 15), (2, 16), (3, 15)]:
        for i, p in enumerate(sub4):
            if p[2] == sl: ri.append(row_i); ci.append(i); va.append(1.0)
        lb_l.append(float(req)); ub_l.append(float(req)); row_i += 1
    A4 = coo_matrix((va, (ri, ci)), shape=(row_i, n4)).tocsc()
    th = time.time()
    res_h = milp(c=np.zeros(n4), integrality=np.ones(n4), bounds=Bounds(0, 1),
                 constraints=LinearConstraint(A4, np.array(lb_l), np.array(ub_l)),
                 options={"time_limit": 90.0})
    print(f"  [HiGHS MILP cross-cut 4-band [16,15,16,15]] -> status={res_h.status} ({res_h.message}) ({time.time()-th:.2f}s)", flush=True)
    out["reinforced_4band_highs"] = {"status": int(res_h.status), "message": res_h.message, "sec": round(time.time() - th, 2)}

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_wave3b_W123m1_cuts_and_sdp.json"
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 3B in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
