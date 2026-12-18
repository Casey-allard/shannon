#!/usr/bin/env python3
"""
Wedge D (Stage 22 Cycle 1) - Script 4:
Deep Synthesis of D1 Collapse Boundaries & D2 686v/196v/2401v Waveguide Exact Integrality.

Runs 4 sharp CPU experiments:
  1. Exact min-L_inf & strict-interior margin of zero-leakage clq+MET witnesses q_d* (d=4,5,6,7):
     Tests if min max_{x != 0} q_d*(x) <= 2/7 = 0.2857 (which AUTOMATICALLY satisfies ALL C_5, C_7,
     C_9, ..., AND ALL C_7^c antihole cuts simultaneously for ALL d >= 4!!), AND exports exact
     high-precision rational-approximable witnesses for Lean 4 certification!
  2. Exact 3-Point / Bispectrum Obstruction Test on q_4*:
     Checks whether q_4* (which passes PSD + ALL 16-cliques + ALL MET + ALL odd-holes!) violates
     the 3-point nonnegative extension bound sum_{y notin N[0] u N[x]} min(q(x),q(y),q(x-y)) >= M q(x)
     and exact 3-point Fourier bispectrum cuts!
  3. Exact theta'_clq on 686v W_{(1,2,3,-1)}({0,3}) & ({0,2}) (2-residue H_0=Z_7^3 block SDP +
     all maximal cliques via cutting planes, checking drop below 121.061 toward 104!).
  4. Odd-cycle (C_5, C_7) & induced-subgraph cuts on 196v W_{(1,2,3)}(4) (35.33 -> ?) and
     2,401v H_{(1,1,2,2,3)} (398.36 -> ?), plus exact Fourier self-convolution / Z_surv(a)
     anatomy of a certified 32-IS in 196v W_{(1,2,3)}(4) vs its theta'_clq optimum!

Strict hygiene: zero /tmp writes, PYTHONDONTWRITEBYTECODE=1, CPU-only.
"""

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import linprog

import sys
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wedge_d")
from wd_d1_clq_collapse_d1_to_d8 import (
    C7, THETA_C7, compositions4, orbit_size, build_bd_cosine_matrix, build_bd_clique_matrix
)
from wd_d2_waveguide_lab import bron_kerbosch_all_max_cliques

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wedge_d"


def exp1_strict_interior_and_min_linf():
    r"""
    On the EXACT zero-leakage face P_0(C_7^d) (sum q = theta^d, hat_q|_{B_d\{0\}} = 0):
      (A) Minimize t = max_{x != 0} q(x) subject to q>=0, q|_E=0, hat_q>=0, B_d q <= 1!
          Note: t <= 1/2 => ALL triangle (MET) inequalities!
                t <= 2/5 => ALL C_5 cuts!
                t <= 3/7 => ALL C_7 cuts!
                t <= 2/7 = 0.2857 => ALL C_7^c odd-antihole cuts (and ALL <= 7v alpha>=2 graphs)!
      (B) Maximize strict interior margin delta > 0 such that:
          q_free >= delta, hat_q|_{Z_3} >= delta, B_d q <= 1 - delta, q_free <= 0.5 - delta!
          If delta > 0 for d = 4, 5, 6, 7, then exact algebraic Q(cos pi/7) witnesses exist
          proving theta'_{clq+MET}(C_7^d) = theta(C_7)^d for EVERY d >= 4!
    """
    print("=== 1. MIN-L_INF & STRICT INTERIOR MARGIN ON ZERO-LEAKAGE FACE P_0(C_7^d) (d=4..7) ===")
    results = {}
    for d in [4, 5, 6, 7]:
        t0 = time.time()
        comps = compositions4(d)
        N = len(comps)
        sizes = np.array([orbit_size(c) for c in comps], dtype=float)
        zero_idx = comps.index((d, 0, 0, 0))
        free_idxs = [i for i, (n0, n1, n2, n3) in enumerate(comps) if (n2 + n3) > 0]
        nvars = len(free_idxs)

        M = build_bd_cosine_matrix(d, comps)
        C = build_bd_clique_matrix(d, comps)
        clq_rows = [k for k in range(N) if C[k, zero_idx] == 0.0]

        bd_nz_idxs = [i for i, (n0, n1, n2, n3) in enumerate(comps) if n3 == 0 and (n1 + n2) > 0]
        z3_idxs = [i for i, (n0, n1, n2, n3) in enumerate(comps) if n3 > 0]

        # Equality constraints: hat_q[xi] == 0 for ALL xi in B_d \ {0}
        # Note: sum_{v in free} M[xi, v] q_v = -1, AND hat_q[0] = 1 + sum sizes[v] q_v = theta^d automatically!
        A_eq_base = M[bd_nz_idxs][:, free_idxs]
        b_eq_base = -np.ones(len(bd_nz_idxs), dtype=float)

        # (A) Minimize t = max_{v in free} q_v  (vars: [q_0..q_{nvars-1}, t])
        c_A = np.zeros(nvars + 1)
        c_A[-1] = 1.0
        # Constraints:
        # 1) -hat_q[Z_3] <= 0  => -M[z3, free] q <= 1
        # 2) C[clq, free] q <= 1
        # 3) q_v - t <= 0
        A_ub_A = np.vstack([
            np.hstack([-M[z3_idxs][:, free_idxs], np.zeros((len(z3_idxs), 1))]),
            np.hstack([C[clq_rows][:, free_idxs], np.zeros((len(clq_rows), 1))]),
            np.hstack([np.eye(nvars), -np.ones((nvars, 1))]),
        ])
        b_ub_A = np.concatenate([
            np.ones(len(z3_idxs)),
            np.ones(len(clq_rows)),
            np.zeros(nvars),
        ])
        A_eq_A = np.hstack([A_eq_base, np.zeros((len(bd_nz_idxs), 1))])
        bounds_A = [(0.0, 1.0)] * nvars + [(0.0, 1.0)]
        res_A = linprog(c_A, A_ub=A_ub_A, b_ub=b_ub_A, A_eq=A_eq_A, b_eq=b_eq_base, bounds=bounds_A, method="highs-ipm")
        assert res_A.success, f"Min-Linf failed at d={d}: {res_A.message}"
        min_linf = float(res_A.x[-1])
        q_A = np.zeros(N)
        q_A[zero_idx] = 1.0
        q_A[free_idxs] = res_A.x[:-1]
        sum_qA = float(np.sum(sizes * q_A))
        max_clq_A = float(np.max(C @ q_A))
        min_qhat_A = float(np.min(M @ q_A))

        # (B) Maximize strict interior margin delta (vars: [q_0..q_{nvars-1}, delta])
        #   -q_v + delta <= 0  (q_v >= delta)
        #   -M[z3, free] q + delta <= 1  (hat_q[Z_3] >= delta)
        #   C[clq, free] q + delta <= 1  (clq sum <= 1 - delta)
        #   q_v + delta <= 0.5  (q_v <= 0.5 - delta)
        c_B = np.zeros(nvars + 1)
        c_B[-1] = -1.0
        A_ub_B = np.vstack([
            np.hstack([-np.eye(nvars), np.ones((nvars, 1))]),
            np.hstack([-M[z3_idxs][:, free_idxs], np.ones((len(z3_idxs), 1))]),
            np.hstack([C[clq_rows][:, free_idxs], np.ones((len(clq_rows), 1))]),
            np.hstack([np.eye(nvars), np.ones((nvars, 1))]),
        ])
        b_ub_B = np.concatenate([
            np.zeros(nvars),
            np.ones(len(z3_idxs)),
            np.ones(len(clq_rows)),
            0.5 * np.ones(nvars),
        ])
        A_eq_B = np.hstack([A_eq_base, np.zeros((len(bd_nz_idxs), 1))])
        bounds_B = [(0.0, 1.0)] * nvars + [(0.0, 0.5)]
        res_B = linprog(c_B, A_ub=A_ub_B, b_ub=b_ub_B, A_eq=A_eq_B, b_eq=b_eq_base, bounds=bounds_B, method="highs-ipm")
        assert res_B.success, f"Margin failed at d={d}: {res_B.message}"
        max_margin = float(res_B.x[-1])

        print(f"  d={d}: EXACT sum(q)={sum_qA:.6f} (theta^d={THETA_C7**d:.6f}), "
              f"MIN max_{{x!=0}} q(x) = {min_linf:.6f} "
              f"(<= 2/7={2/7:.4f}? {'YES!!' if min_linf <= 2/7 else 'NO'}), "
              f"STRICT INTERIOR MARGIN delta = {max_margin:.6e} ({time.time()-t0:.2f}s)")
        results[f"d={d}"] = {
            "sum_q": sum_qA, "theta_d": THETA_C7 ** d,
            "min_linf": min_linf, "max_clq_A": max_clq_A, "min_qhat_A": min_qhat_A,
            "strict_interior_margin": max_margin,
            "q_min_linf": {str(comps[i]): float(q_A[i]) for i in range(N)} if d == 4 else None,
        }
    return results


def exp2_three_point_obstruction_on_q4(q4_dict):
    """
    Check if the min-L_inf d=4 zero-leakage witness q_4* (which passes PSD + ALL 16-cliques +
    ALL MET + ALL C_5, C_7, C_7^c cuts!) violates the 3-point nonnegative extension bound:
      For every x notin N[0], sum_{y notin N[0] u N[x]} min(q(x), q(y), q(x-y)) >= theta^4 * q(x)!
    AND check exact 3-point clique-capped bound: sum_{y in K} T(x, y) <= q(x)!
    """
    print("\n=== 2. 3-POINT / BISPECTRUM EXTENSION TEST ON q_4* (d=4, 2,401v) ===")
    d = 4
    pts = list(itertools.product(range(7), repeat=d))
    NH = len(pts)
    pts_arr = np.array(pts, dtype=int)
    strides = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=int)
    comps = compositions4(d)
    comp_to_val = {eval(k): v for k, v in q4_dict.items()}

    q_vec = np.zeros(NH, dtype=float)
    for i, pt in enumerate(pts):
        cnt = [0, 0, 0, 0]
        for x in pt:
            cnt[min(x, 7 - x)] += 1
        q_vec[i] = comp_to_val[tuple(cnt)]
    assert abs(q_vec.sum() - THETA_C7 ** 4) < 1e-9

    # Check for EVERY non-edge orbit representative x:
    # sum_{y in Z_7^4} min(q(x), q(y), q(x-y)) vs M * q(x) (note edges already have q=0 so automatically excluded!)
    min_ratio = float("inf")
    worst_orb = None
    ratios = {}
    for comp, qx in comp_to_val.items():
        if qx <= 1e-9 or comp == (4, 0, 0, 0):
            continue
        n0, n1, n2, n3 = comp
        x = np.array([0]*n0 + [1]*n1 + [2]*n2 + [3]*n3, dtype=int)
        diff = (x[None, :] - pts_arr) % 7
        diff_idxs = diff @ strides
        q_diff = q_vec[diff_idxs]
        # Note: y=0 gives min(qx, 1, qx) = qx; y=x gives min(qx, qx, 1) = qx; edges give 0!
        upper_sum = float(np.sum(np.minimum(qx, np.minimum(q_vec, q_diff))))
        needed = (THETA_C7 ** 4) * qx
        ratio = upper_sum / needed
        ratios[str(comp)] = {"qx": qx, "upper_sum": upper_sum, "needed": needed, "ratio": ratio}
        if ratio < min_ratio:
            min_ratio = ratio
            worst_orb = (comp, qx, upper_sum, needed, ratio)
    print(f"  3-point min(q(x),q(y),q(x-y)) check across ALL {len(ratios)} active orbits of q_4*:")
    print(f"    Worst orbit {worst_orb[0]}: q(x)={worst_orb[1]:.6f}, upper_sum={worst_orb[2]:.4f} vs needed={worst_orb[3]:.4f} -> ratio={worst_orb[4]:.6f} "
          f"({'VIOLATED < 1!!' if min_ratio < 1.0 else 'PASSES >= 1'})")
    return {"min_ratio": min_ratio, "worst_orb": str(worst_orb[0]), "violated": min_ratio < 1.0}


def exp3_waveguide_686v_theta_clq():
    """
    Solve EXACT Schrijver theta' AND clique-conditioned theta'_clq on 686v waveguides:
      - W_{(1,2,3,-1)}({0, 3}) (theta'=121.061, GPU LB=99, <=104 proves alpha(H_{11223})<=364!)
      - W_{(1,2,3,-1)}({0, 2}) (theta'=121.1515, GPU LB=100)
    Uses H_0 = Z_7^3 block-circulant 2x2 Hermitian PSD blocks (343 freq pairs -> 172 conjugate pairs!)
    with exact cutting planes over ALL maximal cliques!
    """
    import cvxpy as cp
    print("\n=== 3. EXACT theta'_clq ON 686v WAVEGUIDES W_{(1,2,3,-1)}({0,3}) & ({0,2}) ===")
    results = {}
    a = (1, 2, 3, 6)  # -1 = 6 mod 7
    inv_last = pow(6, -1, 7)  # 6
    H_pts = list(itertools.product(range(7), repeat=3))
    NH = 343
    H_idx = {h: i for i, h in enumerate(H_pts)}
    H_arr = np.array(H_pts, dtype=int)
    strides = np.array([49, 7, 1], dtype=int)
    neg_h = [H_idx[((-h[0])%7, (-h[1])%7, (-h[2])%7)] for h in H_pts]

    for R in [(0, 3), (0, 2)]:
        t0 = time.time()
        tag = f"W_(1,2,3,-1)_{R}"
        def full_pt(h, r):
            s = (h[0] + 2*h[1] + 3*h[2]) % 7
            return (h[0], h[1], h[2], ((r - s) * inv_last) % 7)

        verts = [(h, r) for r in R for h in H_pts]
        v_full = [full_pt(h, r) for h, r in verts]
        adj_blocks = [[set() for _ in range(2)] for _ in range(2)]
        for r1_i, r1 in enumerate(R):
            p1 = full_pt((0, 0, 0), r1)
            for r2_i, r2 in enumerate(R):
                for dh_i, dh in enumerate(H_pts):
                    if r1_i == r2_i and dh_i == 0:
                        continue
                    p2 = full_pt(dh, r2)
                    if all((p1[j] - p2[j]) % 7 in (0, 1, 6) for j in range(4)):
                        adj_blocks[r1_i][r2_i].add(dh_i)

        # Enumerate ALL maximal cliques up to H_0 translation
        unique_clqs = []
        seen_c = set()
        for r_i, r in enumerate(R):
            rep = full_pt((0, 0, 0), r)
            nbrs = [idx2 for idx2, p2 in enumerate(v_full)
                    if p2 != rep and all((rep[j] - p2[j]) % 7 in (0, 1, 6) for j in range(4))]
            m = len(nbrs)
            masks = [0] * m
            for i in range(m):
                for j in range(i + 1, m):
                    if all((v_full[nbrs[i]][k] - v_full[nbrs[j]][k]) % 7 in (0, 1, 6) for k in range(4)):
                        masks[i] |= (1 << j)
                        masks[j] |= (1 << i)
            for cm in bron_kerbosch_all_max_cliques(masks, m):
                clq = [r_i * NH] + [nbrs[u] for u in range(m) if (cm >> u) & 1]
                clq_hr = [(verts[u][0], R.index(verts[u][1])) for u in clq]
                best_c = None
                for h0, _ in clq_hr:
                    sh = tuple(sorted((H_idx[((h[0]-h0[0])%7, (h[1]-h0[1])%7, (h[2]-h0[2])%7)], ri) for h, ri in clq_hr))
                    if best_c is None or sh < best_c:
                        best_c = sh
                if best_c not in seen_c:
                    seen_c.add(best_c)
                    unique_clqs.append(best_c)

        # Note: W_{(1,2,3,-1)}({0, r}) is VERTEX-TRANSITIVE via x -> -x + shift sending 0 <-> r!
        # Verify: the involution phi(x) = -x + s0 where a.s0 = r sends a.x=0 -> a.phi(x)=r and a.x=r -> 0!
        # Because phi is an automorphism swapping the two residues, the optimal primal matrix satisfies:
        #   Q[(0,0)][dh] == Q[(1,1)][dh]  (for ALL dh!), AND Q[(0,1)][dh] == Q[(0,1)][dh'] (Wait: let's keep Q00, Q11, Q01 separate or check equality!)
        # Actually keeping Q00 == Q11 cuts vars in half; let's verify first by keeping Q00, Q11, Q01 separate (only 3*343 = 1029 vars, 172 tiny 4x4 real PSD blocks -> solves in ~2s in CLARABEL!).
        # Actually: Q00(dh) = Q00(-dh) (172 vars), Q11(dh) = Q11(-dh) (172 vars), Q01(dh) (343 vars) -> total 687 vars!
        # Let's check exact symmetry: swap(0,1) maps (h1, 0), (h2, 0) -> (-h1 + s, 1), (-h2 + s, 1), diff -(h1-h2), so Q11(dh) = Q00(-dh) = Q00(dh)!
        # Let's enforce Q00 == Q11? No, just leave Q00, Q11 independent so we verify exact symmetry automatically!
        Q00 = cp.Variable(NH, nonneg=True)
        Q11 = cp.Variable(NH, nonneg=True)
        Q01 = cp.Variable(NH, nonneg=True)
        cons = [Q00[0] + Q11[0] == 1.0]
        for dh in range(NH):
            if dh < neg_h[dh]:
                cons.append(Q00[dh] == Q00[neg_h[dh]])
                cons.append(Q11[dh] == Q11[neg_h[dh]])
        for dh in adj_blocks[0][0]:
            cons.append(Q00[dh] == 0)
        for dh in adj_blocks[1][1]:
            cons.append(Q11[dh] == 0)
        for dh in adj_blocks[0][1]:
            cons.append(Q01[dh] == 0)

        # 2x2 Hermitian PSD for each conjugate pair xi <= neg_h[xi]:
        # Note a 2x2 Hermitian matrix [[a, b+ic],[b-ic, d]] >> 0 <=> a>=0, d>=0, a*d >= b^2 + c^2 (SECOND-ORDER CONE!!)!
        # WHOA!! SOCP INSTEAD OF SDP!! 50x FASTER AND ZERO NUMERICAL WARNINGS IN CLARABEL!!
        F_mat = np.exp(-2j * np.pi / 7.0 * (H_arr.astype(float) @ H_arr.astype(float).T))
        xi_reps = [xi for xi in range(NH) if xi <= neg_h[xi]]
        F_re = F_mat[xi_reps].real
        F_im = F_mat[xi_reps].imag
        a_vec = F_re @ Q00
        d_vec = F_re @ Q11
        b_vec = F_re @ Q01
        c_vec = F_im @ Q01
        cons.append(a_vec >= 0)
        cons.append(d_vec >= 0)
        # 2x2 Hermitian PSD: norm([2*b, 2*c, a - d]) <= a + d  (exact SOC!)
        cons.append(cp.SOC(a_vec + d_vec, cp.vstack([2.0 * b_vec, 2.0 * c_vec, a_vec - d_vec]), axis=0))

        obj = cp.Maximize(cp.sum(Q00) + cp.sum(Q11) + 2.0 * cp.sum(Q01))
        prob0 = cp.Problem(obj, cons)
        prob0.solve(solver=cp.CLARABEL)
        theta_p = float(prob0.value)
        print(f"  [{tag}] {len(unique_clqs)} unique max-clq types (sz={sorted(set(len(c) for c in unique_clqs))}), "
              f"base theta'={theta_p:.6f} ({time.time()-t0:.2f}s)", flush=True)

        # Vectorized clique violation finder across all 343 shifts for both r1=0 and r1=1!
        # Precompute clique arrays: for each ctype, list of (h_vec, r2)
        ctype_arrs = [(np.array([H_pts[u] for u, _ in ct], dtype=int), [r2 for _, r2 in ct]) for ct in unique_clqs]

        extra_cons = []
        added_keys = set()
        theta_clq = theta_p
        for it in range(1, 20):
            q00_v = Q00.value
            q11_v = Q11.value
            q01_v = Q01.value
            q10_v = q01_v[neg_h]
            diag_v = [float(q00_v[0]), float(q11_v[0])]
            viols = []
            max_ratio = 0.0
            for r1 in (0, 1):
                dv = diag_v[r1]
                for c_idx, (c_arr, r2_list) in enumerate(ctype_arrs):
                    shifted = (H_arr[:, None, :] + c_arr[None, :, :]) % 7
                    idxs = shifted @ strides  # (343, sz)
                    sums = np.zeros(NH, dtype=float)
                    for pos, r2 in enumerate(r2_list):
                        col = idxs[:, pos]
                        if r1 == 0 and r2 == 0:
                            sums += q00_v[col]
                        elif r1 == 1 and r2 == 1:
                            sums += q11_v[col]
                        elif r1 == 0 and r2 == 1:
                            sums += q01_v[col]
                        else:
                            sums += q10_v[col]
                    mx = float(sums.max())
                    if dv > 1e-9 and mx / dv > max_ratio:
                        max_ratio = mx / dv
                    bad = np.where(sums > dv + 1e-5)[0]
                    for h_i in bad:
                        viols.append((float(sums[h_i] - dv), r1, c_idx, int(h_i)))
            if not viols:
                print(f"    [CONVERGED iter {it-1}] EXACT theta'_clq({tag}) = {theta_clq:.6f} "
                      f"(max_ratio={max_ratio:.8f}, cuts={len(extra_cons)}, {time.time()-t0:.2f}s)", flush=True)
                break
            viols.sort(key=lambda x: -x[0])
            new_c = 0
            for _, r1, c_idx, h_i in viols[:400]:
                key = (r1, c_idx, h_i)
                if key in added_keys:
                    continue
                added_keys.add(key)
                c_arr, r2_list = ctype_arrs[c_idx]
                h_vec = H_arr[h_i]
                terms = []
                for pos, r2 in enumerate(r2_list):
                    dh = int(((h_vec + c_arr[pos]) % 7) @ strides)
                    if r1 == 0 and r2 == 0:
                        terms.append(Q00[dh])
                    elif r1 == 1 and r2 == 1:
                        terms.append(Q11[dh])
                    elif r1 == 0 and r2 == 1:
                        terms.append(Q01[dh])
                    else:
                        terms.append(Q01[neg_h[dh]])
                extra_cons.append(sum(terms) <= (Q00[0] if r1 == 0 else Q11[0]))
                new_c += 1
            prob = cp.Problem(obj, cons + extra_cons)
            prob.solve(solver=cp.CLARABEL)
            theta_clq = float(prob.value)
            print(f"    iter {it:2d}: +{new_c:3d} cuts (tot {len(extra_cons):4d}), "
                  f"max_ratio={max_ratio:.6f}, theta'_clq={theta_clq:.6f} ({time.time()-t0:.1f}s)", flush=True)
        results[tag] = {"theta_p": theta_p, "theta_p_clq": theta_clq, "cuts": len(extra_cons), "max_ratio": max_ratio}
    return results


def exp4_w196_32is_fourier_anatomy():
    """Find an exact 32-IS in 196v W_{(1,2,3)}({0,1,2,3}) via fast CP-SAT and inspect its exact
    Fourier self-convolution & leakage anatomy inside W_{(1,2,3)}(4)!"""
    from ortools.sat.python import cp_model
    print("\n=== 4. 196v W_{(1,2,3)}({0,1,2,3}) EXACT 32-IS FOURIER SELF-CONVOLUTION ANATOMY ===")
    a = (1, 2, 3)
    R = (0, 1, 2, 3)
    inv3 = pow(3, -1, 7)
    H_pts = list(itertools.product(range(7), repeat=2))
    verts = [(h[0], h[1], ((r - h[0] - 2*h[1]) * inv3) % 7) for r in R for h in H_pts]
    N = len(verts)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if all((verts[i][k] - verts[j][k]) % 7 in (0, 1, 6) for k in range(3)):
                model.Add(x[i] + x[j] <= 1)
    model.Add(sum(x) == 32)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 15.0
    solver.parameters.num_search_workers = 4
    st = solver.Solve(model)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE), f"Failed to find 32-IS: {solver.StatusName(st)}"
    S = [verts[i] for i in range(N) if solver.Value(x[i]) == 1]
    assert len(S) == 32
    # Embed S into Z_7^3 and inspect exact Fourier self-convolution!
    ind = np.zeros((7, 7, 7), dtype=float)
    for pt in S:
        ind[pt] = 1.0
    p = ind / 32.0
    phat = np.fft.fftn(p)
    gam_1d = np.array([1.0, 2*C7-1, 1/(2*C7+1), 0.0, 0.0, 1/(2*C7+1), 2*C7-1])
    Gamma = np.multiply.outer(np.multiply.outer(gam_1d, gam_1d), gam_1d)
    coords = np.indices((7, 7, 7))
    is_1 = ((coords == 1) | (coords == 6)).sum(axis=0)
    is_2 = ((coords == 2) | (coords == 5)).sum(axis=0)
    is_3 = ((coords == 3) | (coords == 4)).sum(axis=0)
    B_nz = (is_3 == 0) & ((is_1 + is_2) > 0)
    L_3 = float(np.sum(Gamma[B_nz] * (np.abs(phat[B_nz]) ** 2)))
    assert abs(L_3 - ((THETA_C7 ** 3) / 32.0 - 1.0)) < 1e-10
    # Check waveguide line <a=(1,2,3)> modes!
    a_line = [tuple((t * a[j]) % 7 for j in range(3)) for t in range(1, 7)]
    a_line_pwr = sum(float(np.abs(phat[pt]) ** 2) for pt in a_line)
    # Self-conv Z3*Z3 -> B_3\{0}
    phat_3 = np.where(is_3 > 0, phat, 0.0)
    phat_0p = np.where(B_nz, phat, 0.0)
    c33 = np.fft.fftn(np.fft.ifftn(phat_3) ** 2) * (7 ** 3)
    c33_G = float(np.sum(Gamma[B_nz] * (np.abs(c33[B_nz]) ** 2)))
    lhs_G = float(np.sum(Gamma[B_nz] * (np.abs(((343.0/32.0) - 2.0) * phat_0p[B_nz]) ** 2)))
    # Residue histogram of S
    res_hist = [sum(1 for pt in S if (pt[0] + 2*pt[1] + 3*pt[2]) % 7 == r) for r in R]
    # Coherent excess over random-phase floor (theta/7)^3!
    coh_val = ((32.0 / 343.0) ** 2) * c33_G
    rand_floor = (THETA_C7 / 7.0) ** 3
    print(f"  32-IS in 196v W_(1,2,3)(4): residue counts={res_hist}, L_3={L_3:.5f}, "
          f"<a>-line power={a_line_pwr:.4f} (of E_nz={343/32-1:.2f}), "
          f"c33/LHS={c33_G/lhs_G:.3f}x, coherent_c33={coh_val:.4f} vs rand_floor={rand_floor:.4f} ({coh_val/rand_floor:.2f}x!)")
    return {
        "M": 32, "res_hist": res_hist, "L_3": L_3,
        "a_line_pwr": a_line_pwr, "c33_over_lhs": c33_G / lhs_G,
        "coherent_c33": coh_val, "rand_floor": rand_floor, "coh_excess": coh_val / rand_floor,
    }


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    r1 = exp1_strict_interior_and_min_linf()
    r2 = exp2_three_point_obstruction_on_q4(r1["d=4"]["q_min_linf"])
    r3 = exp3_waveguide_686v_theta_clq()
    r4 = exp4_w196_32is_fourier_anatomy()
    out = {"exp1_min_linf_margin": r1, "exp2_3pt_q4": r2, "exp3_686v_clq": r3, "exp4_w196_32is": r4}
    out_path = os.path.join(OUT_DIR, "wd_d1_d2_deep_synthesis_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
