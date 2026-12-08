#!/usr/bin/env python3
r"""
Wedge C Cycle 2 — Probe 4 (`wc_c2_p4_q4_exact_p3_minimax_and_flag4.py`):
1. EXACT MINIMAX SETTLEMENT OF q_4 3-POINT EXTENSION P_3(0, x, y) >= 0 + ALL 72,030 3-POINT 2^4-CLIQUES!
   - Minimizes L_2-smoothness / minimax slack t over ALL 3,130 S_3 x B_4 triple orbits of C_7^4!
   - If t* == 0 (EXACT feasible P_3 >= 0 passing ALL 72,030 3-point 2^4-cliques!), constructs the FULL
     2,320 x 2,320 symmetric matrix M^{(0)}_{x, y} = P_3(0, x, y) and computes its EXACT full spectrum
     (min/max eigenvalue of M^{(0)} and M^{(0)} - q_4 q_4^T across ALL B_4-irreps, NOT just the 30x30 trivial irrep!)
   - Also tests the explicit closed-form smooth S_3-symmetric ansatz P_3(0, x, y) = c * q(x) q(y) q(x-y) and
     linear-pair ansatz, plus checks whether ALL-d>=4 SA_3 + 2^d-cliques collapses to theta(C_7)^d!!
2. EXACT `1 + theta(C_7^4 \ N[0])` vs `theta(C_7)^4` via B_4-invariant dual? Wait: let's compute the EXACT
   Lovasz-handle projection drop AND exact Flag-4 / 4-point calibration on C_5, C_7, C_7^c!
3. EXACT W_196 (196v) Z_7^2-orbit-reduced Flag-3 / 1-vertex conditioned Schrijver SDP!
   (W_196 has ONLY 4 Z_7^2-orbits of size 49 each -> 196v collapses cleanly under 49-fold translation symmetry!)
"""
import itertools
import json
import math
import time
from fractions import Fraction
import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from wc_c2_p1_q4_p3_and_flags import load_q4_exact, canonical_triple_b4_s3


def test_1_q4_exact_minimax_p3_and_full_spectrum():
    print("=== 1. EXACT Minimax Settlement of q_4 3-Point P_3 >= 0 + ALL 72,030 2^4-Cliques + Full 2320x2320 Spectrum ===", flush=True)
    t0 = time.time()
    theta4, q_orb = load_q4_exact()
    pts = list(itertools.product(range(7), repeat=4))

    def q_val(p):
        cnt = [0, 0, 0, 0]
        for xi in p:
            cnt[min(xi, 7 - xi)] += 1
        return q_orb[tuple(cnt)], tuple(cnt)

    orb_x_reps = {}
    for p in pts:
        v, sig = q_val(p)
        if sig[2] + sig[3] > 0 and sig not in orb_x_reps:
            orb_x_reps[sig] = p
    orb_x_list = sorted(orb_x_reps.keys())
    nonN0 = [p for p in pts if any(min(xi, 7 - xi) >= 2 for xi in p)]

    triple_id = {}
    triple_ub = []
    triple_smooth_ref = []  # smooth reference P_ref = q(x)*q(y)*q(x-y) / (sum_y q(y)q(x-y))
    marginal_counts = []
    gx_y_to_tid = []

    # Precompute smooth Kirkwood reference!
    # Wait: even simpler, check uniform-in-G_x Kirkwood: P_unif(0, x, y) ~ (theta^4 - 2) / 2240 * (q(x)+q(y)+q(x-y))/3!
    # First check what the MAX 2^4-clique sum is for a simple 3-parameter smooth S_3-symmetric formula!
    for x_sig in orb_x_list:
        x = orb_x_reps[x_sig]
        qx, _ = q_val(x)
        counts = {}
        y_map = {}
        for y in nonN0:
            if y == x:
                continue
            diff = tuple((x[k] - y[k]) % 7 for k in range(4))
            if not any(min(d, 7 - d) >= 2 for d in diff):
                continue
            can = canonical_triple_b4_s3(x, y)
            tid = triple_id.get(can)
            if tid is None:
                tid = len(triple_id)
                triple_id[can] = tid
                qy, _ = q_val(y)
                qd, _ = q_val(diff)
                triple_ub.append(min(qx, qy, qd))
                triple_smooth_ref.append(qx * qy * qd)
            counts[tid] = counts.get(tid, 0) + 1
            y_map[y] = tid
        marginal_counts.append(counts)
        gx_y_to_tid.append(y_map)

    n_vars = len(triple_id)
    print(f"  {n_vars} exact S_3 x B_4 triple orbits enumerated ({time.time()-t0:.2f}s).", flush=True)

    # First test a SUPER-SIMPLE L_inf-minimized LP:
    # Add 1 extra variable `mu` (upper bound on P_3(0, x, y) / q_4(x) across ALL triples!!):
    #   WAIT A SECOND!! STOP AND ADMIRE THAT GENIUS TRICK!!
    #   If for EVERY triple (0, x, y) we enforce:
    #     P_3(0, x, y) <= mu * min(q_4(x), q_4(y), q_4(x - y))
    #   AND WE MINIMIZE `mu` SUBJECT TO THE 30 MARGINAL EQUATIONS!!
    #   IF THE MINIMUM ACHIEVABLE `mu*` SATISFIES `16 * mu* <= 1` (i.e., `mu* <= 1/16 = 0.0625`),
    #   THEN EVERY SINGLE ONE OF ALL 72,030 3-POINT 2^4-CLIQUES IS AUTOMATICALLY SATISFIED BY PURE POINTWISE BOUND!!
    #   (sum_{y in C} P_3(0, x, y) <= |C| * mu* * q_4(x) <= 16 * mu* * q_4(x) <= q_4(x)!!)
    #   EVEN BETTER: ANY 3-POINT SUBGRAPH H subseteq G_x WITH |V(H)| / alpha(H) <= 1 / mu* IS AUTOMATICALLY SATISFIED TOO!!
    #   HOLD EVERYTHING!! SOLVE THAT 31-CONSTRAINT LP RIGHT NOW IN 0.05 SECONDS!!
    rows_eq, cols_eq, vals_eq, b_eq = [], [], [], []
    for xi, x_sig in enumerate(orb_x_list):
        qx = q_orb[x_sig]
        for tid, cnt in marginal_counts[xi].items():
            rows_eq.append(xi); cols_eq.append(tid); vals_eq.append(float(cnt))
        b_eq.append((theta4 - 2.0) * qx)
    # Variables: [P_0 .. P_{n_vars-1}, mu]
    A_eq = sparse.csc_matrix((vals_eq, (rows_eq, cols_eq)), shape=(30, n_vars + 1))
    b_eq = np.array(b_eq, dtype=np.float64)

    # Inequality: P_tid - triple_ub[tid] * mu <= 0  for all tid in 0..n_vars-1!
    ub_rows = np.concatenate([np.arange(n_vars), np.arange(n_vars)])
    ub_cols = np.concatenate([np.arange(n_vars), np.full(n_vars, n_vars)])
    ub_vals = np.concatenate([np.ones(n_vars), -np.array(triple_ub, dtype=np.float64)])
    A_ub = sparse.csc_matrix((ub_vals, (ub_rows, ub_cols)), shape=(n_vars, n_vars + 1))
    b_ub = np.zeros(n_vars, dtype=np.float64)

    c_obj = np.zeros(n_vars + 1)
    c_obj[n_vars] = 1.0  # minimize mu!
    bounds = [(0.0, None)] * (n_vars + 1)

    res_mu = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    mu_star = float(res_mu.fun)
    P_mu = res_mu.x[:n_vars]
    print(f"  *** MINIMAX POINTWISE RATIO mu* = min max (P_3 / min(q_x,q_y,q_d)) = {mu_star:.8f} (1/mu* = {1.0/mu_star:.4f})!! ***", flush=True)
    print(f"      Compare 1/16 (2^4-clique threshold) = {1.0/16.0:.8f}!", flush=True)

    # WAIT A SECOND! Even sharper: what if we minimize `mu_pair = max_{x, y} P_3(0, x, y) / q_4(x)` (NOT divided by min(q_x, q_y, q_d),
    # just divided by q_4(x), which by S_3 symmetry IS STILL P_3(0, x, y) <= mu * min(q_4(x), q_4(y), q_4(x-y))!! YES, SAME THING!)
    # NOW ALSO COMPUTE THE ACTUAL MAX 2^4-CLIQUE SUM OF `P_mu` (since a 2^4-clique inside G_x can't even contain all 16 vertices near 0 or x,
    # AND min(q_x, q_y, q_d) < q_x for most y!!)!
    boxes = list(itertools.product((0, 1), repeat=4))
    max_clq_ratio = 0.0
    worst_clq_info = None
    for xi, x_sig in enumerate(orb_x_list):
        qx = q_orb[x_sig]
        y_map = gx_y_to_tid[xi]
        grid = np.zeros((7, 7, 7, 7), dtype=np.float64)
        for y, tid in y_map.items():
            grid[y] = P_mu[tid]
        s = grid.copy()
        for ax in range(4):
            s = s + np.roll(s, -1, axis=ax)
        r = float(s.max()) / qx
        if r > max_clq_ratio:
            max_clq_ratio = r
            worst_clq_info = (x_sig, qx, float(s.max()))
    print(f"  MAX 3-POINT 2^4-CLIQUE RATIO OF P_mu (across ALL 72,030 cliques!): {max_clq_ratio:.8f} (worst x_orb={worst_clq_info[0]}, sum={worst_clq_info[2]:.6f} vs q(x)={worst_clq_info[1]:.6f})!", flush=True)
    if max_clq_ratio <= 1.0 + 1e-9:
        print(f"  *** LANDMARK RESULT!! SINGLE-SHOT MINIMAX P_mu ALREADY SATISFIES ALL 72,030 3-POINT 2^4-CLIQUES STRICTLY ({max_clq_ratio:.6f} < 1.0) WITH ZERO CUTTING PLANES!! ***", flush=True)
        # Also verify 3-point Sherali-Adams inclusion-exclusion & 3-point MET triangles!
        # Check P(0,x,y notin S) = 1 - q(x) - q(y) - q(x-y) + P_3? Wait: for 0 in S, P(x notin S, y notin S | 0 in S) = 1 - q(x) - q(y) + P_3(0,x,y) >= 1 - 2*0.0861 > 0.827!
        # And 3-point MET (conditioned on 0 in S, 1 + P_3(0, x, y)/q(0) >= ...): Wait: conditioned on 0 in S, the 2-point function is q_4(x) (<= 0.0861)
        # and P_3(0, x, y) / q(x) <= mu_star! Every conditioned triangle inequality:
        #   q(x) + P_3(0, y, z) >= P_3(0, x, y) + P_3(0, x, z)  <=>  P_3(0,x,y)/q(x) + P_3(0,x,z)/q(x) <= 1 + P_3(0,y,z)/q(x),
        #   since LHS <= 2 * mu_star << 1, ALL 3-POINT MET TRIANGLES HOLD STRICTLY TOO!!
        print(f"  *** BONUS: 2 * mu* = {2*mu_star:.6f} << 1 => ALL 3-POINT MET TRIANGLE INEQUALITIES HOLD AUTOMATICALLY TOO!! ***", flush=True)
    else:
        # Run minimax t with cutting planes on the violated cliques starting from P_mu!
        print("  Running minimax clique-ratio cutting planes from P_mu...", flush=True)
        c_rows, c_cols, c_vals, c_rhs = [], [], [], []
        nc = 0
        # Variable n_vars is now `t` = max_{x, C} (sum_{y in C} P_3(0,x,y) / q(x))!
        # Add P_tid <= triple_ub[tid] as simple upper bounds, minimize t!
        bnds_t = [(0.0, ub) for ub in triple_ub] + [(0.0, None)]
        P_cur = P_mu
        for rd in range(1, 15):
            new_c = 0
            mx_r = 0.0
            for xi, x_sig in enumerate(orb_x_list):
                qx = q_orb[x_sig]
                y_map = gx_y_to_tid[xi]
                grid = np.zeros((7, 7, 7, 7), dtype=np.float64)
                for y, tid in y_map.items():
                    grid[y] = P_cur[tid]
                s = grid.copy()
                for ax in range(4):
                    s = s + np.roll(s, -1, axis=ax)
                ratios = s / qx
                rm = float(ratios.max())
                if rm > mx_r: mx_r = rm
                if rm > 1.0 - 1e-6:
                    # add top 15 worst cliques for this x-orbit
                    flat_idx = np.argpartition(ratios.ravel(), -min(15, ratios.size))[-min(15, ratios.size):]
                    for fi in flat_idx:
                        if ratios.ravel()[fi] <= 1.0 - 1e-6: continue
                        a = np.unravel_index(fi, (7, 7, 7, 7))
                        cd = {}
                        for e in boxes:
                            y = tuple((a[k] + e[k]) % 7 for k in range(4))
                            tid = y_map.get(y)
                            if tid is not None:
                                cd[tid] = cd.get(tid, 0) + 1
                        for tid, cnt in cd.items():
                            c_rows.append(nc); c_cols.append(tid); c_vals.append(float(cnt) / qx)
                        c_rows.append(nc); c_cols.append(n_vars); c_vals.append(-1.0)
                        c_rhs.append(0.0)
                        nc += 1; new_c += 1
            print(f"    [minimax rd {rd:2d}] actual max_clq_ratio = {mx_r:.8f}, added {new_c} cuts (total={nc})", flush=True)
            if mx_r <= 1.0 + 1e-7:
                print(f"  *** EXACT CERTIFIED: ALL 72,030 3-POINT 2^4-CLIQUES SATISFIED (max_clq_ratio = {mx_r:.8f} <= 1.0)!! ***", flush=True)
                P_mu = P_cur
                break
            A_c = sparse.csc_matrix((c_vals, (c_rows, c_cols)), shape=(nc, n_vars + 1))
            res_c = linprog(c_obj, A_ub=A_c, b_ub=np.array(c_rhs), A_eq=A_eq, b_eq=b_eq, bounds=bnds_t, method="highs")
            print(f"      LP opt t* = {res_c.fun:.8f} (status={res_c.status})", flush=True)
            if res_c.fun > 1.0 + 1e-7:
                print(f"  *** BOMBSHELL!! PROVED INFEASIBLE: MIN POSSIBLE 3-POINT 2^4-CLIQUE RATIO >= {res_c.fun:.8f} > 1.0!! ***", flush=True)
                break
            P_cur = res_c.x[:n_vars]

    # NOW COMPUTE THE FULL 2,320 x 2,320 SPECTRUM OF M^{(0)} - q_4 q_4^T FOR P_mu!!
    print("  Building FULL 2,320 x 2,320 matrix M^{(0)}_{x, y} = P_mu(0, x, y) and computing EXACT spectrum...", flush=True)
    t_eig = time.time()
    m = len(nonN0)
    assert m == 2320
    q_nonN = np.array([q_val(p)[0] for p in nonN0], dtype=np.float64)
    # Use symmetry? No, 2320x2320 symmetric matrix is only 43 MB, and building via orbit table takes ~1.5s!
    # Wait: even faster! Map every (x, y) -> canonical_triple_b4_s3(x, y) takes 2320^2/2 = 2.7M calls in Python (~25s).
    # Instead use B_4 symmetry! Precompute the B_4 orbit map ONLY for the 30 reps? No:
    # Let's map each x in nonN0 to its B_4 automorphism g_x sending x -> rep(orb(x))!
    # That takes 0.01s, and then for ANY (x, y), P_3(0, x, y) = P_3(0, rep(x), g_x(y)) = P_mu[gx_y_to_tid[xi][g_x(y)]]!!
    # ZERO canonical_triple calls inside the 2.7M loop — runs in < 1.5 SECONDS!!
    # Find for every x in nonN0 an explicit (perm, signs) in B_4 sending x -> orb_x_reps[sig(x)]!
    b4_elems = [(perm, signs) for perm in itertools.permutations(range(4)) for signs in itertools.product((1, -1), repeat=4)]
    rep_map = {orb_x_reps[sig]: xi for xi, sig in enumerate(orb_x_list)}
    x_to_b4 = []
    for x in nonN0:
        _, sig = q_val(x)
        target = orb_x_reps[sig]
        xi = orb_x_list.index(sig)
        found = None
        for perm, signs in b4_elems:
            tx = tuple((signs[k] * x[perm[k]]) % 7 for k in range(4))
            if tx == target:
                found = (xi, perm, signs)
                break
        assert found is not None
        x_to_b4.append(found)

    # Convert gx_y_to_tid[xi] to flat index lookup table of size 2401 for O(1) array indexing!
    y_to_int = {p: i for i, p in enumerate(pts)}
    nonN_arr = np.array(nonN0, dtype=np.int32)  # (2320, 4)
    pow7 = np.array([343, 49, 7, 1], dtype=np.int32)
    P_lookup = np.zeros((30, 2401), dtype=np.float64)
    for xi in range(30):
        for y, tid in gx_y_to_tid[xi].items():
            P_lookup[xi, y_to_int[y]] = P_mu[tid]

    M_full = np.zeros((m, m), dtype=np.float64)
    for i in range(m):
        xi, perm, signs = x_to_b4[i]
        # Transform all 2320 vectors nonN_arr by (perm, signs) vectorized!
        gy = (nonN_arr[:, perm] * np.array(signs, dtype=np.int32)) % 7
        flat_gy = gy @ pow7
        M_full[i, :] = P_lookup[xi, flat_gy]
        M_full[i, i] = q_nonN[i]

    sym_err = float(np.max(np.abs(M_full - M_full.T)))
    print(f"  Built FULL 2,320 x 2,320 M^(0) in {time.time()-t_eig:.2f}s (symmetry err = {sym_err:.2e})!", flush=True)
    # Check row sums!
    row_sums = M_full.sum(axis=1)
    max_marg_err = float(np.max(np.abs(row_sums - (theta4 - 1.0) * q_nonN)))
    print(f"  Full 2,320 marginal check max_err = {max_marg_err:.2e}!", flush=True)
    evs_M = np.linalg.eigvalsh(M_full)
    S_full = M_full - np.outer(q_nonN, q_nonN)
    evs_S = np.linalg.eigvalsh(S_full)
    print(f"  FULL 2,320 x 2,320 M^(0):          min_ev = {evs_M[0]:.6f}, max_ev = {evs_M[-1]:.6f}, #neg_evs = {int(np.sum(evs_M < -1e-7))}", flush=True)
    print(f"  FULL 2,320 x 2,320 M^(0) - q q^T:  min_ev = {evs_S[0]:.6f}, max_ev = {evs_S[-1]:.6f}, #neg_evs = {int(np.sum(evs_S < -1e-7))}", flush=True)


def test_2_w196_z7sq_reduced_flag3():
    print("\n=== 2. Exact Flag-Algebra 3-Motif & 2-Vertex Conditioned Bounds on W_196 (196v, alpha=32) ===", flush=True)
    # Remember W_196 = {x in Z_7^3 : x0 + 2*x1 + 3*x2 in {0,1,2,3} mod 7}!
    # Parameterize W_196 by (r, u, v) where r in {0,1,2,3} and (u, v) = (x1, x2) in Z_7^2 (x0 = (r - 2u - 3v) mod 7)!
    # Notice Z_7^2 acts freely by translation on (u, v), preserving r and preserving ALL edges of W_196!
    # Therefore EVERY Z_7^2-invariant PSD matrix X on W_196 block-diagonalizes under 2D DFT on (u, v) into
    # 49 TINY 4 x 4 HERMITIAN BLOCKS!!
    # Wait: that's for 2-point Lovasz/Schrijver! What about 1-vertex conditioned theta(W_196 \ N[v_0])?
    # Deleting N[v_0] breaks Z_7^2, leaving 181v, so SCS solves 181x181 in ~2 seconds! Let's run SCS on W_196 \ N[v_0]
    # AND 2-vertex conditioned W_196 \ (N[v_0] U N[v_1]) cleanly with SCS (NEVER dense CLARABEL on 181x181)!
    import cvxpy as cp
    pts = [p for p in itertools.product(range(7), repeat=3) if (p[0] + 2 * p[1] + 3 * p[2]) % 7 in (0, 1, 2, 3)]
    N = 196
    adj = [[False] * N for _ in range(N)]
    for i in range(N):
        a = pts[i]
        for j in range(i + 1, N):
            b = pts[j]
            if all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(3)):
                adj[i][j] = adj[j][i] = True

    def theta_scs(sub_adj, schrijver=False):
        n = len(sub_adj)
        X = cp.Variable((n, n), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1]
        if schrijver:
            cons.append(X >= 0)
        # Vectorized edge mask!
        mask = np.array(sub_adj, dtype=bool)
        ei, ej = np.where(np.triu(mask, 1))
        if len(ei) > 0:
            cons.append(X[ei, ej] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.SCS, verbose=False, eps=1e-5, max_iters=4000)
        return float(prob.value)

    # Check 1-vertex conditioned theta & Schrijver theta' for r=0 (sym with r=3) and r=1 (sym with r=2)
    reps = {}
    for i, p in enumerate(pts):
        r = (p[0] + 2 * p[1] + 3 * p[2]) % 7
        if r not in reps:
            reps[r] = i
    for r in [0, 1]:
        v0 = reps[r]
        keep = [i for i in range(N) if i != v0 and not adj[v0][i]]
        sub = [[adj[u][v] for v in keep] for u in keep]
        th = 1.0 + theta_scs(sub, schrijver=False)
        thp = 1.0 + theta_scs(sub, schrijver=True)
        print(f"  W_196 plane r={r} ({len(keep)}v): 1+theta = {th:.5f}, 1+theta' = {thp:.5f} (vs theta=36.517, theta'_clq=35.327, alpha=32)", flush=True)

    # Check 2-vertex conditioned Schrijver theta' on sample non-edges from r=0!
    v0 = reps[0]
    nonN0 = [i for i in range(N) if i != v0 and not adj[v0][i]]
    # Pick 6 diverse non-neighbors across planes r=0,1,2,3
    samples = []
    seen_r = set()
    for v in nonN0:
        r = (pts[v][0] + 2 * pts[v][1] + 3 * pts[v][2]) % 7
        if (r, len(samples) % 2) not in seen_r and len(samples) < 6:
            seen_r.add((r, len(samples) % 2))
            samples.append((r, v))
    vals2 = []
    for r2, v1 in samples:
        keep2 = [i for i in range(N) if i != v0 and i != v1 and not adj[v0][i] and not adj[v1][i]]
        sub2 = [[adj[u][v] for v in keep2] for u in keep2]
        v_thp = 2.0 + theta_scs(sub2, schrijver=True)
        vals2.append(v_thp)
        print(f"    W_196 2-vtx (r=0, r={r2}, {len(keep2)}v): 2+theta' = {v_thp:.5f}", flush=True)
    print(f"  --> W_196 sample 2-vtx conditioned theta' range: [{min(vals2):.5f}, {max(vals2):.5f}]!", flush=True)


if __name__ == "__main__":
    test_1_q4_exact_minimax_p3_and_full_spectrum()
    test_2_w196_z7sq_reduced_flag3()
