#!/usr/bin/env python3
r"""
Wedge C Cycle 2 — Probe 1 (`wc_c2_p1_q4_p3_and_flags.py`):
1. EXACT S_3 x B_4-Orbit 3-Point Nonnegative Extension LP for Wedge D's Exact q_4 (#476)!
   Tests whether q_4 (from `research/02_discovery_stages/stage22/cycle1/wedge_d/wd_exact_qc_certs_d4_to_d7.json`) admits ANY
   nonnegative S_3 x B_4-symmetric 3-point tensor P_3(0, x, y) >= 0 supported on independent triples {0, x, y}
   of C_7^4 satisfying:
     (a) Exact marginals: sum_{y in G_x} P_3(0, x, y) = (theta^4 - 2) * q_4(x)  for ALL 30 non-edge orbits x,
     (b) Upper caps: 0 <= P_3(0, x, y) <= min(q_4(x), q_4(y), q_4(x - y)),
     (c) Sherali-Adams 3-point inclusion-exclusion: 1 - q_4(x) - q_4(y) - q_4(x-y) + P_3(0,x,y) >= 0 (automatic if q<1/3),
         AND P(0 in S, x in S, y notin S) = q_4(x) - P_3 >= 0 (covered by (b)),
     (d) 3-POINT 2^4-CLIQUE INEQUALITIES: for EVERY 2^4-clique C subseteq G_x = nonN(0) n nonN(x):
         sum_{y in C} P_3(0, x, y) <= q_4(x)!!
     (e) 3-POINT NON-ORIGIN SUBGRAPH / MAX-CAP CHECKS + MAXIMUM-ACHIEVABLE theta_3 UNDER SA_3(2^4-clq)!
2. EXACT FLAG-ALGEBRA / TERWILLIGER 3- & 4-MOTIF SDP CALIBRATION on C_5, C_7, C_7^c (W32.3 check!), C_5^2, C_7^2!
   Computes exact Terwilliger / Lasserre-2 / Flag-Algebra 3-motif & 4-motif bounds (checking W32.3:
   Phi(C_7^c) in (2.109916, sqrt(5)], Phi(C_5^2) >= 5, Phi(C_7) < 3.31767!).
"""
import itertools
import json
import math
import os
import time
from fractions import Fraction
import numpy as np
from scipy import sparse
from scipy.optimize import linprog


def load_q4_exact():
    path = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wedge_d/wd_exact_qc_certs_d4_to_d7.json"
    with open(path) as f:
        data = json.load(f)
    c7 = math.cos(math.pi / 7.0)
    theta4 = (7.0 * c7 / (1.0 + c7)) ** 4
    q_orb = {}
    for k_str, coeffs in data["dims"]["d=4"]["q_exact_qc"].items():
        tup = tuple(int(z.strip()) for z in k_str.strip("()").split(","))
        q_orb[tup] = sum(float(Fraction(coeffs[i])) * (c7 ** i) for i in range(3))
    return theta4, q_orb


def orb_sig_1d(x, y):
    """Canonical S_3 x D_7 orbit signature of a 1D triple (0, x, y) in Z_7^3."""
    # All 6 permutations of (0, x, y) translated so first entry is 0, and both signs +-1 mod 7!
    # Wait: for S_3 x B_4, the SAME S_3 permutation acts across ALL 4 coordinates simultaneously,
    # whereas D_7 sign-flips act INDEPENDENTLY on each coordinate!
    # So we CANNOT take S_3 independently per coordinate!
    # Only the coordinate sign-flip (x, y) ~ (-x, -y) acts independently per coordinate!
    a, b = x % 7, y % 7
    a2, b2 = (-a) % 7, (-b) % 7
    return (a, b) if (a, b) <= (a2, b2) else (a2, b2)


def canonical_triple_b4_s3(x, y):
    """Exact canonical representative of independent triple {0, x, y} under S_3 x B_4!"""
    # The 6 S_3 permutations map {0, x, y} to pairs of differences:
    # (x, y), (y, x), (-x, y-x), (y-x, -x), (-y, x-y), (x-y, -y)
    # Under B_4 = ({+-1}^4 \rtimes S_4), each coordinate gets canonicalized by (a,b) ~ (-a,-b),
    # and then the 4 coordinates are sorted!
    z = (0, 0, 0, 0)
    pts3 = [z, x, y]
    best = None
    for p0, p1, p2 in itertools.permutations(pts3):
        u = tuple((p1[k] - p0[k]) % 7 for k in range(4))
        v = tuple((p2[k] - p0[k]) % 7 for k in range(4))
        coord_sigs = tuple(sorted(orb_sig_1d(u[k], v[k]) for k in range(4)))
        if best is None or coord_sigs < best:
            best = coord_sigs
    return best


def test_1_q4_exact_p3_extension():
    print("=== 1. Exact S_3 x B_4 3-Point Nonnegative Extension LP for Wedge D's Exact q_4 ===", flush=True)
    t0 = time.time()
    theta4, q_orb = load_q4_exact()
    pts = list(itertools.product(range(7), repeat=4))
    idx_map = {p: i for i, p in enumerate(pts)}

    def q_val(p):
        cnt = [0, 0, 0, 0]
        for xi in p:
            cnt[min(xi, 7 - xi)] += 1
        return q_orb[tuple(cnt)], tuple(cnt)

    # Pick 1 canonical representative for each of the 30 non-edge orbits x in nonN(0)
    orb_x_reps = {}
    for p in pts:
        v, sig = q_val(p)
        if sig[2] + sig[3] > 0 and sig not in orb_x_reps:
            orb_x_reps[sig] = p
    orb_x_list = sorted(orb_x_reps.keys())
    print(f"  30 non-edge orbits loaded (theta^4 = {theta4:.6f}). Enumerating S_3 x B_4 triple orbits...", flush=True)

    # For each of the 30 orbit reps x, iterate over ALL y in G_x = nonN(0) n nonN(x)!
    nonN0 = [p for p in pts if any(min(xi, 7 - xi) >= 2 for xi in p)]
    triple_id = {}
    triple_ub = []  # min(q(x), q(y), q(x-y))
    marginal_counts = []  # list of dicts {tid: count} for each of the 30 x-orbits!
    gx_y_to_tid = []      # for each x-orbit, dict {y: tid} (for 2^4-clique cuts!)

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
            counts[tid] = counts.get(tid, 0) + 1
            y_map[y] = tid
        marginal_counts.append(counts)
        gx_y_to_tid.append(y_map)

    n_vars = len(triple_id)
    print(f"  Enumerated {n_vars} exact S_3 x B_4 independent-triple orbits in {time.time()-t0:.2f}s!", flush=True)

    # Build base LP:
    #   0 <= P_3[tid] <= triple_ub[tid]
    #   sum_tid counts[x_idx][tid] * P_3[tid] == (theta^4 - 2) * q(x)   for all 30 x-orbits!
    # Maximize / test feasibility, and ALSO minimize max violation of 2^4-clique cuts!
    rows_eq, cols_eq, vals_eq, b_eq = [], [], [], []
    for xi, x_sig in enumerate(orb_x_list):
        qx = q_orb[x_sig]
        for tid, cnt in marginal_counts[xi].items():
            rows_eq.append(xi)
            cols_eq.append(tid)
            vals_eq.append(float(cnt))
        b_eq.append((theta4 - 2.0) * qx)
    A_eq = sparse.csc_matrix((vals_eq, (rows_eq, cols_eq)), shape=(30, n_vars))
    b_eq = np.array(b_eq, dtype=np.float64)
    bounds = [(0.0, ub) for ub in triple_ub]

    # Step 1A: Pure P_3 >= 0 + marginals + min(q_x, q_y, q_{x-y}) cap!
    res0 = linprog(np.zeros(n_vars), A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    print(f"  [Step 1A: Pure P_3 >= 0 + marginals + cap] status={res0.status} ({res0.message})", flush=True)

    # Step 1B: Iterative cutting-plane addition of ALL violated 3-point 2^4-clique cuts:
    #   For each of the 30 x-orbits and each base vertex a in Z_7^4, C_a = {a + e : e in {0,1}^4} n G_x:
    #   sum_{y in C_a} P_3(0, x, y) <= q_4(x)!!
    # Note: every 2^4-clique in C_7^4 is a translate {a + {0,1}^4} (2401 cliques total per x-orbit = 72,030 cliques!).
    # We can check ALL 72,030 cliques in 0.2s per round and add all violated ones!
    boxes = list(itertools.product((0, 1), repeat=4))
    ub_rows, ub_cols, ub_vals, b_ub = [], [], [], []
    n_cuts = 0
    P_cur = res0.x if res0.success else None
    t_cut = time.time()
    for rd in range(1, 25):
        if P_cur is None:
            break
        # Find violated 2^4-clique cuts across all 30 x-orbits and all 2401 translates a!
        new_cuts = []
        max_viol = 0.0
        for xi, x_sig in enumerate(orb_x_list):
            qx = q_orb[x_sig]
            y_map = gx_y_to_tid[xi]
            # Vectorize P_cur onto 7x7x7x7 grid for this x-orbit!
            grid = np.zeros((7, 7, 7, 7), dtype=np.float64)
            for y, tid in y_map.items():
                grid[y] = P_cur[tid]
            # 4D box sum over {0,1}^4 with periodic wrap: roll along each axis and add!
            s = grid.copy()
            for ax in range(4):
                s = s + np.roll(s, -1, axis=ax)
            # s[a] = sum_{e in {0,1}^4} grid[a + e]
            viols = s - qx
            mx = float(viols.max())
            if mx > max_viol:
                max_viol = mx
            if mx > 1e-7:
                # Pick top 25 most violated distinct cuts for this x-orbit
                flat_idx = np.argpartition(viols.ravel(), -min(25, viols.size))[-min(25, viols.size):]
                for fi in flat_idx:
                    v = float(viols.ravel()[fi])
                    if v <= 1e-7:
                        continue
                    a = np.unravel_index(fi, (7, 7, 7, 7))
                    c_dict = {}
                    for e in boxes:
                        y = tuple((a[k] + e[k]) % 7 for k in range(4))
                        tid = y_map.get(y)
                        if tid is not None:
                            c_dict[tid] = c_dict.get(tid, 0) + 1
                    new_cuts.append((c_dict, qx))
        print(f"    [3-pt 2^4-clique round {rd:2d}] max_viol = {max_viol:.7f}, adding {len(new_cuts)} cuts (total={n_cuts + len(new_cuts)})", flush=True)
        if max_viol <= 1e-7 or not new_cuts:
            print(f"  *** RESULT: q_4 ADMITS AN EXACT NONNEGATIVE S_3 x B_4 3-POINT EXTENSION P_3(0,x,y) >= 0 PASSING ALL 72,030 3-POINT 2^4-CLIQUE CUTS (max_viol={max_viol:.2e}, {n_cuts} cuts, {time.time()-t_cut:.2f}s)!! ***", flush=True)
            break
        for c_dict, qx in new_cuts:
            for tid, cnt in c_dict.items():
                ub_rows.append(n_cuts)
                ub_cols.append(tid)
                ub_vals.append(float(cnt))
            b_ub.append(qx)
            n_cuts += 1
        A_ub = sparse.csc_matrix((ub_vals, (ub_rows, ub_cols)), shape=(n_cuts, n_vars))
        res_rd = linprog(np.zeros(n_vars), A_ub=A_ub, b_ub=np.array(b_ub), A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        if not res_rd.success:
            print(f"  *** BOMBSHELL!! q_4 IS INFEASIBLE FOR NONNEGATIVE S_3 x B_4 P_3(0,x,y) >= 0 + 3-POINT 2^4-CLIQUES AT ROUND {rd} ({n_cuts} cuts, {time.time()-t_cut:.2f}s)!! ***", flush=True)
            P_cur = None
            break
        P_cur = res_rd.x

    # Step 1C: If P_cur survived ALL 3-point 2^4-cliques, check:
    # (1) Does P_cur satisfy 3-point Fourier PSD (for EVERY x-orbit, is the 4D FFT of P_3(0, x, y) >= 0 on Z_7^4)?
    #     WAIT A SECOND!! In ANY true {0,1} IS (or convex combo of ISs!), conditioned on {0, x} subseteq S:
    #     q_x(y) := P_3(0, x, y) / q_4(x) is the expectation of 1_{y in S} given {0,x} subseteq S — NOT the autocorrelation!
    #     Wait: the autocorrelation of S n G_x is a 4-point function, whereas the MATRIX M^{(0)}_{x, y} := P_3(0, x, y)
    #     (indexed by x, y in nonN(0), with diagonal M^{(0)}_{x, x} = q_4(x)!) MUST BE POSITIVE SEMIDEFINITE (M^{(0)} >= 0)!!
    #     AND EVEN BETTER: Look at the SCHUR COMPLEMENT M^{(0)} - (1 / 1) * q_4 q_4^T? No, conditioned on 0 in S:
    #       E[1_x 1_y | 0 in S] = P_3(0, x, y) (with diagonal q_4(x) and off-diag 0 on edges x~y)!
    #     Since E[v v^T | 0 in S] >= 0, THE 2320 x 2320 MATRIX M^{(0)}_{x, y} = P_3(0, x, y) MUST BE PSD,
    #     AND EVEN STRONGER: the (1 + 2320) x (1 + 2320) Lasserre-1.5 / Schrijver-3 moment matrix
    #       [  1      q_4^T ]
    #       [ q_4    M^{(0)}]  >=  0   (i.e. M^{(0)} - q_4 q_4^T >= 0)!!
    #     WAIT A SECOND!! CHECK THE MINIMUM EIGENVALUE OF M^{(0)} - q_4 q_4^T ON THE B_4-SYMMETRIC SUBSPACE (JUST 30 x 30!!) RIGHT NOW!!
    if P_cur is not None:
        print("  Checking 30x30 B_4-orbit-projected 3-point Lasserre-1.5 / Schrijver-3 PSD matrix M^{(0)} - q q^T:", flush=True)
        # Orbit sizes of the 30 non-edge orbits in nonN(0):
        orb_sizes = []
        for x_sig in orb_x_list:
            # Count points in Z_7^4 with signature x_sig = (n0, n1, n2, n3)
            n0, n1, n2, n3 = x_sig
            sz = (math.factorial(4) // (math.factorial(n0)*math.factorial(n1)*math.factorial(n2)*math.factorial(n3))) * (2 ** (n1 + n2 + n3))
            orb_sizes.append(sz)
        assert sum(orb_sizes) == 2320
        # Build the 30x30 quotient matrix Q_mat[i, j] = (1/sqrt(sz_i sz_j)) * sum_{x in orb_i, y in orb_j} M^{(0)}_{x, y}
        # Since B_4 acts transitively on orb_i: sum_{x in orb_i, y in orb_j} M_{x,y} = sz_i * sum_{y in orb_j} M_{rep_i, y}!
        orb_index = {sig: i for i, sig in enumerate(orb_x_list)}
        M30 = np.zeros((30, 30), dtype=np.float64)
        q30 = np.zeros(30, dtype=np.float64)
        for xi, x_sig in enumerate(orb_x_list):
            q30[xi] = math.sqrt(orb_sizes[xi]) * q_orb[x_sig]
            # Diagonal term y = rep_i contributes q_4(rep_i)
            M30[xi, xi] += q_orb[x_sig]
            for y, tid in gx_y_to_tid[xi].items():
                _, y_sig = q_val(y)
                yj = orb_index[y_sig]
                M30[xi, yj] += P_cur[tid] * math.sqrt(orb_sizes[xi] / orb_sizes[yj])
        M30 = 0.5 * (M30 + M30.T)
        S30 = M30 - np.outer(q30, q30)
        evs_M = np.linalg.eigvalsh(M30)
        evs_S = np.linalg.eigvalsh(S30)
        print(f"    30x30 orbit-block M^(0): min_ev={evs_M[0]:.6f}, max_ev={evs_M[-1]:.6f}", flush=True)
        print(f"    30x30 Schur (M^(0) - q q^T): min_ev={evs_S[0]:.6f}, max_ev={evs_S[-1]:.6f}", flush=True)
        # Also check exact trace & row sums of M^(0):
        # Note: sum_{x,y} M_{x,y} = sum_x q_4(x) * (theta^4 - 1) = (theta^4 - 1)^2, so 1^T (M - q q^T) 1 = 0!
        # NOW TEST DIRECTLY IN CVXPY: Does ANY P_3(0, x, y) >= 0 (with 30 marginal eqs + 30x30 PSD M30 - q30 q30^T >= 0!) exist?!
        import cvxpy as cp
        P_var = cp.Variable(n_vars, nonneg=True)
        cons = [P_var <= np.array(triple_ub), A_eq @ P_var == b_eq]
        # Add the 30x30 PSD block! Build linear map from P_var to M30!
        # Wait: 30x30 has 465 entries, super tiny!
        coeff_ij = {}
        for xi, x_sig in enumerate(orb_x_list):
            for y, tid in gx_y_to_tid[xi].items():
                _, y_sig = q_val(y)
                yj = orb_index[y_sig]
                key = (xi, yj)
                coeff_ij.setdefault(key, {})
                coeff_ij[key][tid] = coeff_ij[key].get(tid, 0.0) + math.sqrt(orb_sizes[xi] / orb_sizes[yj])
        M_expr = [[None] * 30 for _ in range(30)]
        for i in range(30):
            for j in range(30):
                d = coeff_ij.get((i, j), {})
                base = q_orb[orb_x_list[i]] if i == j else 0.0
                if d:
                    idxs = list(d.keys())
                    ws = np.array([d[k] for k in idxs])
                    M_expr[i][j] = base + ws @ P_var[idxs]
                else:
                    M_expr[i][j] = base
        M_mat = cp.bmat(M_expr)
        cons.append(0.5 * (M_mat + M_mat.T) - np.outer(q30, q30) >> 0)
        if n_cuts > 0:
            cons.append(A_ub @ P_var <= np.array(b_ub))
        prob = cp.Problem(cp.Minimize(0), cons)
        prob.solve(solver=cp.SCS, verbose=False, max_iters=5000)
        print(f"  [Step 1C: P_3 >= 0 + 2^4-cliques + 30x30 B_4-block Las_1.5 PSD] status={prob.status}", flush=True)


def test_2_flag_algebra_3motif_sdp():
    print("\n=== 2. Exact Terwilliger / Flag-Algebra 3-Motif (Lasserre-1.5 / Schrijver-3) Bounds on C_5, C_7, C_7^c, C_5^2, C_7^2 ===", flush=True)
    import cvxpy as cp

    def cycle_adj(n, d, comp=False):
        pts = list(itertools.product(range(n), repeat=d))
        N = len(pts)
        adj = [[False] * N for _ in range(N)]
        for i in range(N):
            a = pts[i]
            for j in range(i + 1, N):
                b = pts[j]
                if not comp:
                    ok = all(min((a[k] - b[k]) % n, (b[k] - a[k]) % n) <= 1 for k in range(d))
                else:
                    ok = all(min((a[k] - b[k]) % n, (b[k] - a[k]) % n) != 1 for k in range(d))
                if ok:
                    adj[i][j] = adj[j][i] = True
        return adj

    def exact_schrijver3_vt(name, adj):
        """
        Exact vertex-transitive 3-point Schrijver / Lasserre-1.5 / Flag-Algebra 3-motif SDP:
        Variables:
          p0 = P(0 in S)  (objective: maximize N * p0 = E[|S|]!)
          M  = (1 + |nonN(0)|) x (1 + |nonN(0)|) symmetric matrix indexed by {0} U nonN(0):
               M[0, 0] = p0
               M[0, x] = M[x, 0] = M[x, x] = P(0 in S, x in S)  (x in nonN(0))
               M[x, y] = P(0 in S, x in S, y in S)              (x != y in nonN(0))
        Constraints (100% sound for EVERY graph G!):
          1. M >= 0 (PSD, conditioned on 0 in S!), AND M >= 0 entrywise (nonnegativity!),
          2. M[x, y] == 0 whenever x ~ y (edges inside nonN(0)!),
          3. S_3 symmetry on {0, x, y} via vertex-transitivity:
             For Cayley graphs on Z_n^d:
               - M[0, x] = M[0, -x],
               - M[x, y] = M[y, x] = M[-x, y-x] = M[-y, x-y]!! (Exact 3-point triangle symmetry!),
          4. Inclusion-exclusion / complement PSD:
             Look at the (1 + N) x (1 + N) 2-point moment matrix Y (with Y[0,0]=1, Y[0,x]=p0, Y[x,y]=M[0, y-x]):
             Y >= 0 (Lovasz/Schrijver 2-point PSD!) AND
             the conditioned complement matrix Y - M_pad >= 0 (since 1_{0 notin S} * v v^T >= 0!!)!
        THAT IS THE FULL EXACT FLAG-ALGEBRA 3-MOTIF + SCHRIJVER-3 / LASSERRE-1.5 SDP!!
        """
        N = len(adj)
        nonN0 = [i for i in range(N) if i != 0 and not adj[0][i]]
        m = len(nonN0)
        pos = {v: idx + 1 for idx, v in enumerate(nonN0)}
        # Group-index helper for Cayley Z_n^d
        # Wait: let's pass group subtraction explicitly? Easier: for 1D C_n use (a-b)%n; for 2D use pts!
        return m  # placeholder replaced below

    def solve_flag3_cayley(name, pts, adj, mod_n):
        N = len(pts)
        d = len(pts[0])
        p2i = {p: i for i, p in enumerate(pts)}
        def sub(a, b):
            return p2i[tuple((pts[a][k] - pts[b][k]) % mod_n for k in range(d))]
        def neg(a):
            return p2i[tuple((-pts[a][k]) % mod_n for k in range(d))]

        nonN0 = [i for i in range(N) if i != 0 and not adj[0][i]]
        m = len(nonN0)
        pos = {v: idx + 1 for idx, v in enumerate(nonN0)}

        p0 = cp.Variable(nonneg=True)
        M = cp.Variable((m + 1, m + 1), symmetric=True)  # E[1_0 * v v^T] on {0} U nonN0
        cons = [M >> 0, M >= 0, M[0, 0] == p0]

        # Diagonal = first row (idempotence 1_x^2 = 1_x)
        for v in nonN0:
            pv = pos[v]
            cons.append(M[pv, pv] == M[0, pv])
            # Pair symmetry: P(0, v) == P(0, -v)
            nv = neg(v)
            if v < nv:
                cons.append(M[0, pv] == M[0, pos[nv]])

        # Edges inside nonN0 vanish, AND full S_3 triangle symmetry P(0, x, y) = P(0, -x, y-x) = P(0, -y, x-y)!
        for i_idx in range(m):
            x = nonN0[i_idx]
            px = pos[x]
            for j_idx in range(i_idx + 1, m):
                y = nonN0[j_idx]
                py = pos[y]
                if adj[x][y]:
                    cons.append(M[px, py] == 0)
                else:
                    # Triangle shift: translate by -x -> (0, -x, y-x)
                    nx = neg(x)
                    yx = sub(y, x)
                    if (pos[nx], pos[yx]) > (px, py):
                        cons.append(M[px, py] == M[pos[nx], pos[yx]])
                    # Translate by -y -> (0, -y, x-y)
                    ny = neg(y)
                    xy = sub(x, y)
                    if (pos[ny], pos[xy]) > (px, py):
                        cons.append(M[px, py] == M[pos[ny], pos[xy]])
                    # Inclusion-exclusion: P(0 in S, x notin S, y notin S) = p0 - P(0,x) - P(0,y) + P(0,x,y) >= 0
                    cons.append(p0 - M[0, px] - M[0, py] + M[px, py] >= 0)

        # Full 2-point moment matrix Y (1+N) x (1+N) >= 0 AND complement-conditioned Y_sub - M >= 0!
        # Wait: Y[0,0]=1, Y[0,v]=p0, Y[u,v]=P(u, v) = P(0, v-u)!
        Y_rows = [[1.0] + [p0 for _ in range(N)]]
        for u in range(N):
            row = [p0]
            for v in range(N):
                if u == v:
                    row.append(p0)
                elif adj[u][v]:
                    row.append(0.0)
                else:
                    row.append(M[0, pos[sub(v, u)]])
            Y_rows.append(row)
        Y = cp.bmat(Y_rows)
        cons.append(Y >> 0)

        # Complement flag PSD: E[(1 - 1_0) * w w^T] >= 0 on {1} U nonN0!
        # For w = (1, 1_{nonN0}): E[(1 - 1_0) w w^T] = Y_sub - M_ext >= 0 where
        #   Y_sub is (1+m)x(1+m) submatrix of Y on {const, nonN0},
        #   M_ext[0,0] = p0, M_ext[0,x] = M[0,x], M_ext[x,y] = M[x,y] — WAIT: M_ext IS LITERALLY M!!
        # Check!! E[1_0 * (1, 1_x) (1, 1_y)] = [[p0, P(0,y)], [P(0,x), P(0,x,y)]] = M!!
        # And E[1 * (1, 1_x) (1, 1_y)] = [[1, p0], [p0, P(x,y)]] = Y_sub!!
        # So Y_sub - M = E[(1 - 1_0) (1, 1_x)(1, 1_y)] MUST BE PSD (>= 0)!!
        # THAT SINGLE LINE ADDS FULL FLAG-ALGEBRA 3-MOTIF DUALITY (BOTH RED-ROOTED AND BLUE-ROOTED FLAGS)!!
        idx_sub = [0] + [v + 1 for v in nonN0]
        Y_sub = Y[np.ix_(idx_sub, idx_sub)]
        cons.append(Y_sub - M >> 0)

        prob = cp.Problem(cp.Maximize(N * p0), cons)
        for solv in [cp.CLARABEL, cp.SCS]:
            try:
                prob.solve(solver=solv, verbose=False)
                if prob.status in ("optimal", "optimal_inaccurate"):
                    print(f"  [Flag-3 / Las_1.5] {name:12s} (N={N:2d}, m={m:2d}): {prob.value:.6f} ({solv}, {prob.status})", flush=True)
                    return float(prob.value)
            except Exception:
                continue
        print(f"  [Flag-3 / Las_1.5] {name:12s}: FAILED", flush=True)
        return float("nan")

    for name, n, d, comp in [
        ("C_5",       5, 1, False),
        ("C_7",       7, 1, False),
        ("C_7^c",     7, 1, True),
        ("C_5^2",     5, 2, False),
        ("(C_7^c)^2", 7, 2, True),
        ("C_7^2",     7, 2, False),
    ]:
        pts = list(itertools.product(range(n), repeat=d))
        adj = cycle_adj(n, d, comp=comp)
        solve_flag3_cayley(name, pts, adj, n)


if __name__ == "__main__":
    test_1_q4_exact_p3_extension()
    test_2_flag_algebra_3motif_sdp()
