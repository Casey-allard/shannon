import math
import cmath
import itertools
import sys
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds, minimize

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage18/probes")


def c_adj(n, u, v):
    if u == v:
        return False
    for a, b in zip(u, v):
        diff = (a - b) % n
        if diff > 1 and diff < n - 1:
            return False
    return True


def probe_1_W3_perturbation_and_d3():
    print("=" * 80)
    print("PROBE 1: W_3(f) ON P_+(C_7^3), PERTURBATION STABILITY (Delta_Lov=0.05), & WALL 30 CENTROID")
    print("=" * 80)
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    beta7 = math.cos(math.pi / 14.0) / math.cos(3 * math.pi / 14.0)

    # Fast exact vectorized evaluation of W_3(g) in d=2, 3 via spatial formula!
    # Wait: verify spatial formula in d=2 first!
    # In 1D: (1/(2 cos(3pi/14))) * avg_{s in {+-1}} e^{-3i s pi/14} (g0 + e^{i s pi/7} g1)^3
    # = 1/2*(g0^3 + g1^3) + (3/2)*beta*(g0^2 g1 + g0 g1^2).
    # In dD, for a single 2^d-box x + {0,1}^d, the factor per coord j for a triple (u, v, w) in {0,1}^3 is:
    #   if u==v==w: 1/2
    #   else (two equal, one different): (1/2) * beta! (since 3 permutations give 3/2 * beta for unordered {0,0,1}!)
    # WAIT: Let's verify that exact 1-line tensor identity!
    # For any triple (u, v, w) in ({0,1}^d)^3 inside the SAME 2^d-box:
    # weight_coord(u_j, v_j, w_j) = 1/2 if u_j == v_j == w_j, else (1/2) * beta!
    # Check sum over (u,v,w) in {0,1}^3 of weight_coord * g_u g_v g_w:
    # (0,0,0): 1/2 g0^3; (1,1,1): 1/2 g1^3;
    # three perms of (0,0,1): 3*(1/2)*beta g0^2 g1; three perms of (0,1,1): 3*(1/2)*beta g0 g1^2!
    # YES!! EXACT!!
    # Even simpler: we can compute W_3(g) in d=2,3 in 0.1ms by looping over 2^d chiralities sigma (only 4 for d=2, 8 for d=3)!
    def eval_W3_and_grad(g):
        d = g.ndim
        norm_fac = (2.0 * math.cos(3.0 * math.pi / 14.0)) ** d
        tot = 0.0 + 0j
        grad = np.zeros_like(g, dtype=complex)
        for sig in itertools.product([-1, 1], repeat=d):
            u = g.astype(complex)
            u3 = g.astype(complex)
            for ax, s in enumerate(sig):
                u = u + cmath.exp(1j * s * math.pi / 7.0) * np.roll(u, -1, axis=ax)
                u3 = u3 + cmath.exp(3j * s * math.pi / 7.0) * np.roll(u3, -1, axis=ax)
            ph = cmath.exp(-1j * (3.0 * math.pi / 14.0) * sum(sig))
            tot += ph * np.sum(u**3 - u3)
            # Adjoint of D_{+s*pi/7}: roll(+1) with same phase (no conj since holomorphic derivative of u^3!)
            gu = 3.0 * (u**2)
            for ax, s in enumerate(sig):
                gu = gu + cmath.exp(1j * s * math.pi / 7.0) * np.roll(gu, +1, axis=ax)
            # Derivative of sum(u3) w.r.t. g is constant (prod_j (1 + e^{3i s_j pi/7}))
            c3_prod = 1.0 + 0j
            for s in sig:
                c3_prod *= 1.0 + cmath.exp(3j * s * math.pi / 7.0)
            grad += ph * (gu - c3_prod)
        scale = (2**d) * norm_fac
        return (tot / scale).real, (grad / scale).real

    # Sanity check gradient in d=2 via finite difference
    rng = np.random.default_rng(7)
    g_tst = rng.random((7, 7))
    v0, gr0 = eval_W3_and_grad(g_tst)
    eps = 1e-6
    g_p = g_tst.copy(); g_p[2, 3] += eps
    v1, _ = eval_W3_and_grad(g_p)
    assert abs((v1 - v0) / eps - gr0[2, 3]) < 1e-5, f"Grad mismatch: {(v1-v0)/eps} vs {gr0[2,3]}"
    print("  [1A] Analytic gradient of W_3(g) verified (< 1e-5)!")

    # Test 1: Minimize W_3(f) over P_+(C_7^3) (343 - 125 = 218 real DOF!)
    # Use Fourier representation directly!
    mask_ker3 = np.zeros((7, 7, 7), dtype=bool)
    for a in range(7):
        for b in range(7):
            for c in range(7):
                if a in (3, 4) or b in (3, 4) or c in (3, 4):
                    mask_ker3[a, b, c] = True
    f0_3 = np.full((7, 7, 7), (theta7 / 7.0) ** 3)

    # Project gradient onto ker(L^(1)) via 3D FFT (super fast!)
    def proj_ker3(arr):
        F = np.fft.fftn(arr)
        F[~mask_ker3] = 0.0
        return np.fft.ifftn(F).real

    best_w3_d3 = 1e9
    best_f3 = None
    for trial in range(4):
        f_cur = f0_3 + proj_ker3(rng.normal(0, 0.05, size=(7, 7, 7)))
        for lam_pen in [20.0, 400.0, 8000.0]:
            def obj3(x_flat):
                # Enforce exact affine space via FFT projection!
                f = f0_3 + proj_ker3(x_flat.reshape(7, 7, 7))
                val, gr = eval_W3_and_grad(f)
                neg = np.minimum(f, 0.0)
                pen = lam_pen * np.sum(neg**2)
                g_tot = proj_ker3(gr + 2.0 * lam_pen * neg)
                return val + pen, g_tot.ravel()

            res = minimize(obj3, (f_cur - f0_3).ravel(), method="L-BFGS-B", jac=True, options={"maxiter": 120})
            f_cur = f0_3 + proj_ker3(res.x.reshape(7, 7, 7))
        # Exact radial projection into P_+(C_7^3) so min(f) >= 0!
        mn = np.min(f_cur)
        if mn < 0:
            c_mean = (theta7 / 7.0) ** 3
            alpha_sh = c_mean / (c_mean - mn)
            f_cur = c_mean + alpha_sh * (f_cur - c_mean)
        val, _ = eval_W3_and_grad(f_cur)
        if val < best_w3_d3:
            best_w3_d3 = val
            best_f3 = f_cur

    w3_const3, _ = eval_W3_and_grad(f0_3)
    print(f"  [1B] C_7^3 P_+: min W_3(f) = {best_w3_d3:+.6f} (W_3/theta^3 = {best_w3_d3/(theta7**3):+.6f}) "
          f"vs const W_3 = {w3_const3:+.6f} ({w3_const3/(theta7**3):+.6f})")
    print(f"       at minimizer: ||f||_2^2/theta^3 = {np.sum(best_f3**2)/(theta7**3):.6f}, "
          f"sum(f^3)/theta^3 = {np.sum(best_f3**3)/(theta7**3):.6f}, min(f) = {np.min(best_f3):.2e}")

    # Test 2: CRITICAL PERTURBATION STABILITY TEST in d=2!
    # Relax L^(1) f = 1 to Delta_Lov(f) <= delta_max (where Delta_Lov = <f, L^(1) f> / ||f||_2^2 - 1?
    # Wait: standard Delta_Lov(f) = <f, L^(1) f> / M - 1 = (1/(theta^d M)) sum_{S0 \ {0}} w(xi) |f_hat(xi)|^2,
    # with sum f = theta^d (so M/theta^d = ||f||_2^2/theta^d)!
    # Wait: for a genuine independent set of size M = theta^d * (1 - eps), Delta_Lov = eps AND f >= 0 AND W_3(f) = 0!
    # What if we fix sum f = M = 0.99 * theta^2 (or M = theta^2!), enforce f >= 0 AND Delta_Lov <= 0.05 AND ||f||_2^2 >= 0.95*theta^2:
    # Can W_3(f) hit 0?!
    print("\n  [1C] CRITICAL PERTURBATION STABILITY TEST ON C_7^2 (f >= 0, M = ||f||_2^2 = theta^2, Delta_Lov <= delta):")
    # Build 2D L^(1) eigenvalues
    lam1 = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    lam2 = np.outer(lam1, lam1)
    # Note: <f, L^(1) f> = (1/49) sum |f_hat|^2 lam2, and for L^(1) f = 1, (1/49) |f_hat(0)|^2 lam2[0,0] = theta^2!
    # Lovasz defect: D_Lov(f) = <f, L^(1) f> / ||f||_2^2 - 1 (note: = 0 for f = 1_I iff M = theta^2,
    # Wait: for genuine IS of size M, <1_I, L^(1) 1_I> = M, so <f, L^(1) f> / ||f||_2^2 - 1 = 0 EVEN FOR M = 10!!
    # Wait: Lovasz defect relative to theta^d is: sum_{S0 \ {0}} lam2(xi) |f_hat(xi)|^2 / (49 * M) = (<f, L f> - (sum f)^2 / theta^2) / M!)
    # Check: for f = 1_I (M=10): <f, L f> = 10, (sum f)^2/theta^2 = 100/11.0069 = 9.0852, so defect = (10 - 9.0852)/10 = 0.09148 = 1 - M/theta^2!
    # For M -> theta^2 (no gap!), we want sum(f) = M = theta^2 AND <f, L f> <= M * (1 + delta) AND f >= 0 AND W_3(f) == 0?
    # Wait: check BOTH W_3(f) AND E_{u1}(f) when f >= 0, sum(f) = M, <f, L f> <= M*(1+delta)!
    M_target = theta7**2  # 11.006916!
    for delta in [0.00, 0.01, 0.02, 0.05]:
        best_w3_p = 1e9
        best_info = None
        for trial in range(5):
            f_init = np.full((7, 7), M_target / 49.0) + rng.normal(0, 0.15, size=(7, 7))
            f_init = np.maximum(f_init, 0.0)
            def obj_p(x):
                f = x.reshape(7, 7)
                w3, gw3 = eval_W3_and_grad(f)
                # Lovasz quadratic form <f, L^(1) f>
                F = np.fft.fftn(f)
                Lf = np.fft.ifftn(F * lam2).real
                q_lov = float(np.sum(f * Lf))
                s_f = float(np.sum(f))
                # Penalize (s_f - M_target)^2 and max(0, q_lov - M_target*(1+delta))^2 and W_3^2?
                # No: minimize W_3(f) subject to f >= 0, sum(f) = M_target, q_lov <= M_target*(1+delta), ||f||_2^2 >= M_target!
                # Wait: if f = 1_I of size M_target, ||f||_2^2 = sum(f) = M_target AND q_lov = M_target (wait: if ||f||_2^2 = M and sum(f)=M, then q_lov >= M^2/theta^2 = M!)
                # Let's enforce: f >= 0, sum(f) = M_target, ||f||_2^2 = M_target, q_lov <= M_target*(1+delta)!
                m2 = float(np.sum(f**2))
                e_sf = s_f - M_target
                e_m2 = m2 - M_target
                e_ql = max(0.0, q_lov - M_target * (1.0 + delta))
                pen = 500.0 * (e_sf**2 + e_m2**2 + e_ql**2)
                g_pen = 1000.0 * (e_sf + 2.0 * e_m2 * f + (2.0 * e_ql * Lf if e_ql > 0 else 0.0))
                # Minimize |W_3(f)|^2 to test if W_3 can hit 0!
                return w3**2 + pen, (2.0 * w3 * gw3 + g_pen).ravel()

            res = minimize(obj_p, f_init.ravel(), method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * 49, options={"maxiter": 400})
            f_opt = res.x.reshape(7, 7)
            w3_v, _ = eval_W3_and_grad(f_opt)
            F = np.fft.fftn(f_opt)
            q_lov = float(np.sum(f_opt * np.fft.ifftn(F * lam2).real))
            s_f = float(np.sum(f_opt))
            m2 = float(np.sum(f_opt**2))
            if abs(s_f - M_target) < 0.05 and abs(m2 - M_target) < 0.05 and q_lov <= M_target * (1.0 + delta) + 0.05:
                if abs(w3_v) < abs(best_w3_p):
                    best_w3_p = w3_v
                    best_info = (w3_v, s_f, m2, q_lov / M_target - 1.0, float(np.sum(f_opt**3)))
        if best_info:
            print(f"    delta={delta:.2f}: min |W_3(f)| = {abs(best_info[0]):.6f} (W_3={best_info[0]:+.6f}), "
                  f"sum(f)={best_info[1]:.3f}, ||f||_2^2={best_info[2]:.3f}, D_Lov={best_info[3]:.4f}, sum(f^3)={best_info[4]:.3f}")
        else:
            print(f"    delta={delta:.2f}: NO FEASIBLE f >= 0 WITH sum(f)=||f||_2^2=theta^2 & D_Lov <= {delta:.2f}!!")


def probe_2_shearer_p_max_and_top_c2():
    print("\n" + "=" * 80)
    print("PROBE 2: EXACT ROOT SPECTRUM OF Z_G(-p) & NON-MONOTONE DOOR C2' CHECKS")
    print("=" * 80)
    # Check ALL roots of Z_G(-p) = 0 on C_5, C_7, C_7^c, C_5^2, C_7^2, (C_7^c)^2, C_7 x C_7^c, C_6!
    # Also check: what is 1/p_1(G^c) for G = C_5^2? (Test submultiplicativity of 1/p_1(G^c)!)
    from geom_r1_probe2 import probe_B_shearer_and_ind_C7_2  # avoid running it
    # Quick local exact indep poly for small graphs + complement of C_5^2?
    # Note: complement of C_5^2 has alpha = omega(C_5^2) = 4, only 25 verts -> VERY fast!
    def indep_poly(n, adj):
        memo = {}
        def rec(mask):
            if mask == 0:
                return [1]
            if mask in memo:
                return memo[mask]
            best_v = -1; best_d = -1
            tmp = mask
            while tmp:
                lsb = tmp & -tmp
                v = lsb.bit_length() - 1
                d = (adj[v] & mask).bit_count()
                if d > best_d:
                    best_d = d; best_v = v
                tmp ^= lsb
            if best_d == 0:
                k = mask.bit_count()
                res = [math.comb(k, j) for j in range(k + 1)]
                memo[mask] = res; return res
            p1 = rec(mask & ~(1 << best_v))
            p2 = rec(mask & ~(adj[best_v] | (1 << best_v)))
            res = [0] * max(len(p1), len(p2) + 1)
            for i, c in enumerate(p1): res[i] += c
            for i, c in enumerate(p2): res[i + 1] += c
            memo[mask] = res; return res
        return rec((1 << n) - 1)

    def mk_cyc(n):
        return n, [(1 << ((i + 1) % n)) | (1 << ((i - 1) % n)) for i in range(n)]

    def mk_compl(n, adj):
        full = (1 << n) - 1
        return n, [full ^ adj[i] ^ (1 << i) for i in range(n)]

    def sprod(n1, a1, n2, a2):
        n = n1 * n2; adj = [0] * n
        for u1 in range(n1):
            for u2 in range(n2):
                u = u1 * n2 + u2
                for v1 in range(n1):
                    if v1 == u1 or ((a1[u1] >> v1) & 1):
                        for v2 in range(n2):
                            if v2 == u2 or ((a2[u2] >> v2) & 1):
                                v = v1 * n2 + v2
                                if v != u: adj[u] |= 1 << v
        return n, adj

    c5 = mk_cyc(5); c7 = mk_cyc(7); c7c = mk_compl(*c7); c6 = mk_cyc(6)
    c5_2_c = mk_compl(*sprod(*c5, *c5))
    for nm, g in [("C_5", c5), ("C_7", c7), ("C_7^c", c7c), ("C_6", c6), ("(C_5^2)^c", c5_2_c)]:
        poly = indep_poly(*g)
        roots = np.roots(poly[::-1])
        mags = sorted([abs(r) for r in roots])
        p1 = mags[0]
        pmax = mags[-1]
        print(f"  {nm:10s}: alpha={len(poly)-1}, |V|={g[0]:2d}, 1/p1={1/p1:8.4f}, |V|*p1={g[0]*p1:7.4f}, "
              f"1/pmax={1/pmax:7.4f}, geom_mean(1/p)={math.prod(1/m for m in mags)**(1/len(mags)):7.4f}")
    # Check 1/p_1((C_5^2)^c) vs (1/p_1(C_5))^2:
    # (1/p_1(C_5))^2 = 3.618^2 = 13.090!


def probe_3_exact_catalytic_joins():
    print("\n" + "=" * 80)
    print("PROBE 3: EXACT DECOUPLED CATALYTIC JOINS (And(3) v C_7^c, And(3) v C_5, S_41) FOR MIND 1 LB-2")
    print("=" * 80)
    # For a join H = A v B, H^c = A^c + B^c (disjoint union!).
    # So H^c x C_7 x H = (A^c x C_7 x (A v B)) + (B^c x C_7 x (A v B))!
    # Even simpler: an independent set E in H^c x C_7 x H decomposes INDEPENDENTLY into:
    #   E_A in A^c x C_7 x (A v B)  (giving transitions A -> A and A -> B)
    #   E_B in B^c x C_7 x (A v B)  (giving transitions B -> A and B -> B)!
    #Wait: inside A v B, EVERY vertex of A is ADJACENT to EVERY vertex of B!
    # Therefore, inside A^c x C_7 x (A v B), you can put transitions from A to A AND from A to B,
    # subject to A x B being complete bipartite in the 3rd factor!
    # Specifically, for a BIPARTITE/ALTERNATING join automaton (only A -> B and B -> A, like Stage 17's C_5 v C_7^c!),
    #   E_AB in A^c x C_7 x B   AND   E_BA in B^c x C_7 x A,
    # giving Perron eigenvalue rho = sqrt( (|E_AB|/|A|) * (|E_BA|/|B|) ) for vertex-transitive A, B!!
    # CHECK THAT FORMULA ON STAGE 17's C_5 v C_7^c FIRST!
    # alpha(C_5^c x C_7 x C_7^c) = 14 -> 14/5 = 2.80; alpha(C_7 x C_7 x C_5) = 23? Wait: 23/7 = 3.2857!
    # sqrt(2.80 * 3.2857) = sqrt(9.20) = 3.033 (and Perron-reweighted gave sqrt(10) = 3.1623)!

    def max_cliques(n, adj_sets):
        adj_m = [sum(1 << v for v in adj_sets[u]) for u in range(n)]
        res = []
        def bk(R, P, X):
            if P == 0 and X == 0:
                res.append([v for v in range(n) if (R >> v) & 1])
                return
            UX = P | X
            bu = max((v for v in range(n) if (UX >> v) & 1), key=lambda u: (P & adj_m[u]).bit_count())
            cands = P & ~adj_m[bu]
            while cands:
                lsb = cands & -cands
                v = lsb.bit_length() - 1
                bk(R | lsb, P & adj_m[v], X & adj_m[v])
                P ^= lsb; X |= lsb; cands ^= lsb
        bk(0, (1 << n) - 1, 0)
        return res

    def solve_block_alpha(nA, adjA, nB, adjB, name, tlim=6.0):
        """Compute alpha(A x C_7 x B) via HiGHS MILP on maximal cliques (exact for small/medium!)."""
        clA = max_cliques(nA, adjA)
        clB = max_cliques(nB, adjB)
        N = nA * 7 * nB
        rows = []
        for c1 in clA:
            for t in range(7):
                for c2 in clB:
                    row = np.zeros(N, dtype=float)
                    for u in c1:
                        for dt in (0, 1):
                            for w in c2:
                                row[(u * 7 + ((t + dt) % 7)) * nB + w] = 1.0
                    rows.append(row)
        A_mat = np.array(rows)
        # Symmetry break: if both A and B are vertex-transitive, pin (0, 0, 0) = 1!
        lb = np.zeros(N); ub = np.ones(N)
        lb[0] = 1.0
        for u in range(nA):
            if u == 0 or u in adjA[0]:
                for t in (6, 0, 1):
                    for w in range(nB):
                        if w == 0 or w in adjB[0]:
                            if (u, t, w) != (0, 0, 0):
                                ub[(u * 7 + t) * nB + w] = 0.0
        res = milp(
            c=-np.ones(N),
            integrality=np.ones(N),
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(A_mat, -np.inf, np.ones(len(rows))),
            options={"time_limit": tlim},
        )
        val = int(round(-res.fun)) if res.x is not None else 0
        st = "OPT" if res.status == 0 else "LB"
        # Compute LP relaxation (bar_chi_f) too!
        res_lp = linprog(c=-np.ones(N), A_ub=A_mat, b_ub=np.ones(len(rows)), bounds=(0, 1), method="highs")
        print(f"    {name:28s}: N={N:3d}, alpha={val:2d} ({st}), LP_ub={-res_lp.fun:6.2f}, avg_deg={val/nA:.4f}")
        return val, st

    # Build graphs: C_5, C_7, C_7^c, And(3) (8v), And(3)^c (8v)
    def mk_sets(n, diffs):
        adj = [set() for _ in range(n)]
        for i in range(n):
            for d in diffs:
                adj[i].add((i + d) % n)
                adj[i].add((i - d) % n)
        return n, adj

    def compl_sets(n, adj):
        return n, [set(range(n)) - adj[i] - {i} for i in range(n)]

    c5 = mk_sets(5, [1])
    c7 = mk_sets(7, [1])
    c7c = compl_sets(*c7)
    and3 = mk_sets(8, [1, 4])
    and3c = compl_sets(*and3)

    # Test Join 1: H = And(3) v C_7^c (15v) -> blocks And(3)^c x C_7 x C_7^c (392v) and C_7 x C_7 x And(3) (392v)
    print("\n  [3A] Join H = And(3) v C_7^c (15v, A(H)=1.289):")
    v1, _ = solve_block_alpha(*and3c, *c7c, "And(3)^c x C_7 x C_7^c")
    v2, _ = solve_block_alpha(*c7, *and3, "C_7 x C_7 x And(3)")
    print(f"       => Alternating balanced Perron LB = sqrt(({v1}/8)*({v2}/7)) = {math.sqrt((v1/8)*(v2/7)):.6f} (vs C_5 v C_7^c balanced 3.033!)")

    # Test Join 2: H = And(3) v C_5 (13v) -> blocks And(3)^c x C_7 x C_5 (280v) and C_5 x C_7 x And(3) (280v)
    print("\n  [3B] Join H = And(3) v C_5 (13v, A(H)=1.203):")
    w1, _ = solve_block_alpha(*and3c, *c5, "And(3)^c x C_7 x C_5")
    w2, _ = solve_block_alpha(*c5, *and3, "C_5 x C_7 x And(3)")
    print(f"       => Alternating balanced Perron LB = sqrt(({w1}/8)*({w2}/5)) = {math.sqrt((w1/8)*(w2/5)):.6f}")

    # Test Join 3: H = And(3)^c v C_7^c (15v) -> blocks And(3) x C_7 x C_7^c (392v) and C_7 x C_7 x And(3)^c (392v)
    print("\n  [3C] Join H = And(3)^c v C_7^c (15v):")
    u1v, _ = solve_block_alpha(*and3, *c7c, "And(3) x C_7 x C_7^c")
    u2v, _ = solve_block_alpha(*c7, *and3c, "C_7 x C_7 x And(3)^c")
    print(f"       => Alternating balanced Perron LB = sqrt(({u1v}/8)*({u2v}/7)) = {math.sqrt((u1v/8)*(u2v/7)):.6f}")

    # Test Multi-Depth Soliton-Cascade Kraft Budget (d1=2, d2=3, d3=5):
    print("\n  [3D] Multi-Depth Soliton-Cascade Kraft Thresholds (d1=2, d2=3, d3=5):")
    w26 = 3.258840066218353
    for k1, k2 in [(1, 0), (1, 1), (1, 2), (1, 3), (2, 0), (2, 1)]:
        # Solve k1/w26^2 + k2/w26^3 + N3/w26^5 > 1
        need_N3 = math.ceil((w26**5) * (1.0 - k1 / (w26**2) - k2 / (w26**3)))
        # Compute exact root at N3
        coeffs = [1.0, 0.0, -float(k1), -float(k2), 0.0, -float(need_N3)]
        rho = max(r.real for r in np.roots(coeffs) if abs(r.imag) < 1e-9 and r.real > 0)
        print(f"    (k1={k1} @ d=2, k2={k2} @ d=3, N3={need_N3} @ d=5) => rho = {rho:.6f} > Wave26 ({w26:.6f})")


if __name__ == "__main__":
    probe_1_W3_perturbation_and_d3()
    probe_2_shearer_p_max_and_top_c2()
    probe_3_exact_catalytic_joins()
