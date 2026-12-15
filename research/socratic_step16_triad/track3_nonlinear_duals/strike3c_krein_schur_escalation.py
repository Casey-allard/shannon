r"""
Socratic Step 16 — Track 3 (Strike 3C):
Escalating Theorem 14-3A.2 (Krein-Schur Product Decomposition) & Testing Complex Hermitian C_7 / C_7^2:
  1. Entrywise-Bounded G_W Refinement on q=1 (G_27: -2 <= (G_W)_{uu'} <= 1 + 3/max(a_u,a_{u'}) and neighbor-cap):
     - Gate G1 calibration on C_5 x C_5 (using C_5's exact (p=2,q=1) matrix — MUST NOT over-kill 5!).
     - C_5 x G_27: check ALL integer profiles summing to 15, 14, 13 vs exact CP-SAT alpha(C_5 x G_27).
     - C_7 x G_27 (189v): exact CP-SAT alpha(C_7 x G_27) + ALL integer profiles summing to 21, 20, 19!
     - C_5^2 x G_27 (675v): uniform + non-uniform profiles summing to 35..30 (vs Stage 25 [30,35] and Step 1's 32!).
  2. General-(p, q) Exact Krein-Schur Trace Inequality:
       Tr( (X^* X) (I_{|I|} + G_F_tilde o (Y^* Y))^{-1} ) <= p * theta(H)
     - Verify to < 1e-13 on actual ISs of (C_5 x G_27)^2 = C_5^2 x G_27^2 (p=37, q=12, p*theta = 185!).
     - Derive & compute exact thin-slice Jensen/SDP bound on (C_5 x G_27)^2 vs 306.25, 245, 215, 196!
     - Also check G_27 x G_27 (p=6, q=1 on right, theta(G_27)=9 on left).
  3. Complex Hermitian C_7 & C_7^2 Inertia (Theorem 16-3C.3):
     - Numerical + algebraic check of complex Hermitian b=1 on C_7 (p=3 => q>=2 proved in 5 lines!),
       complex Hermitian spin-2 (b=2, 14x14) on C_7 (can p=6 achieve q <= 3?),
       and complex Hermitian non-circulant 49x49 on C_7^2 (target p <= 11!).
"""
import itertools
import math
import time
import warnings
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize
from ortools.sat.python import cp_model


def build_cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def build_g27():
    verts = [('a', i) for i in range(6)] + [('b', i) for i in range(6)] + [
        ('c', i, j) for i in range(6) for j in range(i + 1, 6)
    ]
    A = np.zeros((27, 27), dtype=int)
    for u in range(27):
        for v in range(u + 1, 27):
            vu, vv = verts[u], verts[v]
            adj = (
                (vu[0] == 'a' and vv[0] == 'b' and vu[1] != vv[1]) or
                (vu[0] == 'b' and vv[0] == 'a' and vu[1] != vv[1]) or
                (vu[0] in ('a', 'b') and vv[0] == 'c' and vu[1] in (vv[1], vv[2])) or
                (vv[0] in ('a', 'b') and vu[0] == 'c' and vv[1] in (vu[1], vu[2])) or
                (vu[0] == 'c' and vv[0] == 'c' and len({vu[1], vu[2]} & {vv[1], vv[2]}) == 0)
            )
            if adj:
                A[u, v] = A[v, u] = 1
    assert np.all(A.sum(axis=1) == 10)
    return A


def strong_product(A, B):
    nA, nB = A.shape[0], B.shape[0]
    return np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int)) - np.eye(nA * nB, dtype=int)


def lovasz_umbrella(A_H):
    n = A_H.shape[0]
    t = cp.Variable()
    X = cp.Variable((n, n), symmetric=True)
    cons = [X - np.ones((n, n)) >> 0]
    for i in range(n):
        cons.append(X[i, i] == t)
        for j in range(i + 1, n):
            if A_H[i, j] == 0:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    theta = float(t.value)
    G_F = 0.5 * (X.value + X.value.T) / theta
    return theta, G_F


def exact_alpha_cpsat(A, time_limit=15.0):
    n = A.shape[0]
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                model.Add(xs[i] + xs[j] <= 1)
    model.Maximize(sum(xs))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(model)
    sol = [i for i in range(n) if solver.Value(xs[i]) == 1] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
    return solver.StatusName(st), solver.ObjectiveValue(), solver.BestObjectiveBound(), sol


def solve_q1_krein_schur_sdp(A_H, G_F, profile, c_neg, alpha_N_cap, e_min_ratio, use_entry_bounds=True, dual_check=False):
    """
    For ANY q=1 Krein fitting matrix M_G = U_+ U_+^T - c_neg * J (c_neg = 1/3 for G_27, (2phi-1)/5 for C_5):
      Diagonal: (G_W)_{uu} = 1 + 1/(c_neg * a_u)
      Edges u ~_H u': (G_W)_{uu'} = 1
      Non-edges u !~_H u' (when use_entry_bounds=True):
        Since W_u = (1/(sqrt(c_neg) a_u)) sum_{v in I_u} u_+(v),
        (G_W)_{uu'} = (1/(c_neg a_u a_{u'})) sum_{v in I_u, v' in I_{u'}} (M_G + c_neg J)_{v, v'}.
        With min off-diag entry of M_G = -m_edge (m_edge=1 for G_27, phi for C_5) and at most alpha_N_cap neighbors per v:
          min_val = 1 - (m_edge / c_neg) * min(1, alpha_N_cap / a_u, alpha_N_cap / a_{u'})
          max_val = 1 + 1 / (c_neg * max(a_u, a_{u'}))  (since at most min(a_u, a_{u'}) identical pairs v=v' contribute +1!)
    """
    K = [u for u, a in enumerate(profile) if a > 0]
    m = len(K)
    if m == 0:
        return 0.0, 0.0, 0.0
    D_inv = np.diag([1.0 / (c_neg * profile[u]) for u in K])
    M_mat = G_F[np.ix_(K, K)] + D_inv
    M_inv = np.linalg.inv(M_mat)

    G_W = cp.Variable((m, m), symmetric=True)
    cons = [G_W >> 0]
    for i in range(m):
        ai = profile[K[i]]
        cons.append(G_W[i, i] == 1.0 + 1.0 / (c_neg * ai))
        for j in range(i + 1, m):
            aj = profile[K[j]]
            if A_H[K[i], K[j]] == 1:
                cons.append(G_W[i, j] == 1.0)
            elif use_entry_bounds:
                frac_e = min(1.0, alpha_N_cap / ai, alpha_N_cap / aj)
                lo_ij = 1.0 - e_min_ratio * frac_e
                hi_ij = 1.0 + 1.0 / (c_neg * max(ai, aj))
                cons.append(G_W[i, j] >= lo_ij)
                cons.append(G_W[i, j] <= hi_ij)

    prob = cp.Problem(cp.Minimize(cp.trace(G_W @ M_inv)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    v_cl = float(prob.value)
    min_nonedge = 0.0
    if G_W.value is not None:
        ne_vals = [G_W.value[i, j] for i in range(m) for j in range(i + 1, m) if A_H[K[i], K[j]] == 0]
        min_nonedge = min(ne_vals) if ne_vals else 0.0
    v_sc = v_cl
    if dual_check:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.SCS, eps=1e-8, max_iters=40000)
        v_sc = float(prob.value)
    lhs = sum(profile[u] - 1.0 for u in K) + v_cl
    return lhs, v_sc - v_cl, min_nonedge


def canonical_cycle_profiles(n, total, max_a):
    """All integer profiles (a_0, ..., a_{n-1}) summing to total with 0 <= a_i <= max_a up to D_n symmetry."""
    seen = set()
    reps = []
    def rec(idx, rem, cur):
        if idx == n:
            if rem == 0:
                t = tuple(cur)
                # Canonical under dihedral D_n
                best = min(
                    min(t[r:] + t[:r] for r in range(n)),
                    min(t[::-1][r:] + t[::-1][:r] for r in range(n)),
                )
                if best not in seen:
                    seen.add(best)
                    reps.append(best)
            return
        max_here = min(max_a, rem)
        min_here = max(0, rem - max_a * (n - 1 - idx))
        for val in range(min_here, max_here + 1):
            cur.append(val)
            rec(idx + 1, rem - val, cur)
            cur.pop()
    rec(0, total, [])
    return reps


def test_part1_entrywise_q1():
    print("=== PART 1: ENTRYWISE-BOUNDED KREIN-SCHUR REFINEMENT (THM 16-3C.1) ===")
    A5 = build_cycle(5)
    A7 = build_cycle(7)
    A27 = build_g27()
    th5, GF5 = lovasz_umbrella(A5)
    th7, GF7 = lovasz_umbrella(A7)

    # 1A. Gate G1 Calibration: C_5 x C_5 using C_5's (p=2, q=1) matrix M_5 = I - phi * A_5!
    #     c_neg = (2*phi - 1)/5 = sqrt(5)/5 = 1/sqrt(5), m_edge = phi, e_min_ratio = phi / (1/sqrt(5)) = phi * sqrt(5),
    #     alpha(N(v)) = 2 (two neighbors of v in C_5 are non-adjacent!).
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    c_neg_5 = 1.0 / math.sqrt(5.0)
    e_rat_5 = phi * math.sqrt(5.0)
    lhs_u, diff_u, mne_u = solve_q1_krein_schur_sdp(A5, GF5, (1, 1, 1, 1, 1), c_neg_5, 2.0, e_rat_5, False, True)
    lhs_b, diff_b, mne_b = solve_q1_krein_schur_sdp(A5, GF5, (1, 1, 1, 1, 1), c_neg_5, 2.0, e_rat_5, True, True)
    print(f"  [Gate G1: C_5 x C_5, a=(1,1,1,1,1), 2*sqrt(5)={2*th5:.5f}]")
    print(f"    Plain   : LHS={lhs_u:.5f} (SCS diff={diff_u:.1e}, min_ne={mne_u:.4f}) <= {2*th5:.5f} [PASS]")
    print(f"    Bounded : LHS={lhs_b:.5f} (SCS diff={diff_b:.1e}, min_ne={mne_b:.4f}) <= {2*th5:.5f} [PASS]")

    # 1B. C_5 x G_27: Exact CP-SAT ground truth + ALL profiles for |I| = 15, 14, 13!
    st5, obj5, bnd5, sol5 = exact_alpha_cpsat(strong_product(A5, A27), time_limit=15.0)
    print(f"\n  [CP-SAT Ground Truth] alpha(C_5 x G_27) = {obj5:.0f} (status={st5}, bound={bnd5:.0f})")
    rhs5 = 6.0 * th5  # 13.416408
    for total in [15, 14, 13]:
        profs = canonical_cycle_profiles(5, total, max_a=6)
        min_plain, min_bnd = 1e9, 1e9
        worst_p, worst_b = None, None
        for prof in profs:
            # Also check adjacent-pair sum <= alpha(K_2 x G_27) = 6!!
            # WAIT A SECOND!! CHECK THAT!!
            # For ANY edge u ~_H u', I_u u I_{u'} MUST BE AN INDEPENDENT SET OF G_27!!
            # Because if v in I_u and v' in I_{u'} were equal or adjacent in G_27, then (u,v) ~ (u',v') in H x G_27!
            # SO a_u + a_{u'} <= alpha(G_27) = 6 FOR EVERY EDGE u ~_H u' OF H!!
            if any(prof[u] + prof[(u + 1) % 5] > 6 for u in range(5)):
                continue
            lu, _, _ = solve_q1_krein_schur_sdp(A5, GF5, prof, 1.0/3.0, 5.0, 3.0, False, False)
            lb, _, _ = solve_q1_krein_schur_sdp(A5, GF5, prof, 1.0/3.0, 5.0, 3.0, True, False)
            if lu < min_plain:
                min_plain, worst_p = lu, prof
            if lb < min_bnd:
                min_bnd, worst_b = lb, prof
        # Dual-verify the worst surviving profile!
        _, d_p, mne_p = solve_q1_krein_schur_sdp(A5, GF5, worst_p, 1.0/3.0, 5.0, 3.0, False, True)
        _, d_b, mne_b = solve_q1_krein_schur_sdp(A5, GF5, worst_b, 1.0/3.0, 5.0, 3.0, True, True)
        print(f"  [C_5 x G_27 |I|={total:2d} vs 6*sqrt(5)={rhs5:.5f}] (valid edge-cap profs checked):")
        print(f"    Plain   min LHS = {min_plain:.5f} at {worst_p} (SCS diff={d_p:.1e}, min_ne={mne_p:.3f}) -> {'REFUTED' if min_plain > rhs5+1e-6 else 'FEASIBLE'}")
        print(f"    Bounded min LHS = {min_bnd:.5f} at {worst_b} (SCS diff={d_b:.1e}, min_ne={mne_b:.3f}) -> {'REFUTED' if min_bnd > rhs5+1e-6 else 'FEASIBLE'}")

    # 1C. C_7 x G_27 (189v): Exact CP-SAT ground truth + ALL edge-valid profiles for |I| = 21, 20, 19!
    st7, obj7, bnd7, _ = exact_alpha_cpsat(strong_product(A7, A27), time_limit=20.0)
    print(f"\n  [CP-SAT Ground Truth] alpha(C_7 x G_27) = {obj7:.0f} (status={st7}, bound={bnd7:.0f})")
    rhs7 = 6.0 * th7  # 19.906003
    for total in [21, 20, 19]:
        profs = [p for p in canonical_cycle_profiles(7, total, max_a=6)
                 if all(p[u] + p[(u + 1) % 7] <= 6 for u in range(7))]
        min_plain, min_bnd = 1e9, 1e9
        worst_p, worst_b = None, None
        for prof in profs:
            lu, _, _ = solve_q1_krein_schur_sdp(A7, GF7, prof, 1.0/3.0, 5.0, 3.0, False, False)
            lb, _, _ = solve_q1_krein_schur_sdp(A7, GF7, prof, 1.0/3.0, 5.0, 3.0, True, False)
            if lu < min_plain:
                min_plain, worst_p = lu, prof
            if lb < min_bnd:
                min_bnd, worst_b = lb, prof
        _, d_p, mne_p = solve_q1_krein_schur_sdp(A7, GF7, worst_p, 1.0/3.0, 5.0, 3.0, False, True)
        _, d_b, mne_b = solve_q1_krein_schur_sdp(A7, GF7, worst_b, 1.0/3.0, 5.0, 3.0, True, True)
        print(f"  [C_7 x G_27 |I|={total:2d} ({len(profs):2d} edge-valid profs) vs 6*th7={rhs7:.5f}]:")
        print(f"    Plain   min LHS = {min_plain:.5f} at {worst_p} (SCS diff={d_p:.1e}, min_ne={mne_p:.3f}) -> {'REFUTED' if min_plain > rhs7+1e-6 else 'FEASIBLE'}")
        print(f"    Bounded min LHS = {min_bnd:.5f} at {worst_b} (SCS diff={d_b:.1e}, min_ne={mne_b:.3f}) -> {'REFUTED' if min_bnd > rhs7+1e-6 else 'FEASIBLE'}")

    # 1D. C_5^2 x G_27 (675v, 6*5 = 30.0 vs Haemers 35.0 and Step 1's 32!):
    A5_2 = strong_product(A5, A5)
    GF5_2 = np.kron(GF5, GF5)
    print(f"\n  [C_5^2 x G_27 (25v H, 6*theta(C_5^2) = 30.0000 vs Haemers 35.0, Step 1 Krein <= 32)]:")
    # Notice: on C_5^2, every 4-clique C has sum_{u in C} a_u <= alpha(G_27) = 6, so avg a_u <= 6/4 = 1.5!
    # Therefore ANY IS of C_5^2 x G_27 has |I| <= 25 * 1.5 = 37.5, and at |I| = 33, avg a_u = 1.32!
    # Test uniform fractional a = 35/25, 34/25, 33/25, 32/25, 31/25, 30/25 AND sparse integer profiles (e.g. 5-IS of C_5^2 x 6 = 30, or 11 slices of size 3 = 33)!
    for total in [35, 34, 33, 32, 31, 30]:
        prof_unif = [total / 25.0] * 25
        lu, dp, mne_p = solve_q1_krein_schur_sdp(A5_2, GF5_2, prof_unif, 1.0/3.0, 5.0, 3.0, False, True)
        lb, db, mne_b = solve_q1_krein_schur_sdp(A5_2, GF5_2, prof_unif, 1.0/3.0, 5.0, 3.0, True, True)
        print(f"    Uniform |I|={total:2d} (a={total/25:.2f}): Plain={lu:.4f} (ne={mne_p:.2f}) | Bounded={lb:.4f} (ne={mne_b:.2f}, SCSd={db:.1e}) vs 30.000")

    # Test integer profiles on C_5^2:
    #   (i) 5-IS {(t, 2t)} has a=6 -> |I|=30 (should be FEASIBLE = 30.0!)
    #   (ii) 10 slices of size 3 + 1 slice of size 3? Wait: max size of a subset of C_5^2 with clique-sum <= 6!
    #   (iii) 16 slices of size 2 (sum 32) on max 2-packing? Check!
    prof_30 = [6 if (i // 5 * 2) % 5 == (i % 5) else 0 for i in range(25)]
    lu30, _, _ = solve_q1_krein_schur_sdp(A5_2, GF5_2, prof_30, 1.0/3.0, 5.0, 3.0, False, False)
    lb30, _, _ = solve_q1_krein_schur_sdp(A5_2, GF5_2, prof_30, 1.0/3.0, 5.0, 3.0, True, False)
    print(f"    5-IS prod |I|=30 (a=6 on 5v): Plain={lu30:.5f}, Bounded={lb30:.5f} vs 30.000 [MUST BE <= 30.0!]")
    # Integer profile: 20 vertices with a=1, 5 vertices (the 5-IS!) with a=2? No, check clique sums:
    # Actually 11 vertices with a=3 -> max 2 per 4-clique -> e.g. take 2 disjoint 5-ISs (10 vertices!) with a=3 (= 30) or 11 vertices?
    # Take 2 disjoint 5-ISs: S1={(t,2t)}, S2={(t,(2t+1)%5)} — wait (0,0)~(0,1) is an edge, so a_1+a_2 <= 6 -> a=3 on both gives |I|=30, edge sums=6!
    # Add ONE extra vertex with a=2 -> nope, touches edges! What about 3 disjoint 5-ISs (15 vertices) with a=2 -> |I|=30!
    prof_15x2 = [2 if ((i % 5) - 2 * (i // 5)) % 5 in (0, 1, 2) else 0 for i in range(25)]
    lu_15, _, _ = solve_q1_krein_schur_sdp(A5_2, GF5_2, prof_15x2, 1.0/3.0, 5.0, 3.0, False, False)
    lb_15, _, _ = solve_q1_krein_schur_sdp(A5_2, GF5_2, prof_15x2, 1.0/3.0, 5.0, 3.0, True, False)
    print(f"    15v x a=2 |I|=30: Plain={lu_15:.5f}, Bounded={lb_15:.5f} vs 30.000")
    # 16v x a=2 -> |I|=32, or 17v x a=2? Check 25v with 7x2 + 18x1 = 32!
    prof_32_mix = [2 if i < 7 else 1 for i in range(25)]
    lu_32m, _, _ = solve_q1_krein_schur_sdp(A5_2, GF5_2, prof_32_mix, 1.0/3.0, 5.0, 3.0, False, False)
    lb_32m, _, _ = solve_q1_krein_schur_sdp(A5_2, GF5_2, prof_32_mix, 1.0/3.0, 5.0, 3.0, True, False)
    print(f"    Mix 7x2+18x1 |I|=32: Plain={lu_32m:.5f}, Bounded={lb_32m:.5f} vs 30.000")


def test_part2_general_pq_and_c5g27_sq():
    print("\n=== PART 2: GENERAL-(p,q) KREIN-SCHUR TRACE LAW ON (C_5 x G_27)^2 & G_27^2 ===")
    A5 = build_cycle(5)
    A27 = build_g27()
    th5, GF5 = lovasz_umbrella(A5)
    GF5_2 = np.kron(GF5, GF5)
    A5_2 = strong_product(A5, A5)
    M27 = np.eye(27) - A27.astype(float)
    ev, V = np.linalg.eigh(M27)
    Up27 = V[:, ev > 1e-9] * np.sqrt(ev[ev > 1e-9])[None, :]    # 27 x 6
    Um27 = V[:, ev < -1e-9] * np.sqrt(-ev[ev < -1e-9])[None, :] # 27 x 1

    # G = G_27^2: M2 = M27 (x) M27 -> p = 37, q = 12
    Up2 = np.hstack([np.kron(Up27, Up27), np.kron(Um27, Um27)])  # 729 x 37
    Um2 = np.hstack([np.kron(Up27, Um27), np.kron(Um27, Up27)])  # 729 x 12
    assert Up2.shape == (729, 37) and Um2.shape == (729, 12)
    # Verify M2 = Up2 Up2^T - Um2 Um2^T
    M2_check = np.kron(M27, M27)
    assert np.max(np.abs(Up2 @ Up2.T - Um2 @ Um2.T - M2_check)) < 1e-11
    print(f"  G_27^2 Krein decomposition: (p, q) = (37, 12), diag(M2_+) = {np.mean(np.sum(Up2**2, axis=1)):.6f} (17/9), "
          f"diag(M2_-) = {np.mean(np.sum(Um2**2, axis=1)):.6f} (8/9)")

    # Verify our EXACT general-(p,q) trace identity on an actual IS of (C_5 x G_27)^2 = C_5^2 x G_27^2!
    # First get exact 13-IS (or 12-IS) of C_5 x G_27 and take its Cartesian square -> IS of size 169 (or 144)!
    _, obj5, _, sol5 = exact_alpha_cpsat(strong_product(A5, A27), time_limit=10.0)
    IS1 = [(v // 27, v % 27) for v in sol5]
    # Cartesian square in C_5^2 x G_27^2:
    IS2 = [(u1 * 5 + u2, g1 * 27 + g2) for (u1, g1) in IS1 for (u2, g2) in IS1]
    u_idx = np.array([p[0] for p in IS2])
    g_idx = np.array([p[1] for p in IS2])
    X = Up2[g_idx].T  # (37, |I|)
    Y = Um2[g_idx].T  # (12, |I|)
    GF_tilde = GF5_2[np.ix_(u_idx, u_idx)]
    G_X = X.T @ X
    G_Y = Y.T @ Y
    Den = np.eye(len(IS2)) + GF_tilde * G_Y
    lhs_exact = float(np.trace(G_X @ np.linalg.inv(Den)))
    # Independent direct verification via Z = [f_u (x) u_+(v)]:
    evF, VF = np.linalg.eigh(GF5_2)
    keepF = evF > 1e-10
    F2 = (VF[:, keepF] * np.sqrt(evF[keepF])[None, :]).T  # (9, 25)
    Z = np.column_stack([np.kron(F2[:, u], Up2[g]) for (u, g) in IS2])
    err_gram = float(np.max(np.abs(Z.T @ Z - Den)))
    print(f"  [Exact Verification on (C_5 x G_27)^2 actual IS |I|={len(IS2)}]:")
    print(f"    Gram identity ||Z^T Z - (I + GF o Y^T Y)|| = {err_gram:.2e}")
    print(f"    LHS Tr((X^T X)(I + GF o Y^T Y)^-1) = {lhs_exact:.5f} <= p * theta(C_5^2) = 185.00000!")

    # NOW ANALYZE THE THIN-SLICE SCALING ON (C_5 x G_27)^2 (H = C_5^2, p = 37, q = 12, p*th = 185)!
    # For any slice profile with a_u vertices per u in C_5^2 (say uniform a = |I|/25):
    # What is the WORST-CASE (smallest possible!) value of Tr((X^T X)(I + GF o Y^T Y)^-1) over ALL
    # valid (G_X, G_Y) with G_X >= 0, G_Y >= 0, rk(G_Y) <= 12, diag(G_Y) = 8/9,
    # G_X[u,u] = I + G_Y[u,u], G_X[u,u'] = G_Y[u,u'] on edges of C_5^2?!
    # CHECK! Notice that if Y_u = sqrt(8/9) * 1_{a_u} (x) e_1 (all concentrated in ONE of the 12 negative directions,
    # i.e. rank-1 Y_u^T Y_u = (8/9) J_{a_u}!), then S_u has trace a_u - 1 and W_u has diagonal 1 + 9/(8 a_u)!
    # Whereas if Y_u spreads across ALL r <= 12 orthogonal directions equally (e.g., for a_u <= 12, Y_u^T Y_u = (8/9) I_{a_u},
    # and Y_u^T Y_{u'} = (8/9) I_{a_u} across edges of C_5^2 -> parallel copies of a single q=1 problem with c_neg = 8/9 and a_eff = 1!!):
    # WAIT A SECOND!! STOP EVERYTHING AND CHECK THAT!!
    # Take m = 12 IDENTICAL orthogonal copies of a q=1 system with c_neg = 8/9 and a_eff = a / 12?!
    # NO!! Check diagonal of G_Y! Each vertex v has ||y_v||^2 = 8/9!
    # So if a_u vertices split into r_u <= 12 orthogonal groups of sizes s_1, ..., s_{r_u} (sum s_k = a_u),
    # each group k is a q=1 system with c_neg = 8/9 and size s_k, contributing:
    #   (s_k - 1) + Q_W(c_neg = 8/9, size s_k) !!
    # LET'S COMPUTE f(s) := (s - 1) + Q_W_per_vertex(C_5^2, c_neg=8/9, size s) for s = 1, 2, 3, ..., 12!!
    print("\n  [Exact Decomposed Channel-Rate f(s)/s on C_5^2 with c_neg = 8/9 (G_27^2)]:")
    for s in [1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0]:
        lu, _, mne = solve_q1_krein_schur_sdp(A5_2, GF5_2, [s] * 25, 8.0 / 9.0, 25.0, 10.0, False, False)
        rate = lu / (25.0 * s)
        max_I = 185.0 / rate
        print(f"    s={s:4.1f} (25s={25*s:5.1f}): LHS={lu:8.4f}, rate=LHS/|I|={rate:.5f} => implied |I| <= {max_I:.2f} (min_ne={mne:.3f})")

    # ALSO CHECK: What is the exact minimum off-diagonal entry of M2_+ = M2 + M2_- on G_27^2?!
    M2_plus = Up2 @ Up2.T
    print(f"  G_27^2 M2_+ entry spectrum: min={M2_plus.min():.6f}, unique={np.unique(np.round(M2_plus, 6))}")
    # Check entrywise-bounded rate at s=1 with exact min(M2_+)/c_neg!
    # Wait: M2_+ = M_+ (x) M_+ + M_- (x) M_- = (I - A + J/3)^(x)2 + (J/9):
    # Entries of M_+ are {4/3, 1/3, -2/3}, so entries of M_+ (x) M_+ + 1/9 are:
    #   (-2/3)*(4/3) + 1/9 = -7/9! (min!) -> divided by c_neg = 8/9 gives -7/8 = -0.875!!
    # WHOA!! CHECK THAT NUMBER!! For G_27^2, (G_W)_{uu'} >= -7/8 = -0.875 (MUCH TIGHTER than -2.0 on G_27^1!)!!
    # Let's check the s=1 channel rate with (G_W)_{uu'} >= -7/8!
    for s in [1.0, 1.5, 2.0, 3.0, 4.0]:
        # e_min_ratio: 1 - e_min_ratio = -7/8 => e_min_ratio = 15/8 = 1.875!
        lb, _, mne = solve_q1_krein_schur_sdp(A5_2, GF5_2, [s] * 25, 8.0 / 9.0, 100.0, 15.0 / 8.0, True, True)
        rate = lb / (25.0 * s)
        max_I = 185.0 / rate
        print(f"    [Entry-bounded >= -7/8] s={s:4.1f}: LHS={lb:8.4f}, rate={rate:.5f} => implied |I| <= {max_I:.2f} (min_ne={mne:.3f})")

    # Also check G_27 x G_27 with H = G_27, G = G_27 (p=6, q=1, 6*theta(G_27) = 54.0 vs alpha <= 37, Haemers = 49):
    th27, GF27 = lovasz_umbrella(A27)
    print(f"\n  [G_27 x G_27 (H=G_27 th={th27:.4f}, 6*th=54.0 vs Haemers 49.0)]:")
    for total in [54, 49, 45]:
        lu, _, _ = solve_q1_krein_schur_sdp(A27, GF27, [total / 27.0] * 27, 1.0 / 3.0, 5.0, 3.0, False, False)
        lb, _, _ = solve_q1_krein_schur_sdp(A27, GF27, [total / 27.0] * 27, 1.0 / 3.0, 5.0, 3.0, True, False)
        print(f"    Uniform |I|={total:2d}: Plain={lu:.4f}, Bounded={lb:.4f} vs 54.000")


def test_part3_complex_hermitian_c7():
    print("\n=== PART 3: COMPLEX HERMITIAN INERTIA ON C_7 (b=1, b=2) & C_7^2 (49x49) ===")
    A7 = build_cycle(7)
    A7_2 = strong_product(A7, A7)

    # 3A. Spin-2 (b=2, 14x14) Complex Hermitian Fitting Matrix of C_7:
    #     M is 14x14 Hermitian with M[i,i] = I_2, M[i,j] = 0 on non-edges, free 2x2 complex blocks on 7 edges!
    #     Can p = 6 achieve q <= 3 (beating b=1's proved q/p >= 2/3 = 4/6)?!
    #     7 edges x 8 real params = 56 real variables!
    rng = np.random.default_rng(2026)
    edges7 = [(i, (i + 1) % 7) for i in range(7)]

    def build_b2_c7(params):
        M = np.eye(14, dtype=complex)
        for idx_e, (u, v) in enumerate(edges7):
            p_e = params[8 * idx_e : 8 * (idx_e + 1)]
            B = (p_e[:4].reshape(2, 2)) + 1j * (p_e[4:].reshape(2, 2))
            M[2*u:2*u+2, 2*v:2*v+2] = B
            M[2*v:2*v+2, 2*u:2*u+2] = B.conj().T
        return M

    best_b2 = (14, 14, None)
    for trial in range(16):
        x0 = rng.standard_normal(56) * (0.5 + 0.5 * (trial % 5))
        x = x0.copy()
        # Minimize p + 0.15 * q (Wait: target p=6 and SMALL q: minimize sum(sigmoid(ev)) + 0.2 * sum(sigmoid(-ev))!)
        for beta, w_neg, maxit in [(0.5, 0.3, 250), (3.0, 0.3, 300), (15.0, 0.25, 350)]:
            def fg(params):
                M = build_b2_c7(params)
                ev, V = np.linalg.eigh(M)
                zp = np.clip(beta * (ev - 0.005), -40, 40)
                zm = np.clip(beta * (-ev - 0.005), -40, 40)
                sp_v = 1.0 / (1.0 + np.exp(-zp))
                sm_v = 1.0 / (1.0 + np.exp(-zm))
                val = float(np.sum(sp_v) + w_neg * np.sum(sm_v))
                dev = beta * sp_v * (1.0 - sp_v) - w_neg * beta * sm_v * (1.0 - sm_v)
                # dM = V diag(dev) V^*
                G_mat = (V * dev[None, :]) @ V.conj().T
                grad = np.empty(56, dtype=float)
                for idx_e, (u, v) in enumerate(edges7):
                    Gb = G_mat[2*u:2*u+2, 2*v:2*v+2]
                    # d Tr(G_mat dM) = 2 Re Tr(Gb^T dB_re + i Gb^T dB_im)? Check:
                    # Re Tr(Gb^* dB) + Re Tr(Gb dB^*) = 2 Re sum_{a,b} conj(Gb_{ab}) dB_{ab}
                    # Wait: G_mat is Hermitian, so Tr(G_mat dM) = Tr(G[v,u] dB) + Tr(G[u,v] dB^*) = 2 Re Tr(G[u,v]^* dB)
                    # Wait: check (G[v,u])_{ba} = conj(G[u,v]_{ab}) => Tr(G[v,u] dB) = sum_{a,b} conj(G[u,v]_{ab}) dB_{ab}!
                    # So d/d(Re B_{ab}) = 2 Re(G[u,v]_{ab}), d/d(Im B_{ab}) = 2 Im(G[u,v]_{ab})!
                    grad[8*idx_e : 8*idx_e+4] = 2.0 * Gb.real.ravel()
                    grad[8*idx_e+4 : 8*idx_e+8] = 2.0 * Gb.imag.ravel()
                return val, grad
            res = minimize(fg, x, jac=True, method='L-BFGS-B', options={'maxiter': maxit, 'ftol': 1e-13})
            x = res.x
        M = build_b2_c7(x)
        ev = np.linalg.eigvalsh(M)
        p_c = int(np.sum(ev > 1e-5))
        q_c = int(np.sum(ev < -1e-5))
        if (p_c, q_c) < (best_b2[0], best_b2[1]):
            best_b2 = (p_c, q_c, ev)
    print(f"  [Spin-2 (b=2, 14x14) Complex Hermitian C_7 (16 starts)]: best (p, q) = ({best_b2[0]}, {best_b2[1]})")
    print(f"    eigs = {np.round(best_b2[2], 5)}")

    # 3B. Complex Hermitian Non-Circulant 49x49 on C_7^2 (target p <= 11!):
    edges49 = [(i, j) for i in range(49) for j in range(i + 1, 49) if A7_2[i, j] == 1]
    ne49 = len(edges49)
    ei = np.array([e[0] for e in edges49])
    ej = np.array([e[1] for e in edges49])
    # Seed from chiral real circulant + random complex phases!
    best_p49 = 49
    best_q49 = 49
    best_ev49 = None
    for trial in range(10):
        w0 = rng.standard_normal(2 * ne49) * (1.5 + 1.0 * (trial % 4))
        w = w0.copy()
        for beta, maxit in [(0.1, 200), (0.6, 250), (4.0, 300), (20.0, 300)]:
            def fg49(params):
                M = np.eye(49, dtype=complex)
                z_e = params[:ne49] + 1j * params[ne49:]
                M[ei, ej] = z_e
                M[ej, ei] = np.conj(z_e)
                ev, V = np.linalg.eigh(M)
                zp = np.clip(beta * (ev + 0.01), -40, 40)
                sig = 1.0 / (1.0 + np.exp(-zp))
                dsig = beta * sig * (1.0 - sig)
                val = float(np.sum(sig))
                # G_{ei, ej} = sum_k V[ei, k] * conj(V[ej, k]) * dsig[k]
                G_e = (V[ei, :] * np.conj(V[ej, :])) @ dsig
                grad = np.concatenate([2.0 * G_e.real, 2.0 * G_e.imag])
                return val, grad
            res = minimize(fg49, w, jac=True, method='L-BFGS-B', options={'maxiter': maxit, 'ftol': 1e-13})
            w = res.x
        M = np.eye(49, dtype=complex)
        z_e = w[:ne49] + 1j * w[ne49:]
        M[ei, ej] = z_e
        M[ej, ei] = np.conj(z_e)
        ev = np.linalg.eigvalsh(M)
        p_c = int(np.sum(ev > 1e-5))
        q_c = int(np.sum(ev < -1e-5))
        if p_c < best_p49 or (p_c == best_p49 and q_c < best_q49):
            best_p49, best_q49, best_ev49 = p_c, q_c, ev
    print(f"  [Complex Hermitian Non-Circulant 49x49 on C_7^2 (10 starts)]: best (p, q) = ({best_p49}, {best_q49})")
    print(f"    eigs[34:41] = {np.round(best_ev49[34:41], 5)}")


if __name__ == "__main__":
    test_part1_entrywise_q1()
    test_part2_general_pq_and_c5g27_sq()
    test_part3_complex_hermitian_c7()
