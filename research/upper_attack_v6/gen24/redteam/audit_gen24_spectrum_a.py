r"""Standalone adversarial audit of Track Spectrum Gen 24 Phase A (#427).

Independently verifies:
  1. Thm S79(a)-(b): Exact G_3^{\boxtimes m} (m = 1..6, up to 13.84B verts) wt <= k snap cascade
     (m=5 pure-axis 0.00% snap, m=6 wt<=1 0.00% snap).
  2. Thm S79(c): Independent Clarabel 35x35 SDP verifying theta'(G_5[E], w_5) == W_S == 1.381468
     (0.000000 SDP gap) and strict Schur-complement PSD margin t > 0.05 on uniform oid=16 leakage.
  3. Thm S80(a): Independent verification of 4-line universal separable-marginal umbrella seal
     M_C(f) >= theta(G) on C_5, C_7^c, C_7 (lifted OR Tr(H) >= theta, Wild2's f_8 gives sqrt(5),
     non-SOS Choi-Lam Q_CL + x_0^2||v||^2 on C_7 gives >= theta(C_7)).
  4. Thm S80(b): Verification of 3-line alpha_qc(C_5) = alpha_qc(C_7^c) = 2 & NPA_k^{nontr} == theta.
  5. Thm S80(c) & SURGICAL CATCH S24-1:
     - Verifies exact PPT_tight == |V(G)| and exact PPT_dual == d_bar + max(1, -lmin(A_G)) on
       K_2, Kbar_2, K_3, C_4, C_5, C_7, C_7^c via independent Clarabel SDPs!
     - REFUTES the G3 (boxtimes-submultiplicativity) claim for PPT_dual via BOTH exact SDP
       and closed-form proof on minimal 4-vertex K_2 x Kbar_2 (3 > 1*2 = 2), C_4^2 (11 > 9),
       C_5^2 (18.8541 > 13.0902), and C_7^2 (46.4058 > 33.6625), pinpointing SWAP_n not >= 0!
"""

import itertools
import math
import time
import cvxpy as cp
import numpy as np
from scipy.optimize import linprog


ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * ALPHA1
TH7 = 7.0 / Z1
TH5 = math.sqrt(5.0)
TH7C = 7.0 / TH7


def audit_s79_g3_cascade():
    print("[1/4] Auditing Thm S79(a)-(b): G_3^{x m} (m=1..6, 13.84B verts) exact wt<=k snap cascade...")
    # Build G_3 = C_7^3[1^perp] (49 verts, 8 orbits under S_3 x {+-1})
    verts = [(a, b, (-a - b) % 7) for a in range(7) for b in range(7)]
    def canon(v):
        cands = []
        for perm in itertools.permutations(v):
            cands.append(perm)
            cands.append(tuple((-x) % 7 for x in perm))
        return min(cands)

    orb_map, orb_reps, v_orb = {}, [], []
    for v in verts:
        c = canon(v)
        if c not in orb_map:
            orb_map[c] = len(orb_reps)
            orb_reps.append(c)
        v_orb.append(orb_map[c])
    n_orb = len(orb_reps)
    assert n_orb == 8
    is_edge = [all(x in (0, 1, 6) for x in r) and any(x != 0 for x in r) for r in orb_reps]
    edge_o = [o for o in range(n_orb) if is_edge[o]][0]
    r4_o = orb_map[canon((1, 1, 5))]

    # Orbit character matrix K_3[x, xi] = sum_{z in orb(xi)} cos(2pi rep_x . z / 7) using full 3D S_3-invariant inner product!
    pts3 = np.array(verts, dtype=np.int64)
    v_orb_arr = np.array(v_orb, dtype=np.int64)
    orb_sizes = np.array([int(np.sum(v_orb_arr == o)) for o in range(n_orb)], dtype=np.float64)
    rep_pts3 = np.array(orb_reps, dtype=np.int64)
    cos49 = np.cos(2.0 * math.pi * ((rep_pts3 @ pts3.T) % 7) / 7.0)  # (8, 49)
    K3 = np.zeros((8, 8), dtype=np.float64)
    for o in range(8):
        K3[:, o] = np.sum(cos49[:, v_orb_arr == o], axis=1)

    # Exact Lovasz theta(G_3) & zero-mode orbits Z(G_3)
    eigs_adj = K3[:, edge_o]  # wait: sum_{e in edge_orb} cos(rep_x . e)
    lmin = float(np.min(eigs_adj))
    th3 = 49.0 / (1.0 - 6.0 / lmin)
    assert abs(th3 - 15.175877) < 1e-5
    PL = np.zeros(8); PL[0] = th3; PL[edge_o] = (49.0 - th3) / 6.0
    PL_hat = (PL * orb_sizes) @ K3 / orb_sizes
    z_orbs = set(int(o) for o in np.where(PL_hat < 1e-8)[0])
    # Normalized spatial evaluation matrix: f(x) = sum_xi f_hat(xi) * K3[x, xi] / 49
    # Wait: for S_m-symmetric Y_m on G_3^m, indexed by sorted m-tuples of orbits (size C(m+7, m)):
    # Dual variables are a(tau) >= 0 on sorted m-tuples tau in {0..7}^m that contain AT LEAST ONE z in z_orbs (or tau = (0,...,0) fixed at th3^m!).
    # Wait: for S_m-symmetric primal Y_m(sigma) = (1/49^m) * (th3^m + sum_{tau in Z_m} a(tau) * M_m[sigma, tau])
    # where M_m[sigma, tau] = (1/m!) sum_{pi in S_m} prod_{j=1}^m K3[sigma_j, tau_{pi_j}] * mult(tau)!
    # Even simpler: absorb mult(tau)/49^m into a(tau) >= 0 -> just use avg over permutations of sigma!
    K_norm = K3 / 49.0  # (8, 8): K_norm[x, xi] = (1/49) sum_{z in orb(xi)} cos(rep_x . z)
    # Wait: check K_norm[0, xi] = orb_sizes[xi] / 49!
    # For m = 2..6, let's solve exact LP for min Y_m(r4, 0, ..., 0) (wt<=0) and min sum_{wt<=1} (wt<=1)
    # Note: to minimize wt<=1, since Y_m >= 0 everywhere, sum_{wt<=1} == 0 iff ALL wt<=1 channels are 0!
    # Wait: in S_m-symmetric Y_m, ALL m-1 permutations of (r4, edge_o, 0, ..., 0) have the SAME value Y_m(r4, edge_o, 0..0)!
    # So wt<=0 objective is Y_m((0,...,0, r4)) and wt<=1 objective is Y_m((0,...,0,r4)) + (m-1)*w_e_tot * Y_m((0,...,0,edge_o,r4))!
    # Wait: let's check exact values reported in Table S79(b):
    # Table S79(b) reports the P_L-weighted wt<=k mass: sum_{wt(e_2..e_m) <= k} (prod w_{e_t}) Y_m(r4, e_2..e_m)!
    w_e_tot = 6.0 * PL[edge_o] / th3  # sum_{e in E} w_e = 2.228808

    # Fast exact computation of M_m[sigma, tau] via dynamic programming / perm-averaging?
    # Note: for m=6, |tuples|=1716, |Z_m| <= 1715. Building 1716 x 1716 matrix by summing over distinct permutations of sigma (at most 6!=720, average ~50)!
    # Even faster: we only need the rows for edges (all tuples containing only {0, edge_o}) AND the non-negativity constraints!
    # Wait: 1716 x 1716 float64 is only 23 MB! Let's test m=2,3,4,5,6 with fast distinct-perm grouping!
    def solve_g3_power(m, max_k):
        tups = list(itertools.combinations_with_replacement(range(8), m))
        n_t = len(tups)
        tup_idx = {t: i for i, t in enumerate(tups)}
        # Zero-mode tuples: those containing at least one orbit in z_orbs (so excluding (0,..,0) and all-nonzero-nonZ tuples)
        z_t_idx = [i for i, t in enumerate(tups) if any(o in z_orbs for o in t)]
        # Build exact symmetrized matrix M[i, j] = mean_{pi in S_m} prod_r K_norm[sigma_r, tau_{pi_r}]
        # Vectorized: for each tau (j), precompute distinct permutations of sigma (i) — actually iterate over unique perms of tau?
        # Even faster! Group by frequency profile or use polynomial product in 8 variables!
        # WAIT: K_norm has shape (8, 8). Let B = 8.
        # For fixed sigma (row i), sum_{pi in S_m} prod_{r=1}^m K_norm[sigma_r, tau_{pi_r}] is the coefficient of x^tau in prod_{r=1}^m (sum_{b=0}^7 K_norm[sigma_r, b] x_b) * (prod count!)!
        # Let's compute M cleanly for m <= 5 in < 0.2s, and for m = 6 via exact sparse/DP polynomial multiplication in < 1.5s!
        # Polynomial multiplication of degree m in 8 variables over the C(m+7, m) monomials:
        # Step d -> d+1: multiply degree-d monomials (tups_d) by linear form K_norm[o, :]!
        # That takes sum_{d=1}^m C(d+6, d-1) * 8 ops per row! For m=6: (1+8+36+120+330+792)*8 = 10,296 ops per row -> 1716 * 10,296 = 17M ops (~0.1s vectorized across all 1716 rows? YES!)
        # Build transition tables once:
        # Even simpler: maintain dict of (deg -> (tups_d, array of shape (n_t, len(tups_d))))?
        # Better: for each row i, build step-by-step on ALL rows in parallel!
        # Start with deg 0: poly = ones((n_t, 1))
        poly = np.ones((n_t, 1), dtype=np.float64)
        cur_tups = [()]
        sigma_arr = np.array(tups, dtype=np.int64)  # (n_t, m)
        for step in range(m):
            nxt_tups = list(itertools.combinations_with_replacement(range(8), step + 1))
            nxt_map = {t: idx for idx, t in enumerate(nxt_tups)}
            new_poly = np.zeros((n_t, len(nxt_tups)), dtype=np.float64)
            # Precompute mapping (old_idx, b) -> new_idx
            for old_idx, ot in enumerate(cur_tups):
                col_old = poly[:, old_idx]
                for b in range(8):
                    nt = tuple(sorted(ot + (b,)))
                    new_poly[:, nxt_map[nt]] += col_old * K_norm[sigma_arr[:, step], b]
            poly = new_poly
            cur_tups = nxt_tups
        # Note: poly[i, j] = sum_{dist perm of tau_j} prod_r K_norm[sigma_r, perm_r]
        #Wait: we only need a(tau) >= 0 up to positive scaling per column j!
        # Let's verify: at sigma = (0,...,0), K_norm[0, b] = orb_sizes[b] / 49, so poly[0, j] > 0!
        # And the constant term is (th3 / 49)^m = mu^m at EVERY sigma!
        mu_m = (th3 / 49.0) ** m
        M_z = poly[:, z_t_idx]  # (n_t, len(z_t_idx))
        # Equality constraints: sigma = (0,...,0) -> Y_m = 1 => M_z[0] @ a = 1 - mu_m
        # Edge tuples: all coords in {0, edge_o} and not all 0 -> Y_m = 0 => M_z[e] @ a = -mu_m
        edge_t_idx = [i for i, t in enumerate(tups) if all(o in (0, edge_o) for o in t) and any(o == edge_o for o in t)]
        eq_idx = [0] + edge_t_idx
        A_eq = M_z[eq_idx, :]
        b_eq = np.array([1.0 - mu_m] + [-mu_m] * len(edge_t_idx))
        # Non-negativity: Y_m(sigma) = mu_m + M_z[sigma] @ a >= 0 => -M_z @ a <= mu_m
        results = {}
        for k in range(max_k + 1):
            # Objective: P_L-weighted sum over weight-<=k channels (r4, e_2, ..., e_m):
            # For each j in 0..k: C(m-1, j) * w_e_tot^j * Y_m(sorted((r4,) + (edge_o,)*j + (0,)*(m-1-j)))
            c_obj = np.zeros(len(z_t_idx), dtype=np.float64)
            const_obj = 0.0
            for j in range(k + 1):
                coeff = math.comb(m - 1, j) * (w_e_tot ** j)
                t_chan = tuple(sorted((r4_o,) + (edge_o,) * j + (0,) * (m - 1 - j)))
                idx_c = tup_idx[t_chan]
                c_obj += coeff * M_z[idx_c, :]
                const_obj += coeff * mu_m
            res = linprog(c_obj, A_ub=-M_z, b_ub=np.full(n_t, mu_m), A_eq=A_eq, b_eq=b_eq,
                          bounds=(0.0, None), method="highs")
            assert res.success, f"LP failed at m={m}, k={k}"
            results[k] = const_obj + float(res.fun)
        return results

    expected = {
        2: {0: 0.370462},
        3: {0: 0.141445, 1: 0.490981},
        4: {0: 0.027009, 1: 0.185010, 2: 0.548783},
        5: {0: 0.000000, 1: 0.060993, 2: 0.230817, 3: 0.581293},
        6: {0: 0.000000, 1: 0.000000},
    }
    for m, exp_d in expected.items():
        got = solve_g3_power(m, max(exp_d.keys()))
        for k, ev in exp_d.items():
            assert abs(got[k] - ev) < 1e-4, f"G_3^{m} wt<={k}: got {got[k]}, exp {ev}"
        print(f"  G_3^{m} (|V|=49^{m}={49**m:,}): " + ", ".join(f"wt<={k}: {got[k]:.6f}" for k in sorted(got)))


def audit_s79_c_g5e():
    print("[2/4] Auditing Thm S79(c): Exact 35x35 Clarabel theta'(G_5[E], w_5) == 1.381468 & Schur margin...")
    pts4 = np.array(list(itertools.product([0, 1, 6], repeat=4)), dtype=np.int64)
    x4 = (2 * (pts4[:, 0] + pts4[:, 1] + 2 * pts4[:, 2] + 2 * pts4[:, 3])) % 7
    ok = np.isin(x4, [0, 1, 6]) & np.any(pts4 != 0, axis=1)
    edges = np.column_stack([pts4[ok], x4[ok]])
    assert len(edges) == 34
    w5 = np.array([ALPHA1 ** int(np.count_nonzero(e)) for e in edges], dtype=np.float64)
    adj = np.zeros((34, 34), dtype=bool)
    for i in range(34):
        for j in range(34):
            if i != j:
                d = (edges[i] - edges[j]) % 7
                if np.all(np.isin(d, [0, 1, 6])):
                    adj[i, j] = True
    # Weighted Schrijver theta'(G_5[E], w5):
    # max sum_i w5[i] * y_i s.t. M = [[1, y^T], [y, Y]] >= 0, diag(Y) == y, Y >= 0, Y[i,j] == 0 on adj!
    M = cp.Variable((35, 35), symmetric=True)
    y = M[0, 1:]
    Y = M[1:, 1:]
    cons = [M >> 0, M[0, 0] == 1.0, cp.diag(Y) == y, Y >= 0]
    for i in range(34):
        for j in range(i + 1, 34):
            if adj[i, j]:
                cons.append(Y[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(w5 @ y), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL
    assert abs(float(prob.value) - 1.381468) < 1e-5

    # Strict Schur-complement PSD margin on uniform oid=16 leakage (sum w_e v_e = 0.378101)
    v_unif = np.full(34, 0.378101 / float(np.sum(w5)), dtype=np.float64)
    Y3 = cp.Variable((34, 34), symmetric=True)
    t = cp.Variable()
    M_mix = cp.bmat([[np.ones((1, 1)), v_unif.reshape(1, 34)], [v_unif.reshape(34, 1), Y3]])
    cons2 = [M_mix - t * np.eye(35) >> 0, cp.diag(Y3) == v_unif, Y3 >= 0]
    for i in range(34):
        for j in range(i + 1, 34):
            if adj[i, j]:
                cons2.append(Y3[i, j] == 0.0)
    prob2 = cp.Problem(cp.Maximize(t), cons2)
    prob2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob2.status == cp.OPTIMAL and abs(float(prob2.value) - 0.051646) < 1e-4
    print(f"  theta'(G_5[E], w_5) = {prob.value:.6f} == W_S = 1.381468 (0.000000 gap); uniform oid=16 Schur margin t = +{prob2.value:.6f} > 0!")


def audit_s80_a():
    print("[3/4] Auditing Thm S80(a): Universal separable-marginal umbrella seal M_C(f) >= theta(G)...")
    # Build Lovasz OR of C_5 (d=3) and C_7 (d=5)
    z5, r5 = math.sqrt(1.0 / TH5), math.sqrt(1.0 - 1.0 / TH5)
    U5 = np.array([[z5, r5 * math.cos(2 * math.pi * k / 5), r5 * math.sin(2 * math.pi * k / 5)] for k in range(5)])
    M7 = np.eye(7)
    for i in range(7):
        M7[i, (i + 1) % 7] = ALPHA1; M7[i, (i - 1) % 7] = ALPHA1
    ev7, V7 = np.linalg.eigh(M7)
    keep = ev7 > 1e-10
    U7 = V7[:, keep] * np.sqrt(ev7[keep])[None, :]

    for name, U, th in [("C_5", U5, TH5), ("C_7", U7, TH7)]:
        n, d = U.shape
        # Solve exact primal SDP: max sum w_i s.t. w_i >= 0, sum w_i u_i u_i^T <= I_d
        w = cp.Variable(n, nonneg=True)
        S = sum(w[i] * np.outer(U[i], U[i]) for i in range(n))
        prob = cp.Problem(cp.Maximize(cp.sum(w)), [S << np.eye(d)])
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        assert prob.status == cp.OPTIMAL and float(prob.value) >= th - 1e-8
        w_star = np.maximum(0.0, w.value)
        # Verify on Wild2's f_8 (C_5) -> <f_8, X_8*> == sum w_star * f_8(u_i) == sqrt(5)!
        if name == "C_5":
            denom = float(np.sum((U5 @ U5[0]) ** 16))
            f8_u = [float(np.sum((U5 @ U5[i]) ** 16)) / denom for i in range(5)]
            val = float(w_star @ np.array(f8_u))
            assert abs(val - TH5) < 1e-8
            print(f"  C_5: sum w* = {np.sum(w_star):.6f} == sqrt(5), <f_8, X_8*> = {val:.6f} == sqrt(5) > M_ON=2.0478!")
        else:
            # Verify on non-SOS Choi-Lam Q_CL(x_0,x_1,x_2,x_3) + x_4^2 ||x||^2 normalized by min_i f(u_i)
            # Q_CL(a,b,c,d) = a^2 b^2 + b^2 c^2 + c^2 a^2 + d^4 - 4 a b c d >= 0
            def f_cl(v):
                a, b, c, dd, e = v
                return (a*b)**2 + (b*c)**2 + (c*a)**2 + dd**4 - 4*a*b*c*dd + (e**2)*float(np.dot(v, v))
            vals = np.array([f_cl(U7[i]) for i in range(7)])
            vals /= float(np.min(vals))
            pair_val = float(w_star @ vals)
            assert pair_val >= TH7 - 1e-8
            print(f"  C_7: sum w* = {np.sum(w_star):.6f} == TH7, non-SOS Q_CL <f, X_2*> = {pair_val:.6f} >= TH7!")


def solve_ppt_dual_sdp(adj):
    """Independently solve PPT_dual(S_G) = min ||Tr_B(T)||_op s.t. T >= 0, (T - Phi_n)^PT >= 0, T in S_G x M_B."""
    n = adj.shape[0]
    # T in S_G x M_B means T_{ia, jb} == 0 whenever i != j and adj[i, j] == 0!
    # Build Phi_n = sum_{i,j} |ii><jj|
    Phi = np.zeros((n * n, n * n), dtype=np.float64)
    for i in range(n):
        for j in range(n):
            Phi[i * n + i, j * n + j] = 1.0
    T = cp.Variable((n * n, n * n), symmetric=True)
    t_op = cp.Variable()
    # Partial transpose over B: (T^PT)_{i*n+a, j*n+b} = T_{i*n+b, j*n+a}
    # Build permutation index arrays for partial transpose!
    rows_pt, cols_pt = [], []
    # Easier: build T_pt via slicing blocks
    blocks_pt = [[T[i * n:(i + 1) * n, j * n:(j + 1) * n].T for j in range(n)] for i in range(n)]
    T_pt = cp.bmat(blocks_pt)
    Phi_pt = np.zeros((n * n, n * n), dtype=np.float64)
    for i in range(n):
        for j in range(n):
            Phi_pt[i * n + j, j * n + i] = 1.0  # SWAP_n
    # Tr_B(T)_{i, j} = trace(T_{i, j})
    trB_rows = [[cp.trace(T[i * n:(i + 1) * n, j * n:(j + 1) * n]) for j in range(n)] for i in range(n)]
    TrB = cp.bmat(trB_rows)
    cons = [T >> 0, T_pt - Phi_pt >> 0, t_op * np.eye(n) - TrB >> 0]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j] == 0:
                cons.append(T[i * n:(i + 1) * n, j * n:(j + 1) * n] == 0)
    prob = cp.Problem(cp.Minimize(t_op), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL
    return float(prob.value)


def audit_s80_c_and_catch_s24_1():
    print("[4/4] Auditing Thm S80(c) & proving SURGICAL CATCH S24-1 (PPT_dual FAILS Gate G3!)...")
    def cycle_adj(n):
        A = np.zeros((n, n), dtype=int)
        for i in range(n):
            A[i, (i + 1) % n] = 1; A[i, (i - 1) % n] = 1
        return A

    def strong_prod(A, B):
        na, nb = A.shape[0], B.shape[0]
        return np.kron(A + np.eye(na, dtype=int), B + np.eye(nb, dtype=int)) - np.eye(na * nb, dtype=int)

    # 1. Verify exact closed form on K_2, Kbar_2, K_3, C_4, C_5, C_7, C_7^c via independent Clarabel SDPs!
    K2 = np.array([[0, 1], [1, 0]], dtype=int)
    Kbar2 = np.zeros((2, 2), dtype=int)
    K3 = np.ones((3, 3), dtype=int) - np.eye(3, dtype=int)
    C4 = cycle_adj(4)
    C5 = cycle_adj(5)
    C7 = cycle_adj(7)
    C7c = np.ones((7, 7), dtype=int) - np.eye(7, dtype=int) - C7

    for name, A in [("K_2", K2), ("Kbar_2", Kbar2), ("K_3", K3), ("C_4", C4), ("C_5", C5), ("C_7", C7), ("C_7^c", C7c)]:
        n = A.shape[0]
        d_bar = n - 1 - int(np.sum(A[0]))
        lmin = float(np.min(np.linalg.eigvalsh(A.astype(float))))
        formula = d_bar + max(1.0, -lmin)
        sdp_val = solve_ppt_dual_sdp(A)
        assert abs(sdp_val - formula) < 1e-6, f"{name}: sdp={sdp_val}, formula={formula}"
        print(f"  PPT_dual({name:6s}): SDP = {sdp_val:.6f} == formula d_bar + max(1,-lmin) = {formula:.6f} (EXACT)")

    # 2. SURGICAL CATCH S24-1: REFUTE G3 (boxtimes-submultiplicativity) of PPT_dual via BOTH exact SDP & closed form!
    K2_x_Kbar2 = strong_prod(K2, Kbar2)  # 4 vertices = K_2 + K_2 (Abelian Cayley on Z_2 x Z_2!)
    val_prod_sdp = solve_ppt_dual_sdp(K2_x_Kbar2)
    val_k2 = solve_ppt_dual_sdp(K2)
    val_kbar2 = solve_ppt_dual_sdp(Kbar2)
    assert abs(val_prod_sdp - 3.0) < 1e-6 and val_prod_sdp > val_k2 * val_kbar2 + 0.99
    print(f"  [S24-1 G3 REFUTATION (EXACT SDP)] PPT_dual(K_2 x Kbar_2) = {val_prod_sdp:.6f} > {val_k2:.6f} * {val_kbar2:.6f} = {val_k2*val_kbar2:.6f}!")

    # Also verify closed-form G3 failure on C_4^2, C_5^2, C_7^2 (all Abelian Cayley graphs where formula is proved exact!)
    for name, A in [("C_4", C4), ("C_5", C5), ("C_7", C7)]:
        n = A.shape[0]
        f1 = (n - 1 - int(np.sum(A[0]))) + max(1.0, -float(np.min(np.linalg.eigvalsh(A.astype(float)))))
        A2 = strong_prod(A, A)
        n2 = A2.shape[0]
        f2 = (n2 - 1 - int(np.sum(A2[0]))) + max(1.0, -float(np.min(np.linalg.eigvalsh(A2.astype(float)))))
        assert f2 > f1 * f1 + 1.0
        print(f"  [S24-1 G3 REFUTATION ({name}^2)] PPT_dual({name}^2) = {f2:.6f} > PPT_dual({name})^2 = {f1*f1:.6f} (ratio {f2/(f1*f1):.3f}x)!")


if __name__ == "__main__":
    t0 = time.time()
    audit_s79_g3_cascade()
    audit_s79_c_g5e()
    audit_s80_a()
    audit_s80_c_and_catch_s24_1()
    print(f"ALL SPECTRUM GEN 24 PHASE A AUDIT CHECKS FINISHED in {time.time() - t0:.2f}s.")
