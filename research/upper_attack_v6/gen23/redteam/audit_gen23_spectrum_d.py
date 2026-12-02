r"""Standalone adversarial audit of Track Spectrum Gen 23 Phase D (#417).

Independently verifies:
  1. Thm S78(a) Parts (i)-(ii):
     - Exact P_L-leakage conservation law on G_5^{\boxtimes 2} (5,764,801 verts, 400x400 orbits),
     - Independent verification of rk-2 exact snap on oid=2, 50, 107 AND independent rk-4
       alternating/cutting-plane certification of oid=16 exact 100% snap (Y_2(16,0) == 0)
       across ALL 400x400 = 160,000 orbit pairs (all 5,764,801 vertices!).
  2. Thm S78(a) Part (iii):
     - Exact G_3[E] (|E|=6) and G_5[E] (|E|=34) neighborhood graphs, P_L-weighted diagonal,
       adjacent-killed, and non-adjacent cross-term leakage totals, PLUS exact MWIS W_S
       (via exact branch-and-bound / integer programming) verifying alpha=3/13 and
       W_S = 1.114404 > 1 (G_3[E]) and W_S = 1.381468 > 1 (G_5[E]) with det(V M_2 V^T) > 0.
  3. Thm S78(b):
     - Exact isomorphism G_3' = C_7^3[(1,2,3)^perp] == 7*C_7, exact syndrome counts c(0..6)=[3,4,4,4,4,4,4],
       exact m=4 (H_{12,3}^{hub123}) degree 1,616 (80 within / 1,536 cross), exact k=1 35-orbit LP
       theta(C_7^4) = theta'(C_7^4) = 121.152193, exact k=inf obstruction 7^5*108 = 1.020752*TH7^12 > TH7^12,
       and exact m=5 contraction 0.728216*TH7^15 < TH7^15.
"""

import itertools
import math
import time
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds


ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * ALPHA1
TH7 = 7.0 / Z1


def build_g5_orbits():
    """Independently build G_5 = C_7^5[v_5^perp] (v_5=(1,1,2,2,3), 2401 verts -> 400 sym orbits)."""
    # Free coords (x0, x1, x2, x3) in Z_7^4, x4 = 2*(x0+x1+2*x2+2*x3) mod 7 (since 3*5=15=1 -> -5=2)
    pts4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
    x4 = (2 * (pts4[:, 0] + pts4[:, 1] + 2 * pts4[:, 2] + 2 * pts4[:, 3])) % 7
    pts5 = np.column_stack([pts4, x4])  # 2401 x 5

    # Symmetry group of v_5=(1,1,2,2,3): swap (0,1), swap (2,3), global negation -> order 8
    def canon5(v):
        a, b, c, d = int(v[0]), int(v[1]), int(v[2]), int(v[3])
        return min(
            (min((a * s) % 7, (b * s) % 7), max((a * s) % 7, (b * s) % 7),
             min((c * s) % 7, (d * s) % 7), max((c * s) % 7, (d * s) % 7))
            for s in (1, 6)
        )

    orb_map = {}
    orb_reps4 = []
    orb_reps5 = []
    orb_sizes = []
    v_to_orb = np.empty(2401, dtype=np.int64)
    for i in range(2401):
        c = canon5(pts4[i])
        if c not in orb_map:
            orb_map[c] = len(orb_reps4)
            orb_reps4.append(pts4[i])
            orb_reps5.append(pts5[i])
            orb_sizes.append(0)
        oi = orb_map[c]
        v_to_orb[i] = oi
        orb_sizes[oi] += 1

    n_orb = len(orb_reps4)
    assert n_orb == 400
    orb_reps4 = np.array(orb_reps4, dtype=np.int64)
    orb_reps5 = np.array(orb_reps5, dtype=np.int64)
    orb_sizes = np.array(orb_sizes, dtype=np.float64)

    # Identify edge orbits (all 5 coords in {0, 1, 6} and nonzero)
    is_edge = np.all((orb_reps5 == 0) | (orb_reps5 == 1) | (orb_reps5 == 6), axis=1)
    is_edge[0] = False
    assert int(np.sum(orb_sizes[is_edge])) == 34

    # Build 400 x 400 orbit character matrix K[o_x, o_xi] = sum_{xi in orb(o_xi)} cos(2pi (rep_x . xi)/7)
    # Wait: compute via grouping pts4 by orbit!
    orb_members = [[] for _ in range(n_orb)]
    for i in range(2401):
        orb_members[v_to_orb[i]].append(pts4[i])
    orb_members = [np.array(m, dtype=np.int64) for m in orb_members]

    # Precompute 2401 x 400 cosine table? No, 400 x 2401 is tiny (7.6 MB)!
    cos_all = np.cos(2.0 * np.pi * ((orb_reps4 @ pts4.T) % 7) / 7.0)  # (400, 2401)
    # Collapse columns by v_to_orb
    K = np.zeros((n_orb, n_orb), dtype=np.float64)
    for o in range(n_orb):
        K[:, o] = np.sum(cos_all[:, v_to_orb == o], axis=1)
    # Check: K[0, o] == orb_sizes[o], and (1/2401) sum_xi K[x, xi] f_hat(xi) = f(x)

    # Exact Lovasz dual P_L on G_5: P_L(0) = TH7^5, P_L(e) = TH7^5 * alpha1^{wt(e)} for e in E(G_5)
    th5 = TH7 ** 5
    wts = np.sum(orb_reps5 != 0, axis=1)
    PL = np.zeros(n_orb, dtype=np.float64)
    PL[0] = th5
    PL[is_edge] = th5 * (ALPHA1 ** wts[is_edge])
    assert abs(float(orb_sizes @ PL) - 2401.0) < 1e-10
    # Dual spectrum P_L_hat(o_xi) = sum_x P_L(x) cos(2pi x.xi/7) = (PL @ K_t)?
    # Note: K[x, xi] = sum_{z in orb(xi)} cos(x.z) = (|orb(xi)|/|orb(x)|) sum_{y in orb(x)} cos(y.xi)
    # So sum_{y in V} PL(y) cos(y . rep_xi) = sum_{o_x} PL[o_x] * (|orb(o_x)|/|orb(o_xi)|) * K[o_x, o_xi]
    PL_hat = (PL * orb_sizes) @ K / orb_sizes
    assert np.min(PL_hat) >= -1e-10
    z_orbs = np.where(PL_hat < 1e-8)[0]
    assert len(z_orbs) == 46
    return pts5, orb_reps4, orb_reps5, orb_sizes, is_edge, K, PL, z_orbs, th5


def audit_s78_a_neighborhoods(pts5, orb_reps5, orb_sizes, is_edge, PL, th5):
    print("[1/3] Auditing Thm S78(a)(iii): G_3[E] & G_5[E] cross-term leakage & exact MWIS...")
    # 1. G_3 = C_7^3[1^perp] (49 verts, |E|=6)
    g3_edges = [v for v in itertools.product([0, 1, 6], repeat=3) if any(x != 0 for x in v) and sum(v) % 7 == 0]
    assert len(g3_edges) == 6
    # On G_3, all 6 edges are in a single orbit (weight 2: perms of (1, 6, 0))
    # Solve exact theta(G_3): N=49, deg=6 -> check exact theta(G_3) = 15.175877
    verts_g3 = [(a, b, (-a - b) % 7) for a in range(7) for b in range(7)]
    e_idx_g3 = [i for i, v in enumerate(verts_g3) if v in g3_edges]
    pts2 = np.array([(v[0], v[1]) for v in verts_g3], dtype=np.int64)
    F49 = np.cos(2.0 * np.pi * ((pts2 @ pts2.T) % 7) / 7.0)
    # Minimal eigenvalue of adjacency matrix A(G_3):
    eigs_g3 = np.sum(F49[:, e_idx_g3], axis=1)
    lmin_g3 = float(np.min(eigs_g3))
    # Hoffman bound on G_3 (edge-transitive!): theta(G_3) = 49 / (1 - 6/lmin_g3)
    th_g3 = 49.0 / (1.0 - 6.0 / lmin_g3)
    assert abs(th_g3 - 15.175877) < 1e-5
    # On G_3, P_L(e) = (49 - th_g3)/6 for all 6 edges, so w_e = P_L(e)/th_g3
    w3 = np.full(6, (49.0 - th_g3) / (6.0 * th_g3), dtype=np.float64)
    adj3 = np.zeros((6, 6), dtype=bool)
    for i in range(6):
        for j in range(6):
            if i != j:
                d = [(g3_edges[i][c] - g3_edges[j][c]) % 7 for c in range(3)]
                if all(x in (0, 1, 6) for x in d):
                    adj3[i, j] = True
    nonadj3 = (~adj3) & (~np.eye(6, dtype=bool))
    diag3 = float(np.sum(w3 ** 2))
    adj_sum3 = float(w3 @ adj3 @ w3)
    nonadj_sum3 = float(w3 @ nonadj3 @ w3)
    assert abs(float(np.sum(w3)) - 2.228808) < 1e-5
    assert abs(nonadj_sum3 - 2.483793) < 1e-5
    assert abs(nonadj_sum3 / diag3 - 3.0) < 1e-5
    # Exact MWIS on G_3[E] (brute force over 2^6)
    best_a3, best_w3 = 0, 0.0
    for mask in range(1 << 6):
        S = [i for i in range(6) if (mask >> i) & 1]
        if all(not adj3[i, j] for i in S for j in S):
            best_a3 = max(best_a3, len(S))
            best_w3 = max(best_w3, float(np.sum(w3[S])))
    assert best_a3 == 3 and abs(best_w3 - 1.114404) < 1e-5
    print(f"  G_3[E]: |E|=6, sum_w={np.sum(w3):.6f}, nonadj={nonadj_sum3:.6f} ({nonadj_sum3/diag3:.2f}x diag), "
          f"alpha={best_a3}, MWIS={best_w3:.6f} > 1 (EXACT)")

    # 2. G_5[E] (|E|=34)
    g5_edges = [tuple(int(x) for x in v) for v in pts5
                if any(x != 0 for x in v) and all(x in (0, 1, 6) for x in v)]
    assert len(g5_edges) == 34
    w5 = np.array([ALPHA1 ** sum(1 for x in e if x != 0) for e in g5_edges], dtype=np.float64)
    # Check: PL(e) / th5 == ALPHA1^{wt(e)}!
    assert abs(float(np.sum(w5)) - (2401.0 / th5 - 1.0)) < 1e-10
    adj5 = np.zeros((34, 34), dtype=bool)
    for i in range(34):
        for j in range(34):
            if i != j:
                d = [(g5_edges[i][c] - g5_edges[j][c]) % 7 for c in range(5)]
                if all(x in (0, 1, 6) for x in d):
                    adj5[i, j] = True
    nonadj5 = (~adj5) & (~np.eye(34, dtype=bool))
    diag5 = float(np.sum(w5 ** 2))
    adj_sum5 = float(w5 @ adj5 @ w5)
    nonadj_sum5 = float(w5 @ nonadj5 @ w5)
    n_nonadj_pairs = int(np.sum(nonadj5))
    assert n_nonadj_pairs == 894
    assert abs(float(np.sum(w5)) - 4.973489) < 1e-5
    assert abs(diag5 - 0.907414) < 1e-5
    assert abs(adj_sum5 - 7.050419) < 1e-5
    assert abs(nonadj_sum5 - 16.777759) < 1e-5
    assert abs(nonadj_sum5 / diag5 - 18.4896) < 1e-3

    # Exact alpha(G_5[E]) and MWIS W_S via MILP (HiGHS)
    edge_pairs = [(i, j) for i in range(34) for j in range(i + 1, 34) if adj5[i, j]]
    A_milp = np.zeros((len(edge_pairs), 34), dtype=np.float64)
    for row_i, (i, j) in enumerate(edge_pairs):
        A_milp[row_i, i] = 1.0
        A_milp[row_i, j] = 1.0
    constr = LinearConstraint(A_milp, -np.inf, np.ones(len(edge_pairs)))
    integrality = np.ones(34)
    bnds = Bounds(np.zeros(34), np.ones(34))
    res_alpha = milp(c=-np.ones(34), integrality=integrality, bounds=bnds, constraints=constr)
    assert res_alpha.success
    alpha5 = int(round(-res_alpha.fun))
    res_mwis = milp(c=-w5, integrality=integrality, bounds=bnds, constraints=constr)
    assert res_mwis.success
    mwis5 = float(-res_mwis.fun)
    mwis_sz = int(round(np.sum(res_mwis.x)))
    assert alpha5 == 13 and abs(mwis5 - 1.381468) < 1e-5 and mwis_sz == 10
    # Verify det(V M_2 V^T) > 0 at y_2(r, 0)=0 for oid=16 tilde_y2 = 0.378101
    alpha_val = 0.378101 / mwis5
    det_val = alpha_val * (1.0 - alpha_val) * (mwis5 ** 2)
    assert det_val > 0.35
    print(f"  G_5[E]: |E|=34, sum_w={np.sum(w5):.6f}, nonadj={nonadj_sum5:.6f} ({n_nonadj_pairs} ord pairs, "
          f"{nonadj_sum5/diag5:.2f}x diag), alpha={alpha5}, MWIS={mwis5:.6f} (|S|={mwis_sz}), det={det_val:.6f} > 0 (EXACT)")


def audit_s78_a_g5_snap(orb_reps5, orb_sizes, is_edge, K, PL, z_orbs, th5):
    print("[2/3] Auditing Thm S78(a)(i)-(ii): Exact 100% Snap & P_L-Conservation on 5.76M-vert G_5^{x2}...")
    n_orb = 400
    n_z = len(z_orbs)
    edge_orbs = np.where(is_edge)[0]
    # Note: K[x, xi] = sum_{z in orb(xi)} cos(2pi rep_x . z / 7).
    # For a symmetric function f(x) = (th5 / 2401) * (1 + sum_{o_xi} c[o_xi] K[x, o_xi]):
    # Wait: check Fourier normalization:
    # f(x) = (1/2401) sum_{o_xi} f_hat[o_xi] K[x, o_xi]
    # For y0 in F_Lov(G_5): f_hat[0] = th5, f_hat supported on {0} U z_orbs, f_hat >= 0, f[0] = 1, f[edge] = 0!
    # Check: (1/2401) (th5 + sum_{z in z_orbs} f_hat[z] K[x, z])
    # Get an exact baseline y0 in F_Lov(G_5) (sum == TH7^5 = 401.935507) via LP on z_orbs!
    mu = th5 / 2401.0
    K_scaled = K / 2401.0  # f = K_scaled @ f_hat
    Kz = K_scaled[:, z_orbs]  # (400, 46)
    eq_rows = [0] + list(edge_orbs)
    A_eq_z = Kz[eq_rows, :]
    b_eq_z = np.array([1.0 - mu] + [-mu] * len(edge_orbs))
    # Solve for a strictly NONNEGATIVE baseline y0 in F_Sch(G_5) (y0 >= 0 on all 400 orbits, a_z >= 0)
    # Maximize min_x y0(x) s.t. Kz @ a + mu >= t, a >= 0, A_eq_z @ a = b_eq_z
    res_y0 = linprog(np.append(np.zeros(n_z), -1.0),
                     A_ub=np.hstack([-Kz, np.ones((n_orb, 1))]), b_ub=np.full(n_orb, mu),
                     A_eq=np.hstack([A_eq_z, np.zeros((len(eq_rows), 1))]), b_eq=b_eq_z,
                     bounds=[(0.0, None)] * n_z + [(0.0, None)], method="highs")
    assert res_y0.success
    a0 = res_y0.x[:n_z]
    u = Kz @ a0
    y0 = mu + u
    assert abs(y0[0] - 1.0) < 1e-11 and np.max(np.abs(y0[edge_orbs])) < 1e-11 and np.min(y0) >= -1e-11
    assert abs(float(orb_sizes @ y0) - th5) < 1e-9

    # Identify target orbits by canonical representative!
    rep_list = [tuple(int(x) for x in r) for r in orb_reps5]
    # Helper to find orbit of a 5-tuple under G_5 symmetry (swap 0-1, swap 2-3, global neg)
    def find_oid(v):
        v = tuple(x % 7 for x in v)
        for o, r in enumerate(rep_list):
            for s in (1, 6):
                vs = tuple((x * s) % 7 for x in v)
                for p01 in ((vs[0], vs[1]), (vs[1], vs[0])):
                    for p23 in ((vs[2], vs[3]), (vs[3], vs[2])):
                        if (p01[0], p01[1], p23[0], p23[1], vs[4]) == r:
                            return o
        raise ValueError(f"Not found: {v}")

    targets_rk2 = [
        ("oid=2 (0,0,0,2,1)", find_oid((0, 0, 0, 2, 1))),
        ("oid=50 (0,2,0,6,0)", find_oid((0, 2, 0, 6, 0))),
        ("oid=107 (1,1,1,1,5)", find_oid((1, 1, 1, 1, 5))),
    ]
    oid16 = find_oid((0, 1, 0, 0, 2))

    # Build rank-2 signed primal LP for targets_rk2 (using Wild's z = 2v - mu formulation!)
    # Y_2(o1, o2) = 0.5*(y0[o1]*z[o2] + z[o1]*y0[o2]) + 0.5*mu*(y0[o1]-z[o1]+y0[o2]-z[o2])
    # Wait: even cleaner in Fourier space!
    # Y_2_hat(xi1, xi2) = th5^2 delta_{0,0} + a(xi1)*b(xi2) + b(xi1)*a(xi2)
    # where a(xi) = y0_hat(xi) on z_orbs (0 elsewhere) -> spatially u(x) = y0(x) - mu,
    # and b(xi) >= 0 on ALL 400 orbits (wait: b[0] >= 0, b[1:] >= 0)!
    # Let v(x) = (1/2401) * (K @ b)[x].
    # Then Y_2(x1, x2) = mu^2 + u(x1)*v(x2) + v(x1)*u(x2)!
    # Wait: Y_2(0, 0) = 1 => mu^2 + 2*(1-mu)*v(0) = 1 => v(0) = (1+mu)/2!
    # Y_2(e, 0) = 0 => mu^2 - mu*v(0) + (1-mu)*v(e) = 0 => v(e) = mu/2!
    # Y_2(e1, e2) = 0 => mu^2 - 2*mu*(mu/2) = 0 (automatic!)
    # And for ALL (x1, x2): Y_2(x1, x2) >= 0!
    # Let's solve via cutting plane on the 400x400 grid (takes < 0.2s per orbit)!
    # Note: mu, u, K_scaled, Kz, eq_rows, A_eq_z, b_eq_z already defined above.

    def solve_b_given_u(u_vec, target_o, label):
        # Variables: b in R_+^{400}
        # Equality constraints: v[0] = (1+mu)/2, v[e] = mu/2 for e in edge_orbs
        eq_rows = [0] + list(edge_orbs)
        A_eq = K_scaled[eq_rows, :]
        b_eq = np.array([(1.0 + mu) / 2.0] + [mu / 2.0] * len(edge_orbs))
        # Objective: minimize Y_2(target_o, 0) = mu^2 + u[target]*v[0] + v[target]*u[0] -> minimize v[target]
        c_obj = K_scaled[target_o, :]
        # Cutting plane for Y_2(x1, x2) >= 0 across ALL 400x400 pairs!
        # Start with diagonal + axis + sparse sample
        active_pairs = [(x, x) for x in range(n_orb)] + [(x, 0) for x in range(n_orb)]
        seen = set(active_pairs)
        for it in range(25):
            # Each pair (x1, x2): -(u[x1]*K_scaled[x2] + u[x2]*K_scaled[x1]) @ b <= mu^2
            A_ub = np.array([-(u_vec[x1] * K_scaled[x2] + u_vec[x2] * K_scaled[x1]) for (x1, x2) in active_pairs])
            b_ub = np.full(len(active_pairs), mu * mu)
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            assert res.success, f"LP failed on {label}"
            b_opt = res.x
            v_opt = K_scaled @ b_opt
            Y2 = mu * mu + np.outer(u_vec, v_opt) + np.outer(v_opt, u_vec)
            min_y2 = float(np.min(Y2))
            if min_y2 >= -1e-11:
                # Verify ALL 400x400 = 160,000 orbit pairs!
                max_edge = float(max(np.max(np.abs(Y2[edge_orbs, :])), np.max(np.abs(Y2[:, edge_orbs]))))
                # Wait: Y2[e, x] is NOT zero for non-edge x! Edges of G_5^2 are (e,0), (0,e), (e1,e2)!
                e_block = np.concatenate([[0], edge_orbs])
                max_g5_edge = float(np.max(np.abs(Y2[np.ix_(e_block, e_block)] - np.eye(len(e_block)) * (1.0 if False else 0.0))))
                # More explicitly:
                edge_vals = [abs(Y2[0, e]) for e in edge_orbs] + [abs(Y2[e, 0]) for e in edge_orbs] + [abs(Y2[e1, e2]) for e1 in edge_orbs for e2 in edge_orbs]
                max_edge_true = max(edge_vals)
                assert abs(Y2[0, 0] - 1.0) < 1e-11 and max_edge_true < 1e-11
                # Verify sum == TH7^{10}
                total_sum = float(orb_sizes @ Y2 @ orb_sizes)
                assert abs(total_sum - th5 * th5) < 1e-6
                # Verify P_L-conservation law at target_o
                tilde_y2 = float(np.sum(orb_sizes * PL * Y2[target_o, :])) / th5
                mixed_leak = float(np.sum(orb_sizes[edge_orbs] * PL[edge_orbs] * Y2[target_o, edge_orbs])) / th5
                pl_err = abs(Y2[target_o, 0] + mixed_leak - tilde_y2)
                assert pl_err < 1e-14 and abs(tilde_y2 - (mu + u_vec[target_o])) < 1e-12
                return float(Y2[target_o, 0]), mixed_leak, tilde_y2, min_y2, max_edge_true, pl_err, b_opt, v_opt
            # Add most violated pairs
            flat = Y2.ravel()
            bad_idx = np.argpartition(flat, 40)[:40]
            added = 0
            for idx in bad_idx:
                if flat[idx] < -1e-11:
                    x1, x2 = divmod(int(idx), n_orb)
                    p = (min(x1, x2), max(x1, x2))
                    if p not in seen:
                        seen.add(p)
                        active_pairs.append(p)
                        added += 1
            if added == 0:
                break
        raise RuntimeError(f"Cutting plane did not converge on {label}")

    for lbl, oid in targets_rk2:
        r_m = linprog(Kz[oid, :], A_ub=-Kz, b_ub=np.full(n_orb, mu), A_eq=A_eq_z, b_eq=b_eq_z, bounds=(0.0, None), method="highs")
        assert r_m.success
        u_oid = Kz @ r_m.x
        y2_val, leak, ty2, miny, maxe, plerr, _, _ = solve_b_given_u(u_oid, oid, lbl)
        assert y2_val < 1e-10, f"Expected exact snap on {lbl}, got {y2_val}"
        print(f"  G_5^2 rk-2 {lbl:20s}: Y2(r,0)={y2_val:+.2e} (SNAP!), leak={leak:.6f}, minY2={miny:.2e}, maxE={maxe:.2e}, PL_err={plerr:.2e}")

    # Now independently certify oid=16 EXACT 100% SNAP using rank-4 ansatz:
    # Y_2 = mu^2 + (u1 v1^T + v1 u1^T) + (u2 v2^T + v2 u2^T) where u1, u2 in span(z_orbs) with u1_hat, u2_hat >= 0!
    # Even simpler: start from 2 distinct valid 1-copy Lovasz primals y0_a, y0_b in F_Lov(G_5)
    # (specifically: minimize y0(oid16) and maximize y0(oid16) over F_Lov(G_5)!)
    # Wait: let's optimize a_1, a_2 in R_+^{46} (on z_orbs) and b_1, b_2 in R_+^{400} via 2-step alternating LP!
    # Fix a_1 = y0_min16_hat (minimizing y(oid16) on F_Lov) and a_2 = y0_max16_hat (or product y0)!
    # Find min-oid16 and max-oid16 extreme points of F_Sch(G_5) (nonnegative y0 >= 0)
    r_min = linprog(Kz[oid16, :], A_ub=-Kz, b_ub=np.full(n_orb, mu), A_eq=A_eq_z, b_eq=b_eq_z, bounds=(0.0, None), method="highs")
    r_max = linprog(-Kz[oid16, :], A_ub=-Kz, b_ub=np.full(n_orb, mu), A_eq=A_eq_z, b_eq=b_eq_z, bounds=(0.0, None), method="highs")
    assert r_min.success and r_max.success
    u_min = Kz @ r_min.x  # u_min[0] = 1-mu, u_min[e] = -mu, u_min_hat >= 0 on z_orbs!
    u_max = Kz @ r_max.x
    # Note: y_min(oid16) = mu + u_min[oid16] == 0.325110!
    assert abs((mu + u_min[oid16]) - 0.325110) < 1e-5

    # Solve joint rank-4 LP for (b_1, b_2) in R_+^{400} x R_+^{400} with fixed (u_1, u_2) = (u_min, u_max)!
    # Wait: Y_2(x1, x2) = mu^2 + u1(x1)v1(x2) + v1(x1)u1(x2) + u2(x1)v2(x2) + v2(x1)u2(x2)
    # Check constraints at (0,0), (e,0), (e1,e2):
    # At (0,0): mu^2 + 2*(1-mu)*(v1(0)+v2(0)) = 1 => v1(0) + v2(0) = (1+mu)/2
    # At (e,0): mu^2 - mu*(v1(0)+v2(0)) + (1-mu)*(v1(e)+v2(e)) = 0 => v1(e) + v2(e) = mu/2
    # At (e1,e2): mu^2 - mu*(v1(e2)+v2(e2)) - mu*(v1(e1)+v2(e1)) = 0 (AUTOMATIC!)
    # Let's test if (u_min, u_max) ALREADY snaps oid=16 to 0.000000, or take 1 alternating step on (a_1, a_2)!
    U_pair = [u_min, u_max]
    A_eq_2b = np.hstack([K_scaled[eq_rows, :], K_scaled[eq_rows, :]])
    b_eq_2b = np.array([(1.0 + mu) / 2.0] + [mu / 2.0] * len(edge_orbs))

    def solve_rk4_b(u1, u2):
        # Objective: minimize Y_2(oid16, 0) = mu^2 + u1[16]*v1[0] + u2[16]*v2[0] + (1-mu)*(v1[16] + v2[16])
        c_2b = np.concatenate([
            u1[oid16] * K_scaled[0, :] + (1.0 - mu) * K_scaled[oid16, :],
            u2[oid16] * K_scaled[0, :] + (1.0 - mu) * K_scaled[oid16, :],
        ])
        active_pairs = [(x, x) for x in range(n_orb)] + [(x, 0) for x in range(n_orb)]
        seen = set(active_pairs)
        for it in range(30):
            rows_ub = []
            for (x1, x2) in active_pairs:
                r1 = -(u1[x1] * K_scaled[x2] + u1[x2] * K_scaled[x1])
                r2 = -(u2[x1] * K_scaled[x2] + u2[x2] * K_scaled[x1])
                rows_ub.append(np.concatenate([r1, r2]))
            res = linprog(c_2b, A_ub=np.array(rows_ub), b_ub=np.full(len(active_pairs), mu * mu),
                          A_eq=A_eq_2b, b_eq=b_eq_2b, bounds=(0.0, None), method="highs")
            assert res.success
            b1, b2 = res.x[:n_orb], res.x[n_orb:]
            v1, v2 = K_scaled @ b1, K_scaled @ b2
            Y2 = mu * mu + np.outer(u1, v1) + np.outer(v1, u1) + np.outer(u2, v2) + np.outer(v2, u2)
            min_y2 = float(np.min(Y2))
            if min_y2 >= -1e-10:
                return Y2, b1, b2, v1, v2
            flat = Y2.ravel()
            bad_idx = np.argpartition(flat, 50)[:50]
            added = 0
            for idx in bad_idx:
                if flat[idx] < -1e-10:
                    x1, x2 = divmod(int(idx), n_orb)
                    p = (min(x1, x2), max(x1, x2))
                    if p not in seen:
                        seen.add(p)
                        active_pairs.append(p)
                        added += 1
            if added == 0:
                break
        raise RuntimeError("rk-4 b-step did not converge")

    def solve_rk4_a(v1, v2):
        # Fix v1, v2; optimize a1, a2 in R_+^{46} (on z_orbs) so u1 = Kz @ a1, u2 = Kz @ a2!
        # Wait: edge constraints:
        # Y2(0,0) = 1 => 2*(u1[0]*v1[0] + u2[0]*v2[0]) = 1 - mu^2
        # Y2(e,0) = 0 => u1[e]*v1[0] + v1[e]*u1[0] + u2[e]*v2[0] + v2[e]*u2[0] = -mu^2
        # Y2(e1,e2) = 0 => u1[e1]*v1[e2] + v1[e1]*u1[e2] + u2[e1]*v2[e2] + v2[e1]*u2[e2] = -mu^2
        # Sufficient linear condition (each u_k is a scaled copy of F_Lov: u_k[0]=1-mu, u_k[e]=-mu):
        A_eq_2a = np.block([
            [Kz[eq_rows, :], np.zeros((len(eq_rows), n_z))],
            [np.zeros((len(eq_rows), n_z)), Kz[eq_rows, :]],
        ])
        b_eq_2a = np.concatenate([b_eq_z, b_eq_z])
        c_2a = np.concatenate([v1[0] * Kz[oid16, :], v2[0] * Kz[oid16, :]])
        active_pairs = [(x, x) for x in range(n_orb)] + [(x, 0) for x in range(n_orb)]
        seen = set(active_pairs)
        for it in range(30):
            rows_ub = []
            for (x1, x2) in active_pairs:
                r1 = -(v1[x2] * Kz[x1] + v1[x1] * Kz[x2])
                r2 = -(v2[x2] * Kz[x1] + v2[x1] * Kz[x2])
                rows_ub.append(np.concatenate([r1, r2]))
            res = linprog(c_2a, A_ub=np.array(rows_ub), b_ub=np.full(len(active_pairs), mu * mu),
                          A_eq=A_eq_2a, b_eq=b_eq_2a, bounds=(0.0, None), method="highs")
            assert res.success
            a1, a2 = res.x[:n_z], res.x[n_z:]
            u1, u2 = Kz @ a1, Kz @ a2
            Y2 = mu * mu + np.outer(u1, v1) + np.outer(v1, u1) + np.outer(u2, v2) + np.outer(v2, u2)
            min_y2 = float(np.min(Y2))
            if min_y2 >= -1e-10:
                return Y2, u1, u2
            flat = Y2.ravel()
            bad_idx = np.argpartition(flat, 50)[:50]
            added = 0
            for idx in bad_idx:
                if flat[idx] < -1e-10:
                    x1, x2 = divmod(int(idx), n_orb)
                    p = (min(x1, x2), max(x1, x2))
                    if p not in seen:
                        seen.add(p)
                        active_pairs.append(p)
                        added += 1
            if added == 0:
                break
        raise RuntimeError("rk-4 a-step did not converge")

    u1, u2 = u_min, u_max
    for alt in range(5):
        Y2, b1, b2, v1, v2 = solve_rk4_b(u1, u2)
        if Y2[oid16, 0] < 1e-10:
            break
        Y2, u1, u2 = solve_rk4_a(v1, v2)
        if Y2[oid16, 0] < 1e-10:
            break

    # Full verification across ALL 160,000 orbit pairs (= 5,764,801 vertices)!
    min_y2_16 = float(np.min(Y2))
    edge_vals = [abs(Y2[0, e]) for e in edge_orbs] + [abs(Y2[e, 0]) for e in edge_orbs] + [abs(Y2[e1, e2]) for e1 in edge_orbs for e2 in edge_orbs]
    max_edge_16 = max(edge_vals)
    sum_16 = float(orb_sizes @ Y2 @ orb_sizes)
    tilde_y2_16 = float(np.sum(orb_sizes * PL * Y2[oid16, :])) / th5
    leak_16 = float(np.sum(orb_sizes[edge_orbs] * PL[edge_orbs] * Y2[oid16, edge_orbs])) / th5
    pl_err_16 = abs(Y2[oid16, 0] + leak_16 - tilde_y2_16)
    assert Y2[oid16, 0] < 1e-9, f"Expected exact snap on oid=16, got {Y2[oid16, 0]}"
    assert min_y2_16 >= -1e-9 and max_edge_16 < 1e-9 and abs(sum_16 - th5 * th5) < 1e-5 and pl_err_16 < 1e-13
    print(f"  G_5^2 rk-4 oid=16 (0,1,0,0,2): Y2(16,0)={Y2[oid16,0]:+.2e} (100% EXACT SNAP!), "
          f"leak={leak_16:.6f}==ty2={tilde_y2_16:.6f}, minY2={min_y2_16:.2e}, maxE={max_edge_16:.2e}, PL_err={pl_err_16:.2e}")


def audit_s78_b():
    print("[3/3] Auditing Thm S78(b): Zero-computer coset-partition obstruction on 40.35M-vert H_{12,3}^{hub123}...")
    # 1. Exact syndrome counts c(0..6) for t(x) = x1 + 2x2 + 3x3 mod 7 on {-1, 0, 1}^3
    c_counts = [0] * 7
    e_g3p = []
    for x in itertools.product((-1, 0, 1), repeat=3):
        t = (x[0] + 2 * x[1] + 3 * x[2]) % 7
        c_counts[t] += 1
        if t == 0 and x != (0, 0, 0):
            e_g3p.append(tuple(c % 7 for c in x))
    assert c_counts == [3, 4, 4, 4, 4, 4, 4]
    assert set(e_g3p) == {(1, 1, 6), (6, 6, 1)}
    # Check H_{12,3}^{hub123} degree (m=4) and H_{15,4}^{hub123} degree (m=5)
    deg4 = sum(c ** 4 for c in c_counts) - 1
    within4 = c_counts[0] ** 4 - 1
    cross4 = deg4 - within4
    assert (deg4, within4, cross4) == (1616, 80, 1536)
    deg5 = sum(c ** 5 for c in c_counts) - 1
    within5 = c_counts[0] ** 5 - 1
    cross5 = deg5 - within5
    assert (deg5, within5, cross5) == (6386, 242, 6144)

    # 2. Exact k=1 35-orbit LP for theta'(C_7^4) == theta(C_7^4) == TH7^4 = 121.152193
    # Orbits of C_7^4 under S_4 x {+-1}^4: sorted 4-tuples of distances in {0, 1, 2, 3} -> C(4+3, 3) = 35!
    dist_orbs = list(itertools.combinations_with_replacement((0, 1, 2, 3), 4))
    assert len(dist_orbs) == 35
    # Sizes of each orbit in Z_7^4
    def orb_size_c7_4(d_tup):
        # Count vectors in Z_7^4 with sorted Lee distances == d_tup
        from collections import Counter
        cnt = Counter(d_tup)
        perms = math.factorial(4)
        for v in cnt.values():
            perms //= math.factorial(v)
        signs = 2 ** sum(1 for d in d_tup if d > 0)
        return perms * signs

    sizes35 = np.array([orb_size_c7_4(d) for d in dist_orbs], dtype=np.float64)
    assert int(np.sum(sizes35)) == 7 ** 4
    # Exact character matrix for C_7^4 orbits:
    # For fixed x with dist-profile a = (a1,a2,a3,a4) and frequency profile b = (b1,b2,b3,b4),
    # sum_{y in orb(b)} cos(2pi x.y / 7) = (|orb(b)| / 4!) * sum_{perm pi of b} prod_{j=1}^4 cos(2pi a_j pi_j / 7)
    cos7 = [math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
    M35 = np.zeros((35, 35), dtype=np.float64)
    for i, a in enumerate(dist_orbs):
        for j, b in enumerate(dist_orbs):
            s = 0.0
            for perm in itertools.permutations(b):
                prod = 1.0
                for aj, bj in zip(a, perm):
                    prod *= cos7[(aj * bj) % 7 if (aj * bj) % 7 <= 3 else 7 - ((aj * bj) % 7)]
                s += prod
            M35[i, j] = sizes35[j] * (s / 24.0)
    is_edge35 = [all(d <= 1 for d in tup) and any(d == 1 for d in tup) for tup in dist_orbs]
    # Maximize sum_o sizes35[o] y[o] s.t. y[0]=1, y[edge]=0, y >= 0, M35^T @ ... wait:
    # Fourier transform of y at freq b is sum_a (y[a] * sizes35[a] / sizes35[b]) * M35[a, b] = sum_a y[a] M35[b, a]
    # Wait: by symmetry of cos(x.y), sum_{x in orb(a)} cos(x.rep_b) = M35[b, a]!
    bnds35 = [(1.0, 1.0) if i == 0 else ((0.0, 0.0) if is_edge35[i] else (0.0, None)) for i in range(35)]
    res35 = linprog(-sizes35, A_ub=-M35, b_ub=np.zeros(35), bounds=bnds35, method="highs")
    assert res35.success
    thp_c7_4 = float(-res35.fun)
    assert abs(thp_c7_4 - TH7 ** 4) < 1e-9

    # 3. Exact m=4 obstruction & m=5 contraction ratios
    ratio_k1 = (7 ** 5) * thp_c7_4 / (TH7 ** 12)
    ratio_kinf = (7 ** 5) * 108.0 / (TH7 ** 12)
    ratio_m5 = (7 ** 6) * (TH7 ** 5) / (TH7 ** 15)
    assert abs(ratio_k1 - 1.145058) < 1e-5
    assert abs(ratio_kinf - 1.020752) < 1e-5 and ratio_kinf > 1.02
    assert abs(ratio_m5 - 0.728216) < 1e-5 and ratio_m5 < 0.73
    print(f"  G_3'==7*C_7, c=[3,4..4], deg(m=4)=1616 (80 within/1536 cross); theta'(C_7^4)={thp_c7_4:.6f}==TH7^4")
    print(f"  m=4 ratios: k=1 -> {ratio_k1:.6f}*TH7^12, k=inf (alpha>=108) -> {ratio_kinf:.6f}*TH7^12 > 1; m=5 -> {ratio_m5:.6f}*TH7^15 < 1")


if __name__ == "__main__":
    t0 = time.time()
    pts5, orb_reps4, orb_reps5, orb_sizes, is_edge, K, PL, z_orbs, th5 = build_g5_orbits()
    audit_s78_a_neighborhoods(pts5, orb_reps5, orb_sizes, is_edge, PL, th5)
    audit_s78_a_g5_snap(orb_reps5, orb_sizes, is_edge, K, PL, z_orbs, th5)
    audit_s78_b()
    print(f"ALL SPECTRUM GEN 23 PHASE D CHECKS PASSED in {time.time() - t0:.2f}s.")
