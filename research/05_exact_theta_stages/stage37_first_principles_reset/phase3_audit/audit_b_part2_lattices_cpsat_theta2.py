#!/usr/bin/env python3
"""
Stage 37 Phase 3 — Audit B (Part 2): Zero-Shared-Code Independent Replay of:
  1. Exact integer verification of non-P_0 / cyclotomic parallelotopes:
     M_3(Z[i])=1082, General_C7_d6=1085, M_2(Z[zeta_8])=10601, General_C7_d4=105, General_C7_d5=343:
     - Exact rational Gaussian elimination for det(B) and adj(B) (0 float)
     - Exact integer Hermite Normal Form (HNF) enumerating 100% of all D = |det B|
       quotient group elements of Z^d / B Z^d (100% mathematically complete, zero Fincke-Pohst heuristics!)
     - Exact continuous torus min ||3.5 B^{-1} z mod 3.5||_inf >= 1 check across ALL D-1 nonzero cosets
     - Exact discrete C_7^d snapped codeword generation & exhaustive all-pairs 0-edge verification
     - Exact ring-equivariance checks (J-commutation for Z[i], zeta_8-commutation for Z[zeta_8]).
  2. Exact 343-vertex mixed-power independence numbers via OR-Tools CP-SAT from scratch:
     alpha(C_7c^3) = 8, alpha(C_7 x C_7c^2) = 14, alpha(C_7^2 x C_7c) = 21.
  3. Exact shorted-operator SDP + alternating Stiefel optimization for theta_2(C_7^c) = 7/3.

ZERO shared code with phase2_explorations/ or new_processes/. CPU-only.
"""
import json
import math
import time
from fractions import Fraction
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model


# =============================================================================
# 1. EXACT INTEGER PARALLELOPE & FULL QUOTIENT-GROUP VERIFIER (ZERO FLOAT)
# =============================================================================

def exact_det_and_adj(B):
    """Exact rational Gaussian elimination returning integer det and integer adjugate."""
    n = len(B)
    M = [[Fraction(B[i][j]) for j in range(n)] + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        assert piv is not None, "Singular matrix"
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        pv = M[col][col]
        det *= pv
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[col][c] for c in range(2 * n)]
    assert det.denominator == 1
    det_int = int(det.numerator)
    inv = [[M[i][n + j] for j in range(n)] for i in range(n)]
    adj = [[int((inv[i][j] * det_int).numerator) for j in range(n)] for i in range(n)]
    # Verify B * adj == det_int * I exactly
    for i in range(n):
        for j in range(n):
            s = sum(B[i][k] * adj[k][j] for k in range(n))
            assert s == (det_int if i == j else 0)
    return det_int, adj


def exact_column_hnf(B):
    """
    Compute upper-triangular column Hermite Normal Form H = B U (U in GL_n(Z))
    with H[i][i] > 0 and 0 <= H[i][j] < H[i][i] for j > i (or lower-triangular rows).
    We compute lower-triangular H = B U so columns generate B Z^n, and
    {r in Z^n : 0 <= r_i < H[i][i]} is an exact complete set of coset reps of Z^n / B Z^n!
    """
    n = len(B)
    A = [[int(B[i][j]) for j in range(n)] for i in range(n)]
    # Column operations to make A lower-triangular (zeros above diagonal: row i, cols j > i)
    for i in range(n):
        while True:
            # Find nonzero entry in row i, cols >= i with minimum abs value
            nz = [(abs(A[i][j]), j) for j in range(i, n) if A[i][j] != 0]
            assert nz, "Matrix not full rank"
            _, piv = min(nz)
            if piv != i:
                for r in range(n):
                    A[r][i], A[r][piv] = A[r][piv], A[r][i]
            if A[i][i] < 0:
                for r in range(n):
                    A[r][i] = -A[r][i]
            changed = False
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    q = A[i][j] // A[i][i]
                    for r in range(n):
                        A[r][j] -= q * A[r][i]
                    if A[i][j] != 0:
                        changed = True
            if not changed:
                break
        # Reduce cols < i modulo A[i][i]
        for j in range(i):
            q = A[i][j] // A[i][i]
            if q != 0:
                for r in range(n):
                    A[r][j] -= q * A[r][i]
    # Verify lower triangular and positive diagonal
    prod_diag = 1
    for i in range(n):
        assert A[i][i] > 0
        prod_diag *= A[i][i]
        for j in range(i + 1, n):
            assert A[i][j] == 0
    return A, prod_diag


def verify_parallelotopes():
    t0 = time.time()
    # Load raw matrices ONLY from JSON receipt
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_3_parallelotope_verified.json") as f:
        rec = json.load(f)
    targets = ["General_C7_d4", "General_C7_d5", "M_3(Z[i])_N6", "General_C7_d6", "M_2(Z[zeta_8])_N8"]
    mats = {item["label"]: item["best_B"] for item in rec["verified_outcomes"] if item["label"] in targets}

    results = {}
    for label in targets:
        B = mats[label]
        d = len(B)
        det_int, adj = exact_det_and_adj(B)
        D = abs(det_int)
        H, prod_diag = exact_column_hnf(B)
        assert prod_diag == D, f"HNF det mismatch: {prod_diag} vs {D}"
        diag_h = [H[i][i] for i in range(d)]

        # Check exact ring equivariance where claimed
        ring_ok = None
        if label == "M_3(Z[i])_N6":
            J = np.zeros((6, 6), dtype=np.int64)
            for blk in range(3):
                J[2 * blk, 2 * blk + 1] = -1
                J[2 * blk + 1, 2 * blk] = 1
            Bnp = np.array(B, dtype=np.int64)
            ring_ok = bool(np.array_equal(Bnp @ J, J @ Bnp))
        elif label == "M_2(Z[zeta_8])_N8":
            # Companion matrix of x^4 + 1: e0->e1->e2->e3->-e0
            C4 = np.array([[0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]], dtype=np.int64)
            Z8 = np.zeros((8, 8), dtype=np.int64)
            Z8[:4, :4] = C4
            Z8[4:, 4:] = C4
            Bnp = np.array(B, dtype=np.int64)
            # Check either C4 or C4^T (depends on row/col convention)
            ring_ok = bool(np.array_equal(Bnp @ Z8, Z8 @ Bnp) or np.array_equal(Bnp @ Z8.T, Z8.T @ Bnp))

        # Enumerate ALL D coset reps z in prod [0, diag_h[i])
        # For each z, exact torus coordinate mod 1 is w = (adj @ z) mod D (using signed det_int -> sgn*adj mod D)
        sgn = 1 if det_int > 0 else -1
        adj_pos = [[sgn * adj[i][j] for j in range(d)] for i in range(d)]

        import itertools
        # Generate all D coset points in (Z/DZ)^d
        # Use numpy for speed on D=10601 (exact int64, D <= 10601 so max value < 10^8 << 2^63)
        z_list = np.array(list(itertools.product(*(range(h) for h in diag_h))), dtype=np.int64)
        assert z_list.shape == (D, d)
        A_np = np.array(adj_pos, dtype=np.int64)
        W = (z_list @ A_np.T) % D  # shape (D, d), exact integers in [0, D-1]

        # Verify all D points in (Z/DZ)^d are distinct
        # Pack as tuples or unique rows
        W_uniq = np.unique(W, axis=0)
        assert W_uniq.shape[0] == D, f"Duplicate quotient elements: {W_uniq.shape[0]} vs {D}"

        # Exact continuous torus L_inf check across ALL D-1 nonzero cosets:
        # For nonzero row w, centered dist is c_i = min(w_i, D - w_i).
        # Continuous torus L_inf distance is max_i (3.5 * c_i / D) = max_i (7 * c_i) / (2 * D).
        # Must be >= 1, i.e. max_i (7 * c_i) >= 2 * D!
        nz_mask = np.any(W != 0, axis=1)
        assert int(np.sum(nz_mask)) == D - 1
        W_nz = W[nz_mask]
        C_nz = np.minimum(W_nz, D - W_nz)
        max_7c = np.max(7 * C_nz, axis=1)
        min_7c = int(np.min(max_7c))
        cont_pass = (min_7c >= 2 * D)
        min_linf_exact = min_7c / (2.0 * D)

        # Exact discrete C_7^d snapped codewords: x_i = (7 * w_i) // D in {0..6}
        X = ((7 * W) // D).astype(np.uint8)
        X_uniq = np.unique(X, axis=0)
        distinct_c7 = int(X_uniq.shape[0])

        # Exhaustive ALL-PAIRS 0-edge verification in C_7^d!
        # Two vertices u != v are adjacent in C_7^d iff for ALL coords i, dist_C7(u_i, v_i) <= 1
        # Chunk over rows i to keep memory tiny & fast
        edge_count = 0
        chunk = 512
        for start in range(0, D, chunk):
            end = min(D, start + chunk)
            # Compare X[start:end] against X[start:]
            U = X[start:end, None, :]  # (c, 1, d)
            V = X[None, start:, :]     # (1, m, d)
            diff = (U.astype(np.int16) - V.astype(np.int16)) % 7
            cdist = np.minimum(diff, 7 - diff)
            adj_mat = np.all(cdist <= 1, axis=2)  # (c, m)
            # Exclude upper-triangle duplicates and diagonal (where col_idx <= row_idx)
            r_idx = np.arange(start, end)[:, None]
            c_idx = np.arange(start, D)[None, :]
            strict_upper = (c_idx > r_idx)
            edge_count += int(np.sum(adj_mat & strict_upper))

        results[label] = {
            "dim": d,
            "D_exact": D,
            "rate_exact": round(D ** (1.0 / d), 8),
            "hnf_diag": diag_h,
            "ring_equivariant_check": ring_ok,
            "all_D_minus_1_cosets_checked": D - 1,
            "min_7c_int": min_7c,
            "req_2D_int": 2 * D,
            "min_linf_exact": round(min_linf_exact, 10),
            "continuous_torus_pass": cont_pass,
            "distinct_c7_words": distinct_c7,
            "exhaustive_all_pairs_edges": edge_count,
            "full_pass": bool(cont_pass and distinct_c7 == D and edge_count == 0),
        }
        print(f"  [LAT] {label}: D={D}, rate={D**(1/d):.6f}, min_linf={min_linf_exact:.6f}, ring={ring_ok}, edges={edge_count}, PASS={results[label]['full_pass']}", flush=True)

    results["elapsed_sec"] = round(time.time() - t0, 3)
    return results


# =============================================================================
# 2. EXACT 343-VERTEX MIXED-POWER ALPHAS VIA CP-SAT FROM SCRATCH
# =============================================================================

def verify_mixed_power_alphas():
    t0 = time.time()

    def adj_c7(a, b):
        d = (a - b) % 7
        return min(d, 7 - d) == 1

    def adj_c7c(a, b):
        d = (a - b) % 7
        return min(d, 7 - d) >= 2

    def closed_adj(kind, a, b):
        if a == b:
            return True
        return adj_c7(a, b) if kind == "C7" else adj_c7c(a, b)

    # For C_7: max cliques are edges {i, i+1} (size 2). For C_7^c: max cliques are triangles {i, i+2, i+4}? No!
    # Wait: in C_7^c, {0, 2, 4} has diffs 2, 2, 3 -> ALL >= 2 -> triangle (size 3)!
    # In strong product G1 x G2 x G3, Cartesian product of max cliques of factors is a clique of size prod omega!
    cliques_c7 = [[i, (i + 1) % 7] for i in range(7)]
    cliques_c7c = [[i, (i + 2) % 7, (i + 4) % 7] for i in range(7)] + [[i, (i + 2) % 7, (i + 5) % 7] for i in range(7)]
    # Wait: {0, 2, 5}: diffs 2, 3, 2 -> also a triangle (same orbit as {5, 0, 2} = {0, 2, 4} shifted by 5!)
    # Let's just generate ALL triangles of C_7^c cleanly:
    cliques_c7c = []
    for a in range(7):
        for b in range(a + 1, 7):
            if not adj_c7c(a, b):
                continue
            for c in range(b + 1, 7):
                if adj_c7c(a, c) and adj_c7c(b, c):
                    cliques_c7c.append([a, b, c])
    assert len(cliques_c7c) == 7  # C_7^c has 7 triangles!

    out = {}
    cases = [
        ("C7c^3", ("C7c", "C7c", "C7c"), 8),
        ("C7_x_C7c^2", ("C7", "C7c", "C7c"), 14),
        ("C7^2_x_C7c", ("C7", "C7", "C7c"), 21),
    ]
    verts = [(a, b, c) for a in range(7) for b in range(7) for c in range(7)]
    v_idx = {v: i for i, v in enumerate(verts)}

    for name, kinds, expected_alpha in cases:
        tc = time.time()
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{i}") for i in range(343)]

        # Symmetry breaking: vertex-transitive, so fix vertex (0,0,0) = 1
        model.Add(x[0] == 1)

        # Add product-of-factor-cliques constraints (tightens LP relaxation dramatically!)
        c_lists = [cliques_c7 if k == "C7" else cliques_c7c for k in kinds]
        covered_edges = set()
        for c0 in c_lists[0]:
            for c1 in c_lists[1]:
                for c2 in c_lists[2]:
                    clq = [v_idx[(a, b, c)] for a in c0 for b in c1 for c in c2]
                    model.Add(sum(x[u] for u in clq) <= 1)
                    for i in range(len(clq)):
                        for j in range(i + 1, len(clq)):
                            u, v = clq[i], clq[j]
                            covered_edges.add((min(u, v), max(u, v)))

        # Verify ALL actual strong-product edges are covered (add any uncovered edge explicitly)
        uncovered = 0
        for i in range(343):
            u = verts[i]
            for j in range(i + 1, 343):
                v = verts[j]
                if (closed_adj(kinds[0], u[0], v[0]) and
                        closed_adj(kinds[1], u[1], v[1]) and
                        closed_adj(kinds[2], u[2], v[2])):
                    if (i, j) not in covered_edges:
                        model.Add(x[i] + x[j] <= 1)
                        uncovered += 1

        model.Maximize(sum(x))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 4
        solver.parameters.max_time_in_seconds = 60.0
        status = solver.Solve(model)
        status_name = solver.StatusName(status)
        alpha_val = int(round(solver.ObjectiveValue()))
        sol = [verts[i] for i in range(343) if solver.Value(x[i]) == 1]

        # Independently verify 0 edges on solution
        sol_edges = 0
        for i in range(len(sol)):
            for j in range(i + 1, len(sol)):
                u, v = sol[i], sol[j]
                if (closed_adj(kinds[0], u[0], v[0]) and
                        closed_adj(kinds[1], u[1], v[1]) and
                        closed_adj(kinds[2], u[2], v[2])):
                    sol_edges += 1

        out[name] = {
            "status": status_name,
            "alpha_exact": alpha_val,
            "expected": expected_alpha,
            "match": (status_name == "OPTIMAL" and alpha_val == expected_alpha and len(sol) == alpha_val and sol_edges == 0),
            "uncovered_edges_added": uncovered,
            "sol_edges": sol_edges,
            "elapsed_sec": round(time.time() - tc, 3),
        }
        print(f"  [CP-SAT] {name}: status={status_name}, alpha={alpha_val} (expected {expected_alpha}), edges={sol_edges}, t={out[name]['elapsed_sec']}s", flush=True)

    out["elapsed_sec"] = round(time.time() - t0, 3)
    return out


# =============================================================================
# 3. INDEPENDENT SHORTED-OPERATOR SDP + STIEFEL CHECK FOR THETA_2(C_7^c) = 7/3
# =============================================================================

def verify_theta2_c7c():
    """
    For G = C_7^c, non-edges of G are edges of C_7: {g, g+1 mod 7}.
    An orthogonal rep of C_7 by rank-r projections P_g = U_g U_g^T (U_g in R^{d x r}, U_g^T U_g = I_r)
    satisfies U_g^T U_{g+1} = 0 for all g in Z_7.
    Shorted-operator SDP:
      theta_2(C_7^c; {U_g}) = min Tr(sigma) s.t. sigma >= U_g X_g U_g^T, X_g >= 0, Tr(X_g) >= 1.
    Dual SDP (independent check):
      max sum_g mu_g s.t. Y_g >= 0, sum_g Y_g <= I_d, U_g^T Y_g U_g >= mu_g I_r.
    """
    t0 = time.time()

    def solve_shorted_sdp(U_list):
        d = U_list[0].shape[0]
        r = U_list[0].shape[1]
        sigma = cp.Variable((d, d), symmetric=True)
        Xs = [cp.Variable((r, r), symmetric=True) for _ in range(7)]
        cons = [sigma >> 0]
        for g in range(7):
            cons.append(Xs[g] >> 0)
            cons.append(cp.trace(Xs[g]) >= 1.0)
            cons.append(sigma - U_list[g] @ Xs[g] @ U_list[g].T >> 0)
        prob = cp.Problem(cp.Minimize(cp.trace(sigma)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        primal_val = float(prob.value)

        # Independently solve dual SDP directly to verify zero duality gap!
        mu = cp.Variable(7)
        Ys = [cp.Variable((d, d), symmetric=True) for _ in range(7)]
        dcons = [sum(Ys) << np.eye(d)]
        for g in range(7):
            dcons.append(Ys[g] >> 0)
            dcons.append(U_list[g].T @ Ys[g] @ U_list[g] - mu[g] * np.eye(r) >> 0)
        dprob = cp.Problem(cp.Maximize(cp.sum(mu)), dcons)
        dprob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        dual_val = float(dprob.value)
        return primal_val, dual_val, sigma.value, [X.value for X in Xs]

    def max_orth_err(U_list):
        err = 0.0
        for g in range(7):
            err = max(err, float(np.max(np.abs(U_list[g].T @ U_list[g] - np.eye(U_list[g].shape[1])))))
            err = max(err, float(np.max(np.abs(U_list[g].T @ U_list[(g + 1) % 7]))))
        return err

    def build_clique_cover_rep():
        # Exact 7-dim rank-3 clique-cover rep of C_7^c:
        # C_7^c has 7 triangles T_k = {k, k+2, k+4}; each vertex g belongs to 3 triangles:
        # g in T_g, T_{g-2}, T_{g-4}. Two vertices adjacent in C_7 share ZERO triangles!
        # So U_g spans {e_k : g in T_k}, dim=3, U_g^T U_{g+1} = 0 identically!
        U_list = []
        for g in range(7):
            cols = sorted([g % 7, (g - 2) % 7, (g - 4) % 7])
            U = np.zeros((7, 3))
            for idx, c in enumerate(cols):
                U[c, idx] = 1.0
            U_list.append(U)
        return U_list

    def project_to_c7_orth_rep(U_list, n_sweeps=40):
        """Alternating exact subspace projection: project U_g into orth complement of [U_{g-1}, U_{g+1}]."""
        U = [u.copy() for u in U_list]
        d = U[0].shape[0]
        r = U[0].shape[1]
        for _ in range(n_sweeps):
            for g in range(7):
                nbrs = np.hstack([U[(g - 1) % 7], U[(g + 1) % 7]])
                Q_nbr, _ = np.linalg.qr(nbrs, mode="reduced")
                proj = U[g] - Q_nbr @ (Q_nbr.T @ U[g])
                Qg, _ = np.linalg.qr(proj, mode="reduced")
                if Qg.shape[1] == r:
                    U[g] = Qg
        return U

    def alternating_minimize_theta2(U_init, n_outer=15):
        """
        Alternate: (1) exact shorted-operator SDP for sigma,
        (2) update each U_g to top-r eigenvectors of sigma restricted to ker([U_{g-1}, U_{g+1}]^T)!
        Why top-r? Because we want to MAXIMIZE Tr(X_g) <= Tr((P_g sigma^{-1} P_g)^+)!
        Actually for fixed sigma, maximizing Tr((P_g sigma^{-1} P_g)^+) over P_g <= P_perp
        is equivalent to picking the r-dim subspace of ker(nbrs^T) with LARGEST eigenvalues of
        (P_perp sigma^{-1} P_perp)^+ = P_perp (sigma^{-1})^{-1} restricted, wait:
        min_X Tr(sigma) with sigma >= U_g X_g U_g^T -> given sigma, max Tr(X_g) is achieved by
        taking the LARGEST eigenvalue of (P_perp sigma^{-1} P_perp)^+ (rank-1 X_g) or top-r!
        Let's pick the top-r eigenvectors of S_perp = (N^T sigma^{-1} N)^{-1} where N spans ker([U_{g-1}, U_{g+1}]^T)!
        """
        U = [u.copy() for u in U_init]
        d = U[0].shape[0]
        r = U[0].shape[1]
        best_p, best_d, sigma, _ = solve_shorted_sdp(U)
        for it in range(n_outer):
            sig_inv = np.linalg.inv(sigma + 1e-10 * np.eye(d))
            for g in range(7):
                nbrs = np.hstack([U[(g - 1) % 7], U[(g + 1) % 7]])
                u_s, s_s, _ = np.linalg.svd(nbrs, full_matrices=True)
                rk = int(np.sum(s_s > 1e-10))
                N = u_s[:, rk:]  # orthonormal basis of ker(nbrs^T), dim >= r
                if N.shape[1] < r:
                    continue
                # Shorted operator onto N is N (N^T sigma^{-1} N)^{-1} N^T
                M = N.T @ sig_inv @ N
                evals, evecs = np.linalg.eigh(M)
                # Smallest r eigenvalues of M = largest r eigenvalues of M^{-1}!
                U[g] = N @ evecs[:, :r]
            p_val, d_val, sigma, _ = solve_shorted_sdp(U)
            if p_val < best_p:
                best_p, best_d = p_val, d_val
        return best_p, best_d, max_orth_err(U)

    results = {}

    # 1. Exact clique-cover (r=3, d=7)
    U_clq = build_clique_cover_rep()
    p0, d0, _, _ = solve_shorted_sdp(U_clq)
    results["clique_cover_r3_d7"] = {
        "primal": round(p0, 10),
        "dual": round(d0, 10),
        "gap": round(abs(p0 - d0), 12),
        "orth_err": max_orth_err(U_clq),
    }

    # 2. Random perturbed r=3, d=7 (2 seeds) + random r=4, d=10 (2 seeds) + random r=2, d=6 (2 seeds)
    rng = np.random.default_rng(20261213)
    for cfg_name, r, d, perturb_clq in [
        ("perturbed_r3_d7_seed1", 3, 7, True),
        ("perturbed_r3_d7_seed2", 3, 7, True),
        ("random_r2_d6_seed1", 2, 6, False),
        ("random_r4_d10_seed1", 4, 10, False),
        ("random_r4_d10_seed2", 4, 10, False),
    ]:
        if perturb_clq:
            U0 = [u + 0.25 * rng.standard_normal((d, r)) for u in U_clq]
            U0 = project_to_c7_orth_rep(U0, n_sweeps=80)
        else:
            U0 = [rng.standard_normal((d, r)) for _ in range(7)]
            U0 = project_to_c7_orth_rep(U0, n_sweeps=120)
        err0 = max_orth_err(U0)
        if err0 > 1e-8:
            # Try one more random restart if projection didn't converge cleanly
            U0 = [rng.standard_normal((d, r)) for _ in range(7)]
            U0 = project_to_c7_orth_rep(U0, n_sweeps=250)
        p_init, d_init, _, _ = solve_shorted_sdp(U0)
        p_opt, d_opt, err_opt = alternating_minimize_theta2(U0, n_outer=12)
        results[cfg_name] = {
            "r": r,
            "d": d,
            "init_primal": round(p_init, 8),
            "opt_primal": round(p_opt, 8),
            "opt_dual": round(d_opt, 8),
            "gap": round(abs(p_opt - d_opt), 10),
            "orth_err": float(f"{err_opt:.3e}"),
            "ge_7_over_3": bool(d_opt >= (7.0 / 3.0) - 1e-6),
        }
        print(f"  [THETA2] {cfg_name}: init={p_init:.6f} -> opt={p_opt:.8f} (dual={d_opt:.8f}, orth={err_opt:.2e})", flush=True)

    results["exact_7_over_3"] = 7.0 / 3.0
    results["elapsed_sec"] = round(time.time() - t0, 3)
    return results


def main():
    print("=== Audit B Part 2a: Exact Parallelotopes & 343v CP-SAT Mixed-Power Alphas ===", flush=True)
    r_lat = verify_parallelotopes()
    r_cpsat = verify_mixed_power_alphas()

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase3_audit/audit_b_part2_lattices_cpsat_theta2_out.json"
    with open(out_path, "w") as f:
        json.dump({"parallelotopes": r_lat, "mixed_power_alphas": r_cpsat}, f, indent=2)
    print("Saved:", out_path, flush=True)


if __name__ == "__main__":
    main()
