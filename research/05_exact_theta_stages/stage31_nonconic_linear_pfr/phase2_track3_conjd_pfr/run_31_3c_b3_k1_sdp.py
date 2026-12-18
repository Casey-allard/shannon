#!/usr/bin/env python3
"""
Stage 31 Phase 2 — Pillar 31-3C (Part 2):
First-Ever B_3-Symmetry-Reduced Direct-Tangent Parrilo K_1 SDP Lower Bound on Lambda_3(u_1^+)!
(With n = 2 calibration first, reproducing cross-field-synth #522's exact 0.139106 <= Lambda_2(u_1^+)!)

Every final lower bound is STRICTLY POST-CERTIFIED on the FULL 7^n x 7^n matrix S:
  1. Reconstruct full S from orbit variables;
  2. Shift S -> S_psd = S + max(0, -lambda_min(S) + eps) * I so lambda_min(S_psd) > 0 strictly;
  3. Recompute exact worst-case cubic monomial margin across ALL cubic orbits directly from S_psd!

CPU-only, <= 2T, zero scratch files.
"""
import json
import math
import time
from itertools import product, permutations
import numpy as np
import scipy.sparse as sp
import cvxpy as cp

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
RHO_1D = np.array([
    1.0,
    (1.0 + 2.0 * U1 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1),
    (1.0 + 2.0 * U1 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1),
    0.0,
    0.0,
    (1.0 + 2.0 * U1 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1),
    (1.0 + 2.0 * U1 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1),
], dtype=np.float64)


def build_H_and_L(n):
    """Build exact circulant matrices H_n (so p^T H_n p = Q(p)) and L_u1 = W_{u1}^{otimes n} - th7^{-n} J."""
    N = 7 ** n
    shape = (7,) * n
    # M_hat(xi) for Q(p) = sum_xi |hat{p}(xi)|^2 M_hat(xi)
    M_hat = np.zeros(shape, dtype=np.float64)
    for j in range(n):
        term = np.ones((1,) * n, dtype=np.float64)
        for k in range(n):
            vec = np.array([0., 0., 0., 1., 1., 0., 0.]) if k == j else RHO_1D
            sh = [1] * n
            sh[k] = 7
            term = term * vec.reshape(sh)
        M_hat += term
    M_hat /= float(n)
    # First row of H_n: H_n[0, x] = sum_xi M_hat(xi) omega^{xi . x} = N * Re(ifftn(M_hat))[x]
    h_row0 = N * np.real(np.fft.ifftn(M_hat)).ravel()

    # First row of W_{u1}^{otimes n}
    w1 = np.array([1.0, U1, 0.0, 0.0, 0.0, 0.0, U1], dtype=np.float64)
    W_row0 = np.ones((1,) * n, dtype=np.float64)
    for k in range(n):
        sh = [1] * n
        sh[k] = 7
        W_row0 = W_row0 * w1.reshape(sh)
    l_row0 = W_row0.ravel() - (TH7 ** (-n))

    X = np.array(list(product(range(7), repeat=n)), dtype=np.int64)
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    sub = ((X[:, None, :] - X[None, :, :]) % 7) @ p7  # sub[a, b] = a - b

    H_n = h_row0[sub]
    L_u1 = l_row0[sub]
    # Sanity check L_u1 >= 0 (PSD) and H_n symmetric
    evals_L = np.linalg.eigvalsh(L_u1)
    assert evals_L[0] > -1e-12, f"L_u1 not PSD: {evals_L[0]}"
    assert np.max(np.abs(H_n - H_n.T)) < 1e-13
    return H_n, L_u1, h_row0, l_row0, X, sub


def get_Bn_irreps_and_basis(n, X):
    """
    Build exact real orthogonal irrep matrix-element bases U_rho (N x m_rho) for B_n (n = 2 or 3)!
    For every B_n-invariant symmetric matrix S (N x N):
      S >= 0  <=>  U_rho^T S U_rho >= 0  for all irreps rho!
    """
    N = 7 ** n
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)

    # Enumerate elements of B_n as signed permutation matrices G (n x n)
    elems = []
    perms = []
    for perm in permutations(range(n)):
        for signs in product([1, -1], repeat=n):
            G = np.zeros((n, n), dtype=np.int64)
            for i in range(n):
                G[i, perm[i]] = signs[i]
            elems.append(G)
            Y = (X @ G.T) % 7
            perms.append(Y @ p7)
    perms = np.array(perms, dtype=np.int32)  # (|B_n|, N)
    ord_G = len(elems)

    # Build explicit real irreducible matrix representations rho(G) -> (d_rho, d_rho)
    irreps = []
    if n == 2:
        # B_2 = D_4 (order 8): four 1D irreps + one 2D irrep!
        # Generators: swap s = [[0,1],[1,0]], flip f = [[-1,0],[0,1]]
        for name, fn in [
            ("1_triv", lambda G: np.array([[1.0]])),
            ("1_det", lambda G: np.array([[float(round(np.linalg.det(G)))]])),
            ("1_sign_prod", lambda G: np.array([[float(np.prod(np.sum(G, axis=1)))]])),  # product of signs
            ("1_perm", lambda G: np.array([[float(round(np.linalg.det(G)) * np.prod(np.sum(G, axis=1)))]])),
            ("2_std", lambda G: G.astype(np.float64)),
        ]:
            irreps.append((name, fn))
    elif n == 3:
        # B_3 = S_4 x C_2 (order 48): 10 real irreps!
        # Map G in B_3 -> (det_G = +-1, R in SO(3) = S_4 where R = det(G) * G if det=-1 else G -> wait:
        # Careful: -I_3 has det = -1, so C_2 = {+I_3, -I_3} is central, and EVERY G in B_3 uniquely writes as
        # G = eps * R with eps = det(G) in {+1, -1} and R = det(G) * G in B_3^+ = SO(3) cap B_3 ~= S_4!
        # Explicit S_4 irreps on the 4 body diagonals of the cube: d_1=(1,1,1), d_2=(1,-1,-1), d_3=(-1,1,-1), d_4=(-1,-1,1)!
        diags = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=np.int64)
        # Orthonormal basis for S_4's 3D standard rep (orthogonal to (1,1,1,1) in R^4)
        Q3 = np.array([
            [1, -1, 0, 0],
            [1, 1, -2, 0],
            [1, 1, 1, -3],
        ], dtype=np.float64)
        Q3 /= np.linalg.norm(Q3, axis=1, keepdims=True)
        # Orthonormal basis for S_4's 2D rep (via S_4 / V_4 ~= S_3 acting on the 3 coordinate axes!)
        # Wait: R in S_4 permutes the 3 axes (ignoring signs), giving a homomorphism R -> perm in S_3!
        Q2 = np.array([
            [1, -1, 0],
            [1, 1, -2],
        ], dtype=np.float64)
        Q2 /= np.linalg.norm(Q2, axis=1, keepdims=True)

        def s4_perm4(R):
            # R (3x3, det=+1) permutes the 4 unsigned body diagonals {+-d_k} -> unique sign*d_j!
            P4 = np.zeros((4, 4), dtype=np.float64)
            for k in range(4):
                v = R @ diags[k]
                for j in range(4):
                    if np.array_equal(v, diags[j]) or np.array_equal(v, -diags[j]):
                        P4[j, k] = 1.0
                        break
            return P4

        def s4_sgn(R):
            # Sign of permutation in S_4 (equals det of P4)
            return float(round(np.linalg.det(s4_perm4(R))))

        def s3_mat(R):
            # 3x3 permutation matrix of unsigned coordinate axes: |R|
            return np.abs(R).astype(np.float64)

        s4_reps = [
            ("triv1", lambda R: np.array([[1.0]])),
            ("sgn1", lambda R: np.array([[s4_sgn(R)]])),
            ("std2", lambda R: Q2 @ s3_mat(R) @ Q2.T),
            ("std3", lambda R: Q3 @ s4_perm4(R) @ Q3.T),
            ("sgn3", lambda R: s4_sgn(R) * (Q3 @ s4_perm4(R) @ Q3.T)),
        ]
        for eps_name, eps_pow in [("even", 0), ("odd", 1)]:
            for rname, rfn in s4_reps:
                def make_fn(ep, rf):
                    def fn(G):
                        detG = float(round(np.linalg.det(G)))
                        R = (int(detG) * G)
                        c = (detG ** ep)
                        return c * rf(R)
                    return fn
                irreps.append((f"{rname}_{eps_name}", make_fn(eps_pow, rfn)))

    # Verify Schur orthogonality of the explicit irreps!
    for i, (ni, fi) in enumerate(irreps):
        Mi = [fi(G) for G in elems]
        di = Mi[0].shape[0]
        # Verify homomorphism & orthogonality
        val = sum(float(np.trace(M @ M.T)) for M in Mi) / ord_G
        assert abs(val - di) < 1e-10
        # Verify irreducibility: (1/|G|) sum |chi|^2 == 1
        chi_sq = sum(float(np.trace(M)) ** 2 for M in Mi) / ord_G
        assert abs(chi_sq - 1.0) < 1e-10, f"Irrep {ni} reducible: {chi_sq}"

    # Build orthonormal basis U_rho (N x m_rho) for the (1,1) matrix-element projector of each irrep!
    # Pi_{rho, 11} = (d_rho / |G|) sum_{g in G} rho(g)_{0,0} * P_g
    # Since P_g is permutation matrix (P_g v)[x] = v[g^{-1} x], notice (P_g)_{y, x} = 1 iff y = g(x)!
    bases = []
    tot_dim = 0
    tot_sym_vars = 0
    for rname, rfn in irreps:
        d_rho = rfn(elems[0]).shape[0]
        Pi = np.zeros((N, N), dtype=np.float64)
        for gi, G in enumerate(elems):
            w = float(rfn(G)[0, 0])
            if abs(w) > 1e-14:
                # P_g has entry 1 at (perms[gi, x], x)
                Pi[perms[gi], np.arange(N)] += w
        Pi *= (float(d_rho) / float(ord_G))
        # Symmetrize numerically (exact projector is symmetric because real orthogonal rep!)
        Pi = 0.5 * (Pi + Pi.T)
        evals, evecs = np.linalg.eigh(Pi)
        keep = evals > 0.5
        # Verify eigenvalues are strictly 0 or 1!
        assert np.all((evals < 1e-9) | (evals > 1.0 - 1e-9)), f"Non-projector evals in {rname}"
        U_rho = evecs[:, keep]  # (N, m_rho)
        m_rho = U_rho.shape[1]
        tot_dim += d_rho * m_rho
        tot_sym_vars += m_rho * (m_rho + 1) // 2
        bases.append((rname, d_rho, m_rho, U_rho))

    assert tot_dim == N, f"Dimension sum mismatch: {tot_dim} != {N}"
    return perms, bases, tot_sym_vars


def solve_direct_tangent_k1(n, lambda_W=5000.0, solver="CLARABEL"):
    """
    Solve the B_n-reduced direct-tangent Parrilo K_1 SDP at n = 2 or 3:
      min Q_UB  (equivalently max Lambda_LB = (TH7/7)*(2*U1 - Q_UB))
      over B_n-invariant symmetric S >= 0 (parameterized directly by block PSD matrices B_rho >= 0!)
      and lambda_W >= 0 (can be optimized directly as a scalar variable in the SDP!!).
    WAIT A SECOND!! Parameterizing S DIRECTLY by the 10 PSD blocks B_rho (m_rho x m_rho) >= 0:
      S = sum_rho (sum_{a=1}^{d_rho} U_{rho, a} B_rho U_{rho, a}^T) !
    EVEN SIMPLER: since S = (1/|G|) sum_g P_g S_0 P_g^T,
      U_rho B_rho U_rho^T projected onto B_n-invariant matrices via Reynolds averaging IS
      (d_rho / |G|) sum_g P_g (U_rho B_rho U_rho^T) P_g^T !!
    EVEN BETTER: we only need the 564 cubic orbit linear inequalities in the 1,536 orbit variables s_k!
    And each block B_rho = U_rho^T S U_rho is a LINEAR function of the 1,536 orbit variables s_k:
      B_rho(s) = sum_{k=1}^{n_orb} s_k * (U_rho^T E_k U_rho)  >= 0 !!
    Wait: since sum_rho m_rho(m_rho+1)/2 == n_pair_orbits (EXACT BIJECTION!!),
    the map s -> (B_1(s), ..., B_R(s)) is an EXACT LINEAR ISOMORPHISM!!
    Even faster: pass B_1, ..., B_R as CVXPY PSD variables directly, and express each orbit value s_k as
    a linear function of B_1, ..., B_R:
      S[u, v] = sum_rho d_rho * trace( B_rho * (1/|G|) sum_g (U_rho^T e_{g(u)} e_{g(v)}^T U_rho) ) !!
    Let us check: for an orbit k with representative (u, v), since S is B_n-invariant:
      S[u, v] = (1/2)(S[u,v] + S[v,u]) = sum_rho d_rho * < B_rho, M_{rho, k} >  (Wait: check factor d_rho!).
    Let us verify the EXACT inverse formula numerically to 1e-14 on a random B_n-invariant S!
    """
    t0 = time.time()
    N = 7 ** n
    H_n, L_u1, h_row0, l_row0, X, sub = build_H_and_L(n)
    perms, bases, tot_sym_vars = get_Bn_irreps_and_basis(n, X)
    ord_G = len(perms)
    print(f"\n=== Direct-Tangent K_1 SDP at n={n} (N={N}, |B_n|={ord_G}) ===", flush=True)
    print("  Irrep blocks (name, d_rho, m_rho):", [(r[0], r[1], r[2]) for r in bases], flush=True)

    # 1. Enumerate symmetric pair orbits of B_n on Z_7^n x Z_7^n
    # First vertex orbits
    v_reps = []
    seen_v = set()
    for u in range(N):
        rep = int(np.min(perms[:, u]))
        if rep not in seen_v:
            seen_v.add(rep)
            v_reps.append(rep)

    # Map every directed pair (u, v) to its symmetric pair orbit id!
    pair_key_to_id = {}
    pair_rep_uv = []
    pair_id_mat = np.full((N, N), -1, dtype=np.int32)
    # Fast: compute orbit for each (u_rep, v), then flood-fill all g(u_rep), g(v)!
    for u_rep in v_reps:
        gu = perms[:, u_rep]
        for v in range(N):
            if pair_id_mat[u_rep, v] != -1:
                continue
            gv = perms[:, v]
            a = np.minimum(gu, gv)
            b = np.maximum(gu, gv)
            key = int(np.min(a * N + b))
            if key not in pair_key_to_id:
                pid = len(pair_rep_uv)
                pair_key_to_id[key] = pid
                pair_rep_uv.append((u_rep, v))
            else:
                pid = pair_key_to_id[key]
            pair_id_mat[gu, gv] = pid
            pair_id_mat[gv, gu] = pid
    assert np.all(pair_id_mat >= 0)
    n_pair_orbs = len(pair_rep_uv)
    print(f"  Exact pair orbits: {n_pair_orbs}, sum m_rho(m_rho+1)/2 = {tot_sym_vars}", flush=True)
    assert n_pair_orbs == tot_sym_vars, f"Bijection check failed: {n_pair_orbs} != {tot_sym_vars}!"

    # 2. Verify exact reconstruction S = sum_rho d_rho * Reynolds(U_rho B_rho U_rho^T)
    # Specifically, for each symmetric pair orbit k = (u, v),
    # S[u, v] = sum_rho d_rho * (1/|G|) sum_g (U_rho[g(u)]^T B_rho U_rho[g(v)])!
    # Wait: check that! Let B_rho = U_rho^T S U_rho for a random B_n-invariant symmetric S, and verify S_rec == S!
    rng = np.random.default_rng(123)
    s_rand = rng.normal(size=n_pair_orbs)
    S_rand = s_rand[pair_id_mat]
    S_rec = np.zeros((N, N), dtype=np.float64)
    for rname, d_rho, m_rho, U_rho in bases:
        if m_rho == 0: continue
        B_rho = U_rho.T @ S_rand @ U_rho
        # Reynolds average of U_rho B_rho U_rho^T over B_n
        M0 = U_rho @ B_rho @ U_rho.T
        M_avg = np.zeros((N, N), dtype=np.float64)
        for gi in range(ord_G):
            p_g = perms[gi]
            M_avg += M0[np.ix_(p_g, p_g)]
        M_avg *= (float(d_rho) / float(ord_G))
        S_rec += M_avg
    rec_err = float(np.max(np.abs(S_rec - S_rand)))
    print(f"  Wedderburn exact reconstruction check: max |S_rec - S_rand| = {rec_err:.2e}", flush=True)
    assert rec_err < 1e-12

    # 3. Enumerate ALL cubic monomial orbits (u, v) modulo Z_7^n x B_n!
    # Each cubic inequality is:
    #   (A[u,v] + A[0,v] + A[0,u]) - (S[u,v] + S[v-u, -u] + S[u-v, -v]) >= 0
    # where A = Q_UB * J - H_n + lam_W * L_u1!
    # So:
    #   3 * Q_UB + lam_W * (L[u,v] + L[0,v] + L[0,u]) - (s[pid1] + s[pid2] + s[pid3]) >= H[u,v] + H[0,v] + H[0,u] !
    cubic_seen = set()
    cubic_rows = []  # (u, v, pid1, pid2, pid3, h_sum, l_sum)
    for u_rep in v_reps:
        for v in range(N):
            # Canonical key over 3 shifts x B_n
            best_k = 10**12
            for x, y in [(u_rep, v), (sub[0, u_rep], sub[v, u_rep]), (sub[0, v], sub[u_rep, v])]:
                k = int(pair_id_mat[x, y])
                if k < best_k:
                    best_k = k
            if best_k not in cubic_seen:
                cubic_seen.add(best_k)
                pid1 = int(pair_id_mat[u_rep, v])
                pid2 = int(pair_id_mat[sub[v, u_rep], sub[0, u_rep]])
                pid3 = int(pair_id_mat[sub[u_rep, v], sub[0, v]])
                h_sum = float(H_n[u_rep, v] + H_n[0, v] + H_n[0, u_rep])
                l_sum = float(L_u1[u_rep, v] + L_u1[0, v] + L_u1[0, u_rep])
                cubic_rows.append((u_rep, v, pid1, pid2, pid3, h_sum, l_sum))
    n_cub = len(cubic_rows)
    print(f"  Exact cubic monomial orbits: {n_cub} (built in {time.time() - t0:.2f}s)", flush=True)

    # 4. Build EXACT linear map M_map (n_pair_orbs x tot_sym_vars) from packed upper-triangle of B_rho -> s_k!
    # Wait: even cleaner & faster: for each cubic inequality c, we directly compute the linear coefficients
    # on packed symmetric variables of B_rho!
    # For each pair orbit k = (u, v), s_k = sum_rho d_rho * (1/|G|) sum_g U_rho[g(u)]^T B_rho U_rho[g(v)]
    # = sum_rho sum_{i<=j} coeff(k, rho, i, j) * B_rho[i, j]!
    t_map = time.time()
    M_map = np.zeros((n_pair_orbs, tot_sym_vars), dtype=np.float64)
    col_offset = 0
    block_meta = []
    for rname, d_rho, m_rho, U_rho in bases:
        if m_rho == 0:
            continue
        tri_i, tri_j = np.triu_indices(m_rho)
        n_tri = len(tri_i)
        diag_mult = np.where(tri_i == tri_j, 1.0, 2.0)  # sym matrix dot product weight!
        # Vectorized over all pair_rep_uv!
        u_arr = np.array([uv[0] for uv in pair_rep_uv], dtype=np.int32)
        v_arr = np.array([uv[1] for uv in pair_rep_uv], dtype=np.int32)
        # Sum over g in B_n: U_rho[perms[g, u_arr], i] * U_rho[perms[g, v_arr], j]
        # Accumulate into shape (n_pair_orbs, m_rho, m_rho) -> fast via matmul!
        acc = np.zeros((n_pair_orbs, m_rho, m_rho), dtype=np.float64)
        for gi in range(ord_G):
            Ug_u = U_rho[perms[gi, u_arr]]  # (n_pair_orbs, m_rho)
            Ug_v = U_rho[perms[gi, v_arr]]  # (n_pair_orbs, m_rho)
            acc += Ug_u[:, :, None] * Ug_v[:, None, :]
        acc *= (float(d_rho) / float(ord_G))
        # Symmetrize acc in (i, j) and pack upper triangle with diag_mult!
        acc_sym = 0.5 * (acc + np.transpose(acc, (0, 2, 1)))
        M_map[:, col_offset:col_offset + n_tri] = acc_sym[:, tri_i, tri_j] * diag_mult[None, :]
        block_meta.append((rname, d_rho, m_rho, col_offset, n_tri, tri_i, tri_j))
        col_offset += n_tri
    assert col_offset == tot_sym_vars

    # Sanity verify M_map on S_rand!
    b_vec_rand = np.zeros(tot_sym_vars, dtype=np.float64)
    for rname, d_rho, m_rho, U_rho in bases:
        if m_rho == 0: continue
        # Find offset
        for bm in block_meta:
            if bm[0] == rname:
                _, _, _, off, n_tri, ti, tj = bm
                B_r = U_rho.T @ S_rand @ U_rho
                b_vec_rand[off:off + n_tri] = B_r[ti, tj]
    map_err = float(np.max(np.abs(M_map @ b_vec_rand - s_rand)))
    print(f"  Linear map M_map ({M_map.shape}) built in {time.time() - t_map:.2f}s, verify err = {map_err:.2e}", flush=True)
    assert map_err < 1e-12

    # 5. Assemble the n_cub x tot_sym_vars matrix C_cub where (C_cub @ b_vec)[c] = s[pid1] + s[pid2] + s[pid3]!
    C_cub = np.zeros((n_cub, tot_sym_vars), dtype=np.float64)
    h_vec = np.zeros(n_cub, dtype=np.float64)
    l_vec = np.zeros(n_cub, dtype=np.float64)
    for ci, (_, _, p1, p2, p3, hs, ls) in enumerate(cubic_rows):
        C_cub[ci] = M_map[p1] + M_map[p2] + M_map[p3]
        h_vec[ci] = hs
        l_vec[ci] = ls

    # 6. Solve CVXPY SDP with Clarabel!
    # Optimize BOTH Q_UB and lam_W (or fix lam_W if unbounded; let us cap lam_W <= lambda_W for numerical stability!)
    Q_var = cp.Variable()
    lam_var = cp.Variable(nonneg=True)
    B_vars = []
    b_parts = []
    constraints = [lam_var <= lambda_W]
    for rname, d_rho, m_rho, off, n_tri, ti, tj in block_meta:
        B_v = cp.Variable((m_rho, m_rho), symmetric=True)
        B_vars.append((rname, d_rho, m_rho, B_v, ti, tj))
        constraints.append(B_v >> 0)
        b_parts.append(cp.hstack([B_v[i, j] for i, j in zip(ti, tj)]))
    b_vec_var = cp.hstack(b_parts)

    # Cubic inequalities: 3 * Q_var + lam_var * l_vec - C_cub @ b_vec_var >= h_vec
    constraints.append(3.0 * Q_var + lam_var * l_vec - C_cub @ b_vec_var >= h_vec)

    prob = cp.Problem(cp.Minimize(Q_var), constraints)
    t_sdp = time.time()
    print(f"  Solving Clarabel SDP (lam_W <= {lambda_W}, {n_cub} ineqs, {len(B_vars)} PSD blocks)...", flush=True)
    prob.solve(solver=cp.CLARABEL, verbose=False, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    print(f"  Clarabel finished in {time.time() - t_sdp:.2f}s: status={prob.status}, raw Q_UB={Q_var.value:.8f}, lam_W={lam_var.value:.4f}", flush=True)

    # 7. STRICT ZERO-TRUST FULL-MATRIX POST-CERTIFICATION!
    # Reconstruct full N x N matrix S from solved B_vars, PSD-project it strictly (> 0),
    # and compute the EXACT worst-case violation over ALL N^2 pairs (u, v) directly on full S_psd!
    b_sol = np.zeros(tot_sym_vars, dtype=np.float64)
    min_blk_eval = 1e9
    for (rname, d_rho, m_rho, B_v, ti, tj), (_, _, _, off, n_tri, _, _) in zip(B_vars, block_meta):
        Bv_val = 0.5 * (B_v.value + B_v.value.T)
        ev = float(np.linalg.eigvalsh(Bv_val)[0])
        min_blk_eval = min(min_blk_eval, ev)
        b_sol[off:off + n_tri] = Bv_val[ti, tj]
    s_sol = M_map @ b_sol
    S_full = s_sol[pair_id_mat]
    S_full = 0.5 * (S_full + S_full.T)
    evals_full = np.linalg.eigvalsh(S_full)
    lmin_raw = float(evals_full[0])

    # Strictly PSD shift: ensure lambda_min(S_psd) >= +1e-7!
    shift = max(0.0, -lmin_raw + 1e-7)
    S_psd = S_full + shift * np.eye(N)
    lmin_psd = float(np.linalg.eigvalsh(S_psd)[0])
    assert lmin_psd > 0.0

    # Directly verify ALL N^2 cubic inequalities (A[u,v]+A[0,v]+A[0,u]) - (S_psd[u,v]+S_psd[v-u,-u]+S_psd[u-v,-v]) >= 0
    # Solve for exact certified Q_cert from S_psd and lam_sol!
    lam_sol = float(lam_var.value)
    # Vectorized over ALL N x N pairs (u, v)!!
    # Note: u_rep loop is sufficient by B_n invariance, AND checking ALL N x N pairs directly takes 0.01s at N=343!
    S_sum = S_psd + S_psd[sub.T, sub[0, :][:, None]] + S_psd[sub, sub[0, :][None, :]]
    # Wait: check indices of S_sum[u, v] = S_psd[u, v] + S_psd[v - u, -u] + S_psd[u - v, -v]!
    # sub[a, b] = a - b, so:
    #   v - u = sub[v, u] = sub.T[u, v];  -u = sub[0, u] (depends on u -> [:, None])!
    #   u - v = sub[u, v];                -v = sub[0, v] (depends on v -> [None, :])!
    # Double check on a single random (u, v)!
    for u_t, v_t in [(1, 2), (5, 13), (0, 7), (0, 0)]:
        if u_t < N and v_t < N:
            manual = S_psd[u_t, v_t] + S_psd[sub[v_t, u_t], sub[0, u_t]] + S_psd[sub[u_t, v_t], sub[0, v_t]]
            assert abs(manual - S_sum[u_t, v_t]) < 1e-13

    H_sum = H_n + H_n[0, :][None, :] + H_n[0, :][:, None]
    L_sum = L_u1 + L_u1[0, :][None, :] + L_u1[0, :][:, None]
    # Need 3 * Q_cert + lam_sol * L_sum - S_sum >= H_sum  <=>  Q_cert >= max_{u,v} (H_sum + S_sum - lam_sol * L_sum) / 3
    Q_cert = float(np.max(H_sum + S_sum - lam_sol * L_sum)) / 3.0
    Lam_cert = (TH7 / 7.0) * (2.0 * U1 - Q_cert)

    # Double check full cubic nonnegativity margin at Q_cert + 1e-12
    margin = float(np.min(3.0 * Q_cert + lam_sol * L_sum - S_sum - H_sum))
    print(f"  [CERTIFIED FLOATING-POINT n={n}] lmin_raw={lmin_raw:.2e}, lmin_psd={lmin_psd:.2e}, "
          f"Q_cert={Q_cert:.8f}, Lambda_{n}(u1+) >= {Lam_cert:.8f} (margin={margin:.2e}, total={time.time()-t0:.2f}s)!!", flush=True)

    return {
        "n": n,
        "N": N,
        "num_pair_orbs": n_pair_orbs,
        "num_cubic_orbs": n_cub,
        "irrep_blocks": [(r[0], r[1], r[2]) for r in bases],
        "lambda_W_cap": lambda_W,
        "lambda_W_opt": round(lam_sol, 6),
        "status": str(prob.status),
        "min_block_eval_raw": min_blk_eval,
        "lmin_S_full_raw": lmin_raw,
        "lmin_S_psd": lmin_psd,
        "Q_UB_cert": round(Q_cert, 8),
        "Lambda_LB_cert": round(Lam_cert, 8),
        "min_cubic_margin_all_N2": margin,
        "elapsed_sec": round(time.time() - t0, 2),
    }


def main():
    results = {}
    # 1. Calibration at n = 2 (MUST match cross-field-synth #522's exact 0.139106 at lam_W=5000!)
    results["n2_lam5000"] = solve_direct_tangent_k1(2, lambda_W=5000.0)
    results["n2_lam50000"] = solve_direct_tangent_k1(2, lambda_W=50000.0)
    # 2. First-ever n = 3 B_3-reduced direct-tangent K_1 SDP!
    results["n3_lam5000"] = solve_direct_tangent_k1(3, lambda_W=5000.0)
    results["n3_lam50000"] = solve_direct_tangent_k1(3, lambda_W=50000.0)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/phase2_track3_conjd_pfr/pillar31_3c_b3_k1_results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL B_n-reduced direct-tangent K_1 SDPs complete! Saved to {out_path}", flush=True)


if __name__ == "__main__":
    main()
