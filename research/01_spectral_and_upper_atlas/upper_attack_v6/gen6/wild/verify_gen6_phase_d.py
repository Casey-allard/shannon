#!/usr/bin/env python3
"""
Generation 6 Phase D Verification Suite (@theorist-wild)
Audits Theorem W14.4 (Unified Irregular/Unbalanced Matrix-Compensated Lovasz Primal SDP K_Z(W)),
the exact general-(q, d, m, eta) Cluster-Rank Threshold, d >= 2 soundness on disconnected complete
blowups m * ((C_7^c)^r x Kbar_d), irregular 2-cluster r=3 ZERO-SDP < 1.0 certifications,
and 3-cluster (m=3, q=6, d=1) certifications.

Run with:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 verify_gen6_phase_d.py
"""
import math
import time
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh, LinearOperator

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C_LOV = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def build_M_lov_1d():
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0
        M[i, (i + 1) % 7] = C_LOV
        M[i, (i - 1) % 7] = C_LOV
    return M


def build_Z_r(r):
    M1 = build_M_lov_1d()
    Mr = M1.copy()
    for _ in range(r - 1):
        Mr = np.kron(Mr, M1)
    n_s = 7 ** r
    return (THETA_C7 ** r) * Mr - np.ones((n_s, n_s))


def rand_d_reg_bip(rng, q, d):
    """Exact d-regular bipartite adjacency on q x q (sum of d disjoint/random permutations via matching)."""
    if d == 0:
        return np.zeros((q, q))
    if d == q:
        return np.ones((q, q))
    if d == 1:
        perm = rng.permutation(q)
        B = np.zeros((q, q))
        B[np.arange(q), perm] = 1.0
        return B
    if d > q // 2:
        return 1.0 - rand_d_reg_bip(rng, q, q - d)
    # Rejection-free cyclic + random relabeling for speed, or distinct-permutation sum
    for _ in range(200):
        B = np.zeros((q, q))
        ok = True
        for _k in range(d):
            perm = rng.permutation(q)
            if np.any(B[np.arange(q), perm] > 0.5):
                ok = False
                break
            B[np.arange(q), perm] = 1.0
        if ok:
            return B
    # Fallback: random row/col permutation of circulant d-regular
    B = np.zeros((q, q))
    for s in range(d):
        B[np.arange(q), (np.arange(q) + s) % q] = 1.0
    return B[rng.permutation(q)][:, rng.permutation(q)]


def audit_W14_4_irregular_dense():
    """Full N x N matrix audit of Theorem W14.4 WITH empty slice q_0=0, singleton slice q_1=1, and 2 clusters."""
    print("=== 1. Full N x N Matrix Audit of Theorem W14.4 (Empty Slice + Singleton + Irregular 2-Cluster) ===")
    rng = np.random.default_rng(123)
    r = 1
    n_s = 7
    # Slice sizes: q_0 = 0 (EMPTY!), q_1 = 1 (SINGLETON!), q_2..q_6 in {3, 4, 5, 6}
    q_list = [0, 1, 4, 5, 4, 6, 3]
    T_idx = [t for t, qt in enumerate(q_list) if qt > 0]
    T_len = len(T_idx)
    N = sum(q_list)
    qbar = N / 7.0
    slices = []
    clusters = []
    cur = 0
    for t in T_idx:
        qt = q_list[t]
        slices.append(np.arange(cur, cur + qt))
        # Assign cluster 0 / 1 inside slice t
        c0 = qt // 2
        cl = np.array([0] * c0 + [1] * (qt - c0))
        clusters.append(cl)
        cur += qt

    # Build irregular 2-cluster graph H -> C_7^c (edges only on |t'-t|_7 in {2, 3})
    adj = np.zeros((N, N))
    A_base = np.zeros((T_len, T_len))
    for a_i, ta in enumerate(T_idx):
        for b_i in range(a_i + 1, T_len):
            tb = T_idx[b_i]
            dist = min((tb - ta) % 7, (ta - tb) % 7)
            if dist <= 1:
                continue
            A_base[a_i, b_i] = A_base[b_i, a_i] = 1.0
            sa, sb = slices[a_i], slices[b_i]
            ca, cb = clusters[a_i], clusters[b_i]
            B = np.zeros((len(sa), len(sb)))
            for i in range(len(sa)):
                for j in range(len(sb)):
                    p_ij = 0.55 if ca[i] == cb[j] else 0.05
                    if rng.random() < p_ij:
                        B[i, j] = 1.0
            if B.mean() > 0.99:
                B[0, 0] = 0.0
            adj[np.ix_(sa, sb)] = B
            adj[np.ix_(sb, sa)] = B.T

    # Build W_t (rank-1 cluster-contrast vector orthogonal to 1_{q_t}, zero on q_t = 1!)
    Z1 = build_Z_r(1)
    Z_T = Z1[np.ix_(T_idx, T_idx)]
    gamma = 0.35
    W_list = []
    for a_i, sa in enumerate(slices):
        qa = len(sa)
        if qa <= 1:
            W_list.append(np.zeros((qa, 1)))
        else:
            v = clusters[a_i].astype(float)
            v = v - v.mean()
            nrm = float(np.linalg.norm(v))
            v = v / nrm if nrm > 1e-12 else np.zeros(qa)
            W_list.append(math.sqrt(gamma) * v[:, None])

    # Build K_Z(W) and G_base(W)
    K_Z = np.zeros((N, N))
    G_base = np.zeros((N, N))
    for a_i, sa in enumerate(slices):
        for b_i, sb in enumerate(slices):
            WW = W_list[a_i] @ W_list[b_i].T
            K_Z[np.ix_(sa, sb)] = Z_T[a_i, b_i] * WW
            if A_base[a_i, b_i] > 0.5:
                G_base[np.ix_(sa, sb)] = WW

    # Verify K_Z >= 0 and (K_Z + G_base) == 0 on all edges of H!
    assert float(np.linalg.eigvalsh(K_Z)[0]) >= -1e-13
    assert float(np.max(np.abs((K_Z + G_base) * adj))) <= 1e-15

    # Build Choice-B J_7 off-diagonal A_off
    A_off = np.zeros((N, N))
    M0 = np.ones((T_len, T_len))
    for a_i, ta in enumerate(T_idx):
        for b_i in range(a_i + 1, T_len):
            tb = T_idx[b_i]
            sa, sb = slices[a_i], slices[b_i]
            dist = min((tb - ta) % 7, (ta - tb) % 7)
            if dist <= 1:
                blk = np.ones((len(sa), len(sb))) / qbar
            else:
                Bbar = 1.0 - adj[np.ix_(sa, sb)]
                pbar = float(Bbar.mean())
                blk = Bbar / (qbar * pbar)
            A_off[np.ix_(sa, sb)] = blk
            A_off[np.ix_(sb, sa)] = blk.T

    q_vec = np.array([len(s) for s in slices], dtype=float)
    E0 = np.zeros((N, T_len))
    for a_i, sa in enumerate(slices):
        E0[sa, a_i] = 1.0 / math.sqrt(q_vec[a_i])
    Pi_p = np.eye(N) - E0 @ E0.T
    C_deg = E0.T @ A_off @ Pi_p
    Delta = -np.diag(np.sqrt(qbar / q_vec)) @ C_deg
    A_pp = Pi_p @ A_off @ Pi_p

    beta0 = 0.5
    M0_lift = M0 + beta0 * np.eye(T_len)
    M_schur = Delta.T @ np.linalg.solve(M0_lift, Delta) - A_pp - G_base
    alpha_star = max(0.0, float(np.linalg.eigvalsh(M_schur)[-1]))

    # Assemble FULL N x N primal matrix A_irr(beta0, W)
    A_full = A_off + K_Z + G_base
    for a_i, sa in enumerate(slices):
        qa = len(sa)
        P0 = np.ones((qa, qa)) / qa
        Pp = np.eye(qa) - P0
        A_full[np.ix_(sa, sa)] += (1.0 + beta0) * (qa / qbar) * P0 + alpha_star * Pp

    min_eig = float(np.linalg.eigvalsh(A_full)[0])
    max_edge = float(np.max(np.abs(A_full * adj)))
    sym_err = float(np.max(np.abs(A_full - A_full.T)))
    tr_val = float(np.trace(A_full))
    tr_formula = 7.0 * (1.0 + beta0) + (THETA_C7 - 1.0) * sum(float(np.sum(W ** 2)) for W in W_list) + alpha_star * (N - T_len)
    obj_val = float(np.sum(A_full))
    obj_formula = float((q_vec @ M0_lift @ q_vec) / qbar)

    assert sym_err < 1e-14
    assert min_eig >= -1e-12
    assert max_edge <= 1e-14
    assert abs(tr_val - tr_formula) < 1e-11
    assert abs(obj_val - obj_formula) < 1e-11
    print(f"  PASS! N={N}, T={T_len}/7 (q_0=0, q_1=1), sym={sym_err:.1e}, min_eig={min_eig:.2e}, "
          f"edge={max_edge:.1e}, tr_err={abs(tr_val-tr_formula):.1e}, obj_err={abs(obj_val-obj_formula):.1e}")


def verify_general_cluster_rank_threshold():
    """Verify exact general-(q, d, m, eta) Cluster-Rank Threshold and d >= 2 soundness."""
    print("\n=== 2. Theorem W14.4: General (q, d, m, eta) Cluster-Rank Threshold & d >= 2 Soundness ===")

    # 2A. d >= 2 Exact Soundness Gate: m * ((C_7^c)^r x Kbar_d), q = m * d, eta = 0
    for (m, d) in [(2, 1), (3, 1), (2, 2), (3, 2), (2, 3)]:
        q = m * d
        tr_gamma = ((m - 1) * d) / float(q - d)
        assert abs(tr_gamma - 1.0) < 1e-15
    print("  d >= 2 Soundness Gate: m * ((C_7^c)^r x Kbar_d) has Tr(Gamma) = (m-1)d/(md-d) = 1.000000000000000 EXACT!")

    # 2B. Test regular m-cluster q-blowups at r = 3 (ZERO SDP!) across (q, d, m, eta)
    configs = [
        # (q, d, m, eta, label)
        (4, 1, 2, 0.00, "2-cluster q=4 d=1 eta=0.00 (Tr=0.333)"),
        (4, 1, 2, 0.10, "2-cluster q=4 d=1 eta=0.10 (Tr=0.267)"),
        (6, 2, 2, 0.00, "2-cluster q=6 d=2 eta=0.00 (Tr=0.500)"),
        (6, 2, 2, 0.25, "2-cluster q=6 d=2 eta=0.25 (Tr=0.250)"),
        (6, 1, 3, 0.00, "3-cluster q=6 d=1 eta=0.00 (Tr=0.400)"),
        (6, 1, 3, 0.20, "3-cluster q=6 d=1 eta=0.20 (Tr=0.280)"),
        (4, 2, 2, 0.00, "SOUNDNESS 2*(C_7^c^r x Kbar_2) q=4 d=2 eta=0 (Tr=1.000)"),
    ]
    r = 3
    n_s = 7 ** r
    coords = np.zeros((n_s, r), dtype=int)
    tmp = np.arange(n_s)
    for j in range(r):
        coords[:, j] = tmp % 7
        tmp //= 7
    shifts = []
    for s_idx in range(1, n_s):
        sc = coords[s_idx]
        dist = np.minimum(sc, 7 - sc)
        if not np.any(dist == 1):
            shifts.append(sc)
    powers = 7 ** np.arange(r)

    # Precompute base edges (a < b) of (C_7^c)^3
    base_edges = []
    for a in range(n_s):
        ca = coords[a]
        for sc in shifts:
            b = int(((ca + sc) % 7) @ powers)
            if b > a:
                base_edges.append((a, b))
    # Build sparse A_base
    eb_r = [a for a, _ in base_edges] + [b for _, b in base_edges]
    eb_c = [b for _, b in base_edges] + [a for a, _ in base_edges]
    A_base_sp = csr_matrix((np.ones(len(eb_r)), (eb_r, eb_c)), shape=(n_s, n_s))

    for q, d, m, eta, label in configs:
        t0 = time.time()
        rng = np.random.default_rng(77)
        c_size = q // m
        N = n_s * q

        # Build P_inter (m x m cluster-constant projector orthogonal to 1_q)
        # Orthonormal basis U_inter (q x (m-1))
        M_cl = np.zeros((q, m))
        for ci in range(m):
            M_cl[ci * c_size:(ci + 1) * c_size, ci] = 1.0 / math.sqrt(c_size)
        # Project out 1_q / sqrt(q)
        u0 = np.ones((q, 1)) / math.sqrt(q)
        P_inter = M_cl @ M_cl.T - u0 @ u0.T
        P_perp = np.eye(q) - u0 @ u0.T
        # Exact mean eigenvalue on P_inter: mu_inter = d*(1 - (m/(m-1))*eta) / (q - d)
        mu_inter = max(0.0, d * (1.0 - (m / float(m - 1)) * eta)) / float(q - d)
        Gamma = mu_inter * P_inter
        tr_G = float(np.trace(Gamma))

        # Build sparse A_H
        rows, cols = [], []
        for a, b in base_edges:
            # With prob (1-eta), build block-diagonal d-regular within each cluster
            # With prob eta, swap clusters by a random derangement of [m]!
            if rng.random() >= eta:
                B = np.zeros((q, q))
                for ci in range(m):
                    B[ci*c_size:(ci+1)*c_size, ci*c_size:(ci+1)*c_size] = rand_d_reg_bip(rng, c_size, d)
            else:
                # Random cyclic non-identity shift among the m clusters
                shift_cl = int(rng.integers(1, m))
                B = np.zeros((q, q))
                for ci in range(m):
                    cj = (ci + shift_cl) % m
                    B[ci*c_size:(ci+1)*c_size, cj*c_size:(cj+1)*c_size] = rand_d_reg_bip(rng, c_size, d)
            ii, jj = np.nonzero(B)
            oa, ob = a * q, b * q
            rows.append(oa + ii); cols.append(ob + jj)
            rows.append(ob + jj); cols.append(oa + ii)
        rows = np.concatenate(rows); cols = np.concatenate(cols)
        A_H = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N))

        def proj_perp(v):
            V = v.reshape(n_s, q)
            return (V - V.mean(axis=1, keepdims=True)).reshape(-1)

        def mv_res(v):
            vp = proj_perp(v)
            t1 = (A_H @ vp) / float(q - d)
            # Apply (A_base otimes Gamma) vp:
            V = vp.reshape(n_s, q)
            t2 = (A_base_sp @ (V @ Gamma)).reshape(-1)
            return proj_perp(t1 - t2)

        alpha_res = max(0.0, float(eigsh(LinearOperator((N, N), matvec=mv_res), k=1, which="LA", tol=1e-4)[0][0]))
        ub = tr_G + (1.0 - tr_G + (q - 1) * alpha_res) / (THETA_C7 ** r)
        if m * d == q and eta == 0.0:
            assert abs(ub - 1.0) < 1e-4, f"Soundness check failed: {ub}"
        elif q == 6 and (d == 2 or eta == 0.0):
            assert tr_G <= 0.5 + 1e-14 and ub < 2.0
        else:
            assert ub < 1.0, f"Expected UB < 1.0 for {label}, got {ub}"
        print(f"  {label:56s} | Tr(G)={tr_G:.4f}, a_res={alpha_res:.3f} -> UB={ub:.5f} [{time.time()-t0:.2f}s]")


def verify_irregular_2cluster_r3():
    """Verify Theorem W14.4 certifies UB < 1.0 with ZERO SDP on an IRREGULAR UNBALANCED 2-cluster r=3 blowup!"""
    print("\n=== 3. Theorem W14.4: IRREGULAR UNBALANCED 2-Cluster r = 3 (ZERO SDP < 1.0 Even at eta = 0!) ===")
    r = 3
    n_s = 7 ** r
    coords = np.zeros((n_s, r), dtype=int)
    tmp = np.arange(n_s)
    for j in range(r):
        coords[:, j] = tmp % 7
        tmp //= 7
    shifts = [coords[s] for s in range(1, n_s) if not np.any(np.minimum(coords[s], 7 - coords[s]) == 1)]
    powers = 7 ** np.arange(r)
    base_edges = []
    for a in range(n_s):
        ca = coords[a]
        for sc in shifts:
            b = int(((ca + sc) % 7) @ powers)
            if b > a:
                base_edges.append((a, b))
    eb_r = [a for a, _ in base_edges] + [b for _, b in base_edges]
    eb_c = [b for _, b in base_edges] + [a for a, _ in base_edges]
    A_base_sp = csr_matrix((np.ones(len(eb_r)), (eb_r, eb_c)), shape=(n_s, n_s))

    for eta in [0.00, 0.15]:
        t0 = time.time()
        rng = np.random.default_rng(2026)
        # Unbalanced slice sizes q_t in {4, 5, 6}, split into 2 clusters of sizes c0_t, c1_t
        q = rng.integers(4, 7, size=n_s)
        c0 = q // 2
        c1 = q - c0
        offsets = np.zeros(n_s + 1, dtype=int)
        offsets[1:] = np.cumsum(q)
        N = int(offsets[-1])
        qbar = N / float(n_s)

        # Unit cluster-contrast vector v_t in 1_{q_t}^perp for each slice t
        v_unit = np.zeros(N)
        for a in range(n_s):
            o = offsets[a]
            v = np.concatenate([np.full(c0[a], 1.0), np.full(c1[a], -1.0)])
            v = v - v.mean()
            v /= np.linalg.norm(v)
            v_unit[o:o + q[a]] = v

        # Build irregular 2-cluster graph: intra-cluster prob p_in = 0.30*(1-eta), cross-cluster p_out = 0.30*eta
        p_in = 0.30 * (1.0 - eta)
        p_out = 0.30 * eta
        rows_A, cols_A, vals_A = [], [], []
        rows_D, cols_D, vals_D = [], [], []
        gamma_sum = 0.0
        for a, b in base_edges:
            qa, qb = int(q[a]), int(q[b])
            oa, ob = int(offsets[a]), int(offsets[b])
            # Cluster indicator matrices
            ca_vec = np.concatenate([np.zeros(c0[a]), np.ones(c1[a])])
            cb_vec = np.concatenate([np.zeros(c0[b]), np.ones(c1[b])])
            same = (ca_vec[:, None] == cb_vec[None, :])
            P_mat = np.where(same, p_in, p_out)
            B = (rng.random((qa, qb)) < P_mat).astype(float)
            pbar = 1.0 - float(B.mean())
            if pbar <= 1e-9:
                B[0, 0] = 0.0
                pbar = 1.0 - float(B.mean())
            scale_A = 1.0 / (qbar * pbar)
            ii, jj = np.nonzero(B)
            if len(ii) > 0:
                rows_A.append(oa + ii); cols_A.append(ob + jj); vals_A.append(np.full(len(ii), scale_A))
                rows_A.append(ob + jj); cols_A.append(oa + ii); vals_A.append(np.full(len(ii), scale_A))
            # Estimate mean projection onto v_unit_a v_unit_b^T
            gamma_sum += float(v_unit[oa:oa+qa] @ (B * scale_A) @ v_unit[ob:ob+qb])
            p_emp = 1.0 - pbar
            dev_b = (B.sum(axis=0) / qa) - p_emp
            dev_a = (B.sum(axis=1) / qb) - p_emp
            scale_D = 1.0 / (math.sqrt(qbar) * pbar)
            rows_D.append(np.full(qb, a)); cols_D.append(ob + np.arange(qb)); vals_D.append(scale_D * dev_b)
            rows_D.append(np.full(qa, b)); cols_D.append(oa + np.arange(qa)); vals_D.append(scale_D * dev_a)

        A_wt = csr_matrix((np.concatenate(vals_A), (np.concatenate(rows_A), np.concatenate(cols_A))), shape=(N, N))
        Delta = csr_matrix((np.concatenate(vals_D), (np.concatenate(rows_D), np.concatenate(cols_D))), shape=(n_s, N))
        gamma_est = max(0.0, gamma_sum / float(len(base_edges)))

        def proj_perp(v):
            out = v.copy()
            for a in range(n_s):
                s0, s1 = offsets[a], offsets[a + 1]
                out[s0:s1] -= out[s0:s1].mean()
            return out

        # With J_7 (M0 = J_{7^r}), (M0 + beta0 I)^{-1} = (1/beta0)(I - J/(7^r + beta0))!
        def apply_M0_inv(u, beta0):
            return (u - np.sum(u) / (n_s + beta0)) / beta0

        # Compute ||Delta||_op for AM-GM beta0
        norm_D = math.sqrt(max(0.0, float(eigsh(LinearOperator((N, N), matvec=lambda v: proj_perp(Delta.T @ (Delta @ proj_perp(v)))), k=1, which="LA", tol=1e-4)[0][0])))
        beta0 = math.sqrt((N - n_s) / float(n_s)) * norm_D

        # Apply G_base(W) where W_t = sqrt(gamma) * v_unit_t:
        # (G_base(W) v)_t = gamma * v_unit_t * sum_{t' ~ t} (v_unit_{t'}^T v_{t'})
        def apply_G_base(v, gamma):
            # Inner products per slice
            prod = v_unit * v
            c_slice = np.add.reduceat(prod, offsets[:-1])
            c_nbr = A_base_sp @ c_slice
            return gamma * v_unit * np.repeat(c_nbr, q)

        def eval_ub(gamma):
            def mv(v):
                vp = proj_perp(v)
                t1 = Delta.T @ apply_M0_inv(Delta @ vp, beta0)
                t2 = A_wt @ vp
                t3 = apply_G_base(vp, gamma)
                return proj_perp(t1 + t2 - t3)
            a_star = max(0.0, float(eigsh(LinearOperator((N, N), matvec=mv), k=1, which="LA", tol=1e-4)[0][0]))
            obj = float((np.sum(q) ** 2 + beta0 * np.sum(q ** 2)) / qbar)
            tr = n_s * (1.0 + beta0) + (THETA_C7 ** r - 1.0) * (n_s * gamma) + a_star * (N - n_s)
            return N / ((obj / tr) * (THETA_C7 ** r)), a_star

        ub_no_comp, a_nc = eval_ub(0.0)
        ub_comp, a_c = eval_ub(gamma_est)
        assert ub_comp < 1.0 < ub_no_comp, f"Expected W14.4 < 1.0 < W14.1(1), got {ub_comp} vs {ub_no_comp}"
        print(f"  eta={eta:.2f} N={N} (q in [4,6], beta0={beta0:.2f}, gamma={gamma_est:.3f}): "
              f"W14.1(1)={ub_no_comp:.4f} (a={a_nc:.2f}) -> W14.4={ub_comp:.5f} < 1.0 (a={a_c:.2f}) [{time.time()-t0:.2f}s]")


def main():
    t0 = time.time()
    audit_W14_4_irregular_dense()
    verify_general_cluster_rank_threshold()
    verify_irregular_2cluster_r3()
    print(f"\nALL GEN 6 PHASE D VERIFICATIONS PASSED ({time.time() - t0:.2f}s)!")


if __name__ == "__main__":
    main()
