r"""
Socratic Step 16 — Track 3 (Strike 3B, Part 3):
EXACT B_3-Wedderburn Block-Diagonalized Anchored Dual-Fourier NPA_{1.5}^{tr} on C_7^3 (343v) & (C_7^c)^3 (343v)!
  - Uses exact analytic 10-irrep Wedderburn basis of B_3 = (Z_2)^3 \rtimes S_3 on Z_7^3:
    10 blocks of sizes [20, 4, 20, 10, 1, 8, 30, 18, 24, 12] (sum d_i * m_i = 343; max block = 30x30!).
  - Verifies exact Schur block-diagonalization error < 1e-13 against full 343x343 matrices!
  - Verifies exact classical 33-vertex IS of C_7^3 (and 8-vertex IS of (C_7^c)^3) to < 1e-13!
  - Dual-solver verified (CLARABEL + SCS) comparing Anchored Dual-Fourier NPA_{1.5}^{tr}(C_7^3)
    directly against Stage 29 Primal Tracial_NC(C_7^3) = 35.243657 and theta_7^3 = 36.517316!
"""
import itertools
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import cvxpy as cp

from strike3b_dual_fourier_npa import build_cayley_zqd, build_group_tables, build_automorphisms, reduce_word, canonical_word


def build_b3_wedderburn_blocks_z7_3(elems):
    """
    Build exact orthonormal bases Q_k (343 x m_k) for ONE representative copy of each of the
    10 real irreducible representations of B_3 on R^{Z_7^3}!
    Returns list of (name, irrep_dim, Q_k) where Q_k^T Q_k = I_{m_k} and for ANY B_3-invariant
    343x343 symmetric matrix M, M >= 0  <=>  Q_k^T M Q_k >= 0 for all k = 0..9!
    """
    N = 343
    assert len(elems) == N
    # 1D orthonormal parity basis on Z_7: E_+ (4 cols), E_- (3 cols)
    Ep = np.zeros((7, 4), dtype=float)
    Ep[0, 0] = 1.0
    for k in (1, 2, 3):
        Ep[k, k] = 1.0 / math.sqrt(2.0)
        Ep[7 - k, k] = 1.0 / math.sqrt(2.0)
    Em = np.zeros((7, 3), dtype=float)
    for k in (1, 2, 3):
        Em[k, k - 1] = 1.0 / math.sqrt(2.0)
        Em[7 - k, k - 1] = -1.0 / math.sqrt(2.0)
    assert np.max(np.abs(Ep.T @ Ep - np.eye(4))) < 1e-14
    assert np.max(np.abs(Em.T @ Em - np.eye(3))) < 1e-14
    assert np.max(np.abs(Ep.T @ Em)) < 1e-14

    def kron3(v0, v1, v2):
        return np.kron(np.kron(v0, v1), v2)

    blocks = []

    # --- Group 1: E_+^{\otimes 3} (dim 64 = 1*20 + 1*4 + 2*20) ---
    # (1a) Trivial (3): symmetric triples i <= j <= k in {0..3} (20)
    cols = []
    for i, j, k in itertools.combinations_with_replacement(range(4), 3):
        perms = set(itertools.permutations((i, j, k)))
        v = sum(kron3(Ep[:, a], Ep[:, b], Ep[:, c]) for a, b, c in perms)
        cols.append(v / np.linalg.norm(v))
    blocks.append(("+++_triv", 1, np.column_stack(cols)))

    # (1b) Sign (1,1,1): antisymmetric triples i < j < k in {0..3} (4)
    cols = []
    for i, j, k in itertools.combinations(range(4), 3):
        v = (kron3(Ep[:, i], Ep[:, j], Ep[:, k]) - kron3(Ep[:, i], Ep[:, k], Ep[:, j])
             + kron3(Ep[:, j], Ep[:, k], Ep[:, i]) - kron3(Ep[:, j], Ep[:, i], Ep[:, k])
             + kron3(Ep[:, k], Ep[:, i], Ep[:, j]) - kron3(Ep[:, k], Ep[:, j], Ep[:, i]))
        cols.append(v / np.linalg.norm(v))
    blocks.append(("+++_sign", 1, np.column_stack(cols)))

    # (1c) Standard (2,1) (first component: symmetric in coords (0,1), orthogonal to triv! dim 20):
    #      Basis of S^2(E_+) x E_+ (dim 10*4 = 40) minus triv (20) -> exact 20-dim orthonormal basis via SVD!
    s2_cols = []
    for i, j in itertools.combinations_with_replacement(range(4), 2):
        for k in range(4):
            if i == j:
                v = kron3(Ep[:, i], Ep[:, i], Ep[:, k])
            else:
                v = (kron3(Ep[:, i], Ep[:, j], Ep[:, k]) + kron3(Ep[:, j], Ep[:, i], Ep[:, k])) / math.sqrt(2.0)
            s2_cols.append(v)
    S2_mat = np.column_stack(s2_cols)  # 343 x 40, orthonormal!
    Q_triv = blocks[0][2]              # 343 x 20
    # Project out Q_triv from S2_mat:
    P_rem = S2_mat - Q_triv @ (Q_triv.T @ S2_mat)
    U_r, s_r, _ = np.linalg.svd(P_rem, full_matrices=False)
    keep = s_r > 1e-10
    assert int(np.sum(keep)) == 20
    blocks.append(("+++_std", 2, U_r[:, keep]))

    # --- Group 2: E_-^{\otimes 3} (dim 27 = 1*10 + 1*1 + 2*8) ---
    cols = []
    for i, j, k in itertools.combinations_with_replacement(range(3), 3):
        perms = set(itertools.permutations((i, j, k)))
        v = sum(kron3(Em[:, a], Em[:, b], Em[:, c]) for a, b, c in perms)
        cols.append(v / np.linalg.norm(v))
    blocks.append(("---_triv", 1, np.column_stack(cols)))

    cols = []
    for i, j, k in itertools.combinations(range(3), 3):
        v = (kron3(Em[:, i], Em[:, j], Em[:, k]) - kron3(Em[:, i], Em[:, k], Em[:, j])
             + kron3(Em[:, j], Em[:, k], Em[:, i]) - kron3(Em[:, j], Em[:, i], Em[:, k])
             + kron3(Em[:, k], Em[:, i], Em[:, j]) - kron3(Em[:, k], Em[:, j], Em[:, i]))
        cols.append(v / np.linalg.norm(v))
    blocks.append(("---_sign", 1, np.column_stack(cols)))

    s2m_cols = []
    for i, j in itertools.combinations_with_replacement(range(3), 2):
        for k in range(3):
            if i == j:
                v = kron3(Em[:, i], Em[:, i], Em[:, k])
            else:
                v = (kron3(Em[:, i], Em[:, j], Em[:, k]) + kron3(Em[:, j], Em[:, i], Em[:, k])) / math.sqrt(2.0)
            s2m_cols.append(v)
    S2m = np.column_stack(s2m_cols)  # 343 x 18
    Q_triv_m = blocks[3][2]          # 343 x 10
    P_rem_m = S2m - Q_triv_m @ (Q_triv_m.T @ S2m)
    U_rm, s_rm, _ = np.linalg.svd(P_rem_m, full_matrices=False)
    keep_m = s_rm > 1e-10
    assert int(np.sum(keep_m)) == 8
    blocks.append(("---_std", 2, U_rm[:, keep_m]))

    # --- Group 3: 1 odd coord (fix odd in coord 2: E_+ (x) E_+ (x) E_-, irrep dim 3!) ---
    # (3a) S^2(E_+) (x) E_- (dim 10 * 3 = 30)
    cols = []
    for i, j in itertools.combinations_with_replacement(range(4), 2):
        for k in range(3):
            if i == j:
                v = kron3(Ep[:, i], Ep[:, i], Em[:, k])
            else:
                v = (kron3(Ep[:, i], Ep[:, j], Em[:, k]) + kron3(Ep[:, j], Ep[:, i], Em[:, k])) / math.sqrt(2.0)
            cols.append(v)
    blocks.append(("++-_sym", 3, np.column_stack(cols)))

    # (3b) Lambda^2(E_+) (x) E_- (dim 6 * 3 = 18)
    cols = []
    for i, j in itertools.combinations(range(4), 2):
        for k in range(3):
            v = (kron3(Ep[:, i], Ep[:, j], Em[:, k]) - kron3(Ep[:, j], Ep[:, i], Em[:, k])) / math.sqrt(2.0)
            cols.append(v)
    blocks.append(("++-_anti", 3, np.column_stack(cols)))

    # --- Group 4: 2 odd coords (fix even in coord 0: E_+ (x) E_- (x) E_-, irrep dim 3!) ---
    # (4a) E_+ (x) S^2(E_-) (dim 4 * 6 = 24)
    cols = []
    for i in range(4):
        for j, k in itertools.combinations_with_replacement(range(3), 2):
            if j == k:
                v = kron3(Ep[:, i], Em[:, j], Em[:, j])
            else:
                v = (kron3(Ep[:, i], Em[:, j], Em[:, k]) + kron3(Ep[:, i], Em[:, k], Em[:, j])) / math.sqrt(2.0)
            cols.append(v)
    blocks.append(("+--_sym", 3, np.column_stack(cols)))

    # (4b) E_+ (x) Lambda^2(E_-) (dim 4 * 3 = 12)
    cols = []
    for i in range(4):
        for j, k in itertools.combinations(range(3), 2):
            v = (kron3(Ep[:, i], Em[:, j], Em[:, k]) - kron3(Ep[:, i], Em[:, k], Em[:, j])) / math.sqrt(2.0)
            cols.append(v)
    blocks.append(("+--_anti", 3, np.column_stack(cols)))

    # Verify total dimension and pairwise orthogonality!
    tot_dim = sum(d * Q.shape[1] for _, d, Q in blocks)
    assert tot_dim == 343, f"Dim mismatch {tot_dim}"
    for _, _, Q in blocks:
        assert np.max(np.abs(Q.T @ Q - np.eye(Q.shape[1]))) < 1e-13
    return blocks


def run_c7_3_anchored(name, complement=False, IS_witness=None):
    t0 = time.time()
    elems, idx, E = build_cayley_zqd(7, 3, complement=False)
    if complement:
        # Build (C_7^c)^{\boxtimes 3}: edge iff all 3 coords in {0, 2, 3, 4, 5}, not (0,0,0)!
        E = [i for i, e in enumerate(elems)
             if i != 0 and all((c == 0) or (min(c, 7 - c) >= 2) for c in e)]
    N = 343
    add_tab, sub_tab, neg_tab, Chi = build_group_tables(elems, idx, 7)
    aut_perms, _ = build_automorphisms(elems, idx, E, 7, 3, aut_mode="Bd")
    assert len(aut_perms) == 48

    # Enumerate all length <= 3 word orbits (0,), (0, a), (0, a, b) cleanly with cache!
    orbit_id = {}
    orbits = []
    raw_cache = {}
    def get_oid(w):
        rw = reduce_word(w)
        if len(rw) <= 1:
            if (0,) not in orbit_id:
                orbit_id[(0,)] = 0
                orbits.append((0,))
            return 0
        b0 = rw[0]
        sw = tuple(int(sub_tab[x, b0]) for x in rw)
        oid = raw_cache.get(sw)
        if oid is None:
            key = canonical_word(sw, sub_tab, aut_perms)
            oid = orbit_id.get(key)
            if oid is None:
                oid = len(orbits)
                orbit_id[key] = oid
                orbits.append(key)
            for p in aut_perms:
                raw_cache[tuple(int(p[x]) for x in sw)] = oid
        return oid

    assert get_oid((0,)) == 0
    G0_oid = np.zeros((N, N), dtype=int)
    K2_oid = np.zeros((N, N), dtype=int)
    for a in range(N):
        for b in range(N):
            G0_oid[a, b] = get_oid((0, a, b))
            K2_oid[a, b] = get_oid((0, int(sub_tab[b, a])))
    g2_oid = G0_oid[0, :].copy()
    n_vars = len(orbits)

    # Build exact L0 and Ls equations on u = (0,) and u = (0, a) for the 19 nonzero B_3-reps a!
    u_list = [(0,)]
    seen_a = set()
    for a in range(1, N):
        rep = min(int(p[a]) for p in aut_perms)
        if rep not in seen_a:
            seen_a.add(rep)
            u_list.append((0, rep))
    assert len(u_list) == 20  # 1 + 19 nonzero B_3 orbits!

    E_half = []
    e_seen = set()
    for s in E:
        if s not in e_seen:
            E_half.append(s)
            e_seen.add(s)
            e_seen.add(int(neg_tab[s]))

    M_L0_lhs = np.zeros((len(u_list), n_vars), dtype=float)
    M_L0_rhs_oid = np.zeros(len(u_list), dtype=int)
    raw_Ls_rows = []
    for ui, u in enumerate(u_list):
        M_L0_rhs_oid[ui] = get_oid(u)
        oids_xi = [get_oid((xi,) + u) for xi in range(N)]
        for oid in oids_xi:
            M_L0_lhs[ui, oid] += 1.0 / N
        for s in E_half:
            chi_s = Chi[:, s]
            row_re = np.zeros(n_vars, dtype=float)
            row_im = np.zeros(n_vars, dtype=float)
            for xi, oid in enumerate(oids_xi):
                row_re[oid] += chi_s[xi].real
                row_im[oid] += chi_s[xi].imag
            if np.max(np.abs(row_re)) > 1e-11:
                raw_Ls_rows.append(row_re)
            if np.max(np.abs(row_im)) > 1e-11:
                raw_Ls_rows.append(row_im)

    A_ls = np.vstack(raw_Ls_rows)
    _, S_s, Vt_s = np.linalg.svd(A_ls, full_matrices=(A_ls.shape[0] < A_ls.shape[1]))
    rk_ls = int(np.sum(S_s > 1e-10 * S_s[0]))
    N_ls = Vt_s[rk_ls:, :].T
    L0_lhs_proj = M_L0_lhs @ N_ls
    L0_rhs_proj = N_ls[M_L0_rhs_oid, :]
    e0_proj = N_ls[0:1, :]

    def affine_sub(lam):
        gamma = 1.0 / lam
        A_sm = np.vstack([e0_proj, L0_lhs_proj - gamma * L0_rhs_proj])
        b_sm = np.zeros(A_sm.shape[0])
        b_sm[0] = gamma
        U, S, Vt = np.linalg.svd(A_sm, full_matrices=(A_sm.shape[0] < A_sm.shape[1]))
        rk = int(np.sum(S > 1e-10 * S[0]))
        w0 = Vt[:rk, :].T @ ((U[:, :rk].T @ b_sm) / S[:rk])
        Nw = Vt[rk:, :].T
        eq_err = float(np.max(np.abs(A_sm @ w0 - b_sm)))
        return N_ls @ w0, N_ls @ Nw, eq_err

    blocks = build_b3_wedderburn_blocks_z7_3(elems)

    # Verify Wedderburn exactness on a random B_3-invariant vector v!
    rng = np.random.default_rng(123)
    v_rand = rng.standard_normal(n_vars)
    G0_full = v_rand[G0_oid]
    ev_full = np.sort(np.linalg.eigvalsh(G0_full))
    ev_blks = []
    for _, mult, Q in blocks:
        ev_b = np.linalg.eigvalsh(Q.T @ G0_full @ Q)
        for _ in range(mult):
            ev_blks.extend(ev_b.tolist())
    spec_err = float(np.max(np.abs(ev_full - np.sort(ev_blks))))
    assert spec_err < 1e-11, f"Wedderburn spec_err={spec_err}"

    _, Nz_test, _ = affine_sub(10.0)
    print(f"\n[Build B3-Wedderburn Anchored-1.5 {name}] N=343, n_vars={n_vars}, Ls_rk={rk_ls}, "
          f"dim(z)={Nz_test.shape[1]}, Wedderburn spec_err={spec_err:.2e} ({time.time()-t0:.2f}s)", flush=True)

    # Unit test classical IS witness!
    if IS_witness is not None:
        lam_w = len(IS_witness)
        gam_w = 1.0 / lam_w
        I_arr = np.array(IS_witness, dtype=float)
        E_arr = np.array(elems, dtype=float)
        V = np.exp(1j * (2.0 * np.pi / 7.0) * (E_arr @ I_arr.T)) / math.sqrt(lam_w)
        G = np.conj(V) @ V.T
        v_w = np.zeros(n_vars)
        for oid, key in enumerate(orbits):
            vals = []
            for p in aut_perms:
                w = [int(p[x]) for x in key]
                if len(w) == 1:
                    vals.append(gam_w)
                else:
                    prod = gam_w
                    for k in range(len(w)):
                        prod *= G[w[k], w[(k + 1) % len(w)]]
                    vals.append(prod.real)
            v_w[oid] = float(np.mean(vals))
        v0_w, Nz_w, eq0_w = affine_sub(float(lam_w))
        proj_err = float(np.max(np.abs((v_w - v0_w) - Nz_w @ (Nz_w.T @ (v_w - v0_w)))))
        G0_w = v_w[G0_oid]
        K2_w = v_w[K2_oid]
        g2_w = v_w[g2_oid]
        me_w = 1e9
        for bi, (bname, _, Q) in enumerate(blocks):
            B0 = Q.T @ G0_w @ Q
            B1 = Q.T @ (K2_w - G0_w) @ Q
            me_w = min(me_w, float(np.linalg.eigvalsh(B0).min()))
            if bi == 0:
                bv = Q.T @ (gam_w - g2_w)
                B1b = np.zeros((B1.shape[0] + 1, B1.shape[0] + 1))
                B1b[0, 0] = 1.0 - gam_w
                B1b[0, 1:] = bv
                B1b[1:, 0] = bv
                B1b[1:, 1:] = B1
                me_w = min(me_w, float(np.linalg.eigvalsh(B1b).min()))
            else:
                me_w = min(me_w, float(np.linalg.eigvalsh(B1).min()))
        print(f"  [Unit Test IS |I|={lam_w}] eq_err0={eq0_w:.2e}, subspace_err={proj_err:.2e}, min_eig={me_w:.2e}")
        assert eq0_w < 1e-11 and proj_err < 1e-11 and me_w > -1e-11

    # Precompute block basis contractions ONCE per orbit oid?
    # Better: for each block k (size m_k <= 30), compute B0_oid[k][oid] = Q_k^T (indicator_oid on G0_oid) Q_k!
    # Wait: computing via sparse indicator takes 0.5s total for all 10 blocks & n_vars ~ 800!
    t1 = time.time()
    blk_G0 = []
    blk_G1 = []
    # Map each oid -> list of (a, b) pairs in G0_oid and K2_oid!
    # Actually vectorized: for each block Q (343 x mk), for a given matrix M(oid), we can compute
    #   (Q^T M_oid Q)_{r, s} = sum_{(a,b): oid(a,b)=o} Q[a, r] Q[b, s]  (exact outer-product bincount!)
    # Even simpler and 100% bug-free: use np.add.at on (n_vars, mk, mk) for all 343x343 entries -> 117k entries!
    for bi, (bname, mult, Q) in enumerate(blocks):
        mk = Q.shape[1]
        # Compute outer products only for distinct oids? Loop over a in 0..342:
        # For fixed a, G0_oid[a, :] maps b -> oid; Q[a, :] is length mk!
        # Accumulate row-wise: sum_{b: oid(a,b)=o} Q[b, :] gives S_a[o, :] (fast!), then outer with Q[a, :]!
        # Wait: even simpler, Q is small (343 x 30), n_vars ~ 800 -> direct accumulation via sparse CSC (343*343, n_vars) or loop over oids!
        # Vectorized: for each oid, mask = (G0_oid == oid) is too slow (800 x 117k). Instead pre-group indices by oid!
        pass

    g0_by_oid = [[] for _ in range(n_vars)]
    k2_by_oid = [[] for _ in range(n_vars)]
    for a in range(N):
        for b in range(N):
            g0_by_oid[G0_oid[a, b]].append((a, b))
            k2_by_oid[K2_oid[a, b]].append((a, b))
    g0_arr = [(np.array([p[0] for p in lst], dtype=int), np.array([p[1] for p in lst], dtype=int)) for lst in g0_by_oid]
    k2_arr = [(np.array([p[0] for p in lst], dtype=int), np.array([p[1] for p in lst], dtype=int)) for lst in k2_by_oid]

    for bi, (bname, mult, Q) in enumerate(blocks):
        mk = Q.shape[1]
        M_g0 = np.zeros((mk * mk, n_vars), dtype=float)
        M_g1 = np.zeros((mk * mk, n_vars), dtype=float)
        for oid in range(n_vars):
            ia, ib = g0_arr[oid]
            if len(ia) > 0:
                B = Q[ia, :].T @ Q[ib, :]
                M_g0[:, oid] = (0.5 * (B + B.T)).ravel()
            ja, jb = k2_arr[oid]
            if len(ja) > 0:
                B2 = Q[ja, :].T @ Q[jb, :]
                M_g1[:, oid] = (0.5 * (B2 + B2.T)).ravel()
        blk_G0.append(M_g0)
        blk_G1.append(M_g1 - M_g0)

    # Border vector for bi == 0: Q_0^T @ (gamma - g2)
    Q0 = blocks[0][2]  # 343 x 20
    S_g2 = np.zeros((N, n_vars), dtype=float)
    for a in range(N):
        S_g2[a, g2_oid[a]] += 1.0
    Q0_g2 = Q0.T @ S_g2         # (20, n_vars)
    Q0_ones = Q0.T @ np.ones(N) # (20,)
    print(f"  [Precomputed 10 Wedderburn blocks in {time.time()-t1:.2f}s]", flush=True)

    two_oids = sorted(set(int(o) for o in g2_oid if o > 0))

    def check_feas(lam, solver_name="CLARABEL"):
        gamma = 1.0 / lam
        v0, Nz, eq_err = affine_sub(lam)
        if eq_err > 1e-7:
            return "LINEAR_INFEASIBLE", float("inf"), eq_err
        dz = Nz.shape[1]
        z = cp.Variable(dz)
        t = cp.Variable(nonneg=True)
        v_expr = v0 + Nz @ z
        cons = [v_expr <= gamma, v_expr >= -gamma, v_expr[two_oids] >= -t]
        for bi, (bname, _, Q) in enumerate(blocks):
            mk = Q.shape[1]
            B0_0 = (blk_G0[bi] @ v0).reshape(mk, mk)
            B0_z = blk_G0[bi] @ Nz
            cons.append(B0_0 + cp.reshape(B0_z @ z, (mk, mk), order='C') + t * np.eye(mk) >> 0)

            B1_0 = (blk_G1[bi] @ v0).reshape(mk, mk)
            B1_z = blk_G1[bi] @ Nz
            B1_expr = B1_0 + cp.reshape(B1_z @ z, (mk, mk), order='C')
            if bi == 0:
                b0_vec = gamma * Q0_ones - Q0_g2 @ v0
                bz_mat = -(Q0_g2 @ Nz)
                b_expr = cp.reshape(b0_vec + bz_mat @ z, (mk, 1), order='C')
                B1b = cp.bmat([[np.array([[1.0 - gamma]]), b_expr.T], [b_expr, B1_expr]])
                cons.append(B1b + t * np.eye(mk + 1) >> 0)
            else:
                cons.append(B1_expr + t * np.eye(mk) >> 0)

        prob = cp.Problem(cp.Minimize(t), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            if solver_name == "CLARABEL":
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
            else:
                prob.solve(solver=cp.SCS, eps=1e-6, max_iters=40000)
        tv = float(t.value) if t.value is not None else float("nan")
        me = float("nan")
        if z.value is not None:
            vs = v0 + Nz @ z.value
            me = 1e9
            for bi, (_, _, Q) in enumerate(blocks):
                mk = Q.shape[1]
                B0 = (blk_G0[bi] @ vs).reshape(mk, mk)
                B1 = (blk_G1[bi] @ vs).reshape(mk, mk)
                me = min(me, float(np.linalg.eigvalsh(0.5*(B0+B0.T)).min()))
                if bi == 0:
                    bv = gamma * Q0_ones - Q0_g2 @ vs
                    B1b = np.zeros((mk + 1, mk + 1))
                    B1b[0, 0] = 1.0 - gamma
                    B1b[0, 1:] = bv
                    B1b[1:, 0] = bv
                    B1b[1:, 1:] = 0.5 * (B1 + B1.T)
                    me = min(me, float(np.linalg.eigvalsh(B1b).min()))
                else:
                    me = min(me, float(np.linalg.eigvalsh(0.5*(B1+B1.T)).min()))
        return prob.status, tv, me

    t7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    lo = 8.0 if complement else 33.0
    hi = ((7.0 / t7) ** 3) if complement else (t7 ** 3)
    # Scan checkpoints first!
    pts = [8.0, 8.5, 8.95, 8.99, 9.10, 9.25, hi] if complement else [33.0, 34.5, 35.24, 35.5, 36.0, hi]
    for pt in pts:
        st, tv, ev = check_feas(pt, "CLARABEL")
        print(f"    [{name} CLARABEL] lam={pt:8.4f}: t={tv:.3e} (eig={ev:.2e}, {st})", flush=True)
    # Bisect exact boundary!
    a, b = lo, hi
    _, t_hi, _ = check_feas(hi, "CLARABEL")
    if t_hi > 1e-5:
        while b - a > 0.01:
            mid = 0.5 * (a + b)
            _, tv, _ = check_feas(mid, "CLARABEL")
            if tv < 1e-5:
                a = mid
            else:
                b = mid
        st_s1, t_s1, _ = check_feas(a, "SCS")
        st_s2, t_s2, _ = check_feas(min(hi, b + 0.02), "SCS")
        print(f"  >>> Anchored1.5({name}) = {0.5*(a+b):.5f} (root={((0.5*(a+b))**(1/3)):.6f}) "
              f"[CLARABEL ({a:.4f}, {b:.4f}) | SCS lo t={t_s1:.2e}, hi t={t_s2:.2e}] vs th^3={hi:.5f}", flush=True)
    else:
        print(f"  >>> Anchored1.5({name}) = {hi:.5f} (COLLAPSES TO THETA^3!)", flush=True)


def main():
    p = Path('/home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track2/s36_2_receipts.json')
    with p.open('r', encoding='utf-8') as f:
        d = json.load(f)
    w3 = [tuple(int(c) for c in row) for row in d['wp21_verified_raw_witnesses']['d3_cyc_[3,1,6]_alpha33_OPT']['words']]
    run_c7_3_anchored("C_7^3", complement=False, IS_witness=w3)
    w3c = list(itertools.product([0, 1], repeat=3))
    run_c7_3_anchored("(C_7^c)^3", complement=True, IS_witness=w3c)


if __name__ == "__main__":
    main()
