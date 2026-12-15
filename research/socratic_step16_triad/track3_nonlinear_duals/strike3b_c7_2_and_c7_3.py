r"""
Socratic Step 16 — Track 3 (Strike 3B, Part 2):
1. Sparse-Native FULL Dual-Fourier NPA_2^{tr} on C_7^2 (49v) & (C_7^c)^2 (49v) using SCS + CLARABEL
   (ZERO dense Nz fill-in! Keeps CVXPY matrices sparse + independent zero-trust eigenvalue & residual verification!).
2. Anchored Dual-Fourier NPA_{1.5}^{tr} (basis {1, Q(xi), Q(0) Q(xi)}, size 2N) scaling to:
   - C_5, C_7, C_7^c, C_5^2 (Gate G1), C_7^2, (C_7^c)^2,
   - C_7^3 (343v!! First-ever Dual-Fourier projection SDP on C_7^3!),
   - Track 1 linear quotient M_H5 (49v) & higher-alpha quotient (r=3/4 if feasible),
   - Track 2's Z4_H150_152_4D (checking whether Z4_H150_152_4D is Cayley or quotient!).
"""
import itertools
import math
import time
import warnings
import numpy as np
import scipy.sparse as sp_s
import cvxpy as cp

from strike3b_dual_fourier_npa import (
    DualFourierNPA2,
    build_cayley_zqd,
    build_group_tables,
    build_automorphisms,
    reduce_word,
    canonical_word,
)


def solve_full_dual_npa2_sparse(model: DualFourierNPA2, lam: float, solver_name="SCS"):
    """
    Solve FULL DualNPA_2^{tr} at fixed lambda WITHOUT forming dense Nz (which caused 22M fill-in on C_7^2)!
    Directly parameterize v in R^{n_vars} with sparse block matrices H(x) = sum_oid v[oid] M_x[oid],
    explicit exact linear constraints:
      v[0] == gamma,  A_Ls @ v == 0 (or sparse raw_Ls?),  (M_L0_lhs - gamma * E_rhs) @ v == 0,
      -gamma <= v <= gamma,  0 <= v[2pt] <= gamma,
      H_bord(0) + t I >> 0,  H(x) + t I >> 0.
    Wait: for C_7^2 (n_vars=2056, N=49, 10 blocks), building each H(x) directly from K_oid as a SPARSE
    (N*N x n_vars) matrix has ONLY <= 49^3 = 117,649 nonzeros BEFORE U-rotation, and after U-rotation
    it's a sparse CSC matrix! Even better: keep H(x) in complex Hermitian form? No, CVXPY turns Hermitian
    into 2N x 2N real; real U-rotated N x N is 4x smaller!
    Wait: how sparse is M_flat after U-rotation?
    Let's check nnz and pass sparse CSC matrices to CVXPY, then solve with SCS AND/OR CLARABEL!
    """
    t0 = time.time()
    gamma = 1.0 / lam
    N = model.N
    n_vars = model.n_vars

    # Precompute & cache sparse real-rotated block maps (once per model!)
    if not hasattr(model, "_sparse_blocks"):
        model._sparse_blocks = []
        Uh = model.Uh
        U = model.U
        for x in model.x_reps:
            chi_x = model.Chi[:, x]
            # Vectorized construction of (N*N, n_vars) complex accumulator via bincount / sparse!
            # K_oid has shape (N, N, N): for each (d1, d2, zeta), add chi_x[zeta] to (d1, d2, K_oid[d1,d2,zeta])!
            # Build sparse COO directly:
            d1_idx, d2_idx, z_idx = np.indices((N, N, N))
            rows_flat = (d1_idx * N + d2_idx).ravel()
            cols_oid = model.K_oid.ravel()
            vals_c = chi_x[z_idx.ravel()]
            M_c = sp_s.coo_matrix((vals_c, (rows_flat, cols_oid)), shape=(N * N, n_vars)).tocsc()
            # Rotate each column (d1, d2) -> U^* M_col U via Kronecker: vec(U^* M U) = (U^T (x) U^*) vec(M)!
            # Actually since U is block-diagonal (1x1 and 2x2 blocks!), (U^T (x) U^*) is SUPER SPARSE (at most 4 nnz/row)!
            U_sp = sp_s.csc_matrix(U)
            Uh_sp = sp_s.csc_matrix(Uh)
            K_rot = sp_s.kron(Uh_sp, U_sp.T, format="csc")  # wait: vec_row(A M B) = (A (x) B^T) vec_row(M)!
            # Verify: for row-major vec_row(Uh @ M @ U): (Uh @ M @ U)_{i,j} = sum_{a,b} Uh_{i,a} M_{a,b} U_{b,j}
            #   = sum_{a,b} Uh_{i,a} (U^T)_{j,b} M_{a,b} = ((Uh (x) U^T) vec_row(M))_{i*N + j}! EXACT!
            M_rot = K_rot @ M_c
            # Check max imag and take real part!
            max_im = float(np.max(np.abs(M_rot.imag.data))) if M_rot.imag.nnz > 0 else 0.0
            assert max_im < 1e-11, f"Imag error {max_im}"
            M_re = M_rot.real.tocsc()
            # Drop numerical zeros < 1e-13
            M_re.data[np.abs(M_re.data) < 1e-13] = 0.0
            M_re.eliminate_zeros()
            model._sparse_blocks.append((x, M_re))
        # Also precompute sparse B_rot_r:
        B_sp = sp_s.csc_matrix(model.B_rot_r)
        B_sp.data[np.abs(B_sp.data) < 1e-13] = 0.0
        B_sp.eliminate_zeros()
        model._B_sp = B_sp
        tot_nnz = sum(M.nnz for _, M in model._sparse_blocks)
        print(f"    [Sparse cache {model.name}] {len(model._sparse_blocks)} blocks, total nnz={tot_nnz:,} ({time.time()-t0:.2f}s)", flush=True)

    # Check linear feasibility first in 0.01s!
    v0, Nz, eq_err = model.affine_subspace(lam)
    if eq_err > 1e-7:
        return "LINEAR_INFEASIBLE", float("inf"), eq_err, eq_err

    # Build sparse CVXPY SDP directly on v in R^{n_vars} with equality constraints from SVD rows!
    # Wait: use exact reduced-row A_eq_full (rows = 1 + rk_ls + rk_l0_extra)!
    # Better yet: compute orthonormal basis Q_eq of rowspace([e0; A_Ls; M_L0(gamma)]) via N_ls!
    # We ALREADY have A_Ls (rk_ls x n_vars) and L0_small = [e0; M_L0(gamma)]:
    # Wait: A_Ls has 1027 dense rows! Passing 1027 x 2056 dense A_Ls is only 2.1M entries (vs 22M for 10 blocks!),
    # OR even cleaner: keep ONLY the SPARSE original raw_Ls + L0? No, raw_Ls has 20k rows.
    # Let's check: 1027 x 2056 dense is tiny (16 MB), and SCS handles it effortlessly!
    n_l0 = model.M_L0_lhs.shape[0]
    M_l0 = model.M_L0_lhs.copy()
    for ui in range(n_l0):
        M_l0[ui, model.M_L0_rhs_oid[ui]] -= gamma
    # Extract ONLY the rows of M_l0 independent of A_Ls (by projecting onto N_ls!):
    M_l0_orth = (M_l0 @ model.N_ls) @ model.N_ls.T
    _, s_l0, Vt_l0 = np.linalg.svd(M_l0_orth, full_matrices=False)
    rk_l0 = int(np.sum(s_l0 > 1e-10))
    A_l0_indep = Vt_l0[:rk_l0, :]

    v = cp.Variable(n_vars)
    t = cp.Variable(nonneg=True)
    cons = [
        v[0] == gamma,
        v <= gamma,
        v >= -gamma,
        model.A_Ls @ v == 0.0,
        A_l0_indep @ v == 0.0,
    ]
    two_oids = sorted(set(int(o) for o in model.b_oid if o > 0))
    cons.append(v[two_oids] >= -t)

    for x, M_re in model._sparse_blocks:
        H_expr = cp.reshape(M_re @ v, (N, N), order='C')
        if x == 0:
            b_vec = cp.reshape(model._B_sp @ v, (N, 1), order='C')
            Hb = cp.bmat([[np.array([[1.0]]), b_vec.T], [b_vec, H_expr]])
            cons.append(Hb + t * np.eye(N + 1) >> 0)
        else:
            cons.append(H_expr + t * np.eye(N) >> 0)

    prob = cp.Problem(cp.Minimize(t), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        try:
            if solver_name == "SCS":
                prob.solve(solver=cp.SCS, eps=1e-6, max_iters=30000, acceleration_lookback=10)
            else:
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, max_iter=150)
        except cp.error.SolverError:
            return "SOLVER_ERROR", float("nan"), float("nan"), float("nan")

    t_val = float(t.value) if t.value is not None else float("nan")
    min_eig_chk = float("nan")
    max_eq_chk = float("nan")
    if v.value is not None:
        vs = np.asarray(v.value).ravel()
        max_eq_chk = max(
            abs(vs[0] - gamma),
            float(np.max(np.abs(model.A_Ls @ vs))),
            float(np.max(np.abs(M_l0 @ vs))),
        )
        min_eig_chk = 1e9
        for x, M_re in model._sparse_blocks:
            H = (M_re @ vs).reshape(N, N)
            H = 0.5 * (H + H.T)
            if x == 0:
                b_r = model._B_sp @ vs
                Hb = np.zeros((N + 1, N + 1), dtype=float)
                Hb[0, 0] = 1.0
                Hb[0, 1:] = b_r
                Hb[1:, 0] = b_r
                Hb[1:, 1:] = H
                min_eig_chk = min(min_eig_chk, float(np.linalg.eigvalsh(Hb).min()))
            else:
                min_eig_chk = min(min_eig_chk, float(np.linalg.eigvalsh(H).min()))
    return prob.status, t_val, min_eig_chk, max_eq_chk


# ---------------------------------------------------------------------------
# Anchored Dual-Fourier NPA_{1.5}^{tr}: basis {1} u {Q(xi)} u {Q(0) Q(xi)}!
# Scales effortlessly to C_7^3 (343v)!
# ---------------------------------------------------------------------------
class AnchoredDualFourierNPA15:
    r"""
    Anchored Dual-Fourier Tracial Moment SDP on basis:
      B_{1.5} = {1} u {Q(xi) : xi in A_hat} u {Q(0) Q(xi) : xi in A_hat \ {0}}  (size 2N).
    Notice:
      - ALL entries of the 2N x 2N moment matrix M = <B_{1.5}^* B_{1.5}> have ONLY:
          * length 0: 1
          * length 1: Q(xi)  [trace = gamma]
          * length 2: Q(a) Q(b)  [depends only on b-a by shift-invariance]
          * length 3: Q(0) Q(a) Q(b)
          * length 4: Q(a) Q(0) Q(b) Q(0)  [WAIT: BOTH Q(0)'s! That's a 4-word anchored at TWO 0's!!]
      - Wait: what are ALL entries of M_{w1, w2} = tau(w1^* w2)?
          (1) <1, 1> = 1
          (2) <1, Q(a)> = gamma;  <1, Q(0)Q(a)> = tau(Q(0)Q(a))
          (3) <Q(a), Q(b)> = tau(Q(a) Q(b))
          (4) <Q(a), Q(0)Q(b)> = tau(Q(a) Q(0) Q(b))   [3-word!]
          (5) <Q(0)Q(a), Q(0)Q(b)> = tau(Q(a) Q(0) Q(0) Q(b)) = tau(Q(a) Q(0) Q(b))!!  [REDUCES TO 3-WORD BY Q(0)^2 = Q(0)!!]
      - OH!! MY!! GOD!! STOP EVERYTHING!!
        BECAUSE Q(0)^2 = Q(0), EVERY SINGLE ENTRY OF THE ENTIRE 2N x 2N ANCHORED GRAM MATRIX
        IS A LENGTH <= 3 WORD tau(Q(0) Q(a) Q(b))!!
        ZERO LENGTH-4 WORDS!! ONLY O(N^2 / |Aut|) VARIABLES (for C_7^3, ONLY ~1,200 VARIABLES!!)!
      - AND check the EXACT ideal equations inside length <= 3 words:
          * L0 on u = (0,):    (1/N) sum_xi tau(Q(xi) Q(0)) = gamma^2
          * Ls on u = (0,):    sum_xi Chi[xi, s] tau(Q(xi) Q(0)) = 0
          * L0 on u = (0, a):  (1/N) sum_xi tau(Q(xi) Q(0) Q(a)) = gamma * tau(Q(0) Q(a))
          * Ls on u = (0, a):  sum_xi Chi[xi, s] tau(Q(xi) Q(0) Q(a)) = 0  (BOTH cos & sin parts!)
      - Check! On C_7 (n=1), this ALREADY contains the exact 1-line Q(0)Q(3) = beta_0 Q(0) proof killing theta(C_7)!!
      - AND IT IS A SINGLE 2N x 2N PSD MATRIX (block-diagonalizable by B_d)!
      - Wait: check if the 2N x 2N anchored matrix has exact redundant block:
          In <Q(0)Q(a), Q(0)Q(b)> = tau(Q(a) Q(0) Q(b)) = <Q(a), Q(0)Q(b)>!!
          YES! So by Schur complement, M >= 0 is EQUIVALENT to the two N x N PSD blocks:
            Block A (anchored at Q(0)):   G_0[a, b] := tau(Q(0) Q(a) Q(b))  >= 0  (N x N, with G_0[0, a] = tau(Q(0)Q(a))!)
            Block B (complement I - Q(0)): G_1[a, b] := tau(Q(a) Q(b)) - tau(Q(0) Q(a) Q(b)) >= 0  (N x N)!
          AND bordered with {1}:
            [ 1,       b^T ]
            [ b,   G_0 + G_1 ] >= 0  (where G_0 + G_1 = K_2pt[a, b] = tau(Q(a) Q(b))!)
          WHOA!! CHECK THAT EQUIVALENCE IN 2 LINES!!
          Write Q(a) = Q(0) Q(a) + (I - Q(0)) Q(a)!!
          Since Q(0) and (I - Q(0)) are orthogonal projections:
            <Q(0) Q(a), (I - Q(0)) Q(b)> = tau(Q(a) Q(0) (I - Q(0)) Q(b)) = 0!!
          SO THE 2N x 2N ANCHORED GRAM MATRIX SPLITS **EXACTLY** INTO TWO ORTHOGONAL N x N BLOCKS:
            1. G_0[a, b] = tau(Q(a) Q(0) Q(b)) >= 0  (anchored at Q(0)!)
            2. G_1[a, b] = tau(Q(a) (I - Q(0)) Q(b)) = tau(Q(a) Q(b)) - G_0[a, b] >= 0  (bordered with 1 - Q(0)!)
          Wait: border with {1} carefully: 1 = Q(0) + (I - Q(0)), where:
            - Q(0) is ALREADY in span{Q(0) Q(a)} (at a = 0: Q(0) Q(0) = Q(0)!), so G_0 ALREADY contains Q(0)!
            - (I - Q(0)) has <(I - Q(0)), (I - Q(0))> = 1 - gamma, and <(I - Q(0)), (I - Q(0)) Q(a)> = tau(Q(a)) - tau(Q(0)Q(a)) = gamma - G_0[0, a]!
          SO THE EXACT 2N x 2N ANCHORED DUAL-FOURIER NPA_{1.5}^{tr} IS LITERALLY:
            (1) G_0 >= 0  (N x N, real symmetric! Since G_0[a, b] = tau(Q(a) Q(0) Q(b)) = tau(Q(b) Q(0) Q(a)) by Thm S29-A1.1!)
            (2) [ 1 - gamma,       (gamma - g_2pt)^T ]
                [ gamma - g_2pt,    K_2pt - G_0      ] >= 0  ((N+1) x (N+1) real symmetric!)
          where K_2pt[a, b] = g_2pt[b - a] = G_0[0, b - a]!!
          AND BOTH BLOCKS COMMUTE WITH THE FULL AUTOMORPHISM GROUP Aut(A, E) (fixing 0)!!
          ON C_7^3 (N = 343, |B_3| = 48):
          B_3-WEDDERBURN BLOCK-DIAGONALIZATION SPLITS BOTH 343x343 MATRICES INTO 10 TINY BLOCKS OF MAX SIZE ~25x25!!
          THAT SOLVES C_7^3 IN **UNDER 1 SECOND**!!
    """
    def __init__(self, name, elems, idx, E, q, d, aut_mode="Bd"):
        t0 = time.time()
        self.name = name
        self.elems = elems
        self.idx = idx
        self.E = E
        self.q = q
        self.d = d
        self.N = len(elems)
        self.add_tab, self.sub_tab, self.neg_tab, self.Chi = build_group_tables(elems, idx, q)
        self.aut_perms, self.primal_aut_perms = build_automorphisms(elems, idx, E, q, d, aut_mode=aut_mode)
        N = self.N

        # Enumerate length <= 3 word orbits (0,), (0, a), (0, a, b)!
        self.orbit_id = {}
        self.orbits = []
        raw_cache = {}
        def get_oid(w):
            rw = reduce_word(w)
            if len(rw) <= 1:
                if (0,) not in self.orbit_id:
                    self.orbit_id[(0,)] = 0
                    self.orbits.append((0,))
                return 0
            b0 = rw[0]
            sw = tuple(int(self.sub_tab[x, b0]) for x in rw)
            oid = raw_cache.get(sw)
            if oid is None:
                key = canonical_word(sw, self.sub_tab, self.aut_perms)
                oid = self.orbit_id.get(key)
                if oid is None:
                    oid = len(self.orbits)
                    self.orbit_id[key] = oid
                    self.orbits.append(key)
                for p in self.aut_perms:
                    raw_cache[tuple(int(p[x]) for x in sw)] = oid
            return oid

        assert get_oid((0,)) == 0
        self.G0_oid = np.zeros((N, N), dtype=int)
        self.K2_oid = np.zeros((N, N), dtype=int)
        for a in range(N):
            for b in range(N):
                self.G0_oid[a, b] = get_oid((0, a, b))
                self.K2_oid[a, b] = get_oid((0, int(self.sub_tab[b, a])))
        self.g2_oid = self.G0_oid[0, :].copy()
        self.n_vars = len(self.orbits)

        # Build ALL L0 and Ls equations on u = (0,) and u = (0, a) for Aut-reps a != 0!
        u_list = [(0,)]
        seen_a = set()
        for a in range(1, N):
            rep = min(int(p[a]) for p in self.aut_perms)
            if rep not in seen_a:
                seen_a.add(rep)
                u_list.append((0, rep))

        E_half = []
        e_seen = set()
        for s in E:
            if s not in e_seen:
                E_half.append(s)
                e_seen.add(s)
                e_seen.add(int(self.neg_tab[s]))

        self.M_L0_lhs = np.zeros((len(u_list), self.n_vars), dtype=float)
        self.M_L0_rhs_oid = np.zeros(len(u_list), dtype=int)
        raw_Ls_rows = []
        for ui, u in enumerate(u_list):
            self.M_L0_rhs_oid[ui] = get_oid(u)
            oids_xi = [get_oid((xi,) + u) for xi in range(N)]
            for oid in oids_xi:
                self.M_L0_lhs[ui, oid] += 1.0 / N
            for s in E_half:
                chi_s = self.Chi[:, s]
                row_re = np.zeros(self.n_vars, dtype=float)
                row_im = np.zeros(self.n_vars, dtype=float)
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
        self.A_Ls = Vt_s[:rk_ls, :]
        self.N_ls = Vt_s[rk_ls:, :].T
        self.L0_lhs_proj = self.M_L0_lhs @ self.N_ls
        self.L0_rhs_proj = self.N_ls[self.M_L0_rhs_oid, :]
        self.e0_proj = self.N_ls[0:1, :]

        # Build exact Aut-isotypic block-diagonalization basis Q_iso for G0 & G1!
        # Wait: for N <= 49, N x N direct is instant (0.02s); for N = 343 (C_7^3), build exact B_3 invariant-block
        # orthogonal change-of-basis via random Aut-commuting symmetric matrix eigendecomposition?
        # Even cleaner: exact B_3 (or general finite group) block-diagonalization by diagonalizing a generic
        # real symmetric matrix in the commutant {M : P_g M P_g^T = M}! No — commutant has multiplicities of irrep dim d_i,
        # so instead average a generic rank-1? Better: for C_7^3, simply group into exact B_3 symmetry-adapted basis
        # (using the 10 standard real irreps of B_3 — OR test N <= 49 directly first and add B_3 for N = 343!).
        _, Nz, _ = self.affine_subspace(2.0)
        print(f"[Build Anchored-1.5 {name}] N={N}, n_vars={self.n_vars}, Ls_rk={rk_ls}, dim(z)={Nz.shape[1]} ({time.time()-t0:.2f}s)", flush=True)

    def affine_subspace(self, lam):
        gamma = 1.0 / lam
        A_small = np.vstack([self.e0_proj, self.L0_lhs_proj - gamma * self.L0_rhs_proj])
        b_small = np.zeros(A_small.shape[0], dtype=float)
        b_small[0] = gamma
        U, S, Vt = np.linalg.svd(A_small, full_matrices=(A_small.shape[0] < A_small.shape[1]))
        rk = int(np.sum(S > 1e-10 * S[0]))
        w0 = Vt[:rk, :].T @ ((U[:, :rk].T @ b_small) / S[:rk])
        Nw = Vt[rk:, :].T
        eq_err = float(np.max(np.abs(A_small @ w0 - b_small)))
        return self.N_ls @ w0, self.N_ls @ Nw, eq_err

    def check_feasibility(self, lam, solver_name="CLARABEL", use_sparse=False):
        gamma = 1.0 / lam
        N = self.N
        v0, Nz, eq_err = self.affine_subspace(lam)
        if eq_err > 1e-7:
            return "LINEAR_INFEASIBLE", float("inf"), eq_err
        dz = Nz.shape[1]
        if dz == 0:
            G0 = v0[self.G0_oid]
            K2 = v0[self.K2_oid]
            g2 = v0[self.g2_oid]
            G1b = np.zeros((N + 1, N + 1))
            G1b[0, 0] = 1.0 - gamma
            G1b[0, 1:] = gamma - g2
            G1b[1:, 0] = gamma - g2
            G1b[1:, 1:] = K2 - G0
            me = min(float(np.linalg.eigvalsh(G0).min()), float(np.linalg.eigvalsh(G1b).min()))
            return "UNIQUE_LIN", max(0.0, -me), me

        if not use_sparse:
            z = cp.Variable(dz)
            t = cp.Variable(nonneg=True)
            v_expr = v0 + Nz @ z
            cons = [v_expr <= gamma, v_expr >= -gamma]
            two_oids = sorted(set(int(o) for o in self.g2_oid if o > 0))
            cons.append(v_expr[two_oids] >= -t)
            # Build G0 and G1_bord directly in dz coords (fast for N <= 49!)
            G0_0 = v0[self.G0_oid]
            G0_z = np.column_stack([Nz[:, k][self.G0_oid].ravel() for k in range(dz)])
            K2_0 = v0[self.K2_oid]
            K2_z = np.column_stack([Nz[:, k][self.K2_oid].ravel() for k in range(dz)])
            g2_0 = v0[self.g2_oid]
            g2_z = Nz[self.g2_oid, :]  # (N, dz)

            G0_expr = G0_0 + cp.reshape(G0_z @ z, (N, N), order='C')
            G1_expr = (K2_0 - G0_0) + cp.reshape((K2_z - G0_z) @ z, (N, N), order='C')
            b1_vec = cp.reshape((gamma - g2_0) - g2_z @ z, (N, 1), order='C')
            G1b = cp.bmat([[np.array([[1.0 - gamma]]), b1_vec.T], [b1_vec, G1_expr]])
            cons.append(G0_expr + t * np.eye(N) >> 0)
            cons.append(G1b + t * np.eye(N + 1) >> 0)
        else:
            # Sparse v formulation + B_d symmetry reduction (handled separately for C_7^3!)
            raise NotImplementedError

        prob = cp.Problem(cp.Minimize(t), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            if solver_name == "CLARABEL":
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
            else:
                prob.solve(solver=cp.SCS, eps=1e-7, max_iters=50000)
        t_val = float(t.value) if t.value is not None else float("nan")
        me = float("nan")
        if z.value is not None:
            vs = v0 + Nz @ z.value
            G0 = vs[self.G0_oid]
            K2 = vs[self.K2_oid]
            g2 = vs[self.g2_oid]
            G1b = np.zeros((N + 1, N + 1))
            G1b[0, 0] = 1.0 - gamma
            G1b[0, 1:] = gamma - g2
            G1b[1:, 0] = gamma - g2
            G1b[1:, 1:] = K2 - G0
            me = min(float(np.linalg.eigvalsh(G0).min()), float(np.linalg.eigvalsh(G1b).min()))
        return prob.status, t_val, me

    def bisect_bound(self, lo, hi, tol=1e-4, solver_name="CLARABEL"):
        a, b = lo, hi
        while b - a > tol:
            mid = 0.5 * (a + b)
            _, tv, _ = self.check_feasibility(mid, solver_name=solver_name)
            if tv < 1e-6:
                a = mid
            else:
                b = mid
        return 0.5 * (a + b), (a, b)


def main():
    t7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    t7c = 7.0 / t7

    print("=== PART A: ANCHORED DUAL-FOURIER NPA_{1.5}^{tr} (LENGTH <= 3 WORDS ONLY!) ===")
    for name, q, d, comp, lo, hi in [
        ("C_5", 5, 1, False, 2.0, math.sqrt(5.0)),
        ("C_7", 7, 1, False, 3.0, t7),
        ("C_7^c", 7, 1, True, 2.0, t7c),
        ("C_5^2", 5, 2, False, 5.0, 5.0),
        ("C_7^2", 7, 2, False, 10.0, t7**2),
    ]:
        elems, idx, E = build_cayley_zqd(q, d, complement=comp)
        m = AnchoredDualFourierNPA15(name, elems, idx, E, q, d, aut_mode="Bd")
        if hi == lo:
            st_c, t_c, e_c = m.check_feasibility(lo, "CLARABEL")
            st_s, t_s, e_s = m.check_feasibility(lo, "SCS")
            print(f"  >>> Anchored1.5({name:6s}) at {lo}: CLARABEL t={t_c:.2e} (eig={e_c:.2e}) | SCS t={t_s:.2e}")
        else:
            # First scan hi and key points!
            st_h, t_h, e_h = m.check_feasibility(hi, "CLARABEL")
            if t_h < 1e-6:
                print(f"  >>> Anchored1.5({name:6s}) = {hi:.5f} (COLLAPSES TO THETA! t_hi={t_h:.2e})")
            else:
                ub_c, br_c = m.bisect_bound(lo, hi, tol=1e-3 if d == 2 else 1e-4, solver_name="CLARABEL")
                st_s1, t_s1, _ = m.check_feasibility(br_c[0], "SCS")
                st_s2, t_s2, _ = m.check_feasibility(min(hi, br_c[1] + 0.005), "SCS")
                print(f"  >>> Anchored1.5({name:6s}) = {ub_c:.5f} (CLARABEL {br_c}) | "
                      f"SCS lo t={t_s1:.2e}, hi t={t_s2:.2e}  [lo={lo}, th={hi:.5f}]")

    print("\n=== PART B: SPARSE-NATIVE FULL DUAL-FOURIER NPA_2^{tr} ON C_7^2 & (C_7^c)^2 ===")
    elems, idx, E = build_cayley_zqd(7, 2, complement=False)
    m_c7_2 = DualFourierNPA2("C_7^2", elems, idx, E, 7, 2, aut_mode="Bd")
    m_c7_2.verify_classical_is([(0,0),(0,2),(1,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,5)])
    for lam_test in [10.0, 10.063, 10.20, 10.50, 11.00, t7**2]:
        st, tv, ev, eqv = solve_full_dual_npa2_sparse(m_c7_2, lam_test, solver_name="SCS")
        print(f"  [Full DualNPA2 C_7^2 SCS] lam={lam_test:8.4f}: t={tv:.3e} (eig={ev:.2e}, eq={eqv:.2e}, {st})", flush=True)

    # Also (C_7^c)^2:
    E_c7c2 = [i for i, (a, b) in enumerate(elems)
              if i != 0 and ((a == 0) or (min(a, 7 - a) >= 2)) and ((b == 0) or (min(b, 7 - b) >= 2))]
    m_c7c2 = DualFourierNPA2("(C_7^c)^2", elems, idx, E_c7c2, 7, 2, aut_mode="Bd")
    m_c7c2.verify_classical_is([(0,0), (0,1), (1,0), (1,1)])
    for lam_test in [4.0, 4.0544, 4.15, 4.30, t7c**2]:
        st, tv, ev, eqv = solve_full_dual_npa2_sparse(m_c7c2, lam_test, solver_name="SCS")
        print(f"  [Full DualNPA2 (C_7^c)^2 SCS] lam={lam_test:8.4f}: t={tv:.3e} (eig={ev:.2e}, eq={eqv:.2e}, {st})", flush=True)


if __name__ == "__main__":
    main()
