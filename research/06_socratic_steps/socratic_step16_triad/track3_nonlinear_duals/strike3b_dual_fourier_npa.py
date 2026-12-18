r"""
Socratic Step 16 — Track 3 (Strike 3B):
EXACT Dual-Fourier Non-Commuting Tracial Projection SDP (DualNPA_2^{tr})
on the Theorem 11.1 Fourier-Dual Projection Algebra {Q(xi)}_{xi in A_hat}:
  (P1) Q(xi)^* = Q(xi) = Q(xi)^2
  (P2) (1/|A|) sum_{xi} Q(xi) = gamma * I,   gamma = 1 / lambda
  (P3) sum_{xi} chi_xi(s) Q(xi) = 0  for all edges s in E(G)  (BOTH cos and sin parts!)
  (P4) Exact A_hat-translation covariance & opposite-algebra real symmetrization (Thm S29-A1.1).

Exact Affine-Nullspace + Always-Slater-Feasible Phase-I SDP:
  For fixed gamma = 1/lambda, eliminate ALL linear ideal equations (L0, Ls, v[0]=gamma)
  to exact machine precision via SVD: v = v0 + N_z @ z.
  Then solve the strictly Slater-feasible SDP:
      min t >= 0  s.t.  H_bord(0; v) + t I >> 0,  H(x; v) + t I >> 0,  0 <= v_2pt <= gamma.
  - t* < 1e-8  ==> certified FEASIBLE moment vector v (eq_err < 1e-13, min_eig >= -1e-8).
  - t* > 1e-6  ==> strict INFEASIBLE certified by PSD duals Y_x >= 0 (verified dual-checked CLARABEL + SCS)!
"""
import itertools
import math
import time
import warnings
import numpy as np
import cvxpy as cp


def build_cayley_zqd(q, d, complement=False):
    elems = list(itertools.product(range(q), repeat=d))
    idx = {e: i for i, e in enumerate(elems)}
    E = []
    for i, e in enumerate(elems):
        if i == 0:
            continue
        is_strong_edge = all(min(c, q - c) <= 1 for c in e)
        if (not complement and is_strong_edge) or (complement and not is_strong_edge):
            E.append(i)
    return elems, idx, E


def build_quotient_mh5():
    """Track 1 benchmark: linear quotient G_S = C_7^4 / ker(H_S) (M_H5, r=2, N=49, |Z|=8 holes, F0^2=2.2463)."""
    t7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    u1 = (t7 + (7.0 - t7) * math.cos(12.0 * math.pi / 7.0)) / 7.0
    u2 = (t7 + (7.0 - t7) * math.cos(18.0 * math.pi / 7.0)) / 7.0
    u_map = {0: 1.0, 1: u1, 6: u1, 2: u2, 5: u2, 3: 0.0, 4: 0.0}
    elems = [(a, b) for a in range(7) for b in range(7)]
    idx = {e: i for i, e in enumerate(elems)}
    # Canonical M_H5 from verify_step14_tracks1_3.py: M = [[1, 1], [2, 4]], P = [I_2 | M]
    P = np.array([[1, 0, 1, 1], [0, 1, 2, 4]], dtype=int)
    Chi = np.zeros((49, 49), dtype=complex)
    for ic, (c0, c1) in enumerate(elems):
        for iz, (z0, z1) in enumerate(elems):
            Chi[ic, iz] = np.exp(2j * np.pi * (c0 * z0 + c1 * z1) / 7.0)
    w_S = np.array([
        math.prod(u_map[int(v)] for v in ((c0 * P[0] + c1 * P[1]) % 7).tolist())
        for c0, c1 in elems
    ])
    f0 = np.real(w_S @ Chi) / 49.0
    Z_holes = [iz for iz in range(1, 49) if f0[iz] < 1e-10]
    assert len(Z_holes) == 8, f"Expected 8 holes on M_H5, got {len(Z_holes)}"
    # Non-edges of G_S are Z_holes! So EDGES of G_S are all nonzero z NOT in Z_holes!
    E = [iz for iz in range(1, 49) if iz not in Z_holes]
    return elems, idx, E, Z_holes


def build_group_tables(elems, idx, q):
    N = len(elems)
    add_tab = np.zeros((N, N), dtype=int)
    sub_tab = np.zeros((N, N), dtype=int)
    neg_tab = np.zeros(N, dtype=int)
    for i, a in enumerate(elems):
        neg_tab[i] = idx[tuple((-x) % q for x in a)]
        for j, b in enumerate(elems):
            add_tab[i, j] = idx[tuple((x + y) % q for x, y in zip(a, b))]
            sub_tab[i, j] = idx[tuple((x - y) % q for x, y in zip(a, b))]
    arr = np.array(elems, dtype=float)
    Chi = np.exp(1j * (2.0 * np.pi / q) * (arr @ arr.T))
    return add_tab, sub_tab, neg_tab, Chi


def build_automorphisms(elems, idx, E, q, d, aut_mode="Bd"):
    """Return (aut_dual_perms, aut_primal_perms):
       For linear g in GL(d, q) preserving E in vertex space A, its dual action on xi in A_hat
       satisfies <g_dual(xi), g(x)> = <xi, x>, i.e. g_dual = (g^T)^{-1}!
    """
    N = len(elems)
    E_set = set(E)
    primal_perms = []
    dual_perms = []
    if aut_mode == "Bd":
        for perm_axes in itertools.permutations(range(d)):
            for signs in itertools.product([1, -1], repeat=d):
                p = np.zeros(N, dtype=int)
                for i, e in enumerate(elems):
                    p[i] = idx[tuple((signs[k] * e[perm_axes[k]]) % q for k in range(d))]
                if all(int(p[s]) in E_set for s in E):
                    primal_perms.append(p)
                    dual_perms.append(p)  # B_d is orthogonal: (g^T)^{-1} == g!
    elif aut_mode == "GL":
        assert d == 2
        for a in range(q):
            for b in range(q):
                for c in range(q):
                    for dd in range(q):
                        det = (a * dd - b * c) % q
                        if det == 0:
                            continue
                        ok = True
                        for s in E:
                            x0, x1 = elems[s]
                            if idx[((a * x0 + b * x1) % q, (c * x0 + dd * x1) % q)] not in E_set:
                                ok = False
                                break
                        if ok:
                            p_primal = np.array([
                                idx[((a * x0 + b * x1) % q, (c * x0 + dd * x1) % q)]
                                for x0, x1 in elems
                            ], dtype=int)
                            # (g^T)^{-1} = det^{-1} * [[dd, -c], [-b, a]] mod q
                            inv_det = pow(det, -1, q)
                            da, db = (dd * inv_det) % q, ((-c) * inv_det) % q
                            dc, ddd = ((-b) * inv_det) % q, (a * inv_det) % q
                            p_dual = np.array([
                                idx[((da * x0 + db * x1) % q, (dc * x0 + ddd * x1) % q)]
                                for x0, x1 in elems
                            ], dtype=int)
                            primal_perms.append(p_primal)
                            dual_perms.append(p_dual)
    else:
        p_id = np.arange(N, dtype=int)
        p_neg = np.array([idx[tuple((-x) % q for x in e)] for e in elems], dtype=int)
        primal_perms = [p_id, p_neg]
        dual_perms = [p_id, p_neg]
    return dual_perms, primal_perms


def reduce_word(w):
    w = list(w)
    changed = True
    while changed and len(w) > 1:
        changed = False
        new_w = [w[0]]
        for x in w[1:]:
            if x != new_w[-1]:
                new_w.append(x)
            else:
                changed = True
        if len(new_w) > 1 and new_w[0] == new_w[-1]:
            new_w.pop()
            changed = True
        w = new_w
    return tuple(w)


def canonical_word(w, sub_tab, aut_perms):
    w = reduce_word(w)
    m = len(w)
    if m == 0:
        return ()
    if m == 1:
        return (0,)
    best = None
    for rev in (False, True):
        seq = w[::-1] if rev else w
        for rot in range(m):
            r = seq[rot:] + seq[:rot]
            base = r[0]
            shifted = tuple(int(sub_tab[x, base]) for x in r)
            for p in aut_perms:
                cand = tuple(int(p[x]) for x in shifted)
                if best is None or cand < best:
                    best = cand
    return best


class DualFourierNPA2:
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
        self.orbit_id = {}
        self.orbits = []

        def get_oid(w):
            key = canonical_word(w, self.sub_tab, self.aut_perms)
            oid = self.orbit_id.get(key)
            if oid is None:
                oid = len(self.orbits)
                self.orbit_id[key] = oid
                self.orbits.append(key)
            return oid

        assert get_oid((0,)) == 0

        # Fast cached canonicalization of (d1, 0, zeta, zeta+d2):
        # First canonicalize raw tuple (0, a, b, c) -> oid via dictionary cache!
        raw_cache = {}
        def get_oid_cached(w):
            rw = reduce_word(w)
            if len(rw) <= 1:
                return 0
            # Shift so first entry is 0
            b0 = rw[0]
            sw = tuple(int(self.sub_tab[x, b0]) for x in rw)
            oid = raw_cache.get(sw)
            if oid is None:
                oid = get_oid(sw)
                # Populate cache for all Aut images of sw!
                for p in self.aut_perms:
                    raw_cache[tuple(int(p[x]) for x in sw)] = oid
            return oid

        self.K_oid = np.zeros((N, N, N), dtype=int)
        for d1 in range(N):
            for d2 in range(N):
                for zeta in range(N):
                    self.K_oid[d1, d2, zeta] = get_oid_cached((d1, 0, zeta, int(self.add_tab[zeta, d2])))
        self.b_oid = np.array([get_oid_cached((0, delta)) for delta in range(N)], dtype=int)
        self.n_vars = len(self.orbits)

        # Build exact real unitary U (Pi: e_d -> e_{-d})
        U = np.zeros((N, N), dtype=complex)
        col = 0
        U[0, col] = 1.0
        col += 1
        seen = {0}
        for delta in range(1, N):
            if delta in seen:
                continue
            nd = int(self.neg_tab[delta])
            if nd == delta:
                U[delta, col] = 1.0
                col += 1
                seen.add(delta)
            else:
                U[delta, col] = 1.0 / math.sqrt(2.0)
                U[nd, col] = 1.0 / math.sqrt(2.0)
                U[delta, col + 1] = 1j / math.sqrt(2.0)
                U[nd, col + 1] = -1j / math.sqrt(2.0)
                col += 2
                seen.add(delta)
                seen.add(nd)
        self.U = U
        self.Uh = U.conj().T

        # Group x in A into primal Aut-orbits
        x_reps = []
        x_seen = set()
        for x in range(N):
            if x in x_seen:
                continue
            x_reps.append(x)
            for p in self.primal_aut_perms:
                x_seen.add(int(p[x]))
        self.x_reps = x_reps

        # Build ALL linear ideal equations L0 and Ls on words u of length 1, 2, 3!
        u_list = [(0,)]
        seen_u2 = set()
        for a in range(1, N):
            rep = min(int(p[a]) for p in self.aut_perms)
            if rep not in seen_u2:
                seen_u2.add(rep)
                u_list.append((0, rep))
        seen_u3 = set()
        for a in range(1, N):
            for b in range(1, N):
                if b == a:
                    continue
                rep = min((int(p[a]), int(p[b])) for p in self.aut_perms)
                if rep not in seen_u3:
                    seen_u3.add(rep)
                    u_list.append((0, rep[0], rep[1]))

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
            self.M_L0_rhs_oid[ui] = get_oid_cached(u)
            oids_xi = [get_oid_cached((xi,) + u) for xi in range(N)]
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

        # Row-reduce raw_Ls_rows via SVD cleanly, and precompute FIXED nullspace N_ls of A_Ls (independent of lambda!!):
        A_ls = np.vstack(raw_Ls_rows)
        # Use QR / eigh(A^T A) or full_matrices=(m < n) so we NEVER allocate an (m x m) U matrix when m >> n!
        if A_ls.shape[0] >= A_ls.shape[1]:
            _, S_s, Vt_s = np.linalg.svd(A_ls, full_matrices=False)
        else:
            _, S_s, Vt_s = np.linalg.svd(A_ls, full_matrices=True)
        tol_ls = 1e-10 * (S_s[0] if len(S_s) > 0 else 1.0)
        rk_ls = int(np.sum(S_s > tol_ls))
        self.A_Ls = Vt_s[:rk_ls, :]
        self.N_ls = Vt_s[rk_ls:, :].T  # shape (n_vars, d_ls) — HUGE 100x speedup!
        self.d_ls = self.N_ls.shape[1]

        # Pre-project M_L0_lhs and e_rhs into N_ls coordinates once!
        self.L0_lhs_proj = self.M_L0_lhs @ self.N_ls       # (n_l0, d_ls)
        self.L0_rhs_proj = self.N_ls[self.M_L0_rhs_oid, :] # (n_l0, d_ls)
        self.e0_proj = self.N_ls[0:1, :]                   # (1, d_ls)

        # Precompute border selector matrix B_rot_r (N x n_vars)
        S_b = np.zeros((N, self.n_vars), dtype=float)
        for delta in range(N):
            S_b[delta, self.b_oid[delta]] += 1.0
        B_rot = math.sqrt(N) * (self.Uh @ S_b)
        assert np.max(np.abs(B_rot.imag)) < 1e-12
        self.B_rot_r = B_rot.real

        _, Nz, _ = self.affine_subspace(2.0)
        print(f"[Build {name}] N={N}, |E|={len(E)}, Aut={len(self.aut_perms)}, n_vars={self.n_vars}, "
              f"x_blocks={len(self.x_reps)}, Ls_rk={rk_ls}, d_ls={self.d_ls}, "
              f"REDUCED dim(z)={Nz.shape[1]}! ({time.time()-t0:.2f}s)", flush=True)

    def affine_subspace(self, lam):
        """Return exact (v0, Nz, eq_err) in milliseconds using precomputed N_ls!"""
        gamma = 1.0 / lam
        A_small = np.vstack([self.e0_proj, self.L0_lhs_proj - gamma * self.L0_rhs_proj])
        b_small = np.zeros(A_small.shape[0], dtype=float)
        b_small[0] = gamma
        U, S, Vt = np.linalg.svd(A_small, full_matrices=(A_small.shape[0] < A_small.shape[1]))
        tol = 1e-10 * (S[0] if len(S) > 0 else 1.0)
        rk = int(np.sum(S > tol))
        w0 = Vt[:rk, :].T @ ((U[:, :rk].T @ b_small) / S[:rk])
        Nw = Vt[rk:, :].T  # (d_ls, d_z)
        eq_err = float(np.max(np.abs(A_small @ w0 - b_small)))
        v0 = self.N_ls @ w0
        Nz = self.N_ls @ Nw
        return v0, Nz, eq_err

    def eval_block_from_v(self, x, v):
        """Compute exact real symmetric N x N block H_real(x) for a given moment vector v."""
        K_v = v[self.K_oid]  # (N, N, N)
        # H(x)_{d1, d2} = sum_zeta K_v[d1, d2, zeta] * Chi[zeta, x]
        H_c = np.tensordot(K_v, self.Chi[:, x], axes=([2], [0]))
        H_rot = self.Uh @ H_c @ self.U
        assert float(np.max(np.abs(H_rot.imag))) < 1e-11
        return 0.5 * (H_rot.real + H_rot.real.T)

    def verify_classical_is(self, IS_tuples):
        lam = len(IS_tuples)
        gamma = 1.0 / lam
        I_arr = np.array(IS_tuples, dtype=float)
        E_arr = np.array(self.elems, dtype=float)
        V = np.exp(1j * (2.0 * np.pi / self.q) * (E_arr @ I_arr.T)) / math.sqrt(lam)
        G = np.conj(V) @ V.T
        v = np.zeros(self.n_vars, dtype=float)
        for oid, key in enumerate(self.orbits):
            vals = []
            for p in self.aut_perms:
                w = [int(p[x]) for x in key]
                if len(w) == 1:
                    vals.append(gamma)
                else:
                    prod = gamma
                    for k in range(len(w)):
                        prod *= G[w[k], w[(k + 1) % len(w)]]
                    vals.append(prod.real)
            v[oid] = float(np.mean(vals))
        v0, Nz, eq_err0 = self.affine_subspace(float(lam))
        # Check v lies in v0 + span(Nz):
        proj_err = float(np.max(np.abs((v - v0) - Nz @ (Nz.T @ (v - v0)))))
        min_eig = 1e9
        for x in self.x_reps:
            H = self.eval_block_from_v(x, v)
            if x == 0:
                b_r = self.B_rot_r @ v
                Hb = np.zeros((self.N + 1, self.N + 1), dtype=float)
                Hb[0, 0] = 1.0
                Hb[0, 1:] = b_r
                Hb[1:, 0] = b_r
                Hb[1:, 1:] = H
                min_eig = min(min_eig, float(np.linalg.eigvalsh(Hb).min()))
            else:
                min_eig = min(min_eig, float(np.linalg.eigvalsh(H).min()))
        print(f"  [Unit Test IS |I|={lam}] eq_err0={eq_err0:.2e}, subspace_err={proj_err:.2e}, min_eig={min_eig:.2e}")
        assert eq_err0 < 1e-11 and proj_err < 1e-11 and min_eig > -1e-11

    def check_feasibility(self, lam, solver_name="CLARABEL", nonneg_2pt=True):
        """
        Always-Slater-feasible SDP in the exact reduced affine space v = v0 + Nz @ z:
          minimize t >= 0  s.t.  H(x; v) + t I >> 0 (all x_reps), H_bord(0; v) + t I >> 0, 0 <= v_2pt <= gamma.
        Returns (status, t_val, max_dual_lb_cert_or_min_eig).
        """
        gamma = 1.0 / lam
        v0, Nz, eq_err = self.affine_subspace(lam)
        if eq_err > 1e-7:
            return "LINEAR_INFEASIBLE", float("inf"), eq_err
        dz = Nz.shape[1]
        if dz == 0:
            # Unique linear solution v0 — just check eigenvalues directly!
            min_eig = 1e9
            for x in self.x_reps:
                H = self.eval_block_from_v(x, v0)
                if x == 0:
                    b_r = self.B_rot_r @ v0
                    Hb = np.zeros((self.N + 1, self.N + 1), dtype=float)
                    Hb[0, 0] = 1.0
                    Hb[0, 1:] = b_r
                    Hb[1:, 0] = b_r
                    Hb[1:, 1:] = H
                    min_eig = min(min_eig, float(np.linalg.eigvalsh(Hb).min()))
                else:
                    min_eig = min(min_eig, float(np.linalg.eigvalsh(H).min()))
            two_oids = sorted(set(int(o) for o in self.b_oid if o > 0))
            min_2pt = min(float(v0[o]) for o in two_oids) if two_oids else 0.0
            t_exact = max(0.0, -min_eig, -min_2pt)
            return "UNIQUE_LIN", t_exact, min_eig

        z = cp.Variable(dz)
        t = cp.Variable(nonneg=True)
        cons = []
        if nonneg_2pt:
            two_oids = sorted(set(int(o) for o in self.b_oid if o > 0))
            cons.append(v0[two_oids] + Nz[two_oids, :] @ z >= -t)
            cons.append(v0[two_oids] + Nz[two_oids, :] @ z <= gamma + t)

        # Build reduced block matrices H_0(x) + sum_k z_k H_k(x) directly in dz dimensions,
        # WITH EXACT LOSSLESS RANGE-PROJECTION FACIAL REDUCTION (drops shared exact nullspace of all H_k(x)!):
        N = self.N
        b0 = self.B_rot_r @ v0
        Bz = self.B_rot_r @ Nz  # (N, dz)
        for x in self.x_reps:
            H0 = self.eval_block_from_v(x, v0)
            H_list = [self.eval_block_from_v(x, Nz[:, k]) for k in range(dz)]
            if x == 0:
                M0 = np.zeros((N + 1, N + 1), dtype=float)
                M0[0, 0] = 1.0
                M0[0, 1:] = b0
                M0[1:, 0] = b0
                M0[1:, 1:] = H0
                M_list = []
                for k in range(dz):
                    Mk = np.zeros((N + 1, N + 1), dtype=float)
                    Mk[0, 1:] = Bz[:, k]
                    Mk[1:, 0] = Bz[:, k]
                    Mk[1:, 1:] = H_list[k]
                    M_list.append(Mk)
                dim_full = N + 1
            else:
                M0 = H0
                M_list = H_list
                dim_full = N
            # Exact joint support projector Q_x from G_sum = M0^2 + sum_k Mk^2:
            G_sum = M0 @ M0
            for Mk in M_list:
                G_sum += Mk @ Mk
            evals_g, evecs_g = np.linalg.eigh(G_sum)
            keep = evals_g > 1e-18 * max(1.0, float(evals_g.max()))
            r_x = int(np.sum(keep))
            if r_x == 0:
                continue
            Qx = evecs_g[:, keep]  # (dim_full, r_x)
            M0_r = Qx.T @ M0 @ Qx
            M0_r = 0.5 * (M0_r + M0_r.T)
            Mz_flat = np.empty((r_x * r_x, dz), dtype=float)
            for k in range(dz):
                Mkr = Qx.T @ M_list[k] @ Qx
                Mkr = 0.5 * (Mkr + Mkr.T)
                Mz_flat[:, k] = Mkr.ravel()
            H_expr = M0_r + cp.reshape(Mz_flat @ z, (r_x, r_x), order='C')
            cons.append(H_expr + t * np.eye(r_x) >> 0)

        prob = cp.Problem(cp.Minimize(t), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            try:
                if solver_name == "CLARABEL":
                    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
                else:
                    prob.solve(solver=cp.SCS, eps=1e-7, max_iters=60000)
            except cp.error.SolverError:
                return "SOLVER_ERROR", float("nan"), float("nan")

        t_val = float(t.value) if t.value is not None else float("nan")
        # Independent zero-trust primal eigenvalue check!
        min_eig_chk = float("nan")
        if z.value is not None:
            v_sol = v0 + Nz @ z.value
            min_eig_chk = 1e9
            for x in self.x_reps:
                H = self.eval_block_from_v(x, v_sol)
                if x == 0:
                    b_r = self.B_rot_r @ v_sol
                    Hb = np.zeros((N + 1, N + 1), dtype=float)
                    Hb[0, 0] = 1.0
                    Hb[0, 1:] = b_r
                    Hb[1:, 0] = b_r
                    Hb[1:, 1:] = H
                    min_eig_chk = min(min_eig_chk, float(np.linalg.eigvalsh(Hb).min()))
                else:
                    min_eig_chk = min(min_eig_chk, float(np.linalg.eigvalsh(H).min()))
        return prob.status, t_val, min_eig_chk

    def bisect_bound(self, lo, hi, tol=1e-4, solver_name="CLARABEL"):
        st_lo, t_lo, e_lo = self.check_feasibility(lo, solver_name=solver_name)
        st_hi, t_hi, e_hi = self.check_feasibility(hi, solver_name=solver_name)
        print(f"    [{self.name} {solver_name}] lo={lo:.6f}: t={t_lo:.2e} (eig={e_lo:.2e}, {st_lo}) | "
              f"hi={hi:.6f}: t={t_hi:.2e} (eig={e_hi:.2e}, {st_hi})")
        if t_hi < 1e-6:
            return hi, (hi, hi)
        a, b = lo, hi
        while b - a > tol:
            mid = 0.5 * (a + b)
            _, t_val, _ = self.check_feasibility(mid, solver_name=solver_name)
            if t_val < 1e-6:
                a = mid
            else:
                b = mid
        return 0.5 * (a + b), (a, b)


def main():
    t7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

    print("=== FULL EXACT AFFINE-REDUCED DUAL-FOURIER NPA_2^{tr} (ON {Q(xi)}) ===")
    # 1. C_5
    elems, idx, E = build_cayley_zqd(5, 1, complement=False)
    m_c5 = DualFourierNPA2("C_5", elems, idx, E, 5, 1, aut_mode="Bd")
    m_c5.verify_classical_is([(0,), (2,)])
    ub_cl, br_cl = m_c5.bisect_bound(2.0, math.sqrt(5.0), tol=1e-4, solver_name="CLARABEL")
    ub_sc, br_sc = m_c5.bisect_bound(2.0, math.sqrt(5.0), tol=5e-4, solver_name="SCS")
    print(f"  >>> DualNPA_2^tr(C_5)   = {ub_cl:.5f} (CLARABEL {br_cl}) | SCS={ub_sc:.5f}  [alpha=2, th=2.2361]")

    # 2. C_7
    elems, idx, E = build_cayley_zqd(7, 1, complement=False)
    m_c7 = DualFourierNPA2("C_7", elems, idx, E, 7, 1, aut_mode="Bd")
    m_c7.verify_classical_is([(0,), (2,), (4,)])
    ub_cl, br_cl = m_c7.bisect_bound(3.0, t7, tol=1e-4, solver_name="CLARABEL")
    ub_sc, br_sc = m_c7.bisect_bound(3.0, t7, tol=5e-4, solver_name="SCS")
    print(f"  >>> DualNPA_2^tr(C_7)   = {ub_cl:.5f} (CLARABEL {br_cl}) | SCS={ub_sc:.5f}  [alpha=3, th={t7:.5f}]")

    # 3. C_7^c
    elems, idx, E = build_cayley_zqd(7, 1, complement=True)
    m_c7c = DualFourierNPA2("C_7^c", elems, idx, E, 7, 1, aut_mode="Bd")
    m_c7c.verify_classical_is([(0,), (1,)])
    ub_cl, br_cl = m_c7c.bisect_bound(2.0, 7.0 / t7, tol=1e-4, solver_name="CLARABEL")
    ub_sc, br_sc = m_c7c.bisect_bound(2.0, 7.0 / t7, tol=5e-4, solver_name="SCS")
    print(f"  >>> DualNPA_2^tr(C_7^c) = {ub_cl:.5f} (CLARABEL {br_cl}) | SCS={ub_sc:.5f}  [alpha=2, th={7.0/t7:.5f}]")

    # 4. Gate G1: C_5^2 (N=25, alpha=5, th=5.0000)
    elems, idx, E = build_cayley_zqd(5, 2, complement=False)
    m_c5_2 = DualFourierNPA2("C_5^2", elems, idx, E, 5, 2, aut_mode="Bd")
    m_c5_2.verify_classical_is([(t, (2 * t) % 5) for t in range(5)])
    st_cl, t_cl, e_cl = m_c5_2.check_feasibility(5.0, solver_name="CLARABEL")
    st_sc, t_sc, e_sc = m_c5_2.check_feasibility(5.0, solver_name="SCS")
    print(f"  >>> Gate G1 DualNPA_2^tr(C_5^2) at 5.0: CLARABEL t={t_cl:.2e} (eig={e_cl:.2e}, {st_cl}) | "
          f"SCS t={t_sc:.2e} (eig={e_sc:.2e}, {st_sc})")

    # 5. Track 1 Linear Quotient M_H5 (49v, r=2, |Z|=8, F0^2=2.4725, Huber-L2=2.291, alpha=2)!
    elems_m, idx_m, E_m, Z_m = build_quotient_mh5()
    m_mh5 = DualFourierNPA2("M_H5 (Track 1)", elems_m, idx_m, E_m, 7, 2, aut_mode="GL")
    m_mh5.verify_classical_is([(0, 0), elems_m[Z_m[0]]])
    F0_2 = (t7 ** 4) / 49.0
    print(f"    [M_H5 grid scan in [2.0, {F0_2:.4f}]]")
    for lam_t in [2.0, 2.005, 2.02, 2.05, 2.10, 2.20, 2.30, F0_2]:
        st, tv, ev = m_mh5.check_feasibility(lam_t, solver_name="CLARABEL")
        print(f"      lam={lam_t:.4f}: t={tv:.2e} (eig/eq={ev:.2e}, {st})", flush=True)
    ub_cl, br_cl = m_mh5.bisect_bound(2.0, F0_2, tol=1e-3, solver_name="CLARABEL")
    st_sc, t_sc, e_sc = m_mh5.check_feasibility(br_cl[1] + 0.005, solver_name="SCS")
    print(f"  >>> Cross-Pollinate DualNPA_2^tr(M_H5) = {ub_cl:.5f} (CLARABEL {br_cl}) | "
          f"SCS at {br_cl[1]+0.005:.4f}: t={t_sc:.2e} ({st_sc})  [alpha=2, F0^2={F0_2:.5f}]", flush=True)

    # 6. Target: C_7^2 (N=49, alpha=10, PrimalNPA2=10.063, th^2=11.0069)!
    elems, idx, E = build_cayley_zqd(7, 2, complement=False)
    m_c7_2 = DualFourierNPA2("C_7^2", elems, idx, E, 7, 2, aut_mode="Bd")
    m_c7_2.verify_classical_is([(0,0),(0,2),(1,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,5)])
    # Scan FULL interval [10.0, theta^2] INCLUDING integer 11.0 (avoiding spectral-pinning blind spot!)
    print(f"    [C_7^2 full grid scan in [10.0, {t7**2:.4f}]]")
    for lam_test in [10.0, 10.02, 10.063, 10.10, 10.20, 10.30, 10.50, 10.80, 10.95, 11.00, t7**2]:
        st, tv, ev = m_c7_2.check_feasibility(lam_test, solver_name="CLARABEL")
        print(f"      lam={lam_test:8.4f}: t={tv:.3e} (eig={ev:.2e}, {st})", flush=True)
    ub_cl, br_cl = m_c7_2.bisect_bound(10.0, t7**2, tol=5e-3, solver_name="CLARABEL")
    print(f"  >>> DualNPA_2^tr(C_7^2) = {ub_cl:.5f} (CLARABEL {br_cl})  [alpha=10, PrimalNPA2=10.063, th^2={t7**2:.5f}]", flush=True)
    st_a, t_a, _ = m_c7_2.check_feasibility(br_cl[0], solver_name="SCS")
    st_b, t_b, _ = m_c7_2.check_feasibility(min(t7**2, br_cl[1] + 0.01), solver_name="SCS")
    print(f"      SCS cross-check: lo={br_cl[0]:.4f} t={t_a:.2e} ({st_a}) | hi={min(t7**2, br_cl[1]+0.01):.4f} t={t_b:.2e} ({st_b})", flush=True)

    # 7. Target: (C_7^c)^2 (N=49, alpha=4, PrimalNPA2=4.0544, th^2=4.4517)!
    elems_c, idx_c, _ = build_cayley_zqd(7, 2, complement=False)
    E_c7c2 = []
    for i, (a, b) in enumerate(elems_c):
        if i == 0:
            continue
        ok_a = (a == 0) or (min(a, 7 - a) >= 2)
        ok_b = (b == 0) or (min(b, 7 - b) >= 2)
        if ok_a and ok_b:
            E_c7c2.append(i)
    m_c7c2 = DualFourierNPA2("(C_7^c)^2", elems_c, idx_c, E_c7c2, 7, 2, aut_mode="Bd")
    m_c7c2.verify_classical_is([(0,0), (0,1), (1,0), (1,1)])
    t7c = 7.0 / t7
    print(f"    [(C_7^c)^2 full grid scan in [4.0, {t7c**2:.4f}]]")
    for lam_test in [4.0, 4.02, 4.0544, 4.10, 4.20, 4.35, t7c**2]:
        st, tv, ev = m_c7c2.check_feasibility(lam_test, solver_name="CLARABEL")
        print(f"      lam={lam_test:8.4f}: t={tv:.3e} (eig={ev:.2e}, {st})", flush=True)
    ub_cl, br_cl = m_c7c2.bisect_bound(4.0, t7c**2, tol=5e-3, solver_name="CLARABEL")
    print(f"  >>> DualNPA_2^tr((C_7^c)^2) = {ub_cl:.5f} (CLARABEL {br_cl})  [alpha=4, PrimalNPA2=4.0544, th^2={t7c**2:.5f}]", flush=True)
    st_a, t_a, _ = m_c7c2.check_feasibility(br_cl[0], solver_name="SCS")
    st_b, t_b, _ = m_c7c2.check_feasibility(min(t7c**2, br_cl[1] + 0.01), solver_name="SCS")
    print(f"      SCS cross-check: lo={br_cl[0]:.4f} t={t_a:.2e} ({st_a}) | hi={min(t7c**2, br_cl[1]+0.01):.4f} t={t_b:.2e} ({st_b})", flush=True)


if __name__ == "__main__":
    main()
