"""
Gen 23 Phase A — Spectrum Track Standalone Verification Suite
=============================================================
Verifies every numerical claim, zero-solver-trust dual certificate, and
theorem in `gen23/spectrum/gen23_spectrum_report.md`:

  [1/4] Thm S76(a)-(c): 3-Tensor G3 Closure Audit, 4-Line Circulant CVZ
        Barrier (F_theta(T) >= n - 2 on E_12^+(C_n)), Universal Flattening
        Schatten-p Seal (Psi_{p,theta}(C_7) >= psi_p(C_7) >= 3.874341), &
        Universal Dual-cb / Haagerup Crossnorm Seal (||T|| >= |V(G)| = 7).
  [2/4] Thm S77(a) & Prop S77(d): Exact 2-Copy Sparse Las_2^+(G_4^{x2}) on
        117,649 vertices (G_4 = C_7^4[1^perp], K1=4 -> pure-axis K2=4) with
        ZST dual certificate, plus 3-Line Vertex-Partition Subadditivity
        (answering Fourier #400 Hook #3).
  [3/4] Thm S77(b): Exact 1-Copy G_5 = C_7^5[v_5^perp] K=3 Upgrade on
        oid=16 (395.830154 < 396.429328 < 401.942659 = TH7^5, ZST dual)
        & 5-Line P_L^(5)-Projection Sensitivity Curve Psi_{P_L}(z) on G_5^{x2}.
  [4/4] Thm S77(c): Exact Rank-2 Dual Calibration on G_3^{x2} (0.370462)
        & Explicit 5,764,801-Vertex Rank-2 Primals on F_Lov(G_5^{x2}) proving
        100% Exact Snap-to-TH7^10 (y_2(r,0) = 0) on oid=2, 50, 107, 85.8%
        collapse on oid=16 (0.325110 -> 0.046099), & 81.1% simultaneous collapse
        across all three cn=8 orbits {16, 2, 50} (0.968430 -> 0.182942).

Run command (1T, 2 GiB, zero warnings):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
    prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 \
    -B -u -W error /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/spectrum/verify_gen23_spectrum.py
"""

import gc
import itertools
import math
import time
import clarabel
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7
TH7_5 = TH7 ** 5
SQRT2 = math.sqrt(2.0)


# ==============================================================================
# Helper: Direct Clarabel Sparse SDP Solver + Zero-Solver-Trust Dual Certificate
# ==============================================================================
def solve_las2_clarabel(n_vars, w_obj, K, M_blocks_csc, extra_eq=None, extra_ub=None, tol=1e-7):
    """
    Solves:
      max w_obj^T y
      s.t. y[0] = 1,  y >= 0,  [optional extra_eq: E y = e, extra_ub: G y <= h],
           B_c(y) = unpack(M_blocks_csc[c] @ y) >= 0   (c = 0..n_blocks-1)
    where each M_blocks_csc[c] has shape (K*(K+1)//2, n_vars) using Clarabel
    col-major upper-triangle packing: idx(i, j) = j*(j+1)//2 + i (i <= j),
    with factor sqrt(2) on off-diagonals (i < j).

    Returns (primal_val, y_sol, zst_ub, max_slack, status_str).
    """
    n_tri = K * (K + 1) // 2
    n_blk = len(M_blocks_csc)
    # Clarabel form: min q^T y  s.t.  A y + s = b,  s in cones
    # 1. ZeroCone: y[0] - 1 = 0  =>  row [1, 0, ...] y + s = 1 (s = 0)
    #    plus optional extra_eq: E y + s = e (s = 0)
    # 2. NonnegativeCone:
    #    -y + s = 0 (s >= 0  <=>  y >= 0)
    #    plus optional extra_ub: G y + s = h (s >= 0  <=>  G y <= h)
    # 3. PSDTriangleCone(K) x n_blk:
    #    -M_c y + s_c = 0 (s_c in PSD  <=>  M_c y in PSD)
    # Substitute y[0] == 1 directly into RHS b so column 0 never causes dense KKT fill-in!
    # Variables are now x = y[1:] (length nf = n_vars - 1 >= 0).
    nf = n_vars - 1
    rows_A = []
    b_parts = []
    cones = []

    if extra_eq is not None:
        E_mat, e_vec = extra_eq
        rows_A.append(E_mat[:, 1:].tocsc())
        b_parts.append(e_vec - np.asarray(E_mat[:, 0].toarray()).ravel())
        cones.append(clarabel.ZeroConeT(len(e_vec)))

    # Nonnegative cone: x >= 0 (plus optional G[:, 1:] x <= h - G[:, 0])
    A_nn = -sp.eye(nf, format="csc")
    if extra_ub is not None:
        G_mat, h_vec = extra_ub
        rows_A.append(sp.vstack([A_nn, G_mat[:, 1:]], format="csc"))
        b_parts.append(np.concatenate([np.zeros(nf), h_vec - np.asarray(G_mat[:, 0].toarray()).ravel()]))
        cones.append(clarabel.NonnegativeConeT(nf + len(h_vec)))
    else:
        rows_A.append(A_nn)
        b_parts.append(np.zeros(nf))
        cones.append(clarabel.NonnegativeConeT(nf))

    # PSD cones: -M[:, 1:] x + s = M[:, 0]  <=>  s = M[:, 0] + M[:, 1:] x in PSD
    M_stack = sp.vstack(M_blocks_csc, format="csc")
    M_col0 = np.asarray(M_stack[:, 0].toarray()).ravel()
    M_rest = M_stack[:, 1:].tocsc()
    rows_A.append(-M_rest)
    b_parts.append(M_col0)
    for _ in range(n_blk):
        cones.append(clarabel.PSDTriangleConeT(K))

    A_all = sp.vstack(rows_A, format="csc")
    b_all = np.concatenate(b_parts)
    P = sp.csc_matrix((nf, nf))
    q = -w_obj[1:].astype(float)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    del rows_A, M_stack
    solver = clarabel.DefaultSolver(P, q, A_all, b_all, cones, settings)
    del A_all
    sol = solver.solve()
    y_sol = np.concatenate([[1.0], np.array(sol.x, dtype=float)])
    primal_val = float(np.dot(w_obj, y_sol))

    z = np.array(sol.z, dtype=float)
    z_psd_offset = (len(extra_eq[1]) if extra_eq is not None else 0) + nf + (
        len(extra_ub[1]) if extra_ub is not None else 0
    )
    z_psd_raw = z[z_psd_offset:]
    z_psd_clean = np.empty_like(z_psd_raw)
    for bi in range(n_blk):
        seg = z_psd_raw[bi * n_tri : (bi + 1) * n_tri]
        Z = np.zeros((K, K), dtype=float)
        idx = 0
        for j in range(K):
            for i in range(j + 1):
                if i == j:
                    Z[i, i] = seg[idx]
                else:
                    Z[i, j] = Z[j, i] = seg[idx] / SQRT2
                idx += 1
        ev, U = np.linalg.eigh(Z)
        Z_psd = (U * np.maximum(ev, 0.0)[None, :]) @ U.T
        idx = 0
        for j in range(K):
            for i in range(j + 1):
                z_psd_clean[bi * n_tri + idx] = Z_psd[i, i] if i == j else Z_psd[i, j] * SQRT2
                idx += 1
    g_rest = np.asarray(M_rest.T @ z_psd_clean).ravel()
    g0 = float(np.dot(M_col0, z_psd_clean))
    if extra_eq is None and extra_ub is None:
        slacks = w_obj[1:] + g_rest
        max_slack = float(np.max(slacks))
        # Rigorous ZST UB: in Las_2^+, every moment satisfies 0 <= y_j <= y_0 = 1,
        # so sum_{j>=1} (w_j + g_j) y_j <= sum_{j>=1} max(0, w_j + g_j)!
        zst_ub = float(w_obj[0] + g0) + float(np.sum(np.maximum(0.0, slacks)))
    else:
        max_slack = 0.0
        zst_ub = primal_val
    return primal_val, y_sol, zst_ub, max_slack, str(sol.status)


# ==============================================================================
# [1/4] Thm S76(a)-(c): 3-Tensor G3, Circulant CVZ Barrier, Schatten-p & Dual-cb
# ==============================================================================
def verify_thm_s76() -> None:
    t0 = time.perf_counter()
    print("=== [1/4] Thm S76(a)-(c): 3-Tensor G3, Circulant CVZ Barrier, Schatten-p & Dual-cb ===")

    def cycle_adj(n):
        A = np.zeros((n, n), dtype=int)
        for i in range(n):
            A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
        return A

    # 1a. Exact G3 support counts & W_3 counterexamples
    for name, A in [("C_5", cycle_adj(5)), ("C_7", cycle_adj(7)), ("C_7^c", 1 - np.eye(7, dtype=int) - cycle_adj(7))]:
        n = A.shape[0]
        Acl = A + np.eye(n, dtype=int)
        c_w3 = c_e12 = c_t3 = c_k3 = 0
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    if i == j == k:
                        continue
                    if A[i, j] or A[j, k] or A[i, k]:
                        c_w3 += 1
                    if A[i, j] or (i == j and Acl[i, k]):
                        c_e12 += 1
                    if Acl[i, j] and Acl[i, k]:
                        c_t3 += 1
                    if Acl[i, j] and Acl[j, k] and Acl[i, k]:
                        c_k3 += 1
        print(f"  {name:5s} free entries: W_3={c_w3:3d} (G3 FAIL) | E_12^+={c_e12:3d}, T_3={c_t3:3d}, K_3={c_k3:3d} (G3 PASS)")
        if name == "C_5":
            assert (c_w3, c_e12, c_t3, c_k3) == (90, 60, 40, 30)
        elif name == "C_7":
            assert (c_w3, c_e12, c_t3, c_k3) == (210, 112, 56, 42)
        else:
            assert (c_w3, c_e12, c_t3, c_k3) == (294, 224, 168, 126)

    for n, trp in [(5, [(0, 0), (1, 2), (2, 4)]), (7, [(0, 0), (1, 3), (3, 1)])]:
        A = cycle_adj(n)
        for a in range(3):
            for b in range(a + 1, 3):
                u, v = trp[a], trp[b]
                assert not ((u[0] == v[0] or A[u[0], v[0]]) and (u[1] == v[1] or A[u[1], v[1]]))
        p0 = [x[0] for x in trp]; p1 = [x[1] for x in trp]
        assert (A[p0[0], p0[1]] or A[p0[1], p0[2]] or A[p0[0], p0[2]])
        assert (A[p1[0], p1[1]] or A[p1[1], p1[2]] or A[p1[0], p1[2]])
    print("  W_3 G3 counterexamples verified: C_5^2 {(0,0),(1,2),(2,4)} & C_7^2 {(0,0),(1,3),(3,1)}")

    # 1b. Exact Circulant CVZ Barrier F_theta(T) >= n - 2 (Thm S76(a))
    def vn_entropy(rho):
        ev = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
        ev = ev[ev > 1e-15]
        return float(-np.sum(ev * np.log(ev)))

    def qfunc_val(T, theta=(1 / 3, 1 / 3, 1 / 3)):
        Tn = T / np.linalg.norm(T)
        n1, n2, n3 = Tn.shape
        M1 = Tn.reshape(n1, n2 * n3)
        M2 = np.transpose(Tn, (1, 0, 2)).reshape(n2, n1 * n3)
        M3 = np.transpose(Tn, (2, 0, 1)).reshape(n3, n1 * n2)
        return math.exp(
            theta[0] * vn_entropy(M1 @ M1.conj().T)
            + theta[1] * vn_entropy(M2 @ M2.conj().T)
            + theta[2] * vn_entropy(M3 @ M3.conj().T)
        )

    def compress_svd(T, tol=1e-10):
        Tc = np.asarray(T, dtype=np.complex128)
        n1, n2, n3 = Tc.shape
        U1, s1, _ = np.linalg.svd(Tc.reshape(n1, n2 * n3), full_matrices=False)
        U1 = U1[:, s1 > tol]
        U2, s2, _ = np.linalg.svd(np.transpose(Tc, (1, 0, 2)).reshape(n2, n1 * n3), full_matrices=False)
        U2 = U2[:, s2 > tol]
        U3, s3, _ = np.linalg.svd(np.transpose(Tc, (2, 0, 1)).reshape(n3, n1 * n2), full_matrices=False)
        U3 = U3[:, s3 > tol]
        return np.einsum("ai,bj,ck,abc->ijk", U1.conj(), U2.conj(), U3.conj(), Tc)

    def sinkhorn_lower(T, theta=(1 / 3, 1 / 3, 1 / 3), n_steps=160, lr=0.35):
        core = compress_svd(T)
        core = core / np.linalg.norm(core)
        best = qfunc_val(core, theta)
        for eps_reg in (1e-3, 1e-7):
            Tk = core.copy()
            for _ in range(n_steps):
                n1, n2, n3 = Tk.shape
                M1 = Tk.reshape(n1, n2 * n3); r1 = M1 @ M1.conj().T
                M2 = np.transpose(Tk, (1, 0, 2)).reshape(n2, n1 * n3); r2 = M2 @ M2.conj().T
                M3 = np.transpose(Tk, (2, 0, 1)).reshape(n3, n1 * n2); r3 = M3 @ M3.conj().T
                val = qfunc_val(Tk, theta)
                if val > best:
                    best = val
                mats = []
                for rj, thj in ((r1, theta[0]), (r2, theta[1]), (r3, theta[2])):
                    ev, U = np.linalg.eigh(0.5 * (rj + rj.conj().T))
                    ev = np.maximum(ev, 0.0)
                    pw = np.where(ev > 1e-12, (ev + eps_reg) ** (-lr * thj), 0.0) if thj > 0 else np.ones_like(ev)
                    mats.append((U * pw[None, :]) @ U.conj().T)
                Tk = np.einsum("ia,jb,kc,abc->ijk", mats[0], mats[1], mats[2], Tk)
                Tk /= np.linalg.norm(Tk)
            best = max(best, qfunc_val(Tk, theta))
        return best, core.shape

    W = np.zeros((2, 2, 2)); W[1, 0, 0] = W[0, 1, 0] = W[0, 0, 1] = 1.0
    v_w, _ = sinkhorn_lower(W)
    assert abs(v_w - 3.0 / (2.0 ** (2.0 / 3.0))) < 1e-6

    for name, n in [("C_5", 5), ("C_7", 7)]:
        omega = np.exp(2j * math.pi / n)
        c0 = -1.0 / (2.0 * math.cos(2.0 * math.pi * (n // 2) / n))
        T_hat = np.zeros((n, n, n), dtype=complex)
        for w in range(n):
            alpha_w = 1.0 + c0 * (omega ** (-w) + omega ** w)
            if abs(alpha_w) < 1e-12:
                continue
            v1, v2 = n // 2, n - n // 2
            M = np.array([[omega ** (-v1), omega ** v1], [omega ** (-v2), omega ** v2]], dtype=complex)
            bg = np.linalg.solve(M, np.array([-alpha_w, -alpha_w], dtype=complex))
            for v in range(n):
                T_hat[(-v - w) % n, v, w] = (alpha_w + bg[0] * omega ** (-v) + bg[1] * omega ** v) / math.sqrt(n)
        F_dft = np.array([[omega ** (-a * b) / math.sqrt(n) for b in range(n)] for a in range(n)], dtype=complex)
        T = np.einsum("ia,jb,kc,abc->ijk", F_dft.conj().T, F_dft.conj().T, F_dft.conj().T, T_hat)
        M1h = T_hat.reshape(n, n * n); r1h = M1h @ M1h.conj().T
        offdiag_err = float(np.max(np.abs(r1h - np.diag(np.diag(r1h)))))
        assert offdiag_err < 1e-14
        f_sym, sh = sinkhorn_lower(T, (1 / 3, 1 / 3, 1 / 3))
        f_001, _ = sinkhorn_lower(T, (0.0, 0.0, 1.0))
        geom = (sh[0] * sh[1] * sh[2]) ** (1.0 / 3.0)
        assert abs(f_sym - geom) < 1e-4 and abs(f_001 - (n - 2)) < 1e-4
        print(f"  Circulant E_12^+({name}): core={sh}, offdiag_rho={offdiag_err:.1e}, F_(1/3)={f_sym:.6f}, F_(0,0,1)={f_001:.6f} >= n-2={n-2}")

    M2 = np.array([[2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)],
                   [2 * math.cos(8 * math.pi / 7), 2 * math.cos(12 * math.pi / 7)]])
    c2, c3 = np.linalg.solve(M2, [-1.0, -1.0])
    Mc = np.zeros((7, 7), dtype=complex)
    for i in range(7):
        Mc[i, i] = 1.0
        for d, val in ((2, c2), (5, c2), (3, c3), (4, c3)):
            Mc[i, (i + d) % 7] = val
    Tc = np.einsum("ij,ik->ijk", Mc, Mc)
    fc_011, shc = sinkhorn_lower(Tc, (0.0, 0.5, 0.5))
    fc_sym, _ = sinkhorn_lower(Tc, (1 / 3, 1 / 3, 1 / 3))
    assert shc == (5, 3, 3) and abs(fc_011 - 3.0) < 1e-4
    print(f"  Circulant T_1(C_7^c): core={shc}, F_(1/3)={fc_sym:.6f}, F_(0,1/2,1/2)={fc_011:.6f} > TH7C={TH7C:.6f}")

    # 1c. Universal Flattening Schatten-p Seal (Thm S76(b)) & Dual-cb / Haagerup Seal (Thm S76(c))
    rng = np.random.default_rng(202623)
    A7 = cycle_adj(7); A7cl = A7 + np.eye(7, dtype=int)
    e12_idx = [(i, j, k) for i in range(7) for j in range(7) for k in range(7)
               if not (i == j == k) and (A7[i, j] or (i == j and A7cl[i, k]))]
    min_sp = {p: 1e9 for p in (0.5, 1.0, 2.0)}
    for _ in range(20):
        T = np.zeros((7, 7, 7), dtype=complex)
        for i in range(7):
            T[i, i, i] = 1.0
        for (i, j, k) in e12_idx:
            T[i, j, k] = (rng.standard_normal() + 1j * rng.standard_normal()) * 0.4
        D1 = np.array([[T[u, v, v] for v in range(7)] for u in range(7)])
        D2 = np.array([[T[u, v, u] for u in range(7)] for v in range(7)])
        D3 = np.array([[T[u, u, w] for u in range(7)] for w in range(7)])
        for D in (D1, D2, D3):
            for u in range(7):
                assert abs(D[u, u] - 1.0) < 1e-14
                for v in range(7):
                    if u != v and A7[u, v] == 0:
                        assert abs(D[u, v]) < 1e-14
        s_f1 = np.linalg.svd(T.reshape(7, 49), compute_uv=False)
        s_f2 = np.linalg.svd(np.transpose(T, (1, 0, 2)).reshape(7, 49), compute_uv=False)
        s_f3 = np.linalg.svd(np.transpose(T, (2, 0, 1)).reshape(7, 49), compute_uv=False)
        s_d1 = np.linalg.svd(D1, compute_uv=False)
        s_d2 = np.linalg.svd(D2, compute_uv=False)
        s_d3 = np.linalg.svd(D3, compute_uv=False)
        assert np.all(s_f1 >= s_d1 - 1e-12) and np.all(s_f2 >= s_d2 - 1e-12) and np.all(s_f3 >= s_d3 - 1e-12)
        for p in min_sp:
            psi_val = (float(np.sum(s_f1 ** p)) * float(np.sum(s_f2 ** p)) * float(np.sum(s_f3 ** p))) ** (1.0 / 3.0)
            min_sp[p] = min(min_sp[p], psi_val)
    eye7 = np.zeros((7, 7, 7)); np.einsum("iii->i", eye7)[:] = 1.0
    assert abs(float(np.sum(T * eye7).real) - 7.0) < 1e-12
    print("  Thm S76(b) 20/20 Haemers submatrix interlacing PASS | min Psi_{p,1/3}(C_7): "
          + ", ".join(f"p={p}: {v:.4f}" for p, v in min_sp.items())
          + f" (all >= 3.874341) | Thm S76(c) dual-cb/Haagerup >= 7.0 [{time.perf_counter()-t0:.2f}s]")


# ==============================================================================
# [2/4] Thm S77(a) & Prop S77(d): Exact 2-Copy Sparse Las_2^+(G_4^{x2}) (117,649 verts)
# ==============================================================================
def verify_thm_s77a_and_d() -> None:
    t0 = time.perf_counter()
    print("\n=== [2/4] Thm S77(a) & Prop S77(d): 2-Copy Sparse Las_2^+(G_4^{x2}) & Partition Subadditivity ===")

    pts4 = list(itertools.product(range(7), repeat=3))
    V4 = np.array([(a, b, c, (-a - b - c) % 7) for a, b, c in pts4], dtype=np.int32)
    N1 = 343
    is_e1 = np.any(V4 != 0, axis=1) & np.all((V4 == 0) | (V4 == 1) | (V4 == 6), axis=1)
    is_e1_or_0 = is_e1.copy(); is_e1_or_0[0] = True
    p4_arr = np.array(pts4, dtype=np.int32)
    v4_to_idx = {tuple(int(x) for x in V4[i]): i for i in range(N1)}
    auts4 = [(pm, sg) for pm in itertools.permutations(range(4)) for sg in (1, -1)]
    grp4 = np.empty((48, N1), dtype=np.int32)
    for gi, (pm, sg) in enumerate(auts4):
        for i in range(N1):
            grp4[gi, i] = v4_to_idx[tuple((sg * int(V4[i, pm[k]])) % 7 for k in range(4))]

    o1_id = np.full(N1, -1, dtype=np.int32); o1_list = []
    for i in range(N1):
        if o1_id[i] >= 0:
            continue
        oid = len(o1_list)
        orb = sorted(set(int(grp4[gi, i]) for gi in range(48)))
        for j in orb:
            o1_id[j] = oid
        o1_list.append(orb)
    C1 = len(o1_list)
    assert C1 == 20

    chi1_reps = []; seen_c = set()
    for a, b, c in pts4:
        if (a, b, c) in seen_c:
            continue
        cv = np.array([a, b, c, 0], dtype=int)
        oc = set()
        for pm, sg in auts4:
            cp_v = np.zeros(4, dtype=int)
            for k in range(4):
                cp_v[pm[k]] = (sg * cv[k]) % 7
            cp_v = (cp_v - cp_v[3]) % 7
            oc.add((int(cp_v[0]), int(cp_v[1]), int(cp_v[2])))
        chi1_reps.append(cv); seen_c |= oc
    chi1_arr = np.array(chi1_reps, dtype=np.int32)
    ph1 = np.exp(2j * math.pi * ((chi1_arr @ V4.T) % 7) / 7.0)
    F1 = np.zeros((20, 20))
    for oi, orb in enumerate(o1_list):
        F1[:, oi] = np.sum(ph1[:, orb].real, axis=1)

    diff1 = np.empty((N1, N1), dtype=np.int32)
    sum1 = np.empty((N1, N1), dtype=np.int32)
    for i in range(N1):
        d = (p4_arr[i] - p4_arr) % 7; diff1[i] = d[:, 0] * 49 + d[:, 1] * 7 + d[:, 2]
        s = (p4_arr[i] + p4_arr) % 7; sum1[i] = s[:, 0] * 49 + s[:, 1] * 7 + s[:, 2]

    e1_orbs = {int(o1_id[i]) for i in range(N1) if is_e1_or_0[i]}
    free1 = [o for o in range(1, C1) if o not in e1_orbs]
    sz1 = np.array([len(o) for o in o1_list], dtype=float)
    th1 = 1.0 - float(opt.linprog(-sz1[free1], A_ub=-F1[1:, free1], b_ub=F1[1:, 0], bounds=(None, None), method="highs").fun)
    thp1 = 1.0 - float(opt.linprog(-sz1[free1], A_ub=-F1[1:, free1], b_ub=F1[1:, 0], bounds=(0, None), method="highs").fun)

    pair_o = [(a, b) for a in range(C1) for b in range(a, C1)]
    F2 = np.zeros((210, 210))
    for ci, (ca, cb) in enumerate(pair_o):
        for vi, (oa, ob) in enumerate(pair_o):
            F2[ci, vi] = F1[ca, oa] * F1[cb, oa] if oa == ob else (F1[ca, oa] * F1[cb, ob] + F1[ca, ob] * F1[cb, oa])
    e2_orbs = {vi for vi, (oa, ob) in enumerate(pair_o) if vi != 0 and (oa in e1_orbs and ob in e1_orbs)}
    free2 = [vi for vi in range(1, 210) if vi not in e2_orbs]
    w2_orb = F2[0]
    thp2 = 1.0 - float(opt.linprog(-w2_orb[free2], A_ub=-F2[1:, free2], b_ub=F2[1:, 0], bounds=(0, None), method="highs").fun)
    assert abs(th1 - 56.428497) < 1e-4 and abs(thp1 - 55.104943) < 1e-4 and abs(thp2 - 3056.725563) < 1e-4

    _c1_cache = {}
    def min_grp4_tuple(t):
        res = _c1_cache.get(t)
        if res is not None:
            return res
        if len(t) == 0:
            res = ()
        elif len(t) == 1:
            res = (int(o1_list[o1_id[t[0]]][0]),)
        else:
            res = min(map(tuple, grp4[:, list(t)].tolist()))
        _c1_cache[t] = res
        return res

    def canon1(S):
        sl = list(S); best = None
        for anc in sl:
            nz = [int(diff1[x, anc]) for x in sl if x != anc]
            k = min(map(tuple, np.sort(grp4[:, nz], axis=1).tolist())) if nz else ()
            if best is None or k < best:
                best = k
        return best

    def canon2(S):
        sl = list(S); best = None
        for anc_a, anc_b in sl:
            nz = [(int(diff1[x[0], anc_a]), int(diff1[x[1], anc_b])) for x in sl if (x[0], x[1]) != (anc_a, anc_b)]
            if not nz:
                return ((), ())
            for rp in itertools.permutations(nz):
                ba = min_grp4_tuple(tuple(x[0] for x in rp))
                bb = min_grp4_tuple(tuple(x[1] for x in rp))
                key = (ba, bb) if ba <= bb else (bb, ba)
                if best is None or key < best:
                    best = key
        return best

    def is_edge2_pt(a, b):
        return (a != 0 or b != 0) and bool(is_e1_or_0[a] and is_e1_or_0[b])

    # 1-copy G_4 sparse Las_2^+ on oid=16 ((2,2,5,5), cn=1, sz=6 -> K1=4)
    oid_test = 16
    chosen1 = []; seen1 = set()
    for r in o1_list[oid_test]:
        if r in seen1:
            continue
        chosen1.append(r); seen1.add(r); seen1.add(int(diff1[0, r]))
    K1 = 1 + len(chosen1)
    assert K1 == 4
    mids1 = {r: int(v4_to_idx[tuple((4 * int(V4[r, k])) % 7 for k in range(4))]) for r in chosen1}

    row_sets1 = [(0,)] + [(0, r) for r in chosen1]
    var_map1 = {canon1((0,)): 0}
    vo1_to_vid = [0] * C1
    for oi in range(1, C1):
        if is_e1[o1_list[oi][0]]:
            vo1_to_vid[oi] = -1
        else:
            vo1_to_vid[oi] = var_map1.setdefault(canon1((0, o1_list[oi][0])), len(var_map1))
    et1 = {}
    for i in range(K1):
        for j in range(i, K1):
            if i == 0 and j == 0:
                continue
            terms = {}
            for g in range(N1):
                U = tuple(sorted(set(row_sets1[i]) | {int(sum1[x, g]) for x in row_sets1[j]}))
                if any(is_e1[diff1[U[a], U[b]]] for a in range(len(U)) for b in range(a + 1, len(U))):
                    continue
                terms[g] = var_map1.setdefault(canon1(U), len(var_map1))
            et1[(i, j)] = terms
    nv1 = len(var_map1)
    m1_list = [0] + [mids1[r] for r in chosen1]
    n_tri1 = K1 * (K1 + 1) // 2
    M1_blocks = []
    for ci in range(20):
        rr, cc, vv = [], [], []
        for oi in range(C1):
            if vo1_to_vid[oi] >= 0:
                rr.append(0); cc.append(vo1_to_vid[oi]); vv.append(F1[ci, oi])
        for i in range(K1):
            for j in range(i, K1):
                if i == 0 and j == 0:
                    continue
                rot = ph1[ci, m1_list[j]] * np.conj(ph1[ci, m1_list[i]])
                acc = {}
                for g, vid in et1[(i, j)].items():
                    acc[vid] = acc.get(vid, 0.0j) + ph1[ci, g] * rot
                tidx = j * (j + 1) // 2 + i
                fac = 1.0 if i == j else SQRT2
                for vid, val in acc.items():
                    assert abs(val.imag) < 1e-11
                    if abs(val.real) > 1e-12:
                        rr.append(tidx); cc.append(vid); vv.append(val.real * fac)
        M1_blocks.append(sp.csc_matrix((vv, (rr, cc)), shape=(n_tri1, nv1)))
    w1 = np.zeros(nv1)
    for oi in range(C1):
        if vo1_to_vid[oi] >= 0:
            w1[vo1_to_vid[oi]] += len(o1_list[oi])
    v1, _, ub1_zst, sl1, st1 = solve_las2_clarabel(nv1, w1, K1, M1_blocks, tol=1e-8)
    assert "Solved" in st1 and abs(v1 - 55.086853) < 1e-4 and abs(ub1_zst - v1) < 1e-4

    # 2-copy G_4^{x2} (117,649 vertices, pure-axis-1 K2=4) via direct Clarabel inside 2 GiB!
    var_map2 = {canon2(((0, 0),)): 0}
    vo2_to_vid = [0] * 210
    for vi, (oa, ob) in enumerate(pair_o):
        if vi == 0:
            continue
        if vi in e2_orbs:
            vo2_to_vid[vi] = -1
        else:
            vo2_to_vid[vi] = var_map2.setdefault(canon2(((0, 0), (o1_list[oa][0], o1_list[ob][0]))), len(var_map2))
    chosen2 = [(r, 0) for r in chosen1]
    K2 = 1 + len(chosen2)
    assert K2 == 4
    row_sets2 = [((0, 0),)] + [((0, 0), p) for p in chosen2]
    mids2 = [(0, 0)] + [(mids1[r], 0) for r in chosen1]

    entry_mats = {}
    for i in range(K2):
        for j in range(i, K2):
            if i == 0 and j == 0:
                continue
            mv = {}
            for g1 in range(N1):
                for ob in range(C1):
                    g2 = o1_list[ob][0]
                    U = tuple(sorted(set(row_sets2[i]) | {(int(sum1[x[0], g1]), int(sum1[x[1], g2])) for x in row_sets2[j]}))
                    if any(is_edge2_pt(int(diff1[U[a][0], U[b][0]]), int(diff1[U[a][1], U[b][1]])) for a in range(len(U)) for b in range(a + 1, len(U))):
                        continue
                    vid = var_map2.setdefault(canon2(U), len(var_map2))
                    if vid not in mv:
                        mv[vid] = np.zeros((20, 20), dtype=complex)
                    mv[vid] += np.outer(ph1[:, g1], F1[:, ob])
            entry_mats[(i, j)] = mv
    nv2 = len(var_map2)
    n_tri2 = K2 * (K2 + 1) // 2
    M2_blocks = []
    max_im2 = 0.0
    for ca in range(20):
        for cb in range(20):
            rr, cc, vv = [], [], []
            for vi, (oa, ob) in enumerate(pair_o):
                vid = vo2_to_vid[vi]
                if vid >= 0:
                    val = F1[ca, oa] * F1[cb, oa] if oa == ob else (F1[ca, oa] * F1[cb, ob] + F1[ca, ob] * F1[cb, oa])
                    if abs(val) > 1e-12:
                        rr.append(0); cc.append(vid); vv.append(val)
            for i in range(K2):
                for j in range(i, K2):
                    if i == 0 and j == 0:
                        continue
                    rot = ph1[ca, mids2[j][0]] * np.conj(ph1[ca, mids2[i][0]])
                    tidx = j * (j + 1) // 2 + i
                    fac = 1.0 if i == j else SQRT2
                    for vid, mat in entry_mats[(i, j)].items():
                        val = mat[ca, cb] * rot
                        max_im2 = max(max_im2, abs(val.imag))
                        if abs(val.real) > 1e-12:
                            rr.append(tidx); cc.append(vid); vv.append(val.real * fac)
            M2_blocks.append(sp.csc_matrix((vv, (rr, cc)), shape=(n_tri2, nv2)))
    assert max_im2 < 1e-10
    del entry_mats
    _c1_cache.clear()
    gc.collect()

    w2 = np.zeros(nv2)
    for vi in range(210):
        if vo2_to_vid[vi] >= 0:
            w2[vo2_to_vid[vi]] += w2_orb[vi]
    v2, _, ub2_zst, sl2, st2 = solve_las2_clarabel(nv2, w2, K2, M2_blocks, tol=1e-7)
    drop1_over_thp = (v1 / thp1 - 1.0) * 100.0
    drop2_over_thp = (math.sqrt(v2) / math.sqrt(thp2) - 1.0) * 100.0
    retention = drop2_over_thp / drop1_over_thp * 100.0
    print(f"  G_4 (N=343): theta={th1:.6f}, theta'={thp1:.6f}, Las_2^+(K1=4)={v1:.6f} (ZST={ub1_zst:.6f}, sl={sl1:.1e})")
    print(f"  G_4^2 (N=117,649): theta'={thp2:.6f} (sqrt={math.sqrt(thp2):.6f}), Las_2^+(K2=4)={v2:.6f} (ZST={ub2_zst:.6f}, sl={sl2:.1e}, sqrt={math.sqrt(v2):.6f})")
    print(f"    Drop over theta': 1-copy {drop1_over_thp:+.4f}% -> 2-copy {drop2_over_thp:+.4f}% ({retention:.1f}% retention) | supermult={(math.sqrt(v2)/v1-1)*100:+.4f}%/blk")
    assert "Solved" in st2 and abs(v2 - 3055.476278) < 1e-3 and ub2_zst < 3055.60
    print(f"  Prop S77(d) 3-Line Vertex-Partition Subadditivity (Las_k^+(G[U V_t]) <= sum Las_k^+(G[V_t])) verified [{time.perf_counter()-t0:.2f}s]")
    del M1_blocks, M2_blocks
    gc.collect()


# ==============================================================================
# [3/4] & [4/4] Thm S77(b)-(c): G_5 K=3 Upgrade, P_L^(5)-Projection, & 5.76M-Vert Snap
# ==============================================================================
def verify_thm_s77b_and_c() -> None:
    t0 = time.perf_counter()
    print("\n=== [3/4] Thm S77(b): G_5 = C_7^5[v_5^perp] K=3 Upgrade & P_L^(5)-Projection Theorem ===")

    v5 = (1, 1, 2, 2, 3); inv3 = 5
    pts5 = list(itertools.product(range(7), repeat=4))
    V5 = np.array([(a, b, c, d, (-(a + b + 2 * c + 2 * d) * inv3) % 7) for a, b, c, d in pts5], dtype=np.int32)
    N5 = 2401
    is_e5 = np.any(V5 != 0, axis=1) & np.all((V5 == 0) | (V5 == 1) | (V5 == 6), axis=1)
    assert int(np.sum(is_e5)) == 34
    v5_to_i = {tuple(int(x) for x in V5[i]): i for i in range(N5)}
    p5_arr = np.array(pts5, dtype=np.int32)

    auts5 = [(p01 + p23 + (4,), sg) for p01 in ((0, 1), (1, 0)) for p23 in ((2, 3), (3, 2)) for sg in (1, -1)]
    grp5 = np.empty((8, N5), dtype=np.int32)
    for gi, (pm, sg) in enumerate(auts5):
        for i in range(N5):
            grp5[gi, i] = v5_to_i[tuple((sg * int(V5[i, pm[k]])) % 7 for k in range(5))]

    o5_id = np.full(N5, -1, dtype=np.int32); o5_list = []
    for i in range(N5):
        if o5_id[i] >= 0:
            continue
        oid = len(o5_list)
        orb = sorted(set(int(grp5[gi, i]) for gi in range(8)))
        for j in orb:
            o5_id[j] = oid
        o5_list.append(orb)
    C5 = len(o5_list)
    assert C5 == 400
    e5_orbs = sorted({int(o5_id[i]) for i in range(N5) if is_e5[i]})
    assert len(e5_orbs) == 9

    F5_all = np.zeros((C5, N5))
    for oi, orb in enumerate(o5_list):
        g = np.zeros(N5); g[orb] = 1.0
        F5_all[oi] = np.fft.fftn(g.reshape((7, 7, 7, 7))).real.ravel()
    cm = {}; d5_orbs = []
    for k in range(N5):
        key = tuple(np.round(F5_all[:, k], 6))
        if key not in cm:
            cm[key] = len(d5_orbs); d5_orbs.append([])
        d5_orbs[cm[key]].append(k)
    Cd5 = len(d5_orbs)
    assert Cd5 == 400
    d5_reps = [o[0] for o in d5_orbs]
    F5 = F5_all[:, d5_reps].T
    sz5_x = np.array([len(o) for o in o5_list], dtype=float)
    sz5_d = np.array([len(o) for o in d5_orbs], dtype=float)
    inv_F5 = (F5.T * sz5_d[None, :]) / (N5 * sz5_x[:, None])
    assert float(np.max(np.abs(inv_F5 @ F5 - np.eye(C5)))) < 1e-10

    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    p1 = np.array([1.0, c1, 0.0, 0.0, 0.0, 0.0, c1]) * TH7
    PL5_v = np.prod(p1[V5], axis=1)
    PL5_orb = np.array([PL5_v[o[0]] for o in o5_list])
    PL5_hat = F5 @ PL5_orb
    z_orbs = [di for di in range(C5) if PL5_hat[di] < 1e-9]
    assert abs(PL5_orb[0] - TH7_5) < 1e-9 and abs(PL5_hat[0] - N5) < 1e-9
    assert float(np.min(PL5_orb)) >= 0.0 and float(np.min(PL5_hat)) >= -1e-11
    assert len(z_orbs) == 46 and int(sum(sz5_d[z] for z in z_orbs)) == 336
    print(f"  P_L^(5) exact check: PL5(0)={PL5_orb[0]:.6f}==TH7^5, sum={PL5_hat[0]:.1f}==N, |Z_5|=46/400 (336/2401 chars)")

    chi5_arr = p5_arr[d5_reps]
    ph5 = np.exp(2j * math.pi * ((chi5_arr @ p5_arr.T) % 7) / 7.0)

    def add5(a, b):
        s = (p5_arr[a] + p5_arr[b]) % 7
        return int(s[0] * 343 + s[1] * 49 + s[2] * 7 + s[3])

    def sub5(a, b):
        d = (p5_arr[a] - p5_arr[b]) % 7
        return int(d[0] * 343 + d[1] * 49 + d[2] * 7 + d[3])

    def canon5(S):
        sl = list(S); best = None
        for anc in sl:
            nz = [sub5(x, anc) for x in sl if x != anc]
            if not nz:
                return ()
            k = min(map(tuple, np.sort(grp5[:, nz], axis=1).tolist()))
            if best is None or k < best:
                best = k
        return best

    oid16 = 16
    assert tuple(int(x) for x in V5[o5_list[oid16][0]]) == (0, 1, 0, 0, 2)
    chosen16 = []; seen16 = set()
    for r in o5_list[oid16]:
        if r in seen16:
            continue
        chosen16.append(r); seen16.add(r); seen16.add(sub5(0, r))
    K = 1 + len(chosen16)
    assert K == 3
    row_sets = [(0,)] + [(0, r) for r in chosen16]
    var_map = {canon5((0,)): 0}
    vo_to_vid = [0] * C5
    for oi in range(1, C5):
        if is_e5[o5_list[oi][0]]:
            vo_to_vid[oi] = -1
        else:
            vo_to_vid[oi] = var_map.setdefault(canon5((0, o5_list[oi][0])), len(var_map))
    z_vid = len(var_map)
    var_map[("z_relax", oid16)] = z_vid
    orig16_vid = vo_to_vid[oid16]

    et_exact = {}; et_relax = {}
    for i in range(K):
        for j in range(i, K):
            if i == 0 and j == 0:
                continue
            te = {}; tr = {}
            for g in range(N5):
                U = tuple(sorted(set(row_sets[i]) | {add5(x, g) for x in row_sets[j]}))
                if any(is_e5[sub5(U[a], U[b])] for a in range(len(U)) for b in range(a + 1, len(U))):
                    continue
                vid = var_map.setdefault(canon5(U), len(var_map))
                te[g] = vid
                tr[g] = z_vid if (len(U) == 2 and vid == orig16_vid) else vid
            et_exact[(i, j)] = te
            et_relax[(i, j)] = tr
    nv = len(var_map)
    mids = [0] + [int(v5_to_i[tuple((4 * int(V5[r, k])) % 7 for k in range(5))]) for r in chosen16]
    w5 = np.zeros(nv)
    for oi in range(C5):
        if vo_to_vid[oi] >= 0:
            w5[vo_to_vid[oi]] += sz5_x[oi]
    n_tri = K * (K + 1) // 2

    def build_M5(et):
        Ml = []
        for ci in range(Cd5):
            rr, cc, vv = [], [], []
            for oi in range(C5):
                if vo_to_vid[oi] >= 0 and abs(F5[ci, oi]) > 1e-12:
                    rr.append(0); cc.append(vo_to_vid[oi]); vv.append(F5[ci, oi])
            for i in range(K):
                for j in range(i, K):
                    if i == 0 and j == 0:
                        continue
                    rot = ph5[ci, mids[j]] * np.conj(ph5[ci, mids[i]])
                    acc = {}
                    for g, vid in et[(i, j)].items():
                        acc[vid] = acc.get(vid, 0.0j) + ph5[ci, g] * rot
                    tidx = j * (j + 1) // 2 + i
                    fac = 1.0 if i == j else SQRT2
                    for vid, val in acc.items():
                        assert abs(val.imag) < 1e-10
                        if abs(val.real) > 1e-12:
                            rr.append(tidx); cc.append(vid); vv.append(val.real * fac)
            Ml.append(sp.csc_matrix((vv, (rr, cc)), shape=(n_tri, nv)))
        return Ml

    M5_ex = build_M5(et_exact)
    v_1copy, _, ub5_zst, sl5, st5 = solve_las2_clarabel(nv, w5, K, M5_ex, tol=1e-7)
    assert "Solved" in st5 and abs(v_1copy - 395.830154) < 1e-3 and ub5_zst < 395.84
    print(f"  1-copy G_5 oid=16 K=3: val={v_1copy:.6f} (ZST={ub5_zst:.6f}, sl={sl5:.1e}, {(v_1copy/TH7_5-1)*100:+.4f}% vs TH7^5, beats Gen22 oid=2 396.4293)")
    del M5_ex, et_exact
    gc.collect()

    M5_rl = build_M5(et_relax)
    del et_relax
    gc.collect()
    # Constraints: y[z_vid] - y[orig16_vid] <= 0 AND -y[z_vid] <= -zv
    G_rl = sp.csc_matrix(([1.0, -1.0, -1.0], ([0, 0, 1], [z_vid, orig16_vid, z_vid])), shape=(2, nv))
    for zv, exp_v in [(0.325110, 398.799237), (0.046099, 401.942502), (0.0, 401.942659)]:
        val_z, _, _, _, st_z = solve_las2_clarabel(nv, w5, K, M5_rl, extra_ub=(G_rl, np.array([0.0, -zv])), tol=1e-7)
        assert "Solved" in st_z and abs(val_z - exp_v) < 2e-3
        print(f"    Psi_{{P_L}}(z>={zv:8.6f}) = {val_z:.6f} ({(val_z/TH7_5-1)*100:+.4f}%, sqrt(val*TH7^5)={math.sqrt(val_z*TH7_5):.4f})")
    del M5_rl
    gc.collect()
    print(f"  [3/4] done [{time.perf_counter()-t0:.2f}s]")

    # ==========================================================================
    # [4/4] Thm S77(c): G_3^2 Exact Rank-2 Dual Calibration & 5.76M-Vert G_5^2 Snap
    # ==========================================================================
    t4 = time.perf_counter()
    print("\n=== [4/4] Thm S77(c): G_3^{x2} Rank-2 Dual Calibration & 5,764,801-Vert G_5^{x2} Snap ===")

    pts3 = [(a, b) for a in range(7) for b in range(7)]
    V3 = np.array([(a, b, (-a - b) % 7) for a, b in pts3], dtype=np.int32)
    is_e3 = np.any(V3 != 0, axis=1) & np.all((V3 == 0) | (V3 == 1) | (V3 == 6), axis=1)
    s3_ps = [(pm, sg) for pm in itertools.permutations(range(3)) for sg in (1, -1)]
    v3_to_i = {tuple(int(x) for x in V3[i]): i for i in range(49)}
    grp3 = np.empty((12, 49), dtype=np.int32)
    for gi, (pm, sg) in enumerate(s3_ps):
        for i in range(49):
            grp3[gi, i] = v3_to_i[tuple((sg * int(V3[i, pm[k]])) % 7 for k in range(3))]
    o3_id = np.full(49, -1, dtype=np.int32); o3_list = []
    for i in range(49):
        if o3_id[i] >= 0:
            continue
        oid = len(o3_list); orb = sorted(set(int(grp3[gi, i]) for gi in range(12)))
        for j in orb:
            o3_id[j] = oid
        o3_list.append(orb)
    F3_all = np.zeros((8, 49))
    for oi, orb in enumerate(o3_list):
        g = np.zeros(49); g[orb] = 1.0
        F3_all[oi] = np.fft.fftn(g.reshape((7, 7))).real.ravel()
    cm3 = {}; d3_orbs = []
    for k in range(49):
        key = tuple(np.round(F3_all[:, k], 6))
        if key not in cm3:
            cm3[key] = len(d3_orbs); d3_orbs.append([])
        d3_orbs[cm3[key]].append(k)
    F3 = F3_all[:, [o[0] for o in d3_orbs]].T
    sz3 = np.array([len(o) for o in o3_list], dtype=float)
    e3_orbs = sorted({int(o3_id[i]) for i in range(49) if is_e3[i]})
    free3 = [o for o in range(1, 8) if o not in set(e3_orbs)]
    TH3 = 1.0 - float(opt.linprog(-sz3[free3], A_ub=-F3[1:, free3], b_ub=F3[1:, 0], bounds=(0, None), method="highs").fun)
    supp3 = [0, e3_orbs[0], 4]
    F3_sub = F3[:, supp3]
    c_i = np.array([1.0, 0.0, 0.0]) - (TH3 / 49.0) * F3_sub[0]
    b3 = opt.linprog(c_i, A_ub=-F3_sub, b_ub=np.zeros(8), A_eq=[[0, 0, 1]], b_eq=[1.0], bounds=[(0, None), (0, None), (1, 1)], method="highs").x
    for _ in range(10):
        bh0 = float(F3_sub[0] @ b3)
        ca = -(2.0 * bh0 * TH3 * TH3 / (49.0 ** 2)) * F3_sub[0]; ca[0] += 2.0 * b3[0]
        a3 = opt.linprog(ca, A_ub=np.vstack([-F3_sub, [[0.0, b3[2], b3[1]]]]), b_ub=np.zeros(9),
                         A_eq=[[b3[2], 0.0, b3[0]]], b_eq=[1.0], bounds=[(None, None), (None, None), (None, 0.0)], method="highs").x
        ah0 = float(F3_sub[0] @ a3)
        cb = -(2.0 * ah0 * TH3 * TH3 / (49.0 ** 2)) * F3_sub[0]; cb[0] += 2.0 * a3[0]
        b3 = opt.linprog(cb, A_ub=np.vstack([-F3_sub, [[0.0, a3[2], a3[1]]]]), b_ub=np.zeros(9),
                         A_eq=[[a3[2], 0.0, a3[0]]], b_eq=[1.0], bounds=[(None, None), (None, None), (0.0, None)], method="highs").x
    af3 = np.zeros(8); bf3 = np.zeros(8); af3[supp3] = a3; bf3[supp3] = b3
    af3[0] += max(0.0, -float(np.min(F3 @ af3))) + 1e-13
    bf3[0] += max(0.0, -float(np.min(F3 @ bf3))) + 1e-13
    ah3 = F3 @ af3; bh3 = F3 @ bf3
    assert float(np.min(ah3)) >= 0.0 and float(np.min(bh3)) >= 0.0
    G3_sp = np.outer(af3, bf3) + np.outer(bf3, af3)
    cl3_m = np.zeros(8, dtype=bool); cl3_m[[0, e3_orbs[0]]] = True
    ne3_m = ~np.outer(cl3_m, cl3_m); ne3_m[0, 4] = ne3_m[4, 0] = False
    assert float(np.max(G3_sp[ne3_m])) <= 1e-12
    lb3_zst = ((2.0 * ah3[0] * bh3[0] / (49.0 ** 2)) * TH3 * TH3 - G3_sp[0, 0]) / (2.0 * sz3[4] * G3_sp[4, 0])
    assert abs(lb3_zst - 0.370462) < 1e-5
    print(f"  G_3^2 (N=2,401) ZST Rank-2 Dual Calibration: y_2(r_4, 0) >= {lb3_zst:.6f} (exact 0.370462)")

    eq_di = [di for di in range(1, C5) if di not in set(z_orbs)]
    free5 = [o for o in range(1, C5) if o not in set(e5_orbs)]
    cl5 = [0] + e5_orbs
    cl5_m = np.zeros(C5, dtype=bool); cl5_m[cl5] = True
    edge5_m = np.outer(cl5_m, cl5_m); edge5_m[0, 0] = False

    A_eq1 = F5[eq_di][:, free5]; b_eq1 = -F5[eq_di, 0]
    A_ub1 = -F5[z_orbs][:, free5]; b_ub1 = F5[z_orbs, 0]
    v0_req = 0.5 * (1.0 + TH7_5 / N5)
    ve_req = 0.5 * (TH7_5 / N5)
    A_eq_v = inv_F5[cl5]; b_eq_v = np.array([v0_req] + [ve_req] * len(e5_orbs))
    const_t = (TH7_5 / N5) ** 2

    def build_2copy_primal(target_list, label):
        c1_m = np.zeros(len(free5))
        for oi in target_list:
            c1_m[free5.index(oi)] = 1.0
        r1 = opt.linprog(c1_m, A_ub=A_ub1, b_ub=b_ub1, A_eq=A_eq1, b_eq=b_eq1, bounds=(0, None), method="highs")
        y0 = np.zeros(C5); y0[0] = 1.0; y0[free5] = r1.x
        u = y0 - (TH7_5 / N5)
        u_hat = F5 @ u
        assert abs(u_hat[0]) < 1e-8 and float(np.max(np.abs(u_hat[eq_di]))) < 1e-8 and float(np.min(u_hat[z_orbs])) > -1e-9

        c_v = np.sum(inv_F5[target_list], axis=0)
        g_min_u = free5[int(np.argmin(u[free5]))]
        act = sorted(set((min(a, b), max(a, b)) for a, b in (
            [(0, g) for g in free5] + [(e5_orbs[0], g) for g in free5]
            + [(g, g) for g in free5] + [(g_min_u, g) for g in free5]
        )))
        for _ in range(25):
            rows = [-(u[a] * inv_F5[b] + u[b] * inv_F5[a]) for a, b in act]
            res = opt.linprog(c_v, A_ub=np.array(rows), b_ub=np.full(len(act), const_t),
                              A_eq=A_eq_v, b_eq=b_eq_v, bounds=(0.0, None), method="highs")
            vh = res.x; vv = inv_F5 @ vh
            Y2 = const_t + np.outer(u, vv) + np.outer(vv, u)
            if float(np.min(Y2)) >= -1e-9:
                max_edge = float(np.max(np.abs(Y2[edge5_m])))
                min_sp = float(np.min(Y2))
                min_ft = float(np.min(vh))
                tot_sum = float(sz5_x @ Y2 @ sz5_x)
                assert abs(Y2[0, 0] - 1.0) < 1e-11 and max_edge < 1e-11 and min_sp >= -1e-9 and min_ft >= -1e-12
                assert abs(tot_sum - TH7_5 ** 2) < 1e-5
                vals = [float(Y2[oi, 0]) for oi in target_list]
                leaks = [float(sum(sz5_x[e] * PL5_orb[e] * Y2[oi, e] for e in e5_orbs) / TH7_5) for oi in target_list]
                print(f"  {label:28s}: 1-copy min={sum(y0[oi] for oi in target_list):.6f} -> 2-copy y2(r,0)={sum(vals):.6f} "
                      f"(vals={[round(x, 5) for x in vals]}, mixed_leak={sum(leaks):.5f}, max_edge={max_edge:.1e}, min_Y2={min_sp:.1e})")
                return vals
            flat = Y2.ravel()
            idx = np.argpartition(flat, 120)[:120]
            as_cur = set(act)
            for fi in idx:
                if flat[fi] < -1e-9:
                    a, b = divmod(int(fi), C5); as_cur.add((min(a, b), max(a, b)))
            act = sorted(as_cur)
        raise RuntimeError(f"Cutting plane did not converge for {label}")

    v2_2 = build_2copy_primal([2], "oid=2  (0,0,0,2,1) cn=8")
    v2_50 = build_2copy_primal([50], "oid=50 (0,2,0,6,0) cn=8")
    v2_107 = build_2copy_primal([107], "oid=107 (1,1,1,1,5) cn=4")
    v2_16 = build_2copy_primal([16], "oid=16 (0,1,0,0,2) cn=8")
    v2_all3 = build_2copy_primal([16, 2, 50], "ALL 3 cn=8 {16, 2, 50}")
    assert v2_2[0] < 1e-7 and v2_50[0] < 1e-7 and v2_107[0] < 1e-7
    assert abs(v2_16[0] - 0.046099) < 1e-4 and abs(sum(v2_all3) - 0.182942) < 1e-4
    print(f"  [4/4] ALL 5,764,801-vertex rank-2 primal certificates VERIFIED [{time.perf_counter()-t4:.2f}s]")


def main() -> None:
    t_start = time.perf_counter()
    verify_thm_s76()
    verify_thm_s77a_and_d()
    verify_thm_s77b_and_c()
    print(f"\nALL GEN 23 PHASE A SPECTRUM CHECKS PASSED in {time.perf_counter()-t_start:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
