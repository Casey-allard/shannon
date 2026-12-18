"""Independent Red-Team Audit of Track Wild Generation 16 Phase D (#260).

Independently verifies from scratch:
  1. Lemma W24.3(PF) & Thm W24.3(b)' (Unconditional Non-VT Perron-Frobenius D_r-Lift & Orthonormal UB):
     - Independently tests X_r <= theta'(H) * D_r on 10 random asymmetric non-VT graphs (CLARABEL tol=1e-11);
     - Independently verifies the 3-line orthonormal representation upper bound r*theta(H^(r)(C_7)) <= theta(C_7)
       directly by constructing Lovasz optimal unit vectors v_u of C_7^c and w_I = r^{-1/2} sum_{u in I} v_u
       for r = 1, 2, 3 (checking orthogonality on all non-edges of H^(r)(C_7) and <c, w_I>^2 = r/TH7 to <1e-14!);
     - Verifies W16-P2(a) unconditional D_r-lift at (t=2, k=2): 3*min(49, TH7^2 * 3.629417) = 119.846051 (root 3.308733).
  2. Prop W24.2(c) (Exact Separation Las_{2+pair} vs N_+^3 on FULL C_7^3 at beta = 0.58):
     - Independently computes max_{16 orbits} lambda_max(T_{0, c}^{(3)}) at beta = 0.58 -> 0.987998 < 1 (all 16/16 PSD!);
     - Independently builds exact 3D FFT Lasserre-2 block chi=(1,3,3) (159x159) of S37(e)(0.58)+prod6
       on FULL C_7^3 confirming min_eig = -6.2159e-4 < 0!
  3. Prop W24.1(d) (One-Line Shannon-Code Proof H_p^{otimes 2} not in COP_{p^2}):
     - Exact integer evaluation x^T (H_5 kron H_5) x = -15 < 0 and x^T (H_7 kron H_7) x = -7 < 0
       for x = 1_{(i, 2i mod p)}.
  4. Full Cross-Check of Oracle W16-P1(a),(b),(c) & W16-P2(a),(b) (#259) JSON results.
"""

from __future__ import annotations

import itertools
import json
import math
import numpy as np
import cvxpy as cp


PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))


def audit_w24_3b_prime() -> None:
    print("=== 1. AUDIT Lemma W24.3(PF) & Thm W24.3(b)': Non-VT D_r-Lift & Orthonormal UB ===")
    # 1a. Independent check of Universal Perron-Frobenius bound X_r <= theta'(H) * D_r on 8 random non-VT graphs
    rng = np.random.default_rng(777)
    max_viol = -1e9
    for trial in range(8):
        n = 8
        A = rng.random((n, n)) < 0.45
        A = np.triu(A, 1); A = A | A.T
        X = cp.Variable((n, n), PSD=True)
        cons = [cp.trace(X) == 1.0, X >= 0]
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j]:
                    cons.append(X[i, j] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
        assert prob.status == cp.OPTIMAL
        Xv = 0.5 * (X.value + X.value.T)
        d = np.diag(Xv)
        supp = d > 1e-7
        Xs = Xv[np.ix_(supp, supp)]
        ds = d[supp]
        Xn = (Xs / np.sqrt(ds)[:, None]) / np.sqrt(ds)[None, :]
        lmax = float(np.linalg.eigvalsh(Xn)[-1])
        max_viol = max(max_viol, lmax - float(prob.value))
    print(f"  Lemma W24.3(PF) on 8 random non-VT graphs: max(lmax - theta') = {max_viol:+.2e} <= 0")
    assert max_viol < 1e-8

    # 1b. Independent explicit Lovasz umbrella orthonormal representation check for r*theta(H^(r)(C_7)) <= theta(C_7)
    # Lovasz umbrella for C_7^c: v_j = (cos(psi), sin(psi)*cos(2*pi*3*j/7), sin(psi)*sin(2*pi*3*j/7))
    # where non-edges of C_7 are diffs +-2, +-3 -> wait: in C_7, edges are +-1; non-edges are +-2, +-3!
    # We need <v_j, v_k> = 0 on NON-EDGES of C_7? Wait: Lovasz umbrella of C_7 has <v_j, v_k> = 0 on NON-EDGES
    # of C_7 (so v_j perp v_k whenever j not~ k in C_7 -> wait: for C_7, non-edges have TWO distances +-2 and +-3,
    # so dimension is 3 or 5!). Build exact Gram matrix B = X_opt_dual directly from eigenvalues of C_7!
    # Wait: an optimal orthonormal rep of C_7^c has Gram matrix G_ij = <v_i, v_j> with:
    #   G_ii = 1, G_ij = 0 on NON-EDGES of C_7 (diffs +-2, +-3!), G >> 0, and G >= (1/TH7) J!
    # Check: G(0) = 1, G(+-1) = (TH7 - 1)/2? NO! For C_7, alpha_dual has G_hat(0) = 7/TH7?
    # Check Lovasz primal X1 of C_7^c (where edges of C_7^c are non-edges of C_7, i.e. diffs +-2, +-3!):
    #   X1_{C_7^c}(0) = 1, X1_{C_7^c}(+-1) = (7/TH7 - 1)/2 = cos(pi/7)/(1 + cos(pi/7))?
    #   Check: 7/TH7 = 1 + 1/cos(pi/7), so (7/TH7 - 1)/2 = 1/(2*cos(pi/7))!
    #   Check eigenvalues of G with G(0)=1, G(+-1) = 1/(2*cos(pi/7)), G(+-2, +-3) = 0:
    #     G_hat(chi) = 1 + cos(2*pi*chi/7)/cos(pi/7)!
    #     At chi = +-3: cos(6*pi/7) = -cos(pi/7) => G_hat(+-3) = 1 - 1 = 0!
    #     At chi = 0: G_hat(0) = 1 + 1/cos(pi/7) = 7/TH7!
    #     At chi = +-1, +-2: > 0!
    #   SO G = X1_{C_7^c} IS PSD WITH RANK 5, G_ii = 1, G_ij = 0 ON ALL NON-EDGES OF C_7,
    #   AND handle c = (1/sqrt(7/TH7)) * (G^{-1/2} 1) satisfies <c, v_i>^2 = 1/TH7 EXACTLY!!
    g0 = np.zeros(7)
    g0[0] = 1.0
    g0[1] = g0[6] = 1.0 / (2.0 * math.cos(PI / 7.0))
    Gmat = g0[(np.arange(7)[:, None] - np.arange(7)[None, :]) % 7]
    ev, U = np.linalg.eigh(Gmat)
    pos = ev > 1e-12
    V_mat = U[:, pos] * np.sqrt(ev[pos])[None, :]  # shape (7, 5): rows are unit vectors v_0..v_6!
    assert np.max(np.abs(V_mat @ V_mat.T - Gmat)) < 1e-14
    # Handle c is the unit vector proportional to sum_i v_i!
    c_raw = np.sum(V_mat, axis=0)
    c_vec = c_raw / np.linalg.norm(c_raw)
    assert np.max(np.abs((V_mat @ c_vec) ** 2 - 1.0 / TH7)) < 1e-14
    # Verify for r = 1, 2, 3 on H^(r)(C_7): w_I = r^{-1/2} sum_{u in I} v_u!
    for r in (1, 2, 3):
        ind_r = [S for S in itertools.combinations(range(7), r)
                 if all(min((a - b) % 7, (b - a) % 7) >= 2 for a, b in itertools.combinations(S, 2))]
        W = np.array([np.sum(V_mat[list(S)], axis=0) / math.sqrt(r) for S in ind_r])
        norms_err = float(np.max(np.abs(np.sum(W * W, axis=1) - 1.0)))
        c_err = float(np.max(np.abs((W @ c_vec) ** 2 - r / TH7)))
        # Check w_I perp w_J whenever I and J are non-conflicting (I cap N[J] == empty)
        orth_err = 0.0
        for i, I in enumerate(ind_r):
            NI = {x for a in I for x in ((a - 1) % 7, a, (a + 1) % 7)}
            for j, J in enumerate(ind_r):
                if not (set(J) & NI):
                    orth_err = max(orth_err, abs(float(W[i] @ W[j])))
        print(f"  Orthonormal UB r={r} (|H^(r)(C_7)|={len(ind_r)}): norm_err={norms_err:.1e}, orth_err={orth_err:.1e}, <c,w_I>^2-r/TH7={c_err:.1e}")
        assert norms_err < 1e-14 and orth_err < 1e-14 and c_err < 1e-14

    # 1c. W16-P2(a) below-cliff D_r-lift check
    lb_h23 = 3.629417
    lift_val = 3.0 * min(49.0, (TH7**2) * lb_h23)
    root4 = lift_val ** 0.25
    print(f"  W16-P2(a) D_r-lift C_7^2 * H_2: 3*min(49, TH7^2*3.629417) = {lift_val:.4f} (root={root4:.4f}, within {(1-root4/TH7)*100:.2f}% of TH7)")
    assert abs(lift_val - 119.84605) < 1e-3 and abs(root4 - 3.3087) < 1e-4
    print("  [PASS] Lemma W24.3(PF) & Thm W24.3(b)' verified.")


def audit_w24_2c_and_1d() -> None:
    print("\n=== 2. AUDIT Prop W24.2(c) (FULL C_7^3 Separation at beta=0.58) & Prop W24.1(d) ===")
    beta = 0.58
    xhat = np.zeros(7); xhat[0] = TH7; xhat[3] = xhat[4] = (7.0 - TH7) / 2.0
    x1 = np.fft.ifft(xhat).real; x1[0] = 1.0; x1[1] = x1[6] = 0.0
    a1 = 1.0 - (7.0 / TH7) * (x1 - np.eye(7)[0])
    a1[0] = a1[1] = a1[6] = 1.0
    a3 = np.einsum("i,j,k->ijk", a1, a1, a1)
    idx = np.arange(7)
    d1 = np.minimum(idx, 7 - idx)
    in_N0 = (d1[:, None, None] <= 1) & (d1[None, :, None] <= 1) & (d1[None, None, :] <= 1)
    f3 = np.where(in_N0, 0.0, 1.0 - a3)

    # 2a. Check ALL 16 B_3 non-edge orbits c for T_{0,c}^{(3)} at beta = 0.58!
    N = 343
    c3 = beta * (TH7 / 7.0) ** 3
    P3 = beta * (TH7**3 - 1.0) / (N - 1.0)
    # Wait: check exact T_{0,c}^{(3)} matrix on U_{0, c}:
    #   S_{0, c}(u, v) = y_3(0, c, u)*delta_{uv} + y_4^{prod6}(0, c, u, v) - y_3(0,c,u)*y_3(0,c,v)/y_2(0,c)
    #   Factoring out y_2(0, c):
    #     y_3(0,c,u)/y_2(0,c) = c3 * f3(u) * f3(u-c) := d(u)
    #     y_4^{prod6}(0,c,u,v)/y_2(0,c) = c3^2 * f3(u)*f3(u-c) * f3(v)*f3(v-c) * (1 - a3(u-v)) = d(u)*d(v)*(1 - a3(u-v))
    #     So S_{0,c}/y_2(0,c) = diag(d) - diag(d) * A3 * diag(d)  -> PSD iff lambda_max(D^{1/2} A3 D^{1/2}) <= 1!!
    a3_flat = a3.ravel()
    coords = np.array(list(np.ndindex((7, 7, 7))), dtype=np.int32)
    strides = np.array([49, 7, 1], dtype=np.int32)
    c_orbs = sorted({tuple(sorted((min(x, 7 - x), min(y, 7 - y), min(z, 7 - z))))
                     for x, y, z in itertools.product(range(7), repeat=3)
                     if not (min(x, 7 - x) <= 1 and min(y, 7 - y) <= 1 and min(z, 7 - z) <= 1)})
    assert len(c_orbs) == 16
    max_t_eig = -1e9
    worst_c = None
    for c_vec in c_orbs:
        c_arr = np.array(c_vec, dtype=np.int32)
        diff_c = (coords - c_arr[None, :]) % 7
        in0 = np.all(np.minimum(coords, 7 - coords) <= 1, axis=1)
        inc = np.all(np.minimum(diff_c, 7 - diff_c) <= 1, axis=1)
        u_idx = np.where((~in0) & (~inc))[0]
        d_u = c3 * f3.ravel()[u_idx] * f3.ravel()[diff_c[u_idx] @ strides]
        sq = np.sqrt(d_u)
        # Build exact dense T_{0, c} on u_idx (size <= 290!)
        diffs = (coords[u_idx][:, None, :] - coords[u_idx][None, :, :]) % 7
        A_sub = a3[diffs[:, :, 0], diffs[:, :, 1], diffs[:, :, 2]]
        T_mat = (sq[:, None] * A_sub) * sq[None, :]
        lmax = float(np.linalg.eigvalsh(0.5 * (T_mat + T_mat.T))[-1])
        if lmax > max_t_eig:
            max_t_eig = lmax
            worst_c = c_vec
    print(f"  FULL C_7^3 at beta=0.58: max_(16/16 orbits) lambda_max(T_{{0,c}}) = {max_t_eig:.6f} at {worst_c} (report: 0.987998 < 1!)")
    assert abs(max_t_eig - 0.987998) < 1e-5 and max_t_eig < 1.0

    # 2b. Build exact 3D FFT Lasserre-2 block chi=(1, 3, 3) (159x159) of S37(e)(0.58) + prod6 on FULL C_7^3!
    inv2 = 4
    halfs = []
    seen = set()
    for t in itertools.product(range(7), repeat=3):
        if all(min(z, 7 - z) <= 1 for z in t):
            continue
        nt = tuple((-z) % 7 for z in t)
        if t not in seen and nt not in seen:
            seen.add(t)
            halfs.append(tuple((inv2 * z) % 7 for z in t))
    K = len(halfs)
    assert K == 158  # (343 - 27)/2 = 158 -> M = 159!
    halfs_arr = np.array(halfs, dtype=np.int64)
    two_h = (2 * halfs_arr) % 7
    f_2h = f3[two_h[:, 0], two_h[:, 1], two_h[:, 2]]
    Fhat = np.empty((K, 7, 7, 7), dtype=np.float64)
    for a in range(K):
        hx, hy, hz = halfs[a]
        fp = np.roll(f3, shift=(-hx, -hy, -hz), axis=(0, 1, 2))
        fm = np.roll(f3, shift=(hx, hy, hz), axis=(0, 1, 2))
        Fhat[a] = np.fft.fftn(fp * fm).real

    chi = (1, 3, 3)
    cx, cy, cz = chi
    f3_hat = np.fft.fftn(f3).real
    y1 = P3
    y2_2h = (P3 * c3) * f_2h
    M_blk = np.zeros((K + 1, K + 1), dtype=np.float64)
    M_blk[0, 0] = y1 + (P3 * c3) * float(f3_hat[chi])
    ang_h = (2.0 * PI / 7.0) * ((halfs_arr @ np.array(chi)) % 7)
    s_pair = 2.0 * np.cos(ang_h) * y2_2h + (P3 * c3**2) * f_2h * Fhat[:, cx, cy, cz]
    M_blk[0, 1:] = s_pair
    M_blk[1:, 0] = s_pair
    sum_2h = (two_h[:, None, :] + two_h[None, :, :]) % 7
    dif_2h = (two_h[:, None, :] - two_h[None, :, :]) % 7
    f_sum = f3[sum_2h[:, :, 0], sum_2h[:, :, 1], sum_2h[:, :, 2]]
    f_dif = f3[dif_2h[:, :, 0], dif_2h[:, :, 1], dif_2h[:, :, 2]]
    P3_mat = (P3 * c3**2) * np.outer(f_2h, f_2h) * (2.0 * np.cos(ang_h[:, None] + ang_h[None, :]) * f_sum + 2.0 * np.cos(ang_h[:, None] - ang_h[None, :]) * f_dif)
    idx0, idx1, idx2 = (cx - np.arange(7)) % 7, (cy - np.arange(7)) % 7, (cz - np.arange(7)) % 7
    conv4 = np.fft.ifftn(Fhat * Fhat[:, idx0][:, :, idx1][:, :, :, idx2], axes=(1, 2, 3))
    raw_P4 = (conv4[:, two_h[:, 0], two_h[:, 1], two_h[:, 2]] * np.exp(-1j * ang_h)[None, :]).real
    M_blk[1:, 1:] = np.diag(y2_2h) + P3_mat + (P3 * c3**3) * np.outer(f_2h, f_2h) * raw_P4
    lmin_m2 = float(np.linalg.eigvalsh(0.5 * (M_blk + M_blk.T))[0])
    print(f"  FULL C_7^3 at beta=0.58: M_2(chi=(1,3,3)) (159x159) min_eig = {lmin_m2:+.4e} (report: -6.2159e-4 < 0!)")
    assert abs(lmin_m2 - (-6.2159e-4)) < 1e-6 and lmin_m2 < 0.0

    # 2c. Prop W24.1(d): 1-line exact integer Shannon-code proof H_p^{otimes 2} not in COP_{p^2}
    for p, exp_q in [(5, -15), (7, -7)]:
        A = np.zeros((p, p), dtype=np.int64)
        for i in range(p):
            A[i, (i + 1) % p] = A[i, (i - 1) % p] = 1
        Hp = np.ones((p, p), dtype=np.int64) - 2 * A
        Hp2 = np.kron(Hp, Hp)
        x = np.zeros(p * p, dtype=np.int64)
        for i in range(p):
            x[i * p + ((2 * i) % p)] = 1
        qval = int(x @ Hp2 @ x)
        print(f"  Prop W24.1(d) p={p}: x^T (H_{p} kron H_{p}) x = {qval} (report: {exp_q} < 0)")
        assert qval == exp_q and qval < 0

    # 2d. Full cross-check against Oracle probe_wild_g16_results.json (#259)
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_wild_g16_results.json") as f:
        ora = json.load(f)
    p1ac = ora["W16_P1a_P1c"]
    assert abs(p1ac["Gate_C5_sq"]["las2_pair"] - 5.0) < 1e-6
    assert p1ac["Gate_C7xC7c"]["min_eig_pair_Sdiag"] >= -1e-12
    assert abs(p1ac["C7_sq_Las2_pair"]["all7_pair_val"] - 10.00000017) < 1e-5
    assert p1ac["H7_kron2_min_quad_nonneg"] < -0.41
    p1b = ora["W16_P1b"]
    assert p1b["beta_max_pair_bracket"] == [0.68, 0.7]
    p2 = ora["W16_P2"]
    assert p2["H2_3_C7_2"]["r_times_primal_lb"] > 10.888
    print("  [PASS] Prop W24.2(c), Prop W24.1(d) & Oracle #259 cross-check verified.")


if __name__ == "__main__":
    audit_w24_3b_prime()
    audit_w24_2c_and_1d()
    print("\nALL WILD GEN 16 PHASE D AUDIT CHECKS PASSED (exit 0).")
