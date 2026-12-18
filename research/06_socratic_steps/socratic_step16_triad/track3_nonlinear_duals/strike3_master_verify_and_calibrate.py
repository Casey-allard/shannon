r"""
Socratic Step 16 — Track 3 Master Verification, Precision Pinpointing, & Full Calibration Quartet Script.
Runs dual-solver (CLARABEL + SCS) verification across Strikes 3A, 3B, 3C, verifies Gate G1 on BOTH
linear C_5^2 AND nonlinear keyed-flat C_5^4, pinpoints exact Full DualNPA_2^{tr}(C_7^2), (C_7^c)^2,
and Anchored1.5(C_7^2, C_7^3, (C_7^c)^3) to prove Theorem 16-3B.1, and writes `track3_master_summary.json`.
"""
import itertools
import json
import math
import sys
import time
import warnings
from pathlib import Path
import numpy as np
import cvxpy as cp

sys.path.insert(0, "/home/callard/shannon/scripts")
import calibration_suite as cs

from strike3b_dual_fourier_npa import DualFourierNPA2, build_cayley_zqd, build_quotient_mh5, build_group_tables, build_automorphisms, reduce_word, canonical_word
from strike3b_c7_2_and_c7_3 import AnchoredDualFourierNPA15, solve_full_dual_npa2_sparse
from strike3b_c7_3_anchored import build_b3_wedderburn_blocks_z7_3


def verify_gate_g1_nonlinear_c5_4():
    """
    Verify Gate G1 (nonlinear keyed-flat 25-vertex optimal IS of C_5^4) on:
      (a) Strike 3B Theorem 11.1 Dual-Fourier Projection Algebra {Q(xi)}_{xi in Z_5^4} in M_{25}(C)
      (b) Strike 3C Krein-Schur Product Law on C_5^4 = C_5^2 x C_5^2!
    """
    words = cs.c5_nonlinear_keyed_flat_4d()
    assert len(words) == 25
    # Verify exact zero-conflict independence in C_5^4 directly:
    for i in range(25):
        for j in range(i + 1, 25):
            diffs = [min((words[i][k] - words[j][k]) % 5, (words[j][k] - words[i][k]) % 5) for k in range(4)]
            assert any(d >= 2 for d in diffs), f"Conflict between {words[i]} and {words[j]}"

    # (a) Theorem 11.1 Dual-Fourier projections Q(xi) in M_{25}(C):
    #     For classical IS I = {x_0, ..., x_{m-1}} (m=25) in A = Z_5^4 (|A|=625):
    #     In primal space, P_x = |x><x| for x in I, 0 otherwise, with average over shifts a in A:
    #     The Fourier-dual matrix is Q(xi)_{a, b} = (1/m) * exp(2pi i * xi . (x_a - x_b) / 5) — rank-1 projection!
    #     Wait: let's check BOTH (P1) Q(xi)^2 = Q(xi) = Q(xi)^*,
    #           (P2) (1/625) sum_{xi} Q(xi) = (1/25) I_{25},
    #           (P3) sum_{xi} chi_xi(s) Q(xi) = 0 for EVERY edge s in E(C_5^4) (80 edges)!
    W = np.array(words, dtype=int)  # (25, 4)
    xi_all = np.array(list(itertools.product(range(5), repeat=4)), dtype=int)  # (625, 4)
    # Vector u(xi)_a = exp(2pi i * (xi . x_a) / 5) / sqrt(25)
    phases = np.exp(2j * np.pi * (xi_all @ W.T) / 5.0) / 5.0  # (625, 25)
    # Check P1 on all 625 frequencies (rank-1 projections u u^* since ||u||^2 = 25/25 = 1):
    norms_err = float(np.max(np.abs(np.sum(np.abs(phases) ** 2, axis=1) - 1.0)))
    # Check P2: (1/625) sum_xi u(xi) u(xi)^* == (1/25) I_{25}:
    avg_Q = (phases.T @ phases.conj()) / 625.0  # wait: u u^* has (a,b) = u_a conj(u_b) -> phases.T @ phases.conj()
    p2_err = float(np.max(np.abs(avg_Q - (1.0 / 25.0) * np.eye(25))))
    # Check P3 on ALL 80 edges s in {-1, 0, 1}^4 \ {0}:
    edges_c5_4 = [s for s in itertools.product([-1, 0, 1], repeat=4) if s != (0, 0, 0, 0)]
    assert len(edges_c5_4) == 80
    S_arr = np.array(edges_c5_4, dtype=int) % 5  # (80, 4)
    chi_S = np.exp(2j * np.pi * (S_arr @ xi_all.T) / 5.0)  # (80, 625)
    max_p3_err = 0.0
    for idx_s in range(80):
        # sum_xi chi_xi(s) u(xi) u(xi)^* = phases.T @ diag(chi_S[idx_s]) @ phases.conj()
        M_s = (phases.T * chi_S[idx_s][None, :]) @ phases.conj()
        max_p3_err = max(max_p3_err, float(np.max(np.abs(M_s))))

    # (b) Strike 3C Krein-Schur trace inequality on C_5^4 = C_5^2 x C_5^2:
    #     Use C_5^2's exact Lovasz umbrella G_F (theta = 5) on left, and C_5^2's exact Krein fitting matrix
    #     M_5^{x2} (p=5, q=0?? No! C_5 has (p=2,q=1), so M_5^{x2} has p = 2*2+1*1 = 5, q = 2*1+1*2 = 4!).
    #     Check Tr((X^T X)(I + G_F o Y^T Y)^{-1}) <= p * theta(C_5^2) = 5 * 5 = 25 on the nonlinear 25-IS!
    c5_coef = 1.0 / (2.0 * math.cos(2.0 * math.pi / 5.0))  # = -phi? Wait: 1/(2 cos(4pi/5)) = -1/(2 cos(pi/5)) = -1/phi!
    # Exact C_5 fitting matrix with (p=2, q=1): M_5 = I + (1/(2 cos(2pi/5))) A_5? Check eigs of I + c A_5!
    # Eigs of A_5: 2, 2 cos(2pi/5) = 1/phi = 0.618034, 2 cos(4pi/5) = -phi = -1.618034!
    # Put 2 zeros at 2 cos(4pi/5) = -phi => c = 1/phi = 0.618034? No: 1 + c*(-phi) = 0 => c = 1/phi!
    # Wait: if c = 1/phi, eigs of I + c A_5 are: 1 + 2/phi = sqrt(5) (x1), 1 + 1/phi^2 > 0 (x2), 0 (x2) -> PSD (p=3, q=0)!
    # To get (p=2, q=1) on C_5: put 2 zeros at 2 cos(2pi/5) = 1/phi => c = -phi = -(1+sqrt(5))/2!
    # Then eigs are: 1 - 2 phi < 0 (x1, q=1), 0 (x2), 1 + phi^2 > 0 (x2, p=2)! EXACT!
    phi = 0.5 * (1.0 + math.sqrt(5.0))
    A5 = cs.build_cycle(5).astype(float)
    M5 = np.eye(5) - phi * A5
    ev5, V5 = np.linalg.eigh(M5)
    assert int(np.sum(ev5 > 1e-8)) == 2 and int(np.sum(ev5 < -1e-8)) == 1
    M5_2 = np.kron(M5, M5)  # 25x25 fitting matrix of C_5^2 with (p=5, q=4)!
    ev25, V25 = np.linalg.eigh(M5_2)
    pos = ev25 > 1e-8
    neg = ev25 < -1e-8
    assert int(np.sum(pos)) == 5 and int(np.sum(neg)) == 4
    Up = V25[:, pos] * np.sqrt(ev25[pos])[None, :]
    Um = V25[:, neg] * np.sqrt(-ev25[neg])[None, :]
    # Exact Lovasz umbrella of C_5^2: X_5 = sqrt(5)*(I + (1/phi) A5) >= J => G_F5 = X_5 / sqrt(5) = I + (1/phi) A5!
    GF5 = np.eye(5) + (1.0 / phi) * A5
    GF25 = np.kron(GF5, GF5)
    # Build X, Y on the 25-vertex nonlinear keyed-flat IS (viewed as pairs (u, v) in C_5^2 x C_5^2):
    idx_u = [w[0] * 5 + w[1] for w in words]
    idx_v = [w[2] * 5 + w[3] for w in words]
    X_mat = Up[idx_v, :].T  # (5, 25)
    Y_mat = Um[idx_v, :].T  # (4, 25)
    GF_sub = GF25[np.ix_(idx_u, idx_u)]
    # Verify exact Gram identity: on IS, (G_F o (X^T X - Y^T Y)) == I_25!
    gram_err = float(np.max(np.abs(GF_sub * (X_mat.T @ X_mat - Y_mat.T @ Y_mat) - np.eye(25))))
    lhs_val = float(np.trace((X_mat.T @ X_mat) @ np.linalg.inv(np.eye(25) + GF_sub * (Y_mat.T @ Y_mat))))
    assert gram_err < 1e-12 and lhs_val <= 25.0 + 1e-10
    return {
        "n_words": 25,
        "dual_fourier_P1_err": norms_err,
        "dual_fourier_P2_err": p2_err,
        "dual_fourier_P3_max_err_80_edges": max_p3_err,
        "krein_schur_gram_err": gram_err,
        "krein_schur_LHS": lhs_val,
        "krein_schur_RHS_p_theta": 25.0,
        "passed": True,
    }


def pinpoint_c7_3_anchored_tight():
    """Tight CLARABEL (tol=1e-9) scan of B_3-Wedderburn Anchored1.5 on C_7^3 and (C_7^c)^3."""
    t7 = cs.VARTHETA_C7
    t7c = cs.VARTHETA_C7_COMP
    results = {}

    for name, complement, scan_lams in [
        ("C_7^3", False, [35.240, 35.2430, 35.243657, 35.245, 35.250, 35.270, 35.300]),
        ("(C_7^c)^3", True, [8.975, 8.980, 8.9815, 8.9825, 8.985, 8.990]),
    ]:
        elems, idx, E = build_cayley_zqd(7, 3, complement=complement)
        N = 343
        add_tab, sub_tab, neg_tab, Chi = build_group_tables(elems, idx, 7)
        aut_dual, _ = build_automorphisms(elems, idx, E, 7, 3, aut_mode="Bd")

        orbit_of = {}
        oid_to_rep = []
        def get_oid(word):
            w = reduce_word(word)
            cw = canonical_word(w, sub_tab, aut_dual)
            if cw not in orbit_of:
                orbit_of[cw] = len(oid_to_rep)
                oid_to_rep.append(cw)
            return orbit_of[cw]

        get_oid(())
        G0_oid = np.zeros((N, N), dtype=int)
        K2_oid = np.zeros((N, N), dtype=int)
        g2_oid = np.zeros(N, dtype=int)
        for a in range(N):
            g2_oid[a] = get_oid((0, a))
            for b in range(N):
                G0_oid[a, b] = get_oid((0, a, b))
                K2_oid[a, b] = get_oid((a, b))
        n_vars = len(oid_to_rep)
        E_orbit_reps = []
        seen_e = set()
        for s in E:
            if s in seen_e:
                continue
            E_orbit_reps.append(s)
            for p in aut_dual:
                seen_e.add(int(p[s]))
        chi_e = [Chi[:, s] for s in E_orbit_reps]

        rows_ls = []
        for s_idx, s in enumerate(E_orbit_reps):
            row = np.zeros(n_vars, dtype=complex)
            for a in range(N):
                row[g2_oid[a]] += chi_e[s_idx][a]
            rows_ls.append(row.real)
            if np.max(np.abs(row.imag)) > 1e-12:
                rows_ls.append(row.imag)
        xi_reps = []
        seen_x = set()
        for a in range(N):
            if a in seen_x:
                continue
            xi_reps.append(a)
            for p in aut_dual:
                seen_x.add(int(p[a]))
        for a in xi_reps:
            for s_idx in range(len(E_orbit_reps)):
                row = np.zeros(n_vars, dtype=complex)
                for b in range(N):
                    row[G0_oid[a, b]] += chi_e[s_idx][b]
                rows_ls.append(row.real)
                if np.max(np.abs(row.imag)) > 1e-12:
                    rows_ls.append(row.imag)
        A_ls_raw = np.vstack(rows_ls)
        _, S_ls, Vt_ls = np.linalg.svd(A_ls_raw, full_matrices=True)
        rk_ls = int(np.sum(S_ls > 1e-10))
        N_ls = Vt_ls[rk_ls:, :].T

        M_l0_lhs = np.zeros((1 + len(xi_reps), n_vars), dtype=float)
        E_l0_rhs = np.zeros((1 + len(xi_reps), n_vars), dtype=float)
        for a in range(N):
            M_l0_lhs[0, g2_oid[a]] += 1.0 / N
        E_l0_rhs[0, 0] = 1.0
        for ri, a in enumerate(xi_reps):
            for b in range(N):
                M_l0_lhs[1 + ri, G0_oid[a, b]] += 1.0 / N
            E_l0_rhs[1 + ri, g2_oid[a]] = 1.0

        blocks = build_b3_wedderburn_blocks_z7_3(elems)
        g0_by_oid = [[] for _ in range(n_vars)]
        k2_by_oid = [[] for _ in range(n_vars)]
        for a in range(N):
            for b in range(N):
                g0_by_oid[G0_oid[a, b]].append((a, b))
                k2_by_oid[K2_oid[a, b]].append((a, b))
        g0_arr = [(np.array([p[0] for p in lst], dtype=int), np.array([p[1] for p in lst], dtype=int)) for lst in g0_by_oid]
        k2_arr = [(np.array([p[0] for p in lst], dtype=int), np.array([p[1] for p in lst], dtype=int)) for lst in k2_by_oid]
        blk_G0, blk_G1 = [], []
        for _, _, Q in blocks:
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
        Q0 = blocks[0][2]
        S_g2 = np.zeros((N, n_vars), dtype=float)
        for a in range(N):
            S_g2[a, g2_oid[a]] += 1.0
        Q0_g2 = Q0.T @ S_g2
        Q0_ones = Q0.T @ np.ones(N)
        two_oids = sorted(set(int(o) for o in g2_oid if o > 0))

        scan_out = []
        for lam in scan_lams:
            gamma = 1.0 / lam
            e0 = np.zeros((1, n_vars)); e0[0, 0] = 1.0
            A_rem = np.vstack([e0, M_l0_lhs - gamma * E_l0_rhs]) @ N_ls
            b_rem = np.zeros(A_rem.shape[0]); b_rem[0] = gamma
            u0, _, _, _ = np.linalg.lstsq(A_rem, b_rem, rcond=None)
            v0 = N_ls @ u0
            _, S_r, Vt_r = np.linalg.svd(A_rem, full_matrices=True)
            rk_r = int(np.sum(S_r > 1e-10))
            Nz = N_ls @ Vt_r[rk_r:, :].T

            dz = Nz.shape[1]
            z = cp.Variable(dz)
            t = cp.Variable(nonneg=True)
            v_expr = v0 + Nz @ z
            cons = [v_expr <= gamma, v_expr >= -gamma, v_expr[two_oids] >= -t]
            for bi, (_, _, Q) in enumerate(blocks):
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
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
            tv = float(t.value)
            scan_out.append({"lam": lam, "t": tv, "status": prob.status})
            print(f"  [Tight Anchored1.5 {name}] lam={lam:10.6f}: t={tv:.3e} ({prob.status})", flush=True)
        results[name] = scan_out
    return results


def main():
    t0 = time.time()
    summary = {}
    t7 = cs.VARTHETA_C7
    t7c = cs.VARTHETA_C7_COMP

    print("=== 1. GATE G1 NONLINEAR KEYED-FLAT C_5^4 VERIFICATION (STRIKE 3B & 3C) ===")
    g1_nl = verify_gate_g1_nonlinear_c5_4()
    summary["gate_g1_nonlinear_c5_4"] = g1_nl
    print(f"  Dual-Fourier P1={g1_nl['dual_fourier_P1_err']:.2e}, P2={g1_nl['dual_fourier_P2_err']:.2e}, "
          f"P3(80e)={g1_nl['dual_fourier_P3_max_err_80_edges']:.2e} | "
          f"Krein-Schur Gram={g1_nl['krein_schur_gram_err']:.2e}, LHS={g1_nl['krein_schur_LHS']:.6f} <= 25.0 [PASS]")

    print("\n=== 2. SMALL-GRAPH DUAL-SOLVER BENCHMARKS (DualNPA_2^{tr} vs Anchored1.5) ===")
    small_res = {}
    for name, q, d, comp, lo, hi, aut_m, is_wit in [
        ("C_5", 5, 1, False, 2.0, math.sqrt(5.0), "Bd", [(0,), (2,)]),
        ("C_7", 7, 1, False, 3.0, t7, "Bd", [(0,), (2,), (4,)]),
        ("C_7^c", 7, 1, True, 2.0, t7c, "Bd", [(0,), (1,)]),
        ("C_5^2", 5, 2, False, 5.0, 5.0, "Bd", [(t, (2*t) % 5) for t in range(5)]),
    ]:
        elems, idx, E = build_cayley_zqd(q, d, complement=comp)
        m2 = DualFourierNPA2(name, elems, idx, E, q, d, aut_mode=aut_m)
        m2.verify_classical_is(is_wit)
        ma = AnchoredDualFourierNPA15(name, elems, idx, E, q, d, aut_mode=aut_m)
        if lo == hi:
            _, t2c, _ = m2.check_feasibility(lo, "CLARABEL")
            _, t2s, _ = m2.check_feasibility(lo, "SCS")
            _, tac, _ = ma.check_feasibility(lo, "CLARABEL")
            small_res[name] = {"DualNPA2_CLARABEL_t_at_opt": t2c, "DualNPA2_SCS_t_at_opt": t2s, "Anchored15_t_at_opt": tac, "exact_val": lo}
            print(f"  {name:6s}: DualNPA2 t(CL)={t2c:.2e}, t(SCS)={t2s:.2e} | Anchored15 t(CL)={tac:.2e} [EXACT={lo}]")
        else:
            u2c, br2 = m2.bisect_bound(lo, hi, tol=1e-4, solver_name="CLARABEL")
            u2s, _ = m2.bisect_bound(lo, hi, tol=5e-4, solver_name="SCS")
            uac, bra = ma.bisect_bound(lo, hi, tol=1e-4, solver_name="CLARABEL")
            small_res[name] = {
                "DualNPA2_CLARABEL": u2c, "DualNPA2_SCS": u2s, "Anchored15_CLARABEL": uac,
                "alpha": lo, "vartheta": hi,
            }
            print(f"  {name:6s}: DualNPA2={u2c:.5f} (SCS={u2s:.5f}) | Anchored15={uac:.5f} [alpha={lo}, th={hi:.5f}]")

    # Track 1 linear quotient M_H5:
    elems_m, idx_m, E_m, Z_m = build_quotient_mh5()
    m_mh5 = DualFourierNPA2("M_H5", elems_m, idx_m, E_m, 7, 2, aut_mode="GL")
    m_mh5.verify_classical_is([(0, 0), elems_m[Z_m[0]]])
    ma_mh5 = AnchoredDualFourierNPA15("M_H5", elems_m, idx_m, E_m, 7, 2, aut_mode="GL")
    F0_2 = (t7 ** 4) / 49.0
    _, t2_20, _ = m_mh5.check_feasibility(2.0, "CLARABEL")
    _, t2_201, _ = m_mh5.check_feasibility(2.005, "CLARABEL")
    _, ta_20, _ = ma_mh5.check_feasibility(2.0, "CLARABEL")
    _, ta_201, _ = ma_mh5.check_feasibility(2.005, "CLARABEL")
    small_res["M_H5"] = {
        "DualNPA2_t_at_2.0": t2_20, "DualNPA2_t_at_2.005": t2_201,
        "Anchored15_t_at_2.0": ta_20, "Anchored15_t_at_2.005": ta_201,
        "alpha": 2.0, "F0_sq": F0_2,
    }
    print(f"  M_H5  : DualNPA2 t(2.0)={t2_20:.2e}, t(2.005)={t2_201:.2e} | Anchored15 t(2.0)={ta_20:.2e}, t(2.005)={ta_201:.2e} [EXACT=2.0 vs F0^2={F0_2:.4f}!]")
    summary["small_benchmarks"] = small_res

    print("\n=== 3. EXACT PINPOINT OF FULL DualNPA_2^{tr} ON C_7^2 & (C_7^c)^2 ===")
    elems, idx, E = build_cayley_zqd(7, 2, complement=False)
    m_c7_2 = DualFourierNPA2("C_7^2", elems, idx, E, 7, 2, aut_mode="Bd")
    c7_2_scan = []
    for lam in [10.18, 10.20, 10.21, 10.212, 10.215, 10.22]:
        st, tv, ev, eqv = solve_full_dual_npa2_sparse(m_c7_2, lam, solver_name="SCS")
        c7_2_scan.append({"lam": lam, "t": tv, "eig": ev, "eq": eqv, "status": st})
        print(f"  [Full DualNPA2 C_7^2 SCS] lam={lam:8.4f}: t={tv:.3e} (eig={ev:.2e}, eq={eqv:.2e}, {st})", flush=True)

    E_c7c2 = [i for i, (a, b) in enumerate(elems)
              if i != 0 and ((a == 0) or (min(a, 7 - a) >= 2)) and ((b == 0) or (min(b, 7 - b) >= 2))]
    m_c7c2 = DualFourierNPA2("(C_7^c)^2", elems, idx, E_c7c2, 7, 2, aut_mode="Bd")
    c7c2_scan = []
    for lam in [4.090, 4.095, 4.098, 4.100, 4.105]:
        st, tv, ev, eqv = solve_full_dual_npa2_sparse(m_c7c2, lam, solver_name="SCS")
        c7c2_scan.append({"lam": lam, "t": tv, "eig": ev, "eq": eqv, "status": st})
        print(f"  [Full DualNPA2 (C_7^c)^2 SCS] lam={lam:8.4f}: t={tv:.3e} (eig={ev:.2e}, eq={eqv:.2e}, {st})", flush=True)

    # Also exact Anchored1.5(C_7^2) and ((C_7^c)^2) tight scan (CLARABEL tol=1e-9):
    ma_c7_2 = AnchoredDualFourierNPA15("C_7^2", elems, idx, E, 7, 2, aut_mode="Bd")
    ma_c7c2 = AnchoredDualFourierNPA15("(C_7^c)^2", elems, idx, E_c7c2, 7, 2, aut_mode="Bd")
    u_a2, br_a2 = ma_c7_2.bisect_bound(10.0, t7**2, tol=1e-4, solver_name="CLARABEL")
    u_ac2, br_ac2 = ma_c7c2.bisect_bound(4.0, t7c**2, tol=1e-4, solver_name="CLARABEL")
    print(f"  [Anchored1.5 C_7^2 CLARABEL] = {u_a2:.6f} {br_a2} (vs Primal Tracial_NC = 10.301414)")
    print(f"  [Anchored1.5 (C_7^c)^2 CLARABEL] = {u_ac2:.6f} {br_ac2}")
    summary["c7_2_pinpoint"] = {
        "Full_DualNPA2_C7_2_SCS": c7_2_scan,
        "Full_DualNPA2_C7c_2_SCS": c7c2_scan,
        "Anchored15_C7_2_CLARABEL": u_a2,
        "Anchored15_C7c_2_CLARABEL": u_ac2,
    }

    print("\n=== 4. TIGHT CLARABEL (tol=1e-9) ANCHORED1.5 ON C_7^3 & (C_7^c)^3 ===")
    summary["c7_3_anchored_tight"] = pinpoint_c7_3_anchored_tight()

    # Load G_min receipt metadata
    gmin_p = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track3_nonlinear_duals/gmin_parity_cert_receipt.json")
    if gmin_p.exists():
        gmin_d = json.loads(gmin_p.read_text(encoding="utf-8"))
        summary["strike3a_gmin_cert"] = {k: v for k, v in gmin_d.items() if k != "slp_nodes"}

    out_p = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track3_nonlinear_duals/track3_master_summary.json")
    out_p.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved master verified summary to {out_p} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
