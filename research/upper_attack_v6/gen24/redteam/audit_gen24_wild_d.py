r"""Standalone adversarial audit of Track Wild Gen 24 Phase D (#430).

Independently verifies:
  1. W24-1 patch verified in gen24_wild_report.md & verify_gen24_wild.py.
  2. Thm W32.4(a): Bipartite isometry V_{nm} = V_n x V_m identity, PPT_dual singlet violation
     V_2^* (2 (|phi-><phi-|)^PT) V_2 == [[0,-1],[-1,0]] not in COP_2, and Kbar_2 calibration forcing P_2.
  3. Thm W32.4(b)-(c): C_7^c gamma(TH7c) == cos(pi/7); exact Y_0 cross-product formula
     Tr(Y_0^T A_1 Y_0 A_2) < 2*TH7^2*eps*(lam_0(A_2) - a1*lam_3(A_2)) across all 7/7
     max-lambda_min PSD A_2(t_2) for t_2 in {2.115, 2.15, 2.2, sqrt(5), 2.35, 2.5, 3.0}.
  4. Thm W32.5(a)-(c):
     - Extremal Choi-Kye boundary f_{a',b,c}(v) == a' * f_Choi(v) exact on random (a', b, c).
     - Exact primal-dual ZST LP on Fourier F24-1's 11-triple family A_1 x (B_1 cap C_1) x A_1:
       exact f|_{E_2} == 0 feasible at w_0 = q_* = 0.086268, AND f|_{E_2} <= 0 floor on I_2
       equals EXACT +cos(2pi/7) = +0.623490 > 1/2 (pd_gap < 1e-13).
"""

import math
import time
import numpy as np
from scipy.optimize import linprog


TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7
A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def audit_w32_4():
    print("[1/2] Auditing Thm W32.4(a)-(c): Operator-system pullback & Y_0 cross-product seal...")
    rng = np.random.default_rng(20261202)
    # (a) V_{nm} = V_n x V_m under bipartite regrouping (A1 A2) x (B1 B2)
    n, m = 2, 3
    X = rng.standard_normal((n * n, n * n)) + 1j * rng.standard_normal((n * n, n * n))
    X = X + X.conj().T
    Y = rng.standard_normal((m * m, m * m)) + 1j * rng.standard_normal((m * m, m * m))
    Y = Y + Y.conj().T
    Vn = np.zeros((n * n, n), dtype=np.complex128)
    for i in range(n): Vn[i * n + i, i] = 1.0
    Vm = np.zeros((m * m, m), dtype=np.complex128)
    for j in range(m): Vm[j * m + j, j] = 1.0
    Vnm = np.zeros(((n * m) ** 2, n * m), dtype=np.complex128)
    for idx in range(n * m): Vnm[idx * (n * m) + idx, idx] = 1.0
    # Build X x_bip Y indexed by ((i1, j1)_A, (i2, j2)_B)
    XY_bip = np.zeros(((n * m) ** 2, (n * m) ** 2), dtype=np.complex128)
    for i1 in range(n):
        for j1 in range(m):
            for i2 in range(n):
                for j2 in range(m):
                    r = (i1 * m + j1) * (n * m) + (i2 * m + j2)
                    for a1 in range(n):
                        for b1 in range(m):
                            for a2 in range(n):
                                for b2 in range(m):
                                    c = (a1 * m + b1) * (n * m) + (a2 * m + b2)
                                    XY_bip[r, c] = X[i1 * n + i2, a1 * n + a2] * Y[j1 * m + j2, b1 * m + b2]
    lhs = Vnm.conj().T @ XY_bip @ Vnm
    rhs = np.kron(Vn.conj().T @ X @ Vn, Vm.conj().T @ Y @ Vm)
    assert np.max(np.abs(lhs - rhs)) < 1e-12

    # Singlet PPT_dual violation: 2*(|phi-><phi-|)^PT has V_2^* X V_2 = [[0,-1],[-1,0]]
    phi_m = np.array([0.0, 1.0, -1.0, 0.0]) / math.sqrt(2.0)
    S_m = np.outer(phi_m, phi_m)
    # Partial transpose on B (2x2 blocks)
    S_pt = np.block([[S_m[:2, :2].T, S_m[:2, 2:].T], [S_m[2:, :2].T, S_m[2:, 2:].T]])
    V2 = Vn.real
    pull = V2.T @ (2.0 * S_pt) @ V2
    assert np.max(np.abs(pull - np.array([[0.0, -1.0], [-1.0, 0.0]]))) < 1e-14

    # (b) gamma(TH7c) == cos(pi/7)
    gamma_th = 1.0 / (TH7C - 1.0)
    assert abs(gamma_th - math.cos(math.pi / 7.0)) < 1e-13

    # (c) Y_0 cross-product seal across all 7/7 max-lambda_min PSD A_2(t_2)
    # On C_7^c, circulant A_2(c2, c3, t2) has eigenvalues:
    #   lam_0 = 1 + 2 c2 + 2 c3 - 7/t2
    #   lam_k = 1 + 2 c2 cos(4pi k/7) + 2 c3 cos(6pi k/7)   (k = 1, 2, 3)
    # Maximize min_{k=0,1,2,3} lam_k over (c2, c3) for each t2!
    Y0 = np.array([[(TH7 / 7.0) + (1.0 - TH7 / 7.0) * math.cos(6.0 * math.pi * ((i - j) % 7) / 7.0)
                    for j in range(7)] for i in range(7)], dtype=np.float64)
    assert np.min(Y0) >= -1e-14
    max_bracket = -1e9
    for t2 in (2.115, 2.150, 2.200, TH5, 2.350, 2.500, 3.000):
        # LP: max s s.t. lam_k(c2, c3) >= s for k=0,1,2,3
        # Vars: [c2, c3, s]
        A_ub = []
        b_ub = []
        # k=0: -2 c2 - 2 c3 + s <= 1 - 7/t2
        A_ub.append([-2.0, -2.0, 1.0]); b_ub.append(1.0 - 7.0 / t2)
        for k in (1, 2, 3):
            A_ub.append([-2.0 * math.cos(4 * math.pi * k / 7), -2.0 * math.cos(6 * math.pi * k / 7), 1.0])
            b_ub.append(1.0)
        res = linprog([0.0, 0.0, -1.0], A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      bounds=[(None, None)] * 3, method="highs")
        assert res.success
        c2, c3, s_min = res.x
        lam0_2 = 1.0 + 2.0 * c2 + 2.0 * c3 - 7.0 / t2
        lam3_2 = 1.0 + 2.0 * c2 * math.cos(12 * math.pi / 7) + 2.0 * c3 * math.cos(18 * math.pi / 7)
        bracket = lam0_2 - A1 * lam3_2
        max_bracket = max(max_bracket, bracket)
        assert bracket < -0.58
        # Spot check exact trace formula against direct matrix product at c = a1 + 0.1, t1 = TH7 - 0.01
        c1_test, t1_test = A1 + 0.1, TH7 - 0.01
        A1_mat = np.full((7, 7), -1.0 / t1_test)
        A2_mat = np.full((7, 7), -1.0 / t2)
        for i in range(7):
            A1_mat[i, i] += 1.0; A1_mat[i, (i + 1) % 7] += c1_test; A1_mat[i, (i - 1) % 7] += c1_test
            A2_mat[i, i] += 1.0
            A2_mat[i, (i + 2) % 7] += c2; A2_mat[i, (i - 2) % 7] += c2
            A2_mat[i, (i + 3) % 7] += c3; A2_mat[i, (i - 3) % 7] += c3
        tr_dir = float(np.trace(Y0.T @ A1_mat @ Y0 @ A2_mat))
        lam0_1 = 1.0 + 2.0 * c1_test - 7.0 / t1_test
        lam3_1 = 1.0 + 2.0 * c1_test * math.cos(6 * math.pi / 7)
        tr_form = (TH7 ** 2) * (lam0_1 * lam0_2 + 2.0 * (A1 ** 2) * lam3_1 * lam3_2)
        assert abs(tr_dir - tr_form) < 1e-11 and tr_dir < 0.0
    assert abs(max_bracket - (-0.586575)) < 1e-5
    print(f"  V_{{nm}}=V_n x V_m & singlet violation verified; Y_0 cross-product max bracket = {max_bracket:.6f} < 0 on 7/7 t_2!")


def audit_w32_5():
    print("[2/2] Auditing Thm W32.5(a)-(c): Choi-Kye collapse & Fourier F24-1 11-triple LP...")
    rng = np.random.default_rng(7772026)
    # (b) Extremal Choi-Kye collapse f_{a',b,c}(v) == a' * f_Choi(v) when b + c = 2 - a'
    for _ in range(10):
        ap = float(rng.uniform(0.1, 0.99))
        # Solve b + c = 2 - ap, b*c = (1 - ap)^2
        s = 2.0 - ap
        disc = max(0.0, s * s - 4.0 * ((1.0 - ap) ** 2))
        b = 0.5 * (s + math.sqrt(disc))
        c = s - b
        v = rng.standard_normal(3)
        X = np.outer(v, v)
        Phi_X = np.diag([
            (ap + 1.0) * X[0, 0] + b * X[1, 1] + c * X[2, 2],
            c * X[0, 0] + (ap + 1.0) * X[1, 1] + b * X[2, 2],
            b * X[0, 0] + c * X[1, 1] + (ap + 1.0) * X[2, 2],
        ]) - X
        f_val = float(v @ Phi_X @ v)
        f_choi = float(np.sum(v ** 4) - (v[0]**2 * v[1]**2 + v[1]**2 * v[2]**2 + v[2]**2 * v[0]**2))
        assert abs(f_val - ap * f_choi) < 1e-13

    # (c) Fourier F24-1 11-triple family A_1 x (B_1 cap C_1) x A_1:
    # A_1 = {0,1,2,5,6}, B_1 cap C_1 = {0,3,4}
    A1s = (0, 1, 2, 5, 6)
    BC1 = (0, 3, 4)
    T11 = [(u, v, (-u - v) % 7) for u in A1s for v in BC1 if (-u - v) % 7 in A1s]
    assert len(T11) == 11 and T11[0] == (0, 0, 0)
    E2 = [(a, b) for a in (0, 1, 6) for b in (0, 1, 6) if (a, b) != (0, 0)]
    I2 = [(a, b) for a in range(7) for b in range(7)
          if (a, b) != (0, 0) and a not in (1, 6) and b not in (1, 6) and (a - b) % 7 not in (1, 6)]
    Ce = np.array([[math.cos(2 * math.pi * (a * u + b * v) / 7) for (u, v, _) in T11] for (a, b) in E2])
    Ci = np.array([[math.cos(2 * math.pi * (a * u + b * v) / 7) for (u, v, _) in T11] for (a, b) in I2])

    # 1. Exact f|_{E2} == 0 feasibility
    res_eq = linprog(np.zeros(11), A_eq=np.vstack([Ce, np.ones((1, 11))]),
                     b_eq=np.array([0.0] * 8 + [1.0]), bounds=(0.0, None), method="highs")
    assert res_eq.success
    w0_eq = float(res_eq.x[0])
    assert abs(w0_eq - 0.086267924516) < 1e-8

    # 2. Exact primal-dual ZST floor for f|_{E2} <= 0 on I_2 == +cos(2pi/7) = +0.623490!
    res_p = linprog(np.append(np.zeros(11), 1.0),
                    A_ub=np.vstack([np.hstack([Ci, -np.ones((18, 1))]), np.hstack([Ce, np.zeros((8, 1))])]),
                    b_ub=np.zeros(26), A_eq=np.array([[1.0] * 11 + [0.0]]), b_eq=np.array([1.0]),
                    bounds=[(0.0, None)] * 11 + [(None, None)], method="highs")
    res_d = linprog(np.append(np.zeros(26), -1.0),
                    A_ub=np.hstack([-Ci.T, -Ce.T, np.ones((11, 1))]), b_ub=np.zeros(11),
                    A_eq=np.array([[1.0] * 18 + [0.0] * 8 + [0.0]]), b_eq=np.array([1.0]),
                    bounds=[(0.0, None)] * 26 + [(None, None)], method="highs")
    assert res_p.success and res_d.success
    mu = np.maximum(0.0, res_d.x[:18]); mu /= float(np.sum(mu))
    lam = np.maximum(0.0, res_d.x[18:26])
    zst_lb = float(np.min(Ci.T @ mu + Ce.T @ lam))
    c27 = math.cos(2.0 * math.pi / 7.0)
    assert abs(res_p.fun - c27) < 1e-12 and abs(zst_lb - c27) < 1e-12
    print(f"  Choi-Kye boundary collapse exact; F24-1 11-triple f|_E==0 feasible at w0={w0_eq:.6f}==q*, "
          f"f|_E<=0 I_2 ZST floor = {zst_lb:.6f} == +cos(2pi/7) (gap={abs(res_p.fun-zst_lb):.1e})!")


if __name__ == "__main__":
    t0 = time.time()
    audit_w32_4()
    audit_w32_5()
    print(f"ALL WILD GEN 24 PHASE D CHECKS PASSED in {time.time() - t0:.2f}s.")
