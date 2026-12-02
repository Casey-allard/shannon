r"""Standalone verification script for Gen 23 Phase D — Track Wild.

Verifies all Gen 23 Phase D audit fixes, cross-pollination theorems (#406 Items (a)-(c)), and Oracle
W23-P1/P2 & W23-W2-1 synthesis (100% standalone, single-threaded, 2 GiB, -B -u -W error, zero
warnings, zero oracle/redteam/other-track imports):

  1. Audit Fix W23-1 (#396) & Symmetrized T_3^{sym} G3 Refutation:
     - Verifies exact Stirling asymptotics of balanced {0,1,3,5}^n Sperner codes:
       * fixed k = n/4: C(n, k, k, n-2k) 2^{n-2k} ~ (2*sqrt(2)/pi) * 4^n / n;
       * unrestricted #_0 = #_1: sum_k C(n, k, k, n-2k) 2^{n-2k} == C(2n, n) ~ (1/sqrt(pi)) * 4^n / sqrt(n).
     - Verifies Red-Team #396's G3 refutation of symmetrized T_3^{sym} (84 free on C_7, 60 free on C_5)
       at n = 3 via independent triple {(0,2,1),(1,0,2),(2,1,0)} in BOTH C_5^3 and C_7^3.

  2. Thm W31.4(a)-(c) [Cross-Pollination Resolution of Fourier #400 Hook #1 & #406(b) (G75(a) x W31.2(a))
     + High-n Quartic Divergence Synthesis (W23-P1 #399)]:
     - (a) Independently verifies Fourier's Thm G75(a) closed-form 3-triple kernel (max on 8 edges
           == 1/2 - alpha_1 == -0.05495813 < 0, max on 18 independent pairs == +0.791053 > 0), AND
           proves via exact primal-dual ZST LP over all 16 nonzero tri-shell triples that suppressing
           the 18 independent pairs hits a strict positive floor t^* = +0.079417 > 0 (+0.210016 > 0
           on all 40 non-box pairs).
     - (b) Odd-parity & sign-preserving 1D tensorization no-go (#406(b)):
           * Spatial odd-parity (sin) vanishes identically on every linear code C_n = -C_n;
           * Exact zero-edge f|_E == 0 over ALL 17 tri-shell triples (w >= 0, sum w = 1) is
             STRICTLY INFEASIBLE, certified ZST by an explicit Farkas vector y in [-1, 1]^8 with
             min_{j=1..17} (C_e^T y)_j = +0.076064 > 0;
           * Enforcing f|_E <= 0 over ALL 17 tri-shell triples raises the exact primal-dual ZST
             floor on the 18 independent pairs from +0.079417 to EXACTLY +1/2 (+0.500000)!
     - (c) Verifies the exact nonzero dual-edge 3-point Poisson identity
           1 + #tri + 3|W_r cap {0,+-1}^n \ {0}| == |C_n|^{-2} sum_{x,y in C_n} prod phi_3(x_i, y_i)
           on a nonzero dual-edge linear code (confirming #396's stress check), framing W23-P1's
           within-shell (E_4/A^2 flips 1.20x-1.45x > Rand) vs cross-shell quartic bifurcation.

  3. Thm W31.5(a)-(c) [Complete 3-Tensor Closure (W31.3 x W2-12 x S76(a)-(c) x #401 W23-P2 & #403 W23-W2-1),
     Twin Active-Box L^2 Seal, & Exact Rank-2 Signed-Primal P_L-Leakage Conservation Law (W30.1(a) x S77(c))]:
     - (a) Exact 5-level 3-tensor support hierarchy on C_5/C_7 (K_3 < T_3 < E_{12}^+ vs T_3^sym, W_3),
           exact K_L tree flattening ranks matching Oracle #401 W23-P2 (3.556893 on C_5, 5.593445 on C_7),
           plus independent verification of Spectrum Thm S76(b) (3 Haemers submatrices D^{(1,2,3)} in
           F(C_7) inside every T in E_{12}^+(C_7), singular-value interlacing => Psi_{p,theta} >= psi_p)
           and Thm S76(c) (|<T, <7>>| == 7 => ||T|| >= 7 for every dual crossnorm with ||<7>||_* <= 1).
     - (b) Exact numeric check of the twin unweighted active-box L^2 seals:
           linear Rand-W_r (5/TH7 = 1.507083) < nonlinear mean-cap (7/TH7 = 2.109916)
           < Active-Mode Conservation minimal-weight threshold (1/ell_3 = 2.801938).
     - (c) Exact Rank-2 Signed-Primal Reformulation z := 2v - mu & 2-Line P_L-Leakage Conservation Law
           fusing Gen 22 Thm W30.1(a) with Spectrum Thm S77(c) (#406(c)): verified with zero-cost LPs
           on C_5^2 (G1 exact snap Y_2(2,0)=0 via z(2)=-phi, literally replicating Shannon's {(t,2t)}!),
           C_7^2 (exact snap Y_2(3,0)=0 via closed-form z(3)=-1, dist-2 drops 0.801938 -> 0.286208),
           and G_3^2 = C_7^3[1^perp]^2 (exact 6-digit match Y_2(r_4,0) = 0.370462 to Spectrum S77(c),
           exact 100% snap on orbits r=2,5,6, and P_L-conservation identity err < 1e-15).
"""

from __future__ import annotations

import itertools
import math
import time
import numpy as np
from scipy.optimize import linprog


TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(4)], dtype=np.float64)
A1 = 1.0 / (-2.0 * float(COS7[3]))
Z1 = 1.0 + 2.0 * A1


def verify_w23_1_and_sym_t3() -> None:
    print("=== [1] Audit Fix W23-1 (Sperner Multinomial Scaling) & Symmetrized T_3 G3 Refutation (#396) ===")
    n = 4000
    k = n // 4
    log_fixed = (
        math.lgamma(n + 1) - 2.0 * math.lgamma(k + 1) - math.lgamma(n - 2 * k + 1) + (n - 2 * k) * math.log(2.0)
    )
    ratio_fixed = math.exp(log_fixed - n * math.log(4.0)) * n
    asymp_fixed = 2.0 * math.sqrt(2.0) / math.pi
    assert abs(ratio_fixed - asymp_fixed) / asymp_fixed < 1e-3

    # Exact identity sum_k C(n, k, k, n-2k) 2^{n-2k} == C(2n, n) ~ (1/sqrt(pi)) * 4^n / sqrt(n)
    n10 = 10
    sum10 = sum(
        math.comb(n10, j) * math.comb(n10 - j, j) * (2 ** (n10 - 2 * j))
        for j in range(n10 // 2 + 1)
    )
    assert sum10 == math.comb(2 * n10, n10)
    log_unrest = math.lgamma(2 * n + 1) - 2.0 * math.lgamma(n + 1)
    ratio_unrest = math.exp(log_unrest - n * math.log(4.0)) * math.sqrt(n)
    asymp_unrest = 1.0 / math.sqrt(math.pi)
    assert abs(ratio_unrest - asymp_unrest) / asymp_unrest < 1e-3
    print(f"  W23-1 fixed-k (n={n}): ratio*n = {ratio_fixed:.6f} == 2*sqrt(2)/pi = {asymp_fixed:.6f}")
    print(f"  W23-1 unrestricted (#_0=#_1): exact == C(2n,n), ratio*sqrt(n) = {ratio_unrest:.6f} == 1/sqrt(pi) = {asymp_unrest:.6f}")

    def eq_or_adj(p: int, a: int, b: int) -> bool:
        return min((a - b) % p, (b - a) % p) <= 1

    def in_sym_T3(p: int, a: int, b: int, c: int) -> bool:
        return (int(eq_or_adj(p, a, b)) + int(eq_or_adj(p, b, c)) + int(eq_or_adj(p, a, c))) >= 2

    triple3 = ((0, 2, 1), (1, 0, 2), (2, 1, 0))
    for p, exp_free in [(5, 60), (7, 84)]:
        nnz_sym = sum(1 for a in range(p) for b in range(p) for c in range(p) if in_sym_T3(p, a, b, c))
        assert nnz_sym - p == exp_free
        for i in range(3):
            for j in range(i + 1, 3):
                assert not all(eq_or_adj(p, triple3[i][m], triple3[j][m]) for m in range(3))
        for m in range(3):
            assert in_sym_T3(p, triple3[0][m], triple3[1][m], triple3[2][m])
        print(f"  Symmetrized T_3^{{sym}}(C_{p}) ({exp_free} free): FAILS G3 at n=3 via {triple3}")


def verify_thm_w31_4() -> None:
    print("\n=== [2] Thm W31.4(a)-(c): Fourier G75(a) x W31.2(a) Primal-Dual & Farkas Seals + Dual-Edge Poisson ===")

    A1s, B1s, C1s = {0, 1, 2, 5, 6}, {0, 1, 3, 4, 6}, {0, 2, 3, 4, 5}
    triples17 = [(u, v, (-(u + v)) % 7) for u in A1s for v in B1s if (-(u + v)) % 7 in C1s]
    triples16 = [t for t in triples17 if t != (0, 0, 0)]
    assert len(triples17) == 17 and len(triples16) == 16

    edges = [(a % 7, b % 7) for a in (-1, 0, 1) for b in (-1, 0, 1) if not (a == 0 and b == 0)]
    indep_pairs = [
        (a, b) for a in range(7) for b in range(7)
        if not (a == 0 and b == 0)
        and (a == 0 or min(a, 7 - a) >= 2)
        and (b == 0 or min(b, 7 - b) >= 2)
        and (a == b or min((a - b) % 7, (b - a) % 7) >= 2)
    ]
    non_box = [(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0) and (a, b) not in edges]
    assert len(edges) == 8 and len(indep_pairs) == 18 and len(non_box) == 40

    # (a1) Verify Fourier's G75(a) closed-form 3-triple kernel on 8 edges vs 18 indep pairs
    w_g75 = {
        (2, 0, 5): 1.0 - A1, (5, 0, 2): 1.0 - A1,
        (1, 4, 2): 2.0 - 1.0 / A1, (6, 3, 5): 2.0 - 1.0 / A1,
        (2, 3, 2): A1 + 1.0 / A1 - 2.0, (5, 4, 5): A1 + 1.0 / A1 - 2.0,
    }
    phi_g75 = np.zeros((7, 7))
    for a in range(7):
        for b in range(7):
            phi_g75[a, b] = 0.5 * sum(wt * math.cos(2.0 * math.pi * (a * u + b * v) / 7.0) for (u, v, _), wt in w_g75.items())
    max_e = max(phi_g75[e] for e in edges)
    max_ind = max(phi_g75[p] for p in indep_pairs)
    assert abs(max_e - (0.5 - A1)) < 1e-12 and max_ind > 0.79
    print(f"  (a1) Fourier G75(a) kernel: max on 8 edges = {max_e:+.6f} (== 1/2 - a1), "
          f"max on 18 indep pairs = {max_ind:+.6f} (shifted +{A1-0.5:.4f} -> {max_ind + A1 - 0.5:+.6f})")

    # (a2) Unconstrained 16-triple primal-dual ZST LP floor on 18 indep pairs (+0.079417) & 40 non-box pairs (+0.210016)
    for lbl, target_set, exp_t in [("18 indep pairs (C_n^2)", indep_pairs, 0.079417), ("40 non-box pairs", non_box, 0.210016)]:
        m_tri = len(triples16)
        m_t = len(target_set)
        C = np.array([[math.cos(2.0 * math.pi * (a * u + b * v) / 7.0) for (u, v, _) in triples16] for (a, b) in target_set])
        res_p = linprog(np.array([0.0] * m_tri + [1.0]),
                        A_ub=np.hstack([C, -np.ones((m_t, 1))]), b_ub=np.zeros(m_t),
                        A_eq=np.array([[1.0] * m_tri + [0.0]]), b_eq=np.array([1.0]),
                        bounds=[(0.0, None)] * m_tri + [(None, None)], method="highs")
        res_d = linprog(np.array([0.0] * m_t + [-1.0]),
                        A_ub=np.hstack([-C.T, np.ones((m_tri, 1))]), b_ub=np.zeros(m_tri),
                        A_eq=np.array([[1.0] * m_t + [0.0]]), b_eq=np.array([1.0]),
                        bounds=[(0.0, None)] * m_t + [(None, None)], method="highs")
        assert res_p.success and res_d.success
        mu_star = np.maximum(0.0, res_d.x[:m_t])
        mu_star /= float(np.sum(mu_star))
        zst_lb = float(np.min(C.T @ mu_star))
        assert abs(res_p.fun - exp_t) < 1e-5 and abs(res_p.fun - zst_lb) < 1e-10 and zst_lb > 0.079
        print(f"  (a2) 16-triple LP on {lbl:22s}: primal t* = {res_p.fun:+.6f}, ZST dual LB = {zst_lb:+.6f} "
              f"(pd_gap = {abs(res_p.fun - zst_lb):.1e})")

    # (b) Odd-parity & sign-preserving 1D tensorization no-go (#406(b)):
    #   (b1) Exact zero-edge f|_E == 0 over ALL 17 tri-shell triples (w >= 0, sum w = 1) is Farkas-INFEASIBLE!
    Ce17 = np.array([[math.cos(2.0 * math.pi * (a * u + b * v) / 7.0) for (u, v, _) in triples17] for (a, b) in edges])
    Ci17 = np.array([[math.cos(2.0 * math.pi * (a * u + b * v) / 7.0) for (u, v, _) in triples17] for (a, b) in indep_pairs])
    res_farkas = linprog(np.array([0.0] * 8 + [-1.0]),
                         A_ub=np.hstack([-Ce17.T, np.ones((17, 1))]), b_ub=np.zeros(17),
                         bounds=[(-1.0, 1.0)] * 8 + [(None, None)], method="highs")
    assert res_farkas.success
    y_farkas = res_farkas.x[:8]
    farkas_min = float(np.min(Ce17.T @ y_farkas))
    assert farkas_min > 0.076
    #   (b2) Enforcing f|_E <= 0 over ALL 17 tri-shell triples forces exact ZST floor t* == +0.500000 on 18 indep pairs!
    res_le_p = linprog(np.array([0.0] * 17 + [1.0]),
                       A_ub=np.vstack([np.hstack([Ce17, np.zeros((8, 1))]), np.hstack([Ci17, -np.ones((18, 1))])]),
                       b_ub=np.zeros(26),
                       A_eq=np.array([[1.0] * 17 + [0.0]]), b_eq=np.array([1.0]),
                       bounds=[(0.0, None)] * 17 + [(None, None)], method="highs")
    res_le_d = linprog(np.array([0.0] * 26 + [-1.0]),
                       A_ub=np.hstack([-Ce17.T, -Ci17.T, np.ones((17, 1))]), b_ub=np.zeros(17),
                       A_eq=np.array([[0.0] * 8 + [1.0] * 18 + [0.0]]), b_eq=np.array([1.0]),
                       bounds=[(0.0, None)] * 26 + [(None, None)], method="highs")
    assert res_le_p.success and res_le_d.success
    lam_d = np.maximum(0.0, res_le_d.x[:8])
    mu_d = np.maximum(0.0, res_le_d.x[8:26])
    mu_d /= float(np.sum(mu_d))
    zst_half = float(np.min(Ce17.T @ lam_d + Ci17.T @ mu_d))
    assert abs(res_le_p.fun - 0.5) < 1e-10 and abs(zst_half - 0.5) < 1e-10
    print(f"  (b1) 17-triple f|_E == 0 Farkas infeasibility cert: min_j (C_e^T y)_j = {farkas_min:+.6f} > 0 (IMPOSSIBLE)")
    print(f"  (b2) 17-triple f|_E <= 0 on 18 indep pairs: primal t* = {res_le_p.fun:+.6f}, ZST dual LB = {zst_half:+.6f} (== EXACT 1/2!)")

    # (c) Verify exact nonzero dual-edge 3-point Poisson identity & odd-parity sin vanishing on linear code C_de
    H_de = np.array([[1, 1, 0, 0, 0], [0, 1, 2, 3, 1]], dtype=int)
    grid = np.array(list(itertools.product(range(7), repeat=2)), dtype=int)
    W_de = (grid @ H_de) % 7
    n_dual_e = sum(1 for row in W_de[1:] if np.all((row == 0) | (row == 1) | (row == 6)))
    assert n_dual_e == 2
    mA = np.all((W_de != 3) & (W_de != 4), axis=1).astype(float); mA[0] = 0.0
    mB = np.all((W_de != 2) & (W_de != 5), axis=1).astype(float); mB[0] = 0.0
    mC = np.all((W_de != 1) & (W_de != 6), axis=1).astype(float); mC[0] = 0.0
    ta = 49.0 * np.fft.ifftn(mA.reshape(7, 7)).real
    tb = 49.0 * np.fft.ifftn(mB.reshape(7, 7)).real
    tc = 49.0 * np.fft.ifftn(mC.reshape(7, 7)).real
    ntri = int(round(float(np.mean(ta * tb * tc))))
    lhs = 1 + ntri + 3 * n_dual_e
    phi3 = np.array([[sum(np.exp(2j * math.pi * (a * u + b * v) / 7.0) for (u, v, _) in triples17).real
                      for b in range(7)] for a in range(7)])
    C_de = np.array([x for x in itertools.product(range(7), repeat=5) if np.all((H_de @ np.array(x)) % 7 == 0)], dtype=int)
    # Also verify exact spatial odd-parity cancellation on linear code C_de (sin vanishes identically!)
    sin_u, sin_v = np.array([1, 4, 2, 0, 1]), np.array([2, 3, 2, 1, 0])
    odd_sum = float(np.sum(np.sin(2.0 * math.pi * ((C_de @ sin_u)[:, None] + (C_de @ sin_v)[None, :]) / 7.0)))
    assert abs(odd_sum) < 1e-10
    M_phi = np.ones((343, 343))
    for m in range(5):
        M_phi *= phi3[np.ix_(C_de[:, m], C_de[:, m])]
    rhs = float(np.sum(M_phi)) / (343.0**2)
    assert abs(lhs - rhs) < 1e-10
    print(f"  (c) Nonzero dual-edge 3-pt Poisson (|W cap {{0,+-1}}^5*|={n_dual_e}): "
          f"1 + #tri({ntri}) + 3*{n_dual_e} = {lhs} == {rhs:.6f} (err={abs(lhs-rhs):.1e}; linear odd-sin sum={abs(odd_sum):.1e})")


def verify_thm_w31_5() -> None:
    print("\n=== [3] Thm W31.5(a)-(c): Complete 3-Tensor Closure (S76), Twin L^2 Seal, & Rank-2 Signed-Primal Law (S77(c)) ===")

    def eq_or_adj(p: int, a: int, b: int) -> bool:
        return min((a - b) % p, (b - a) % p) <= 1

    def adj(p: int, a: int, b: int) -> bool:
        return a != b and min((a - b) % p, (b - a) % p) == 1

    # (a1) Exact 5-level 3-tensor support hierarchy on C_5 and C_7
    for p, exp in [(5, (30, 40, 60, 60, 90)), (7, (42, 56, 112, 84, 210))]:
        K3 = {(a, b, c) for a in range(p) for b in range(p) for c in range(p)
              if eq_or_adj(p, a, b) and eq_or_adj(p, b, c) and eq_or_adj(p, a, c)}
        T3 = {(a, b, c) for a in range(p) for b in range(p) for c in range(p)
              if eq_or_adj(p, a, b) and eq_or_adj(p, b, c)}
        E12 = {(a, b, c) for a in range(p) for b in range(p) for c in range(p)
               if adj(p, a, b) or (a == b and adj(p, a, c)) or (a == b == c)}
        T3_sym = {(a, b, c) for a in range(p) for b in range(p) for c in range(p)
                  if (int(eq_or_adj(p, a, b)) + int(eq_or_adj(p, b, c)) + int(eq_or_adj(p, a, c))) >= 2}
        W3 = {(a, b, c) for a in range(p) for b in range(p) for c in range(p)
              if (a == b == c) or adj(p, a, b) or adj(p, b, c) or adj(p, a, c)}
        assert K3 < T3 < E12 < W3
        got = (len(K3) - p, len(T3) - p, len(E12) - p, len(T3_sym) - p, len(W3) - p)
        assert got == exp
        print(f"  (a1) C_{p} 5-level 3-tensor free entries: K_3={got[0]} < T_3={got[1]} < E_12^+={got[2]} (G3-sound) "
              f"| T_3^sym={got[3]} (n=3 fail), W_3={got[4]} (n=2 fail)")

    # (a2) Exact K_L tree tensor flattening ranks matching Oracle #401 W23-P2
    for p, alpha, exp_gm in [(5, (math.sqrt(5) - 1) / 2, 45.0 ** (1.0 / 3.0)), (7, A1, 175.0 ** (1.0 / 3.0))]:
        B = np.zeros((p, p))
        for i in range(p):
            B[i, i] = 1.0
            B[i, (i + 1) % p] = alpha
            B[i, (i - 1) % p] = alpha
        T = np.einsum("ab,bc->abc", B, B)
        r1 = int(np.linalg.matrix_rank(T.reshape(p, p * p), tol=1e-10))
        r2 = int(np.linalg.matrix_rank(np.transpose(T, (1, 0, 2)).reshape(p, p * p), tol=1e-10))
        r3 = int(np.linalg.matrix_rank(np.transpose(T, (2, 0, 1)).reshape(p, p * p), tol=1e-10))
        gm = (r1 * r2 * r3) ** (1.0 / 3.0)
        assert (r1, r2, r3) == (p - 2, p, p - 2) and abs(gm - exp_gm) < 1e-12
        print(f"  (a2) C_{p} K_L tree tensor flattening ranks = {(r1, r2, r3)} => geom mean = {gm:.6f} (exact Oracle #401 W23-P2)")

    # (a3) Independent verification of Spectrum Thm S76(b)-(c) on 10 random complex T in E_{12}^+(C_7) (#406(a))
    rng = np.random.default_rng(2323)
    E12_7 = {(a, b, c) for a in range(7) for b in range(7) for c in range(7)
             if adj(7, a, b) or (a == b and adj(7, a, c)) or (a == b == c)}
    min_psi1 = float("inf")
    for _ in range(10):
        T = np.zeros((7, 7, 7), dtype=np.complex128)
        for (a, b, c) in E12_7:
            T[a, b, c] = 1.0 if (a == b == c) else (rng.standard_normal() + 1j * rng.standard_normal())
        # Extract the 3 Haemers submatrices D^{(1)}_{u,v}=T_{u,v,v}, D^{(2)}_{v,u}=T_{u,v,u}, D^{(3)}_{w,u}=T_{u,u,w}
        D1 = np.array([[T[u, v, v] for v in range(7)] for u in range(7)])
        D2 = np.array([[T[u, v, u] for u in range(7)] for v in range(7)])
        D3 = np.array([[T[u, u, w] for u in range(7)] for w in range(7)])
        flats = [T.reshape(7, 49), np.transpose(T, (1, 0, 2)).reshape(7, 49), np.transpose(T, (2, 0, 1)).reshape(7, 49)]
        s1_vals = []
        for Dj, Tj in zip([D1, D2, D3], flats):
            assert np.allclose(np.diag(Dj), 1.0)
            for u in range(7):
                for v in range(7):
                    if not eq_or_adj(7, u, v):
                        assert abs(Dj[u, v]) < 1e-14
            sv_T = np.linalg.svd(Tj, compute_uv=False)
            sv_D = np.linalg.svd(Dj, compute_uv=False)
            assert np.all(sv_T >= sv_D - 1e-11)  # singular-value interlacing!
            s1_vals.append(float(np.sum(sv_T)))
        min_psi1 = min(min_psi1, (s1_vals[0] * s1_vals[1] * s1_vals[2]) ** (1.0 / 3.0))
        # Thm S76(c): |<T, <7>>| == 7 identically
        assert abs(sum(T[i, i, i] for i in range(7)) - 7.0) < 1e-14
    assert min_psi1 > 7.0
    print(f"  (a3) Spectrum S76(b)-(c) verified on 10/10 random complex E_12^+(C_7): "
          f"3 Haemers submatrices D^(1..3) in F(C_7), sv interlacing exact, min Psi_(1,1/3) = {min_psi1:.4f} > 3.8743, <T,<7>> == 7")

    # (b) Twin active-box L^2 seal (W31.2(b) x Wild2 W2-14(a))
    k1 = np.array([1.0, A1, 0.0, 0.0, 0.0, 0.0, A1])
    ell3 = float((np.fft.fft(k1).real / Z1)[2])
    lin_base = 5.0 / TH7
    nl_base = 7.0 / TH7
    cons_thresh = 1.0 / ell3
    assert lin_base < nl_base < cons_thresh
    print(f"  (b) Twin Active-Box L^2 Seal: linear Rand-W_r ({lin_base:.6f}) < nonlinear mean-cap ({nl_base:.6f}) "
          f"< Active-Mode Conservation minimal-weight threshold ({cons_thresh:.6f})")

    # (c) Thm W31.5(c): Exact Rank-2 Signed-Primal Reformulation z := 2v - mu & P_L-Leakage Conservation Law
    #     Fusing Gen 22 Thm W30.1(a) with Spectrum Thm S77(c) (#406(c)) on C_5^2, C_7^2, and G_3^2 = C_7^3[1^perp]^2!
    # (c1) C_5^2 (G1 exact snap replicating Shannon's {(t, 2t)}!)
    mu5 = TH5 / 5.0
    y0_5 = np.array([mu5 + (1.0 - mu5) * math.cos(2.0 * math.pi * 2 * x / 5.0) for x in range(3)])
    B5 = np.array([[1.0 / 5.0, 2.0 * math.cos(2.0 * math.pi * x / 5.0) / 5.0, 2.0 * math.cos(2.0 * math.pi * 2 * x / 5.0) / 5.0]
                   for x in range(3)])
    A_ub5, b_ub5 = [], []
    for a in range(3):
        for b in range(a, 3):
            A_ub5.append(-(0.5 * (y0_5[a] - mu5) * B5[b] + 0.5 * (y0_5[b] - mu5) * B5[a]))
            b_ub5.append(0.5 * mu5 * (y0_5[a] + y0_5[b]))
    res5 = linprog(0.5 * (1.0 - mu5) * B5[2], A_ub=np.array(A_ub5), b_ub=np.array(b_ub5),
                   A_eq=B5[:2], b_eq=np.array([1.0, 0.0]), bounds=[(-TH5, None), (0.0, None), (0.0, None)], method="highs")
    assert res5.success
    y2_5 = 0.5 * (1.0 + mu5) * y0_5[2] + res5.fun
    z5 = B5 @ res5.x
    phi_gold = (1.0 + math.sqrt(5.0)) / 2.0
    assert abs(y2_5) < 1e-12 and abs(z5[2] + phi_gold) < 1e-10
    print(f"  (c1) C_5^2 (G1): y0(2)={y0_5[2]:.6f} -> exact rank-2 SNAP Y_2(2,0)={y2_5:.6f} via z(2)={z5[2]:.6f} (== -phi!)")

    # (c2) C_7^2: exact closed-form snap on dist-3 (z(3) == -1 == -(1+mu1)/(1-mu1)*ell_3!) vs dist-2 drop
    mu1 = TH7 / 7.0
    y0_1 = np.array([mu1 + (1.0 - mu1) * math.cos(2.0 * math.pi * 3 * x / 7.0) for x in range(4)])
    B7 = np.array([[1.0 / 7.0, 2.0 * math.cos(2.0 * math.pi * x / 7.0) / 7.0,
                    2.0 * math.cos(2.0 * math.pi * 2 * x / 7.0) / 7.0, 2.0 * math.cos(2.0 * math.pi * 3 * x / 7.0) / 7.0]
                   for x in range(4)])
    A_ub7, b_ub7 = [], []
    for a in range(4):
        for b in range(a, 4):
            A_ub7.append(-(0.5 * (y0_1[a] - mu1) * B7[b] + 0.5 * (y0_1[b] - mu1) * B7[a]))
            b_ub7.append(0.5 * mu1 * (y0_1[a] + y0_1[b]))
    res7_2 = linprog(0.5 * (1.0 - mu1) * B7[2], A_ub=np.array(A_ub7), b_ub=np.array(b_ub7),
                     A_eq=B7[:2], b_eq=np.array([1.0, 0.0]), bounds=[(-TH7, None)] + [(0.0, None)] * 3, method="highs")
    res7_3 = linprog(0.5 * (1.0 - mu1) * B7[3], A_ub=np.array(A_ub7), b_ub=np.array(b_ub7),
                     A_eq=B7[:2], b_eq=np.array([1.0, 0.0]), bounds=[(-TH7, None)] + [(0.0, None)] * 3, method="highs")
    assert res7_2.success and res7_3.success
    y2_7_2 = 0.5 * (1.0 + mu1) * y0_1[2] + res7_2.fun
    y2_7_3 = 0.5 * (1.0 + mu1) * y0_1[3] + res7_3.fun
    z7_3 = B7 @ res7_3.x
    assert abs(y2_7_3) < 1e-12 and abs(z7_3[3] + 1.0) < 1e-10 and abs((1.0 + mu1) / (1.0 - mu1) * y0_1[3] - 1.0) < 1e-12
    print(f"  (c2) C_7^2: dist-3 EXACT SNAP Y_2(3,0)={y2_7_3:.6f} via closed-form z(3)={z7_3[3]:.6f} (== -1!); "
          f"dist-2 drops {y0_1[2]:.6f} -> {y2_7_2:.6f} (-64.3%)")

    # (c3) G_3^2 = C_7^3[1^perp]^2 (N=49, 8 +-S_3 orbits): exact 6-digit match to Spectrum S77(c) (0.370462) + P_L conservation!
    verts = [(x, y, (-x - y) % 7) for x in range(7) for y in range(7)]
    def canon(v: tuple[int, int, int]) -> tuple[int, int, int]:
        return min(p for s in (1, -1) for p in itertools.permutations(tuple((s * a) % 7 for a in v)))
    orbs_map: dict[tuple[int, int, int], list[tuple[int, int, int]]] = {}
    for v in verts:
        orbs_map.setdefault(canon(v), []).append(v)
    orbs = sorted(orbs_map.keys())
    n_orb = len(orbs)
    sz = np.array([len(orbs_map[o]) for o in orbs], dtype=float)
    is_edge = [o != (0, 0, 0) and all(min(a, 7 - a) <= 1 for a in o) for o in orbs]
    M = np.zeros((n_orb, n_orb))
    for i, vi in enumerate(orbs):
        for j, oj in enumerate(orbs):
            M[i, j] = sum(math.cos(2.0 * math.pi * sum(a * b for a, b in zip(vi, u)) / 7.0) for u in orbs_map[oj]) / 49.0
    eq_rows = [0] + [i for i, e in enumerate(is_edge) if e]
    res_th = linprog(np.array([-1.0] + [0.0] * (n_orb - 1)), A_ub=-M, b_ub=np.zeros(n_orb),
                     A_eq=M[eq_rows], b_eq=np.array([1.0] + [0.0] * sum(is_edge)), bounds=[(0.0, None)] * n_orb, method="highs")
    th_g3 = -res_th.fun
    H_mat = 49.0 * M
    bnds_P = [(None, None) if (i == 0 or is_edge[i]) else (0.0, 0.0) for i in range(n_orb)]
    res_PL = linprog(np.array([1.0] + [0.0] * (n_orb - 1)), A_ub=-H_mat, b_ub=np.zeros(n_orb),
                     A_eq=sz.reshape(1, -1), b_eq=np.array([49.0]), bounds=bnds_P, method="highs")
    assert res_th.success and res_PL.success and abs(th_g3 - res_PL.x[0]) < 1e-10
    PL_g3 = res_PL.x
    Z_g3 = [j for j in range(n_orb) if abs(float((H_mat @ PL_g3)[j])) < 1e-8]
    mu_g3 = th_g3 / 49.0
    max_cons_err = 0.0
    snapped_orbs = []
    r4_val = -1.0
    for r in [i for i in range(1, n_orb) if not is_edge[i]]:
        res1 = linprog(M[r, Z_g3], A_ub=-M[:, Z_g3], b_ub=np.full(n_orb, mu_g3),
                       A_eq=M[eq_rows][:, Z_g3], b_eq=np.array([1.0 - mu_g3] + [-mu_g3] * sum(is_edge)),
                       bounds=[(0.0, None)] * len(Z_g3), method="highs")
        h_y0 = np.zeros(n_orb)
        h_y0[0] = th_g3
        for idx_z, j in enumerate(Z_g3):
            h_y0[j] = res1.x[idx_z]
        y0 = M @ h_y0
        A_ub2, b_ub2 = [], []
        for a in range(n_orb):
            for b in range(a, n_orb):
                A_ub2.append(-(0.5 * (y0[a] - mu_g3) * M[b] + 0.5 * (y0[b] - mu_g3) * M[a]))
                b_ub2.append(0.5 * mu_g3 * (y0[a] + y0[b]))
        res2 = linprog(0.5 * (1.0 - mu_g3) * M[r], A_ub=np.array(A_ub2), b_ub=np.array(b_ub2),
                       A_eq=M[eq_rows], b_eq=np.array([1.0] + [0.0] * sum(is_edge)),
                       bounds=[(-th_g3, None)] + [(0.0, None)] * (n_orb - 1), method="highs")
        assert res2.success
        y2_r0 = 0.5 * (1.0 + mu_g3) * y0[r] + res2.fun
        z_opt = M @ res2.x
        Y2_r = 0.5 * (y0[r] * z_opt + z_opt[r] * y0) + 0.5 * mu_g3 * (y0[r] - z_opt[r] + y0 - z_opt)
        proj = float(np.dot(sz * PL_g3, Y2_r)) / th_g3
        leak = float(np.dot((sz * PL_g3)[is_edge], Y2_r[is_edge])) / th_g3
        cons_err = max(abs(proj - y0[r]), abs(leak - (y0[r] - y2_r0)), abs(leak - 0.5 * (1.0 - mu_g3) * (y0[r] - z_opt[r])))
        max_cons_err = max(max_cons_err, cons_err)
        if y2_r0 < 1e-10:
            snapped_orbs.append(r)
        if orbs[r] == (1, 1, 5):
            r4_val = y2_r0
    assert abs(r4_val - 0.370462) < 1e-5 and snapped_orbs == [2, 5, 6] and max_cons_err < 1e-14
    print(f"  (c3) G_3^2 (N=49, th={th_g3:.6f}): r_4=(1,1,5) rank-2 min Y_2(r_4,0) = {r4_val:.6f} (EXACT match to Spectrum S77(c)!), "
          f"exact SNAP on orbits {snapped_orbs}, max P_L-conservation err = {max_cons_err:.1e}")


def main() -> None:
    t0 = time.perf_counter()
    verify_w23_1_and_sym_t3()
    verify_thm_w31_4()
    verify_thm_w31_5()
    elapsed = time.perf_counter() - t0
    print(f"\nALL GEN 23 PHASE D WILD CHECKS PASSED in {elapsed:.2f}s.")


if __name__ == "__main__":
    main()
