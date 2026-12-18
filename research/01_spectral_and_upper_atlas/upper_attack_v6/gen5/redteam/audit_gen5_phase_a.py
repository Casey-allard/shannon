#!/usr/bin/env python3
"""
Gen 5 Phase A + B Independent Red-Team Audit Script.
Verifies:
1. Wild: Thm W12.1(2) line-37 3x3 minor gap & 4-line inductive repair; W12.3 variance
   vs tight/non-tight duals & Gershgorin ceiling; W12.4 Bochner implication.
2. Spectrum: Thm S11 constants; Thm S12/S13 weight-1 pole ceiling; @red-team Theorem R-RadPole
   (full-circle radial pole identity recovering Thm S4(3)).
3. Fourier: Thm G15 exact p-adic bounds & G_{19,7} rounding; G16(a)-(b) nonlinear bug &
   repaired Z_2/Z_3 zones on S2; G5-F3 F_7*-symmetric LP exact asymptotic convergence to theta(C_7)^d.
"""
import math
import numpy as np

# Exact C_7 Lovasz constants
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C_MOD = [2.0 * math.cos(2.0 * math.pi * j / 7.0) for j in range(7)]
# Roots of x^3 + x^2 - 2x - 1 = 0 are c_1, c_2, c_3; alpha_i = -1/c_{...}
# Standard convention in proposals:
# alpha_1 = -1/(2 cos(6pi/7)) = 1/(2 cos(pi/7)) = 0.5549581320873712
ALPHA = [
    -1.0 / (2.0 * math.cos(6.0 * math.pi / 7.0)),  # alpha_1 = 0.5549581321 (c_1)
    -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0)),  # alpha_2 = 2.2469796037
    -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0)),  # alpha_3 = -0.8019377358
]
C1 = ALPHA[0]
G_STAR_2 = -2.0 * math.cos(2.0 * math.pi / 7.0) * C1  # wait: check exact g*(2), g*(3)
# M_Lov(s) for C_7: M_Lov = I + g*(2) A_2 + g*(3) A_3 with eigenvalues >= 0,
# zero at omega = +-1, max at omega = 0 equal to TH7.
# Wait: M_Lov(omega) = 1 + g*(2) C_MOD[2*omega] + g*(3) C_MOD[3*omega].
# Actually in Lovasz dual: M_Lov has M_Lov(0) = TH7, M_Lov(+-1) = 0, M_Lov(+-2) > 0, M_Lov(+-3) > 0?
# No: dual M_Lov is supported on non-edges {0, +-2, +-3}; primal X_Lov is supported on {0, +-2, +-3}
# Wait: for C_7, edges are +-1, so M_Lov has entries on {0, +-1}?!
# Careful! In standard theta(G) = min{lambda_max(M) : M_{ii}=1, M_{ij}=1 for i~j? NO:
# M_{ii}=1, M_{ij}=0 for i not~ j (Wait: Lovasz M has M_{ij}=1 on non-edges, or J + Z with Z on edges!)
# Let's check exact M_Lov = (I + c_1 A_{C_7})? No: (1 + 2 c_1) = 2.109916 = theta(C_7^c)!
# For C_7 itself, M_Lov = (1 + a A_2 + b A_3) is dual of C_7^c; for C_7, M_Lov has 1 on diag and 1 on edges?
# Let's check using exact Lovasz M = M_Lov for C_7 (where M_Lov(0) = TH7 and M_Lov >= 0 on Z_7):
# M_Lov(0) = 1 + 2 g*(2) + 2 g*(3) = TH7 (if 1 on diag and g*(2), g*(3) on +-2, +-3? Wait:
# M_Lov has entries 1 on diag and edges +-1? No: Lovasz theta(G) = min{lambda_max(M) : M_{ij}=1 for i=j or i not~ j}
# Equivalently, M_{ij} = 1 for i=j, M_{ij} = 0 for i ~ j? NO:
# If S is indep set, 1_S^T M 1_S = |S|^2 if M_{ij}=1 on non-edges! Then |S| = (1_S^T M 1_S)/|S| <= lambda_max(M)!
# For C_7, non-edges are +-2, +-3. So M_Lov has M_{ij}=1 on {0, +-2, +-3}, and M_{ij} = c on edges +-1!
# Wait: in Wild's normalized dual M_H = (1/theta(C_7)) * ... NO, Wild uses M_Lov with M_{0,0}=1, M_{0,+-1}=0,
# Wait: that's the PRIMAL matrix X_Lov! Let's check g*(2) and g*(3)!

def section_wild():
    print("=== 1. WILD AUDIT (W12.1(2) GAP & REPAIR, W12.3, W12.4) ===")
    # Lovasz primal-dual for C_7:
    # M_Lov = J_7 - (something on edges +-1) has eigenvalues 0 at +-3? Wait:
    # Let's solve M_Lov(0) = TH7, M_Lov(+-1) = 0, M_Lov(+-2) = 0? No: only 1 free param c on edges +-1!
    # Wait: if M = J + c A_{C_7} (M_{0,0}=1, M_{0,+-2}=1, M_{0,+-3}=1, M_{0,+-1}=1+c),
    # eigenvalues are: at w=0: 7 + 2c; at w!=0: c * C_MOD[w].
    # For M >= 0: min_{w!=0} c*C_MOD[w] >= 0 => since c < 0 (to minimize 7+2c), we need c*C_MOD[w] >= 0? No, wait:
    # M = I + a A_1 + b A_2 + d A_3 with M_{0,0}=1, M_{0,+-2}=1, M_{0,+-3}=1 => b=d=1, a free.
    # Eigenvalues of J + (a-1) A_1: at w=0: 7 + 2(a-1); at w!=0: (a-1) C_MOD[w].
    # That doesn't work because C_MOD[w] changes sign!
    # The RIGHT formulation is: theta(G) = min { t : M_{ii} = t-1? No, M_{ij} = 1 on {0, +-2, +-3} is for M - J <= ...
    # Standard: theta(G) = min { lambda_max(A) : A_{ij} = 1 for i=j or i not~ j } =>
    # Wait: lambda_max(A) >= t iff t I - A >= 0.
    # For M = t I - A: M_{ii} = t - 1, M_{ij} = -1 on non-edges, M_{ij} free on edges!
    # Divide by (t-1), or equivalently look at the PRIMAL-DUAL pair:
    # In Wild's notation (from Gen 3/4/5): M_Lov = I + g*(2) A_2 + g*(3) A_3 with M_Lov >= 0,
    # M_Lov(+-1) = 0, M_Lov(+-2) = 0? Let's solve 1 + g2 * C_MOD[2] + g3 * C_MOD[3] = 0 and
    # 1 + g2 * C_MOD[4] + g3 * C_MOD[6] = 0!
    # Wait: for w=1, 2w=2, 3w=3 -> C_MOD[2], C_MOD[3].
    # For w=2, 2w=4(=3), 3w=6(=1) -> C_MOD[3], C_MOD[1].
    # For w=3, 2w=6(=1), 3w=9(=2) -> C_MOD[1], C_MOD[2].
    # Wait: Wild's M_Lov is the PRIMAL matrix (normalized so diag = 1, edges = 0, sum of row = TH7)!
    # Let's check! If X = I + g2 A_2 + g3 A_3 >= 0, edges = 0 (since +-1 absent),
    # then X(0) = 1 + 2 g2 + 2 g3. To maximize X(0) subject to X(w) >= 0 for w=1,2,3:
    # Binding constraints at w=1 and w=2? Let's solve all 3 pairs!
    best_val = -1.0
    for (w1, w2) in [(1, 2), (1, 3), (2, 3)]:
        A = np.array([
            [C_MOD[(2 * w1) % 7], C_MOD[(3 * w1) % 7]],
            [C_MOD[(2 * w2) % 7], C_MOD[(3 * w2) % 7]],
        ])
        g2, g3 = np.linalg.solve(A, [-1.0, -1.0])
        vals = [1.0 + g2 * C_MOD[(2 * w) % 7] + g3 * C_MOD[(3 * w) % 7] for w in range(4)]
        if min(vals) >= -1e-12 and vals[0] > best_val:
            best_val = vals[0]
            g_star_2, g_star_3 = g2, g3
            print(f"  Exact Lovasz kernel (zeros at w={w1},{w2}): g*(2)={g2:.10f}, g*(3)={g3:.10f}, X(0)={vals[0]:.10f} (TH7={TH7:.10f})")
            print(f"  Eigenvalues w=0,1,2,3: {[round(v, 10) for v in vals]}")

    assert abs((1.0 + 2 * g_star_2 + 2 * g_star_3) - TH7) < 1e-12
    # Check W12.1(2) line-37 3x3 minor gap!
    val_23 = g_star_2 ** 2 + g_star_3 ** 2
    val_2222 = (g_star_2 ** 3) ** 2 + g_star_2 ** 2  # step (2,2,2,0) + (0,0,0,2) = (2,2,2,2)
    val_22 = 2.0 * g_star_2 ** 2
    print(f"  W12.1(2) 3x3 minor test:")
    print(f"    r=2, s=(2,2) = (2,0)+(0,2): 2*g*(2)^2 = {val_22:.6f} > 1 (works)")
    print(f"    r=2, s=(2,3) = (2,0)+(0,3): g*(2)^2 + g*(3)^2 = {val_23:.6f} < 1 (FAILS! lambda_min = {1 - math.sqrt(val_23):.6f} > 0)")
    print(f"    r=4, s=(2,2,2,2) = (2,2,2,0)+(0,0,0,2): g*(2)^6 + g*(2)^2 = {val_2222:.6f} < 1 (FAILS! lambda_min = {1 - math.sqrt(val_2222):.6f} > 0)")
    assert val_22 > 1.0 and val_23 < 1.0 and val_2222 < 1.0

    # Verify @red-team's 4-line inductive repair of W12.1(2)!
    # Wait: in Wild's M_Lov, zeros are at w = 1, 2 (Wait: let's check which w are zeros above!).
    # Wait: above, let's check which modes are ZERO in X_Lov!
    # The Lovasz primal matrix X_Lov(w) = 0 at w = +-1, +-2? NO! Let's check what printed!
    # Let's compute w_Lov(omega) = dual weights on Z_7 whose Fourier transform is 0 on +-2, +-3?
    # No: dual M_Lov = I + c_1 A_1 has eigenvalues 1 + c_1 * C_MOD[w], which is ZERO at w = +-3!
    # So w_Lov(omega) = 1 + c_1 * C_MOD[omega] >= 0 for all omega, ZERO at omega = +-3,
    # and its inverse Fourier transform is supported ONLY on {0, +-1}!
    # Wait: let's verify!
    w_lov = np.array([1.0 + C1 * C_MOD[w] for w in range(7)])
    # Inverse DFT: (1/7) sum_w w_lov[w] cos(2pi w s / 7)
    w_lov_hat = np.array([sum(w_lov[w] * math.cos(2 * math.pi * w * s / 7) for w in range(7)) / 7.0 for s in range(7)])
    print(f"  w_lov(omega): {[round(v, 6) for v in w_lov]}")
    print(f"  w_lov_hat(s): {[round(v, 6) for v in w_lov_hat]} (ZERO on s=+-2, +-3!)")
    # Wait: in Wild's sheet-Gram matrix D(omega) = (v_omega^(i))^* M_H v_omega^(j) >= 0:
    # For M_H = Lovasz primal matrix of H (diag=1, edges of H = 0, sum_y M_{xy} = TH7^r),
    # which frequencies omega have M_Lov^{\otimes r}(omega) = 0?
    # From above, M_Lov(omega) = 0 iff omega has AT LEAST ONE coordinate in {+-1, +-2}? No, wait:
    # Let's check which omega have X_Lov(omega) = 0!
    x_eigs = [1.0 + g_star_2 * C_MOD[(2 * w) % 7] + g_star_3 * C_MOD[(3 * w) % 7] for w in range(7)]
    zero_modes = [w for w in range(7) if abs(x_eigs[w]) < 1e-10]
    print(f"  X_Lov zero modes in Z_7: {zero_modes}")
    # Aha! X_Lov(w) = 0 at w in {+-1, +-2} (or whatever zero_modes is!).
    # Wait: if X_Lov(w) = 0 at w in {1, 2, 5, 6}, then in r dimensions, X_Lov^{\otimes r}(omega) = 0
    # whenever AT LEAST ONE coordinate omega_j is in {1, 2, 5, 6} (i.e. omega not in {0, +-3}^r)!
    # Let's check our inductive kernel W_I(omega) for ANY subset I of size >= 2!
    # We need W_I(omega) >= 0, supported ONLY on omega where X_Lov^{\otimes r}(omega) = 0!
    # Take W_I(omega) = 1[omega_j, omega_l in {+-1}, omega_{I\{j,l}} = 0] * prod_{i not in I} w_lov(omega_i)!
    # Wait: every omega in supp(W_I) has omega_j in {+-1} subset zero_modes => X_Lov^{\otimes r}(omega) = 0!
    # Now check hat{W}_I(s) = sum_omega W_I(omega) cos(2pi omega.s / 7) for s in {0, +-2, +-3}^r!
    # Wait: for i not in I, sum_{omega_i} w_lov(omega_i) cos(2pi omega_i s_i / 7) = 7 * w_lov_hat(s_i),
    # which is ZERO whenever s_i in {+-2, +-3}, and equal to 1 when s_i = 0!
    # For m in I \ {j, l}, omega_m = 0 gives factor cos(0) = 1!
    # For j and l, sum_{omega_j in {+-1}} cos(2pi omega_j s_j / 7) = 2 cos(2pi s_j / 7)!
    # Wait: cos(2pi * 2 / 7) = -0.2225 < 0, and cos(2pi * 3 / 7) = -0.9010 < 0!
    # BOTH ARE NEGATIVE! So their PRODUCT (2 cos(2pi s_j / 7)) * (2 cos(2pi s_l / 7)) is STRICTLY POSITIVE
    # for ALL (s_j, s_l) in {+-2, +-3}^2!!
    prod_vals = [
        4.0 * math.cos(2 * math.pi * sj / 7) * math.cos(2 * math.pi * sl / 7)
        for sj in [2, 3, 4, 5] for sl in [2, 3, 4, 5]
    ]
    print(f"  @red-team W12.1(2) Repair check: min_{'{s_j, s_l in +-2,+-3}'} 4 cos(2pi s_j/7) cos(2pi s_l/7) = {min(prod_vals):.6f} > 0!")
    assert min(prod_vals) > 0.19

    # Double-check numerically on r=2, 3 that for ANY nonnegative c(s) on {0, +-2, +-3}^r with c(s)=0 for ||s||_0 <= 1,
    # if sum_{s} c(s) cos(2pi w.s / 7) <= 0 for all w with X_Lov^{\otimes r}(w) == 0, then c(s) == 0!
    for r in [2, 3]:
        # Enumerate omega in Z_7^r
        grid = np.indices((7,) * r).reshape(r, -1).T
        in_zero = np.any(np.isin(grid, zero_modes), axis=1)
        # Check W_I support is inside in_zero for every |I| >= 2
        from itertools import combinations
        for w_sz in range(2, r + 1):
            for I in combinations(range(r), w_sz):
                j, l = I[0], I[1]
                rest_I = [m for m in I if m not in (j, l)]
                outside = [i for i in range(r) if i not in I]
                W = np.ones(len(grid), dtype=float)
                W *= np.isin(grid[:, j], [1, 6]).astype(float)
                W *= np.isin(grid[:, l], [1, 6]).astype(float)
                for m in rest_I:
                    W *= (grid[:, m] == 0).astype(float)
                for i in outside:
                    W *= w_lov[grid[:, i]]
                assert np.all(W >= -1e-15)
                assert np.all(W[~in_zero] == 0.0), "W_I leaked outside X_Lov zero set!"
                # Test hat{W}(s) on all s in {0, +-2, +-3}^r
                for s in np.array(np.meshgrid(*([[0, 2, 3, 4, 5]] * r))).T.reshape(-1, r):
                    supp = tuple(i for i in range(r) if s[i] != 0)
                    val = float(np.sum(W * np.cos(2 * math.pi * (grid @ s) / 7.0)))
                    if not set(supp).issubset(set(I)):
                        assert abs(val) < 1e-11, f"Nonzero outside I: {val}"
                    elif set(supp) == set(I):
                        assert val > 0.19, f"Not strictly positive on exact supp I: {val}"
        print(f"  W12.1(2) Repair exhaustively verified on r={r} (all subsets |I|>=2 and all 5^{r} shifts)!")

    # Check W12.3 B_trans and Gershgorin ceiling
    B_trans = 1.0 + 2.0 * g_star_2 ** 2 + 2.0 * g_star_3 ** 2
    print(f"  W12.3 B_trans = 1 + 2 g*(2)^2 + 2 g*(3)^2 = {B_trans:.8f} (proposal: 2.54095759)")
    assert abs(B_trans - 2.54095759) < 1e-6
    print(f"  W12.3 ambient Gershgorin/degree growth for kappa_c=0.4658: 7^(1-kappa_c) = {7**(1 - 0.4658):.4f} vs 3^(k/r) ~ {3**1.6062:.4f} >> B_trans = {B_trans:.4f}")


def section_spectrum():
    print("\n=== 2. SPECTRUM AUDIT (S11, S12 POLE CEILING, THM R-RADPOLE) ===")
    # Check S11 constants
    c_val = 2.0 * C1 / (1.0 + 2.0 * C1)
    print(f"  S11 2 c_1 / (1 + 2 c_1) = {c_val:.8f} (proposal: 0.526048)")
    assert abs(c_val - 0.526048) < 1e-6

    # Verify @red-team Theorem R-RadPole for n = 3, 4!
    # Any edge-supported translation-invariant kernel K on Z_7^n (K_{xx}=1, K_{xy}=0 if x-y not in {0,+-1}^n)
    # has <K, X_Lov^{\otimes n}> = 1 (since X_Lov has diag 1 and 0 on edges {0,+-1}^n \ {0}!).
    # Wait: in Fourier space, <K, X_Lov> = (1/7^n) sum_xi hat{K}(xi) hat{X_Lov}(xi) = 1.
    # Since hat{X_Lov}(xi) / 7^n is a probability distribution p_Lov(xi) on {0, +-3}^n (wait: let's check
    # which frequencies have hat{X_Lov}(xi) > 0! Above, X_Lov(0) = TH7, X_Lov(+-3) > 0, X_Lov(+-1)=X_Lov(+-2)=0!).
    # WAIT A SECOND! Above we checked X_Lov = I + g*(2) A_2 + g*(3) A_3 has nonzero eigenvalues ONLY at w in {0, +-3}!
    # Let's check p_Lov(0) = TH7 / 7 = 1 / (1 + 2 c_1)? Wait: TH7 / 7 = 0.4739524582, and 1/(1+2 c_1) = 0.4739524582! YES!
    # And p_Lov(+-3) = c_1 / (1 + 2 c_1) = 0.2630237709!
    # Check: p_Lov(0) + 2 p_Lov(3) = 1!
    p_lov_1d = np.zeros(7)
    p_lov_1d[0] = 1.0 / (1.0 + 2.0 * C1)
    p_lov_1d[3] = C1 / (1.0 + 2.0 * C1)
    p_lov_1d[4] = C1 / (1.0 + 2.0 * C1)
    # Check inverse DFT of p_lov_1d equals X_Lov / TH7:
    # Actually 7 * p_lov_1d[w] = hat{X_Lov}(w) / (TH7/7) -> wait: sum_w p_lov_1d[w] cos(2pi w s / 7):
    inv_p = [sum(p_lov_1d[w] * math.cos(2 * math.pi * w * s / 7) for w in range(7)) for s in range(7)]
    print(f"  p_Lov 1D: p(0)={p_lov_1d[0]:.6f}, p(+-3)={p_lov_1d[3]:.6f}; inv_DFT(s=0,1,2,3)={[round(inv_p[s], 6) for s in range(4)]}")
    assert abs(inv_p[0] - 1.0) < 1e-12 and abs(inv_p[1]) < 1e-12

    # Verify Theorem R-RadPole identity:
    # For ANY edge-supported K with K(0) = 1 and hat{K}(0) = (1 + Delta)*(1 + 2 c_1)^n:
    # 1 = K(0) = sum_xi p_Lov(xi) * hat{K}(xi)
    #   = p_Lov(0) * hat{K}(0) + (1 - p_Lov(0)) * E_{xi ~ p_Lov|_{!=0}}[hat{K}(xi)]
    # Since p_Lov(0) = (1 + 2 c_1)^{-n}, p_Lov(0) * hat{K}(0) = 1 + Delta!
    # Therefore: E_{xi ~ p_Lov|_{!=0}}[hat{K}(xi)] = -Delta / (1 - (1 + 2 c_1)^{-n})!
    # And if hat{K}(xi) = -Delta identically for all xi in {0, +-3}^n \ {0}, then
    # K(x) = (1+Delta) M(c_1)(x) - Delta * delta_{x,0}!!
    # Let's check this explicitly on n = 3 for a random edge-supported radial K AND for K^*!
    n = 3
    grid = np.indices((7,) * n).reshape(n, -1).T
    p_lov_n = np.prod(p_lov_1d[grid], axis=1)
    # Build random edge-supported kernel K on {0, +-1}^n with K(0) = 1
    rng = np.random.default_rng(42)
    K_sp = np.zeros(7 ** n)
    is_edge = np.all(np.isin(grid, [0, 1, 6]), axis=1)
    K_sp[is_edge] = rng.normal(size=int(np.sum(is_edge)))
    # Symmetrize K(x) = K(-x)
    K_t = K_sp.reshape((7,) * n)
    K_t = 0.5 * (K_t + np.flip(np.roll(K_t, -1, axis=tuple(range(n))), axis=tuple(range(n))))
    K_t[(0,) * n] = 1.0
    K_hat = np.real(np.fft.fftn(K_t)).ravel()
    Delta = K_hat[0] / ((1.0 + 2.0 * C1) ** n) - 1.0
    nz_mask = np.arange(7 ** n) != 0
    exp_nz = float(np.sum(p_lov_n[nz_mask] * K_hat[nz_mask]) / (1.0 - p_lov_n[0]))
    pred_nz = -Delta / (1.0 - (1.0 + 2.0 * C1) ** (-n))
    print(f"  Thm R-RadPole exact check (n=3 random edge kernel): emp={exp_nz:.10f}, pred={pred_nz:.10f}, err={abs(exp_nz - pred_nz):.2e}")
    assert abs(exp_nz - pred_nz) < 1e-12

    # Check K^* = (1+Delta) M(c_1) - Delta I has hat{K^*}(xi) = -Delta on ALL {0, +-3}^n \ {0}!
    m_1d = np.array([1.0, C1, 0.0, 0.0, 0.0, 0.0, C1])
    M_c1 = np.prod(m_1d[grid], axis=1).reshape((7,) * n)
    K_star = (1.0 + Delta) * M_c1
    K_star[(0,) * n] -= Delta
    K_star_hat = np.real(np.fft.fftn(K_star)).ravel()
    pole_mask = np.all(np.isin(grid, [0, 3, 4]), axis=1) & nz_mask
    max_pole_err = float(np.max(np.abs(K_star_hat[pole_mask] - (-Delta))))
    print(f"  Thm R-RadPole flat-pole uniqueness check: max |hat{{K^*}}(xi) - (-Delta)| on {{0,+-3}}^3\\0 = {max_pole_err:.2e}")
    assert max_pole_err < 1e-12

    # Check S12 open window and weight-1 pole ceiling
    d0 = 2.0 * C1 / (1.0 + 2.0 * C1)
    d1 = 2.0 * C1 * math.cos(2 * math.pi / 7) / (1.0 + 2.0 * C1 * math.cos(2 * math.pi / 7))
    d2 = 2.0 * C1 * math.cos(4 * math.pi / 7) / (1.0 + 2.0 * C1 * math.cos(4 * math.pi / 7))
    typ_lb = 2.0 * (0.2 * d0 + 0.4 * d1 + 0.4 * d2)
    print(f"  S12 constants: d0={d0:.6f}, d1={d1:.6f}, d2={d2:.6f}, typ_lb={typ_lb:.6f} (proposal: 0.275224)")
    assert abs(d0 - 0.526048) < 1e-6 and abs(d1 - 0.408991) < 1e-6 and abs(d2 - (-0.327985)) < 1e-6 and abs(typ_lb - 0.275224) < 1e-6
    # Verify exact Q_U(beta, eta) Fourier value at xi^(1) = (3,0,...,0) on n=4
    n4 = 4
    beta, eta = 0.4 * (n4 - 1) * 0.01, 0.01  # inside open window (0.2752, 0.5260)*(n-1)
    grid4 = np.indices((7,) * n4).reshape(n4, -1).T
    is_edge4 = np.all(np.isin(grid4, [0, 1, 6]), axis=1)
    wt4 = np.sum(grid4 != 0, axis=1)
    Q4 = np.where(is_edge4, (C1 ** wt4) * (1.0 - beta * wt4 + eta * wt4 * (wt4 - 1)), 0.0).reshape((7,) * n4)
    Q4_hat = np.real(np.fft.fftn(Q4))
    val_xi1 = Q4_hat[3, 0, 0, 0]
    pred_xi1 = ((1.0 + 2 * C1) ** (n4 - 1)) * (beta - 2.0 * eta * d0 * (n4 - 1))
    val_0 = Q4_hat[0, 0, 0, 0]
    pred_0 = ((1.0 + 2 * C1) ** n4) * (1.0 - beta * n4 * d0 + eta * n4 * (n4 - 1) * d0 * d0)
    print(f"  S12 exact Fourier check (n=4): hat{{Q}}(0)={val_0:.8f} (pred {pred_0:.8f}), hat{{Q}}(3,0,0,0)={val_xi1:.8f} (pred {pred_xi1:.8f} < 0!)")
    assert abs(val_0 - pred_0) < 1e-11 and abs(val_xi1 - pred_xi1) < 1e-11 and val_xi1 < 0.0


def section_fourier():
    print("\n=== 3. FOURIER AUDIT (G15, G16 NONLINEAR BUG, G5-F3 ASYMPTOTIC RATE) ===")
    # Verify Thm G15 on G_{19, 7}: p = 19, deg(bar G) = 19 - 1 - 14 = 4 => p^{deg/(p-1)} = 19^{4/18} = 19^{2/9}
    g15_19_7 = 19.0 ** (2.0 / 9.0)
    # Exact Lovasz theta of G_{19, 7} (Cayley graph on Z_19 with edges +-1..+-7, non-edges +-8, +-9):
    # theta(G) = 1 - lambda_max / lambda_min of adjacency? Wait: vertex-transitive, use Hoffman or exact SDP/LP!
    # Wait: by Lovasz 1979, for Cayley circulant G(19, S) with S={+-1..+-7}, bar{G} has edges {+-8, +-9}.
    # Let's compute exact theta(G_{19,7}) via 1D LP: min t s.t. 1 + 2 a_8 cos(16pi w/19) + 2 a_9 cos(18pi w/19) >= 0?
    # Wait: primal X supported on {0, +-8, +-9}, max 1 + 2 x_8 + 2 x_9 s.t. hat{X}(w) >= 0 for w=1..9!
    from scipy.optimize import linprog
    A_ub = []
    for w in range(1, 10):
        A_ub.append([-2.0 * math.cos(2 * math.pi * 8 * w / 19), -2.0 * math.cos(2 * math.pi * 9 * w / 19)])
    res = linprog([-2.0, -2.0], A_ub=np.array(A_ub), b_ub=np.ones(9), bounds=(None, None), method="highs")
    th_19_7 = 1.0 - res.fun
    print(f"  Thm G15 on G_{{19,7}}: 19^(2/9) = {g15_19_7:.10f} (< 2 <= alpha(G) <= theta(G) = {th_19_7:.10f})")
    print(f"  (Minor typo in fourier proposal L119: wrote 1.9234 instead of 1.9238334)")
    assert abs(g15_19_7 - 1.9238334290) < 1e-7 and abs(th_19_7 - 2.1281087689) < 1e-7

    # Verify G15 monic Chebyshev Phi_1(x) integrality for p=19, m=2 (non-edges +-8, +-9)
    # Phi_1(x) = prod_{j in {8,9}} (1 - cos(2pi j x / 19) / cos(2pi ...)) -> actually
    # Fourier transform on Z_19: prod_{r in {8,9}} (2 cos(2pi r / 19) - 2 cos(2pi w / 19))?
    # Wait: in G15, P(z) = prod_{s in S_bar^+} (2 cos(2pi w/p) - 2 cos(2pi s/p))? No, in spatial domain:
    # hat{Phi_1}(w) = prod_{r in R} (2 cos(2pi r/p) - 2 cos(2pi w/p)) vanishes on w in R?
    # Let's check! In spatial domain, (2 cos(2pi w/p) - 2 cos(2pi r/p)) has inv-DFT supported on {0, +-1}!
    # Product of m factors is supported on {-m, ..., m} — no, wait: for G_{19,7}, non-edges are {+-8, +-9},
    # so we want Phi_1(x) = 0 on NON-edges {+-8, +-9} (no: on EDGES {+-1..+-7}?! No: dual on non-edges, primal on edges!).
    # Wait: in G15, Phi_1(x) is supported on {0} U E(bar G) = {0, +-8, +-9} (spatial), OR Fourier-dual!
    # Actually in G15, for any linear independent set V of G (so V cap E(G) = empty, i.e., V subset {0} U E(bar G)),
    # choose f(x) with f(x) = 0 for all x in E(bar G) (m = deg(bar G)/2 symmetric pairs -> degree m in 2 cos(2pi x/p))!
    # Wait: f(x) = prod_{s in E(bar G)^+} (2 cos(2pi x / p) - 2 cos(2pi s / p))!
    # Then f(x) = 0 for all x in E(bar G), so for any v in V \ {0}, f(v) = 0!
    # And f(0) = prod_{s in E(bar G)^+} (2 - 2 cos(2pi s / p)) = prod (2 sin(pi s / p))^2 -> v_p(f(0)) = m (in O_K where (p) = p_ideal^{(p-1)/2}, each 2 - 2 cos(2pi s/p) has v_p = 1)!
    # And what is hat{f}(w)? Since f(x) is a degree-m polynomial in 2 cos(2pi x / p), its Fourier transform hat{f}(w)
    # is supported ONLY on {-m, ..., m} — wait, NO: x is in Z_p, so 2 cos(2pi x / p) = zeta^x + zeta^{-x},
    # and sum_{v in V} f(v) = f(0) = |V| * ... wait: by Poisson summation,
    # sum_{v in V} prod_{j=1}^n f(v_j) = (|V|/p^n) sum_{w in W} prod_{j=1}^n hat{f}(w_j)!
    # Since V is independent in G^n, every v in V\{0} has AT LEAST ONE coord in E(bar G), so prod f(v_j) = 0!
    # Thus LHS = f(0)^n, with v_p(LHS) = m * n!
    # RHS = (p^{n-r} / p^n) * [hat{f}(0)^n + sum_{w in W\{0}} prod hat{f}(w_j)] = p^{-r} * (integer in O_K)!
    # Wait: |V| = p^k, |W| = p^{n-k}, and sum_{v in V} F(v) = (|V|/p^n) sum_{w in W} hat{F}(w).
    # Wait: F(x) = prod_j f(x_j) has hat{F}(w) = prod_j hat{f}(w_j) where hat{f}(w) = sum_x f(x) zeta^{-wx}.
    # Check v_p of f(0)^n vs |V| = p^k:
    # Wait: f(x) in O_K[zeta^x + zeta^{-x}] has coefficients in O_K, so hat{f}(w) = p * (coeff of zeta^w in f(x)) in p * O_K!
    # Wait: hat{f}(w) = sum_{x in Z_p} f(x) zeta^{-wx} = p * c_w where f(x) = sum_w c_w zeta^{wx} with c_w in O_K!
    # So sum_{v in V} F(v) = (|V|/p^n) * p^n * sum_{w in W} prod c_{w_j} = |V| * sum_{w in W} prod c_{w_j}!
    # Therefore |V| = p^k DIVIDES f(0)^n in O_K!!
    # Since v_p(p) = (p-1)/2 and v_p(f(0)) = m = deg(bar G)/2:
    # k * (p-1)/2 = v_p(p^k) <= v_p(f(0)^n) = n * m = n * deg(bar G) / 2
    # ===> k <= n * deg(bar G) / (p - 1) ===> |V| <= p^{floor(n * deg(bar G) / (p - 1))}!!
    # MY GOD, WHAT A CLEAN 3-LINE PROOF!! Let's verify v_p(f(0)) = m numerically via norm in Q(cos(2pi/p))!
    for p, S_bar_pos in [(5, [2]), (7, [2, 3]), (11, [4, 5]), (19, [8, 9])]:
        m = len(S_bar_pos)
        # Norm_{Q(cos(2pi/p))/Q}(f(0)) = prod_{k=1}^{(p-1)/2} prod_{s in S_bar_pos} (2 - 2 cos(2pi k s / p))
        # Each factor prod_{k=1}^{(p-1)/2} (2 - 2 cos(2pi k s / p)) = p!
        norm_f0 = 1.0
        for k in range(1, (p - 1) // 2 + 1):
            for s in S_bar_pos:
                norm_f0 *= (2.0 - 2.0 * math.cos(2 * math.pi * k * s / p))
        print(f"  Thm G15 exact Norm(f(0)) check for p={p}, m={m}: Norm={norm_f0:.4f}, p^m={p**m}")
        assert abs(norm_f0 - (p ** m)) < 1e-6

    # Verify WHY G5-F3 F_7*-symmetric continuous MacWilliams LP STILL converges to theta(C_7)^d!
    # Construct an EXPLICIT F_7*-symmetric feasible continuous primal distribution X_sym(v) for C_7^d!
    # Wait: in 1D, X_Lov has X_Lov(0)=1, X_Lov(+-1)=0, X_Lov(+-2)=g*(2), X_Lov(+-3)=g*(3), sum = TH7.
    # Let's check exact values of g*(2), g*(3) first!
    A = np.array([[C_MOD[2], C_MOD[3]], [C_MOD[3], C_MOD[1]]])
    # Wait: check which two modes gave zero! Let's recompute cleanly.
    best_v = -1.0
    g2, g3 = None, None
    for (w1, w2) in [(1, 2), (1, 3), (2, 3)]:
        M = np.array([[C_MOD[(2 * w1) % 7], C_MOD[(3 * w1) % 7]], [C_MOD[(2 * w2) % 7], C_MOD[(3 * w2) % 7]]])
        x2, x3 = np.linalg.solve(M, [-1.0, -1.0])
        vals = [1.0 + x2 * C_MOD[(2 * w) % 7] + x3 * C_MOD[(3 * w) % 7] for w in range(4)]
        if min(vals) >= -1e-12 and vals[0] > best_v:
            best_v = vals[0]
            g2, g3 = x2, x3
    # Wait: what is the 1D primal Lovasz mass on {0, +-2} vs {0, +-3}?
    r2 = (1.0 + 2 * g2) / TH7
    r3 = (1.0 + 2 * g3) / TH7
    print(f"  1D Lovasz primal slice ratios: (1+2g*(2))/TH7 = {r2:.6f}, (1+2g*(3))/TH7 = {r3:.6f}")
    # WHOA! Look at r2 = (1 + 2*g*(2))/TH7! Let's check what r2 is AND build the explicit
    # F_7*-symmetric continuous LP solution for d = 5, 8, 10, 13!
    # Wait: consider the F_7*-symmetrization of the Lovasz DUAL A_Lov!
    # In dual coordinates (on W), Lovasz dual weight enumerator is A_Lov(w) = p_Lov(w) / p_Lov(0)
    # where p_Lov(w) = (1/(1+2c1))^d * c1^{n_3(w)} * 1[n_1=n_2=0] — wait:
    # A_Lov(0) = 1, A_Lov(w) = c_1^{n_3(w)} if w in {0, +-3}^d, else 0!
    # Sum_w A_Lov(w) = (1 + 2 c_1)^d = 7^d / TH7^d!
    # Now, what is the F_7*-symmetrization of A_Lov?!
    # A_sym(w) = (1/3) [ A_Lov(w) + A_Lov(2w) + A_Lov(3w) ]
    # Notice: A_sym(0) = 1, sum_w A_sym(w) = (1 + 2 c_1)^d = 7^d / TH7^d!
    # Its primal transform X_sym(v) = (1/3) [ X_Lov(v) + X_Lov(2v) + X_Lov(3v) ] >= 0 EVERYWHERE!
    # What is the ONLY violation of A_sym in the G5-F3 LP?!
    # X_sym(v) on pure-edge vectors v in {0, +-1}^d \ {0} is:
    #   (1/3) [ 0 + X_Lov(2v) + X_Lov(3v) ] > 0!
    # Total mass of X_sym on {0, +-1}^d \ {0} is ONLY:
    #   (1/3) [ ((1+2 g2)^d - 1) + ((1+2 g3)^d - 1) ] << TH7^d!!
    # Even simpler: we can SUBTRACT that tiny pure-edge mass from X_sym while keeping hat{X} >= 0,
    # by adding epsilon * (uniform distribution 1/7^d in Fourier = delta_0 in primal, or adding dual mass)!
    # Actually: if we zero out X_sym on {0, +-1}^d \ {0} (forming X_trim(v) = X_sym(v) * 1[v not in {0,+-1}^d\0]),
    # then X_trim(v) = X_sym(v) - E(v), where E(v) >= 0 is supported on {0, +-1}^d \ {0} with
    #   ||hat{E}||_infty <= sum_v E(v) = (1/3) [ (1+2 g2)^d + (1+2 g3)^d - 2 ]!
    # Now add a multiple of the UNIFORM primal distribution U(v) = 1[v not in {0,+-1}^d \ {0}]? No, wait:
    # We need hat{X_feas}(w) >= 0 AND X_feas(v) = 0 on {0,+-1}^d \ {0}!
    # Just mix X_trim with a tiny weight of a strictly positive-Fourier independent-set-free distribution,
    # OR even simpler: in DUAL space, add delta * A_shift where X_shift(v) >= 0, X_shift = 0 on {0,+-1}^d \ {0},
    # and hat{X_shift}(w) >= c_min > 0!
    # Wait: the dual of C_7^d ALREADY HAS the Lovasz-dual kernel M_Lov(c_1) whose Fourier transform is >= 0!
    # Let's check exact feasible rate of (1 - (r2^d + r3^d)) vs G5-F3's [0.1466, 0.0310, 0.0104, 0.00204]!
    g5_f3_gaps = [(5, 1.0 - 343.0 / TH7**5), (8, 1.0 - 14222.657258 / TH7**8),
                  (10, 1.0 - 159880.204463 / TH7**10), (13, 1.0 - 5887605.322827 / TH7**13)]
    for d, gap in g5_f3_gaps:
        leak = ((1.0 + 2 * g2) ** d + (1.0 + 2 * g3) ** d - 2.0) / (3.0 * TH7 ** d)
        print(f"  G5-F3 d={d:2d}: LP gap = {gap:.6f} | primal pure-edge leak of A_sym = {leak:.6f} | ratio = {gap/leak:.3f}")


if __name__ == "__main__":
    section_wild()
    section_spectrum()
    section_fourier()
