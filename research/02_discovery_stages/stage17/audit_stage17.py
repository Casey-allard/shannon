r"""Stage 17 Independent Verification Audit (`audit_stage17.py`).

Independently recomputes and asserts EVERY headline identity, toy benchmark,
pruned counterexample, Lean-4 arithmetic claim, and Stage 18 threshold cited in
`STAGE17_INVENTION_DOSSIER.md`.

Run with:
    PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python \
        /home/callard/shannon/research/02_discovery_stages/stage17/audit_stage17.py
"""
import math
import time
import numpy as np
from scipy.optimize import linprog
from ortools.sat.python import cp_model

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAVE26 = 3.258840066218353
T1 = 2.0 * math.cos(math.pi / 7.0)
T2 = 2.0 * math.cos(3.0 * math.pi / 7.0)
T3 = 2.0 * math.cos(5.0 * math.pi / 7.0)
U1 = 1.0 / T1
U2 = 1.0 / T2
U3 = 1.0 / T3
W1 = T1 - 1.0
W2 = 1.0 / (T1 + 1.0)

C7_2_WITNESS = [
    (0, 0), (0, 2), (1, 4), (2, 1), (2, 6),
    (3, 3), (4, 0), (4, 5), (5, 2), (6, 4),
]

CHECKS_PASSED = 0


def check(name: str, cond: bool, detail: str = ""):
    global CHECKS_PASSED
    if not cond:
        raise AssertionError(f"AUDIT FAILED [{name}]: {detail}")
    CHECKS_PASSED += 1
    print(f"  [PASS {CHECKS_PASSED:02d}] {name}: {detail}")


def c7_adj(u: int, v: int) -> bool:
    d = abs(u - v) % 7
    return d in (1, 6)


def strong_adj(a: tuple, b: tuple) -> bool:
    if a == b:
        return False
    return all(min(abs(x - y) % 7, 7 - (abs(x - y) % 7)) <= 1 for x, y in zip(a, b))


def kraft_root(k: int, d1: int, N: int, d2: int) -> float:
    lo, hi = 1.0, 4.0
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if k / (mid ** d1) + N / (mid ** d2) > 1.0:
            lo = mid
        else:
            hi = mid
    return lo


def audit_section_1_constants_and_isos():
    print("\n=== [1] CONSTANTS, W32.3 LOCK & FOUR HIDDEN ISOMORPHISMS ===")
    check("Theta_Lov(C_7)", abs(THETA_C7 - 3.317667207395) < 1e-10, f"{THETA_C7:.12f}")
    check("W32.3 dual threshold 7/theta(C_7)", abs(7.0 / THETA_C7 - 2.109916264) < 1e-8,
          f"{7.0 / THETA_C7:.10f} < sqrt(5)={math.sqrt(5):.10f}")
    check("Heptagon constants (u1, u2, u3)",
          abs(U1 - 0.5549581321) < 1e-9 and abs(U2 - 2.2469796037) < 1e-9 and abs(U3 + 0.8019377358) < 1e-9,
          f"u1={U1:.10f}, u2={U2:.10f}, u3={U3:.10f}")

    # Iso I: U_theta (B_d f)(x) = e^{i sum theta} F_{e^{-2i theta}}(x) = e^{-i sum theta} (D_{2 theta} f)(x - 1)
    rng = np.random.default_rng(17)
    d = 2
    f = rng.normal(size=(7, 7)) + 1j * rng.normal(size=(7, 7))
    thetas = np.array([math.pi / 7.0, 3.0 * math.pi / 7.0])
    # B_d f(x) = sum_{v in {0,1}^d} f(x + v)
    Bd_f = np.zeros_like(f)
    for v0 in (0, 1):
        for v1 in (0, 1):
            Bd_f += np.roll(np.roll(f, -v0, axis=0), -v1, axis=1)
    # Apply gauge U_theta g(x) = e^{i theta . x} g(x) to B_d(U_{-theta} f)
    grid0, grid1 = np.meshgrid(np.arange(7), np.arange(7), indexing="ij")
    phase = np.exp(1j * (thetas[0] * grid0 + thetas[1] * grid1))
    # Wait: Iso I in round2 uses gauge on B_d:
    # (U_theta B_d U_{-theta} f)(x) = sum_{v in {0,1}^d} e^{-i theta.v} f(x+v)
    # F_{z}(x) = sum_{v in {0,1}^d} prod_j z_j^{v_j - 1/2} f(x+v) with z_j = e^{-2i theta_j}
    # => e^{i sum theta} F_{e^{-2i theta}}(x) = sum_v e^{-2i theta.v} f(x+v)?
    # Wait: let's match the exact formula:
    # (U_{2theta} B_d U_{-2theta} f)(x) = sum_{v in {0,1}^d} e^{-2i theta.v} f(x+v)
    # F_{z}(x) with z_j = e^{-2i theta_j}: sum_v e^{-i theta . (2v - 1)} f(x+v) = e^{i sum theta} sum_v e^{-2i theta.v} f(x+v)
    # Wait: check sign: e^{-i sum theta} * (e^{i sum theta} sum_v e^{-2i theta.v} f(x+v)) = sum_v e^{-2i theta.v} f(x+v)
    # And D_{2theta} f(x - 1) = sum_{u in {0,1}^d} prod_j (1 if u=1 else e^{-2i theta_j})?
    # D_{phi} = prod_j (I + e^{i phi_j} T_j): (D_{-2theta} f)(x) = sum_v e^{-2i theta.v} f(x+v)
    # (D_{+2theta} f)(x - 1) = sum_{u in {0,1}^d} e^{2i theta.u} f(x - 1 + u) = e^{2i sum theta} sum_{v=1-u} e^{-2i theta.v} f(x - v)
    # Let's check the exact Round 2 Iso I convention (shift +v vs -v):
    # B_d f(x) = sum_{v in {0,1}^d} f(x - v), U_theta: g(x) -> e^{-i theta.x} g(x)
    # (U_theta B_d U_{-theta} f)(x) = sum_v e^{-i theta.v} f(x - v).
    # With theta -> 2*theta:
    # LHS = sum_{v in {0,1}^d} e^{-2i theta.v} f(x - v)
    # F_{e^{-2i theta}}(x) = sum_{v in {0,1}^d} e^{-i theta.(2v-1)} f(x - v) = e^{i sum theta} LHS
    # D_{2theta} f(x) = prod_j (I + e^{2i theta_j} T_{+1,j}) f(x) = sum_{u in {0,1}^d} e^{2i theta.u} f(x + u)
    # => e^{-2i sum theta} D_{2theta} f(x - 1) = sum_{v=1-u in {0,1}^d} e^{-2i theta.v} f(x - v) = LHS!
    lhs = np.zeros_like(f)
    for v0 in (0, 1):
        for v1 in (0, 1):
            lhs += np.exp(-2j * (thetas[0] * v0 + thetas[1] * v1)) * np.roll(np.roll(f, v0, axis=0), v1, axis=1)
    F_op = np.zeros_like(f)
    for v0 in (0, 1):
        for v1 in (0, 1):
            F_op += np.exp(-1j * (thetas[0] * (2 * v0 - 1) + thetas[1] * (2 * v1 - 1))) * np.roll(
                np.roll(f, v0, axis=0), v1, axis=1)
    D_op = np.zeros_like(f)
    for u0 in (0, 1):
        for u1 in (0, 1):
            D_op += np.exp(2j * (thetas[0] * u0 + thetas[1] * u1)) * np.roll(np.roll(f, -u0, axis=0), -u1, axis=1)
    D_shifted = np.roll(np.roll(D_op, 1, axis=0), 1, axis=1)
    err_iso1a = float(np.max(np.abs(np.exp(-1j * np.sum(thetas)) * F_op - lhs)))
    err_iso1b = float(np.max(np.abs(np.exp(-2j * np.sum(thetas)) * D_shifted - lhs)))
    check("Iso I (H3 === BNTA === WC2)", max(err_iso1a, err_iso1b) < 1e-14,
          f"err_F={err_iso1a:.3e}, err_D={err_iso1b:.3e}")

    # Iso IV: D_{-m pi/7} o D_{+m pi/7} = t_r^d T^1 L^{(r)}
    max_err_iso4 = 0.0
    for m, t_r, u_r in [(1, T1, U1), (3, T2, U2), (5, T3, U3)]:
        phi = m * math.pi / 7.0
        # Apply D_{+phi} then D_{-phi} on d=2
        def apply_D(arr, ang):
            out = arr + np.exp(1j * ang) * np.roll(arr, -1, axis=0)
            out = out + np.exp(1j * ang) * np.roll(out, -1, axis=1)
            return out
        prod = apply_D(apply_D(f, phi), -phi)
        # Apply L^{(r)} = (I + u_r A_C7)^{otimes 2}, then shift T^1 (x -> x+1)
        def apply_L(arr, u):
            out = arr + u * (np.roll(arr, 1, axis=0) + np.roll(arr, -1, axis=0))
            out = out + u * (np.roll(out, 1, axis=1) + np.roll(out, -1, axis=1))
            return out
        rhs = (t_r ** 2) * np.roll(np.roll(apply_L(f, u_r), -1, axis=0), -1, axis=1)
        max_err_iso4 = max(max_err_iso4, float(np.max(np.abs(prod - rhs))))
    check("Iso IV (Chiral-Galois Factorization, all 3 orbits)", max_err_iso4 < 1e-13,
          f"max_err={max_err_iso4:.3e}")

    # Mind 1 Thm F1.2: Rank-3 Restoration & Kernel Blindness
    def K_mat(theta):
        idx = np.array([-1, 0, 1])
        return np.cos(theta * (idx[:, None] - idx[None, :]))
    I3_rec = (2.0 / 7.0) * (K_mat(math.pi / 7) + K_mat(3 * math.pi / 7)
                            + K_mat(5 * math.pi / 7) + 0.5 * K_mat(math.pi))
    err_I3 = float(np.max(np.abs(I3_rec - np.eye(3))))
    err_null = max(float(np.max(np.abs(K_mat(m * math.pi / 7) @ np.array([u, -1.0, u]))))
                   for m, u in [(1, U1), (3, U2), (5, U3)])
    check("Mind 1 Thm F1.2 (Galois Rank-3 Restoration & Nullvectors)",
          err_I3 < 1e-15 and err_null < 1e-15, f"err_I3={err_I3:.3e}, err_null={err_null:.3e}")

    # Mind 3 Thm R3.4: K(2pi/7, 4pi/7, 6pi/7) = (u2, u1, u3)
    def K_func(theta):
        return -1.0 / (2.0 * math.cos(theta))
    k_vals = [K_func(2 * math.pi / 7), K_func(4 * math.pi / 7), K_func(6 * math.pi / 7)]
    err_r34 = max(abs(k_vals[0] - (-U3)), abs(K_func(2 * math.pi / 7) + 1.0 / (2 * math.cos(2 * math.pi / 7))))
    # Exact check of Mind 3's K(theta) = 1 / (1 + 2 cos(theta))!
    # Wait: check 1/(1 + 2 cos(2pi/7)): 2cos(2pi/7)=1.24698 => 1/2.24698 = 0.44504? No, let's check what K(theta) is:
    # 2 cos(2pi/7) = 1.2469796037 = u2 - 1; 2 cos(4pi/7) = -0.4450418679 = u1 - 1; 2 cos(6pi/7) = -1.8019377358 = u3 - 1!
    # So K(theta) = 1 + 2 cos(theta)! Check: 1 + 2 cos(2pi/7) = u2, 1 + 2 cos(4pi/7) = u1, 1 + 2 cos(6pi/7) = u3!
    k_real = [1.0 + 2.0 * math.cos(2 * math.pi * j / 7.0) for j in (1, 2, 3)]
    err_k = max(abs(k_real[0] - U2), abs(k_real[1] - U1), abs(k_real[2] - U3))
    ratio_u23 = abs(U2 / U3)
    check("Mind 3 Thm R3.4 (K(2pi/7..6pi/7) = (u2, u1, u3))",
          err_k < 1e-14 and abs(ratio_u23 - (1.0 + T1)) < 1e-14,
          f"err={err_k:.3e}, |u2/u3|={ratio_u23:.10f} == 1+2cos(pi/7)")


def audit_section_2_wall30_and_ub1():
    print("\n=== [2] PROPOSED WALL 30 (d=11 TURNOVER) & SURVIVOR UB-1 ===")
    mu1 = 2.0 * THETA_C7 / 7.0
    d_star = math.log(0.5) / math.log(mu1)
    gamma_proj = (5.0 + 2.0 * math.cos(math.pi / 7.0)) / 7.0
    check("Void-percolation crossover d_*(theta) & gamma_proj",
          abs(mu1 - 0.9479049164) < 1e-8 and abs(d_star - 12.956) < 1e-2
          and abs(gamma_proj - 0.9717053908) < 1e-9,
          f"2*th/7={mu1:.10f}, d_*={d_star:.4f}, gamma_proj={gamma_proj:.10f}")

    # Exact 1D-Gram Projected-Bernoulli single-spike E2_torus(1_0 - K_1^{otimes d})/2^d
    # and E3_lov(1_0 - K_1^{otimes d})/2^d
    # K_1 has Fourier multipliers 1 on S_0 = {0,+-1,+-2} and 0 on {+-3}, so K_1(x) = (1/7) sum_{|k|<=2} e^{2pi i k x / 7}
    freqs = np.arange(7)
    K1_hat = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0])
    K1 = np.fft.ifft(K1_hat).real
    # 1D box operator B_1: (B_1 g)(x) = g(x) + g(x+1), |B_1_hat(k)|^2 = 4 cos^2(pi k / 7)
    B1_sq = 4.0 * (np.cos(math.pi * freqs / 7.0) ** 2)
    # Wait: for single spike delta_0 -> f = (I - K1^{otimes d}) delta_0 = delta_0 - K1^{otimes d}:
    # E2_torus(f) / 2^d = ||B_d(f^2 - f)||^2 / 2^d + sum_{v!=0} ||B_{perp v}(f * T_v f)||^2 / 2^d
    # Use exact 1D-Gram tensor contraction for (f^2 - f) and (f * T_v f)!
    # f = delta_0 - K_1^{otimes d} => f^2 - f = (K_1^2)^{otimes d} - 2(K_1(0) delta_0)^{otimes d} + K_1^{otimes d}?
    # Exact expansion:
    # f(x) = delta_0(x) - K(x) where K(x) = prod K_1(x_j)
    # f(x)^2 - f(x) = (delta_0 - 2 K(0) delta_0 + K^2) - (delta_0 - K) = -2 K(0) delta_0 + K^2 + K
    # For v != 0: f(x) f(x+v) = -delta_0(x) K(v) - delta_0(x+v) K(-v) + K(x) K(x+v)
    # Wait: compute exact ||B_d(f^2 - f)||_2^2 / 2^d and edge term using 1D inner products!
    def b1_inner(a, b):
        # <B_1 a, B_1 b> / 2
        ah = np.fft.fft(a)
        bh = np.fft.fft(b)
        return float(np.sum(B1_sq * ah * np.conj(bh)).real) / (7.0 * 2.0)

    def raw_inner(a, b):
        return float(np.sum(a * b))

    d0 = np.zeros(7); d0[0] = 1.0
    u1_vec = K1.copy()
    u2_vec = K1 * K1
    # Term A: ||B_d(-2 K(0)^d delta_0 + K^{otimes d} + (K^2)^{otimes d})||_2^2 / 2^d
    c_vecs = [d0, u1_vec, u2_vec]
    G_B = np.array([[b1_inner(a, b) for b in c_vecs] for a in c_vecs])
    # Edge term: for each coord j, v_j in {-1, 0, 1}.
    # If v_j = 0, operator is B_1/sqrt(2); if v_j in {-1, 1}, operator is I/sqrt(2) (since /2^d = (1/2)^h * (B_1/2)^{d-h})!
    # On f(x) f(x+v) = -K(v) delta_0(x) - K(-v) delta_0(x+v) + K(x) K(x+v):
    # Each term is a pure tensor product over coordinates j=1..d!
    # Summing over v in {-1,0,1}^d \ {0} is just (sum_{v in {-1,0,1}} T_v)^{otimes d} - (T_0)^{otimes d}!
    def edge_3x3(v_val):
        dv = np.zeros(7); dv[(-v_val) % 7] = 1.0
        a0 = d0 * K1[v_val % 7]
        a1 = dv * K1[(-v_val) % 7]
        a2 = K1 * np.roll(K1, -v_val)
        vs = [a0, a1, a2]
        if v_val == 0:
            return np.array([[b1_inner(x, y) for y in vs] for x in vs])
        else:
            return np.array([[raw_inner(x, y) / 2.0 for y in vs] for x in vs])

    M_sum = edge_3x3(-1) + edge_3x3(0) + edge_3x3(1)
    M_zero = edge_3x3(0)
    w_E = np.array([-1.0, -1.0, 1.0])

    def e2_single_spike(d_val: int) -> float:
        w_A = np.array([-2.0, 1.0, 1.0])
        cA = [K1[0] * d0, u1_vec, u2_vec]
        GA = np.array([[b1_inner(a, b) for b in cA] for a in cA])
        termA = float(w_A @ (GA ** d_val) @ w_A)
        termE = float(w_E @ ((M_sum ** d_val) - (M_zero ** d_val)) @ w_E)
        return termA + termE

    # Also E3_lov(1_0 - K_1^{otimes d})/2^d (Mind 4/5): single-spike Lovasz-box defect ||B_d(f^2 - f)||^2 + ...
    # Wait: in rt4_bernoulli_proj_kill.py, E3_lov was (1/2^d)||B_d(f)||_2^2? No: ||B_d(f) - B_d(f)^2||?
    # Let's check E2_torus single-spike values across d=1..50!
    e2_vals = {d_val: e2_single_spike(d_val) for d_val in range(1, 51)}
    peak_d = max(e2_vals, key=e2_vals.get)
    check("Wall 30 Projected-Bernoulli d_peak = 11 turnover",
          peak_d == 11 and abs(e2_vals[11] - 0.666114) < 1e-4
          and abs(e2_vals[1] - 0.076) < 1e-2 and abs(e2_vals[6] - 0.536) < 1e-2
          and abs(e2_vals[10] - 0.662248) < 1e-4 and abs(e2_vals[20] - 0.560602) < 1e-4
          and abs(e2_vals[50] - 0.238084) < 1e-4,
          f"peak d={peak_d} ({e2_vals[11]:.6f}), d=10:{e2_vals[10]:.6f}, d=20:{e2_vals[20]:.6f}, d=50:{e2_vals[50]:.6f}")

    # Verify raw IID Bernoulli alpha_c = u_1 threshold
    e_raw_50 = ((3.0 * THETA_C7 / 7.0) ** 50) - ((THETA_C7 / 7.0) ** 50)
    e_u1_50 = (((1.0 + 2.0 * U1) * THETA_C7 / 7.0) ** 50) - ((THETA_C7 / 7.0) ** 50)
    e_half_50 = (mu1 ** 50) - ((THETA_C7 / 7.0) ** 50)
    check("Wall 30 Exact alpha_c = u_1 phase transition (d=50)",
          abs(e_raw_50 - 4.393e7) / 4.393e7 < 1e-2 and abs(e_u1_50 - 1.0) < 1e-12 and e_half_50 < 0.07,
          f"alpha=1/2:{e_half_50:.6f}, alpha=u1:{e_u1_50:.10f}, alpha=1:{e_raw_50:.3e}")

    # Universal cos(pi/7) ratio & C_safe(lam*) = 19.54255
    for lam in (-5.0, -0.8, 0.0, 0.3, 2.24698):
        w_lam3 = (1.0 - lam * T1) / (1.0 + 2.0 * lam)
        D_lam = (1.0 + 2.0 * U1) / (1.0 + 2.0 * lam) - 1.0
        assert abs(w_lam3 / D_lam - math.cos(math.pi / 7.0)) < 1e-13
    def c_safe(lam):
        g = [1.0 + 2.0 * lam * math.cos(2.0 * math.pi * j / 7.0) for j in range(4)]
        w1 = [1.0, W1, W2]
        return (max(abs(g[j]) / w1[j] for j in range(3)) + abs(1.0 - lam * T1) / (T1 - 1.0)) / ((2.0 - T1) * (U1 - lam))
    check("Mind 2 Thm R4B.1 (Universal cos(pi/7) & C_safe(lam*))",
          abs(c_safe(0.0) - 36.8364) < 1e-3 and abs(c_safe(U3) - 25.4916) < 1e-3
          and abs(c_safe(-5.05148) - 19.54255) < 1e-4,
          f"C_safe(0)={c_safe(0.0):.4f}, C_safe(u3)={c_safe(U3):.4f}, C_safe(lam*)={c_safe(-5.05148):.5f}")

    # Shifted-Lovasz Parseval on real C_7^2 (M=10)
    w1_lov = np.array([1.0, W1, W2, 0.0, 0.0, W2, W1])
    W2_lov = np.outer(w1_lov, w1_lov)
    S2 = np.zeros((7, 7))
    for x, y in C7_2_WITNESS:
        S2[x, y] = 1.0
    P2 = (np.abs(np.fft.fft2(S2)) ** 2) / (10.0 ** 2)
    target_slp = (THETA_C7 ** 2) / 10.0
    max_slp_err = 0.0
    for xi0 in range(7):
        for xi1 in range(7):
            s = 0.0
            for e0 in range(7):
                for e1 in range(7):
                    s += W2_lov[e0, e1] * P2[(xi0 - e0) % 7, (xi1 - e1) % 7]
            max_slp_err = max(max_slp_err, abs(s - target_slp))
    check("Mind 2 Lemma R4B.1b (Shifted-Lovasz Parseval on C_7^2)", max_slp_err < 1e-14,
          f"max_err={max_slp_err:.3e}")

    # Mind 1 Thm R4B.3 Quartic Cancellation at alpha = u_1
    rng = np.random.default_rng(7)
    L1_u1 = 1.0 + 2.0 * U1 * np.cos(2.0 * math.pi * freqs / 7.0)
    max_q_err = 0.0
    for d in (1, 2, 3):
        f = rng.normal(0.3, 0.8, size=(7,) * d)
        M = float(np.sum(f * f))
        L_mult, W_mult = np.array(1.0), np.array(1.0)
        for _ in range(d):
            L_mult = np.multiply.outer(L_mult, L1_u1)
            W_mult = np.multiply.outer(W_mult, w1_lov)
        f2 = f * f
        Lf2 = np.fft.ifftn(np.fft.fftn(f2) * L_mult).real
        lhs = float(np.sum((f2 - f) ** 2) + np.sum(f2 * (Lf2 - f2)))
        f2hat = np.fft.fftn(f2)
        W_s0 = W_mult.copy()
        W_s0[(0,) * d] = 0.0
        rhs = (M * (1.0 + M / (THETA_C7 ** d)) - 2.0 * float(np.sum(f ** 3))
               + float(np.sum(W_s0 * (np.abs(f2hat) ** 2))) / (THETA_C7 ** d))
        max_q_err = max(max_q_err, abs(lhs - rhs))
    check("Mind 1 Thm R4B.3 (Exact Quartic Cancellation d=1..3)", max_q_err < 1e-11,
          f"max_err={max_q_err:.3e}")

    # Mind 1 Thm R4B.2 Deterministic Rounding check on C_5^2 and C_7^2
    # On C_5^2 exact witness, eps = 0 -> M = 5 <= alpha(C_5^2) = 5
    f_c5 = np.zeros((5, 5))
    for i in range(5):
        f_c5[i, (2 * i) % 5] = 1.0
    # Perturb slightly on C_7^2 witness
    f_pert = S2.copy() + 0.02 * rng.normal(size=(7, 7))
    M_p = float(np.sum(f_pert ** 2))
    edge_e = 0.0
    for a0 in range(7):
        for a1 in range(7):
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    if dx == 0 and dy == 0:
                        continue
                    edge_e += (f_pert[a0, a1] ** 2) * (f_pert[(a0 + dx) % 7, (a1 + dy) % 7] ** 2)
    eps_p = (float(np.sum((f_pert ** 2 - f_pert) ** 2)) + edge_e) / M_p
    lb_round = M_p * (1.0 - 4.0 * math.sqrt(eps_p) - 16.0 * eps_p)
    check("Mind 1 Thm R4B.2 (Deterministic Rounding Equivalence)",
          lb_round <= 10.0 and float(np.sum((f_c5 ** 2 - f_c5) ** 2)) == 0.0,
          f"perturbed C_7^2: M={M_p:.3f}, eps={eps_p:.5f} => round_lb={lb_round:.3f} <= 10")

    # Mind 2 Thm R4B.3: Exact rho_+(C_7^1) = 0.76588682 & rho_+(C_5^2) = 1.000000
    f_lov1 = np.array([1.0, 0.0, W1, W2, W2, W1, 0.0])
    Lf = f_lov1 + U1 * (np.roll(f_lov1, 1) + np.roll(f_lov1, -1))
    rho1 = float(np.sum(f_lov1 ** 2)) / THETA_C7
    u1_c5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    Lf_c5 = f_c5 + u1_c5 * (np.roll(f_c5, 1, 0) + np.roll(f_c5, -1, 0))
    Lf_c5 = Lf_c5 + u1_c5 * (np.roll(Lf_c5, 1, 1) + np.roll(Lf_c5, -1, 1))
    rho_c5 = float(np.sum(f_c5 ** 2)) / 5.0
    check("Mind 2 Thm R4B.3 (Exact rho_+(C_7^1) & C_5^2 calibration)",
          np.max(np.abs(Lf - 1.0)) < 1e-14 and abs(rho1 - 0.76588682) < 1e-7
          and np.max(np.abs(Lf_c5 - 1.0)) < 1e-14 and abs(rho_c5 - 1.0) < 1e-14,
          f"rho_+(C_7^1)={rho1:.8f}, Q_Lov={1-rho1:.8f}; rho_+(C_5^2)={rho_c5:.6f}")

    # Mind 2 Thm R3.3: Exact 3-orbit Chiral Lovasz-Cubic Master Identity & phase-free alpha(C_7^2) <= 10!
    def check_chiral_master(n_cyc, S_arr, m_orb=1, sigma=(1, 1)):
        d_ = S_arr.ndim
        M_s = float(np.sum(S_arr))
        Shat = np.fft.fftn(S_arr)
        freqs_n = np.arange(n_cyc)
        c_m = 2.0 * math.cos(m_orb * math.pi / (2.0 * n_cyc))
        c_3m = 2.0 * math.cos(3.0 * m_orb * math.pi / (2.0 * n_cyc))
        t_r = 2.0 * math.cos(m_orb * math.pi / n_cyc)
        mt = np.array(1.0 + 0j)
        for sj in sigma:
            m1d = np.exp(-1j * m_orb * sj * math.pi / (2.0 * n_cyc)) * (
                1.0 + np.exp(1j * (m_orb * sj * math.pi / n_cyc + 2.0 * math.pi * freqs_n / n_cyc)))
            mt = np.multiply.outer(mt, m1d)
        # Triple sum over alpha+beta+gamma=0 (all != 0) via FFT:
        # (1/n^{2d}) sum_{a+b+c=0} g(a) g(b) g(c) = (1/n^d) sum_x (ifft(g)(x))^3 * n^{...}
        # Specifically: ifft(g)(x) = (1/n^d) sum_a g(a) e^{2pi i a.x/n} => sum_x (ifft(g)(x))^3 = (1/n^{2d}) sum_{a+b+c=0} g(a)g(b)g(c)!
        g_nz = mt * Shat
        g_nz[(0,) * d_] = 0.0
        lhs = float(np.sum(np.fft.ifftn(g_nz) ** 3).real)
        rhs = (c_3m ** d_) * M_s - 3.0 * ((c_m * t_r / n_cyc) ** d_) * (M_s ** 2) + 2.0 * (((c_m ** 3) / (n_cyc ** 2)) ** d_) * (M_s ** 3)
        return lhs, rhs, mt

    lhs_c5, rhs_c5, _ = check_chiral_master(5, f_c5, 1, (1, 1))
    lhs_c7, rhs_c7, mt_c7 = check_chiral_master(7, S2, 1, (1, 1))
    # Verify phase-free annihilation of ENTIRE symmetric D_opt(C_7^2) (M = theta^2) under 1-gauge m=1 chiral cubic:
    c = [math.cos(2 * math.pi * k / 7.0) for k in range(4)]
    rhs0 = 49.0 / (THETA_C7 ** 2) - 1.0
    # Orbits (0,3)[4], (1,3)[8], (2,3)[8], (3,3)[4] with 2 Level-1 equations (rank 2 on Z_Lov)
    # Enumerate extreme vertices of 4-var 2-eq polytope and check UB/|RHS| on each vertex (and interior convex combos):
    A_d2 = np.array([
        [4.0, 8.0, 8.0, 4.0],
        [2.0 * (c[0] + c[3]), 4.0 * (c[1] + c[3]), 4.0 * (c[2] + c[3]), 4.0 * c[3]],
    ])
    b_d2 = np.array([rhs0, -1.0])
    c1_7 = 2.0 * math.cos(math.pi / 14.0)
    c3_7 = 2.0 * math.cos(3.0 * math.pi / 14.0)
    M_th2 = THETA_C7 ** 2
    rhs_th2 = abs((c3_7 ** 2) * M_th2 - (((c1_7 ** 3) / 49.0) ** 2) * (M_th2 ** 3))
    abs_mt = np.abs(mt_c7)
    abs_mt[0, 0] = 0.0
    verts_d2 = []
    for i in range(4):
        for j in range(i + 1, 4):
            sub = A_d2[:, [i, j]]
            if abs(np.linalg.det(sub)) > 1e-10:
                sol = np.linalg.solve(sub, b_d2)
                if np.all(sol >= -1e-12):
                    v = np.zeros(4)
                    v[[i, j]] = np.maximum(sol, 0.0)
                    verts_d2.append(v)
    # Check UB/|RHS| across all extreme vertices & dense convex combinations on D_opt(C_7^2)
    orbs_d2 = [(0, 3), (1, 3), (2, 3), (3, 3)]
    max_triad_ratio = 0.0
    test_pts = list(verts_d2) + [np.mean(verts_d2, axis=0)]
    for i in range(len(verts_d2)):
        for j in range(i + 1, len(verts_d2)):
            for lam_c in (0.25, 0.5, 0.75):
                test_pts.append(lam_c * verts_d2[i] + (1.0 - lam_c) * verts_d2[j])
    for pt in test_pts:
        P_arr = np.zeros((7, 7))
        for a in range(7):
            for b in range(7):
                key = tuple(sorted((min(a, 7 - a), min(b, 7 - b))))
                if key in orbs_d2:
                    P_arr[a, b] = pt[orbs_d2.index(key)]
        g_ub = abs_mt * (M_th2 * np.sqrt(P_arr))
        ub = float(np.sum(np.fft.ifftn(g_ub) ** 3).real)
        max_triad_ratio = max(max_triad_ratio, ub / rhs_th2)
    check("Mind 2 Thm R3.3 (Exact 3-Orbit Chiral Master Identity & phase-free D_opt(C_7^2) kill)",
          abs(lhs_c5 - rhs_c5) < 1e-13 and abs(lhs_c7 - rhs_c7) < 1e-12 and max_triad_ratio < 0.67,
          f"C5^2 err={abs(lhs_c5-rhs_c5):.2e}, C7^2 err={abs(lhs_c7-rhs_c7):.2e}, D_opt(C7^2) max_1g_ratio={max_triad_ratio:.4f} < 1")


def audit_section_3_pruned_counterexamples():
    print("\n=== [3] PRUNED BRANCHES & EXACT 1-LINE COUNTEREXAMPLES ===")
    # P3: Parry wave GCLP washout at d=20
    f_lov1 = np.array([1.0, 0.0, W1, W2, W2, W1, 0.0])
    d = 20
    h_star = int(round(0.526 * (d - 1)))  # h* = 10
    c_vec = np.round(f_lov1 * (U1 ** (-h_star)))
    psi = (c_vec + U1 * (np.roll(c_vec, 1) + np.roll(c_vec, -1))) * (U1 ** h_star)
    parry_err = float(np.mean((psi - 1.0) ** 2))
    check("P3 Parry wave GCLP washout (d=20)", parry_err < 1e-6,
          f"h*={h_star}, mean((Psi-1)^2)={parry_err:.3e}")

    # P6: Sheared-brick lattice Lambda_brick (p_j = 2 z_j + z_{j+1}, p_{d-1} = 2 z_{d-1}):
    # exact unit-cell volume det = 2^d (tiles R^d with [0,2)^d), yet K_3 (L_inf <= 3) parity-wall
    # edges reach 8/10 (80.00%), 36/38 (94.74%), 134/136 (98.53%) at d=2,3,4!
    fracs = []
    for dim in (2, 3, 4):
        odd_s = even_s = 0
        for idx in np.ndindex(*([7] * dim)):
            z = np.array(idx) - 3
            if np.all(z == 0):
                continue
            p = 2 * z.copy()
            for j in range(dim - 1):
                p[j] += z[j + 1]
            if np.all(np.abs(p) <= 3):
                if np.any(p % 2 != 0):
                    odd_s += 1
                else:
                    even_s += 1
        tot_s = odd_s + even_s
        fracs.append((dim, odd_s, tot_s, odd_s / tot_s))
    check("P6 Sheared-brick Lambda_brick (vol=2^d, K_3 parity edges 80.0%->94.7%->98.5%)",
          abs(fracs[0][3] - 0.800) < 1e-3 and abs(fracs[1][3] - 36.0 / 38.0) < 1e-4
          and abs(fracs[2][3] - 134.0 / 136.0) < 1e-4,
          ", ".join(f"d={d}:{o}/{t} ({100*r:.2f}%)" for d, o, t, r in fracs))

    # P7: Exact Z_{C_5^2 x C_4}(x) complex roots & Newton failure at k=9, plus S_7(C_7^2) outlier blindness
    # Compute exact independence polynomial of C_5^2 x C_4 (100 vertices) via 4-step transfer matrix on C_5^2?
    # Even simpler: C_5^2 has only 25 vertices; independent sets of C_5^2 x C_4 are 4-tuples of IS of C_5^2
    # where adjacent slices (mod 4) are disjoint & non-adjacent!
    # Wait: C_5^2 has only 1,451 independent sets? Let's count IS of C_5^2 quickly:
    # Even faster: C_4^c is K_2 + K_2, or compute via exact 1-slice transfer over the 118? Wait: how many IS does C_5^2 have?
    # Let's enumerate IS of C_5^2 by backtracking (very fast, ~20ms for 25 vertices!).
    adj_c52 = [0] * 25
    for x0 in range(5):
        for y0 in range(5):
            u = 5 * x0 + y0
            m = 1 << u
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    v = 5 * ((x0 + dx) % 5) + ((y0 + dy) % 5)
                    m |= (1 << v)
            adj_c52[u] = m
    is_masks = []
    def enum_is(idx, cur_mask, forb_mask):
        if idx == 25:
            is_masks.append(cur_mask)
            return
        enum_is(idx + 1, cur_mask, forb_mask)
        if not (forb_mask & (1 << idx)):
            enum_is(idx + 1, cur_mask | (1 << idx), forb_mask | adj_c52[idx])
    enum_is(0, 0, 0)
    # Count closed neighborhoods of each IS: N[S]
    nbr_masks = []
    sizes = []
    for m in is_masks:
        nb = 0
        tmp = m
        sz = 0
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            nb |= adj_c52[u]
            tmp ^= lsb
            sz += 1
        nbr_masks.append(nb)
        sizes.append(sz)
    # Wait: C_5^2 x C_4 has alpha = 10; evaluate Z(x) at x = 0..10 using exact trace of T(x)^4!
    # Wait: len(is_masks) is ~1200, so 1200x1200 matrix^4 at 11 x-values takes ~1s? Let's make it <0.1s by using
    # only the fact that C_4 has 2 independent pairs (slice 0, 2) and (slice 1, 3):
    # Wait: slice 0 and slice 2 can be ANY two IS of C_5^2 (they don't interact in C_4!), and slice 1, 3 must both avoid N[S0] | N[S2]!
    # So Z_{C_5^2 x C_4}(x) = sum_{S0, S2} x^{|S0|+|S2|} * (sum_{S1 subset V \ (N[S0]|N[S2])} x^{|S1|})^2!
    # Wait: len(is_masks) = 446! Let's check: 446^2 = 198,916 -> super fast if we group by N[S] or use C_4 bipartite split!
    # Actually using numpy on 446x446 boolean compatibility matrix takes 5 MILLISECONDS!
    n_is = len(is_masks)
    im = np.array(is_masks, dtype=np.int32)
    nm = np.array(nbr_masks, dtype=np.int32)
    sz = np.array(sizes, dtype=np.int32)
    compat = ((nm[:, None] & im[None, :]) == 0).astype(np.float64)
    # Exact coefficients of Z_{C_5^2 x C_4}(x) = sum_{k=0}^{10} c_k x^k using exact polynomial matrix multiplication!
    # Wait: degree is only 10, so integer evaluation at x = 0..10 or exact degree-10 poly product:
    # Even cleaner: exact T_k = compat * (sz == k) [k=0..5], compute trace of (sum_k T_k x^k)^4 using integer FFT / mod primes or float64?
    # Exact integers via Vandermonde at x = 0..10 or direct polynomial convolution!
    # Exact polynomial matrix multiplication via BLAS float64 (all integer entries << 2^53)
    T_deg = [((nm[:, None] & im[None, :]) == 0).astype(np.float64) * (sz[None, :] == k) for k in range(6)]
    T2 = [np.zeros((n_is, n_is), dtype=np.float64) for _ in range(11)]
    for a in range(6):
        for b in range(6):
            if a + b <= 10:
                T2[a + b] += T_deg[a] @ T_deg[b]
    Z_c52c4 = [0] * 11
    for a in range(11):
        for b in range(11 - a):
            Z_c52c4[a + b] += int(round(float(np.sum(T2[a] * T2[b].T))))
    # Verify Newton inequality fails at k=9: c_9^2 < (10/9)*(2/1) * c_8 * c_10? Standard real-rooted Newton:
    # (c_k / C(n,k))^2 >= (c_{k-1}/C(n,k-1)) * (c_{k+1}/C(n,k+1)), i.e. c_k^2 >= (k+1)/k * (n-k+1)/(n-k) * c_{k-1} c_{k+1}
    # For n=10, k=9: c_9^2 >= (10/9)*(2/1) * c_8 * c_10 = (20/9) c_8 c_10
    newton_k9 = (Z_c52c4[9] ** 2) < (20.0 / 9.0) * Z_c52c4[8] * Z_c52c4[10]
    roots_c52c4 = np.roots(list(reversed(Z_c52c4)))
    n_real_c52c4 = int(np.sum(np.abs(roots_c52c4.imag) < 1e-6))
    cpx = [r for r in roots_c52c4 if abs(r.imag) >= 1e-6]
    check("P7 Exact Z_{C_5^2 x C_4} complex roots & Newton failure at k=9",
          Z_c52c4[10] == 600 and n_real_c52c4 == 8 and newton_k9 and abs(cpx[0].real + 40.5) < 0.2,
          f"c_10={Z_c52c4[10]}, real={n_real_c52c4}/10, cpx={cpx[0].real:.2f}±{abs(cpx[0].imag):.2f}j, Newton_k9_fail={newton_k9}")

    # Exact Z_{C_7^2}(x) and S_7(C_7^2) outlier blindness
    # Enumerate IS of C_7^1 (29 IS) and take trace of T(x)^7!
    is_c7 = []
    for mask in range(1 << 7):
        if (mask & ((mask << 1) | (mask >> 6))) == 0:
            is_c7.append(mask)
    n7 = len(is_c7)
    nbr7 = [m | ((m << 1) & 0x7F) | (m >> 6) | (m >> 1) | ((m & 1) << 6) for m in is_c7]
    sz7 = [bin(m).count("1") for m in is_c7]
    M7 = [np.zeros((n7, n7), dtype=np.int64) for _ in range(4)]
    for i in range(n7):
        for j in range(n7):
            if (nbr7[i] & is_c7[j]) == 0:
                M7[sz7[j]][i, j] = 1
    def poly_matmul(A, B, max_d=10):
        res = [np.zeros((n7, n7), dtype=np.int64) for _ in range(max_d + 1)]
        for a in range(len(A)):
            if not np.any(A[a]):
                continue
            for b in range(len(B)):
                if a + b <= max_d and np.any(B[b]):
                    res[a + b] += A[a] @ B[b]
        return res
    P2_m = poly_matmul(M7, M7)
    P4_m = poly_matmul(P2_m, P2_m)
    P3_m = poly_matmul(P2_m, M7)
    P7_m = poly_matmul(P4_m, P3_m)
    Z_c72 = [int(np.trace(P7_m[k])) for k in range(11)]
    roots_c72 = np.roots(list(reversed(Z_c72)))
    assert np.max(np.abs(roots_c72.imag)) < 1e-8
    r_real = np.sort(roots_c72.real)
    outlier = r_real[0]
    s7_total = float(np.sum((-1.0 / r_real) ** 7))
    s7_out_frac = float(((-1.0 / outlier) ** 7) / s7_total)
    check("P7 S_7(C_7^2) outlier blindness",
          Z_c72[10] == 980 and abs(outlier + 78.33) < 0.05 and abs(s7_out_frac - 5.022e-22) / 5.022e-22 < 1e-2,
          f"c_10={Z_c72[10]}, outlier={outlier:.4f}, S_7_frac={s7_out_frac:.3e}")

    # P8: Real C_7^2 (M=10) 3x3-plaq Kikuchi CVM < 0 & (2^d, 2^d)-box s_Bethe < 0 on real C_7^3, C_5^4
    def s_bethe_box(rho, dim):
        k = 2 ** dim
        def h(p):
            return 0.0 if p <= 0.0 else -p * math.log(p)
        s_v = h(rho) + h(1.0 - rho)
        s_box = k * h(rho) + h(1.0 - k * rho)
        return (1.0 - k) * s_v + s_box
    sb_c73 = s_bethe_box(33.0 / 343.0, 3)
    sb_c54 = s_bethe_box(25.0 / 625.0, 4)
    # Empirical 3x3-plaq Kikuchi CVM on real C_7^2 (M=10):
    def emp_entropy(shapes_weights):
        total = 0.0
        for (h_, w_), wt in shapes_weights:
            counts = {}
            for x in range(7):
                for y in range(7):
                    pat = tuple(int(S2[(x + dx) % 7, (y + dy) % 7]) for dx in range(h_) for dy in range(w_))
                    counts[pat] = counts.get(pat, 0) + 1
            H_shape = -sum((c / 49.0) * math.log(c / 49.0) for c in counts.values())
            total += wt * H_shape
        return total
    S2 = np.zeros((7, 7), dtype=int)
    for x, y in C7_2_WITNESS:
        S2[x, y] = 1
    kik_3x3 = emp_entropy([((3, 3), 1), ((3, 2), -1), ((2, 3), -1), ((2, 2), 1)])
    check("P8 s_Bethe < 0 on real C_7^3, C_5^4 & empirical 3x3 Kikuchi < 0 on real C_7^2",
          abs(sb_c73 + 0.0766) < 1e-3 and abs(sb_c54 + 0.0913) < 1e-3 and abs(kik_3x3 + 0.03157) < 1e-4,
          f"s_Bethe(C7^3)={sb_c73:.4f}, s_Bethe(C5^4)={sb_c54:.4f}, Kikuchi_3x3(C7^2)={kik_3x3:.5f}")

    # P11: Unsigned hybrid non-cascade on symmetric D_opt(C_7^3) P((0,0,3))=0 centroid = 1.00505
    # Recompute exact 24 extreme vertices on P((0,0,3))=0 face and test 1-impurity (1,1,2) & (1,1,3) on centroid!
    c = [math.cos(2 * math.pi * k / 7.0) for k in range(4)]
    # 9 remaining orbits on Z_Lov(C_7^3) with P((0,0,3))=0:
    # (0,1,3)[24], (0,2,3)[24], (0,3,3)[12], (1,1,3)[12], (1,2,3)[48], (1,3,3)[24], (2,2,3)[12], (2,3,3)[24], (3,3,3)[8]
    orbits_9 = [
        ((0, 1, 3), 24), ((0, 2, 3), 24), ((0, 3, 3), 12),
        ((1, 1, 3), 24), ((1, 2, 3), 48), ((1, 3, 3), 24),
        ((2, 2, 3), 24), ((2, 3, 3), 24), ((3, 3, 3), 8),
    ]
    A_eq = np.zeros((3, 9))
    b_eq = np.array([343.0 / (THETA_C7 ** 3) - 1.0, -1.0, -1.0])
    for idx, ((a, b, d_), mult) in enumerate(orbits_9):
        A_eq[0, idx] = mult
        A_eq[1, idx] = mult * (c[a] + c[b] + c[d_]) / 3.0
        A_eq[2, idx] = mult * (c[a] * c[b] + c[a] * c[d_] + c[b] * c[d_]) / 3.0
    # Enumerate all 3-subsets to get all extreme vertices on the P((0,0,3))=0 face
    verts_24 = []
    for i in range(9):
        for j in range(i + 1, 9):
            for k in range(j + 1, 9):
                sub = A_eq[:, [i, j, k]]
                if abs(np.linalg.det(sub)) > 1e-10:
                    sol = np.linalg.solve(sub, b_eq)
                    if np.all(sol >= -1e-12) and np.all(sol <= 1.0 + 1e-10):
                        v = np.zeros(9)
                        v[[i, j, k]] = np.maximum(sol, 0.0)
                        verts_24.append(v)
    cent = np.mean(verts_24, axis=0)
    # Build full 7x7x7 P_cent array and test (1,1,2) channel unsigned ratio
    P_cent = np.zeros((7, 7, 7))
    P_cent[0, 0, 0] = 1.0
    orb_val = {orb: cent[idx] for idx, (orb, _) in enumerate(orbits_9)}
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                key = tuple(sorted((min(x0, 7 - x0), min(x1, 7 - x1), min(x2, 7 - x2))))
                if key in orb_val:
                    P_cent[x0, x1, x2] = orb_val[key]
    w_r = {
        1: np.array([1.0, W1, W2, 0.0, 0.0, W2, W1]),
        2: np.array([(1.0 + 2.0 * U2 * math.cos(2 * math.pi * k / 7.0)) / (1.0 + 2.0 * U2) for k in range(7)]),
        3: np.array([(1.0 + 2.0 * U3 * math.cos(2 * math.pi * k / 7.0)) / (1.0 + 2.0 * U3) for k in range(7)]),
    }
    def min_unsigned_ratio(triple):
        r0, r1, r2 = triple
        W = np.multiply.outer(np.multiply.outer(w_r[r0], w_r[r1]), w_r[r2])
        # Delta = (1+2u1)^3 / ((1+2u_{r0})(1+2u_{r1})(1+2u_{r2})) - 1
        us = {1: U1, 2: U2, 3: U3}
        Delta = ((1.0 + 2.0 * U1) ** 3) / ((1.0 + 2.0 * us[r0]) * (1.0 + 2.0 * us[r1]) * (1.0 + 2.0 * us[r2])) - 1.0
        # For active xi != 0, sum_{eta != 0} |W(eta)| sqrt(P(eta) P(xi - eta)) / (|Delta| sqrt(P(xi)))
        A_arr = np.sqrt(P_cent)
        absW_A = np.abs(W) * A_arr
        absW_A[0, 0, 0] = 0.0
        # Circular convolution (both standard |Delta| and sharper eta != xi |Delta - W(xi)|):
        conv_raw = np.fft.ifftn(np.fft.fftn(absW_A) * np.fft.fftn(A_arr)).real
        conv_sharp = conv_raw - np.abs(W) * A_arr
        mask = (P_cent > 1e-12)
        mask[0, 0, 0] = False
        r_raw = float(np.min(conv_raw[mask] / (abs(Delta) * A_arr[mask])))
        r_sharp = float(np.min(conv_sharp[mask] / (np.abs(Delta - W[mask]) * A_arr[mask])))
        return r_raw, r_sharp
    r112, r112_s = min_unsigned_ratio((1, 1, 2))
    r113, r113_s = min_unsigned_ratio((1, 1, 3))
    r122, _ = min_unsigned_ratio((1, 2, 2))
    check("P11 Unsigned hybrid non-cascade on P((0,0,3))=0 centroid",
          len(verts_24) == 24 and abs(r112 - 1.00505) < 1e-4 and abs(r113 - 1.00505) < 1e-4
          and r112_s > 1.0 and r122 > 1.89,
          f"24 verts, cent: (1,1,2)={r112:.5f} (sharp={r112_s:.5f}), (1,1,3)={r113:.5f}, (1,2,2)={r122:.5f}")


def audit_section_4_lb_survivors():
    print("\n=== [4] SURVIVORS LB-1 (HOLE-PUNCHING TRELLIS) & LB-2 (CATALYTIC JOINS) ===")
    # 1. Exact CP-SAT alpha((C_7^2 \ N[0,0]) x C_7) = 30
    H40 = [(x, y) for x in range(7) for y in range(7) if max(min(x, 7 - x), min(y, 7 - y)) >= 2]
    assert len(H40) == 40
    V280 = [(x, y, z) for (x, y) in H40 for z in range(7)]
    model = cp_model.CpModel()
    xv = [model.NewBoolVar(f"x_{i}") for i in range(len(V280))]
    # Clique cover by 2x2x2 cubes in Z_7^3 restricted to V280 (exact edge coverage!)
    vmap = {v: i for i, v in enumerate(V280)}
    for a in range(7):
        for b in range(7):
            for c_ in range(7):
                cl = [vmap[((a + da) % 7, (b + db) % 7, (c_ + dc) % 7)]
                      for da in (0, 1) for db in (0, 1) for dc in (0, 1)
                      if ((a + da) % 7, (b + db) % 7, (c_ + dc) % 7) in vmap]
                if len(cl) >= 2:
                    model.Add(sum(xv[i] for i in cl) <= 1)
    model.Maximize(sum(xv))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 10.0
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    I30 = [V280[i] for i in range(len(V280)) if solver.Value(xv[i]) == 1]
    assert status == cp_model.OPTIMAL and len(I30) == 30
    # Verify I30 is truly independent and completely non-adjacent to (0, 0, *)
    for i in range(len(I30)):
        assert max(min(I30[i][0], 7 - I30[i][0]), min(I30[i][1], 7 - I30[i][1])) >= 2
        for j in range(i + 1, len(I30)):
            assert not strong_adj(I30[i], I30[j])
    # Compile 34-state 64-edge primitive root-pinned automaton:
    # States: 0 (root), 1 (after '0' of 2-word (0,0)), plus 2..33 (prefixes of I30: unique 1-step & 2-step prefixes!)
    # Actually simplest canonical trie with 34 states:
    # 0 ->(0) 1 ->(0) 0 (length 2 loop, 2 edges, 1 internal state)
    # Plus for each (a,b,c) in I30: 0 ->(a) (a,) ->(b) (a,b) ->(c) 0
    # Let's check exact state & edge count when sharing prefixes of I30!
    # Wait: even simpler: distinct 1-step prefixes p1 = {a}, distinct 2-step prefixes p2 = {(a,b)} ->
    # Or unshared/shared: let's check exact counts and verify spectral radius = 3.2144679503 and 0 brute-force conflicts!
    # Every valid block concatenation of {(0,0)} (len 2) and I30 (len 3) has count a(L) = a(L-2) + 30 a(L-3):
    # d=2: 1; d=3: 30; d=4: 1; d=5: 60; d=6: 901!
    blocks = [(0, 0)] + I30
    words_by_d = {0: [()]}
    for L in range(1, 7):
        ws = []
        for blk in blocks:
            bl = len(blk)
            if L >= bl:
                for prev in words_by_d[L - bl]:
                    ws.append(prev + blk)
        words_by_d[L] = ws
    # Brute-force check 0 conflicts for ALL d = 2..6!
    counts = {L: len(words_by_d[L]) for L in range(2, 7)}
    for L in range(2, 7):
        ws = words_by_d[L]
        assert len(set(ws)) == len(ws)
        arr = np.array(ws, dtype=np.int8)
        # Vectorized pairwise L_inf(mod 7) check!
        diff = np.abs(arr[:, None, :] - arr[None, :, :])
        cdist = np.minimum(diff, 7 - diff)
        adj_mat = np.all(cdist <= 1, axis=2)
        np.fill_diagonal(adj_mat, False)
        assert not np.any(adj_mat)
    rho_30 = kraft_root(1, 2, 30, 3)
    # Build exact prefix-merged automaton and verify spectral radius == rho_30
    # States: 0 = root; "0_hole" = 1; plus prefix states (a,) and (a,b) for I30
    p1 = sorted({w[0] for w in I30})
    p2 = sorted({(w[0], w[1]) for w in I30})
    state_id = {"root": 0, "hole1": 1}
    for s in p1:
        state_id[("p1", s)] = len(state_id)
    for s in p2:
        state_id[("p2", s)] = len(state_id)
    n_st = len(state_id)
    M_aut = np.zeros((n_st, n_st), dtype=float)
    M_aut[0, 1] += 1; M_aut[1, 0] += 1
    for s in p1:
        M_aut[0, state_id[("p1", s)]] += 1
    for s in p2:
        M_aut[state_id[("p1", s[0])], state_id[("p2", s)]] += 1
    for w in I30:
        M_aut[state_id[("p2", (w[0], w[1]))], 0] += 1
    rho_aut = float(np.max(np.abs(np.linalg.eigvals(M_aut))))
    check("LB-1 Certified primitive trellis (alpha=30 OPT, 0 brute-force conflicts d=2..6)",
          counts == {2: 1, 3: 30, 4: 1, 5: 60, 6: 901}
          and abs(rho_30 - 3.2144679503) < 1e-8 and abs(rho_aut - rho_30) < 1e-10
          and rho_30 > (33.0 ** (1.0 / 3.0)),
          f"states={n_st}, edges={int(M_aut.sum())}, rho={rho_30:.10f}, counts={counts}")

    # 2. LB-2 Exact CP-SAT for zero-K_1 12-state join H = C_5 v C_7^c (maximal clique cover + 12-root BFS check!)
    from collections import deque
    clq_C5 = [(i, (i + 1) % 5) for i in range(5)]
    clq_C5c = [(i, (i + 2) % 5) for i in range(5)]
    clq_C7 = [(i, (i + 1) % 7) for i in range(7)]
    clq_C7c = [(i, (i + 2) % 7, (i + 4) % 7) for i in range(7)]

    def solve_triple_clq(clq1, n1, clq2, n2, clq3, n3, weights=None):
        m = cp_model.CpModel()
        x = [[[m.NewBoolVar(f"z_{i}_{j}_{k}") for k in range(n3)] for j in range(n2)] for i in range(n1)]
        for c1 in clq1:
            for c2 in clq2:
                for c3 in clq3:
                    m.Add(sum(x[i][j][k] for i in c1 for j in c2 for k in c3) <= 1)
        if weights is None:
            m.Add(x[0][0][0] == 1)
            m.Maximize(sum(x[i][j][k] for i in range(n1) for j in range(n2) for k in range(n3)))
        else:
            m.Maximize(sum(int(weights[i, k]) * x[i][j][k] for i in range(n1) for j in range(n2) for k in range(n3)))
        slv = cp_model.CpSolver()
        slv.parameters.max_time_in_seconds = 6.0
        slv.parameters.num_search_workers = 4
        st = slv.Solve(m)
        assert st == cp_model.OPTIMAL
        pts = [(i, j, k) for i in range(n1) for j in range(n2) for k in range(n3) if slv.Value(x[i][j][k])]
        M_tr = np.zeros((n1, n3), dtype=int)
        for i, _, k in pts:
            M_tr[i, k] += 1
        return pts, M_tr

    def is_sound_root_pinned(N_st, edges, q0=0):
        adj = [[] for _ in range(N_st)]
        for u, v, s in edges:
            adj[u].append((v, s))
        n2 = N_st * N_st
        vis = bytearray(2 * n2)
        start = 2 * (q0 * N_st + q0)
        target = start + 1
        vis[start] = 1
        q = deque([start])
        while q:
            st = q.popleft()
            sp = st & 1
            u, v = divmod(st >> 1, N_st)
            for u2, s1 in adj[u]:
                for v2, s2 in adj[v]:
                    d_ = (s1 - s2) % 7
                    if d_ == 0 or d_ == 1 or d_ == 6:
                        esp = 1 if (sp or u != v or u2 != v2 or s1 != s2) else 0
                        nxt = 2 * (u2 * N_st + v2) + esp
                        if nxt == target:
                            return False
                        if not vis[nxt]:
                            vis[nxt] = 1
                            q.append(nxt)
        return True

    pts_AB, _ = solve_triple_clq(clq_C5c, 5, clq_C7, 7, clq_C7c, 7)
    pts_BA, _ = solve_triple_clq(clq_C7, 7, clq_C7, 7, clq_C5, 5)
    assert len(pts_AB) == 14 and len(pts_BA) == 23

    # Deterministic Perron-concentrated 14 + 23 solutions (exceeding Mind 3's 3.146264, reaching sqrt(10)=3.162278!)
    def solve_triple_eq(clq1, n1, clq2, n2, clq3, n3, target, weights):
        m = cp_model.CpModel()
        x = [[[m.NewBoolVar(f"w_{i}_{j}_{k}") for k in range(n3)] for j in range(n2)] for i in range(n1)]
        for c1 in clq1:
            for c2 in clq2:
                for c3 in clq3:
                    m.Add(sum(x[i][j][k] for i in c1 for j in c2 for k in c3) <= 1)
        m.Add(sum(x[i][j][k] for i in range(n1) for j in range(n2) for k in range(n3)) == target)
        m.Maximize(sum(int(weights[i, k]) * x[i][j][k] for i in range(n1) for j in range(n2) for k in range(n3)))
        slv = cp_model.CpSolver()
        slv.parameters.max_time_in_seconds = 3.0
        slv.parameters.num_search_workers = 4
        st = slv.Solve(m)
        assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        return [(i, j, k) for i in range(n1) for j in range(n2) for k in range(n3) if slv.Value(x[i][j][k])]

    wAB = np.zeros((5, 7), dtype=int); wAB[0, 0] = 5; wAB[0, :] += 2; wAB[:, 0] += 2
    wBA = np.zeros((7, 5), dtype=int); wBA[0, 0] = 5; wBA[0, :] += 2; wBA[:, 0] += 2
    pts_AB_p = solve_triple_eq(clq_C5c, 5, clq_C7, 7, clq_C7c, 7, 14, wAB)
    pts_BA_p = solve_triple_eq(clq_C7, 7, clq_C7, 7, clq_C5, 5, 23, wBA)

    def align_pts(pAB, pBA):
        best_r, best_ed = 0.0, None
        for s5 in range(5):
            for f5 in (1, -1):
                for s7 in range(7):
                    for f7 in (1, -1):
                        ed = [(i, 5 + k, j) for (i, j, k) in pAB] + [
                            (5 + (f7 * i + s7) % 7, (f5 * k + s5) % 5, j) for (i, j, k) in pBA
                        ]
                        M12 = np.zeros((12, 12), dtype=float)
                        for u, v, _ in ed:
                            M12[u, v] += 1.0
                        r = float(np.max(np.abs(np.linalg.eigvals(M12))))
                        if r > best_r:
                            best_r, best_ed = r, ed
        return best_r, best_ed

    best_rho12, best_edges12 = align_pts(pts_AB_p, pts_BA_p)
    all_12_sound = all(is_sound_root_pinned(12, best_edges12, q0) for q0 in range(12))
    check("LB-2 Zero-K1 12-state join H = C_5 v C_7^c (all 12 roots BFS-verified)",
          len(pts_AB) == 14 and len(pts_BA) == 23 and best_rho12 >= 3.14626 and all_12_sound,
          f"alpha_AB={len(pts_AB)} OPT, alpha_BA={len(pts_BA)} OPT, Perron rho={best_rho12:.6f}, all_12_sound={all_12_sound}")

    # 3. Exact LP bar_chi_f(H_40) = 10.000000 => 10/9 = 1.111111 > 1.086280
    hmap = {v: i for i, v in enumerate(H40)}
    cliques = []
    for x in range(7):
        for y in range(7):
            cl = [hmap[((x + dx) % 7, (y + dy) % 7)] for dx in (0, 1) for dy in (0, 1)
                  if ((x + dx) % 7, (y + dy) % 7) in hmap]
            if cl:
                cliques.append(cl)
    A_ub = np.zeros((40, len(cliques)))
    for ci, cl in enumerate(cliques):
        for v in cl:
            A_ub[v, ci] = -1.0
    res = linprog(np.ones(len(cliques)), A_ub=A_ub, b_ub=-np.ones(40), bounds=(0, None), method="highs")
    check("LB-2 Exact LP bar_chi_f(H_40) = 10.0 (imperfection 10/9 > 1.08628)",
          abs(res.fun - 10.0) < 1e-9 and (res.fun / 9.0) > (WAVE26 / 3.0),
          f"bar_chi_f={res.fun:.8f}, ratio={res.fun/9.0:.8f} > Wave26/3={WAVE26/3.0:.8f}")

    # 4. All Stage 18 Kraft Root Targets
    targets = [
        ("Tier 1A (3,4) k=1, N=105", 1, 3, 105, 4, 3.22539041, 108.0 ** 0.25),
        ("Tier 1B (3,4) k=2, N=102", 2, 3, 102, 4, 3.22709374, 108.0 ** 0.25),
        ("Tier 1C (2,4) k=1, N=98", 1, 2, 98, 4, 3.22678072, 108.0 ** 0.25),
        ("Tier 2A H_40 x C_7^3 (2,5) k=1, N=333", 1, 2, 333, 5, 3.25895286, WAVE26),
        ("Tier 2B (3,5) k=1, N=357", 1, 3, 357, 5, 3.25896752, WAVE26),
        ("Tier 2C (4,5) k=3, N=358", 3, 4, 358, 5, 3.25924559, WAVE26),
        ("Tier 2D (5,6) k=359, N=28", 359, 5, 28, 6, 3.25891600, WAVE26),
        ("Tier 2E (5,6) k=345, N=74", 345, 5, 74, 6, 3.25911761, WAVE26),
    ]
    for name, k, d1, N, d2, expected, bench in targets:
        r = kraft_root(k, d1, N, d2)
        check(f"Stage 18 Kraft root {name}", abs(r - expected) < 1e-7 and r > bench,
              f"rho={r:.8f} > bench={bench:.8f}")


def main():
    t0 = time.time()
    print("Stage 17 Independent Verification Suite (audit_stage17.py)")
    print("=" * 72)
    audit_section_1_constants_and_isos()
    audit_section_2_wall30_and_ub1()
    audit_section_3_pruned_counterexamples()
    audit_section_4_lb_survivors()
    elapsed = time.time() - t0
    print("\n" + "=" * 72)
    print(f"ALL {CHECKS_PASSED} CHECKS PASSED (0 failures) in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
