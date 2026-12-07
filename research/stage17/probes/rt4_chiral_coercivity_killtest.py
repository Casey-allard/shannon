"""Round 4 Red-Team Kill-Test 1 (UB Grand Convergence: F1 x R3-A x WC2):
1. TENSOR-PRODUCT KILL-TEST OF Open Lemma F1.4 / R3-A (CRITICAL!):
   For f = h^{\otimes k} on C_7^{d0 * k}:
   E2_torus(h^{\otimes k}) / (2^d M) = (A^k - 2 B^k + C^k) / (2^{d0} M0)^k
   E3_lov(h^{\otimes k})   / (2^d M) = (P^k - 2 Q^k + R^k) / (2^{d0} M0)^k
   Test whether ANY 1D, 2D, or 3D function h (with sum h = M0, ||h||_2^2 = M0, and
   either Delta_Lov = 0 OR Delta_Lov <= (1+eta)^d0 - 1) can make BOTH max(A,C) < 2^d0 M0
   AND max(P,R) < 2^d0 M0 (which would cause E_CG(h^{\otimes k})/(2^d M) -> 0 EXPONENTIALLY!!).
2. UNCONSTRAINED FULL-7^d SCALING OF E2_torus(f)/(2^d M) at FIXED EXPONENTIAL RATE
   M = (theta * exp(-eta))^d for eta = 0.005, 0.010, 0.015 across d = 2, 3, 4!
3. LEVEL-1 FEASIBLE D_opt(C_7^3) TEST OF MIND 4'S HYBRID (d-1, 0, 1) CHANNEL:
   Does Mind 4's hybrid (d-1,0,1) unsigned ratio < 1 ONLY kill sigma_flat(Z_3) (which had wrong n3=1 mass),
   or does it ALSO kill exact Level-1 feasible P_avg in D_opt(C_7^3)?!
4. INDEPENDENT VERIFICATION of Thm F1.2 (K7 rank restoration), Thm R3.1 (D_{-m} D_{+m} = t_r^d T^1 L^(r)),
   and Thm R3.3 (phase-free alpha(C_7^2) <= 10).
"""
import math
import time
import numpy as np
from scipy.optimize import minimize, linprog

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T_VALS = [2.0 * math.cos((2 * r - 1) * math.pi / 7.0) for r in (1, 2, 3)]
U_VALS = [1.0 / t for t in T_VALS]


def verify_thm_f12_and_r31():
    print("=== 1. INDEPENDENT VERIFICATION OF THM F1.2 (GALOIS RANK RESTORATION) & THM R3.1 (FACTORIZATION) ===")
    v = np.array([-1, 0, 1], dtype=float)
    Ks = {}
    for r in [1, 3, 5, 7]:
        Ks[r] = np.cos(np.pi * r * (v[:, None] - v[None, :]) / 7.0)
    combo = (2.0 / 7.0) * (Ks[1] + Ks[3] + Ks[5] + 0.5 * Ks[7])
    err_I3 = float(np.max(np.abs(combo - np.eye(3))))
    print(f"  ||(2/7)(K7^(1) + K7^(3) + K7^(5) + 0.5 K7^(7)) - I_3||_inf = {err_I3:.3e}")
    for idx, r in enumerate([1, 3, 5]):
        nv = np.array([U_VALS[idx], -1.0, U_VALS[idx]])
        err_ker = float(np.linalg.norm(Ks[r] @ nv))
        rk = int(np.linalg.matrix_rank(Ks[r], tol=1e-10))
        print(f"  K7^({r}): rank={rk}, ||K7^({r}) * (u_{idx+1}, -1, u_{idx+1})^T|| = {err_ker:.3e}")
    # Verify D_{-m pi/7} D_{+m pi/7} = t_r T^1 L^(r) in 1D (hence all d by tensor product)
    freqs = np.arange(7)
    for idx, m in enumerate([1, 3, 5]):
        th = m * math.pi / 7.0
        dm = 1.0 + np.exp(1j * (-th + 2.0 * np.pi * freqs / 7.0))
        dp = 1.0 + np.exp(1j * (+th + 2.0 * np.pi * freqs / 7.0))
        lhs = dm * dp
        rhs = T_VALS[idx] * np.exp(2j * np.pi * freqs / 7.0) * (1.0 + 2.0 * U_VALS[idx] * np.cos(2.0 * np.pi * freqs / 7.0))
        print(f"  Thm R3.1 (m={m}, r={idx+1}): max Fourier err |D_- D_+ - t_r T^1 L^(r)| = {np.max(np.abs(lhs - rhs)):.3e}")


def compute_e2_e3_abc_pqr(h):
    """For h on Z_7^d, compute exact tensor-product scalars (A, B, C) for E2_torus and (P, Q, R) for E3_lov (1-gauge symmetric)."""
    d = h.ndim
    N = h.size
    # E2_torus = ||B_d(h^2 - h)||^2 + sum_{v != 0} ||B_{perp v}(h * T_v h)||^2
    # Note: A = int_T^d || |D_phi h|^2 ||_2^2 = ||B_d(h^2)||_2^2 + sum_{v != 0} ||B_{perp v}(h * T_v h)||_2^2
    #       B = <B_d(h^2), B_d(h)>
    #       C = ||B_d(h)||_2^2
    # Compute in Fourier space cleanly!
    freqs = np.arange(7)
    b1_hat = 1.0 + np.exp(2j * np.pi * freqs / 7.0)  # B_1 f(x) = f(x) + f(x+1)
    # Wait: match D_phi f(x) = sum_{a in {0,1}^d} e^{i phi.a} f(x+a) -> B_1 = I + T_1 -> hat = 1 + e^{2pi i xi/7}
    b1_sq = np.abs(b1_hat) ** 2  # 4 cos^2(pi xi / 7)
    Bd_sq = np.array(1.0)
    for _ in range(d):
        Bd_sq = np.multiply.outer(Bd_sq, b1_sq)

    hhat = np.fft.fftn(h)
    h2hat = np.fft.fftn(h * h)
    C = float(np.sum(Bd_sq * (np.abs(hhat) ** 2)) / N)
    B = float(np.sum(Bd_sq * np.real(np.conj(h2hat) * hhat)) / N)
    termI_A = float(np.sum(Bd_sq * (np.abs(h2hat) ** 2)) / N)
    termII = 0.0
    for v in np.ndindex((3,) * d):
        vv = tuple(c - 1 for c in v)
        if all(c == 0 for c in vv):
            continue
        hv = h
        for ax, s in enumerate(vv):
            if s != 0:
                hv = np.roll(hv, -s, axis=ax)
        prod_hat = np.fft.fftn(h * hv)
        b_perp_sq = np.array(1.0)
        for ax, s in enumerate(vv):
            b_perp_sq = np.multiply.outer(b_perp_sq, b1_sq if s == 0 else np.ones(7))
        termII += float(np.sum(b_perp_sq * (np.abs(prod_hat) ** 2)) / N)
    A = termI_A + termII
    E2 = A - 2.0 * B + C

    # E3_lov (average over 2^d gauges of ||u_sigma^3 - v_sigma||^2):
    # For a single gauge sigma = (+1,...,+1): P = ||u^3||^2, Q = Re<u^3, v>, R = ||v||^2
    # Note for symmetric tensor h^{\otimes k}, averaging over 2^d gauges gives (P_avg)^k - 2(Q_avg)^k + (R_avg)^k!
    sigmas = [tuple(1 if s == 0 else -1 for s in sg) for sg in np.ndindex((2,) * d)]
    P_sum, Q_sum, R_sum = 0.0, 0.0, 0.0
    for sg in sigmas:
        m1, m3 = np.array(1.0 + 0j), np.array(1.0 + 0j)
        for j in range(d):
            th = sg[j] * math.pi / 7.0
            m1 = np.multiply.outer(m1, 1.0 + np.exp(1j * (th + 2.0 * np.pi * freqs / 7.0)))
            m3 = np.multiply.outer(m3, 1.0 + np.exp(1j * (3.0 * th + 2.0 * np.pi * freqs / 7.0)))
        u1 = np.fft.ifftn(hhat * m1)
        u3 = np.fft.ifftn(hhat * m3)
        P_sum += float(np.sum(np.abs(u1) ** 6))
        Q_sum += float(np.sum(np.real(np.conj(u1 ** 3) * u3)))
        R_sum += float(np.sum(np.abs(u3) ** 2))
    ns = len(sigmas)
    P, Q, R = P_sum / ns, Q_sum / ns, R_sum / ns
    E3 = P - 2.0 * Q + R
    return (A, B, C, E2), (P, Q, R, E3)


def test_tensor_product_killswitch():
    print("\n=== 2. TENSOR-PRODUCT KILL-TEST OF Open Lemma F1.4 / R3-A (f = h^{tensor k}) ===")
    # Test 1: 1D pure Z_Lov cosine wave h_1 with sum h_1 = theta, ||h_1||_2^2 = theta!
    M1 = THETA_C7
    # h_1(x) = M1/7 + c * cos(6pi x / 7): sum h_1^2 = M1^2/7 + (7/2) c^2 = M1 => c = sqrt((2/7)*(M1 - M1^2/7))
    c_amp = math.sqrt((2.0 / 7.0) * (M1 - M1 * M1 / 7.0))
    for phi_deg in [0.0, 15.0, 30.0, 45.0, 90.0]:
        x = np.arange(7)
        h1 = M1 / 7.0 + c_amp * np.cos(6.0 * np.pi * x / 7.0 + math.radians(phi_deg))
        (A, B, C, E2), (P, Q, R, E3) = compute_e2_e3_abc_pqr(h1)
        s = 2.0 * M1
        print(f"  1D Z_Lov cos (phi={phi_deg:4.1f}deg): A/2M={A/s:.5f}, B/2M={B/s:.5f}, C/2M={C/s:.5f} (E2/2M={E2/s:.5f}) | "
              f"P/2M={P/s:.5f}, Q/2M={Q/s:.5f}, R/2M={R/s:.5f} (E3/2M={E3/s:.5f})")

    # Test 2: CAN ANY 1D or 2D function h (with sum h = M0, ||h||_2^2 = M0, UNCONSTRAINED OR Z_Lov!)
    # achieve BOTH max(A, C) < 2^d0 * M0 AND max(P, R) < 2^d0 * M0?!
    # Minimize max(A, C) / (2^d0 M0) and max(A, C, P, R) / (2^d0 M0) over ALL real h on C_7^1 and C_7^2
    # with sum h = M0 = (theta * exp(-eta))^d0 and ||h||_2^2 = M0!
    rng = np.random.default_rng(2026)
    for d in [1, 2]:
        N = 7 ** d
        shape = (7,) * d
        for eta in [0.0, 0.005, 0.010, 0.015]:
            M0 = (THETA_C7 * math.exp(-eta)) ** d
            s = (2 ** d) * M0
            # Parameterize h on exact sphere {sum h = M0, ||h||_2^2 = M0}:
            # h = M0/N + sqrt(M0 - M0^2/N) * (z - mean(z)) / ||z - mean(z)||_2!
            rad = math.sqrt(M0 - (M0 * M0) / N)

            def unpack(z_flat):
                z = z_flat.reshape(shape)
                z = z - np.mean(z)
                nrm = np.linalg.norm(z)
                if nrm < 1e-12:
                    return np.full(shape, M0 / N)
                return (M0 / N) + (rad / nrm) * z

            # Objective 1: minimize max(A, C) / s (can E2_torus(h^{\otimes k})/(2^d M) decay to 0?!)
            def obj_e2_rate(z_flat):
                h = unpack(z_flat)
                (A, B, C, E2), _ = compute_e2_e3_abc_pqr(h)
                return max(A, C) / s

            # Objective 2: minimize max(A, C, P, R) / s (can BOTH E2_torus and E3_lov decay to 0?!)
            def obj_both_rate(z_flat):
                h = unpack(z_flat)
                (A, B, C, E2), (P, Q, R, E3) = compute_e2_e3_abc_pqr(h)
                return max(A, C, P, R) / s

            best_e2 = 999.0
            best_both = 999.0
            best_h_both = None
            for _ in range(4 if d == 2 else 8):
                x0 = rng.normal(0, 1, N)
                r1 = minimize(obj_e2_rate, x0, method='Nelder-Mead' if d == 1 else 'Powell', options={'maxiter': 800})
                if r1.fun < best_e2:
                    best_e2 = float(r1.fun)
                r2 = minimize(obj_both_rate, x0, method='Nelder-Mead' if d == 1 else 'Powell', options={'maxiter': 800})
                if r2.fun < best_both:
                    best_both = float(r2.fun)
                    best_h_both = unpack(r2.x)
            (A, B, C, E2), (P, Q, R, E3) = compute_e2_e3_abc_pqr(best_h_both)
            # Also check Level-1 non-adjacency violation of best_h_both!
            # Compute sum h(x) h(x+e) for e in {-1,0,1}^d \ {0}
            adj_sum = 0.0
            for e in np.ndindex((3,) * d):
                ev = tuple(c - 1 for c in e)
                if all(c == 0 for c in ev):
                    continue
                he = best_h_both
                for ax, sh in enumerate(ev):
                    if sh != 0:
                        he = np.roll(he, -sh, axis=ax)
                adj_sum += float(np.sum(best_h_both * he))
            print(f"  d={d}, eta={eta:.3f} (M={M0:.4f}): min max(A,C)/2^dM = {best_e2:.5f} | "
                  f"min max(A,C,P,R)/2^dM = {best_both:.5f} {'<-- TENSOR DECAYS TO 0!!' if best_both < 0.999 else '(>=1!)'} "
                  f"[A={A/s:.4f}, C={C/s:.4f}, P={P/s:.4f}, R={R/s:.4f}, adj_sum={adj_sum:+.3f}, f_min={best_h_both.min():.3f}]")


def test_level1_dopt_hybrid_channel():
    print("\n=== 3. LEVEL-1 FEASIBLE D_opt(C_7^3) TEST OF MIND 4'S HYBRID (d-1, 0, 1) CHANNEL ===")
    # Construct exact Level-1 quadratic feasible interior point P_avg in D_opt(C_7^3)
    # (satisfying sum P = 7^3/theta^3 - 1, P(xi) = 0 on S0, and ALL 13 non-zero shift autocorrelations = 0!)
    d = 3
    shape = (7, 7, 7)
    N = 343
    M = THETA_C7 ** 3
    # Symmetry-reduced or full symmetric P(xi) = P(-xi) >= 0 on Z_3
    t1 = T_VALS[0]
    w1_lov = np.array([1.0, t1 - 1.0, 1.0 / (t1 + 1.0), 0.0, 0.0, 1.0 / (t1 + 1.0), t1 - 1.0])
    W_lov = np.multiply.outer(np.multiply.outer(w1_lov, w1_lov), w1_lov)
    # Enumerate conjugate pairs in Z_3 = {W_lov == 0}
    pairs = []
    seen = set()
    for idx in np.ndindex(shape):
        if W_lov[idx] > 1e-12 or idx in seen:
            continue
        neg = tuple((-c) % 7 for c in idx)
        seen.add(idx)
        seen.add(neg)
        pairs.append((idx, neg))
    K = len(pairs)  # 109 pairs
    # Shift constraints: for each unique nonzero shift e in {-1,0,1}^3 \ {0} (13 pairs),
    # 1 + sum_{(xi,-xi)} 2 cos(2pi e.xi / 7) P(xi) = 0 (since f_ac(e) = (M^2/7^d) * (1 + sum_{xi!=0} P(xi) cos(2pi e.xi/7)) = 0!)
    # Plus Parseval (e = 0): 1 + sum 2 P(xi) = 7^3 / M!
    shifts = []
    seen_s = set()
    for e in np.ndindex((3, 3, 3)):
        ev = tuple(c - 1 for c in e)
        neg = tuple(-c for c in ev)
        if ev not in seen_s and neg not in seen_s:
            seen_s.add(ev)
            shifts.append(ev)
    A_eq = np.zeros((len(shifts), K))
    b_eq = np.zeros(len(shifts))
    for si, ev in enumerate(shifts):
        for pi, (xi, neg) in enumerate(pairs):
            mult = 1.0 if xi == neg else 2.0
            A_eq[si, pi] = mult * math.cos(2.0 * math.pi * sum(ev[j] * xi[j] for j in range(3)) / 7.0)
        b_eq[si] = (N / M - 1.0) if all(c == 0 for c in ev) else -1.0

    # Find an interior point P_avg by averaging 6 random LP vertex solutions!
    rng = np.random.default_rng(7)
    sols = []
    for _ in range(10):
        c_obj = rng.normal(0, 1, size=K)
        res = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method='highs')
        if res.success:
            sols.append(res.x)
    p_avg_vec = np.mean(sols, axis=0)
    P_avg = np.zeros(shape)
    for pi, (xi, neg) in enumerate(pairs):
        P_avg[xi] = p_avg_vec[pi]
        P_avg[neg] = p_avg_vec[pi]
    P_avg[0, 0, 0] = 1.0
    # Verify Level-1 error
    ac = np.fft.ifftn(P_avg).real * (M * M)
    max_q_err = max(abs(ac[tuple(c % 7 for c in ev)] - (M if all(c == 0 for c in ev) else 0.0)) for ev in shifts)
    print(f"  Built Level-1 feasible P_avg in D_opt(C_7^3): {int(np.sum(P_avg > 1e-9)) - 1}/218 active Z_3 modes, max Level-1 quad err = {max_q_err:.3e}")

    # Now evaluate Mind 4's hybrid (1, 1, 3) channel unsigned ratio on P_avg!
    # Channel (1, 1, 3): w^(1,1,3)(eta) = w1^(1)(eta0) * w1^(1)(eta1) * w1^(3)(eta2)
    # where w1^(r)(k) = (1 + 2 u_r cos(2pi k / 7)) / (1 + 2 u_r)
    w_r = []
    for ur in U_VALS:
        v = np.array([1.0 + 2.0 * ur * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
        w_r.append(v / (1.0 + 2.0 * ur))
    W_113 = np.multiply.outer(np.multiply.outer(w_r[0], w_r[0]), w_r[2])
    Delta_113 = (7.0 ** 3) / (((1.0 + 2.0 * U_VALS[0]) ** 2) * (1.0 + 2.0 * U_VALS[2]) * M) - 1.0
    print(f"  Hybrid channel (1,1,3): Delta = {Delta_113:.6f}")
    a_abs = np.sqrt(P_avg)
    b_abs = np.abs(W_113) * a_abs
    b_abs[0, 0, 0] = 0.0
    # Convolution (|b| * |a|)(xi) via FFT:
    conv_ub = np.fft.ifftn(np.fft.fftn(b_abs) * np.fft.fftn(a_abs)).real
    lhs = abs(Delta_113) * a_abs
    # Check min ratio over active modes (and at xi = 0!)
    active = (a_abs > 1e-6)
    ratios = conv_ub[active] / lhs[active]
    print(f"  Mind 4 hybrid (1,1,3) on exact Level-1 P_avg in D_opt(C_7^3):")
    print(f"    at xi=0: conv_ub={conv_ub[0,0,0]:.5f} vs |Delta|={abs(Delta_113):.5f} (ratio = {conv_ub[0,0,0]/abs(Delta_113):.5f})")
    print(f"    min pointwise ratio over all {int(np.sum(active))} active modes: {float(np.min(ratios)):.5f} {'<-- KILLED PHASE-FREE!' if np.min(ratios) < 1.0 else '(SURVIVES unsigned!)'}")
    # Also test ALL 27 mixed channels r in {1,2,3}^3 on P_avg!
    best_ch = (999.0, None)
    for r0 in range(3):
        for r1 in range(3):
            for r2 in range(3):
                if (r0, r1, r2) == (0, 0, 0):
                    continue
                Wr = np.multiply.outer(np.multiply.outer(w_r[r0], w_r[r1]), w_r[r2])
                Dr = (7.0 ** 3) / ((1.0 + 2.0 * U_VALS[r0]) * (1.0 + 2.0 * U_VALS[r1]) * (1.0 + 2.0 * U_VALS[r2]) * M) - 1.0
                br = np.abs(Wr) * a_abs
                br[0, 0, 0] = 0.0
                cub = np.fft.ifftn(np.fft.fftn(br) * np.fft.fftn(a_abs)).real
                mr = float(np.min(cub[active] / (abs(Dr) * a_abs[active])))
                if mr < best_ch[0]:
                    best_ch = (mr, (r0 + 1, r1 + 1, r2 + 1))
    print(f"    min pointwise ratio across ALL 27 mixed Galois channels on P_avg: {best_ch[0]:.5f} at channel {best_ch[1]}")


if __name__ == "__main__":
    verify_thm_f12_and_r31()
    test_tensor_product_killswitch()
    test_level1_dopt_hybrid_channel()
    print(f"\nDone in {time.time()-t0:.2f}s")
