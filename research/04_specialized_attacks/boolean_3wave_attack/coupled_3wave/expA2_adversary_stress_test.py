#!/usr/bin/env python3
"""
Experiment A2: Adversary Stress Tests for Coupled Boolean (sigma, S = B_d sigma) 3-Wave System.

Tests:
  1. Flat density sigma_flat = theta^d / 7^d (d = 2..7)
  2. Dense Galois hyperplanes H_d = c^perp (d = 3, 4, 5)
  3. Stage 15's S_3^{otimes (d/3)} (d = 3, 6)
  4. Continuous Band-Limited Phase-Retrieval Adversary Tests (d = 2, 3, 4 via multi-start L-BFGS-B):
     - Test 2A: Zero pass-band + L^2 norms + coupled 3-wave vanishing ONLY (no pointwise sigma >= 0)
     - Test 2B-(i): Adding pointwise sigma >= 0 and 0 <= B_d sigma <= 1 (calibrated on C_5^2 < 1e-12)
     - Test 2B-(ii): Free pass-band minimum achievable R_d/q(0) and eta_eff(d) across d = 2 -> 3 -> 4
"""
import json
import math
import time
import numpy as np
from scipy.optimize import minimize


def build_grid(n, d):
    ks = np.arange(n)
    omega = np.exp(-2j * np.pi * ks / n)
    b1 = 1.0 + omega
    q1 = 1.0 + np.cos(2.0 * np.pi * ks / n) / np.cos(np.pi / n)
    high_set = (n // 2, (n + 1) // 2)
    for h in high_set:
        q1[h] = 0.0
    is_high1 = np.zeros(n, dtype=np.int8)
    for h in high_set:
        is_high1[h] = 1

    B_hat = np.ones((n,) * d, dtype=np.complex128)
    q = np.ones((n,) * d, dtype=np.float64)
    n_high = np.zeros((n,) * d, dtype=np.int8)
    for ax in range(d):
        shape = [1] * d
        shape[ax] = n
        B_hat *= b1.reshape(shape)
        q *= q1.reshape(shape)
        n_high += is_high1.reshape(shape)

    B_mask = (n_high == 0)
    B_star_mask = B_mask.copy()
    B_star_mask[(0,) * d] = False
    T_mask = ~B_mask
    theta_1d = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    return B_hat, q, n_high, B_mask, B_star_mask, T_mask, theta_1d ** d


def box_convolve_real(sigma):
    S = sigma.copy()
    for ax in range(S.ndim):
        S = S + np.roll(S, 1, axis=ax)
    return S


def box_adjoint_real(g_S):
    # Adjoint of roll(+1) is roll(-1)
    g = g_S.copy()
    for ax in range(g.ndim):
        g = g + np.roll(g, -1, axis=ax)
    return g


def evaluate_field_diagnostics(sigma, n, d, B_hat, q, B_star_mask, T_mask):
    N = n ** d
    S = box_convolve_real(sigma)
    M = float(np.sum(sigma))
    SM = float(np.sum(S))
    q0 = float(q[(0,) * d])

    sig_hat = np.fft.fftn(sigma)
    S_hat = np.fft.fftn(S)

    sig_norm2 = float(np.sum(sigma * sigma))
    S_norm2 = float(np.sum(S * S))

    # 3-wave terms on B*
    sig_T = np.fft.ifftn(np.where(T_mask, sig_hat, 0.0))
    S_T = np.fft.ifftn(np.where(T_mask, S_hat, 0.0))
    W_sig = np.fft.fftn(sig_T * sig_T)[B_star_mask]
    W_S = np.fft.fftn(S_T * S_T)[B_star_mask]

    fft_S2 = np.fft.fftn(S * S)
    fft_sig2 = np.fft.fftn(sigma * sigma)
    hc_real_viol = float(np.max(np.abs(fft_S2 - B_hat * fft_sig2)) / N)
    hc_k3_viol = float(np.max(np.abs(fft_S2 / B_hat - fft_sig2)))

    R_d_over_q0 = float(np.sum(q[B_star_mask] * (np.abs(sig_hat[B_star_mask]) ** 2)) / (M * M * q0)) if abs(M) > 1e-12 else 0.0

    return {
        "M": M,
        "sum_S": SM,
        "min_sigma": float(np.min(sigma)),
        "max_sigma": float(np.max(sigma)),
        "neg_mass_sigma": float(np.sum(np.maximum(0.0, -sigma))),
        "min_S": float(np.min(S)),
        "max_S": float(np.max(S)),
        "sigma_L2_sq": sig_norm2,
        "sigma_L2_rel_err": abs(sig_norm2 - M) / abs(M) if abs(M) > 1e-12 else 0.0,
        "S_L2_sq": S_norm2,
        "S_L2_rel_err": abs(S_norm2 - (2 ** d) * M) / abs((2 ** d) * M) if abs(M) > 1e-12 else 0.0,
        "sigma_bool_L2_err": float(np.linalg.norm(sigma * sigma - sigma)),
        "S_bool_L2_err": float(np.linalg.norm(S * S - S)),
        "R_d_over_q0": R_d_over_q0,
        "W3_sigma_L2": float(np.linalg.norm(W_sig)),
        "W3_S_L2": float(np.linalg.norm(W_S)),
        "hc_3wave_real_viol": hc_real_viol,
        "hc_3wave_k3_viol": hc_k3_viol,
    }


def test_adversary_1_flat():
    print("=== Adversary 1: Flat Density sigma_flat = theta^d / 7^d ===")
    out = []
    for d in range(2, 8):
        n = 7
        N = n ** d
        B_hat, q, n_high, B_mask, B_star_mask, T_mask, theta_d = build_grid(n, d)
        sigma = np.full((n,) * d, theta_d / N, dtype=np.float64)
        diag = evaluate_field_diagnostics(sigma, n, d, B_hat, q, B_star_mask, T_mask)
        diag["d"] = d
        diag["N"] = N
        print(
            f"  d={d}: M={diag['M']:.4f} | sig_L2_err={diag['sigma_L2_rel_err']:.5f} "
            f"S_L2_err={diag['S_L2_rel_err']:.5f} | hc_real={diag['hc_3wave_real_viol']:.4f}"
        )
        out.append(diag)
    return out


def test_adversary_2_galois():
    print("\n=== Adversary 2: Dense Galois Hyperplanes H_d = c^perp ===")
    cases = [
        ("H_3 = (1,2,3)^perp", (1, 2, 3)),
        ("H_4 = (1,2,3,1)^perp", (1, 2, 3, 1)),
        ("H_5 = (1,2,3,1,2)^perp", (1, 2, 3, 1, 2)),
    ]
    out = []
    for name, c in cases:
        n = 7
        d = len(c)
        B_hat, q, n_high, B_mask, B_star_mask, T_mask, theta_d = build_grid(n, d)
        coords = np.indices((n,) * d)
        dot = np.zeros((n,) * d, dtype=np.int64)
        for j, cj in enumerate(c):
            dot += cj * coords[j]
        sigma = ((dot % n) == 0).astype(np.float64)
        diag = evaluate_field_diagnostics(sigma, n, d, B_hat, q, B_star_mask, T_mask)
        diag["name"] = name
        diag["d"] = d
        diag["c"] = list(c)
        print(
            f"  {name:22s}: M={diag['M']:.0f} max(S)={diag['max_S']:.0f} "
            f"S_L2_err={diag['S_L2_rel_err']:.5f} hc_k3={diag['hc_3wave_k3_viol']:.2f}"
        )
        out.append(diag)
    return out


def test_adversary_3_stage15_S3():
    print("\n=== Adversary 3: Stage 15 S_3^{otimes (d/3)} (M = 36.75^{d/3}) ===")
    out = []
    n = 7
    # Build S_3 on Z_7^3: 1_{x + 2y + 3z != 0}
    c3 = np.indices((7, 7, 7))
    S3 = (((c3[0] + 2 * c3[1] + 3 * c3[2]) % 7) != 0).astype(np.float64)

    for d in (3, 6):
        B_hat, q, n_high, B_mask, B_star_mask, T_mask, theta_d = build_grid(n, d)
        if d == 3:
            S = S3.copy()
        else:
            # Tensor product S_3 otimes S_3 on Z_7^6
            S = np.einsum("ijk,lmn->ijklmn", S3, S3)
        S_hat = np.fft.fftn(S)
        sigma_complex = np.fft.ifftn(S_hat / B_hat)
        max_imag = float(np.max(np.abs(np.imag(sigma_complex))))
        assert max_imag < 1e-12, f"Non-real sigma: {max_imag}"
        sigma = np.real(sigma_complex)

        diag = evaluate_field_diagnostics(sigma, n, d, B_hat, q, B_star_mask, T_mask)
        diag["d"] = d
        diag["theta_d"] = theta_d
        diag["max_imag_inv"] = max_imag
        print(
            f"  d={d}: M={diag['M']:.4f} (theta^d={theta_d:.4f}) | "
            f"min(sig)={diag['min_sigma']:+.5f} max(sig)={diag['max_sigma']:+.5f} "
            f"neg_mass={diag['neg_mass_sigma']:.4f} | "
            f"sig_L2_err={diag['sigma_L2_rel_err']:.5f} S_L2_err={diag['S_L2_rel_err']:.2e} | "
            f"hc_real={diag['hc_3wave_real_viol']:.4f} hc_k3={diag['hc_3wave_k3_viol']:.4f}"
        )
        out.append(diag)
    return out


# ---------------------------------------------------------------------------
# Adversary 4: Continuous Band-Limited Phase-Retrieval (Tests 2A and 2B)
# ---------------------------------------------------------------------------

def build_T_half_indices(n, d, T_mask):
    """Partition T_mask into conjugate pairs {k, -k mod n}, returning one rep per pair."""
    coords = np.argwhere(T_mask)
    half_pos = []
    half_neg = []
    seen = set()
    for c in coords:
        t = tuple(int(v) for v in c)
        if t in seen:
            continue
        neg = tuple((-v) % n for v in t)
        assert neg != t, "Odd n should have no self-conjugate nonzero mode!"
        seen.add(t)
        seen.add(neg)
        half_pos.append(t)
        half_neg.append(neg)
    pos_idx = tuple(np.array([p[j] for p in half_pos], dtype=np.int64) for j in range(d))
    neg_idx = tuple(np.array([p[j] for p in half_neg], dtype=np.int64) for j in range(d))
    return pos_idx, neg_idx, len(half_pos)


class ZeroPassBandProblem:
    """
    Optimizes real zero-pass-band sigma with sum(sigma) = M, sigma_hat|_{B*} == 0.
    Variables: x = [a_1..a_K, b_1..b_K] where sigma_hat(k) = a_k + i b_k for k in T^+.
    """
    def __init__(self, n, d, M, include_pointwise=False):
        self.n = n
        self.d = d
        self.N = n ** d
        self.M = float(M)
        self.SM = float((2 ** d) * M)
        self.include_pointwise = include_pointwise
        self.B_hat, self.q, self.n_high, self.B_mask, self.B_star_mask, self.T_mask, self.theta_d = build_grid(n, d)
        self.pos_idx, self.neg_idx, self.K = build_T_half_indices(n, d, self.T_mask)
        self.shape = (n,) * d
        self.zero_idx = (0,) * d

    def unpack_sigma(self, x):
        a = x[: self.K]
        b = x[self.K :]
        sh = np.zeros(self.shape, dtype=np.complex128)
        sh[self.zero_idx] = self.M
        sh[self.pos_idx] = a + 1j * b
        sh[self.neg_idx] = a - 1j * b
        sigma = np.real(np.fft.ifftn(sh))
        return sigma, sh

    def pack_grad(self, g_sigma):
        gh = np.fft.fftn(g_sigma)
        scale = 2.0 / self.N
        ga = scale * np.real(gh[self.pos_idx])
        gb = scale * np.imag(gh[self.pos_idx])
        return np.concatenate([ga, gb])

    def loss_and_grad(self, x):
        sigma, _ = self.unpack_sigma(x)
        S = box_convolve_real(sigma)
        N = self.N
        M = self.M
        SM = self.SM

        # L1: ((||sig||_2^2 - M) / M)^2
        sig_n2 = float(np.sum(sigma * sigma))
        e1 = (sig_n2 - M) / M
        L1 = e1 * e1
        g_sig = (4.0 * e1 / M) * sigma

        # L2: ((||S||_2^2 - SM) / SM)^2
        S_n2 = float(np.sum(S * S))
        e2 = (S_n2 - SM) / SM
        L2 = e2 * e2
        g_S = (4.0 * e2 / SM) * S

        # L3: (1 / (N M^2)) sum_{B*} |FFT(sig^2)|^2  (= W_3wave(sig) since sig_hat|_{B*} = 0)
        sig2_hat = np.fft.fftn(sigma * sigma)
        sig2_hat_B = np.where(self.B_star_mask, sig2_hat, 0.0)
        L3 = float(np.sum(np.abs(sig2_hat_B) ** 2) / (N * M * M))
        r_sig = np.real(np.fft.ifftn(sig2_hat_B))
        g_sig = g_sig + (4.0 / (M * M)) * sigma * r_sig

        # L4: (1 / (N SM^2)) sum_{B*} |FFT(S^2)|^2  (= W_3wave(S) since S_hat|_{B*} = 0)
        S2_hat = np.fft.fftn(S * S)
        S2_hat_B = np.where(self.B_star_mask, S2_hat, 0.0)
        L4 = float(np.sum(np.abs(S2_hat_B) ** 2) / (N * SM * SM))
        r_S = np.real(np.fft.ifftn(S2_hat_B))
        g_S = g_S + (4.0 / (SM * SM)) * S * r_S

        L = L1 + L2 + L3 + L4

        if self.include_pointwise:
            # L_neg: (1 / M) sum max(0, -sigma)^2
            neg_sig = np.minimum(0.0, sigma)
            L_neg = float(np.sum(neg_sig * neg_sig) / M)
            g_sig = g_sig + (2.0 / M) * neg_sig

            # L_box: (1 / SM) sum (max(0, -S)^2 + max(0, S - 1)^2)
            neg_S = np.minimum(0.0, S)
            over_S = np.maximum(0.0, S - 1.0)
            L_box = float((np.sum(neg_S * neg_S) + np.sum(over_S * over_S)) / SM)
            g_S = g_S + (2.0 / SM) * (neg_S + over_S)

            L += L_neg + L_box

        # Pullback g_S to sigma via B_d^T
        g_sig = g_sig + box_adjoint_real(g_S)
        grad = self.pack_grad(g_sig)
        return L, grad

    def verify_grad(self, seed=0):
        rng = np.random.default_rng(seed)
        x = rng.normal(0.0, 0.5, size=2 * self.K)
        L0, g0 = self.loss_and_grad(x)
        eps = 1e-6
        max_rel = 0.0
        for idx in rng.choice(2 * self.K, size=min(10, 2 * self.K), replace=False):
            xp = x.copy(); xp[idx] += eps
            xm = x.copy(); xm[idx] -= eps
            fd = (self.loss_and_grad(xp)[0] - self.loss_and_grad(xm)[0]) / (2 * eps)
            rel = abs(fd - g0[idx]) / max(1.0, abs(fd), abs(g0[idx]))
            max_rel = max(max_rel, rel)
        assert max_rel < 1e-7, f"Grad check failed: max_rel={max_rel}"
        return max_rel


def run_zero_passband_multistart(name, n, d, M, include_pointwise, n_starts=20, maxiter=3000):
    t0 = time.time()
    prob = ZeroPassBandProblem(n, d, M, include_pointwise=include_pointwise)
    grad_err = prob.verify_grad(seed=42)
    rng = np.random.default_rng(12345 + d * 100 + int(include_pointwise))

    best_L = float("inf")
    best_x = None
    losses = []
    # Scale initial Fourier modes so ||sigma||_2^2 ~ M: sum_{T} |sig_hat|^2 ~ N*M => each mode ~ sqrt(N*M / |T|)
    mode_scale = math.sqrt(prob.N * M / (2.0 * prob.K)) * 0.5

    for s in range(n_starts):
        x0 = rng.normal(0.0, mode_scale, size=2 * prob.K)
        res = minimize(
            prob.loss_and_grad,
            x0,
            method="L-BFGS-B",
            jac=True,
            options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-12},
        )
        losses.append(float(res.fun))
        if res.fun < best_L:
            best_L = float(res.fun)
            best_x = res.x.copy()

    sigma, _ = prob.unpack_sigma(best_x)
    diag = evaluate_field_diagnostics(sigma, n, d, prob.B_hat, prob.q, prob.B_star_mask, prob.T_mask)
    elapsed = time.time() - t0
    tag = "2B-(i)" if include_pointwise else "2A"
    print(
        f"  [{tag:6s} | {name:16s}] best_L={best_L:.3e} (med={np.median(losses):.3e}) | "
        f"sig_L2_err={diag['sigma_L2_rel_err']:.2e} S_L2_err={diag['S_L2_rel_err']:.2e} "
        f"W3_sig={diag['W3_sigma_L2']:.2e} W3_S={diag['W3_S_L2']:.2e} | "
        f"min(sig)={diag['min_sigma']:+.4f} max(S)={diag['max_S']:.4f} ({elapsed:.2f}s)"
    )
    return {
        "name": name,
        "test": tag,
        "n": n,
        "d": d,
        "M_target": float(M),
        "n_vars": 2 * prob.K,
        "n_starts": n_starts,
        "grad_check_err": grad_err,
        "best_loss": best_L,
        "median_loss": float(np.median(losses)),
        "all_losses_sorted": sorted(losses)[:10],
        "diagnostics": diag,
    }


class FreePassBandProblem:
    """
    Test 2B-(ii): Optimize sigma in [0, 1]^N directly to minimize R_d / q(0)
    subject to coupled Boolean packing constraints:
      sum(sigma) = M_target (if fixed_M else free),
      ||sigma||_2^2 = sum(sigma),
      ||S||_2^2 = 2^d sum(sigma),
      0 <= S <= 1 (note S >= 0 automatic from sigma >= 0).
    """
    def __init__(self, n, d, M_target, lam=100.0, fixed_M=True, M_min=None):
        self.n = n
        self.d = d
        self.N = n ** d
        self.M_target = float(M_target)
        self.lam = float(lam)
        self.fixed_M = fixed_M
        self.M_min = float(M_min) if M_min is not None else 0.8 * float(M_target)
        self.B_hat, self.q, self.n_high, self.B_mask, self.B_star_mask, self.T_mask, self.theta_d = build_grid(n, d)
        self.q0 = float(self.q[(0,) * d])
        self.q_Bstar = np.where(self.B_star_mask, self.q, 0.0)
        self.shape = (n,) * d
        self.pow2d = float(2 ** d)

    def loss_and_grad(self, x):
        sigma = x.reshape(self.shape)
        S = box_convolve_real(sigma)
        N = self.N
        M = float(np.sum(sigma))
        M_safe = max(M, 1e-6)
        SM_safe = self.pow2d * M_safe

        # Objective: R_d / q0 = (1 / (M^2 q0)) sum_{B*} q(k) |sigma_hat(k)|^2
        # Wait: (1/N) sum_{B*} q(k) |sigma_hat(k)|^2 = <sigma, P_q sigma>, so sum_{B*} q |sig_hat|^2 = N <sigma, P_q sigma>.
        sig_hat = np.fft.fftn(sigma)
        q_sig_hat = self.q_Bstar * sig_hat
        num = float(np.sum(self.q_Bstar * (np.abs(sig_hat) ** 2)))  # = sum_{B*} q |sig_hat|^2
        Rq = num / (M_safe * M_safe * self.q0)
        # grad of num w.r.t. sigma: 2 N IFFT(q_Bstar * sig_hat)
        g_num = 2.0 * N * np.real(np.fft.ifftn(q_sig_hat))
        g_sig = g_num / (M_safe * M_safe * self.q0) - (2.0 * Rq / M_safe)

        # Constraints
        pen = 0.0
        g_S = np.zeros_like(S)

        if self.fixed_M:
            e_m = (M - self.M_target) / self.M_target
            pen += e_m * e_m
            g_sig = g_sig + self.lam * (2.0 * e_m / self.M_target)
            M_ref = self.M_target
            SM_ref = self.pow2d * self.M_target
            # ||sig||^2 = M_ref
            sig_n2 = float(np.sum(sigma * sigma))
            e1 = (sig_n2 - M_ref) / M_ref
            pen += e1 * e1
            g_sig = g_sig + self.lam * (4.0 * e1 / M_ref) * sigma
            # ||S||^2 = SM_ref
            S_n2 = float(np.sum(S * S))
            e2 = (S_n2 - SM_ref) / SM_ref
            pen += e2 * e2
            g_S = g_S + self.lam * (4.0 * e2 / SM_ref) * S
        else:
            # Free M >= M_min
            if M < self.M_min:
                em = (M - self.M_min) / self.M_min
                pen += em * em
                g_sig = g_sig + self.lam * (2.0 * em / self.M_min)
            # ||sig||^2 = M  <=> sum sig*(1-sig) = 0 (since 0 <= sig <= 1)
            sig_n2 = float(np.sum(sigma * sigma))
            e1 = (sig_n2 - M) / self.M_target
            pen += e1 * e1
            g_sig = g_sig + self.lam * (2.0 * e1 / self.M_target) * (2.0 * sigma - 1.0)
            # ||S||^2 = 2^d M
            S_n2 = float(np.sum(S * S))
            e2 = (S_n2 - self.pow2d * M) / (self.pow2d * self.M_target)
            pen += e2 * e2
            g_S = g_S + self.lam * (4.0 * e2 / (self.pow2d * self.M_target)) * S
            g_sig = g_sig - self.lam * (2.0 * e2 / self.M_target)

        # S <= 1 penalty: (1 / SM_ref) sum max(0, S - 1)^2
        over_S = np.maximum(0.0, S - 1.0)
        SM_scale = self.pow2d * self.M_target
        pen += float(np.sum(over_S * over_S) / SM_scale)
        g_S = g_S + self.lam * (2.0 / SM_scale) * over_S

        g_sig = g_sig + box_adjoint_real(g_S)
        total = Rq + self.lam * pen
        return total, g_sig.ravel()

    def verify_grad(self, seed=0):
        rng = np.random.default_rng(seed)
        x = rng.uniform(0.05, 0.4, size=self.N)
        L0, g0 = self.loss_and_grad(x)
        eps = 1e-6
        max_rel = 0.0
        for idx in rng.choice(self.N, size=min(10, self.N), replace=False):
            xp = x.copy(); xp[idx] += eps
            xm = x.copy(); xm[idx] -= eps
            fd = (self.loss_and_grad(xp)[0] - self.loss_and_grad(xm)[0]) / (2 * eps)
            rel = abs(fd - g0[idx]) / max(1.0, abs(fd), abs(g0[idx]))
            max_rel = max(max_rel, rel)
        assert max_rel < 1e-6, f"FreePassBand grad check failed: max_rel={max_rel}"
        return max_rel


def run_free_passband_test(name, n, d, M_target, lam_list=(10.0, 100.0, 1000.0), n_starts=12, maxiter=2000):
    print(f"\n  --- Test 2B-(ii) Free Pass-Band: {name} (M_target={M_target:.6f}) ---")
    rng = np.random.default_rng(777 + d * 100 + n)
    bounds = [(0.0, 1.0)] * (n ** d)
    results = []

    for lam in lam_list:
        t0 = time.time()
        prob = FreePassBandProblem(n, d, M_target, lam=lam, fixed_M=True)
        if lam == lam_list[0]:
            prob.verify_grad(seed=7)
        best_tot = float("inf")
        best_x = None
        for s in range(n_starts):
            # Mix of sparse random binary-ish and smooth initializations
            if s % 2 == 0:
                x0 = rng.uniform(0.0, 2.0 * M_target / (n ** d), size=n ** d)
            else:
                x0 = (rng.uniform(0.0, 1.0, size=n ** d) < (M_target / (n ** d))).astype(np.float64)
                x0 = np.clip(x0 + rng.normal(0.0, 0.1, size=n ** d), 0.0, 1.0)
            res = minimize(
                prob.loss_and_grad,
                x0,
                method="L-BFGS-B",
                jac=True,
                bounds=bounds,
                options={"maxiter": maxiter, "ftol": 1e-14, "gtol": 1e-11},
            )
            if res.fun < best_tot:
                best_tot = float(res.fun)
                best_x = res.x.copy()

        sigma = best_x.reshape((n,) * d)
        diag = evaluate_field_diagnostics(sigma, n, d, prob.B_hat, prob.q, prob.B_star_mask, prob.T_mask)
        Rq = diag["R_d_over_q0"]
        eta_eff = (1.0 + Rq) ** (1.0 / d) - 1.0
        elapsed = time.time() - t0
        print(
            f"    lam={lam:6.1f} | R_d/q0={Rq:.6f} eta_eff={eta_eff:.6f} | "
            f"M={diag['M']:.4f} sig_L2_err={diag['sigma_L2_rel_err']:.2e} "
            f"S_L2_err={diag['S_L2_rel_err']:.2e} max(S)={diag['max_S']:.4f} ({elapsed:.2f}s)"
        )
        results.append({
            "lam": lam,
            "total_obj": best_tot,
            "R_d_over_q0": Rq,
            "eta_eff": eta_eff,
            "diagnostics": diag,
        })
    return results


def main():
    out = {}
    out["adversary_1_flat"] = test_adversary_1_flat()
    out["adversary_2_galois"] = test_adversary_2_galois()
    out["adversary_3_stage15_S3"] = test_adversary_3_stage15_S3()

    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

    print("\n=== Adversary 4: Test 2A (Zero Pass-Band, NO Pointwise sigma >= 0) ===")
    t2a = []
    t2a.append(run_zero_passband_multistart("C_5^2 (M=5)", 5, 2, 5.0, include_pointwise=False, n_starts=20))
    t2a.append(run_zero_passband_multistart("C_7^2 (M=th^2)", 7, 2, theta7 ** 2, include_pointwise=False, n_starts=25))
    t2a.append(run_zero_passband_multistart("C_7^3 (M=th^3)", 7, 3, theta7 ** 3, include_pointwise=False, n_starts=20))
    t2a.append(run_zero_passband_multistart("C_7^4 (M=th^4)", 7, 4, theta7 ** 4, include_pointwise=False, n_starts=8, maxiter=2000))
    out["adversary_4_test2A_zero_passband_signed"] = t2a

    print("\n=== Adversary 4: Test 2B-(i) (Zero Pass-Band + Pointwise sigma >= 0, 0 <= S <= 1) ===")
    t2b1 = []
    cal_c5 = run_zero_passband_multistart("C_5^2 (M=5) CAL", 5, 2, 5.0, include_pointwise=True, n_starts=30)
    assert cal_c5["best_loss"] < 1e-12, f"C_5^2 calibration FAILED: {cal_c5['best_loss']}"
    print(f"  [PASS] C_5^2 calibration reached best_loss = {cal_c5['best_loss']:.3e} < 1e-12!")
    t2b1.append(cal_c5)
    t2b1.append(run_zero_passband_multistart("C_7^2 (M=th^2)", 7, 2, theta7 ** 2, include_pointwise=True, n_starts=25))
    t2b1.append(run_zero_passband_multistart("C_7^3 (M=th^3)", 7, 3, theta7 ** 3, include_pointwise=True, n_starts=20))
    t2b1.append(run_zero_passband_multistart("C_7^4 (M=th^4)", 7, 4, theta7 ** 4, include_pointwise=True, n_starts=8, maxiter=2000))
    out["adversary_4_test2B_i_zero_passband_nonneg"] = t2b1

    print("\n=== Adversary 4: Test 2B-(ii) (Free Pass-Band Minimum R_d/q(0) Scaling) ===")
    t2b2 = {}
    t2b2["C_5^2 (M=5)"] = run_free_passband_test("C_5^2 (M=5)", 5, 2, 5.0, lam_list=(10.0, 100.0, 1000.0), n_starts=15)
    t2b2["C_7^2 (M=th^2)"] = run_free_passband_test("C_7^2 (M=th^2)", 7, 2, theta7 ** 2, lam_list=(10.0, 100.0, 1000.0), n_starts=15)
    t2b2["C_7^3 (M=th^3)"] = run_free_passband_test("C_7^3 (M=th^3)", 7, 3, theta7 ** 3, lam_list=(10.0, 100.0, 1000.0), n_starts=12)
    t2b2["C_7^4 (M=th^4)"] = run_free_passband_test("C_7^4 (M=th^4)", 7, 4, theta7 ** 4, lam_list=(10.0, 100.0, 1000.0), n_starts=6, maxiter=1500)
    out["adversary_4_test2B_ii_free_passband_scaling"] = t2b2

    out_path = "/home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/coupled_3wave/expA2_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
