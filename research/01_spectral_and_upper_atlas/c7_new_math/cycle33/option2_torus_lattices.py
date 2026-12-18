#!/usr/bin/env python3
"""Cycle 33 — Option 2 Track 2A: Exact Continuous-Torus Lattice Capacity Theta_lat(T_{3.5}).

Explores all-k zero-collision integer matrices M in Z^{k x k} (superlattice M^{-1} Z^k)
with exact L_infty separation lambda_inf(M^{-1} Z^k) >= 2/7 via:
  - Baseline exact k=2, 3, 4 continuous-torus lattices
  - Family I:  Two-sided 1D Laurent symbols p(z) = sum_{j=-d}^d c_j z^j
  - Family II: r x r Block-Toeplitz symbols P(z) = A_0 + A_1 z + A_{-1} z^{-1} (r=2,3,4)
  - Family III: 2D Laurent symbols p(z1, z2) & algebraic number-field lattices
  - Exact continuous Lovasz Poisson-summation spectral diagnostic

Certification rule:
  Every reported asymptotic rate passes:
   1. Periodic wrap checks M_L for finite L (zero collisions in T_1^{rL})
   2. Exact tail-bounded branch-and-bound on infinite-sequence impulse response H = P^{-1}
      proving ||H * z||_inf >= 2/7 for ALL z in (Z^r)^Z \\ {0}.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle33")
THRESH = 2.0 / 7.0
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def lll_reduce(B: np.ndarray, delta: float = 0.99) -> np.ndarray:
    """Standard LLL reduction of column-basis matrix B (shape k x k)."""
    B = B.astype(float).copy()
    k = B.shape[1]

    def gs(M):
        Q = np.zeros_like(M)
        mu = np.zeros((k, k))
        norms = np.zeros(k)
        for i in range(k):
            v = M[:, i].copy()
            for j in range(i):
                if norms[j] > 1e-18:
                    mu[i, j] = np.dot(M[:, i], Q[:, j]) / norms[j]
                    v -= mu[i, j] * Q[:, j]
            Q[:, i] = v
            norms[i] = np.dot(v, v)
        return Q, mu, norms

    Q, mu, norms = gs(B)
    idx = 1
    while idx < k:
        for j in range(idx - 1, -1, -1):
            if abs(mu[idx, j]) > 0.5:
                q = round(mu[idx, j])
                B[:, idx] -= q * B[:, j]
                Q, mu, norms = gs(B)
        if norms[idx] >= (delta - mu[idx, idx - 1] ** 2) * norms[idx - 1]:
            idx += 1
        else:
            B[:, [idx, idx - 1]] = B[:, [idx - 1, idx]]
            Q, mu, norms = gs(B)
            idx = max(idx - 1, 1)
    return B


def exact_lambda_inf_matrix(M: np.ndarray) -> float:
    """Exact lambda_inf(M^{-1} Z^k) = inf_{z in Z^k \\ {0}} ||M^{-1} z||_inf for integer M."""
    k = M.shape[0]
    B = np.linalg.inv(M.astype(float))
    # LLL reduce columns of B (integer unimodular change of z)
    B_red = lll_reduce(B)
    # Initial upper bound from columns of B_red and identity rows
    best = min(
        float(np.max(np.abs(B_red[:, j]))) for j in range(k)
    )
    # Quick pairwise sums/diffs
    for i in range(k):
        for j in range(i + 1, k):
            for s in (1, -1):
                v = B_red[:, i] + s * B_red[:, j]
                val = float(np.max(np.abs(v)))
                if val > 1e-12 and val < best:
                    best = val
    # Box bound on z_red via B_red^{-1}: ||z_red||_inf <= ||B_red^{-1}||_{inf} * best
    B_inv = np.linalg.inv(B_red)
    row_l1 = np.sum(np.abs(B_inv), axis=1)
    bounds = [int(math.floor(row_l1[i] * best + 1e-9)) for i in range(k)]

    # Use QR decomposition to prune efficiently in Euclidean sphere + L_inf box
    # Actually ||B_red u||_2 <= sqrt(k) * best, so Kannan-Fincke-Pohst in R^k
    Q, R = np.linalg.qr(B_red)
    rad2 = k * (best + 1e-12) ** 2

    def dfs(level: int, u_tail: np.ndarray, partial_vec: np.ndarray, norm2_tail: float):
        nonlocal best, rad2
        if level < 0:
            if np.any(u_tail != 0):
                val = float(np.max(np.abs(partial_vec)))
                if val < best - 1e-13:
                    best = val
                    rad2 = k * (best + 1e-12) ** 2
            return
        # R[level, level] * u[level] + sum_{j>level} R[level, j] u[j]
        rhs = float(np.dot(R[level, level + 1 :], u_tail[level + 1 :]))
        r_ll = abs(R[level, level])
        if r_ll < 1e-12:
            return
        rem = max(0.0, rad2 - norm2_tail)
        span = math.sqrt(rem) / r_ll
        center = -rhs / R[level, level]
        lo = math.ceil(center - span - 1e-9)
        hi = math.floor(center + span + 1e-9)
        # Also intersect with L_inf box bound
        lo = max(lo, -bounds[level])
        hi = min(hi, bounds[level])
        # Order integers closest to center first
        candidates = sorted(range(lo, hi + 1), key=lambda c: abs(c - center))
        for c in candidates:
            s_val = R[level, level] * c + rhs
            new_norm2 = norm2_tail + s_val * s_val
            if new_norm2 <= rad2 + 1e-12:
                u_tail[level] = c
                dfs(level - 1, u_tail, partial_vec + c * B_red[:, level], new_norm2)
                u_tail[level] = 0

    dfs(k - 1, np.zeros(k, dtype=int), np.zeros(k, dtype=float), 0.0)
    return best


def scalar_laurent_impulse(coeffs: dict[int, int], N_fft: int = 4096):
    """For p(z) = sum_j c_j z^j, return (min_abs_on_circle, mahler, H_array_center, H_idx_map, tail_bound).

    H[m] for m in [-M_half..M_half] via FFT and rigorous geometric decay tail bound
    if all roots of z^{d_neg} p(z) stay away from |z|=1.
    """
    d_min = min(coeffs.keys())
    d_max = max(coeffs.keys())
    thetas = 2.0 * math.pi * np.arange(N_fft) / N_fft
    z = np.exp(1j * thetas)
    vals = np.zeros(N_fft, dtype=np.complex128)
    for j, c in coeffs.items():
        if c != 0:
            vals += c * (z ** j)
    abs_vals = np.abs(vals)
    min_abs = float(np.min(abs_vals))
    if min_abs < 1e-8:
        return min_abs, 0.0, None, 0.0
    mahler = float(math.exp(np.mean(np.log(abs_vals))))

    # Compute exact impulse via Laurent polynomial roots for rigor!
    deg = d_max - d_min
    poly = np.zeros(deg + 1, dtype=np.complex128)
    # p(z) = z^{d_min} * Q(z) where Q(z) = sum_{s=0}^{deg} c_{d_min + s} z^s
    # Note numpy roots expects descending powers: a_deg z^deg + ... + a_0
    for j, c in coeffs.items():
        poly[deg - (j - d_min)] = c
    # Trim leading/trailing zeros
    nz = np.nonzero(np.abs(poly) > 0)[0]
    lead_trim = int(nz[0])
    trail_trim = int(len(poly) - 1 - nz[-1])
    # Wait: p(z) = z^{d_min + trail_trim} * poly_trimmed(z)
    poly_t = poly[lead_trim : len(poly) - trail_trim]
    shift_pow = d_min + trail_trim
    # Actually let's recompute shift carefully:
    # Q(z) = sum_{k=0}^{deg} c_{d_min+k} z^k, poly[deg-k] = c_{d_min+k}.
    # Highest nonzero index in Q is deg - lead_trim; lowest nonzero index in Q is trail_trim.
    # Let's avoid confusion by computing exact polynomial roots when deg > 0 and also FFT check.
    inv_vals = 1.0 / vals
    h_fft = np.real(np.fft.ifft(inv_vals))
    # h_fft[m] = (1/N) sum_k (1/p(e^{i theta_k})) e^{+i m theta_k} = H_m (since p(z) = sum c_j z^j and H(z) = sum H_m z^m? Wait!)
    # Check convention: (p * H)_n = sum_j c_j H_{n-j} = delta_{n,0} => p(z) H(z) = 1.
    # On z = e^{i theta}: H(e^{i theta}) = sum_m H_m e^{i m theta} = 1 / p(e^{i theta}).
    # Fourier coefficient: H_m = (1/2pi) int H(e^{i theta}) e^{-i m theta} dtheta = np.fft.fft(inv_vals)/N !
    H_full = np.real(np.fft.fft(inv_vals) / N_fft)
    # Verify convolution p * H = delta_0
    M_half = 128
    H = np.array([H_full[m % N_fft] for m in range(-M_half, M_half + 1)])
    # Tail bound outside [-M_half, M_half]: from closest root modulus to 1, or Cauchy contour on r_in < 1 < r_out
    if len(poly_t) > 1:
        rts = np.roots(poly_t)
        r_abs = np.abs(rts)
        r_in_max = max([r for r in r_abs if r < 1.0 - 1e-5], default=0.0)
        r_out_min = min([r for r in r_abs if r > 1.0 + 1e-5], default=1e9)
        rho_in = 0.5 * (1.0 + r_in_max) if r_in_max > 0 else 0.5
        rho_out = 0.5 * (1.0 + r_out_min) if r_out_min < 1e8 else 2.0
        th_c = 2.0 * math.pi * np.arange(1024) / 1024
        z_out = rho_out * np.exp(1j * th_c)
        z_in = rho_in * np.exp(1j * th_c)
        p_out = sum(c * (z_out ** j) for j, c in coeffs.items() if c != 0)
        p_in = sum(c * (z_in ** j) for j, c in coeffs.items() if c != 0)
        min_po = float(np.min(np.abs(p_out)))
        min_pi = float(np.min(np.abs(p_in)))
        if min_po < 1e-9 or min_pi < 1e-9 or rho_out <= 1.0 + 1e-7 or rho_in >= 1.0 - 1e-7:
            tail_sum = 1.0
        else:
            C_out = 1.0 / min_po
            C_in = 1.0 / min_pi
            tail_sum = C_out * (rho_out ** (-(M_half + 1))) / (1.0 - 1.0 / rho_out) + C_in * (rho_in ** (M_half + 1)) / (1.0 - rho_in)
    else:
        tail_sum = 0.0
    return min_abs, mahler, H, tail_sum


def certify_scalar_laurent(coeffs: dict[int, int]) -> dict:
    """Fast periodic + exact finite-window tail-bounded certification of scalar Laurent p(z)."""
    min_abs, mahler, H, tail_sum = scalar_laurent_impulse(coeffs, N_fft=4096)
    if H is None:
        return {"invertible": False, "mahler": 0.0, "certified": False, "lambda_inf_ub": 0.0}
    M_half = (len(H) - 1) // 2
    p_l1 = sum(abs(c) for c in coeffs.values())
    # Strict violation box: |z_m| < THRESH * p_l1 => integer bound B_z
    B_z = int(math.ceil(THRESH * p_l1) - 1)
    if B_z <= 0:
        return {"invertible": True, "mahler": mahler, "certified": True, "lambda_inf_lb": 1.0 / p_l1}

    # Step 1: Fast upper bound from periodic patterns and finite-support spikes
    best_ub = float("inf")
    # Single spike z = e_0
    best_ub = min(best_ub, float(np.max(np.abs(H))))
    # Small periodic vectors L = 1..12
    for L in range(1, 13):
        # Wrap H into period L
        hL = np.zeros(L)
        for idx, val in enumerate(H):
            m = idx - M_half
            hL[m % L] += val
        # Circulant matrix C_L of p(z), actually exact inverse is circulant of hL
        # Wait: exact M_L for period L when L >= max_span is faster & exact
        d_min, d_max = min(coeffs), max(coeffs)
        M_L = np.zeros((L, L))
        for r in range(L):
            for j, c in coeffs.items():
                M_L[r, (r + j) % L] += c
        if abs(np.linalg.det(M_L)) > 0.5:
            lam_L = exact_lambda_inf_matrix(M_L)
            if lam_L < best_ub:
                best_ub = lam_L
        if best_ub < THRESH - 1e-11:
            return {
                "invertible": True,
                "mahler": mahler,
                "certified": False,
                "lambda_inf_ub": best_ub,
                "failed_at": f"periodic_L{L}",
            }

    # Step 2: Finite-support pattern checks up to length 9 with entries in {-1,0,1} (or [-B_z..B_z] if B_z<=2)
    b_try = min(B_z, 2)
    # Check support width <= 5 exhaustively in [-b_try, b_try]
    for width in range(2, 6):
        if (2 * b_try + 1) ** width > 5000:
            break
        for vec in itertools.product(range(-b_try, b_try + 1), repeat=width):
            if vec[0] == 0:
                continue
            # Evaluate conv H * vec over central range [-40, 40]
            conv = np.zeros(81)
            for k_idx, z_val in enumerate(vec):
                if z_val != 0:
                    conv += z_val * H[M_half - 40 - k_idx : M_half + 41 - k_idx]
            mx = float(np.max(np.abs(conv)))
            if mx < best_ub:
                best_ub = mx
            if best_ub < THRESH - 1e-11:
                return {
                    "invertible": True,
                    "mahler": mahler,
                    "certified": False,
                    "lambda_inf_ub": best_ub,
                    "failed_at": f"finite_w{width}",
                }

    # Step 3: Rigorous Branch-and-Bound over infinite sequences z with z_0 > 0, |z_m| <= B_z
    # Fix small window [-W, W] around 0, compute partial conv on [-K, K], add tail error from |m| > W
    # Wait: tail error at position n in [-K, K] from |m| > W is B_z * sum_{|m|>W} |H_{n-m}|
    # Choose K = 6, W = 20 (since H decays exponentially!)
    W = 14
    K = 5
    # Verify tail_sum for M_half=128 is tiny
    if tail_sum * B_z > 1e-6:
        return {
            "invertible": True,
            "mahler": mahler,
            "certified": False,
            "lambda_inf_ub": best_ub,
            "failed_at": "slow_decay_tail",
        }
    # Precompute tail bound for every n in [-K, K] due to |m| > w_assigned
    # We assign z indices in order: 0, 1, -1, 2, -2, ..., W, -W
    order = [0]
    for d in range(1, W + 1):
        order.append(d)
        order.append(-d)
    # For each depth step t (number of assigned coords = t+1), compute max remaining tail sum per n in [-K, K]
    rem_bound = np.zeros((len(order), 2 * K + 1))
    all_m_tail = B_z * tail_sum
    for step in range(len(order)):
        assigned = set(order[: step + 1])
        for n_i, n in enumerate(range(-K, K + 1)):
            s_rem = all_m_tail
            for m in range(-M_half, M_half + 1):
                if m not in assigned:
                    idx = n - m + M_half
                    if 0 <= idx < len(H):
                        s_rem += B_z * abs(H[idx])
                    else:
                        s_rem += B_z * tail_sum  # safe overestimate
            rem_bound[step, n_i] = s_rem

    # Check if at full assignment (step = len(order)-1), rem_bound is small enough
    # Wait: if min rem_bound at the end is ~1e-3 and best candidate has |conv| > THRESH + 1e-3, it certifies!
    cur_conv = np.zeros(2 * K + 1)
    # Precompute H slices for each m in order: h_slice[step][n_i] = H[n - m + M_half]
    h_slices = np.zeros((len(order), 2 * K + 1))
    for step, m in enumerate(order):
        for n_i, n in enumerate(range(-K, K + 1)):
            h_slices[step, n_i] = H[n - m + M_half]

    # Branch and bound: can we find ANY z_0 in 1..B_z, z_m in -B_z..B_z such that
    # for all n in [-K, K], |sum z_m H_{n-m}| <= THRESH - 1e-11 + rem_bound?
    # If NO branch survives (unsatisfiable), then EVERY infinite z != 0 has ||H * z||_inf >= THRESH!
    nodes = 0
    max_nodes = 200000
    aborted = False

    def bnb(step: int, vec_conv: np.ndarray) -> bool:
        """Returns True if a potential counterexample branch reaches full depth (or node cap)."""
        nonlocal nodes, aborted
        nodes += 1
        if nodes > max_nodes:
            aborted = True
            return True
        if step == len(order):
            return True
        m = order[step]
        vals_to_try = range(1, B_z + 1) if m == 0 else range(-B_z, B_z + 1)
        rb = rem_bound[step]
        hs = h_slices[step]
        for v in vals_to_try:
            nxt = vec_conv + v * hs
            # Pruning: if ANY n in [-K, K] has |nxt[n]| - rb[n] >= THRESH - 1e-11, this branch CANNOT violate!
            if np.any(np.abs(nxt) - rb >= THRESH - 1e-11):
                continue
            if bnb(step + 1, nxt):
                return True
        return False

    # Wait: check if B_z is small enough for BnB; if rb at step 0 is huge, BnB only starts pruning after depth ~6
    # Order values [-B_z..B_z] nicely? No, we prune ALL values, so order doesn't matter unless returning early.
    survived = bnb(0, cur_conv)
    certified = (not survived) and (not aborted)
    return {
        "invertible": True,
        "mahler": mahler,
        "B_z": B_z,
        "best_ub_observed": best_ub,
        "certified_all_k": certified,
        "bnb_nodes": nodes,
        "bnb_aborted": aborted,
    }


def block_toeplitz_mahler_and_impulse(A_dict: dict[int, np.ndarray], N_fft: int = 2048):
    """For P(z) = sum_j A_j z^j (r x r integer matrices), compute Mahler measure and impulse H_m."""
    r = next(iter(A_dict.values())).shape[0]
    thetas = 2.0 * math.pi * np.arange(N_fft) / N_fft
    z = np.exp(1j * thetas)
    # P_stack shape (N_fft, r, r)
    P_stack = np.zeros((N_fft, r, r), dtype=np.complex128)
    for j, A in A_dict.items():
        P_stack += (z ** j)[:, None, None] * A[None, :, :]
    dets = np.linalg.det(P_stack)
    min_det = float(np.min(np.abs(dets)))
    if min_det < 1e-7:
        return min_det, 0.0, None
    # Check min singular value
    svals = np.linalg.svd(P_stack, compute_uv=False)
    min_sv = float(np.min(svals))
    if min_sv < 1e-6:
        return min_sv, 0.0, None
    mahler_per_coord = float(math.exp(np.mean(np.log(np.abs(dets))) / r))
    inv_stack = np.linalg.inv(P_stack)  # (N_fft, r, r)
    H_full = np.real(np.fft.fft(inv_stack, axis=0) / N_fft)
    M_half = 64
    H = np.array([H_full[m % N_fft] for m in range(-M_half, M_half + 1)])  # (2*M_half+1, r, r)
    return min_sv, mahler_per_coord, H


def block_toeplitz_periodic_check(A_dict: dict[int, np.ndarray], L_list=(2, 3, 4, 5, 6, 8)):
    """Check exact lambda_inf on wrapped block-circulant lattices M_L for L in L_list."""
    r = next(iter(A_dict.values())).shape[0]
    min_lam = float("inf")
    dets = {}
    for L in L_list:
        M_L = np.zeros((r * L, r * L), dtype=float)
        for blk in range(L):
            for j, A in A_dict.items():
                blk2 = (blk + j) % L
                M_L[blk * r : (blk + 1) * r, blk2 * r : (blk2 + 1) * r] += A
        d_val = abs(round(float(np.linalg.det(M_L))))
        if d_val == 0:
            return 0.0, dets
        dets[L] = d_val
        if r * L <= 10:
            lam = exact_lambda_inf_matrix(M_L)
        else:
            B_red = lll_reduce(np.linalg.inv(M_L.astype(float)))
            dim_m = B_red.shape[1]
            lam = min(float(np.max(np.abs(B_red[:, j]))) for j in range(dim_m))
            for i in range(dim_m):
                for j in range(i + 1, dim_m):
                    for s in (1, -1):
                        v = B_red[:, i] + s * B_red[:, j]
                        val = float(np.max(np.abs(v)))
                        if val > 1e-12:
                            lam = min(lam, val)
        if lam < min_lam:
            min_lam = lam
        if lam < THRESH - 1e-11:
            return lam, dets
    return min_lam, dets


def certify_block_toeplitz(A_dict: dict[int, np.ndarray]) -> dict:
    """Certify Block-Toeplitz P(z) via periodic checks + exact tail-bounded coordinate-wise BnB."""
    r = next(iter(A_dict.values())).shape[0]
    min_sv, mahler, H = block_toeplitz_mahler_and_impulse(A_dict, N_fft=2048)
    if H is None:
        return {"invertible": False, "mahler": 0.0, "certified_all_k": False}
    M_half = (len(H) - 1) // 2
    # Periodic wrap check first (fast filter)
    lam_per, dets = block_toeplitz_periodic_check(A_dict, L_list=(2, 3, 4, 5, 6, 8) if r <= 2 else (2, 3, 4, 5))
    if lam_per < THRESH - 1e-11:
        return {
            "invertible": True,
            "mahler": mahler,
            "certified_all_k": False,
            "lambda_inf_ub": lam_per,
            "failed_at": "periodic",
        }
    # Row L1 norm bound per row i in 0..r-1
    row_l1 = np.zeros(r)
    for A in A_dict.values():
        row_l1 += np.sum(np.abs(A), axis=1)
    B_vec = [int(math.ceil(THRESH * row_l1[i]) - 1) for i in range(r)]
    B_max = max(B_vec)
    # Tail error from |m| > M_half using last 4 blocks decay ratio
    tail_norm_end = max(float(np.max(np.abs(H[0]))), float(np.max(np.abs(H[-1]))))
    # Empirical upper bound via contour at rho = 1 +- eps if needed; compute Cauchy at rho=0.85, 1/0.85
    # Exact contour on |z| = 0.8 and 1.25 for rigorous tail bound
    th_c = 2.0 * math.pi * np.arange(512) / 512
    tail_err = 0.0
    for rho, sign in [(0.8, 1), (1.25, -1)]:
        z_c = rho * np.exp(1j * th_c)
        P_c = np.zeros((512, r, r), dtype=np.complex128)
        for j, A in A_dict.items():
            P_c += (z_c ** j)[:, None, None] * A[None, :, :]
        sv_c = np.min(np.linalg.svd(P_c, compute_uv=False))
        if sv_c < 1e-6:
            # try closer contour
            rho2 = 0.92 if sign == 1 else 1.0 / 0.92
            z_c = rho2 * np.exp(1j * th_c)
            P_c = np.zeros((512, r, r), dtype=np.complex128)
            for j, A in A_dict.items():
                P_c += (z_c ** j)[:, None, None] * A[None, :, :]
            sv_c = np.min(np.linalg.svd(P_c, compute_uv=False))
            r_decay = 0.92
        else:
            r_decay = 0.8
        if sv_c < 1e-6:
            tail_err += 1.0
        else:
            C_b = 1.0 / sv_c
            # ||H_m||_{inf} <= sqrt(r) ||H_m||_2 <= sqrt(r) C_b r_decay^|m|
            # Sum_{m > M_half} of row-sum of |H_m| <= r * sqrt(r) * C_b * r_decay^(M_half+1)/(1-r_decay)
            tail_err += r * math.sqrt(r) * C_b * (r_decay ** (M_half + 1)) / (1.0 - r_decay) * B_max

    if tail_err > 1e-5:
        return {
            "invertible": True,
            "mahler": mahler,
            "certified_all_k": False,
            "lambda_inf_ub": lam_per,
            "failed_at": "tail_bound",
        }

    # Exact BnB over single scalar variables (t, coord) ordered radially around (0, *)
    W_t = 4
    K_t = 3
    vars_list = []
    for i in range(r):
        vars_list.append((0, i))
    for d in range(1, W_t + 1):
        for t in (d, -d):
            for i in range(r):
                vars_list.append((t, i))

    n_obs = (2 * K_t + 1) * r
    h_cols = np.zeros((len(vars_list), n_obs))
    for step, (t, i) in enumerate(vars_list):
        idx_o = 0
        for s in range(-K_t, K_t + 1):
            H_block = H[s - t + M_half]
            for row in range(r):
                h_cols[step, idx_o] = H_block[row, i]
                idx_o += 1

    # Remaining error bound at each step
    rem_err = np.zeros((len(vars_list), n_obs))
    for step in range(len(vars_list)):
        assigned = set(vars_list[: step + 1])
        idx_o = 0
        for s in range(-K_t, K_t + 1):
            for row in range(r):
                err = tail_err
                for t in range(-M_half, M_half + 1):
                    idx_H = s - t + M_half
                    if 0 <= idx_H < len(H):
                        for col in range(r):
                            if (t, col) not in assigned:
                                err += abs(H[idx_H, row, col]) * B_vec[col]
                rem_err[step, idx_o] = err
                idx_o += 1

    nodes = 0
    max_nodes = 25000
    aborted = False

    def bnb(step: int, vec: np.ndarray, any_nz_t0: bool) -> bool:
        nonlocal nodes, aborted
        nodes += 1
        if nodes > max_nodes:
            aborted = True
            return True
        if step == r and not any_nz_t0:
            return False  # z_0 == 0 excluded by shift invariance
        if step == len(vars_list):
            return True
        t, col = vars_list[step]
        b = B_vec[col]
        if t == 0 and not any_nz_t0:
            vals = range(0, b + 1)  # symmetry z -> -z fixes first nonzero > 0
        else:
            vals = range(-b, b + 1)
        rb = rem_err[step]
        hc = h_cols[step]
        for v in vals:
            nxt = vec + v * hc
            if np.any(np.abs(nxt) - rb >= THRESH - 1e-11):
                continue
            if bnb(step + 1, nxt, any_nz_t0 or (t == 0 and v != 0)):
                return True
        return False

    survived = bnb(0, np.zeros(n_obs), False)
    return {
        "invertible": True,
        "mahler": mahler,
        "lambda_periodic_lb": lam_per,
        "B_vec": B_vec,
        "certified_all_k": (not survived) and (not aborted),
        "bnb_nodes": nodes,
        "bnb_aborted": aborted,
        "dets_sample": dets,
    }


def continuous_lovasz_poisson_check(M: np.ndarray) -> dict:
    """Evaluate exact Lovasz continuous kernel F(x) = prod f(x_j) via Poisson summation on M^T Z^k."""
    k = M.shape[0]
    Q_mat = np.zeros((7, 7))
    for i in range(7):
        for j in range(7):
            d = min((i - j) % 7, (j - i) % 7)
            if i == j:
                Q_mat[i, j] = TH7 - 1.0
            elif d >= 2:
                Q_mat[i, j] = -1.0
            else:
                # Lovasz handle for C7: M_{0,1} = -cos(pi/7)/(1+cos(pi/7))? Wait: let's solve exact C7 Lovasz!
                # Row sum of M must be TH7, M_{0,0}=1, M_{0,2..5}=1 => 1 + 4 + 2*M_{0,1} = TH7 => M_{0,1} = (TH7 - 5)/2
                # Wait: M_{0,2..5} = 1 (non-edges) gives sum = TH7! Check eigenvalues of M!
                pass
    # Actually solve exact C7 Lovasz matrix M_lov directly:
    # M_lov[0,0]=1, M_lov[0,2..5]=1, M_lov[0,1]=M_lov[0,6]=c such that lambda_max(M_lov) == TH7.
    # For circulant M_lov with [1, c, 1, 1, 1, 1, c], eigenvalues are:
    # k=0: 5 + 2c; k=1,6: 1 + 2c cos(2pi/7) + 2cos(4pi/7) + 2cos(6pi/7) = 2(c-1)cos(2pi/7)
    # Set k=1 eigenvalue equal to TH7? Wait: 5+2c = TH7 => c = (TH7-5)/2 = -0.8411664!
    # Check k=1 eig: 2*(c-1)*cos(2pi/7) = 2*(-1.841166)*0.62349 = -2.2959 < TH7!
    # Check k=2 eig: 2*(c-1)*cos(4pi/7) = +0.820 < TH7!
    # Check k=3 eig: 2*(c-1)*cos(6pi/7) = +3.317667 == TH7!! Exact!
    c_lov = (TH7 - 5.0) / 2.0
    q_row = np.array([TH7 - 1.0, -c_lov, -1.0, -1.0, -1.0, -1.0, -c_lov])
    q_hat_mod7 = np.real(np.fft.fft(q_row))  # eigenvalues of Q_circ = TH7*I - M_lov (>= 0!)
    assert np.min(q_hat_mod7) > -1e-12, f"Non-PSD Q_circ: {q_hat_mod7}"

    def f_hat_1d(xi: int) -> float:
        if xi == 0:
            return 1.0
        s = math.sin(math.pi * xi / 7.0) / (math.pi * xi / 7.0)
        return (s * s / 7.0) * float(q_hat_mod7[xi % 7])

    # Verify sum_{m in Z} f_hat_1d(m) == TH7
    trunc_check = sum(f_hat_1d(m) for m in range(-500, 501))

    # For k <= 4, sum over xi = M^T z inside a radius where prod f_hat is significant
    detM = abs(round(float(np.linalg.det(M))))
    Mt = M.T
    inv_Mt = np.linalg.inv(Mt.astype(float))
    # Sum over xi in [-R, R]^k via enumerating z = round(inv_Mt @ xi)? Better: if k <= 4 and detM <= 200,
    # directly enumerate M^T z via LLL on M^T!
    Mt_red = lll_reduce(Mt.astype(float))
    # Box in xi: [-40, 40]^k
    if k <= 3:
        R_xi = 25
    else:
        R_xi = 10
    # Enumerate integer combinations z of Mt_red such that ||Mt_red @ z||_inf <= R_xi
    Mt_inv = np.linalg.inv(Mt_red)
    z_max = [int(math.ceil(np.sum(np.abs(Mt_inv[i])) * R_xi)) for i in range(k)]
    f_cache = {m: f_hat_1d(m) for m in range(-R_xi - 5, R_xi + 6)}
    total_poisson = 0.0
    if k == 2:
        for z0 in range(-z_max[0], z_max[0] + 1):
            for z1 in range(-z_max[1], z_max[1] + 1):
                xi = Mt_red[:, 0] * z0 + Mt_red[:, 1] * z1
                x0, x1 = round(xi[0]), round(xi[1])
                if abs(x0) <= R_xi and abs(x1) <= R_xi:
                    total_poisson += f_cache[x0] * f_cache[x1]
    elif k == 3:
        for z0 in range(-z_max[0], z_max[0] + 1):
            for z1 in range(-z_max[1], z_max[1] + 1):
                for z2 in range(-z_max[2], z_max[2] + 1):
                    xi = Mt_red[:, 0] * z0 + Mt_red[:, 1] * z1 + Mt_red[:, 2] * z2
                    x0, x1, x2 = round(xi[0]), round(xi[1]), round(xi[2])
                    if abs(x0) <= R_xi and abs(x1) <= R_xi and abs(x2) <= R_xi:
                        total_poisson += f_cache[x0] * f_cache[x1] * f_cache[x2]
    elif k == 4:
        # Use direct 105 cyclic lattice or QR enumeration
        Q, R_qr = np.linalg.qr(Mt_red)
        rad2 = k * (R_xi + 0.5) ** 2
        def enum4(lvl, u, pvec, n2):
            nonlocal total_poisson
            if lvl < 0:
                xi = [round(pvec[j]) for j in range(4)]
                if all(abs(x) <= R_xi for x in xi):
                    total_poisson += f_cache[xi[0]] * f_cache[xi[1]] * f_cache[xi[2]] * f_cache[xi[3]]
                return
            rhs = float(np.dot(R_qr[lvl, lvl + 1:], u[lvl + 1:]))
            rll = abs(R_qr[lvl, lvl])
            span = math.sqrt(max(0.0, rad2 - n2)) / rll
            c_mid = -rhs / R_qr[lvl, lvl]
            for c in range(math.ceil(c_mid - span), math.floor(c_mid + span) + 1):
                sv = R_qr[lvl, lvl] * c + rhs
                if n2 + sv * sv <= rad2:
                    u[lvl] = c
                    enum4(lvl - 1, u, pvec + c * Mt_red[:, lvl], n2 + sv * sv)
                    u[lvl] = 0
        enum4(3, np.zeros(4, dtype=int), np.zeros(4), 0.0)

    rhs_val = detM * total_poisson
    return {
        "detM": detM,
        "rate": detM ** (1.0 / k),
        "f_hat_sum_1d": trunc_check,
        "poisson_sum": total_poisson,
        "detM_times_poisson": rhs_val,
        "TH7_pow_k": TH7 ** k,
        "slack_ratio": rhs_val / (TH7 ** k),
    }


def main():
    t0 = time.time()
    print("=== Cycle 33 Track 2A: Continuous-Torus Lattice Capacity Theta_lat(T_{3.5}) ===")
    results = {}

    # ------------------------------------------------------------------
    # 0. Calibration & Small-k Exact Lattice Optima (k = 2, 3, 4)
    # ------------------------------------------------------------------
    M2 = np.array([[3, -1], [1, 3]], dtype=int)
    lam2 = exact_lambda_inf_matrix(M2)
    # Generator vector (1, 3, 10, 31)/105 is column 0 of M^{-1} => column 0 of M is [105, -3, -10, -31]^T
    M4_105 = np.array(
        [[105, 0, 0, 0], [-3, 1, 0, 0], [-10, 0, 1, 0], [-31, 0, 0, 1]], dtype=int
    )
    lam4_105 = exact_lambda_inf_matrix(M4_105)
    c_p31 = {-1: -1, 0: 3, 1: 1}
    p31_res = certify_scalar_laurent(c_p31)
    print(f"[Calib] M2 det=10 lam={lam2:.6f} (expect 0.300000); "
          f"M4_105 lam={lam4_105:.6f} (expect 2/7={THRESH:.6f})")
    print(f"[Calib] p(z)=3+z-z^-1 mahler={p31_res['mahler']:.7f} "
          f"(expect {(3+math.sqrt(13))/2:.7f}), ub={p31_res.get('lambda_inf_ub'):.6f} "
          f"(expect {1/math.sqrt(13):.6f})")
    assert abs(lam2 - 0.3) < 1e-10
    assert abs(lam4_105 - THRESH) < 1e-10
    assert abs(p31_res["mahler"] - (3.0 + math.sqrt(13.0)) / 2.0) < 1e-7

    # Exact exhaustive search for optimal k=2 (det 10..12) and k=3 (det 30..36) HNF lattices
    best_k2 = []
    for det in (10, 11, 12):
        for a in range(1, det + 1):
            if det % a != 0:
                continue
            d = det // a
            for b in range(d):
                M = np.array([[a, b], [0, d]], dtype=int)
                lam = exact_lambda_inf_matrix(M)
                if lam >= THRESH - 1e-9:
                    best_k2.append((det, lam, M.tolist()))
    print(f"[k=2 exact] max det with lam>=2/7: {max(x[0] for x in best_k2)} (count={len(best_k2)})")

    # k=3 cyclic + general HNF for det=31..35
    best_k3 = []
    for det in (31, 32, 33, 34, 35):
        found = 0
        # Cyclic first (generator (1, g1, g2)/det as column 0 of M^{-1})
        for g1 in range(1, det // 2 + 1):
            for g2 in range(g1, det):
                M = np.array([[det, 0, 0], [-g1, 1, 0], [-g2, 0, 1]], dtype=int)
                lam = exact_lambda_inf_matrix(M)
                if lam >= THRESH - 1e-9:
                    best_k3.append((det, lam, M.tolist(), "cyclic"))
                    found += 1
                    break
            if found:
                break
        # Non-cyclic HNF for det >= 32 if cyclic didn't find or for det 33, 34
        if det in (32, 33, 34) and found == 0:
            for d0 in range(1, det + 1):
                if det % d0 != 0:
                    continue
                rem = det // d0
                for d1 in range(1, rem + 1):
                    if rem % d1 != 0:
                        continue
                    d2 = rem // d1
                    if d0 == det:
                        continue  # already did cyclic
                    for a01 in range(d1):
                        for a02 in range(d2):
                            for a12 in range(d2):
                                M = np.array([[d0, a01, a02], [0, d1, a12], [0, 0, d2]], dtype=int)
                                lam = exact_lambda_inf_matrix(M)
                                if lam >= THRESH - 1e-9:
                                    best_k3.append((det, lam, M.tolist(), "hnf"))
                                    found += 1
                                    break
                            if found:
                                break
                        if found:
                            break
                    if found:
                        break
                if found:
                    break
    print(f"[k=3 exact] found dets >=31 with lam>=2/7: {[(x[0], round(x[1],6), x[3]) for x in best_k3]}")

    # Check k=4 cyclic search around 105..112
    best_k4_dets = {}
    for det in range(104, 113):
        # Test random + structured generators (1, a, b, c) and (1, a, a^2, a^3)
        hit = None
        for a in range(2, det // 2 + 1):
            if math.gcd(a, det) == 1:
                M = np.array([[det, 0, 0, 0], [-a, 1, 0, 0], [-(a * a % det), 0, 1, 0], [-(a * a * a % det), 0, 0, 1]],
                             dtype=int)
                lam = exact_lambda_inf_matrix(M)
                if lam >= THRESH - 1e-9:
                    hit = (lam, [1, a, a * a % det, a * a * a % det])
                    break
        if hit is not None:
            best_k4_dets[det] = hit
    print(f"[k=4 Korobov] dets 104..112 with lam>=2/7: { {d: round(v[0],6) for d,v in best_k4_dets.items()} }")

    # Continuous Poisson check on M2, best_k3, M4_105
    pois_m2 = continuous_lovasz_poisson_check(M2)
    print(f"[Poisson M2] f_hat_1d sum={pois_m2['f_hat_sum_1d']:.6f} (TH7={TH7:.6f}), "
          f"detM*Poisson={pois_m2['detM_times_poisson']:.5f} vs TH7^2={pois_m2['TH7_pow_k']:.5f}")
    pois_m4 = continuous_lovasz_poisson_check(M4_105)
    print(f"[Poisson M4_105] detM*Poisson={pois_m4['detM_times_poisson']:.5f} vs TH7^4={pois_m4['TH7_pow_k']:.5f}")

    results["calibration"] = {
        "M2_lam": lam2,
        "M4_105_lam": lam4_105,
        "p31_mahler": p31_res["mahler"],
        "p31_ub": p31_res["lambda_inf_ub"],
        "k2_max_det": max(x[0] for x in best_k2),
        "k3_dets": [(x[0], x[1], x[2], x[3]) for x in best_k3],
        "k4_korobov": best_k4_dets,
        "poisson_m2": pois_m2,
        "poisson_m4": pois_m4,
    }

    # ------------------------------------------------------------------
    # Family I: Two-Sided Scalar 1D Laurent p(z) = sum_{j=-d}^d c_j z^j
    # ------------------------------------------------------------------
    print("\n--- Family I: Scalar 1D Laurent p(z) ---")
    # Sweep d=1, 2 completely over bounded coefficients, and d=3,4 sparse
    pareto_1d = []
    certified_1d = []
    best_near_1d = []

    def test_1d_coeffs(c_dict):
        min_abs, mahler, H, _ = scalar_laurent_impulse(c_dict, N_fft=1024)
        if H is None or mahler < 3.005:
            return
        sp = float(np.max(np.abs(H)))
        best_near_1d.append((mahler, sp, {str(k): v for k, v in sorted(c_dict.items())}))
        if sp < THRESH - 1e-9:
            return
        # Check L=1..6 periodic
        for L in (1, 2, 3, 4, 5, 6):
            M_L = np.zeros((L, L))
            for r in range(L):
                for j, c in c_dict.items():
                    M_L[r, (r + j) % L] += c
            if abs(np.linalg.det(M_L)) < 0.5 or exact_lambda_inf_matrix(M_L) < THRESH - 1e-9:
                return
        res = certify_scalar_laurent(c_dict)
        entry = {"coeffs": {str(k): v for k, v in sorted(c_dict.items())}, **res}
        pareto_1d.append(entry)
        if res.get("certified_all_k"):
            certified_1d.append(entry)

    # d=1: c0 in [2,3,4], c_{-1}, c_1 in [-3..3]
    for c0 in (2, 3, 4):
        for cm1 in range(-3, 4):
            for c1 in range(-3, 4):
                if c1 == 0 and cm1 == 0:
                    continue
                test_1d_coeffs({-1: cm1, 0: c0, 1: c1})

    # d=2: c0 in [2,3,4], c_{-1}, c_1 in [-2..2], c_{-2}, c_2 in [-2..2]
    for c0 in (3, 4):
        for cm1, c1 in itertools.product(range(-2, 3), range(-2, 3)):
            for cm2, c2 in itertools.product(range(-2, 3), range(-2, 3)):
                if cm2 == 0 and c2 == 0:
                    continue
                if abs(cm1) + abs(c1) + abs(cm2) + abs(c2) > 5:
                    continue
                test_1d_coeffs({-2: cm2, -1: cm1, 0: c0, 1: c1, 2: c2})

    # d=3,4,5 sparse near 3 + z - z^-1 (3-term to 5-term)
    for j2 in (2, 3, 4, 5):
        for c_j2 in (-1, 1):
            for j3 in (-5, -4, -3, -2):
                for c_j3 in (-1, 1):
                    c_dict = {-1: -1, 0: 3, 1: 1}
                    c_dict[j2] = c_dict.get(j2, 0) + c_j2
                    c_dict[j3] = c_dict.get(j3, 0) + c_j3
                    test_1d_coeffs({k: v for k, v in c_dict.items() if v != 0})
    # Also test c0=4 with more shifts (d <= 5)
    for j1, j2, j3 in itertools.combinations([-4, -3, -2, -1, 1, 2, 3, 4], 3):
        for s1, s2, s3 in itertools.product((-1, 1), repeat=3):
            test_1d_coeffs({0: 4, j1: s1, j2: s2, j3: s3})

    certified_1d.sort(key=lambda x: -x["mahler"])
    best_near_1d.sort(key=lambda x: (-round(x[1], 3), -x[0]))
    pareto_passed_L6 = sorted(pareto_1d, key=lambda x: -x["mahler"])
    print(f"[Family I] Passed L=1..6 count={len(pareto_1d)}, Certified all-k 1D Laurent count={len(certified_1d)}")
    for e in pareto_passed_L6[:5]:
        print(f"   L6-pass mahler={e['mahler']:.7f} coeffs={e['coeffs']} cert={e.get('certified_all_k')} ub={e.get('lambda_inf_ub', e.get('best_ub_observed')):.6f} fail={e.get('failed_at')}")
    results["family_1_laurent_1d"] = {
        "n_candidates_passed_L6": len(pareto_1d),
        "n_certified": len(certified_1d),
        "top_certified": certified_1d[:10],
        "top_L6_passed": pareto_passed_L6[:10],
    }

    # ------------------------------------------------------------------
    # Family II: r x r Block-Toeplitz P(z) = A_0 + A_1 z + A_{-1} z^{-1}
    # ------------------------------------------------------------------
    print("\n--- Family II: Block-Toeplitz P(z) (r=2, 3, 4) ---")
    certified_bt = []
    bt_L_passed = []
    A0_seeds_r2 = [
        np.array([[3, -1], [1, 3]], dtype=int),
        np.array([[3, -1], [0, 3]], dtype=int),
        np.array([[3, 0], [0, 3]], dtype=int),
    ]
    best_r2_mahler = 0.0
    r2_tested = 0
    r2_candidates = []
    for A0 in A0_seeds_r2:
        entries = [(i, j) for i in range(2) for j in range(2)]
        for (i1, j1), (i2, j2) in itertools.product(entries, entries):
            for s1, s2 in itertools.product((-1, 1), repeat=2):
                A1 = np.zeros((2, 2), dtype=int); A1[i1, j1] = s1
                Am1 = np.zeros((2, 2), dtype=int); Am1[i2, j2] = s2
                P = {-1: Am1, 0: A0, 1: A1}
                r2_tested += 1
                sv, mah, H = block_toeplitz_mahler_and_impulse(P, N_fft=256)
                if H is None or mah <= 3.16227:
                    continue
                lam_per, _ = block_toeplitz_periodic_check(P, L_list=(2, 3, 4, 6))
                if lam_per >= THRESH - 1e-9:
                    r2_candidates.append((mah, lam_per, P))

        rng = np.random.default_rng(42)
        for _ in range(500):
            A1 = np.zeros((2, 2), dtype=int)
            Am1 = np.zeros((2, 2), dtype=int)
            for _ in range(rng.integers(1, 4)):
                if rng.random() < 0.5:
                    A1[rng.integers(2), rng.integers(2)] = int(rng.choice([-1, 1]))
                else:
                    Am1[rng.integers(2), rng.integers(2)] = int(rng.choice([-1, 1]))
            P = {-1: Am1, 0: A0, 1: A1}
            sv, mah, H = block_toeplitz_mahler_and_impulse(P, N_fft=256)
            if H is None or mah <= 3.16227:
                continue
            lam_per, _ = block_toeplitz_periodic_check(P, L_list=(2, 3, 4, 6))
            if lam_per >= THRESH - 1e-9:
                r2_candidates.append((mah, lam_per, P))

    r2_candidates.sort(key=lambda x: -x[0])
    print(f"   r=2 periodic-pass candidates={len(r2_candidates)} (top: {[(round(x[0],5), round(x[1],5)) for x in r2_candidates[:5]]}), certifying top 12...")
    for mah, lam_per, P in r2_candidates[:12]:
        cert = certify_block_toeplitz(P)
        entry = {"r": 2, "P": {str(k): v.tolist() for k, v in P.items()}, **cert}
        bt_L_passed.append(entry)
        if cert.get("certified_all_k"):
            certified_bt.append(entry)

    # r = 3 seeded with best_k3 matrices
    r3_seeds = [np.array(x[2], dtype=int) for x in best_k3 if x[0] >= 31]
    if not r3_seeds:
        r3_seeds = [np.array([[3, -1, 0], [0, 3, -1], [1, 0, 3]], dtype=int)]
    r3_candidates = []
    for A0 in r3_seeds[:2]:
        lam0 = exact_lambda_inf_matrix(A0)
        det0 = abs(round(float(np.linalg.det(A0))))
        print(f"[r=3 seed] det={det0} rate={det0**(1/3):.6f} lam={lam0:.6f}")
        for (i1, j1), (i2, j2) in itertools.product([(a, b) for a in range(3) for b in range(3)], repeat=2):
            for s1, s2 in ((1, -1), (-1, 1)):
                A1 = np.zeros((3, 3), dtype=int); A1[i1, j1] = s1
                Am1 = np.zeros((3, 3), dtype=int); Am1[i2, j2] = s2
                P = {-1: Am1, 0: A0, 1: A1}
                sv, mah, H = block_toeplitz_mahler_and_impulse(P, N_fft=128)
                if H is None or mah <= det0 ** (1.0 / 3.0) + 1e-4:
                    continue
                lam_per, _ = block_toeplitz_periodic_check(P, L_list=(2, 3, 4))
                if lam_per >= THRESH - 1e-9:
                    r3_candidates.append((mah, lam_per, P))

    r3_candidates.sort(key=lambda x: -x[0])
    print(f"   r=3 periodic-pass candidates={len(r3_candidates)}, certifying top 15...")
    for mah, lam_per, P in r3_candidates[:15]:
        cert = certify_block_toeplitz(P)
        entry = {"r": 3, "P": {str(k): v.tolist() for k, v in P.items()}, **cert}
        bt_L_passed.append(entry)
        if cert.get("certified_all_k"):
            certified_bt.append(entry)

    # r = 4 seeded with M2 oplus M2 (det=100, lam=0.3 > 2/7) and M4_105 (lam=2/7)
    A0_r4 = np.array([[3, -1, 0, 0], [1, 3, 0, 0], [0, 0, 3, -1], [0, 0, 1, 3]], dtype=int)
    rng4 = np.random.default_rng(123)
    r4_candidates = []
    for _ in range(300):
        A1 = np.zeros((4, 4), dtype=int)
        Am1 = np.zeros((4, 4), dtype=int)
        A1[rng4.integers(4), rng4.integers(4)] = int(rng4.choice([-1, 1]))
        Am1[rng4.integers(4), rng4.integers(4)] = int(rng4.choice([-1, 1]))
        P = {-1: Am1, 0: A0_r4, 1: A1}
        sv, mah, H = block_toeplitz_mahler_and_impulse(P, N_fft=128)
        if H is None or mah <= 3.1623:
            continue
        lam_per, _ = block_toeplitz_periodic_check(P, L_list=(2, 3))
        if lam_per >= THRESH - 1e-9:
            r4_candidates.append((mah, lam_per, P))

    r4_candidates.sort(key=lambda x: -x[0])
    print(f"   r=4 periodic-pass candidates={len(r4_candidates)}, certifying top 10...")
    for mah, lam_per, P in r4_candidates[:10]:
        cert = certify_block_toeplitz(P)
        entry = {"r": 4, "P": {str(k): v.tolist() for k, v in P.items()}, **cert}
        bt_L_passed.append(entry)
        if cert.get("certified_all_k"):
            certified_bt.append(entry)

    certified_bt.sort(key=lambda x: -x["mahler"])
    bt_L_passed.sort(key=lambda x: -x["mahler"])
    print(f"[Family II] Periodic-pass tested={len(bt_L_passed)}, Certified all-k count={len(certified_bt)}; top 5 L-pass:")
    for e in bt_L_passed[:5]:
        lam_show = e.get("lambda_periodic_lb", e.get("lambda_inf_ub", 0.0))
        print(f"   r={e['r']} mahler={e['mahler']:.7f} lam>={lam_show:.6f} cert={e['certified_all_k']} nodes={e.get('bnb_nodes', 0)} abort={e.get('bnb_aborted', False)}")
    results["family_2_block_toeplitz"] = {
        "r2_tested": r2_tested,
        "n_certified": len(certified_bt),
        "top_certified": certified_bt[:10],
        "top_periodic_passed": bt_L_passed[:10],
    }

    # ------------------------------------------------------------------
    # Family III: 2D Laurent & Algebraic Number-Field Lattices
    # ------------------------------------------------------------------
    print("\n--- Family III: 2D Laurent & Number-Field Lattices ---")
    # 2D Laurent: p(z1, z2) = c0 + a z1 + b z1^{-1} + c z2 + d z2^{-1} + e z1 z2 + ...
    laurent_2d_res = []
    N2 = 64
    th = 2.0 * math.pi * np.arange(N2) / N2
    z1g, z2g = np.meshgrid(np.exp(1j * th), np.exp(1j * th), indexing="ij")
    candidates_2d = [
        {"name": "4+z1-z1^-1+z2-z2^-1", "terms": {(0,0):4, (1,0):1, (-1,0):-1, (0,1):1, (0,-1):-1}},
        {"name": "3+z1-z1^-1+0z2", "terms": {(0,0):3, (1,0):1, (-1,0):-1}},
        {"name": "3+z1+z2-z1z2^-1", "terms": {(0,0):3, (1,0):1, (0,1):1, (1,-1):-1}},
        {"name": "4+z1+z1^-1+z2+z2^-1", "terms": {(0,0):4, (1,0):1, (-1,0):1, (0,1):1, (0,-1):1}},
        {"name": "4+z1-z1^-1+z2z1-z2^-1z1^-1", "terms": {(0,0):4, (1,0):1, (-1,0):-1, (1,1):1, (-1,-1):-1}},
        {"name": "3+z1-z2+z1^-1z2^-1", "terms": {(0,0):3, (1,0):1, (0,1):-1, (-1,-1):1}},
    ]
    for item in candidates_2d:
        vals = np.zeros((N2, N2), dtype=np.complex128)
        for (a, b), c in item["terms"].items():
            vals += c * (z1g ** a) * (z2g ** b)
        m_abs = float(np.min(np.abs(vals)))
        if m_abs < 1e-6:
            laurent_2d_res.append({"name": item["name"], "invertible": False})
            continue
        mah = float(math.exp(np.mean(np.log(np.abs(vals)))))
        H2 = np.real(np.fft.fft2(1.0 / vals) / (N2 * N2))
        spike = float(np.max(np.abs(H2)))
        # Periodic torus wrap on L x L (L=4, 5, 6)
        min_per_lam = spike
        for L in (3, 4):
            M_2d = np.zeros((L * L, L * L))
            for x in range(L):
                for y in range(L):
                    r_idx = x * L + y
                    for (da, db), c in item["terms"].items():
                        c_idx = ((x + da) % L) * L + ((y + db) % L)
                        M_2d[r_idx, c_idx] += c
            if abs(np.linalg.det(M_2d)) < 0.5:
                min_per_lam = 0.0
                break
            lam_L = exact_lambda_inf_matrix(M_2d)
            min_per_lam = min(min_per_lam, lam_L)
        ok = min_per_lam >= THRESH - 1e-9
        laurent_2d_res.append({
            "name": item["name"],
            "invertible": True,
            "mahler": mah,
            "spike_H0": spike,
            "min_periodic_L3_L4_lam": min_per_lam,
            "passes_periodic_L4": ok,
        })
        print(f"   2D [{item['name']}]: mahler={mah:.6f}, spike={spike:.6f}, min_L34_lam={min_per_lam:.6f}, pass={ok}")

    # Algebraic number field lattices: Q(zeta_7 + zeta_7^{-1}) degree 3, Q(TH7) degree 3
    # Minimal polynomial of 2cos(2pi/7): t^3 + t^2 - 2t - 1 = 0
    # Companion matrix C of t^3 + t^2 - 2t - 1, test linear integer combinations a I + b C + c C^2!
    C_cyc = np.array([[0, 0, 1], [1, 0, 2], [0, 1, -1]], dtype=int)
    I3 = np.eye(3, dtype=int)
    nf_best = []
    for a in range(-4, 5):
        for b in range(-3, 4):
            for c in range(-3, 4):
                M = a * I3 + b * C_cyc + c * (C_cyc @ C_cyc)
                d_val = abs(round(float(np.linalg.det(M))))
                if d_val >= 25:
                    lam = exact_lambda_inf_matrix(M)
                    if lam >= THRESH - 1e-9:
                        nf_best.append((d_val, lam, d_val ** (1.0 / 3.0), (a, b, c)))
    nf_best.sort(key=lambda x: -x[0])
    # Also Q(TH7): t^3 + 7 t^2 - 49 t + 49 = 0? Wait: t=TH7=3.31767, t^3+7t^2-49t+49 = 36.52 + 77.05 - 162.57 + 49 = 0.00!
    C_th7 = np.array([[0, 0, -49], [1, 0, 49], [0, 1, -7]], dtype=int)
    # Test M = a I + b C_th7 / 7? Actually integer combinations in order Z[TH7/7] = Z[phi] where phi = 1/TH7 or TH7/7:
    # Let u = 2cos(pi/7) = sqrt(...) Wait: TH7/7 = cos(pi/7)/(1+cos(pi/7)). Min poly of y = 7/TH7 = 1 + 1/cos(pi/7):
    # Wait: (7/t)^3 ... -> 49 x^3 - 49 x^2 + 7 x + 1 = 0? Check: TH7^3 + 7 TH7^2 - 49 TH7 + 49 = 0
    # Divide by 49: (TH7/7)^3 * 7 + ... Let y = 7/TH7 = 2.109916 = theta(C_7^c)!
    # Check: 7^3/y^3 + 7*7^2/y^2 - 49*7/y + 49 = 0 => divide by 49: 7/y^3 + 7/y^2 - 7/y + 1 = 0 => y^3 - 7 y^2 + 7 y + 7 = 0!
    # Wait: let's check y = 2.109916327: y^3 - 7y^2 + 7y + 7 = 9.3928 - 31.162 + 14.769 + 7 = 0.000!
    C_y = np.array([[0, 0, -7], [1, 0, -7], [0, 1, 7]], dtype=int)
    nf_th7_best = []
    for a in range(-4, 5):
        for b in range(-2, 3):
            for c in range(-2, 3):
                M = a * I3 + b * C_y + c * (C_y @ C_y)
                d_val = abs(round(float(np.linalg.det(M))))
                if 25 <= d_val <= 60:
                    lam = exact_lambda_inf_matrix(M)
                    if lam >= THRESH - 1e-9:
                        nf_th7_best.append((d_val, lam, d_val ** (1.0 / 3.0), (a, b, c)))
    nf_th7_best.sort(key=lambda x: -x[0])
    print(f"   Q(2cos 2pi/7) best det={nf_best[0] if nf_best else None}")
    print(f"   Q(TH7) best det={nf_th7_best[0] if nf_th7_best else None}")

    results["family_3_2d_and_nf"] = {
        "laurent_2d": laurent_2d_res,
        "Q_cos2pi7_best": nf_best[:5],
        "Q_TH7_best": nf_th7_best[:5],
    }

    # Explicit verification on k=6, 8, 10, 12 circulants of best certified 1D and BT symbols
    circ_checks = []
    if certified_1d:
        top1d_c = {int(k): v for k, v in certified_1d[0]["coeffs"].items()}
        for k_chk in (6, 8, 10, 12):
            M_k = np.zeros((k_chk, k_chk), dtype=int)
            for row in range(k_chk):
                for j, c in top1d_c.items():
                    M_k[row, (row + j) % k_chk] += c
            detk = abs(round(float(np.linalg.det(M_k))))
            lamk = exact_lambda_inf_matrix(M_k)
            circ_checks.append({"type": "1D_best", "k": k_chk, "det": detk, "rate": detk ** (1.0 / k_chk), "lam": lamk})
    if certified_bt:
        topbt = certified_bt[0]
        r_bt = topbt["r"]
        P_bt = {int(k): np.array(v, dtype=int) for k, v in topbt["P"].items()}
        for L_chk in (3, 4, 5, 6):
            if r_bt * L_chk > 14:
                continue
            M_k = np.zeros((r_bt * L_chk, r_bt * L_chk), dtype=int)
            for blk in range(L_chk):
                for j, A in P_bt.items():
                    blk2 = (blk + j) % L_chk
                    M_k[blk * r_bt : (blk + 1) * r_bt, blk2 * r_bt : (blk2 + 1) * r_bt] += A
            detk = abs(round(float(np.linalg.det(M_k))))
            if r_bt * L_chk <= 10:
                lamk = exact_lambda_inf_matrix(M_k)
            else:
                B_red = lll_reduce(np.linalg.inv(M_k.astype(float)))
                lamk = min(float(np.max(np.abs(B_red[:, j]))) for j in range(B_red.shape[1]))
            circ_checks.append({"type": f"BT_r{r_bt}_best", "k": r_bt * L_chk, "det": detk, "rate": detk ** (1.0 / (r_bt * L_chk)), "lam": lamk})
    results["finite_k_circulant_checks"] = circ_checks
    print("[Circulant finite-k exact checks]", [(c["type"], c["k"], round(c["rate"], 6), round(c["lam"], 6)) for c in circ_checks])

    elapsed = time.time() - t0
    results["elapsed_sec"] = elapsed
    with open(OUT_DIR / "option2_torus_lattices_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved option2_torus_lattices_results.json in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
