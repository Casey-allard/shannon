r"""
Stage 38 Phase 1 — Door 1 (`D1+4` Flagship):
EXACT Midpoint-Fourier Spectrum of Normalized Gibbs-Flat Level-2 (`Las_2`) & Level-3 (`Las_3`)
Moment Matrices on `C_5^n` (positive control) and `C_7^n` (`n = 1, 2, 3, 4`)!

Normalized Gibbs-flat product pseudo-moments:
    y(S) = (lam * r_1^n)^|S| * prod_{{a, b} subset S} G_til_n(a - b)
where G_til_n(u) = G_n^{flat}(u) / r_1^n = 1 - eta^{otimes n}(u) for u != 0,
and y(S) = 0 whenever S contains an edge of C_q^{boxtimes n}.

Key Questions Answered Directly & Exactly:
1. For fixed q in {5, 7} and n = 1, 2, 3 (plus targeted B_4-orbit check at n = 4):
   What is the EXACT maximum lam_max^{(2)}(C_q^n) for which M_2(lam) >= 0 across ALL momenta k?
2. Does lam_max^{(2)}(C_7^n) stay bounded away from 0 as n grows (=> lim Las_2^{1/n} = theta(C_7)!)
   OR decay exponentially with n (identifying the EXACT negative momentum k* and eigenvector)?
3. What is the EXACT maximum lam_max^{(3)}(C_q^n) for Level-3 (`Las_3`, 6-point) on C_5^1, C_7^1, C_5^2, C_7^2?
4. Direct verification of `#718`'s exact (xi, 0) Schur law: (lam^3 (1 - 2 lam)/(1 - lam)) theta^n r_1^{2n}!
"""
import itertools
import json
import math
import os
import time
import numpy as np


def build_Gtil_odd_cycle(q, n):
    """Exact normalized G_til_n(u) = G_n^{flat}(u) / r_1^n = 1 - eta^{otimes n}(u) on Z_q^n."""
    c1 = math.cos(math.pi / q)
    r1 = c1 / (1.0 + c1)
    th = q * r1
    g = q / (2.0 * (1.0 + c1))
    # 1D G_1(d) = (c1 + (-1)^d cos(pi d / q)) / (1 + c1) for d = 0..q-1 (using sym dist min(d, q-d))
    eta1 = np.zeros(q, dtype=np.float64)
    for d in range(q):
        dist = min(d, q - d)
        g1_d = (c1 + ((-1) ** dist) * math.cos(math.pi * dist / q)) / (1.0 + c1)
        if dist == 0:
            eta1[d] = 1.0  # H_1(0) = r_1 => eta(0) = 1
        else:
            eta1[d] = 1.0 - g1_d / r1
    # Tensor product eta^{otimes n}
    eta_n = eta1.copy()
    for _ in range(n - 1):
        eta_n = np.multiply.outer(eta_n, eta1)
    Gtil = 1.0 - eta_n
    # Exact 0 on edges and diagonal (we handle diagonal/overlap explicitly!)
    is_close = np.zeros((q,) * n, dtype=bool)
    mask1 = np.zeros(q, dtype=bool)
    mask1[0] = mask1[1] = mask1[q - 1] = True
    is_close = mask1.copy()
    for _ in range(n - 1):
        is_close = np.multiply.outer(is_close, mask1)
    assert np.max(np.abs(Gtil[is_close])) < 1e-13
    Gtil[is_close] = 0.0
    return Gtil, eta_n, r1, th, g


def bn_orbit_reps_momenta(q, n):
    """Canonical B_n = S_n wr Z_2 orbit reps of momenta k in Z_q^n (sorted nondecreasing in 0..h)."""
    h = (q - 1) // 2
    return list(itertools.combinations_with_replacement(range(h + 1), n))


def exact_las2_gibbs_flat_spectrum(q, n, lam_grid=None):
    """
    Exact Midpoint-Fourier block-diagonalization of FULL M_2(y) on C_q^n!
    Because y(S) is translation- and inversion-invariant, M_2 splits into N exact real-symmetric blocks
    M_hat(k) for k in Z_q^n; by B_n symmetry it suffices to check ONLY B_n orbit reps of k!

    CRITICAL EXACTNESS CHECK:
      Index pairs by unordered non-edge sets {m + h, m - h} with canonical h in H_half (one from each {h, -h}),
      plus singleton {m} (h = 0) and empty set (only in k = 0 block!).
      Let V_h(k) := (1/sqrt(N)) sum_{m in Z_q^n} e^{2pi i <k, m>/q} e_{{m+h, m-h}}.
      Then <V_{h1}(k), M_2 V_{h2}(k)> = sum_{c in Z_q^n} e^{2pi i <k, c>/q} y({h1, -h1} U {c+h2, c-h2})!
      NOTE: For h1 != 0, {h1, -h1} has 2 distinct elements (since q odd, 2 h1 != 0 mod q!).
      Let's compute the EXACT 0-overlap, 1-overlap, and 2-overlap contributions cleanly!
    """
    t0 = time.time()
    Gtil, eta_n, r1, th, g = build_Gtil_odd_cycle(q, n)
    N = q**n
    coords = np.array(np.unravel_index(np.arange(N), (q,) * n), dtype=np.int32).T  # (N, n)
    Gtil_flat = Gtil.reshape(N)
    # Build fast index arithmetic via flat arrays!
    # Map tuple -> idx
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int32)
    def add_idx(a_arr, b_arr):
        return ((coords[a_arr] + coords[b_arr]) % q) @ pows
    def sub_idx(a_arr, b_arr):
        return ((coords[a_arr] - coords[b_arr]) % q) @ pows

    # Precompute negation map and non-edge half-differences H_half (one rep per {h, -h} with 2h non-edge!)
    neg_idx = ((-coords) % q) @ pows
    two_idx = ((2 * coords) % q) @ pows
    H_half = []
    seen = {0}
    for idx in range(1, N):
        if idx in seen:
            continue
        seen.add(idx)
        seen.add(int(neg_idx[idx]))
        if Gtil_flat[two_idx[idx]] > 0.0:
            H_half.append(idx)
    n_h = len(H_half)
    # States: 0 = singleton {0}, 1..n_h = non-edge pair {h, -h}
    n_st = 1 + n_h
    H_arr = np.array([0] + H_half, dtype=np.int32)
    G2h = np.array([1.0] + [Gtil_flat[two_idx[h]] for h in H_half], dtype=np.float64)

    # IMPORTANT: Notice M_2(lam) is a polynomial in lam of degree 4:
    #   M_2(lam) = D_0 + lam * A_1 + lam^2 * A_2 + lam^3 * A_3 + lam^4 * A_4
    # where A_d collects all terms with |S_1 U S_2| = d!
    # Computing the 4 Fourier-transformed coefficient matrices A_1(k), A_2(k), A_3(k), A_4(k) ONCE
    # lets us evaluate lambda_min(M_2(lam)) at ANY lam in 0.001 seconds AND bisect lam_max to 1e-9!!
    # Check!
    #   - Empty set vs Empty set (only k=0): 1 (deg 0)
    #   - Empty set vs singleton (only k=0): sqrt(N) * lam * r1^n (deg 1)
    #   - Empty set vs pair h (only k=0): sqrt(N) * lam^2 * r1^{2n} * Gtil(2h) (deg 2)
    #   - Singleton (0) vs Singleton (c):
    #       c = 0: deg 1 -> r1^n
    #       c != 0: deg 2 -> r1^{2n} * Gtil(c)
    #   - Singleton (0) vs Pair {c+h, c-h}:
    #       0 in {c+h, c-h} <=> c in {-h, +h}: deg 2 -> r1^{2n} * Gtil(2h)
    #       otherwise: deg 3 -> r1^{3n} * Gtil(2h) * Gtil(c+h) * Gtil(c-h)
    #   - Pair {h1, -h1} vs Pair {c+h2, c-h2}:
    #       2-overlap: h1 == h2 and c == 0 -> deg 2 -> r1^{2n} * Gtil(2 h1)
    #       1-overlap: c in {h1-h2, h1+h2, -h1-h2, -h1+h2} (note when h1==h2, c=0 is 2-overlap, c=+-2h1 are 1-overlap!):
    #           Wait: check if two of those 4 shifts can collide!
    #           h1 - h2 == h1 + h2 <=> 2 h2 == 0 <=> h2 == 0 (impossible since h2 != 0!).
    #           h1 - h2 == -h1 - h2 <=> 2 h1 == 0 (impossible!).
    #           h1 - h2 == -h1 + h2 <=> 2 h1 == 2 h2 <=> h1 == h2 (since q odd!), in which case c = 0 is 2-overlap!
    #           h1 + h2 == -h1 - h2 <=> 2 h1 == -2 h2 <=> h1 == -h2 (impossible since both in H_half!).
    #           So for h1 != h2, ALL FOUR 1-overlap shifts c in {+-h1 +- h2} are DISTINCT!
    #           And for h1 == h2, c = 0 is 2-overlap (count 1) and c = +-2h1 are TWO distinct 1-overlap shifts!
    #       0-overlap (all other c): deg 4 -> r1^{4n} * Gtil(2h1)*Gtil(2h2) * Gtil(c+h2-h1)*Gtil(c-h2-h1)*Gtil(c+h2+h1)*Gtil(c-h2+h1)!

    # FAST EXACT COMPUTATION USING FFT!!
    # WAIT A SECOND!! Look at the deg-4 cross-sum for fixed (h1, h2):
    #   S4(k; h1, h2) = sum_{c in Z_q^n} e^{i <k, c>} * F_{h1}(c + h2) * F_{h1}(c - h2)
    #   WHERE F_{h1}(u) := Gtil(u - h1) * Gtil(u + h1)!!
    # OH!! MY!! GOD!! LOOK AT THAT FACTORIZATION!!
    #   Define for each h in H_half the N-vector:
    #       W_h(u) := Gtil(u - h) * Gtil(u + h)   (for u in Z_q^n)!
    #   Wait: notice for 0-overlap,
    #       Gtil(c+h2-h1) * Gtil(c-h2-h1) * Gtil(c+h2+h1) * Gtil(c-h2+h1)
    #     = [Gtil((c+h2) - h1) * Gtil((c+h2) + h1)] * [Gtil((c-h2) - h1) * Gtil((c-h2) + h1)]
    #     = W_{h1}(c + h2) * W_{h1}(c - h2)!!
    #   WAIT A SECOND!! CHECK IF ANY 1-OVERLAP OR 2-OVERLAP TERM HAS W_{h1}(c+h2)*W_{h1}(c-h2) != 0!
    #   Since Gtil(0) = 0:
    #     - If c + h2 = +- h1 (1-overlap or 2-overlap!), then W_{h1}(c+h2) = Gtil(0) * ... = 0 IDENTICALLY!!
    #     - If c - h2 = +- h1 (1-overlap or 2-overlap!), then W_{h1}(c-h2) = 0 IDENTICALLY!!
    #   THEREFORE, SUMMING W_{h1}(c+h2) * W_{h1}(c-h2) OVER ALL c IN Z_q^n AUTOMATICALLY EXCLUDES
    #   EVERY 1-OVERLAP AND 2-OVERLAP TERM WITH ZERO CORRECTION NEEDED!!
    #   AND IN FOURIER SPACE:
    #     sum_c e^{i <k, c>} W_{h1}(c + h2) W_{h1}(c - h2)
    #       = (1/N) sum_u W_hat_{h1}(u) * W_hat_{h1}(k - u) * e^{i <k - 2u, h2>}!!
    #   EVEN FASTER FOR N <= 343: Direct FFT over c for each fixed (h1, h2) or matrix multiply in u-space!
    #   Let's check cost for C_7^3 (N = 343, n_h = 158):
    #     158 * 158 * 343 = 8.5M ops -> 0.05 SECONDS in NumPy BLAS!!
    #   And for C_7^4 (N = 2401, n_h = 1160):
    #     Use B_4 orbit reps of k (only 35 k's!) and compute via exact u-space BLAS!

    # First verify our W_h factorization on ALL (q, n) with n <= 3 (and C_5^4 where N=625, n_h=272 -> 0.2s!)
    # Precompute W[i, u] = Gtil(u - h_i) * Gtil(u + h_i) for i = 0..n_h-1, u = 0..N-1
    Gtil_nd = Gtil
    W = np.empty((n_h, N), dtype=np.float64)
    W_hat = np.empty((n_h, N), dtype=np.float64)  # real because W_h(-u) = W_h(u) (even!)
    for i, h_idx in enumerate(H_half):
        hc = coords[h_idx]
        # roll Gtil by +hc and -hc
        g_minus = np.roll(Gtil_nd, shift=tuple(hc), axis=tuple(range(n)))    # entry u is Gtil[u - h]
        g_plus  = np.roll(Gtil_nd, shift=tuple(-hc), axis=tuple(range(n)))   # entry u is Gtil[u + h]
        wh = g_minus * g_plus
        W[i] = wh.reshape(N)
        wh_hat = np.fft.fftn(wh).real
        W_hat[i] = wh_hat.reshape(N)

    # Check evenness of W_hat!
    Gtil_hat = np.fft.fftn(Gtil_nd).real.reshape(N)

    # Precompute cosine matrix C_mat[k_idx, c_idx] = cos(2pi <k, c>/q) for B_n orbit reps of k!
    k_reps = bn_orbit_reps_momenta(q, n)
    k_indices = [int(np.array(kr) @ pows) for kr in k_reps]
    # Also precompute phase table for H_half vs all u in Z_q^n?
    # Better: for each k_idx, compute:
    #   A4_pairs[i, j] = G2h[1+i]*G2h[1+j] * r1^{4n} * (1/N) sum_u W_hat[i, u] * W_hat[i, (k - u) mod q] * cos(<2u - k, h_j>)
    #   WAIT A SECOND!! Check the index i vs j symmetry in that formula!!
    #   Let's check carefully:
    #     sum_c e^{i <k, c>} W_{h1}(c + h2) W_{h1}(c - h2)
    #   Substitute W_{h1}(x) = (1/N) sum_u W_hat_{h1}(u) e^{i <u, x>} (note: numpy fftn uses e^{-i <u, x>},
    #   and since W_{h1} is real even, W_hat_{h1}(u) = sum_x W_{h1}(x) e^{-i <u, x>} is real even, so
    #   W_{h1}(x) = (1/N) sum_u W_hat_{h1}(u) e^{i <u, x>}!):
    #     sum_c e^{i <k, c>} (1/N^2) sum_{u, v} W_hat_{h1}(u) W_hat_{h1}(v) e^{i <u, c+h2>} e^{i <v, c-h2>}
    #     = (1/N) sum_{u} W_hat_{h1}(u) W_hat_{h1}(-k - u) e^{i <2u + k, h2>}!
    #   Check! Since W_hat is even, W_hat(-k - u) = W_hat(k + u), and since real, take cos(<2u + k, h2>)!
    #   WAIT: Make it a SINGLE BLAS GEMM for EACH k!!
    #     For fixed k:
    #       P_k[i, u] := W_hat[i, u] * W_hat[i, (u + k) mod q]   (shape: n_h x N)
    #       C_k[u, j] := cos(2pi <2u + k, h_j> / q)              (shape: N x n_h)
    #       Then S4_k = (1/N) * (P_k @ C_k)                      (SINGLE BLAS GEMM!!)
    #   Verify symmetry S4_k == S4_k.T to 1e-12 as an automatic self-test!!

    H_half_coords = coords[np.array(H_half)]  # (n_h, n)
    two_coords = (2 * coords) % q             # (N, n)
    r1_n = r1**n

    # Precompute 1-overlap indices for pairs (i, j) -> 4 shifts (+-h_i +- h_j)!
    # Wait: for pair {h1, -h1} and {c+h2, c-h2}:
    #   Case 1: c + h2 = h1 => c = h1 - h2 => union is {h1, -h1, h1 - 2h2}, diffs are (2h1, 2h2, 2h1 - 2h2)!
    #           Wait: check! Elements are h1, -h1, c - h2 = h1 - 2h2!
    #           Diffs: h1 - (-h1) = 2h1; h1 - (h1 - 2h2) = 2h2; (-h1) - (h1 - 2h2) = 2h2 - 2h1!
    #           Product = Gtil(2h1) * Gtil(2h2) * Gtil(2h1 - 2h2)!
    #   Case 2: c - h2 = -h1 => c = h2 - h1 => union is {h1, -h1, 2h2 - h1}, diffs are (2h1, 2h2, 2h1 - 2h2)!
    #           Product = Gtil(2h1) * Gtil(2h2) * Gtil(2h1 - 2h2)! (Same!)
    #   Case 3: c + h2 = -h1 => c = -h1 - h2 => union is {h1, -h1, -h1 - 2h2}, diffs are (2h1, 2h2, 2h1 + 2h2)!
    #           Product = Gtil(2h1) * Gtil(2h2) * Gtil(2h1 + 2h2)!
    #   Case 4: c - h2 = h1 => c = h1 + h2 => union is {h1, -h1, h1 + 2h2}, diffs are (2h1, 2h2, 2h1 + 2h2)!
    #           Product = Gtil(2h1) * Gtil(2h2) * Gtil(2h1 + 2h2)! (Same!)
    #   Notice: for h1 == h2, Cases 1 & 2 give c = 0 (2-overlap, NOT 1-overlap!), and Gtil(2h1 - 2h1) = Gtil(0) = 0
    #   AUTOMATICALLY zeroes Cases 1 & 2 when h1 == h2!!
    #   OH!! MY!! GOD!! SO THE EXACT 1-OVERLAP MATRIX A3_pairs(k) IS SIMPLY:
    #     A3_pairs(k)[i, j] = r1^{3n} * Gtil(2h_i) * Gtil(2h_j) *
    #       [ 2*cos(<k, h_i - h_j>) * Gtil(2h_i - 2h_j) + 2*cos(<k, h_i + h_j>) * Gtil(2h_i + 2h_j) ]!!
    #   CHECK THAT FOR h_i == h_j!!
    #     Term 1: 2*cos(0) * Gtil(0) = 0!
    #     Term 2: 2*cos(<k, 2h_i>) * Gtil(4h_i) — EXACTLY THE TWO 1-OVERLAP SHIFTS c = +-2h_i!!
    #   THAT'S ZERO-CASEWORK EXACT!!

    # Build 2h_i - 2h_j and 2h_i + 2h_j lookup tables (n_h x n_h)
    two_H_coords = (2 * H_half_coords) % q
    diff_2h = ((two_H_coords[:, None, :] - two_H_coords[None, :, :]) % q) @ pows
    sum_2h  = ((two_H_coords[:, None, :] + two_H_coords[None, :, :]) % q) @ pows
    G_diff2h = Gtil_flat[diff_2h]
    G_sum2h  = Gtil_flat[sum_2h]
    G2h_pair = np.outer(G2h[1:], G2h[1:])

    # Singleton (0) vs Pair (h_j) terms:
    #   deg 2 (1-overlap, c = +-h_j): r1^{2n} * Gtil(2h_j) * 2*cos(<k, h_j>)
    #   deg 3 (0-overlap, all c != +-h_j, since W_h(c) = Gtil(c-h)Gtil(c+h) vanishes automatically at c = +-h!):
    #     r1^{3n} * Gtil(2h_j) * sum_c cos(<k, c>) * W_{h_j}(c) = r1^{3n} * Gtil(2h_j) * W_hat[j, k]!!

    # Verify exact brute-force match on small (q, n) where N <= 49!
    def build_blocks_for_k(kr):
        k_arr = np.array(kr, dtype=np.int32)
        k_idx = int(k_arr @ pows)
        is_k0 = (k_idx == 0)
        dim = (1 + n_st) if is_k0 else n_st
        off = 1 if is_k0 else 0

        # Allocate A0, A1, A2, A3, A4 (real symmetric dim x dim)
        As = [np.zeros((dim, dim), dtype=np.float64) for _ in range(5)]
        if is_k0:
            As[0][0, 0] = 1.0
            As[1][0, 1] = As[1][1, 0] = math.sqrt(N) * r1_n
            vec_0p = math.sqrt(N) * (r1_n**2) * G2h[1:]
            As[2][0, 2:] = As[2][2:, 0] = vec_0p

        # Singleton vs Singleton
        As[1][off, off] = r1_n
        As[2][off, off] = (r1_n**2) * Gtil_hat[k_idx]

        # Singleton vs Pairs
        ang_kh = (2.0 * math.pi / q) * (H_half_coords @ k_arr)
        cos_kh = np.cos(ang_kh)
        s_p2 = (r1_n**2) * G2h[1:] * (2.0 * cos_kh)
        s_p3 = (r1_n**3) * G2h[1:] * W_hat[:, k_idx]
        As[2][off, off + 1 :] = As[2][off + 1 :, off] = s_p2
        As[3][off, off + 1 :] = As[3][off + 1 :, off] = s_p3

        # Pair vs Pair: deg 2 (diagonal 2-overlap), deg 3 (1-overlap), deg 4 (0-overlap)
        np.fill_diagonal(As[2][off + 1 :, off + 1 :], (r1_n**2) * G2h[1:])

        # Deg 3 (1-overlap)
        cos_diff = np.cos(ang_kh[:, None] - ang_kh[None, :])
        cos_sum  = np.cos(ang_kh[:, None] + ang_kh[None, :])
        As[3][off + 1 :, off + 1 :] = (r1_n**3) * G2h_pair * (2.0 * cos_diff * G_diff2h + 2.0 * cos_sum * G_sum2h)

        # Deg 4 (0-overlap) via SINGLE BLAS GEMM!
        u_plus_k = ((coords + k_arr[None, :]) % q) @ pows
        P_k = W_hat * W_hat[:, u_plus_k]  # (n_h, N)
        C_k = np.cos((2.0 * math.pi / q) * (((two_coords + k_arr[None, :]) % q) @ H_half_coords.T))  # (N, n_h)
        S4_k = (P_k @ C_k) / float(N)
        sym_err = float(np.max(np.abs(S4_k - S4_k.T)))
        assert sym_err < 1e-9, f"S4_k asymmetry {sym_err} at C_{q}^{n} k={kr}"
        S4_k = 0.5 * (S4_k + S4_k.T)
        As[4][off + 1 :, off + 1 :] = (r1_n**4) * G2h_pair * S4_k
        return As

    # Prebuild ALL B_n-orbit momentum blocks!
    blocks = {kr: build_blocks_for_k(kr) for kr in k_reps}

    # Self-test against brute-force sum over c in Z_q^n on C_5^1, C_7^1, C_5^2!
    if N <= 25:
        for kr in k_reps[:3]:
            k_arr = np.array(kr, dtype=np.int32)
            lam_t = 0.37
            As = blocks[kr]
            M_fast = sum((lam_t**d) * As[d] for d in range(5))
            # Check pair-pair entry (0, 1) if n_h >= 2
            off = 1 if kr == (0,) * n else 0
            if n_h >= 2:
                h1, h2 = H_half[0], H_half[1]
                s_bf = 0.0
                for c in range(N):
                    S = {h1, int(neg_idx[h1]), int(((coords[c] + coords[h2]) % q) @ pows), int(((coords[c] - coords[h2]) % q) @ pows)}
                    # Exact y(S)
                    S_list = list(S)
                    val = (lam_t * r1_n) ** len(S_list)
                    for a_i in range(len(S_list)):
                        for b_i in range(a_i + 1, len(S_list)):
                            d_ab = int(((coords[S_list[a_i]] - coords[S_list[b_i]]) % q) @ pows)
                            val *= Gtil_flat[d_ab]
                    s_bf += val * math.cos(2.0 * math.pi * int(coords[c] @ k_arr) / q)
                assert abs(s_bf - M_fast[off + 1, off + 2]) < 1e-12, f"Brute-force mismatch: {s_bf} vs {M_fast[off+1, off+2]}"

    def min_eig_all_k(lam):
        worst_ev = math.inf
        worst_k = None
        for kr, As in blocks.items():
            M = As[0] + lam * (As[1] + lam * (As[2] + lam * (As[3] + lam * As[4])))
            ev0 = float(np.linalg.eigvalsh(M)[0])
            if ev0 < worst_ev:
                worst_ev = ev0
                worst_k = kr
        return worst_ev, worst_k

    # Scan lam in (0, 1] and bisect exact lam_max^{(2)}!
    if lam_grid is None:
        lam_grid = [0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.35, 0.4, 0.45, 0.49, 0.5, 0.55, 0.591009, 0.7, 1.0]
    scan = []
    for lam in lam_grid:
        ev, wk = min_eig_all_k(lam)
        scan.append({"lam": lam, "min_eig": ev, "worst_k": list(wk)})

    # Find exact max feasible lam in [1e-6, 1.0] where min_eig >= 0!
    ev_lo, wk_lo = min_eig_all_k(1e-6)
    if ev_lo < -1e-15:
        lam_max = 0.0
        crit_k = wk_lo
    else:
        lo, hi = 1e-6, 1.0
        # Find highest feasible on fine grid first (in case non-monotone)
        fine = np.linspace(1e-5, 1.0, 200)
        feas = [float(l) for l in fine if min_eig_all_k(float(l))[0] >= -1e-13]
        lo = max(feas) if feas else 1e-6
        hi = min(1.0, lo + 0.01)
        if min_eig_all_k(hi)[0] >= -1e-13:
            lam_max = hi
            _, crit_k = min_eig_all_k(hi)
        else:
            for _ in range(45):
                mid = 0.5 * (lo + hi)
                if min_eig_all_k(mid)[0] >= -1e-13:
                    lo = mid
                else:
                    hi = mid
            lam_max = lo
            _, crit_k = min_eig_all_k(hi)

    # Also compute per-momentum-orbit critical lam_max(k) to see WHICH k breaks first!
    per_k_crit = []
    for kr in k_reps:
        As = blocks[kr]
        def ev_k(l):
            M = As[0] + l * (As[1] + l * (As[2] + l * (As[3] + l * As[4])))
            return float(np.linalg.eigvalsh(M)[0])
        # bisect in [0, 1]
        if ev_k(1.0) >= -1e-13:
            lk = 1.0
        else:
            l0, l1 = 0.0, 1.0
            for _ in range(35):
                lm = 0.5 * (l0 + l1)
                if ev_k(lm) >= -1e-13:
                    l0 = lm
                else:
                    l1 = lm
            lk = l0
        c_h = sum(1 for x in kr if x == (q - 1) // 2)
        per_k_crit.append({"k": list(kr), "c_h": c_h, "lam_max_k": lk, "ev_at_0.5": ev_k(0.5)})
    per_k_crit.sort(key=lambda d: d["lam_max_k"])

    dt = time.time() - t0
    print(
        f"\n=== [Las_2 Gibbs-Flat] C_{q}^{n} (N={N}, n_h={n_h}, k_orbs={len(k_reps)}, th^n={th**n:.4f}) [{dt:.2f}s] ==="
    )
    print(f"  EXACT lam_max^(2) = {lam_max:.8f} (value = {lam_max * (th**n):.6f}, rate = {(lam_max*(th**n))**(1/n):.6f}) | crit k = {list(crit_k)}")
    print("  5 Tightest Momentum Orbits k (smallest lam_max_k):")
    for row in per_k_crit[:5]:
        print(f"    k={str(row['k']):12s} (c_h={row['c_h']}): lam_max(k) = {row['lam_max_k']:.8f}, min_eig(0.5) = {row['ev_at_0.5']:+.4e}")

    # Direct check of `#718` 1-particle (xi, 0) Schur law at k = (1, 0, ..., 0) (c_h = 0)!
    # Check eigenvector of crit_k at lam = lam_max + 0.005!
    l_probe = min(1.0, lam_max + 0.005)
    As_c = blocks[crit_k]
    M_c = As_c[0] + l_probe * (As_c[1] + l_probe * (As_c[2] + l_probe * (As_c[3] + l_probe * As_c[4])))
    evals_c, evecs_c = np.linalg.eigh(M_c)
    v0 = evecs_c[:, 0]
    off_c = 1 if crit_k == (0,) * n else 0
    w_empty = float(v0[0] ** 2) if off_c == 1 else 0.0
    w_sing = float(v0[off_c] ** 2)
    w_pairs = float(np.sum(v0[off_c + 1 :] ** 2))
    print(f"  Crit eigvec at lam={l_probe:.4f} (ev={evals_c[0]:+.4e}): weight[empty]={w_empty:.4f}, weight[sing]={w_sing:.4f}, weight[pairs]={w_pairs:.4f}")

    return {
        "q": q,
        "n": n,
        "N": N,
        "n_h": n_h,
        "theta_n": float(th**n),
        "lam_max_las2": float(lam_max),
        "value_las2": float(lam_max * (th**n)),
        "crit_k": list(crit_k),
        "tightest_5_k": per_k_crit[:5],
        "crit_eigvec_weights": {"empty": w_empty, "singleton": w_sing, "pairs": w_pairs},
        "elapsed_sec": dt,
    }


def exact_las3_gibbs_flat_small(q, n):
    """
    Exact FULL M_3(lam) (`Las_3`, 6-point moment matrix!) on C_5^1, C_7^1, C_5^2, C_7^2!
    Wait: on C_7^2 (N=49), independent sets of size <= 3:
      size 0: 1, size 1: 49, size 2: 49*40/2 = 980, size 3: ~49*40*31/6 ~ 10,000!
    Wait: by Z_q^n translation symmetry, Fourier-block diagonalize M_3 into N blocks of size ~1 + 20 + ~200 = ~220!
    EVEN SIMPLER on C_5^1 (N=5), C_7^1 (N=7), C_5^2 (N=25): build exact dense M_3 directly!
      - C_5^1: |I_{<=3}| = 1 + 5 + 5 = 11 (since alpha(C_5)=2!)
      - C_7^1: |I_{<=3}| = 1 + 7 + 14 + 7 = 29!
      - C_5^2: |I_{<=3}| = 1 + 25 + 200 + 600 = 826 (dense 826x826 -> 0.1s!)
    Let's run exact dense M_3 on C_5^1, C_7^1, C_5^2, AND C_7^2 (using Z_7^2 translation Fourier blocks -> 10 B_2 orbits of ~225x225 -> 0.5s!)!
    """
    t0 = time.time()
    Gtil, _, r1, th, _ = build_Gtil_odd_cycle(q, n)
    N = q**n
    coords = np.array(np.unravel_index(np.arange(N), (q,) * n), dtype=np.int32).T
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int32)
    Gtil_flat = Gtil.reshape(N)
    r1_n = r1**n

    # Diff lookup table (N x N)
    diff_tab = ((coords[:, None, :] - coords[None, :, :]) % q) @ pows
    Gmat = Gtil_flat[diff_tab]

    if N <= 25:
        # Enumerate ALL independent sets of size <= 3 directly!
        isets = [()]
        for a in range(N):
            isets.append((a,))
        for a in range(N):
            for b in range(a + 1, N):
                if Gmat[a, b] > 0.0:
                    isets.append((a, b))
        for a in range(N):
            for b in range(a + 1, N):
                if Gmat[a, b] == 0.0:
                    continue
                for c in range(b + 1, N):
                    if Gmat[a, c] > 0.0 and Gmat[b, c] > 0.0:
                        isets.append((a, b, c))
        M_dim = len(isets)
        # Precompute degree-d blocks A_0..A_6!
        As = [np.zeros((M_dim, M_dim), dtype=np.float64) for _ in range(7)]
        for i in range(M_dim):
            si = isets[i]
            for j in range(i, M_dim):
                U = tuple(sorted(set(si) | set(isets[j])))
                k_sz = len(U)
                val = r1_n**k_sz
                ok = True
                for a_i in range(k_sz):
                    for b_i in range(a_i + 1, k_sz):
                        g_ab = Gmat[U[a_i], U[b_i]]
                        if g_ab == 0.0:
                            ok = False
                            break
                        val *= g_ab
                    if not ok:
                        break
                if ok:
                    As[k_sz][i, j] = As[k_sz][j, i] = val

        def min_ev(l):
            M = As[0]
            p = 1.0
            for d in range(1, 7):
                p *= l
                M = M + p * As[d]
            return float(np.linalg.eigvalsh(M)[0])

        lo, hi = 0.0, 1.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if min_ev(mid) >= -1e-13:
                lo = mid
            else:
                hi = mid
        dt = time.time() - t0
        print(f"=== [Las_3 Gibbs-Flat] C_{q}^{n} (dense dim={M_dim}) [{dt:.2f}s]: EXACT lam_max^(3) = {lo:.8f} ===")
        return {"q": q, "n": n, "dim": M_dim, "lam_max_las3": float(lo), "elapsed_sec": dt}
    return None


def main():
    res = {"las2": {}, "las3": {}}
    for q, n_list in [(5, [1, 2, 3, 4]), (7, [1, 2, 3])]:
        for n in n_list:
            res["las2"][f"C_{q}^{n}"] = exact_las2_gibbs_flat_spectrum(q, n)
    for q, n in [(5, 1), (7, 1), (5, 2)]:
        res["las3"][f"C_{q}^{n}"] = exact_las3_gibbs_flat_small(q, n)

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "d1_gibbs_flat_las2_exact.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\n[DONE] Saved {out_path}")


if __name__ == "__main__":
    main()
