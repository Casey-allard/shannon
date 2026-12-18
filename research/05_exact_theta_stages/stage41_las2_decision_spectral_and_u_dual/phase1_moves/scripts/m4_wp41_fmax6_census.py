r"""Stage 41 Phase 1 — Move 4 WP 4.1: Decisive r = 6 (117,649-Vertex 6D-FFT) Certified Primal+Dual Census for F_max(6)^{1/6} & 11.76% Delta_2 Island Check.

Executes WP 4.1 of 01_STAGE41_QUORUM_BLUEPRINT.md:
  1. Full audit of Opus's S41-11 r=4 witness (M_Opus): exact vartheta', vartheta, |Z(M)|,
     1 + E_2(M), F_{q5}(M), irreducibility (no BUT zero-block), exact m_3(M), and exact
     11.76% Delta_2 island membership (both 2-block and all m_3=2 3-block codes).
  2. Certified 6D-FFT ADMM calibration on M_{H5}^{oplus 3} (exact vbar^3 = 9.39279668)
     and direct sum M_Opus oplus M_{H5} (4+2 baseline >= 0.766236 F_0^6).
  3. 4-Regime r=6 census + targeted evolutionary ascent for F_max(6)^{1/6} vs 0.97344
     (F_max(6) > 0.85084):
       - Regime 1: Dense rank-1 shears of mixed-hole 2x2 block-diagonal M_0
       - Regime 2: Dense rank-2 shears of mixed-hole 2x2 block-diagonal M_0
       - Regime 3: 4+2 direct sums M_Opus oplus M_2 + dense rank-1 coupling shears
       - Regime 4: Unstructured random edge-free GL_6(F_7) + evolutionary ascent
  4. Full zero-trust certification of all top witnesses: brute-force edge-freeness over T_1^6,
     full 6D-FFT primal LB & full 6D-IFFT dual UB (gap < 1e-4), |Z(M)|, 1 + E_2(M),
     K(M) Hamming weight distribution, exact m_3(M), and exact 11.76% Delta_2 island check!

Hygiene: CUDA_VISIBLE_DEVICES="", OMP/OPENBLAS/MKL_NUM_THREADS=5, python -B -W error.
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.optimize import linprog

Q = 7
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)  # = TH7^2 / 7 = 1.572416528431162
RHO_STAR = math.log(F0) / math.log(VBAR7)  # = 0.606193906097781
R_W_CRIT = 1.0 - math.log(TH7) / math.log(7.0)  # = 0.383701303905390

A2_LOV = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
PSI2 = np.array([1.0 + 2.0 * A2_LOV * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=float)
PSI2 /= PSI2[0]
R1_PSI = -math.log(abs(PSI2[3])) / math.log(7.0)
R2_PSI = -math.log(abs(PSI2[1])) / math.log(7.0)
S5_MASK = np.array([True, True, False, True, True, False, True], dtype=bool)  # {0, +-1, +-3}
S5_NORM = np.abs(PSI2) / math.sqrt(float(np.sum(PSI2 * PSI2)))

M_H5 = np.array([[1, 1], [2, 4]], dtype=int)
M_OPUS_M0 = np.array([[2, 0, 0, 0], [5, 3, 0, 0], [0, 0, 2, 5], [0, 0, 2, 3]], dtype=int)
M_OPUS_U = np.array([4, 3, 1, 3], dtype=int)
M_OPUS_V = np.array([5, 2, 3, 4], dtype=int)
M_OPUS = (M_OPUS_M0 + np.outer(M_OPUS_U, M_OPUS_V)) % Q

OUT_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
    "phase1_moves/scripts/m4_wp41_fmax6_census_out.json"
)

# Precomputed grids
T2 = np.array(list(product((-1, 0, 1), repeat=2)), dtype=int)
T4 = np.array(list(product((-1, 0, 1), repeat=4)), dtype=int)
T6 = np.array(list(product((-1, 0, 1), repeat=6)), dtype=int)
T6_NZ = np.delete(T6, 364, axis=0)  # 728 nonzero vectors in {-1,0,1}^6 (center is 364)
T4_NZ = np.delete(T4, 40, axis=0)   # 80 nonzero vectors in {-1,0,1}^4
T2_NZ = np.delete(T2, 4, axis=0)    # 8 nonzero vectors in {-1,0,1}^2

POWS2 = np.array([7, 1], dtype=int)
POWS4 = np.array([343, 49, 7, 1], dtype=int)
POWS6 = np.array([16807, 2401, 343, 49, 7, 1], dtype=int)

T6_IDX = ((T6 % Q) @ POWS6).astype(int)
A_IND6 = np.zeros(7**6, dtype=float)
A_IND6[T6_IDX] = 1.0
A_HAT6 = fftn(A_IND6.reshape((7,) * 6), workers=5)

T4_IDX = ((T4 % Q) @ POWS4).astype(int)
A_IND4 = np.zeros(7**4, dtype=float)
A_IND4[T4_IDX] = 1.0
A_HAT4 = fftn(A_IND4.reshape((7,) * 4), workers=5)


def is_edge_free_2(M: np.ndarray) -> bool:
    Mb = (T2_NZ @ M.T) % Q
    dist = np.minimum(Mb, Q - Mb)
    return bool(np.all(np.max(dist, axis=1) >= 2))


def is_edge_free_4(M: np.ndarray) -> bool:
    Mb = (T4_NZ @ M.T) % Q
    dist = np.minimum(Mb, Q - Mb)
    return bool(np.all(np.max(dist, axis=1) >= 2))


def is_edge_free_6(M: np.ndarray) -> bool:
    Mb = (T6_NZ @ M.T) % Q
    dist = np.minimum(Mb, Q - Mb)
    return bool(np.all(np.max(dist, axis=1) >= 2))


def det_mod7(M: np.ndarray) -> int:
    A = M.copy() % Q
    n = A.shape[0]
    det = 1
    for i in range(n):
        piv = -1
        for r in range(i, n):
            if A[r, i] % Q != 0:
                piv = r
                break
        if piv == -1:
            return 0
        if piv != i:
            A[[i, piv]] = A[[piv, i]]
            det = (-det) % Q
        val = int(A[i, i]) % Q
        det = (det * val) % Q
        inv = pow(val, -1, Q)
        for r in range(i + 1, n):
            f = (int(A[r, i]) * inv) % Q
            if f:
                A[r, i:] = (A[r, i:] - f * A[i, i:]) % Q
    return det


def coverage_and_e2(M: np.ndarray) -> tuple[np.ndarray, int, float]:
    """Exact integer coverage counts cov(z) = #{(a,b) in T_1^r x T_1^r : a + M b = z},
    exact hole count |Z(M)|, and exact second-moment 1 + E_2(M)."""
    r = M.shape[0]
    if r == 6:
        MT = (T6 @ M.T) % Q
        b_ind = np.zeros(7**6, dtype=float)
        np.add.at(b_ind, MT @ POWS6, 1.0)
        b_hat = fftn(b_ind.reshape((7,) * 6), workers=5)
        cov = np.rint(ifftn(A_HAT6 * b_hat, workers=5).real).astype(np.int32).ravel()
    elif r == 4:
        MT = (T4 @ M.T) % Q
        b_ind = np.zeros(7**4, dtype=float)
        np.add.at(b_ind, MT @ POWS4, 1.0)
        b_hat = fftn(b_ind.reshape((7,) * 4), workers=5)
        cov = np.rint(ifftn(A_HAT4 * b_hat, workers=5).real).astype(np.int32).ravel()
    else:
        raise ValueError(r)
    # Sanity: exact sum of cov == 3^{2r} and cov[0] == 1 for edge-free M
    assert int(cov.sum()) == 3 ** (2 * r), "Coverage sum mismatch"
    assert int(cov[0]) == 1, "Matrix not edge-free (cov[0] != 1)"
    n_holes = int(np.sum(cov == 0))
    e2_p1 = (float(7**r) / float(9 ** (2 * r))) * float(np.sum(cov.astype(float) ** 2))
    return cov, n_holes, e2_p1


def exact_cov_mask_6_bruteforce(M: np.ndarray) -> np.ndarray:
    """100% integer-exact verification of Sigma(M) = T_1^6 + M T_1^6 (zero FFT rounding)."""
    MT6 = (T6 @ M.T) % Q
    mask = np.zeros(7**6, dtype=bool)
    for i in range(T6.shape[0]):
        zs = (T6 + MT6[i][None, :]) % Q
        mask[zs @ POWS6] = True
    return mask


def fft_admm_vartheta_prime(
    d: int,
    S_mask: np.ndarray,
    max_iter: int = 1200,
    rho0: float = 20.0,
    tol_gap: float = 1e-4,
    check_every: int = 25,
    workers: int = 5,
) -> dict:
    """Certified d-D FFT Boyd-ADMM for vartheta'(Cay(F_7^d, S \\ {0})).

    Returns 100% rigorous primal LB (full d-D FFT) and dual UB (full d-D IFFT):
      - Primal LB: g_sym >= 0 on {0} U Z, g_sym[0] = 1, delta = max(0, -min(fftn(g_sym)))
          => LB = 1 + (sum(g_sym) - 1) / (1 + delta) <= vartheta'.
      - Dual UB: W_hat >= 0, W_hat[0] = 1, W = real(ifftn(W_hat)), eps = max(0, max_{Z} W)
          => if N*eps < 1: UB = (N*W[0] - N*eps) / (1 - N*eps) >= vartheta'.
    """
    shape = (Q,) * d
    N = Q**d
    S_grid = S_mask.reshape(shape)
    Z_grid = ~S_grid
    if not np.any(Z_grid):
        return {"lb": 1.0, "ub": 1.0, "gap": 0.0, "iters": 0}

    rev_sl = tuple(slice(None, None, -1) for _ in range(d))
    axes = tuple(range(d))
    shifts = (1,) * d
    zero_idx = (0,) * d

    def sym_even(arr: np.ndarray) -> np.ndarray:
        neg = np.roll(arr[rev_sl], shift=shifts, axis=axes)
        return 0.5 * (arr + neg)

    g = np.zeros(shape, dtype=float)
    g[zero_idx] = 1.0
    z = g.copy()
    u = np.zeros(shape, dtype=float)
    rho = rho0
    best_lb = 1.0
    best_ub = float(N)
    iters_done = 0

    for it in range(1, max_iter + 1):
        iters_done = it
        g_new = np.where(Z_grid, np.maximum(0.0, z - u + (1.0 / rho)), 0.0)
        g_new[zero_idx] = 1.0

        v = g_new + u
        v_hat = fftn(v, workers=workers).real
        z_hat = np.maximum(0.0, v_hat)
        z_new = ifftn(z_hat, workers=workers).real

        r_mat = g_new - z_new
        s_mat = rho * (z_new - z)
        u = u + r_mat
        g = g_new
        z = z_new

        if it % check_every == 0 or it == max_iter:
            g_sym = sym_even(g)
            g_sym = np.where(Z_grid, np.maximum(0.0, g_sym), 0.0)
            g_sym[zero_idx] = 1.0
            ghat = fftn(g_sym, workers=workers).real
            delta = max(0.0, -float(np.min(ghat)))
            lb = 1.0 + (float(np.sum(g_sym)) - 1.0) / (1.0 + delta)
            if lb > best_lb:
                best_lb = lb

            u_hat = fftn(sym_even(u), workers=workers).real
            W_hat = np.maximum(0.0, -rho * u_hat) / float(N)
            W_hat[zero_idx] = 1.0
            W = ifftn(W_hat, workers=workers).real
            eps = max(0.0, float(np.max(W[Z_grid])))
            if N * eps < 1.0 - 1e-12:
                W0 = float(W[zero_idx])
                ub = (N * W0 - N * eps) / (1.0 - N * eps)
                if ub < best_ub:
                    best_ub = ub

            if best_ub - best_lb <= tol_gap * max(1.0, best_ub):
                break

            rn = float(np.linalg.norm(r_mat))
            sn = float(np.linalg.norm(s_mat))
            if rn > 10.0 * sn:
                rho *= 2.0
                u *= 0.5
            elif sn > 10.0 * rn:
                rho *= 0.5
                u *= 2.0

    return {"lb": best_lb, "ub": best_ub, "gap": best_ub - best_lb, "iters": iters_done}


def fft_admm_vartheta_lb(
    d: int,
    S_mask: np.ndarray,
    max_iter: int = 800,
    rho0: float = 20.0,
    workers: int = 5,
) -> float:
    """Certified primal LB for Lovasz vartheta(Cay(F_7^d, S \\ {0})) (g free real on Z)."""
    shape = (Q,) * d
    S_grid = S_mask.reshape(shape)
    Z_grid = ~S_grid
    if not np.any(Z_grid):
        return 1.0

    rev_sl = tuple(slice(None, None, -1) for _ in range(d))
    axes = tuple(range(d))
    shifts = (1,) * d
    zero_idx = (0,) * d

    def sym_even(arr: np.ndarray) -> np.ndarray:
        return 0.5 * (arr + np.roll(arr[rev_sl], shift=shifts, axis=axes))

    g = np.zeros(shape, dtype=float)
    g[zero_idx] = 1.0
    z = g.copy()
    u = np.zeros(shape, dtype=float)
    rho = rho0
    best_lb = 1.0

    for it in range(1, max_iter + 1):
        g_new = np.where(Z_grid, z - u + (1.0 / rho), 0.0)
        g_new[zero_idx] = 1.0
        v_hat = fftn(g_new + u, workers=workers).real
        z_new = ifftn(np.maximum(0.0, v_hat), workers=workers).real
        r_mat = g_new - z_new
        s_mat = rho * (z_new - z)
        u = u + r_mat
        g = g_new
        z = z_new

        if it % 50 == 0 or it == max_iter:
            g_sym = np.where(Z_grid, sym_even(g), 0.0)
            g_sym[zero_idx] = 1.0
            ghat = fftn(g_sym, workers=workers).real
            delta = max(0.0, -float(np.min(ghat)))
            lb = 1.0 + (float(np.sum(g_sym)) - 1.0) / (1.0 + delta)
            if lb > best_lb:
                best_lb = lb
            rn = float(np.linalg.norm(r_mat))
            sn = float(np.linalg.norm(s_mat))
            if rn > 10.0 * sn:
                rho *= 2.0
                u *= 0.5
            elif sn > 10.0 * rn:
                rho *= 0.5
                u *= 2.0
    return best_lb


def in_delta2_island(p0: float, p1: float, p2: float) -> tuple[bool, float]:
    if p0 <= 0.0 or p1 <= 0.0 or p2 <= 0.0:
        return False, -1.0
    h7 = (-p0 * math.log(p0) - p1 * math.log(p1 / 2.0) - p2 * math.log(p2 / 2.0)) / math.log(7.0)
    gap = (R_W_CRIT + h7 - 1.0) - (p1 * R1_PSI + p2 * R2_PSI)
    return gap > 0.0, gap


def dual_code_island_and_k_weights(M: np.ndarray) -> dict:
    """Exact 2-block dual code V = row([I_r | M]) active S_5^{(2)} spectrum, F_{q5}(M),
    Delta_2 island membership, and K(M) = {(-Mb, b)} Hamming weight distribution."""
    r = M.shape[0]
    pts = np.array(list(product(range(Q), repeat=r)), dtype=int)
    # 1. K(M) = {(-Mb, b)} weight distribution
    neg_Mb = (-pts @ M.T) % Q
    w_k = np.count_nonzero(neg_Mb, axis=1) + np.count_nonzero(pts, axis=1)
    k_hist = {}
    for w in range(1, 2 * r + 1):
        cnt = int(np.sum(w_k == w))
        if cnt > 0:
            k_hist[str(w)] = cnt

    # 2. Exact F_{q5}(M) = sum_x s5(x) s5(Mx)
    Mx = (pts @ M.T) % Q
    s5_x = np.prod(S5_NORM[pts], axis=1)
    s5_Mx = np.prod(S5_NORM[Mx], axis=1)
    f_q5 = float(np.sum(s5_x * s5_Mx))

    # 3. 2-block dual code V = row([I_r | M]) = {(xi, M^T xi)} (rows are xi^T [I_r | M] = (xi, M^T xi))
    MT_xi = (pts @ M) % Q
    act_mask = np.all(S5_MASK[pts], axis=1) & np.all(S5_MASK[MT_xi], axis=1)
    V_a1 = pts[act_mask]
    V_a2 = MT_xi[act_mask]
    V_act = np.hstack([V_a1, V_a2])
    w_abs = np.prod(np.abs(PSI2[V_act]), axis=1)
    w_sgn = np.prod(PSI2[V_act], axis=1)
    w_nz = w_abs.copy()
    w_nz[0] = 0.0
    if float(w_nz.sum()) > 0.0:
        p0 = float(np.sum(w_nz * np.mean(V_act == 0, axis=1)) / np.sum(w_nz))
        p1 = float(np.sum(w_nz * np.mean((V_act == 3) | (V_act == 4), axis=1)) / np.sum(w_nz))
        p2 = float(np.sum(w_nz * np.mean((V_act == 1) | (V_act == 6), axis=1)) / np.sum(w_nz))
    else:
        p0, p1, p2 = 1.0, 0.0, 0.0
    isl, gap = in_delta2_island(p0, p1, p2)

    # Also check fraction of nonzero |psi2| mass strictly inside the 11.76% island!
    p0_v = np.mean(V_act[1:] == 0, axis=1)
    p1_v = np.mean((V_act[1:] == 3) | (V_act[1:] == 4), axis=1)
    p2_v = np.mean((V_act[1:] == 1) | (V_act[1:] == 6), axis=1)
    isl_mass = 0.0
    for idx_v in range(len(p0_v)):
        ok_v, _ = in_delta2_island(float(p0_v[idx_v]), float(p1_v[idx_v]), float(p2_v[idx_v]))
        if ok_v:
            isl_mass += float(w_abs[idx_v + 1])
    isl_mass_frac = isl_mass / float(w_nz.sum()) if float(w_nz.sum()) > 0.0 else 0.0

    # Check BUT zero-block irreducibility (any 2x2 zero submatrix in M or M^{-1})
    has_2x2_zero = False
    for rows in combinations(range(r), 2):
        for cols in combinations(range(r), 2):
            if np.all(M[np.ix_(rows, cols)] == 0):
                has_2x2_zero = True
                break
        if has_2x2_zero:
            break

    return {
        "K_hamming_weights": k_hist,
        "F_q5": f_q5,
        "F_q5_root": f_q5 ** (1.0 / r),
        "V2_active_count": int(len(V_act)),
        "V2_sum_abs_psi2": float(w_abs.sum()),
        "V2_sum_sgn_psi2": float(w_sgn.sum()),
        "V2_mean_type": [p0, p1, p2],
        "V2_mean_in_island": isl,
        "V2_mean_island_gap": gap,
        "V2_island_mass_frac": isl_mass_frac,
        "has_2x2_zero_block": has_2x2_zero,
    }


def exact_m3_of_M(M: np.ndarray, Z_mask: np.ndarray, thp_ub: float) -> dict:
    """Exact maximum m_3(M) = max k such that exists B_3 in F_7^{r x k} with
    B_3(T_1^k \\ {0}) subset Z(M), plus sample optimal B_3 and 3-block island check.

    Uses exact Bochner ceiling max_possible_m3 = floor(log(thp_ub)/log(vbar_7))
    (at r = 6, F_0^6 = 15.115 < 19.818 = vbar^4, so m_3 <= 3 ALWAYS!) to short-circuit
    the instant a witness attaining max_possible_m3 is found.
    """
    r = M.shape[0]
    pows = POWS6 if r == 6 else POWS4
    max_possible = max(0, int(math.floor(math.log(max(1.0, thp_ub) + 1e-9) / math.log(VBAR7))))
    Z_idx = np.where(Z_mask)[0]
    if len(Z_idx) == 0 or max_possible == 0:
        return {"m3_exact": 0, "max_possible_from_thp": max_possible, "n_pos_holes": 0, "n_pairs": 0, "sample_B3_cols": []}

    coords = np.empty((len(Z_idx), r), dtype=np.int8)
    rem = Z_idx.copy()
    for j in range(r - 1, -1, -1):
        coords[:, j] = rem % Q
        rem //= Q
    pos_mask = np.zeros(len(Z_idx), dtype=bool)
    for idx_i in range(len(Z_idx)):
        for j in range(r):
            c = int(coords[idx_i, j])
            if c != 0:
                if c <= 3:
                    pos_mask[idx_i] = True
                break
    Z_pos = coords[pos_mask].astype(int)
    n_pos = len(Z_pos)

    if max_possible == 1:
        best_k = 1
        best_cols = [0]
        n_pairs = 0
    else:
        # Fast vectorized witness check first when n_pos is large (> 2000): find max_possible witness in ms!
        found_max_cols: list[int] | None = None
        if n_pos > 2000 and max_possible >= 2:
            rng_m3 = np.random.default_rng(12345)
            # Sample subset of 400 holes to quickly spot a triple/pair attaining max_possible
            sub_idx = rng_m3.choice(n_pos, size=min(400, n_pos), replace=False)
            for a_pos in range(len(sub_idx)):
                ia = int(sub_idx[a_pos])
                ua = Z_pos[ia]
                rest_idx = sub_idx[a_pos + 1 :]
                if len(rest_idx) == 0:
                    continue
                rest = Z_pos[rest_idx]
                ok = Z_mask[((rest + ua) % Q) @ pows] & Z_mask[((rest - ua) % Q) @ pows]
                good_b = rest_idx[ok]
                if len(good_b) == 0:
                    continue
                if max_possible == 2:
                    found_max_cols = [ia, int(good_b[0])]
                    break
                # Try to extend to max_possible == 3
                for b_p in range(len(good_b)):
                    ib = int(good_b[b_p])
                    ub = Z_pos[ib]
                    cand_c = good_b[b_p + 1 :]
                    if len(cand_c) == 0:
                        continue
                    rc = Z_pos[cand_c]
                    ok_c = (
                        Z_mask[((rc + ub) % Q) @ pows]
                        & Z_mask[((rc - ub) % Q) @ pows]
                        & Z_mask[((rc + ua + ub) % Q) @ pows]
                        & Z_mask[((rc + ua - ub) % Q) @ pows]
                        & Z_mask[((rc - ua + ub) % Q) @ pows]
                        & Z_mask[((rc - ua - ub) % Q) @ pows]
                    )
                    if np.any(ok_c):
                        ic = int(cand_c[int(np.where(ok_c)[0][0])])
                        found_max_cols = [ia, ib, ic]
                        break
                if found_max_cols is not None:
                    break

        if found_max_cols is not None:
            best_k = len(found_max_cols)
            best_cols = found_max_cols
            n_pairs = -1  # short-circuited exact max_possible witness
        else:
            # Exact exhaustive adjacency + backtracking with immediate short-circuit at max_possible!
            adj_bits = [0] * n_pos
            n_pairs = 0
            best_k = 1
            best_cols = [0]
            for i in range(n_pos):
                if i + 1 >= n_pos:
                    break
                u = Z_pos[i]
                rest = Z_pos[i + 1 :]
                ok = Z_mask[((rest + u) % Q) @ pows] & Z_mask[((rest - u) % Q) @ pows]
                js = np.where(ok)[0] + (i + 1)
                if len(js) > 0:
                    n_pairs += len(js)
                    if best_k < 2:
                        best_k = 2
                        best_cols = [i, int(js[0])]
                    mask_i = 0
                    for j in js:
                        jj = int(j)
                        mask_i |= 1 << jj
                        adj_bits[jj] |= 1 << i
                    adj_bits[i] |= mask_i

            if best_k < max_possible and n_pairs > 0:
                done_flag = False

                def backtrack(chosen: list[int], zono_pts: list[np.ndarray], cand_mask: int):
                    nonlocal best_k, best_cols, done_flag
                    if done_flag:
                        return
                    k = len(chosen)
                    if k > best_k:
                        best_k = k
                        best_cols = list(chosen)
                        if best_k >= max_possible:
                            done_flag = True
                            return
                    rem_bits = cand_mask
                    while rem_bits and not done_flag:
                        if k + rem_bits.bit_count() <= best_k:
                            return
                        lsb = rem_bits & -rem_bits
                        v = lsb.bit_length() - 1
                        rem_bits ^= lsb
                        uv = Z_pos[v]
                        ok_v = True
                        new_pts = [uv]
                        for zp in zono_pts:
                            p1 = (zp + uv) % Q
                            p2 = (zp - uv) % Q
                            if not (Z_mask[int(p1 @ pows)] and Z_mask[int(p2 @ pows)]):
                                ok_v = False
                                break
                            new_pts.append(p1)
                            new_pts.append(p2)
                        if ok_v:
                            backtrack(chosen + [v], zono_pts + new_pts, rem_bits & adj_bits[v])

                for i in range(n_pos):
                    if done_flag:
                        break
                    cand_i = adj_bits[i] & ~((1 << (i + 1)) - 1)
                    if cand_i.bit_count() + 1 <= best_k:
                        continue
                    backtrack([i], [Z_pos[i]], cand_i)

    sample_B3 = [Z_pos[c].tolist() for c in best_cols]

    # Verify witness exact edge-freeness directly!
    if best_k > 0:
        B3_chk = np.array(sample_B3, dtype=int).T
        Tk = np.array(list(product((-1, 0, 1), repeat=best_k)), dtype=int)
        Tk_nz = np.delete(Tk, (3**best_k) // 2, axis=0)
        pts_chk = (Tk_nz @ B3_chk.T) % Q
        assert bool(np.all(Z_mask[pts_chk @ pows])), "B3 witness failed Z_mask check!"

    # Check 3-block dual code island membership on [I_r | M | B_3]
    B3_mat = np.array(sample_B3, dtype=int).T  # r x best_k
    pts = np.array(list(product(range(Q), repeat=r)), dtype=int)
    MT_xi = (pts @ M) % Q
    B3T_xi = (pts @ B3_mat) % Q
    am = np.all(S5_MASK[pts], axis=1) & np.all(S5_MASK[MT_xi], axis=1) & np.all(S5_MASK[B3T_xi], axis=1)
    V3 = np.hstack([pts[am], MT_xi[am], B3T_xi[am]])
    w_abs = np.prod(np.abs(PSI2[V3]), axis=1)
    w_sgn = np.prod(PSI2[V3], axis=1)
    w_nz = w_abs.copy()
    w_nz[0] = 0.0
    if float(w_nz.sum()) > 0.0:
        p0 = float(np.sum(w_nz * np.mean(V3 == 0, axis=1)) / np.sum(w_nz))
        p1 = float(np.sum(w_nz * np.mean((V3 == 3) | (V3 == 4), axis=1)) / np.sum(w_nz))
        p2 = float(np.sum(w_nz * np.mean((V3 == 1) | (V3 == 6), axis=1)) / np.sum(w_nz))
    else:
        p0, p1, p2 = 1.0, 0.0, 0.0
    isl3, gap3 = in_delta2_island(p0, p1, p2)

    return {
        "m3_exact": best_k,
        "max_possible_from_thp": max_possible,
        "n_pos_holes": n_pos,
        "n_pairs": n_pairs,
        "sample_B3_cols": sample_B3,
        "V3_active_count": int(len(V3)),
        "V3_sum_abs_psi2": float(w_abs.sum()),
        "V3_sum_sgn_psi2": float(w_sgn.sum()),
        "V3_mean_type": [p0, p1, p2],
        "V3_mean_in_island": isl3,
        "V3_mean_island_gap": gap3,
    }


def enumerate_gl2_edge_free() -> dict[int, list[np.ndarray]]:
    """Enumerate all 904 edge-free matrices in GL_2(F_7), grouped by |Z(M)| in {0,2,4,6,8}."""
    by_holes: dict[int, list[np.ndarray]] = {0: [], 2: [], 4: [], 6: [], 8: []}
    for a, b, c, d in product(range(Q), repeat=4):
        if (a * d - b * c) % Q == 0:
            continue
        M = np.array([[a, b], [c, d]], dtype=int)
        if not is_edge_free_2(M):
            continue
        sig = np.zeros(49, dtype=bool)
        for bb in T2:
            zs = (T2 + (M @ bb) % Q) % Q
            sig[zs @ POWS2] = True
        nh = int(49 - sig.sum())
        by_holes[nh].append(M)
    return by_holes


def exact_r4_highs(M: np.ndarray) -> tuple[float, float]:
    """Exact HiGHS (vartheta, vartheta') for r = 4 (2,401 vertices)."""
    cov, _, _ = coverage_and_e2(M)
    S_mask = cov > 0
    pts = np.array(list(product(range(Q), repeat=4)), dtype=int)
    neg = ((-pts) % Q) @ POWS4
    pairs, seen, mult = [], np.zeros(2401, dtype=bool), []
    for i in range(2401):
        if not seen[i]:
            j = int(neg[i])
            pairs.append((i, j))
            seen[i] = seen[j] = True
            mult.append(1.0 if i == j else 2.0)
    mult = np.array(mult, dtype=float)
    rep = np.array([pts[i] for i, _ in pairs], dtype=int)
    cos_t = np.cos(2.0 * np.pi * np.arange(Q) / Q)
    C = cos_t[(rep @ rep.T) % Q] * mult[None, :]
    free = [c for c in range(1, len(pairs)) if not S_mask[pairs[c][0]]]
    if not free:
        return 1.0, 1.0
    c_obj = -mult[free]
    A_ub = -C[:, free]
    b_ub = C[:, 0]
    rp = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
    rt = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    assert rp.success and rt.success
    return 1.0 - float(rt.fun), 1.0 - float(rp.fun)


def random_ef_r6_matrix(rng: np.random.Generator) -> np.ndarray:
    while True:
        M = rng.integers(0, Q, size=(6, 6), dtype=int)
        if det_mod7(M) != 0 and is_edge_free_6(M):
            return M


def fast_score_r6(M: np.ndarray, iters: int = 180) -> tuple[float, float, int, float]:
    """Fast certified 6D-FFT screen returning (lb, ub, n_holes, e2_p1)."""
    cov, n_holes, e2_p1 = coverage_and_e2(M)
    if n_holes == 0:
        return 1.0, 1.0, 0, e2_p1
    res = fft_admm_vartheta_prime(6, cov > 0, max_iter=iters, rho0=30.0, tol_gap=2e-3, check_every=45, workers=5)
    return res["lb"], res["ub"], n_holes, e2_p1


def full_certify_r6(label: str, regime: str, M: np.ndarray, meta: dict | None = None) -> dict:
    """Zero-trust full certification of an r = 6 witness."""
    assert det_mod7(M) != 0, f"{label}: singular M!"
    assert is_edge_free_6(M), f"{label}: M not edge-free!"
    mask_bf = exact_cov_mask_6_bruteforce(M)
    cov, n_holes, e2_p1 = coverage_and_e2(M)
    assert np.array_equal(mask_bf, cov > 0), f"{label}: FFT vs brute-force mask mismatch!"
    ad = fft_admm_vartheta_prime(6, mask_bf, max_iter=3500, rho0=35.0, tol_gap=8e-5, check_every=25, workers=5)
    th_lb = fft_admm_vartheta_lb(6, mask_bf, max_iter=800, rho0=35.0, workers=5)
    dc = dual_code_island_and_k_weights(M)
    m3_info = exact_m3_of_M(M, ~mask_bf, thp_ub=ad["ub"])
    f6_lb = ad["lb"] / (F0**6)
    f6_ub = ad["ub"] / (F0**6)
    return {
        "label": label,
        "regime": regime,
        "M": M.tolist(),
        "det_mod7": det_mod7(M),
        "edge_free_bruteforce": True,
        "n_holes": n_holes,
        "hole_density": n_holes / float(7**6),
        "one_plus_E2": e2_p1,
        "vartheta_prime_lb": ad["lb"],
        "vartheta_prime_ub": ad["ub"],
        "vartheta_prime_gap": ad["gap"],
        "admm_iters": ad["iters"],
        "F6_lb": f6_lb,
        "F6_ub": f6_ub,
        "F6_root6_lb": f6_lb ** (1.0 / 6.0),
        "F6_root6_ub": f6_ub ** (1.0 / 6.0),
        "beats_S41_11_floor_097344": f6_lb > 0.85084,
        "vartheta_lb": th_lb,
        "vartheta_F6_root6_lb": (th_lb / (F0**6)) ** (1.0 / 6.0),
        "dual_code_and_K": dc,
        "m3_and_3block": m3_info,
        "meta": meta or {},
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(41041)

    print("=== [WP 4.1] Step 1: Enumerate GL_2(F_7) & Audit Opus S41-11 r=4 Witness ===", flush=True)
    gl2_ef = enumerate_gl2_edge_free()
    gl2_counts = {str(k): len(v) for k, v in gl2_ef.items()}
    assert sum(len(v) for v in gl2_ef.values()) == 904
    print(f"  GL_2(F_7) edge-free counts by |Z|: {gl2_counts}", flush=True)

    # Full audit of Opus S41-11 witness
    assert det_mod7(M_OPUS) == 1 and is_edge_free_4(M_OPUS)
    cov_op, nh_op, e2_op = coverage_and_e2(M_OPUS)
    th_op, thp_op = exact_r4_highs(M_OPUS)
    dc_op = dual_code_island_and_k_weights(M_OPUS)
    m3_op = exact_m3_of_M(M_OPUS, cov_op == 0, thp_ub=thp_op)
    opus_audit = {
        "M": M_OPUS.tolist(),
        "det_mod7": 1,
        "edge_free": True,
        "n_holes": nh_op,
        "one_plus_E2": e2_op,
        "vartheta_exact": th_op,
        "vartheta_prime_exact": thp_op,
        "F4_vartheta_prime": thp_op / (F0**4),
        "F4_root4_vartheta_prime": (thp_op / (F0**4)) ** 0.25,
        "F4_vartheta": th_op / (F0**4),
        "F4_root4_vartheta": (th_op / (F0**4)) ** 0.25,
        "dual_code_and_K": dc_op,
        "m3_and_3block": m3_op,
    }
    print(
        f"  S41-11 M_Opus: thp={thp_op:.6f} (F4={thp_op/F0**4:.6f}, root4={(thp_op/F0**4)**0.25:.6f}), "
        f"th={th_op:.6f}, |Z|={nh_op}, 1+E2={e2_op:.6f}, m3={m3_op['m3_exact']}, "
        f"V2_island={dc_op['V2_mean_in_island']} (gap={dc_op['V2_mean_island_gap']:+.5f}), "
        f"V3_island={m3_op['V3_mean_in_island']} (gap={m3_op['V3_mean_island_gap']:+.5f}), "
        f"has_2x2_zero={dc_op['has_2x2_zero_block']}",
        flush=True,
    )

    print("\n=== [WP 4.1] Step 2: 6D-FFT Calibration (M_H5^3 & M_Opus oplus M_H5) ===", flush=True)
    M_H5_3 = np.zeros((6, 6), dtype=int)
    for j in range(3):
        M_H5_3[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = M_H5
    cal_mh5 = full_certify_r6("calib_MH5_oplus3", "calibration", M_H5_3)
    print(
        f"  calib_MH5_oplus3: [{cal_mh5['vartheta_prime_lb']:.6f}, {cal_mh5['vartheta_prime_ub']:.6f}] "
        f"(exact vbar^3={VBAR7**3:.6f}, err={abs(cal_mh5['vartheta_prime_lb']-VBAR7**3):.2e})",
        flush=True,
    )

    M_op_h5 = np.zeros((6, 6), dtype=int)
    M_op_h5[:4, :4] = M_OPUS
    M_op_h5[4:, 4:] = M_H5
    cal_op_h5 = full_certify_r6("baseline_MOpus_oplus_MH5", "calibration", M_op_h5)
    print(
        f"  baseline M_Opus+M_H5: [{cal_op_h5['vartheta_prime_lb']:.6f}, {cal_op_h5['vartheta_prime_ub']:.6f}] "
        f"F6=[{cal_op_h5['F6_lb']:.6f}, {cal_op_h5['F6_ub']:.6f}] (product 4+2={thp_op*VBAR7/F0**6:.6f}, root6={cal_op_h5['F6_root6_lb']:.6f})",
        flush=True,
    )

    # Helper to draw random GL_2 blocks from mixed hole classes
    all_gl2 = [m for k in (0, 2, 4, 6, 8) for m in gl2_ef[k]]
    hole_gl2 = [m for k in (2, 4, 6, 8) for m in gl2_ef[k]]

    candidates: list[tuple[float, str, str, np.ndarray, dict]] = []  # (fast_lb, label, regime, M, meta)
    regime_stats = {}

    # ------------------------------------------------------------------
    # Regime 1: Dense Rank-1 Shears of Mixed-Hole 2x2 Block-Diagonal M_0
    # ------------------------------------------------------------------
    print("\n=== [WP 4.1] Step 3: Regime 1 — Dense Rank-1 Shears of Block-Diag M_0 (320 trials) ===", flush=True)
    r1_lbs = []
    r1_best = (0.0, None, None)
    for idx in range(320):
        # Mix 3 sub-pools: (a) mixed 0/2/4/6/8 blocks like S41-11, (b) all hole-bearing, (c) M_H5^3
        mode = idx % 3
        M0 = np.zeros((6, 6), dtype=int)
        if mode == 0:
            for j in range(3):
                M0[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = all_gl2[int(rng.integers(len(all_gl2)))]
        elif mode == 1:
            for j in range(3):
                M0[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = hole_gl2[int(rng.integers(len(hole_gl2)))]
        else:
            M0 = M_H5_3.copy()
        # Find dense rank-1 edge-free shear (all 3 blocks nonzero in both u and v)
        found = None
        for _ in range(400):
            u = rng.integers(1, Q, size=6, dtype=int) if rng.random() < 0.7 else rng.integers(0, Q, size=6, dtype=int)
            v = rng.integers(1, Q, size=6, dtype=int) if rng.random() < 0.7 else rng.integers(0, Q, size=6, dtype=int)
            if any(u[2 * j] == 0 and u[2 * j + 1] == 0 for j in range(3)):
                continue
            if any(v[2 * j] == 0 and v[2 * j + 1] == 0 for j in range(3)):
                continue
            M = (M0 + np.outer(u, v)) % Q
            if det_mod7(M) != 0 and is_edge_free_6(M):
                found = (M, u, v)
                break
        if found is None:
            continue
        M, u, v = found
        lb, ub, nh, e2 = fast_score_r6(M, iters=160)
        f_lb = lb / (F0**6)
        r1_lbs.append(f_lb)
        if f_lb > r1_best[0]:
            r1_best = (f_lb, M.copy(), {"mode": mode, "M0": M0.tolist(), "u": u.tolist(), "v": v.tolist(), "nh": nh, "e2": e2})
        candidates.append((lb, f"reg1_rk1_{idx}", "regime1_dense_rk1", M.copy(), {"mode": mode, "M0": M0.tolist(), "u": u.tolist(), "v": v.tolist()}))
    regime_stats["regime1_dense_rk1"] = {
        "n_eval": len(r1_lbs),
        "median_F6": float(np.median(r1_lbs)),
        "p90_F6": float(np.percentile(r1_lbs, 90)),
        "max_F6_fast": float(max(r1_lbs)),
        "max_root6_fast": float(max(r1_lbs) ** (1.0 / 6.0)),
    }
    print(f"  Regime 1 ({len(r1_lbs)} evals): median F6={regime_stats['regime1_dense_rk1']['median_F6']:.4f}, max F6={r1_best[0]:.5f} (root6={r1_best[0]**(1/6):.5f}, nh={r1_best[2]['nh']})", flush=True)

    # ------------------------------------------------------------------
    # Regime 2: Dense Rank-2 Shears of Block-Diagonal M_0
    # ------------------------------------------------------------------
    print("\n=== [WP 4.1] Step 4: Regime 2 — Dense Rank-2 Shears of Block-Diag M_0 (240 trials) ===", flush=True)
    r2_lbs = []
    r2_best = (0.0, None, None)
    for idx in range(240):
        M0 = np.zeros((6, 6), dtype=int)
        pool = all_gl2 if idx % 2 == 0 else hole_gl2
        for j in range(3):
            M0[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = pool[int(rng.integers(len(pool)))]
        found = None
        for _ in range(400):
            U = rng.integers(0, Q, size=(6, 2), dtype=int)
            V = rng.integers(0, Q, size=(6, 2), dtype=int)
            if any(np.all(V[2 * j : 2 * j + 2] == 0) for j in range(3)):
                continue
            M = (M0 + U @ V.T) % Q
            if det_mod7(M) != 0 and is_edge_free_6(M):
                found = (M, U, V)
                break
        if found is None:
            continue
        M, U, V = found
        lb, ub, nh, e2 = fast_score_r6(M, iters=160)
        f_lb = lb / (F0**6)
        r2_lbs.append(f_lb)
        if f_lb > r2_best[0]:
            r2_best = (f_lb, M.copy(), {"M0": M0.tolist(), "U": U.tolist(), "V": V.tolist(), "nh": nh, "e2": e2})
        candidates.append((lb, f"reg2_rk2_{idx}", "regime2_dense_rk2", M.copy(), {"M0": M0.tolist(), "U": U.tolist(), "V": V.tolist()}))
    regime_stats["regime2_dense_rk2"] = {
        "n_eval": len(r2_lbs),
        "median_F6": float(np.median(r2_lbs)),
        "p90_F6": float(np.percentile(r2_lbs, 90)),
        "max_F6_fast": float(max(r2_lbs)),
        "max_root6_fast": float(max(r2_lbs) ** (1.0 / 6.0)),
    }
    print(f"  Regime 2 ({len(r2_lbs)} evals): median F6={regime_stats['regime2_dense_rk2']['median_F6']:.4f}, max F6={r2_best[0]:.5f} (root6={r2_best[0]**(1/6):.5f}, nh={r2_best[2]['nh']})", flush=True)

    # ------------------------------------------------------------------
    # Regime 3: 4+2 Direct Sums M_Opus oplus M_2 + Rank-1 Coupling Shears
    # ------------------------------------------------------------------
    print("\n=== [WP 4.1] Step 5: Regime 3 — (M_Opus oplus M_2) + Rank-1 Coupling Shears (260 trials) ===", flush=True)
    r3_lbs = []
    r3_best = (0.0, None, None)
    for idx in range(260):
        M2 = all_gl2[int(rng.integers(len(all_gl2)))]
        M0 = np.zeros((6, 6), dtype=int)
        M0[:4, :4] = M_OPUS
        M0[4:, 4:] = M2
        found = None
        for _ in range(400):
            u = rng.integers(0, Q, size=6, dtype=int)
            v = rng.integers(0, Q, size=6, dtype=int)
            if np.all(u[:4] == 0) or np.all(u[4:] == 0) or np.all(v[:4] == 0) or np.all(v[4:] == 0):
                continue
            M = (M0 + np.outer(u, v)) % Q
            if det_mod7(M) != 0 and is_edge_free_6(M):
                found = (M, u, v)
                break
        if found is None:
            continue
        M, u, v = found
        lb, ub, nh, e2 = fast_score_r6(M, iters=160)
        f_lb = lb / (F0**6)
        r3_lbs.append(f_lb)
        if f_lb > r3_best[0]:
            r3_best = (f_lb, M.copy(), {"M2": M2.tolist(), "u": u.tolist(), "v": v.tolist(), "nh": nh, "e2": e2})
        candidates.append((lb, f"reg3_4p2_{idx}", "regime3_4plus2_coupled", M.copy(), {"M2": M2.tolist(), "u": u.tolist(), "v": v.tolist()}))
    regime_stats["regime3_4plus2_coupled"] = {
        "n_eval": len(r3_lbs),
        "median_F6": float(np.median(r3_lbs)),
        "p90_F6": float(np.percentile(r3_lbs, 90)),
        "max_F6_fast": float(max(r3_lbs)),
        "max_root6_fast": float(max(r3_lbs) ** (1.0 / 6.0)),
    }
    print(f"  Regime 3 ({len(r3_lbs)} evals): median F6={regime_stats['regime3_4plus2_coupled']['median_F6']:.4f}, max F6={r3_best[0]:.5f} (root6={r3_best[0]**(1/6):.5f}, nh={r3_best[2]['nh']})", flush=True)

    # ------------------------------------------------------------------
    # Regime 4: Unstructured Random Edge-Free GL_6(F_7) + Targeted Evolutionary Ascent
    # ------------------------------------------------------------------
    print("\n=== [WP 4.1] Step 6: Regime 4A — Unstructured Random Edge-Free GL_6(F_7) (240 trials) ===", flush=True)
    r4_lbs = []
    r4_best = (0.0, None, 0)
    for idx in range(240):
        M = random_ef_r6_matrix(rng)
        lb, ub, nh, e2 = fast_score_r6(M, iters=160)
        f_lb = lb / (F0**6)
        r4_lbs.append(f_lb)
        if f_lb > r4_best[0]:
            r4_best = (f_lb, M.copy(), nh)
        candidates.append((lb, f"reg4_rand_{idx}", "regime4_random", M.copy(), {}))
    regime_stats["regime4_random"] = {
        "n_eval": len(r4_lbs),
        "median_F6": float(np.median(r4_lbs)),
        "p90_F6": float(np.percentile(r4_lbs, 90)),
        "max_F6_fast": float(max(r4_lbs)),
        "max_root6_fast": float(max(r4_lbs) ** (1.0 / 6.0)),
    }
    print(f"  Regime 4A ({len(r4_lbs)} evals): median F6={regime_stats['regime4_random']['median_F6']:.4f}, max F6={r4_best[0]:.5f} (root6={r4_best[0]**(1/6):.5f}, nh={r4_best[2]})", flush=True)

    print("\n=== [WP 4.1] Step 7: Regime 4B — Evolutionary Ascent for Global F_max(6) (500 mutations) ===", flush=True)
    # Seed population with top 12 distinct matrices across Regimes 1..4 + M_Opus oplus M_H5
    candidates.sort(key=lambda x: x[0], reverse=True)
    pop: list[tuple[float, np.ndarray, str]] = [(cal_op_h5["vartheta_prime_lb"], M_op_h5.copy(), "seed_4p2")]
    seen_keys = {tuple(M_op_h5.ravel().tolist())}
    for lb, lab, reg, M_c, _ in candidates:
        key = tuple(M_c.ravel().tolist())
        if key not in seen_keys:
            seen_keys.add(key)
            pop.append((lb, M_c.copy(), lab))
        if len(pop) >= 14:
            break
    pop.sort(key=lambda x: x[0], reverse=True)

    evo_evals = 0
    evo_improvements = 0
    for step in range(500):
        # Pick parent biased toward top performers
        p_idx = int(rng.integers(min(len(pop), 6))) if rng.random() < 0.75 else int(rng.integers(len(pop)))
        parent_lb, parent_M, parent_tag = pop[p_idx]
        # Propose mutation: 1-entry edit, 2-entry edit, or rank-1 shear (sparse or dense)
        mut_M = None
        for _ in range(120):
            cand = parent_M.copy()
            r_kind = rng.random()
            if r_kind < 0.45:
                # 1-entry mutation
                ii, jj = int(rng.integers(6)), int(rng.integers(6))
                cand[ii, jj] = (cand[ii, jj] + int(rng.integers(1, Q))) % Q
            elif r_kind < 0.75:
                # 2-entry mutation
                for _ in range(2):
                    ii, jj = int(rng.integers(6)), int(rng.integers(6))
                    cand[ii, jj] = (cand[ii, jj] + int(rng.integers(1, Q))) % Q
            else:
                # Rank-1 shear (random sparsity)
                u = rng.integers(0, Q, size=6, dtype=int)
                v = rng.integers(0, Q, size=6, dtype=int)
                if rng.random() < 0.5:
                    # sparse 2-3 entries
                    u[rng.random(6) < 0.5] = 0
                    v[rng.random(6) < 0.5] = 0
                if np.all(u == 0) or np.all(v == 0):
                    continue
                cand = (cand + np.outer(u, v)) % Q
            key = tuple(cand.ravel().tolist())
            if key in seen_keys:
                continue
            if det_mod7(cand) != 0 and is_edge_free_6(cand):
                mut_M = cand
                seen_keys.add(key)
                break
        if mut_M is None:
            continue
        evo_evals += 1
        lb, ub, nh, e2 = fast_score_r6(mut_M, iters=180)
        if lb > pop[-1][0]:
            pop.append((lb, mut_M.copy(), f"evo_{step}_from_{parent_tag}"))
            pop.sort(key=lambda x: x[0], reverse=True)
            pop = pop[:16]
            if lb > pop[1][0]:  # new #1!
                evo_improvements += 1
                f6 = lb / (F0**6)
                print(
                    f"  [Evo step {step:3d}] NEW #1: lb={lb:.5f} (F6={f6:.6f}, root6={f6**(1/6):.6f}, |Z|={nh}, 1+E2={e2:.4f})",
                    flush=True,
                )
        candidates.append((lb, f"evo_{step}", "regime4_evo", mut_M.copy(), {"parent": parent_tag}))

    regime_stats["regime4_evo"] = {
        "n_eval": evo_evals,
        "new_champion_hits": evo_improvements,
        "best_F6_fast": float(pop[0][0] / (F0**6)),
        "best_root6_fast": float((pop[0][0] / (F0**6)) ** (1.0 / 6.0)),
    }

    # ------------------------------------------------------------------
    # Full Zero-Trust Certification of Top Champions from EVERY Regime
    # ------------------------------------------------------------------
    print("\n=== [WP 4.1] Step 8: Full Zero-Trust Certification (gap < 1e-4) of Top Champions ===", flush=True)
    # Pick top 2 per regime + top 6 overall (deduplicated)
    selected: list[tuple[str, str, np.ndarray, dict]] = []
    sel_keys = set()

    def add_sel(lab, reg, M_c, meta):
        key = tuple(M_c.ravel().tolist())
        if key not in sel_keys:
            sel_keys.add(key)
            selected.append((lab, reg, M_c, meta))

    for reg_name in ("regime1_dense_rk1", "regime2_dense_rk2", "regime3_4plus2_coupled", "regime4_random", "regime4_evo"):
        sub = [c for c in candidates if c[2] == reg_name]
        sub.sort(key=lambda x: x[0], reverse=True)
        for lb, lab, reg, M_c, meta in sub[:2]:
            add_sel(lab, reg, M_c, meta)
    candidates.sort(key=lambda x: x[0], reverse=True)
    for lb, lab, reg, M_c, meta in candidates[:6]:
        add_sel(lab, reg, M_c, meta)

    certified = []
    for lab, reg, M_c, meta in selected:
        cert = full_certify_r6(lab, reg, M_c, meta)
        certified.append(cert)
        print(
            f"  CERT {lab:18s} ({reg:22s}): thp=[{cert['vartheta_prime_lb']:.5f}, {cert['vartheta_prime_ub']:.5f}] "
            f"F6=[{cert['F6_lb']:.5f}, {cert['F6_ub']:.5f}] root6=[{cert['F6_root6_lb']:.5f}, {cert['F6_root6_ub']:.5f}] "
            f"th_lb={cert['vartheta_lb']:.4f} |Z|={cert['n_holes']:5d} 1+E2={cert['one_plus_E2']:.3f} "
            f"m3={cert['m3_and_3block']['m3_exact']} isl2={cert['dual_code_and_K']['V2_mean_in_island']} "
            f"isl3={cert['m3_and_3block']['V3_mean_in_island']} z2x2={cert['dual_code_and_K']['has_2x2_zero_block']}",
            flush=True,
        )

    certified.sort(key=lambda x: x["F6_lb"], reverse=True)
    best_cert = certified[0]
    elapsed = time.perf_counter() - t0

    out = {
        "constants": {
            "TH7": TH7,
            "VBAR7": VBAR7,
            "F0": F0,
            "F0_4": F0**4,
            "F0_6": F0**6,
            "RHO_STAR": RHO_STAR,
            "R_W_CRIT": R_W_CRIT,
            "S41_11_root4": opus_audit["F4_root4_vartheta_prime"],
            "S41_11_F6_threshold": opus_audit["F4_vartheta_prime"] ** 1.5,
            "baseline_4plus2_F6": (opus_audit["vartheta_prime_exact"] * VBAR7) / (F0**6),
        },
        "gl2_edge_free_counts": gl2_counts,
        "S41_11_r4_audit": opus_audit,
        "calibrations": {"MH5_oplus3": cal_mh5, "MOpus_oplus_MH5": cal_op_h5},
        "regime_stats": regime_stats,
        "certified_champions": certified,
        "global_best_r6": {
            "label": best_cert["label"],
            "regime": best_cert["regime"],
            "F6_lb": best_cert["F6_lb"],
            "F6_ub": best_cert["F6_ub"],
            "F6_root6_lb": best_cert["F6_root6_lb"],
            "F6_root6_ub": best_cert["F6_root6_ub"],
            "beats_097344": best_cert["beats_S41_11_floor_097344"],
            "n_holes": best_cert["n_holes"],
            "m3_exact": best_cert["m3_and_3block"]["m3_exact"],
        },
        "elapsed_s": elapsed,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with OUT_PATH.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\n[WP 4.1] DONE in {elapsed:.2f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
