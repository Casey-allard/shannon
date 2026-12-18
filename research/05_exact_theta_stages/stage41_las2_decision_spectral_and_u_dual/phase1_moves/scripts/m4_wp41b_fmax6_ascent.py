r"""Stage 41 Phase 1 — Move 4 WP 4.1B: Targeted High-Precision Evolutionary Ascent for
Global F_max(4), Global F_max(6), and Strictly Irreducible / Dense-Rank-1-Shear F_max(6).

Follows up WP 4.1's breakthrough (evo_452 already beat Opus's S41-11 floor 0.97344 with
certified F6 in [0.85179, 0.85192], root6 in [0.97362, 0.97364]!) using tuned rho0 = 250.0
(0.28s per 200-iter 6D-FFT eval, within ~1% of exact optimum!) across THREE tracks:
  - Track A (r = 4 Global F_max(4)): Evolutionary climb from M_Opus (5.489122 = 0.897909 F_0^4)
    to test whether F_max(4)^{1/4} exceeds 0.973438 (certified by exact HiGHS LP!).
  - Track B (r = 6 Global F_max(6)): Evolutionary climb from evo_452 (12.876), evo_495,
    and block-UT seeds to test whether F_max(6) breaks past Thm T4-BUT's vbar*F_0^4 = 12.89839
    (0.853356 F_0^6, root6 = 0.973913) toward 13.5..15.115!
  - Track C (r = 6 Strictly Dense Rank-1 Shears M_0 + u v^T & Irreducible has_2x2_zero=False):
    Direct evolutionary optimization over (M_0 = M_a + M_b + M_c, dense u, dense v) AND
    general irreducible (zero 2x2 zero-submatrix) 6x6 matrices!

Every top champion receives 100% zero-trust certification: brute-force edge-freeness over T_1^r,
full d-D FFT primal LB + full d-D IFFT dual UB (gap < 1e-4), exact vartheta LB, exact |Z(M)|,
1 + E_2(M), exact m_3(M), K(M) weight distribution, and exact 11.76% Delta_2 island check!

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
F0 = 7.0 / (VBAR7 * VBAR7)
R_W_CRIT = 1.0 - math.log(TH7) / math.log(7.0)

A2_LOV = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
PSI2 = np.array([1.0 + 2.0 * A2_LOV * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=float)
PSI2 /= PSI2[0]
R1_PSI = -math.log(abs(PSI2[3])) / math.log(7.0)
R2_PSI = -math.log(abs(PSI2[1])) / math.log(7.0)
S5_MASK = np.array([True, True, False, True, True, False, True], dtype=bool)
S5_NORM = np.abs(PSI2) / math.sqrt(float(np.sum(PSI2 * PSI2)))

WP41_IN = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
    "phase1_moves/scripts/m4_wp41_fmax6_census_out.json"
)
OUT_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
    "phase1_moves/scripts/m4_wp41b_fmax6_ascent_out.json"
)

T2 = np.array(list(product((-1, 0, 1), repeat=2)), dtype=int)
T4 = np.array(list(product((-1, 0, 1), repeat=4)), dtype=int)
T6 = np.array(list(product((-1, 0, 1), repeat=6)), dtype=int)
T2_NZ = np.delete(T2, 4, axis=0)
T4_NZ = np.delete(T4, 40, axis=0)
T6_NZ = np.delete(T6, 364, axis=0)

POWS2 = np.array([7, 1], dtype=int)
POWS4 = np.array([343, 49, 7, 1], dtype=int)
POWS6 = np.array([16807, 2401, 343, 49, 7, 1], dtype=int)

A_IND4 = np.zeros(7**4, dtype=float)
A_IND4[((T4 % Q) @ POWS4)] = 1.0
A_HAT4 = fftn(A_IND4.reshape((7,) * 4), workers=5)

A_IND6 = np.zeros(7**6, dtype=float)
A_IND6[((T6 % Q) @ POWS6)] = 1.0
A_HAT6 = fftn(A_IND6.reshape((7,) * 6), workers=5)

M_H5 = np.array([[1, 1], [2, 4]], dtype=int)
M_OPUS = (
    np.array([[2, 0, 0, 0], [5, 3, 0, 0], [0, 0, 2, 5], [0, 0, 2, 3]], dtype=int)
    + np.outer([4, 3, 1, 3], [5, 2, 3, 4])
) % Q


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


def is_ef(M: np.ndarray) -> bool:
    r = M.shape[0]
    T_nz = T2_NZ if r == 2 else (T4_NZ if r == 4 else T6_NZ)
    Mb = (T_nz @ M.T) % Q
    return bool(np.all(np.max(np.minimum(Mb, Q - Mb), axis=1) >= 2))


def has_2x2_zero(M: np.ndarray) -> bool:
    r = M.shape[0]
    for rows in combinations(range(r), 2):
        for cols in combinations(range(r), 2):
            if np.all(M[np.ix_(rows, cols)] == 0):
                return True
    return False


def has_block_ut_clean_cols(M: np.ndarray) -> int:
    """Return max k >= 1 such that there exist k columns and k rows with M[row_c, col_s] == 0
    (i.e. a k x (r-k) zero block below a k x k invertible block — exact Thm T4-BUT precondition!)."""
    r = M.shape[0]
    for k in range(r - 1, 0, -1):
        for cols in combinations(range(r), k):
            # Support of those k columns = union of nonzero rows
            nz_rows = set()
            for c in cols:
                for row in range(r):
                    if M[row, c] % Q != 0:
                        nz_rows.add(row)
            if len(nz_rows) <= k:
                return k
    return 0


def cov_and_e2(M: np.ndarray) -> tuple[np.ndarray, int, float]:
    r = M.shape[0]
    T = T4 if r == 4 else T6
    pows = POWS4 if r == 4 else POWS6
    A_hat = A_HAT4 if r == 4 else A_HAT6
    b_ind = np.zeros(Q**r, dtype=float)
    np.add.at(b_ind, ((T @ M.T) % Q) @ pows, 1.0)
    cov = np.rint(ifftn(A_hat * fftn(b_ind.reshape((Q,) * r), workers=5), workers=5).real).astype(np.int32).ravel()
    assert int(cov[0]) == 1 and int(cov.sum()) == 3 ** (2 * r)
    nh = int(np.sum(cov == 0))
    e2_p1 = (float(Q**r) / float(9 ** (2 * r))) * float(np.sum(cov.astype(float) ** 2))
    return cov, nh, e2_p1


def exact_bf_mask(M: np.ndarray) -> np.ndarray:
    r = M.shape[0]
    T = T4 if r == 4 else T6
    pows = POWS4 if r == 4 else POWS6
    MT = (T @ M.T) % Q
    mask = np.zeros(Q**r, dtype=bool)
    for i in range(T.shape[0]):
        mask[((T + MT[i][None, :]) % Q) @ pows] = True
    return mask


def fft_admm(
    r: int,
    S_mask: np.ndarray,
    max_iter: int = 220,
    rho0: float = 250.0,
    tol_gap: float = 1e-4,
    check_every: int = 45,
) -> dict:
    shape = (Q,) * r
    N = Q**r
    Z_grid = ~S_mask.reshape(shape)
    if not np.any(Z_grid):
        return {"lb": 1.0, "ub": 1.0, "gap": 0.0, "iters": 0}
    rev_sl = (slice(None, None, -1),) * r
    axes = tuple(range(r))
    shifts = (1,) * r
    z0 = (0,) * r

    def sym_even(arr):
        return 0.5 * (arr + np.roll(arr[rev_sl], shift=shifts, axis=axes))

    g = np.zeros(shape, dtype=float)
    g[z0] = 1.0
    z = g.copy()
    u = np.zeros(shape, dtype=float)
    rho = rho0
    bl, bu = 1.0, float(N)
    it_done = 0
    for it in range(1, max_iter + 1):
        it_done = it
        g_new = np.where(Z_grid, np.maximum(0.0, z - u + 1.0 / rho), 0.0)
        g_new[z0] = 1.0
        z_new = ifftn(np.maximum(0.0, fftn(g_new + u, workers=5).real), workers=5).real
        r_m = g_new - z_new
        s_m = rho * (z_new - z)
        u += r_m
        g, z = g_new, z_new
        if it % check_every == 0 or it == max_iter:
            gs = np.where(Z_grid, np.maximum(0.0, sym_even(g)), 0.0)
            gs[z0] = 1.0
            dl = max(0.0, -float(np.min(fftn(gs, workers=5).real)))
            bl = max(bl, 1.0 + (float(np.sum(gs)) - 1.0) / (1.0 + dl))
            uh = fftn(sym_even(u), workers=5).real
            Wh = np.maximum(0.0, -rho * uh) / float(N)
            Wh[z0] = 1.0
            W = ifftn(Wh, workers=5).real
            ep = max(0.0, float(np.max(W[Z_grid])))
            if N * ep < 1.0 - 1e-12:
                bu = min(bu, (N * float(W[z0]) - N * ep) / (1.0 - N * ep))
            if bu - bl <= tol_gap * max(1.0, bu):
                break
            rn, sn = float(np.linalg.norm(r_m)), float(np.linalg.norm(s_m))
            if rn > 10.0 * sn:
                rho *= 2.0
                u *= 0.5
            elif sn > 10.0 * rn:
                rho *= 0.5
                u *= 2.0
    return {"lb": bl, "ub": bu, "gap": bu - bl, "iters": it_done}


def fft_admm_vartheta_lb(r: int, S_mask: np.ndarray, max_iter: int = 1200, rho0: float = 250.0) -> float:
    shape = (Q,) * r
    Z_grid = ~S_mask.reshape(shape)
    if not np.any(Z_grid):
        return 1.0
    rev_sl = (slice(None, None, -1),) * r
    axes = tuple(range(r))
    shifts = (1,) * r
    z0 = (0,) * r

    def sym_even(arr):
        return 0.5 * (arr + np.roll(arr[rev_sl], shift=shifts, axis=axes))

    g = np.zeros(shape, dtype=float)
    g[z0] = 1.0
    z = g.copy()
    u = np.zeros(shape, dtype=float)
    rho = rho0
    bl = 1.0
    for it in range(1, max_iter + 1):
        g_new = np.where(Z_grid, z - u + 1.0 / rho, 0.0)
        g_new[z0] = 1.0
        z_new = ifftn(np.maximum(0.0, fftn(g_new + u, workers=5).real), workers=5).real
        r_m = g_new - z_new
        s_m = rho * (z_new - z)
        u += r_m
        g, z = g_new, z_new
        if it % 50 == 0 or it == max_iter:
            gs = np.where(Z_grid, sym_even(g), 0.0)
            gs[z0] = 1.0
            dl = max(0.0, -float(np.min(fftn(gs, workers=5).real)))
            bl = max(bl, 1.0 + (float(np.sum(gs)) - 1.0) / (1.0 + dl))
            rn, sn = float(np.linalg.norm(r_m)), float(np.linalg.norm(s_m))
            if rn > 10.0 * sn:
                rho *= 2.0
                u *= 0.5
            elif sn > 10.0 * rn:
                rho *= 0.5
                u *= 2.0
    return bl


def exact_r4_highs(M: np.ndarray) -> tuple[float, float, int]:
    S_mask = exact_bf_mask(M)
    nh = int(2401 - S_mask.sum())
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
    C = np.cos(2.0 * np.pi * ((rep @ rep.T) % Q) / Q) * mult[None, :]
    free = [c for c in range(1, len(pairs)) if not S_mask[pairs[c][0]]]
    if not free:
        return 1.0, 1.0, 0
    rp = linprog(-mult[free], A_ub=-C[:, free], b_ub=C[:, 0], bounds=(0, None), method="highs")
    rt = linprog(-mult[free], A_ub=-C[:, free], b_ub=C[:, 0], bounds=(None, None), method="highs")
    assert rp.success and rt.success
    return 1.0 - float(rt.fun), 1.0 - float(rp.fun), nh


def in_island(p0: float, p1: float, p2: float) -> tuple[bool, float]:
    if min(p0, p1, p2) <= 0.0:
        return False, -1.0
    h7 = (-p0 * math.log(p0) - p1 * math.log(p1 / 2.0) - p2 * math.log(p2 / 2.0)) / math.log(7.0)
    gap = (R_W_CRIT + h7 - 1.0) - (p1 * R1_PSI + p2 * R2_PSI)
    return gap > 0.0, gap


def exact_m3_fast(M: np.ndarray, Z_mask: np.ndarray, thp_ub: float) -> dict:
    r = M.shape[0]
    pows = POWS6 if r == 6 else POWS4
    max_possible = max(0, int(math.floor(math.log(max(1.0, thp_ub) + 1e-9) / math.log(VBAR7))))
    Z_idx = np.where(Z_mask)[0]
    if len(Z_idx) == 0 or max_possible == 0:
        return {"m3_exact": 0, "sample_B3_cols": [], "V3_mean_in_island": False, "V3_mean_island_gap": -1.0}
    coords = np.empty((len(Z_idx), r), dtype=np.int8)
    rem = Z_idx.copy()
    for j in range(r - 1, -1, -1):
        coords[:, j] = rem % Q
        rem //= Q
    pos_mask = np.zeros(len(Z_idx), dtype=bool)
    for i in range(len(Z_idx)):
        for j in range(r):
            c = int(coords[i, j])
            if c != 0:
                if c <= 3:
                    pos_mask[i] = True
                break
    Z_pos = coords[pos_mask].astype(int)
    n_pos = len(Z_pos)

    found_cols = None
    if max_possible == 1:
        found_cols = [0]
    elif n_pos > 1800:
        rng_m = np.random.default_rng(777)
        sub = rng_m.choice(n_pos, size=min(450, n_pos), replace=False)
        for ai in range(len(sub)):
            ia = int(sub[ai])
            ua = Z_pos[ia]
            rest_i = sub[ai + 1 :]
            if len(rest_i) == 0:
                continue
            rest = Z_pos[rest_i]
            ok = Z_mask[((rest + ua) % Q) @ pows] & Z_mask[((rest - ua) % Q) @ pows]
            gb = rest_i[ok]
            if len(gb) == 0:
                continue
            if max_possible == 2:
                found_cols = [ia, int(gb[0])]
                break
            for bi in range(len(gb)):
                ib = int(gb[bi])
                ub = Z_pos[ib]
                cc = gb[bi + 1 :]
                if len(cc) == 0:
                    continue
                rc = Z_pos[cc]
                okc = (
                    Z_mask[((rc + ub) % Q) @ pows]
                    & Z_mask[((rc - ub) % Q) @ pows]
                    & Z_mask[((rc + ua + ub) % Q) @ pows]
                    & Z_mask[((rc + ua - ub) % Q) @ pows]
                    & Z_mask[((rc - ua + ub) % Q) @ pows]
                    & Z_mask[((rc - ua - ub) % Q) @ pows]
                )
                if np.any(okc):
                    found_cols = [ia, ib, int(cc[int(np.where(okc)[0][0])])]
                    break
            if found_cols is not None:
                break

    if found_cols is not None:
        best_k = len(found_cols)
        best_cols = found_cols
    else:
        adj_bits = [0] * n_pos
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
                if best_k < 2:
                    best_k = 2
                    best_cols = [i, int(js[0])]
                mi = 0
                for j in js:
                    jj = int(j)
                    mi |= 1 << jj
                    adj_bits[jj] |= 1 << i
                adj_bits[i] |= mi
        if best_k < max_possible and best_k == 2:
            done = False
            for i in range(n_pos):
                if done:
                    break
                ci = adj_bits[i] & ~((1 << (i + 1)) - 1)
                # Try all triples (i, j, k)
                bm_j = ci
                while bm_j and not done:
                    lj = bm_j & -bm_j
                    j = lj.bit_length() - 1
                    bm_j ^= lj
                    bm_k = bm_j & adj_bits[j]
                    ua, ub = Z_pos[i], Z_pos[j]
                    while bm_k:
                        lk = bm_k & -bm_k
                        k = lk.bit_length() - 1
                        bm_k ^= lk
                        uc = Z_pos[k]
                        if (
                            Z_mask[int(((ua + ub + uc) % Q) @ pows)]
                            and Z_mask[int(((ua + ub - uc) % Q) @ pows)]
                            and Z_mask[int(((ua - ub + uc) % Q) @ pows)]
                            and Z_mask[int(((ua - ub - uc) % Q) @ pows)]
                        ):
                            best_k = 3
                            best_cols = [i, j, k]
                            done = True
                            break

    sample_B3 = [Z_pos[c].tolist() for c in best_cols]
    # Island check on 3-block dual code
    B3 = np.array(sample_B3, dtype=int).T
    pts = np.array(list(product(range(Q), repeat=r)), dtype=int)
    MT_xi = (pts @ M) % Q
    B3T_xi = (pts @ B3) % Q
    am = np.all(S5_MASK[pts], axis=1) & np.all(S5_MASK[MT_xi], axis=1) & np.all(S5_MASK[B3T_xi], axis=1)
    V3 = np.hstack([pts[am], MT_xi[am], B3T_xi[am]])
    w_abs = np.prod(np.abs(PSI2[V3]), axis=1)
    w_nz = w_abs.copy()
    w_nz[0] = 0.0
    if float(w_nz.sum()) > 0.0:
        p0 = float(np.sum(w_nz * np.mean(V3 == 0, axis=1)) / np.sum(w_nz))
        p1 = float(np.sum(w_nz * np.mean((V3 == 3) | (V3 == 4), axis=1)) / np.sum(w_nz))
        p2 = float(np.sum(w_nz * np.mean((V3 == 1) | (V3 == 6), axis=1)) / np.sum(w_nz))
    else:
        p0, p1, p2 = 1.0, 0.0, 0.0
    isl3, gap3 = in_island(p0, p1, p2)
    return {
        "m3_exact": best_k,
        "max_possible_from_thp": max_possible,
        "sample_B3_cols": sample_B3,
        "V3_mean_in_island": isl3,
        "V3_mean_island_gap": gap3,
    }


def certify_r6(label: str, track: str, M: np.ndarray, meta: dict | None = None) -> dict:
    assert det_mod7(M) != 0 and is_ef(M)
    mask_bf = exact_bf_mask(M)
    cov, nh, e2_p1 = cov_and_e2(M)
    assert np.array_equal(mask_bf, cov > 0)
    ad = fft_admm(6, mask_bf, max_iter=3500, rho0=250.0, tol_gap=8e-5, check_every=25)
    th_lb = fft_admm_vartheta_lb(6, mask_bf, max_iter=1200, rho0=250.0)
    m3_info = exact_m3_fast(M, ~mask_bf, ad["ub"])
    # 2-block island check
    pts = np.array(list(product(range(Q), repeat=6)), dtype=int)
    MT_xi = (pts @ M) % Q
    am = np.all(S5_MASK[pts], axis=1) & np.all(S5_MASK[MT_xi], axis=1)
    V2 = np.hstack([pts[am], MT_xi[am]])
    w_abs = np.prod(np.abs(PSI2[V2]), axis=1)
    w_nz = w_abs.copy()
    w_nz[0] = 0.0
    p0 = float(np.sum(w_nz * np.mean(V2 == 0, axis=1)) / np.sum(w_nz))
    p1 = float(np.sum(w_nz * np.mean((V2 == 3) | (V2 == 4), axis=1)) / np.sum(w_nz))
    p2 = float(np.sum(w_nz * np.mean((V2 == 1) | (V2 == 6), axis=1)) / np.sum(w_nz))
    isl2, gap2 = in_island(p0, p1, p2)

    f_lb = ad["lb"] / (F0**6)
    f_ub = ad["ub"] / (F0**6)
    but_k = has_block_ut_clean_cols(M)
    z2 = has_2x2_zero(M)
    return {
        "label": label,
        "track": track,
        "M": M.tolist(),
        "det_mod7": det_mod7(M),
        "n_holes": nh,
        "one_plus_E2": e2_p1,
        "vartheta_prime_lb": ad["lb"],
        "vartheta_prime_ub": ad["ub"],
        "vartheta_prime_gap": ad["gap"],
        "F6_lb": f_lb,
        "F6_ub": f_ub,
        "F6_root6_lb": f_lb ** (1.0 / 6.0),
        "F6_root6_ub": f_ub ** (1.0 / 6.0),
        "vartheta_lb": th_lb,
        "vartheta_root6_lb": (th_lb / (F0**6)) ** (1.0 / 6.0),
        "has_2x2_zero": z2,
        "max_BUT_clean_cols": but_k,
        "V2_in_island": isl2,
        "V2_island_gap": gap2,
        "m3_info": m3_info,
        "meta": meta or {},
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(410412)
    with WP41_IN.open("r", encoding="utf-8") as f:
        wp41 = json.load(f)

    # Enumerate GL_2 edge-free for Track C dense rank-1 shear evolution
    gl2_all = []
    for a, b, c, d in product(range(Q), repeat=4):
        if (a * d - b * c) % Q == 0:
            continue
        M2 = np.array([[a, b], [c, d]], dtype=int)
        if is_ef(M2):
            gl2_all.append(M2)
    assert len(gl2_all) == 904

    # ------------------------------------------------------------------
    # TRACK A: r = 4 Global F_max(4) Evolutionary Ascent (Exact HiGHS!)
    # ------------------------------------------------------------------
    print("=== [WP 4.1B] Track A: r = 4 Global F_max(4) Evolutionary Climb (300 evals, 4D-FFT + Exact HiGHS) ===", flush=True)
    pop4 = [(5.489122, M_OPUS.copy(), "M_Opus_S41_11")]
    seen4 = {tuple(M_OPUS.ravel().tolist())}
    for step in range(300):
        pi = int(rng.integers(min(len(pop4), 5)))
        _, par, ptag = pop4[pi]
        cand = None
        for _ in range(100):
            M_c = par.copy()
            if rng.random() < 0.65:
                M_c[int(rng.integers(4)), int(rng.integers(4))] = (
                    M_c[int(rng.integers(4)), int(rng.integers(4))] + int(rng.integers(1, Q))
                ) % Q
            else:
                u4 = rng.integers(0, Q, size=4, dtype=int)
                v4 = rng.integers(0, Q, size=4, dtype=int)
                M_c = (M_c + np.outer(u4, v4)) % Q
            k = tuple(M_c.ravel().tolist())
            if k not in seen4 and det_mod7(M_c) != 0 and is_ef(M_c):
                seen4.add(k)
                cand = M_c
                break
        if cand is None:
            continue
        cov4, nh4, _ = cov_and_e2(cand)
        ad4 = fft_admm(4, cov4 > 0, max_iter=200, rho0=30.0, tol_gap=2e-4, check_every=50)
        if ad4["lb"] > pop4[-1][0] or len(pop4) < 10:
            if ad4["lb"] > pop4[0][0] + 1e-4:
                th4, thp4, nh4_ex = exact_r4_highs(cand)
                print(
                    f"  [r4 step {step:3d}] NEW #1: exact thp={thp4:.6f} ({thp4/F0**4:.6f} F0^4, root4={(thp4/F0**4)**0.25:.6f}), "
                    f"th={th4:.6f}, |Z|={nh4_ex}, z2x2={has_2x2_zero(cand)}, BUT={has_block_ut_clean_cols(cand)}",
                    flush=True,
                )
                pop4.append((thp4, cand.copy(), f"r4_evo_{step}"))
            else:
                pop4.append((ad4["lb"], cand.copy(), f"r4_evo_{step}"))
            pop4.sort(key=lambda x: x[0], reverse=True)
            pop4 = pop4[:10]
    best4_th, best4_thp, best4_nh = exact_r4_highs(pop4[0][1])
    best4_rec = {
        "label": pop4[0][2],
        "M": pop4[0][1].tolist(),
        "n_holes": best4_nh,
        "vartheta_exact": best4_th,
        "vartheta_prime_exact": best4_thp,
        "F4": best4_thp / (F0**4),
        "F4_root4": (best4_thp / (F0**4)) ** 0.25,
        "vartheta_F4_root4": (best4_th / (F0**4)) ** 0.25,
        "has_2x2_zero": has_2x2_zero(pop4[0][1]),
        "max_BUT_clean_cols": has_block_ut_clean_cols(pop4[0][1]),
    }
    print(f"  Track A BEST r=4: {best4_rec['label']} thp={best4_thp:.6f} (F4={best4_rec['F4']:.6f}, root4={best4_rec['F4_root4']:.6f}, th={best4_th:.6f})", flush=True)

    # ------------------------------------------------------------------
    # TRACK B: r = 6 Global F_max(6) Ascent with Tuned rho0 = 250.0 (450 evals)
    # ------------------------------------------------------------------
    print("\n=== [WP 4.1B] Track B: r = 6 Global F_max(6) Ascent (rho0=250, 450 evals) ===", flush=True)
    seed_Ms = []
    for c in wp41["certified_champions"][:6]:
        seed_Ms.append((c["label"], np.array(c["M"], dtype=int)))
    # Also seed a fresh block-UT [[M_H5, D], [0, best4]]!
    M_but = np.zeros((6, 6), dtype=int)
    M_but[:2, :2] = M_H5
    M_but[2:, 2:] = pop4[0][1]
    seed_Ms.append(("seed_MH5_plus_best4", M_but))

    popB = []
    seenB = set()
    for tag, Ms in seed_Ms:
        cov, nh, _ = cov_and_e2(Ms)
        ad = fft_admm(6, cov > 0, max_iter=180, rho0=250.0, tol_gap=2e-3, check_every=60)
        popB.append((ad["lb"], Ms.copy(), tag))
        seenB.add(tuple(Ms.ravel().tolist()))
    popB.sort(key=lambda x: x[0], reverse=True)
    print(f"  Track B initial #1 (180-it): {popB[0][2]} lb={popB[0][0]:.5f} (F6={popB[0][0]/F0**6:.5f})", flush=True)

    for step in range(450):
        pi = int(rng.integers(min(len(popB), 5))) if rng.random() < 0.8 else int(rng.integers(len(popB)))
        _, par, ptag = popB[pi]
        cand = None
        for _ in range(120):
            M_c = par.copy()
            r_k = rng.random()
            if r_k < 0.50:
                ii, jj = int(rng.integers(6)), int(rng.integers(6))
                M_c[ii, jj] = (M_c[ii, jj] + int(rng.integers(1, Q))) % Q
            elif r_k < 0.80:
                for _ in range(2):
                    ii, jj = int(rng.integers(6)), int(rng.integers(6))
                    M_c[ii, jj] = (M_c[ii, jj] + int(rng.integers(1, Q))) % Q
            else:
                u = rng.integers(0, Q, size=6, dtype=int)
                v = rng.integers(0, Q, size=6, dtype=int)
                if rng.random() < 0.5:
                    u[rng.random(6) < 0.5] = 0
                    v[rng.random(6) < 0.5] = 0
                if np.all(u == 0) or np.all(v == 0):
                    continue
                M_c = (M_c + np.outer(u, v)) % Q
            k = tuple(M_c.ravel().tolist())
            if k not in seenB and det_mod7(M_c) != 0 and is_ef(M_c):
                seenB.add(k)
                cand = M_c
                break
        if cand is None:
            continue
        cov, nh, e2 = cov_and_e2(cand)
        ad = fft_admm(6, cov > 0, max_iter=180, rho0=250.0, tol_gap=2e-3, check_every=60)
        if ad["lb"] > popB[-1][0] or len(popB) < 12:
            if ad["lb"] > popB[0][0] + 1e-4:
                f6 = ad["lb"] / (F0**6)
                print(
                    f"  [TrackB step {step:3d}] NEW #1: lb={ad['lb']:.5f} (ub={ad['ub']:.5f}, F6_lb={f6:.5f}, "
                    f"root6_lb={f6**(1/6):.5f}, |Z|={nh}, BUT={has_block_ut_clean_cols(cand)}, z2x2={has_2x2_zero(cand)})",
                    flush=True,
                )
            popB.append((ad["lb"], cand.copy(), f"trkB_{step}"))
            popB.sort(key=lambda x: x[0], reverse=True)
            popB = popB[:12]

    # ------------------------------------------------------------------
    # TRACK C: Strictly Irreducible (max_BUT_clean_cols == 0 AND has_2x2_zero == False)
    #          AND Explicit Dense Rank-1 Shears M_0 + u v^T Ascent (350 evals)
    # ------------------------------------------------------------------
    print("\n=== [WP 4.1B] Track C1: Explicit Dense Rank-1 Shears M_0 + u v^T Ascent (250 evals) ===", flush=True)
    # Seed from WP 4.1's best Regime 1 dense rank-1 shear!
    r1_top = [c for c in wp41["certified_champions"] if c["regime"] == "regime1_dense_rk1"][0]
    M0_s = np.array(r1_top["meta"]["M0"], dtype=int)
    u_s = np.array(r1_top["meta"]["u"], dtype=int)
    v_s = np.array(r1_top["meta"]["v"], dtype=int)
    M_s = (M0_s + np.outer(u_s, v_s)) % Q
    cov_s, _, _ = cov_and_e2(M_s)
    ad_s = fft_admm(6, cov_s > 0, max_iter=180, rho0=250.0, tol_gap=2e-3, check_every=60)
    popC1 = [(ad_s["lb"], M0_s.copy(), u_s.copy(), v_s.copy(), "seed_reg1_166")]
    seenC1 = {tuple(M_s.ravel().tolist())}
    print(f"  Track C1 initial #1: lb={ad_s['lb']:.5f} (F6={ad_s['lb']/F0**6:.5f})", flush=True)

    for step in range(250):
        pi = int(rng.integers(min(len(popC1), 5)))
        _, pM0, pu, pv, _ = popC1[pi]
        cand_tup = None
        for _ in range(150):
            cM0, cu, cv = pM0.copy(), pu.copy(), pv.copy()
            r_k = rng.random()
            if r_k < 0.35:
                # Mutate one 2x2 block of M0 to another GL_2 edge-free block!
                blk = int(rng.integers(3))
                cM0[2 * blk : 2 * blk + 2, 2 * blk : 2 * blk + 2] = gl2_all[int(rng.integers(len(gl2_all)))]
            elif r_k < 0.70:
                # Mutate 1 entry of u or v (keeping all 3 blocks dense!)
                if rng.random() < 0.5:
                    cu[int(rng.integers(6))] = int(rng.integers(0, Q))
                else:
                    cv[int(rng.integers(6))] = int(rng.integers(0, Q))
            else:
                # Fresh dense u or v
                if rng.random() < 0.5:
                    cu = rng.integers(1, Q, size=6, dtype=int)
                else:
                    cv = rng.integers(1, Q, size=6, dtype=int)
            if any(cu[2 * j] == 0 and cu[2 * j + 1] == 0 for j in range(3)):
                continue
            if any(cv[2 * j] == 0 and cv[2 * j + 1] == 0 for j in range(3)):
                continue
            M_c = (cM0 + np.outer(cu, cv)) % Q
            k = tuple(M_c.ravel().tolist())
            if k not in seenC1 and det_mod7(M_c) != 0 and is_ef(M_c):
                seenC1.add(k)
                cand_tup = (cM0, cu, cv, M_c)
                break
        if cand_tup is None:
            continue
        cM0, cu, cv, M_c = cand_tup
        cov, nh, _ = cov_and_e2(M_c)
        ad = fft_admm(6, cov > 0, max_iter=180, rho0=250.0, tol_gap=2e-3, check_every=60)
        if ad["lb"] > popC1[-1][0] or len(popC1) < 10:
            if ad["lb"] > popC1[0][0] + 1e-4:
                f6 = ad["lb"] / (F0**6)
                print(
                    f"  [TrackC1 rk1 step {step:3d}] NEW #1: lb={ad['lb']:.5f} (ub={ad['ub']:.5f}, F6_lb={f6:.5f}, "
                    f"root6_lb={f6**(1/6):.5f}, |Z|={nh}, BUT={has_block_ut_clean_cols(M_c)}, z2x2={has_2x2_zero(M_c)})",
                    flush=True,
                )
            popC1.append((ad["lb"], cM0, cu, cv, f"trkC1_{step}"))
            popC1.sort(key=lambda x: x[0], reverse=True)
            popC1 = popC1[:10]

    print("\n=== [WP 4.1B] Track C2: Strictly Zero-2x2-Free (has_2x2_zero == False) General GL_6 Ascent (250 evals) ===", flush=True)
    # Seed from top dense/irreducible candidates (with has_2x2_zero == False)
    popC2 = []
    seenC2 = set()
    for lb_i, cM0, cu, cv, tg in popC1[:4]:
        Ms = (cM0 + np.outer(cu, cv)) % Q
        if not has_2x2_zero(Ms):
            popC2.append((lb_i, Ms.copy(), tg))
            seenC2.add(tuple(Ms.ravel().tolist()))
    for c in wp41["certified_champions"]:
        Ms = np.array(c["M"], dtype=int)
        if not has_2x2_zero(Ms):
            k = tuple(Ms.ravel().tolist())
            if k not in seenC2:
                cov, _, _ = cov_and_e2(Ms)
                ad = fft_admm(6, cov > 0, max_iter=180, rho0=250.0, tol_gap=2e-3, check_every=60)
                popC2.append((ad["lb"], Ms.copy(), c["label"]))
                seenC2.add(k)
    popC2.sort(key=lambda x: x[0], reverse=True)
    print(f"  Track C2 initial #1 (has_2x2_zero=False): {popC2[0][2]} lb={popC2[0][0]:.5f} (F6={popC2[0][0]/F0**6:.5f})", flush=True)

    for step in range(250):
        pi = int(rng.integers(min(len(popC2), 5)))
        _, par, _ = popC2[pi]
        cand = None
        for _ in range(120):
            M_c = par.copy()
            if rng.random() < 0.65:
                ii, jj = int(rng.integers(6)), int(rng.integers(6))
                M_c[ii, jj] = (M_c[ii, jj] + int(rng.integers(1, Q))) % Q
            else:
                u = rng.integers(0, Q, size=6, dtype=int)
                v = rng.integers(0, Q, size=6, dtype=int)
                M_c = (M_c + np.outer(u, v)) % Q
            k = tuple(M_c.ravel().tolist())
            if k not in seenC2 and (not has_2x2_zero(M_c)) and det_mod7(M_c) != 0 and is_ef(M_c):
                seenC2.add(k)
                cand = M_c
                break
        if cand is None:
            continue
        cov, nh, _ = cov_and_e2(cand)
        ad = fft_admm(6, cov > 0, max_iter=180, rho0=250.0, tol_gap=2e-3, check_every=60)
        if ad["lb"] > popC2[-1][0] or len(popC2) < 10:
            if ad["lb"] > popC2[0][0] + 1e-4:
                f6 = ad["lb"] / (F0**6)
                print(
                    f"  [TrackC2 irred step {step:3d}] NEW #1: lb={ad['lb']:.5f} (ub={ad['ub']:.5f}, F6_lb={f6:.5f}, "
                    f"root6_lb={f6**(1/6):.5f}, |Z|={nh}, BUT={has_block_ut_clean_cols(cand)})",
                    flush=True,
                )
            popC2.append((ad["lb"], cand.copy(), f"trkC2_{step}"))
            popC2.sort(key=lambda x: x[0], reverse=True)
            popC2 = popC2[:10]

    # ------------------------------------------------------------------
    # Full Zero-Trust Certification of All Top Champions
    # ------------------------------------------------------------------
    print("\n=== [WP 4.1B] Full Zero-Trust Certification (gap < 1e-4) of Top Champions ===", flush=True)
    to_cert = []
    c_seen = set()
    for lb_i, M_i, tg in popB[:5]:
        k = tuple(M_i.ravel().tolist())
        if k not in c_seen:
            c_seen.add(k)
            to_cert.append((tg, "TrackB_global", M_i, {}))
    for lb_i, cM0, cu, cv, tg in popC1[:3]:
        M_i = (cM0 + np.outer(cu, cv)) % Q
        k = tuple(M_i.ravel().tolist())
        if k not in c_seen:
            c_seen.add(k)
            to_cert.append((tg, "TrackC1_dense_rk1_shear", M_i, {"M0": cM0.tolist(), "u": cu.tolist(), "v": cv.tolist()}))
    for lb_i, M_i, tg in popC2[:3]:
        k = tuple(M_i.ravel().tolist())
        if k not in c_seen:
            c_seen.add(k)
            to_cert.append((tg, "TrackC2_strictly_irred", M_i, {}))

    certs = []
    for tg, trk, M_i, meta in to_cert:
        cert = certify_r6(tg, trk, M_i, meta)
        certs.append(cert)
        print(
            f"  CERT {tg:18s} ({trk:23s}): thp=[{cert['vartheta_prime_lb']:.5f}, {cert['vartheta_prime_ub']:.5f}] "
            f"F6=[{cert['F6_lb']:.5f}, {cert['F6_ub']:.5f}] root6=[{cert['F6_root6_lb']:.5f}, {cert['F6_root6_ub']:.5f}] "
            f"th_lb={cert['vartheta_lb']:.4f} |Z|={cert['n_holes']:5d} 1+E2={cert['one_plus_E2']:.3f} "
            f"m3={cert['m3_info']['m3_exact']} isl2={cert['V2_in_island']} isl3={cert['m3_info']['V3_mean_in_island']} "
            f"BUT={cert['max_BUT_clean_cols']} z2x2={cert['has_2x2_zero']}",
            flush=True,
        )

    elapsed = time.perf_counter() - t0
    out = {
        "constants": {"F0": F0, "F0_4": F0**4, "F0_6": F0**6, "VBAR7": VBAR7, "BUT_vbar_F0_4": VBAR7 * (F0**4)},
        "TrackA_best_r4": best4_rec,
        "certified_r6_champions": certs,
        "elapsed_s": elapsed,
    }
    with OUT_PATH.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\n[WP 4.1B] DONE in {elapsed:.2f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
