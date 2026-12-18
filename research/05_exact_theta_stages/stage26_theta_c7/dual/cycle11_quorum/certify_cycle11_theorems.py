#!/usr/bin/env python3
r"""
Stage 26 Cycle 11 — 50-Digit mpmath.iv(50) Master Certifier (`certify_cycle11_theorems.py`):

Certifies in rigorous 50-digit interval arithmetic (`mpmath.iv`, `dps=50`) under `-B -W error`:
  1. Thm S26-C11-1 (Nullity-Theorem 4-View Invariance & Zero-Penalty Light-Row Hub-Dropping):
       - Permanent #104 M_3 star-shear asymmetry & strict 4-pair soundness guard.
       - Exact Nullity identity rk((M^{-1})_{S^c, T}) == rk(M_{T^c, S}) over 200 random d=8 cuts (0 violations).
       - Exact iv(50) single-col wt=2 Renyi-2 contraction constants rho_H2(q_dual) <= 0.993236, rho_H2(q_5) <= 0.998690.
       - Exact iv(50) Zero-Penalty Hub-Dropping kill on Primal's HubHeavy_Sublin_d24 (4 dense hubs dropped free -> m=10 disjoint cols!).
  2. Thm S26-C11-2 (Exact MacWilliams Duality for Thm C9-6, Hub-Dropped McDiarmid, & Stirling Rigidity + Scale-(ii) Fiber):
       - Exact 50-digit iv(50) verification of MacWilliams duality on invertible d=3 matrices across valid pairs.
       - Exact iv(50) Hub-Dropped McDiarmid mean-square row-degree gaps (wt=2: +0.039729 / +0.027831; large b: +0.127093 / +0.218917).
       - Exact iv(50) Stirling Hamming-ball rigidity constants:
           q_dual: alpha/p in [0.202770, 15.393832], max(gamma/alpha) <= 2.480314 (< 3!), K_0 <= 4.387416, dim(span(D)) >= 2.2546 alpha d;
           q_5:    alpha/p in [0.418322, 14.694511], max(gamma/alpha) <= 3.058371, K_0 <= 3.663316.
  3. Thm S26-C11-3 (5-Line Deterministic Small-p Kill of Linear-Rank M = I_d + U V^T & Asymptotic TwinExpander Kill):
       - Exact iv(50) certification of gamma_max = max_{b!=0}(7(q*q)(b)-1) (+0.238750 for q_dual; -0.010846 < 0 for q_5!),
         delta_V^crit (0.560636 / 0.434876), rho_max(delta_U) (0.395461*delta_U / 0.229315*delta_U),
         and concrete all-d -> inf deterministic kills at (rho, delta_U, delta_V) = (0.10, 0.70, 0.70) and (0.20, 0.75, 0.75).
       - Exact iv(50) asymptotic TwinExpander_bSqrt_d left-half submatrix contraction (b_eff >= 3 > 2.480314 -> <= 0.992359^{s'}).
  4. Thm S26-C11-4 (50-Digit Exact Parseval Certification of ALL 10/10 Primal forge11b Option 11-B Bosses -> 71/71 Cumulative!):
       - Strictly enforces exact 4-pair law VALID_PAIRS = {(M, q_dual), (M^-1, q_dual), (M^T, q5), (M^-T, q5)}.
       - Certifies exact 7^{s'} Parseval H_2(nu_W) in 50-digit mpmath.iv(50) on ALL 10/10 forge11b bosses (d=8..64, 0 violations!).
  5. Thm S26-C11-5 (Q-1/Q-2 Unrestricted Theta(C_7) Cross-Lift: Exact {0,3}^{o(n)} Product-Factor Trap & Constructive P_5^n Ball Seal):
       - Exact iv(50) certification of C_1 = {0, 3}: L_{w_t} === 1 for ALL t in [0, 1], max Y_2 = 1.431468, Y_2(0) = 0.637063 < 1
         (crushing r_3, W_3^{(3)} -> 0), E[Y_2 Y_3^2]/E[Y_3^2] = 1.083991 > 1 (-> +inf), E[U_2 Y_2^2] = 0.731316 < 1 (-> 0),
         E[Y_2 Y_2^{(2)} Y_3] = -0.353543 (oscillates sign & -> 0).
       - Exact iv(50) constructive P_5^{\boxtimes n} single-ball independent set A' \subset {-1,+1}^{I_1} x {-2,0,+2}^{I_2}
         achieving |A'|^{1/n} >= 2.673000 > 2.369762 = 5*vartheta/7 = b5_avg (> 1.572417 = Gen21 b5_min) under ALL-t L_{w_t}(0) <= 1!

Mandatory Asymptotic Litmus Test:
If this succeeds, it advances the certified asymptotic corridor 3.258840066218353 <= Theta(C_7) <= 3.317667207395
with 50-digit mpmath.iv(50) proofs of Thm S26-C11-1..5 across all d, n -> inf, killing 10/10 Option 11-B rank-expander
bosses (71/71 cumulative under strict 4-pair law) and establishing exact asymptotic product-factor and P_5^n single-ball
guards for unrestricted nonlinear Theta(C_7) with zero warnings.

Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=6, PYTHONDONTWRITEBYTECODE=1, -B -W error.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 55
mp.iv.dps = 50

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle11_quorum/cycle11_cert_out.json")
FORGE11B_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11b_option11b_rank_expander_bosses.json")
VALID_PAIRS = {("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")}


def iv_lo(x: mp.iv.mpf) -> float:
    return float(mp.mpf(x.a))


def iv_hi(x: mp.iv.mpf) -> float:
    return float(mp.mpf(x.b))


def iv_pair(x: mp.iv.mpf, digits: int = 12) -> list[str]:
    return [mp.nstr(mp.mpf(x.a), digits), mp.nstr(mp.mpf(x.b), digits)]


def build_measures_iv():
    """Construct exact q_5, q_dual, s, s_dual, hat(q_5), hat(q_dual), q*q in 50-digit mpmath.iv."""
    pi_iv = mp.iv.pi
    cos_iv = [mp.iv.cos(2 * pi_iv * k / 7) for k in range(7)]
    S5 = [0, 1, 2, 5, 6]
    # Real symmetric DFT of 1_{S5}: 1 + 2 cos(2pi x/7) + 2 cos(4pi x/7)
    s_iv = []
    q5_iv = []
    sqrt35 = mp.iv.sqrt(mp.iv.mpf(35))
    for x in range(7):
        val = mp.iv.mpf(1) + 2 * cos_iv[x % 7] + 2 * cos_iv[(2 * x) % 7]
        aval = abs(val)
        s_iv.append(aval / sqrt35)
        q5_iv.append((val * val) / mp.iv.mpf(35))

    # Fourier dual s_dual(u) = (1/sqrt(7)) sum_x s(x) cos(2pi u x / 7)
    sqrt7 = mp.iv.sqrt(mp.iv.mpf(7))
    sd_iv = []
    qd_iv = []
    for u in range(7):
        val = sum(s_iv[x] * cos_iv[(u * x) % 7] for x in range(7)) / sqrt7
        assert iv_lo(val) > 0.1601, "s_dual positivity failed"
        sd_iv.append(val)
        qd_iv.append(val * val)

    hq5_iv = [sum(q5_iv[x] * cos_iv[(u * x) % 7] for x in range(7)) for u in range(7)]
    hqd_iv = [sum(qd_iv[x] * cos_iv[(u * x) % 7] for x in range(7)) for u in range(7)]
    # Verify exact rational hat(q_5) = [1, 4/5, 3/5, 3/5, 3/5, 3/5, 4/5]
    exact_hq5 = [mp.iv.mpf(1), mp.iv.mpf(4)/5, mp.iv.mpf(3)/5, mp.iv.mpf(3)/5,
                 mp.iv.mpf(3)/5, mp.iv.mpf(3)/5, mp.iv.mpf(4)/5]
    for u in range(7):
        assert iv_hi(abs(hq5_iv[u] - exact_hq5[u])) < 1e-45

    qq5_iv = [sum(q5_iv[a] * q5_iv[(b - a) % 7] for a in range(7)) for b in range(7)]
    qqd_iv = [sum(qd_iv[a] * qd_iv[(b - a) % 7] for a in range(7)) for b in range(7)]

    return {
        "q5": q5_iv, "qd": qd_iv, "s": s_iv, "sd": sd_iv,
        "hq5": hq5_iv, "hqd": hqd_iv, "qq5": qq5_iv, "qqd": qqd_iv,
    }


def iv_H1(q):
    return -sum(v * mp.iv.log(v) for v in q)


def iv_H2(q):
    return -mp.iv.log(sum(v * v for v in q))


def iv_H_alpha(q, alpha: mp.iv.mpf):
    # Renyi entropy H_alpha(q) = (1/(1-alpha)) ln(sum q^alpha)
    return mp.iv.log(sum(v ** alpha for v in q)) / (mp.iv.mpf(1) - alpha)


def iv_C_beta(q, beta: mp.iv.mpf):
    # C_beta(q) = 7 * exp(-H_{1/(1+beta)}(q)) = 7 * (sum q^{1/(1+beta)})^{-(1+beta)/beta}
    alpha = mp.iv.mpf(1) / (mp.iv.mpf(1) + beta)
    return mp.iv.mpf(7) * mp.iv.exp(-iv_H_alpha(q, alpha))


def mat_inv_mod7(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    A = np.hstack([M.copy() % 7, np.eye(d, dtype=np.int64)])
    for col in range(d):
        piv = None
        for r in range(col, d):
            if A[r, col] % 7 != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("Singular matrix mod 7")
        if piv != col:
            A[[col, piv]] = A[[piv, col]]
        inv_p = pow(int(A[col, col]), -1, 7)
        A[col] = (A[col] * inv_p) % 7
        for r in range(d):
            if r != col and A[r, col] != 0:
                A[r] = (A[r] - A[r, col] * A[col]) % 7
    return A[:, d:] % 7


def rank_mod7(M: np.ndarray) -> int:
    A = (M.copy() % 7).astype(np.int64)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv_p = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv_p) % 7
        for i in range(r + 1, m):
            if A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def exact_F_q5_iv(M: np.ndarray, s_iv: list[mp.iv.mpf]) -> mp.iv.mpf:
    d = M.shape[0]
    tot = mp.iv.mpf(0)
    for idx in range(7 ** d):
        x = []
        tmp = idx
        for _ in range(d):
            x.append(tmp % 7)
            tmp //= 7
        px = mp.iv.mpf(1)
        py = mp.iv.mpf(1)
        for i in range(d):
            px *= s_iv[x[i]]
            yi = int(sum(int(M[i, j]) * x[j] for j in range(d)) % 7)
            py *= s_iv[yi]
        tot += px * py
    return tot


def exact_Phi_macwilliams_iv(A: np.ndarray, hq_iv: list[mp.iv.mpf], qq_iv: list[mp.iv.mpf], p_iv: mp.iv.mpf):
    d = A.shape[0]
    hq2 = [v * v for v in hq_iv]
    primal = mp.iv.mpf(0)
    for idx in range(7 ** d):
        xi = []
        tmp = idx
        wt = 0
        for _ in range(d):
            val = tmp % 7
            xi.append(val)
            if val != 0:
                wt += 1
            tmp //= 7
        prod_hq2 = mp.iv.mpf(1)
        for i in range(d):
            yi = int(sum(int(A[i, j]) * xi[j] for j in range(d)) % 7)
            prod_hq2 *= hq2[yi]
        primal += (p_iv ** wt) * prod_hq2

    r_p = (mp.iv.mpf(1) - p_iv) / (mp.iv.mpf(1) + 6 * p_iv)
    dual = mp.iv.mpf(0)
    AT = A.T % 7
    for idx in range(7 ** d):
        v = []
        tmp = idx
        for _ in range(d):
            v.append(tmp % 7)
            tmp //= 7
        w = 0
        pqq = mp.iv.mpf(1)
        for i in range(d):
            pqq *= qq_iv[v[i]]
            yi = int(sum(int(AT[i, j]) * v[j] for j in range(d)) % 7)
            if yi != 0:
                w += 1
        dual += (r_p ** w) * pqq
    dual *= (mp.iv.mpf(1) + 6 * p_iv) ** d
    return primal, dual


def exact_c9_3plus_submatrix_iv(W: np.ndarray, q_iv: list[mp.iv.mpf], hq_iv: list[mp.iv.mpf],
                                beta_list: list[mp.iv.mpf]) -> dict:
    """
    Exact 50-digit mpmath.iv(50) evaluation of Thm S26-C9-3+ on a d x s' submatrix W:
      sum_{xi in F_7^{s'}} prod_{i=1}^d hq((W xi)_i)^2
    using exact integer type counting of (c_1, c_2, c_3) across ALL 7^{s'} vectors xi.
    """
    d, sp = W.shape
    assert rank_mod7(W) == sp, "Submatrix W must have full column rank s'"
    # Generate all 7^{s'} vectors in vectorized numpy
    n_vec = 7 ** sp
    idx = np.arange(n_vec, dtype=np.int64)
    Xi = np.empty((n_vec, sp), dtype=np.int64)
    tmp = idx.copy()
    for j in range(sp):
        Xi[:, j] = tmp % 7
        tmp //= 7
    Y = (Xi @ W.T) % 7  # shape (7^{s'}, d)
    # Since hq(u)^2 depends only on min(u, 7-u) in {0, 1, 2, 3}:
    symY = np.minimum(Y, (7 - Y) % 7)
    c1 = np.sum(symY == 1, axis=1)
    c2 = np.sum(symY == 2, axis=1)
    c3 = np.sum(symY == 3, axis=1)
    wts = c1 + c2 + c3
    d_min = int(np.min(wts[1:]))  # skip xi = 0

    # Group by unique (c1, c2, c3)
    types_arr = np.stack([c1, c2, c3], axis=1)
    uniq, counts = np.unique(types_arr, axis=0, return_counts=True)
    assert int(np.sum(counts)) == n_vec

    # Precompute iv(50) powers of hq(1)^2, hq(2)^2, hq(3)^2
    h1_sq = hq_iv[1] * hq_iv[1]
    h2_sq = hq_iv[2] * hq_iv[2]
    h3_sq = hq_iv[3] * hq_iv[3]
    p1 = [mp.iv.mpf(1)]
    p2 = [mp.iv.mpf(1)]
    p3 = [mp.iv.mpf(1)]
    for _ in range(d):
        p1.append(p1[-1] * h1_sq)
        p2.append(p2[-1] * h2_sq)
        p3.append(p3[-1] * h3_sq)

    S_iv = mp.iv.mpf(0)
    for (k1, k2, k3), cnt in zip(uniq, counts):
        S_iv += mp.iv.mpf(int(cnt)) * p1[int(k1)] * p2[int(k2)] * p3[int(k3)]

    # e^{-H_2(nu_W)} = S_iv / 7^{s'}
    inv_7sp = mp.iv.mpf(7) ** (-sp)
    coll_iv = S_iv * inv_7sp
    H2_nu_iv = -mp.iv.log(coll_iv)

    best_ub_iv = None
    best_beta = None
    for beta in beta_list:
        alpha = mp.iv.mpf(1) / (mp.iv.mpf(1) + beta)
        Ha = iv_H_alpha(q_iv, alpha)
        # F(M) <= exp(-(beta/2) * (H2_nu - sp * Ha))
        ub = mp.iv.exp(-(beta / 2) * (H2_nu_iv - sp * Ha))
        if best_ub_iv is None or iv_hi(ub) < iv_hi(best_ub_iv):
            best_ub_iv = ub
            best_beta = beta

    return {
        "sp": int(sp),
        "d_min": d_min,
        "n_unique_types": int(len(uniq)),
        "H2_nu_iv": iv_pair(H2_nu_iv),
        "best_beta": float(mp.mpf(best_beta.a)),
        "ub_iv": iv_pair(best_ub_iv),
        "ub_hi": iv_hi(best_ub_iv),
        "root_d_hi": iv_hi(best_ub_iv ** (mp.iv.mpf(1) / d)),
        "root_d_iv": iv_pair(best_ub_iv ** (mp.iv.mpf(1) / d)),
    }


def select_best_submatrix_cols(A: np.ndarray, sp: int, hq_np: np.ndarray, rng: np.random.Generator, n_trials: int = 120) -> list[int]:
    """Select an s'-column submatrix of A with largest exact float H_2(nu_W) (then certified in iv(50))."""
    d = A.shape[0]
    n_vec = 7 ** sp
    idx = np.arange(n_vec, dtype=np.int64)
    Xi = np.empty((n_vec, sp), dtype=np.int64)
    tmp = idx.copy()
    for j in range(sp):
        Xi[:, j] = tmp % 7
        tmp //= 7
    hq2_np = hq_np ** 2

    # Candidate pools: greedy max-weight-sum columns + random subsets
    col_wts = np.count_nonzero(A, axis=0)
    heavy_order = np.argsort(-col_wts).tolist()
    cands = [sorted(heavy_order[:sp])]
    if d >= 2 * sp:
        cands.append(sorted(list(range(sp))))
        cands.append(sorted(list(range(d // 2, d // 2 + sp))))
    for _ in range(n_trials):
        cands.append(sorted(rng.choice(d, size=sp, replace=False).tolist()))

    best_cols = None
    best_S = float("inf")
    seen = set()
    for cols in cands:
        key = tuple(cols)
        if key in seen:
            continue
        seen.add(key)
        W = A[:, cols]
        if rank_mod7(W) < sp:
            continue
        Y = (Xi @ W.T) % 7
        # Fast float sum of prod hq2[Y]
        S = float(np.sum(np.prod(hq2_np[Y], axis=1)))
        if S < best_S:
            best_S = S
            best_cols = cols
    assert best_cols is not None
    return best_cols


def certify_hub_dropping_on_matrix(A: np.ndarray, q_iv: list[mp.iv.mpf], hq_iv: list[mp.iv.mpf],
                                   max_drop: int = 8) -> dict:
    """
    Certify Thm S26-C11-1 Zero-Penalty Hub-Dropping on a concrete valid view A:
    Drop the top-h highest-degree rows T_heavy for FREE (|hat(q)(u)|^2 <= 1),
    greedily select pairwise-disjoint columns of light-weight >= 2 on L = T_heavy^c,
    and compute the exact iv(50) product bound via Thm C9-3+!
    """
    d = A.shape[0]
    row_degs = np.count_nonzero(A, axis=1)
    row_order = np.argsort(-row_degs).tolist()
    hq2_iv = [v * v for v in hq_iv]
    beta_grid = [mp.iv.mpf(k) / 40 for k in range(1, 21)]

    best = None
    for h in range(0, min(max_drop + 1, d)):
        dropped = sorted(row_order[:h])
        light_rows = [i for i in range(d) if i not in set(dropped)]
        A_L = A[light_rows, :]
        # Greedy independent set on columns with light_wt >= 2 (preferring smallest light_wt >= 2, then lowest conflict)
        cand_cols = []
        for j in range(d):
            supp = set(int(i) for i in np.flatnonzero(A_L[:, j]))
            if len(supp) >= 2:
                cand_cols.append((len(supp), j, supp))
        cand_cols.sort(key=lambda t: (t[0], t[1]))
        chosen = []
        used_rows = set()
        for lw, j, supp in cand_cols:
            if supp.isdisjoint(used_rows):
                chosen.append(j)
                used_rows |= supp
        m = len(chosen)
        if m == 0:
            continue
        # Compute exact iv(50) sum_j H2(q^{* wt_L(j)}) on L
        H2_total_iv = mp.iv.mpf(0)
        for j in chosen:
            col_vals = [int(A_L[r, j]) for r in np.flatnonzero(A_L[:, j])]
            S_j = mp.iv.mpf(1)
            for u in range(1, 7):
                prod_u = mp.iv.mpf(1)
                for c in col_vals:
                    prod_u *= hq2_iv[(c * u) % 7]
                S_j += prod_u
            H2_total_iv += -mp.iv.log(S_j / mp.iv.mpf(7))
        best_ub = None
        best_b = None
        for b in beta_grid:
            Ha = iv_H_alpha(q_iv, mp.iv.mpf(1) / (mp.iv.mpf(1) + b))
            ub = mp.iv.exp(-(b / 2) * (H2_total_iv - m * Ha))
            if best_ub is None or iv_hi(ub) < iv_hi(best_ub):
                best_ub = ub
                best_b = b
        if best is None or iv_hi(best_ub) < best["ub_hi"]:
            best = {
                "hubs_dropped": dropped,
                "n_hubs_dropped": h,
                "disjoint_cols": chosen,
                "m_disjoint": m,
                "best_beta": float(mp.mpf(best_b.a)),
                "ub_iv": iv_pair(best_ub),
                "ub_hi": iv_hi(best_ub),
                "root_d_iv": iv_pair(best_ub ** (mp.iv.mpf(1) / d)),
                "root_d_hi": iv_hi(best_ub ** (mp.iv.mpf(1) / d)),
            }
    return best


def main():
    t0 = time.time()
    meas = build_measures_iv()
    q5, qd, s, sd = meas["q5"], meas["qd"], meas["s"], meas["sd"]
    hq5, hqd, qq5, qqd = meas["hq5"], meas["hqd"], meas["qq5"], meas["qqd"]
    H1_5, H2_5 = iv_H1(q5), iv_H2(q5)
    H1_d, H2_d = iv_H1(qd), iv_H2(qd)
    C0_5 = mp.iv.mpf(7) * mp.iv.exp(-H1_5)
    C0_d = mp.iv.mpf(7) * mp.iv.exp(-H1_d)
    rho_5 = hq5[1]  # 4/5
    rho_d = hqd[1]  # max_{u!=0} |hqd(u)| = hqd(1)
    for u in range(1, 7):
        assert iv_lo(rho_5 - abs(hq5[u])) >= -1e-45
        assert iv_lo(rho_d - abs(hqd[u])) >= -1e-45

    print("=== 1. Thm S26-C11-1: Permanent #104 M_3 Guard, Nullity 4-View Invariance, & Hub-Dropping ===", flush=True)
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
    F_M3_iv = exact_F_q5_iv(M3, s)
    F_M3T_iv = exact_F_q5_iv(M3.T, s)
    gap_M3_iv = F_M3_iv - F_M3T_iv
    assert iv_lo(gap_M3_iv) > 0.01152
    print(f"  M_3 iv(50): F(M3)={iv_pair(F_M3_iv)[0]}, F(M3^T)={iv_pair(F_M3T_iv)[0]}, gap_lo={iv_lo(gap_M3_iv):.12f}", flush=True)

    # Nullity Theorem 200 cuts on random d=8 invertible matrices
    rng = np.random.default_rng(11011)
    nullity_checks = 0
    nullity_viol = 0
    for _ in range(10):
        while True:
            M = rng.integers(0, 7, size=(8, 8), dtype=np.int64)
            if rank_mod7(M) == 8:
                break
        Minv = mat_inv_mod7(M)
        for _ in range(20):
            k = int(rng.integers(1, 5))
            S = sorted(rng.choice(8, size=k, replace=False).tolist())
            T = sorted(rng.choice(8, size=k, replace=False).tolist())
            Sc = [i for i in range(8) if i not in S]
            Tc = [i for i in range(8) if i not in T]
            if rank_mod7(M[np.ix_(Tc, S)]) != rank_mod7(Minv[np.ix_(Sc, T)]):
                nullity_viol += 1
            nullity_checks += 1
    assert nullity_viol == 0

    # Exact iv(50) single-col wt=2 Renyi-2 contraction constants rho_H2(q)
    rho_H2_cert = {}
    for name, q_iv, hq_iv in [("q_dual", qd, hqd), ("q_5", q5, hq5)]:
        hq2 = [v * v for v in hq_iv]
        min_H2_wt2 = None
        for a in range(1, 7):
            for b in range(1, 7):
                S2 = mp.iv.mpf(1) + sum(hq2[(a * u) % 7] * hq2[(b * u) % 7] for u in range(1, 7))
                h2_val = -mp.iv.log(S2 / mp.iv.mpf(7))
                if min_H2_wt2 is None or iv_lo(h2_val) < iv_lo(min_H2_wt2):
                    min_H2_wt2 = h2_val
        best_rho = None
        best_b = None
        for k in range(1, 200):
            b = mp.iv.mpf(k) / 400
            Ha = iv_H_alpha(q_iv, mp.iv.mpf(1) / (mp.iv.mpf(1) + b))
            r_iv = mp.iv.exp(-(b / 2) * (min_H2_wt2 - Ha))
            if best_rho is None or iv_hi(r_iv) < iv_hi(best_rho):
                best_rho = r_iv
                best_b = b
        assert iv_hi(best_rho) < 1.0
        rho_H2_cert[name] = {
            "min_H2_wt2_iv": iv_pair(min_H2_wt2),
            "H1_iv": iv_pair(iv_H1(q_iv)),
            "best_beta": float(mp.mpf(best_b.a)),
            "rho_H2_iv": iv_pair(best_rho),
            "rho_H2_hi": iv_hi(best_rho),
        }
        print(f"  Thm C11-1 wt=2 rho_H2({name}) <= {iv_hi(best_rho):.9f} (beta={float(mp.mpf(best_b.a)):.4f})", flush=True)

    print("\n=== 2. Thm S26-C11-2: Exact MacWilliams Duality, Hub-Dropped McDiarmid, & Stirling Rigidity ===", flush=True)
    # Exact iv(50) MacWilliams check on 3 invertible d=3 matrices across valid pairs
    mw_max_iv_err = 0.0
    mw_checks = 0
    for seed_mat in [
        np.array([[1, 1, 0], [0, 1, 1], [1, 0, 2]], dtype=np.int64),
        np.array([[1, 2, 3], [2, 1, 5], [4, 6, 1]], dtype=np.int64),
        M3,
    ]:
        for p_rat in [mp.iv.mpf(1) / 20, mp.iv.mpf(1) / 4]:
            pr1, du1 = exact_Phi_macwilliams_iv(seed_mat, hqd, qqd, p_rat)
            pr2, du2 = exact_Phi_macwilliams_iv(seed_mat.T % 7, hq5, qq5, p_rat)
            err1 = iv_hi(abs(pr1 - du1))
            err2 = iv_hi(abs(pr2 - du2))
            mw_max_iv_err = max(mw_max_iv_err, err1, err2)
            mw_checks += 2
    assert mw_max_iv_err < 1e-44
    print(f"  MacWilliams iv(50) exact checks ({mw_checks}): max |primal - dual| <= {mw_max_iv_err:.3e}", flush=True)

    # Exact iv(50) McDiarmid gaps & Stirling Rigidity constants
    stirling_cert = {}
    for name, q_iv, hq_iv, C0_iv, rho_iv in [
        ("q_dual", qd, hqd, C0_d, rho_d),
        ("q_5", q5, hq5, C0_5, rho_5),
    ]:
        c0_iv = C0_iv - mp.iv.mpf(1)
        tau_mw_iv = (mp.iv.mpf(7) - C0_iv) / mp.iv.mpf(7)
        gap_large_b_iv = mp.iv.mpf(6) / 7 - tau_mw_iv
        # Exact wt=2 min Pr[(A^T V)_j != 0] = 1 - exp(-min_H2_wt2)
        hq2 = [v * v for v in hq_iv]
        min_pr_nz_wt2 = None
        for a in range(1, 7):
            for b in range(1, 7):
                S2 = mp.iv.mpf(1) + sum(hq2[(a * u) % 7] * hq2[(b * u) % 7] for u in range(1, 7))
                pr_nz = mp.iv.mpf(1) - S2 / mp.iv.mpf(7)
                if min_pr_nz_wt2 is None or iv_lo(pr_nz) < iv_lo(min_pr_nz_wt2):
                    min_pr_nz_wt2 = pr_nz
        gap_wt2_iv = min_pr_nz_wt2 - tau_mw_iv
        assert iv_lo(gap_wt2_iv) > 0.027

        # Exact iv(50) max(gamma/alpha) = ln(6/c0) / (2 * ln(1/rho))
        max_ratio_iv = mp.iv.log(mp.iv.mpf(6) / c0_iv) / (2 * mp.iv.log(mp.iv.mpf(1) / rho_iv))
        # Certified iv(50) bracket for c1, c2 solving x * ln(6*e/x) = c0
        e_iv = mp.iv.exp(mp.iv.mpf(1))
        def f_st(x_mp: mp.mpf) -> mp.iv.mpf:
            xi = mp.iv.mpf(x_mp)
            return xi * mp.iv.log(6 * e_iv / xi) - c0_iv
        # Bisect in mp(55), then certify bracket endpoints in iv(50)
        lo, hi = mp.mpf("1e-6"), mp.mpf("6")
        for _ in range(160):
            mid = (lo + hi) / 2
            if iv_hi(f_st(mid)) < 0:
                lo = mid
            else:
                hi = mid
        assert iv_hi(f_st(lo)) < 0 and iv_lo(f_st(hi)) > 0
        c1_iv = mp.iv.mpf([lo, hi])

        lo2, hi2 = mp.mpf("6"), mp.mpf("6") * mp.e - mp.mpf("1e-6")
        for _ in range(160):
            mid = (lo2 + hi2) / 2
            if iv_lo(f_st(mid)) > 0:
                lo2 = mid
            else:
                hi2 = mid
        assert iv_lo(f_st(lo2)) > 0 and iv_hi(f_st(hi2)) < 0
        c2_iv = mp.iv.mpf([lo2, hi2])

        K0_iv = mp.iv.log(6 * e_iv / c1_iv)
        dim_slope_iv = K0_iv / mp.iv.log(mp.iv.mpf(7))
        stirling_cert[name] = {
            "C0_iv": iv_pair(C0_iv),
            "c0_iv": iv_pair(c0_iv),
            "rho_iv": iv_pair(rho_iv),
            "tau_mw_iv": iv_pair(tau_mw_iv),
            "min_pr_nz_wt2_iv": iv_pair(min_pr_nz_wt2),
            "gap_wt2_iv": iv_pair(gap_wt2_iv),
            "gap_large_b_iv": iv_pair(gap_large_b_iv),
            "c1_iv": iv_pair(c1_iv),
            "c2_iv": iv_pair(c2_iv),
            "max_gamma_over_alpha_iv": iv_pair(max_ratio_iv),
            "max_gamma_over_alpha_hi": iv_hi(max_ratio_iv),
            "K0_iv": iv_pair(K0_iv),
            "scale_ii_dim_slope_iv": iv_pair(dim_slope_iv),
        }
        print(f"  Stirling({name}): max(gamma/alpha)={iv_pair(max_ratio_iv)[1]}, K0={iv_pair(K0_iv)[1]}, "
              f"wt2_gap={iv_pair(gap_wt2_iv)[0]}, large_b_gap={iv_pair(gap_large_b_iv)[0]}", flush=True)
    assert stirling_cert["q_dual"]["max_gamma_over_alpha_hi"] < 2.48032

    print("\n=== 3. Thm S26-C11-3: 5-Line Deterministic Linear-Rank I_d + U V^T Kill & Asymptotic TwinExpander ===", flush=True)
    linrank_cert = {}
    for name, q_iv, qq_iv, C0_iv, rho_iv in [
        ("q_dual", qd, qqd, C0_d, rho_d),
        ("q_5", q5, qq5, C0_5, rho_5),
    ]:
        c0_iv = C0_iv - mp.iv.mpf(1)
        vals = [mp.iv.mpf(7) * v - mp.iv.mpf(1) for v in qq_iv]
        r_q_iv = vals[0]
        # Certify max_{b != 0} (7(q*q)(b) - 1)
        gmax_iv = vals[1]
        for b in range(2, 7):
            if iv_hi(vals[b]) > iv_hi(gmax_iv):
                gmax_iv = vals[b]
        # Verify strict upper bound across all b != 0
        for b in range(1, 7):
            assert iv_hi(vals[b]) <= iv_hi(gmax_iv) + 1e-48
        dV_crit_iv = (r_q_iv - c0_iv) / (r_q_iv - gmax_iv)
        rho_slope_iv = mp.iv.log(mp.iv.mpf(1) / (rho_iv * rho_iv)) / mp.iv.log(mp.iv.mpf(7))

        # Certify concrete all-d -> inf deterministic benchmarks (rho, delta_U, delta_V)
        # Optimize (p, beta) on a clean rational grid for tightest certified F(M)^{1/d} UB
        benches = []
        bench_specs = [(0.10, 0.70, 0.70), (0.20, 0.75, 0.75)] if name == "q_dual" else [(0.10, 0.70, 0.70)]
        for rho_f, dU_f, dV_f in bench_specs:
            rho_p = mp.iv.mpf(str(rho_f))
            dU_p = mp.iv.mpf(str(dU_f))
            dV_p = mp.iv.mpf(str(dV_f))
            best_b = None
            for p_num in [1, 2, 3, 4, 5, 6, 8, 10]:
                p_p = mp.iv.mpf(p_num) / 100
                for b_num in [2, 5, 10, 15, 20, 30, 40]:
                    beta_p = mp.iv.mpf(b_num) / 100
                    c_beta = iv_C_beta(q_iv, beta_p) - mp.iv.mpf(1)
                    denom = mp.iv.mpf(1) + p_p * c_beta
                    num_id = mp.iv.mpf(1) + p_p * r_q_iv
                    t1 = (mp.iv.mpf(7) ** (-rho_p)) * num_id / denom
                    t2 = (num_id ** (mp.iv.mpf(1) - dV_p)) * ((mp.iv.mpf(1) + p_p * gmax_iv) ** dV_p) / denom
                    nz_fac = (mp.iv.mpf(1) - p_p) * (rho_iv * rho_iv) + p_p * (mp.iv.mpf(1) + r_q_iv)
                    t3 = (mp.iv.mpf(7) ** rho_p) * (num_id ** (mp.iv.mpf(1) - dU_p)) * (nz_fac ** dU_p) / denom
                    max_term_hi = max(iv_hi(t1), iv_hi(t2), iv_hi(t3))
                    if max_term_hi < 1.0:
                        F_root_iv = mp.iv.mpf([0, max_term_hi]) ** (beta_p / 2)
                        if best_b is None or iv_hi(F_root_iv) < best_b["F_root_d_asymp_ub"]:
                            best_b = {
                                "rho": rho_f, "delta_U": dU_f, "delta_V": dV_f,
                                "p": p_num / 100.0, "beta": b_num / 100.0,
                                "term1_iv": iv_pair(t1), "term2_iv": iv_pair(t2), "term3_iv": iv_pair(t3),
                                "max_term_hi": max_term_hi,
                                "F_root_d_asymp_ub": iv_hi(F_root_iv),
                            }
            assert best_b is not None, f"LinRank bench failed: {name} {rho_f}"
            benches.append(best_b)
            print(f"  Thm C11-3 ({name}, rho={rho_f}, dU={dU_f}, dV={dV_f}, p={best_b['p']:.2f}, beta={best_b['beta']:.2f}): "
                  f"maxT={best_b['max_term_hi']:.5f} => F(M)^(1/d) <= {best_b['F_root_d_asymp_ub']:.6f}^d!", flush=True)

        linrank_cert[name] = {
            "r_q_iv": iv_pair(r_q_iv),
            "gamma_max_iv": iv_pair(gmax_iv),
            "delta_V_crit_iv": iv_pair(dV_crit_iv),
            "rho_max_slope_iv": iv_pair(rho_slope_iv),
            "benchmarks": benches,
        }

    # Asymptotic TwinExpander_bSqrt_d left-half submatrix contraction (b_eff >= 3 on q_dual)
    # (1 + 6 * rho_d^6) / C_beta(q_dual)
    b3_beta = mp.iv.mpf(1) / 5
    C_b3 = iv_C_beta(qd, b3_beta)
    twin_base_iv = ((mp.iv.mpf(1) + 6 * (rho_d ** 6)) / C_b3) ** (b3_beta / 2)
    assert iv_hi(twin_base_iv) < 0.9924
    print(f"  Asymptotic TwinExpander (left-half b_eff>=3): <= {iv_hi(twin_base_iv):.6f}^{{s'}}", flush=True)

    print("\n=== 4. Thm S26-C11-4: 50-Digit iv(50) Certification of ALL 10/10 Primal forge11b Bosses ===", flush=True)
    with FORGE11B_PATH.open("r", encoding="utf-8") as fh:
        f11b = json.load(fh)
    boss_certs = []
    hq5_np = np.array([float(mp.mpf(v.a)) for v in hq5])
    hqd_np = np.array([float(mp.mpf(v.a)) for v in hqd])
    beta_grid_iv = [mp.iv.mpf(k) / 10 for k in range(1, 6)]  # 0.1, 0.2, 0.3, 0.4, 0.5

    for b in f11b["option11b_bosses"]:
        name = b["name"]
        d = int(b["d"])
        M = np.array(b["M"], dtype=np.int64) % 7
        assert M.shape == (d, d) and rank_mod7(M) == d
        Minv = mat_inv_mod7(M)
        # Strictly enforce exact 4-pair law!
        views = {
            ("M", "q_dual"): (M, qd, hqd, hqd_np),
            ("M^-1", "q_dual"): (Minv, qd, hqd, hqd_np),
            ("M^T", "q5"): (M.T % 7, q5, hq5, hq5_np),
            ("M^-T", "q5"): (Minv.T % 7, q5, hq5, hq5_np),
        }
        assert set(views.keys()) == VALID_PAIRS

        sp_target = 4 if d <= 16 else 5
        best_cert = None
        for pair, (A, q_iv, hq_iv, hq_np) in views.items():
            assert pair in VALID_PAIRS
            cols = select_best_submatrix_cols(A, sp_target, hq_np, rng, n_trials=80 if sp_target == 5 else 150)
            W = A[:, cols]
            c_res = exact_c9_3plus_submatrix_iv(W, q_iv, hq_iv, beta_grid_iv)
            c_res["view"] = pair[0]
            c_res["twin"] = pair[1]
            c_res["cols"] = cols
            if best_cert is None or c_res["root_d_hi"] < best_cert["root_d_hi"]:
                best_cert = c_res

        assert best_cert["ub_hi"] < 1.0 and best_cert["root_d_hi"] < 1.0
        entry = {
            "name": name,
            "d": d,
            "avg_deg_M": float(np.mean(np.count_nonzero(M, axis=0))),
            "avg_deg_Minv": float(np.mean(np.count_nonzero(Minv, axis=0))),
            "best_c9_3plus_iv50": best_cert,
        }
        if name == "HubHeavy_Sublin_d24":
            # Also certify exact Thm S26-C11-1 Zero-Penalty Hub-Dropping kill!
            hub_best = None
            for pair, (A, q_iv, hq_iv, _) in views.items():
                assert pair in VALID_PAIRS
                hb = certify_hub_dropping_on_matrix(A, q_iv, hq_iv, max_drop=6)
                if hb is not None:
                    hb["view"] = pair[0]
                    hb["twin"] = pair[1]
                    if hub_best is None or hb["root_d_hi"] < hub_best["root_d_hi"]:
                        hub_best = hb
            assert hub_best is not None and hub_best["m_disjoint"] >= 10 and hub_best["ub_hi"] < 1.0
            entry["hub_dropping_iv50"] = hub_best
            print(f"  {name:24s} (d={d:2d}): C9-3+ ({best_cert['view']},{best_cert['twin']},sp={best_cert['sp']}) -> "
                  f"{best_cert['root_d_hi']:.6f}^d | HubDrop ({hub_best['view']},{hub_best['twin']},drop={hub_best['n_hubs_dropped']},m={hub_best['m_disjoint']}) -> {hub_best['root_d_hi']:.6f}^d [KILLED]", flush=True)
        else:
            print(f"  {name:24s} (d={d:2d}): C9-3+ ({best_cert['view']},{best_cert['twin']},sp={best_cert['sp']},dmin={best_cert['d_min']:2d}) -> "
                  f"{best_cert['root_d_hi']:.6f}^d (ub={best_cert['ub_hi']:.6f}) [KILLED]", flush=True)
        boss_certs.append(entry)
    assert len(boss_certs) == 10

    print("\n=== 5. Thm S26-C11-5: Q-1/Q-2 {0,3}^{o(n)} Product-Factor Trap & Constructive P_5^n Ball Seal ===", flush=True)
    pi_iv = mp.iv.pi
    c1_iv = mp.iv.cos(2 * pi_iv / 7)
    c2_iv = mp.iv.cos(4 * pi_iv / 7)
    c3_iv = mp.iv.cos(6 * pi_iv / 7)
    a_star_iv = -mp.iv.mpf(1) / (2 * c3_iv)
    A2_iv = -mp.iv.mpf(1) / (2 * c2_iv)
    sig3_iv = -mp.iv.mpf(1) / (2 * c1_iv)
    theta_iv = mp.iv.mpf(7) * mp.iv.cos(pi_iv / 7) / (mp.iv.mpf(1) + mp.iv.cos(pi_iv / 7))

    # Exact 50-digit iv(50) evaluation of C_1 = {0, 3}
    ind03 = [mp.iv.mpf(1 if x in (0, 3) else 0) for x in range(7)]
    mu_A2_iv = [mp.iv.mpf(1), A2_iv, mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), A2_iv]
    Z_A2 = mp.iv.mpf(1) + 2 * A2_iv
    mu_A2_iv = [v / Z_A2 for v in mu_A2_iv]
    mu_A2_g2_iv = [mp.iv.mpf(1), mp.iv.mpf(0), A2_iv, mp.iv.mpf(0), mp.iv.mpf(0), A2_iv, mp.iv.mpf(0)]
    mu_A2_g2_iv = [v / Z_A2 for v in mu_A2_g2_iv]
    u2_iv = [mp.iv.mpf(1), mp.iv.mpf(0), a_star_iv, mp.iv.mpf(0), mp.iv.mpf(0), a_star_iv, mp.iv.mpf(0)]
    u2_iv = [v / (mp.iv.mpf(1) + 2 * a_star_iv) for v in u2_iv]
    k_Y3_iv = [mp.iv.mpf(1), sig3_iv, mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), sig3_iv]
    w1_iv = [mp.iv.mpf(1), a_star_iv, mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), a_star_iv]
    w2_iv = [mp.iv.mpf(1), mp.iv.mpf(0), a_star_iv, mp.iv.mpf(0), mp.iv.mpf(0), a_star_iv, mp.iv.mpf(0)]

    def conv7_iv(f, g):
        return [sum(f[x] * g[(y - x) % 7] for x in range(7)) for y in range(7)]

    Y2_03 = [v * (mp.iv.mpf(7) / 2) for v in conv7_iv(ind03, mu_A2_iv)]
    Y2g2_03 = [v * (mp.iv.mpf(7) / 2) for v in conv7_iv(ind03, mu_A2_g2_iv)]
    U2_03 = [v * (mp.iv.mpf(7) / 2) for v in conv7_iv(ind03, u2_iv)]
    Y3_03 = conv7_iv(ind03, k_Y3_iv)
    Lw1_03 = conv7_iv(ind03, w1_iv)
    Lw2_03 = conv7_iv(ind03, w2_iv)
    # Exact L_{w_t} === 1 on {0, 3} for ALL t in [0, 1]
    assert iv_hi(abs(Lw1_03[0] - 1)) < 1e-48 and iv_hi(abs(Lw2_03[0] - 1)) < 1e-48
    assert iv_hi(abs(Lw1_03[3] - 1)) < 1e-48 and iv_hi(abs(Lw2_03[3] - 1)) < 1e-48
    assert iv_hi(abs(Y3_03[0] - 1)) < 1e-48 and iv_hi(abs(Y3_03[3] - 1)) < 1e-48

    Y2_on_C_03 = Y2_03[0]
    max_Y2_03 = Y2_03[1]
    for y in range(7):
        assert iv_hi(Y2_03[y]) <= iv_hi(max_Y2_03) + 1e-48
    E_Y3sq_03 = sum(v * v for v in Y3_03) / 7
    E_Y2Y3sq_03 = sum(Y2_03[y] * Y3_03[y] * Y3_03[y] for y in range(7)) / 7
    ratio_Y2Y3sq_03 = E_Y2Y3sq_03 / E_Y3sq_03
    E_U2Y2sq_03 = sum(U2_03[y] * Y2_03[y] * Y2_03[y] for y in range(7)) / 7
    E_Y2_Y2g2_Y3_03 = sum(Y2_03[y] * Y2g2_03[y] * Y3_03[y] for y in range(7)) / 7

    assert iv_hi(Y2_on_C_03) < 0.637064
    assert iv_lo(ratio_Y2Y3sq_03) > 1.083990
    assert iv_hi(E_U2Y2sq_03) < 0.731317
    assert iv_hi(E_Y2_Y2g2_Y3_03) < -0.353542
    print(f"  C_1={{0,3}} iv(50): Y2(0)={iv_pair(Y2_on_C_03)[1]} < 1, E[Y2*Y3^2]/E[Y3^2]={iv_pair(ratio_Y2Y3sq_03)[0]} > 1, "
          f"E[U2*Y2^2]={iv_pair(E_U2Y2sq_03)[1]} < 1, E[Y2*Y2g2*Y3]={iv_pair(E_Y2_Y2g2_Y3_03)[1]} < 0", flush=True)

    # Constructive P_5^{\boxtimes n} single-ball independent set A' \subset {-1,+1}^{I_1} x {-2,0,+2}^{I_2}
    # At exact rational type (p0, p1, p2) = (39/200, 53/200, 108/200) = (0.195, 0.265, 0.540)
    # and uniform (1/5, 2/5, 2/5):
    def iv_h2(x):
        return -x * mp.iv.log(x) - (mp.iv.mpf(1) - x) * mp.iv.log(mp.iv.mpf(1) - x)

    p5_witnesses = {}
    b5_avg_iv = mp.iv.mpf(5) * theta_iv / 7
    b5_min_iv = (theta_iv * theta_iv) / 7
    for wname, (p0_r, p1_r, p2_r) in [
        ("optimal_witness_0195_0265_0540", (mp.iv.mpf(39)/200, mp.iv.mpf(53)/200, mp.iv.mpf(108)/200)),
        ("uniform_type_020_040_040", (mp.iv.mpf(1)/5, mp.iv.mpf(2)/5, mp.iv.mpf(2)/5)),
    ]:
        w_tot = p1_r + p2_r
        # Exact constructive size rate: |A|^{1/n} = exp((p1+p2) ln 2 + (1-p1) h2(p2/(1-p1)))
        rate_ind = mp.iv.exp(w_tot * mp.iv.log(mp.iv.mpf(2)) + (mp.iv.mpf(1) - p1_r) * iv_h2(p2_r / (mp.iv.mpf(1) - p1_r)))
        # Exact ALL-t L_{w_t}(0) <= 1 capacity rate: exp(-w ln(a_*) + w h2(p1/w))
        rate_Lwt = mp.iv.exp(-w_tot * mp.iv.log(a_star_iv) + w_tot * iv_h2(p1_r / w_tot))
        achievable_lo = min(iv_lo(rate_ind), iv_lo(rate_Lwt))
        assert achievable_lo > iv_hi(b5_avg_iv)
        p5_witnesses[wname] = {
            "p0": float(mp.mpf(p0_r.a)), "p1": float(mp.mpf(p1_r.a)), "p2": float(mp.mpf(p2_r.a)),
            "constructive_ind_base_iv": iv_pair(rate_ind),
            "all_t_Lwt_base_iv": iv_pair(rate_Lwt),
            "certified_achievable_lo": achievable_lo,
            "margin_above_b5_avg_lo": achievable_lo - iv_hi(b5_avg_iv),
        }
        print(f"  P_5^n constructive {wname}: min(ind, all-t Lwt) >= {achievable_lo:.6f}^n > b5_avg={iv_hi(b5_avg_iv):.6f}^n", flush=True)

    out = {
        "ALL_CERTIFIED": True,
        "valid_pairs_enforced": sorted([list(p) for p in VALID_PAIRS]),
        "thm_C11_1_hub_dropping_and_nullity": {
            "M3_regression": {
                "F_M3_iv": iv_pair(F_M3_iv),
                "F_M3T_iv": iv_pair(F_M3T_iv),
                "gap_iv": iv_pair(gap_M3_iv),
            },
            "nullity_4view_checks": nullity_checks,
            "nullity_4view_violations": nullity_viol,
            "wt2_rho_H2": rho_H2_cert,
        },
        "thm_C11_2_macwilliams_mcdiarmid_stirling": {
            "macwilliams_iv50_checks": mw_checks,
            "macwilliams_iv50_max_err": mw_max_iv_err,
            "stirling_and_mcdiarmid": stirling_cert,
        },
        "thm_C11_3_deterministic_linrank_and_twinexpander": {
            "linear_rank_Id_plus_UVT": linrank_cert,
            "twin_expander_left_half_beff3_iv": iv_pair(twin_base_iv),
            "twin_expander_left_half_beff3_hi": iv_hi(twin_base_iv),
        },
        "thm_C11_4_forge11b_boss_kills": {
            "n_bosses": len(boss_certs),
            "n_killed": sum(1 for x in boss_certs if x["best_c9_3plus_iv50"]["ub_hi"] < 1.0),
            "cumulative_corner_A1_kills": 61 + len(boss_certs),
            "bosses": boss_certs,
        },
        "thm_C11_5_q1q2_product_gate_and_p5_seal": {
            "C1_03_exact_iv50": {
                "max_Lw1_on_C_iv": iv_pair(Lw1_03[0]),
                "max_Lw2_on_C_iv": iv_pair(Lw2_03[0]),
                "max_Y2_iv": iv_pair(max_Y2_03),
                "Y2_on_C_iv": iv_pair(Y2_on_C_03),
                "Y3_on_C_iv": iv_pair(Y3_03[0]),
                "E_Y2Y3sq_over_E_Y3sq_iv": iv_pair(ratio_Y2Y3sq_03),
                "E_U2Y2sq_iv": iv_pair(E_U2Y2sq_03),
                "E_Y2_Y2g2_Y3_iv": iv_pair(E_Y2_Y2g2_Y3_03),
            },
            "P5_single_ball_constructive_seal": {
                "b5_avg_iv": iv_pair(b5_avg_iv),
                "b5_min_gen21_iv": iv_pair(b5_min_iv),
                "witnesses": p5_witnesses,
            },
        },
        "elapsed_sec": time.time() - t0,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nALL_CERTIFIED = True | Saved -> {OUT_PATH} ({out['elapsed_sec']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
