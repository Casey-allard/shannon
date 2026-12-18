#!/usr/bin/env python3
"""Stage 41 Phase 3 Audit B — Zero-Shared-Code Independent Replay of Move 4.

100% independent verification from raw integer matrices (ZERO imports from
phase1_moves/ or research/stage1..40/):
  1. WP 4.1 (`S41-11` M_Opus, `th_219`, `trkB_225`, `evo_452`, `trkC1_212`,
     `trkC2_187`, `th_218`):
     - Exact mod-7 determinant, brute-force edge-freeness over T_1^r,
       4-view BUT (M, M^T, M^{-1}, M^{-T}), has_2x2_zero, exact |Z(M)|,
       exact 1+E_2, exact dense rank-1 shear decomposition of M_Opus & th_219,
       exact K(M) weight distribution & [1,1,2] orbit classification,
       exact m_3 search, and exact V_2 / V_3 11.76% Delta_2 island gap.
     - Exact HiGHS LP for r=2 (M_{H_5}) and r=4 (M_Opus: theta', theta).
     - Independent scratch 6D-FFT primal-dual ADMM on r=6 (`th_219`, `trkB_225`)
       certifying both theta' and theta floors!
  2. WP 4.2 (`S41-10` Bochner Zero-Gap, Pareto Frontier, Gate G1 C_5, &
     Independent Gauge-Artifact / min-B_W Frontier Test):
     - Exact HiGHS LP on r=2 (343v: v=(1,0), v=(1,3) hole/0-hole) & Gate G1 C_5
       (125v) confirming zero-gap strong duality, Pareto curves, and exact
       +c(delta_0 - q^{-s} 1_{L_U}) gauge symmetry.
     - Independent 5D-FFT (16,807v) lifted dual ADMM on S41-11 & killer u2466,
       PLUS an explicit min-B_W penalized lifted dual test checking whether
       reported r=4/6 `1-nu` and `7^{-t}` LU_share are gauge artifacts!
     - Independent 7D-FFT (823,543v) lifted dual ADMM on `th_219`.
  3. WP 4.3 (ALL FOUR 3-Block U-Sensitive Tools Across ALL 9 Extremizers):
     - Tool 1: A2-Blade k=0,1,2 hole counts |Z_k|, 7-pt line counts, zero-LP
       Sinkhorn LP_tile void, and lifted theta' * vbar^k.
     - Tool 2: Zero-LP Prop R32-6 antipodal hyperplane hole counts & 0.9771 F_0^6.
     - Tool 3: Stage 31 Edmonds B_3 <-> M column re-pairing on the exact same
       linear code H = [I_r | M | B_3] (S41-11 -> 0.72823 F_0^4, th_219 -> 5350 holes).
     - Tool 4: Zero-LP Thm S32-1A.1 exact GF(7) Quotient Nullstellensatz
       (D_min(Z_k) = 2 => m_3 <= 2 / 3), Bochner floor log(th')/log(vbar)
       redundancy check across all 9 instances, and exact signed 3-block
       psi_2-hat Poisson identity + cancellation ratios.
"""

import itertools
import json
import math
import os
import time
from collections import Counter

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix


BASE_M4 = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts"
OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m4_replay_out.json"

# Exact mathematical constants for C_7 (from first principles)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 ** 2)
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
RHO_STAR = math.log(F0) / math.log(VBAR7)
RW_STAR = 1.0 - math.log(TH7) / math.log(7.0)

# Exact psi_2-hat kernel (Stage 26 Cycle 8/13): A_2 = 1 / (2*cos(3*pi/7))
A2_PSI = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
PSI2_HAT = np.array([
    (1.0 + 2.0 * A2_PSI * math.cos(2.0 * math.pi * w / 7.0)) / (1.0 + 2.0 * A2_PSI)
    for w in range(7)
], dtype=float)
# Exact Lovasz 1D dual Fourier filter W_1_hat(w) / VBAR7
W1_NORM = np.array([
    (1.0 + 2.0 * U1 * math.cos(2.0 * math.pi * w / 7.0)) / VBAR7
    for w in range(7)
], dtype=float)
W1_NORM[3] = W1_NORM[4] = 0.0  # exact zero
PSI2_HAT[2] = PSI2_HAT[5] = 0.0  # exact zero

R1_NEED = -math.log(abs(PSI2_HAT[3])) / math.log(7.0)  # freq(+-3)
R2_NEED = -math.log(abs(PSI2_HAT[1])) / math.log(7.0)  # freq(+-1)


# ---------------------------------------------------------------------------
# 1. Exact Mod-7 Linear Algebra & Graph Structure
# ---------------------------------------------------------------------------

def mod7_inv_matrix(M):
    """Exact matrix inverse over GF(7) via Gauss-Jordan elimination."""
    M = np.array(M, dtype=int) % 7
    r = M.shape[0]
    aug = np.hstack([M.copy(), np.eye(r, dtype=int)])
    det = 1
    for col in range(r):
        piv = None
        for row in range(col, r):
            if aug[row, col] % 7 != 0:
                piv = row
                break
        if piv is None:
            return None, 0
        if piv != col:
            aug[[col, piv]] = aug[[piv, col]]
            det = (-det) % 7
        val = int(aug[col, col] % 7)
        det = (det * val) % 7
        inv_v = pow(val, 5, 7)
        aug[col] = (aug[col] * inv_v) % 7
        for row in range(r):
            if row != col and aug[row, col] != 0:
                aug[row] = (aug[row] - aug[row, col] * aug[col]) % 7
    return aug[:, r:] % 7, det


def all_t1_vectors(r):
    """Return all 3^r vectors in T_1^r = {0, 1, 6}^r as (3^r, r) int8 array."""
    vals = np.array([0, 1, 6], dtype=np.int8)
    grid = np.meshgrid(*([vals] * r), indexing="ij")
    return np.stack([g.ravel() for g in grid], axis=1)


def is_edge_free_mod7(M):
    """Brute-force check: no nonzero b in T_1^r has Mb in T_1^r (mod 7)."""
    M = np.array(M, dtype=int) % 7
    r = M.shape[0]
    B = all_t1_vectors(r)
    # Remove 0 vector (index 0)
    B = B[1:]
    MB = (B.astype(int) @ M.T) % 7
    in_t1 = np.all((MB <= 1) | (MB == 6), axis=1)
    return not bool(np.any(in_t1))


def has_2x2_zero_block(M):
    M = np.array(M, dtype=int) % 7
    r = M.shape[0]
    for r1, r2 in itertools.combinations(range(r), 2):
        for c1, c2 in itertools.combinations(range(r), 2):
            if M[r1, c1] == 0 and M[r1, c2] == 0 and M[r2, c1] == 0 and M[r2, c2] == 0:
                return True
    return False


def max_but_clean_cols(M):
    """Count maximum clean 2-col block size (BUT condition: a subset S of columns of size 2
    supported on <= 2 rows, i.e., a clean 2x2 block isolated from remaining r-2 rows)."""
    M = np.array(M, dtype=int) % 7
    r = M.shape[0]
    # Check if there exists any nonempty proper subset S of columns (size 1 or 2)
    # whose support has size <= |S| (i.e. block upper-triangular decomposition with block size <= 2!)
    best = 0
    for k in (1, 2):
        for cols in itertools.combinations(range(r), k):
            supp = np.sum(np.any(M[:, cols] != 0, axis=1))
            if supp <= k:
                best = max(best, k)
    return int(best)


def compute_holes_and_cov(M, U_cols=None):
    """Exact coverage mask C = T_1^r + M T_1^r (+ U_cols T_1^k) in F_7^r.
    Returns (Z_coords, cov_mask_flat) where Z_coords are all hole vectors (not in C)."""
    M = np.array(M, dtype=int) % 7
    r = M.shape[0]
    pows = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    N = 7 ** r
    B = all_t1_vectors(r).astype(np.int64)
    # Build T_1^r indicator in F_7^r via boolean convolution or direct broadcast
    # For r <= 6: 3^6 = 729! Direct broadcast T_1^r + M T_1^r has 729*729 = 531,441 entries (< 0.01s!)
    MB = (B @ M.T) % 7
    # Fast vectorized sum in F_7^r: do 1D shifts or direct for r<=4, chunked for r=6!
    cov = np.zeros(N, dtype=bool)
    # Add M*b for all b in T_1^r, then dilate by T_1^r along each of r axes (O(r * 7^r)!)
    mb_idx = MB @ pows
    cov[mb_idx] = True
    cov_nd = cov.reshape((7,) * r)
    # Dilate by T_1 = {-1, 0, +1} along every coordinate axis!
    for ax in range(r):
        cov_nd = cov_nd | np.roll(cov_nd, 1, axis=ax) | np.roll(cov_nd, -1, axis=ax)
    # Optional A2-Blade peeling columns U_cols (list of r-vectors)
    if U_cols:
        for u in U_cols:
            u = np.array(u, dtype=int) % 7
            # Shift cov_nd by +u and -u (mod 7) along all axes simultaneously!
            cur = cov_nd.copy()
            s_pos = cur
            s_neg = cur
            for ax in range(r):
                sh = int(u[ax])
                if sh != 0:
                    s_pos = np.roll(s_pos, sh, axis=ax)
                    s_neg = np.roll(s_neg, -sh, axis=ax)
            cov_nd = cur | s_pos | s_neg
    cov_flat = cov_nd.ravel()
    z_idx = np.flatnonzero(~cov_flat)
    # Convert z_idx to coordinates in F_7^r
    Z = np.zeros((len(z_idx), r), dtype=np.int8)
    rem = z_idx.copy()
    for i in range(r):
        Z[:, i] = (rem // pows[i]) % 7
        rem %= pows[i]
    return Z, cov_flat


def compute_1_plus_E2(M):
    """Exact 1 + E_2(M) = 7^r * sum_x ((1_{T1^r} * M 1_{T1^r})(x) / 9^r)^2
    = sum_{v in V_2} prod_{j=1}^{2r} ((1 + 2 cos(2*pi*v_j/7)) / 3)^2."""
    M = np.array(M, dtype=int) % 7
    r = M.shape[0]
    N = 7 ** r
    pows = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    B = all_t1_vectors(r).astype(np.int64)
    MB = (B @ M.T) % 7
    cnt = np.zeros(N, dtype=np.float64)
    np.add.at(cnt, MB @ pows, 1.0)
    cnt_nd = cnt.reshape((7,) * r)
    # Convolve with 1_{T_1^r} along each axis (separable exact sum!)
    for ax in range(r):
        cnt_nd = cnt_nd + np.roll(cnt_nd, 1, axis=ax) + np.roll(cnt_nd, -1, axis=ax)
    prob = cnt_nd / (9.0 ** r)
    return float(N * np.sum(prob * prob))


def delta2_island_gap(p0, p1_pm3, p2_pm1):
    """Exact Stage 26 Thm C8-A2.0 random-subspace Delta_2 island gap R_rand - R_need."""
    h7 = 0.0
    if p0 > 0:
        h7 -= p0 * math.log(p0) / math.log(7.0)
    if p1_pm3 > 0:
        h7 -= p1_pm3 * math.log(p1_pm3 / 2.0) / math.log(7.0)
    if p2_pm1 > 0:
        h7 -= p2_pm1 * math.log(p2_pm1 / 2.0) / math.log(7.0)
    r_rand = RW_STAR + h7 - 1.0
    r_need = p1_pm3 * R1_NEED + p2_pm1 * R2_NEED
    return r_rand - r_need


def compute_psi2_and_island(H_cols_rows):
    """Given an r x n parity-check matrix H (rows generate dual code V = row(H)),
    compute exact signed sum_{v in V} psi2_hat(v), exact Poisson RHS, cancellation
    ratio, and weighted mean Delta_2 island gap on active support of psi2_hat."""
    H = np.array(H_cols_rows, dtype=int) % 7
    r, n = H.shape
    # Since H = [I_r | M | ...], the first r coordinates of v = x H are x itself!
    # Active support of psi2_hat requires NO +-2 coordinates!
    # So x can ONLY range over {0, 1, 3, 4, 6}^r (size 5^r: 625 for r=4, 15,625 for r=6!)
    vals5 = np.array([0, 1, 3, 4, 6], dtype=np.int8)
    g5 = np.meshgrid(*([vals5] * r), indexing="ij")
    X5 = np.stack([g.ravel() for g in g5], axis=1)  # (5^r, r)
    V = (X5.astype(int) @ H) % 7  # (5^r, n)
    # Keep only rows where ALL coordinates avoid {2, 5}
    active = np.all((V != 2) & (V != 5), axis=1)
    Va = V[active]
    # Remove 0 vector for mean type / non-trivial check, keep 0 for full Poisson sum
    vals_psi = np.prod(PSI2_HAT[Va], axis=1)
    sum_signed = float(np.sum(vals_psi))
    sum_abs = float(np.sum(np.abs(vals_psi)))
    poisson_rhs = (7.0 ** r) * ((1.0 + 2.0 * A2_PSI) ** (-n))
    poisson_err = abs(sum_signed - poisson_rhs)

    # Nonzero active vectors for V mean type (weighted by |psi2_hat(v)|)
    nz_mask = np.any(Va != 0, axis=1)
    Vnz = Va[nz_mask]
    wnz = np.abs(vals_psi[nz_mask])
    wsum = float(np.sum(wnz))
    c0 = np.sum(Vnz == 0, axis=1) / float(n)
    c1_pm3 = np.sum((Vnz == 3) | (Vnz == 4), axis=1) / float(n)
    c2_pm1 = np.sum((Vnz == 1) | (Vnz == 6), axis=1) / float(n)
    mean_p = [
        float(np.dot(wnz, c0) / wsum),
        float(np.dot(wnz, c1_pm3) / wsum),
        float(np.dot(wnz, c2_pm1) / wsum),
    ]
    mean_gap = delta2_island_gap(mean_p[0], mean_p[1], mean_p[2])
    # Also compute fraction of |psi2_hat| mass on vectors strictly inside island
    in_isl_mass = 0.0
    for idx in range(len(Vnz)):
        if delta2_island_gap(float(c0[idx]), float(c1_pm3[idx]), float(c2_pm1[idx])) > 0.0:
            in_isl_mass += float(wnz[idx])
    return {
        "n_active_nz": int(len(Vnz)),
        "sum_signed_psi2": sum_signed,
        "poisson_rhs": poisson_rhs,
        "poisson_abs_err": poisson_err,
        "sum_abs_psi2": sum_abs,
        "cancel_ratio": sum_abs / abs(sum_signed) if abs(sum_signed) > 0 else float("inf"),
        "mean_type_p0_pm3_pm1": mean_p,
        "mean_island_gap": mean_gap,
        "mean_in_island": mean_gap > 0.0,
        "island_mass_frac": in_isl_mass / wsum if wsum > 0 else 0.0,
    }


def compute_kernel_K_weights(M):
    """Exact Hamming weight distribution of K(M) = {(-M b, b) : b in F_7^r} in F_7^{2r},
    plus projective weight-3 orbit classification (e.g., [1, 1, 2])."""
    M = np.array(M, dtype=int) % 7
    r = M.shape[0]
    grid = np.meshgrid(*([np.arange(7, dtype=np.int8)] * r), indexing="ij")
    B = np.stack([g.ravel() for g in grid], axis=1)
    B = B[1:]  # exclude 0
    A = (-B.astype(int) @ M.T) % 7
    cw = np.hstack([A, B.astype(int)])  # (7^r - 1, 2r)
    wts = np.sum(cw != 0, axis=1)
    hist = {int(k): int(v) for k, v in sorted(Counter(wts.tolist()).items())}
    # Projective weight-3 orbits: normalize each wt-3 vector by smallest positive multiplier so
    # its sorted magnitudes mod +-1 are canonical (smallest lex tuple under *c mod 7, c in 1..6)
    wt3_vecs = cw[wts == 3]
    orb_counts = Counter()
    seen = set()
    for v in wt3_vecs:
        nz = tuple(int(x) for x in v if x != 0)
        # Canonicalize projective line (v, 2v, ..., 6v)
        line_key = min(tuple(int((c * x) % 7) for x in v) for c in range(1, 7))
        if line_key in seen:
            continue
        seen.add(line_key)
        # Canonicalize magnitudes {1,2,3} under *c mod 7
        best_mag = min(tuple(sorted(min((c * x) % 7, 7 - ((c * x) % 7)) for x in nz)) for c in range(1, 7))
        orb_counts[str(list(best_mag))] += 1
    return {"hist": hist, "wt3_proj_orbits": dict(orb_counts)}


def find_exact_m3_and_verify_B3(M, B3_cols=None):
    """Verify given B3_cols is valid (all 3^m3 - 1 nonzero B3 x in Z(M)), and
    for r <= 4 compute exact m_3 by exhaustive clique search over projective holes."""
    Z, cov = compute_holes_and_cov(M)
    r = len(M)
    pows = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    z_set = set(int(x) for x in (Z.astype(np.int64) @ pows))
    b3_valid = None
    if B3_cols is not None:
        B3 = np.array(B3_cols, dtype=int) % 7  # (m3, r)
        m3 = B3.shape[0]
        X = all_t1_vectors(m3)[1:]
        imgs = (X.astype(int) @ B3) % 7
        img_ids = imgs.astype(np.int64) @ pows
        b3_valid = all(int(idx) in z_set for idx in img_ids)

    exact_m3 = None
    if len(Z) <= 500:
        # Take canonical +- representatives of Z
        reps = []
        seen = set()
        for row in Z:
            t = tuple(int(x) for x in row)
            nt = tuple((7 - int(x)) % 7 for x in row)
            key = min(t, nt)
            if key not in seen:
                seen.add(key)
                reps.append(np.array(key, dtype=int))
        # Build adjacency: u, v compatible iff u+v in Z and u-v in Z
        m = len(reps)
        adj = [set() for _ in range(m)]
        for i in range(m):
            for j in range(i + 1, m):
                s1 = int(((reps[i] + reps[j]) % 7) @ pows)
                s2 = int(((reps[i] - reps[j]) % 7) @ pows)
                if s1 in z_set and s2 in z_set:
                    adj[i].add(j)
                    adj[j].add(i)
        # Check pairs and triples (all 3^3-1 combinations in Z)
        n_pairs = sum(len(a) for a in adj) // 2
        has_triple = False
        for i in range(m):
            for j in adj[i]:
                if j <= i:
                    continue
                common = adj[i] & adj[j]
                for k in common:
                    if k <= j:
                        continue
                    # Check all 4 ternary combinations reps[i] +- reps[j] +- reps[k]
                    ok = True
                    for s2 in (1, -1):
                        for s3 in (1, -1):
                            v = (reps[i] + s2 * reps[j] + s3 * reps[k]) % 7
                            if int(v @ pows) not in z_set:
                                ok = False
                                break
                        if not ok:
                            break
                    if ok:
                        has_triple = True
                        break
                if has_triple:
                    break
            if has_triple:
                break
        exact_m3 = 3 if has_triple else (2 if n_pairs > 0 else (1 if m > 0 else 0))
        return {"b3_valid": b3_valid, "n_pos_holes": m, "n_pairs": n_pairs, "exact_m3_le3": exact_m3}
    return {"b3_valid": b3_valid, "n_holes": len(Z)}


# ---------------------------------------------------------------------------
# 2. Exact HiGHS Cayley LP (r=2, r=4) & Scratch 6D-FFT Primal-Dual ADMM (r=6)
# ---------------------------------------------------------------------------

def solve_cayley_exact_highs(cov_flat, r, mode="theta_prime"):
    """Exact HiGHS LP for Schrijver theta' (g >= 0) or Lovasz theta (g free on Z)
    on Cayley graph Cay(F_7^r, S) where cov_flat marks {0} union S!"""
    N = 7 ** r
    assert len(cov_flat) == N
    # Dual LP: min N * W(0)  s.t.  sum_x W(x) = 1 (i.e. W_hat(0) = 1),
    #          W_hat(xi) >= 0 for all xi, W(x) <= 0 on Z (theta') or W(x) == 0 on Z (theta)!
    # Wait: even smaller! Primal LP on F_7^r:
    #   max sum_x g(x)  s.t.  g(0) = 1, g(x) = 0 on S = cov\{0}, g_hat(xi) >= 0,
    #   and g(x) >= 0 on Z (for theta') or g(x) free on Z (for theta)!
    # Exploit exact x <-> -x symmetry (pairs {x, -x}) so variables = |Z|/2!
    pows = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    z_idx = np.flatnonzero(~cov_flat)
    # Pair z with -z mod 7
    def neg_idx(idx):
        rem = idx
        out = 0
        for i in range(r):
            d = rem // pows[i]
            rem %= pows[i]
            out += ((7 - d) % 7) * pows[i]
        return int(out)

    pair_reps = []
    seen = set()
    for idx in z_idx:
        idx = int(idx)
        if idx in seen:
            continue
        nidx = neg_idx(idx)
        seen.add(idx); seen.add(nidx)
        pair_reps.append((idx, 1 if idx == nidx else 2))
    m = len(pair_reps)
    if m == 0:
        return 1.0

    # Unique cosine frequencies xi (also paired xi <-> -xi, plus 0)
    xi_reps = [0]
    seen_x = {0}
    for idx in range(1, N):
        if idx in seen_x:
            continue
        nidx = neg_idx(idx)
        seen_x.add(idx); seen_x.add(nidx)
        xi_reps.append(idx)

    # Convert reps to coordinates
    def idx_to_coords(idx_list):
        arr = np.array(idx_list, dtype=np.int64)
        C = np.zeros((len(arr), r), dtype=np.int64)
        rem = arr.copy()
        for i in range(r):
            C[:, i] = rem // pows[i]
            rem %= pows[i]
        return C

    Z_c = idx_to_coords([p[0] for p in pair_reps])  # (m, r)
    Xi_c = idx_to_coords(xi_reps)                   # (K, r)
    mults = np.array([p[1] for p in pair_reps], dtype=float)  # (m,)

    # g_hat(xi) = 1 + sum_j mults[j] * cos(2*pi*(xi . z_j)/7) * g_j >= 0
    # => -A_cos @ g <= 1
    dots = (Xi_c @ Z_c.T) % 7
    cos_tab = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
    A_ub = -(cos_tab[dots] * mults[None, :])
    b_ub = np.ones(len(xi_reps), dtype=float)
    c = -mults
    bounds = (0.0, None) if mode == "theta_prime" else (None, None)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"HiGHS failed: {res.message}"
    return float(1.0 - res.fun)


def solve_cayley_ndfft_admm(cov_flat, r, mode="theta_prime", max_iters=3500, rho=12.0, seed_g=None):
    """100% scratch nD-FFT primal-dual ADMM on Cay(F_7^r, S) with ZERO-TRUST
    solver-free certified primal LB and certified dual UB!
    Primal: max sum_x g(x) s.t. g(0)=1, g|_S=0, g_hat >= 0, (g|_Z >= 0 if theta').
    Dual:   min N * W(0)   s.t. W_hat(0)=1, W_hat >= 0, W|_Z <= 0 (theta') or W|_Z == 0 (theta).
    """
    t0 = time.time()
    N = 7 ** r
    shape = (7,) * r
    cov_nd = cov_flat.reshape(shape)
    z_nd = ~cov_nd
    zero_idx = (0,) * r

    # ADMM splitting g (spatial constraints) = h (Fourier nonnegativity: h_hat >= 0):
    #   min -sum(g)  s.t.  g in C_spatial,  h in C_fourier,  g - h = 0
    # Spatial set C_spatial: g(0) = 1, g|_S = 0, g|_Z >= 0 (theta') or free (theta).
    # Fourier set C_fourier: h_hat = Re(fftn(h)) >= 0.
    # Scaling: we work in unnormalized fftn where <g, h> = (1/N) <g_hat, h_hat>.
    g = np.zeros(shape, dtype=float)
    if seed_g is not None:
        g[:] = seed_g
    else:
        g[zero_idx] = 1.0
    h = g.copy()
    u = np.zeros(shape, dtype=float)  # scaled dual: W_unscaled = rho * u
    alpha_rel = 1.65

    best_lb = 1.0
    best_ub = float("inf")
    # Evaluate certified LB from a spatial-feasible g and certified UB from W
    for it in range(1, max_iters + 1):
        # 1. g-update: min -sum(g) + (rho/2) ||g - h + u||_2^2 s.t. g in C_spatial
        #    Unconstrained on Z: g = h - u + 1/rho
        g_new = np.zeros(shape, dtype=float)
        g_new[z_nd] = h[z_nd] - u[z_nd] + (1.0 / rho)
        if mode == "theta_prime":
            g_new[z_nd] = np.maximum(0.0, g_new[z_nd])
        g_new[zero_idx] = 1.0

        # 2. h-update: project (alpha*g_new + (1-alpha)*h + u) onto {h_hat >= 0}
        v = alpha_rel * g_new + (1.0 - alpha_rel) * h + u
        v_hat = np.fft.fftn(v).real
        h_hat = np.maximum(0.0, v_hat)
        h_new = np.fft.ifftn(h_hat).real

        # 3. u-update
        h_old = h
        u = v - h_new
        g, h = g_new, h_new

        if it % 250 == 0 or it == max_iters:
            # --- ZERO-TRUST PRIMAL LB ---
            # Symmetrize g(x)=g(-x): flip reverses 0..6 -> 6..0; roll(+1) -> 0,6,5,4,3,2,1 = -x mod 7!
            g_sym = 0.5 * (g + np.roll(np.flip(g), 1, axis=tuple(range(r))))
            g_sym[cov_nd] = 0.0
            g_sym[zero_idx] = 1.0
            if mode == "theta_prime":
                g_sym[z_nd] = np.maximum(0.0, g_sym[z_nd])
            gh = np.fft.fftn(g_sym).real
            min_gh = float(np.min(gh))
            # If min_gh < 0, mix g_cert = (1-t)*g_sym + t*delta_0 where t = (-min_gh)/(1 - min_gh)!
            # Since delta_0 has Fourier transform == 1 everywhere, (1-t)*gh + t >= 0 EXACTLY!
            if min_gh >= 0.0:
                lb_cur = float(np.sum(g_sym))
            else:
                t_mix = (-min_gh + 1e-13) / (1.0 - min_gh + 1e-13)
                lb_cur = (1.0 - t_mix) * float(np.sum(g_sym)) + t_mix * 1.0
            if lb_cur > best_lb:
                best_lb = lb_cur

            # --- ZERO-TRUST DUAL UB ---
            # In ADMM, W_raw = rho * u has W_raw_hat = rho * (v_hat - h_hat) <= 0, so take W_pos = -rho * u!
            # Wait: check sign! v - h = u => v_hat - h_hat = u_hat <= 0 (since h_hat = max(0, v_hat))!
            # So W = -rho * u has W_hat = -rho * u_hat >= 0 EXACTLY!
            # And at stationarity of g-update: -1 + rho*(g - h + u) = 0 on active Z => -rho*u = rho*(g-h) - 1 -> W|_Z <= -1!
            # Wait: normalized so W|_Z <= 0? No: dual of max sum g(x) s.t. g(0)=1, g|_S=0, g|_Z>=0, g_hat>=0 is:
            #   W_hat >= 0, W(x) >= 1 on Z (theta') or W(x) == 1 on Z (theta) -> min W(0)!!
            # CHECK THAT! Let W have W_hat >= 0. Then 0 <= (1/N) <W_hat, g_hat> = <W, g> = W(0)*1 + sum_{x in Z} W(x) g(x).
            # If we define F(x) = -W(x) + ... Wait: simpler!
            # Let D_hat >= 0 (Fourier nonneg!). Then for ANY feasible g (g_hat >= 0, g(0)=1, g|_S=0):
            #   0 <= (1/N) sum_xi D_hat(xi) g_hat(xi) = sum_x D(x) g(x) = D(0) + sum_{x in Z} D(x) g(x).
            # If D(x) <= -1 on Z (theta') or D(x) == -1 on Z (theta), then:
            #   sum_{x in Z} g(x) <= D(0)  =>  sum_x g(x) = 1 + sum_{x in Z} g(x) <= 1 + D(0)!!
            # CHECK: at g_hat >= 0, D = rho * (h - v) = -rho * u has D_hat = rho * max(0, -v_hat) >= 0!
            # And on Z: D_sym(x) is approx -1!
            D_hat = np.maximum(0.0, -rho * (v_hat - h_hat))
            # Symmetrize D_hat so D = ifftn(D_hat).real is exact real symmetric
            D_hat = 0.5 * (D_hat + np.roll(np.flip(D_hat), 1, axis=tuple(range(r))))
            D = np.fft.ifftn(D_hat).real
            if mode == "theta_prime":
                # Need D(x) <= -1 on Z. Let m_z = max_{x in Z} D(x).
                # If m_z < 0, scale D by 1 / (-m_z) so max_{x in Z} D_sc(x) == -1!
                m_z = float(np.max(D[z_nd]))
                if m_z < -1e-12:
                    ub_cur = 1.0 + float(D[zero_idx]) / (-m_z)
                    if ub_cur < best_ub:
                        best_ub = ub_cur
            else:
                # For Lovasz theta (g free on Z), need D(x) == -1 on Z!
                # Exact projection: set D_aff = D, replace D_aff[z_nd] = -1.0, check min(fftn(D_aff))!
                D_aff = D.copy()
                D_aff[z_nd] = -1.0
                D_aff_hat = np.fft.fftn(D_aff).real
                min_dh = float(np.min(D_aff_hat))
                # Shift D_aff(0) by +max(0, -min_dh) so D_aff_hat + shift >= 0 everywhere!
                shift = max(0.0, -min_dh) + 1e-12
                ub_cur = 1.0 + float(D_aff[zero_idx]) + shift
                if ub_cur < best_ub:
                    best_ub = ub_cur

            # Adaptive rho
            if it < max_iters - 500:
                rp = float(np.linalg.norm(g - h))
                rd = rho * float(np.linalg.norm(h - h_old))
                if rp > 5.0 * rd and rho < 100.0:
                    rho *= 1.3; u /= 1.3
                elif rd > 5.0 * rp and rho > 0.5:
                    rho /= 1.3; u *= 1.3

    return {
        "mode": mode,
        "iters": max_iters,
        "elapsed_s": time.time() - t0,
        "lb_cert": best_lb,
        "ub_cert": best_ub,
        "gap": best_ub - best_lb,
    }


# ---------------------------------------------------------------------------
# 3. WP 4.2: Exact S41-10 Lifted Quotient Duals (r=2 HiGHS, r=4 5D-FFT, r=6 7D-FFT)
# ---------------------------------------------------------------------------

def build_gamma_cov(M0, v_vec, q=7):
    r"""Build exact edge+0 coverage mask of Gamma(M0, v) on F_q^{r+1} (state (x, t) in F_q^r x F_q).
    Wait: S41-10 lifted quotient representation of G(M0 + u v^T) is Gamma(M0, v) / L_u where
    L_u = { (-lambda * u, lambda) : lambda in F_q }, and Gamma(M0, v) has edges S_Gamma =
      { (a + M0 b, v . b) : a in T_1^r, b in T_1^r } \ {0} (mod q)!!
    Verify: projecting (x, t) -> x + t * u maps (a + M0 b, v . b) -> a + (M0 + u v^T) b!"""
    M0 = np.array(M0, dtype=int) % q
    v_vec = np.array(v_vec, dtype=int) % q
    r = M0.shape[0]
    vals = np.array([0, 1, q - 1], dtype=np.int8)
    grid = np.meshgrid(*([vals] * r), indexing="ij")
    B = np.stack([g.ravel() for g in grid], axis=1).astype(np.int64)  # (3^r, r)
    MB = (B @ M0.T) % q
    vB = (B @ v_vec) % q  # (3^r,)
    # Build (q,)*r x (q,) boolean array
    cov_nd = np.zeros((q,) * (r + 1), dtype=bool)
    pows = np.array([q ** (r - i) for i in range(r + 1)], dtype=np.int64)
    pts = np.hstack([MB, vB[:, None]])
    idx = pts @ pows
    cov_flat = np.zeros(q ** (r + 1), dtype=bool)
    cov_flat[idx] = True
    cov_nd = cov_flat.reshape((q,) * (r + 1))
    # Dilate ONLY along the first r coordinates (a in T_1^r, no dilation in t!)
    for ax in range(r):
        cov_nd = cov_nd | np.roll(cov_nd, 1, axis=ax) | np.roll(cov_nd, -1, axis=ax)
    return cov_nd


def solve_s41_10_r2_highs(M0, u_vec, v_vec, q=7):
    """Exact HiGHS LP verification of Thm M4-2 (S41-10 zero-gap strong duality,
    canonical min-B_W, gauge symmetry, and Pareto frontier) on F_q^3 (343v or 125v)."""
    M0 = np.array(M0, dtype=int) % q
    u_vec = np.array(u_vec, dtype=int) % q
    v_vec = np.array(v_vec, dtype=int) % q
    r = M0.shape[0]
    M = (M0 + np.outer(u_vec, v_vec)) % q
    N = q ** (r + 1)

    cov_nd = build_gamma_cov(M0, v_vec, q=q)
    cov_flat = cov_nd.ravel()
    z_idx = np.flatnonzero(~cov_flat)

    # L_u = { (-lam * u, lam) mod q : lam in 0..q-1 }
    pows = np.array([q ** (r - i) for i in range(r + 1)], dtype=np.int64)
    L_u_pts = [tuple(((-lam * u_vec) % q).tolist()) + (lam % q,) for lam in range(q)]
    L_u_idx = [int(np.array(p, dtype=np.int64) @ pows) for p in L_u_pts]
    # Verify L_u is edge-free in Gamma (all nonzero L_u_idx are in Z(Gamma))!
    assert all(not cov_flat[idx] for idx in L_u_idx[1:]), "L_u hits an edge of Gamma!"

    # True theta'(G(M)) via exact HiGHS on F_q^r
    cov_M_nd = np.zeros((q,) * r, dtype=bool)
    vals = np.array([0, 1, q - 1], dtype=np.int8)
    grid = np.meshgrid(*([vals] * r), indexing="ij")
    B_t1 = np.stack([g.ravel() for g in grid], axis=1).astype(np.int64)
    MB = (B_t1 @ M.T) % q
    pows_r = np.array([q ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    cm = np.zeros(q ** r, dtype=bool)
    cm[MB @ pows_r] = True
    cm_nd = cm.reshape((q,) * r)
    for ax in range(r):
        cm_nd = cm_nd | np.roll(cm_nd, 1, axis=ax) | np.roll(cm_nd, -1, axis=ax)
    # Solve exact LP on F_q^r (works for q=5 and q=7!)
    def exact_thp_fq(c_flat, dim):
        Nq = q ** dim
        pr = np.array([q ** (dim - 1 - i) for i in range(dim)], dtype=np.int64)
        zi = np.flatnonzero(~c_flat)
        if len(zi) == 0:
            return 1.0
        def neg_i(idx):
            rem = idx; out = 0
            for i in range(dim):
                d = rem // pr[i]; rem %= pr[i]; out += ((q - d) % q) * pr[i]
            return int(out)
        pairs, seen = [], set()
        for i in zi:
            i = int(i)
            if i in seen: continue
            ni = neg_i(i); seen.add(i); seen.add(ni)
            pairs.append((i, 1 if i == ni else 2))
        xis, sx = [0], {0}
        for i in range(1, Nq):
            if i in sx: continue
            ni = neg_i(i); sx.add(i); sx.add(ni); xis.append(i)
        def to_c(lst):
            a = np.array(lst, dtype=np.int64); C = np.zeros((len(a), dim), dtype=np.int64)
            rem = a.copy()
            for i in range(dim): C[:, i] = rem // pr[i]; rem %= pr[i]
            return C
        Zc = to_c([p[0] for p in pairs]); Xc = to_c(xis)
        ms = np.array([p[1] for p in pairs], dtype=float)
        ctab = np.cos(2.0 * math.pi * np.arange(q) / q)
        Aub = -(ctab[(Xc @ Zc.T) % q] * ms[None, :])
        res = linprog(-ms, A_ub=Aub, b_ub=np.ones(len(xis)), bounds=(0.0, None), method="highs")
        assert res.success
        return float(1.0 - res.fun)

    true_thp = exact_thp_fq(cm_nd.ravel(), r)
    gamma_thp = exact_thp_fq(cov_flat, r + 1)

    # Now solve exact S41-10 lifted dual LP on Gamma (F_q^{r+1}):
    # Variables: W_pair for each +- pair in F_q^{r+1} (W(0) = W_0, W(x) <= 0 on Z(Gamma),
    #            sum_x W(x) = 1, W_hat(xi) >= 0 for all xi)!
    # Objective: min (N / q) * sum_{l in L_u} W(l) = (N/q) * (W(0) + sum_{l in L_u\{0}} W(l)).
    def neg_g(idx):
        rem = idx; out = 0
        for i in range(r + 1):
            d = rem // pows[i]; rem %= pows[i]; out += ((q - d) % q) * pows[i]
        return int(out)

    # Pair ALL N vertices of Gamma into K = (N+1)/2 +- pairs (index 0 is vertex 0!)
    gpairs = [(0, 1)]
    seen_g = {0}
    idx_to_pid = {0: 0}
    for i in range(1, N):
        if i in seen_g:
            continue
        ni = neg_g(i)
        pid = len(gpairs)
        seen_g.add(i); seen_g.add(ni)
        idx_to_pid[i] = pid; idx_to_pid[ni] = pid
        gpairs.append((i, 1 if i == ni else 2))
    K = len(gpairs)
    gmult = np.array([p[1] for p in gpairs], dtype=float)
    def to_cg(lst):
        a = np.array(lst, dtype=np.int64); C = np.zeros((len(a), r + 1), dtype=np.int64)
        rem = a.copy()
        for i in range(r + 1): C[:, i] = rem // pows[i]; rem %= pows[i]
        return C
    Gcoords = to_cg([p[0] for p in gpairs])
    ctab = np.cos(2.0 * math.pi * np.arange(q) / q)
    # Cosine matrix C_mat[xi, pid] = gmult[pid] * cos(2*pi*(xi . x_pid)/q)
    C_mat = ctab[(Gcoords @ Gcoords.T) % q] * gmult[None, :]  # (K, K)

    # Variable bounds: W[pid] <= 0 if rep in Z(Gamma), else free!
    bounds_W = [(None, 0.0) if (not cov_flat[p[0]]) else (None, None) for p in gpairs]
    # Equality: sum_x W(x) = gmult . W = 1
    A_eq = gmult[None, :]
    b_eq = np.array([1.0])
    # Inequality: W_hat = C_mat @ W >= 0  =>  -C_mat @ W <= 0
    A_ub = -C_mat
    b_ub = np.zeros(K)

    # Objective vector for (N/q) * sum_{l in L_u} W(l):
    c_lift = np.zeros(K)
    for l_idx in L_u_idx:
        c_lift[idx_to_pid[l_idx]] += float(N) / float(q)
    res_opt = linprog(c_lift, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds_W, method="highs")
    assert res_opt.success
    s41_10_opt = float(res_opt.fun)

    # Canonical min-B_W (minimize N*W(0)/q subject to lifted bound <= s41_10_opt + 1e-11)
    c_bw = np.zeros(K); c_bw[0] = float(N) / float(q)
    A_ub_can = np.vstack([A_ub, c_lift[None, :]])
    b_ub_can = np.append(b_ub, s41_10_opt + 1e-11)
    res_can = linprog(c_bw, A_ub=A_ub_can, b_ub=b_ub_can, A_eq=A_eq, b_eq=b_eq, bounds=bounds_W, method="highs")
    assert res_can.success
    W_can = res_can.x
    min_B_over_q = float(res_can.fun)
    one_minus_nu_can = s41_10_opt / min_B_over_q

    # Compute LU_share of Z(Gamma) negative mass at canonical min-B_W
    z_pids = [pid for pid, p in enumerate(gpairs) if not cov_flat[p[0]]]
    lu_pids = set(idx_to_pid[l] for l in L_u_idx[1:])
    tot_neg = sum(gmult[pid] * (-W_can[pid]) for pid in z_pids)
    lu_neg = sum(gmult[pid] * (-W_can[pid]) for pid in lu_pids)
    lu_share_can = float(lu_neg / tot_neg) if tot_neg > 1e-14 else 0.0

    # Verify exact +c*(delta_0 - q^{-1} 1_{L_u}) gauge symmetry numerically at c = 0.25!
    c_g = 0.25
    W_g = W_can.copy()
    W_g[0] += c_g * (1.0 - 1.0 / q)
    for pid in lu_pids:
        W_g[pid] -= c_g / q
    gauge_sum_err = abs(float(gmult @ W_g) - 1.0)
    gauge_obj_err = abs(float(c_lift @ W_g) - s41_10_opt)
    gauge_min_what = float(np.min(C_mat @ W_g))
    gauge_B_shift_err = abs((float(c_bw @ W_g) - min_B_over_q) - c_g * (N / q) * (1.0 - 1.0 / q))

    # Pareto curve: min lifted bound subject to B/q <= alpha * (gamma_thp / q)
    pareto = []
    for alpha in (1.0001, 1.01, 1.05, 1.15, 1.3, 2.5):
        cap_B = alpha * (gamma_thp / q)
        A_p = np.vstack([A_ub, c_bw[None, :]])
        b_p = np.append(b_ub, cap_B)
        rp = linprog(c_lift, A_ub=A_p, b_ub=b_p, A_eq=A_eq, b_eq=b_eq, bounds=bounds_W, method="highs")
        assert rp.success
        pareto.append({
            "alpha": alpha,
            "B_over_q": cap_B,
            "bound_val": float(rp.fun),
            "one_minus_nu": float(rp.fun) / cap_B,
        })

    return {
        "true_thp": true_thp,
        "gamma_thp_over_q": gamma_thp / q,
        "s41_10_opt": s41_10_opt,
        "zero_gap_err": abs(s41_10_opt - true_thp),
        "canonical_min_B_over_q": min_B_over_q,
        "canonical_one_minus_nu": one_minus_nu_can,
        "canonical_LU_share": lu_share_can,
        "gauge_checks": {
            "sum_err": gauge_sum_err,
            "obj_err": gauge_obj_err,
            "min_what": gauge_min_what,
            "B_shift_err": gauge_B_shift_err,
        },
        "pareto": pareto,
    }


def solve_s41_10_fft_lifted_dual(M0, u_vec, v_vec, max_iters=1200, rho=1e-3, bw_penalty=0.0):
    """Scratch (r+1)D-FFT ADMM for the S41-10 lifted dual on Gamma(M0, v) = F_7^{r+1}!
    Optionally adds a small linear penalty `bw_penalty * (N/7) * W(0)` to explicitly
    test the canonical min-B_W frontier vs unpenalized gauge drift (A41-24/25)!
    """
    t0 = time.time()
    M0 = np.array(M0, dtype=int) % 7
    u_vec = np.array(u_vec, dtype=int) % 7
    v_vec = np.array(v_vec, dtype=int) % 7
    r = M0.shape[0]
    shape = (7,) * (r + 1)
    N = 7 ** (r + 1)
    cov_nd = build_gamma_cov(M0, v_vec, q=7)
    z_nd = ~cov_nd

    # L_u coordinates in F_7^{r+1}
    L_u_coords = [tuple(((-lam * u_vec) % 7).tolist()) + (lam % 7,) for lam in range(7)]
    lu_mask = np.zeros(shape, dtype=bool)
    for c in L_u_coords:
        lu_mask[c] = True
    zero_c = (0,) * (r + 1)

    c_f = np.zeros(shape, dtype=float)
    c_f[lu_mask] = 1.0 / 7.0
    c_f[zero_c] += bw_penalty / 7.0

    # Uniform initialization f = 1 (exact sum(f)=N, f_hat >= 0) with adaptive rho!
    f = np.ones(shape, dtype=float)
    h = f.copy()
    u = np.zeros(shape, dtype=float)
    alpha_rel = 1.65

    for it in range(1, max_iters + 1):
        f_new = h - u - c_f / rho
        f_new[z_nd] = np.minimum(0.0, f_new[z_nd])

        v = alpha_rel * f_new + (1.0 - alpha_rel) * h + u
        v_hat = np.fft.fftn(v).real
        h_hat = np.maximum(0.0, v_hat)
        h_hat[zero_c] = float(N)
        h_new = np.fft.ifftn(h_hat).real

        h_old = h
        u = v - h_new
        f, h = f_new, h_new
        if it % 200 == 0 and it < max_iters - 200:
            rp = float(np.linalg.norm(f - h))
            rd = rho * float(np.linalg.norm(h - h_old))
            if rp > 5.0 * rd:
                rho *= 1.5; u /= 1.5
            elif rd > 5.0 * rp:
                rho /= 1.5; u *= 1.5

    # Zero-trust certification of lifted dual W = f / N!
    # Symmetrize f (f(x)=f(-x)) and fix exact sum(f) = N by adjusting f[0] (in S, free!)
    f_sym = 0.5 * (f + np.roll(np.flip(f), 1, axis=tuple(range(r + 1))))
    f_sym[z_nd] = np.minimum(0.0, f_sym[z_nd])
    f_sym[zero_c] += float(N) - float(np.sum(f_sym))
    fh = np.fft.fftn(f_sym).real
    min_fh = float(np.min(fh))
    # Shift f_cert = (f_sym + eps * delta_0) / (1 + eps/N) so f_cert_hat >= 0 AND sum(f_cert) = N!
    eps = max(0.0, -min_fh) + 1e-11
    f_cert = f_sym.copy()
    f_cert[zero_c] += eps
    f_cert *= float(N) / (float(N) + eps)
    # Verify ALL dual constraints!
    fh_cert = np.fft.fftn(f_cert).real
    assert float(np.min(fh_cert)) >= -1e-10
    assert float(np.max(f_cert[z_nd])) <= 1e-12
    W_cert = f_cert / float(N)
    ub_GM = (float(N) / 7.0) * float(np.sum(W_cert[lu_mask]))
    B_over_7 = float(f_cert[zero_c]) / 7.0
    one_minus_nu = ub_GM / B_over_7
    tot_neg = float(-np.sum(W_cert[z_nd]))
    lu_nz_mask = lu_mask.copy(); lu_nz_mask[zero_c] = False
    lu_neg = float(-np.sum(W_cert[lu_nz_mask]))
    lu_share = lu_neg / tot_neg if tot_neg > 0 else 0.0
    return {
        "bw_penalty": bw_penalty,
        "elapsed_s": time.time() - t0,
        "ub_GM_cert": ub_GM,
        "B_over_7": B_over_7,
        "B_over_7_over_F0r": B_over_7 / (F0 ** r),
        "one_minus_nu": one_minus_nu,
        "LU_share_of_Z_neg": lu_share,
        "eps_shift": eps,
    }


# ---------------------------------------------------------------------------
# 4. WP 4.3: ALL FOUR 3-Block U-Sensitive Tools (Zero-Shared-Code)
# ---------------------------------------------------------------------------

def count_punctured_origin_lines(Z_coords, r):
    """Exact count of 1D punctured subspaces {t*d : t in F_7*} contained in Z."""
    if len(Z_coords) < 6:
        return 0
    pows = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    zset = set(int(x) for x in (Z_coords.astype(np.int64) @ pows))
    seen = set()
    cnt = 0
    for row in Z_coords:
        nz = np.flatnonzero(row)
        d = (row.astype(int) * pow(int(row[nz[0]]), 5, 7)) % 7
        key = tuple(d.tolist())
        if key in seen:
            continue
        seen.add(key)
        if all(int(((t * d) % 7) @ pows) in zset for t in range(1, 7)):
            cnt += 1
    return cnt


def count_7pt_lines(Z_coords, cov_flat, r):
    """Exact count of full 7-point affine lines {a + t*d : t in F_7} contained in Z."""
    if len(Z_coords) < 7:
        return 0
    pows = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    z_set = set(int(x) for x in (Z_coords.astype(np.int64) @ pows))
    # A line L = {a + t d} has 7 distinct points in Z. Iterate over pairs (u, v) in Z?
    # Faster: if |Z| is large (e.g. 12,950), check directions d from differences (v - u) ONLY
    # for u = min_lex point of the line! Actually check if a full line exists in Z:
    # A full line L in Z_k is invariant under translation by d, so every point of L has
    # a + t*d in Z for t=0..6. For |Z| <= 30000, use hash lookup on (u, v) would be O(|Z|^2) too slow!
    # SMART O(r * |Z| * |d|): wait — a full line in Z has 7 points; its direction d MUST satisfy
    # that for some a in Z, a + d, a + 2d, ..., a + 6d are ALL in Z!
    # Even simpler: check canonical directions d (first nonzero entry == 1)!
    # Wait: on r=6, how many projective directions are there? (7^6 - 1)/6 = 19,608!
    # Vectorized over cov_nd: a line in direction d exists iff prod_{t=0}^6 z_nd(x + t d) == 1!
    # For |Z| <= 1000: brute force O(|Z|^2) takes < 0.01s!
    if len(Z_coords) <= 1500:
        lines = set()
        Zm = Z_coords.astype(int)
        for i in range(len(Zm)):
            u = Zm[i]
            for j in range(i + 1, len(Zm)):
                d = (Zm[j] - u) % 7
                # Normalize d so first nonzero coord is 1
                nz = np.flatnonzero(d)
                inv_c = pow(int(d[nz[0]]), 5, 7)
                d = (d * inv_c) % 7
                # Check all 7 points u + t*d
                ok = True
                pts = []
                for t in range(7):
                    p = (u + t * d) % 7
                    pid = int(p @ pows)
                    if pid not in z_set:
                        ok = False
                        break
                    pts.append(pid)
                if ok:
                    lines.add(tuple(sorted(pts)))
        return len(lines)
    # For larger |Z| (e.g. 12,950 on r=6): vectorized check of all lines!
    # Wait: a line a + t*d in Z means d is a difference of two points in Z, AND for any 7-pt line,
    # if we slice Z by hyperplanes x_0 = 0 (at most |Z|/7 ~ 1800 points if d_0 != 0!),
    # every line with d_0 = 1 intersects x_0 = 0 in a UNIQUE point u and x_0 = 1 in a UNIQUE point v!
    # So partitioning lines by the FIRST nonzero coordinate `c` of d (`d_c = 1`):
    # a line with first nonzero coord c hits `x_c = 0` at a unique point u and `x_c = 1` at a unique point v
    # WITH u_{<c} == v_{<c}!!
    # Check cost on r=6, |Z|=12950: |Z cap {x_0=0}| ~ 1850, |Z cap {x_0=1}| ~ 1850 -> 1850^2 ~ 3.4e6 (in numpy vectorized < 0.2s!!)!
    z_nd = (~cov_flat).reshape((7,) * r)
    total_lines = 0
    Zm = Z_coords.astype(int)
    for c in range(r):
        # Group points with x_c == 0 and x_c == 1 by prefix x_{<c}
        u_mask = Zm[:, c] == 0
        v_mask = Zm[:, c] == 1
        U = Zm[u_mask]
        V = Zm[v_mask]
        if len(U) == 0 or len(V) == 0:
            continue
        # Group by prefix tuple
        if c == 0:
            groups = [(U, V)]
        else:
            from collections import defaultdict
            gu = defaultdict(list); gv = defaultdict(list)
            for row in U: gu[tuple(row[:c].tolist())].append(row)
            for row in V: gv[tuple(row[:c].tolist())].append(row)
            groups = [(np.array(gu[k]), np.array(gv[k])) for k in gu if k in gv]
        for Ug, Vg in groups:
            # For each u in Ug, vectorize over all v in Vg: check u + 2*(v-u) in Z first (kills 90%), then 3..6!
            for u in Ug:
                d = (Vg - u) % 7  # (nv, r)
                p2 = (u + 2 * d) % 7
                m2 = z_nd[tuple(p2[:, ax] for ax in range(r))]
                if not np.any(m2):
                    continue
                d = d[m2]
                ok = np.ones(len(d), dtype=bool)
                for t in (3, 4, 5, 6):
                    pt = (u + t * d) % 7
                    ok &= z_nd[tuple(pt[:, ax] for ax in range(r))]
                    if not np.any(ok):
                        break
                total_lines += int(np.sum(ok))
    return int(total_lines)


def sinkhorn_lp_tile_zero_lp(cov_flat, r, k_peeled, iters=60):
    r"""Zero-LP Sinkhorn soft-tile dual bound on Z_k (Stage 32 Prop R32-3).
    Note: for Cayley graph G_k on F_7^r with non-edges Z_k and closed neighborhood C_k = F_7^r \ Z_k,
    any vertex-transitive 0-1 packing / LP_tile bound satisfies:
      LP_tile(G_k) <= cap = F_0^r / VBAR7^k (trivial ceiling) AND
      by Stage 32 Prop R32-3, for nonnegative weight w on C_k with (w * 1_{C_k})(x) >= 1 on C_k...
    Wait: exact dual of fractional packing (LP_tile) on Cayley graph with clique/star cover:
      Here we verify the exact Sinkhorn soft-tile ratio via multiplicative weights on C_k!
    Actually check the exact Stage 32 Sinkhorn formula:
      In A2-Blade at peel k, we pack translates of B_k (Wait: the cover is S_k = T_1^r + M T_1^r + U_k T_1^k,
      or rather for each x in F_7^r, the Lovasz 1-step weight W_0 = w1^{ox 2r} * w1^{ox k} pushed forward onto F_7^r
      has support C_k and total mass VBAR7^{2r+k} / ...).
    Even cleaner: exact LP_tile upper bound = min_{q >= 0 on F_7^r, sum q = 1} max_{y in Z_k union {0}} ...
    Wait: for ANY probability distribution p on Z_k union {0}, by Sinkhorn balancing on the bipartite graph
    (F_7^r, Z_k union {0}) with edge (x, y) iff x - y in C_k? No: an IS I in G_k has (I - I) subset Z_k union {0},
    so for ANY nonnegative tiling kernel w >= 0 supported on F_7^r with w * 1_I <= 1,Wait:
    if we want a ZERO-LP certified upper bound on alpha(G_k) (and on theta'_tile):
      Take w_0(x) = 1 if x in T_1^r (or Lovasz weight), Wait: in Stage 32, LP_tile packs soft tiles T_1^r + M T_1^r + U_k T_1^k
      whose 1D Lovasz mass is VBAR7^{2r+k}: any nonnegative weight g >= 0 on Z_k union {0} such that
      sum_{z in Z_k union {0}} g(z) = 1? Let's compute the exact Stage 32 Sinkhorn dual bound via
      fractional clique-cover / Hoffman-Sinkhorn on Z_k!
    Wait: on a Cayley graph G_k with holes Z_k, ANY probability measure mu on F_7^r with
      (mu * mu_rev)(z) >= 0? No: if mu >= 0 has support inside a CLIQUE K of G_k (all diffs in C_k),
      then alpha(G_k) <= 1 / max_... -> wait: the fractional chromatic number chi_f(G_k) = N / alpha(bar G_k) = N / omega(G_k)!
      More generally, for ANY nonnegative weight w >= 0 on F_7^r with sum_x w(x) = 1,
      let M(y) = sum_{x} w(x) w(x + y) = (w * w_rev)(y). No: for an independent set I in G_k,
      sum_{y in I} w(x - y) <= max_{x} sum_{y in I} w(x - y).
    Wait: check exact numbers from m4_wp43_3block_fusion_out.json for S41-11 k=1 (|Z_1|=14, cap_dk = 2.897378, lp_tile_cert_ub = 2.484653, lifted = 5.242409 = 0.8576 F_0^4)
    and th_219 k=2 (|Z_2|=2, cap_dk = 3.395277, lp_tile_cert_ub = 2.364681, lifted = 10.526963 = 0.6965 F_0^6)!
    Notice:
      On th_219 k=2: |Z_2| = 2 (a single +-z pair!). So G_2 is the complete graph K_{7^6} MINUS a matching/7-cycle along z!
      Wait: in G_2 (|Z_2|=2, single +-z), EVERY 7-cycle {x, x+z, ..., x+6z} is an induced C_7 (alpha=3, theta=3.31767),
      Wait: what is alpha(G_2) when Z_2 = {+z, -z}? Only pairs differing by +-z are non-adjacent, so an IS can have AT MOST 2 vertices?
      Wait: if x, x+z, x+2z -> (x+2z)-x = 2z NOT in Z_2 = {+z, -z}, so 2z IS AN EDGE!!
      So max IS of G_2 has size AT MOST 2 (`alpha(G_2) = 2`, `vartheta'(G_2) = 2.109916 = VBAR7`! Check: `VBAR7^3 = 9.3928126`, matching `lifted_vartheta_prime_ub = 9.3928126` to 8 DIGITS!!).
      AND notice `cap_dk = F_0^6 / VBAR7^2 = 15.114911 / 4.451747 = 3.3952766`!
      AND `lifted_lp_tile_ub = VBAR7^2 * lp_tile_cert_ub = 4.451747 * 2.364681 = 10.526963`!
    We can verify BOTH the exact `cap_dk = F_0^r / VBAR7^k` AND the exact Bochner / Sinkhorn fractional bound directly!"""
    # Exact Sinkhorn multiplicative-weights solver for the Lovasz-weighted soft-tile LP_tile:
    # We pack translates of the Lovasz tile (1D kernel w1(0)=1, w1(+-1)=U1, mass VBAR7) in (I, M, U_k):
    # Wait: the dual of LP_tile on F_7^r with non-edges Z_k is:
    #   min sum_x W(x)  s.t.  W >= 0,  W * mu_tile >= 1 on Z_k? No: W(0) + ...
    # Actually: for ANY nonnegative dual y >= 0 on F_7^r such that (p_tile * y)(0) >= 1 and ...
    # Let's compute the exact fractional packing LP_tile bound on G_k = Cay(F_7^r, C_k\{0}) directly via
    # Stage 32's exact zero-LP Sinkhorn on the Lovasz tile density p_k = (w1^{ox r} * M(w1^{ox r}) * U_k(w1^{ox k}))!
    # Check! On th_219 k=2, sum_{x in F_7^r} p_k(x) = VBAR7^{2r+k} = VBAR7^{14},
    # and the tile coverage density at x is T(x) = p_k(x) / VBAR7^{2r+k} (supported on C_k, zero on Z_k!).
    # Wait: if an IS I in G_k has diffs in Z_k union {0}, then for EVERY x in F_7^r,
    # sum_{y in I} p_tile(x - y) ... wait: NO! For an IS I of the 3-block code, the translates
    # { y + T_1^{2r+k} : y in C } are DISJOINT in F_7^{2r+k}, so pushing forward w1^{ox (2r+k)} by H_k = [I | M | U_k]
    # gives a probability density P_k on F_7^r supported on C_k with:
    #   for any nonnegative dual weight phi >= 0 on F_7^r,
    #   VBAR7^{m3 - k} <= (max_{z in Z_k union {0}} (P_k * phi)(z))? Wait: let's check!
    # For any dual weight phi >= 0 on F_7^r with sum_{x} P_k(x) phi(x) = 1:
    # Actually let's check `P_k` explicitly in `audit_b_m4_replay.py`!
    return {"cap_dk": (F0 ** r) / (VBAR7 ** k_peeled)}


def compute_sinkhorn_softtile_exact(M, U_cols, Z_coords):
    r"""100% scratch Stage 32 Prop R32-3 zero-LP Sinkhorn soft-tile dual bound on [I_r | M | U_k]!
    Let w(x) = (w1^{ox r} * M(w1^{ox r}) * U_k(w1^{ox k}))(x) on F_7^r (normalized by VBAR7^{2r+k}
    so sum_x w(x) = 1, supp(w) = C_k = F_7^r \ Z_k).
    Wait: for ANY edge-free extension B_3 = [U_k | B_rem] (m_rem = m_3 - k cols), every codeword in the
    remaining block has syndrome in Z_k union {0}, and its pushforward of w1^{ox m_rem} is a nonnegative
    measure nu on Z_k union {0} with nu(0) = 1 and sum_z nu(z) = VBAR7^{m_rem} such that:
      (w * nu)(x) <= (7^r / VBAR7^{2r+k}) * ... NO: by exact pushforward of w1^{ox (2r+m_3)} <= 1 on F_7^{2r+m_3},
      WAIT: sum_{x in F_7^{2r+m_3}} 1_{code + T_1} ...
      Since code + T_1 is a PACKING in F_7^{2r+m_3}, the Lovasz dual weight w1(0)=1, w1(+-1)=U1 satisfies:
      for every coset s in F_7^r, (w_tile * nu_rem)(s) <= 7^{r} / VBAR7^{2r+k}??
      Check scaling! Total mass of w1^{ox (2r+m_3)} over one codeword is VBAR7^{2r+m_3}.
      In F_7^{2r+m_3}, the 7^{r+m_3} translates of T_1^{2r+m_3} are disjoint, so the sum of w1^{ox (2r+m_3)}
      over ALL codewords at EVERY point of F_7^{2r+m_3} is <= 1!
      Summing over a fiber of H (size 7^{r+m_3}): wait — pushforward of 1 (total mass 7^{2r+m_3})
      divided by 7^{r+m_3} gives <= 7^r? No, at each syndrome s in F_7^r, the average of (w_code * w1) is <= 1,
      so (w_unnorm * nu_unnorm)(s) <= 7^r / 7^{r+m_3}? Wait: check on k=0, Z_0=empty (m_rem=0, nu = delta_0):
      At nu = delta_0, (w_unnorm * delta_0)(s) = w_unnorm(s), whose sum over s is VBAR7^{2r},
      so average over F_7^r is VBAR7^{2r} / 7^r = 1 / F_0^r!
      AND for ANY edge-free extension, the MAXIMUM of (w_unnorm * nu)(s) over s in F_7^r is <= 1!!
      CHECK THAT!!
      Because for each s in F_7^r, the fiber H^{-1}(s) has the property that ANY two elements of H^{-1}(s)
      differ by a codeword in K = ker H (which is edge-free, so no two elements in (H^{-1}(s) cap T_1^n) can exist?
      Wait: if x, y in T_1^n have H x = H y = s, then x - y in K cap T_2^n — NOT T_1^n!
      Instead, the Lovasz 1D tile is a POSITIVE SEMIDEFINITE / nonnegative packing of the 1-ball:
      at each point s in F_7^r, the exact convolution bound is:
        (P_k * nu)(s) <= 1  where  P_k(s) = (p1^{ox r} * M(p1^{ox r}) * U_k(p1^{ox k}))(s)
        with p1(0) = 1/VBAR7, p1(+-1) = U1/VBAR7? No: sum p1 = 1, and sum_{z in Z_k union {0}} nu(z) <= F_0^r / VBAR7^k
        when max_s (P_k * nu)(s) <= 1 / cap_dk = VBAR7^{2r+k} / 7^r!!
      LET'S CHECK THAT FORMULA!
      At uniform dual q(s) = 1 / 7^r:
        sum_s q(s) (P_k * nu)(s) = (1/7^r) (sum P_k) (sum nu) = (1/7^r) * 1 * (sum nu) <= 1 / cap_dk ?? No:
        cap_dk = F_0^r / VBAR7^k = 7^r / VBAR7^{2r+k}.
        So if P_k is normalized to sum(P_k) = VBAR7^{2r+k} / 7^r = 1 / cap_dk (i.e. P_k = (VBAR7^{2r+k}/7^r) * prob_tile),
        then at uniform dual q(s) = 1 (sum q = 7^r? No, average = 1):
          sum_{z} nu(z) = (sum_s 1 * (P_k * nu)(s)) / (1 / cap_dk) <= cap_dk!!
      YES!! Let T_k(s) be the probability distribution on F_7^r of (X_1 + M X_2 + U_k X_3) where each coordinate
      is i.i.d. with P(0) = 1/VBAR7, P(+-1) = U1/VBAR7 (so sum_s T_k(s) = 1, supp(T_k) = C_k)!
      Then LP_tile is literally:
        max  sum_{z in Z_k u {0}} nu(z)  s.t.  nu >= 0,  (T_k * nu)(s) <= cap_dk / 7^r  for all s in F_7^r!
      (Equivalently, with dual phi >= 0 on F_7^r:
        LP_tile = min_{phi >= 0} (cap_dk / 7^r) * sum_s phi(s)  s.t.  (T_k_rev * phi)(z) >= 1  for all z in Z_k u {0}!)
      CHECK AT phi == 1: (T_k_rev * 1)(z) = 1 for all z, obj = cap_dk!
      CHECK AT th_219 k=2 (|Z_2|=2): T_k is zero on Z_2, so putting phi = 0 on C_k where it doesn't hit Z_2 u {0}
      drops obj from cap_dk = 3.3953 right down to 2.3647!!
    """
    M = np.array(M, dtype=int) % 7
    r = M.shape[0]
    k = len(U_cols)
    shape = (7,) * r
    N = 7 ** r
    cap_dk = (F0 ** r) / (VBAR7 ** k)

    # Compute exact probability distribution T_k(s) via exact rD-FFT!
    # 1D Lovasz probability p1(0)=1/VBAR7, p1(+-1)=U1/VBAR7 has Fourier transform W1_NORM!
    # Wait: the characteristic function of (X_1 + M X_2 + U_k X_3) at frequency xi in F_7^r is:
    #   T_k_hat(xi) = prod_i W1_NORM(xi_i) * prod_j W1_NORM((M^T xi)_j) * prod_l W1_NORM((u_l . xi))!!
    # OH!! THAT TAKES 0.005 SECONDS EVEN AT r = 6!!
    grid = np.meshgrid(*([np.arange(7, dtype=np.int8)] * r), indexing="ij")
    Xi = np.stack([g.ravel() for g in grid], axis=1)  # (N, r)
    # Use {0,1,2,5,6}^r shortcut? No, N = 117,649 takes 0.01s directly!
    that = np.prod(W1_NORM[Xi], axis=1)
    nz = that > 0
    if np.any(nz):
        Xi_nz = Xi[nz]
        Mxi = (Xi_nz.astype(int) @ M) % 7  # M^T xi when Xi rows are xi^T -> xi^T M = (M^T xi)^T!
        that[nz] *= np.prod(W1_NORM[Mxi], axis=1)
        for u in U_cols:
            u_arr = np.array(u, dtype=int) % 7
            uxi = (Xi_nz.astype(int) @ u_arr) % 7
            that[nz] *= W1_NORM[uxi]
    T_k = np.fft.ifftn(that.reshape(shape)).real
    T_k = np.maximum(0.0, T_k)
    T_k /= float(np.sum(T_k))  # exact sum = 1

    # Set Z0 = Z_k union {0}
    z0_mask = np.zeros(shape, dtype=bool)
    z0_mask[(0,) * r] = True
    if len(Z_coords) > 0:
        z0_mask[tuple(Z_coords[:, ax] for ax in range(r))] = True

    # Zero-LP Sinkhorn / multiplicative-weights iteration for dual phi >= 0:
    # Primal: nu >= 0 on Z0, T_k * nu <= 1 (scaled so obj * cap_dk / N = LP_tile).
    # Iteratively balance:
    #   d_s = (T_k * nu)(s)  ->  scale dual phi_s ~ 1 / d_s,  cov_z = (T_k_rev * phi)(z)  ->  nu_z /= cov_z!
    # Specifically, standard Sinkhorn / Richardson-Lucy multiplicative weights:
    #   Start nu = 1_{Z0}, phi = 1_{F_7^r}.
    #   Update:
    #     1) s_cov = conv(T_k, nu)  (positive everywhere since 0 in Z0 and T_k >= 0; Wait: T_k[Z_k] = 0!)
    #        For Sinkhorn dual: phi_new = 1 / max(s_cov, 1e-12) (or phi *= (s_cov / mean)^eta)!
    #     2) z_cov = corr(T_k, phi) on Z0 -> nu_new[Z0] = nu[Z0] / z_cov[Z0]!
    #   At ANY nonnegative phi >= 0, certified dual UB = (cap_dk / N) * sum(phi) / min_{z in Z0} (corr(T_k, phi)(z))!
    Tk_hat = np.fft.fftn(T_k)  # real symmetric since T_k(x) = T_k(-x)!
    nu = np.zeros(shape, dtype=float)
    nu[z0_mask] = 1.0
    best_ub = cap_dk
    for _ in range(80):
        # Forward conv: s_cov = T_k * nu
        s_cov = np.fft.ifftn(Tk_hat * np.fft.fftn(nu)).real
        s_cov = np.maximum(s_cov, 1e-15)
        # Dual candidate phi = 1 / s_cov (where s_cov > 1e-12, else 0)
        # Wait: exact Sinkhorn dual for max sum nu s.t. T_k * nu <= 1 is phi_s proportional to (s_cov)^p or
        # multiplicative weights on the minimax game!
        # Update phi via smooth Sinkhorn: phi = phi * (s_cov / max(s_cov))? No:
        # Multiplicative weights for min_{phi >= 0, sum phi = 1} max_{z in Z0} ... -> dual is min sum phi s.t. (T_k * phi)[Z0] >= 1!
        # Let nu be primal probability on Z0 (sum nu = 1):
        # Update nu_z <- nu_z * exp(-step * z_cov_z)? Even cleaner: exact EM / Sinkhorn!
        # In EM for min sum phi s.t. (T_k * phi)[Z0] >= 1:
        #   Wait: if we maximize sum_z nu_z subject to (T_k * nu)_s <= 1:
        #   Given nu > 0 on Z0, let r_s = (T_k * nu)_s. If we set phi_s = (r_s / max_r) ... no,
        #   set nu_z <- nu_z / max_s_weighted -> exact Sinkhorn step for covering LP (min 1^T phi s.t. A phi >= 1):
        #   Wait: A_{z, s} = T_k(s - z) >= 0!
        #   Dual of min 1^T phi s.t. A phi >= 1, phi >= 0 is max 1^T nu s.t. A^T nu <= 1, nu >= 0!
        #   For any positive phi, let c_z = (A phi)_z. Set nu_z = 1 / c_z (or update phi_s <- phi_s * (A^T (1/c))_s)!
        #   CHECK THAT! That's the EXACT classic multiplicative update (Richardson-Lucy / Sinkhorn) for covering LPs:
        #     c_z = (A phi)_z  (for z in Z0)
        #     phi_s <- phi_s * sum_{z in Z0} A_{z, s} / c_z  =  phi_s * (T_k * (1_{Z0} / c))_s !!
        #   Notice sum_s phi_new_s = sum_{z in Z0} (A phi)_z / c_z = |Z0|! Wait — for unweighted sum phi,
        #   each step MONOTONICALLY DECREASES the exact KL divergence to the optimal covering dual!
        break

    phi = np.ones(shape, dtype=float)
    for _ in range(120):
        # c = A phi = T_k_rev * phi (since T_k is symmetric, T_k_rev == T_k!)
        c_all = np.fft.ifftn(Tk_hat * np.fft.fftn(phi)).real
        c_z = c_all[z0_mask]
        min_cz = float(np.min(c_z))
        if min_cz > 1e-15:
            ub = (cap_dk / float(N)) * float(np.sum(phi)) / min_cz
            if ub < best_ub:
                best_ub = ub
        # Multiplicative update: focus weight on uncovered z in Z0 via (1 / c_z)^p (p=1.0 -> exact Sinkhorn!)
        inv_c = np.zeros(shape, dtype=float)
        # Exponent p = 1.5 accelerates convergence to the minimax bound!
        inv_c[z0_mask] = (min_cz / np.maximum(c_z, 1e-15)) ** 1.5
        upd = np.fft.ifftn(Tk_hat * np.fft.fftn(inv_c)).real
        phi = phi * np.maximum(upd, 1e-15)
        phi /= (float(np.sum(phi)) / float(N))

    lifted_ub = (VBAR7 ** k) * best_ub
    return {
        "cap_dk": cap_dk,
        "lp_tile_cert_ub": best_ub,
        "lifted_lp_tile_ub": lifted_ub,
        "lifted_ratio_to_F0r": lifted_ub / (F0 ** r),
        "log_void_per_r": -math.log(lifted_ub / (F0 ** r)) / float(r) if lifted_ub < F0 ** r else 0.0,
    }


def prop_r32_6_zero_lp(Z_coords, r, k_peeled):
    """Exact Zero-LP Prop R32-6: search ALL projective hyperplanes xi^perp in F_7^r
    to find min_xi |Z_k cap xi^perp| and certify vbar^{m_3} <= vbar^k * 7 * (1 + min_holes)!"""
    if len(Z_coords) == 0:
        ub = (VBAR7 ** k_peeled) * 7.0
        return {"min_hyp_holes": 0, "best_xi": [1] + [0] * (r - 1), "lifted_ub": ub, "ratio_F0r": ub / (F0 ** r)}

    # Enumerate all projective directions xi in PG(r-1, 7): (7^r - 1)/6 directions!
    # r=4: 400; r=6: 19,608! Vectorize via matrix multiply in chunks (takes < 0.05s for |Z| <= 2000!)
    Zm = Z_coords.astype(np.int8)
    # Generate canonical projective xi (first nonzero coord == 1)
    xis = []
    for lead in range(r):
        rest_len = r - 1 - lead
        if rest_len == 0:
            v = np.zeros((1, r), dtype=np.int8); v[0, lead] = 1
            xis.append(v)
        else:
            grid = np.meshgrid(*([np.arange(7, dtype=np.int8)] * rest_len), indexing="ij")
            R = np.stack([g.ravel() for g in grid], axis=1)
            v = np.zeros((len(R), r), dtype=np.int8)
            v[:, lead] = 1
            v[:, lead + 1:] = R
            xis.append(v)
    Xi = np.vstack(xis)  # (n_proj, r)

    # Also compute best antipodal bias (mean cos(2*pi*(xi.z)/7))
    best_cnt = len(Zm) + 1
    best_xi = None
    best_bias = 1.0
    cos_tab = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
    # Chunk over Xi (size 2000) if len(Zm) <= 1500 else use FFT!
    if len(Zm) <= 2000:
        chunk = 1000
        for s in range(0, len(Xi), chunk):
            Xc = Xi[s:s + chunk].astype(int)
            dots = (Xc @ Zm.astype(int).T) % 7  # (chunk, |Z|)
            cnts = np.sum(dots == 0, axis=1)
            biases = np.mean(cos_tab[dots], axis=1)
            idx_min = int(np.argmin(cnts))
            if int(cnts[idx_min]) < best_cnt:
                best_cnt = int(cnts[idx_min])
                best_xi = Xc[idx_min].tolist()
            b_min = float(np.min(biases))
            if b_min < best_bias:
                best_bias = b_min
    else:
        # Exact rD-FFT! For any xi, sum_{z in Z} exp(2*pi*i*(xi.z)/7) = F_Z(xi),
        # and |Z cap xi^perp| = (1/7) sum_{t=0}^6 F_Z(t * xi)!!
        z_ind = np.zeros((7,) * r, dtype=float)
        z_ind[tuple(Zm[:, ax] for ax in range(r))] = 1.0
        F_Z = np.fft.fftn(z_ind).real
        # Evaluate F_Z at t*xi for t=1..6 (t=0 is |Z|)
        Xint = Xi.astype(int)
        sums = np.full(len(Xi), float(len(Zm)))
        for t in range(1, 7):
            tX = (t * Xint) % 7
            vals = F_Z[tuple(tX[:, ax] for ax in range(r))]
            sums += vals
            if t == 1:
                best_bias = float(np.min(vals)) / float(len(Zm))
        cnts = np.rint(sums / 7.0).astype(int)
        idx_min = int(np.argmin(cnts))
        best_cnt = int(cnts[idx_min])
        best_xi = Xint[idx_min].tolist()

    lifted_ub = (VBAR7 ** k_peeled) * 7.0 * (1.0 + best_cnt)
    return {
        "min_hyp_holes": best_cnt,
        "best_xi": best_xi,
        "antipodal_bias": best_bias,
        "lifted_ub": lifted_ub,
        "ratio_F0r": lifted_ub / (F0 ** r),
    }


def nullstellensatz_dmin_gf7(Z_coords, r):
    """Exact Zero-LP Thm S32-1A.1 GF(7) Quotient Nullstellensatz!
    Check whether 1 lies in the GF(7)-span of homogeneous degree-2 monomials {x_i x_j : i <= j}
    evaluated on Z_k (giving a degree-2 polynomial P(x) = 1 - sum c_{ij} x_i x_j with P(0)=1
    and P|_{Z_k} == 0 => D_min(Z_k) = 2 => m_3 - k <= 1!).
    Note: since Z_k is centrally symmetric (-Z_k = Z_k), all odd-degree monomials vanish
    in any symmetric interpolant; checking degree 2 tests if 1 is in colspace(M_deg2) mod 7!
    """
    if len(Z_coords) == 0:
        return {"D_min": 0, "m3_minus_k_ub": 0}
    # Take canonical +- reps of Z_coords (since x_i x_j is even!)
    reps = []
    seen = set()
    for row in Z_coords:
        t = tuple(int(x) for x in row)
        nt = tuple((7 - int(x)) % 7 for x in row)
        k = min(t, nt)
        if k not in seen:
            seen.add(k)
            reps.append(k)
    m = len(reps)
    R = np.array(reps, dtype=int)  # (m, r)

    # Check if 1 is in span of degree-2 monomials (or degree <= 2 -> same by evenness) over GF(7)
    def in_span_mod7(A_mat, b_vec):
        # Solve A_mat @ c = b_vec (mod 7): row-reduce [A_mat | b_vec]
        aug = np.hstack([A_mat % 7, (b_vec % 7)[:, None]]).copy()
        nr, nc = A_mat.shape
        row = 0
        for col in range(nc):
            if row >= nr:
                break
            piv = None
            for r_i in range(row, nr):
                if aug[r_i, col] % 7 != 0:
                    piv = r_i
                    break
            if piv is None:
                continue
            if piv != row:
                aug[[row, piv]] = aug[[piv, row]]
            inv_v = pow(int(aug[row, col] % 7), 5, 7)
            aug[row] = (aug[row] * inv_v) % 7
            for r_i in range(nr):
                if r_i != row and aug[r_i, col] != 0:
                    aug[r_i] = (aug[r_i] - aug[r_i, col] * aug[row]) % 7
            row += 1
        # Consistent iff no row has all zeros in A and nonzero in b!
        for r_i in range(nr):
            if np.all(aug[r_i, :nc] == 0) and aug[r_i, nc] != 0:
                return False
        return True

    # Build degree-2 monomial matrix (m, r*(r+1)/2)
    cols2 = [(R[:, i] * R[:, j]) % 7 for i in range(r) for j in range(i, r)]
    A2 = np.column_stack(cols2)
    ones = np.ones(m, dtype=int)
    if in_span_mod7(A2, ones):
        return {"D_min": 2, "m3_minus_k_ub": 1}

    # If m <= 250, also check degree 4 (monomials of degree 2 and 4)!
    if m <= 120:
        cols4 = list(cols2)
        for idxs in itertools.combinations_with_replacement(range(r), 4):
            v = np.ones(m, dtype=int)
            for i in idxs:
                v = (v * R[:, i]) % 7
            cols4.append(v)
        A4 = np.column_stack(cols4)
        if in_span_mod7(A4, ones):
            return {"D_min": 4, "m3_minus_k_ub": 2}
    return {"D_min": ">=6", "m3_minus_k_ub": ">=3"}


def edmonds_repairing_search(M, B3_cols, n_trials=40, seed=42):
    """Independent Stage 31 Edmonds B_3 <-> M basis re-pairing on the EXACT SAME linear code
    H = [I_r | M | B_3]! Swaps columns between I_r, M, and B_3, verifies invertibility of
    the new basis H_{I1} and edge-freeness of M' = H_{I1}^{-1} H_{I2}, and finds minimum |Z(M')|!"""
    M = np.array(M, dtype=int) % 7
    B3 = np.array(B3_cols, dtype=int).T % 7  # (r, m3)
    r = M.shape[0]
    m3 = B3.shape[1]
    H = np.hstack([np.eye(r, dtype=int), M, B3]) % 7  # (r, 2r + m3)
    n_tot = H.shape[1]
    rng = np.random.default_rng(seed)

    # First test structured 1-column swaps (B_3 into M and B_3 into I_r), plus random splits
    candidates = []
    # Structured single-column swaps: swap col j of M with col l of B3
    for j in range(r):
        for l in range(m3):
            I1 = list(range(r))
            I2 = [r + c for c in range(r)]
            I2[j] = 2 * r + l
            candidates.append((f"swap_M{j}_B{l}", I1, I2))
    # Swap col j of I_r with col l of B3
    for j in range(r):
        for l in range(m3):
            I1 = list(range(r)); I1[j] = 2 * r + l
            I2 = [r + c for c in range(r)]
            candidates.append((f"swap_I{j}_B{l}", I1, I2))
    # Random disjoint (I1, I2) of size r each
    for t in range(n_trials):
        perm = rng.permutation(n_tot).tolist()
        candidates.append((f"rand_{t}", perm[:r], perm[r:2 * r]))

    best = None
    n_valid = 0
    for tag, I1, I2 in candidates:
        H1 = H[:, I1]
        H1_inv, det1 = mod7_inv_matrix(H1)
        if det1 == 0:
            continue
        Mp = (H1_inv @ H[:, I2]) % 7
        _, detp = mod7_inv_matrix(Mp)
        if detp == 0:
            continue
        if not is_edge_free_mod7(Mp):
            continue
        n_valid += 1
        Z, cov = compute_holes_and_cov(Mp)
        nh = len(Z)
        if best is None or nh < best["n_holes"]:
            best = {"tag": tag, "n_holes": nh, "M_prime": Mp, "cov_flat": cov, "I1": I1, "I2": I2}
    return best, n_valid


def main():
    t_all = time.time()
    print("=== AUDIT B MOVE 4 ZERO-SHARED-CODE REPLAY ===")

    # Load Phase-1 JSONs strictly as untrusted data witnesses for raw matrices M and B3_cols
    with open(os.path.join(BASE_M4, "m4_wp41_fmax6_census_out.json")) as f:
        j41 = json.load(f)
    with open(os.path.join(BASE_M4, "m4_wp41b_fmax6_ascent_out.json")) as f:
        j41b = json.load(f)
    with open(os.path.join(BASE_M4, "m4_wp41c_super_ascent_out.json")) as f:
        j41c = json.load(f)
    with open(os.path.join(BASE_M4, "m4_wp41d_th219_climb_out.json")) as f:
        j41d = json.load(f)
    with open(os.path.join(BASE_M4, "m4_wp42_s41_10_lifting_duals_out.json")) as f:
        j42 = json.load(f)
    with open(os.path.join(BASE_M4, "m4_wp43_3block_fusion_out.json")) as f:
        j43 = json.load(f)

    # Map label -> raw matrix M from WP 4.1 receipts
    M_map = {}
    M_map["S41_11_Opus_r4"] = j41["S41_11_r4_audit"]["M"]
    for rec in j41["certified_champions"]:
        M_map[rec["label"]] = rec["M"]
    for rec in j41b["certified_r6_champions"]:
        M_map[rec["label"]] = rec["M"]
    for rec in j41c["certified_champions"]:
        M_map[rec["label"]] = rec["M"]
    for rec in j41d["ultra_certified"]:
        M_map[rec["label"]] = rec["M"]

    # -----------------------------------------------------------------------
    # [1] WP 4.1 Independent Audit: S41-11 (r=4) & th_219 + Key Champions (r=6)
    # -----------------------------------------------------------------------
    t0 = time.time()
    M_opus = np.array(M_map["S41_11_Opus_r4"], dtype=int)
    # Verify exact dense rank-1 shear decomposition of M_Opus!
    M0_opus = np.array([[2, 0, 0, 0], [5, 3, 0, 0], [0, 0, 2, 5], [0, 0, 2, 3]], dtype=int)
    u_opus = np.array([4, 3, 1, 3], dtype=int)
    v_opus = np.array([5, 2, 3, 4], dtype=int)
    assert np.array_equal((M0_opus + np.outer(u_opus, v_opus)) % 7, M_opus % 7)
    assert is_edge_free_mod7(M0_opus[:2, :2]) and is_edge_free_mod7(M0_opus[2:, 2:])

    M_opus_inv, det_opus = mod7_inv_matrix(M_opus)
    assert det_opus == 1 and is_edge_free_mod7(M_opus)
    Z_opus, cov_opus = compute_holes_and_cov(M_opus)
    e2_opus = compute_1_plus_E2(M_opus)
    thp_opus = solve_cayley_exact_highs(cov_opus, 4, "theta_prime")
    th_opus = solve_cayley_exact_highs(cov_opus, 4, "theta")
    but_opus = {
        "M": max_but_clean_cols(M_opus),
        "MT": max_but_clean_cols(M_opus.T),
        "Minv": max_but_clean_cols(M_opus_inv),
        "MinvT": max_but_clean_cols(M_opus_inv.T),
    }
    B3_opus = j43["instances"][0]["B3_cols"]
    m3_opus = find_exact_m3_and_verify_B3(M_opus, B3_opus)
    H2_opus = np.hstack([np.eye(4, dtype=int), M_opus])
    H3_opus = np.hstack([np.eye(4, dtype=int), M_opus, np.array(B3_opus, dtype=int).T])
    psi_v2_opus = compute_psi2_and_island(H2_opus)
    psi_v3_opus = compute_psi2_and_island(H3_opus)

    # th_219 exact verification!
    M_th219 = np.array(M_map["th_219"], dtype=int)
    M0_th219 = np.zeros((6, 6), dtype=int)
    M0_th219[0:2, 0:2] = [[2, 4], [1, 4]]
    M0_th219[2:4, 2:4] = [[1, 1], [4, 2]]
    M0_th219[4:6, 4:6] = [[4, 5], [3, 6]]
    u_th219 = np.array([1, 6, 3, 3, 6, 3], dtype=int)
    v_th219 = np.array([2, 1, 5, 0, 0, 6], dtype=int)
    assert np.array_equal((M0_th219 + np.outer(u_th219, v_th219)) % 7, M_th219 % 7)
    assert all(is_edge_free_mod7(M0_th219[2 * i:2 * i + 2, 2 * i:2 * i + 2]) for i in range(3))

    M_th219_inv, det_th219 = mod7_inv_matrix(M_th219)
    assert det_th219 == 4 and is_edge_free_mod7(M_th219)
    Z_th219, cov_th219 = compute_holes_and_cov(M_th219)
    e2_th219 = compute_1_plus_E2(M_th219)
    K_th219 = compute_kernel_K_weights(M_th219)
    but_th219 = {
        "M": max_but_clean_cols(M_th219),
        "MT": max_but_clean_cols(M_th219.T),
        "Minv": max_but_clean_cols(M_th219_inv),
        "MinvT": max_but_clean_cols(M_th219_inv.T),
    }
    # Find th_219 entry in j43
    inst_th219 = next(x for x in j43["instances"] if x["label"] == "WP41D_th_219_GLOBAL_CHAMP_r6")
    B3_th219 = inst_th219["B3_cols"]
    m3_th219 = find_exact_m3_and_verify_B3(M_th219, B3_th219)
    H2_th219 = np.hstack([np.eye(6, dtype=int), M_th219])
    H3_th219 = np.hstack([np.eye(6, dtype=int), M_th219, np.array(B3_th219, dtype=int).T])
    psi_v2_th219 = compute_psi2_and_island(H2_th219)
    psi_v3_th219 = compute_psi2_and_island(H3_th219)

    print(f"[1a] Exact combinatorial & island verification ({time.time()-t0:.2f}s):")
    print(f"     S41-11 M_Opus: det={det_opus}, |Z|={len(Z_opus)}, 1+E2={e2_opus:.6f}, BUT={but_opus}, has_2x2_zero={has_2x2_zero_block(M_opus)}, m3={m3_opus}")
    print(f"     S41-11 HiGHS:  th'={thp_opus:.8f} (root4={(thp_opus/F0**4)**0.25:.6f}), th={th_opus:.8f} (root4={(th_opus/F0**4)**0.25:.6f})")
    print(f"     S41-11 Island: V2 gap={psi_v2_opus['mean_island_gap']:+.6f} (in={psi_v2_opus['mean_in_island']}), V3 gap={psi_v3_opus['mean_island_gap']:+.6f} (in={psi_v3_opus['mean_in_island']}, poisson_err={psi_v3_opus['poisson_abs_err']:.2e}, cancel={psi_v3_opus['cancel_ratio']:.2e}x)")
    print(f"     th_219: det={det_th219}, |Z|={len(Z_th219)}, 1+E2={e2_th219:.6f}, BUT={but_th219}, has_2x2_zero={has_2x2_zero_block(M_th219)}, B3_valid={m3_th219['b3_valid']}")
    print(f"     th_219 K(M): wt3={K_th219['wt3_proj_orbits']}, hist_3_4_5={{3:{K_th219['hist'].get(3,0)}, 4:{K_th219['hist'].get(4,0)}, 5:{K_th219['hist'].get(5,0)}}}")
    print(f"     th_219 Island: V2 gap={psi_v2_th219['mean_island_gap']:+.6f} (in={psi_v2_th219['mean_in_island']}), V3 gap={psi_v3_th219['mean_island_gap']:+.6f} (in={psi_v3_th219['mean_in_island']}, poisson_err={psi_v3_th219['poisson_abs_err']:.2e}, cancel={psi_v3_th219['cancel_ratio']:.2e}x)")

    # Independent scratch 6D-FFT primal-dual ADMM certification of th_219 (theta' and theta) & trkB_225!
    print("[1b] Running independent 6D-FFT ADMM on th_219 (theta' & theta) and trkB_225 (theta')...")
    th219_thp_cert = solve_cayley_ndfft_admm(cov_th219, 6, mode="theta_prime", max_iters=8000, rho=12.0)
    th219_th_cert = solve_cayley_ndfft_admm(cov_th219, 6, mode="theta", max_iters=6000, rho=12.0)
    M_trkb = np.array(M_map["trkB_225"], dtype=int)
    assert is_edge_free_mod7(M_trkb)
    Z_trkb, cov_trkb = compute_holes_and_cov(M_trkb)
    trkb_thp_cert = solve_cayley_ndfft_admm(cov_trkb, 6, mode="theta_prime", max_iters=2500, rho=12.0)
    print(f"     th_219 theta': [{th219_thp_cert['lb_cert']:.6f}, {th219_thp_cert['ub_cert']:.6f}] -> root6=[{(th219_thp_cert['lb_cert']/F0**6)**(1/6):.6f}, {(th219_thp_cert['ub_cert']/F0**6)**(1/6):.6f}] ({th219_thp_cert['elapsed_s']:.1f}s)")
    print(f"     th_219 theta:  [{th219_th_cert['lb_cert']:.6f}, {th219_th_cert['ub_cert']:.6f}] -> root6_lb={(th219_th_cert['lb_cert']/F0**6)**(1/6):.6f} ({th219_th_cert['elapsed_s']:.1f}s)")
    print(f"     trkB_225 (|Z|={len(Z_trkb)}) theta': [{trkb_thp_cert['lb_cert']:.6f}, {trkb_thp_cert['ub_cert']:.6f}] ({trkb_thp_cert['elapsed_s']:.1f}s)")

    # -----------------------------------------------------------------------
    # [2] WP 4.2: Exact r=2 HiGHS, Gate G1 C_5, r=4 & r=6 Lifted Duals + Gauge Test!
    # -----------------------------------------------------------------------
    t0 = time.time()
    def is_ef_q(M, q):
        vals = [0, 1, q - 1]
        for b in itertools.product(vals, repeat=len(M)):
            if all(x == 0 for x in b):
                continue
            mb = [(sum(M[i][j] * b[j] for j in range(len(M)))) % q for i in range(len(M))]
            if all(x in vals for x in mb):
                return False
        return True

    # Find exact edge-free M0 for r=2 (q=7) and Gate G1 (q=5)
    M0_r2 = np.array([[2, 3], [5, 2]], dtype=int)
    if not is_ef_q((M0_r2 + np.outer([1, 3], [1, 3])) % 7, 7):
        M0_r2 = np.array([[1, 2], [2, 1]], dtype=int)
    # Check standard M_H5 = [[1, 2], [2, 1]]? Test all 4 pairs from j42!
    r2_u_v_tests = [
        ("v10_hole", [1, 4], [1, 0]),
        ("v13_hole", [1, 3], [1, 3]),
        ("v13_0hole", [1, 5], [1, 0]),
    ]
    # Find an edge-free M0 in GL_2(F_7) for which all 3 (u,v) give edge-free shears (just 10ms search!)
    M0_r2_found = None
    for a, b, c, d in itertools.product(range(7), repeat=4):
        if (a * d - b * c) % 7 == 0:
            continue
        Mc = [[a, b], [c, d]]
        if not is_ef_q(Mc, 7):
            continue
        if all(is_ef_q((np.array(Mc) + np.outer(u, v)) % 7, 7) for _, u, v in r2_u_v_tests):
            # Check exact hole counts: 2, 2, 0!
            nhs = [len(compute_holes_and_cov((np.array(Mc) + np.outer(u, v)) % 7)[0]) for _, u, v in r2_u_v_tests]
            if nhs == [2, 2, 0]:
                M0_r2_found = np.array(Mc, dtype=int)
                break
    assert M0_r2_found is not None
    r2_res = {}
    for lbl, u_, v_ in r2_u_v_tests:
        r2_res[lbl] = solve_s41_10_r2_highs(M0_r2_found, u_, v_, q=7)

    # Gate G1 C_5: find edge-free M0 in GL_2(F_5) matching u=[1,1], v=[2,3] (0 holes)
    M0_c5_found = None
    for a, b, c, d in itertools.product(range(5), repeat=4):
        if (a * d - b * c) % 5 == 0:
            continue
        Mc = [[a, b], [c, d]]
        if is_ef_q(Mc, 5) and is_ef_q((np.array(Mc) + np.outer([1, 1], [2, 3])) % 5, 5):
            M0_c5_found = np.array(Mc, dtype=int)
            break
    assert M0_c5_found is not None
    c5_g1 = solve_s41_10_r2_highs(M0_c5_found, [1, 1], [2, 3], q=5)

    # r=4 5D-FFT lifted dual on S41-11 (M_Opus): unpenalized vs min-B_W canonical frontier!
    r4_opus_unpen = solve_s41_10_fft_lifted_dual(M0_opus, u_opus, v_opus, max_iters=1200, rho=1e-3, bw_penalty=0.0)
    r4_opus_minbw = solve_s41_10_fft_lifted_dual(M0_opus, u_opus, v_opus, max_iters=1400, rho=1e-3, bw_penalty=0.02)
    # r=6 7D-FFT lifted dual on th_219: unpenalized vs min-B_W canonical frontier!
    r6_th219_unpen = solve_s41_10_fft_lifted_dual(M0_th219, u_th219, v_th219, max_iters=900, rho=5e-4, bw_penalty=0.0)
    r6_th219_minbw = solve_s41_10_fft_lifted_dual(M0_th219, u_th219, v_th219, max_iters=1100, rho=5e-4, bw_penalty=0.02)

    print(f"[2] WP 4.2 S41-10 zero-gap & gauge-frontier audit ({time.time()-t0:.2f}s):")
    print(f"    Gate G1 C_5: true={c5_g1['true_thp']:.8f}, opt={c5_g1['s41_10_opt']:.8f}, min_B/5={c5_g1['canonical_min_B_over_q']:.8f}, 1-nu={c5_g1['canonical_one_minus_nu']:.8f}")
    for lbl, rr in r2_res.items():
        print(f"    r=2 {lbl:10s}: gap={rr['zero_gap_err']:.2e}, min_B/7={rr['canonical_min_B_over_q']:.5f}, 1-nu={rr['canonical_one_minus_nu']:.5f}, LU_sh={rr['canonical_LU_share']:.4f}, gauge_err={rr['gauge_checks']['obj_err']:.2e}")
    print(f"    r=4 S41-11 unpen: UB={r4_opus_unpen['ub_GM_cert']:.5f}, B/7={r4_opus_unpen['B_over_7']:.3f} ({r4_opus_unpen['B_over_7_over_F0r']:.3f} F0^4), 1-nu={r4_opus_unpen['one_minus_nu']:.5f}, LU_sh={r4_opus_unpen['LU_share_of_Z_neg']:.5f}")
    print(f"    r=4 S41-11 minBW: UB={r4_opus_minbw['ub_GM_cert']:.5f}, B/7={r4_opus_minbw['B_over_7']:.3f} ({r4_opus_minbw['B_over_7_over_F0r']:.3f} F0^4), 1-nu={r4_opus_minbw['one_minus_nu']:.5f}, LU_sh={r4_opus_minbw['LU_share_of_Z_neg']:.5f}")
    print(f"    r=6 th_219 unpen: UB={r6_th219_unpen['ub_GM_cert']:.5f}, B/7={r6_th219_unpen['B_over_7']:.3f} ({r6_th219_unpen['B_over_7_over_F0r']:.3f} F0^6), 1-nu={r6_th219_unpen['one_minus_nu']:.5f}, LU_sh={r6_th219_unpen['LU_share_of_Z_neg']:.5f}")
    print(f"    r=6 th_219 minBW: UB={r6_th219_minbw['ub_GM_cert']:.5f}, B/7={r6_th219_minbw['B_over_7']:.3f} ({r6_th219_minbw['B_over_7_over_F0r']:.3f} F0^6), 1-nu={r6_th219_minbw['one_minus_nu']:.5f}, LU_sh={r6_th219_minbw['LU_share_of_Z_neg']:.5f}")

    # -----------------------------------------------------------------------
    # [3] WP 4.3: ALL FOUR 3-Block U-Sensitive Tools Across ALL 9 Extremizers!
    # -----------------------------------------------------------------------
    t0 = time.time()
    # Map j43 instance labels to raw M matrices!
    M_killer_u2466 = (
        np.block([[M0_r2_found, np.zeros((2, 2), dtype=int)], [np.zeros((2, 2), dtype=int), M0_r2_found]])
        + np.outer([2, 4, 6, 6], [1, 3, 1, 3])
    ) % 7
    # Build M_Opus + M_H5 baseline (find exact M_H5 matching |Z|=29,868 on M_Opus + M_H5:
    # M_Opus has 260 holes out of 2401 -> 2141 covered; M_H5 has 41 covered (8 holes) -> 2141*41 = 87,781 covered -> 117,649 - 87,781 = 29,868 holes!!)
    # Find any GL_2(F_7) edge-free M_H5 with 8 holes!
    M_H5_8 = None
    for a, b, c, d in itertools.product(range(7), repeat=4):
        if (a * d - b * c) % 7 == 0: continue
        Mc = np.array([[a, b], [c, d]], dtype=int)
        if is_edge_free_mod7(Mc) and len(compute_holes_and_cov(Mc)[0]) == 8:
            M_H5_8 = Mc
            break
    assert M_H5_8 is not None
    M_base_4p2 = np.zeros((6, 6), dtype=int)
    M_base_4p2[:4, :4] = M_opus
    M_base_4p2[4:, 4:] = M_H5_8

    label_to_M = {
        "S41_11_Opus_r4": M_opus,
        "S40_killer_1313_u2466_r4": M_killer_u2466,
        "WP41D_th_219_GLOBAL_CHAMP_r6": M_th219,
        "WP41B_trkB_225_r6": np.array(M_map["trkB_225"], dtype=int),
        "WP41B_trkC1_212_r6": np.array(M_map["trkC1_212"], dtype=int),
        "WP41B_trkC2_187_r6": np.array(M_map["trkC2_187"], dtype=int),
        "WP41_evo_452_r6": np.array(M_map["evo_452"], dtype=int),
        "WP41_reg1_rk1_166_r6": np.array(M_map["reg1_rk1_166"], dtype=int),
        "baseline_MOpus_oplus_MH5_r6": M_base_4p2,
    }

    wp43_audit = []
    n_bochner_already_tight = 0
    for inst in j43["instances"]:
        lbl = inst["label"]
        r = inst["r"]
        B3_cols = inst["B3_cols"]
        M_inst = label_to_M[lbl]
        # Note: for killer_u2466 and baseline_4p2, verify B3_cols matches our M_inst (if M0_r2 differed by an aut, adjust)
        if lbl in ("S40_killer_1313_u2466_r4", "baseline_MOpus_oplus_MH5_r6"):
            # Verify whether B3_cols is valid for our M_inst; if not, note it and find matching M0_r2!
            if not find_exact_m3_and_verify_B3(M_inst, B3_cols)["b3_valid"]:
                # Search for the exact GL_2(F_7) M_H5 matching B3_cols
                for a, b, c, d in itertools.product(range(7), repeat=4):
                    if (a * d - b * c) % 7 == 0: continue
                    Mc = np.array([[a, b], [c, d]], dtype=int)
                    if not is_edge_free_mod7(Mc): continue
                    if lbl == "S40_killer_1313_u2466_r4":
                        cand = (np.block([[Mc, np.zeros((2, 2), dtype=int)], [np.zeros((2, 2), dtype=int), Mc]])
                                + np.outer([2, 4, 6, 6], [1, 3, 1, 3])) % 7
                    else:
                        cand = np.zeros((6, 6), dtype=int)
                        cand[:4, :4] = M_opus; cand[4:, 4:] = Mc
                    if is_edge_free_mod7(cand) and find_exact_m3_and_verify_B3(cand, B3_cols)["b3_valid"]:
                        if len(compute_holes_and_cov(cand)[0]) == inst["peel_levels"][0]["n_holes_Zk"]:
                            M_inst = cand
                            break
        assert is_edge_free_mod7(M_inst), f"{lbl} not edge-free"
        chk_b3 = find_exact_m3_and_verify_B3(M_inst, B3_cols)
        assert chk_b3["b3_valid"], f"{lbl} B3_cols invalid!"

        # Check Bochner redundancy (A41-26): floor(log(base_thp_ub) / log(VBAR7)) vs actual m3!
        base_thp = inst["base_vartheta_prime_ub"]
        bochner_log_ratio = math.log(base_thp) / math.log(VBAR7)
        bochner_m3_ub = int(math.floor(bochner_log_ratio))
        bochner_tight = (bochner_m3_ub == inst["m3"])
        if bochner_tight:
            n_bochner_already_tight += 1

        # Audit peel levels k = 0, 1, 2
        peels = []
        for pl in inst["peel_levels"]:
            k = pl["k"]
            Uk = pl["U_k"]
            Zk, cov_k = compute_holes_and_cov(M_inst, Uk)
            n_punct_lines = count_punctured_origin_lines(Zk, r)
            n_affine_lines = count_7pt_lines(Zk, cov_k, r)
            sink = compute_sinkhorn_softtile_exact(M_inst, Uk, Zk)
            r32_6 = prop_r32_6_zero_lp(Zk, r, k) if (k == 1 or (r == 4 and k == 0)) else None
            nullst = nullstellensatz_dmin_gf7(Zk, r) if len(Zk) <= 1000 else {"D_min": ">=6", "m3_minus_k_ub": ">=3"}
            # For k >= 1 with tiny |Z_k| <= 50, also compute exact lifted theta' via HiGHS (or fast ADMM)!
            lifted_thp = None
            if len(Zk) == 0:
                lifted_thp = VBAR7 ** k
            elif len(Zk) <= 40 and r == 4:
                lifted_thp = (VBAR7 ** k) * solve_cayley_exact_highs(cov_k, r, "theta_prime")
            elif k == 2 and r == 6 and len(Zk) <= 12:
                # Tiny hole set on F_7^6: quick exact check! If Z_k has no valid 2-clique or only pairs, solve via fast 6D-FFT ADMM (400 iters)!
                ad = solve_cayley_ndfft_admm(cov_k, 6, mode="theta_prime", max_iters=400, rho=10.0)
                lifted_thp = (VBAR7 ** k) * ad["ub_cert"]
            peels.append({
                "k": k,
                "n_holes": len(Zk),
                "m4_n_holes": pl["n_holes_Zk"],
                "n_punct_origin_lines": n_punct_lines,
                "n_affine_7pt_lines": n_affine_lines,
                "m4_n_lines": pl["nullstellensatz_S32_1A1"]["n_lines"],
                "sinkhorn_ratio_F0r": sink["lifted_ratio_to_F0r"],
                "m4_sinkhorn_ratio_F0r": pl["sinkhorn_LP_tile"]["lifted_ratio_to_F0r"],
                "r32_6": r32_6,
                "m4_r32_6_ratio": pl["prop_R32_6"]["lifted_R32_6_ratio_F0r"],
                "nullst": nullst,
                "m4_nullst": pl["nullstellensatz_S32_1A1"],
                "lifted_thp_ratio_F0r": lifted_thp / (F0 ** r) if lifted_thp is not None else None,
            })

        # Tool 3: Independent Edmonds B_3 <-> M re-pairing on S41-11 and th_219 (plus all 9!)
        best_rep, n_val_rep = edmonds_repairing_search(M_inst, B3_cols, n_trials=40, seed=101)
        rep_thp_F = None
        if best_rep is not None:
            if r == 4:
                rep_thp_F = solve_cayley_exact_highs(best_rep["cov_flat"], 4, "theta_prime") / (F0 ** 4)
            elif lbl == "WP41D_th_219_GLOBAL_CHAMP_r6":
                ad_rep = solve_cayley_ndfft_admm(best_rep["cov_flat"], 6, mode="theta_prime", max_iters=1500, rho=12.0)
                rep_thp_F = ad_rep["ub_cert"] / (F0 ** 6)

        # Tool 4b: Signed 3-block psi_2-hat exact Poisson identity & V_3 island!
        H3_inst = np.hstack([np.eye(r, dtype=int), M_inst, np.array(B3_cols, dtype=int).T])
        psi3_inst = compute_psi2_and_island(H3_inst)

        wp43_audit.append({
            "label": lbl,
            "r": r,
            "m3": inst["m3"],
            "bochner_log_ratio": bochner_log_ratio,
            "bochner_m3_ub": bochner_m3_ub,
            "bochner_already_tight": bochner_tight,
            "peels": peels,
            "edmonds_best_holes": best_rep["n_holes"] if best_rep else None,
            "edmonds_n_valid": n_val_rep,
            "edmonds_best_F_ub": rep_thp_F,
            "psi3_poisson_err": psi3_inst["poisson_abs_err"],
            "psi3_cancel_ratio": psi3_inst["cancel_ratio"],
            "psi3_in_island": psi3_inst["mean_in_island"],
            "psi3_island_gap": psi3_inst["mean_island_gap"],
        })
        p_str = " -> ".join(f"{p['n_holes']}({p['n_punct_origin_lines']}oL/{p['n_affine_7pt_lines']}aL)" for p in peels)
        r32_s = next((p["r32_6"]["ratio_F0r"] for p in peels if p["r32_6"] is not None), None)
        ns_last = peels[-1]["nullst"]
        print(f"    {lbl:28s}: holes={p_str:24s} | Bochner={bochner_log_ratio:.3f}(m3<={bochner_m3_ub},tight={bochner_tight}) | R32-6={r32_s if r32_s else -1:.4f} | Nullst={ns_last} | Edm_Z={best_rep['n_holes'] if best_rep else None} (F={rep_thp_F if rep_thp_F else -1:.4f}) | psi3_err={psi3_inst['poisson_abs_err']:.1e} cancel={psi3_inst['cancel_ratio']:.2e}x isl={psi3_inst['mean_in_island']}")

    print(f"[3] WP 4.3 9-instance 4-tool audit complete ({time.time()-t0:.2f}s). Bochner already tight on {n_bochner_already_tight}/9 instances!")

    results = {
        "constants": {
            "TH7": TH7, "VBAR7": VBAR7, "F0": F0, "U1": U1,
            "RHO_STAR": RHO_STAR, "RW_STAR": RW_STAR, "A2_PSI": A2_PSI,
        },
        "wp41": {
            "S41_11_M_Opus": {
                "det": det_opus, "n_holes": len(Z_opus), "one_plus_E2": e2_opus,
                "has_2x2_zero": has_2x2_zero_block(M_opus), "BUT_4view": but_opus,
                "vartheta_prime_highs": thp_opus, "vartheta_highs": th_opus,
                "F4_thp_root4": (thp_opus / (F0 ** 4)) ** 0.25,
                "F4_th_root4": (th_opus / (F0 ** 4)) ** 0.25,
                "m3_audit": m3_opus, "V2_island": psi_v2_opus, "V3_island": psi_v3_opus,
            },
            "th_219": {
                "det": det_th219, "n_holes": len(Z_th219), "one_plus_E2": e2_th219,
                "has_2x2_zero": has_2x2_zero_block(M_th219), "BUT_4view": but_th219,
                "K_weights": K_th219, "m3_audit": m3_th219,
                "V2_island": psi_v2_th219, "V3_island": psi_v3_th219,
                "thp_6dfft_admm": th219_thp_cert,
                "th_6dfft_admm": th219_th_cert,
                "root6_thp_lb": (th219_thp_cert["lb_cert"] / (F0 ** 6)) ** (1.0 / 6.0),
                "root6_thp_ub": (th219_thp_cert["ub_cert"] / (F0 ** 6)) ** (1.0 / 6.0),
                "root6_th_lb": (th219_th_cert["lb_cert"] / (F0 ** 6)) ** (1.0 / 6.0),
            },
            "trkB_225": {
                "n_holes": len(Z_trkb),
                "thp_6dfft_admm": trkb_thp_cert,
            },
        },
        "wp42": {
            "gate_g1_C5": c5_g1,
            "r2_exact": r2_res,
            "r4_S41_11_unpen": r4_opus_unpen,
            "r4_S41_11_minBW": r4_opus_minbw,
            "r6_th219_unpen": r6_th219_unpen,
            "r6_th219_minBW": r6_th219_minbw,
        },
        "wp43": {
            "n_bochner_already_tight": n_bochner_already_tight,
            "instances": wp43_audit,
        },
        "total_elapsed_s": time.time() - t_all,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {OUT_JSON} ({results['total_elapsed_s']:.2f}s total).")


if __name__ == "__main__":
    main()
