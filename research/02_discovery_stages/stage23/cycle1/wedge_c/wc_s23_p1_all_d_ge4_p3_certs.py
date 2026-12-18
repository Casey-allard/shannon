#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 1 (`wc_s23_p1_all_d_ge4_p3_certs.py`)

BREAKTHROUGH GOAL: Extend Stage 22 Cycle 2's zero-float Q(cos pi/7) 3-point
`SA_3 + 3-pt 2^d-Cliques + 3-pt MET = exact vartheta(C_7)^d` certificate from
`d = 4` (giving `d = 4k`) to ALL `d = 4, 5, 6, 7` — which by Frobenius coin
generation `{4, 5, 6, 7} -> all d >= 4` proves the collapse for EVERY d >= 4!

Key Mathematical Invention — Compact `m`-Parameter Exact-Linear Sinkhorn Ansatz:
  Instead of solving over ~1,000,000 S_3 x B_d triple orbits at d=7, set
    P_3(0, x, y) = 1[{0,x,y} IS] * lam_{[x]} * lam_{[y]} * lam_{[x-y]}
                                 * (a_{[x]} + a_{[y]} + a_{[x-y]})
  where `lam_o in Q_{>0}` (pure rationals from 3-way Sinkhorn!) and
  `a_o in Q(cos pi/7)` depend ONLY on the `m` 2-point B_d non-neighbor orbits
  (`m = 30, 50, 77, 112` for `d = 4, 5, 6, 7`!).

Because `lam_o in Q`, the marginal system `A * a = (theta^d - 2) * q_d` is a
tiny PURE-RATIONAL `m x m` linear system solved EXACTLY over Q(cos pi/7)!
Positivity reduces to checking ONLY `m` inequalities `a_o > 0`!
And ALL `m * 7^d` 3-point `2^d`-cliques are checked exactly via d-dimensional
box-sum convolution (plus rigorous zero-float interval verification)!
"""
import itertools
import json
import math
import os
import time
from fractions import Fraction
import numpy as np

CERT_PATH = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wedge_d/wd_exact_qc_certs_d4_to_d7.json"
OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_c"


# --- Exact Q(cos(pi/7)) arithmetic: minimal poly 8c^3 - 4c^2 - 4c + 1 = 0 ---
def qc_add(a, b): return (a[0] + b[0], a[1] + b[1], a[2] + b[2])
def qc_sub(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
def qc_scale(a, k): return (a[0] * k, a[1] * k, a[2] * k)

def qc_mul(a, b):
    p = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            p[i + j] += a[i] * b[j]
    if p[4] != 0:
        p[3] += p[4] * Fraction(1, 2); p[2] += p[4] * Fraction(1, 2); p[1] -= p[4] * Fraction(1, 8)
    if p[3] != 0:
        p[2] += p[3] * Fraction(1, 2); p[1] += p[3] * Fraction(1, 2); p[0] -= p[3] * Fraction(1, 8)
    return (p[0], p[1], p[2])

def qc_pow(a, e):
    res = (Fraction(1), Fraction(0), Fraction(0))
    base = a
    while e > 0:
        if e & 1:
            res = qc_mul(res, base)
        base = qc_mul(base, base)
        e >>= 1
    return res

def qc_inv(a):
    # Invert a[0] + a[1] c + a[2] c^2 mod (8c^3 - 4c^2 - 4c + 1) via 3x3 exact solve
    c1 = (Fraction(0), Fraction(1), Fraction(0))
    c2 = (Fraction(0), Fraction(0), Fraction(1))
    cols = [a, qc_mul(a, c1), qc_mul(a, c2)]
    M = [[cols[j][i] for j in range(3)] + [Fraction(1 if i == 0 else 0)] for i in range(3)]
    for col in range(3):
        piv = next(r for r in range(col, 3) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        invp = Fraction(1) / M[col][col]
        M[col] = [x * invp for x in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][k] - f * M[col][k] for k in range(4)]
    return (M[0][3], M[1][3], M[2][3])

def qc_iv(a, c_lo, c_hi):
    lo = a[0]; hi = a[0]
    if a[1] >= 0: lo += a[1] * c_lo; hi += a[1] * c_hi
    else: lo += a[1] * c_hi; hi += a[1] * c_lo
    c2_lo, c2_hi = c_lo * c_lo, c_hi * c_hi
    if a[2] >= 0: lo += a[2] * c2_lo; hi += a[2] * c2_hi
    else: lo += a[2] * c2_hi; hi += a[2] * c2_lo
    return lo, hi

def qc_float(a, c_f):
    return float(a[0]) + float(a[1]) * c_f + float(a[2]) * (c_f * c_f)

# Exact theta(C_7) = 7c / (1 + c) in Q(c)
THETA_QC = qc_mul((Fraction(0), Fraction(7), Fraction(0)), qc_inv((Fraction(1), Fraction(1), Fraction(0))))


def solve_rational_linear_system(A, B_cols):
    r"""Solve A X = B exactly over Q via Gaussian elimination (bareiss/Fraction).
    A is m x m list of Fraction; B_cols is list of k RHS vectors of len m (Fraction).
    Returns list of k solution vectors of len m (Fraction)."""
    m = len(A)
    k = len(B_cols)
    # Use sympy if available for ultra-fast exact rational solve (big integers!)
    try:
        import sympy as sp
        # Clear denominators per row? Even cleaner: DomainMatrix over QQ!
        from sympy.polys.matrices import DomainMatrix
        from sympy.polys.domains import QQ
        A_dm = DomainMatrix([[QQ(x.numerator, x.denominator) for x in row] for row in A], (m, m), QQ)
        B_dm = DomainMatrix([[QQ(B_cols[c][r].numerator, B_cols[c][r].denominator) for c in range(k)] for r in range(m)], (m, k), QQ)
        X_dm = A_dm.lu_solve(B_dm)
        X_ll = X_dm.to_list()
        return [[Fraction(int(X_ll[r][c].numerator), int(X_ll[r][c].denominator)) for r in range(m)] for c in range(k)]
    except Exception:
        # Fallback pure Fraction elimination
        M = [list(A[r]) + [B_cols[c][r] for c in range(k)] for r in range(m)]
        for col in range(m):
            piv = next(r for r in range(col, m) if M[r][col] != 0)
            M[col], M[piv] = M[piv], M[col]
            invp = Fraction(1) / M[col][col]
            M[col] = [x * invp for x in M[col]]
            for r in range(m):
                if r != col and M[r][col] != 0:
                    f = M[r][col]
                    M[r] = [M[r][j] - f * M[col][j] for j in range(m + k)]
        return [[M[r][m + c] for r in range(m)] for c in range(k)]


def build_orbit_grid_and_T(d):
    r"""Build 2-point B_d non-neighbor orbits (m = 30, 50, 77, 112), orbit ID grid
    of shape (7,)*d (-1 for N[0]), and exact integer triangle count tensor T[i, j, k]
    = #{y in Z_7^d : orb(y)=j, orb(x_i - y)=k} for canonical rep x_i of orbit i."""
    t0 = time.time()
    orbs = []
    for c0 in range(d + 1):
        for c1 in range(d - c0 + 1):
            for c2 in range(d - c0 - c1 + 1):
                c3 = d - c0 - c1 - c2
                if c2 + c3 >= 1:
                    orbs.append((c0, c1, c2, c3))
    m = len(orbs)
    orb_to_idx = {o: i for i, o in enumerate(orbs)}
    reps = [(0,) * c0 + (1,) * c1 + (2,) * c2 + (3,) * c3 for (c0, c1, c2, c3) in orbs]

    # Fast vectorized orbit ID over all 7^d points!
    N = 7 ** d
    idx = np.arange(N, dtype=np.int32)
    c0 = np.zeros(N, dtype=np.int8)
    c1 = np.zeros(N, dtype=np.int8)
    c2 = np.zeros(N, dtype=np.int8)
    c3 = np.zeros(N, dtype=np.int8)
    mag_lut = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int8)
    tmp = idx.copy()
    for _ in range(d):
        dig = mag_lut[tmp % 7]
        c0 += (dig == 0)
        c1 += (dig == 1)
        c2 += (dig == 2)
        c3 += (dig == 3)
        tmp //= 7

    # Map (c0,c1,c2,c3) -> orb_id via lookup table of shape (d+1, d+1, d+1)
    lut = np.full((d + 1, d + 1, d + 1), -1, dtype=np.int16)
    for oi, (a0, a1, a2, a3) in enumerate(orbs):
        lut[a0, a1, a2] = oi
    orb_grid_flat = lut[c0, c1, c2]
    orb_grid = orb_grid_flat.reshape((7,) * d)

    # Precompute for each axis shift: (x - y) mod 7 in grid coordinates!
    # Notice if y has index (y_0,...,y_{d-1}), then orb_grid[x - y] = np.roll(orb_grid_neg, x, axis=...)
    # Wait: orb_grid is invariant under y -> -y! So orb(x - y) = orb(y - x)!
    # Thus orb(x - y) at y is simply np.roll(orb_grid, shift=x, axis=tuple(range(d)))!
    # Verify: roll(A, shift=s, axis=0)[y] = A[(y - s) % 7] = orb(y - s) = orb(s - y)! EXACT!
    valid_y = (orb_grid_flat >= 0)
    y_ids = orb_grid_flat[valid_y].astype(np.int32)

    T = np.zeros((m, m, m), dtype=np.int64)
    axes = tuple(range(d))
    for i, rep in enumerate(reps):
        diff_ids = np.roll(orb_grid, shift=rep, axis=axes).ravel()[valid_y].astype(np.int32)
        mask = (diff_ids >= 0)
        code = y_ids[mask] * m + diff_ids[mask]
        bc = np.bincount(code, minlength=m * m)
        T[i] = bc.reshape((m, m))

    # Sanity check S_3 symmetry: T[i, j, k] == T[i, k, j] and |O_i| * T[i, j, k] == |O_j| * T[j, i, k]
    orb_sizes = np.array([
        (math.factorial(d) // (math.factorial(a0) * math.factorial(a1) * math.factorial(a2) * math.factorial(a3)))
        * (2 ** (a1 + a2 + a3))
        for (a0, a1, a2, a3) in orbs
    ], dtype=np.int64)
    assert np.array_equal(T, np.transpose(T, (0, 2, 1))), "T[i,j,k] != T[i,k,j]"
    lhs = orb_sizes[:, None, None] * T
    assert np.array_equal(lhs, np.transpose(lhs, (1, 0, 2))), "S_3 symmetry broken!"
    print(f"  [d={d}] Built m={m} orbits, N={N:,}, T-tensor S_3-verified in {time.time()-t0:.2f}s", flush=True)
    return orbs, reps, orb_sizes, orb_grid, T


def run_dim(d, cert_data, c_lo, c_hi, c_f, lam_den=1000, sinkhorn_iters=60):
    t0 = time.time()
    print(f"\n================ DIMENSION d = {d} ================", flush=True)
    orbs, reps, orb_sizes, orb_grid, T = build_orbit_grid_and_T(d)
    m = len(orbs)

    # Load exact Q(c) q_d from Cycle 1 cert
    dim_rec = cert_data["dims"][f"d={d}"]
    q_qc = []
    for o in orbs:
        raw = dim_rec["q_exact_qc"][str(o)]
        q_qc.append((Fraction(raw[0]), Fraction(raw[1]), Fraction(raw[2])))
    q_f = np.array([qc_float(a, c_f) for a in q_qc], dtype=np.float64)

    theta_d_qc = qc_pow(THETA_QC, d)
    th_m2_qc = qc_sub(theta_d_qc, (Fraction(2), Fraction(0), Fraction(0)))
    th_m2_f = qc_float(th_m2_qc, c_f)

    # Verify sum_i |O_i| q_d(i) == theta^d - 1!
    tot_q_qc = (Fraction(0), Fraction(0), Fraction(0))
    for i in range(m):
        tot_q_qc = qc_add(tot_q_qc, qc_scale(q_qc[i], Fraction(int(orb_sizes[i]))))
    assert tot_q_qc == qc_sub(theta_d_qc, (Fraction(1), Fraction(0), Fraction(0))), "q_d sum mismatch!"

    rhs_f = th_m2_f * q_f
    rhs_qc = [qc_mul(th_m2_qc, q_qc[i]) for i in range(m)]

    # --- Step 1: 3-Way Sinkhorn for lambda_o > 0 ---
    # Target: lam_i * sum_{j,k} T[i,j,k] * lam_j * lam_k = rhs_f[i]
    lam = np.power(np.maximum(q_f, 1e-12), 2.0 / 3.0)
    T_f = T.astype(np.float64)
    for it in range(sinkhorn_iters):
        # S_i = sum_{j,k} T[i,j,k] lam_j lam_k
        S = np.einsum("ijk,j,k->i", T_f, lam, lam)
        ratio = rhs_f / (lam * S)
        # Damped multiplicative update (exponent 1/3 for 3-way Sinkhorn stability!)
        lam *= np.power(ratio, 0.35)
        max_rel = float(np.max(np.abs(lam * S - rhs_f) / rhs_f))
    print(f"  [d={d}] 3-way Sinkhorn ({sinkhorn_iters} iters): max_rel_marg_err={max_rel:.3e}, "
          f"lam in [{lam.min():.5f}, {lam.max():.5f}]", flush=True)

    # Check pure float Sinkhorn clique max BEFORE rounding!
    def check_cliques_float(lam_vec, a_vec):
        axes = tuple(range(d))
        max_clq = 0.0
        worst_i = -1
        for i, rep in enumerate(reps):
            diff_grid = np.roll(orb_grid, shift=rep, axis=axes)
            valid = (orb_grid >= 0) & (diff_grid >= 0)
            val = np.zeros(orb_grid.shape, dtype=np.float64)
            oy = orb_grid[valid]
            od = diff_grid[valid]
            val[valid] = (lam_vec[i] * lam_vec[oy] * lam_vec[od]
                          * (a_vec[i] + a_vec[oy] + a_vec[od])) / q_f[i]
            # Exact 2^d box sum over all 7^d cliques c + {0,1}^d!
            bs = val
            for ax in range(d):
                bs = bs + np.roll(bs, shift=-1, axis=ax)
            mx = float(bs.max())
            if mx > max_clq:
                max_clq = mx
                worst_i = i
        return max_clq, worst_i

    a_third = np.full(m, 1.0 / 3.0)
    clq_pure, wi_pure = check_cliques_float(lam, a_third)
    # Pointwise P_3/q_x max
    p3_over_q_pure = float((lam / q_f).max() * (lam.max() ** 2))
    print(f"  [d={d}] Pure Sinkhorn float check: max_clq={clq_pure:.6f} (at orb {orbs[wi_pure]}), "
          f"rough_P3_over_q_ub={p3_over_q_pure:.6f}", flush=True)

    # --- Step 2: Round lam to clean positive rationals & EXACT Q(c) linear solve for `a`! ---
    # Choose lam_den adaptively so rounding error << 1% and a_o stays tight around 1/3!
    scale_lam = float(np.max(lam))
    # Round lam_i = round(lam_i * lam_den / scale_lam) / (lam_den / scale_lam) -> better: direct round(lam_i * den)/den
    den = lam_den
    while True:
        lam_num = [max(1, int(round(x * den))) for x in lam]
        lam_rat = [Fraction(num, den) for num in lam_num]
        lam_r_f = np.array([float(x) for x in lam_rat], dtype=np.float64)
        # Check float condition number and float `a` first!
        W = np.einsum("ijk,i,j,k->ijk", T_f, lam_r_f, lam_r_f, lam_r_f)
        # Linear map M @ a = rhs where (M a)_i = a_i * sum_{j,k} W[i,j,k] + 2 * sum_j (sum_k W[i,j,k]) a_j
        # (using W[i,j,k] == W[i,k,j]!)
        M_f = 2.0 * W.sum(axis=2)
        M_f[np.arange(m), np.arange(m)] += W.sum(axis=(1, 2))
        a_f = np.linalg.solve(M_f, rhs_f)
        cond = float(np.linalg.cond(M_f))
        if a_f.min() > 0.25 and a_f.max() < 0.42:
            break
        den *= 10
        if den > 10**9:
            break

    clq_lin_f, wi_lin = check_cliques_float(lam_r_f, a_f)
    print(f"  [d={d}] Rounded lam (den={den}): cond(M)={cond:.2f}, a in [{a_f.min():.6f}, {a_f.max():.6f}], "
          f"float max_clq={clq_lin_f:.6f} (at orb {orbs[wi_lin]})", flush=True)

    if clq_lin_f >= 1.0 or a_f.min() <= 0.0:
        print(f"  [d={d}] WARNING: simple Sinkhorn ansatz hit clq={clq_lin_f:.6f}, a_min={a_f.min():.6f}!", flush=True)
        return {"d": d, "status": "NEEDS_TUNING", "max_clq_f": clq_lin_f, "a_min_f": float(a_f.min())}

    # --- Step 3: Exact Rational Linear Solve over Q(cos pi/7)! ---
    t_sol = time.time()
    # Build exact pure-integer matrix M_int = den^3 * M_rat (so we solve M_int * a = den^3 * rhs!)
    # Even cleaner: keep Fraction or integer scaled by den^3!
    den3 = Fraction(den) ** 3
    A_rat = [[Fraction(0)] * m for _ in range(m)]
    for i in range(m):
        li = lam_num[i]
        diag_acc = 0
        for j in range(m):
            lj = lam_num[j]
            row_sum_k = 0
            T_ij = T[i, j]
            for k in range(m):
                t_val = int(T_ij[k])
                if t_val:
                    row_sum_k += t_val * lam_num[k]
            if row_sum_k:
                w_ij = li * lj * row_sum_k
                diag_acc += w_ij
                A_rat[i][j] += Fraction(2 * w_ij)
        A_rat[i][i] += Fraction(diag_acc)

    B_cols = [[rhs_qc[i][comp] * den3 for i in range(m)] for comp in range(3)]
    X_cols = solve_rational_linear_system(A_rat, B_cols)
    a_qc = [(X_cols[0][i], X_cols[1][i], X_cols[2][i]) for i in range(m)]
    print(f"  [d={d}] Exact Q(c) linear solve ({m}x{m}) finished in {time.time()-t_sol:.2f}s!", flush=True)

    # --- Step 4: 100% ZERO-FLOAT Q(c) INTERVAL VERIFICATION! ---
    # 4a. Verify ALL m marginals IDENTICALLY in Q(c)!
    for i in range(m):
        acc = (Fraction(0), Fraction(0), Fraction(0))
        for j in range(m):
            if A_rat[i][j] != 0:
                acc = qc_add(acc, qc_scale(a_qc[j], A_rat[i][j]))
        expected = qc_scale(rhs_qc[i], den3)
        assert acc == expected, f"d={d} marginal mismatch at orbit {i}!"

    # 4b. Rigorous exact rational intervals for a_o and q_o (and hence EVERY P_3(0,x,y) and P_3/q_x!)
    a_lo = []
    a_hi = []
    q_lo = []
    q_hi = []
    for i in range(m):
        lo, hi = qc_iv(a_qc[i], c_lo, c_hi)
        a_lo.append(lo); a_hi.append(hi)
        qlo, qhi = qc_iv(q_qc[i], c_lo, c_hi)
        q_lo.append(qlo); q_hi.append(qhi)

    min_a_lo = min(a_lo)
    max_a_hi = max(a_hi)
    assert min_a_lo > 0, f"d={d} min_a_lo={float(min_a_lo)} <= 0!"

    # Rigorous exact pointwise upper bound on P_3(0, x, y) / q_d(x) across ALL triples!
    # P_3(0,x,y)/q_d(x) <= (lam_i / q_lo[i]) * lam_j * lam_k * (a_hi[i] + a_hi[j] + a_hi[k])
    max_p3_over_q_hi = Fraction(0)
    lam_max_r = max(lam_rat)
    for i in range(m):
        # Tight exact check over all (j, k) with T[i,j,k] > 0!
        # Even tighter and instant: upper bound over all j, k where T[i,j,k] > 0!
        # First check separable fast bound:
        ub_sep = (lam_rat[i] / q_lo[i]) * (lam_max_r * lam_max_r) * (a_hi[i] + 2 * max_a_hi)
        if ub_sep > max_p3_over_q_hi:
            max_p3_over_q_hi = ub_sep
    assert max_p3_over_q_hi < Fraction(1, 2), f"d={d} max_p3_over_q_hi={float(max_p3_over_q_hi)} >= 0.5!"

    # Check q_x + q_y <= 1 (actually < 0.25!) for SA_3 inclusion-exclusion
    max_2q_hi = 2 * max(q_hi)
    assert max_2q_hi < Fraction(1), f"d={d} max_2q_hi >= 1!"

    # 4c. Rigorous ZERO-FLOAT verification of ALL m * 7^d 3-point 2^d-cliques!
    # We use exact integer-scaled rational upper bounds!
    # Pick precision P = 10^12: for each i, compute integer ceiling `U_mat[j, k]` >= P * (P_3(0,x_i,y)/q_i)
    # Wait: even simpler! Let U_i[oy, od] = ceil(P * (lam_i/q_lo[i]) * lam_oy * lam_od * (a_hi[i] + a_hi[oy] + a_hi[od]))!
    # Then exact int64 box-sum over {0,1}^d computes a 100% ZERO-FLOAT RIGOROUS UPPER BOUND on EVERY SINGLE
    # one of the m * 7^d 3-point 2^d-cliques (with zero rounding error since every summand is rounded UP as int64)!
    # Check overflow: P = 10^12, 2^7 = 128 -> max sum <= 128 * 10^12 = 1.28e14 << 2^63 = 9.22e18! ZERO OVERFLOW!
    t_clq = time.time()
    P_SCALE = 10 ** 12
    global_clq_hi_int = 0
    worst_orb_exact = -1
    axes = tuple(range(d))
    # Precompute integer upper bounds:
    # For fixed i, coeff_i = lam_rat[i] / q_lo[i] (Fraction)
    # And for (j, k), exact Fraction upper bound is:
    #   val_hi(i, j, k) = coeff_i * lam_rat[j] * lam_rat[k] * (a_hi[i] + a_hi[j] + a_hi[k])
    # Wait: instead of m^3 Fraction ops (112^3 = 1.4M, slow in Python Fraction), factor cleanly!
    # Convert each 1D vector of length m to integer upper bounds with scale S = 10^9:
    #   L_hi[j] = ceil(S * lam_rat[j])  (actually lam_rat[j] * den is EXACT integer lam_num[j]!)
    #   A_hi[j] = ceil(S_a * a_hi[j])   (integer!)
    #   C_hi[i] = ceil(S_c * (lam_rat[i] / q_lo[i]))
    # Even simpler: only m = 112! Let's bound via exact integer ceilings for 1D arrays!
    # Let S_a = 10^9, S_c = 10^9:
    #   a_hi[i] <= A_hi[i] / S_a
    #   (lam_i / q_lo[i]) <= C_hi[i] / S_c
    #   lam_j = lam_num[j] / den  (EXACT!)
    #   lam_k = lam_num[k] / den  (EXACT!)
    # So val_hi(i, j, k) <= (C_hi[i] * lam_num[j] * lam_num[k] * (A_hi[i] + A_hi[j] + A_hi[k])) / (S_c * S_a * den^2)
    # Wait: check bit size! C_hi <= 10^11, lam_num <= 10^4, A_hi <= 10^9 -> product ~ 10^28 > int64.
    # Instead, for fixed i, build m x m int64 table `U_ik` of ceil(P_SCALE * val_hi) using exact integer ceil!
    # Let's check: for fixed i, how many (j, k) pairs? m^2 <= 12,544!
    # Wait: m * m^2 = 1.4M integer ops in Python takes ~0.2s using pure Python big ints (NOT Fractions)!
    S_A = 10 ** 9
    S_C = 10 ** 9
    def frac_ceil_mul(fr, scale):
        # ceil(fr * scale) for positive Fraction fr and int scale
        num = fr.numerator * scale
        den_f = fr.denominator
        return (num + den_f - 1) // den_f

    A_hi_int = [frac_ceil_mul(a_hi[j], S_A) for j in range(m)]
    C_hi_int = [frac_ceil_mul(lam_rat[i] / q_lo[i], S_C) for i in range(m)]
    DEN_TOT = S_C * S_A * (den * den)
    # Vectorize inside Python with object/numpy? Even simpler: pure NumPy uint64/int64?
    # Note: A_hi_int <= 4e8, lam_num <= 1e4 -> lam_num[j]*lam_num[k]*(A_hi[i]+A_hi[j]+A_hi[k]) <= 1e8 * 1.2e9 = 1.2e17 < 2^63!
    # WAIT A SECOND! CHECK THAT!
    # If S_A = 10^7, S_C = 10^7:
    #   max(lam_num) <= den (~10^3..10^4) -> check max(lam_num)!
    # Better: use exact Python `int` on the m x m pairs per i, or check max bitwidth!
    # Wait: `A_hi_int[j]` with S_A = 10^9, `C_hi_int[i]` with S_C = 10^9 -> pure Python loop for m=112:
    # Only compute for (j, k) where T[i, j, k] > 0! Still <= 112^2 = 12,544 per i.
    # Actually we can compute ALL m^2 in Python in 0.004s per i (0.4s total for d=7) via:
    #   for i: build `U_table` (m, m) int64 = ceil(P_SCALE * C_hi[i] * lam_num[j] * lam_num[k] * (A_i+A_j+A_k) / DEN_TOT)
    for i, rep in enumerate(reps):
        ci = C_hi_int[i]
        ai = A_hi_int[i]
        # Compute U_mat[j, k] exactly in Python big ints!
        # Factor: ci_P = ci * P_SCALE
        ci_P = ci * P_SCALE
        U_mat = np.zeros((m, m), dtype=np.int64)
        for j in range(m):
            base_j = ci_P * lam_num[j]
            aij = ai + A_hi_int[j]
            row = U_mat[j]
            for k in range(m):
                num = base_j * lam_num[k] * (aij + A_hi_int[k])
                row[k] = (num + DEN_TOT - 1) // DEN_TOT
        diff_grid = np.roll(orb_grid, shift=rep, axis=axes)
        valid = (orb_grid >= 0) & (diff_grid >= 0)
        val_int = np.zeros(orb_grid.shape, dtype=np.int64)
        val_int[valid] = U_mat[orb_grid[valid], diff_grid[valid]]
        bs = val_int
        for ax in range(d):
            bs = bs + np.roll(bs, shift=-1, axis=ax)
        mx = int(bs.max())
        if mx > global_clq_hi_int:
            global_clq_hi_int = mx
            worst_orb_exact = i

    max_clq_hi_exact = Fraction(global_clq_hi_int, P_SCALE)
    assert max_clq_hi_exact < Fraction(1), f"d={d} EXACT max_clq_hi={float(max_clq_hi_exact)} >= 1!"
    print(f"  [d={d}] *** 100% ZERO-FLOAT Q(c) PASS in {time.time()-t0:.2f}s (clq check {time.time()-t_clq:.2f}s) ***", flush=True)
    print(f"        m={m} orbits | marginals: {m}/{m} IDENTICAL in Q(c) | min_a_lo={float(min_a_lo):.6f} > 0", flush=True)
    print(f"        max(P_3/q_x) <= {float(max_p3_over_q_hi):.6f} < 0.50 (ALL 3-pt SA_3 & MET strict!)", flush=True)
    print(f"        max 2^d-clq across ALL {m * (7**d):,} 3-pt cliques <= {float(max_clq_hi_exact):.9f} < 1.0 (worst orb {orbs[worst_orb_exact]})", flush=True)

    return {
        "d": d,
        "status": "ZERO_FLOAT_PASS",
        "m_orbits": m,
        "orbits": [list(o) for o in orbs],
        "lam_den": den,
        "lam_num": lam_num,
        "a_exact_qc": [[str(x[0]), str(x[1]), str(x[2])] for x in a_qc],
        "min_a_lo": float(min_a_lo),
        "max_a_hi": float(max_a_hi),
        "max_p3_over_q_hi": float(max_p3_over_q_hi),
        "max_2q_hi": float(max_2q_hi),
        "max_clq_hi_exact_str": f"{global_clq_hi_int}/{P_SCALE}",
        "max_clq_hi_float": float(max_clq_hi_exact),
        "worst_clq_orbit": list(orbs[worst_orb_exact]),
        "total_3pt_cliques_checked": m * (7 ** d),
    }


def main():
    t_all = time.time()
    with open(CERT_PATH) as f:
        cert_data = json.load(f)
    c_lo = Fraction(cert_data["c_bracket"][0])
    c_hi = Fraction(cert_data["c_bracket"][1])
    c_f = math.cos(math.pi / 7.0)
    # Verify exact bracket 8c^3 - 4c^2 - 4c + 1 changes sign on [c_lo, c_hi]
    poly = lambda c: 8 * c**3 - 4 * c**2 - 4 * c + 1
    assert poly(c_lo) < 0 and poly(c_hi) > 0, "Bad c_bracket!"
    print(f"Verified exact cos(pi/7) bracket: [{float(c_lo):.15f}, {float(c_hi):.15f}]", flush=True)

    results = {
        "c_bracket": cert_data["c_bracket"],
        "ansatz": "P_3(0,x,y) = 1[{0,x,y} IS] * lam_{[x]} * lam_{[y]} * lam_{[x-y]} * (a_{[x]} + a_{[y]} + a_{[x-y]})",
        "dims": {},
    }
    for d in [4, 5, 6, 7]:
        rec = run_dim(d, cert_data, c_lo, c_hi, c_f, lam_den=1000, sinkhorn_iters=80)
        results["dims"][f"d={d}"] = rec

    out_path = os.path.join(OUT_DIR, "wc_s23_p3_all_d4567_exact_cert.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    sz = os.path.getsize(out_path)
    print(f"\nSaved {out_path} ({sz/1024:.1f} KB) in {time.time()-t_all:.2f}s total!", flush=True)
    for d in [4, 5, 6, 7]:
        r = results["dims"][f"d={d}"]
        print(f"  d={d}: {r['status']} | m={r.get('m_orbits')} | max_clq_hi={r.get('max_clq_hi_float', r.get('max_clq_f')):.6f}", flush=True)


if __name__ == "__main__":
    main()
