#!/usr/bin/env python3
"""Probe L1B:
  Part 1: Exact minimum polynomial degree D_min(d) over F_p on M_d (calibrated on F_5, then F_7).
  Part 2: Exact Dual-Hyperplane-Constrained F_7^x-Linear Delsarte LP Cascade (d = 5..25).
  Part 3: Zonotope Sumset & Entropy Analysis on S_0 = sum_{j=1}^d {0, v_j} in F_p^r.
"""

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import linprog


# ==============================================================================
# PART 1: Exact Minimum Polynomial Degree D_min(d) over F_p on M_d
# ==============================================================================

def mod_inv(a, p):
    return pow(int(a) % p, p - 2, p)


def gf_rank_and_in_span(A_rows, b_vec, p):
    """Exact Gaussian elimination over F_p to test if b_vec is in row-span(A_rows)?
    Actually we solve A x = b where A has shape (m, n), b has shape (m,).
    Here we want to know if there exists c (len n) such that A @ c == b (mod p).
    """
    m = len(b_vec)
    n = len(A_rows[0]) if m > 0 else 0
    # Augmented matrix M of shape (m, n + 1)
    M = [[int(A_rows[i][j]) % p for j in range(n)] + [int(b_vec[i]) % p] for i in range(m)]
    row = 0
    for col in range(n):
        piv = None
        for r in range(row, m):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[row], M[piv] = M[piv], M[row]
        inv_p = mod_inv(M[row][col], p)
        M[row] = [(val * inv_p) % p for val in M[row]]
        for r in range(m):
            if r != row and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [(M[r][c] - fac * M[row][c]) % p for c in range(n + 1)]
        row += 1
        if row == m:
            break
    # Check consistency: any row with all zeros in 0..n-1 must have 0 in col n
    for r in range(row, m):
        if M[r][n] != 0:
            return False, row
    return True, row


def exact_dmin_unreduced(p, d):
    """Exact brute-force (unreduced) minimum degree D_min(d) over F_p[x_1..x_d]/(x_j^p - x_j)."""
    # Points in F_p^d: origin + (F_p^d \ M_d)
    pts_zero = []
    for vec in itertools.product(range(p), repeat=d):
        if all(x == 0 for x in vec):
            continue
        cls = {min(x, p - x) for x in vec if x != 0}
        if len(cls) >= 2:
            pts_zero.append(vec)
    pts = [tuple([0] * d)] + pts_zero
    b_vec = [1] + [0] * len(pts_zero)

    # Enumerate monomials by total degree D = 0, 1, ..., (p-1)*d
    monoms_by_deg = {}
    for exp in itertools.product(range(p), repeat=d):
        deg = sum(exp)
        monoms_by_deg.setdefault(deg, []).append(exp)

    # Precompute power table
    pow_tab = [[pow(x, e, p) for e in range(p)] for x in range(p)]

    cols = []
    for D in range((p - 1) * d + 1):
        for exp in monoms_by_deg.get(D, []):
            col = []
            for vec in pts:
                val = 1
                for x, e in zip(vec, exp):
                    if e > 0:
                        val = (val * pow_tab[x][e]) % p
                col.append(val)
            cols.append(col)
        # Transpose cols -> A_rows (len(pts) x len(cols))
        A_rows = [[cols[j][i] for j in range(len(cols))] for i in range(len(pts))]
        ok, rk = gf_rank_and_in_span(A_rows, b_vec, p)
        if ok:
            return D
    return (p - 1) * d


def exact_dmin_symmetric(p, d):
    """Exact minimum degree D_min(d) using G_d = (S_d wr {+-1}^d) x F_p^x symmetry.
    Exact whenever d < p (since |G_d| = d! * 2^d * (p-1) is coprime to p).
    """
    assert d < p, f"Maschke requires d < p (got d={d}, p={p})"
    h = (p - 1) // 2
    # Orbit representatives of points in {0} U (F_p^d \ M_d) under G_d
    mult_perms = [[0] + [min((g * c) % p, (-g * c) % p) for c in range(1, h + 1)] for g in range(1, h + 1)]
    combs = list(itertools.combinations_with_replacement(range(h + 1), d))
    visited = set()
    zero_reps = []
    for comb in combs:
        if comb in visited:
            continue
        orb = set()
        for perm in mult_perms:
            orb.add(tuple(sorted(perm[x] for x in comb)))
        visited.update(orb)
        rep = min(orb)
        nz_cls = {c for c in rep if c != 0}
        if len(nz_cls) >= 2:
            zero_reps.append(rep)

    pts = [tuple([0] * d)] + zero_reps
    b_vec = [1] + [0] * len(zero_reps)

    # G_d-invariant basis: monomial symmetric polynomials m_lambda(x_1^2, ..., x_d^2)
    # where lambda_1 >= ... >= lambda_d >= 0, lambda_j in 0..h, and 2*sum(lambda) == 0 mod (p-1)
    # i.e. sum(lambda) == 0 mod h!
    basis_by_deg = {}
    for lam in itertools.combinations_with_replacement(range(h + 1), d):
        s_lam = sum(lam)
        if (2 * s_lam) % (p - 1) != 0:
            continue
        deg = 2 * s_lam
        basis_by_deg.setdefault(deg, []).append(lam)

    pow2_tab = [[pow(x, 2 * e, p) for e in range(h + 1)] for x in range(h + 1)]

    # Evaluate m_lambda(x^2) = sum over distinct permutations of lambda of prod_j x_j^{2*lam_j}
    # For small d <= 6, d! <= 720, direct sum over distinct permutations is instant!
    cols = []
    for D in sorted(basis_by_deg.keys()):
        for lam in basis_by_deg[D]:
            distinct_perms = set(itertools.permutations(lam))
            col = []
            for vec in pts:
                tot = 0
                for perm_lam in distinct_perms:
                    prod = 1
                    for x, e in zip(vec, perm_lam):
                        if e > 0:
                            prod = (prod * pow2_tab[x][e]) % p
                    tot = (tot + prod) % p
                col.append(tot)
            cols.append(col)
        A_rows = [[cols[j][i] for j in range(len(cols))] for i in range(len(pts))]
        ok, rk = gf_rank_and_in_span(A_rows, b_vec, p)
        if ok:
            return D, len(pts), len(cols)
    return (p - 1) * d, len(pts), len(cols)


def run_part1():
    print("=== PART 1: Exact Minimum Polynomial Degree D_min(d) ===")
    res = {"F5": {}, "F7": {}}
    for p, ds_unred, ds_sym in [(5, [2, 3], [1, 2, 3, 4]), (7, [2, 3], [1, 2, 3, 4, 5, 6])]:
        key = f"F{p}"
        for d in ds_sym:
            t0 = time.time()
            d_sym, n_pts, n_basis = exact_dmin_symmetric(p, d)
            entry = {
                "d": d,
                "D_min_sym": d_sym,
                "D_min_over_d": round(d_sym / d, 6),
                "cw_k_ub": d_sym // (p - 1),
                "cw_rate_ub": round(d_sym / ((p - 1) * d), 6),
                "n_orbit_pts": n_pts,
                "n_basis_used": n_basis,
                "time_s": round(time.time() - t0, 3),
            }
            if d in ds_unred:
                d_unred = exact_dmin_unreduced(p, d)
                assert d_unred == d_sym, f"Mismatch at p={p}, d={d}: unred={d_unred}, sym={d_sym}"
                entry["D_min_unreduced_verified"] = d_unred
            res[key][f"d={d}"] = entry
            ver = f" [UNRED VERIFIED={entry['D_min_unreduced_verified']}]" if "D_min_unreduced_verified" in entry else ""
            print(f"  F_{p}^{d}: D_min={d_sym} ({d_sym/d:.4f}*d), CW k <= {d_sym//(p-1)} (rate <= {d_sym/((p-1)*d):.6f}){ver}")
    return res


# ==============================================================================
# PART 2: Exact Dual-Hyperplane-Constrained F_7^x-Linear Delsarte LP Cascade
# ==============================================================================

def build_f7_krawtchouk_float128(d):
    """Build F_7^x-linear Delsarte scheme for dimension d using exact 3-var polynomial
    expansion in longdouble (80-bit extended precision) + exact orthogonality check.
    Actually, for speed and precision on d=5..25, we use exact multinomial/polynomial DP
    in float64 on normalized probabilities (entries in [-1, 1])!
    Wait: let's check if normalized K[i, j] / 7^d has any precision loss via K @ K == 7^d I!
    """
    # Exact Z[u] / (u^3 + u^2 - 2u - 1) arithmetic for d <= 18, and float128 / normalized for d > 18
    # Wait: let's check how fast exact 1D-recurrence / polynomial multiplication is!
    # Character table for F_7 / {+-1}:
    # 0:{0}, 1:{1,6}, 2:{2,5}, 3:{3,4}
    u1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    u2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    u3 = 2.0 * math.cos(6.0 * math.pi / 7.0)
    P = np.array([
        [1.0, 2.0, 2.0, 2.0],
        [1.0, u1, u2, u3],
        [1.0, u2, u3, u1],
        [1.0, u3, u1, u2],
    ], dtype=np.longdouble)

    # Enumerate canonical classes (a, b, c) with a+b+c <= d under cyclic shift of (a, b, c)
    def canon(a, b, c):
        return min((a, b, c), (b, c, a), (c, a, b))

    types = [(a, b, c) for a in range(d + 1) for b in range(d + 1 - a) for c in range(d + 1 - a - b)]
    classes = sorted({canon(*t) for t in types})
    c_idx = {cl: i for i, cl in enumerate(classes)}
    n_cls = len(classes)

    # Compute powers of L_r(x1, x2, x3) = P[r,0] + P[r,1] x1 + P[r,2] x2 + P[r,3] x3
    # Store as dense 3D array of shape (d+1, d+1, d+1) in longdouble!
    # Note: divide L_r by 7.0 so all coefficients stay bounded <= 1!
    # Then multiply back by 7^d at the end (or keep normalized by 7^d!).
    P_norm = P / np.longdouble(7.0)
    pows = []
    for r in range(4):
        arr = np.zeros((d + 1, d + 1, d + 1), dtype=np.longdouble)
        arr[0, 0, 0] = np.longdouble(1.0)
        p_list = [arr]
        for deg in range(1, d + 1):
            prev = p_list[-1]
            nxt = np.zeros((d + 1, d + 1, d + 1), dtype=np.longdouble)
            # nxt[a, b, c] = P_norm[r,0]*prev[a,b,c] + P_norm[r,1]*prev[a-1,b,c] + ...
            nxt += P_norm[r, 0] * prev
            nxt[1:, :, :] += P_norm[r, 1] * prev[:-1, :, :]
            nxt[:, 1:, :] += P_norm[r, 2] * prev[:, :-1, :]
            nxt[:, :, 1:] += P_norm[r, 3] * prev[:, :, :-1]
            p_list.append(nxt)
        pows.append(p_list)

    # Actually, to avoid 3D convolution for each class, compute K_norm[i, j] directly:
    # K_norm[i, j] = (1 / 7^d) * sum_{v in class_i} omega^{<v, u_j>}
    # Notice: coeff of x1^a x2^b x3^c in L_0^{n0} L_1^{n1} L_2^{n2} L_3^{n3} IS
    # the sum over all v of type (a,b,c) of omega^{<v, u_j>}!
    # Even faster: we can build L_0^{n0} L_1^{n1} L_2^{n2} L_3^{n3} incrementally by
    # multiplying by ONE L_r at a time in a DP over (n1, n2, n3) with n1+n2+n3 <= d!
    # WAIT: multiplying an array by L_r is just 4 array additions (O(d^3))!
    # Total number of (n1, n2, n3) states is (d+3 choose 3) ~ 3276 at d=25,
    # Wait: we only need canonical (n1, n2, n3) as columns j!
    # Let's compute dp[n1, n2, n3] = L_0^{d-n1-n2-n3} L_1^{n1} L_2^{n2} L_3^{n3}:
    # Start from n1=0, n2=0, n3=0 -> pows[0][d].
    # Wait: we can't divide by L_0 easily, so build upward:
    # For fixed n0 = d - w: start with pows[0][n0], then branch on n1, n2, n3 with n1+n2+n3 = w!
    # Even simpler: recursion on (n0, n1, n2, n3) starting from (n0, 0, 0, 0) = pows[0][n0]:
    # Total steps = number of tuples (n0, n1, n2, n3) with sum <= d, which is (d+4 choose 4) — too many?
    # No! We only need n0+n1+n2+n3 == d! Fix n0 (0..d), then n1 (0..d-n0), then n2 (0..d-n0-n1), n3 = d-n0-n1-n2!
    # At each step (n0, n1, n2) -> multiply by L_3 (n3 times): just maintain cur_0 = pows[0][n0],
    # multiply by L_1 for n1=0..d-n0, then by L_2 for n2=0..d-n0-n1, then by L_3 for n3=d-n0-n1-n2?
    # Better: fix n0 + n1 = s (actually: outer loop n0=0..d, inner loop n1=0..d-n0: multiply by L_1;
    # inner loop n2=0..d-n0-n1: multiply by L_2; then multiply by L_3 once per step? No, n3 = d-n0-n1-n2 decreases!)
    # So do:
    #   for n0 in 0..d:
    #     A0 = pows[0][n0]
    #     for n1 in 0..d-n0:
    #       if n1 > 0: A1 = mul_L(A1, 1) else: A1 = A0
    #       # Now we need A1 * L_2^{n2} * L_3^{n3} for n2 + n3 = d - n0 - n1
    #       # Just build B_list[k] = A1 * L_2^k for k=0..rem, then multiply B_list[k] by L_3^{rem-k}!
    #       # Total mul_L calls for fixed (n0, n1) with rem = d-n0-n1 is rem + rem*(rem+1)/2 -> O(d^4) calls?
    #       # No! Build C[n2] = A1 * L_2^{n2} * L_3^{rem - n2} in O(rem) calls? No, use:
    #       #   For fixed rem = d - n0 - n1:
    #       #   Keep B[n2] = A1 * L_2^{n2} for n2=0..rem (rem calls),
    #       #   Wait: if we iterate rem = n2 + n3 downward? No, just iterate (n0, n1, n2, n3) by
    #       #   building from n0+n1+n2+n3 = 0..d: NO, we only need degree <= d!
    # Wait: even simpler! Every polynomial has shape (d+1, d+1, d+1), and we only evaluate it at
    # the n_cls canonical points (a, b, c)!
    #Wait: for a FIXED (a, b, c) (row i), what is K[i, j]?!
    # By symmetry of the association scheme:
    #   |O_j| * K[i, j] = |O_i| * K[j, i]!
    # And we can compute K[i, j] via 3-variable FFT? No, FFT is float64.
    # Let's just count: for d <= 25, sum_{n0=0}^d sum_{n1=0}^{d-n0} (d-n0-n1) = (d+3 choose 3) = 3276!
    # If we store cur_2[n2] for a given (n0, n1), we only need to multiply by L_3 (rem - n2) times?
    # NO! Just do:
    #   Let F(n0, n1, n2, n3) = L_0^{n0} L_1^{n1} L_2^{n2} L_3^{n3}.
    #   Start with D3[n3] = L_3^{n3} (already in pows[3]!).
    #   For each n2, multiply? Still 4 loops.
    #   Wait: we only need K[:, j] for canonical j = (a, b, c) with a <= b and a <= c (actually min cyclic shift)!
    #   Wait: if we use FFT of length 32 in 3D? No, at d=25, let's check how fast a single 3D mul_L is!
    #   At d=25, (26, 26, 26) has 17,576 entries. 4 adds = 70k ops = 0.02 ms in NumPy!
    #   Wait: 3276 * 0.02 ms = 0.06 seconds!
    #   AND to avoid O(d^4) mul_L calls, just memoize (n0, n1, n2) -> A012 (only ~3276 states for n0+n1+n2 <= d)
    #   Wait: we don't need n3 loop if we iterate over (n0, n1, n2) with n0+n1+n2 <= d?
    #   NO! Because we need F(n0, n1, n2, n3) ONLY when n0+n1+n2+n3 == d, AND we can get it from
    #   F(n0, n1, n2, n3-1) * L_3!
    #   WAIT A SECOND! Look at the recursion tree of depth d:
    #   There are (d+3 choose 3) leaves (n0, n1, n2, n3) with sum = d.
    #   Each leaf is reached from its parent by ONE mul_L!
    #   - Layer 0: pows[0][n0] for n0=0..d (d+1 arrays)
    #   - Layer 1: mul by L_1 to get (n0, n1) for n0+n1 <= d ((d+2 choose 2) arrays)
    #   - Layer 2: mul by L_2 to get (n0, n1, n2) for n0+n1+n2 <= d ((d+3 choose 3) arrays)
    #   - Layer 3: mul by L_3 to get (n0, n1, n2, n3) with n0+n1+n2+n3 == d!
    #   Wait: for fixed (n0, n1, n2) with rem = d - n0 - n1 - n2, we need mul by L_3^rem!
    #   Instead of multiplying by L_3 rem times for each (n0, n1, n2), do L_3 FIRST (pows[3][n3]),
    #   or notice that the tree of (n0, n1, n2, n3) with n0+n1+n2+n3 <= d has (d+4 choose 4) = 23,751 nodes at d=25!
    #   Wait: if we iterate n3 = 0..d in the OUTER loop, we only need to store (n0, n1, n2) with sum = d - n3!
    #   At d=25, (d+4 choose 4) = 23,751 calls * 0.02 ms = 0.5 seconds!
    #   Even better: we only need the slice a+b+c <= d, and we can restrict to n1 <= n2, n1 <= n3? No, just do DFS!

    def mul_L(arr, r, max_deg):
        nxt = np.zeros_like(arr)
        s = max_deg + 1
        nxt[:s, :s, :s] += P_norm[r, 0] * arr[:s, :s, :s]
        nxt[1:s, :s, :s] += P_norm[r, 1] * arr[:s - 1, :s, :s]
        nxt[:s, 1:s, :s] += P_norm[r, 2] * arr[:s, :s - 1, :s]
        nxt[:s, :s, 1:s] += P_norm[r, 3] * arr[:s, :s, :s - 1]
        return nxt

    # Orbit sizes and canonical class lookup
    cls_arr_a = np.array([cl[0] for cl in classes], dtype=np.int64)
    cls_arr_b = np.array([cl[1] for cl in classes], dtype=np.int64)
    cls_arr_c = np.array([cl[2] for cl in classes], dtype=np.int64)
    # Multiplicity of each canonical class in cyclic orbit (1 if a==b==c else 3)
    cyc_mult = np.array([1 if (cl[0] == cl[1] == cl[2]) else 3 for cl in classes], dtype=np.longdouble)

    # Compute K_norm[i, j] where row i = dual class, col j = primal class
    # Wait: coeff of x1^a x2^b x3^c in F(n0, n1, n2, n3) is:
    #   (1/7^d) * sum_{v of type (a,b,c)} omega^{<v, u>}
    # Summing over the cyclic shifts of (a,b,c) gives cyc_mult[i] * coeff[a,b,c] (since u is averaged over cyclic shifts of (n1,n2,n3)!)
    # Let's be 100% careful: if we average u over the cyclic shifts of (n1,n2,n3), then
    # for a fixed (a,b,c) in class i, the sum over v in class i of omega^{<v, u_j>} is:
    #   sum_{shift of (a,b,c)} coeff[shift(a,b,c)] in F(d-n1-n2-n3, n1, n2, n3)!
    # We don't even have to average u_j! Just sum coeff at the 1 or 3 distinct cyclic shifts of (a,b,c)!
    K_norm = np.zeros((n_cls, n_cls), dtype=np.longdouble)

    # Precompute cyclic shift indices for each class i
    shifts_a, shifts_b, shifts_c = [], [], []
    # Build K_norm column by column via DFS over canonical (n1, n2, n3):
    # Wait: n1 <= n2 and n1 <= n3 (for canonical min cyclic shift, n1 is min(n1,n2,n3)!)
    # Let's check: to build F(n0, n1, n2, n3) for all canonical j:
    # Start from pows[0][n0] (deg = n0).
    # Then multiply by L_1 n1 times (deg = n0+n1), L_2 n2 times (deg = n0+n1+n2), L_3 n3 times (deg = d).
    # Only recurse on n1 <= (d - n0) // 3 (since n1 = min(n1, n2, n3) <= (n1+n2+n3)/3)!
    # That cuts the tree by MORE THAN 3x!
    for n0 in range(d + 1):
        rem0 = d - n0
        A1 = pows[0][n0]
        max_n1 = rem0 // 3
        for n1 in range(max_n1 + 1):
            if n1 > 0:
                A1 = mul_L(A1, 1, n0 + n1)
            rem1 = rem0 - n1
            # Now n2 >= n1 and n3 = rem1 - n2 >= n1 => n2 in [n1, rem1 - n1]
            # Wait: if n1 == n2, we only need n3 >= n1 (always true).
            # Build A2 = A1 * L_2^{n1} first
            A2 = A1
            deg2 = n0 + n1
            for _ in range(n1):
                deg2 += 1
                A2 = mul_L(A2, 2, deg2)
            # Now iterate n2 from n1 to rem1 - n1
            # Wait: we need A2 * L_3^{rem1 - n2}. To avoid inner loop of length rem1-n2,
            # store A2_list[n2] and then propagate L_3 backward from n2 = rem1 - n1 down to n1!
            # WAIT A SECOND!
            # A2_list[n2] has n3 = rem1 - n2.
            # For n2 = rem1 - n1, n3 = n1.
            # We can just do: for each n2, if (n1, n2, rem1 - n2) == canon(n1, n2, rem1 - n2),
            # we need it! Notice: n3 = rem1 - n2 goes from n1 up to rem1 - n1.
            # Actually, even simpler: pre-multiply A2_list[k] = A1 * L_2^{n1 + k} for k = 0..(rem1 - 2*n1),
            # then multiply each by L_3^{n1 + (rem1 - 2*n1 - k)}? Still quadratic in rem1-2*n1.
            # For d <= 25, sum_{n0} sum_{n1 <= rem0/3} (rem1 - 2*n1)^2 / 2:
            # At d = 25, that's only ~14,000 mul_L calls total -> ~0.3s!
            # Let's just do it cleanly!
            n2_max = rem1 - n1
            A2_cur = A2
            for n2 in range(n1, n2_max + 1):
                if n2 > n1:
                    A2_cur = mul_L(A2_cur, 2, n0 + n1 + n2)
                n3 = rem1 - n2
                if canon(n1, n2, n3) != (n1, n2, n3):
                    continue
                j = c_idx[(n1, n2, n3)]
                A3 = A2_cur
                cur_deg = n0 + n1 + n2
                for _ in range(n3):
                    cur_deg += 1
                    A3 = mul_L(A3, 3, cur_deg)
                # Extract column j: for each class i = (a, b, c), sum over distinct cyclic shifts
                v1 = A3[cls_arr_a, cls_arr_b, cls_arr_c]
                v2 = A3[cls_arr_b, cls_arr_c, cls_arr_a]
                v3 = A3[cls_arr_c, cls_arr_a, cls_arr_b]
                # If a==b==c, only count v1 once; else v1+v2+v3
                K_norm[:, j] = np.where(cyc_mult == 1, v1, v1 + v2 + v3)

    # Self-test: K_norm @ K_norm == (1 / 7^d) * I!
    # Wait: K_true = 7^d * K_norm, and K_true @ K_true = 7^d * I => K_norm @ K_norm = 7^{-d} * I!
    # Wait: at d = 25, 7^{-25} ~ 7.5e-22, so check (7^d * K_norm) @ K_norm == I!
    K_f64 = K_norm.astype(np.float64)
    # Build symmetric orthogonal matrix U[i, j] = (K[i, j] / 7^{d/2}) * sqrt(|O_j| / |O_i|)
    # Note: K_norm[i, 0] = |O_i| / 7^d, so |O_j| / |O_i| = K_norm[j, 0] / K_norm[i, 0]!
    orig_idx = c_idx[(0, 0, 0)]
    scale = np.longdouble(7.0) ** (np.longdouble(d) / np.longdouble(2.0))
    sizes_norm = K_norm[:, orig_idx]  # |O_i| / 7^d
    sqrt_sizes = np.sqrt(sizes_norm * (np.longdouble(7.0) ** np.longdouble(d)))  # sqrt(|O_i|)
    ratio_sqrt = np.sqrt(sizes_norm[None, :] / sizes_norm[:, None])
    U_mat = (K_norm * scale * ratio_sqrt).astype(np.float64)
    ortho_err = float(np.max(np.abs(U_mat @ U_mat - np.eye(n_cls))))
    return classes, c_idx, U_mat, sqrt_sizes.astype(np.float64), ortho_err


def run_part2():
    print("\n=== PART 2: Dual-Hyperplane-Constrained F_7^x-Linear Delsarte LP Cascade (d=5..25) ===")
    # Known exact d_max(r): d_max(0)=0, d_max(1)=2, d_max(2)=5, d_max(3)=7, d_max(4)=10, d_max(6)=15, d_max(8)=20
    # Open upper bounds: d_max(5) <= 13, d_max(7) <= 18
    dmax_known = {0: 0, 1: 2, 2: 5, 3: 7, 4: 10, 5: 13, 6: 15, 7: 18, 8: 20}
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    log7_theta = math.log(theta_c7) / math.log(7.0)

    cascade = {}
    targets = {}

    for d in range(5, 26):
        t0 = time.time()
        classes, c_idx, U_mat, sqrt_sizes, ortho_err = build_f7_krawtchouk_float128(d)
        n_cls = len(classes)
        orig_idx = c_idx[(0, 0, 0)]
        # Admissible primal classes: origin OR >= 2 nonzero entries in (a,b,c)
        adm_idx = [j for j, (a, b, c) in enumerate(classes) if (a == 0 and b == 0 and c == 0) or ((a > 0) + (b > 0) + (c > 0) >= 2)]
        free_idx = [j for j in adm_idx if j != orig_idx]

        # Standard 2-point LP_lin(d) in orthogonal variables u_j = A_j / sqrt(|O_j|)
        # Rescale objective by max_c so c_obj lies in [-1, 0] for HiGHS stability up to d=25!
        c_raw = sqrt_sizes[free_idx]
        c_scale = float(np.max(c_raw))
        c_obj = -(c_raw / c_scale)
        A_ub = -U_mat[:, free_idx]
        b_ub = U_mat[:, orig_idx]
        res_base = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
        assert res_base.success, f"Base LP failed at d={d}: {res_base.message}"
        opt_base = 1.0 - res_base.fun * c_scale

        # Test dual-hyperplane cuts for relevant codimensions r = d - k
        # Candidate k = floor(d * log7(theta)) (highest open k below Lovasz)
        k_cand = int(math.floor(d * log7_theta + 1e-9))
        r_cand = d - k_cand
        # If r_cand - 1 is in dmax_known, enforce B_i = 0 for all dual classes i with n_0(i) > dmax_known[r_cand - 1]
        cut_info = {}
        if (r_cand - 1) in dmax_known:
            n0_cap = dmax_known[r_cand - 1]
            min_dual_wt = d - n0_cap
            # Dual classes with 1 <= a+b+c < min_dual_wt MUST have B_i == 0!
            zero_dual_rows = [i for i, (a, b, c) in enumerate(classes) if 1 <= (a + b + c) < min_dual_wt]
            pos_dual_rows = [i for i in range(n_cls) if i not in zero_dual_rows]
            A_eq = U_mat[zero_dual_rows, :][:, free_idx] if zero_dual_rows else None
            b_eq = -U_mat[zero_dual_rows, orig_idx] if zero_dual_rows else None
            A_ub_c = -U_mat[pos_dual_rows, :][:, free_idx]
            b_ub_c = U_mat[pos_dual_rows, orig_idx]
            res_cut = linprog(c_obj, A_ub=A_ub_c, b_ub=b_ub_c, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
            opt_cut = (1.0 - res_cut.fun * c_scale) if res_cut.success else 0.0
            cut_info = {
                "target_code": f"[{d}, {k_cand}]_7",
                "r": r_cand,
                "n0_cap": n0_cap,
                "min_dual_wt": min_dual_wt,
                "n_zero_dual_rows": len(zero_dual_rows),
                "cut_lp_feasible": bool(res_cut.success),
                "cut_lp_opt": float(opt_cut),
                "target_size_7k": int(7 ** k_cand),
                "beats_7k": bool((not res_cut.success) or (opt_cut < 7 ** k_cand - 1e-6)),
                "ratio_cut_over_base": float(opt_cut / opt_base) if res_cut.success else 0.0,
            }

        dt = time.time() - t0
        cascade[f"d={d}"] = {
            "d": d,
            "n_classes": n_cls,
            "ortho_err": ortho_err,
            "lp_lin_base": float(opt_base),
            "lp_lin_rate": float(math.log(opt_base) / (d * math.log(7.0))),
            "dual_cut": cut_info,
            "time_s": round(dt, 3),
        }
        c_str = ""
        if cut_info:
            c_str = (f" | {cut_info['target_code']} (wt>={cut_info['min_dual_wt']}): "
                     f"cut_opt={cut_info['cut_lp_opt']:.2f} vs 7^{k_cand}={7**k_cand} "
                     f"(ratio={cut_info['ratio_cut_over_base']:.6f}, beats={cut_info['beats_7k']})")
        print(f"  d={d:2d}: n_cls={n_cls:4d}, ortho_err={ortho_err:.1e}, LP_lin={opt_base:.2f} (rate={math.log(opt_base)/(d*math.log(7)):.6f}){c_str} [{dt:.2f}s]")

        if d in (13, 18, 23):
            targets[f"[{d},{k_cand}]_7"] = cascade[f"d={d}"]

    return {"cascade": cascade, "key_targets": targets}


# ==============================================================================
# PART 3: Zonotope Sumset & Entropy Analysis on S_0 = sum_{j=1}^d {0, v_j}
# ==============================================================================

def analyze_zonotope(name, p, cols):
    """Exact zonotope S_0 = sum_{j=1}^d {0, v_j} in F_p^r sumset & entropy analysis."""
    cols = [tuple(c) for c in cols]
    d = len(cols)
    r = len(cols[0])
    # Enumerate all 2^d subset sums
    sums = []
    for bits in itertools.product((0, 1), repeat=d):
        vec = tuple(sum(bits[j] * cols[j][i] for j in range(d)) % p for i in range(r))
        sums.append(vec)
    S0 = set(sums)
    assert len(S0) == (1 << d), f"{name}: subset sums NOT distinct! {len(S0)} != {1<<d}"

    # Distribution of Z_1 + Z_2 and Z_1 - Z_2 (exact integer counts over 4^d pairs)
    # Use FFT / direct dict convolution over F_p^r
    # Index vectors in F_p^r as integers 0..p^r - 1
    strides = [p ** (r - 1 - i) for i in range(r)]
    def to_idx(v):
        return sum(v[i] * strides[i] for i in range(r))

    N = p ** r
    ind = np.zeros(N, dtype=np.int64)
    for v in S0:
        ind[to_idx(v)] = 1

    # Exact convolution via multidimensional FFT over (p, p, ..., p)
    shape = (p,) * r
    A = ind.reshape(shape).astype(np.float64)
    FA = np.fft.fftn(A)
    conv_add = np.rint(np.fft.ifftn(FA * FA).real).astype(np.int64).ravel()
    conv_sub = np.rint(np.fft.ifftn(FA * np.conj(FA)).real).astype(np.int64).ravel()

    assert int(np.sum(conv_add)) == (1 << (2 * d))
    assert int(np.sum(conv_sub)) == (1 << (2 * d))
    assert int(conv_sub[0]) == (1 << d)  # 0 occurs exactly 2^d times in Z_1 - Z_2!

    def entropy_stats(counts):
        nz = counts[counts > 0]
        support_sz = int(len(nz))
        tot = float(np.sum(nz))
        probs = nz / tot
        H_bits = float(-np.sum(probs * np.log2(probs)))
        H_p = H_bits / math.log2(p)
        H2_bits = float(-math.log2(float(np.sum(probs ** 2))))
        H2_p = H2_bits / math.log2(p)
        return {
            "support_size": support_sz,
            "support_frac_of_Fp_r": round(support_sz / N, 6),
            "log_p_support": round(math.log(support_sz) / math.log(p), 6),
            "H_bits": round(H_bits, 6),
            "H_pary": round(H_p, 6),
            "H2_bits": round(H2_bits, 6),
            "H2_pary": round(H2_p, 6),
        }

    add_st = entropy_stats(conv_add)
    sub_st = entropy_stats(conv_sub)
    H_Z_bits = float(d)
    H_Z_pary = d * math.log(2.0) / math.log(p)

    # Doubling & Ruzsa distance (in p-ary units and per-coordinate)
    ruzsa_sub_pary = sub_st["H_pary"] - H_Z_pary
    ruzsa_add_pary = add_st["H_pary"] - H_Z_pary
    # Note: H_p(Z_1 - Z_2) <= r ALWAYS! So r >= H_p(Z_1 - Z_2) = d * log_p(2) + ruzsa_sub_pary
    # Therefore codimension rate r/d >= H_p(Z_1 - Z_2) / d, i.e., code rate k/d = 1 - r/d <= 1 - H_p(Z_1 - Z_2)/d!
    implied_rate_ub_sub = 1.0 - sub_st["H_pary"] / d
    implied_rate_ub_add = 1.0 - add_st["H_pary"] / d
    implied_rate_ub_H2_sub = 1.0 - sub_st["H2_pary"] / d

    return {
        "name": name,
        "p": p,
        "r": r,
        "d": d,
        "k": d - r,
        "true_rate": round((d - r) / d, 6),
        "S0_size": int(1 << d),
        "Fp_r_size": int(N),
        "H_Z_bits": H_Z_bits,
        "H_Z_pary": round(H_Z_pary, 6),
        "S0_plus_S0": add_st,
        "S0_minus_S0": sub_st,
        "ruzsa_add_pary": round(ruzsa_add_pary, 6),
        "ruzsa_sub_pary": round(ruzsa_sub_pary, 6),
        "H_sub_over_d_pary": round(sub_st["H_pary"] / d, 6),
        "H_add_over_d_pary": round(add_st["H_pary"] / d, 6),
        "rate_ub_from_H_sub": round(implied_rate_ub_sub, 6),
        "rate_ub_from_H_add": round(implied_rate_ub_add, 6),
        "rate_ub_from_H2_sub": round(implied_rate_ub_H2_sub, 6),
    }


def find_h5_columns():
    """Find an exact 2 x 5 parity-check matrix over F_7 for H_5 ([5, 3]_7)."""
    # First two columns (1, 0) and (0, 1); search 3 more columns in F_7^2
    pts = [(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0)]
    base = [(1, 0), (0, 1)]
    for c1, c2, c3 in itertools.combinations(pts, 3):
        cols = base + [c1, c2, c3]
        # Check 32 subset sums distinct
        sums = set()
        ok = True
        for bits in itertools.product((0, 1), repeat=5):
            v0 = sum(bits[j] * cols[j][0] for j in range(5)) % 7
            v1 = sum(bits[j] * cols[j][1] for j in range(5)) % 7
            if (v0, v1) in sums:
                ok = False
                break
            sums.add((v0, v1))
        if ok:
            return cols
    raise RuntimeError("H_5 not found!")


def run_part3():
    print("\n=== PART 3: Zonotope Sumset & Entropy Analysis ===")
    h5_cols = find_h5_columns()
    # Direct sum H_5 (+) H_5 in F_7^4 (d=10, r=4)
    h5_sq_cols = [(c[0], c[1], 0, 0) for c in h5_cols] + [(0, 0, c[0], c[1]) for c in h5_cols]
    # Also I_5 (+) I_5 in F_5^2 (d=4, r=2)
    i5_cols = [(1,), (2,)]
    i5_sq_cols = [(1, 0), (2, 0), (0, 1), (0, 2)]
    h2_cols = [(1,), (2,)]

    cases = [
        ("I_5 (F_5, r=1, d=2)", 5, i5_cols),
        ("I_5^2 (F_5, r=2, d=4)", 5, i5_sq_cols),
        ("H_2 (F_7, r=1, d=2)", 7, h2_cols),
        ("H_5 (F_7, r=2, d=5)", 7, h5_cols),
        ("H_5^2 (F_7, r=4, d=10)", 7, h5_sq_cols),
    ]
    results = {}
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    log7_theta = math.log(theta_c7) / math.log(7.0)

    for name, p, cols in cases:
        st = analyze_zonotope(name, p, cols)
        results[name] = st
        print(f"  {name}: |S0|={st['S0_size']}, |S0+S0|={st['S0_plus_S0']['support_size']}/{st['Fp_r_size']}, "
              f"|S0-S0|={st['S0_minus_S0']['support_size']}/{st['Fp_r_size']}, "
              f"H_p(Z1-Z2)/d={st['H_sub_over_d_pary']:.6f} -> 1-H_sub/d={st['rate_ub_from_H_sub']:.6f}, "
              f"1-H2_sub/d={st['rate_ub_from_H2_sub']:.6f}")
    print(f"  [Reference] log_7(theta(C_7)) = {log7_theta:.6f} (codim rate >= {1.0 - log7_theta:.6f})")
    results["h5_columns_used"] = h5_cols
    return results


def main():
    t0 = time.time()
    out = {
        "part1_polynomial_degree": run_part1(),
        "part2_dual_hyperplane_lp_cascade": run_part2(),
        "part3_zonotope_entropy": run_part3(),
        "total_time_s": round(time.time() - t0, 3),
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probeL1B_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['total_time_s']}s")


if __name__ == "__main__":
    main()
