#!/usr/bin/env python3
"""Probe L1A: 2-word linear closure (Genus-2 MacWilliams LP + Las_{1.5} linear-closure SDP).

Calibrates on F_5^d (d=2,3,4; exact 5, 5, 25) before running on F_7^d (d=3,4,5,6).
Compares directly against 2-point F_p^x-linear Delsarte LP (LP_lin).
"""

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import linprog
import cvxpy as cp


# ==============================================================================
# 1. Exact 2-point F_p^x-linear Delsarte LP (LP_lin)
# ==============================================================================

def solve_1word_linear_lp(p, d):
    """Exact 2-point F_p^x-linear Delsarte LP on F_p^d."""
    h = (p - 1) // 2  # number of nonzero {+-k} classes (2 for p=5, 3 for p=7)
    # Character table P[r, c] for r, c in 0..h
    P = np.zeros((h + 1, h + 1), dtype=np.float64)
    for r in range(h + 1):
        P[r, 0] = 1.0
        for c in range(1, h + 1):
            P[r, c] = 2.0 * math.cos(2.0 * math.pi * r * c / p)

    # Enumerate compositions of d into h+1 bins: (n_0, n_1, ..., n_h)
    # Modulo cyclic/multiplicative action of F_p^x / {+-1} on (n_1, ..., n_h)
    # Find generator of F_p^x / {+-1}
    mult_perms = []
    for g in range(1, h + 1):
        # map class c -> min(g*c mod p, (-g*c) mod p)
        perm = [0] + [min((g * c) % p, (-g * c) % p) for c in range(1, h + 1)]
        mult_perms.append(perm)

    combs = list(itertools.combinations_with_replacement(range(h + 1), d))
    visited = set()
    orbits = []
    for comb in combs:
        if comb in visited:
            continue
        orb = set()
        for perm in mult_perms:
            orb.add(tuple(sorted(perm[x] for x in comb)))
        visited.update(orb)
        rep = min(orb)
        # Count multiplicity of each bin in rep
        counts = [rep.count(s) for s in range(h + 1)]
        # Size of orbit in F_p^d
        denom = 1
        for cnt in counts:
            denom *= math.factorial(cnt)
        sz_one = (math.factorial(d) // denom) * (2 ** (d - counts[0]))
        sz = sz_one * len(orb)
        # Check if admissible: (0,...,0) is origin; nonzero must have >=2 nonzero classes
        nz_classes = sum(1 for c in counts[1:] if c > 0)
        is_origin = (counts[0] == d)
        is_adm = is_origin or (nz_classes >= 2)
        orbits.append({
            "rep": rep,
            "orb_combs": sorted(orb),
            "counts": counts,
            "size": sz,
            "is_origin": is_origin,
            "is_adm": is_adm,
        })

    n_orb = len(orbits)
    # Build Krawtchouk matrix K[i, j] = sum_{v in orb_i} omega^{<v, u_j>}
    # Using Ryser permanent of P[u_j, v]
    K = np.zeros((n_orb, n_orb), dtype=np.float64)
    # Precompute Ryser subsets
    subsets = []
    for mask in range(1, 1 << d):
        bits = [k for k in range(d) if (mask >> k) & 1]
        sign = -1.0 if ((d - len(bits)) % 2 == 1) else 1.0
        subsets.append((bits, sign))

    for i, oi in enumerate(orbits):
        denom = 1.0
        for cnt in oi["counts"]:
            denom *= math.factorial(cnt)
        c_arr = np.array(oi["orb_combs"], dtype=np.int64)  # (L, d)
        for j, oj in enumerate(orbits):
            rep_j = np.array(oj["rep"], dtype=np.int64)  # (d,)
            # M has shape (L, d, d): M[l, a, b] = P[rep_j[a], c_arr[l, b]]
            M = P[rep_j[None, :, None], c_arr[:, None, :]]  # (L, d, d)
            perm_vals = np.zeros(len(c_arr), dtype=np.float64)
            for bits, sign in subsets:
                row_sums = np.sum(M[:, :, bits], axis=2)  # (L, d)
                perm_vals += sign * np.prod(row_sums, axis=1)
            K[i, j] = np.sum(perm_vals) / denom

    # LP: maximize sum_{j adm} A_j subject to A_0 = 1, A_j >= 0, A_j = 0 (not adm), K @ A >= 0
    adm_idx = [j for j, o in enumerate(orbits) if o["is_adm"]]
    orig_idx = [j for j, o in enumerate(orbits) if o["is_origin"]][0]
    free_idx = [j for j in adm_idx if j != orig_idx]

    c_obj = -np.ones(len(free_idx), dtype=np.float64)
    A_ub = -K[:, free_idx]
    b_ub = K[:, orig_idx]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
    assert res.success, f"1-word LP failed for p={p}, d={d}: {res.message}"
    opt = 1.0 - res.fun
    return {
        "p": p,
        "d": d,
        "n_orbits": n_orb,
        "n_adm": len(adm_idx),
        "lp_lin_opt": float(opt),
        "rate": float(math.log(opt) / (d * math.log(p))),
    }


# ==============================================================================
# 2. Exact Genus-2 (2-word Joint Weight Enumerator) MacWilliams LP
# ==============================================================================

def build_genus2_scheme(p, d, verbose=False):
    """Build GL2(F_p) x (S_d wr {+-1}^d) orbits and exact Genus-2 MacWilliams matrix."""
    t0 = time.time()
    # Symbol types: (0,0) -> 0; nonzero +-(a,b) -> 1..(p^2-1)//2
    sym_map = {(0, 0): 0}
    syms = [(0, 0)]
    for a in range(p):
        for b in range(p):
            if (a, b) == (0, 0):
                continue
            neg = ((-a) % p, (-b) % p)
            if neg in sym_map:
                sym_map[(a, b)] = sym_map[neg]
            else:
                idx = len(syms)
                syms.append((a, b))
                sym_map[(a, b)] = idx
    S = len(syms)

    # Character matrix P[r, c]
    P = np.zeros((S, S), dtype=np.float64)
    for r, (a, b) in enumerate(syms):
        P[r, 0] = 1.0
        for c in range(1, S):
            x, y = syms[c]
            P[r, c] = 2.0 * math.cos(2.0 * math.pi * (a * x + b * y) / p)

    # GL2(F_p)/{+-I} action on 0..S-1
    mats = []
    seen_perms = set()
    for a in range(p):
        for b in range(p):
            for c in range(p):
                for e in range(p):
                    if (a * e - b * c) % p != 0:
                        perm = tuple(sym_map[((a * x + b * y) % p, (c * x + e * y) % p)] for (x, y) in syms)
                        if perm not in seen_perms:
                            seen_perms.add(perm)
                            mats.append(perm)

    # Enumerate all compositions of d into S bins and group into GL2-orbits
    all_combs = list(itertools.combinations_with_replacement(range(S), d))
    visited = set()
    orbits = []
    fact_d = math.factorial(d)

    # Projective directions (alpha, beta) in P^1(F_p): (1, 0), (0, 1), (1, 1), ..., (1, p-1)
    proj_dirs = [(1, 0)] + [(c, 1) for c in range(p)]

    for comb in all_combs:
        if comb in visited:
            continue
        orb = set()
        for perm in mats:
            orb.add(tuple(sorted(perm[x] for x in comb)))
        visited.update(orb)
        rep = min(orb)
        # Rank of the 2 x d matrix [u; v] over F_p
        u_vec = [syms[s][0] for s in rep]
        v_vec = [syms[s][1] for s in rep]
        if all(x == 0 for x in u_vec) and all(y == 0 for y in v_vec):
            rank = 0
        else:
            # Check if u, v are linearly dependent over F_p
            # Find first nonzero column
            dep = True
            ref_u, ref_v = 0, 0
            for x, y in zip(u_vec, v_vec):
                if x != 0 or y != 0:
                    if ref_u == 0 and ref_v == 0:
                        ref_u, ref_v = x, y
                    else:
                        if (ref_u * y - ref_v * x) % p != 0:
                            dep = False
                            break
            rank = 1 if dep else 2

        # Check 2-word linear admissibility: ALL nonzero a*u + b*v must avoid M_d
        # Equivalently, for every projective direction (alpha, beta), if w = alpha*u + beta*v != 0,
        # then w must use >= 2 distinct nonzero classes in {1..(p-1)//2}
        is_adm = True
        for alpha, beta in proj_dirs:
            classes_used = set()
            for x, y in zip(u_vec, v_vec):
                val = (alpha * x + beta * y) % p
                if val != 0:
                    classes_used.add(min(val, p - val))
            if len(classes_used) == 1:
                is_adm = False
                break

        # Compute denominator prod(m_s!)
        denom = 1
        i_pos = 0
        while i_pos < d:
            j_pos = i_pos + 1
            while j_pos < d and rep[j_pos] == rep[i_pos]:
                j_pos += 1
            denom *= math.factorial(j_pos - i_pos)
            i_pos = j_pos
        n_zeros = rep.count(0)
        sz_one = (fact_d // denom) * (2 ** (d - n_zeros))
        sz = sz_one * len(orb)

        orbits.append({
            "rep": rep,
            "orb_combs": sorted(orb),
            "denom": denom,
            "size": sz,
            "rank": rank,
            "is_adm": is_adm,
        })

    n_orb = len(orbits)
    adm_idx = [j for j, o in enumerate(orbits) if o["is_adm"]]
    if verbose:
        print(f"  [G2 p={p}, d={d}] orbits={n_orb}, adm={len(adm_idx)}, t_orb={time.time()-t0:.2f}s")

    # Build K2[:, adm_idx] (and full K2 if n_orb <= 200 for self-test)
    # Using vectorized Ryser permanent over all_combs mapped to orbit index!
    t1 = time.time()
    all_c_arr = []
    orb_of_c = []
    for i, oi in enumerate(orbits):
        for c in oi["orb_combs"]:
            all_c_arr.append(c)
            orb_of_c.append(i)
    all_c_arr = np.array(all_c_arr, dtype=np.int64)  # (N_combs, d)
    orb_of_c = np.array(orb_of_c, dtype=np.int64)
    N_combs = len(all_c_arr)

    # Precompute Gray-code Ryser sequence for fast O(2^d * d) permanent!
    gray_steps = []
    prev_g = 0
    for step in range(1, 1 << d):
        g = step ^ (step >> 1)
        diff = g ^ prev_g
        bit = (diff & -diff).bit_length() - 1
        delta = 1.0 if (g & diff) else -1.0
        pop = bin(g).count("1")
        sign = -1.0 if ((d - pop) % 2 == 1) else 1.0
        gray_steps.append((bit, delta, sign))
        prev_g = g

    denoms = np.array([o["denom"] for o in orbits], dtype=np.float64)

    def compute_one_col(j):
        rep_j = np.array(orbits[j]["rep"], dtype=np.int64)
        col_acc = np.zeros(n_orb, dtype=np.float64)
        chunk_sz = 25000
        for start in range(0, N_combs, chunk_sz):
            end = min(start + chunk_sz, N_combs)
            B = end - start
            c_chunk = all_c_arr[start:end]  # (B, d)
            o_chunk = orb_of_c[start:end]
            M = P[rep_j[None, :, None], c_chunk[:, None, :]]  # (B, d, d)
            row_sums = np.zeros((B, d), dtype=np.float64)
            perm_vals = np.zeros(B, dtype=np.float64)
            for bit, delta, sign in gray_steps:
                if delta > 0:
                    row_sums += M[:, :, bit]
                else:
                    row_sums -= M[:, :, bit]
                perm_vals += sign * np.prod(row_sums, axis=1)
            np.add.at(col_acc, o_chunk, perm_vals)
        return col_acc / denoms

    def compute_columns(col_indices):
        K_sub = np.zeros((n_orb, len(col_indices)), dtype=np.float64)
        if len(col_indices) >= 50 and N_combs >= 50000:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=8) as ex:
                for c_pos, col_vec in enumerate(ex.map(compute_one_col, col_indices)):
                    K_sub[:, c_pos] = col_vec
        else:
            for c_pos, j in enumerate(col_indices):
                K_sub[:, c_pos] = compute_one_col(j)
        return K_sub

    # Self-test on a random linear code when N_combs <= 120000
    self_test_err = None
    if N_combs <= 120000:
        K_full = compute_columns(list(range(n_orb)))
        # Random [d, k] linear code over F_p
        rng = np.random.default_rng(12345 + 100 * p + d)
        k_test = max(1, d // 2)
        G_mat = np.hstack([np.eye(k_test, dtype=np.int64), rng.integers(0, p, size=(k_test, d - k_test))]) % p
        H_mat = np.hstack([(-G_mat[:, k_test:].T) % p, np.eye(d - k_test, dtype=np.int64)]) % p

        # Map composition -> orbit index
        comb_to_orb = {}
        for i, oi in enumerate(orbits):
            for c in oi["orb_combs"]:
                comb_to_orb[c] = i

        def count_code_pairs(Mat):
            dim = Mat.shape[0]
            coeffs = np.array(np.meshgrid(*([np.arange(p)] * dim), indexing="ij")).reshape(dim, -1).T
            words = (coeffs @ Mat) % p  # (p^dim, d)
            counts = np.zeros(n_orb, dtype=np.float64)
            # Vectorize symbol lookup
            sym_lookup = np.zeros((p, p), dtype=np.int64)
            for (a, b), idx in sym_map.items():
                sym_lookup[a, b] = idx
            nw = len(words)
            for i1 in range(nw):
                u = words[i1]
                # pairs (u, words[:])
                s_mat = sym_lookup[u[None, :], words]  # (nw, d)
                s_sorted = np.sort(s_mat, axis=1)
                for row in s_sorted:
                    counts[comb_to_orb[tuple(row)]] += 1.0
            return counts

        A_test = count_code_pairs(G_mat)
        B_test = count_code_pairs(H_mat)
        B_pred = (K_full @ A_test) / (float(p ** k_test) ** 2)
        self_test_err = float(np.max(np.abs(B_test - B_pred)))
        assert self_test_err < 1e-6, f"Genus-2 MacWilliams self-test FAILED: err={self_test_err}"
        K_adm = K_full[:, adm_idx]
    else:
        K_adm = compute_columns(adm_idx)

    if verbose:
        print(f"  [G2 p={p}, d={d}] K_adm shape={K_adm.shape}, self_test_err={self_test_err}, t_K={time.time()-t1:.2f}s")

    return orbits, adm_idx, K_adm, self_test_err


def solve_genus2_lp(p, d, verbose=False):
    """Solve exact Genus-2 MacWilliams LP with binary search on M = |H|."""
    orbits, adm_idx, K_adm, st_err = build_genus2_scheme(p, d, verbose=verbose)
    n_adm = len(adm_idx)
    orig_pos = [pos for pos, j in enumerate(adm_idx) if orbits[j]["rank"] == 0][0]
    free_pos = [pos for pos in range(n_adm) if pos != orig_pos]
    rank1_free = [1.0 if orbits[adm_idx[pos]]["rank"] == 1 else 0.0 for pos in free_pos]
    rank1_dual = np.array([1.0 if o["rank"] == 1 else 0.0 for o in orbits], dtype=np.float64)

    # Symmetric-orthogonal / diagonal row+column scaling so A_ub and A_eq are well-conditioned!
    # Change variables to u_j = A_j / sqrt(|O_j|), and scale row i by 1 / sqrt(|O_i| * p^(2d))?
    # Note: K_adm[i, j] * sqrt(|O_j| / |O_i|) / p^d has entries in [-1, 1] and condition number ~ 1!
    all_sizes = np.array([float(o["size"]) for o in orbits], dtype=np.float64)
    sqrt_row = np.sqrt(all_sizes)
    adm_sizes = np.array([float(orbits[j]["size"]) for j in adm_idx], dtype=np.float64)
    sqrt_col = np.sqrt(adm_sizes)
    p_pow_d = float(p ** d)
    U_adm = (K_adm / p_pow_d) * (sqrt_col[None, :] / sqrt_row[:, None])

    # First: pure maximization of sum(A) = M^2 without coupling rank-1 to sqrt(sum(A))
    # Maximize 1 + sum_{pos in free} sqrt(|O_pos|) * u_pos  s.t. U_adm[:, free] @ u + U_adm[:, orig] >= 0
    c_raw = sqrt_col[free_pos]
    c_scale = max(1.0, float(np.max(c_raw)))
    c_obj = -(c_raw / c_scale)
    A_ub = -U_adm[:, free_pos]
    b_ub = U_adm[:, orig_pos]
    t_lp = time.time()
    res_uncoupled = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs", options={"time_limit": 25.0})
    assert res_uncoupled.success, f"Uncoupled G2 LP failed: {res_uncoupled.message}"
    M_uncoupled = math.sqrt(max(1.0, 1.0 - res_uncoupled.fun * c_scale))
    if verbose:
        print(f"  [G2 p={p}, d={d}] M_uncoupled={M_uncoupled:.6f} (t_unc={time.time()-t_lp:.2f}s)", flush=True)

    # Second: exact coupled Genus-2 MacWilliams feasibility for fixed M in variables u_pos = A_pos / sqrt(|O_pos|):
    #   sum_{rank=1} sqrt(|O_pos|) * u_pos = (p+1)*(M - 1)
    #   sum_{free}   sqrt(|O_pos|) * u_pos = M^2 - 1
    #   sum_{rank=1 dual} (K_adm[i, free] * sqrt(|O_pos|)) @ u = M^2 * (p+1)*(p^d/M - 1) - c_r1_dual_0
    r1_primal_raw = np.array(rank1_free, dtype=np.float64) * sqrt_col[free_pos]
    s_r1p = max(1.0, float(np.max(np.abs(r1_primal_raw))))
    row_r1_primal = r1_primal_raw / s_r1p

    tot_primal_raw = sqrt_col[free_pos]
    s_totp = max(1.0, float(np.max(np.abs(tot_primal_raw))))
    row_tot_primal = tot_primal_raw / s_totp

    row_r1_dual_raw = (rank1_dual @ K_adm[:, free_pos]) * sqrt_col[free_pos]
    c_r1_dual_0 = float(rank1_dual @ K_adm[:, orig_pos])
    s_r1d = max(1.0, float(np.max(np.abs(row_r1_dual_raw))))
    row_r1_dual = row_r1_dual_raw / s_r1d

    A_eq = np.vstack([row_r1_primal, row_tot_primal, row_r1_dual])
    zero_obj = np.zeros(len(free_pos), dtype=np.float64)
    per_call_tl = 15.0 if d >= 6 else 20.0

    def check_feasible(M, tl=per_call_tl):
        b_eq = np.array([
            ((p + 1) * (M - 1.0)) / s_r1p,
            (M * M - 1.0) / s_totp,
            ((M * M) * (p + 1) * ((p ** d) / M - 1.0) - c_r1_dual_0) / s_r1d,
        ], dtype=np.float64)
        res = linprog(zero_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs", options={"time_limit": tl})
        if res.status == 0:
            return True, "optimal"
        elif res.status == 2:
            return False, "infeasible"
        else:
            return None, f"status_{res.status}"

    pk_feas = {}
    t_coupled_start = time.time()
    coupled_status = "exact"

    if d >= 6:
        # Fast bounded schedule for d >= 6 (total <= 180s)
        for k in [3, 4]:
            M_k = float(p ** k)
            ok, st = check_feasible(M_k, tl=15.0)
            pk_feas[f"p^{k}={p**k}"] = ok if ok is not None else st
            if verbose:
                print(f"  [G2 p={p}, d={d}] M=p^{k}={p**k}: {pk_feas[f'p^{k}={p**k}']}", flush=True)
        # 10-step binary search in [p^3, M_uncoupled]
        lo = float(p ** 3) if pk_feas.get(f"p^3={p**3}") is True else float(p)
        hi = min(M_uncoupled, float(p ** (d - 1)))
        timed_out = False
        for step in range(10):
            if time.time() - t_coupled_start > 165.0:
                timed_out = True
                break
            mid = 0.5 * (lo + hi)
            ok, st = check_feasible(mid, tl=15.0)
            if ok is True:
                lo = mid
            elif ok is False:
                hi = mid
            else:
                timed_out = True
                coupled_status = f"timeout_at_step_{step}_{st}"
                break
        best_M = lo
        if timed_out and coupled_status == "exact":
            coupled_status = "time_capped_180s"
    else:
        M_cap = min(M_uncoupled, float(p ** (d - 1)))
        grid = list(np.linspace(float(p), M_cap, 40)) if M_cap > p else [float(p)]
        for k in range(1, d):
            if float(p ** k) <= M_uncoupled + 1e-6:
                grid.append(float(p ** k))
        grid = sorted(set(grid))

        feas_grid = []
        for m in grid:
            ok, _ = check_feasible(m)
            if ok is True:
                feas_grid.append(m)
        if not feas_grid:
            best_M = 1.0
        else:
            lo = max(feas_grid)
            hi = min(M_uncoupled + 1e-5, float(p ** (d - 1)) + 1e-5)
            if lo >= M_cap - 1e-7:
                best_M = lo
            else:
                higher = [m for m in grid if m > lo]
                if higher:
                    hi = higher[0]
                for _ in range(35):
                    mid = 0.5 * (lo + hi)
                    ok, _ = check_feasible(mid)
                    if ok is True:
                        lo = mid
                    else:
                        hi = mid
                best_M = lo

        for k in range(1, d):
            M_k = float(p ** k)
            if M_k <= M_uncoupled * 1.5:
                ok, st = check_feasible(M_k)
                pk_feas[f"p^{k}={p**k}"] = bool(ok) if ok is not None else st

    return {
        "p": p,
        "d": d,
        "n_orbits": len(orbits),
        "n_adm": n_adm,
        "self_test_err": st_err,
        "genus2_uncoupled_sqrt_opt": float(M_uncoupled),
        "genus2_coupled_opt": float(best_M),
        "genus2_coupled_status": coupled_status,
        "genus2_coupled_rate": float(math.log(best_M) / (d * math.log(p))),
        "pk_feasible": pk_feas,
    }


# ==============================================================================
# 3. Exact 2-word Linear-Closure SDP (Las_{1.5} on P^{d-1}(F_p) + GL_2 symmetry)
# ==============================================================================

def solve_2word_linear_sdp(p, d, verbose=False):
    """Exact 2-word linear-closure SDP (Las_{1.5} specialized to linear subspaces over F_p^d).

    Matrix X indexed by {0} U A, where A = P^{d-1}(F_p) \\ P(M_d).
    - X_{0,0} = 1, X_{0,u} = X_{u,u}, X >= 0, X >> 0.
    - X_{u,v} = 0 whenever <u, v> \\ {0} intersects M_d.
    - X_{u,v} depends only on the B_d x GL_2 orbit of <u, v> (exact linear-closure symmetry!).
    - Maximize 1 + (p-1) * sum_{u in A} X_{0, u}.
    """
    t0 = time.time()
    # Enumerate projective points in P^{d-1}(F_p) (first nonzero entry == 1)
    pts = []
    for vec in itertools.product(range(p), repeat=d):
        nz = [x for x in vec if x != 0]
        if not nz:
            continue
        if nz[0] != 1:
            continue
        # Check if admissible (uses >= 2 distinct nonzero residue classes)
        cls = {min(x, p - x) for x in nz}
        if len(cls) >= 2:
            pts.append(vec)
    n_pts = len(pts)

    # Canonicalize 1-word B_d x F_p^x orbit of a projective point
    h = (p - 1) // 2
    mult_perms_1 = [[0] + [min((g * c) % p, (-g * c) % p) for c in range(1, h + 1)] for g in range(1, h + 1)]

    def canon_1(vec):
        cls_vec = [0 if x == 0 else min(x, p - x) for x in vec]
        return min(tuple(sorted(perm[c] for c in cls_vec)) for perm in mult_perms_1)

    # Group admissible projective points by 1-word orbit
    orb1_map = {}
    pt_orb1 = []
    for vec in pts:
        c1 = canon_1(vec)
        if c1 not in orb1_map:
            orb1_map[c1] = len(orb1_map)
        pt_orb1.append(orb1_map[c1])
    n_orb1 = len(orb1_map)

    # Symbol map for pairs (u_j, v_j) mod +-1
    sym_map = {(0, 0): 0}
    syms = [(0, 0)]
    for a in range(p):
        for b in range(p):
            if (a, b) == (0, 0):
                continue
            neg = ((-a) % p, (-b) % p)
            if neg in sym_map:
                sym_map[(a, b)] = sym_map[neg]
            else:
                idx = len(syms)
                syms.append((a, b))
                sym_map[(a, b)] = idx

    # GL2(F_p)/{+-I} action on symbols
    mats = []
    seen_perms = set()
    for a in range(p):
        for b in range(p):
            for c in range(p):
                for e in range(p):
                    if (a * e - b * c) % p != 0:
                        perm = tuple(sym_map[((a * x + b * y) % p, (c * x + e * y) % p)] for (x, y) in syms)
                        if perm not in seen_perms:
                            seen_perms.add(perm)
                            mats.append(perm)

    proj_dirs = [(1, 0)] + [(c, 1) for c in range(p)]

    # Classify every pair (i, j) with i < j into admissible 2-word GL2 x B_d orbit or forbidden (-1)
    comb_to_orb2 = {}
    orb2_count = 0
    # Store sparse entries for each variable:
    # vars: y_1[0..n_orb1-1] (for 1-word orbits), y_2[0..orb2_count-1] (for rank-2 admissible orbits)
    pair_entries = {}  # var_idx -> list of (i, j)
    adm_pairs = 0
    for i in range(n_pts):
        u = pts[i]
        for j in range(i + 1, n_pts):
            v = pts[j]
            # Check admissibility of <u, v>
            ok = True
            for alpha, beta in proj_dirs:
                cls = set()
                for x, y in zip(u, v):
                    val = (alpha * x + beta * y) % p
                    if val != 0:
                        cls.add(min(val, p - val))
                if len(cls) == 1:
                    ok = False
                    break
            if not ok:
                continue
            adm_pairs += 1
            comb = tuple(sorted(sym_map[(x, y)] for x, y in zip(u, v)))
            if comb not in comb_to_orb2:
                oid = orb2_count
                orb2_count += 1
                for perm in mats:
                    c2 = tuple(sorted(perm[s] for s in comb))
                    comb_to_orb2[c2] = oid
                pair_entries[oid] = []
            else:
                oid = comb_to_orb2[comb]
            pair_entries[oid].append((i, j))

    if verbose:
        print(f"  [SDP p={p}, d={d}] n_pts={n_pts}, n_orb1={n_orb1}, n_orb2={orb2_count}, adm_pairs={adm_pairs}, prep={time.time()-t0:.2f}s")

    # Build sparse basis matrices for X of size (n_pts + 1) x (n_pts + 1)
    import scipy.sparse as sp
    N = n_pts + 1
    y1 = cp.Variable(n_orb1, nonneg=True)
    y2 = cp.Variable(orb2_count, nonneg=True) if orb2_count > 0 else None

    # E0 = e_0 e_0^T
    E0 = sp.csc_matrix(([1.0], ([0], [0])), shape=(N, N))
    X_expr = E0

    # 1-word basis matrices: X_{0, i+1} = X_{i+1, 0} = X_{i+1, i+1} = y1[pt_orb1[i]]
    orb1_sizes = np.zeros(n_orb1, dtype=np.float64)
    for k in range(n_orb1):
        idxs = [i + 1 for i in range(n_pts) if pt_orb1[i] == k]
        orb1_sizes[k] = len(idxs)
        rows = [0] * len(idxs) + idxs + idxs
        cols = idxs + [0] * len(idxs) + idxs
        vals = [1.0] * (3 * len(idxs))
        Mk = sp.csc_matrix((vals, (rows, cols)), shape=(N, N))
        X_expr = X_expr + y1[k] * Mk

    # 2-word basis matrices
    for oid in range(orb2_count):
        pairs = pair_entries[oid]
        rows = [i + 1 for i, j in pairs] + [j + 1 for i, j in pairs]
        cols = [j + 1 for i, j in pairs] + [i + 1 for i, j in pairs]
        vals = [1.0] * (2 * len(pairs))
        M2 = sp.csc_matrix((vals, (rows, cols)), shape=(N, N))
        X_expr = X_expr + y2[oid] * M2

    # Objective: 1 + (p-1) * sum_k orb1_sizes[k] * y1[k]
    obj = cp.Maximize(1.0 + (p - 1) * (orb1_sizes @ y1))
    constraints = [X_expr >> 0]
    prob = cp.Problem(obj, constraints)

    t1 = time.time()
    if N <= 150:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        solver_used = "CLARABEL"
    else:
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)
        solver_used = "SCS"

    dt = time.time() - t1
    val = float(prob.value)
    # Check minimum eigenvalue of X for soundness verification
    X_val = X_expr.value
    if sp.issparse(X_val):
        X_val = X_val.toarray()
    min_eig = float(np.min(np.linalg.eigvalsh(0.5 * (X_val + X_val.T))))
    if verbose:
        print(f"  [SDP p={p}, d={d}] {solver_used} status={prob.status}, opt={val:.8f}, min_eig={min_eig:.2e}, time={dt:.2f}s")

    return {
        "p": p,
        "d": d,
        "matrix_dim": N,
        "n_orb1": n_orb1,
        "n_orb2": orb2_count,
        "solver": solver_used,
        "status": str(prob.status),
        "sdp_opt": val,
        "sdp_min_eig": min_eig,
        "sdp_rate": float(math.log(val) / (d * math.log(p))),
        "solve_time_s": round(dt, 3),
    }


def main():
    t_all = time.time()
    out = {"calibration_F5": {}, "target_F7": {}}

    print("=== CALIBRATION ON F_5^d ===")
    for d in [2, 3, 4]:
        lp1 = solve_1word_linear_lp(5, d)
        g2 = solve_genus2_lp(5, d, verbose=True)
        sdp = solve_2word_linear_sdp(5, d, verbose=True)
        out["calibration_F5"][f"d={d}"] = {
            "lp_lin_1word": lp1,
            "genus2_lp": g2,
            "las15_linear_sdp": sdp,
        }
        print(f"  F_5^{d}: LP_lin={lp1['lp_lin_opt']:.6f} | G2_unc={g2['genus2_uncoupled_sqrt_opt']:.6f} | G2_cpl={g2['genus2_coupled_opt']:.6f} | SDP={sdp['sdp_opt']:.6f}")

    # Strict calibration asserts on F_5^2 (=5) and F_5^4 (=25)
    assert abs(out["calibration_F5"]["d=2"]["lp_lin_1word"]["lp_lin_opt"] - 5.0) < 1e-6
    assert abs(out["calibration_F5"]["d=2"]["genus2_lp"]["genus2_coupled_opt"] - 5.0) < 1e-4
    assert abs(out["calibration_F5"]["d=2"]["las15_linear_sdp"]["sdp_opt"] - 5.0) < 1e-4
    assert abs(out["calibration_F5"]["d=4"]["lp_lin_1word"]["lp_lin_opt"] - 25.0) < 1e-6
    assert abs(out["calibration_F5"]["d=4"]["genus2_lp"]["genus2_coupled_opt"] - 25.0) < 1e-4
    assert abs(out["calibration_F5"]["d=4"]["las15_linear_sdp"]["sdp_opt"] - 25.0) < 1e-3
    print("[CALIBRATION PASS] F_5^2 == 5.0 and F_5^4 == 25.0 across all 3 methods!\n")

    print("=== TARGET F_7^d ===")
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    log7_theta = math.log(theta_c7) / math.log(7.0)
    out["theta_c7"] = theta_c7
    out["log7_theta_c7"] = log7_theta

    for d in [3, 4, 5, 6, 7, 8]:
        lp1 = solve_1word_linear_lp(7, d)
        entry = {"lp_lin_1word": lp1, "theta_pow_d": theta_c7 ** d}
        if d <= 6:
            g2 = solve_genus2_lp(7, d, verbose=True)
            entry["genus2_lp"] = g2
        if d <= 4:
            sdp = solve_2word_linear_sdp(7, d, verbose=True)
            entry["las15_linear_sdp"] = sdp
        out["target_F7"][f"d={d}"] = entry
        g2_s = f"{entry['genus2_lp']['genus2_coupled_opt']:.6f} (unc={entry['genus2_lp']['genus2_uncoupled_sqrt_opt']:.6f})" if "genus2_lp" in entry else "N/A"
        sdp_s = f"{entry['las15_linear_sdp']['sdp_opt']:.6f}" if "las15_linear_sdp" in entry else "N/A"
        print(f"  F_7^{d}: theta^d={theta_c7**d:.4f} | LP_lin={lp1['lp_lin_opt']:.6f} | G2_LP={g2_s} | SDP={sdp_s}", flush=True)

    out["total_time_s"] = round(time.time() - t_all, 3)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probeL1A_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['total_time_s']}s")


if __name__ == "__main__":
    main()
