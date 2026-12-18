#!/usr/bin/env python3
"""
probe_deg6_sos_and_supersaturation.py — Cycle 25 `@lab-coder` Probe 2 (Targets C & D)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Target C (`M25-P1`):
   - Exact D_m / S_3-orbit-reduced degree-6 (3-wise) Kronecker-valid SOS in Clarabel
     on C5, C7, C7_compl, C5_chord, C7_chord (never constructing dense 343x343 matrices:
     uses Sym^3(R^N) + Z_N cyclic Fourier decomposition when transitive).
2. Target D (`M25-S1, M25-S2`):
   - Exact supersaturation e_min(C_7^{ox n}, k) for n=1 (k=4..7) and n=2 (k=11..15,
     HiGHS MILP <= 3s/call), plus exact Lovasz weighted edge penalty vs Rule #1.
   - Integrality-polynomial Fourier/spatial moments from c_I(z) in Z_{>= 0}:
     E[c_I(c_I-1)], E[(1-1_I)c_I(c_I-1)(c_I-2)], and c_I histogram outside I across
     C5^{2,4,6} (lin & nonlin), C7^{1..6}(1109), C7_sq^{1,2,3}, Haemers27.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import gc
import json
import math
import time
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_JSON = ROOT / "cycle25" / "coder" / "probe_deg6_sos_and_supersaturation_results.json"
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Part 1: D_m / S_3-Reduced Degree-6 (3-Wise) Kronecker-Valid SOS (`Clarabel`)
# ---------------------------------------------------------------------------

def can_pair_monomial_in_g_cube(alpha: Tuple[int, ...], A: np.ndarray) -> Tuple[bool, bool]:
    """
    Given degree-6 monomial alpha = (a_0, ..., a_{N-1}) (sum a_v == 6):
    Returns (is_indep_even, has_offdiag_valid_3pairing):
      - is_indep_even: True iff alpha_v are all even and supp(alpha) is an independent set of G.
      - has_offdiag_valid_3pairing: True iff alpha splits as i + j (|i|=|j|=3, i_r ~_eq j_r for r=1,2,3)
        with i != j (as unordered multisets or ordered tuples where at least one edge is used).
    """
    N = len(alpha)
    supp = [v for v, c in enumerate(alpha) if c > 0]
    indep = all(A[u, v] == 0 for i, u in enumerate(supp) for v in supp[i + 1 :])
    all_even = all((c % 2 == 0) for c in alpha)
    if indep:
        return all_even, False

    # Build 6-vertex list and search for 3 disjoint edges-or-equal pairs with at least 1 true edge
    verts: List[int] = []
    for v, c in enumerate(alpha):
        verts.extend([v] * c)
    assert len(verts) == 6

    def dfs(rem_mask: int, used_edge: bool) -> bool:
        if rem_mask == 0:
            return used_edge
        first = (rem_mask & -rem_mask).bit_length() - 1
        rest = rem_mask ^ (1 << first)
        u = verts[first]
        tmp = rest
        while tmp:
            second = (tmp & -tmp).bit_length() - 1
            tmp ^= (1 << second)
            w = verts[second]
            if u == w or A[u, w] == 1:
                if dfs(rest ^ (1 << second), used_edge or (u != w)):
                    return True
        return False

    return False, dfs((1 << 6) - 1, False)


def solve_deg6_kron_sos(name: str, A: np.ndarray, use_cyclic_reduction: bool = True) -> Dict[str, Any]:
    """
    Solve S_3-symmetrized (Sym^3(R^N)) degree-6 (3-wise) Kronecker-valid SOS:
      max t  s.t.  G_SOS in Sym^3(R^N)_{>=0} satisfies
                   coeff_alpha(M_6) - t * multinom(alpha) == coeff_alpha(G_SOS)
    for every degree-6 monomial alpha where M_6 is constrained (diagonal indep sets or zero).
    When use_cyclic_reduction=True and N in {5, 7} (no chord breaking cyclic symmetry),
    reduces Sym^3(R^N) exactly into Z_N Fourier blocks of size binom(N+2,3)/N (7x7 / 12x12)!
    """
    t0 = time.perf_counter()
    N = len(A)
    multisets3 = list(combinations_with_replacement(range(N), 3))
    n_m3 = len(multisets3)
    m3_idx = {mu: i for i, mu in enumerate(multisets3)}

    def mult_3(mu: Tuple[int, int, int]) -> float:
        counts = [mu.count(v) for v in set(mu)]
        denom = 1
        for c in counts:
            denom *= math.factorial(c)
        return float(6 // denom)

    def mult_6(alpha: Tuple[int, ...]) -> float:
        denom = 1
        for c in alpha:
            if c > 1:
                denom *= math.factorial(c)
        return float(720 // denom)

    m3_weights = np.array([mult_3(mu) for mu in multisets3], dtype=float)

    # Enumerate degree-6 monomials produced by sums of two 3-multisets
    alpha_pairs: Dict[Tuple[int, ...], List[Tuple[int, int]]] = {}
    for i, mu in enumerate(multisets3):
        a_base = [0] * N
        for v in mu:
            a_base[v] += 1
        for j in range(i, n_m3):
            nu = multisets3[j]
            a_vec = list(a_base)
            for v in nu:
                a_vec[v] += 1
            key = tuple(a_vec)
            alpha_pairs.setdefault(key, []).append((i, j))

    # Filter constrained degree-6 monomials (where M_6 has zero free off-diag edge-pairings)
    constrained_alphas: List[Tuple[Tuple[int, ...], float, float]] = []
    n_zero_edge_monoms = 0
    for alpha, pairs in alpha_pairs.items():
        is_indep_even, has_free = can_pair_monomial_in_g_cube(alpha, A)
        if not has_free:
            if is_indep_even:
                # alpha = 2 * beta for an independent 3-multiset beta
                beta = tuple(v for v, c in enumerate(alpha) for _ in range(c // 2))
                m6_val = mult_3(beta)
            else:
                m6_val = 0.0
                if any(A[u, v] == 1 for i_u, u in enumerate(range(N)) if alpha[u] > 0 for v in range(u + 1, N) if alpha[v] > 0):
                    n_zero_edge_monoms += 1
            constrained_alphas.append((alpha, m6_val, mult_6(alpha)))

    # Build cyclic Fourier block-diagonalization of Sym^3(R^N) if N in {5, 7} and use_cyclic_reduction
    t = cp.Variable(nonneg=True)
    if use_cyclic_reduction and N in (5, 7):
        # Partition multisets3 into Z_N cyclic orbits (all have size N since gcd(3, N)=1!)
        seen = set()
        orbits: List[List[int]] = []
        for i, mu in enumerate(multisets3):
            if i in seen:
                continue
            orb = []
            for s in range(N):
                rot = tuple(sorted((v + s) % N for v in mu))
                idx_r = m3_idx[rot]
                seen.add(idx_r)
                orb.append(idx_r)
            orbits.append(orb)
        n_orb = len(orbits)  # 7 for C5, 12 for C7!

        # Build unitary change-of-basis matrix U_cyc: (n_m3, n_m3) splitting into N blocks of size n_orb
        # Block r (r=0..N-1) corresponds to exp(2*pi*i * r * s / N) / sqrt(N)
        U_blocks = []
        for r in range(N):
            Ur = np.zeros((n_m3, n_orb), dtype=np.complex128)
            for o_i, orb in enumerate(orbits):
                for s, idx_m in enumerate(orb):
                    Ur[idx_m, o_i] = np.exp(2j * np.pi * r * s / float(N)) / np.sqrt(float(N))
            U_blocks.append(Ur)

        # Real representation using conjugate-pair symmetry: r=0 is real n_orb x n_orb,
        # r=1..(N-1)//2 are Hermitian n_orb x n_orb (2x redundant -> G_0 + 2*Re(blocks))!
        B0 = cp.Variable((n_orb, n_orb), symmetric=True)
        B_herm = [cp.Variable((n_orb, n_orb), hermitian=True) for _ in range(1, (N + 1) // 2)]
        cons = [B0 >> 0] + [Bh >> 0 for Bh in B_herm]

        # Reconstruct full G_SOS in Sym^3(R^N) as real linear combination of real/Hermitian block vars
        G_expr = U_blocks[0].real @ B0 @ U_blocks[0].real.T
        for r_idx, Bh in enumerate(B_herm, start=1):
            Ur = U_blocks[r_idx]
            # (Ur @ Bh @ Ur^H) + (Ur^* @ Bh^* @ Ur^T) = 2 * Re(Ur @ Bh @ Ur^H)
            # Re(Ur @ Bh @ Ur^H) = U_re B_re U_re^T + U_im B_re U_im^T - U_re B_im U_im^T + U_im B_im U_re^T
            U_re, U_im = Ur.real, Ur.imag
            B_re, B_im = cp.real(Bh), cp.imag(Bh)
            G_expr = G_expr + 2.0 * (
                U_re @ B_re @ U_re.T
                + U_im @ B_re @ U_im.T
                - U_re @ B_im @ U_im.T
                + U_im @ B_im @ U_re.T
            )
    else:
        G_expr = cp.Variable((n_m3, n_m3), symmetric=True)
        cons = [G_expr >> 0]

    # Enforce polynomial coefficient equalities only on cyclic orbit reps (if cyclic) or all constrained_alphas
    seen_alpha_orbs = set()
    n_eqs = 0
    for alpha, m6_val, m6_tot in constrained_alphas:
        if use_cyclic_reduction:
            best_rot = min(tuple(alpha[(v - s) % N] for v in range(N)) for s in range(N))
            if best_rot in seen_alpha_orbs:
                continue
            seen_alpha_orbs.add(best_rot)
        pairs = alpha_pairs[alpha]
        lhs_terms = []
        for i, j in pairs:
            factor = 1.0 if i == j else 2.0
            lhs_terms.append(factor * m3_weights[i] * m3_weights[j] * G_expr[i, j])
        cons.append(cp.sum(lhs_terms) == m6_val - t * m6_tot)
        n_eqs += 1

    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, f"{name} deg6 SOS status: {prob.status}"
    dt = time.perf_counter() - t0
    val_cubert = float(prob.value) ** (-1.0 / 3.0)
    return {
        "graph": name,
        "N": int(N),
        "dim_sym3": int(n_m3),
        "cyclic_block_dim": int(n_m3 // N) if (use_cyclic_reduction and N in (5, 7)) else int(n_m3),
        "n_constrained_monoms": int(len(constrained_alphas)),
        "n_zero_edge_monoms": int(n_zero_edge_monoms),
        "n_eqs": int(n_eqs),
        "t_opt": float(prob.value),
        "deg6_kron_sos_bound": round(val_cubert, 6),
        "time_s": round(dt, 3),
    }


def solve_deg6_m6_psd_kron(name: str, A: np.ndarray) -> Dict[str, Any]:
    """
    Exact D_N x S_3-reduced Kronecker-valid degree-6 SOS with M_6 >> 0 on V^3 x V^3
    (zeroed on non-edges of G^{ox 3}, diag = 1) AND M_6 - t J == G_SOS >> 0 in Sym^6(R^N).
    Decomposes M_6 into Z_N Fourier blocks of size N^2 x N^2 (25x25 on C5, 49x49 on C7).
    """
    t0 = time.perf_counter()
    N = len(A)
    A_eq = (A + np.eye(N, dtype=int)) > 0
    s3_perms = list(permutations(range(3)))

    def canon_m6_pair(t1: Tuple[int, int, int], t2: Tuple[int, int, int]) -> Tuple[int, int, int, int, int]:
        best = None
        for a, b in ((t1, t2), (t2, t1)):
            for p in s3_perms:
                pa = (a[p[0]], a[p[1]], a[p[2]])
                pb = (b[p[0]], b[p[1]], b[p[2]])
                for sgn in (1, -1):
                    sh = (sgn * pa[0]) % N
                    key = (
                        ((sgn * pa[1]) - sh) % N,
                        ((sgn * pa[2]) - sh) % N,
                        ((sgn * pb[0]) - sh) % N,
                        ((sgn * pb[1]) - sh) % N,
                        ((sgn * pb[2]) - sh) % N,
                    )
                    if best is None or key < best:
                        best = key
        assert best is not None
        return best

    edges_m6 = []
    pair_to_var: Dict[Tuple[int, int, int, int, int], int] = {}
    for d2 in range(N):
        for d3 in range(N):
            for s in range(N):
                if not A_eq[0, s]:
                    continue
                for e2p in range(N):
                    if not A_eq[d2, e2p]:
                        continue
                    e2 = (e2p - s) % N
                    for e3p in range(N):
                        if not A_eq[d3, e3p]:
                            continue
                        e3 = (e3p - s) % N
                        if s == 0 and d2 == e2 and d3 == e3:
                            continue
                        ck = canon_m6_pair((0, d2, d3), (s, e2p, e3p))
                        if ck not in pair_to_var:
                            pair_to_var[ck] = len(pair_to_var)
                        edges_m6.append((d2, d3, s, e2, e3, pair_to_var[ck]))

    n_m6_vars = len(pair_to_var)
    n2 = N * N
    m_vars = cp.Variable(n_m6_vars)
    t = cp.Variable(nonneg=True)
    cons: List[Any] = []
    for r in range((N + 1) // 2):
        rows_i, cols_j, vals_re, vals_im, var_ids = [], [], [], [], []
        for d2, d3, s, e2, e3, vid in edges_m6:
            ang = -2.0 * np.pi * r * s / float(N)
            rows_i.append(d2 * N + d3)
            cols_j.append(e2 * N + e3)
            var_ids.append(vid)
            vals_re.append(np.cos(ang))
            vals_im.append(np.sin(ang))
        flat_idx = np.array(rows_i) * n2 + np.array(cols_j)
        S_re = sparse.csc_matrix((vals_re, (flat_idx, var_ids)), shape=(n2 * n2, n_m6_vars))
        H_re = cp.reshape(S_re @ m_vars, (n2, n2), order="C") + np.eye(n2)
        if r == 0:
            cons.append(H_re >> 0)
        else:
            S_im = sparse.csc_matrix((vals_im, (flat_idx, var_ids)), shape=(n2 * n2, n_m6_vars))
            H_im = cp.reshape(S_im @ m_vars, (n2, n2), order="C")
            cons.append(cp.bmat([[H_re, -H_im], [H_im, H_re]]) >> 0)

    multisets3 = list(combinations_with_replacement(range(N), 3))
    n_m3 = len(multisets3)

    def mult_3(mu: Tuple[int, int, int]) -> float:
        d = 1
        for c in [mu.count(v) for v in set(mu)]:
            d *= math.factorial(c)
        return float(6 // d)

    def mult_6(alpha: Tuple[int, ...]) -> float:
        d = 1
        for c in alpha:
            if c > 1:
                d *= math.factorial(c)
        return float(720 // d)

    m3_w = np.array([mult_3(mu) for mu in multisets3])
    alpha_pairs: Dict[Tuple[int, ...], List[Tuple[int, int]]] = {}
    for i, mu in enumerate(multisets3):
        ab = [0] * N
        for v in mu:
            ab[v] += 1
        for j in range(i, n_m3):
            av = list(ab)
            for v in multisets3[j]:
                av[v] += 1
            alpha_pairs.setdefault(tuple(av), []).append((i, j))

    G_SOS = cp.Variable((n_m3, n_m3), symmetric=True)
    cons.append(G_SOS >> 0)

    def canon_alpha(a: Tuple[int, ...]) -> Tuple[int, ...]:
        return min(tuple(a[(v - sh) % N] for v in range(N)) for sh in range(N))

    orbit_alphas: Dict[Tuple[int, ...], List[Tuple[int, ...]]] = {}
    for alpha in alpha_pairs:
        orbit_alphas.setdefault(canon_alpha(alpha), []).append(alpha)
    ca_list = sorted(orbit_alphas.keys())
    ca_idx = {ca: i for i, ca in enumerate(ca_list)}
    n_eq = len(ca_list)

    gr_r, gr_c, gr_v = [], [], []
    t_coeffs = np.zeros(n_eq, dtype=float)
    for eq_i, ca in enumerate(ca_list):
        for alpha in orbit_alphas[ca]:
            t_coeffs[eq_i] += mult_6(alpha)
            for i, j in alpha_pairs[alpha]:
                w = (1.0 if i == j else 2.0) * m3_w[i] * m3_w[j]
                gr_r.append(eq_i)
                gr_c.append(i * n_m3 + j)
                gr_v.append(w)
    A_G = sparse.csc_matrix((gr_v, (gr_r, gr_c)), shape=(n_eq, n_m3 * n_m3))

    b_const = np.zeros(n_eq, dtype=float)
    mr_r, mr_c, mr_v = [], [], []
    for d2 in range(N):
        for d3 in range(N):
            a = [0] * N
            a[0] += 2
            a[d2] += 2
            a[d3] += 2
            b_const[ca_idx[canon_alpha(tuple(a))]] += float(N)
    m_acc: Dict[Tuple[int, int], float] = {}
    for d2, d3, s, e2, e3, vid in edges_m6:
        a = [0] * N
        for x in (0, d2, d3, s, (e2 + s) % N, (e3 + s) % N):
            a[x] += 1
        eq_i = ca_idx[canon_alpha(tuple(a))]
        m_acc[(eq_i, vid)] = m_acc.get((eq_i, vid), 0.0) + float(N)
    for (eq_i, vid), val in m_acc.items():
        mr_r.append(eq_i)
        mr_c.append(vid)
        mr_v.append(val)
    A_m = sparse.csc_matrix((mr_v, (mr_r, mr_c)), shape=(n_eq, n_m6_vars))

    cons.append(A_G @ cp.vec(G_SOS, order="C") == b_const + A_m @ m_vars - t_coeffs * t)
    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver=cp.SCS, eps=1e-6, max_iters=25000)
    assert prob.status == cp.OPTIMAL, f"{name} M6>>0 SOS status: {prob.status}"
    dt = time.perf_counter() - t0
    return {
        "graph": name,
        "N": int(N),
        "n_dn_s3_m6_vars": int(n_m6_vars),
        "n_eqs": int(n_eq),
        "t_opt": float(prob.value),
        "m6_psd_kron_bound": round(float(prob.value) ** (-1.0 / 3.0), 6),
        "time_s": round(dt, 3),
    }


# ---------------------------------------------------------------------------
# Part 2: Exact Supersaturation e_min(C_7^{ox n}, k) & Integrality Moments
# ---------------------------------------------------------------------------

def exact_supersaturation_c7() -> Dict[str, Any]:
    """
    Compute exact e_min(C_7^{ox n}, k) = min_{|S|=k} |E(C_7^{ox n}[S])|
    for n=1 (k=4..7, exact 2^7) and n=2 (k=11..15, exact HiGHS MILP <= 3s/call),
    plus exact Lovasz edge-weighted penalty 2 c_lov e_1 + 2 c_lov^2 e_2.
    """
    A1 = bk.adj_cycle(7)
    A2 = bk.build_standard_graphs()["C7_sq"]
    c_lov = -1.0 / (2.0 * np.cos(6.0 * np.pi / 7.0))
    theta7 = bk.THETA_C7_EXACT

    # n = 1 exhaustive
    n1_best = {k: 999 for k in range(4, 8)}
    for mask in range(1, 1 << 7):
        k = mask.bit_count()
        if k in n1_best:
            idx = [i for i in range(7) if (mask >> i) & 1]
            edges = int(np.sum(A1[np.ix_(idx, idx)]) // 2)
            if edges < n1_best[k]:
                n1_best[k] = edges

    # n = 2 exact MILP (f_0 = 1 fixed by vertex transitivity, <= 3s/call)
    N2 = 49
    edge_pairs = [(u, v) for u in range(N2) for v in range(u + 1, N2) if A2[u, v] == 1]
    n_e = len(edge_pairs)
    # Classify edges: Hamming-1 (one coord equal, weight c_lov) vs Hamming-2 (both differ, weight c_lov^2)
    is_hamming1 = []
    for u, v in edge_pairs:
        ux, uy = divmod(u, 7)
        vx, vy = divmod(v, 7)
        is_hamming1.append(ux == vx or uy == vy)
    lov_edge_weights = np.array([2.0 * (c_lov if h1 else (c_lov ** 2)) for h1 in is_hamming1], dtype=float)

    n_vars = N2 + n_e
    integrality = np.zeros(n_vars, dtype=int)
    integrality[:N2] = 1
    lb = np.zeros(n_vars, dtype=float)
    ub = np.ones(n_vars, dtype=float)
    lb[0] = 1.0  # fix f_0 = 1

    rows_r: List[int] = []
    rows_c: List[int] = []
    rows_v: List[float] = []
    for e_i, (u, v) in enumerate(edge_pairs):
        rows_r.extend([e_i, e_i, e_i])
        rows_c.extend([u, v, N2 + e_i])
        rows_v.extend([1.0, 1.0, -1.0])
    for u in range(N2):
        rows_r.append(n_e)
        rows_c.append(u)
        rows_v.append(1.0)
    A_mat = sparse.csc_matrix((rows_v, (rows_r, rows_c)), shape=(n_e + 1, n_vars))

    n2_rows = []
    for k in range(11, 16):
        l_con = np.concatenate([np.full(n_e, -np.inf), [float(k)]])
        u_con = np.concatenate([np.ones(n_e, dtype=float), [float(k)]])
        # Objective 1: exact e_min (min unweighted edge count)
        c_unw = np.zeros(n_vars, dtype=float)
        c_unw[N2:] = 1.0
        res1 = milp(
            c=c_unw,
            integrality=integrality,
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(A_mat, l_con, u_con),
            options={"time_limit": 2.5},
        )
        # Objective 2: exact min Lovasz weighted penalty
        c_lov_obj = np.zeros(n_vars, dtype=float)
        c_lov_obj[N2:] = lov_edge_weights
        res2 = milp(
            c=c_lov_obj,
            integrality=integrality,
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(A_mat, l_con, u_con),
            options={"time_limit": 2.5},
        )
        e_min = int(round(float(res1.fun)))
        lov_pen = float(res2.fun)
        n2_rows.append({
            "k": int(k),
            "e_min_edges": e_min,
            "optimal_exact": bool(res1.success),
            "min_lov_edge_penalty": round(lov_pen, 6),
            "normalized_pen_over_k": round(lov_pen / float(k), 6),
            "one_minus_k_over_theta2": round(1.0 - float(k) / (theta7 ** 2), 6),
        })

    return {"n1": {str(k): v for k, v in n1_best.items()}, "n2": n2_rows}


def integrality_polynomial_moments() -> List[Dict[str, Any]]:
    """
    Compute exact integrality-polynomial moments of c_I(z) in Z_{>=0}:
      Q2 = E[c_I(c_I - 1)],
      Q_out3 = E[(1 - 1_I) c_I (c_I - 1) (c_I - 2)],
      and exact distribution of c_I outside I across C5^{2,4,6} (lin/nonlin),
      C7^{1..6}(1109), C7_sq^{1,2,3}, and Haemers27.
    """
    with D6_WITNESS_PATH.open("r", encoding="utf-8") as f:
        w6_c7 = np.array(json.load(f)["words"], dtype=np.int64)
    I10 = np.array(bk.get_witness("C7_sq"), dtype=np.int64)
    I5 = np.array(bk.get_witness("C5_sq"), dtype=np.int64)

    def c5_lin(rows: Sequence[Sequence[int]]) -> np.ndarray:
        G = np.array(rows, dtype=np.int64) % 5
        coeffs = np.array(list(product(range(5), repeat=G.shape[0])), dtype=np.int64)
        return (coeffs @ G) % 5

    def c5_nonlin(n: int) -> np.ndarray:
        if n == 4:
            w = np.array([tuple(a.tolist() + b.tolist()) for a in I5 for b in I5], dtype=np.int64)
            w[:5, 3] = (w[:5, 3] + 1) % 5
        else:
            w = np.array([tuple(a.tolist() + b.tolist() + c.tolist()) for a in I5 for b in I5 for c in I5], dtype=np.int64)
            w[:5, 5] = (w[:5, 5] + 1) % 5
        return w

    def tp(base: np.ndarray, k: int) -> np.ndarray:
        cur = base
        for _ in range(k - 1):
            cur = np.array([tuple(a.tolist() + b.tolist()) for a in cur for b in base], dtype=np.int64)
        return cur

    # Shift-symmetric C7^4(105)
    s_vec = np.array([1, 2, 3, 1], dtype=np.int64)
    reps = np.array([(0, b, c, d) for b in range(7) for c in range(7) for d in range(7)], dtype=np.int64)
    t_vals = np.arange(7, dtype=np.int64)[:, None] * s_vec[None, :]
    d_arr = (reps[:, None, :] - reps[None, :, :]) % 7
    bad = np.zeros((len(reps), len(reps)), dtype=bool)
    for t in range(7):
        dt = (d_arr - t_vals[t][None, None, :]) % 7
        lee = np.minimum(dt, 7 - dt)
        bad |= np.all(lee <= 1, axis=2)
    cp_s = cp_model.CpModel()
    xs = [cp_s.NewBoolVar(f"x{i}") for i in range(len(reps))]
    for i in range(len(reps)):
        for j in range(i + 1, len(reps)):
            if bad[i, j]:
                cp_s.Add(xs[i] + xs[j] <= 1)
    cp_s.Maximize(sum(xs))
    slv = cp_model.CpSolver()
    slv.parameters.num_search_workers = 1
    slv.parameters.max_time_in_seconds = 2.5
    slv.Solve(cp_s)
    chosen = [i for i in range(len(reps)) if slv.Value(xs[i]) == 1]
    w4_shift105 = np.array([tuple(((reps[i] + t * s_vec) % 7).tolist()) for i in chosen for t in range(7)], dtype=np.int64)

    datasets = [
        ("C7", 7, np.array(bk.get_witness("C7"), dtype=np.int64)),
        ("C7_sq", 7, I10),
        ("C7_cube", 7, np.array(bk.get_witness("C7_cube"), dtype=np.int64)),
        ("C7_p4_shift105", 7, w4_shift105),
        ("C7_p4_best108", 7, np.array(bk.get_witness("C7_p4"), dtype=np.int64)),
        ("C7_p5_best367", 7, np.array(bk.get_witness("C7_p5"), dtype=np.int64)),
        ("C7_p6_best1109", 7, w6_c7),
        ("C7_sq_p2_100", 7, tp(I10, 2)),
        ("C7_sq_p3_1000", 7, tp(I10, 3)),
        ("C5_sq", 5, I5),
        ("C5_p4_lin25", 5, c5_lin([[1, 0, 1, 2], [0, 1, 2, 4]])),
        ("C5_p4_nonlin25", 5, c5_nonlin(4)),
        ("C5_p6_lin125", 5, c5_lin([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])),
        ("C5_p6_nonlin125", 5, c5_nonlin(6)),
    ]

    out = []
    for name, m, words in datasets:
        n = words.shape[1]
        N = m ** n
        K = len(words)
        pows = m ** np.arange(n - 1, -1, -1, dtype=np.int64)
        I_idx = words @ pows
        ind = np.zeros(N, dtype=np.float64)
        ind[I_idx] = 1.0
        f_hat = (np.fft.fftn(ind.reshape((m,) * n)) / float(N)).ravel()
        freqs = np.indices((m,) * n).reshape(n, N).T
        ball_1d = np.zeros(m, dtype=np.float64)
        ball_1d[0] = ball_1d[1] = ball_1d[-1] = 1.0
        ball_hat_n = np.prod(np.fft.fft(ball_1d)[freqs], axis=1)
        c_I = np.round(np.real(np.fft.ifftn((float(N) * ball_hat_n * f_hat).reshape((m,) * n)))).astype(np.int64).ravel()

        assert np.all(c_I[I_idx] == 1), f"{name} non-1 on I!"
        out_mask = np.ones(N, dtype=bool)
        out_mask[I_idx] = False
        c_out = c_I[out_mask]
        c_f = c_I.astype(np.float64)
        q2 = float(np.mean(c_f * (c_f - 1.0)))
        q_out3 = float(np.mean(np.where(out_mask, c_f * (c_f - 1.0) * (c_f - 2.0), 0.0)))
        out.append({
            "name": name,
            "N": int(N),
            "size_I": int(K),
            "Q2_c_cm1": round(q2, 6),
            "Q_out3_c_cm1_cm2": round(q_out3, 6),
            "frac_out_c0": round(float(np.mean(c_out == 0)), 6),
            "frac_out_c1": round(float(np.mean(c_out == 1)), 6),
            "frac_out_c2": round(float(np.mean(c_out == 2)), 6),
            "frac_out_c_ge3": round(float(np.mean(c_out >= 3)), 6),
        })

    # Also Haemers27 closed-neighborhood cover c_I = (I + A) 1_I for optimal size-6 MIS
    H27 = bk.build_standard_graphs()["Haemers27"]
    # Find MIS of size 6 via CP-SAT
    cp_h = cp_model.CpModel()
    xh = [cp_h.NewBoolVar(f"x{i}") for i in range(27)]
    for i in range(27):
        for j in range(i + 1, 27):
            if H27[i, j] == 1:
                cp_h.Add(xh[i] + xh[j] <= 1)
    cp_h.Maximize(sum(xh))
    slvh = cp_model.CpSolver()
    slvh.parameters.num_search_workers = 1
    slvh.Solve(cp_h)
    ind_h = np.array([slvh.Value(xh[i]) for i in range(27)], dtype=np.int64)
    c_h = (np.eye(27, dtype=np.int64) + H27) @ ind_h
    out_h = c_h[ind_h == 0]
    q2_h = float(np.mean(c_h * (c_h - 1)))
    q_out3_h = float(np.mean(np.where(ind_h == 0, c_h * (c_h - 1) * (c_h - 2), 0.0)))
    out.append({
        "name": "Haemers27_MIS6",
        "N": 27,
        "size_I": int(np.sum(ind_h)),
        "Q2_c_cm1": round(q2_h, 6),
        "Q_out3_c_cm1_cm2": round(q_out3_h, 6),
        "frac_out_c0": round(float(np.mean(out_h == 0)), 6),
        "frac_out_c1": round(float(np.mean(out_h == 1)), 6),
        "frac_out_c2": round(float(np.mean(out_h == 2)), 6),
        "frac_out_c_ge3": round(float(np.mean(out_h >= 3)), 6),
    })
    return out


# ---------------------------------------------------------------------------
# Main Runner
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("probe_deg6_sos_and_supersaturation.py — Cycle 25 Targets C & D")

    G = bk.build_standard_graphs()
    C5_chord = G["C5"].copy()
    C5_chord[0, 2] = C5_chord[2, 0] = 1
    C7_chord = G["C7"].copy()
    C7_chord[0, 2] = C7_chord[2, 0] = 1

    print("\n--- 1. Orbit-Reduced Degree-6 (3-Wise) Kronecker-Valid SOS (M25-P1) ---")
    sos_cases = [
        ("C5", G["C5"], True),
        ("C7", G["C7"], True),
        ("C7_compl", G["C7_compl"], True),
        ("C5_chord", C5_chord, False),
        ("C7_chord", C7_chord, False),
    ]
    deg6_res = []
    for nm, A, cyc in sos_cases:
        r = solve_deg6_kron_sos(nm, A, use_cyclic_reduction=cyc)
        deg6_res.append(r)
        print(
            f"  {nm:10s}: sym3={r['dim_sym3']:2d} (blk={r['cyclic_block_dim']:2d}), "
            f"zero_edge_monoms={r['n_zero_edge_monoms']:3d}, eqs={r['n_eqs']:3d}, "
            f"deg6_SOS={r['deg6_kron_sos_bound']:.6f} [{r['time_s']}s]"
        )

    deg6_m6_psd = []
    for nm, A in (("C5", G["C5"]), ("C7", G["C7"]), ("C7_compl", G["C7_compl"])):
        r2 = solve_deg6_m6_psd_kron(nm, A)
        deg6_m6_psd.append(r2)
        print(
            f"  [M6>>0 Kron] {nm:10s}: D_N x S_3 vars={r2['n_dn_s3_m6_vars']:3d}, "
            f"eqs={r2['n_eqs']:3d}, val={r2['m6_psd_kron_bound']:.6f} [{r2['time_s']}s]"
        )

    print("\n--- 2. Exact Supersaturation e_min(C_7^{ox n}, k) (M25-S1) ---")
    supersat = exact_supersaturation_c7()
    print("  n=1 exact e_min: " + ", ".join(f"k={k}:{v}" for k, v in supersat["n1"].items()))
    for r in supersat["n2"]:
        print(
            f"  n=2 k={r['k']:2d}: e_min={r['e_min_edges']:2d} (opt={r['optimal_exact']}), "
            f"min_lov_pen={r['min_lov_edge_penalty']:.4f}, pen/k={r['normalized_pen_over_k']:.6f}, "
            f"1-k/theta^2={r['one_minus_k_over_theta2']:+.6f}"
        )

    print("\n--- 3. Integrality-Polynomial Moments c_I(z) in Z_{>=0} (M25-S2) ---")
    int_moms = integrality_polynomial_moments()
    for r in int_moms:
        print(
            f"  {r['name']:15s} |I|={r['size_I']:4d}: Q2={r['Q2_c_cm1']:7.3f}, Q_out3={r['Q_out3_c_cm1_cm2']:8.3f} | "
            f"out(c=0:{r['frac_out_c0']:.3f}, c=1:{r['frac_out_c1']:.3f}, c=2:{r['frac_out_c2']:.3f}, c>=3:{r['frac_out_c_ge3']:.3f})"
        )

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_deg6_sos_and_supersaturation.py",
        "elapsed_s": round(elapsed, 3),
        "part1_deg6_poly_only_sos": deg6_res,
        "part1b_deg6_m6_psd_kron": deg6_m6_psd,
        "part2_supersaturation": supersat,
        "part3_integrality_moments": int_moms,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
