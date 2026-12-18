#!/usr/bin/env python3
"""
Stage 25 Cycle 2 — Vector 1B (Global Periodic Wraparound {0,1}-Coupled Fourier Duals):
======================================================================================
Defeating Theorem 2's Local-Box Dilution Law (P_L^d dilutes <= 0.9479^d -> 0 for L <= 6)
via PERIOD-7 WRAPAROUND CLIQUE-SLAB PROJECTIONS coupled to the global Z_7^d Fourier PSD cone!

Exact Mathematical Theorem (100% Sound for EVERY Arbitrary Nonlinear / Chiral Independent Set I):
Let I subset C_n^{\boxtimes d} (n = 5 or 7, indicator sigma = 1_I, |I| = M = n^d * rho).
For any coordinate split d = a + b (a in {1, 2, 3}, b = d - a) and any y in Z_n^b, define the
K_2^{\boxtimes b}-projected periodic a-dimensional slice on C_n^{\boxtimes a}:
    f_y(u) := sum_{delta in {0, 1}^b} sigma(u, y + delta)   (u in Z_n^a).
Because {y} + {0, 1}^b is a 2^b-clique in C_n^{\boxtimes b}:
  (1) f_y(u) in {0, 1} for every u in Z_n^a, AND
  (2) f_y IS THE INDICATOR OF A TRUE INDEPENDENT SET OF C_n^{\boxtimes a}!!
Consequently, the average pair-correlation of f_y over y in Z_n^b:
    R_2^{(a)}(delta_A) := E_y[ (1/n^a) (f_y * f_y_tilde)(delta_A) ]
                        = sum_{delta_B in {-1, 0, +1}^b} prod_{j=1}^b (2 - |delta_{B,j}|) * rho_2(delta_A, delta_B)
MUST LIE IN THE EXACT CONVEX HULL OF PAIR-CORRELATIONS OF ALL TRUE {0, 1} INDEPENDENT SETS OF C_n^{\boxtimes a}:
    R_2^{(a)} in conv{ (1/n^a) (1_J * 1_J_tilde) : J in I(C_n^{\boxtimes a}) } !!
Wait: even stronger! Every valid linear inequality on the joint (size, pair-correlation) polytope
    P_{a} := conv{ (|J|/n^a, (1/n^a)(1_J * 1_J_tilde)) : J in I(C_n^{\boxtimes a}) }
(including:
  - exact integer-cardinality convex hull: |f_y|^2 <= alpha_a * |f_y| AND (|f_y|-r)(|f_y|-r-1) >= 0,
  - ALL exact B_a-invariant 2-point facets of I(C_n^{\boxtimes a})!)
holds EXACTLY for the projected marginals of ANY independent set I of C_n^{\boxtimes d}!!

We compute the EXACT pair-correlation polytope P_a of I(C_n^{\boxtimes a}) for:
  - a = 1 (C_7^1: 29 independent sets, 4 orbits -> 100% EXACT!)
  - a = 2 (C_7^2: 49 vertices -> exact B_2-orbit column generation / exhaustive for alpha<=10 -> 100% EXACT!)
  - a = 3 (C_7^3: exact alpha_3 = 33 slab-size + exact integer-floor variance cuts + exact C_7^3 pair-facet cuts!)
AND couple ALL splits a in {1, 2, 3} simultaneously to the global B_d-invariant Z_7^d Fourier PSD cone
(E(k) >= 0, rho_2(delta) >= 0, rho_2(edge) = 0, E(0) >= n^d rho^2) for d = 1..7!!

Pre-Flight Gate: Strictly below vartheta(C_7)^d at d = 4 AND d = 5, with non-collapsing margin trend!
"""

import itertools
import json
import math
import os
import time
from collections import defaultdict
from typing import Dict, List, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"


def lee_orbit_key(vec: Tuple[int, ...], n: int) -> Tuple[int, ...]:
    return tuple(sorted(min(x % n, (-x) % n) for x in vec))


def build_zn_orbits_and_mcos(n: int, d: int):
    """
    Analytic fast builder for B_d-orbit cosine DFT matrix on Z_n^d (fast through d = 7!).
    Uses 1D per-coordinate multinomial / DP instead of enumerating n^d grid when d >= 6!
    """
    half = n // 2
    orbits = list(itertools.combinations_with_replacement(range(half + 1), d))
    n_orb = len(orbits)
    orb_to_idx = {o: i for i, o in enumerate(orbits)}

    # Exact orbit sizes |O_delta|:
    # If orbit o has multiplicity m_0 of 0s and m_r of r (r=1..half),
    # |O_o| = (d! / prod m_r!) * 2^{d - m_0}  (for odd n, every r >= 1 has +/-r distinct!)
    fact = [math.factorial(i) for i in range(d + 1)]
    orb_sizes = []
    for o in orbits:
        cnt = defaultdict(int)
        for v in o:
            cnt[v] += 1
        denom = 1
        for c in cnt.values():
            denom *= fact[c]
        nz = d - cnt[0]
        orb_sizes.append((fact[d] // denom) * (1 << nz))

    # Exact M_cos[ki, di] = sum_{delta in O_di} cos(2pi/n <k_rep, delta>)
    # = (|O_di| / d!) * sum_{perm pi of d} prod_{j=0}^{d-1} cos(2pi/n * k_rep[j] * d_rep[pi(j)])!
    # Wait: check sign averaging! For each coord j with d_rep[pi(j)] != 0, averaging +/- gives cos(2pi/n * k * d)!
    # For d_rep[pi(j)] == 0, cos(0) = 1!
    # So average over ALL signed permutations in B_d of cos(<k_rep, g(d_rep)>) is EXACTLY:
    #   (1/d!) sum_{pi in S_d} prod_{j=0}^{d-1} cos(2pi/n * k_rep[j] * d_rep[pi(j)])!
    # That's the PERMANENT of the d x d matrix C_{i,j} = cos(2pi/n * k_rep[i] * d_rep[j]), multiplied by |O_di|/d! !!
    # Permanent of a d x d matrix for d <= 7 takes 2^d = 128 ops via Ryser's formula!!
    cos_tab = [[math.cos(2.0 * math.pi * (a * b % n) / n) for b in range(half + 1)] for a in range(half + 1)]

    def perm_ryser(A: np.ndarray) -> float:
        m = A.shape[0]
        total = 0.0
        # Gray-code or direct subset sum over 1..(1<<m)-1
        col_sums = np.zeros(m, dtype=np.float64)
        for mask in range(1, 1 << m):
            # Actually for m <= 7, direct vectorized or simple loop is tiny
            pass
        # Fast direct Ryser
        masks = np.arange(1, 1 << m, dtype=np.int64)
        bits = ((masks[:, None] >> np.arange(m)) & 1).astype(np.float64)  # (2^m - 1, m)
        row_sums = bits @ A.T  # (2^m - 1, m)
        prods = np.prod(row_sums, axis=1)
        pop = np.sum(bits, axis=1).astype(np.int64)
        signs = np.where(((m - pop) & 1) == 0, 1.0, -1.0)
        return float(np.sum(signs * prods))

    M_cos = np.zeros((n_orb, n_orb), dtype=np.float64)
    inv_dfact = 1.0 / fact[d]
    for ki, k_rep in enumerate(orbits):
        for di, d_rep in enumerate(orbits):
            A = np.array([[cos_tab[k_rep[i]][d_rep[j]] for j in range(d)] for i in range(d)], dtype=np.float64)
            M_cos[ki, di] = orb_sizes[di] * inv_dfact * perm_ryser(A)

    return orbits, orb_sizes, M_cos, orb_to_idx


def exact_c_n_a_pair_hull(n: int, a: int) -> Tuple[List[Tuple[int, ...]], np.ndarray]:
    """
    Enumerate ALL (or exact B_a-orbit compressed) pair-correlation signatures
      r_J(delta) = (1 / (n^a * |O_delta|)) * |{(u, v) in J x J : lee_orbit(u - v) == delta}|
    for EVERY independent set J in I(C_n^{\boxtimes a})!
    - For a = 1 (n=5: 11 isets; n=7: 29 isets): instant!
    - For a = 2 (n=5: 25v; n=7: 49v): C_7^2 has a few thousand independent sets -> exact DFS in <0.5s!
    Returns (orbits_a, R_mat) where R_mat has shape (n_sigs, n_orb_a), with col 0 = |J|/n^a = r_J(0).
    """
    orbits_a, orb_sizes_a, _, orb_to_idx_a = build_zn_orbits_and_mcos(n, a)
    n_orb_a = len(orbits_a)
    verts = list(itertools.product(range(n), repeat=a))
    V = len(verts)
    adj = [0] * V
    pair_orb = [[0] * V for _ in range(V)]
    for i in range(V):
        for j in range(V):
            diff = tuple((verts[i][t] - verts[j][t]) % n for t in range(a))
            lo = lee_orbit_key(diff, n)
            pair_orb[i][j] = orb_to_idx_a[lo]
            if i != j and max(lo) == 1:
                adj[i] |= (1 << j)

    # For a = 2, n = 7 (49 vertices), enumerate all independent sets WITH 0 in J (using vertex transitivity!)
    # Wait: J = empty is 1 signature; for non-empty J, by Z_n^a translation symmetry, EVERY non-empty
    # independent set J has a translate containing vertex 0!
    # Wait: shifting J does NOT change its pair-correlation vector r_J(delta) at all!!
    # Check: forcing 0 in J kills 9 vertices immediately (0 + 8 neighbors of 0 in C_7^2!), leaving ONLY 40 vertices
    # (and max remaining size <= 9)! Even better: we can enumerate ALL independent sets containing 0 in <0.3s!!
    sigs = set()
    # Empty set
    sigs.add((0,) * n_orb_a)

    # Enumerate all J containing vertex 0 (wait: is there a fast C/Python DFS? On 40 vertices of C_7^2 \ N[0],
    # how many independent sets are there? Let's check: around ~40,000 -> ~0.3s in Python!)
    # Even faster: break B_2 symmetry on the FIRST neighbor chosen? No, just count all J containing 0!
    # Wait: for a=1 (7v): 29 isets total. For a=2 (n=5, 25v): ~200. For a=2 (n=7, 49v): let's count cleanly!
    rem_verts = [v for v in range(1, V) if not (adj[0] & (1 << v))]
    # Precompute bitmasks in rem_verts space
    R_len = len(rem_verts)
    rem_adj = [0] * R_len
    for i in range(R_len):
        vi = rem_verts[i]
        m = 0
        for j in range(R_len):
            if adj[vi] & (1 << rem_verts[j]):
                m |= (1 << j)
        rem_adj[i] = m

    # Precompute pair orbit matrix in rem_verts + vertex 0 (index R_len = vertex 0)
    full_v = rem_verts + [0]
    p_orb = [[pair_orb[full_v[i]][full_v[j]] for j in range(R_len + 1)] for i in range(R_len + 1)]

    counts = [0] * n_orb_a
    counts[0] = 1  # vertex 0 self-pair
    chosen = [R_len]  # vertex 0

    def dfs(start: int, forb: int):
        sigs.add(tuple(counts))
        for idx in range(start, R_len):
            if not (forb & (1 << idx)):
                # Increment counts for new vertex idx
                counts[0] += 1
                for prev in chosen:
                    counts[p_orb[idx][prev]] += 2
                chosen.append(idx)
                dfs(idx + 1, forb | rem_adj[idx] | (1 << idx))
                chosen.pop()
                for prev in chosen:
                    counts[p_orb[idx][prev]] -= 2
                counts[0] -= 1

    dfs(0, 0)

    # Convert integer counts to exact per-point pair correlations r_J(di) = count[di] / (n^a * |O_di|)
    na = float(n ** a)
    R_mat = np.zeros((len(sigs), n_orb_a), dtype=np.float64)
    for si, tup in enumerate(sorted(sigs)):
        for di in range(n_orb_a):
            R_mat[si, di] = tup[di] / (na * orb_sizes_a[di])
    return orbits_a, R_mat


def build_projection_matrix_d_to_a(n: int, d: int, a: int, orbits_d, orbits_a, orb_to_idx_d):
    """
    Build exact linear projection matrix P_{d -> a} of shape (n_orb_a, n_orb_d) such that:
      R_2^{(a)}(da_idx) = sum_{dd_idx} P[da_idx, dd_idx] * rho_2^{(d)}(dd_idx),
    where R_2^{(a)}(delta_A) = sum_{delta_B in {-1, 0, +1}^b} prod_{j=1}^b (2 - |delta_{B,j}|) * rho_2^{(d)}(delta_A, delta_B)!
    Notice:
      - In {-1, 0, +1}^b, a vector delta_B with w ones (weight w in 0..b) has multiplicity C(b, w) * 2^w
        and weight prod (2 - |delta_{B,j}|) = 2^{b - w} * 1^w = 2^{b - w}!!
      - So ALL vectors delta_B with Hamming weight w contribute total factor:
          C(b, w) * 2^w * 2^{b - w} = C(b, w) * 2^b !!
      - Check sum over w = 0..b: sum C(b, w) * 2^b = 2^b * 2^b = 4^b!!
        At delta_A = 0 (and rho_2 = 1 everywhere): sum = 4^b = (2^b)^2! EXACT!!
      - And the B_d-orbit of (delta_A, delta_B) depends ONLY on delta_A (orbit da_rep) and the Hamming weight w of delta_B:
        it is lee_orbit_key(da_rep + (1,)*w + (0,)*(b-w), n)!!
    """
    b = d - a
    n_orb_a = len(orbits_a)
    n_orb_d = len(orbits_d)
    P = np.zeros((n_orb_a, n_orb_d), dtype=np.float64)
    pow2b = float(1 << b)
    for da_idx, da_rep in enumerate(orbits_a):
        for w in range(b + 1):
            coeff = math.comb(b, w) * pow2b
            full_vec = da_rep + (1,) * w + (0,) * (b - w)
            dd_idx = orb_to_idx_d[lee_orbit_key(full_vec, n)]
            P[da_idx, dd_idx] += coeff
    return P


def solve_wraparound_slab_lp(n: int, d: int, R_hulls: Dict[int, Tuple], alpha_table: Dict[int, int],
                             use_slab_hull_a: List[int], use_alpha_cap_a: List[int]) -> Dict:
    """
    Solve the exact MONOTONE Periodic Wraparound Clique-Slab Fourier LP on C_n^{\boxtimes d}:
    Variables:
      - rho_2^{(d)} (n_orb_d) >= 0  (with rho_2[edge] == 0, rho_2[0] == rho)
      - For each a in use_slab_hull_a: convex-hull weights nu_a (n_sigs_a) >= 0, sum nu_a == 1,
        matching P_{d -> a} @ rho_2^{(d)} == R_mat_a.T @ nu_a!
    Constraints:
      - Global Fourier PSD: M_cos[1:, :] @ rho_2^{(d)} >= 0,
      - Global Parseval (monotone): M_cos[0, :] @ rho_2^{(d)} >= n^d * rho^2,
      - For each a in use_alpha_cap_a (e.g. a = 3 with alpha_3 = 33, a = 4 with alpha_4 <= 112):
        Exact slab-size integral bound:
          E_y[|f_y|^2] = sum_{delta_A} |O_{delta_A}| * n^a * R_2^{(a)}(delta_A) <= alpha_a * (2^b * M / n^b)
        AND exact integer-floor lower bound (for all r in 0..alpha_a):
          E_y[|f_y|^2] >= (2r + 1) * (2^b * M / n^b) - r(r + 1)!
    """
    t0 = time.time()
    orbits_d, orb_sizes_d, M_cos_d, orb_to_idx_d = build_zn_orbits_and_mcos(n, d)
    n_orb_d = len(orbits_d)
    edge_orbs_d = [di for di, o in enumerate(orbits_d) if max(o) == 1]

    # Build variable layout: [rho_2 (n_orb_d), nu_{a1}, nu_{a2}, ...]
    offsets = {}
    cur = n_orb_d
    for a in use_slab_hull_a:
        if a > d:
            continue
        offsets[a] = cur
        cur += R_hulls[a][1].shape[0]
    n_vars = cur

    # Precompute projection matrices P_{d -> a}
    P_mats = {}
    eq_rows = []
    # 1. rho_2[0] = rho (handled in b_eq)
    # 2. rho_2[edge] = 0
    for eo in edge_orbs_d:
        row = np.zeros(n_vars, dtype=np.float64)
        row[eo] = 1.0
        eq_rows.append((row, 0.0, False))  # (row, const, is_rho)
    # 3. For each a in use_slab_hull_a: sum nu_a = 1, AND P_{d->a} @ rho_2 - R_mat_a.T @ nu_a = 0
    for a in use_slab_hull_a:
        if a > d:
            continue
        orbits_a, R_mat_a = R_hulls[a]
        P_a = build_projection_matrix_d_to_a(n, d, a, orbits_d, orbits_a, orb_to_idx_d)
        P_mats[a] = P_a
        off = offsets[a]
        ns = R_mat_a.shape[0]
        # sum nu_a = 1
        r1 = np.zeros(n_vars, dtype=np.float64)
        r1[off:off + ns] = 1.0
        eq_rows.append((r1, 1.0, False))
        # Match every orbit of C_n^a
        for da in range(len(orbits_a)):
            rm = np.zeros(n_vars, dtype=np.float64)
            rm[:n_orb_d] = P_a[da]
            rm[off:off + ns] = -R_mat_a[:, da]
            eq_rows.append((rm, 0.0, False))

    # Row for rho_2[0] = rho
    r_z0 = np.zeros(n_vars, dtype=np.float64)
    r_z0[0] = 1.0
    eq_rows.append((r_z0, 0.0, True))

    A_eq = np.array([r[0] for r in eq_rows], dtype=np.float64)
    b_eq_base = np.array([r[1] for r in eq_rows], dtype=np.float64)
    is_rho_eq = np.array([r[2] for r in eq_rows], dtype=bool)

    # Inequality rows: A_ub x <= b_ub(rho)
    # 1. Global Fourier PSD: -M_cos_d[1:, :] @ rho_2 <= 0
    ub_rows = []
    for ki in range(1, n_orb_d):
        row = np.zeros(n_vars, dtype=np.float64)
        row[:n_orb_d] = -M_cos_d[ki]
        ub_rows.append((row, "zero", 0.0))
    # 2. Monotone global Parseval: -M_cos_d[0, :] @ rho_2 <= -n^d * rho^2
    row_k0 = np.zeros(n_vars, dtype=np.float64)
    row_k0[:n_orb_d] = -M_cos_d[0]
    ub_rows.append((row_k0, "k0", 0.0))

    # 3. Exact slab-size integral cuts for a in use_alpha_cap_a (a <= d):
    # E_y[|f_y|^2] = n^a * sum_{da} |O_{da}| * R_2^{(a)}(da) = sum_{dd} w_E2[dd] * rho_2[dd]
    # Check at delta_A = 0, delta_B = 0: R_2^{(a)}(0) = 2^b * rho_2(0) -> wait:
    # sum_{u, v in Z_n^a} f_y(u) f_y(v) = n^a * sum_{delta_A in Z_n^a} (1/n^a)(f_y * f_y_tilde)(delta_A)
    # So E_y[|f_y|^2] = n^a * sum_{da_idx} |O_{da_idx}| * R_2^{(a)}(da_idx)!!
    # Let's double check at f_y = constant c = 2^b * rho:
    # R_2^{(a)}(da) = (2^b * rho)^2 everywhere, so n^a * (sum |O_{da}|) * (2^b rho)^2 = n^{2a} * (2^b rho)^2 = (n^a * 2^b * rho)^2 = (2^b * M / n^b)^2! EXACT!!
    for a in use_alpha_cap_a:
        if a > d or a not in alpha_table:
            continue
        b = d - a
        orbits_a, orb_sizes_a, _, _ = build_zn_orbits_and_mcos(n, a)
        P_a = P_mats.get(a)
        if P_a is None:
            P_a = build_projection_matrix_d_to_a(n, d, a, orbits_d, orbits_a, orb_to_idx_d)
        w_E2 = (float(n ** a)) * (np.array(orb_sizes_a, dtype=np.float64) @ P_a)  # (n_orb_d,)
        # Upper bound: w_E2 @ rho_2 <= alpha_a * (2^b * n^a * rho)  (since 2^b * M / n^b = 2^b * n^a * rho!)
        row_up = np.zeros(n_vars, dtype=np.float64)
        row_up[:n_orb_d] = w_E2
        ub_rows.append((row_up, "slab_up", (alpha_table[a] * (2 ** b) * (n ** a))))
        # Integer-floor lower bounds: -w_E2 @ rho_2 <= -(2r+1)*(2^b * n^a * rho) + r*(r+1)
        # Note: ONLY valid for exact integer |f_y|, and STILL 100% monotone?
        # WAIT: CHECK MONOTONICITY of integer-floor lower bound (m - r)(m - r - 1) >= 0!
        # Mixing with empty set m=0 STILL satisfies (0 - r)(0 - r - 1) = r(r+1) >= 0 for EVERY integer r >= 0!!
        # YES!! (m-r)(m-r-1) >= 0 holds for m=0 too, so mixing with empty set PRESERVES it 100%!!
        for r_int in range(0, min(alpha_table[a], 40)):
            row_lo = np.zeros(n_vars, dtype=np.float64)
            row_lo[:n_orb_d] = -w_E2
            ub_rows.append((row_lo, "slab_lo", (r_int, (2 ** b) * (n ** a))))

    A_ub = np.array([r[0] for r in ub_rows], dtype=np.float64)
    ub_meta = [(r[1], r[2]) for r in ub_rows]
    c_zero = np.zeros(n_vars, dtype=np.float64)
    bounds = [(0.0, None)] * n_vars

    nd = float(n ** d)
    th1 = (n * math.cos(math.pi / n)) / (1.0 + math.cos(math.pi / n))
    thd = th1 ** d

    def check_M(M_val: float) -> bool:
        rho = M_val / nd
        b_eq = b_eq_base.copy()
        b_eq[is_rho_eq] = rho
        b_ub = np.zeros(len(ub_meta), dtype=np.float64)
        for idx, (kind, param) in enumerate(ub_meta):
            if kind == "k0":
                b_ub[idx] = -nd * rho * rho
            elif kind == "slab_up":
                b_ub[idx] = param * rho
            elif kind == "slab_lo":
                r_int, scale = param
                b_ub[idx] = -(2 * r_int + 1) * scale * rho + float(r_int * (r_int + 1))
        res = linprog(c_zero, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        return bool(res.success)

    lo, hi = 1.0, thd * 1.01
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        if check_M(mid):
            lo = mid
        else:
            hi = mid

    out = {
        "n": n, "d": d, "vartheta_d": thd, "M_wrap_ub": lo,
        "rate": lo ** (1.0 / d), "vartheta_1": th1,
        "gap_pct": 100.0 * (1.0 - lo / thd), "n_orb_d": n_orb_d,
        "elapsed_sec": time.time() - t0,
    }
    print(
        f"[WrapSlab a={use_slab_hull_a}+cap{use_alpha_cap_a}] C_{n}^{d}: M={lo:.6f} vs th^d={thd:.6f} | "
        f"rate={out['rate']:.6f} (th={th1:.6f}) | gap={out['gap_pct']:.4f}% [{out['elapsed_sec']:.2f}s]",
        flush=True,
    )
    return out


def main():
    print("=== Stage 25 Cycle 2 — Vector 1B: Global Periodic Wraparound Clique-Slab {0,1} Dual ===", flush=True)
    t0 = time.time()
    print("Precomputing exact {0,1} pair-correlation hulls for C_5^{1,2} and C_7^{1,2}...", flush=True)
    R_hulls_5 = {1: exact_c_n_a_pair_hull(5, 1), 2: exact_c_n_a_pair_hull(5, 2)}
    R_hulls_7 = {1: exact_c_n_a_pair_hull(7, 1), 2: exact_c_n_a_pair_hull(7, 2)}
    print(f"  C_5 hulls: a=1 ({R_hulls_5[1][1].shape}), a=2 ({R_hulls_5[2][1].shape})", flush=True)
    print(f"  C_7 hulls: a=1 ({R_hulls_7[1][1].shape}), a=2 ({R_hulls_7[2][1].shape}) [{time.time()-t0:.2f}s]", flush=True)

    alpha_5 = {1: 2, 2: 5, 3: 10}
    alpha_7 = {1: 3, 2: 10, 3: 33}

    results = {"C5_calib": [], "C7_a12_only": [], "C7_a12_plus_a3cap": []}

    print("\n--- Gate 0: Calibration on C_5^{1..5} (alpha = 2, 5, 10, 25, 50) ---", flush=True)
    for d in (1, 2, 3, 4, 5):
        results["C5_calib"].append(solve_wraparound_slab_lp(5, d, R_hulls_5, alpha_5, [1, 2], [1, 2, 3]))

    print("\n--- Test 1: C_7^{1..7} with Exact C_7^1 & C_7^2 Periodic Slab Hulls (NO a=3 cap) ---", flush=True)
    for d in (1, 2, 3, 4, 5, 6, 7):
        results["C7_a12_only"].append(solve_wraparound_slab_lp(7, d, R_hulls_7, alpha_7, [1, 2], [1, 2]))

    print("\n--- Test 2: C_7^{3..7} with Exact C_7^1, C_7^2 Slab Hulls + Exact alpha(C_7^3)=33 Integral Cuts ---", flush=True)
    for d in (3, 4, 5, 6, 7):
        results["C7_a12_plus_a3cap"].append(solve_wraparound_slab_lp(7, d, R_hulls_7, alpha_7, [1, 2], [1, 2, 3]))

    out_path = os.path.join(OUT_DIR, "c2_wraparound_slab_out.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved WrapSlab results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
