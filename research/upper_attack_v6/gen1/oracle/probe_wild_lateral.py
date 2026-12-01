#!/usr/bin/env python3
"""
probe_wild_lateral.py — Gen 1 Phase B Numerical Probe for `@theorist-wild`
Tests Probes W-P1, W-P2, W-P3, W-P4 from `gen1/wild/gen1_proposal.md`:
  - W-P1: Exact transfer operators T_1^(C5), T_1^(C7c), T_1^(C7) spectra, bipartite pairing
          defects delta_k(lam), frustration ratio rho_frust(lam), exact Lee-Yang roots, and
          7-slice cardinality & Heavy/Light patterns across S2..S5, S5_lin, S10.
  - W-P2: Exact additive energy E(S), max p2(a), enhanced Cayley Lovasz ratio, AND the
          CRITICAL d=2,3,4 4-Point Box-Correlation feasibility test (Prop W2.2) on the
          exact d=4 Bochner+Clique super-ghost p*_4 (val = 121.152193 = theta(C7)^4)!
  - W-P3: Multiplicative-orthogonality moments, coordinate-type fractions, exact Hirschman
          excess entropy Delta H(S)/d across S1..S5, S5_lin, S10 (exact 7^10!), C5^2,
          C7 x C7_compl, and d=4..6 Bochner+Clique fake solutions p*.
  - W-P4: Catalytic minrank surviving-window audit under Lemma W0.3 (Paley P_q, C5^m, C9, C11).

Compute hygiene: single-threaded, memory-capped (<= 2GB), <= 90s.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.optimize as sopt
import scipy.sparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lab_harness as lh

THETA7 = lh.THETA_C7_EXACT


# =============================================================================
# Probe W-P1: Transfer Operator, Lee-Yang Zeros & 7-Slice Patterns
# =============================================================================

def all_indep_sets(A: np.ndarray) -> List[int]:
    """Return all independent sets of graph A as bitmasks."""
    n = A.shape[0]
    nbr_mask = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= (1 << j)
        nbr_mask[i] = m
    indep = []
    for mask in range(1 << n):
        ok = True
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            if mask & nbr_mask[v]:
                ok = False
                break
            tmp ^= lsb
        if ok:
            indep.append(mask)
    return indep


def transfer_operator_matrix(A: np.ndarray, lam: float) -> Tuple[np.ndarray, List[int]]:
    indep = all_indep_sets(A)
    M = len(indep)
    n = A.shape[0]
    nbr_mask = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= (1 << j)
        nbr_mask[i] = m
    # Closed neighborhood of a mask
    closed_nbr = []
    for s in indep:
        cn = s
        tmp = s
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            cn |= nbr_mask[v]
            tmp ^= lsb
        closed_nbr.append(cn)

    T = np.zeros((M, M), dtype=np.float64)
    sizes = [s.bit_count() for s in indep]
    for i in range(M):
        for j in range(M):
            if (indep[i] & closed_nbr[j]) == 0:
                T[i, j] = lam ** (0.5 * (sizes[i] + sizes[j]))
    return T, sizes


def exact_indep_poly_from_transfer(A: np.ndarray, cycle_len: int) -> List[int]:
    """Exact integer coefficients of Z_{C_{cycle_len} x G}(lam) = Tr(T_poly^{cycle_len})."""
    indep = all_indep_sets(A)
    M = len(indep)
    n = A.shape[0]
    nbr_mask = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= (1 << j)
        nbr_mask[i] = m
    closed_nbr = []
    for s in indep:
        cn = s
        tmp = s
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            cn |= nbr_mask[v]
            tmp ^= lsb
        closed_nbr.append(cn)
    sizes = [s.bit_count() for s in indep]
    adj = [[j for j in range(M) if (indep[i] & closed_nbr[j]) == 0] for i in range(M)]
    max_deg = max(sizes) * cycle_len

    # DP over paths of length cycle_len starting at each i
    coeffs = [0] * (max_deg + 1)
    for start in range(M):
        dp = {start: {sizes[start]: 1}}
        for step in range(1, cycle_len):
            nxt: Dict[int, Dict[int, int]] = {}
            for u, poly in dp.items():
                for v in adj[u]:
                    if step == cycle_len - 1 and start not in adj[v]:
                        continue
                    sv = sizes[v]
                    d_v = nxt.setdefault(v, {})
                    for deg, cnt in poly.items():
                        d_v[deg + sv] = d_v.get(deg + sv, 0) + cnt
            dp = nxt
        for u, poly in dp.items():
            for deg, cnt in poly.items():
                coeffs[deg] += cnt
    while len(coeffs) > 1 and coeffs[-1] == 0:
        coeffs.pop()
    return coeffs


def eval_poly_log(coeffs: List[int], lam: float) -> float:
    """High-precision log Z(lam) from exact positive integer coefficients."""
    terms = [math.log(c) + k * math.log(lam) for k, c in enumerate(coeffs) if c > 0]
    m = max(terms)
    return m + math.log(sum(math.exp(t - m) for t in terms))


def run_wp1(suite: Dict[str, lh.BenchGraph], wits: Dict[str, Any]) -> Dict[str, Any]:
    print("=== Probe W-P1: Transfer Operator Spectrum, Frustration & 7-Slice Patterns ===")
    res: Dict[str, Any] = {"operators": {}, "lee_yang": {}, "slice_patterns": {}}
    lams = [0.1, 1.0, 10.0, 100.0, 1e4]

    # Exact independence polynomials for frustration ratios & Lee-Yang zeros
    poly_c5_5 = exact_indep_poly_from_transfer(suite["C5"].A, 5)
    poly_c5_6 = exact_indep_poly_from_transfer(suite["C5"].A, 6)
    poly_c7_7 = exact_indep_poly_from_transfer(suite["C7"].A, 7)
    poly_c7_8 = exact_indep_poly_from_transfer(suite["C7"].A, 8)
    poly_c7c_7 = exact_indep_poly_from_transfer(suite["C7_compl"].A, 7)

    assert len(poly_c5_5) - 1 == 5 and poly_c5_5[-1] == 10
    assert len(poly_c7_7) - 1 == 10
    assert len(poly_c7c_7) - 1 == 7 and poly_c7c_7[-1] == 14

    for label, poly in [("C5^2", poly_c5_5), ("C7xC7c", poly_c7c_7), ("C7^2", poly_c7_7), ("C8xC7", poly_c7_8)]:
        # Roots of sum c_k x^k = 0 -> np.roots expects highest degree first
        roots = np.roots(list(reversed(poly)))
        mags = np.abs(roots)
        res["lee_yang"][label] = {
            "deg": len(poly) - 1,
            "lead_coeff": int(poly[-1]),
            "lam_c": float(np.min(mags)),
            "R_max": float(np.max(mags)),
            "max_Re_root": float(np.max(roots.real)),
            "num_real_neg_roots": int(np.sum((np.abs(roots.imag) < 1e-8) & (roots.real < 0))),
        }
        ly = res["lee_yang"][label]
        print(f"  Lee-Yang {label:7s}: deg={ly['deg']:2d}, lead={ly['lead_coeff']:4d}, lam_c={ly['lam_c']:.6f}, R_max={ly['R_max']:.6f}, max_Re={ly['max_Re_root']:.6f}")

    for name, gkey, odd_p, even_p, cyc in [
        ("T1_C5", "C5", poly_c5_5, poly_c5_6, 5),
        ("T1_C7c", "C7_compl", poly_c7c_7, None, 7),
        ("T1_C7", "C7", poly_c7_7, poly_c7_8, 7),
    ]:
        A = suite[gkey].A
        rows = []
        print(f"\n  Operator {name}:")
        for lam in lams:
            T, _ = transfer_operator_matrix(A, lam)
            ev = np.sort(np.linalg.eigvalsh(T))[::-1]
            M = len(ev)
            top5 = ev[:5].tolist()
            bot5 = ev[-5:][::-1].tolist()  # most negative first
            defects = [float(top5[k] + bot5[k]) for k in range(5)]
            frust = None
            if even_p is not None:
                frust = ((cyc + 1) / cyc) * (eval_poly_log(odd_p, lam) / eval_poly_log(even_p, lam))
            rows.append({
                "lam": lam,
                "M": M,
                "top5": top5,
                "bot5": bot5,
                "delta_1_5": defects,
                "delta_1_over_mu1": defects[0] / top5[0],
                "rho_frust": frust,
            })
            fstr = f"{frust:.6f}" if frust is not None else "   N/A  "
            print(
                f"    lam={lam:7.1f} | mu1={top5[0]:11.4f} | muM={bot5[0]:11.4f} | "
                f"d1={defects[0]:10.4f} (d1/mu1={defects[0]/top5[0]:.5f}) | d2={defects[1]:9.4f} | rho_frust={fstr}"
            )
        res["operators"][name] = rows

    # 7-slice cardinality & Heavy/Light patterns across S2..S5, S5_lin, S10
    alpha_prev = {2: 3, 3: 10, 4: 33, 5: 108}  # exact or best-known alpha_{d-1}
    print("\n  7-Slice Cardinality & Heavy/Light Patterns:")
    for wname in ("S2", "S3", "S4", "S5", "S5_lin"):
        pts = wits[wname]
        d = pts.shape[1]
        a_prev = alpha_prev[d]
        coord_info = []
        for j in range(d):
            cnts = [int(np.sum(pts[:, j] == t)) for t in range(7)]
            hl = "".join("H" if c > 0.5 * a_prev else "L" for c in cnts)
            coord_info.append({
                "coord": j,
                "counts": cnts,
                "max_over_alpha": max(cnts) / a_prev,
                "min_over_alpha": min(cnts) / a_prev,
                "pattern": hl,
            })
        res["slice_patterns"][wname] = coord_info
        c0 = coord_info[0]
        all_max = max(c["max_over_alpha"] for c in coord_info)
        all_min = min(c["min_over_alpha"] for c in coord_info)
        pats = sorted(set(c["pattern"] for c in coord_info))
        print(f"    {wname:6s} (d={d}, a_{{d-1}}={a_prev:3d}): coord0={c0['counts']} | max/a={all_max:.4f}, min/a={all_min:.4f} | HL={pats[:4]}")

    # S10 slice counts along all 10 coordinates (exact from block weights!)
    s10: lh.S10BlockWitness = wits["S10_blocks"]
    s10_coords = []
    # Coords 0..4 from sg5_19[p] weighted by |g5_19[q]|; coords 5..9 from g5_19[q] weighted by |sg5_19[p]|
    for j in range(10):
        cnts = [0] * 7
        for p, q in s10.active_pairs:
            A_blk = s10.sg5_19[int(p)]
            B_blk = s10.g5_19[int(q)]
            if j < 5:
                w = len(B_blk)
                for t in range(7):
                    cnts[t] += int(np.sum(A_blk[:, j] == t)) * w
            else:
                w = len(A_blk)
                for t in range(7):
                    cnts[t] += int(np.sum(B_blk[:, j - 5] == t)) * w
        assert sum(cnts) == s10.size
        s10_coords.append({"coord": j, "counts": cnts, "max_over_min": max(cnts) / min(cnts)})
    res["slice_patterns"]["S10"] = s10_coords
    print(f"    S10    (d=10): coord0={s10_coords[0]['counts']} | coord5={s10_coords[5]['counts']} | max/min={max(c['max_over_min'] for c in s10_coords):.4f}")
    return res


# =============================================================================
# B_d-Symmetrized Bochner + Maximal-Clique LP (for d=2,3,4,5,6)
# =============================================================================

def bd_orbits(d: int) -> Tuple[List[Tuple[int, int, int, int]], np.ndarray, np.ndarray]:
    """
    Enumerate all B_d-orbits of Z_7^d indexed by type (c0, c1, c2, c3) with sum = d,
    where c_k = count of coords in {+k, -k mod 7}.
    Returns (orbits, sizes, rep_vecs).
    """
    orbits = []
    for c0 in range(d + 1):
        for c1 in range(d - c0 + 1):
            for c2 in range(d - c0 - c1 + 1):
                c3 = d - c0 - c1 - c2
                orbits.append((c0, c1, c2, c3))
    fact = [math.factorial(k) for k in range(d + 1)]
    sizes = []
    reps = []
    for c0, c1, c2, c3 in orbits:
        sz = (fact[d] // (fact[c0] * fact[c1] * fact[c2] * fact[c3])) * (2 ** (c1 + c2 + c3))
        sizes.append(sz)
        reps.append([0] * c0 + [1] * c1 + [2] * c2 + [3] * c3)
    return orbits, np.array(sizes, dtype=np.float64), np.array(reps, dtype=np.int64)


def bd_character_matrix(d: int, orbits: List[Tuple[int, int, int, int]]) -> np.ndarray:
    """
    Exact B_d-symmetrized DFT matrix M[i, j] = sum_{a in orbit_j} cos(2pi rep_i . a / 7).
    Computed via 1D multinomial generating function in O(n_orbits^2 * d) time!
    """
    # For a single coordinate with frequency f in {0,1,2,3}, sum over a in {+-k} of cos(2pi f a / 7):
    # k=0: 1; k in {1,2,3}: 2 cos(2pi f k / 7).
    C = np.zeros((4, 4), dtype=np.float64)
    for f in range(4):
        C[f, 0] = 1.0
        for k in (1, 2, 3):
            C[f, k] = 2.0 * math.cos(2.0 * math.pi * f * k / 7.0)

    # DP: for fixed rep_i = (f0, f1, f2, f3), coeff of x0^c0 x1^c1 x2^c2 x3^c3 in
    # prod_{f=0}^3 (sum_{k=0}^3 C[f,k] x_k)^{f_cnt}
    orb_idx = {o: idx for idx, o in enumerate(orbits)}
    m = len(orbits)
    M = np.zeros((m, m), dtype=np.float64)
    for i, f_cnts in enumerate(orbits):
        poly: Dict[Tuple[int, int, int, int], float] = {(0, 0, 0, 0): 1.0}
        for f in range(4):
            for _ in range(f_cnts[f]):
                nxt: Dict[Tuple[int, int, int, int], float] = {}
                for (c0, c1, c2, c3), val in poly.items():
                    for k in range(4):
                        key = (c0 + (k == 0), c1 + (k == 1), c2 + (k == 2), c3 + (k == 3))
                        nxt[key] = nxt.get(key, 0.0) + val * C[f, k]
                poly = nxt
        for key, val in poly.items():
            M[i, orb_idx[key]] = val
    return M


def solve_bochner_clique_lp(d: int) -> Dict[str, Any]:
    """Solve B_d-symmetrized 2-point Bochner + Maximal-Clique LP on C_7^d."""
    orbits, sizes, _ = bd_orbits(d)
    orb_idx = {o: idx for idx, o in enumerate(orbits)}
    m = len(orbits)
    M = bd_character_matrix(d, orbits)

    # Variables p_j >= 0 for j = 0..m-1; p(0) = 1; p_j = 0 if c2 == 0 and c3 == 0 and c0 < d (edges!)
    bounds = []
    for c0, c1, c2, c3 in orbits:
        if c0 == d:
            bounds.append((1.0, 1.0))
        elif c2 == 0 and c3 == 0:
            bounds.append((0.0, 0.0))
        else:
            bounds.append((0.0, 1.0))

    # Bochner constraints: -M @ p <= 0
    A_ub_list = [-M]
    b_ub_list = [np.zeros(m)]

    # Maximal K_2^d cliques in C_7^d: all translates of {0, 1}^d.
    # Up to B_d symmetry, a translate {s_j, s_j+1} has 1D pair-types:
    # {0,1} -> (0,1), {1,2} -> (1,2), {2,3} -> (2,3), {3,4}={3,-3} -> (3,3).
    # Each clique is indexed by (k01, k12, k23, k33) summing to d!
    pair_types = [(0, 1), (1, 2), (2, 3), (3, 3)]
    clique_rows = []
    for k01 in range(d + 1):
        for k12 in range(d - k01 + 1):
            for k23 in range(d - k01 - k12 + 1):
                k33 = d - k01 - k12 - k23
                k_cnts = (k01, k12, k23, k33)
                poly: Dict[Tuple[int, int, int, int], float] = {(0, 0, 0, 0): 1.0}
                for ptype, cnt in zip(pair_types, k_cnts):
                    for _ in range(cnt):
                        nxt: Dict[Tuple[int, int, int, int], float] = {}
                        for key, val in poly.items():
                            for elem in ptype:
                                nk = tuple(key[t] + (t == elem) for t in range(4))
                                nxt[nk] = nxt.get(nk, 0.0) + val
                        poly = nxt
                row = np.zeros(m, dtype=np.float64)
                for key, val in poly.items():
                    row[orb_idx[key]] = val
                clique_rows.append(row)
    A_ub_list.append(np.vstack(clique_rows))
    b_ub_list.append(np.ones(len(clique_rows)))

    A_ub = np.vstack(A_ub_list)
    b_ub = np.concatenate(b_ub_list)
    c = -sizes  # maximize sum_j sizes[j] * p[j]
    res = sopt.linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"Bochner+Clique LP failed at d={d}: {res.message}"
    p = res.x
    val = float(-res.fun)
    p_hat = M @ p  # Fourier transform on each orbit (unnormalized: sum_a p(a) chi(a))
    return {
        "d": d,
        "val": val,
        "ratio_to_theta_d": val / (THETA7 ** d),
        "orbits": orbits,
        "sizes": sizes,
        "p": p,
        "p_hat": p_hat,
        "M": M,
    }


# =============================================================================
# Probe W-P2: Additive Energy & Critical 4-Point Box-Correlation Test at d=2,3,4
# =============================================================================

def cayley_schrijver_enhanced(d: int, a_vec: Tuple[int, ...]) -> float:
    """
    Exact Schrijver theta'(G_a^(d)) = max sum_b q(b) s.t. q(0)=1, q>=0,
    q(b)=0 on (E_0 U (E_0+a) U (E_0-a))\\{0}, and hat(q) >= 0 on Z_7^d.
    Symmetrized by the exact stabilizer subgroup of {+a, -a} in B_d for speed!
    """
    N = 7 ** d
    # Generate all vectors in Z_7^d
    coords = np.indices((7,) * d).reshape(d, -1).T  # (N, d)
    a = np.array(a_vec, dtype=np.int64)

    def in_E0(arr: np.ndarray) -> np.ndarray:
        close = (arr == 0) | (arr == 1) | (arr == 6)
        nz = np.any(arr != 0, axis=1)
        return np.all(close, axis=1) & nz

    forb = in_E0(coords) | in_E0((coords + a[None, :]) % 7) | in_E0((coords - a[None, :]) % 7)
    forb[0] = False  # b = 0 is fixed to 1

    # Find stabilizer subgroup of {+a, -a} in B_d (permutations + sign flips)
    # Generate orbits under: (1) negation b -> -b, (2) coordinate permutations fixing |a_j|
    # and sign flips of coordinates where a_j == 0, plus simultaneous sign flip of all nonzero coords!
    abs_a = [min(int(x), 7 - int(x)) for x in a_vec]
    # Build group generators:
    gens = []
    # Negation of entire vector always fixes {+a, -a}
    gens.append(lambda v: (-v) % 7)
    # Sign flip of any coordinate with a_j == 0
    for j in range(d):
        if a_vec[j] == 0:
            gens.append(lambda v, j=j: np.array([(-v[k]) % 7 if k == j else v[k] for k in range(d)]))
    # Swap any two coordinates with identical a_j
    for i in range(d):
        for j in range(i + 1, d):
            if a_vec[i] == a_vec[j]:
                def mk_swap(i=i, j=j):
                    def fn(v):
                        w = v.copy()
                        w[i], w[j] = w[j], w[i]
                        return w
                    return fn
                gens.append(mk_swap())
            elif (a_vec[i] + a_vec[j]) % 7 == 0 and a_vec[i] != 0:
                def mk_swap_neg(i=i, j=j):
                    def fn(v):
                        w = v.copy()
                        w[i], w[j] = (-w[j]) % 7, (-w[i]) % 7
                        return w
                    return fn
                gens.append(mk_swap_neg())

    # Partition 0..N-1 into stabilizer orbits via BFS
    pow7 = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    orb_id = np.full(N, -1, dtype=np.int64)
    orbs_list: List[List[int]] = []
    for idx in range(N):
        if orb_id[idx] != -1:
            continue
        oid = len(orbs_list)
        q_bfs = [idx]
        orb_id[idx] = oid
        members = [idx]
        while q_bfs:
            cur = q_bfs.pop()
            v = coords[cur]
            for g in gens:
                w = g(v)
                nxt = int(w @ pow7)
                if orb_id[nxt] == -1:
                    orb_id[nxt] = oid
                    q_bfs.append(nxt)
                    members.append(nxt)
        orbs_list.append(members)

    n_orb = len(orbs_list)
    orb_sizes = np.array([len(o) for o in orbs_list], dtype=np.float64)
    orb_forb = np.array([bool(forb[o[0]]) for o in orbs_list], dtype=bool)
    orb_reps = np.array([coords[o[0]] for o in orbs_list], dtype=np.int64)

    # Active (non-forbidden) orbits
    active_ids = [oid for oid in range(n_orb) if not orb_forb[oid]]
    n_act = len(active_ids)

    # Build real DFT matrix from active orbits to ALL orbits (since stabilizer is orthogonal!)
    # M[row_oid, col_pos] = sum_{b in orb(col)} cos(2pi rep(row) . b / 7)
    # Vectorized via chunks for speed
    M_mat = np.zeros((n_orb, n_act), dtype=np.float64)
    two_pi_7 = 2.0 * math.pi / 7.0
    for col_pos, oid in enumerate(active_ids):
        pts_o = coords[orbs_list[oid]]  # (sz, d)
        dots = (orb_reps @ pts_o.T) % 7  # (n_orb, sz)
        M_mat[:, col_pos] = np.sum(np.cos(two_pi_7 * dots), axis=1)

    bounds = [(1.0, 1.0) if oid == 0 else (0.0, 1.0) for oid in active_ids]
    c = -np.array([orb_sizes[oid] for oid in active_ids], dtype=np.float64)
    res = sopt.linprog(c, A_ub=-M_mat, b_ub=np.zeros(n_orb), bounds=bounds, method="highs")
    assert res.success, f"Enhanced Cayley LP failed for a={a_vec}: {res.message}"
    return float(-res.fun)


def run_wp2(wits: Dict[str, Any]) -> Dict[str, Any]:
    print("\n=== Probe W-P2: Additive Energy & 4-Point Box-Correlation Test (d=2,3,4) ===")
    res: Dict[str, Any] = {"witness_energy": {}, "bochner_clique": {}, "d4_box_test": {}}

    # 1. Witness additive energy & max p2(a)
    print(f"  {'Witness':12s} | {'d':>2s} | {'|S|':>5s} | {'E(S)':>9s} | {'E/(|S|^2*th^d)':>14s} | {'max p2(a)':>9s} | {'max|Sa|/th(Ga)':>14s}")
    for wname, n_mod, th_base in [
        ("S1", 7, THETA7), ("S2", 7, THETA7), ("S3", 7, THETA7),
        ("S4", 7, THETA7), ("S5", 7, THETA7), ("S5_lin", 7, THETA7),
        ("C5_sq", 5, lh.THETA_C5_EXACT), ("C7_x_C7_compl", 7, math.sqrt(7.0)),
    ]:
        pts = wits[wname]
        m, d = pts.shape
        ind = lh.indicator_tensor_zn(pts, n_mod)
        f = np.fft.fftn(ind)
        p2 = np.fft.ifftn(np.abs(f) ** 2).real / m
        p2 = np.round(p2 * m) / m  # exact rational
        E_S = float(np.sum((p2 * m) ** 2))
        ratio_E = E_S / ((m ** 2) * (th_base ** d))
        p2_nz = p2.copy()
        p2_nz[(0,) * d] = 0.0
        max_p2 = float(np.max(p2_nz))

        max_sa_ratio = None
        if wname in ("S1", "S2", "S3"):
            # Check all distinct B_d orbits with p2(a) > 0
            nz_coords = np.argwhere(p2_nz > 1e-9)
            seen_types = {}
            max_r = 0.0
            for cvec in nz_coords:
                tp = tuple(sorted(min(int(x), 7 - int(x)) for x in cvec))
                if tp not in seen_types:
                    seen_types[tp] = cayley_schrijver_enhanced(d, tuple(int(x) for x in cvec))
                sa = float(p2[tuple(cvec)] * m)
                max_r = max(max_r, sa / seen_types[tp])
            max_sa_ratio = max_r

        res["witness_energy"][wname] = {
            "d": d, "size": m, "E_S": E_S, "E_over_S2_th_d": ratio_E,
            "max_p2_nz": max_p2, "max_Sa_over_theta_Ga": max_sa_ratio,
        }
        rstr = f"{max_sa_ratio:.6f}" if max_sa_ratio is not None else "     N/A      "
        print(f"  {wname:12s} | {d:2d} | {m:5d} | {E_S:9.0f} | {ratio_E:14.6f} | {max_p2:9.5f} | {rstr:>14s}")

    # 2. Solve Bochner+Clique LP for d=2,3,4 and run CRITICAL 4-point Box-Correlation test!
    for d in (2, 3, 4):
        bc = solve_bochner_clique_lp(d)
        N_star = bc["val"]
        res["bochner_clique"][str(d)] = {
            "val": N_star,
            "ratio_to_theta_d": bc["ratio_to_theta_d"],
        }
        print(f"\n  Bochner+Clique d={d}: val = {N_star:.6f} (ratio to theta^d = {bc['ratio_to_theta_d']:.6f})")
        # Slice-Bochner necessary condition: N * p*(a) <= theta'(G_a^(d)) for every orbit with p*(a) > 0!
        slice_rows = []
        max_violation_ratio = 0.0
        for orb, p_val in zip(bc["orbits"], bc["p"]):
            if orb[0] == d or p_val < 1e-8:
                continue
            a_rep = tuple([0] * orb[0] + [1] * orb[1] + [2] * orb[2] + [3] * orb[3])
            th_Ga = cayley_schrijver_enhanced(d, a_rep)
            req = N_star * p_val
            ratio = req / th_Ga
            max_violation_ratio = max(max_violation_ratio, ratio)
            slice_rows.append({
                "orbit": list(orb),
                "a_rep": list(a_rep),
                "p_star": float(p_val),
                "N_p_star": float(req),
                "theta_prime_Ga": float(th_Ga),
                "ratio_req_over_cap": float(ratio),
                "violated": bool(ratio > 1.0 + 1e-6),
            })
        slice_rows.sort(key=lambda r: -r["ratio_req_over_cap"])
        res["d4_box_test"][f"d={d}"] = {
            "N_star": N_star,
            "max_slice_ratio": max_violation_ratio,
            "N_max_from_slices": N_star / max_violation_ratio if max_violation_ratio > 0 else N_star,
            "top_orbits": slice_rows[:6],
        }
        print(f"    4-Point Slice-Bochner check (N*p*(a) <= theta'(G_a)): max ratio = {max_violation_ratio:.6f} (VIOLATED? {max_violation_ratio > 1.0 + 1e-6})")
        for sr in slice_rows[:5]:
            print(
                f"      orbit={tuple(sr['orbit'])} a={tuple(sr['a_rep'])} | p*={sr['p_star']:.5f} | "
                f"N*p*={sr['N_p_star']:.5f} vs theta'(Ga)={sr['theta_prime_Ga']:.5f} | ratio={sr['ratio_req_over_cap']:.5f}"
            )
    return res


# =============================================================================
# Probe W-P3: Multiplicative-Orthogonality Moments & Hirschman Excess Entropy
# =============================================================================

def run_wp3(wits: Dict[str, Any]) -> Dict[str, Any]:
    print("\n=== Probe W-P3: Multiplicative-Orthogonality Moments & Hirschman Excess Entropy ===")
    cos_vals = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
    cos2_vals = cos_vals ** 2
    type_id = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int64)
    rows = []

    print(f"  {'Source':16s} | {'d':>2s} | {'(n0,n1,n2,n3)/d':25s} | {'H/(d ln7)':>9s} | {'dH/d':>8s} | {'Var(Z1)':>8s} | {'Cov(Z1^2,Z2^2)':>14s}")

    # 1. Exact witnesses d=1..5 + calibration
    for wname, n_mod in [
        ("S1", 7), ("S2", 7), ("S3", 7), ("S4", 7), ("S5", 7), ("S5_lin", 7),
        ("C5_sq", 5), ("C7_x_C7_compl", 7),
    ]:
        pts = wits[wname]
        m, d = pts.shape
        f = np.fft.fftn(lh.indicator_tensor_zn(pts, n_mod))
        q = (np.abs(f) ** 2) / ((n_mod ** d) * m)
        assert abs(float(np.sum(q)) - 1.0) < 1e-12
        pos = q > 1e-18
        H_q = float(-np.sum(q[pos] * np.log(q[pos])))
        dH_over_d = (H_q - (d * math.log(n_mod) - math.log(m))) / d

        if n_mod == 7:
            grid = np.indices((7,) * d)
            t_grid = type_id[grid]
            fracs = [float(np.sum(q * np.sum(t_grid == t, axis=0))) / d for t in range(4)]
            Z1 = cos_vals[grid[0]]
            EZ1 = float(np.sum(q * Z1))
            var_Z1 = float(np.sum(q * (Z1 ** 2))) - EZ1 ** 2
            if d >= 2:
                # Average Cov(Z_i^2, Z_j^2) over all i < j
                covs = []
                for i in range(d):
                    Zi2 = cos2_vals[grid[i]]
                    e_i = float(np.sum(q * Zi2))
                    for j in range(i + 1, d):
                        Zj2 = cos2_vals[grid[j]]
                        e_j = float(np.sum(q * Zj2))
                        covs.append(float(np.sum(q * Zi2 * Zj2)) - e_i * e_j)
                cov_z2 = float(np.mean(covs))
            else:
                cov_z2 = 0.0
        else:
            fracs = [0.0, 0.0, 0.0, 0.0]
            var_Z1 = 0.0
            cov_z2 = 0.0

        row = {
            "name": wname, "d": d, "type_fracs": fracs,
            "H_norm": H_q / (d * math.log(n_mod)),
            "dH_over_d": dH_over_d, "var_Z1": var_Z1, "cov_Z1sq_Z2sq": cov_z2,
        }
        rows.append(row)
        fstr = f"({fracs[0]:.3f},{fracs[1]:.3f},{fracs[2]:.3f},{fracs[3]:.3f})"
        print(f"  {wname:16s} | {d:2d} | {fstr:25s} | {row['H_norm']:9.6f} | {dH_over_d:8.5f} | {var_Z1:8.5f} | {cov_z2:14.6f}")

    # 2. S10 EXACT over ALL 7^10 Fourier modes via block-DGEMM!
    s10: lh.S10BlockWitness = wits["S10_blocks"]
    pairs = s10.active_pairs
    unique_q = sorted(set(int(q) for _, q in pairs))
    q_to_idx = {q: i for i, q in enumerate(unique_q)}
    K = len(unique_q)
    N5 = 7 ** 5
    fL_cache = {}
    for p, _ in pairs:
        p = int(p)
        if p not in fL_cache:
            fL_cache[p] = lh.fft_indicator_zn(s10.sg5_19[p], 7).ravel()
    AL = np.zeros((N5, K), dtype=np.complex128)
    for p, q in pairs:
        AL[:, q_to_idx[int(q)]] += fL_cache[int(p)]
    BR = np.zeros((K, N5), dtype=np.complex128)
    for idx, q in enumerate(unique_q):
        BR[idx, :] = lh.fft_indicator_zn(s10.g5_19[q], 7).ravel()

    # Exact H(q_S10) over all 7^10 modes in chunks of 512
    denom = float((7 ** 10) * s10.size)
    H_s10 = 0.0
    sum_q_check = 0.0
    for i0 in range(0, N5, 512):
        i1 = min(N5, i0 + 512)
        F_blk = AL[i0:i1] @ BR
        q_blk = (F_blk.real ** 2 + F_blk.imag ** 2) / denom
        sum_q_check += float(np.sum(q_blk))
        pos = q_blk > 1e-22
        H_s10 += float(-np.sum(q_blk[pos] * np.log(q_blk[pos])))
    assert abs(sum_q_check - 1.0) < 1e-11
    dH_s10 = (H_s10 - (10.0 * math.log(7.0) - math.log(s10.size))) / 10.0

    # Exact type fractions, Var(Z1), and Cov(Z1^2, Z2^2) for S10 via Gram matrices
    # q(w1, w2) = |sum_k AL[w1, k] BR[k, w2]|^2 / denom
    # Marginal qL(w1) = sum_{w2} q(w1, w2) = sum_{a,b} AL[w1,a] conj(AL[w1,b]) (BR @ BR^H)[a,b] / denom
    G_R = (BR @ BR.conj().T) / denom
    G_L = (AL.T @ AL.conj()) / denom  # wait: sum_{w1} AL[w1,a] conj(AL[w1,b]) = (AL^T @ AL^*)[a,b]
    qL = np.real(np.sum((AL @ G_R) * AL.conj(), axis=1)).reshape((7,) * 5)
    qR = np.real(np.sum((BR.T @ G_L) * BR.T.conj(), axis=1)).reshape((7,) * 5)
    assert abs(float(np.sum(qL)) - 1.0) < 1e-11 and abs(float(np.sum(qR)) - 1.0) < 1e-11

    grid5 = np.indices((7,) * 5)
    t5 = type_id[grid5]
    fracs10 = [
        (float(np.sum(qL * np.sum(t5 == t, axis=0))) + float(np.sum(qR * np.sum(t5 == t, axis=0)))) / 10.0
        for t in range(4)
    ]
    var_Z1_10 = float(np.sum(qL * cos2_vals[grid5[0]]))  # E[Z1] = 0
    # Average Cov(Zi^2, Zj^2) across all C(10,2)=45 pairs:
    # 10 pairs within L, 10 pairs within R, 25 cross pairs (i in L, j in R)!
    ez2_L = [float(np.sum(qL * cos2_vals[grid5[i]])) for i in range(5)]
    ez2_R = [float(np.sum(qR * cos2_vals[grid5[i]])) for i in range(5)]
    covs10 = []
    for i in range(5):
        for j in range(i + 1, 5):
            covs10.append(float(np.sum(qL * cos2_vals[grid5[i]] * cos2_vals[grid5[j]])) - ez2_L[i] * ez2_L[j])
            covs10.append(float(np.sum(qR * cos2_vals[grid5[i]] * cos2_vals[grid5[j]])) - ez2_R[i] * ez2_R[j])
    for i in range(5):
        wL_i = cos2_vals[grid5[i]].ravel()
        GL_i = ((AL * wL_i[:, None]).T @ AL.conj()) / denom
        for j in range(5):
            wR_j = cos2_vals[grid5[j]].ravel()
            GR_j = (BR * wR_j[None, :]) @ BR.conj().T
            e_ij = float(np.real(np.sum(GL_i * GR_j)))
            covs10.append(e_ij - ez2_L[i] * ez2_R[j])
    cov_z2_10 = float(np.mean(covs10))
    row10 = {
        "name": "S10 (exact 7^10)", "d": 10, "type_fracs": fracs10,
        "H_norm": H_s10 / (10.0 * math.log(7.0)),
        "dH_over_d": dH_s10, "var_Z1": var_Z1_10, "cov_Z1sq_Z2sq": cov_z2_10,
    }
    rows.append(row10)
    fstr = f"({fracs10[0]:.3f},{fracs10[1]:.3f},{fracs10[2]:.3f},{fracs10[3]:.3f})"
    print(f"  {'S10 (exact 7^10)':16s} | 10 | {fstr:25s} | {row10['H_norm']:9.6f} | {dH_s10:8.5f} | {var_Z1_10:8.5f} | {cov_z2_10:14.6f}")

    # 3. Bochner+Clique fake solutions p* for d = 4, 5, 6
    c_vals_type = np.array([1.0, math.cos(2*math.pi/7), math.cos(4*math.pi/7), math.cos(6*math.pi/7)])
    for d in (4, 5, 6):
        bc = solve_bochner_clique_lp(d)
        # Fourier probability q*(omega) = p_hat(omega) / 7^d (sum_omega q* = p(0) = 1!)
        # Each orbit j has sizes[j] frequencies, each with weight q_per_freq = p_hat[j] / 7^d
        orbits = bc["orbits"]
        sizes = bc["sizes"]
        q_orb = np.maximum(bc["p_hat"], 0.0) / (7 ** d)  # per frequency in orbit
        mass_orb = sizes * q_orb
        assert abs(float(np.sum(mass_orb)) - 1.0) < 1e-9
        pos = q_orb > 1e-18
        H_q = float(-np.sum(mass_orb[pos] * np.log(q_orb[pos])))
        dH_over_d = (H_q - (d * math.log(7.0) - math.log(bc["val"]))) / d
        fracs = [float(np.sum(mass_orb * np.array([o[t] for o in orbits]))) / d for t in range(4)]
        # E[Z1^2] = sum_t fracs[t] * c_vals_type[t]^2
        ez2 = sum(fracs[t] * (c_vals_type[t] ** 2) for t in range(4))
        # E[Z1^2 Z2^2] by symmetry over all ordered pairs (i != j)
        e_z12 = 0.0
        for mass, o in zip(mass_orb, orbits):
            # sum_{i != j} Z_i^2 Z_j^2 = (sum_i Z_i^2)^2 - sum_i Z_i^4
            s2 = sum(o[t] * (c_vals_type[t] ** 2) for t in range(4))
            s4 = sum(o[t] * (c_vals_type[t] ** 4) for t in range(4))
            e_z12 += mass * (s2 * s2 - s4) / (d * (d - 1))
        cov_z2 = e_z12 - ez2 * ez2
        row_g = {
            "name": f"Ghost_p* (d={d})", "d": d, "type_fracs": fracs,
            "H_norm": H_q / (d * math.log(7.0)),
            "dH_over_d": dH_over_d, "var_Z1": ez2, "cov_Z1sq_Z2sq": cov_z2,
        }
        rows.append(row_g)
        fstr = f"({fracs[0]:.3f},{fracs[1]:.3f},{fracs[2]:.3f},{fracs[3]:.3f})"
        print(f"  {row_g['name']:16s} | {d:2d} | {fstr:25s} | {row_g['H_norm']:9.6f} | {dH_over_d:8.5f} | {ez2:8.5f} | {cov_z2:14.6f}")

    # Also report product Lovasz Bernoulli q_Lov^d theoretical reference
    p0_lov = THETA7 / 7.0
    p3_lov = 1.0 - p0_lov
    # H(q_Lov) = -p0 log(p0) - p3 log(p3/2)  (since +-3 has 2 modes!)
    h_lov = -p0_lov * math.log(p0_lov) - p3_lov * math.log(p3_lov / 2.0)
    dh_lov = h_lov - (math.log(7.0) - math.log(THETA7))
    ez2_lov = p0_lov * 1.0 + p3_lov * (c_vals_type[3] ** 2)
    print(f"  {'q_Lov^d (theory)':16s} |  * | ({p0_lov:.3f},0.000,0.000,{p3_lov:.3f}) | {h_lov/math.log(7.0):9.6f} | {dh_lov:8.5f} | {ez2_lov:8.5f} | {0.0:14.6f}")
    return {"rows": rows, "q_lov_ref": {"H_norm": h_lov / math.log(7.0), "dH_over_d": dh_lov, "var_Z1": ez2_lov}}


# =============================================================================
# Probe W-P4: Catalytic Minrank Surviving-Window Audit (Lemma W0.3)
# =============================================================================

def run_wp4() -> Dict[str, Any]:
    print("\n=== Probe W-P4: Catalytic Minrank Surviving-Window Audit (Lemma W0.3) ===")
    # Candidate vertex-transitive graphs H with Theta(H) > alpha(H):
    # - Paley graphs P_q for prime powers q = 1 mod 4, q <= 61: Theta(P_q) = sqrt(q) (exact!),
    #   alpha(P_q) known exact for q <= 61, minrk(P_q) >= ceil(sqrt(q)) (actually >= (q+1)/2? No, Haemers minrk of Paley can be small? Wait: minrk >= ceil(sqrt(q)) always since minrk >= Theta!)
    # Exact alpha(P_q) for prime powers q = 1 mod 4, q <= 61:
    paley_alpha = {
        5: 2, 9: 3, 13: 3, 17: 3, 25: 5, 29: 4, 37: 4, 41: 5, 49: 7, 53: 5, 61: 5,
    }
    # Note: for q = p^2 (9, 25, 49), alpha(P_q) = sqrt(q) = Theta(P_q) (Shannon-tight!).
    candidates = []
    for q, alp in paley_alpha.items():
        th_H = math.sqrt(q)
        if alp >= th_H - 1e-9:
            continue  # Shannon-tight (killed by W0.3!)
        # Best conceivable minrk(P_q) is ceil(sqrt(q))
        candidates.append((f"Paley_{q}", q, alp, th_H, math.ceil(th_H)))
    # Also C5^m (Theta = 5^(m/2), alpha(C5)=2, alpha(C5^2)=5 tight, alpha(C5^3)=10, minrk(C5^3)>=20)
    candidates.append(("C5", 5, 2, math.sqrt(5.0), 3))
    candidates.append(("C5^3", 125, 10, 5.0 ** 1.5, 20))
    # Odd cycles C9, C11: alpha=4,5; Theta <= theta(C_n)
    th9 = (9.0 * math.cos(math.pi / 9.0)) / (1.0 + math.cos(math.pi / 9.0))
    th11 = (11.0 * math.cos(math.pi / 11.0)) / (1.0 + math.cos(math.pi / 11.0))
    candidates.append(("C9", 9, 4, th9, 5))   # upper bound on Theta(C9)
    candidates.append(("C11", 11, 5, th11, 6))

    alpha_c7k = {1: 3, 2: 10}
    hf_c7k = {1: 3.5, 2: 12.25}  # H_f(C7^k) >= 3.5^k (Wait: Lemma 1.1 + Thm 1 gives minrk(C7^2)=14, H_f(C7^2) <= 14; safe LB is 3.5^k)

    survivors = []
    print(f"  {'k':>1s} | {'H':10s} | {'|V(G)|':>6s} | {'Th_prod':>8s} | {'th_prod':>8s} | {'W0.3_LB':>8s} | {'Survives W0.3?':14s}")
    for k in (1, 2):
        for hname, nH, aH, thH, mrH_lb in candidates:
            n_tot = (7 ** k) * nH
            if n_tot > 500:
                continue
            lb_cap = (lh.C7_CAPACITY_LB ** k) * thH
            ub_lov = (THETA7 ** k) * thH
            # W0.3 lower bound on integer minrk(C7^k x H):
            w03_a = math.ceil(hf_c7k[k] * aH - 1e-9)
            w03_b = alpha_c7k[k] * mrH_lb
            w03_lb = max(w03_a, w03_b)
            # Also Theorem 1 from theorist-spectrum: minrk(C7^k x H) >= ceil((7/2)^k * mrH_lb)
            thm1_lb = math.ceil((3.5 ** k) * mrH_lb - 1e-9)
            surv = w03_lb < ub_lov - 1e-9
            surv_thm1 = thm1_lb < ub_lov - 1e-9
            row = {
                "k": k, "H": hname, "n_tot": n_tot,
                "lb_cap_prod": lb_cap, "ub_lov_prod": ub_lov,
                "w03_lb": w03_lb, "thm1_lb": thm1_lb,
                "survives_w03": surv, "survives_thm1": surv_thm1,
            }
            if surv:
                survivors.append(row)
            print(
                f"  {k:1d} | {hname:10s} | {n_tot:6d} | {lb_cap:8.3f} | {ub_lov:8.3f} | "
                f"{w03_lb:4d} (T1:{thm1_lb:3d}) | W0.3={str(surv):5s} T1={str(surv_thm1):5s}"
            )
    return {"survivors_w03": survivors}


def main() -> None:
    t0 = time.perf_counter()
    suite = lh.load_benchmarks(verify_alpha=False)
    wits = lh.load_witnesses(verify=False)

    r1 = run_wp1(suite, wits)
    r2 = run_wp2(wits)
    r3 = run_wp3(wits)
    r4 = run_wp4()

    out = {"wp1": r1, "wp2": r2, "wp3": r3, "wp4": r4, "elapsed_s": time.perf_counter() - t0}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_wild_lateral_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nTotal runtime: {time.perf_counter() - t0:.2f}s. Saved {out_path}.")


if __name__ == "__main__":
    main()
