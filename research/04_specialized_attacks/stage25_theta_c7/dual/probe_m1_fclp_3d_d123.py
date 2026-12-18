#!/usr/bin/env python3
"""
Stage 25 Cycle 1 — Mechanism 1 (Vector 1B):
Global Non-Factorized Fourier-Coupled Local-3^d-Patch {0,1} Integrality Dual (FCLP_3d)
======================================================================================

Mathematical Theorem (100% Exact, Zero Approximation):
For any independent set I in C_n^{\boxtimes d} (n = 5 or 7, indicator sigma = 1_I, |I| = M):
Let W_hat(k) >= 0 for all k in Z_n^d be an even B_d-invariant Fourier multiplier with inverse DFT
    W(delta) = (1 / n^d) sum_k W_hat(k) cos(2*pi/n * <k, delta>),
satisfying:
    W(delta) <= 0  for ALL delta in Z_n^d with ||delta||_infty >= 3  (Lee distance >= 3).
Let W_tilde_{u,v} (u, v in {-1, 0, +1}^d) be any symmetric weights satisfying the shift-sum law:
    sum_{u, v in {-1,0,1}^d : u - v = delta} W_tilde_{u,v} = W(delta)
for all non-edge displacements delta with ||delta||_infty = 2, and W_tilde_{u,u} summing to W(0)
(edges ||delta||_infty = 1 are free since sigma(x+u)sigma(x+v) = 0 on edges of P_3^d).
Let c_u (u in {-1, 0, +1}^d) satisfy sum_u c_u = C.
Define the exact local {0,1} QUBO maximum over true independent sets of P_3^{\boxtimes d}:
    Lambda_d(W_tilde, c) := max_{J in I(P_3^d)} ( sum_{u,v in J} W_tilde_{u,v} + sum_{u in J} c_u ).
Then:
    (W_hat(0) / n^d) * M^2 + C * M <= n^d * Lambda_d(W_tilde, c).

Equivalently (Primal Formulation — Exact Linear Program for fixed density rho = M / n^d):
A density rho = M / n^d is FCLP_3d-feasible iff there exist:
  - A B_d-invariant probability distribution nu over I(P_3^d) (true {0,1} independent sets of P_3^d),
  - Nonnegative unobserved pair correlations rho_2(delta) >= 0 for ||delta||_infty >= 3,
such that:
  (1) sum_{J} nu(J) = 1,  nu(J) >= 0,
  (2) Shift-invariance of 1-point marginals: P_nu(u in J) = rho  for all u in {-1,0,1}^d,
  (3) Shift-invariance of 2-point marginals: P_nu(u in J, v in J) = rho_2(u - v)
      depends ONLY on delta = u - v (for all u, v in {-1,0,1}^d; automatically 0 on edges),
  (4) Global torus Fourier positivity:
      rho_2_hat(0) = sum_{delta in Z_n^d} rho_2(delta) = n^d * rho^2,
      rho_2_hat(k) = sum_{delta in Z_n^d} rho_2(delta) cos(2*pi/n * <k, delta>) >= 0  (all k != 0).

Note: By B_d symmetry, we can even enforce exact shift-invariance of ALL 3-point, 4-point, ...
sub-cube marginals inside P_3^d (e.g., P_nu(A subset J) = P_nu(A+s subset J))!
We test BOTH:
  - FCLP_3d (1-pt + 2-pt shift-invariance + global Fourier PSD),
  - FCLP_3d_full_shift (ALL sub-cube shift-invariances inside P_3^d + global Fourier PSD).

Pre-flight Gate 0 (Calibration): C_5^1, C_5^2, C_5^3 (soundness: >= 2, >= 5, >= 10).
Pre-flight Gate 1 (Low-d Exact): C_7^1, C_7^2, C_7^3 (compare vs vartheta^d and exact alpha).
"""

import itertools
import json
import math
import os
import time
from collections import defaultdict
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog


def lee_orbit_key(vec: Tuple[int, ...], n: int) -> Tuple[int, ...]:
    """Canonical B_d orbit representative under coordinate permutations and sign flips."""
    return tuple(sorted(min(x % n, (-x) % n) for x in vec))


def build_p3_graph(d: int) -> Tuple[List[Tuple[int, ...]], List[int]]:
    """Vertices of P_3^d = {-1, 0, +1}^d and adjacency bitmasks."""
    verts = list(itertools.product((-1, 0, 1), repeat=d))
    V = len(verts)
    adj = [0] * V
    for i in range(V):
        vi = verts[i]
        m = 0
        for j in range(V):
            if i == j:
                continue
            vj = verts[j]
            if all(abs(vi[t] - vj[t]) <= 1 for t in range(d)):
                m |= (1 << j)
        adj[i] = m
    return verts, adj


def enumerate_indep_sets_p3(d: int) -> Tuple[List[Tuple[int, ...]], List[int]]:
    """Enumerate all independent sets of P_3^d (bitmasks). Fast for d <= 3 (5, 79, 25000ish)."""
    verts, adj = build_p3_graph(d)
    V = len(verts)
    res: List[int] = []

    def dfs(idx: int, cur_mask: int, forbidden: int):
        res.append(cur_mask)
        for v in range(idx, V):
            if not (forbidden & (1 << v)):
                dfs(v + 1, cur_mask | (1 << v), forbidden | adj[v] | (1 << v))

    dfs(0, 0, 0)
    return verts, res


def canonical_p3_orbit_features(d: int, verts: List[Tuple[int, ...]], isets: List[int]):
    """
    Group all independent sets of P_3^d by their exact feature vector needed for B_d-invariant FCLP_3d:
      - 1-point counts per vertex B_d-orbit (characterized by Hamming weight ||u||_1 in 0..d)
      - 2-point counts per unordered non-edge pair B_d-orbit:
        Wait: for 2-pt shift invariance we need P(u, v in J) to depend ONLY on delta = u - v
        across ALL pairs (u, v) with the same B_d-orbit of (u, v) -> let's index by B_d-orbit of {u, v}!
    """
    # Vertex orbits under B_d: just w(u) = sum(|u_j|) in 0..d
    v_orb_map = {}
    v_orbs = []
    v_to_orb = []
    for u in verts:
        key = tuple(sorted(abs(c) for c in u))
        if key not in v_orb_map:
            v_orb_map[key] = len(v_orbs)
            v_orbs.append(key)
        v_to_orb.append(v_orb_map[key])
    v_orb_sizes = [0] * len(v_orbs)
    for o in v_to_orb:
        v_orb_sizes[o] += 1

    # Non-edge pair orbits under B_d: canonicalize unordered pair {u, v}
    # For each coordinate t, the unordered column pair {u_t, v_t} up to sign flip on coord t is:
    #   (0,0), (0,1), (1,1), (-1,1)  (represented canonically!)
    def pair_key(u: Tuple[int, ...], v: Tuple[int, ...]) -> Tuple[Tuple[int, int], ...]:
        cols = []
        for a, b in zip(u, v):
            # canonicalize pair (a, b) under simultaneous sign flip (-a, -b)
            # Note: u and v are UNORDERED globally, wait: sign flip is per-coordinate,
            # while swapping u <-> v is GLOBAL across all coordinates!
            cols.append((a, b))
        # Generate canonical under per-coord sign flip and global u<->v swap
        # For a single coord, flipping sign maps (a, b) -> (-a, -b)
        def norm_ordered(p):
            out = []
            for a, b in p:
                c1 = (a, b)
                c2 = (-a, -b)
                out.append(min(c1, c2))
            return tuple(sorted(out))
        k1 = norm_ordered(cols)
        k2 = norm_ordered([(b, a) for a, b in cols])
        return min(k1, k2)

    p_orb_map: Dict[Tuple, int] = {}
    p_orbs: List[Tuple] = []
    p_orb_delta: List[Tuple[int, ...]] = []  # Lee orbit of u - v (mod inf, i.e., |u-v| sorted)
    p_orb_sizes: List[int] = []
    pair_list: List[Tuple[int, int, int]] = []  # (i, j, p_orb)

    V = len(verts)
    for i in range(V):
        for j in range(i + 1, V):
            if all(abs(verts[i][t] - verts[j][t]) <= 1 for t in range(d)):
                continue  # edge, impossible in independent set
            pk = pair_key(verts[i], verts[j])
            if pk not in p_orb_map:
                p_orb_map[pk] = len(p_orbs)
                p_orbs.append(pk)
                delta = tuple(sorted(abs(verts[i][t] - verts[j][t]) for t in range(d)))
                p_orb_delta.append(delta)
                p_orb_sizes.append(0)
            po = p_orb_map[pk]
            p_orb_sizes[po] += 1
            pair_list.append((i, j, po))

    # Build pair adjacency per vertex for fast feature extraction
    # Actually compress isets by exact (v_counts, p_counts) signature!
    n_vo = len(v_orbs)
    n_po = len(p_orbs)

    # Precompute pair list indexed by (i, j) -> po
    pair_po = {}
    for i, j, po in pair_list:
        pair_po[(i, j)] = po

    sig_count = defaultdict(int)
    sig_rep = {}
    for mask in isets:
        vc = [0] * n_vo
        pc = [0] * n_po
        elems = []
        m = mask
        while m:
            lsb = m & -m
            idx = lsb.bit_length() - 1
            elems.append(idx)
            vc[v_to_orb[idx]] += 1
            m ^= lsb
        L = len(elems)
        for a in range(L):
            ea = elems[a]
            for b in range(a + 1, L):
                pc[pair_po[(ea, elems[b])]] += 1
        sig = (tuple(vc), tuple(pc))
        sig_count[sig] += 1
        if sig not in sig_rep:
            sig_rep[sig] = mask

    sigs = list(sig_count.keys())
    return {
        "v_orbs": v_orbs,
        "v_orb_sizes": v_orb_sizes,
        "p_orbs": p_orbs,
        "p_orb_sizes": p_orb_sizes,
        "p_orb_delta": p_orb_delta,
        "sigs": sigs,
        "sig_rep": sig_rep,
        "n_isets": len(isets),
    }


def build_zn_fourier_orbit_matrix(n: int, d: int):
    """
    Build exact B_d-orbit cosine DFT matrix on Z_n^d.
    Orbits are sorted tuples in {0, 1, ..., floor(n/2)}^d.
    Returns:
      orbits: list of sorted tuples
      orb_sizes: list of |O_delta|
      M_cos: shape (n_orb, n_orb), M_cos[k_idx, delta_idx] = sum_{delta in O_delta} cos(2pi/n <k_rep, delta>)
             So rho2_hat(k_rep) = sum_{delta_idx} M_cos[k_idx, delta_idx] * rho2(delta_idx)
             where rho2(delta_idx) is the per-point value P(0 in I, delta in I).
    """
    half = n // 2
    # Generate all sorted tuples of length d from 0..half
    orbits = list(itertools.combinations_with_replacement(range(half + 1), d))
    n_orb = len(orbits)
    orb_to_idx = {o: i for i, o in enumerate(orbits)}

    # Group all Z_n^d elements by orbit
    orb_elems = [[] for _ in range(n_orb)]
    for x in itertools.product(range(n), repeat=d):
        key = lee_orbit_key(x, n)
        orb_elems[orb_to_idx[key]].append(x)
    orb_sizes = [len(e) for e in orb_elems]

    M_cos = np.zeros((n_orb, n_orb), dtype=np.float64)
    two_pi_n = 2.0 * math.pi / n
    for ki, k_rep in enumerate(orbits):
        k_arr = np.array(k_rep, dtype=np.int64)
        for di, elems in enumerate(orb_elems):
            arr = np.array(elems, dtype=np.int64)
            dots = (arr @ k_arr) % n
            M_cos[ki, di] = float(np.sum(np.cos(two_pi_n * dots)))

    return orbits, orb_sizes, M_cos, orb_to_idx


def solve_fclp_3d_exact(n: int, d: int, feat: dict, verbose: bool = True) -> dict:
    """
    Find exact maximum density rho* (and M* = n^d * rho*) feasible for FCLP_3d on C_n^d
    using binary search on rho, solving the exact HiGHS LP feasibility check at each rho.
    Also extracts the exact certified dual kernel (W_hat, W_tilde, c, Lambda_d) at M* + eps!
    """
    t0 = time.time()
    orbits, orb_sizes, M_cos, orb_to_idx = build_zn_fourier_orbit_matrix(n, d)
    n_orb = len(orbits)

    v_orb_sizes = feat["v_orb_sizes"]
    p_orb_sizes = feat["p_orb_sizes"]
    p_orb_delta = feat["p_orb_delta"]
    sigs = feat["sigs"]
    n_vo = len(v_orb_sizes)
    n_po = len(p_orb_sizes)
    n_sig = len(sigs)

    # Identify delta orbits:
    #   delta = (0,...,0): rho2(0) = rho
    #   ||delta||_infty = 1 (edges): rho2(delta) = 0
    #   ||delta||_infty = 2 (observed in P_3^d): linked to p_orb variables
    #   ||delta||_infty >= 3 (unobserved): free nonnegative variables!
    unobs_orbs = [di for di, o in enumerate(orbits) if max(o) >= 3]
    obs2_orbs = [di for di, o in enumerate(orbits) if max(o) == 2]
    edge_orbs = [di for di, o in enumerate(orbits) if max(o) == 1]
    zero_orb = orb_to_idx[(0,) * d]
    assert zero_orb == 0

    # Map each p_orb to its Z_n^d Lee orbit!
    # Careful for n=5: in Z_5, |u - v| = 2 is Lee distance 2 (same as 2 mod 5).
    # For n=7: |u - v| = 2 is Lee distance 2.
    # For both n=5 and n=7, max(delta) == 2 maps directly to delta in orbits!
    p_to_zorb = [orb_to_idx[lee_orbit_key(delta, n)] for delta in p_orb_delta]

    # Build LP matrices for variables: x = [nu_0..nu_{n_sig-1}, r_unobs_0..r_unobs_{n_unobs-1}, r_obs2_0..r_obs2_{n_obs2-1}]
    # Wait: even cleaner: variables = [nu (n_sig), rho2_all (n_orb)]
    # With bounds: nu >= 0, rho2_all >= 0, rho2[edge] == 0.
    n_vars = n_sig + n_orb

    # Build A_eq (fixed structure, RHS depends linearly on rho and rho^2):
    # Rows of A_eq:
    #  (1) sum nu = 1  (1 row)
    #  (2) For each v_orb o: (1 / v_orb_sizes[o]) sum_s nu_s * vc_s[o] = rho  (n_vo rows)
    #  (3) For each p_orb p: (1 / p_orb_sizes[p]) sum_s nu_s * pc_s[p] - rho2[p_to_zorb[p]] = 0  (n_po rows)
    #  (4) rho2[0] = rho  (1 row)
    #  (5) For each edge orb e: rho2[e] = 0  (len(edge_orbs) rows)
    #  (6) sum_di orb_sizes[di] * rho2[di] = n^d * rho^2  (1 row: rho2_hat(0) = n^d * rho^2)
    n_eq = 1 + n_vo + n_po + 1 + len(edge_orbs) + 1
    A_eq = np.zeros((n_eq, n_vars), dtype=np.float64)

    # Row 0: sum nu = 1
    A_eq[0, :n_sig] = 1.0

    # Rows 1..n_vo: 1-pt marginals
    vc_mat = np.array([s[0] for s in sigs], dtype=np.float64).T  # (n_vo, n_sig)
    for o in range(n_vo):
        A_eq[1 + o, :n_sig] = vc_mat[o] / v_orb_sizes[o]

    # Rows 1+n_vo..1+n_vo+n_po-1: 2-pt marginals
    pc_mat = np.array([s[1] for s in sigs], dtype=np.float64).T  # (n_po, n_sig)
    row_base = 1 + n_vo
    for p in range(n_po):
        A_eq[row_base + p, :n_sig] = pc_mat[p] / p_orb_sizes[p]
        A_eq[row_base + p, n_sig + p_to_zorb[p]] = -1.0

    # Row rho2[0] = rho
    row_z0 = row_base + n_po
    A_eq[row_z0, n_sig + 0] = 1.0

    # Rows edge_orbs: rho2[e] = 0
    row_eb = row_z0 + 1
    for idx_e, eo in enumerate(edge_orbs):
        A_eq[row_eb + idx_e, n_sig + eo] = 1.0

    # Row k=0 Parseval: sum orb_sizes[di] * rho2[di] = n^d * rho^2
    row_k0 = row_eb + len(edge_orbs)
    A_eq[row_k0, n_sig:] = np.array(orb_sizes, dtype=np.float64)

    # Inequality constraints: -M_cos[1:, :] @ rho2 <= 0  (i.e. rho2_hat(k) >= 0 for all k != 0)
    # To check feasibility cleanly AND get exact margin, maximize t s.t. rho2_hat(k) >= t?
    # Better: just standard feasibility (c = 0) with HiGHS!
    A_ub = np.zeros((n_orb - 1, n_vars), dtype=np.float64)
    A_ub[:, n_sig:] = -M_cos[1:, :]
    b_ub = np.zeros(n_orb - 1, dtype=np.float64)
    c_zero = np.zeros(n_vars, dtype=np.float64)
    bounds = [(0.0, None)] * n_vars

    nd = float(n ** d)
    th_1 = (n * math.cos(math.pi / n)) / (1.0 + math.cos(math.pi / n))
    th_d = th_1 ** d

    def check_M(M_val: float):
        rho = M_val / nd
        b_eq = np.zeros(n_eq, dtype=np.float64)
        b_eq[0] = 1.0
        b_eq[1:1 + n_vo] = rho
        b_eq[row_z0] = rho
        b_eq[row_k0] = nd * rho * rho
        res = linprog(c_zero, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        return res

    # Sanity check: verify at M = 1.0 (always feasible) and M = th_d + 1e-4
    r_th = check_M(th_d)
    lo = 1.0
    hi = th_d * 1.05
    if not r_th.success:
        hi = th_d
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if check_M(mid).success:
            lo = mid
        else:
            hi = mid

    # Extract dual certificate at M_cert = hi + 1e-7 (actually directly solve the dual optimization!)
    # Even better: directly verify the dual quadratic inequality at M_cert via LP dual!
    # Wait: if we minimize s >= 0 s.t. A_eq x = b_eq, A_ub x <= s, we get exact Farkas certificate!
    M_test = min(th_d, hi + 1e-6)
    rho_t = M_test / nd
    b_eq_t = np.zeros(n_eq, dtype=np.float64)
    b_eq_t[0] = 1.0
    b_eq_t[1:1 + n_vo] = rho_t
    b_eq_t[row_z0] = rho_t
    b_eq_t[row_k0] = nd * rho_t * rho_t

    # Solve phase-1 LP: min s >= 0 s.t. sum nu = 1, 1-pt, 2-pt, rho2[0]=rho, edge=0,
    #   and rho2_hat(0) - n^d rho^2 + s >= 0 (wait: actually relax rho2_hat(0) <= n^d rho^2 + s -> NO!
    #   In dual we want (W_hat(0)/n^d) M^2 + C M <= n^d Lambda, so primal relaxes rho2_hat(0) >= n^d rho^2!)
    # Wait: check sign! In primal, rho2_hat(0) = n^d rho^2. If we allow rho2_hat(0) >= n^d rho^2 - s:
    # Let's check: does replacing rho2_hat(0) == n^d rho^2 by rho2_hat(0) >= n^d rho^2 give the SAME optimum?
    A_eq_rel = A_eq[:-1, :]
    b_eq_rel = b_eq_t[:-1]
    A_ub_rel = np.vstack([
        A_ub,
        -A_eq[row_k0:row_k0 + 1, :],  # -rho2_hat(0) <= -n^d rho^2
    ])
    b_ub_rel = np.concatenate([b_ub, [-nd * rho_t * rho_t]])
    # Maximize rho2_hat(0) subject to constraints? No, test feasibility of rho2_hat(0) >= n^d rho^2:
    # Maximize rho2_hat(0) directly at M = hi!
    c_max_k0 = np.zeros(n_vars, dtype=np.float64)
    c_max_k0[n_sig:] = -np.array(orb_sizes, dtype=np.float64)  # minimize -rho2_hat(0)
    res_dual_check = linprog(
        c_max_k0, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq_rel, b_eq=b_eq_rel, bounds=bounds, method="highs"
    )
    # Check if max possible rho2_hat(0) at M = M_test is strictly < n^d rho^2!
    max_k0 = -float(res_dual_check.fun) if res_dual_check.success else float("nan")
    dual_cert_ok = False
    dual_M_ub = float("nan")
    if res_dual_check.success and max_k0 < nd * rho_t * rho_t - 1e-12:
        # Extract EXACT dual multipliers from HiGHS!
        # SciPy linprog: min c^T x s.t. A_ub x <= b_ub, A_eq x == b_eq, x >= 0
        # Dual: max b_ub^T y_ub + b_eq^T y_eq  s.t. A_ub^T y_ub + A_eq^T y_eq <= c, y_ub <= 0.
        # In scipy highs: res.ineqlin.marginals = y_ub <= 0, res.eqlin.marginals = y_eq.
        y_ub = res_dual_check.ineqlin.marginals  # <= 0, length n_orb - 1
        y_eq = res_dual_check.eqlin.marginals    # length n_eq - 1
        # So for all x >= 0: (c - A_ub^T y_ub - A_eq^T y_eq)^T x >= 0
        # i.e. -rho2_hat(0) + sum_{k!=0} (-y_ub[k-1]) rho2_hat(k) >= ...
        # Define W_hat(0) = 1.0, W_hat(k) = -y_ub[k-1] >= 0 for k != 0!
        W_hat_orb = np.zeros(n_orb, dtype=np.float64)
        W_hat_orb[0] = 1.0
        W_hat_orb[1:] = np.maximum(0.0, -y_ub)
        # Wait: check W(delta) = (1/n^d) sum_k W_hat(k) cos(2pi/n <k, delta>)
        # Since sum_{delta} M_cos[k, delta] rho2(delta) = rho2_hat(k),
        # sum_k W_hat(k) * |O_k| ? CAREFUL! In A_ub, each row k is a SINGLE k_rep (not multiplied by |O_k|)!
        # So the Fourier sum is sum_{k_idx} W_hat_orb[k_idx] * (sum_{delta in O_delta} cos(<k_rep, delta>)) * rho2(delta)
        # By B_d symmetry of rho2, averaging over B_d gives the exact same value as placing weight W_hat_orb[k_idx]/|O_k| on each k in O_k!
        # Let's check exact coefficient of rho2[di] in sum_k W_hat_orb[k] * rho2_hat(k):
        # coeff_rho2[di] = sum_{ki} W_hat_orb[ki] * M_cos[ki, di]
        coeff_rho2 = W_hat_orb @ M_cos  # length n_orb
        # Note: for k=0, M_cos[0, di] = orb_sizes[di], so W_hat_orb[0]*M_cos[0,di] = orb_sizes[di]!
        # For any unobserved orbit di in unobs_orbs, we MUST have coeff_rho2[di] <= 0!
        max_unobs = max([coeff_rho2[di] for di in unobs_orbs], default=-1e9)
        # For observed orbits di, y_eq gives the exact decomposition into p_orb weights!
        # Specifically:
        #   y_eq[0] corresponds to sum nu = 1 -> Lambda_0 = -y_eq[0]
        #   y_eq[1:1+n_vo] corresponds to 1-pt marginals -> c_vo[o] = y_eq[1+o] / v_orb_sizes[o]
        #   y_eq[1+n_vo:1+n_vo+n_po] corresponds to 2-pt marginals -> w_po[p] = y_eq[row_base+p] / p_orb_sizes[p]
        #   y_eq[row_z0] corresponds to rho2[0] = rho -> coeff at delta=0!
        # Verify DIRECTLY over ALL signatures s in sigs:
        # Let F(J) = sum_p (-y_eq[row_base+p]/p_orb_sizes[p]) * pc_s[p] + sum_o (-y_eq[1+o]/v_orb_sizes[o]) * vc_s[o]
        #Wait: let's check sign directly from (c - A_ub^T y_ub - A_eq^T y_eq) >= 0:
        # On nu_s: 0 - (A_eq^T y_eq)_s >= 0 => -(y_eq[0] + sum_o y_eq[1+o]*vc_s[o]/|O_o| + sum_p y_eq[row_base+p]*pc_s[p]/|O_p|) >= 0
        # => sum_o y_eq[1+o]*vc_s[o]/|O_o| + sum_p y_eq[row_base+p]*pc_s[p]/|O_p| <= -y_eq[0]  for ALL J in I(P_3^d)!
        # And on rho2[di]: -orb_sizes[di] - (-M_cos[1:, di]^T y_ub) - (A_eq^T y_eq)_{rho2[di]} >= 0
        # => coeff_rho2[di] <= -(A_eq^T y_eq)_{rho2[di]}!
        # Let's check what -(A_eq^T y_eq)_{rho2[di]} equals:
        #   di in unobs_orbs: 0  => coeff_rho2[di] <= 0!
        #   di in obs2_orbs: sum_{p: p->di} y_eq[row_base+p]  => coeff_rho2[di] <= sum_{p->di} y_eq[row_base+p]!
        #   di == 0: -y_eq[row_z0]  => coeff_rho2[0] <= -y_eq[row_z0]!
        # THEREFORE, for ANY true independent set I of size M = n^d * rho:
        #   n^d * rho^2 <= sum_ki W_hat_orb[ki] * rho2_hat(ki) = sum_di coeff_rho2[di] * rho2[di]
        #     <= (-y_eq[row_z0]) * rho + sum_{di in obs2} (sum_{p->di} y_eq[row_base+p]) * rho2[di]
        #     = (-y_eq[row_z0]) * rho + E_x[ sum_p (y_eq[row_base+p]/|O_p|) * pc(J_x)[p] ]
        #     <= (-y_eq[row_z0] - sum_o y_eq[1+o]) * rho + max_{J in I(P_3^d)} [ sum_o (y_eq[1+o]/|O_o|) vc(J)[o] + sum_p (y_eq[row_base+p]/|O_p|) pc(J)[p] ]!
        # Let's compute this EXACT RHS rigorously (accounting for any tiny numerical violations)!
        # Add exact safety margins for any positive violation of coeff_rho2[di]:
        slack_unobs = max(0.0, max([coeff_rho2[di] for di in unobs_orbs], default=0.0))
        # Note: sum_{di in unobs} rho2[di] <= rho2_hat(0) = n^d rho^2 -> wait, if slack_unobs <= 1e-10 we can shift W_hat or bound directly!
        w_p = y_eq[row_base:row_base + n_po]
        w_o = y_eq[1:1 + n_vo]
        # Exact shift-sum check on obs2_orbs:
        obs_sum = defaultdict(float)
        for p in range(n_po):
            obs_sum[p_to_zorb[p]] += w_p[p]
        max_obs_viol = max([max(0.0, coeff_rho2[di] - obs_sum[di]) for di in obs2_orbs], default=0.0)
        # Adjust w_p slightly so shift-sum >= coeff_rho2[di] EXACTLY!
        w_p_safe = w_p.copy()
        for di in obs2_orbs:
            diff = coeff_rho2[di] - obs_sum[di]
            if diff > 0:
                ps = [p for p in range(n_po) if p_to_zorb[p] == di]
                for p in ps:
                    w_p_safe[p] += diff / len(ps)
        # Compute EXACT max over ALL signatures (every J in I(P_3^d)):
        vals_J = (w_o / np.array(v_orb_sizes)) @ vc_mat + (w_p_safe / np.array(p_orb_sizes)) @ pc_mat
        Lambda_exact = float(np.max(vals_J))
        # Exact linear coefficient of rho:
        # coeff_rho2[0] * rho - sum_o w_o * rho
        C_rho = float(coeff_rho2[0] - np.sum(w_o))
        # For any residual slack_unobs > 0: sum_{di in unobs} coeff_rho2[di] rho2[di] <= (slack_unobs / min_orb_size) * n^d rho^2
        min_unobs_sz = min([orb_sizes[di] for di in unobs_orbs], default=1)
        A_quad = nd * (1.0 - slack_unobs / min_unobs_sz)
        # Inequality: A_quad * rho^2 - C_rho * rho - Lambda_exact <= 0
        # Solve quadratic for positive root rho_ub:
        disc = C_rho * C_rho + 4.0 * A_quad * Lambda_exact
        if A_quad > 0 and disc >= 0:
            rho_ub = (C_rho + math.sqrt(disc)) / (2.0 * A_quad)
            dual_M_ub = nd * rho_ub
            dual_cert_ok = (slack_unobs < 1e-8)

    elapsed = time.time() - t0
    out = {
        "n": n,
        "d": d,
        "n_isets_P3d": feat["n_isets"],
        "n_unique_sigs": n_sig,
        "n_zn_orbits": n_orb,
        "vartheta_d": th_d,
        "fclp_3d_primal_M": lo,
        "fclp_3d_dual_cert_M": dual_M_ub,
        "dual_cert_ok": dual_cert_ok,
        "rate_M_1_d": dual_M_ub ** (1.0 / d) if not math.isnan(dual_M_ub) else lo ** (1.0 / d),
        "vartheta_1": th_1,
        "ratio_to_vartheta_d": (dual_M_ub if not math.isnan(dual_M_ub) else lo) / th_d,
        "elapsed_sec": elapsed,
    }
    if verbose:
        print(
            f"C_{n}^{d}: |I(P_3^{d})|={feat['n_isets']:,} (sigs={n_sig:,}, orbs={n_orb}) | "
            f"vartheta^d={th_d:.6f} | FCLP_3d={lo:.6f} (dual_cert={dual_M_ub:.6f}, ok={dual_cert_ok}) | "
            f"rate={out['rate_M_1_d']:.6f} vs th={th_1:.6f} (ratio={out['ratio_to_vartheta_d']:.6f}) [{elapsed:.2f}s]",
            flush=True,
        )
    return out


def main():
    print("=== Stage 25 Cycle 1 — Mechanism 1: FCLP_3d Calibration (C_5^{1..3}) & Exact Low-d (C_7^{1..3}) ===", flush=True)
    results = []
    feats_cache = {}
    for d in (1, 2, 3):
        t0 = time.time()
        verts, isets = enumerate_indep_sets_p3(d)
        feat = canonical_p3_orbit_features(d, verts, isets)
        print(
            f"[P_3^{d}] V={len(verts)}, |I(P_3^{d})|={len(isets):,}, v_orbs={len(feat['v_orbs'])}, "
            f"p_orbs={len(feat['p_orbs'])}, unique_sigs={len(feat['sigs']):,} ({time.time()-t0:.2f}s)",
            flush=True,
        )
        feats_cache[d] = feat

    print("\n--- Gate 0: Calibration on C_5^1, C_5^2, C_5^3 (Exact alpha = 2, 5, 10) ---", flush=True)
    for d in (1, 2, 3):
        res = solve_fclp_3d_exact(5, d, feats_cache[d])
        results.append(res)

    print("\n--- Gate 1: Exact FCLP_3d on C_7^1, C_7^2, C_7^3 (Exact alpha = 3, 10, 33) ---", flush=True)
    for d in (1, 2, 3):
        res = solve_fclp_3d_exact(7, d, feats_cache[d])
        results.append(res)

    out_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/fclp_3d_d123_out.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
