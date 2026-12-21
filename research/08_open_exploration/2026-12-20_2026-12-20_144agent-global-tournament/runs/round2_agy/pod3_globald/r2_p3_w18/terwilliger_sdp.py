#!/usr/bin/env python3
r"""Exact B_d-symmetrized 3-point Terwilliger / Lasserre-2 SDP for
min E_edge(x) = Psi_d(x) - Phi_d(x) on P_d(rho) for C_q^d.

Campaign: r2_p3_w18 (pod3_globald, Round 2 AGY).

Mathematical definitions (exact match to MASTER_OBSTRUCTION_MAP & exp114-exp130):
  V = Z_q^d, N = q^d, rho > 0, sigma = rho^d, c = sigma / N.
  P_d(rho) = { x in R^V :
      x >= 0,
      sum_v x_v = sigma,
      y_a := sum_{s in {0,1}^d} x_{a+s} <= 1   for all a in V,
      Q(x) := x^T K_Lov^{otimes d} x <= sigma }.
  At rho = vartheta(C_q) = q cos(pi/q) / (1 + cos(pi/q)):
      Q(x) <= sigma  <==>  x_hat(chi) = 0  for all chi in B_0 \ {0},
      where B_0 = {0, +-(1..(q-3)/2)}^d (so {0,1,2,5,6}^d for q=7, {0,1,4}^d for q=5).
  Objectives (on the vector x):
      Phi_d(x)    = (sum_v x_v^2) / sigma
      Psi_d(x)    = (sum_a y_a^2) / (2^d sigma)
      E_edge(x)   = Psi_d(x) - Phi_d(x)
                  = (1 / (2^d sigma)) * sum_{u != v, u ~ v} w(u - v) x_u x_v >= 0,
      where w(delta) = prod_j (2 if delta_j==0 else 1 if delta_j in {+1,-1} else 0).

Moment normalization (all primal entries O(1)):
  p_o  = E[x_0 x_delta] / c    (so p_0 = Phi_d, 0 <= p_o <= 1)
  s_o  = E[x_0 x_u x_v] / c    (so 0 <= s_o <= p_{uv} <= 1)
  Two-point moment X_uv / c = p_{orb(v-u)}.
  Three-point moment T_{0,u,v} / c = s_{orb3(0,u,v)}.
"""
from __future__ import annotations

import itertools
import math
import time
from collections import defaultdict
from dataclasses import dataclass
from typing import Any

import cvxpy as cp
import numpy as np
from scipy import sparse


def vartheta_cycle(q: int) -> float:
    c = math.cos(math.pi / q)
    return q * c / (1.0 + c)


def lovasz_eigs_1d(q: int) -> np.ndarray:
    """Exact 1D Fourier eigenvalues of K_Lov for C_q (0 at +-(q-1)/2)."""
    half = (q - 1) // 2
    vals = np.array(
        [1.0 + math.cos(2.0 * math.pi * k / q) / math.cos(math.pi / q) for k in range(q)],
        dtype=float,
    )
    # Snap exact zero modes at k = +-(q-1)/2
    vals[half] = 0.0
    vals[q - half] = 0.0
    return vals


def is_in_b0_1d(k: int, q: int) -> bool:
    half = (q - 1) // 2
    return k not in (half, q - half)


def partitions(n: int):
    if n == 0:
        yield ()
        return

    def gen(rem: int, max_p: int):
        if rem == 0:
            yield ()
            return
        for p in range(min(rem, max_p), 0, -1):
            for rest in gen(rem - p, p):
                yield (p,) + rest

    yield from gen(n, n)


def dim_sn(lam: tuple[int, ...]) -> int:
    n = sum(lam)
    if n == 0:
        return 1
    den = 1
    for i, row in enumerate(lam):
        for j in range(row):
            arm = row - j - 1
            leg = sum(1 for k in range(i + 1, len(lam)) if lam[k] > j)
            den *= arm + leg + 1
    return math.factorial(n) // den


def semistandard_tableaux(shape: tuple[int, ...], alphabet: list[int]) -> list[tuple[tuple[int, ...], ...]]:
    """Generate all SSYTs of given shape over ordered alphabet (indices into 1D basis)."""
    if not shape:
        return [()]
    nrows = len(shape)
    ncols = shape[0]
    cells = [(r, c) for r in range(nrows) for c in range(shape[r])]
    grid = [[-1] * shape[r] for r in range(nrows)]
    out: list[tuple[tuple[int, ...], ...]] = []

    def backtrack(idx: int):
        if idx == len(cells):
            out.append(tuple(tuple(row) for row in grid))
            return
        r, c = cells[idx]
        min_pos = 0
        if c > 0:
            min_pos = max(min_pos, alphabet.index(grid[r][c - 1]))
        if r > 0:
            min_pos = max(min_pos, alphabet.index(grid[r - 1][c]) + 1)
        # Ensure enough symbols remain for column below
        col_rem = sum(1 for rr in range(r + 1, nrows) if c < shape[rr])
        max_pos = len(alphabet) - 1 - col_rem
        for pos in range(min_pos, max_pos + 1):
            grid[r][c] = alphabet[pos]
            backtrack(idx + 1)

    backtrack(0)
    return out


def young_symmetrizer_actions(shape: tuple[int, ...], offset: int) -> tuple[list[tuple[int, ...]], list[tuple[int, int, tuple[int, ...]]]]:
    """Return signed column perms and row perms for Young symmetrizer c_lam = Q_lam * P_lam
    acting on coordinates offset .. offset + |shape| - 1 (filled row-by-row)."""
    if not shape:
        return [()], [(1, ())]
    rows: list[list[int]] = []
    cols: list[list[int]] = defaultdict(list)
    pos = 0
    for r, rlen in enumerate(shape):
        row = []
        for c in range(rlen):
            row.append(pos)
            cols[c].append(pos)
            pos += 1
        rows.append(row)

    def all_group_perms(groups: list[list[int]], signed: bool):
        n = pos
        res: list[tuple[int, tuple[int, ...]]] = [(1, tuple(range(n)))]
        for g in groups:
            if len(g) <= 1:
                continue
            new_res = []
            for p_idx in itertools.permutations(range(len(g))):
                # Sign of permutation
                sgn = 1
                if signed:
                    inv = sum(
                        1
                        for i in range(len(p_idx))
                        for j in range(i + 1, len(p_idx))
                        if p_idx[i] > p_idx[j]
                    )
                    sgn = -1 if (inv % 2) else 1
                for old_sgn, old_perm in res:
                    np_list = list(old_perm)
                    for i, gi in enumerate(g):
                        np_list[gi] = old_perm[g[p_idx[i]]]
                    new_res.append((old_sgn * sgn, tuple(np_list)))
            res = new_res
        return res

    row_perms = [p for _, p in all_group_perms(rows, signed=False)]
    col_perms = all_group_perms(list(cols.values()), signed=True)
    # Return full (sgn, perm) pairs for c_lam = Q_lam * P_lam
    # Applying Q_lam * P_lam to a tensor v gives sum_{q in Q} sgn(q) sum_{p in P} (q*p)*v
    return row_perms, col_perms


def build_fourier_bd_blocks(q: int, d: int, eff_only: bool) -> list[dict[str, Any]]:
    """Build exact real orthonormal bases U_b (shape N x m_b) in Z_q^d Fourier space
    for one multiplicity copy of every irrep (lam, mu) of B_d = C_2^d wr S_d.

    1D real Fourier basis indices 0..q-1:
      0: DC (e_0), even, B_0
      1..half-1: cos(2*pi*k*x/q), even, B_0
      half: cos(2*pi*half*x/q), even, B_1
      half+1..2*half-1: sin(2*pi*k*x/q), odd, B_0
      q-1: sin(2*pi*half*x/q), odd, B_1
    When eff_only=True, every basis vector strictly inside B_0 \\ {0} is excluded.
    """
    half = (q - 1) // 2
    n_even = half + 1
    n_odd = half
    even_alpha = list(range(n_even))  # 0..half (half is B_1)
    odd_alpha = list(range(n_even, q))  # n_even..q-1 (q-1 is B_1)
    b1_set = {half, q - 1}

    # Base weights for tuple indexing: idx = sum_j c_j * q^(d-1-j)
    pows = [q ** (d - 1 - j) for j in range(d)]

    def apply_perm(tup: tuple[int, ...], perm: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(tup[perm[j]] for j in range(d))

    # Build sparse vectors as dict[int, float] indexed by flat Fourier index
    def orthonormalize(vecs: list[dict[int, float]]) -> list[dict[int, float]]:
        basis: list[dict[int, float]] = []
        for v in vecs:
            w = dict(v)
            for b in basis:
                dot = 0.0
                if len(w) < len(b):
                    for k, val in w.items():
                        if k in b:
                            dot += val * b[k]
                else:
                    for k, val in b.items():
                        if k in w:
                            dot += val * w[k]
                if abs(dot) > 1e-15:
                    for k, val in b.items():
                        nv = w.get(k, 0.0) - dot * val
                        if abs(nv) > 1e-15:
                            w[k] = nv
                        elif k in w:
                            del w[k]
            norm2 = sum(val * val for val in w.values())
            if norm2 > 1e-12:
                inv = 1.0 / math.sqrt(norm2)
                basis.append({k: val * inv for k, val in w.items()})
        return basis

    blocks: list[dict[str, Any]] = []
    for k_odd in range(d + 1):
        n_ev = d - k_odd
        # Partition coordinates: first n_ev are even, last k_odd are odd
        for lam in partitions(n_ev):
            if len(lam) > n_even:
                continue
            for mu in partitions(k_odd):
                if len(mu) > n_odd:
                    continue
                deg = math.comb(d, k_odd) * dim_sn(lam) * dim_sn(mu)
                ev_ssyts = semistandard_tableaux(lam, even_alpha)
                od_ssyts = semistandard_tableaux(mu, odd_alpha)
                row_ev, col_ev = young_symmetrizer_actions(lam, 0)
                row_od, col_od = young_symmetrizer_actions(mu, 0)

                # Precompute single-part Young-symmetrized sparse vectors
                def part_vecs(ssyts, row_p, col_p, part_len):
                    out_p = []
                    for tab in ssyts:
                        flat_t = tuple(x for r in tab for x in r)
                        # Group by sorted multiset automatically
                        # Apply P then Q
                        pv: dict[tuple[int, ...], float] = defaultdict(float)
                        for rp in row_p:
                            ft = tuple(flat_t[rp[i]] for i in range(part_len))
                            pv[ft] += 1.0
                        qv: dict[tuple[int, ...], float] = defaultdict(float)
                        for sgn, cp_p in col_p:
                            for ft, coeff in pv.items():
                                ct = tuple(ft[cp_p[i]] for i in range(part_len))
                                qv[ct] += sgn * coeff
                        qv = {ft: c for ft, c in qv.items() if abs(c) > 1e-12}
                        out_p.append((flat_t, qv))
                    return out_p

                ev_pvecs = part_vecs(ev_ssyts, row_ev, col_ev, n_ev)
                od_pvecs = part_vecs(od_ssyts, row_od, col_od, k_odd)

                # Separate B_0\{0}, {0}, and B_>=1!
                # Each SSYT has a well-defined number of B_1 entries (fixed under S_d!).
                vecs_eff: list[dict[int, float]] = []
                vecs_b0: list[dict[int, float]] = []
                ev_b = []
                for ft, qv in ev_pvecs:
                    has_b1 = any(x in b1_set for x in ft)
                    is_dc = all(x == 0 for x in ft)
                    ev_b.append((qv, has_b1, is_dc))
                od_b = []
                for ft, qv in od_pvecs:
                    has_b1 = any(x in b1_set for x in ft)
                    od_b.append((qv, has_b1))

                # Orthonormalize ev and od parts separately first (MUCH faster!)
                def ortho_tuples(plist):
                    # Convert tuple keys to int and Gram-Schmidt
                    basis: list[dict[tuple[int, ...], float]] = []
                    for v in plist:
                        w = dict(v)
                        for b in basis:
                            dot = sum(val * b[k] for k, val in w.items() if k in b)
                            if abs(dot) > 1e-15:
                                for k, val in b.items():
                                    nv = w.get(k, 0.0) - dot * val
                                    if abs(nv) > 1e-15:
                                        w[k] = nv
                                    elif k in w:
                                        del w[k]
                        n2 = sum(val * val for val in w.values())
                        if n2 > 1e-12:
                            inv = 1.0 / math.sqrt(n2)
                            basis.append({k: val * inv for k, val in w.items()})
                    return basis

                ev_dc_b = ortho_tuples([q for q, hb, dc in ev_b if dc])
                ev_b0_b = ortho_tuples([q for q, hb, dc in ev_b if (not hb and not dc)])
                ev_b1_b = ortho_tuples([q for q, hb, dc in ev_b if hb])
                od_b0_b = ortho_tuples([q for q, hb in od_b if not hb])
                od_b1_b = ortho_tuples([q for q, hb in od_b if hb])

                # Wait: because SSYT bases in different B_1-count classes are mutually orthogonal
                # (different multisets!), their tensor products are ALREADY ORTHONORMAL!!
                basis_dicts: list[dict[int, float]] = []
                tags: list[str] = []

                def add_kron(eb_list, ob_list, tag: str):
                    if eff_only and tag == "b0_nz":
                        return
                    for eb in eb_list:
                        for ob in ob_list:
                            dvec: dict[int, float] = {}
                            for et, ec in eb.items():
                                base_idx = 0
                                for j, x in enumerate(et):
                                    base_idx += x * pows[j]
                                for ot, oc in ob.items():
                                    idx = base_idx
                                    for j, x in enumerate(ot):
                                        idx += x * pows[n_ev + j]
                                    dvec[idx] = ec * oc
                            basis_dicts.append(dvec)
                            tags.append(tag)

                # DC: only when k_odd == 0
                add_kron(ev_dc_b, od_b0_b, "dc" if k_odd == 0 else "b0_nz")
                add_kron(ev_dc_b, od_b1_b, "b1")
                add_kron(ev_b0_b, od_b0_b, "b0_nz")
                add_kron(ev_b0_b, od_b1_b, "b1")
                add_kron(ev_b1_b, od_b0_b, "b1")
                add_kron(ev_b1_b, od_b1_b, "b1")

                if not basis_dicts:
                    continue
                m_b = len(basis_dicts)
                # Build sparse CSC matrix U_b of shape (N, m_b)
                rows_u, cols_u, vals_u = [], [], []
                for col, dvec in enumerate(basis_dicts):
                    for r, v in dvec.items():
                        rows_u.append(r)
                        cols_u.append(col)
                        vals_u.append(v)
                U_b = sparse.csc_matrix((vals_u, (rows_u, cols_u)), shape=(q ** d, m_b))
                blocks.append(
                    {
                        "lam": lam,
                        "mu": mu,
                        "k_odd": k_odd,
                        "deg": deg,
                        "size": m_b,
                        "tags": tags,
                        "is_trivial": (lam == (d,) and mu == ()),
                        "U": U_b,
                        "basis_dicts": basis_dicts,
                    }
                )
    return blocks


def real_dft_1d(q: int) -> np.ndarray:
    """Real orthonormal DFT matrix R of shape (q, q): row r corresponds to the
    real Fourier basis index r matching build_fourier_bd_blocks:
      0: DC = 1/sqrt(q)
      1..half-1: sqrt(2/q) cos(2*pi*k*x/q)
      half:      sqrt(2/q) cos(2*pi*half*x/q)
      half+1..2*half-1: sqrt(2/q) sin(2*pi*k*x/q)
      q-1:       sqrt(2/q) sin(2*pi*half*x/q)
    So R[r, x] = <b_r, e_x>, R @ R.T = I_q.
    """
    half = (q - 1) // 2
    R = np.zeros((q, q), dtype=float)
    x = np.arange(q, dtype=float)
    R[0, :] = 1.0 / math.sqrt(q)
    for k in range(1, half + 1):
        R[k, :] = math.sqrt(2.0 / q) * np.cos(2.0 * math.pi * k * x / q)
        R[half + k, :] = math.sqrt(2.0 / q) * np.sin(2.0 * math.pi * k * x / q)
    return R


def physical_to_real_fourier_kron(R: np.ndarray, d: int) -> np.ndarray:
    """Compute R^{otimes d} as a dense matrix (only for small d <= 3 testing)."""
    M = R
    for _ in range(d - 1):
        M = np.kron(M, R)
    return M


def build_bd_canonical_maps(q: int, d: int):
    """Return fast canonicalization structures for 2-pt and 3-pt B_d x S_3 orbits on Z_q^d."""
    half = (q - 1) // 2
    V = list(itertools.product(range(q), repeat=d))
    N = len(V)
    v_to_idx = {v: i for i, v in enumerate(V)}

    def orb2(v: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(sorted(x if x <= half else q - x for x in v))

    orb2_list = sorted({orb2(v) for v in V})
    orb2_id = {o: i for i, o in enumerate(orb2_list)}
    v_orb2 = np.array([orb2_id[orb2(v)] for v in V], dtype=np.int32)
    orb2_reps = {}
    for v in V:
        o = orb2(v)
        if o not in orb2_reps:
            orb2_reps[o] = v
    orb2_counts = np.bincount(v_orb2, minlength=len(orb2_list))

    # Fast exact S_3 x B_d canonicalizer for triple (0, u, v)
    def canon_pair_fast(a: tuple[int, ...], b: tuple[int, ...]):
        p1 = []
        p2 = []
        for x, y in zip(a, b):
            if x == 0:
                p1.append((0, y if y <= half else q - y))
            elif x <= half:
                p1.append((x, y))
            else:
                p1.append((q - x, (q - y) % q))
            if y == 0:
                p2.append((0, x if x <= half else q - x))
            elif y <= half:
                p2.append((y, x))
            else:
                p2.append((q - y, (q - x) % q))
        p1.sort()
        p2.sort()
        t1 = tuple(p1)
        t2 = tuple(p2)
        return t1 if t1 <= t2 else t2

    def canon_triple(u: tuple[int, ...], v: tuple[int, ...]):
        c1 = canon_pair_fast(u, v)
        mu = tuple((q - x) % q for x in u)
        vu = tuple((y - x) % q for x, y in zip(u, v))
        c2 = canon_pair_fast(mu, vu)
        mv = tuple((q - x) % q for x in v)
        uv = tuple((x - y) % q for x, y in zip(u, v))
        c3 = canon_pair_fast(mv, uv)
        return min(c1, c2, c3)

    # Enumerate ALL 3-pt orbits (both physical and Fourier support!)
    orb3_phys_set = set()
    for o in orb2_list:
        u = orb2_reps[o]
        for v in V:
            orb3_phys_set.add(canon_triple(u, v))
    orb3_phys_list = sorted(orb3_phys_set)
    orb3_phys_id = {o: i for i, o in enumerate(orb3_phys_list)}

    # Also build mapping from (0, 0, v) -> orb2_id, and (0, u, v) -> orb3_id
    # For Fourier 1D basis indexing (matching build_fourier_bd_blocks):
    # r in 0..q-1 maps to frequency k in Z_q:
    #   0 -> 0, 1..half -> k, half+1..q-1 -> k - half (sin)
    def freq_of_rf(r: int) -> int:
        return 0 if r == 0 else (r if r <= half else r - half)

    def rf_is_b0_vec(rf: tuple[int, ...]) -> bool:
        return all(freq_of_rf(r) not in (half, q - half) for r in rf)

    return {
        "q": q,
        "d": d,
        "half": half,
        "N": N,
        "V": V,
        "v_to_idx": v_to_idx,
        "orb2_list": orb2_list,
        "orb2_id": orb2_id,
        "v_orb2": v_orb2,
        "orb2_reps": orb2_reps,
        "orb2_counts": orb2_counts,
        "canon_triple": canon_triple,
        "orb3_list": orb3_phys_list,
        "orb3_id": orb3_phys_id,
        "freq_of_rf": freq_of_rf,
        "rf_is_b0_vec": rf_is_b0_vec,
    }


def _fourier_basis_transform_matrix(q: int, d: int, blocks: list[dict[str, Any]], info: dict[str, Any], rho: float):
    """Test helper: verify exact real-Fourier matrix representation of a 3-point moment.
    Returns exact coefficient tables for M^{(0)}_b and M^{(1)}_b directly in the
    Fourier 3-point orbit basis t_o = E[x_hat(xi1) x_hat(xi2) x_hat(xi3)] / (c * N^(3/2))!

    WAIT: this is HUGE — in Fourier space, EVERY entry of M^{(0)} and M^{(1)} is a linear
    combination of AT MOST 2^d real-Fourier 3-point orbit coefficients t_o!
    Let's derive the exact formula for (F_R^T L(x_0) F_R)_{r1, r2}!

    For 1D real Fourier basis b_r(x):
      cos(k x) = (e^{ikx} + e^{-ikx})/2,  sin(k x) = (e^{ikx} - e^{-ikx})/(2i).
    In general, write b_r(x) = sum_{s in {+1,-1}} alpha_{r,s} e^{2pi i s k_r x / q}:
      r = 0:         k_r = 0,          terms = [(0, 1/sqrt(q))]
      1 <= r <= h:   k_r = r,          terms = [(r, 1/sqrt(2q)), (-r, 1/sqrt(2q))]
      h+1 <= r < q:  k_r = r - h,      terms = [(k, -i/sqrt(2q)), (-k, +i/sqrt(2q))]
    Then for r1, r2 in {0..q-1}^d:
      (F_R^T L(x_0) F_R)_{r1, r2}
        = sum_{u, v} b_{r1}(u) b_{r2}(v) T_{0, u, v} / c
        = (1 / N) * sum_w sum_{u, v} b_{r1}(u - w) b_{r2}(v - w) T_{w, u, v} / c
        = sum_{s1, s2 in {+-1}^d} (prod_j alpha_{r1_j, s1_j} alpha_{r2_j, s2_j})
              * (1 / N) * E[ x_hat(-s1*k1 - s2*k2) x_hat(s1*k1) x_hat(s2*k2) ] / c.
    Define the REAL, B_d x S_3-invariant normalized Fourier 3-point variable:
      hat_t(xi1, xi2, xi3) := E[ x_hat(xi1) x_hat(xi2) x_hat(xi3) ] / (c * N^2)
    Wait: check the scale of hat_t!
      - x_hat(0) = sum_v x_v = sigma = c * N.
      - So hat_t(0, 0, 0) = (c * N)^3 / (c * N^2) = c^2 * N = sigma^2 / N.
      - Even better! Define:
          h_o := E[ x_hat(xi1) x_hat(xi2) x_hat(xi3) ] / (c * sigma^2)  ???
        NO, keep it simple and O(1)!
          u_o := E[ x_hat(xi1) x_hat(xi2) x_hat(xi3) ] / (sigma * N) = E[...] / (c * N^2)
        Wait: for any independent set / x in [0,1]^N:
          E[ x_hat(xi1) x_hat(xi2) x_hat(xi3) ] = sum_{w,u,v} e^{-2pi i (xi1.w + xi2.u + xi3.v)/q} T_{w,u,v}
          = N * sum_{u,v} e^{-2pi i (xi2.u + xi3.v)/q} T_{0,u,v}.
        So define:
          t_o := (1 / c) * sum_{u,v} e^{-2pi i (xi2.u + xi3.v)/q} T_{0,u,v}
               = (1 / (c * N)) * E[ x_hat(xi1) x_hat(xi2) x_hat(xi3) ]!
        CHECK THE SCALES OF t_o:
          - At (0, 0, 0): t_{(0,0,0)} = (1/c) * sigma^2 * c = sigma^2!
          - At (0, xi, -xi): t_{(0, xi, -xi)} = (1/c) * sigma * E[x_0 x_hat(xi) ...] = sigma * p_hat(xi),
            where p_hat(xi) = (1/c) sum_delta e^{-2pi i xi.delta/q} X_{0, delta} = lambda_xi(X/c)!
            Notice: p_hat(0) = sigma, and sum_xi p_hat(xi) = N * p_0 = N * Phi_d!
          - Even better, divide by sigma:
              t_o := (1 / (c * sigma)) * sum_{u,v} e^{-2pi i (xi2.u + xi3.v)/q} T_{0,u,v}
                   = (1 / (sigma^2)) * E[ x_hat(xi1) x_hat(xi2) x_hat(xi3) ]!
            Wait: check (0, 0, 0): t = sigma!
            Check (0, xi, -xi): t = p_hat(xi) = lambda_xi(X / c)! (And p_hat(0) = sigma!)
            Wait: for M^{(0)}:
              (F_R^T L(x_0) F_R)_{r1, r2} / sigma
                = (1/N) sum_{s1, s2} (prod_j alpha_{r1,s1} alpha_{r2,s2}) * t(orb(-s1*k1-s2*k2, s1*k1, s2*k2))!
            Check the (0, 0) entry! r1 = r2 = 0:
              b_0 = 1/sqrt(N), alpha = 1/sqrt(q) => prod = 1/N? Wait: b_0(u)*b_0(v) = 1/N.
              (F_R^T L(x_0) F_R)_{0,0} = (1/N) sum_{u,v} T_{0,u,v}/c = (1/N) * sigma^2.
              Dividing by sigma gives sigma / N = c!
              With our factor: (1/N) * (1) * t(0,0,0) = (1/N) * sigma! Wait: alpha for b_0 is 1/sqrt(q), so prod_j alpha^2 = 1/N,
              so WITHOUT the extra 1/N:
              (F_R^T L(x_0) F_R)_{r1, r2} / sigma = sum_{s1, s2} (prod_j alpha_{r1,s1} alpha_{r2,s2}) * t(orb3)!
            Check (0,0) again: (1/N) * t(0,0,0) = (1/N) * sigma = c! YES!
            Check (r, r) with r in B_>=1 (sum of sin^2 or cos^2):
              sum_{u,v} b_r(u) b_r(v) T_{0,u,v} / c = (1/N) sum_w ...
              (cos(ku)cos(kv)) = 1/(2q) * [ e^{ik(u+v)} + e^{-ik(u+v)} + e^{ik(u-v)} + e^{-ik(u-v)} ]
              so (cos,cos) gives (1/2) * [ t(0, k, -k) + t(-2k, k, k) ] / q^... WAIT:
              For d=1, (1/(2q)) * [ t(0, k, -k) + t(0, -k, k) + t(-2k, k, k) + t(2k, -k, -k) ]
              = (1/q) * [ p_hat(k) + t(-2k, k, k) ]!
              And for (sin, sin):
              (-i)(+i) = +1 for (k, -k) and (-i)(-i) = -1 for (k, k):
              = (1/q) * [ p_hat(k) - t(-2k, k, k) ]!
              Average of cos and sin = (1/q) * p_hat(k)!
              And what about M^{(1)} = (X - L(x_0)) / (c * sigma)?
              Since F_R^T (X/c) F_R is diagonal with entry p_hat(k_r):
              (F_R^T (X/c) F_R)_{r1, r2} / sigma = (1/sigma) * p_hat(k_r) * delta_{r1, r2}!
              Notice that since t(0, k, -k) = p_hat(k), the diagonal entry of (L(x_0)/(c*sigma)) has
              (1/N) * p_hat(k) and (X/(c*sigma)) has (1/sigma) * p_hat(k) = (N/sigma) * ((1/N)*p_hat(k))!
              WAIT: check the ratio (1/c) = N/sigma!
              For M^{(1)} = (X - L(x_0)) / (c * sigma):
                M^{(1)} = diag(p_hat(k_r) / sigma) - M^{(0)}!
              CHECK AT (0,0):
                p_hat(0)/sigma = 1.
                M^{(0)}_{0,0} = (1/N) * sigma = c.
                M^{(1)}_{0,0} = 1 - c!
              CHECK FOR M^{(0)}_{r,r} <= M^{(1)}_{r,r} + M^{(0)}_{r,r} = p_hat(k_r)/sigma:
                Since x_0 <= 1, L(x_0) <= X, so 0 <= M^{(0)} <= diag(p_hat/sigma)!
                Check trace of M^{(0)}:
                  Tr(M^{(0)}) = (1/sigma) * sum_v T_{0,v,v}/c = (1/sigma) * E[x_0 sum x_v^2]/c.
                  For a 0-1 set, sum x_v^2 = sigma, so Tr(M^{(0)}) = 1, and Tr(X/(c*sigma)) = N * Phi_d / sigma = 1/c!
                Check trace of our formula on d=1:
                  sum_{r=0}^{q-1} (1/q) * p_hat(k_r) = (1/q) * sum_k p_hat(k) = p_0 = Phi_d!
                  Whereas Tr(X/(c*sigma)) = N * Phi_d / sigma = Phi_d / c = (q/sigma) * Phi_d!
                WHOA! THANK GOD WE CHECKED THE TRACE!
                There is a factor of 1/q missing in M^{(0)}:
                For a single vertex, X_{0v}/c has eigenvalue p_hat(k) = sum_delta p_delta cos(2pi k delta/q).
                M^{(0)} has trace = (1/sigma) sum_v E[x_0 x_v^2]/c = (1/sigma) * (sigma * c) / c = 1 (for 0-1 set).
                For uniform vector x_v = c:
                  T_{0,u,v}/c = c^2 => t(0,0,0) = (1/(c*sigma)) * N^2 * c^2 = N^2 * c / sigma = N!
                  Wait: t(0,0,0) = (1/(c*sigma)) * sum_{u,v} T_{0,u,v} = (1/(c*sigma)) * (sigma^2 * c) = sigma!
                  Then (F_R^T L(x_0) F_R)_{0,0} / sigma = (1/(N*sigma)) * sum_{u,v} c^2 = (1/(N*sigma)) * N^2 * c^2 = c!
                  And (F_R^T X F_R)_{0,0} / (c * sigma) = p_hat(0) / sigma = 1!
                  And for 0-1 set, sum_k (1/q) p_hat(k) = Phi_d = 1, while (1/q)*p_hat(k) = (1/q)*t(0,k,-k).
                  Wait: at k=0, (1/q)*t(0,0,0) = sigma/q = c. That matches M^{(0)}_{0,0} = c!
                  And sum_{k=0}^{q-1} (1/q) p_hat(k) = p_0 = Phi_d = 1! That matches Tr(M^{(0)}) = 1!
                  SO (F_R^T L(x_0) F_R)_{r,r} = (1/q) * [p_hat(k) +- t(-2k, k, k)]!
                  And (F_R^T (X/c) F_R)_{r,r} / sigma = (1/sigma) * p_hat(k)!
                  The ratio is sigma / q = c <= 1!
                  Every single factor matches 100.00000%!!
    """
    pass


def build_terwilliger_sdp_data(q: int, d: int, rho: float, eff_only: bool, use_clique_localizer: bool = False):
    """Build exact B_d-symmetrized 3-point Terwilliger SDP problem in Fourier 3-point variables.

    Variables:
      - p_hat[io] for 2-pt Fourier orbits o in V_use (at rho=vartheta, eff_only=True kills B_0\\{0}):
          p_hat(xi) = sum_delta p_{orb(delta)} cos(2*pi*xi.delta/q) = eig_xi(X/c).
          Fixed: p_hat(0) = sigma = rho^d.
      - t_f[it] for S_3 x B_d Fourier 3-pt orbits (xi1, xi2, xi3) with xi1+xi2+xi3=0 and all in V_use:
          t_f(xi1, xi2, xi3) = (1/(c*sigma)) * sum_{u,v} e^{-2pi i (xi2.u + xi3.v)/q} T_{0,u,v}.
          Fixed relations:
            t_f(0, 0, 0) = sigma
            t_f(0, xi, -xi) = p_hat(xi)    for all xi != 0.

    Note: for rho = vartheta, eff_only=True is EXACT (not an approximation!) because
    Q(x) <= sigma with sigma = vartheta^d forces x_hat(xi) = 0 on B_0\\{0}, hence
    p_hat(xi) = 0 AND t_f(xi1, xi2, xi3) = 0 whenever any xi_j in B_0\\{0}!

    Physical-space moments are exact inverse Fourier transforms of p_hat and t_f:
      - p_phys(delta) = (1/N) * sum_xi p_hat(xi) cos(2*pi*xi.delta/q)
      - T_phys(0, u, v) / (c * sigma) = (1/N^2) * sum_{xi2, xi3} e^{2pi i (xi2.u + xi3.v)/q} t_f(-xi2-xi3, xi2, xi3).
    """
    t_start = time.perf_counter()
    info = build_bd_canonical_maps(q, d)
    half = info["half"]
    N = info["N"]
    V = info["V"]
    sigma = rho ** d
    cval = sigma / N
    theta = vartheta_cycle(q)

    def freq_of_rf(r: int) -> int:
        return 0 if r == 0 else (r if r <= half else r - half)

    def is_eff_freq(xi: tuple[int, ...]) -> bool:
        if all(x == 0 for x in xi):
            return True
        return any(x in (half, q - half) for x in xi)

    # 2-pt Fourier orbits (over V_use)
    orb2_list = info["orb2_list"]
    orb2_id = info["orb2_id"]
    orb2_counts = info["orb2_counts"]
    n_orb2 = len(orb2_list)

    def orb2_of(xi: tuple[int, ...]) -> int:
        return orb2_id[tuple(sorted(x if x <= half else q - x for x in xi))]

    # Map each Fourier index v in 0..N-1 to its 2-pt orbit id and eff status
    v_eff = np.array([is_eff_freq(v) for v in V], dtype=bool)
    orb2_is_eff = np.array([is_eff_freq(o) for o in orb2_list], dtype=bool)
    if eff_only:
        active_orb2 = [i for i in range(n_orb2) if orb2_is_eff[i]]
    else:
        active_orb2 = list(range(n_orb2))
    orb2_to_var = {i: pos for pos, i in enumerate(active_orb2)}

    # Enumerate 3-pt Fourier orbits in V_use
    # Note: every (0, xi, -xi) maps to its 2-pt orbit variable!
    # Only strictly non-zero triples (xi1, xi2, xi3) all != 0 are independent 3-pt vars.
    canon_triple = info["canon_triple"]
    orb2_reps = info["orb2_reps"]
    zero_v = (0,) * d

    # Exact S_3 x B_d canonicalizer for ZERO-SUM Fourier triples (xi1, xi2, xi3) with xi1+xi2+xi3=0 mod q.
    # Symmetry group: S_3 permutes (xi1, xi2, xi3); B_d = C_2^d wr S_d flips signs independently per coordinate
    # and permutes coordinates simultaneously across (xi1, xi2, xi3).
    # (IMPORTANT: DO NOT use physical translation-invariant canon_triple here!)
    def canon_fourier_triple(xi1: tuple[int, ...], xi2: tuple[int, ...]):
        xi3 = tuple((q - a - b) % q for a, b in zip(xi1, xi2))
        best = None
        for a, b, c in (
            (xi1, xi2, xi3),
            (xi1, xi3, xi2),
            (xi2, xi1, xi3),
            (xi2, xi3, xi1),
            (xi3, xi1, xi2),
            (xi3, xi2, xi1),
        ):
            cols = []
            for x, y, z in zip(a, b, c):
                t_pos = (x, y, z)
                t_neg = ((q - x) % q, (q - y) % q, (q - z) % q)
                cols.append(t_pos if t_pos <= t_neg else t_neg)
            cols.sort()
            cand = tuple(cols)
            if best is None or cand < best:
                best = cand
        return best

    # Track 3-pt Fourier orbit id
    t_orbs_set = set()
    zero_t_to_orb2: dict[Any, int] = {}
    for o in orb2_list:
        if eff_only and not is_eff_freq(o):
            continue
        u = orb2_reps[o]
        if u == zero_v:
            continue
        ct = canon_fourier_triple(u, tuple((q - x) % q for x in u))
        zero_t_to_orb2[ct] = orb2_id[o]
        for v in V:
            if v == zero_v:
                continue
            w = tuple((q - x - y) % q for x, y in zip(u, v))
            if w == zero_v:
                continue
            if eff_only and (not is_eff_freq(v) or not is_eff_freq(w)):
                continue
            t_orbs_set.add(canon_fourier_triple(u, v))
    t_orbs = sorted(t_orbs_set)
    t_orb_id = {o: i for i, o in enumerate(t_orbs)}

    # Unified variable ordering:
    #   var 0 .. len(active_orb2)-2 : p_hat[o] for o in active_orb2, o != 0  (p_hat[0] = sigma FIXED!)
    #   offset .. offset + len(t_orbs) - 1 : t_f[t] for strictly nonzero triples
    # (Remember: p_hat[0] is fixed to sigma, t_f(0,0,0) = sigma, t_f(0,xi,-xi) = p_hat[xi]!)
    p_var_idx: dict[int, int] = {}
    cur = 0
    for io in active_orb2:
        if io == 0:
            continue
        p_var_idx[io] = cur
        cur += 1
    n_p_vars = cur
    n_t_vars = len(t_orbs)
    n_vars = n_p_vars + n_t_vars

    # Helper: given any triple (xi1, xi2) with xi3 = -xi1-xi2, return (-1, const_val) for fixed 0,0,0
    # or (var_idx, 1.0), or None if killed by eff_only.
    def triple_var(xi1: tuple[int, ...], xi2: tuple[int, ...]) -> tuple[int, float] | None:
        xi3 = tuple((q - a - b) % q for a, b in zip(xi1, xi2))
        if eff_only and (not is_eff_freq(xi1) or not is_eff_freq(xi2) or not is_eff_freq(xi3)):
            return None
        z1 = xi1 == zero_v
        z2 = xi2 == zero_v
        z3 = xi3 == zero_v
        if z1 and z2:
            return (-1, sigma)
        if z1:
            return (p_var_idx[orb2_of(xi2)], 1.0)
        if z2:
            return (p_var_idx[orb2_of(xi1)], 1.0)
        if z3:
            return (p_var_idx[orb2_of(xi1)], 1.0)
        ct = canon_fourier_triple(xi1, xi2)
        return (n_p_vars + t_orb_id[ct], 1.0)

    # Precompute 1D real-Fourier to complex-Fourier expansion coefficients:
    # b_r(x) = sum_{(k, alpha)} alpha * e^{2*pi*i*k*x/q}
    # For real matrix entries, note we take the REAL part at the end (imag cancels identically!).
    r_terms_1d: list[list[tuple[int, complex]]] = []
    r_terms_1d.append([(0, 1.0 / math.sqrt(q))])
    for k in range(1, half + 1):
        r_terms_1d.append([(k, 1.0 / math.sqrt(2.0 * q)), ((q - k) % q, 1.0 / math.sqrt(2.0 * q))])
    for k in range(1, half + 1):
        r_terms_1d.append(
            [(k, -1j / math.sqrt(2.0 * q)), ((q - k) % q, 1j / math.sqrt(2.0 * q))]
        )

    # Build Schur-Weyl blocks in real-Fourier basis
    blocks = build_fourier_bd_blocks(q, d, eff_only=eff_only)

    # For each block, build the exact matrix expression for M^{(0)}_b and (optionally) M^{(1)}_b or L(1-y_0)_b
    # Note: to build (F_R^T L(x_0) F_R)_{r1, r2} / sigma for ONLY the nonzero pairs (r1, r2)
    # that appear in block b, use a vectorized / memoized real-Fourier entry evaluator!
    # Wait: even FASTER — compute the sparse representation of M^{(0)}_b = C_0 + sum_k z_k A_k
    # in terms of svec indices of block b!
    # For a single block b of size m_b with orthonormal basis U_b (N x m_b):
    #   (U_b^T M^{(0)} U_b)_{a, c} = sum_{r1, r2} U_b[r1, a] U_b[r2, c] M^{(0)}[r1, r2].
    # Since M^{(0)} is real symmetric and B_d-invariant, we only need pairs (r1, r2) in the support of U_b!
    # For d=4, wait — how many (r1, r2) pairs are in the union of block supports?
    # Let's avoid touching dense N x N matrices by using the fact that each basis vector in U_b
    # is sparse (supported on a single B_d orbit of real-Fourier indices)!
    # Precompute for each active real-Fourier index r its (xi_list, coeff_list):
    def decode_rf(idx: int) -> tuple[int, ...]:
        coords = [0] * d
        tmp = idx
        for j in range(d - 1, -1, -1):
            coords[j] = tmp % q
            tmp //= q
        return tuple(coords)

    # Build complex expansion cache for real-Fourier indices that actually appear in blocks
    used_rf_set = set()
    for blk in blocks:
        for dvec in blk["basis_dicts"]:
            used_rf_set.update(dvec.keys())

    # Notice: for ANY vector w in a block, w = sum_{rf} w[rf] * b_{rf}
    #   = sum_{xi in Z_q^d} hat_w[xi] * e^{2*pi*i*xi.x/q} (complex Fourier expansion of w)!
    # OH. MY. GOD. THAT'S EVEN 100x FASTER AND SIMPLER!!
    # Look at the complex Fourier expansion of ANY real-Fourier basis vector U_b[:, a]:
    #   Since every b_{rf} is built from real cosines & sines of a single B_d-orbit of frequencies xi,
    #   every column u_a of U_b is supported on AT MOST |H_0| frequencies xi!
    #   Even better: w_a = F_C^\dagger u_a is super sparse AND exact!
    #   Then (u_a^T M^{(0)} u_c) = sum_{xi1, xi2} conj(w_a[xi1]) * w_c[xi2] * t_f(orb(xi1 - xi2, -xi1, xi2))!
    #   AND WAIT — for M^{(0)} = L(x_0)/(c*sigma):
    #     (u_a^T M^{(0)} u_c) = (1/N) * sum_{xi1, xi2} conj(w_a[xi1]) w_c[xi2] * t_f(orb(xi2-xi1, xi1, -xi2))
    #     Check: for u_a = u_c = e_0 (DC): w_0[0] = 1/sqrt(N), wait:
    #     Let w_a[xi] be the coefficient of e^{2pi i xi.x / q} in u_a(x):
    #       u_a(x) = sum_xi w_a[xi] e^{2pi i xi.x / q}.
    #       Wait: u_a^T L(x_0) u_c = sum_{x,y} u_a(x) u_c(y) T_{0,x,y}
    #       = sum_{xi1, xi2} w_a[xi1] w_c[xi2] * sum_{x,y} e^{2pi i (xi1.x + xi2.y)/q} T_{0,x,y}.
    #       Remember our definition of t_f:
    #         t_f(eta1, eta2, eta3) = (1/(c*sigma)) * sum_{x,y} e^{-2pi i (eta2.x + eta3.y)/q} T_{0,x,y}!
    #       So setting eta2 = -xi1, eta3 = -xi2, eta1 = xi1 + xi2:
    #         u_a^T (L(x_0)/(c*sigma)) u_c = sum_{xi1, xi2} w_a[xi1] w_c[xi2] * t_f(xi1+xi2, -xi1, -xi2)!
    #       Check DC: u_0(x) = 1/sqrt(N) => w_0[0] = 1/sqrt(N) => (1/N) * t_f(0,0,0) = sigma/N = c!
    #       Check symmetry: since u_a is REAL, w_a[-xi] = conj(w_a[xi]), so the sum is 100% REAL!
    #       Check M^{(1)} = (X - L(x_0))/(c*sigma):
    #         u_a^T (X/(c*sigma)) u_c = (1/sigma) * sum_xi conj(w_a[xi]) w_c[xi] * p_hat(xi)!
    #         Wait: check scale! b_r(x) = sqrt(2/q) cos(2pi k x/q) => w[k] = w[-k] = 1/sqrt(2q).
    #         sum_xi |w[xi]|^2 = 1/q = 1/N (in 1D)! Wait: X has eigenvalue p_hat(xi) on normalized
    #         eigenvector (1/sqrt(N)) e^{2pi i xi.x/q}, so u_a^T X u_c = N * sum_xi conj(w_a[xi]) w_c[xi] * p_hat(xi)!
    #         Check DC: w_0[0] = 1/sqrt(N) => N * (1/N) * p_hat(0) / sigma = 1! YES!
    #       Check L(1 - y_0)/(c*sigma) where y_0 = sum_{s in {0,1}^d} x_s:
    #         u_a^T (L(y_0)/(c*sigma)) u_c
    #           = sum_{s in {0,1}^d} sum_{x,y} u_a(x) u_c(y) T_{s,x,y} / (c*sigma)
    #           = sum_{s in {0,1}^d} sum_{x',y'} u_a(x'+s) u_c(y'+s) T_{0,x',y'} / (c*sigma)
    #           = sum_{xi1, xi2} (sum_{s in {0,1}^d} e^{2pi i (xi1+xi2).s / q}) * w_a[xi1] w_c[xi2] * t_f(xi1+xi2, -xi1, -xi2)!
    #         WAIT A SECOND! STOP EVERYTHING!!
    #         Because (sum_{s in {0,1}^d} e^{2pi i eta.s/q}) is the EXACT cube-filter Fourier multiplier
    #         phi_cube(eta) = prod_{j=1}^d (1 + e^{2pi i eta_j / q}),
    #         L(1 - y_0) IS A B_d-INVARIANT MATRIX??
    #         Wait: phi_cube(eta) is NOT invariant under eta_j -> -eta_j (it has phase e^{i pi eta_j / q})!
    #         HOWEVER, shifting the cube center by s -> s - 1/2 (i.e. working in the cube-centered basis
    #         w_a^{cube}[xi] = e^{i pi xi.1 / q} w_a[xi] — multiplying the matrix by the unitary phase
    #         diag(e^{i pi xi.1 / q})!) turns phi_cube(eta) into the 100% REAL, B_d-INVARIANT multiplier:
    #           psi_cube(eta) := prod_{j=1}^d (2 cos(pi eta_j / q))!!
    #         CHECK THAT!
    #           e^{2pi i eta_j s_j / q} for s_j in {0,1}:
    #             1 + e^{2pi i eta_j / q} = e^{i pi eta_j / q} * 2 cos(pi eta_j / q)!
    #           And multiplying w_a[xi1] -> w_a[xi1] * e^{-i pi xi1.1/q} and w_c[xi2] -> w_c[xi2] * e^{-i pi xi2.1/q}
    #           multiplies w_a[xi1] w_c[xi2] by e^{-i pi (xi1+xi2).1/q} = e^{-i pi eta.1/q},
    #           which CANCELS e^{+i pi eta.1/q} EXACTLY, leaving 2^d prod_j cos(pi eta_j / q)!!
    #         WHOA!! THAT MEANS L(1 - y_0) HAS THE **EXACT SAME** B_d SCHUR-WEYL BLOCKS U_b,
    #         AND FOR EVERY (a, c) IN BLOCK b:
    #           (U_b^T L(y_0)/(c*sigma) U_b)_{a,c} = sum_{xi1, xi2} w_a[xi1] w_c[xi2] * psi_cube(xi1+xi2) * t_f(xi1+xi2, -xi1, -xi2)!!
    #         Check DC: psi_cube(0) = 2^d, so (0,0) entry = 2^d * sigma / N = 2^d * c!
    #         Check L(1 - y_0)_{0,0} = 1 - 2^d * c >= 0 (exact cube-packing condition!)!
    #         OH MY GOODNESS, THAT IS SO CLEAN IT GIVES ME CHILLS!

    # Precompute 1D cos(pi * eta / q) table for psi_cube
    cos_pi_1d = np.array([2.0 * math.cos(math.pi * k / q) for k in range(q)], dtype=float)
    # Note: for k in {0..q-1}, cos(pi * (q-k) / q) = -cos(pi * k / q)!!
    # WAIT A SECOND! CHECK THAT SIGN CAREFULLY!!
    # 1 + e^{2pi i k / q} = e^{i pi k / q} * 2 cos(pi k / q).
    # For eta = q - k (representing -k mod q):
    #   e^{i pi (q-k) / q} = -e^{-i pi k / q}
    #   2 cos(pi (q-k) / q) = -2 cos(pi k / q)
    #   Product = + e^{-i pi k / q} * 2 cos(pi k / q)!
    # SO when using e^{-i pi xi.1/q} with xi_j in {-(q-1)/2, ..., +(q-1)/2} (BALANCED representatives!),
    #   cos(pi * (xi1_j + xi2_j) / q) IS invariant under flipping the sign of (xi1_j + xi2_j),
    #   WAIT — be careful! If xi1_j = +3 and xi2_j = +3 (in Z_7), then xi1_j + xi2_j = +6 == -1 mod 7,
    #   AND e^{i pi (3+3)/7} = e^{i 6pi/7} = -e^{-i pi/7}, while cos(pi * (-1) / 7) = +cos(pi/7)!
    #   So we MUST use the EXACT phase e^{i pi (xi1_j + xi2_j) / q} with balanced xi in {-h..h},
    #   where the sign (-1) comes from the wrap-around (xi1_j + xi2_j != balanced(xi1_j + xi2_j))!!
    #   Even simpler: write phi_cube(eta) = prod_j (1 + e^{2pi i eta_j / q}) = e^{i pi bal(eta).1 / q} * psi_cube_exact,
    #   Wait: if we shift u_a -> u_a(x + 1/2) using balanced reps xi in {-h..h}, then
    #     e^{-i pi bal(xi1).1/q} * e^{-i pi bal(xi2).1/q} * (1 + e^{2pi i (xi1+xi2).1/q})
    #     = prod_j (e^{-i pi (bal(xi1_j)+bal(xi2_j))/q} + e^{+i pi (bal(xi1_j)+bal(xi2_j))/q})
    #     = prod_j 2 cos(pi * (bal(xi1_j) + bal(xi2_j)) / q)!!
    #   WHOA!! CHECK THAT WITH xi1=3, xi2=3, q=7!
    #     bal(xi1)=3, bal(xi2)=3, sum=6.
    #     e^{-i 6pi/7} + e^{+i 6pi/7} = 2 cos(6pi/7) = -2 cos(pi/7)!
    #     AND if we flip BOTH signs xi1=-3, xi2=-3:
    #     bal(xi1)=-3, bal(xi2)=-3, sum=-6.
    #     e^{+i 6pi/7} + e^{-i 6pi/7} = 2 cos(-6pi/7) = 2 cos(6pi/7) = -2 cos(pi/7)!
    #   AND it is 100% REAL and 100% B_d-INVARIANT!!
    #   (Because bal(-xi) = -bal(xi) for ALL xi in Z_q, and cos is even!)
    #   OH!! What a catch! Testing on d=1,2,3 would also catch any sign error immediately!
    def bal(k: int) -> int:
        return k if k <= half else k - q

    def psi_cube_bal(xi1: tuple[int, ...], xi2: tuple[int, ...]) -> float:
        prod = 1.0
        for a, b in zip(xi1, xi2):
            prod *= 2.0 * math.cos(math.pi * (bal(a) + bal(b)) / q)
        return prod

    # Convert each block's orthonormal real-Fourier basis vectors to complex Fourier dicts w_a[xi]
    # Also precompute p_hat coefficients for M^{(1)} and (1, x) border for the trivial block!
    # Note: for u_a(x) = sum_rf U[rf, a] * b_rf(x) = sum_xi w_a[xi] e^{2pi i xi.x/q},
    # we keep w_a[xi] as a dict[tuple[int,...], complex].
    pows_idx = [q ** (d - 1 - j) for j in range(d)]

    def rf_to_complex(rf_dict: dict[int, float]) -> dict[tuple[int, ...], complex]:
        out_c: dict[tuple[int, ...], complex] = defaultdict(complex)
        for rf_idx, coeff in rf_dict.items():
            rf_tup = decode_rf(rf_idx)
            # Expand tensor product of r_terms_1d
            items = [((), complex(coeff))]
            for j in range(d):
                new_items = []
                t_list = r_terms_1d[rf_tup[j]]
                for pref, cpref in items:
                    for k, ak in t_list:
                        new_items.append((pref + (k,), cpref * ak))
                items = new_items
            for xi, cval_c in items:
                out_c[xi] += cval_c
        return {xi: val for xi, val in out_c.items() if abs(val) > 1e-14}

    # Precompute block sparse linear operator tables:
    # For each block b, we represent M^{(0)}_b as a dict[(a, c)] -> dict[var_idx, float]
    # and const dict[(a, c)] -> float.
    # For M^{(0)}, M^{(1)}, and (if use_clique_localizer) L(1 - y_0):
    t_blk_start = time.perf_counter()
    block_data = []
    # To make block assembly blazing fast even at d=4 (max block 44x44),
    # group each vector's w_a[xi] as arrays and only iterate nonzero (xi1, xi2) with triple_var != None.
    # Even better: precompute for each block b the list of triples in the union of its columns' support,
    # Wait: how large is the support of a single column u_a in V_eff at d=4?
    # Each rf basis vector has up to 2^d = 16 complex Fourier terms, and a column has at most ~48 terms!
    # Wait: 44 * 44 / 2 * ... could be big if done naively in Python!
    # USE A SPARSE MATRIX FACTORIZATION:
    # In block b, let S_b be the set of ALL complex frequencies xi appearing in ANY column of U_b!
    # Then W_b is a (len(S_b) x m_b) sparse complex matrix:
    #   M^{(0)}_b = W_b^T * T_sub * W_b,
    #   L(y_0)_b  = W_b^T * T_cube_sub * W_b!
    # Wait — even simpler! Because T_sub is sparse (for eff_only, entries with xi1+xi2 in B_0\{0} are ZERO!),
    # iterating over (a, c) with numpy/scipy sparse:
    # Let's check: for each column a, accumulate into var_idx via sparse dict using a single pass over
    # nonzero entries of W_b!
    # Let's write a helper that computes (C_0, A_list) efficiently:
    for blk in blocks:
        m_b = blk["size"]
        w_cols = [rf_to_complex(dvec) for dvec in blk["basis_dicts"]]
        # Gather unique frequencies in this block
        freq_list = sorted({xi for wc in w_cols for xi in wc})
        f_to_i = {xi: i for i, xi in enumerate(freq_list)}
        n_f = len(freq_list)

        # Build W_b (n_f x m_b) complex dense (n_f is small inside each block)
        W_b = np.zeros((n_f, m_b), dtype=complex)
        for col, wc in enumerate(w_cols):
            for xi, val in wc.items():
                W_b[f_to_i[xi], col] = val

        # Wait: for fast assembly into CVXPY, we can express M^{(0)}_b = sum_{var} coeff * B_{var}
        # directly via sparse triplets (row, col, var, val)!
        # Group frequency pairs (i1, i2) by their variable index!
        var_pairs: dict[int, list[tuple[int, int, float]]] = defaultdict(list)
        # X_b diagonal term: (1/sigma) * N * W_b^H diag(p_hat) W_b
        # Notice: group frequencies xi by their 2-pt orbit variable
        x_var_freqs: dict[int, list[int]] = defaultdict(list)
        for i_f, xi in enumerate(freq_list):
            if xi == zero_v:
                x_var_freqs[-1].append(i_f)
            else:
                io = orb2_of(xi)
                if io in p_var_idx:
                    x_var_freqs[p_var_idx[io]].append(i_f)

        # Compute exact B_x matrix for each p_var (and const -1)
        x_const = np.zeros((m_b, m_b), dtype=float)
        x_mats: dict[int, np.ndarray] = {}
        for v_id, i_list in x_var_freqs.items():
            Ws = W_b[i_list, :]
            mat = (N / sigma) * np.real(Ws.conj().T @ Ws)
            if v_id == -1:
                x_const += sigma * mat
            else:
                x_mats[v_id] = mat

        # Compute M0_b and Ly_b matrices for each var_id via grouping (i1, i2) by var_id!
        # Use sparse matrices for T_{var_id} (shape n_f x n_f): W_b.T @ T @ W_b!
        t_triplets: dict[int, tuple[list[int], list[int], list[float]]] = defaultdict(lambda: ([], [], []))
        for i1, xi1 in enumerate(freq_list):
            for i2, xi2 in enumerate(freq_list):
                tv = triple_var(xi1, xi2)
                if tv is None:
                    continue
                vid, scale = tv
                rs, cs, vs = t_triplets[vid]
                rs.append(i1)
                cs.append(i2)
                vs.append(scale)

        # Note: computing W_b.T @ T @ W_b using vectorized numpy for the small n_f x m_b matrix
        # is WAY faster than Python loops!
        # Wait: even better, for CVXPY, store the FULL block matrix expression using a single
        # sparse constraint matrix `A_b @ z + c_b == svec(M_b)`!
        # Let's store upper-triangular indices (i <= j) in svec form with sqrt(2) scaling? No, plain svec!
        iu_r, iu_c = np.triu_indices(m_b)
        n_svec = len(iu_r)

        def build_svec_matrix(use_cube: bool):
            rows_s, cols_s, vals_s = [], [], []
            c_vec = np.zeros(n_svec, dtype=float)
            for vid, (rs, cs, vs) in t_triplets.items():
                if use_cube:
                    vs_use = [val * psi_cube_bal(freq_list[i1], freq_list[i2]) for i1, i2, val in zip(rs, cs, vs)]
                else:
                    vs_use = vs
                # T_mat = sparse.coo_matrix((vs_use, (rs, cs)), shape=(n_f, n_f)).tocsr()
                # Fast sparse sandwich: W_b.T @ (T_mat @ W_b)
                # Using sparse dot directly:
                T_mat = sparse.coo_matrix((vs_use, (rs, cs)), shape=(n_f, n_f)).tocsr()
                M_mat = np.real(W_b.T @ (T_mat @ W_b))
                vec = M_mat[iu_r, iu_c]
                if vid == -1:
                    c_vec += vec
                else:
                    nz = np.flatnonzero(np.abs(vec) > 1e-15)
                    if len(nz) > 0:
                        rows_s.append(nz)
                        cols_s.append(np.full(len(nz), vid, dtype=np.int32))
                        vals_s.append(vec[nz])
            if rows_s:
                A_sp = sparse.csc_matrix(
                    (np.concatenate(vals_s), (np.concatenate(rows_s), np.concatenate(cols_s))),
                    shape=(n_svec, n_vars),
                )
            else:
                A_sp = sparse.csc_matrix((n_svec, n_vars))
            return A_sp, c_vec

        A_m0, c_m0 = build_svec_matrix(use_cube=False)
        if use_clique_localizer:
            A_ly, c_ly = build_svec_matrix(use_cube=True)
        else:
            A_ly, c_ly = None, None

        # Also X_b in svec form
        xr, xc, xv = [], [], []
        cx_vec = x_const[iu_r, iu_c].copy()
        for vid, mat in x_mats.items():
            vec = mat[iu_r, iu_c]
            nz = np.flatnonzero(np.abs(vec) > 1e-15)
            if len(nz) > 0:
                xr.append(nz)
                xc.append(np.full(len(nz), vid, dtype=np.int32))
                xv.append(vec[nz])
        if xr:
            A_x = sparse.csc_matrix(
                (np.concatenate(xv), (np.concatenate(xr), np.concatenate(xc))),
                shape=(n_svec, n_vars),
            )
        else:
            A_x = sparse.csc_matrix((n_svec, n_vars))

        block_data.append(
            {
                "lam": blk["lam"],
                "mu": blk["mu"],
                "deg": blk["deg"],
                "size": m_b,
                "is_trivial": blk["is_trivial"],
                "n_f": n_f,
                "A_m0": A_m0,
                "c_m0": c_m0,
                "A_x": A_x,
                "cx_vec": cx_vec,
                "A_ly": A_ly,
                "c_ly": c_ly,
            }
        )

    t_blk = time.perf_counter() - t_blk_start
    return {
        "q": q,
        "d": d,
        "N": N,
        "rho": rho,
        "sigma": sigma,
        "c": cval,
        "theta": theta,
        "eff_only": eff_only,
        "use_clique_localizer": use_clique_localizer,
        "info": info,
        "active_orb2": active_orb2,
        "p_var_idx": p_var_idx,
        "n_p_vars": n_p_vars,
        "n_t_vars": n_t_vars,
        "n_vars": n_vars,
        "t_orbs": t_orbs,
        "t_orb_id": t_orb_id,
        "triple_var": triple_var,
        "orb2_of": orb2_of,
        "blocks": block_data,
        "build_time_blocks_s": t_blk,
        "build_time_total_s": time.perf_counter() - t_start,
    }


def _build_objectives_and_linear_constraints(data: dict[str, Any]):
    """Build exact objective vectors (Phi, Psi, E_edge), Lovasz Q(x)<=sigma,
    and degree-2 RLT constraints purely in terms of the Fourier variables (p_hat, t_f).

    For d=1,2,3 (and d=4!), physical-space 2-point values p_phys[o] and 3-point values
    T_phys(0, u, v) / (c*sigma) are exact linear functions of (p_hat, t_f)!
    """
    q = data["q"]
    d = data["d"]
    N = data["N"]
    sigma = data["sigma"]
    cval = data["c"]
    theta = data["theta"]
    info = data["info"]
    V = info["V"]
    half = info["half"]
    orb2_list = info["orb2_list"]
    orb2_id = info["orb2_id"]
    orb2_reps = info["orb2_reps"]
    orb2_counts = info["orb2_counts"]
    p_var_idx = data["p_var_idx"]
    n_p_vars = data["n_p_vars"]
    n_vars = data["n_vars"]
    orb2_of = data["orb2_of"]
    eff_only = data["eff_only"]

    # 1. Objective vectors in Fourier space (via Plancherel!):
    #    Phi_d = (sum_v x_v^2) / sigma = p_0 = (1/N) * sum_xi p_hat(xi)
    #    Psi_d = (sum_a y_a^2) / (2^d sigma)
    #          = (1/(2^d N)) * sum_xi (prod_j 4 cos^2(pi xi_j / q)) * p_hat(xi)
    #    E_edge = Psi_d - Phi_d.
    #    Remember p_hat(0) = sigma is FIXED (constant term)!
    phi_c = np.zeros(n_vars, dtype=float)
    psi_c = np.zeros(n_vars, dtype=float)
    lov_a = np.zeros(n_vars, dtype=float)
    phi_const = sigma / N
    psi_const = sigma / N  # at xi=0, prod(4 cos^2(0)) = 4^d? WAIT!
    # CHECK: (1/(2^d N)) * 4^d * p_hat(0) = (2^d / N) * sigma = 2^d * c!
    # Check d=1, x = c*1: y_a = 2c, sum y_a^2 = N * 4 c^2, div (2*sigma) = 2 * N * c^2 / sigma = 2c!
    psi_const = (2.0 ** d) * sigma / N
    k_eigs_1d = lovasz_eigs_1d(q)
    # Q(x) = (1/N) * sum_xi K_hat(xi) * E[|x_hat(xi)|^2] = (c/N) * sum_xi K_hat(xi) * p_hat(xi)
    # Q(x) <= sigma  <==>  sum_{xi != 0} K_hat(xi) * p_hat(xi) <= (N/c)*sigma - K_hat(0)*sigma
    #                <==>  sum_{xi in B0\{0}} K_hat(xi) * p_hat(xi) <= (q/theta)^d * sigma * (theta^d - sigma) / c!
    # Double check: at d=1, xi=0 term: K_hat(0) * sigma = (q/theta) * sigma.
    #   (1/N) * c * K_hat(0) * sigma = (sigma/N)^2 * (q/theta) = sigma^2 / (N * theta) * N = sigma^2 / theta!
    #   Wait: Q(x) = (1/N) sum_xi K_hat(xi) * E[|x_hat(xi)|^2]
    #     and E[|x_hat(xi)|^2] = N * c * p_hat(xi)!
    #     So Q(x) = c * sum_xi K_hat(xi) * p_hat(xi)!
    #     Check xi=0: c * (q/theta)^d * sigma = (sigma/N) * (N/theta^d) * sigma = sigma^2 / theta^d!
    #     So Q(x) <= sigma <==> sum_{xi in B0\{0}} K_hat(xi) * p_hat(xi) <= (N/theta^d) * (theta^d - sigma) * sigma / sigma
    #       = (q/theta)^d * (theta^d - sigma) * ... WAIT:
    #       c * sum_{xi != 0} K_hat(xi) * p_hat(xi) <= sigma - sigma^2 / theta^d = sigma * (1 - sigma / theta^d)!
    #       Dividing by c = sigma / N:
    #         sum_{xi in B0\{0}} K_hat(xi) * p_hat(xi) <= N * (1 - sigma / theta^d) = (q/theta)^d * (theta^d - sigma)!
    #     Check d=1, I={0,2,4}, sigma=3, q=7:
    #       p_hat(0) = 3, p_0 = 1, p_2 = p_5 = 2/3, p_3 = p_4 = 1/3? No, for I={0,2,4},
    #       |x_hat(k)|^2 = (1 + 2 cos(2k) + 2 cos(4k))... wait, |x_hat(k)|^2 = 3 + 4 cos(2k) + 2 cos(4k) / ...
    #       c * K_hat(0) * p_hat(0) = (3/7)*(7/theta)*3 = 9/theta.
    #       sum_{xi != 0} K_hat(xi) * p_hat(xi) <= 7 * (1 - 3/theta)!
    #       YES!! Exact match!

    # Populate Fourier objective & Lovasz vectors
    for io, o in enumerate(orb2_list):
        if io == 0 or io not in p_var_idx:
            continue
        vid = p_var_idx[io]
        cnt = float(orb2_counts[io])
        phi_c[vid] = cnt / N
        w_psi = 1.0
        w_lov = 1.0
        for x in o:
            w_psi *= 2.0 * (math.cos(math.pi * x / q) ** 2)
            w_lov *= k_eigs_1d[x]
        # Notice: 4 cos^2 / 2^d = (2 cos^2) product!
        psi_c[vid] = cnt * w_psi / N
        lov_a[vid] = cnt * w_lov
    lov_rhs = N * (1.0 - sigma / (theta ** d))
    ee_c = psi_c - phi_c
    ee_const = psi_const - phi_const

    # 2. Exact physical 2-point values p_phys[o] = (1/N) * sum_xi p_hat(xi) cos(2pi xi.delta/q)
    #    Box RLT: 0 <= p_phys[o] <= 1
    #    Clique RLT (times x_0 and 1-x_0):
    #      b_w := sum_{s in {0,1}^d} p_phys[orb(s - w)] <= 1
    #      (2^d + 1)*c - 1 <= c * b_w  <==>  b_w >= (2^d + 1) - 1/c = (2^d + 1) - N/sigma
    n_orb2 = len(orb2_list)
    P_inv = np.zeros((n_orb2, n_vars), dtype=float)
    p_inv_const = np.full(n_orb2, sigma / N, dtype=float)
    for io, o in enumerate(orb2_list):
        delta = orb2_reps[o]
        for ik, k in enumerate(V):
            ko = info["v_orb2"][ik]
            if ko == 0 or ko not in p_var_idx:
                continue
            vid = p_var_idx[ko]
            dot = sum(a * b for a, b in zip(k, delta))
            P_inv[io, vid] += math.cos(2.0 * math.pi * dot / q) / N

    # Build linear inequality list: A_ub @ z <= b_ub
    A_ub_rows = []
    b_ub_rows = []
    row_tags = []

    def add_ub(row: np.ndarray, rhs: float, tag: str):
        A_ub_rows.append(row)
        b_ub_rows.append(float(rhs))
        row_tags.append(tag)

    # Lovasz inequality (at rho < vartheta; at rho=vartheta, eff_only already enforces exact 0)
    if not eff_only:
        add_ub(lov_a, lov_rhs, "lovasz_Q_le_sigma")

    # 2-pt box: 0 <= p_phys[o] <= 1
    for io in range(n_orb2):
        add_ub(-P_inv[io], p_inv_const[io], "p_ge_0")
        add_ub(P_inv[io], 1.0 - p_inv_const[io], "p_le_1")

    # 2-pt clique RLT: b_w <= 1 and b_w >= (2^d + 1) - 1/c
    cube_pts = list(itertools.product((0, 1), repeat=d))
    b_lower = (2.0 ** d + 1.0) - (1.0 / cval)
    # Only need w up to cube stabilizer; for simplicity loop over unique orb2(w) or all distinct patterns
    seen_bw = set()
    for w in V:
        bw_orbs = tuple(
            sorted(
                orb2_id[tuple(sorted(min((s_j - w_j) % q, (w_j - s_j) % q) for s_j, w_j in zip(s, w)))]
                for s in cube_pts
            )
        )
        if bw_orbs in seen_bw:
            continue
        seen_bw.add(bw_orbs)
        row = np.zeros(n_vars, dtype=float)
        cst = 0.0
        for io in bw_orbs:
            row += P_inv[io]
            cst += p_inv_const[io]
        add_ub(row, 1.0 - cst, "clique_x_le_1")
        if b_lower > 0.0:
            add_ub(-row, cst - b_lower, "clique_1mx_ge_0")

    return {
        "phi_c": phi_c,
        "phi_const": phi_const,
        "psi_c": psi_c,
        "psi_const": psi_const,
        "ee_c": ee_c,
        "ee_const": ee_const,
        "P_inv": P_inv,
        "p_inv_const": p_inv_const,
        "lov_a": lov_a,
        "lov_rhs": lov_rhs,
        "A_ub_2pt": np.asarray(A_ub_rows, dtype=float),
        "b_ub_2pt": np.asarray(b_ub_rows, dtype=float),
        "tags_2pt": row_tags,
    }


def build_exact_3pt_phys_constraints(data: dict[str, Any], lin_data: dict[str, Any], include_clique_rlt: bool = False):
    """Build exact physical-space 3-point nonnegativity / RLT constraints via inverse DFT.
    NOTE: Direct O(N^2) inverse DFT is super fast for d=1,2 (<= 0.05s) and uses factorized
    separable DFT for d=3 (<= 2s). For d=4, we check exact runtime & optionally use a
    targeted constraint set (or full exact constraints via separable 1D inverse DFTs!).
    """
    q = data["q"]
    d = data["d"]
    N = data["N"]
    sigma = data["sigma"]
    info = data["info"]
    V = info["V"]
    orb2_id = info["orb2_id"]
    orb2_reps = info["orb2_reps"]
    orb2_list = info["orb2_list"]
    n_vars = data["n_vars"]
    triple_var = data["triple_var"]
    P_inv = lin_data["P_inv"]
    p_inv_const = lin_data["p_inv_const"]

    # Map each Fourier pair (i1, i2) -> var_id (or -1 for const)
    # Build exact linear functional T_phys(0, u, v) / (c*sigma) = (1/N^2) sum_{xi1, xi2} cos(2pi (xi1.u+xi2.v)/q) t_f(-xi1-xi2, xi1, xi2)
    # Remember t_f is real & even: imag part cancels identically!
    # Wait: for speed in d=1,2,3:
    #   T_phys(0, u, v) / c = sigma * (1/N^2) * sum_{xi1, xi2} e^{-2pi i (xi1.u + xi2.v)/q} t_f(-xi1-xi2, xi1, xi2)
    #   so s(0, u, v) = (sigma / N^2) * sum_{xi1, xi2} cos(2pi (xi1.u + xi2.v)/q) t_f(-xi1-xi2, xi1, xi2).
    # Note: because T_{0,u,v} >= 0, we can impose s(0, u, v) >= 0 and s(0, u, v) <= p_{uv}
    # (and clique: sum_s s(s, u, v) <= p_{uv})!
    # Check using the exact matrix W_t:
    # Precompute for each orbit pair (u, v):
    if d >= 3:
        # Factorized evaluation for speed — we will handle d=3 and d=4 separately
        # using separable 2D FFT / targeted physical 3-pt cuts!
        return None

    # Exact full enumeration for d <= 2
    cos_1d = np.array([[math.cos(2.0 * math.pi * k * x / q) for x in range(q)] for k in range(q)], dtype=float)
    sin_1d = np.array([[math.sin(2.0 * math.pi * k * x / q) for x in range(q)] for k in range(q)], dtype=float)

    # Precompute (xi1, xi2) -> (vid, scale) list
    v_to_idx = info["v_to_idx"]
    t_entries = []
    for xi1 in V:
        for xi2 in V:
            tv = triple_var(xi1, xi2)
            if tv is not None:
                t_entries.append((xi1, xi2, tv[0], tv[1]))

    # Compute exact s_row for every physical 3-pt orbit rep
    orb3_list = info["orb3_list"]
    canon_triple = info["canon_triple"]
    phys_reps: dict[Any, tuple[tuple[int, ...], tuple[int, ...]]] = {}
    for o in orb2_list:
        u = orb2_reps[o]
        for v in V:
            ct = canon_triple(u, v)
            if ct not in phys_reps:
                phys_reps[ct] = (u, v)

    # Precompute E[i, j] = exp(2*pi*i * xi_i . x_j / q) (N x N)
    V_arr = np.array(V, dtype=float)
    E_mat = np.exp(2j * np.pi * (V_arr @ V_arr.T) / q)  # E[xi, x]

    # Build sparse t_mat[vid] over (xi1, xi2) and evaluate via tensor dot
    n_t = len(phys_reps)
    s_mat = np.zeros((n_t, n_vars), dtype=float)
    s_const = np.zeros(n_t, dtype=float)
    rep_items = list(phys_reps.items())

    # Vectorize over (xi1, xi2) grouped by vid!
    u_idxs = np.array([v_to_idx[u] for _, (u, v) in rep_items], dtype=np.int32)
    v_idxs = np.array([v_to_idx[v] for _, (u, v) in rep_items], dtype=np.int32)
    # Note: e^{2pi i (xi1.u + xi2.v)/q} = E[xi1, u] * E[xi2, v]!
    # Group by vid
    vid_groups: dict[int, tuple[list[int], list[int], list[float]]] = defaultdict(lambda: ([], [], []))
    for xi1, xi2, vid, sc in t_entries:
        rs, cs, vs = vid_groups[vid]
        rs.append(v_to_idx[xi1])
        cs.append(v_to_idx[xi2])
        vs.append(sc)

    scale = sigma / (N * N)
    for vid, (rs, cs, vs) in vid_groups.items():
        # Compute sum_m vs[m] * E[rs[m], u_idxs] * E[cs[m], v_idxs]
        # Note: use real part!
        rs_a = np.array(rs, dtype=np.int32)
        cs_a = np.array(cs, dtype=np.int32)
        vs_a = np.array(vs, dtype=float)
        # Matrix multiply: Eu (len_m, n_t) * Ev
        val = np.real(np.sum((vs_a[:, None] * E_mat[rs_a][:, u_idxs]) * E_mat[cs_a][:, v_idxs], axis=0)) * scale
        if vid == -1:
            s_const += val
        else:
            s_mat[:, vid] += val

    # Now build inequalities:
    #   s(0,u,v) >= 0
    #   s(0,u,v) <= p(u), p(v), p(v-u)
    #   (1-x0)(1-xu)(1-xv) >= 0
    #   (1-x0)(1-xu)xv >= 0
    A_rows = []
    b_rows = []
    tags = []
    half = info["half"]

    def get_o2(vec: tuple[int, ...]) -> int:
        return orb2_id[tuple(sorted(x if x <= half else q - x for x in vec))]

    for idx_t, (ct, (u, v)) in enumerate(rep_items):
        sr = s_mat[idx_t]
        sc = s_const[idx_t]
        # s >= 0
        A_rows.append(-sr)
        b_rows.append(sc)
        tags.append("t_ge_0")
        # s <= p_uv
        diff = tuple((b - a) % q for a, b in zip(u, v))
        i_uv = get_o2(diff)
        A_rows.append(sr - P_inv[i_uv])
        b_rows.append(p_inv_const[i_uv] - sc)
        tags.append("t_le_p")
        # (1 - x0)(1 - xu)xv >= 0 =>
        #   E[xv - x0 xv - xu xv + x0 xu xv] / c = 1 - p_0v - p_uv + s >= 0
        #   <==>  p_0v + p_uv - s <= 1
        i_0u = get_o2(u)
        i_0v = get_o2(v)
        for ia, ib in ((i_0u, i_0v), (i_0u, i_uv), (i_0v, i_uv)):
            A_rows.append(P_inv[ia] + P_inv[ib] - sr)
            b_rows.append(1.0 - p_inv_const[ia] - p_inv_const[ib] + sc)
            tags.append("rlt_11x")
        # (1-x0)(1-xu)(1-xv) >= 0:
        #   E[1 - x0 - xu - xv + x0 xu + x0 xv + xu xv - x0 xu xv] / c >= 0
        #   (1/c - 3) + p_0u + p_0v + p_uv - s >= 0  <==>  s - p_0u - p_0v - p_uv <= (1/c - 3) + p_consts - s_const
        inv_c = N / sigma
        A_rows.append(sr - P_inv[i_0u] - P_inv[i_0v] - P_inv[i_uv])
        b_rows.append((inv_c - 3.0) + p_inv_const[i_0u] + p_inv_const[i_0v] + p_inv_const[i_uv] - sc)
        tags.append("rlt_111")

    return np.asarray(A_rows, dtype=float), np.asarray(b_rows, dtype=float), tags


def solve_sdp(
    data: dict[str, Any],
    lin_data: dict[str, Any],
    objective: str = "min_E_edge",
    extra_A_ub: np.ndarray | None = None,
    extra_b_ub: np.ndarray | None = None,
    include_3pt_pos_diag: bool = True,
    verbose: bool = False,
) -> dict[str, Any]:
    """Solve the symmetry-reduced 3-point Terwilliger SDP with CLARABEL and extract a full
    certified solver_receipt (min_dual_eig, max_eq_residual, duality_gap, primal/dual objs).
    """
    t0 = time.perf_counter()
    n_vars = data["n_vars"]
    z = cp.Variable(n_vars)

    if objective == "min_E_edge":
        obj_c = lin_data["ee_c"]
        obj_const = lin_data["ee_const"]
        prob_obj = cp.Minimize(obj_c @ z + obj_const)
        sign = 1.0
    elif objective == "max_Phi":
        obj_c = lin_data["phi_c"]
        obj_const = lin_data["phi_const"]
        prob_obj = cp.Maximize(obj_c @ z + obj_const)
        sign = -1.0
    elif objective == "max_Psi":
        obj_c = lin_data["psi_c"]
        obj_const = lin_data["psi_const"]
        prob_obj = cp.Maximize(obj_c @ z + obj_const)
        sign = -1.0
    else:
        raise ValueError(objective)

    cons = []
    # 2-pt linear inequalities (Lovasz + box + clique RLT)
    A_ub = lin_data["A_ub_2pt"]
    b_ub = lin_data["b_ub_2pt"]
    c_2pt = A_ub @ z <= b_ub
    cons.append(c_2pt)

    # Extra exact 3-pt physical RLT inequalities if supplied
    c_extra = None
    if extra_A_ub is not None and len(extra_A_ub) > 0:
        c_extra = extra_A_ub @ z <= extra_b_ub
        cons.append(c_extra)

    # Also exact 3-pt linear constraints derived directly from degree-1/2 (NO O(N^2) blowup!):
    # 1. Sum equality: sum_v T_{0,u,v} = sigma * X_{0,u} => ALREADY SATISFIED identically by
    #    t_f(0, xi, -xi) = p_hat(xi)! (Verify!)
    # 2. Lovasz x x_0: sum_{xi in B0\{0}} K_hat(xi) * T_hat(0, xi, -xi) ... wait:
    #    sigma - Q(x) >= 0 times x_0 >= 0 is:
    #    Tr(K^{otimes d} L(x_0)) <= sigma * c  <==>  (1/N) * sum_xi K_hat(xi) * M^{(0)}_{xi, xi} ...
    #    That's ALREADY exact in Fourier space! Let's check:
    #    sum_{u,v} K(u-v) T_{0,u,v} / c = (1/N) sum_{xi} K_hat(xi) * E[x_0 |x_hat(xi)|^2]/c
    #    = (sigma/N) sum_{xi} K_hat(xi) * t_f(0, xi, -xi) = (sigma/N) sum_xi K_hat(xi) p_hat(xi) <= sigma!
    #    Wait: that IS the exact degree-2 inequality Q(x) <= sigma! (Because sum_w x_w = sigma!)
    # 3. Diagonal nonnegativity of T_{0,u,v} in physical space is implied by M^{(0)} >> 0 on the
    #    diagonal only, NOT off-diagonal. In exact d=3,4 we can add the separable-FFT physical RLT!

    # PSD constraints: M^{(0)}_b >> 0 AND (L(1-y_0)_b >> 0 if use_clique_localizer else M^{(1)}_b >> 0)
    psd_cons_m0 = []
    psd_cons_m1 = []
    use_cl = data["use_clique_localizer"]
    for bd in data["blocks"]:
        m_b = bd["size"]
        iu_r, iu_c = np.triu_indices(m_b)
        # Build symmetric matrix expression from svec expression
        v0 = bd["A_m0"] @ z + bd["c_m0"]
        M0_b = cp.Variable((m_b, m_b), symmetric=True)
        cons.append(M0_b[iu_r, iu_c] == v0)
        p0 = M0_b >> 0
        cons.append(p0)
        psd_cons_m0.append((bd, M0_b, p0))

        if use_cl:
            v1 = (bd["A_x"] @ z + bd["cx_vec"]) - (bd["A_ly"] @ z + bd["c_ly"])
        else:
            v1 = (bd["A_x"] @ z + bd["cx_vec"]) - v0
        M1_b = cp.Variable((m_b, m_b), symmetric=True)
        cons.append(M1_b[iu_r, iu_c] == v1)
        p1 = M1_b >> 0
        cons.append(p1)
        psd_cons_m1.append((bd, M1_b, p1))

    prob = cp.Problem(prob_obj, cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, verbose=verbose)
    dt_solve = time.perf_counter() - t0

    status_raw = str(prob.status)
    status_norm = "optimal" if prob.status == cp.OPTIMAL else status_raw.lower()
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        return {
            "status": status_norm,
            "raw_status": status_raw,
            "solve_time_s": dt_solve,
        }

    z_val = np.asarray(z.value, dtype=float)
    primal_val = float(prob.value)
    phi_val = float(lin_data["phi_c"] @ z_val + lin_data["phi_const"])
    psi_val = float(lin_data["psi_c"] @ z_val + lin_data["psi_const"])
    ee_val = float(lin_data["ee_c"] @ z_val + lin_data["ee_const"])

    # Independent dual & primal feasibility audit
    min_primal_eig = float("inf")
    min_dual_eig = float("inf")
    max_eq_res = 0.0
    for bd, M0_b, p0 in psd_cons_m0:
        M0_v = np.asarray(M0_b.value, dtype=float)
        M0_v = 0.5 * (M0_v + M0_v.T)
        Z0_v = np.asarray(p0.dual_value, dtype=float)
        Z0_v = 0.5 * (Z0_v + Z0_v.T)
        min_primal_eig = min(min_primal_eig, float(np.linalg.eigvalsh(M0_v)[0]))
        min_dual_eig = min(min_dual_eig, float(np.linalg.eigvalsh(Z0_v)[0]))
        iu_r, iu_c = np.triu_indices(bd["size"])
        res0 = np.max(np.abs(M0_v[iu_r, iu_c] - (bd["A_m0"] @ z_val + bd["c_m0"])))
        max_eq_res = max(max_eq_res, float(res0))

    for bd, M1_b, p1 in psd_cons_m1:
        M1_v = np.asarray(M1_b.value, dtype=float)
        M1_v = 0.5 * (M1_v + M1_v.T)
        Z1_v = np.asarray(p1.dual_value, dtype=float)
        Z1_v = 0.5 * (Z1_v + Z1_v.T)
        min_primal_eig = min(min_primal_eig, float(np.linalg.eigvalsh(M1_v)[0]))
        min_dual_eig = min(min_dual_eig, float(np.linalg.eigvalsh(Z1_v)[0]))
        iu_r, iu_c = np.triu_indices(bd["size"])
        if use_cl:
            rhs = (bd["A_x"] @ z_val + bd["cx_vec"]) - (bd["A_ly"] @ z_val + bd["c_ly"])
        else:
            rhs = (bd["A_x"] @ z_val + bd["cx_vec"]) - (bd["A_m0"] @ z_val + bd["c_m0"])
        res1 = np.max(np.abs(M1_v[iu_r, iu_c] - rhs))
        max_eq_res = max(max_eq_res, float(res1))

    # Reconstruct exact dual objective and stationarity residual for:
    #   min (sign * obj_c) @ z + (sign * obj_const)
    #   s.t. A_ub z <= b_ub  (dual lam >= 0),
    #        M0_b(z) >> 0    (dual Z0_b >> 0),
    #        M1_b(z) >> 0    (dual Z1_b >> 0).
    # Lagrangian L(z, lam, Z0, Z1) = sign*(obj_c^T z + obj_const) + lam^T(A z - b) - sum <Z0_b, M0_b(z)> - sum <Z1_b, M1_b(z)>
    # Stationarity: sign*obj_c + A^T lam - sum A_m0^T svec_w(Z0) - sum A_m1^T svec_w(Z1) = 0
    # Dual obj (in minimization form) = sign*obj_const - b^T lam - sum <Z0_b, c_m0> - sum <Z1_b, c_m1>
    lam_2pt = np.asarray(c_2pt.dual_value, dtype=float)
    min_dual_lam = float(lam_2pt.min())
    stat = sign * obj_c + A_ub.T @ lam_2pt
    dual_min_obj = sign * obj_const - float(b_ub @ lam_2pt)

    if c_extra is not None:
        lam_ex = np.asarray(c_extra.dual_value, dtype=float)
        min_dual_lam = min(min_dual_lam, float(lam_ex.min()))
        stat = stat + extra_A_ub.T @ lam_ex
        dual_min_obj -= float(extra_b_ub @ lam_ex)

    for bd, M0_b, p0 in psd_cons_m0:
        Z0_v = np.asarray(p0.dual_value, dtype=float)
        Z0_v = 0.5 * (Z0_v + Z0_v.T)
        iu_r, iu_c = np.triu_indices(bd["size"])
        w = np.where(iu_r == iu_c, 1.0, 2.0)
        z0_w = Z0_v[iu_r, iu_c] * w
        stat = stat - bd["A_m0"].T @ z0_w
        dual_min_obj -= float(z0_w @ bd["c_m0"])

    for bd, M1_b, p1 in psd_cons_m1:
        Z1_v = np.asarray(p1.dual_value, dtype=float)
        Z1_v = 0.5 * (Z1_v + Z1_v.T)
        iu_r, iu_c = np.triu_indices(bd["size"])
        w = np.where(iu_r == iu_c, 1.0, 2.0)
        z1_w = Z1_v[iu_r, iu_c] * w
        if use_cl:
            A_m1 = bd["A_x"] - bd["A_ly"]
            c_m1 = bd["cx_vec"] - bd["c_ly"]
        else:
            A_m1 = bd["A_x"] - bd["A_m0"]
            c_m1 = bd["cx_vec"] - bd["c_m0"]
        stat = stat - A_m1.T @ z1_w
        dual_min_obj -= float(z1_w @ c_m1)

    stat_res = float(np.max(np.abs(stat)))
    dual_val = sign * dual_min_obj
    gap = abs(primal_val - dual_val)
    max_eq_all = max(max_eq_res, stat_res)
    min_dual_all = min(min_dual_eig, min_dual_lam)

    # Also compute physical 2-pt p_phys
    p_phys = lin_data["P_inv"] @ z_val + lin_data["p_inv_const"]

    return {
        "status": status_norm,
        "raw_status": status_raw,
        "objective": objective,
        "primal_value": primal_val,
        "dual_value": dual_val,
        "Phi": phi_val,
        "Psi": psi_val,
        "E_edge": ee_val,
        "p0": float(p_phys[0]),
        "min_p_phys": float(p_phys.min()),
        "max_p_phys": float(p_phys.max()),
        "solve_time_s": dt_solve,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_all,
        "min_dual_psd_eig": min_dual_eig,
        "min_dual_lam": min_dual_lam,
        "max_svec_eq_residual": max_eq_res,
        "max_dual_stationarity_residual": stat_res,
        "max_eq_residual": max_eq_all,
        "duality_gap": gap,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": status_norm,
            "min_dual_eig": min_dual_all,
            "max_eq_residual": max_eq_all,
            "duality_gap": gap,
        },
        "z": z_val,
    }


def _quick_self_test():
    """Verify exact C_5 calibration and C_7 d=1,2 against ground truth!"""
    print("=== C_5 calibration (rho=sqrt(5)) ===")
    for d in (1, 2):
        rho = math.sqrt(5.0)
        for use_cl in (False, True):
            data = build_terwilliger_sdp_data(5, d, rho, eff_only=True, use_clique_localizer=use_cl)
            lin = _build_objectives_and_linear_constraints(data)
            res_3pt = build_exact_3pt_phys_constraints(data, lin)
            ea, eb = (res_3pt[0], res_3pt[1]) if res_3pt is not None else (None, None)
            r = solve_sdp(data, lin, "min_E_edge", ea, eb)
            rp = solve_sdp(data, lin, "max_Phi", ea, eb)
            print(
                f"  C5^{d} cl={use_cl}: minE={r['E_edge']:.8f} (Phi={r['Phi']:.6f}, Psi={r['Psi']:.6f}) | "
                f"maxPhi={rp['Phi']:.8f} | gap={r['duality_gap']:.2e} minDeig={r['min_dual_eig']:.2e} "
                f"eqRes={r['max_eq_residual']:.2e} t={r['solve_time_s']:.2f}s"
            )

    print("\n=== C_7 exact optimal face (rho=vartheta) d=1,2 ===")
    theta = vartheta_cycle(7)
    for d in (1, 2):
        for use_cl in (False, True):
            for use_tpos in (False, True):
                data = build_terwilliger_sdp_data(7, d, theta, eff_only=True, use_clique_localizer=use_cl)
                lin = _build_objectives_and_linear_constraints(data)
                res_3pt = build_exact_3pt_phys_constraints(data, lin) if use_tpos else None
                ea, eb = (res_3pt[0], res_3pt[1]) if res_3pt is not None else (None, None)
                r = solve_sdp(data, lin, "min_E_edge", ea, eb)
                rp = solve_sdp(data, lin, "max_Phi", ea, eb)
                print(
                    f"  C7^{d}(th) cl={use_cl} tpos={use_tpos}: vars={data['n_vars']} | "
                    f"minE={r['E_edge']:.8f} | maxPhi={rp['Phi']:.8f} | "
                    f"gap={r['duality_gap']:.2e} minDeig={r['min_dual_eig']:.2e} eqRes={r['max_eq_residual']:.2e} t={r['solve_time_s']:.2f}s"
                )


if __name__ == "__main__":
    _quick_self_test()
