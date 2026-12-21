#!/usr/bin/env python3
"""Exact B_d Schur-Weyl 3-point Terwilliger SDP + Bohr-bias coupling solver.

Supports C_q^{boxtimes d} (q in {5, 7}, d in {1, 2, 3, 4}) with:
  - Exact H_0 = (+-1)^d rtimes S_d block-diagonalization via Young symmetrizers
    on V_+^{otimes (d-k)} otimes V_-^{otimes k} restricted to {0} union Nbar(0).
  - Exact S_3 x H_0 triple-orbit variable reduction.
  - Nonnegativity, RLT-2 bounds, optional exact cardinality constraint Z @ 1 = M z.
  - Exact un-averaged 2-point autocorrelation z (even on Z_q^d) coupled via
    avg_{H_0}(z) = z_bar, full 2-point PSD zhat >= 0, and r-mode Bohr-bias
    constraints zhat(chi_k) >= gamma^2 * M (or flat-spectrum upper bound <= gamma^2 * M).
  - Full CLARABEL dual-eigenvalue / equality-residual / duality-gap receipts.
"""
from __future__ import annotations

import itertools
import math
import time
from collections import defaultdict
from dataclasses import dataclass

import cvxpy as cp
import numpy as np
import scipy.sparse as sp


def _partitions(n: int):
    if n == 0:
        yield ()
        return

    def rec(rem: int, mx: int, cur: list[int]):
        if rem == 0:
            yield tuple(cur)
            return
        for k in range(min(rem, mx), 0, -1):
            yield from rec(rem - k, k, cur + [k])

    yield from rec(n, n, [])


def _perm_sign(p: tuple[int, ...]) -> int:
    inv = 0
    n = len(p)
    for i in range(n):
        for j in range(i + 1, n):
            if p[i] > p[j]:
                inv += 1
    return 1 if inv % 2 == 0 else -1


def _schur_dim(lam: tuple[int, ...], m: int) -> int:
    if len(lam) > m:
        return 0
    if not lam:
        return 1
    num = 1
    den = 1
    for i, row in enumerate(lam):
        for j in range(row):
            num *= m + j - i
            conj = sum(1 for r in lam if r > j)
            den *= (row - j) + (conj - i) - 1
    return num // den


def _sym_dim(lam: tuple[int, ...]) -> int:
    n = sum(lam)
    if n == 0:
        return 1
    den = 1
    for i, row in enumerate(lam):
        for j in range(row):
            conj = sum(1 for r in lam if r > j)
            den *= (row - j) + (conj - i) - 1
    return math.factorial(n) // den


def _sparse_orth_basis(M: np.ndarray, target: int) -> np.ndarray:
    """Modified Gram-Schmidt with double reorthogonalization, ordered by column nnz."""
    order = np.argsort(np.sum(np.abs(M) > 1e-12, axis=0), kind="stable")
    Q_cols: list[np.ndarray] = []
    for idx in order:
        v = M[:, idx].copy()
        n0 = float(np.linalg.norm(v))
        if n0 < 1e-12:
            continue
        for _ in range(2):
            for qv in Q_cols:
                v -= float(np.dot(qv, v)) * qv
        nv = float(np.linalg.norm(v))
        if nv > 1e-9 * n0:
            v[np.abs(v) < 1e-14] = 0.0
            v /= float(np.linalg.norm(v))
            Q_cols.append(v)
            if len(Q_cols) == target:
                break
    if len(Q_cols) != target:
        # Fallback to SVD if degenerate ordering occurs
        u, sv, _ = np.linalg.svd(M, full_matrices=False)
        keep = sv > 1e-10 * (sv[0] if len(sv) else 1.0)
        return u[:, keep]
    return np.column_stack(Q_cols)


def _young_symmetrizer_basis(lam: tuple[int, ...], m: int) -> np.ndarray:
    """Return orthonormal columns Q of shape (m^n, s_lam(m)) spanning im(c_lam)."""
    n = sum(lam)
    if n == 0:
        return np.ones((1, 1), dtype=np.float64)
    if len(lam) > m:
        return np.zeros((m**n, 0), dtype=np.float64)

    # Row-filled tableau
    rows: list[list[int]] = []
    pos = 0
    for rlen in lam:
        rows.append(list(range(pos, pos + rlen)))
        pos += rlen
    cols: list[list[int]] = []
    for j in range(lam[0]):
        col = [r[j] for r in rows if j < len(r)]
        cols.append(col)

    # Row group R_lam and Column group C_lam
    def group_from_blocks(blocks: list[list[int]]) -> list[tuple[tuple[int, ...], int]]:
        block_perms = [list(itertools.permutations(b)) for b in blocks]
        res = []
        for combo in itertools.product(*block_perms):
            p = list(range(n))
            for b, bp in zip(blocks, combo):
                for src, dst in zip(b, bp):
                    p[src] = dst
            pt = tuple(p)
            res.append((pt, _perm_sign(pt)))
        return res

    r_grp = [p for p, _ in group_from_blocks(rows)]
    c_grp = group_from_blocks(cols)

    # Accumulate c_lam = sum_{q in C, p in R} sgn(q) * (q o p)
    # Note: action on tensor basis (i_0, ..., i_{n-1}) sends coord a -> p^{-1}(a)
    coeff: dict[tuple[int, ...], int] = defaultdict(int)
    for q, sgn in c_grp:
        for p in r_grp:
            comp = tuple(q[p[i]] for i in range(n))
            coeff[comp] += sgn
    coeff_items = [(p, c) for p, c in coeff.items() if c != 0]

    dim = m**n
    target = _schur_dim(lam, m)
    # Apply to canonical tensors in SSYT-ish order to quickly reach full rank
    states = list(itertools.product(range(m), repeat=n))
    # Index lookup
    powers = [m ** (n - 1 - i) for i in range(n)]

    def s_to_idx(s: tuple[int, ...]) -> int:
        val = 0
        for a, pw in zip(s, powers):
            val += a * pw
        return val

    # Order states: prefer states strictly increasing in cols and non-decreasing in rows
    # Just apply to all states until rank == target? Since m^n <= 256, build full image!
    cols_vecs = []
    # To keep fast for m^n = 256, compute on distinct row-sorted/col-distinct candidates first
    for s in states:
        ok = True
        for r in rows:
            for a in range(len(r) - 1):
                if s[r[a]] > s[r[a + 1]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            for col in cols:
                for a in range(len(col) - 1):
                    if s[col[a]] >= s[col[a + 1]]:
                        ok = False
                        break
                if not ok:
                    break
        if not ok:
            continue
        vec = np.zeros(dim, dtype=np.float64)
        for p, c in coeff_items:
            ns = tuple(s[p[i]] for i in range(n))
            vec[s_to_idx(ns)] += c
        if np.linalg.norm(vec) > 1e-12:
            cols_vecs.append(vec)
    M = np.column_stack(cols_vecs)
    Q = _sparse_orth_basis(M, target)
    assert Q.shape[1] == target, f"lam={lam} m={m}: got {Q.shape[1]} != {target}"
    return Q


def _coord_basis_1d(q: int) -> tuple[np.ndarray, np.ndarray]:
    """Return U_plus (q, h+1) and U_minus (q, h) orthonormal basis of C^q under x -> -x."""
    h = (q - 1) // 2
    U_plus = np.zeros((q, h + 1), dtype=np.float64)
    U_minus = np.zeros((q, h), dtype=np.float64)
    U_plus[0, 0] = 1.0
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for r in range(1, h + 1):
        U_plus[r, r] = inv_sqrt2
        U_plus[q - r, r] = inv_sqrt2
        U_minus[r, r - 1] = inv_sqrt2
        U_minus[q - r, r - 1] = -inv_sqrt2
    return U_plus, U_minus


@dataclass
class TerwilligerModel:
    q: int
    d: int
    h: int
    # Vertex orbits under H_0 (including orbit 0 = vertex 0 itself)
    v_orbits: list[tuple[int, ...]]
    v_orbit_sizes: list[int]
    v_orbit_idx: dict[tuple[int, ...], int]
    # S_3 x H_0 triple orbits:
    #   0: (0,0,0) fixed to 1
    #   1..n_vorb-1: (0,0,u) = z_u for u in v_orbits[1:]
    #   n_vorb..n_vars-1: non-trivial triples (0,u,v) with u,v in Nbar(0), u!=v, u!~v
    n_vorb: int
    n_vars: int
    n_triples: int
    # For each triple orbit o >= n_vorb: canonical (u_orb, v_orb, w_orb) for RLT bounds
    triple_marginals: list[tuple[int, int, int]]
    # Cardinality sum matrix: row w (in 0..n_vorb-1) sums Z[u, v] for u-v = w_rep
    # card_mat @ t == M * z_bar (where t is full var vector including t[0]=1)
    card_mat: sp.csr_matrix
    # Blocks: list of (lam, mu, mult, fdim, sym_entry_mats)
    # Using vectorized COO mapping: for each block alpha, row/col/val arrays
    blocks: list[dict]
    # Vertex-level data for un-averaged 2-point z (even on Z_q^d)
    # Map each vertex v to its H_0 orbit (-1 if in N(0))
    verts: list[tuple[int, ...]]
    vert_to_vorb: np.ndarray
    # Character orbits under H_0 (including 0)
    chi_orbits: list[tuple[int, ...]]
    chi_orbit_sizes: list[int]
    chi_to_corb: dict[tuple[int, ...], int]
    # Orbit-averaged Fourier matrix: avg_F[corb, vorb] = avg_{chi in corb} cos(2pi chi . v / q)
    # so zhat_avg[corb] = sum_vorb avg_F[corb, vorb] * vorb_size * z_bar[vorb]
    avg_F_weighted: np.ndarray


def build_terwilliger_model(q: int, d: int, verbose: bool = False) -> TerwilligerModel:
    t0 = time.monotonic()
    h = (q - 1) // 2

    # 1. Vertex orbits under H_0 = (+-1)^d rtimes S_d
    # Orbit rep is sorted tuple of |v_j| in 0..h
    v_orbits = [(0,) * d]  # orbit 0 is vertex 0
    for tup in itertools.combinations_with_replacement(range(h + 1), d):
        if max(tup) >= 2:  # in Nbar(0)
            v_orbits.append(tup)
    n_vorb = len(v_orbits)
    v_orbit_idx = {rep: i for i, rep in enumerate(v_orbits)}

    def v_to_orb(v: tuple[int, ...]) -> int:
        mags = tuple(sorted(min(c, q - c) for c in v))
        if max(mags) == 0:
            return 0
        if max(mags) == 1:
            return -1  # in N(0)
        return v_orbit_idx[mags]

    v_orbit_sizes = []
    for rep in v_orbits:
        # Count distinct signed permutations
        # Multiset perm count * 2^(#nonzero)
        nz = sum(1 for c in rep if c > 0)
        counts: dict[int, int] = defaultdict(int)
        for c in rep:
            counts[c] += 1
        denom = 1
        for cnt in counts.values():
            denom *= math.factorial(cnt)
        v_orbit_sizes.append((math.factorial(d) // denom) * (1 << nz))

    assert sum(v_orbit_sizes) == q**d - 3**d + 1

    # 2. Coordinate-pair orbits under simultaneous sign flip (a,b) -> (-a,-b)
    cp_map = np.empty((q, q), dtype=np.int16)
    cp_list: list[tuple[int, int]] = []
    cp_idx_map: dict[tuple[int, int], int] = {}
    for a in range(q):
        for b in range(q):
            rep = min((a, b), ((-a) % q, (-b) % q))
            if rep not in cp_idx_map:
                cp_idx_map[rep] = len(cp_list)
                cp_list.append(rep)
            cp_map[a, b] = cp_idx_map[rep]
    n_cp = len(cp_list)

    # Precompute S_3 transforms on each coord-pair orbit (0, a, b):
    # All 6 permutations of (0, a, b), shifted so first entry is 0, mod sign flip!
    # The 6 S_3 elements acting on (a, b):
    #   e: (a, b)
    #   swap(1,2): (b, a)
    #   swap(0,1): (-a, b-a)
    #   swap(0,2): (-b, a-b)
    #   (0,1,2): (b-a, -a)
    #   (0,2,1): (a-b, -b)
    cp_s3 = np.empty((6, n_cp), dtype=np.int16)
    cp_ok_u = np.zeros(n_cp, dtype=np.bool_)
    cp_ok_v = np.zeros(n_cp, dtype=np.bool_)
    cp_ok_w = np.zeros(n_cp, dtype=np.bool_)
    cp_mag_u = np.zeros(n_cp, dtype=np.int8)
    cp_mag_v = np.zeros(n_cp, dtype=np.int8)
    cp_mag_w = np.zeros(n_cp, dtype=np.int8)
    for ci, (a, b) in enumerate(cp_list):
        w = (a - b) % q
        cp_mag_u[ci] = min(a, q - a)
        cp_mag_v[ci] = min(b, q - b)
        cp_mag_w[ci] = min(w, q - w)
        cp_ok_u[ci] = cp_mag_u[ci] >= 2
        cp_ok_v[ci] = cp_mag_v[ci] >= 2
        cp_ok_w[ci] = cp_mag_w[ci] >= 2
        trans = [
            (a, b),
            (b, a),
            ((-a) % q, (b - a) % q),
            ((-b) % q, (a - b) % q),
            ((b - a) % q, (-a) % q),
            ((a - b) % q, (-b) % q),
        ]
        for s_i, (ta, tb) in enumerate(trans):
            cp_s3[s_i, ci] = cp_map[ta, tb]

    # Enumerate valid H_0 pair-orbit multisets and canonicalize under S_3
    # Map sorted tuple of cp_idx (length d) -> var_idx in 0..n_vars-1
    pair_ms_to_var: dict[tuple[int, ...], int] = {}
    triple_marginals: list[tuple[int, int, int]] = []
    n_vars = n_vorb  # 0 is (0,0,0), 1..n_vorb-1 are z_u

    # Pre-insert trivial (u=0, v=0, u=v)
    def vrep_from_mags(mags: tuple[int, ...]) -> int:
        return v_orbit_idx[tuple(sorted(mags))]

    for ms in itertools.combinations_with_replacement(range(n_cp), d):
        mu = tuple(int(cp_mag_u[c]) for c in ms)
        mv = tuple(int(cp_mag_v[c]) for c in ms)
        mw = tuple(int(cp_mag_w[c]) for c in ms)
        maxu, maxv, maxw = max(mu), max(mv), max(mw)
        # Exclude edges
        if maxu == 1 or maxv == 1 or maxw == 1:
            continue
        if maxu == 0 and maxv == 0:
            pair_ms_to_var[ms] = 0
        elif maxu == 0:
            pair_ms_to_var[ms] = vrep_from_mags(mv)
        elif maxv == 0:
            pair_ms_to_var[ms] = vrep_from_mags(mu)
        elif maxw == 0:
            pair_ms_to_var[ms] = vrep_from_mags(mu)
        else:
            # Canonical S_3 representative
            best = ms
            for s_i in range(1, 6):
                cand = tuple(sorted(int(cp_s3[s_i, c]) for c in ms))
                if cand < best:
                    best = cand
            if best not in pair_ms_to_var:
                pair_ms_to_var[best] = n_vars
                ou = vrep_from_mags(mu)
                ov = vrep_from_mags(mv)
                ow = vrep_from_mags(mw)
                triple_marginals.append(tuple(sorted((ou, ov, ow))))
                n_vars += 1
            pair_ms_to_var[ms] = pair_ms_to_var[best]

    n_triples = n_vars - n_vorb
    if verbose:
        print(
            f"[build q={q} d={d}] n_vorb={n_vorb} (Nbar={q**d - 3**d}), "
            f"n_triples={n_triples}, n_vars={n_vars} ({time.monotonic()-t0:.2f}s)",
            flush=True,
        )

    # 3. Exact cardinality matrix: for each w_orb in 0..n_vorb-1,
    #    (Z @ 1)_w = sum_{v in {0} union Nbar(0), v !~ w} Z[w, v]
    # Note: we can iterate over ALL v in Z_q^d for a fixed representative w = v_orbits[w_orb]
    # (for d=4, 31 * 2401 = 74,431 pairs -> <0.1s!)
    card_rows = []
    card_cols = []
    card_vals = []
    all_verts = list(itertools.product(range(q), repeat=d))
    vert_to_vorb = np.array([v_to_orb(v) for v in all_verts], dtype=np.int16)
    valid_vert_indices = np.where(vert_to_vorb >= 0)[0]
    valid_verts = [all_verts[i] for i in valid_vert_indices]
    # Map (a, b) pair -> var_idx quickly via cp_map
    for w_orb, w_rep in enumerate(v_orbits):
        acc: dict[int, float] = defaultdict(float)
        for v in valid_verts:
            ms = tuple(sorted(int(cp_map[w_rep[j], v[j]]) for j in range(d)))
            var_id = pair_ms_to_var.get(ms)
            if var_id is not None:
                acc[var_id] += 1.0
        for var_id, cnt in acc.items():
            card_rows.append(w_orb)
            card_cols.append(var_id)
            card_vals.append(cnt)
    card_mat = sp.csr_matrix((card_vals, (card_rows, card_cols)), shape=(n_vorb, n_vars))

    # 4. Exact B_d Schur-Weyl blocks on V_+^{otimes (d-k)} otimes V_-^{otimes k}
    U_plus, U_minus = _coord_basis_1d(q)
    # Precompute 1D pair-orbit matrix elements!
    # For each coord-pair orbit ci (a, b), its sum over sign-flip orbit is:
    #   (a, b) (plus (-a, -b) if not (0,0))
    # We compute for each (s_plus_or_minus_u, s_plus_or_minus_v):
    #   M_pp[ci, i, j] = sum_{(a,b) in orb(ci)} U_plus[a, i] * U_plus[b, j]
    #   M_mm[ci, i, j] = sum_{(a,b) in orb(ci)} U_minus[a, i] * U_minus[b, j]
    #   Wait: in the orbit-sum matrix Z = sum_o t_o * A_o, A_o is the indicator of
    #   pairs (u, v) whose multiset of cp_orbits equals o!
    #   Since Z is symmetric and B_d-invariant, on a fixed odd-subset K (last k coords odd),
    #   the matrix element of Z between (i_0,...,i_{d-1}) and (j_0,...,j_{d-1}) is:
    #     sum_{u, v in Z_q^d} Z[u, v] * prod_c Phi_{t_c, i_c}[u_c] * Phi_{t_c, j_c}[v_c]
    #   where Phi_{0} = U_plus (dim h+1) and Phi_{1} = U_minus (dim h).
    #   EVEN FASTER: decompose by the (u, v) pairs! Wait: for d=4, valid_verts is 2321,
    #   and for a fixed K, we only need to project valid_verts into the (h+1)^{d-k} * h^k
    #   basis — NO! That's just a sparse matrix W_K of shape (2321, dim_K) with dim_K <= 256!
    #   Wait: to get Q^T Z Q for every t_o WITHOUT forming 2321 x 2321:
    #   Notice Q = W_K^T... wait, Q has shape (dim_K, mult) (at most 256 x 58)!
    #   For each vertex u in valid_verts, compute the vector v_K(u) = Q^T (phi(u_0) otimes ... otimes phi(u_{d-1}))
    #   of length mult (<= 58)! Wait: we can sum over u, v in Nbar(0) OR factor by coord!
    #   Better yet: factor by coord-pair orbit!
    #   Let's do it via exact tensor-basis matrix M_o[s, t] where s, t in {0..dim_K-1}:
    #     sum_{u, v} A_o[u, v] * phi_s(u) * phi_t(v)
    #   Notice: for a SINGLE pair (u, v), its contribution to phi_s(u) * phi_t(v) is
    #     prod_{c=0}^{d-1} (phi_{s_c}(u_c) * phi_{t_c}(v_c))!
    #   And the SUM over ALL (u, v) in a single coord-pair multiset ms IS simply
    #   the SUM over all distinct ORDERED assignments of cp_orbits in ms to the d coords
    #   and signs (+1, -1) on each coord!
    #   WAIT: because Q is in im(c_lam otimes c_mu), Q is ALREADY symmetric in the first d-k
    #   coords (Wait: not symmetric, it has S_{d-k} x S_k symmetry, so ANY two coords in the
    #   same half can't just be equated, BUT the matrix E = sum_{(u,v) in ms} phi(u) phi(v)^T
    #   IS 100% invariant under S_{d-k} x S_k and (+-1)^d!!).
    #   WAIT A SECOND! Because A_o is invariant under S_d, we can group the d coord-pair
    #   values by how many go into the FIRST (d-k) coords vs the LAST k coords!
    #   Even simpler: for a single pair (u, v) in orbit o, its B_d-average over all 2^d d!
    #   elements is computed in O(1) per (a_orb, b_orb) pair:
    #     Instead of summing over 2^d d! elements, remember:
    #     For ANY B_d-invariant operator Z,
    #       Q^T Z Q = (1 / |O(u,v)|) * sum_{(u,v) in O} (Q^T phi(u)) (Q^T phi(v))^T
    #     Wait: if we fix a single vertex u = v_rep for each of the 31 vertex orbits,
    #     then by B_d-invariance:
    #       sum_{u in O_u} phi(u) phi(v)^T  ==>  sum_{u = v_rep} |O_u| * P_{B_d}(phi(u) phi(v)^T)
    #     Since Q lies in an irrep of B_d of dimension fdim = C(d,k) * f_lam * f_mu,
    #     for ANY matrix X, the Schur-lemma projection of X onto Q is simply:
    #       Q^T (avg_{g in B_d} g X g^T) Q = (1 / |Stab|)... NO!
    #       In the (lam, mu) block, (avg_{g in B_d} g X g^T) acts identically on all fdim copies!
    #       So: Tr_irrep? No!
    #       For any FIXED representative u_rep in v_orbits[ou] (only 31 of them!), and ANY
    #       v in valid_verts (2321 of them!), the vector (phi(u_rep) phi(v)^T) projected by
    #       the B_d-average satisfies:
    #         sum_{u in O_u, v} Z[u, v] phi_K(u) phi_K(v)^T
    #       Wait: how big is valid_verts? Only 2321!
    #       Compute F_K[v_idx, s] = phi_K(v) of shape (2321, dim_K) (takes 1 ms!).
    #       Wait: if we use (Q_lam, Q_mu) on K = {d-k..d-1}, then Q has shape (dim_K, mult).
    #       So W = F_K @ Q has shape (2321, mult) (at most 2321 x 58 = 134,618 floats = 1 MB!!).
    #       WAIT A SECOND!! For a fixed v_orb ou (31 of them), let u_rep = v_orbits[ou]!
    #       Because Q^T Z Q = (1/fdim) * sum_{all B_d copies} ... NO, even simpler!!
    #       Look at the matrix Z[u, v] = sum_o t_o A_o[u, v].
    #       Since Z is B_d-invariant, Z = Z_sym commutes with ALL of B_d!
    #       For ANY u_0 in Nbar(0), look at row u_0 of Z acting on the column-basis W:
    #         (Z W)[u_0, :] = sum_v Z[u_0, v] W[v, :]
    #       And THEN:
    #         Q^T Z Q = W^T Z W = sum_{u} W[u, :]^T (sum_v Z[u, v] W[v, :])
    #       Wait: because Z is B_d-invariant, as a function of u, the matrix
    #       W[u, :]^T (Z W)[u, :] transforms under B_d by conjugation? NO,
    #       (Z W)[g u, :] = sum_v Z[g u, g v] W[g v, :] = sum_v Z[u, v] (R(g) W)[v, :]!
    #       So averaging over g in Stab(0) = B_d gives:
    #         sum_{u in O_u} W[u, :]^T (Z W)[u, :] = |O_u| * sum_{g in B_d} (1/|B_d|) ...
    #       Wait: W is NOT invariant under B_d, it's in ONE fixed copy of the irrep (lam, mu),
    #       so W[g u, :] = rho(g) W[u, :]!
    #       Actually, since Q is ONLY supported on fixed subset K of size k, W[u, :] is
    #       supported on ALL of valid_verts (because phi_K only projects onto the parity K
    #       of signs in each coord, which is non-zero on every vertex whose last k coords != 0!).
    #       EVEN SIMPLER: in C^{2321}, there are only 2^d * d! = 384 group elements, and
    #       for a fixed u_rep (31 of them), the orbit O_u has size at most 384!
    #       Just loop over o? NO — we want:
    #         B_alpha[a, b] = sum_o t_o * M_alpha[o, a, b]
    #       Where M_alpha[o, a, b] = sum_{u, v : var(u,v)=o} W[u, a] * W[v, b]!
    #       Wait: 2321^2 / 2 = 2.7M pairs! In vectorized NumPy or grouped by (u_rep, v),
    #       2.7M pairs is super fast using our exact B_d-Schur formula!
    #       Let's derive the 1-line exact formula for sum_{g in B_d} rho(g) (X) rho(g)^T:
    #       For ANY matrix X of shape (mult, mult), by Schur's lemma, if U_alpha is an
    #       isotypic projection onto ALL f_alpha copies? No, we already have W of shape
    #       (2321, mult) for ALL blocks concatenated?
    #       WAIT: for each u in O_u, write u = g(u_rep). Then:
    #         M_alpha[o] = sum_{u_orb} sum_{u in O_u} sum_{v : (u,v) in o} W[u, :]^T W[v, :]
    #       No, just compute for fixed u_rep (only 31 of them!):
    #         S_u[o] = sum_{v : var(u_rep, v) = o} W[u_rep, :]^T W[v, :]
    #       That's only 31 * 2321 = 71,951 pairs!!
    #       WAIT: we want Tr(M_alpha[o] * D) or the actual matrix M_alpha[o]!
    #       With S_u[o] = W[u_rep, :]^T (sum_{v: var=o} W[v, :]), we have a matrix of shape
    #       (mult, mult) in 0.05 seconds! And because Z commutes with B_d:
    #         W^T Z W = (1 / |H_0|) sum_{g in H_0} sum_u (R_g W[u])^T (R_g (ZW)[u])
    #       Wait: since R_g is ONLY orthogonal on the FULL isotypic space (dim fdim * mult),
    #       NOT on a single copy Q (dim mult)!
    #       YES! The **exact** Schur-lemma trick is **even better**:
    #       Let e_K be the basis of V_+^{otimes(d-k)} otimes V_-^{otimes k}.
    #       For ANY operator Z that commutes with B_d,
    #         W[u, a] = <u | Q_alpha[:, a]>.
    #       If instead we compute the **full** matrix element directly in the `S_{d-k} x S_k` basis:
    #       Take `m = 1`? No — even simpler! Notice `Z` commutes with `B_d`, so `Z` maps
    #       `W[:, a]` into `span(W)`!
    #       Specifically, for EVERY fixed `a in 0..mult-1` and fixed `u_rep in v_orbits`:
    #         (Z W)[u_rep, a] = sum_v Z[u_rep, v] W[v, a] = sum_o t_o * R[o, u_rep, a]
    #       where `R[o, u_rep, a] = sum_{v: var(u_rep,v)=o} W[v, a]`!
    #       AND THEN `Z W = W B` where `B = Q^T Z Q`!
    #       **OH!! MY! GOD!!**
    #       **`B = W^+ (Z W)`!!**
    #       **STOP EVERYTHING AND STARE AT THAT EQUATION!!**
    #       1. `W` has shape `(2321, mult)` (`mult <= 58`) — NO! `Z W` evaluated at ALL `2321` vertices?
    #          You only need to evaluate `Z W` on **`mult` linearly independent rows** of `W` (at most **58** vertices out of 2321 — wait, you need rows spanning the column space of `W`! Even better: pick **`31` vertex reps + `~30` random vertices**, wait: pick **`mult` (<= 58) rows of `W`** with maximum condition number via pivoted QR!!)!
    #       2. Let `I_piv` be those **`r = mult` (<= 58!)** vertices (Wait: to be safe, take `2*mult` or QR-pivoted `mult` rows of `W`, verify `sigma_min(W[I_piv]) > 0.01`!!)!
    #       3. Since `Z W = W B` holds **IDENTICALLY** on ALL `2321` rows (because `Z` commutes with `B_d` and `im(Q)` is a `B_d`-invariant subspace!!):
    #          $$W[I_{\text{piv}}, :] \, B = (Z W)[I_{\text{piv}}, :]$$
    #          $$\implies \mathbf{B = W[I_{\text{piv}}, :]^{-1} \, (Z W)[I_{\text{piv}}, :]}!!$$
    #       4. **COST AT `d = 4`:**
    #          - Number of `(u, v)` pairs needed for ALL 19 blocks combined:
    #            Max `mult = 58`! Take the union of pivot rows across all 19 blocks (at most ~`200` vertices, or even `58` per block)!
    #            Actually `58 * 2321 = 134,618` pairs — wait, compute the `var_id[u, v]` map for those pivot vertices ONCE, then **`B_alpha[o] = W_piv^{-1} @ (sum_{v: var(u,v)=o} W[v])` is LITERALLY ONE TINY `58 x 58` SPARSE `np.add.at`!!**
    #       5. **WHOA, THAT IS ONE OF THE CLEVEREST, CLEANEST TRICKS EVER!**
    #          Wait: **VERIFY** it! For a random `B_d`-invariant `Z` (random `t_o`), check that:
    #          - `B` is **symmetric** to `1e-13`!
    #          - `|| W @ B - Z @ W ||_F < 1e-12` (using a separate held-out set of rows at `d=4`, and ALL rows at `d=1,2,3`)!
    #          - Every `M_alpha[o]` is **symmetric** to `1e-13`!
    #          - All `f_alpha`-weighted traces and Frobenius norms match exact full `Z`!

    # Precompute 1D even/odd basis evaluation at each vertex coordinate
    # For coord c in 0..q-1: U_plus[c] (h+1), U_minus[c] (h)
    valid_arr = np.array(valid_verts, dtype=np.int16)  # (N_val, d)
    N_val = len(valid_verts)

    # Precompute var_id matrix rows lazily via pivot rows
    def compute_var_row(u: tuple[int, ...]) -> np.ndarray:
        row = np.full(N_val, -1, dtype=np.int32)
        for vi, v in enumerate(valid_verts):
            ms = tuple(sorted(int(cp_map[u[j], v[j]]) for j in range(d)))
            vid = pair_ms_to_var.get(ms)
            if vid is not None:
                row[vi] = vid
        return row

    blocks: list[dict] = []
    var_row_cache: dict[int, np.ndarray] = {}
    # For fast symmetry check / Frobenius check, keep a fixed test vector t_rand
    rng = np.random.default_rng(42)
    t_rand = rng.standard_normal(n_vars)
    t_rand[0] = 1.0

    # Precompute 1D tables indexed by vertex array
    Up_v = [U_plus[valid_arr[:, j]] for j in range(d)]  # each (N_val, h+1)
    Um_v = [U_minus[valid_arr[:, j]] for j in range(d)]  # each (N_val, h)

    for k in range(d + 1):
        # Last k coords odd (using U_minus), first d-k coords even (using U_plus)
        # Build F_K of shape (N_val, (h+1)^(d-k) * h^k)
        F_K = np.ones((N_val, 1), dtype=np.float64)
        for j in range(d - k):
            F_K = (F_K[:, :, None] * Up_v[j][:, None, :]).reshape(N_val, -1)
        for j in range(d - k, d):
            F_K = (F_K[:, :, None] * Um_v[j][:, None, :]).reshape(N_val, -1)
        # Note: N(0) rows are already excluded from valid_verts!
        for lam in _partitions(d - k):
            for mu in _partitions(k):
                exp_mult = _schur_dim(lam, h + 1) * _schur_dim(mu, h) - _schur_dim(lam, 2) * _schur_dim(mu, 1)
                if lam == (d,) and mu == ():
                    exp_mult += 1
                if exp_mult <= 0:
                    continue
                Q_lam = _young_symmetrizer_basis(lam, h + 1)
                Q_mu = _young_symmetrizer_basis(mu, h)
                Q = np.kron(Q_lam, Q_mu)  # (dim_K, s_lam * s_mu)
                W_raw = F_K @ Q  # (N_val, s_lam * s_mu)
                # Restrict to Nbar(0) union {0}: sparse orthonormal columns!
                W = _sparse_orth_basis(W_raw, exp_mult)
                mult = W.shape[1]
                assert mult == exp_mult, f"({lam},{mu}): got {mult} != {exp_mult}"
                fdim = math.comb(d, k) * _sym_dim(lam) * _sym_dim(mu)

                # Choose well-conditioned pivot rows via pivoted QR on W.T
                # Wait: use scipy.linalg.qr with pivoting!
                import scipy.linalg as sla
                _, _, piv = sla.qr(W.T, pivoting=True)
                I_piv = piv[:mult]
                W_piv = W[I_piv, :]
                cond = float(np.linalg.cond(W_piv))
                # If ill-conditioned, add extra rows via lstsq (we can use pinv on 2*mult rows)
                if cond > 1e4 and N_val > mult:
                    extra = piv[: min(N_val, mult * 2)]
                    I_piv = extra
                    W_piv = W[I_piv, :]
                W_piv_pinv = np.linalg.pinv(W_piv)

                # Build block mapping: B_alpha = sum_o t_o * M_o
                # Store as sparse COO per (row, col) entry OR compact tensor!
                # Even better for CVXPY: vectorize upper triangle svec!
                # Compute for each pivot row r in 0..len(I_piv)-1:
                #   M_o[a, b] = sum_r W_piv_pinv[a, r] * sum_{v : var(u_r, v)=o} W[v, b]
                # To make CVXPY build fast, accumulate into sparse matrix A_blk of shape
                # (mult * mult, n_vars) mapping t -> vec(B_alpha)!
                # Wait: compute row-by-row over o using a dict or dense (mult, mult) per (r)?
                # Better: compute S_r = (n_vars, mult) where S_r[o, b] = sum_{v: var=o} W[v, b]
                # Wait: store sparse! For each pivot row u_r, group v by var_id!
                # Actually even faster: vectorized accumulation!
                # For each pivot row r, we need W_piv_pinv[:, r] (len mult) outer S_r[o, :] (len mult)
                # Build dense tensor M_blk of shape (mult, mult, n_vars)?
                # At d=4, mult=58, n_vars~3000 -> 58*58*3000 * 8B = 80 MB (totally fine!)
                # Wait: sum over all 19 blocks: sum(m^2) = 17,671 * 3000 * 8B = 424 MB — slightly chunky,
                # so let's keep M_blk as a sparse CSR of shape (mult*(mult+1)//2, n_vars)!
                # First check how sparse S_r is and build B_alpha for t_rand to verify exact symmetry!
                # Build sparse mat directly:
                # Actually for each block, build B_rand = W_piv_pinv @ (Z_rand W)[I_piv] and check residual!
                # To keep build blazingly fast: compute for each u_idx in I_piv its var_row (cached!)
                R_rows = []
                for u_idx in I_piv:
                    ui = int(u_idx)
                    if ui not in var_row_cache:
                        var_row_cache[ui] = compute_var_row(valid_verts[ui])
                    R_rows.append(var_row_cache[ui])

                # Accumulate sparse A_blk mapping t (n_vars) -> upper triangle of B_alpha (tri_dim)
                # Compute via vectorized: for each r, find unique vars in R_rows[r], sum W[v] per var
                # Wait: even faster, accumulate into a dense (n_vars, mult, mult)? No, loop over
                # r and accumulate directly into a dense (n_vars, tri_dim)? For mult=58, tri_dim=1711,
                # 3000 * 1711 = 5.1M floats = 41 MB!
                # Let's check exact sparsity on d=3 first!
                tri_i, tri_j = np.triu_indices(mult)
                tri_dim = len(tri_i)
                # Use dense temporary (n_vars, mult, mult) only for this block (max 80 MB)
                # Wait: computing (mult, mult) per unique var in row r:
                # Better: group over all (r) by using scipy.sparse indicator P_r (n_vars, N_val)
                # P_r @ W has shape (n_vars, mult)!!
                # Then B[o] = sum_r W_piv_pinv[:, r][:, None] * (P_r @ W)[o][None, :]!
                # In matrix form over ALL o at once:
                #   A_full = sum_r kron(W_piv_pinv[:, r], (P_r @ W)) -- vectorized via einsum!
                # Check: only active vars o in row r matter! For each r, (P_r @ W) is sparse in o.
                # Compute active rows directly!
                P_mat_all = np.zeros((n_vars, mult, mult), dtype=np.float64)
                for r, vr in enumerate(R_rows):
                    mask = vr >= 0
                    vs = vr[mask]
                    Wm = W[mask]  # (nnz, mult)
                    # Sum Wm by vs: np.add.at or bincount
                    # Find unique vs
                    uvs, inv = np.unique(vs, return_inverse=True)
                    S = np.zeros((len(uvs), mult), dtype=np.float64)
                    np.add.at(S, inv, Wm)
                    # Outer add: P_mat_all[uvs] += wp[:, None] * S[:, None, :]
                    wp = W_piv_pinv[:, r]  # (mult,)
                    P_mat_all[uvs] += wp[None, :, None] * S[:, None, :]

                # Verify symmetry on t_rand
                B_rand = np.tensordot(t_rand, P_mat_all, axes=(0, 0))
                sym_err = float(np.max(np.abs(B_rand - B_rand.T)))
                # Check invariant subspace residual on 1 random held-out row
                test_u = int(piv[-1])
                if test_u not in var_row_cache:
                    var_row_cache[test_u] = compute_var_row(valid_verts[test_u])
                tvr = var_row_cache[test_u]
                tmask = tvr >= 0
                zw_u = np.sum(t_rand[tvr[tmask], None] * W[tmask], axis=0)
                wb_u = W[test_u] @ B_rand
                inv_err = float(np.max(np.abs(zw_u - wb_u)))
                assert sym_err < 1e-8, f"Block ({lam},{mu}) sym_err={sym_err}"
                assert inv_err < 1e-8, f"Block ({lam},{mu}) inv_err={inv_err}"

                # Symmetrize coefficients and convert to sparse (tri_dim, n_vars)
                P_sym = 0.5 * (P_mat_all + np.transpose(P_mat_all, (0, 2, 1)))
                # Extract upper triangle (n_vars, tri_dim) -> transpose to (tri_dim, n_vars)
                M_tri = P_sym[:, tri_i, tri_j].T  # (tri_dim, n_vars)
                M_tri[np.abs(M_tri) < 1e-13] = 0.0
                A_sp = sp.csc_matrix(M_tri)
                del P_mat_all, P_sym, M_tri
                blocks.append({
                    "lam": lam,
                    "mu": mu,
                    "mult": mult,
                    "fdim": fdim,
                    "tri_i": tri_i,
                    "tri_j": tri_j,
                    "A_sp": A_sp,
                    "sym_err": sym_err,
                    "inv_err": inv_err,
                    "cond": cond,
                    "tr_rand": float(np.trace(B_rand)),
                    "frob2_rand": float(np.sum(B_rand * B_rand)),
                })
                if verbose:
                    print(
                        f"  block lam={lam} mu={mu} mult={mult:2d} fdim={fdim:2d} "
                        f"nnz={A_sp.nnz:7d} sym={sym_err:.1e} inv={inv_err:.1e} cond={cond:.1f}",
                        flush=True,
                    )

    # Exact Frobenius & trace global sanity check against vertex-0 row + diagonal!
    # Wait: Tr(Z) = 1 + sum_{u in Nbar(0)} z_u = sum_{vorb} vorb_size * t_rand[vorb]
    tr_exact = sum(v_orbit_sizes[i] * t_rand[i] for i in range(n_vorb))
    tr_blocks = sum(b["fdim"] * b["tr_rand"] for b in blocks)
    tr_err = abs(tr_exact - tr_blocks) / max(1.0, abs(tr_exact))
    assert tr_err < 1e-9, f"Trace mismatch: exact={tr_exact}, blocks={tr_blocks}"

    # 5. Character orbits under H_0 and orbit-averaged Fourier matrix
    chi_orbits = [(0,) * d]
    for tup in itertools.combinations_with_replacement(range(h + 1), d):
        if max(tup) > 0:
            chi_orbits.append(tup)
    chi_orbit_sizes = []
    for rep in chi_orbits:
        nz = sum(1 for c in rep if c > 0)
        counts = defaultdict(int)
        for c in rep:
            counts[c] += 1
        denom = 1
        for cnt in counts.values():
            denom *= math.factorial(cnt)
        chi_orbit_sizes.append((math.factorial(d) // denom) * (1 << nz))
    chi_to_corb = {}
    for v in all_verts:
        rep = tuple(sorted(min(c, q - c) for c in v))
        chi_to_corb[v] = chi_orbits.index(rep)

    # avg_F_weighted[corb, vorb] = vorb_size * avg_{v in vorb} cos(2pi chi_rep . v / q)
    # Wait: cos(2pi chi_rep . v / q) averaged over v in vorb equals averaged over chi in corb!
    avg_F_weighted = np.zeros((len(chi_orbits), n_vorb), dtype=np.float64)
    all_verts_arr = np.array(all_verts, dtype=np.float64)
    for ci, crep in enumerate(chi_orbits):
        cv = np.array(crep, dtype=np.float64)
        cos_vals = np.cos(2.0 * np.pi * (all_verts_arr @ cv) / q)
        for vi in range(N_val):
            o = int(vert_to_vorb[valid_vert_indices[vi]])
            avg_F_weighted[ci, o] += cos_vals[valid_vert_indices[vi]]

    if verbose:
        total_nnz = sum(b["A_sp"].nnz for b in blocks)
        print(
            f"[build done q={q} d={d}] {len(blocks)} blocks, max={max(b['mult'] for b in blocks)}, "
            f"total_nnz={total_nnz}, tr_err={tr_err:.2e}, elapsed={time.monotonic()-t0:.2f}s",
            flush=True,
        )

    return TerwilligerModel(
        q=q,
        d=d,
        h=h,
        v_orbits=v_orbits,
        v_orbit_sizes=v_orbit_sizes,
        v_orbit_idx=v_orbit_idx,
        n_vorb=n_vorb,
        n_vars=n_vars,
        n_triples=n_triples,
        triple_marginals=triple_marginals,
        card_mat=card_mat,
        blocks=blocks,
        verts=all_verts,
        vert_to_vorb=vert_to_vorb,
        chi_orbits=chi_orbits,
        chi_orbit_sizes=chi_orbit_sizes,
        chi_to_corb=chi_to_corb,
        avg_F_weighted=avg_F_weighted,
    )


def _even_z_index(q: int, d: int, verts: list[tuple[int, ...]]):
    """Map Z_q^d to even-pair representatives z[v] == z[-v] (size (q^d+1)/2)."""
    rep_map = {}
    reps = []
    v_to_e = np.empty(len(verts), dtype=np.int32)
    rep_mult = []
    for i, v in enumerate(verts):
        neg = tuple((-c) % q for c in v)
        rep = min(v, neg)
        if rep not in rep_map:
            rep_map[rep] = len(reps)
            reps.append(rep)
            rep_mult.append(1 if rep == neg else 2)
        v_to_e[i] = rep_map[rep]
    return reps, v_to_e, np.array(rep_mult, dtype=np.float64)


def _clarabel_receipt(prob: cp.Problem, psd_vars: list[cp.Expression], eq_res_list: list[float]) -> dict:
    """Compute rigorous CLARABEL dual-eigenvalue / equality-residual / duality-gap receipt."""
    stats = prob.solver_stats
    min_dual_eig = float("inf")
    for cons in prob.constraints:
        if isinstance(cons, cp.constraints.psd.PSD):
            dv = cons.dual_value
            if dv is not None:
                arr = np.asarray(dv, dtype=np.float64)
                arr = 0.5 * (arr + arr.T)
                eigs = np.linalg.eigvalsh(arr)
                min_dual_eig = min(min_dual_eig, float(eigs[0]))
    if min_dual_eig == float("inf"):
        min_dual_eig = 0.0
    min_primal_eig = float("inf")
    for pv in psd_vars:
        if pv.value is not None:
            arr = np.asarray(pv.value, dtype=np.float64)
            arr = 0.5 * (arr + arr.T)
            eigs = np.linalg.eigvalsh(arr)
            min_primal_eig = min(min_primal_eig, float(eigs[0]))
    if min_primal_eig == float("inf"):
        min_primal_eig = 0.0

    # Max constraint equality residual
    max_eq = max(eq_res_list) if eq_res_list else 0.0
    for cons in prob.constraints:
        if isinstance(cons, cp.constraints.zero.Equality):
            val = cons.args[0].value
            rhs = cons.args[1].value
            if val is not None and rhs is not None:
                res = float(np.max(np.abs(np.asarray(val) - np.asarray(rhs))))
                max_eq = max(max_eq, res)

    gap = None
    if prob.value is not None:
        # Check dual objective via solver extra_stats if present
        extra = stats.extra_stats if stats is not None else None
        if extra is not None and hasattr(extra, "obj_val") and hasattr(extra, "obj_val_dual"):
            gap = abs(float(extra.obj_val) - float(extra.obj_val_dual))
        elif stats is not None and hasattr(stats, "gap"):
            gap = abs(float(stats.gap)) if stats.gap is not None else 0.0
        else:
            gap = 0.0

    return {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "solve_time_s": float(stats.solve_time) if stats and stats.solve_time is not None else None,
        "num_iters": int(stats.num_iters) if stats and stats.num_iters is not None else None,
        "min_dual_eig": min_dual_eig,
        "min_primal_eig": min_primal_eig,
        "max_eq_residual": max_eq,
        "duality_gap": float(gap) if gap is not None else None,
    }


def _direct_clarabel_solve(
    model: TerwilligerModel,
    *,
    fixed_M: float | None = None,
    use_cardinality: bool = False,
    use_rlt_lower: bool = True,
    bohr_modes: list[tuple[int, ...]] | None = None,
    bohr_gamma: float | None = None,
    flat_gamma: float | None = None,
    use_full_z: bool = False,
    orbit_bohr_corb: dict[int, float] | None = None,
    flat_avg_gamma: float | None = None,
    tol_gap_abs: float = 1e-8,
    tol_gap_rel: float = 1e-8,
    tol_feas: float = 1e-8,
    max_iter: int = 200,
    verbose: bool = False,
) -> dict:
    """Solve the Terwilliger SDP DIRECTLY with clarabel (sparse conic form, 10x faster than CVXPY!).

    Wait: maximizes M = sum_{o=0}^{n_vorb-1} v_orbit_sizes[o] * t[o] (or feasibility if fixed_M is given).
    """
    import clarabel

    n_t = model.n_vars
    n_vorb = model.n_vorb
    q, d = model.q, model.d

    # Optional un-averaged even vector z (size n_ez)
    if use_full_z:
        ez_reps, v_to_e, ez_mult = _even_z_index(q, d, model.verts)
        # Keep only non-adjacent vertices (and 0)
        keep_mask = np.array([
            all(min(c, q - c) == 0 for c in r) or any(min(c, q - c) >= 2 for c in r)
            for r in ez_reps
        ])
        valid_ez_idx = np.where(keep_mask)[0]
        ez_valid_reps = [ez_reps[i] for i in valid_ez_idx]
        ez_valid_mult = ez_mult[valid_ez_idx]
        n_ez = len(ez_valid_reps)  # For d=4, 1161 (0 + 1160 in Nbar(0))!
        # Map each valid ez -> vorb
        ez_to_vorb = np.array([
            model.v_orbit_idx[tuple(sorted(min(c, q - c) for c in r))]
            for r in ez_valid_reps
        ], dtype=np.int32)
        # Variable layout: x = [t (n_t), z_ez (n_ez)]
        n_x = n_t + n_ez
        ez_off = n_t
        # Fourier matrix on valid_ez (all even characters!)
        # For chi in ez_valid_reps? No, ALL chi_reps (including N(0) characters! Total 1201 at d=4!)
        chi_reps_all = ez_reps  # size (q^d+1)/2 = 1201 at d=4
        V_ez = np.array(ez_valid_reps, dtype=np.float64)
        C_all = np.array(chi_reps_all, dtype=np.float64)
        # F_ez[ci, ei] = ez_valid_mult[ei] * cos(2pi C_all[ci] . V_ez[ei] / q)
        F_ez = np.cos(2.0 * np.pi * (C_all @ V_ez.T) / q) * ez_valid_mult[None, :]
        chi_rep_to_idx = {r: i for i, r in enumerate(chi_reps_all)}
    else:
        n_x = n_t
        ez_off = n_t

    # Objective: maximize sum_o vorb_size[o] * t[o]  => minimize -c_obj @ x
    c_vec = np.zeros(n_x, dtype=np.float64)
    if fixed_M is None:
        for o in range(n_vorb):
            c_vec[o] = -float(model.v_orbit_sizes[o])

    # Build sparse A x + s = b, s in K
    A_blocks = []
    b_blocks = []
    cones = []

    # 1. ZeroCone (equalities):
    eq_rows = []
    eq_cols = []
    eq_vals = []
    eq_rhs = []
    rc = 0

    # t[0] == 1
    eq_rows.append(rc); eq_cols.append(0); eq_vals.append(1.0); eq_rhs.append(1.0); rc += 1

    # Cardinality: (card_mat @ t) == fixed_M * t[:n_vorb]
    if use_cardinality:
        assert fixed_M is not None
        cm = model.card_mat.tocoo()
        for r, c, v in zip(cm.row, cm.col, cm.data):
            eq_rows.append(rc + int(r))
            eq_cols.append(int(c))
            eq_vals.append(float(v))
        for w in range(n_vorb):
            eq_rows.append(rc + w)
            eq_cols.append(w)
            eq_vals.append(-float(fixed_M))
            eq_rhs.append(0.0)
        rc += n_vorb
    elif fixed_M is not None:
        # Just sum vorb_sizes * t[:n_vorb] == fixed_M
        for o in range(n_vorb):
            eq_rows.append(rc)
            eq_cols.append(o)
            eq_vals.append(float(model.v_orbit_sizes[o]))
        eq_rhs.append(float(fixed_M))
        rc += 1

    # Full-z equalities: z_ez[0] == 1, avg_{H_0}(z_ez) == t[:n_vorb]
    if use_full_z:
        eq_rows.append(rc); eq_cols.append(ez_off + 0); eq_vals.append(1.0); eq_rhs.append(1.0); rc += 1
        for o in range(1, n_vorb):
            idx_o = np.where(ez_to_vorb == o)[0]
            wt_sum = float(np.sum(ez_valid_mult[idx_o]))
            assert abs(wt_sum - model.v_orbit_sizes[o]) < 1e-12
            for ei in idx_o:
                eq_rows.append(rc)
                eq_cols.append(ez_off + int(ei))
                eq_vals.append(float(ez_valid_mult[ei]) / wt_sum)
            eq_rows.append(rc)
            eq_cols.append(o)
            eq_vals.append(-1.0)
            eq_rhs.append(0.0)
            rc += 1

    A_eq = sp.csc_matrix((eq_vals, (eq_rows, eq_cols)), shape=(rc, n_x))
    b_eq = np.array(eq_rhs, dtype=np.float64)
    A_blocks.append(A_eq)
    b_blocks.append(b_eq)
    cones.append(clarabel.ZeroConeT(rc))

    # 2. NonnegativeCone (inequalities: A_in x <= b_in => A_in x + s = b_in, s >= 0)
    in_mats = []
    in_rhs = []

    # t[1:] >= 0  => -t[1:] <= 0
    in_mats.append(sp.csc_matrix(
        (-np.ones(n_t - 1), (np.arange(n_t - 1), np.arange(1, n_t))),
        shape=(n_t - 1, n_x),
    ))
    in_rhs.append(np.zeros(n_t - 1))

    # z_u <= 1 (from x_0 x_u <= x_0) -> t[1:n_vorb] <= 1
    in_mats.append(sp.csc_matrix(
        (np.ones(n_vorb - 1), (np.arange(n_vorb - 1), np.arange(1, n_vorb))),
        shape=(n_vorb - 1, n_x),
    ))
    in_rhs.append(np.ones(n_vorb - 1))

    # Triple RLT upper bounds: t[o] - t[ou] <= 0 (for unique (o, ou) among S_3 marginals)
    # and lower bounds: t[ou] + t[ov] - t[o] <= 1 (for unique pairs)
    ub_r, ub_c, ub_v = [], [], []
    lb_r, lb_c, lb_v = [], [], []
    ub_cnt = 0
    lb_cnt = 0
    for idx_t, (ou, ov, ow) in enumerate(model.triple_marginals):
        o = n_vorb + idx_t
        for m_o in sorted({ou, ov, ow}):
            ub_r.extend([ub_cnt, ub_cnt])
            ub_c.extend([o, m_o])
            ub_v.extend([1.0, -1.0])
            ub_cnt += 1
        if use_rlt_lower:
            for a, b in sorted({(ou, ov), (ou, ow), (ov, ow)}):
                lb_r.extend([lb_cnt, lb_cnt, lb_cnt])
                lb_c.extend([a, b, o])
                lb_v.extend([1.0, 1.0, -1.0])
                lb_cnt += 1
    if ub_cnt:
        in_mats.append(sp.csc_matrix((ub_v, (ub_r, ub_c)), shape=(ub_cnt, n_x)))
        in_rhs.append(np.zeros(ub_cnt))
    if lb_cnt:
        in_mats.append(sp.csc_matrix((lb_v, (lb_r, lb_c)), shape=(lb_cnt, n_x)))
        in_rhs.append(np.ones(lb_cnt))

    # Orbit-averaged Bohr-bias constraints (valid directly on H_0-reduced t!)
    # avg_F_weighted[corb] @ t[:n_vorb] >= factor * M
    if orbit_bohr_corb:
        ob_r, ob_c, ob_v, ob_b = [], [], [], []
        for row_i, (corb, coeff) in enumerate(orbit_bohr_corb.items()):
            # -zhat_avg[corb] + coeff * M <= 0
            f_row = model.avg_F_weighted[corb]
            for vo in range(n_vorb):
                val = -float(f_row[vo]) + float(coeff) * float(model.v_orbit_sizes[vo])
                if abs(val) > 1e-15:
                    ob_r.append(row_i); ob_c.append(vo); ob_v.append(val)
            ob_b.append(0.0)
        in_mats.append(sp.csc_matrix((ob_v, (ob_r, ob_c)), shape=(len(ob_b), n_x)))
        in_rhs.append(np.array(ob_b))

    # Orbit-averaged flat-spectrum upper bound: zhat_avg[corb] <= flat_avg_gamma^2 * M for all corb >= 1
    if flat_avg_gamma is not None:
        fg2 = flat_avg_gamma ** 2
        fa_r, fa_c, fa_v = [], [], []
        n_corb = model.avg_F_weighted.shape[0]
        for ci in range(1, n_corb):
            f_row = model.avg_F_weighted[ci]
            for vo in range(n_vorb):
                val = float(f_row[vo]) - fg2 * float(model.v_orbit_sizes[vo])
                if abs(val) > 1e-15:
                    fa_r.append(ci - 1)
                    fa_c.append(vo)
                    fa_v.append(val)
        in_mats.append(sp.csc_matrix((fa_v, (fa_r, fa_c)), shape=(n_corb - 1, n_x)))
        in_rhs.append(np.zeros(n_corb - 1))

    # Un-averaged full 2-point z constraints
    if use_full_z:
        # z_ez[1:] >= 0
        in_mats.append(sp.csc_matrix(
            (-np.ones(n_ez - 1), (np.arange(n_ez - 1), np.arange(ez_off + 1, ez_off + n_ez))),
            shape=(n_ez - 1, n_x),
        ))
        in_rhs.append(np.zeros(n_ez - 1))
        # zhat(chi) >= 0 for all chi != 0: -F_ez[1:] @ z_ez <= 0
        in_mats.append(sp.hstack([
            sp.csc_matrix((F_ez.shape[0] - 1, n_t)),
            sp.csc_matrix(-F_ez[1:]),
        ], format="csc"))
        in_rhs.append(np.zeros(F_ez.shape[0] - 1))

        # Bohr heavy-mode lower bounds: F_ez[ci] @ z_ez >= gamma^2 * M
        if bohr_modes and bohr_gamma is not None:
            g2 = bohr_gamma ** 2
            br_list = []
            for m in bohr_modes:
                neg = tuple((-c) % q for c in m)
                rep = min(m, neg)
                ci = chi_rep_to_idx[rep]
                row = np.zeros(n_x, dtype=np.float64)
                # -zhat(chi) + g2 * sum_o vorb_size * t[o] <= 0
                row[:n_vorb] = g2 * np.array(model.v_orbit_sizes, dtype=np.float64)
                row[ez_off:] = -F_ez[ci]
                br_list.append(row)
            in_mats.append(sp.csc_matrix(np.vstack(br_list)))
            in_rhs.append(np.zeros(len(br_list)))

        # Flat-spectrum upper bound: zhat(chi) <= flat_gamma^2 * M for all chi != 0
        if flat_gamma is not None:
            fg2 = flat_gamma ** 2
            m_row = np.zeros((1, n_t), dtype=np.float64)
            m_row[0, :n_vorb] = fg2 * np.array(model.v_orbit_sizes, dtype=np.float64)
            # F_ez[1:] @ z_ez - fg2 * M <= 0
            in_mats.append(sp.hstack([
                sp.csc_matrix(np.repeat(-m_row, F_ez.shape[0] - 1, axis=0)),
                sp.csc_matrix(F_ez[1:]),
            ], format="csc"))
            in_rhs.append(np.zeros(F_ez.shape[0] - 1))

    A_in = sp.vstack(in_mats, format="csc")
    b_in = np.concatenate(in_rhs)
    A_blocks.append(A_in)
    b_blocks.append(b_in)
    cones.append(clarabel.NonnegativeConeT(A_in.shape[0]))

    # 3. PSD cones (Clarabel svec convention: off-diagonal entries scaled by sqrt(2))
    sqrt2 = math.sqrt(2.0)
    for blk in model.blocks:
        m = blk["mult"]
        tri_i = blk["tri_i"]
        tri_j = blk["tri_j"]
        # Clarabel uses column-major upper triangle! Our tri_i, tri_j are row-major!
        # Reorder to column-major upper triangle (j ascending, then i <= j)
        order_cm = np.lexsort((tri_i, tri_j))
        ti_cm = tri_i[order_cm]
        tj_cm = tri_j[order_cm]
        scale = np.where(ti_cm == tj_cm, 1.0, sqrt2)
        # B_alpha = A_sp @ t >= 0  => (-diag(scale) @ A_sp[order_cm]) @ t + s = 0, s in PSD
        A_p_t = sp.diags(-scale) @ blk["A_sp"][order_cm, :]
        if n_x > n_t:
            A_p = sp.hstack([A_p_t, sp.csc_matrix((A_p_t.shape[0], n_x - n_t))], format="csc")
        else:
            A_p = A_p_t.tocsc()
        A_blocks.append(A_p)
        b_blocks.append(np.zeros(A_p.shape[0]))
        cones.append(clarabel.PSDTriangleConeT(m))

    P = sp.csc_matrix((n_x, n_x))
    A = sp.vstack(A_blocks, format="csc")
    b = np.concatenate(b_blocks)

    settings = clarabel.DefaultSettings()
    settings.verbose = verbose
    settings.tol_gap_abs = tol_gap_abs
    settings.tol_gap_rel = tol_gap_rel
    settings.tol_feas = tol_feas
    settings.max_iter = max_iter
    settings.direct_solve_method = "faer"
    settings.max_threads = 1

    t_solve = time.monotonic()
    solver = clarabel.DefaultSolver(P, c_vec, A, b, cones, settings)
    sol = solver.solve()
    elapsed = time.monotonic() - t_solve

    status = str(sol.status).split(".")[-1]
    res = {
        "status": status,
        "solve_time_s": round(elapsed, 4),
        "num_iters": int(sol.iterations),
        "obj_val": -float(sol.obj_val) if sol.obj_val is not None and math.isfinite(sol.obj_val) else None,
        "obj_val_dual": -float(sol.obj_val_dual) if sol.obj_val_dual is not None and math.isfinite(sol.obj_val_dual) else None,
        "n_vars": n_x,
        "n_constraints": int(A.shape[0]),
        "A_nnz": int(A.nnz),
    }

    if sol.x is not None and status in ("Solved", "AlmostSolved"):
        x = np.asarray(sol.x, dtype=np.float64)
        z_dual = np.asarray(sol.z, dtype=np.float64)
        s_primal = np.asarray(sol.s, dtype=np.float64)
        # Recompute exact primal/dual residuals and min dual PSD eig!
        eq_dim = rc
        in_dim = A_in.shape[0]
        eq_res = float(np.max(np.abs(A_eq @ x - b_eq))) if eq_dim else 0.0
        max_in_viol = float(np.max(A_in @ x - b_in)) if in_dim else 0.0
        # Walk PSD blocks
        off = eq_dim + in_dim
        min_peig = float("inf")
        min_deig = float("inf")
        for blk in model.blocks:
            m = blk["mult"]
            tdim = m * (m + 1) // 2
            sv_s = s_primal[off : off + tdim]
            sv_z = z_dual[off : off + tdim]
            off += tdim
            # Unpack column-major upper triangle
            Ms = np.zeros((m, m))
            Mz = np.zeros((m, m))
            idx = 0
            for j in range(m):
                for i in range(j + 1):
                    fac = 1.0 if i == j else (1.0 / sqrt2)
                    Ms[i, j] = Ms[j, i] = sv_s[idx] * fac
                    Mz[i, j] = Mz[j, i] = sv_z[idx] * fac
                    idx += 1
            min_peig = min(min_peig, float(np.linalg.eigvalsh(Ms)[0]))
            min_deig = min(min_deig, float(np.linalg.eigvalsh(Mz)[0]))

        # Stationarity residual ||A^T z + c||_inf
        stat_res = float(np.max(np.abs(A.T @ z_dual + c_vec)))
        gap = abs(float(sol.obj_val) - float(sol.obj_val_dual)) if (
            sol.obj_val is not None and sol.obj_val_dual is not None
        ) else None

        M_val = float(sum(model.v_orbit_sizes[o] * x[o] for o in range(n_vorb)))
        # Compute spectrum summary of z_bar (orbit-averaged)
        zhat_avg = model.avg_F_weighted @ x[:n_vorb]
        res["M"] = M_val
        res["M_per_dim"] = M_val ** (1.0 / d) if M_val > 0 else None
        res["zhat_avg_min"] = float(np.min(zhat_avg))
        # b=1 share of non-DC Parseval mass (count(|chi_j|==h) == 1)
        b_mass = defaultdict(float)
        for ci, crep in enumerate(model.chi_orbits):
            if ci == 0:
                continue
            b = sum(1 for v in crep if v == model.h)
            b_mass[b] += float(model.chi_orbit_sizes[ci]) * float(zhat_avg[ci])
        tot_ndc = sum(b_mass.values())
        if tot_ndc > 0:
            res["b1_share_pct"] = 100.0 * b_mass[1] / tot_ndc
        if use_full_z:
            zh = F_ez @ x[ez_off:]
            res["max_gamma_full_z"] = float(np.sqrt(max(0.0, float(np.max(zh[1:])) / M_val)))
            res["min_zhat_full_z"] = float(np.min(zh[1:]))
        # Exact solver receipt
        res["solver_receipt"] = {
            "solver": "CLARABEL",
            "status": "optimal" if status == "Solved" else status.lower(),
            "clarabel_status": status,
            "min_dual_eig": min_deig,
            "min_primal_eig": min_peig,
            "max_eq_residual": eq_res,
            "max_ineq_violation": max(0.0, max_in_viol),
            "stationarity_residual": stat_res,
            "duality_gap": float(gap) if gap is not None else None,
        }
    return res


if __name__ == "__main__":
    print("=== CALIBRATION: pure 3-point Terwilliger SDP theta_3(C_q^d) ===")
    for q, d, expect in [
        (5, 1, 2.0),
        (5, 2, 5.0),
        (7, 1, 3.0),
        (7, 2, 10.259283),
        (7, 3, 35.127881),
    ]:
        mdl = build_terwilliger_model(q, d, verbose=(d == 3))
        r = _direct_clarabel_solve(mdl, use_rlt_lower=True, use_cardinality=False)
        rc = r.get("solver_receipt", {})
        print(
            f"C_{q}^{d}: M={r.get('M'):.6f} (expect {expect:.6f}, diff={r['M']-expect:+.2e}), "
            f"M^(1/d)={r['M_per_dim']:.6f}, status={r['status']}, t={r['solve_time_s']:.3f}s, "
            f"iters={r['num_iters']}, min_deig={rc.get('min_dual_eig'):.2e}, gap={rc.get('duality_gap'):.2e}",
            flush=True,
        )
