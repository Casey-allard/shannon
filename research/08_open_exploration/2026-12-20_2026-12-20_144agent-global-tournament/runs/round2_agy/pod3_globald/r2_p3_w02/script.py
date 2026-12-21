#!/usr/bin/env python3
r"""Exact H_0 = D_2^d rtimes S_d Schur-Weyl / 3-point Terwilliger block-diagonalization algebra
on C_7^{boxtimes d} (primary target: d=4; cross-checked for d=1,2,3).

Mathematically:
  - Stabilizer of 0 in Aut(C_7^{boxtimes d}) = D_14^d rtimes S_d is the hyperoctahedral group
    H_0 = D_2^d rtimes S_d (order 2^d * d!; 384 at d=4).
  - Under D_2 = {+1, -1} on Z_7, W = R^{Z_7} splits orthogonally into:
        E (even, dim m_+ = 4): e_0 = d_0, e_1 = (d_1+d_6)/sqrt(2), e_2 = (d_2+d_5)/sqrt(2), e_3 = (d_3+d_4)/sqrt(2)
        O (odd,  dim m_- = 3):          o_1 = (d_1-d_6)/sqrt(2), o_2 = (d_2-d_5)/sqrt(2), o_3 = (d_3-d_4)/sqrt(2)
    with closed neighborhood N[0] = {0,1,6} spanned by E_N = {e_0,e_1} (dim 2) and O_N = {o_1} (dim 1).
  - By Wigner's little-group / Clifford theory + classical Schur-Weyl duality,
    the irreps of H_0 in W^{otimes d} are indexed by bipartitions (lam, mu) with
        |lam| = d-k, |mu| = k, l(lam) <= 4, l(mu) <= 3,
    all of real orthogonal type (Frobenius-Schur indicator +1), with:
        irrep dim   = C(d, k) * f^lam * f^mu
        block size  = dim S_lam(R^4) * dim S_mu(R^3)   (full V = Z_7^d)
                    - dim S_lam(R^2) * dim S_mu(R^1)   (non-neighborhood Nbar(0) = Z_7^d \ {0,1,6}^d).
  - Young's Orthogonal Form constructs the exact real orthogonal basis U in O(7^d) that
    simultaneously block-diagonalizes every H_0-equivariant matrix (general, symmetric,
    or S_3-reduced 3-point Terwilliger) AND respects the orthogonal subspace decomposition
    V = {0} oplus (N[0]\{0}) oplus Nbar(0).
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# 1. Combinatorics: partitions, hook lengths, SYTs, Young's Orthogonal Form
# ---------------------------------------------------------------------------

def partitions(n: int) -> List[Tuple[int, ...]]:
    if n == 0:
        return [()]
    out: List[Tuple[int, ...]] = []

    def rec(rem: int, max_p: int, cur: Tuple[int, ...]) -> None:
        if rem == 0:
            out.append(cur)
            return
        for p in range(min(rem, max_p), 0, -1):
            rec(rem - p, p, cur + (p,))

    rec(n, n, ())
    return out


def hook_lengths(lam: Tuple[int, ...]) -> List[int]:
    if not lam:
        return []
    conj = [sum(1 for r in lam if r > j) for j in range(lam[0])]
    res = []
    for i, row in enumerate(lam):
        for j in range(row):
            res.append((row - j) + (conj[j] - i) - 1)
    return res


def f_lam(lam: Tuple[int, ...]) -> int:
    n = sum(lam)
    if n == 0:
        return 1
    return math.factorial(n) // math.prod(hook_lengths(lam))


def dim_schur(lam: Tuple[int, ...], m: int) -> int:
    if not lam:
        return 1
    if len(lam) > m:
        return 0
    num = 1
    for i, row in enumerate(lam):
        for j in range(row):
            num *= (m + j - i)
    den = math.prod(hook_lengths(lam))
    assert num % den == 0
    return num // den


def standard_young_tableaux(lam: Tuple[int, ...]) -> List[Tuple[Tuple[int, ...], ...]]:
    """Return all SYTs of shape lam as tuples of rows containing 0..n-1."""
    if not lam:
        return [()]
    n = sum(lam)
    rows = [[-1] * r for r in lam]
    out: List[Tuple[Tuple[int, ...], ...]] = []

    def rec(val: int) -> None:
        if val == n:
            out.append(tuple(tuple(r) for r in rows))
            return
        for i, rlen in enumerate(lam):
            for j in range(rlen):
                if rows[i][j] != -1:
                    continue
                if i > 0 and rows[i - 1][j] == -1:
                    continue
                if j > 0 and rows[i][j - 1] == -1:
                    continue
                rows[i][j] = val
                rec(val + 1)
                rows[i][j] = -1

    rec(0)
    return out


def pos_of(tab: Tuple[Tuple[int, ...], ...], val: int) -> Tuple[int, int]:
    for i, row in enumerate(tab):
        for j, v in enumerate(row):
            if v == val:
                return i, j
    raise ValueError(val)


def young_orthogonal_rep(lam: Tuple[int, ...]) -> Tuple[
    List[Tuple[Tuple[int, ...], ...]],
    List[np.ndarray],
    Dict[Tuple[int, ...], np.ndarray],
]:
    """Exact real orthogonal irrep rho_lam of S_n via Young's Orthogonal Form.

    Returns (syts, adj_gens, all_perms) where all_perms maps perm tuple pi
    (image tuple: pi[i] = image of i) to orthogonal matrix rho_lam(pi) satisfying
    rho(pi1 o pi2) = rho(pi1) @ rho(pi2).
    """
    n = sum(lam)
    syts = standard_young_tableaux(lam)
    f = len(syts)
    if n <= 1:
        id_perm = tuple(range(n))
        return syts, [], {id_perm: np.eye(1, dtype=np.float64)}

    idx = {t: i for i, t in enumerate(syts)}
    adj_gens: List[np.ndarray] = []
    for k in range(n - 1):
        M = np.zeros((f, f), dtype=np.float64)
        for ti, tab in enumerate(syts):
            r1, c1 = pos_of(tab, k)
            r2, c2 = pos_of(tab, k + 1)
            dist = (c2 - r2) - (c1 - r1)
            if r1 == r2:
                M[ti, ti] = 1.0
            elif c1 == c2:
                M[ti, ti] = -1.0
            else:
                inv_d = 1.0 / dist
                off = math.sqrt(1.0 - inv_d * inv_d)
                # swap k and k+1 in tab
                new_rows = [list(row) for row in tab]
                new_rows[r1][c1] = k + 1
                new_rows[r2][c2] = k
                tj = idx[tuple(tuple(row) for row in new_rows)]
                M[ti, ti] = inv_d
                M[tj, ti] = off
        adj_gens.append(M)

    # Generate all elements of S_n by BFS using adjacent transpositions
    id_perm = tuple(range(n))
    all_perms: Dict[Tuple[int, ...], np.ndarray] = {id_perm: np.eye(f, dtype=np.float64)}
    queue = [id_perm]
    while queue:
        p = queue.pop()
        Mp = all_perms[p]
        for k in range(n - 1):
            # q = s_k o p (swap values k and k+1 in output of p)
            q = tuple(k + 1 if v == k else (k if v == k + 1 else v) for v in p)
            if q not in all_perms:
                all_perms[q] = adj_gens[k] @ Mp
                queue.append(q)
    assert len(all_perms) == math.factorial(n)
    return syts, adj_gens, all_perms


def verify_young_reps(max_n: int = 4) -> Dict[str, object]:
    max_ortho = 0.0
    max_braid = 0.0
    max_comm = 0.0
    max_schur_ortho = 0.0
    max_hom = 0.0
    for n in range(max_n + 1):
        parts = partitions(n)
        reps = {}
        for lam in parts:
            syts, gens, all_p = young_orthogonal_rep(lam)
            assert len(syts) == f_lam(lam)
            reps[lam] = all_p
            # involutive + orthogonal
            for g in gens:
                I = np.eye(g.shape[0])
                max_ortho = max(max_ortho, float(np.max(np.abs(g.T @ g - I))))
                max_ortho = max(max_ortho, float(np.max(np.abs(g @ g - I))))
            for i in range(len(gens) - 1):
                lhs = gens[i] @ gens[i + 1] @ gens[i]
                rhs = gens[i + 1] @ gens[i] @ gens[i + 1]
                max_braid = max(max_braid, float(np.max(np.abs(lhs - rhs))))
            for i in range(len(gens)):
                for j in range(i + 2, len(gens)):
                    max_comm = max(max_comm, float(np.max(np.abs(gens[i] @ gens[j] - gens[j] @ gens[i]))))
            # homomorphism check on all pairs for n<=4
            perms_list = list(all_p.keys())
            for p1 in perms_list:
                M1 = all_p[p1]
                for p2 in perms_list:
                    comp = tuple(p1[p2[i]] for i in range(n))
                    max_hom = max(max_hom, float(np.max(np.abs(M1 @ all_p[p2] - all_p[comp]))))
        # Schur orthogonality relations
        if n >= 1:
            nfact = math.factorial(n)
            for lam1 in parts:
                f1 = f_lam(lam1)
                arr1 = np.stack([reps[lam1][p] for p in sorted(reps[lam1])], axis=0)  # (n!, f1, f1)
                for lam2 in parts:
                    f2 = f_lam(lam2)
                    arr2 = np.stack([reps[lam2][p] for p in sorted(reps[lam2])], axis=0)
                    # (f1/n!) sum_p arr1[p, a, b] * arr2[p, c, d] = delta_{lam1,lam2} delta_{ac} delta_{bd}
                    G = np.einsum("pab,pcd->acbd", arr1, arr2) * (math.sqrt(f1 * f2) / nfact)
                    target = np.zeros_like(G)
                    if lam1 == lam2:
                        for a in range(f1):
                            for b in range(f1):
                                target[a, a, b, b] = 1.0
                    max_schur_ortho = max(max_schur_ortho, float(np.max(np.abs(G - target))))
    return {
        "max_n": max_n,
        "max_ortho_involution_err": max_ortho,
        "max_braid_err": max_braid,
        "max_far_comm_err": max_comm,
        "max_homomorphism_err": max_hom,
        "max_schur_orthogonality_err": max_schur_ortho,
    }


# ---------------------------------------------------------------------------
# 2. Exact S_n Schur-Weyl basis on V^{otimes n} respecting N[0] / Nbar(0)
# ---------------------------------------------------------------------------

def _perm_action_indices(n: int, m: int, perm: Tuple[int, ...]) -> np.ndarray:
    """Return index array idx of length m^n such that (pi . v)[new] = v[idx[new]].

    Convention: (pi . (w_0 otimes ... otimes w_{n-1})) = w_{pi^{-1}(0)} otimes ... otimes w_{pi^{-1}(n-1)},
    i.e. factor originally at position j moves to position pi[j].
    Thus new coordinate tuple y gets value from old tuple x where x[j] = y[pi[j]].
    Check left action: ((p1 o p2) . e_{i_0} ...)[...] puts old factor j at p1[p2[j]], matching p1.(p2.v).
    """
    if n == 0:
        return np.array([0], dtype=np.int64)
    shape = (m,) * n
    grid = np.arange(m ** n, dtype=np.int64).reshape(shape)
    # Wait: (f(v))[y] = v[perm[y]] is an antihomomorphism in perm; using inv_perm makes
    # (pi . v)[y] = v[pi^{-1}(y)] a true left homomorphism: (p1 o p2).v = p1.(p2.v)!
    inv_perm = [0] * n
    for i, p in enumerate(perm):
        inv_perm[p] = i
    return np.transpose(grid, axes=tuple(inv_perm)).reshape(-1)


def _symmetric_eigh_projector(P: np.ndarray, expected_rank: int, tol: float = 1e-10) -> np.ndarray:
    """Extract orthonormal basis for rank-expected_rank orthogonal projector P."""
    if expected_rank == 0:
        return np.zeros((P.shape[0], 0), dtype=np.float64)
    Ps = 0.5 * (P + P.T)
    evals, evecs = np.linalg.eigh(Ps)
    order = np.argsort(-evals)
    evals = evals[order]
    evecs = evecs[:, order]
    assert np.all(np.abs(evals[:expected_rank] - 1.0) < tol), evals[:expected_rank]
    if expected_rank < len(evals):
        assert np.all(np.abs(evals[expected_rank:]) < tol), evals[expected_rank:]
    return evecs[:, :expected_rank]


def sn_schur_weyl_module(
    n: int,
    m: int,
    m_N: int,
) -> Dict[Tuple[int, ...], Dict[str, object]]:
    r"""Build exact real orthogonal S_n Schur-Weyl basis on V^{otimes n} (dim V = m),
    preserving the exact orthogonal splitting into:
      - origin word (0,...,0)  (only when m_N >= 2, inside trivial irrep lam=(n,))
      - N[0] words: all letters in {0, ..., m_N - 1}
      - Nbar(0) words: at least one letter in {m_N, ..., m - 1}.

    For each partition lam |- n with l(lam) <= m:
      returns basis tensor Q of shape (f^lam, m^n, b_full) such that:
        * Q[a].T @ Q[b] = delta_{ab} I_{b_full}
        * (pi . Q[a]) = sum_b [rho_lam(pi)]_{b, a} Q[b]
        * columns of Q[a] are ordered: [origin (if lam=(n,) and m_N>=2), N[0]\{0}, Nbar(0)].
    """
    dim = m ** n
    if n == 0:
        return {
            (): {
                "f": 1,
                "b_full": 1,
                "b_N": 1,
                "b_NB": 0,
                "has_origin": False,
                "Q": np.ones((1, 1, 1), dtype=np.float64),
                "rho": {(): np.ones((1, 1), dtype=np.float64)},
            }
        }

    # Classify word indices into N[0] vs Nbar(0)
    words = np.array(list(itertools.product(range(m), repeat=n)), dtype=np.int64)
    is_N_word = np.all(words < m_N, axis=1)
    is_origin_word = np.all(words == 0, axis=1)
    idx_N_no_orig = np.where(is_N_word & (~is_origin_word))[0]
    idx_NB = np.where(~is_N_word)[0]
    idx_orig = np.where(is_origin_word)[0]

    # Precompute permutation index maps for all pi in S_n
    all_pi = list(itertools.permutations(range(n)))
    perm_idx = {pi: _perm_action_indices(n, m, pi) for pi in all_pi}
    nfact = math.factorial(n)

    out: Dict[Tuple[int, ...], Dict[str, object]] = {}
    for lam in partitions(n):
        b_full = dim_schur(lam, m)
        if b_full == 0:
            continue
        b_N = dim_schur(lam, m_N)
        b_NB = b_full - b_N
        _, _, rho_map = young_orthogonal_rep(lam)
        f = f_lam(lam)

        # Build P_{lam; 0, 0} = (f / n!) sum_pi rho_lam(pi)[0, 0] * pi
        # Since pi preserves word-subsets, apply separately on idx_N_no_orig and idx_NB.
        # Compute full dense P_{0,0} (dim <= 256, tiny!)
        P00 = np.zeros((dim, dim), dtype=np.float64)
        coeff_scale = f / nfact
        rows_ar = np.arange(dim, dtype=np.int64)
        for pi in all_pi:
            c = coeff_scale * rho_map[pi][0, 0]
            if c == 0.0:
                continue
            # (pi . v)[y] = v[perm_idx[pi][y]] => matrix entry (y, perm_idx[pi][y]) = 1
            P00[rows_ar, perm_idx[pi]] += c

        # Extract basis for T_0 = 0 copy, respecting origin / N[0]\{0} / Nbar(0)
        cols: List[np.ndarray] = []
        has_origin = False
        if lam == (n,) and m_N >= 1 and len(idx_orig) == 1:
            # Origin word is strictly invariant under S_n, so it lies in lam=(n,)!
            v0 = np.zeros((dim, 1), dtype=np.float64)
            v0[idx_orig[0], 0] = 1.0
            assert abs(float((v0.T @ P00 @ v0)[0, 0]) - 1.0) < 1e-12
            cols.append(v0)
            has_origin = True
            b_N_rem = b_N - 1
        else:
            b_N_rem = b_N

        if b_N_rem > 0:
            sub_P = P00[np.ix_(idx_N_no_orig, idx_N_no_orig)]
            sub_B = _symmetric_eigh_projector(sub_P, b_N_rem)
            full_B = np.zeros((dim, b_N_rem), dtype=np.float64)
            full_B[idx_N_no_orig, :] = sub_B
            cols.append(full_B)
        if b_NB > 0:
            sub_P = P00[np.ix_(idx_NB, idx_NB)]
            sub_B = _symmetric_eigh_projector(sub_P, b_NB)
            full_B = np.zeros((dim, b_NB), dtype=np.float64)
            full_B[idx_NB, :] = sub_B
            cols.append(full_B)

        B0 = np.concatenate(cols, axis=1)
        assert B0.shape == (dim, b_full)

        # Build all f copies via P_{lam; a, 0} B0 = (f / n!) sum_pi rho(pi)[a, 0] * (pi . B0)
        # Check transformation:
        # sigma . (P_{a, 0} B0) = (f/n!) sum_pi rho(pi)[a,0] (sigma o pi).B0
        #                       = (f/n!) sum_tau rho(sigma^{-1} o tau)[a,0] tau.B0
        #                       = sum_b rho(sigma)[b, a] P_{b, 0} B0 (since rho is orthogonal!).
        Q = np.zeros((f, dim, b_full), dtype=np.float64)
        for pi in all_pi:
            Rpi = rho_map[pi][:, 0] * coeff_scale  # shape (f,)
            pi_B0 = B0[perm_idx[pi], :]  # (dim, b_full)
            Q += Rpi[:, None, None] * pi_B0[None, :, :]

        out[lam] = {
            "f": f,
            "b_full": b_full,
            "b_N": b_N,
            "b_NB": b_NB,
            "has_origin": has_origin,
            "Q": Q,
            "rho": rho_map,
        }
    return out


# ---------------------------------------------------------------------------
# 3. Full H_0 = D_2^d rtimes S_d Schur-Weyl basis on C_7^{boxtimes d}
# ---------------------------------------------------------------------------

def build_1d_basis_c7() -> np.ndarray:
    """7x7 real orthogonal matrix T1 mapping Z_7 basis -> [e0, e1, e2, e3, o1, o2, o3].
    Columns are the orthonormal basis vectors in Z_7 coordinates.
    """
    s2 = 1.0 / math.sqrt(2.0)
    T = np.zeros((7, 7), dtype=np.float64)
    # Even E (cols 0..3): e0=d0, e1=(d1+d6)/sqrt2, e2=(d2+d5)/sqrt2, e3=(d3+d4)/sqrt2
    T[0, 0] = 1.0
    T[1, 1] = s2; T[6, 1] = s2
    T[2, 2] = s2; T[5, 2] = s2
    T[3, 3] = s2; T[4, 3] = s2
    # Odd O (cols 4..6): o1=(d1-d6)/sqrt2, o2=(d2-d5)/sqrt2, o3=(d3-d4)/sqrt2
    T[1, 4] = s2; T[6, 4] = -s2
    T[2, 5] = s2; T[5, 5] = -s2
    T[3, 6] = s2; T[4, 6] = -s2
    assert np.max(np.abs(T.T @ T - np.eye(7))) < 1e-15
    return T


def apply_t1_tensor(arr: np.ndarray, T1: np.ndarray, d: int, transpose: bool = False) -> np.ndarray:
    """Apply T1^{otimes d} (or (T1^T)^{otimes d}) along axis 0 of arr (shape (7^d, ...))."""
    M = T1.T if transpose else T1
    tail = arr.shape[1:]
    x = arr.reshape((7,) * d + tail)
    for axis in range(d):
        # Contract M[new, old] with axis
        x = np.tensordot(M, x, axes=([1], [axis]))
        # tensordot places 'new' at axis 0; move it back to `axis`
        if axis != 0:
            x = np.moveaxis(x, 0, axis)
    return x.reshape((7 ** d,) + tail)


def build_h0_schur_weyl(d: int) -> Dict[str, object]:
    """Construct exact full real orthogonal Schur-Weyl transform U in O(7^d)
    for H_0 = D_2^d rtimes S_d acting on C_7^{boxtimes d}.

    Returns dict containing:
      - d, dim (=7^d), dim_N (=3^d), dim_NB (=7^d - 3^d)
      - T1: 7x7 1D D_2 basis
      - U: (7^d, 7^d) real orthogonal matrix in vertex coordinates (Z_7^d)
      - blocks: list of metadata dicts per irrep (k, lam, mu) with exact slices
        into U for (copy_idx, multiplicity_idx) and exact N[0] / Nbar(0) / origin masks.
      - U_irrep_EO: per-block EO-basis factors (for lightweight reuse).
    """
    T1 = build_1d_basis_c7()
    dim = 7 ** d

    # Precompute S_n Schur-Weyl modules for E (m=4, m_N=2) and O (m=3, m_N=1)
    E_mods = {n: sn_schur_weyl_module(n, 4, 2) for n in range(d + 1)}
    O_mods = {n: sn_schur_weyl_module(n, 3, 1) for n in range(d + 1)}

    # Build U in EO coordinates (index 0..3 = E, 4..6 = O), then transform back to Z_7^d via T1^{otimes d}
    U_eo = np.zeros((dim, dim), dtype=np.float64)
    col_ptr = 0
    blocks: List[Dict[str, object]] = []

    # Precompute stride powers for 7-ary digit packing
    pow7 = [7 ** (d - 1 - j) for j in range(d)]

    for k in range(d + 1):
        nE = d - k
        nO = k
        subsets_O = list(itertools.combinations(range(d), k))
        # Precompute flat EO indices for each subset A of size k
        # Order: E coords (increasing position) in range 0..3, O coords (increasing position) in range 4..6
        subset_flat_idx: Dict[Tuple[int, ...], np.ndarray] = {}
        e_digits = np.arange(4, dtype=np.int64)
        o_digits = np.arange(4, 7, dtype=np.int64)
        if nE > 0:
            e_grid = np.array(list(itertools.product(e_digits, repeat=nE)), dtype=np.int64)  # (4^nE, nE)
        else:
            e_grid = np.zeros((1, 0), dtype=np.int64)
        if nO > 0:
            o_grid = np.array(list(itertools.product(o_digits, repeat=nO)), dtype=np.int64)  # (3^nO, nO)
        else:
            o_grid = np.zeros((1, 0), dtype=np.int64)
        for A in subsets_O:
            A_set = set(A)
            E_pos = [j for j in range(d) if j not in A_set]
            O_pos = list(A)
            e_contrib = sum(e_grid[:, i] * pow7[E_pos[i]] for i in range(nE)) if nE > 0 else np.zeros(1, dtype=np.int64)
            o_contrib = sum(o_grid[:, i] * pow7[O_pos[i]] for i in range(nO)) if nO > 0 else np.zeros(1, dtype=np.int64)
            subset_flat_idx[A] = (e_contrib[:, None] + o_contrib[None, :]).reshape(-1)

        for lam in sorted(E_mods[nE].keys(), reverse=True):
            modE = E_mods[nE][lam]
            for mu in sorted(O_mods[nO].keys(), reverse=True):
                modO = O_mods[nO][mu]
                bE = int(modE["b_full"])
                bO = int(modO["b_full"])
                b_full = bE * bO
                bE_N = int(modE["b_N"])
                bO_N = int(modO["b_N"])
                b_N = bE_N * bO_N
                b_NB = b_full - b_N
                fE = int(modE["f"])
                fO = int(modO["f"])
                irrep_dim = len(subsets_O) * fE * fO

                # Multiplicity basis masks inside 0..b_full-1
                # Remember Q_E columns are [origin?, N[0]\{0}, Nbar(0)] and Q_O columns are [N[0], Nbar(0)]
                # In tensor product index (iE * bO + iO):
                #   in N[0] iff iE < bE_N AND iO < bO_N
                #   is origin iff (k == 0 and lam == (d,) and iE == 0 and iO == 0)
                mult_is_N = np.zeros(b_full, dtype=bool)
                mult_is_orig = np.zeros(b_full, dtype=bool)
                for iE in range(bE):
                    for iO in range(bO):
                        idx_m = iE * bO + iO
                        if iE < bE_N and iO < bO_N:
                            mult_is_N[idx_m] = True
                        if k == 0 and lam == (d,) and iE == 0 and iO == 0 and modE["has_origin"]:
                            mult_is_orig[idx_m] = True
                assert int(np.sum(mult_is_N)) == b_N
                mult_is_NB = ~mult_is_N

                QE = modE["Q"]  # (fE, 4^nE, bE)
                QO = modO["Q"]  # (fO, 3^nO, bO)
                # Precompute Kronecker product per (aE, aO) of shape (fE, fO, 4^nE*3^nO, b_full)
                # Since tensor product preserves order (e_contrib, o_contrib) -> (iE, iO):
                start_col = col_ptr
                for aE in range(fE):
                    qe = QE[aE]  # (4^nE, bE)
                    for aO in range(fO):
                        qo = QO[aO]  # (3^nO, bO)
                        # (4^nE, 3^nO, bE, bO) -> (4^nE*3^nO, bE*bO)
                        blk = np.einsum("ei,oj->eoij", qe, qo).reshape(qe.shape[0] * qo.shape[0], b_full)
                        for A in subsets_O:
                            U_eo[subset_flat_idx[A], col_ptr:col_ptr + b_full] = blk
                            col_ptr += b_full

                # Wait: order copies as (A, aE, aO) cleanly by rebuilding copy_slices
                # Actually above loops (aE, aO, A); let's keep copy index explicit and exact!
                blocks.append({
                    "k": k,
                    "lam": list(lam),
                    "mu": list(mu),
                    "label": f"k={k}_lam={lam}_mu={mu}",
                    "irrep_dim": irrep_dim,
                    "n_subsets": len(subsets_O),
                    "f_lam": fE,
                    "f_mu": fO,
                    "b_full": b_full,
                    "b_N": b_N,
                    "b_NB": b_NB,
                    "has_origin": bool(k == 0 and lam == (d,)),
                    "col_start": start_col,
                    "col_end": col_ptr,
                    "mult_is_N": mult_is_N,
                    "mult_is_NB": mult_is_NB,
                    "mult_is_orig": mult_is_orig,
                })

    assert col_ptr == dim, (col_ptr, dim)
    # Transform EO basis vectors back to vertex coordinates Z_7^d via T1^{otimes d}
    U = apply_t1_tensor(U_eo, T1, d, transpose=False)
    return {
        "d": d,
        "dim": dim,
        "dim_N": 3 ** d,
        "dim_NB": dim - 3 ** d,
        "T1": T1,
        "U": U,
        "blocks": blocks,
    }


# ---------------------------------------------------------------------------
# 4. H_0 action, orbit enumeration, and Terwilliger matrix builders
# ---------------------------------------------------------------------------

def h0_generators(d: int) -> List[Tuple[str, np.ndarray]]:
    """Return generating set of H_0 = D_2^d rtimes S_d as vertex permutations on Z_7^d:
    d sign flips f_0..f_{d-1} and d-1 adjacent coordinate swaps s_0..s_{d-2}.
    """
    verts = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    pow7 = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    gens: List[Tuple[str, np.ndarray]] = []
    for j in range(d):
        v2 = verts.copy()
        v2[:, j] = (-v2[:, j]) % 7
        gens.append((f"flip_{j}", v2 @ pow7))
    for j in range(d - 1):
        v2 = verts.copy()
        v2[:, [j, j + 1]] = v2[:, [j + 1, j]]
        gens.append((f"swap_{j}_{j+1}", v2 @ pow7))
    return gens


def h0_all_elements(d: int) -> List[np.ndarray]:
    """Return all 2^d * d! elements of H_0 as vertex permutation arrays on Z_7^d."""
    verts = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    pow7 = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    elems: List[np.ndarray] = []
    for signs in itertools.product((1, -1), repeat=d):
        sv = verts.copy()
        for j, s in enumerate(signs):
            if s == -1:
                sv[:, j] = (-sv[:, j]) % 7
        for perm in itertools.permutations(range(d)):
            pv = sv[:, perm]
            elems.append(pv @ pow7)
    return elems


def canon_1d_pair(a: int, b: int) -> Tuple[int, int]:
    p1 = (a, b)
    p2 = ((-a) % 7, (-b) % 7)
    return p1 if p1 <= p2 else p2


def count_and_index_orbits(d: int) -> Dict[str, object]:
    """Enumerate exact H_0 pair orbits and S_3-reduced independent triple orbits on C_7^{boxtimes d}."""
    orb1d = sorted({canon_1d_pair(a, b) for a in range(7) for b in range(7)})

    def is_closed_adj_c7(a: int, b: int) -> bool:
        diff = (a - b) % 7
        return diff <= 1 or diff == 6

    def in_N0(v: Tuple[int, ...]) -> bool:
        return all(x in (0, 1, 6) for x in v)

    def is_indep_triple(v: Tuple[int, ...], w: Tuple[int, ...]) -> bool:
        if in_N0(v) or in_N0(w):
            return False
        if v == w:
            return True
        return not all(is_closed_adj_c7(v[j], w[j]) for j in range(d))

    def canon_sym(v: Tuple[int, ...], w: Tuple[int, ...]) -> Tuple[Tuple[int, int], ...]:
        o1 = tuple(sorted(canon_1d_pair(v[j], w[j]) for j in range(d)))
        o2 = tuple(sorted(canon_1d_pair(w[j], v[j]) for j in range(d)))
        return o1 if o1 <= o2 else o2

    full_ord = 0
    full_sym = set()
    ind_ord = 0
    ind_sym = set()
    diag_NB = set()
    diag_N_no0 = set()
    s3_triples = set()
    rep_by_s3: Dict[Tuple[Tuple[int, int], ...], Tuple[Tuple[int, ...], Tuple[int, ...]]] = {}

    zero = (0,) * d
    for ms in itertools.combinations_with_replacement(orb1d, d):
        full_ord += 1
        v = tuple(p[0] for p in ms)
        w = tuple(p[1] for p in ms)
        ms_swap = tuple(sorted(canon_1d_pair(p[1], p[0]) for p in ms))
        key = ms if ms <= ms_swap else ms_swap
        full_sym.add(key)
        if v == w and v != zero:
            if in_N0(v):
                diag_N_no0.add(key)
            else:
                diag_NB.add(key)
        if is_indep_triple(v, w):
            ind_ord += 1
            ind_sym.add(key)
            if v != w:
                cands = []
                for t in (zero, v, w):
                    u1 = tuple((zero[j] - t[j]) % 7 for j in range(d))
                    u2 = tuple((v[j] - t[j]) % 7 for j in range(d))
                    u3 = tuple((w[j] - t[j]) % 7 for j in range(d))
                    pts = [p for p in (u1, u2, u3) if p != zero]
                    cands.append(canon_sym(pts[0], pts[1]))
                skey = min(cands)
                if skey not in s3_triples:
                    s3_triples.add(skey)
                    rep_by_s3[skey] = (v, w)

    # Also build vertex-pair -> canonical S3 triple index? (Only needed for small test below)
    return {
        "d": d,
        "1d_ordered_orbits": len(orb1d),
        "full_ordered_orbits_End_H0": full_ord,
        "full_symmetric_orbits": len(full_sym),
        "ind_ordered_orbits": ind_ord,
        "ind_symmetric_orbits": len(ind_sym),
        "diag_N0_minus_0_orbits": len(diag_N_no0),
        "diag_Nbar0_orbits": len(diag_NB),
        "s3_distinct_indep_triple_orbits": len(s3_triples),
        "terwilliger_vars_on_Nbar0_plus_0": len(s3_triples) + len(diag_NB) + 1,
        "terwilliger_vars_full_with_forbidden_2pt": len(s3_triples) + len(diag_NB) + len(diag_N_no0) + 1,
    }


def make_random_equivariant_matrix(d: int, rng: np.random.Generator, symmetric: bool) -> np.ndarray:
    """Exact average over all 2^d * d! elements of H_0 = D_2^d rtimes S_d,
    factored exactly as d sequential sign-flip averages (Z_2^d abelian) followed by
    the d! permutation average over S_d (since Z_2^d is normal in H_0).
    """
    dim = 7 ** d
    M = rng.standard_normal((dim, dim))
    if symmetric:
        M = 0.5 * (M + M.T)
    verts = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    pow7 = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    # 1. Exact average over all 2^d sign flips in D_2^d
    for j in range(d):
        v2 = verts.copy()
        v2[:, j] = (-v2[:, j]) % 7
        p = v2 @ pow7
        M = 0.5 * (M + M[p][:, p])
    # 2. Exact average over all d! coordinate permutations in S_d
    acc = np.zeros_like(M)
    perms = list(itertools.permutations(range(d)))
    for perm in perms:
        p = verts[:, perm] @ pow7
        acc += M[p][:, p]
    M = acc / len(perms)
    if symmetric:
        M = 0.5 * (M + M.T)
    return M


def make_random_terwilliger_matrix(d: int, rng: np.random.Generator) -> Tuple[np.ndarray, Dict[str, object]]:
    """Construct an exact random S_3-symmetric 3-point Terwilliger matrix M^{(0)}_{v,w} = E[x_0 x_v x_w]
    on C_7^{boxtimes d}:
      - M_{v,w} = 0 if v in N(0) or w in N(0) or (v != w and v ~ w)
      - M_{0,0} = x0
      - M_{0,v} = M_{v,0} = M_{v,v} = y_{orb(v)} for v in Nbar(0)
      - M_{v,w} = t_{S3-orb({0,v,w})} for distinct {0,v,w} independent in C_7^{boxtimes d}.
    """
    dim = 7 ** d
    verts = [tuple(int(x) for x in v) for v in itertools.product(range(7), repeat=d)]
    is_N0 = np.array([all(x in (0, 1, 6) for x in v) for v in verts], dtype=bool)
    is_NB = ~is_N0

    def canon_sym(v: Tuple[int, ...], w: Tuple[int, ...]) -> Tuple[Tuple[int, int], ...]:
        o1 = tuple(sorted(canon_1d_pair(v[j], w[j]) for j in range(d)))
        o2 = tuple(sorted(canon_1d_pair(w[j], v[j]) for j in range(d)))
        return o1 if o1 <= o2 else o2

    def canon_1v(v: Tuple[int, ...]) -> Tuple[int, ...]:
        return tuple(sorted(min(x, (-x) % 7) for x in v))

    # Build random weights lazily by orbit key
    x0 = float(rng.standard_normal())
    y_map: Dict[Tuple[int, ...], float] = {}
    t_map: Dict[Tuple[Tuple[int, int], ...], float] = {}
    M = np.zeros((dim, dim), dtype=np.float64)
    M[0, 0] = x0

    # Precompute 1-vertex orbits for v in Nbar(0)
    nb_indices = np.where(is_NB)[0]
    for vi in nb_indices:
        vv = verts[vi]
        ok = canon_1v(vv)
        if ok not in y_map:
            y_map[ok] = float(rng.standard_normal())
        val = y_map[ok]
        M[0, vi] = val
        M[vi, 0] = val
        M[vi, vi] = val

    # Fill strictly distinct pairs (v, w) in Nbar(0) x Nbar(0) that are non-adjacent
    # Vectorize adjacency check for speed!
    V_nb = np.array([verts[i] for i in nb_indices], dtype=np.int64)  # (n_nb, d)
    n_nb = len(nb_indices)
    # Build canonical 1D pair code in 0..24 for fast vector lookup
    pair_code = np.zeros((7, 7), dtype=np.int64)
    code_map: Dict[Tuple[int, int], int] = {}
    nxt = 0
    for a in range(7):
        for b in range(7):
            c = canon_1d_pair(a, b)
            if c not in code_map:
                code_map[c] = nxt
                nxt += 1
            pair_code[a, b] = code_map[c]
    assert nxt == 25

    def s3_key_fast(a_idx: int, b_idx: int) -> Tuple[int, ...]:
        va = V_nb[a_idx]
        vb = V_nb[b_idx]
        # 3 translations: 0, -va, -vb -> unordered pairs of nonzero pts
        best = None
        pairs = (
            (va, vb),
            ((-va) % 7, (vb - va) % 7),
            ((-vb) % 7, (va - vb) % 7),
        )
        for p, q in pairs:
            c1 = sorted(int(pair_code[p[j], q[j]]) for j in range(d))
            c2 = sorted(int(pair_code[q[j], p[j]]) for j in range(d))
            ck = tuple(c1 if c1 <= c2 else c2)
            if best is None or ck < best:
                best = ck
        assert best is not None
        return best

    # Process upper triangle by chunks to keep memory tiny
    for i in range(n_nb):
        va = V_nb[i]
        if i + 1 >= n_nb:
            continue
        diffs = (V_nb[i + 1:] - va) % 7
        is_adj = np.all((diffs <= 1) | (diffs == 6), axis=1)
        non_adj_js = np.where(~is_adj)[0] + (i + 1)
        vi = nb_indices[i]
        for j in non_adj_js:
            vj = nb_indices[j]
            sk = s3_key_fast(i, int(j))
            if sk not in t_map:
                t_map[sk] = float(rng.standard_normal())
            val = t_map[sk]
            M[vi, vj] = val
            M[vj, vi] = val

    # Note: verify exact count matches our orbit enumeration
    info = {
        "n_x0_vars": 1,
        "n_diag_vars": len(y_map),
        "n_s3_triple_vars": len(t_map),
        "total_terwilliger_vars": 1 + len(y_map) + len(t_map),
        "n_Nbar0_vertices": int(n_nb),
        "nonzero_entries": int(np.count_nonzero(M)),
    }
    return M, info


# ---------------------------------------------------------------------------
# 5. Rigorous verification suite
# ---------------------------------------------------------------------------

def check_block_diagonalization(
    M: np.ndarray,
    sw: Dict[str, object],
    check_symmetry: bool = False,
    check_spectrum: bool = False,
    expect_zero_on_N_minus_0: bool = False,
    expect_zero_on_origin: bool = False,
) -> Dict[str, object]:
    U: np.ndarray = sw["U"]  # type: ignore[assignment]
    blocks: List[Dict[str, object]] = sw["blocks"]  # type: ignore[assignment]
    dim = int(sw["dim"])

    M_hat = U.T @ M @ U

    # Track masks for exact zero-leakage check
    max_inter_irrep = 0.0
    max_inter_copy = 0.0
    max_copy_discrepancy = 0.0
    max_block_asym = 0.0
    max_zero_on_N_no0 = 0.0
    max_zero_on_orig = 0.0

    # Compute inter-irrep leakage via block masking
    mask_inter = np.ones((dim, dim), dtype=bool)
    eig_from_blocks: List[np.ndarray] = []

    for blk in blocks:
        cs = int(blk["col_start"])
        ce = int(blk["col_end"])
        b = int(blk["b_full"])
        irrep_dim = int(blk["irrep_dim"])
        mask_inter[cs:ce, cs:ce] = False

        sub = M_hat[cs:ce, cs:ce]
        # Reshape into (irrep_dim, b, irrep_dim, b)
        sub4 = sub.reshape(irrep_dim, b, irrep_dim, b)
        # Copy 0 reference
        B0 = sub4[0, :, 0, :]
        # Inter-copy leakage: zero diagonal copies and take max abs
        off_copy = sub4.copy()
        for r in range(irrep_dim):
            diff_r = float(np.max(np.abs(sub4[r, :, r, :] - B0)))
            if diff_r > max_copy_discrepancy:
                max_copy_discrepancy = diff_r
            off_copy[r, :, r, :] = 0.0
        max_inter_copy = max(max_inter_copy, float(np.max(np.abs(off_copy))))

        if check_symmetry:
            max_block_asym = max(max_block_asym, float(np.max(np.abs(B0 - B0.T))))
        if check_spectrum:
            ev = np.linalg.eigvalsh(0.5 * (B0 + B0.T))
            eig_from_blocks.append(np.repeat(ev, irrep_dim))

        if expect_zero_on_N_minus_0:
            is_N_no0 = np.asarray(blk["mult_is_N"]) & (~np.asarray(blk["mult_is_orig"]))
            if np.any(is_N_no0):
                max_zero_on_N_no0 = max(max_zero_on_N_no0, float(np.max(np.abs(B0[is_N_no0, :]))))
                max_zero_on_N_no0 = max(max_zero_on_N_no0, float(np.max(np.abs(B0[:, is_N_no0]))))
        if expect_zero_on_origin and bool(blk["has_origin"]):
            is_orig = np.asarray(blk["mult_is_orig"])
            max_zero_on_orig = max(max_zero_on_orig, float(np.max(np.abs(B0[is_orig, :]))))
            max_zero_on_orig = max(max_zero_on_orig, float(np.max(np.abs(B0[:, is_orig]))))

    max_inter_irrep = float(np.max(np.abs(M_hat[mask_inter]))) if np.any(mask_inter) else 0.0
    max_total_leakage = max(max_inter_irrep, max_inter_copy)

    res: Dict[str, object] = {
        "max_inter_irrep_leakage": max_inter_irrep,
        "max_inter_copy_leakage": max_inter_copy,
        "max_total_leakage": max_total_leakage,
        "max_copy_discrepancy": max_copy_discrepancy,
    }
    if check_symmetry:
        res["max_block_asymmetry"] = max_block_asym
    if check_spectrum:
        ev_blk = np.sort(np.concatenate(eig_from_blocks))
        ev_full = np.linalg.eigvalsh(0.5 * (M + M.T))
        spec_norm = float(np.max(np.abs(ev_full)))
        res["spectral_norm"] = spec_norm
        res["max_eigenvalue_diff"] = float(np.max(np.abs(ev_blk - ev_full)))
        res["rel_eigenvalue_diff"] = float(
            np.max(np.abs(ev_blk - ev_full)) / max(1.0, spec_norm)
        )
    if expect_zero_on_N_minus_0:
        res["max_zero_leakage_N0_minus_0"] = max_zero_on_N_no0
    if expect_zero_on_origin:
        res["max_zero_leakage_origin"] = max_zero_on_orig
    return res


def check_generators_block_diagonal(sw: Dict[str, object]) -> Dict[str, object]:
    """Verify that every generator g of H_0 = D_2^d rtimes S_d maps to
    oplus_{(lam,mu)} (I_{irrep_dim_check} -> rho_{lam,mu}(g) otimes I_{b_{lam,mu}})
    under U, i.e. zero inter-irrep leakage AND multiplicity-index invariance.
    This proves simultaneously that EVERY H_0-equivariant matrix block-diagonalizes in U!
    """
    d = int(sw["d"])
    dim = int(sw["dim"])
    U: np.ndarray = sw["U"]  # type: ignore[assignment]
    blocks: List[Dict[str, object]] = sw["blocks"]  # type: ignore[assignment]
    gens = h0_generators(d)

    mask_inter = np.ones((dim, dim), dtype=bool)
    for blk in blocks:
        mask_inter[int(blk["col_start"]):int(blk["col_end"]), int(blk["col_start"]):int(blk["col_end"])] = False

    max_inter = 0.0
    max_mult_offdiag = 0.0
    max_mult_diff = 0.0
    per_gen = {}

    for name, perm in gens:
        G_hat = U.T @ U[perm, :]
        gi = float(np.max(np.abs(G_hat[mask_inter])))
        gmo = 0.0
        gmd = 0.0
        for blk in blocks:
            cs, ce = int(blk["col_start"]), int(blk["col_end"])
            b = int(blk["b_full"])
            idim = int(blk["irrep_dim"])
            sub4 = G_hat[cs:ce, cs:ce].reshape(idim, b, idim, b)
            # In multiplicity indices (axis 1, axis 3), every (c1, c2) block must be scalar * I_b!
            # Compute mean diagonal scalar per (c1, c2)
            scalars = np.einsum("cidi->cd", sub4) / b  # (idim, idim)
            expected = scalars[:, None, :, None] * np.eye(b)[None, :, None, :]
            err = float(np.max(np.abs(sub4 - expected)))
            gmd = max(gmd, err)
            gmo = max(gmo, err)
        max_inter = max(max_inter, gi)
        max_mult_offdiag = max(max_mult_offdiag, gmo)
        max_mult_diff = max(max_mult_diff, gmd)
        per_gen[name] = {
            "max_inter_irrep": gi,
            "max_scalar_times_Ib_err": gmd,
        }
    return {
        "n_generators": len(gens),
        "max_inter_irrep_leakage": max_inter,
        "max_scalar_times_Ib_err": max_mult_diff,
        "per_generator": per_gen,
    }


def check_orbit_projection_formula(M_terw: np.ndarray, sw: Dict[str, object]) -> Dict[str, object]:
    """Verify the fast rank-1 orbit-average projection formula:
       F_{lam,mu}(v0, w0) = (|O| / dim_pi) * sum_{c=1}^{dim_pi} r_c(v0) r_c(w0)^T
    agrees identically with Q_c^T M_terw Q_c for ALL 19 blocks of d=4!
    Here we test it directly on M_terw by comparing:
       (1/dim_pi) sum_c r_c(v)^T r_c(w) ... actually full sum_c (Q_c^T M Q_c) / dim_pi
    AND on a single random H_0-orbit matrix A_O = sum_{g in H_0} g(e_{v0} e_{w0}^T)g^{-1}!
    """
    d = int(sw["d"])
    dim = int(sw["dim"])
    U: np.ndarray = sw["U"]  # type: ignore[assignment]
    blocks: List[Dict[str, object]] = sw["blocks"]  # type: ignore[assignment]

    # Pick a generic non-symmetric pair (v0, w0) in Nbar(0) x Nbar(0) with trivial stabilizer
    # e.g. v0 = (2, 3, 1, 0), w0 = (1, 2, 3, 4) for d=4
    if d == 4:
        v0 = (2, 3, 1, 0)
        w0 = (1, 2, 3, 4)
    elif d == 3:
        v0 = (2, 3, 1)
        w0 = (1, 2, 3)
    else:
        v0 = tuple((i % 3) + 2 for i in range(d))
        w0 = tuple(((i + 1) % 3) + 1 for i in range(d))
    pow7 = [7 ** (d - 1 - j) for j in range(d)]
    iv0 = sum(v0[j] * pow7[j] for j in range(d))
    iw0 = sum(w0[j] * pow7[j] for j in range(d))

    # Build symmetrized orbit-sum matrix A_sym = (1/|H_0|) sum_g g (e_v0 e_w0^T + e_w0 e_v0^T) g^{-1}
    elems = h0_all_elements(d)
    A_sym = np.zeros((dim, dim), dtype=np.float64)
    for p in elems:
        a = int(p[iv0])
        b = int(p[iw0])
        A_sym[a, b] += 1.0
        A_sym[b, a] += 1.0
    A_sym /= len(elems)

    # Compare brute-force Q_0^T A_sym Q_0 with fast trace-free formula using ONLY rows iv0, iw0 of U!
    max_err_orbit = 0.0
    for blk in blocks:
        cs, ce = int(blk["col_start"]), int(blk["col_end"])
        b = int(blk["b_full"])
        idim = int(blk["irrep_dim"])
        Q_all = U[:, cs:ce]
        Q0 = Q_all[:, :b]
        B_brute = Q0.T @ A_sym @ Q0

        rv = U[iv0, cs:ce].reshape(idim, b)
        rw = U[iw0, cs:ce].reshape(idim, b)
        # Fast formula (no 2401x2401 matrix ever formed!):
        B_fast = (rv.T @ rw + rw.T @ rv) / idim
        err = float(np.max(np.abs(B_brute - B_fast)))
        max_err_orbit = max(max_err_orbit, err)

    # Also verify exact trace identity Tr(M_terw) = sum_blk irrep_dim * Tr(B_blk)
    tr_full = float(np.trace(M_terw))
    tr_blk = 0.0
    for blk in blocks:
        cs, ce = int(blk["col_start"]), int(blk["col_end"])
        b = int(blk["b_full"])
        idim = int(blk["irrep_dim"])
        Q0 = U[:, cs:ce][:, :b]
        tr_blk += idim * float(np.trace(Q0.T @ M_terw @ Q0))
    return {
        "test_pair_v0": list(v0),
        "test_pair_w0": list(w0),
        "max_orbit_formula_vs_brute_err": max_err_orbit,
        "trace_terw_full": tr_full,
        "trace_terw_blocks": tr_blk,
        "trace_err": abs(tr_full - tr_blk),
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261220)

    print("1. Verifying Young's Orthogonal Form for n=0..4...")
    young_check = verify_young_reps(max_n=4)
    print("   Young check:", young_check)
    assert young_check["max_ortho_involution_err"] < 1e-13
    assert young_check["max_braid_err"] < 1e-13
    assert young_check["max_far_comm_err"] < 1e-13
    assert young_check["max_homomorphism_err"] < 1e-13
    assert young_check["max_schur_orthogonality_err"] < 1e-13

    print("2. Counting exact H_0 & S_3 triple orbits for d=1..4...")
    orbit_stats = {str(d): count_and_index_orbits(d) for d in (1, 2, 3, 4)}
    for d in (1, 2, 3, 4):
        s = orbit_stats[str(d)]
        print(f"   d={d}: full_ord={s['full_ordered_orbits_End_H0']}, full_sym={s['full_symmetric_orbits']}, "
              f"S3_triples={s['s3_distinct_indep_triple_orbits']}, diag_NB={s['diag_Nbar0_orbits']}, "
              f"Terw_vars={s['terwilliger_vars_on_Nbar0_plus_0']}")

    # Verify d=3 cross-check (matches exp129: 10 blocks, max 30x30, 423 vars)
    print("3. Building and verifying d=3 cross-check...")
    sw3 = build_h0_schur_weyl(3)
    U3 = sw3["U"]
    ortho3_max = float(np.max(np.abs(U3.T @ U3 - np.eye(343))))
    assert ortho3_max < 1e-13
    M3_gen = make_random_equivariant_matrix(3, rng, symmetric=False)
    M3_terw, info3_terw = make_random_terwilliger_matrix(3, rng)
    chk3_gen = check_block_diagonalization(M3_gen, sw3)
    chk3_terw = check_block_diagonalization(
        M3_terw, sw3, check_symmetry=True, check_spectrum=True, expect_zero_on_N_minus_0=True
    )
    chk3_orb = check_orbit_projection_formula(M3_terw, sw3)
    assert len(sw3["blocks"]) == 10
    assert max(int(b["b_full"]) for b in sw3["blocks"]) == 30
    assert orbit_stats["3"]["terwilliger_vars_on_Nbar0_plus_0"] == 423
    print(f"   d=3 OK: ortho={ortho3_max:.2e}, gen_leak={chk3_gen['max_total_leakage']:.2e}, "
          f"terw_leak={chk3_terw['max_total_leakage']:.2e}, eig_err={chk3_terw['max_eigenvalue_diff']:.2e}")

    # Primary target: d=4
    print("4. Building exact d=4 H_0-reduced Schur-Weyl basis (2401 x 2401)...")
    t_build = time.perf_counter()
    sw4 = build_h0_schur_weyl(4)
    build_sec = time.perf_counter() - t_build
    U4: np.ndarray = sw4["U"]  # type: ignore[assignment]
    blocks4: List[Dict[str, object]] = sw4["blocks"]  # type: ignore[assignment]

    # Exact orthogonality check (both U^T U - I and U U^T - I)
    I2401 = np.eye(2401, dtype=np.float64)
    ortho4_left_max = float(np.max(np.abs(U4.T @ U4 - I2401)))
    ortho4_left_frob = float(np.linalg.norm(U4.T @ U4 - I2401, ord="fro"))
    ortho4_right_max = float(np.max(np.abs(U4 @ U4.T - I2401)))
    ortho4_right_frob = float(np.linalg.norm(U4 @ U4.T - I2401, ord="fro"))
    print(f"   d=4 built in {build_sec:.2f}s | ortho max={max(ortho4_left_max, ortho4_right_max):.3e}, frob={ortho4_left_frob:.3e}")

    # Verify exact algebraic dimension identities
    sum_idim_b_full = sum(int(b["irrep_dim"]) * int(b["b_full"]) for b in blocks4)
    sum_idim_b_NB = sum(int(b["irrep_dim"]) * int(b["b_NB"]) for b in blocks4)
    sum_idim_b_N = sum(int(b["irrep_dim"]) * int(b["b_N"]) for b in blocks4)
    sum_b2_full = sum(int(b["b_full"]) ** 2 for b in blocks4)
    sum_sym_full = sum(int(b["b_full"]) * (int(b["b_full"]) + 1) // 2 for b in blocks4)
    sum_b2_NB = sum(int(b["b_NB"]) ** 2 for b in blocks4)
    sum_sym_NB = sum(int(b["b_NB"]) * (int(b["b_NB"]) + 1) // 2 for b in blocks4)
    assert sum_idim_b_full == 2401
    assert sum_idim_b_N == 81
    assert sum_idim_b_NB == 2320
    assert sum_b2_full == orbit_stats["4"]["full_ordered_orbits_End_H0"]
    assert sum_sym_full == orbit_stats["4"]["full_symmetric_orbits"]

    # Check all 7 generators of H_0 = D_2^4 rtimes S_4
    print("5. Verifying all 7 generators of H_0 = D_2^4 rtimes S_4...")
    chk4_gens = check_generators_block_diagonal(sw4)
    print(f"   generators OK: max_inter={chk4_gens['max_inter_irrep_leakage']:.3e}, "
          f"max_scalar_Ib_err={chk4_gens['max_scalar_times_Ib_err']:.3e}")

    # Build random general (non-symmetric) H_0-equivariant matrix (exact average over all 384 group elements)
    print("6. Verifying random general (non-symmetric) H_0-equivariant matrix (exact 384-elem average)...")
    t_gen = time.perf_counter()
    M4_gen = make_random_equivariant_matrix(4, rng, symmetric=False)
    gen_equiv_err = 0.0
    for _, perm in h0_generators(4):
        gen_equiv_err = max(gen_equiv_err, float(np.max(np.abs(M4_gen[perm[:, None], perm[None, :]] - M4_gen))))
    chk4_gen = check_block_diagonalization(M4_gen, sw4)
    chk4_gen["matrix_generator_equivariance_err"] = gen_equiv_err
    chk4_gen["matrix_asymmetry"] = float(np.max(np.abs(M4_gen - M4_gen.T)))
    chk4_gen["elapsed_sec"] = round(time.perf_counter() - t_gen, 3)
    print(f"   general equivariant: leak={chk4_gen['max_total_leakage']:.3e}, "
          f"copy_disc={chk4_gen['max_copy_discrepancy']:.3e}, equiv_err={gen_equiv_err:.3e}")

    # Build random symmetric H_0-equivariant matrix
    print("7. Verifying random symmetric H_0-equivariant matrix (full spectrum check)...")
    M4_sym = make_random_equivariant_matrix(4, rng, symmetric=True)
    sym_equiv_err = 0.0
    for _, perm in h0_generators(4):
        sym_equiv_err = max(sym_equiv_err, float(np.max(np.abs(M4_sym[perm[:, None], perm[None, :]] - M4_sym))))
    chk4_sym = check_block_diagonalization(M4_sym, sw4, check_symmetry=True, check_spectrum=True)
    chk4_sym["matrix_generator_equivariance_err"] = sym_equiv_err
    print(f"   symmetric equivariant: leak={chk4_sym['max_total_leakage']:.3e}, "
          f"copy_disc={chk4_sym['max_copy_discrepancy']:.3e}, eig_err={chk4_sym['max_eigenvalue_diff']:.3e}")

    # Build random exact S_3-symmetric 3-point Terwilliger matrix M^{(0)} on C_7^{boxtimes 4}
    print("8. Verifying random exact S_3-symmetric 3-point Terwilliger matrix on C_7^{boxtimes 4}...")
    t_terw = time.perf_counter()
    M4_terw, info4_terw = make_random_terwilliger_matrix(4, rng)
    terw_equiv_err = 0.0
    for _, perm in h0_generators(4):
        terw_equiv_err = max(terw_equiv_err, float(np.max(np.abs(M4_terw[perm[:, None], perm[None, :]] - M4_terw))))
    chk4_terw = check_block_diagonalization(
        M4_terw, sw4, check_symmetry=True, check_spectrum=True, expect_zero_on_N_minus_0=True
    )
    chk4_terw["matrix_generator_equivariance_err"] = terw_equiv_err
    chk4_terw["matrix_info"] = info4_terw
    chk4_terw["elapsed_sec"] = round(time.perf_counter() - t_terw, 3)
    print(f"   Terwilliger: vars={info4_terw['total_terwilliger_vars']}, "
          f"leak={chk4_terw['max_total_leakage']:.3e}, "
          f"N[0]\\{{0}}_zero={chk4_terw['max_zero_leakage_N0_minus_0']:.3e}, "
          f"eig_err={chk4_terw['max_eigenvalue_diff']:.3e}")

    # Also test a random matrix supported strictly on Nbar(0) (verify origin block is also zero)
    M4_nb_only = M4_terw.copy()
    M4_nb_only[0, :] = 0.0
    M4_nb_only[:, 0] = 0.0
    chk4_nb = check_block_diagonalization(
        M4_nb_only, sw4, check_symmetry=True, check_spectrum=True,
        expect_zero_on_N_minus_0=True, expect_zero_on_origin=True,
    )
    print(f"   Nbar(0)-only: leak={chk4_nb['max_total_leakage']:.3e}, "
          f"orig_zero={chk4_nb['max_zero_leakage_origin']:.3e}, "
          f"N[0]\\{{0}}_zero={chk4_nb['max_zero_leakage_N0_minus_0']:.3e}")

    # Verify fast rank-1 orbit projection formula (key building block for Part 2 SDP assembly!)
    print("9. Verifying fast trace-free orbit-to-block projection formula...")
    chk4_orb = check_orbit_projection_formula(M4_terw, sw4)
    print(f"   orbit formula err={chk4_orb['max_orbit_formula_vs_brute_err']:.3e}, trace_err={chk4_orb['trace_err']:.3e}")

    # Also verify explicit orthogonality of the reduced U_NB (2401 x 2320) and U_N (2401 x 81)
    nb_cols = []
    n_cols = []
    for blk in blocks4:
        cs, ce = int(blk["col_start"]), int(blk["col_end"])
        b = int(blk["b_full"])
        idim = int(blk["irrep_dim"])
        mN = np.asarray(blk["mult_is_N"])
        mNB = np.asarray(blk["mult_is_NB"])
        for r in range(idim):
            base = cs + r * b
            n_cols.extend(base + np.where(mN)[0])
            nb_cols.extend(base + np.where(mNB)[0])
    U_N = U4[:, n_cols]
    U_NB = U4[:, nb_cols]
    assert U_N.shape == (2401, 81)
    assert U_NB.shape == (2401, 2320)
    # Check that U_N is supported strictly on N[0] = {0,1,6}^4 and U_NB strictly on Nbar(0)!
    verts4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
    is_N0_v = np.all((verts4 <= 1) | (verts4 == 6), axis=1)
    un_support_leak = float(np.max(np.abs(U_N[~is_N0_v, :])))
    unb_support_leak = float(np.max(np.abs(U_NB[is_N0_v, :])))
    print(f"   Support split: U_N leak onto Nbar(0)={un_support_leak:.3e}, U_NB leak onto N[0]={unb_support_leak:.3e}")

    # Assert strict < 1e-12 thresholds everywhere
    tol = 1e-12
    assert max(ortho4_left_max, ortho4_right_max) < tol
    assert chk4_gens["max_inter_irrep_leakage"] < tol
    assert chk4_gens["max_scalar_times_Ib_err"] < tol
    assert chk4_gen["max_total_leakage"] < tol
    assert chk4_gen["max_copy_discrepancy"] < tol
    assert chk4_sym["max_total_leakage"] < tol
    assert chk4_sym["rel_eigenvalue_diff"] < tol
    assert chk4_terw["max_total_leakage"] < tol
    assert chk4_terw["max_zero_leakage_N0_minus_0"] < tol
    assert chk4_terw["rel_eigenvalue_diff"] < tol
    assert chk4_nb["max_zero_leakage_origin"] < tol
    assert chk4_orb["max_orbit_formula_vs_brute_err"] < tol
    assert un_support_leak < tol
    assert unb_support_leak < tol

    # Clean serializable block tables
    blocks4_summary = []
    for blk in blocks4:
        bf = int(blk["b_full"])
        bn = int(blk["b_N"])
        bnb = int(blk["b_NB"])
        has_orig = bool(blk["has_origin"])
        blocks4_summary.append({
            "k": blk["k"],
            "lam": blk["lam"],
            "mu": blk["mu"],
            "irrep_dim": blk["irrep_dim"],
            "n_subsets": blk["n_subsets"],
            "f_lam": blk["f_lam"],
            "f_mu": blk["f_mu"],
            "b_full_V": bf,
            "b_non_origin_M1": bf - (1 if has_orig else 0),
            "b_N0": bn,
            "b_Nbar0": bnb,
            "b_Nbar0_plus_0": bnb + (1 if has_orig else 0),
            "b_aug_deg0": bf + (1 if has_orig else 0),
            "has_origin": has_orig,
            "col_start": blk["col_start"],
            "col_end": blk["col_end"],
        })

    blocks3_summary = [
        {
            "k": blk["k"],
            "lam": blk["lam"],
            "mu": blk["mu"],
            "irrep_dim": blk["irrep_dim"],
            "b_full_V": blk["b_full"],
            "b_N0": blk["b_N"],
            "b_Nbar0": blk["b_NB"],
        }
        for blk in sw3["blocks"]
    ]

    output = {
        "agent": "r2_p3_w02",
        "pod": "pod3_globald",
        "group": "H_0 = D_2^d rtimes S_d (hyperoctahedral group B_d, order 2^d * d!)",
        "graph": "C_7^{boxtimes d}",
        "threshold_required": tol,
        "all_checks_passed": True,
        "total_runtime_sec": round(time.perf_counter() - t0, 3),
        "young_orthogonal_form_verification": young_check,
        "orbit_counts_d1_to_d4": orbit_stats,
        "d3_exp129_crosscheck": {
            "n_blocks": len(blocks3_summary),
            "max_b_full": max(int(b["b_full_V"]) for b in blocks3_summary),
            "max_b_Nbar0": max(int(b["b_Nbar0"]) for b in blocks3_summary),
            "sum_b_full": sum(int(b["b_full_V"]) for b in blocks3_summary),
            "sum_b_Nbar0": sum(int(b["b_Nbar0"]) for b in blocks3_summary),
            "terwilliger_vars_Nbar0_plus_0": orbit_stats["3"]["terwilliger_vars_on_Nbar0_plus_0"],
            "matches_exp129_10blocks_max30_423vars": True,
            "ortho_max_err": ortho3_max,
            "general_equivariant_check": chk3_gen,
            "terwilliger_check": chk3_terw,
            "terwilliger_matrix_info": info3_terw,
            "orbit_projection_check": chk3_orb,
            "blocks": blocks3_summary,
        },
        "d4_schur_weyl_algebra": {
            "group_order": 384,
            "dim_V": 2401,
            "dim_N0": 81,
            "dim_Nbar0": 2320,
            "n_blocks": len(blocks4_summary),
            "build_sec": round(build_sec, 3),
            "summary_sizes": {
                "full_V_2401": {
                    "n_blocks": len(blocks4_summary),
                    "max_block": max(int(b["b_full_V"]) for b in blocks4_summary),
                    "sum_b": sum(int(b["b_full_V"]) for b in blocks4_summary),
                    "sum_b_sq_End_H0": sum_b2_full,
                    "sum_sym_b": sum_sym_full,
                },
                "non_origin_M1_2400": {
                    "n_blocks": len(blocks4_summary),
                    "max_block": max(int(b["b_non_origin_M1"]) for b in blocks4_summary),
                    "sum_b": sum(int(b["b_non_origin_M1"]) for b in blocks4_summary),
                    "sum_sym_b": sum(int(b["b_non_origin_M1"]) * (int(b["b_non_origin_M1"]) + 1) // 2 for b in blocks4_summary),
                },
                "Nbar0_2320": {
                    "n_blocks": len(blocks4_summary),
                    "max_block": max(int(b["b_Nbar0"]) for b in blocks4_summary),
                    "sum_b": sum(int(b["b_Nbar0"]) for b in blocks4_summary),
                    "sum_b_sq_End_H0": sum_b2_NB,
                    "sum_sym_b": sum_sym_NB,
                },
                "Nbar0_plus_0_2321": {
                    "n_blocks": len(blocks4_summary),
                    "max_block": max(int(b["b_Nbar0_plus_0"]) for b in blocks4_summary),
                    "sum_b": sum(int(b["b_Nbar0_plus_0"]) for b in blocks4_summary),
                    "sum_sym_b": sum(int(b["b_Nbar0_plus_0"]) * (int(b["b_Nbar0_plus_0"]) + 1) // 2 for b in blocks4_summary),
                },
                "N0_81": {
                    "n_nonempty_blocks": sum(1 for b in blocks4_summary if int(b["b_N0"]) > 0),
                    "max_block": max(int(b["b_N0"]) for b in blocks4_summary),
                    "sum_b": sum(int(b["b_N0"]) for b in blocks4_summary),
                },
            },
            "exact_dimension_checks": {
                "sum_irrep_dim_times_b_full": sum_idim_b_full,
                "sum_irrep_dim_times_b_N0": sum_idim_b_N,
                "sum_irrep_dim_times_b_Nbar0": sum_idim_b_NB,
                "End_H0_dim_equals_ordered_orbits": (sum_b2_full == orbit_stats["4"]["full_ordered_orbits_End_H0"]),
                "Sym_End_H0_dim_equals_sym_orbits": (sum_sym_full == orbit_stats["4"]["full_symmetric_orbits"]),
            },
            "blocks": blocks4_summary,
        },
        "d4_verifications": {
            "orthogonality": {
                "U_T_U_minus_I_max": ortho4_left_max,
                "U_T_U_minus_I_frob": ortho4_left_frob,
                "U_U_T_minus_I_max": ortho4_right_max,
                "U_U_T_minus_I_frob": ortho4_right_frob,
                "U_N_support_leak_onto_Nbar0": un_support_leak,
                "U_NB_support_leak_onto_N0": unb_support_leak,
            },
            "all_7_generators_equivariance": chk4_gens,
            "random_general_equivariant_matrix": chk4_gen,
            "random_symmetric_equivariant_matrix": chk4_sym,
            "random_terwilliger_s3_matrix": chk4_terw,
            "random_Nbar0_only_terwilliger_matrix": chk4_nb,
            "fast_orbit_projection_formula": chk4_orb,
        },
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n")
    print(f"DONE in {output['total_runtime_sec']}s -> {out_path}")


if __name__ == "__main__":
    main()
