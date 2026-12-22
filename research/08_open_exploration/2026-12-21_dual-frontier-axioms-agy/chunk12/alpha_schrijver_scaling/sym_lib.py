#!/usr/bin/env python3
"""Exact Z_2 x G_0 Artin-Wedderburn + R-row Frobenius-isometric transform
for Chunk 12 (Team Alpha-Schrijver-Scaling-Law):
  - Goal A: 3-step graphs H_{u,v} = C_n^4 \\ (N[0] U N[u] U N[v]) on C_7^4 and C_5^4
  - Goal B: 2-step graphs H_u = C_7^5 \\ (N[0] U N[u]) under B_4 x Z_2 and S_5 x Z_2
  - Also supports C_n^d 2-step (d=2..5) for scaling law verification.

Every build checks exact Schur orthogonality (<1e-12), completeness, dimension
identity, orbit-size sums, round-trip inversion, Frobenius isometry, J_hat,
and brute-force adjacency consistency.
"""
from __future__ import annotations

import itertools
import math
import time
from typing import Callable

import numpy as np


def vartheta_cn(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def dist_cn(a: int, b: int, n: int) -> int:
    d = abs(a - b)
    return d if d <= n - d else n - d


def is_adj_cn(a: tuple[int, ...], b: tuple[int, ...], n: int) -> bool:
    if a == b:
        return False
    for x, y in zip(a, b):
        d = abs(x - y)
        if d > n - d:
            d = n - d
        if d > 1:
            return False
    return True


def pack_sym(M: np.ndarray) -> np.ndarray:
    m = M.shape[0]
    iu = np.triu_indices(m)
    v = M[iu].copy()
    v[iu[0] != iu[1]] *= math.sqrt(2.0)
    return v


def unpack_sym(v: np.ndarray, m: int) -> np.ndarray:
    M = np.zeros((m, m), dtype=np.float64)
    iu = np.triu_indices(m)
    vals = v.copy()
    vals[iu[0] != iu[1]] /= math.sqrt(2.0)
    M[iu] = vals
    M[(iu[1], iu[0])] = vals
    return M


def check_schur_orthogonality(group: list, irreps: list[tuple[str, int, dict]]) -> float:
    G = float(len(group))
    max_err = 0.0
    for _, d_ir, mats in irreps:
        for g in group:
            R = mats[g]
            assert R.shape == (d_ir, d_ir)
            err = float(np.max(np.abs(R.T @ R - np.eye(d_ir))))
            if err > max_err:
                max_err = err
    # Check homomorphism on identity and sample pairs (full check for |G| <= 120)
    if len(group) <= 120:
        for i, (n1, d1, m1) in enumerate(irreps):
            for j, (n2, d2, m2) in enumerate(irreps):
                A = np.stack([m1[g] for g in group], axis=0).reshape(len(group), d1 * d1)
                B = np.stack([m2[g] for g in group], axis=0).reshape(len(group), d2 * d2)
                C = (d1 / G) * (A.T @ B)
                target = np.eye(d1 * d1) if i == j else np.zeros((d1 * d1, d2 * d2))
                err = float(np.max(np.abs(C - target)))
                if err > max_err:
                    max_err = err
    else:
        # Still do exact Schur orthogonality using matrix multiply (fast: 384 rows!)
        stacked = [
            np.stack([m[g] for g in group], axis=0).reshape(len(group), d * d)
            for _, d, m in irreps
        ]
        for i, (_, d1, _) in enumerate(irreps):
            A = stacked[i]
            for j in range(i, len(irreps)):
                B = stacked[j]
                C = (d1 / G) * (A.T @ B)
                target = np.eye(d1 * d1) if i == j else np.zeros((d1 * d1, B.shape[1]))
                err = float(np.max(np.abs(C - target)))
                if err > max_err:
                    max_err = err
    assert sum(d * d for _, d, _ in irreps) == len(group), f"Sum d^2 != {len(group)}"
    assert max_err < 1e-11, f"Schur orthogonality failed: {max_err}"
    return max_err


def _perm_sgn(p: tuple[int, ...]) -> float:
    inv = 0
    k = len(p)
    for i in range(k):
        for j in range(i + 1, k):
            if p[i] > p[j]:
                inv += 1
    return -1.0 if inv % 2 else 1.0


def _perm_mat(p: tuple[int, ...]) -> np.ndarray:
    k = len(p)
    P = np.zeros((k, k), dtype=np.float64)
    for i in range(k):
        P[p[i], i] = 1.0
    return P


def _std_basis(k: int) -> np.ndarray:
    """Orthonormal basis Q of shape (k-1, k) for {x in R^k : sum x = 0}."""
    rows = []
    for r in range(1, k):
        v = np.zeros(k, dtype=np.float64)
        v[:r] = 1.0
        v[r] = -float(r)
        v /= math.sqrt(float(r * (r + 1)))
        rows.append(v)
    Q = np.stack(rows, axis=0)
    assert np.max(np.abs(Q @ Q.T - np.eye(k - 1))) < 1e-14
    return Q


def _s2_irreps():
    s2 = [(0, 1), (1, 0)]
    irreps = [
        ("triv", 1, {(0, 1): np.array([[1.0]]), (1, 0): np.array([[1.0]])}),
        ("sgn", 1, {(0, 1): np.array([[1.0]]), (1, 0): np.array([[-1.0]])}),
    ]
    check_schur_orthogonality(s2, irreps)
    return s2, irreps


def _z2_irreps():
    z2 = [1, -1]
    irreps = [
        ("+", 1, {1: np.array([[1.0]]), -1: np.array([[1.0]])}),
        ("-", 1, {1: np.array([[1.0]]), -1: np.array([[-1.0]])}),
    ]
    check_schur_orthogonality(z2, irreps)
    return z2, irreps


def _s3_irreps():
    s3 = list(itertools.permutations(range(3)))
    Q = _std_basis(3)
    irreps = [
        ("triv", 1, {p: np.array([[1.0]]) for p in s3}),
        ("sgn", 1, {p: np.array([[_perm_sgn(p)]]) for p in s3}),
        ("std", 2, {p: Q @ _perm_mat(p) @ Q.T for p in s3}),
    ]
    check_schur_orthogonality(s3, irreps)
    return s3, irreps


def _s4_irreps():
    s4 = list(itertools.permutations(range(4)))
    Q4 = _std_basis(4)
    pairings = [
        frozenset([frozenset([0, 1]), frozenset([2, 3])]),
        frozenset([frozenset([0, 2]), frozenset([1, 3])]),
        frozenset([frozenset([0, 3]), frozenset([1, 2])]),
    ]
    p_idx = {pr: i for i, pr in enumerate(pairings)}
    _, s3_irr = _s3_irreps()
    s3_std = s3_irr[2][2]

    def s4_to_s3(p):
        return tuple(p_idx[frozenset(frozenset(p[x] for x in pair) for pair in pr)] for pr in pairings)

    m_triv = {p: np.array([[1.0]]) for p in s4}
    m_sgn = {p: np.array([[_perm_sgn(p)]]) for p in s4}
    m_std = {p: Q4 @ _perm_mat(p) @ Q4.T for p in s4}
    m_std_sgn = {p: _perm_sgn(p) * m_std[p] for p in s4}
    m_22 = {p: s3_std[s4_to_s3(p)] for p in s4}
    irreps = [
        ("(4)", 1, m_triv),
        ("(1111)", 1, m_sgn),
        ("(22)", 2, m_22),
        ("(31)", 3, m_std),
        ("(211)", 3, m_std_sgn),
    ]
    check_schur_orthogonality(s4, irreps)
    return s4, irreps


def _exterior_square_mat(R: np.ndarray) -> np.ndarray:
    """Exact orthogonal matrix of Lambda^2(R) on orthonormal basis e_i ^ e_j (i < j)."""
    n = R.shape[0]
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = len(pairs)
    out = np.zeros((m, m), dtype=np.float64)
    for col, (c, d) in enumerate(pairs):
        for row, (a, b) in enumerate(pairs):
            out[row, col] = R[a, c] * R[b, d] - R[a, d] * R[b, c]
    return out


def _s5_irreps():
    """Exact real orthogonal irreps of S_5 (order 120):
    dims 1, 1, 4, 4, 5, 5, 6 (1+1+16+16+25+25+36 = 120).
    """
    s5 = list(itertools.permutations(range(5)))
    Q5 = _std_basis(5)
    m_triv = {p: np.array([[1.0]]) for p in s5}
    m_sgn = {p: np.array([[_perm_sgn(p)]]) for p in s5}
    m_std = {p: Q5 @ _perm_mat(p) @ Q5.T for p in s5}
    m_std_sgn = {p: _perm_sgn(p) * m_std[p] for p in s5}
    # (3,1,1): exterior square of 4D standard rep -> exact orthogonal 6D irrep!
    m_6 = {p: _exterior_square_mat(m_std[p]) for p in s5}
    # (3,2): 5D irrep inside the 10D permutation rep on 2-subsets of {0,1,2,3,4}.
    # 10D = (5) + (4,1) + (3,2). Build orthonormal basis Q10 (5 x 10) for orthogonal
    # complement of span({1_10} U {f_i(a,b) = (i in {a,b}) : sum c_i = 0}).
    subsets = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    sub_idx = {s: k for k, s in enumerate(subsets)}
    B_sub = np.zeros((10, 5), dtype=np.float64)
    for k, (a, b) in enumerate(subsets):
        B_sub[k, a] = 1.0
        B_sub[k, b] = 1.0
    # SVD gives exact orthonormal complement of the 5D column space of B_sub!
    U, _, _ = np.linalg.svd(B_sub, full_matrices=True)
    Q_32 = U[:, 5:].T  # (5, 10)
    assert np.max(np.abs(Q_32 @ Q_32.T - np.eye(5))) < 1e-14
    assert np.max(np.abs(Q_32 @ B_sub)) < 1e-14
    m_32 = {}
    for p in s5:
        P10 = np.zeros((10, 10), dtype=np.float64)
        for k, (a, b) in enumerate(subsets):
            na, nb = p[a], p[b]
            if na > nb:
                na, nb = nb, na
            P10[sub_idx[(na, nb)], k] = 1.0
        m_32[p] = Q_32 @ P10 @ Q_32.T
    m_221 = {p: _perm_sgn(p) * m_32[p] for p in s5}
    irreps = [
        ("(5)", 1, m_triv),
        ("(11111)", 1, m_sgn),
        ("(41)", 4, m_std),
        ("(2111)", 4, m_std_sgn),
        ("(32)", 5, m_32),
        ("(221)", 5, m_221),
        ("(311)", 6, m_6),
    ]
    check_schur_orthogonality(s5, irreps)
    return s5, irreps


def _b2_irreps():
    perms = list(itertools.permutations(range(2)))
    signs = list(itertools.product((1, -1), repeat=2))
    elems = [(s, p) for s in signs for p in perms]

    def sgn_p(p):
        return 1.0 if p == (0, 1) else -1.0

    def prod_s(s):
        return float(s[0] * s[1])

    def mat_2d(s, p):
        M = np.zeros((2, 2), dtype=np.float64)
        for i in range(2):
            M[p[i], i] = float(s[p[i]])
        return M

    irreps = [
        ("++", 1, {g: np.array([[1.0]]) for g in elems}),
        ("+-", 1, {g: np.array([[sgn_p(g[1])]]) for g in elems}),
        ("-+", 1, {g: np.array([[prod_s(g[0])]]) for g in elems}),
        ("--", 1, {g: np.array([[prod_s(g[0]) * sgn_p(g[1])]]) for g in elems}),
        ("std", 2, {g: mat_2d(g[0], g[1]) for g in elems}),
    ]
    check_schur_orthogonality(elems, irreps)
    return elems, irreps


def _b3_irreps():
    perms = list(itertools.permutations(range(3)))
    signs = list(itertools.product((1, -1), repeat=3))
    elems = [(s, p) for s in signs for p in perms]

    def prod_s(s):
        return float(s[0] * s[1] * s[2])

    def mat_3d(s, p):
        M = np.zeros((3, 3), dtype=np.float64)
        for i in range(3):
            M[p[i], i] = float(s[p[i]])
        return M

    _, s3_irr = _s3_irreps()
    irreps = [
        ("1_++", 1, {g: np.array([[1.0]]) for g in elems}),
        ("1_+-", 1, {g: np.array([[_perm_sgn(g[1])]]) for g in elems}),
        ("1_-+", 1, {g: np.array([[prod_s(g[0])]]) for g in elems}),
        ("1_--", 1, {g: np.array([[prod_s(g[0]) * _perm_sgn(g[1])]]) for g in elems}),
        ("2_+", 2, {g: s3_irr[2][2][g[1]] for g in elems}),
        ("2_-", 2, {g: prod_s(g[0]) * s3_irr[2][2][g[1]] for g in elems}),
        ("3_++", 3, {g: mat_3d(g[0], g[1]) for g in elems}),
        ("3_+-", 3, {g: _perm_sgn(g[1]) * mat_3d(g[0], g[1]) for g in elems}),
        ("3_-+", 3, {g: prod_s(g[0]) * mat_3d(g[0], g[1]) for g in elems}),
        ("3_--", 3, {g: prod_s(g[0]) * _perm_sgn(g[1]) * mat_3d(g[0], g[1]) for g in elems}),
    ]
    check_schur_orthogonality(elems, irreps)
    return elems, irreps


def _b4_irreps():
    """Exact real orthogonal irreps of B_4 = Z_2^4 |x S_4 (order 384).
    20 irreps indexed by bipartitions (alpha, beta) with |alpha|+|beta|=4:
      - (alpha, empty): 5 S_4 irreps (dims 1,1,2,3,3)   sum d^2 = 24
      - (empty, beta):  prod_s * S_4 (dims 1,1,2,3,3)   sum d^2 = 24
      - (|a|=3, |b|=1): induced from S_3 x (-1) on 4 singletons (dims 4,4,8) sum d^2 = 96
      - (|a|=1, |b|=3): prod_s * above (dims 4,4,8)     sum d^2 = 96
      - (|a|=2, |b|=2): 4 S_2 x S_2 chars induced on 6 2-subsets (dims 6,6,6,6) sum d^2 = 144
    Total: 24 + 24 + 96 + 96 + 144 = 384.
    """
    perms = list(itertools.permutations(range(4)))
    signs = list(itertools.product((1, -1), repeat=4))
    elems = [(s, p) for s in signs for p in perms]

    def prod_s(s):
        return float(s[0] * s[1] * s[2] * s[3])

    def mat_4d(s, p):
        M = np.zeros((4, 4), dtype=np.float64)
        for i in range(4):
            M[p[i], i] = float(s[p[i]])
        return M

    _, s4_irr = _s4_irreps()
    _, s3_irr = _s3_irreps()
    s3_std = s3_irr[2][2]

    # Build (|a|=3, |b|=1) by exact Mackey induction:
    # Coset reps: singletons k in {0,1,2,3}.
    # Canonical complement ordering of {0,1,2,3} \ {k} is sorted tuple.
    # For g=(s,p) sending singleton k -> j = p[k], sign factor is s[j] (since Z_2 on {j} acts as -1).
    # Induced permutation h in S_3 on sorted complement: if c_a is the a-th elem of comp(k),
    # then p[c_a] is the h[a]-th elem of comp(j).
    comps = [tuple(x for x in range(4) if x != k) for k in range(4)]

    def ind_31(rep_name: str, d_r: int, rho_s3: dict, use_prod_s: bool):
        mats = {}
        for g in elems:
            s, p = g
            ps = prod_s(s) if use_prod_s else 1.0
            M = np.zeros((4 * d_r, 4 * d_r), dtype=np.float64)
            for k in range(4):
                j = p[k]
                comp_k = comps[k]
                comp_j = comps[j]
                loc_j = {x: idx for idx, x in enumerate(comp_j)}
                h = tuple(loc_j[p[c]] for c in comp_k)
                blk = (ps * float(s[j])) * rho_s3[h]
                M[j * d_r : (j + 1) * d_r, k * d_r : (k + 1) * d_r] = blk
            mats[g] = M
        return mats

    # Build (|a|=2, |b|=2) by exact Mackey induction on the 6 2-subsets S={a,b} (a<b):
    # Sign factor: prod_{x in p(S)} s[x].
    # S_2 action on S: +1 if p(a) < p(b), -1 if p(a) > p(b).
    # S_2 action on complement C = {c,d} (c<d): +1 if p(c) < p(d), -1 if p(c) > p(d).
    subsets = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    sub_idx = {st: idx for idx, st in enumerate(subsets)}
    sub_comps = [tuple(x for x in range(4) if x not in st) for st in subsets]

    def ind_22(sgn_on_alpha: bool, sgn_on_beta: bool):
        mats = {}
        for g in elems:
            s, p = g
            M = np.zeros((6, 6), dtype=np.float64)
            for k, (a, b) in enumerate(subsets):
                na, nb = p[a], p[b]
                c, d = sub_comps[k]
                nc, nd = p[c], p[d]
                swap_b = -1.0 if na > nb else 1.0
                swap_a = -1.0 if nc > nd else 1.0
                dst = (nb, na) if na > nb else (na, nb)
                j = sub_idx[dst]
                val = float(s[na] * s[nb])
                if sgn_on_alpha:
                    val *= swap_a
                if sgn_on_beta:
                    val *= swap_b
                M[j, k] = val
            mats[g] = M
        return mats

    irreps = []
    # (alpha, empty) and (empty, beta)
    for name, d_ir, mats_s4 in s4_irr:
        irreps.append((f"{name},_", d_ir, {g: mats_s4[g[1]] for g in elems}))
    for name, d_ir, mats_s4 in s4_irr:
        irreps.append((f"_,{name}", d_ir, {g: prod_s(g[0]) * mats_s4[g[1]] for g in elems}))
    # (3,1) and (1,3)
    s3_triv = {h: np.array([[1.0]]) for h in itertools.permutations(range(3))}
    s3_sgn = {h: np.array([[_perm_sgn(h)]]) for h in itertools.permutations(range(3))}
    irreps.append(("3_+,1", 4, ind_31("triv", 1, s3_triv, False)))
    irreps.append(("111_+,1", 4, ind_31("sgn", 1, s3_sgn, False)))
    irreps.append(("21_+,1", 8, ind_31("std", 2, s3_std, False)))
    irreps.append(("3_-,1", 4, ind_31("triv", 1, s3_triv, True)))
    irreps.append(("111_-,1", 4, ind_31("sgn", 1, s3_sgn, True)))
    irreps.append(("21_-,1", 8, ind_31("std", 2, s3_std, True)))
    # (2,2)
    irreps.append(("2,2", 6, ind_22(False, False)))
    irreps.append(("11,2", 6, ind_22(True, False)))
    irreps.append(("2,11", 6, ind_22(False, True)))
    irreps.append(("11,11", 6, ind_22(True, True)))

    check_schur_orthogonality(elems, irreps)
    return elems, irreps


def _direct_product_irreps(g1, irr1, g2, irr2):
    elems = [(a, b) for a in g1 for b in g2]
    irreps = []
    for n1, d1, m1 in irr1:
        for n2, d2, m2 in irr2:
            irreps.append((
                f"{n1}x{n2}",
                d1 * d2,
                {(a, b): np.kron(m1[a], m2[b]) for a in g1 for b in g2},
            ))
    check_schur_orthogonality(elems, irreps)
    return elems, irreps


def _triv_group():
    return [0], [("triv", 1, {0: np.array([[1.0]])})]


def _build_group_and_tau(n: int, anchors: tuple[tuple[int, ...], ...]):
    """Identify exact symmetry group G_0 x Z_2 (or G_0) fixing the anchor set
    for Goal A (3-IS on C_n^4) and Goal B (2-IS on C_7^5, plus C_7^d scaling).
    Returns (g_name, g0, irreps, apply_fn, tau_fn_or_None).
    """
    d = len(anchors[0])
    z = (0,) * d
    assert anchors[0] == z
    k = len(anchors)

    # ---------- 2-step (k == 2): H_u = C_n^d \ (N[0] U N[u]) ----------
    if k == 2:
        u = anchors[1]
        tau = lambda v, u=u, n=n, d=d: tuple((u[c] - v[c]) % n for c in range(d))
        if d == 5 and len(set(u)) == 1 and u[0] >= 2:
            g0, irr = _s5_irreps()
            def apply_s5(p, v):
                inv = [0] * 5
                for i, pi in enumerate(p):
                    inv[pi] = i
                return tuple(v[inv[j]] for j in range(5))
            return "S5xZ2", g0, irr, apply_s5, tau
        if d == 5 and u[:4] == (0, 0, 0, 0) and u[4] >= 2:
            g0, irr = _b4_irreps()
            def apply_b4(g, v):
                s, p = g
                out = [0, 0, 0, 0, v[4]]
                for i in range(4):
                    j = p[i]
                    out[j] = (s[j] * v[i]) % n
                return tuple(out)
            return "B4xZ2", g0, irr, apply_b4, tau
        if d == 4 and len(set(u)) == 1 and u[0] >= 2:
            g0, irr = _s4_irreps()
            def apply_s4(p, v):
                inv = [0] * 4
                for i, pi in enumerate(p):
                    inv[pi] = i
                return tuple(v[inv[j]] for j in range(4))
            return "S4xZ2", g0, irr, apply_s4, tau
        if d == 4 and u[:3] == (0, 0, 0) and u[3] >= 2:
            g0, irr = _b3_irreps()
            def apply_b3(g, v):
                s, p = g
                out = [0, 0, 0, v[3]]
                for i in range(3):
                    j = p[i]
                    out[j] = (s[j] * v[i]) % n
                return tuple(out)
            return "B3xZ2", g0, irr, apply_b3, tau
        if d == 3 and len(set(u)) == 1 and u[0] >= 2:
            g0, irr = _s3_irreps()
            def apply_s3(p, v):
                return tuple(v[p.index(j)] for j in range(3))
            return "S3xZ2", g0, irr, apply_s3, tau
        if d == 3 and u[:2] == (0, 0) and u[2] >= 2:
            g0, irr = _b2_irreps()
            def apply_b2(g, v):
                s, p = g
                out = [0, 0, v[2]]
                for i in range(2):
                    j = p[i]
                    out[j] = (s[j] * v[i]) % n
                return tuple(out)
            return "B2xZ2", g0, irr, apply_b2, tau

    # ---------- 3-step (k == 3): H_{u,v} = C_n^d \ (N[0] U N[u] U N[v]) ----------
    if k == 3 and d == 4:
        u, v_pt = anchors[1], anchors[2]
        # Case 1: {0, (a,a,a,a), (-a,-a,-a,-a)} (e.g. C_7^4: {0, (2,2,2,2), (5,5,5,5)})
        if len(set(u)) == 1 and len(set(v_pt)) == 1 and (u[0] + v_pt[0]) % n == 0:
            g0, irr = _s4_irreps()
            tau = lambda x, n=n: tuple((-x[c]) % n for c in range(4))
            def apply_s4_3(p, x):
                inv = [0] * 4
                for i, pi in enumerate(p):
                    inv[pi] = i
                return tuple(x[inv[j]] for j in range(4))
            return "S4xZ2", g0, irr, apply_s4_3, tau
        # Case 2: {0, (0,0,0,a), (0,0,0,-a)} (e.g. C_7^4: {0, (0,0,0,2), (0,0,0,5)})
        if u[:3] == (0, 0, 0) and v_pt[:3] == (0, 0, 0) and (u[3] + v_pt[3]) % n == 0:
            g0, irr = _b3_irreps()
            tau = lambda x, n=n: (x[0], x[1], x[2], (-x[3]) % n)
            def apply_b3_3(g, x):
                s, p = g
                out = [0, 0, 0, x[3]]
                for i in range(3):
                    j = p[i]
                    out[j] = (s[j] * x[i]) % n
                return tuple(out)
            return "B3xZ2", g0, irr, apply_b3_3, tau
        # Case 3: {0, (0,0,a,a), (0,0,-a,-a)} (e.g. C_7^4: {0, (0,0,2,2), (0,0,5,5)})
        if u[:2] == (0, 0) and v_pt[:2] == (0, 0) and u[2] == u[3] and v_pt[2] == v_pt[3] and (u[2] + v_pt[2]) % n == 0:
            b2, irr_b2 = _b2_irreps()
            s2, irr_s2 = _s2_irreps()
            g0, irr = _direct_product_irreps(b2, irr_b2, s2, irr_s2)
            tau = lambda x, n=n: (x[0], x[1], (-x[2]) % n, (-x[3]) % n)
            def apply_b2s2_3(g, x):
                (s, p), q = g
                out = [0, 0, 0, 0]
                for i in range(2):
                    j = p[i]
                    out[j] = (s[j] * x[i]) % n
                out[2] = x[2 + q.index(0)]
                out[3] = x[2 + q.index(1)]
                return tuple(out)
            return "B2xS2xZ2", g0, irr, apply_b2s2_3, tau
        # Case 4: {0, (0,a,a,a), (0,-a,-a,-a)} (e.g. C_7^4: {0, (0,2,2,2), (0,5,5,5)})
        if u[0] == 0 and v_pt[0] == 0 and len(set(u[1:])) == 1 and len(set(v_pt[1:])) == 1 and (u[1] + v_pt[1]) % n == 0:
            z2, irr_z2 = _z2_irreps()
            s3, irr_s3 = _s3_irreps()
            g0, irr = _direct_product_irreps(z2, irr_z2, s3, irr_s3)
            tau = lambda x, n=n: (x[0], (-x[1]) % n, (-x[2]) % n, (-x[3]) % n)
            def apply_z2s3_3(g, x):
                s0, p = g
                out = [(s0 * x[0]) % n, 0, 0, 0]
                for i in range(3):
                    out[1 + p[i]] = x[1 + i]
                return tuple(out)
            return "Z2xS3xZ2", g0, irr, apply_z2s3_3, tau
        # Case 5: {0, (a,a,0,0), (0,0,a,a)} (e.g. C_7^4 {(3,3,0,0),(0,0,3,3)} & C_5^4 {(2,2,0,0),(0,0,2,2)})
        # Full symmetry is D_4 = (S_2 x S_2) |x Z_2 (order 8), where Z_2 swaps (0,1) <-> (2,3).
        if u[2:] == (0, 0) and v_pt[:2] == (0, 0) and u[0] == u[1] and v_pt[2] == v_pt[3] and u[0] == v_pt[2]:
            # D_4 = {((pa, pb), t) : pa, pb in S_2, t in {0, 1}} acting by:
            #   first apply (pa, pb), then if t==1 swap (0,1) <-> (2,3).
            s2 = [(0, 1), (1, 0)]
            elems = [(pa, pb, t) for pa in s2 for pb in s2 for t in (0, 1)]
            def sa(p): return 1.0 if p == (0, 1) else -1.0
            # 1D irreps (4):
            #   1_++: 1
            #   1_+-: (-1)^t
            #   1_-+: sa(pa) * sa(pb)
            #   1_--: sa(pa) * sa(pb) * (-1)^t
            # 2D irrep: diagonal (sa(pa), sa(pb)) composed with swap if t==1!
            def d4_2d(g):
                pa, pb, t = g
                D = np.diag([sa(pa), sa(pb)])
                if t == 1:
                    return np.array([[0.0, 1.0], [1.0, 0.0]]) @ D
                return D
            irreps = [
                ("1_++", 1, {g: np.array([[1.0]]) for g in elems}),
                ("1_+-", 1, {g: np.array([[-1.0 if g[2] else 1.0]]) for g in elems}),
                ("1_-+", 1, {g: np.array([[sa(g[0]) * sa(g[1])]]) for g in elems}),
                ("1_--", 1, {g: np.array([[sa(g[0]) * sa(g[1]) * (-1.0 if g[2] else 1.0)]]) for g in elems}),
                ("2", 2, {g: d4_2d(g) for g in elems}),
            ]
            check_schur_orthogonality(elems, irreps)
            def apply_d4(g, x):
                pa, pb, t = g
                y = (x[pa.index(0)], x[pa.index(1)], x[2 + pb.index(0)], x[2 + pb.index(1)])
                return (y[2], y[3], y[0], y[1]) if t else y
            return "D4", elems, irreps, apply_d4, None
        # Case 6: {0, (a,a,a,a), (0,a,a,a)} (e.g. C_5^4: {0, (2,2,2,2), (0,2,2,2)})
        if len(set(u)) == 1 and v_pt[0] == 0 and v_pt[1:] == u[1:]:
            g0, irr = _s3_irreps()
            def apply_s3_c6(p, x):
                return (x[0], x[1 + p.index(0)], x[1 + p.index(1)], x[1 + p.index(2)])
            return "S3", g0, irr, apply_s3_c6, None
        # Case 7: {0, (a,a,0,0), (0,a,a,0)} (e.g. C_5^4: {0, (2,2,0,0), (0,2,2,0)})
        if u[2:] == (0, 0) and v_pt[0] == 0 and v_pt[3] == 0 and u[0] == u[1] == v_pt[1] == v_pt[2]:
            g0, irr = _s2_irreps()  # wait: only swap (0,2) and fix 1,3? No, tau swaps 0<->2 and fixes 1,3!
            tau = lambda x: (x[2], x[1], x[0], x[3])
            # Wait: check if (0,2) swap preserves anchors: (2,2,0,0)->(0,2,2,0)! YES!
            # No extra G_0 needed if we use Z_2 = {(0,2)}!
            g0t, irrt = _triv_group()
            return "Z2", g0t, irrt, lambda _, x: x, tau
        # Case 8: {0, (a,a,a,0), (0,a,a,a)} (e.g. C_5^4: {0, (2,2,2,0), (0,2,2,2)})
        if u[3] == 0 and v_pt[0] == 0 and u[:3] == v_pt[1:] and len(set(u[:3])) == 1:
            g0, irr = _s2_irreps()
            tau = lambda x: (x[3], x[1], x[2], x[0])
            def apply_s2_mid(p, x):
                return (x[0], x[1 + p.index(0)], x[1 + p.index(1)], x[3])
            return "S2xZ2", g0, irr, apply_s2_mid, tau
        # Case 9: {0, (0,0,a,a), (a,a,0,a)} (e.g. C_5^4: {0, (0,0,2,2), (2,2,0,2)})
        if u[:2] == (0, 0) and v_pt[2] == 0 and u[2] == u[3] == v_pt[0] == v_pt[1] == v_pt[3]:
            g0, irr = _s2_irreps()
            def apply_s2_01(p, x):
                return (x[p.index(0)], x[p.index(1)], x[2], x[3])
            return "S2", g0, irr, apply_s2_01, None
        # Case 10: {0, (a,a,a,a), (b,b,b,b)} with a+b != 0 mod n (Wait: for C_7^4 {0,(2,2,2,2),(4,4,4,4)}
        # S_4 fixes all 3; Z_2 doesn't fix 0 but tau(x) = (4 - x) swaps 0<->4 and fixes 2! Wait:
        # Check: tau(0)=4, tau(4)=0, tau(2)=2! YES!
        if len(set(u)) == 1 and len(set(v_pt)) == 1 and (v_pt[0] - 2 * u[0]) % n == 0:
            g0, irr = _s4_irreps()
            tau = lambda x, v0=v_pt[0], n=n: tuple((v0 - x[c]) % n for c in range(4))
            def apply_s4_c10(p, x):
                inv = [0] * 4
                for i, pi in enumerate(p):
                    inv[pi] = i
                return tuple(x[inv[j]] for j in range(4))
            return "S4xZ2", g0, irr, apply_s4_c10, tau
        # Case 11: {0, (0,0,0,a), (0,0,0,b)} with b == 2a mod n
        if u[:3] == (0, 0, 0) and v_pt[:3] == (0, 0, 0) and (v_pt[3] - 2 * u[3]) % n == 0:
            g0, irr = _b3_irreps()
            tau = lambda x, v3=v_pt[3], n=n: (x[0], x[1], x[2], (v3 - x[3]) % n)
            def apply_b3_c11(g, x):
                s, p = g
                out = [0, 0, 0, x[3]]
                for i in range(3):
                    j = p[i]
                    out[j] = (s[j] * x[i]) % n
                return tuple(out)
            return "B3xZ2", g0, irr, apply_b3_c11, tau
        # Case 12: {0, (a,a,a,a), (0,0,0,b)} (e.g. C_7^4 {0,(2,2,2,2),(0,0,0,3)}) -> S_3 on coords 0,1,2
        if len(set(u)) == 1 and v_pt[:3] == (0, 0, 0):
            g0, irr = _s3_irreps()
            def apply_s3_012(p, x):
                inv = [0] * 3
                for i, pi in enumerate(p):
                    inv[pi] = i
                return (x[inv[0]], x[inv[1]], x[inv[2]], x[3])
            return "S3", g0, irr, apply_s3_012, None

    raise ValueError(f"Unsupported anchor tuple: n={n}, anchors={anchors}")


class ExactOrbitTransform:
    """Exact Frobenius-isometric Artin-Wedderburn + R-row transform for
    H = C_n^d \\ union_{a in anchors} N[a] under G_0 (or G_0 x Z_2).
    """

    def __init__(self, n: int, anchors: tuple[tuple[int, ...], ...], verbose: bool = True, verify: bool = True):
        t0 = time.time()
        self.n = n
        self.d = len(anchors[0])
        self.anchors = tuple(tuple(a) for a in anchors)
        self.k_step = len(self.anchors)
        # Validate anchors form an independent set
        for i in range(self.k_step):
            for j in range(i + 1, self.k_step):
                assert not is_adj_cn(self.anchors[i], self.anchors[j], n), (
                    f"Anchors {self.anchors[i]} and {self.anchors[j]} are adjacent in C_{n}^{self.d}!"
                )
        # Enumerate V(H) using fast numpy mask
        grid = np.indices((n,) * self.d, dtype=np.int8).reshape(self.d, -1).T  # (n^d, d)
        keep = np.ones(len(grid), dtype=bool)
        for a in self.anchors:
            da = np.abs(grid - np.array(a, dtype=np.int8))
            da = np.minimum(da, n - da)
            in_nb = np.all(da <= 1, axis=1)
            keep &= ~in_nb
        v_arr = grid[keep]
        self.verts_arr = v_arr.astype(np.int32)
        verts = [tuple(int(x) for x in row) for row in v_arr]
        self.verts = verts
        self.m = len(verts)
        self.v_idx = {v: i for i, v in enumerate(verts)}
        # Include exact inclusion-exclusion check for |V|
        ie_cnt = 0
        for r in range(self.k_step + 1):
            sgn = -1 if r % 2 else 1
            for comb in itertools.combinations(self.anchors, r):
                if r == 0:
                    ie_cnt += n ** self.d
                else:
                    p = 1
                    for c in range(self.d):
                        p *= sum(1 for x in range(n) if all(dist_cn(x, pt[c], n) <= 1 for pt in comb))
                    ie_cnt += sgn * p
        assert self.m == ie_cnt, f"|V| mismatch: {self.m} vs {ie_cnt}"

        g_name, g0, irreps, apply_fn, tau_fn = _build_group_and_tau(n, self.anchors)
        self.g_name = g_name
        self.g0 = g0
        self.irreps = irreps
        self.apply_fn = apply_fn
        self.tau_fn = tau_fn
        self.has_z2 = tau_fn is not None
        self.G_size = len(g0) * (2 if self.has_z2 else 1)

        # Verify anchors are preserved by G_0 and tau
        aset = set(self.anchors)
        for g in g0:
            for a in self.anchors:
                assert apply_fn(g, a) in aset, f"G_0 does not preserve anchors: {g}({a})"
        if self.has_z2:
            for a in self.anchors:
                ta = tau_fn(a)
                assert ta in aset and tau_fn(ta) == a, f"tau invalid on anchor {a}"
            # Verify tau commutes with G_0 on a sample
            for g in g0[:min(len(g0), 20)]:
                for v in verts[:min(len(verts), 10)]:
                    assert apply_fn(g, tau_fn(v)) == tau_fn(apply_fn(g, v)), "tau does not commute with G_0!"

        # Partition V into Z_2 sectors (or single sector V_+ if no Z_2)
        if self.has_z2:
            fixed, pairs = [], []
            v_to_z2 = {}
            for v in verts:
                tv = tau_fn(v)
                if v == tv:
                    idx = len(fixed)
                    fixed.append(v)
                    v_to_z2[v] = ("F", idx, 0)
                elif v < tv:
                    idx = len(pairs)
                    pairs.append((v, tv))
                    v_to_z2[v] = ("P", idx, 0)
                    v_to_z2[tv] = ("P", idx, 1)
            m_p, m_f = len(pairs), len(fixed)
            m_plus, m_minus = m_p + m_f, m_p
        else:
            fixed, pairs = verts, []
            v_to_z2 = {v: ("F", i, 0) for i, v in enumerate(verts)}
            m_p, m_f = 0, self.m
            m_plus, m_minus = self.m, 0

        self.m_p, self.m_f = m_p, m_f
        self.m_plus, self.m_minus = m_plus, m_minus
        assert m_plus + m_minus == self.m

        G0_len = len(g0)
        p_perms = np.zeros((G0_len, m_plus), dtype=np.int32)
        m_perms = np.zeros((G0_len, m_minus), dtype=np.int32)
        m_signs = np.ones((G0_len, m_minus), dtype=np.float64)
        for gi, g in enumerate(g0):
            for i, (v, _) in enumerate(pairs):
                kind, j, side = v_to_z2[apply_fn(g, v)]
                assert kind == "P"
                p_perms[gi, i] = j
                m_perms[gi, i] = j
                m_signs[gi, i] = 1.0 if side == 0 else -1.0
            for fi, v in enumerate(fixed):
                kind, j, _ = v_to_z2[apply_fn(g, v)]
                assert kind == "F"
                p_perms[gi, m_p + fi] = m_p + j

        def build_r_map(perms, signs=None):
            dim = perms.shape[1]
            if dim == 0:
                return (
                    np.zeros(0, dtype=np.int32),
                    np.zeros(0, dtype=np.int32),
                    np.zeros(0, dtype=np.int32),
                    np.zeros((G0_len, 0), dtype=np.int32),
                    np.ones((G0_len, 0), dtype=np.float64) if signs is not None else None,
                )
            orb_id_of = np.full(dim, -1, dtype=np.int32)
            R_list = []
            rep_row = np.zeros(dim, dtype=np.int32)
            rep_gi = np.zeros(dim, dtype=np.int32)
            for i in range(dim):
                if orb_id_of[i] != -1:
                    continue
                r = len(R_list)
                R_list.append(i)
                for gi in range(G0_len):
                    j = int(perms[gi, i])
                    if orb_id_of[j] == -1:
                        orb_id_of[j] = r
                        rep_row[j] = r
                        rep_gi[j] = gi
            assert np.all(orb_id_of >= 0)
            inv_perms = np.zeros_like(perms)
            inv_signs = np.ones_like(signs) if signs is not None else None
            ar = np.arange(dim, dtype=np.int32)
            for gi in range(G0_len):
                dst = perms[gi]
                inv_perms[gi, dst] = ar
                if signs is not None:
                    inv_signs[gi, dst] = signs[gi]
            return np.array(R_list, dtype=np.int32), rep_row, rep_gi, inv_perms, inv_signs

        R_p, row_p, gi_p, inv_p_perms, _ = build_r_map(p_perms, None)
        R_m, row_m, gi_m, inv_m_perms, inv_m_signs = build_r_map(m_perms, m_signs)
        self.R_p, self.R_m = R_p, R_m
        self.r_p, self.r_m = len(R_p), len(R_m)

        def build_aw_blocks(dim, perms, signs, R_list, tag):
            if dim == 0:
                return []
            seen = np.zeros(dim, dtype=bool)
            orbits = []
            for r_idx in R_list:
                orb = sorted(set(int(perms[gi, r_idx]) for gi in range(G0_len)))
                for x in orb:
                    assert not seen[x]
                    seen[x] = True
                orbits.append(orb)
            assert np.all(seen)

            blocks = []
            for name, d_ir, mats in irreps:
                U_copies_local = [[] for _ in range(d_ir)]
                R_arr = np.stack([mats[g] for g in g0], axis=0)  # (G0, d_ir, d_ir)
                fac = float(d_ir) / float(G0_len)
                for orb in orbits:
                    L = len(orb)
                    loc = {x: kk for kk, x in enumerate(orb)}
                    orb_arr = np.array(orb, dtype=np.int32)
                    col_idx = np.arange(L, dtype=np.int32)
                    E_a0 = np.zeros((d_ir, L, L), dtype=np.float64)
                    for gi in range(G0_len):
                        dst = np.array([loc[int(perms[gi, x])] for x in orb_arr], dtype=np.int32)
                        sgn_vec = signs[gi, orb_arr] if signs is not None else np.ones(L, dtype=np.float64)
                        w_vec = fac * R_arr[gi, :, 0]
                        if np.max(np.abs(w_vec)) > 1e-15:
                            for a in range(d_ir):
                                w = w_vec[a]
                                if abs(w) > 1e-15:
                                    E_a0[a, dst, col_idx] += w * sgn_vec
                    E00 = 0.5 * (E_a0[0] + E_a0[0].T)
                    ev, ec = np.linalg.eigh(E00)
                    keep = ev > 0.5
                    if not np.any(keep):
                        continue
                    V0 = ec[:, keep]  # (L, k_orb)
                    # Build full-dim copies (d_ir, k_orb) via E_{a0} @ V0
                    for a in range(d_ir):
                        Va_loc = E_a0[a] @ V0
                        U_copies_local[a].append((orb_arr, Va_loc))
                if not U_copies_local[0]:
                    continue
                # Assemble dense (dim, m_bl) matrices for each copy a=0..d_ir-1
                m_bl = sum(Va.shape[1] for _, Va in U_copies_local[0])
                U_all = np.zeros((d_ir, dim, m_bl), dtype=np.float64)
                off_c = 0
                for orb_arr, Va0 in U_copies_local[0]:
                    kc = Va0.shape[1]
                    off_c += kc
                off_c = 0
                for idx_o in range(len(U_copies_local[0])):
                    kc = U_copies_local[0][idx_o][1].shape[1]
                    for a in range(d_ir):
                        orb_arr, Va = U_copies_local[a][idx_o]
                        U_all[a, orb_arr, off_c : off_c + kc] = Va
                    off_c += kc
                blocks.append({
                    "sector": tag,
                    "name": name,
                    "d_ir": d_ir,
                    "m": m_bl,
                    "U": U_all,  # (d_ir, dim, m_bl)
                    "U_R": U_all[:, R_list, :].copy(),  # (d_ir, r, m_bl)
                })
            # Check completeness
            tot_d = sum(b["d_ir"] * b["m"] for b in blocks)
            assert tot_d == dim, f"Completeness failed in {tag}: {tot_d} != {dim}"
            return blocks

        blocks_p = build_aw_blocks(m_plus, p_perms, None, R_p, "+")
        blocks_m = build_aw_blocks(m_minus, m_perms, m_signs, R_m, "-")
        self.blocks = blocks_p + blocks_m
        self.n_blocks = len(self.blocks)
        self.max_blk = max(b["m"] for b in self.blocks)

        # Variable offsets in packed vector u
        offsets = []
        tot_vars = 0
        for b in self.blocks:
            offsets.append(tot_vars)
            tot_vars += b["m"] * (b["m"] + 1) // 2
        self.var_offsets = offsets
        self.tot_vars = tot_vars

        # Precompute normalized vertex coordinates for fast vectorized adjacency
        # Map V_+ and V_- indices back to original vertices
        p_verts_0 = [v for v, _ in pairs] + fixed
        p_verts_1 = [tv for _, tv in pairs] + fixed
        m_verts_0 = [v for v, _ in pairs]
        m_verts_1 = [tv for _, tv in pairs]
        p_is_fixed = np.array([False] * m_p + [True] * m_f, dtype=bool)
        p_v0_arr = np.array(p_verts_0, dtype=np.int32)
        p_v1_arr = np.array(p_verts_1, dtype=np.int32)
        m_v0_arr = np.array(m_verts_0, dtype=np.int32) if m_minus else np.zeros((0, self.d), dtype=np.int32)
        m_v1_arr = np.array(m_verts_1, dtype=np.int32) if m_minus else np.zeros((0, self.d), dtype=np.int32)

        def pair_is_adj(A_arr, B_arr):
            # A_arr: (r, d), B_arr: (c, d) -> bool (r, c)
            da = np.abs(A_arr[:, None, :] - B_arr[None, :, :])
            da = np.minimum(da, n - da)
            same = np.all(da == 0, axis=2)
            return np.all(da <= 1, axis=2) & (~same)

        # Build canonical G_0-orbit keys on ordered pairs in V_+ (only R_p rows!)
        # Actually map every vertex in V directly to its canonical vertex index under G_0 x Z_2!
        # For each row i in R_p, we consider pairs (p_v0[i], v) for all v in V!
        # Wait: even simpler & exact! Build orbit table in the R_p and R_m basis directly:
        # In the Frobenius-isometric basis:
        #   For any symmetric G-invariant matrix M on V:
        #     M_+ = (1/2) (M_{00} + M_{01} + M_{10} + M_{11}) (appropriately scaled by 1/sqrt(2) for F!)
        #     Specifically, let e_i^+ = (e_{v0_i} + e_{v1_i})/sqrt(2) (for P), e_{fi} (for F),
        #                       e_i^- = (e_{v0_i} - e_{v1_i})/sqrt(2) (for P).
        #   Then:
        #     For i, j in P: M_+_{ij} = M_{v0_i, v0_j} + M_{v0_i, v1_j},  M_-_{ij} = M_{v0_i, v0_j} - M_{v0_i, v1_j}
        #     For i in P, j in F: M_+_{ij} = sqrt(2) * M_{v0_i, v_j}
        #     For i, j in F: M_+_{ij} = M_{v_i, v_j}
        # And conversely:
        #     For (v0_i, v0_j): M = (M_+ + M_-) / 2
        #     For (v0_i, v1_j): M = (M_+ - M_-) / 2
        #     For (v0_i, v_j in F): M = M_+ / sqrt(2)
        #     For (v_i in F, v_j in F): M = M_+
        # Look how clean R-row orbit enumeration is:
        #   Every G-orbit on V x V has a representative (a, b) with a = p_v0[R_p[ri]]!
        #   (Because tau sends (v1, b) -> (v0, tau(b)), and G_0 sends v0 -> some R_p[ri]!)
        #   And inside the matrix M_+ / M_-:
        #     Row ri in R_p has entries (p_v0[R_p[ri]], p_v0[j]) and (p_v0[R_p[ri]], p_v1[j])!
        #     Every (ri, j) in R_p x [0..m_plus-1] gets mapped to its exact G-orbit id + weight!
        # Precompute fast vertex-pair orbit canonicalization using G_0 x Z_2!
        # For any vertex v, compute G_0 action table g_on_v (G0_len, m) as int32!
        g_on_v = np.zeros((G0_len, self.m), dtype=np.int32)
        for gi, g in enumerate(g0):
            for vi, v in enumerate(verts):
                g_on_v[gi, vi] = self.v_idx[apply_fn(g, v)]
        if self.has_z2:
            tau_on_v = np.array([self.v_idx[tau_fn(v)] for v in verts], dtype=np.int32)
        else:
            tau_on_v = None

        # Precompute orbit_id for every entry of R_p x [0..m_plus-1] and R_m x [0..m_minus-1]!
        # First assign integer G-orbit IDs to pairs (a_vi, b_vi) reached from (R_p_vi[ri], j_vi)!
        R_p_v0 = np.array([self.v_idx[p_verts_0[i]] for i in R_p], dtype=np.int32)
        p_v0_idx = np.array([self.v_idx[v] for v in p_verts_0], dtype=np.int32)
        p_v1_idx = np.array([self.v_idx[v] for v in p_verts_1], dtype=np.int32)
        m_v0_idx = np.array([self.v_idx[v] for v in m_verts_0], dtype=np.int32) if m_minus else np.zeros(0, dtype=np.int32)
        m_v1_idx = np.array([self.v_idx[v] for v in m_verts_1], dtype=np.int32) if m_minus else np.zeros(0, dtype=np.int32)

        # Notice: for ANY pair (a, b) with a in R_p_v0, its canonical key is min over
        # ALL group elements g in G of (min(g(a), g(b)), max(g(a), g(b)))!
        # Even faster: we only have to find the stabilizer of a = R_p_v0[ri] (or map via g_on_v)
        # and assign ids using a dict on the min pair (ga, gb) over G that lands in R_p_v0!
        # Let's vectorize! For each ri in range(r_p), find all (gi, tz) such that g(a) is the
        # canonical rep of the vertex orbit of a!
        # Wait: even simpler! Every vertex orbit has a unique smallest vertex index!
        v_min = np.min(g_on_v, axis=0)
        if tau_on_v is not None:
            v_min_tau = np.min(g_on_v[:, tau_on_v], axis=0)
            v_canon = np.minimum(v_min, v_min_tau)
        else:
            v_canon = v_min
        # For each vertex x, list of (gi, use_tau) mapping x -> v_canon[x]?
        # No, for any pair (a, b), its canonical orbit key is simply the minimum of
        # (g(a), g(b)) and (g(b), g(a)) over g in G where the first element == min(v_canon[a], v_canon[b])!
        # Precompute for each vertex c that appears as v_canon, the list of (gi, tz) mapping it — NO,
        # for each vertex x, just the small stabilizer-coset list of (gi, tz) mapping x -> v_canon[x]!
        use_algebraic = (self.k_step == 2 and g_name in ("S5xZ2", "B4xZ2"))
        vc_map: dict[int, list[tuple[int, bool]]] = {}
        if not use_algebraic:
            for x in range(self.m):
                cx = int(v_canon[x])
                lst = []
                for gi in range(G0_len):
                    if g_on_v[gi, x] == cx:
                        lst.append((gi, False))
                    if tau_on_v is not None and g_on_v[gi, tau_on_v[x]] == cx:
                        lst.append((gi, True))
                vc_map[x] = lst

        def _pack_base_arr(A: np.ndarray, B: np.ndarray, n_mod: int) -> np.ndarray:
            # A, B: (N, d) int32 -> sorted coordinate pair base-(n^2) packed int64
            base = np.int64(n_mod * n_mod)
            p_ab = (A.astype(np.int64) * n_mod + B.astype(np.int64))
            p_ab.sort(axis=1)
            out = np.zeros(A.shape[0], dtype=np.int64)
            for c in range(self.d):
                out = out * base + p_ab[:, c]
            return out

        def _fast_canon_s_d(a_list: np.ndarray, b_arr: np.ndarray, u_vec: tuple[int, ...]) -> np.ndarray:
            # Exact algebraic canonicalizer for S_d x Z_2 (tau(x) = u - x mod n)
            na, nb = len(a_list), len(b_arr)
            keys = np.empty((na, nb), dtype=np.int64)
            B_coords = self.verts_arr[b_arr]
            u_arr = np.array(u_vec, dtype=np.int32)
            tB_coords = (u_arr[None, :] - B_coords) % n
            for ia in range(na):
                ac = self.verts_arr[int(a_list[ia])]
                tac = (u_arr - ac) % n
                A_bc = np.broadcast_to(ac[None, :], B_coords.shape)
                tA_bc = np.broadcast_to(tac[None, :], B_coords.shape)
                k1 = _pack_base_arr(A_bc, B_coords, n)
                k2 = _pack_base_arr(B_coords, A_bc, n)
                k3 = _pack_base_arr(tA_bc, tB_coords, n)
                k4 = _pack_base_arr(tB_coords, tA_bc, n)
                keys[ia] = np.minimum(np.minimum(k1, k2), np.minimum(k3, k4))
            return keys

        def _fast_canon_b_dm1(a_list: np.ndarray, b_arr: np.ndarray, u_vec: tuple[int, ...]) -> np.ndarray:
            # Exact algebraic canonicalizer for B_{d-1} x Z_2 (tau(x) = u - x mod n)
            # First d-1 coords: sign-flip invariant min((a,b), (-a,-b)), then sorted.
            # Last coord d-1: kept as (a_{d-1}, b_{d-1}).
            na, nb = len(a_list), len(b_arr)
            keys = np.empty((na, nb), dtype=np.int64)
            B_coords = self.verts_arr[b_arr]
            u_arr = np.array(u_vec, dtype=np.int32)
            tB_coords = (u_arr[None, :] - B_coords) % n
            base = np.int64(n * n)
            dm1 = self.d - 1

            def pack_b(A_bc, B_bc):
                a_pre, b_pre = A_bc[:, :dm1].astype(np.int64), B_bc[:, :dm1].astype(np.int64)
                p_pos = a_pre * n + b_pre
                p_neg = ((-a_pre) % n) * n + ((-b_pre) % n)
                p_min = np.minimum(p_pos, p_neg)
                p_min.sort(axis=1)
                out = np.zeros(B_bc.shape[0], dtype=np.int64)
                for c in range(dm1):
                    out = out * base + p_min[:, c]
                last = A_bc[:, dm1].astype(np.int64) * n + B_bc[:, dm1].astype(np.int64)
                return out * base + last

            for ia in range(na):
                ac = self.verts_arr[int(a_list[ia])]
                tac = (u_arr - ac) % n
                A_bc = np.broadcast_to(ac[None, :], B_coords.shape)
                tA_bc = np.broadcast_to(tac[None, :], B_coords.shape)
                k1 = pack_b(A_bc, B_coords)
                k2 = pack_b(B_coords, A_bc)
                k3 = pack_b(tA_bc, tB_coords)
                k4 = pack_b(tB_coords, tA_bc)
                keys[ia] = np.minimum(np.minimum(k1, k2), np.minimum(k3, k4))
            return keys

        def canon_pair_ids(a_list: np.ndarray, b_arr: np.ndarray) -> np.ndarray:
            if self.k_step == 2 and g_name == "S5xZ2":
                return _fast_canon_s_d(a_list, b_arr, self.anchors[1])
            if self.k_step == 2 and g_name == "B4xZ2":
                return _fast_canon_b_dm1(a_list, b_arr, self.anchors[1])
            """For each (a, b) with a in a_list, b in b_arr, compute exact canonical pair key
            (min_a, min_b) over G x S_2! Vectorized over b_arr!
            """
            na = len(a_list)
            nb = len(b_arr)
            keys = np.empty((na, nb), dtype=np.int64)
            M_big = np.int64(self.m)
            for ia in range(na):
                a = int(a_list[ia])
                ca = int(v_canon[a])
                best = np.full(nb, np.int64(self.m) * np.int64(self.m) + 1, dtype=np.int64)
                for gi, ut in vc_map[a]:
                    bs = g_on_v[gi, tau_on_v[b_arr]] if ut else g_on_v[gi, b_arr]
                    cand = np.int64(ca) * M_big + bs.astype(np.int64)
                    best = np.minimum(best, cand)
                cb_arr = v_canon[b_arr]
                mask_b = cb_arr <= ca
                if np.any(mask_b):
                    idxs = np.nonzero(mask_b)[0]
                    for ib in idxs:
                        b = int(b_arr[ib])
                        cb = int(cb_arr[ib])
                        if cb > ca:
                            continue
                        cur = int(best[ib])
                        for gi, ut in vc_map[b]:
                            ga = int(g_on_v[gi, tau_on_v[a]] if ut else g_on_v[gi, a])
                            cand = cb * self.m + ga
                            if cand < cur:
                                cur = cand
                        best[ib] = cur
                keys[ia] = best
            return keys

        # Compute exact keys for ALL pairs entering M_+ (R_p x m_plus) and M_- (R_m x m_minus)
        keys_p0 = canon_pair_ids(R_p_v0, p_v0_idx)
        keys_p1 = canon_pair_ids(R_p_v0, p_v1_idx)
        if m_minus:
            R_m_v0 = np.array([self.v_idx[m_verts_0[i]] for i in R_m], dtype=np.int32)
            keys_m0 = canon_pair_ids(R_m_v0, m_v0_idx)
            keys_m1 = canon_pair_ids(R_m_v0, m_v1_idx)
        else:
            keys_m0 = np.zeros((0, 0), dtype=np.int64)
            keys_m1 = np.zeros((0, 0), dtype=np.int64)

        # Collect all unique keys and classify into diag / edge / non-edge!
        all_keys_parts = [keys_p0.ravel(), keys_p1.ravel()]
        if m_minus:
            all_keys_parts.extend([keys_m0.ravel(), keys_m1.ravel()])
        uniq_keys = np.unique(np.concatenate(all_keys_parts))
        M_big = self.m
        diag_keys, edge_keys, ne_keys = [], [], []
        diag_reps, edge_reps, ne_reps = [], [], []
        use_algebraic = (self.k_step == 2 and g_name in ("S5xZ2", "B4xZ2"))
        if use_algebraic:
            # Decode representative pair (a, b) directly from base-(n^2) packed int64!
            base = n * n
            for kk in uniq_keys:
                ki = int(kk)
                tmp = ki
                a_vec = [0] * self.d
                b_vec = [0] * self.d
                for c in range(self.d - 1, -1, -1):
                    pair_code = tmp % base
                    tmp //= base
                    a_vec[c] = pair_code // n
                    b_vec[c] = pair_code % n
                ta, tb = tuple(a_vec), tuple(b_vec)
                if ta == tb:
                    diag_keys.append(ki)
                    diag_reps.append((ta, tb))
                elif is_adj_cn(ta, tb, n):
                    edge_keys.append(ki)
                    edge_reps.append((ta, tb))
                else:
                    ne_keys.append(ki)
                    ne_reps.append((ta, tb))
        else:
            for kk in uniq_keys:
                ki = int(kk)
                vi, vj = ki // M_big, ki % M_big
                if vi == vj:
                    diag_keys.append(ki)
                    diag_reps.append((vi, vj))
                elif is_adj_cn(verts[vi], verts[vj], n):
                    edge_keys.append(ki)
                    edge_reps.append((vi, vj))
                else:
                    ne_keys.append(ki)
                    ne_reps.append((vi, vj))

        self.n_d = len(diag_keys)
        self.n_e = len(edge_keys)
        self.n_ne = len(ne_keys)
        self.n_all = self.n_d + self.n_e + self.n_ne
        self.d_reps = diag_reps
        self.e_reps = edge_reps
        self.ne_reps = ne_reps

        ordered_keys = np.array(diag_keys + edge_keys + ne_keys, dtype=np.int64)
        # Build fast searchsorted mapping: sorted_keys -> orbit_id!
        sort_idx = np.argsort(ordered_keys)
        sorted_keys = ordered_keys[sort_idx]

        def map_keys(K: np.ndarray) -> np.ndarray:
            pos = np.searchsorted(sorted_keys, K)
            return sort_idx[pos].astype(np.int32)

        self.oid_p0 = map_keys(keys_p0)
        self.oid_p1 = map_keys(keys_p1)
        self.oid_m0 = map_keys(keys_m0) if m_minus else np.zeros((0, 0), dtype=np.int32)
        self.oid_m1 = map_keys(keys_m1) if m_minus else np.zeros((0, 0), dtype=np.int32)

        # Compute exact orbit weights (size of orbit in R_p / R_m space = number of pairs in full V x V!)
        # Weight of each row ri in R_p is L_p[ri] = |G_0-orbit of R_p[ri] in V_+|.
        # For each entry (ri, j) in M_+:
        #   In full M_+, entry (i, j) appears L_p[ri] times across the orbit of ri.
        #   In Frobenius norm: ||M||_F^2 = ||M_+||_F^2 + ||M_-||_F^2!
        #   Wait: if M is constant g_k on orbit k:
        #     For i, j in P: M_+_{ij} = g_{oid_p0} + g_{oid_p1}, M_-_{ij} = g_{oid_m0} - g_{oid_m1}
        #       => M_+^2 + M_-^2 = 2*(g_{oid_p0}^2 + g_{oid_p1}^2)!
        #     For i in P, j in F: M_+_{ij} = sqrt(2)*g_{oid_p0}
        #       => M_+^2 = 2 * g_{oid_p0}^2!
        #     For i in F, j in P: M_+_{ij} = sqrt(2)*g_{oid_p0}
        #       => M_+^2 = 2 * g_{oid_p0}^2!
        #     For i in F, j in F: M_+_{ij} = g_{oid_p0}
        #       => M_+^2 = g_{oid_p0}^2!
        #   Check: for (v0_i, v0_j) with i in P, there are 2 entries (v0_i, v0_j) and (v1_i, v1_j) -> weight 2!
        #   Exact!
        L_p = np.zeros(self.r_p, dtype=np.float64)
        for ri in range(self.r_p):
            L_p[ri] = float(len(set(int(p_perms[gi, R_p[ri]]) for gi in range(G0_len))))
        L_m = np.zeros(self.r_m, dtype=np.float64)
        for ri in range(self.r_m):
            L_m[ri] = float(len(set(int(m_perms[gi, R_m[ri]]) for gi in range(G0_len))))
        self.L_p = L_p
        self.L_m = L_m

        # Precompute exact scaling factors for R_p x m_plus and R_m x m_minus
        # W_p[ri, j] = 2.0 if (i in P xor j in F)? Let's be explicit!
        #   i in P, j in P: M_+ = g0 + g1, M_- = g0 - g1, weight in ||M_+||_F^2 is L_p[ri]
        #   i in P, j in F: M_+ = sqrt(2) * g0, weight in ||M_+||_F^2 is L_p[ri]
        #   i in F, j in P: M_+ = sqrt(2) * g0, weight in ||M_+||_F^2 is L_p[ri]
        #   i in F, j in F: M_+ = g0, weight in ||M_+||_F^2 is L_p[ri]
        # Note that when has_z2 is False, ALL indices are in F!
        row_is_p_fixed = p_is_fixed[R_p]  # (r_p,)
        col_is_p_fixed = p_is_fixed       # (m_plus,)
        # p0/p1 coefficient in M_+
        self.is_PP = (~row_is_p_fixed[:, None]) & (~col_is_p_fixed[None, :])
        self.is_PF = (~row_is_p_fixed[:, None]) & (col_is_p_fixed[None, :])
        self.is_FP = (row_is_p_fixed[:, None]) & (~col_is_p_fixed[None, :])
        self.is_FF = (row_is_p_fixed[:, None]) & (col_is_p_fixed[None, :])
        self.s_p0 = np.where(self.is_PF | self.is_FP, math.sqrt(2.0), 1.0)
        self.s_p1 = np.where(self.is_PP, 1.0, 0.0)
        self.w_p = np.broadcast_to(L_p[:, None], (self.r_p, m_plus)).copy()
        self.w_m = np.broadcast_to(L_m[:, None], (self.r_m, m_minus)).copy() if m_minus else np.zeros((0, 0))

        # Exact orbit counts in full V x V!
        # For each pair (ri, j) in M_+:
        #   PP: contributes L_p[ri] to oid_p0 and L_p[ri] to oid_p1
        #   PF: contributes 2*L_p[ri] to oid_p0
        #   FP: contributes 2*L_p[ri] to oid_p0
        #   FF: contributes L_p[ri] to oid_p0
        # For each pair (ri, j) in M_- (all PP):
        #   contributes L_m[ri] to oid_m0 and L_m[ri] to oid_m1
        # Wait: sum over both M_+ and M_-!
        counts = np.zeros(self.n_all, dtype=np.float64)
        np.add.at(counts, self.oid_p0, self.w_p * np.where(self.is_PF | self.is_FP, 2.0, 1.0))
        if np.any(self.is_PP):
            np.add.at(counts, self.oid_p1[self.is_PP], self.w_p[self.is_PP])
        if m_minus:
            np.add.at(counts, self.oid_m0, self.w_m)
            np.add.at(counts, self.oid_m1, self.w_m)
        # Verify counts are exact integers!
        max_int_err = float(np.max(np.abs(counts - np.round(counts))))
        assert max_int_err < 1e-10, f"Non-integer orbit counts: max_err={max_int_err}"
        self.all_counts = np.round(counts).astype(np.float64)
        self.d_counts = self.all_counts[: self.n_d]
        self.e_counts = self.all_counts[self.n_d : self.n_d + self.n_e]
        self.ne_counts = self.all_counts[self.n_d + self.n_e :]
        self.inv_all_counts = 1.0 / self.all_counts

        # Check orbit count sums against brute-force graph!
        assert abs(np.sum(self.d_counts) - self.m) < 1e-9
        # Exact |E| via inclusion-exclusion on N[v] cap (N[0] U N[u] U ...), O(|V| * k * d)!
        n_edges_2 = 0
        if self.k_step <= 3:
            # For each v in V, deg_H(v) = (3^d - 1) - |N[v] cap (union N[a])|
            deg_sum = 0
            for v_pt in verts:
                excl = 0
                for r in range(1, self.k_step + 1):
                    sgn = -1 if r % 2 == 0 else 1
                    for comb in itertools.combinations(self.anchors, r):
                        pts = (v_pt,) + comb
                        p = 1
                        for c in range(self.d):
                            cnt_c = 0
                            for x in range(n):
                                ok = True
                                for pt in pts:
                                    dd = abs(x - pt[c])
                                    if dd > n - dd:
                                        dd = n - dd
                                    if dd > 1:
                                        ok = False
                                        break
                                if ok:
                                    cnt_c += 1
                            p *= cnt_c
                            if p == 0:
                                break
                        excl += sgn * p
                deg_sum += (3 ** self.d - 1) - excl
            n_edges_2 = deg_sum
        else:
            chunk_sz = 256
            for i0 in range(0, self.m, chunk_sz):
                i1 = min(self.m, i0 + chunk_sz)
                adj = pair_is_adj(self.verts_arr[i0:i1], self.verts_arr)
                n_edges_2 += int(np.sum(adj))
        assert abs(np.sum(self.e_counts) - n_edges_2) < 1e-9, (
            f"Edge count mismatch: {np.sum(self.e_counts)} vs {n_edges_2}"
        )
        assert abs(np.sum(self.ne_counts) - (self.m * (self.m - 1) - n_edges_2)) < 1e-9
        self.n_edges = n_edges_2 // 2

        # Precompute flattened sparse-scatter indices for super-fast orbits_to_u and u_to_orbits!
        # Wait: even faster — use dense matrix multiply inside each block:
        #   For block b in sector s:
        #     X_s = sum_b sum_a U[a] @ Xblk_b @ U[a].T
        #     Only rows R_s needed:
        #       X_s[R_s, :] = sum_b sum_a U_R[a] @ (Xblk_b @ U[a].T)
        #   And adjoint (M_s[R_s, :] weighted by L_s[ri]):
        #     Since M_s is G_0-invariant, sum_{ri} L_s[ri] * M_s[R_s[ri], :] ->
        #     For any Xblk_b:
        #       <sum_a U[a] Xblk_b U[a]^T, M_s> = d_ir * <Xblk_b, U[0]^T M_s U[0]>
        #     And by G_0 invariance of M_s:
        #       M_s[g(i), g(j)] = sign(g, i) sign(g, j) M_s[i, j]
        #       U_a[g(i), :] = sign(g, i) sum_c rho(g)_{ca} U_c[i, :]
        #     Therefore for EACH row ri in R_s, summing over all i in the orbit of ri:
        #       <U_R[a, ri, :], M_s[R_s[ri], :] @ U[a]> summed over a=0..d_ir-1 equals
        #       (1 / L_s[ri]) * sum_{i in orb(ri)} sum_a U[a, i, :]^T M_s[i, :] U[a]!
        #     So with exact weight L_s[ri]:
        #       Xblk_b = (1 / d_ir) * sum_a U_R[a]^T @ (diag(L_s) @ M_s[R_s, :]) @ U[a]  (symmetrized!)
        #     Wait — check Frobenius isometry with u_b = sqrt(d_ir) * pack_sym(Xblk_b)!
        #     <u, u'> = sum_b d_ir <Xblk_b, Xblk_b'> = <M_s, M_s'> = sum_k c_k g_k g_k'!
        #     So gradient wrt u_b of <M, X(u)> is (1/sqrt(d_ir)) * pack_sym(sym(sum_a U_R[a]^T (diag(L_s) M_s[R_s,:]) U[a]))!
        # Let's verify this EXACTLY to 1e-13 right now!
        self.blocks_p = blocks_p
        self.blocks_m = blocks_m
        self.block_offsets_p = offsets[: len(blocks_p)]
        self.block_offsets_m = offsets[len(blocks_p) :]
        self.iu_cache = {b["m"]: np.triu_indices(b["m"]) for b in self.blocks}
        self.off_mask_cache = {m: (iu[0] != iu[1]) for m, iu in self.iu_cache.items()}

        # Precompute j_hat and tr_hat
        g_j = np.ones(self.n_all, dtype=np.float64)
        self.j_hat = self.orbits_to_u(g_j)
        g_tr = np.zeros(self.n_all, dtype=np.float64)
        g_tr[: self.n_d] = 1.0
        self.tr_hat = self.orbits_to_u(g_tr)

        # Run full self-verification checks!
        self.build_stats = {
            "n": n,
            "d": self.d,
            "anchors": [list(a) for a in self.anchors],
            "k_step": self.k_step,
            "group": g_name,
            "G_size": self.G_size,
            "m_V": self.m,
            "n_edges": self.n_edges,
            "m_plus": m_plus,
            "m_minus": m_minus,
            "r_plus": self.r_p,
            "r_minus": self.r_m,
            "n_blocks": self.n_blocks,
            "max_blk": self.max_blk,
            "n_diag": self.n_d,
            "n_E": self.n_e,
            "n_NE": self.n_ne,
            "n_all": self.n_all,
            "tot_vars": self.tot_vars,
            "build_s": round(time.time() - t0, 3),
        }
        if verify:
            rng = np.random.default_rng(42)
            # Check dimension identity
            assert self.n_d + self.n_e + self.n_ne == self.tot_vars, (
                f"Dim identity failed: {self.n_d}+{self.n_e}+{self.n_ne} != {self.tot_vars}"
            )
            # Check random orbit round-trip + Frobenius isometry
            g_rand = rng.standard_normal(self.n_all)
            u_rand = self.orbits_to_u(g_rand)
            g_rt = self.u_to_orbits(u_rand)
            inv_err = float(np.max(np.abs(g_rand - g_rt)))
            lhs = float(np.dot(u_rand, u_rand))
            rhs = float(np.dot(self.all_counts, g_rand * g_rand))
            iso_err = abs(lhs - rhs) / max(1.0, rhs)
            # Check J_hat rank-1 property: <j_hat, j_hat> == m^2, <j_hat, tr_hat> == m
            j_err = abs(float(np.dot(self.j_hat, self.j_hat)) - float(self.m * self.m)) / float(self.m * self.m)
            tr_err = abs(float(np.dot(self.tr_hat, self.tr_hat)) - float(self.m)) / float(self.m)
            # Check random u round-trip
            u_rand2 = rng.standard_normal(self.tot_vars)
            g2 = self.u_to_orbits(u_rand2)
            u2 = self.orbits_to_u(g2)
            full_err = float(np.max(np.abs(u_rand2 - u2)))
            assert inv_err < 1e-11, f"inv_err={inv_err}"
            assert iso_err < 1e-11, f"iso_err={iso_err}"
            assert j_err < 1e-12, f"j_err={j_err}"
            assert tr_err < 1e-12, f"tr_err={tr_err}"
            assert full_err < 1e-11, f"full_err={full_err}"
            self.build_stats["inv_err"] = inv_err
            self.build_stats["iso_err"] = iso_err
            self.build_stats["j_err"] = j_err
            self.build_stats["full_err"] = full_err

        if verbose:
            s = self.build_stats
            print(
                f"[BUILD C_{n}^{self.d} k={self.k_step} {self.anchors}] {g_name} (|G|={self.G_size}) "
                f"|V|={self.m} |E|={self.n_edges} m+/m-={m_plus}/{m_minus} r+/r-={self.r_p}/{self.r_m} "
                f"orbs={self.n_d}+{self.n_e}+{self.n_ne}={self.n_all} tot={self.tot_vars} max_blk={self.max_blk} "
                f"inv={s.get('inv_err', -1):.1e} iso={s.get('iso_err', -1):.1e} ({s['build_s']:.2f}s)",
                flush=True,
            )

    def orbits_to_u(self, g: np.ndarray) -> np.ndarray:
        """Exact isometric map: orbit values g -> scaled block-PSD vector u."""
        M_p = self.s_p0 * g[self.oid_p0] + self.s_p1 * g[self.oid_p1]
        WM_p = self.w_p * M_p
        u = np.empty(self.tot_vars, dtype=np.float64)
        for b, off in zip(self.blocks_p, self.block_offsets_p):
            d_ir = b["d_ir"]
            m_bl = b["m"]
            U_all = b["U"]
            U_R = b["U_R"]
            acc = np.zeros((m_bl, m_bl), dtype=np.float64)
            for a in range(d_ir):
                acc += U_R[a].T @ (WM_p @ U_all[a])
            acc = 0.5 * (acc + acc.T) / math.sqrt(float(d_ir))
            iu = self.iu_cache[m_bl]
            v = acc[iu].copy()
            v[self.off_mask_cache[m_bl]] *= math.sqrt(2.0)
            u[off : off + len(v)] = v
        if self.m_minus:
            M_m = g[self.oid_m0] - g[self.oid_m1]
            WM_m = self.w_m * M_m
            for b, off in zip(self.blocks_m, self.block_offsets_m):
                d_ir = b["d_ir"]
                m_bl = b["m"]
                U_all = b["U"]
                U_R = b["U_R"]
                acc = np.zeros((m_bl, m_bl), dtype=np.float64)
                for a in range(d_ir):
                    acc += U_R[a].T @ (WM_m @ U_all[a])
                acc = 0.5 * (acc + acc.T) / math.sqrt(float(d_ir))
                iu = self.iu_cache[m_bl]
                v = acc[iu].copy()
                v[self.off_mask_cache[m_bl]] *= math.sqrt(2.0)
                u[off : off + len(v)] = v
        return u

    def u_to_orbits(self, u: np.ndarray) -> np.ndarray:
        """Exact adjoint/inverse map: scaled block-PSD vector u -> orbit values g."""
        M_p = np.zeros((self.r_p, self.m_plus), dtype=np.float64)
        for b, off in zip(self.blocks_p, self.block_offsets_p):
            d_ir = b["d_ir"]
            m_bl = b["m"]
            nv = m_bl * (m_bl + 1) // 2
            iu = self.iu_cache[m_bl]
            vals = u[off : off + nv].copy()
            vals[self.off_mask_cache[m_bl]] /= math.sqrt(2.0)
            Xblk = np.zeros((m_bl, m_bl), dtype=np.float64)
            Xblk[iu] = vals
            Xblk[(iu[1], iu[0])] = vals
            Xblk /= math.sqrt(float(d_ir))
            U_all = b["U"]
            U_R = b["U_R"]
            for a in range(d_ir):
                M_p += (U_R[a] @ Xblk) @ U_all[a].T
        WM_p = self.w_p * M_p
        acc = np.zeros(self.n_all, dtype=np.float64)
        np.add.at(acc, self.oid_p0, self.s_p0 * WM_p)
        if np.any(self.is_PP):
            np.add.at(acc, self.oid_p1[self.is_PP], WM_p[self.is_PP])
        if self.m_minus:
            M_m = np.zeros((self.r_m, self.m_minus), dtype=np.float64)
            for b, off in zip(self.blocks_m, self.block_offsets_m):
                d_ir = b["d_ir"]
                m_bl = b["m"]
                nv = m_bl * (m_bl + 1) // 2
                iu = self.iu_cache[m_bl]
                vals = u[off : off + nv].copy()
                vals[self.off_mask_cache[m_bl]] /= math.sqrt(2.0)
                Xblk = np.zeros((m_bl, m_bl), dtype=np.float64)
                Xblk[iu] = vals
                Xblk[(iu[1], iu[0])] = vals
                Xblk /= math.sqrt(float(d_ir))
                U_all = b["U"]
                U_R = b["U_R"]
                for a in range(d_ir):
                    M_m += (U_R[a] @ Xblk) @ U_all[a].T
            WM_m = self.w_m * M_m
            np.add.at(acc, self.oid_m0, WM_m)
            np.add.at(acc, self.oid_m1, -WM_m)
        return acc * self.inv_all_counts

    def prox_psd(self, u: np.ndarray, tr1: bool = False) -> tuple[np.ndarray, float]:
        """Exact Euclidean projection onto PSD cone (or spectrahedron {X>=0, tr(X)=1})."""
        out = np.empty_like(u)
        if not tr1:
            min_ev = float("inf")
            for b, off in zip(self.blocks, self.var_offsets):
                m_bl = b["m"]
                nv = m_bl * (m_bl + 1) // 2
                iu = self.iu_cache[m_bl]
                vals = u[off : off + nv].copy()
                vals[self.off_mask_cache[m_bl]] /= math.sqrt(2.0)
                M = np.zeros((m_bl, m_bl), dtype=np.float64)
                M[iu] = vals
                M[(iu[1], iu[0])] = vals
                ev, ec = np.linalg.eigh(M)
                if ev[0] < min_ev:
                    min_ev = float(ev[0])
                evp = np.maximum(0.0, ev)
                Mp = (ec * evp) @ ec.T
                v = Mp[iu].copy()
                v[self.off_mask_cache[m_bl]] *= math.sqrt(2.0)
                out[off : off + nv] = v
            return out, min_ev

        # Spectrahedron projection: weighted simplex over eigenvalues with mult d_ir!
        ev_list, ec_list, d_list = [], [], []
        all_ev, all_w = [], []
        for b, off in zip(self.blocks, self.var_offsets):
            d_ir = b["d_ir"]
            m_bl = b["m"]
            nv = m_bl * (m_bl + 1) // 2
            iu = self.iu_cache[m_bl]
            vals = u[off : off + nv].copy()
            vals[self.off_mask_cache[m_bl]] /= math.sqrt(2.0)
            M = np.zeros((m_bl, m_bl), dtype=np.float64)
            M[iu] = vals
            M[(iu[1], iu[0])] = vals
            ev, ec = np.linalg.eigh(M)
            # Note: u_b = sqrt(d_ir) * pack(Xblk), so trace = sum_b sqrt(d_ir) * tr(u_b)!
            # In unscaled Xblk coords: lam_X = ev / sqrt(d_ir), total trace = sum d_ir * lam_X = 1.
            # Projection minimizes sum d_ir (lam_X - ev/sqrt(d_ir))^2 = sum (ev - sqrt(d_ir)*lam_X)^2
            # Setting x_i = lam_X_i: min sum d_ir (x_i - y_i)^2 s.t. x_i >= 0, sum d_ir x_i = 1
            # => x_i = max(0, y_i - tau), then new ev = sqrt(d_ir) * x_i!
            sd = math.sqrt(float(d_ir))
            ev_list.append(ev / sd)
            ec_list.append(ec)
            d_list.append(d_ir)
            all_ev.append(ev / sd)
            all_w.append(np.full(m_bl, float(d_ir), dtype=np.float64))
        ev_cat = np.concatenate(all_ev)
        w_cat = np.concatenate(all_w)
        order = np.argsort(-ev_cat)
        es = ev_cat[order]
        ws = w_cat[order]
        cw = np.cumsum(ws)
        ce = np.cumsum(ws * es)
        taus = (ce - 1.0) / cw
        valid = np.nonzero(es > taus)[0]
        tau = float(taus[valid[-1]])
        min_ev = float("inf")
        for b, off, y, ec, d_ir in zip(self.blocks, self.var_offsets, ev_list, ec_list, d_list):
            m_bl = b["m"]
            nv = m_bl * (m_bl + 1) // 2
            iu = self.iu_cache[m_bl]
            xp = np.maximum(0.0, y - tau)
            if xp[0] < min_ev:
                min_ev = float(xp[0])
            evp = math.sqrt(float(d_ir)) * xp
            Mp = (ec * evp) @ ec.T
            v = Mp[iu].copy()
            v[self.off_mask_cache[m_bl]] *= math.sqrt(2.0)
            out[off : off + nv] = v
        return out, min_ev

    def min_and_max_eig(self, u: np.ndarray) -> tuple[float, float]:
        """Exact min and max eigenvalue of the full matrix represented by u."""
        lo, hi = float("inf"), -float("inf")
        for b, off in zip(self.blocks, self.var_offsets):
            d_ir = b["d_ir"]
            m_bl = b["m"]
            nv = m_bl * (m_bl + 1) // 2
            iu = self.iu_cache[m_bl]
            vals = u[off : off + nv].copy()
            vals[self.off_mask_cache[m_bl]] /= math.sqrt(2.0)
            M = np.zeros((m_bl, m_bl), dtype=np.float64)
            M[iu] = vals
            M[(iu[1], iu[0])] = vals
            ev = np.linalg.eigvalsh(M) / math.sqrt(float(d_ir))
            if ev[0] < lo:
                lo = float(ev[0])
            if ev[-1] > hi:
                hi = float(ev[-1])
        return lo, hi


if __name__ == "__main__":
    print("=== Testing S_5 and B_4 exact Schur orthogonality ===")
    s5, irr5 = _s5_irreps()
    print(f"S_5 OK: |G|={len(s5)}, dims={[d for _, d, _ in irr5]}")
    b4, irrb4 = _b4_irreps()
    print(f"B_4 OK: |G|={len(b4)}, dims={[d for _, d, _ in irrb4]}")

    print("\n=== Goal A: C_7^4 3-step & C_5^4 3-step block structures ===")
    goal_a_specs = [
        (7, ((0,0,0,0), (2,2,2,2), (5,5,5,5))),
        (7, ((0,0,0,0), (0,0,0,2), (0,0,0,5))),
        (7, ((0,0,0,0), (0,0,2,2), (0,0,5,5))),
        (7, ((0,0,0,0), (0,2,2,2), (0,5,5,5))),
        (7, ((0,0,0,0), (2,2,0,0), (0,0,2,2))),
        (7, ((0,0,0,0), (3,3,0,0), (0,0,3,3))),
        (5, ((0,0,0,0), (2,2,0,0), (0,0,2,2))),
        (5, ((0,0,0,0), (2,2,2,0), (0,2,2,2))),
        (5, ((0,0,0,0), (2,2,2,2), (0,2,2,2))),
        (5, ((0,0,0,0), (2,2,0,0), (0,2,2,0))),
        (5, ((0,0,0,0), (0,0,2,2), (2,2,0,2))),
    ]
    for n, anc in goal_a_specs:
        ExactOrbitTransform(n, anc, verbose=True)

    print("\n=== Goal B: C_7^5 2-step block structures ===")
    goal_b_specs = [
        (7, ((0,0,0,0,0), (0,0,0,0,3))),
        (7, ((0,0,0,0,0), (0,0,0,0,2))),
        (7, ((0,0,0,0,0), (3,3,3,3,3))),
        (7, ((0,0,0,0,0), (2,2,2,2,2))),
    ]
    for n, anc in goal_b_specs:
        ExactOrbitTransform(n, anc, verbose=True)
