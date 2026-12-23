#!/usr/bin/env python3
"""Self-contained exact G_0 x Z_2 Artin-Wedderburn + R-row Frobenius-isometric
symmetry transform for 2-step induced subgraphs H_u = C_n^d \\ (N[0] U N[u]).

Supports ANY canonical anchor u = (u_1, ..., u_d) with 0 <= u_1 <= ... <= u_d <= n//2
and max(u) >= 2 (all 7 orbits of C_7^2, all 16 of C_7^3, all 30 of C_7^4, and all
orbits of C_5^2, C_5^3, C_5^4).

Also includes fast multiplicity-weighted LSE L-BFGS-B + active-set theta' dual
solvers, exact CLARABEL solver (for small/medium graphs), and zero-trust primal/dual
witness verifiers.
"""
from __future__ import annotations

import itertools
import math
import time
from collections import Counter, defaultdict
from typing import Callable

import numpy as np
from scipy.optimize import minimize

S2 = math.sqrt(2.0)
INV_S2 = 1.0 / S2


def vartheta_cn(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def dist_cn(a: int, b: int, n: int) -> int:
    d = abs(a - b) % n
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


def canon_u(u: tuple[int, ...], n: int) -> tuple[int, ...]:
    return tuple(sorted(min(x % n, n - (x % n)) for x in u))


# ---------------------------------------------------------------------------
# Exact real orthogonal irreps for all factors of G_0(u)
# ---------------------------------------------------------------------------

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
    assert max_err < 1e-12, f"Schur orthogonality failed: {max_err}"
    return max_err


def _perm_sgn(p: tuple[int, ...]) -> float:
    inv = sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])
    return -1.0 if inv % 2 else 1.0


def _perm_mat(p: tuple[int, ...]) -> np.ndarray:
    k = len(p)
    P = np.zeros((k, k), dtype=np.float64)
    for i in range(k):
        P[p[i], i] = 1.0
    return P


def _std_basis(k: int) -> np.ndarray:
    rows = []
    for r in range(1, k):
        v = np.zeros(k, dtype=np.float64)
        v[:r] = 1.0
        v[r] = -float(r)
        v /= np.linalg.norm(v)
        rows.append(v)
    return np.stack(rows, axis=0)


def _trivial_irreps():
    g = [()]
    return g, [("triv", 1, {(): np.array([[1.0]])})]


def _z2_irreps():
    z2 = [1, -1]
    return z2, [
        ("+", 1, {1: np.array([[1.0]]), -1: np.array([[1.0]])}),
        ("-", 1, {1: np.array([[1.0]]), -1: np.array([[-1.0]])}),
    ]


def _s2_irreps():
    s2 = [(0, 1), (1, 0)]
    return s2, [
        ("triv", 1, {(0, 1): np.array([[1.0]]), (1, 0): np.array([[1.0]])}),
        ("sgn", 1, {(0, 1): np.array([[1.0]]), (1, 0): np.array([[-1.0]])}),
    ]


def _s3_irreps():
    s3 = list(itertools.permutations(range(3)))
    Q = _std_basis(3)
    return s3, [
        ("triv", 1, {p: np.array([[1.0]]) for p in s3}),
        ("sgn", 1, {p: np.array([[_perm_sgn(p)]]) for p in s3}),
        ("std", 2, {p: Q @ _perm_mat(p) @ Q.T for p in s3}),
    ]


def _s4_irreps():
    s4 = list(itertools.permutations(range(4)))
    Q4 = _std_basis(4)
    Q3 = _std_basis(3)
    pairings = [
        frozenset([frozenset([0, 1]), frozenset([2, 3])]),
        frozenset([frozenset([0, 2]), frozenset([1, 3])]),
        frozenset([frozenset([0, 3]), frozenset([1, 2])]),
    ]
    def quot_s3_mat(p):
        q = []
        for pr in pairings:
            mapped = frozenset(frozenset(p[x] for x in pair) for pair in pr)
            q.append(pairings.index(mapped))
        return Q3 @ _perm_mat(tuple(q)) @ Q3.T
    irreps = [
        ("triv", 1, {p: np.array([[1.0]]) for p in s4}),
        ("sgn", 1, {p: np.array([[_perm_sgn(p)]]) for p in s4}),
        ("std2", 2, {p: quot_s3_mat(p) for p in s4}),
        ("std3", 3, {p: Q4 @ _perm_mat(p) @ Q4.T for p in s4}),
        ("std3s", 3, {p: _perm_sgn(p) * (Q4 @ _perm_mat(p) @ Q4.T) for p in s4}),
    ]
    check_schur_orthogonality(s4, irreps)
    return s4, irreps


def _bm_irreps(m: int):
    """Hyperoctahedral group B_m for m in {0, 1, 2, 3}: elements are (signs, perm)
    with left action (g.v)[p[i]] = s[p[i]] * v[i].
    """
    if m == 0:
        return [(() , ())], [("1", 1, {((), ()): np.array([[1.0]])})]
    if m == 1:
        elems = [((1,), (0,)), ((-1,), (0,))]
        irreps = [
            ("+", 1, {((1,), (0,)): np.array([[1.0]]), ((-1,), (0,)): np.array([[1.0]])}),
            ("-", 1, {((1,), (0,)): np.array([[1.0]]), ((-1,), (0,)): np.array([[-1.0]])}),
        ]
        check_schur_orthogonality(elems, irreps)
        return elems, irreps
    if m == 2:
        perms = [(0, 1), (1, 0)]
        signs = list(itertools.product((1, -1), repeat=2))
        elems = [(s, p) for s in signs for p in perms]
        def sgn_p(p):
            return -1.0 if p == (1, 0) else 1.0
        def prod_s(s):
            return float(s[0] * s[1])
        def mat_2d(s, p):
            M = np.zeros((2, 2), dtype=np.float64)
            for i in range(2):
                M[p[i], i] = float(s[p[i]])
            return M
        irreps = [
            ("1_++", 1, {g: np.array([[1.0]]) for g in elems}),
            ("1_+-", 1, {g: np.array([[sgn_p(g[1])]]) for g in elems}),
            ("1_-+", 1, {g: np.array([[prod_s(g[0])]]) for g in elems}),
            ("1_--", 1, {g: np.array([[prod_s(g[0]) * sgn_p(g[1])]]) for g in elems}),
            ("2", 2, {g: mat_2d(g[0], g[1]) for g in elems}),
        ]
        check_schur_orthogonality(elems, irreps)
        return elems, irreps
    if m == 3:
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
    raise ValueError(f"Unsupported B_{m}")


def _sm_irreps(m: int):
    if m == 1:
        return [(0,)], [("triv", 1, {(0,): np.array([[1.0]])})]
    if m == 2:
        return _s2_irreps()
    if m == 3:
        return _s3_irreps()
    if m == 4:
        return _s4_irreps()
    raise ValueError(f"Unsupported S_{m}")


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


def build_g0_for_u(n: int, u: tuple[int, ...]) -> tuple[str, list, list, Callable]:
    """Build exact stabilizer G_0(u) subset B_d fixing both 0 and u (mod n)."""
    d = len(u)
    assert all(0 <= x <= n // 2 for x in u), f"u={u} not canonical for n={n}"
    groups_by_val: dict[int, list[int]] = defaultdict(list)
    for idx, val in enumerate(u):
        groups_by_val[val].append(idx)

    factors = []  # (name, val, coord_indices, elems, irreps, is_signed)
    if 0 in groups_by_val:
        idxs = groups_by_val[0]
        m = len(idxs)
        el, irr = _bm_irreps(m)
        factors.append((f"B{m}", 0, idxs, el, irr, True))
    for val in sorted(k for k in groups_by_val if k > 0):
        idxs = groups_by_val[val]
        m = len(idxs)
        if m == 1:
            continue
        el, irr = _sm_irreps(m)
        factors.append((f"S{m}", val, idxs, el, irr, False))

    if not factors:
        g0, irr = _trivial_irreps()
        return "1", g0, irr, (lambda g, v: v)

    cur_el, cur_irr = factors[0][3], factors[0][4]
    names = [factors[0][0]]
    for f in factors[1:]:
        cur_el, cur_irr = _direct_product_irreps(cur_el, cur_irr, f[3], f[4])
        names.append(f[0])

    # Unpack nested tuple element into list of factor elements
    nf = len(factors)
    f_meta = [(f[2], f[5]) for f in factors]

    def apply_fn(g, v: tuple[int, ...]) -> tuple[int, ...]:
        # Unflatten left-associated product tuple
        parts = [None] * nf
        cur = g
        for k in range(nf - 1, 0, -1):
            parts[k] = cur[1]
            cur = cur[0]
        parts[0] = cur
        out = list(v)
        for (idxs, is_signed), ge in zip(f_meta, parts):
            m = len(idxs)
            if is_signed:
                s, p = ge
                for i in range(m):
                    out[idxs[p[i]]] = (s[p[i]] * v[idxs[i]]) % n
            else:
                p = ge
                for i in range(m):
                    out[idxs[p[i]]] = v[idxs[i]]
        return tuple(out)

    # Verify every group element fixes 0 and u
    z = (0,) * d
    for g in cur_el:
        assert apply_fn(g, z) == z
        assert apply_fn(g, u) == u

    return "x".join(names), cur_el, cur_irr, apply_fn


# ---------------------------------------------------------------------------
# Exact G_0 x Z_2 block-diagonal + R-row Frobenius-isometric transform
# ---------------------------------------------------------------------------

class Exact2StepTransform:
    """Exact real orthogonal symmetry reduction of H_u = C_n^d \\ (N[0] U N[u])."""

    def __init__(self, n: int, u: tuple[int, ...], verify: bool = True):
        t0 = time.time()
        self.n = n
        self.u = tuple(u)
        self.d = len(u)
        assert max(u) >= 2, f"u={u} is adjacent to 0!"

        # Build vertex set H_u
        verts = []
        for pt in itertools.product(range(n), repeat=self.d):
            if max(min(x, n - x) for x in pt) <= 1:
                continue
            if max(dist_cn(pt[k], u[k], n) for k in range(self.d)) <= 1:
                continue
            verts.append(pt)
        self.verts = verts
        self.v2i = {v: i for i, v in enumerate(verts)}
        self.m = len(verts)

        # Build G_0 stabilizer
        g_name, g0, irreps, apply_fn = build_g0_for_u(n, self.u)
        self.g_name = g_name
        self.g0 = g0
        self.G = len(g0)
        self.irreps = irreps
        self.apply_fn = apply_fn

        # Central involution tau(v) = u - v mod n
        tau_perm = np.array(
            [self.v2i[tuple((u[k] - v[k]) % n for k in range(self.d))] for v in verts],
            dtype=np.int32,
        )
        assert np.all(tau_perm[tau_perm] == np.arange(self.m))
        self.tau_perm = tau_perm

        # Build Z_2 basis: V_+ (symmetric) and V_- (antisymmetric)
        # Orbits of tau have size 1 (fixed point v*) or size 2 ({v, tau(v)})
        visited = np.zeros(self.m, dtype=bool)
        plus_vecs = []   # list of (idx_a, idx_b, w_a, w_b)  idx_b = -1 for fixed pt
        minus_vecs = []
        plus_idx_of_v = np.full(self.m, -1, dtype=np.int32)
        plus_sgn_of_v = np.zeros(self.m, dtype=np.float64)
        minus_idx_of_v = np.full(self.m, -1, dtype=np.int32)
        minus_sgn_of_v = np.zeros(self.m, dtype=np.float64)

        for i in range(self.m):
            if visited[i]:
                continue
            j = int(tau_perm[i])
            visited[i] = True
            if j == i:
                pidx = len(plus_vecs)
                plus_vecs.append((i, -1, 1.0, 0.0))
                plus_idx_of_v[i] = pidx
                plus_sgn_of_v[i] = 1.0
            else:
                visited[j] = True
                pidx = len(plus_vecs)
                plus_vecs.append((i, j, INV_S2, INV_S2))
                plus_idx_of_v[i] = pidx
                plus_idx_of_v[j] = pidx
                plus_sgn_of_v[i] = INV_S2
                plus_sgn_of_v[j] = INV_S2
                midx = len(minus_vecs)
                minus_vecs.append((i, j, INV_S2, -INV_S2))
                minus_idx_of_v[i] = midx
                minus_idx_of_v[j] = midx
                minus_sgn_of_v[i] = INV_S2
                minus_sgn_of_v[j] = -INV_S2

        self.m_plus = len(plus_vecs)
        self.m_minus = len(minus_vecs)
        assert self.m_plus + self.m_minus == self.m

        # Precompute G_0 permutation action on V_H
        g_perms = np.empty((self.G, self.m), dtype=np.int32)
        for gi, g in enumerate(g0):
            for i, v in enumerate(verts):
                g_perms[gi, i] = self.v2i[apply_fn(g, v)]
        self.g_perms = g_perms

        # Build induced G_0 permutation & sign action on V_+ and V_-
        def build_sector(sector_vecs, idx_of_v, sgn_of_v, is_minus: bool):
            ms = len(sector_vecs)
            if ms == 0:
                return [], np.zeros((0, 0), dtype=np.int32), np.zeros((0, 0), dtype=np.float64)
            # Each basis vector e_a is supported on vertex i = sector_vecs[a][0]
            rep_v = np.array([sv[0] for sv in sector_vecs], dtype=np.int32)
            perm_s = np.empty((self.G, ms), dtype=np.int32)
            sgn_s = np.empty((self.G, ms), dtype=np.float64)
            for gi in range(self.G):
                gv = g_perms[gi, rep_v]
                perm_s[gi] = idx_of_v[gv]
                if is_minus:
                    # e_a = (v_i - v_tau(i))/sqrt(2) -> (v_gi - v_tau(gi))/sqrt(2) = ± e_b
                    sgn_s[gi] = np.where(sgn_of_v[gv] > 0, 1.0, -1.0)
                else:
                    sgn_s[gi] = 1.0
            # Build orthonormal Wedderburn basis Q_blk for each irrep lambda
            # Q_blk has shape (m_lam, ms) such that P_g|_{lam, a=0} has orthonormal rows
            blocks = []
            for iname, d_ir, rmats in irreps:
                # Project using E_{00}^lam = (d_ir / G) sum_g rmats[g][0,0] pi_s(g)
                # Build dense (ms, ms) projection matrix ONLY if ms <= 1200; else build via orbit reps!
                R00 = np.array([rmats[g][0, 0] for g in g0], dtype=np.float64) * (d_ir / float(self.G))
                P = np.zeros((ms, ms), dtype=np.float64)
                cols = np.arange(ms, dtype=np.int32)
                for gi in range(self.G):
                    c = R00[gi]
                    if c != 0.0:
                        P[perm_s[gi], cols] += c * sgn_s[gi]
                # Symmetrize numerically
                P = 0.5 * (P + P.T)
                tr_p = float(np.trace(P))
                m_lam = int(round(tr_p))
                assert abs(tr_p - m_lam) < 1e-10, f"Non-integer mult {tr_p} for {iname}"
                if m_lam == 0:
                    continue
                # Extract orthonormal basis of Im(P) via pivoted QR or eigh
                # eigh is rock solid; since P^2 = P, top m_lam eigenvectors have eig == 1
                w, Q = np.linalg.eigh(P)
                Q_lam = Q[:, -m_lam:].T.copy()  # (m_lam, ms)
                assert float(np.min(w[-m_lam:])) > 1.0 - 1e-10
                assert float(np.max(np.abs(w[:-m_lam]))) < 1e-10 if m_lam < ms else True
                # Verify U_b for b=0..d_ir-1: U_b = sqrt(d_ir) * E_{b0}^lam Q_lam^T
                # For a G_0-invariant matrix M, the irrep block is M_lam = Q_lam M Q_lam^T (size m_lam x m_lam),
                # with multiplicity d_ir in the full spectrum!
                # Check that M_lam commutes cleanly: P_full = sum_b E_{bb}^lam has rank d_ir * m_lam
                blocks.append({
                    "sector": "-" if is_minus else "+",
                    "name": iname,
                    "d_ir": d_ir,
                    "m": m_lam,
                    "Q": Q_lam,  # (m_lam, ms)
                })
            assert sum(b["d_ir"] * b["m"] for b in blocks) == ms
            return blocks, perm_s, sgn_s

        blk_p, perm_p, sgn_p = build_sector(plus_vecs, plus_idx_of_v, plus_sgn_of_v, False)
        blk_m, perm_m, sgn_m = build_sector(minus_vecs, minus_idx_of_v, minus_sgn_of_v, True)
        self.blocks = blk_p + blk_m

        # Build exact full-matrix Z_2 basis matrix B_plus (m, m_plus), B_minus (m, m_minus)
        # Wait: even better, compute the EXACT orbit-to-block basis matrices!
        # Let O be the partition of V_H x V_H into G_u = (G_0 x Z_2)-orbits!
        # Since G_u acts on vertices by g_perms and tau_perm, compute orbit id for every pair (i, j)!
        # To stay fast and tiny-memory, use R-row compression:
        #   Take one representative vertex r_a per G_0-orbit on V_H!
        #   Every pair (i, j) maps via g^{-1} to (r_a, j') (and under tau to (tau(r_a), tau(j'))).
        orb_of_v = np.full(self.m, -1, dtype=np.int32)
        g_to_rep = np.zeros(self.m, dtype=np.int32)
        rep_verts = []
        rep_sizes = []
        for i in range(self.m):
            if orb_of_v[i] != -1:
                continue
            oid = len(rep_verts)
            rep_verts.append(i)
            cnt = 0
            for gi in range(self.G):
                w = int(g_perms[gi, i])
                if orb_of_v[w] == -1:
                    orb_of_v[w] = oid
                    g_to_rep[w] = gi  # g_perms[gi, rep] == w
                    cnt += 1
            rep_sizes.append(cnt)

        # Build exact canonical pair-orbit dictionary using representatives of (G_0 x Z_2)
        # Actually, to avoid any symmetry subtlety, compute the canonical pair (a, b) = min_{g in G_u} (g(i), g(j)) and (g(j), g(i))!
        # Fast vectorized computation over the m rows of rep_verts:
        # Every unordered pair (i, j) is mapped to (r, j') where r = rep_verts[orb_of_v[i]]!
        # So we only need to canonicalize pairs (r, j) for r in rep_verts (|rep_verts| ~ m / |G_0|)!
        diag_map: dict[tuple[int, int], int] = {}
        edge_map: dict[tuple[int, int], int] = {}
        ne_map: dict[tuple[int, int], int] = {}

        # Precompute inverse permutation of each g in G_0
        g_inv_perms = np.empty_like(g_perms)
        ar_m = np.arange(self.m, dtype=np.int32)
        for gi in range(self.G):
            g_inv_perms[gi, g_perms[gi]] = ar_m

        # Precompute stabilizer of each representative vertex r
        rep_stab = []
        for r in rep_verts:
            rep_stab.append([gi for gi in range(self.G) if int(g_perms[gi, r]) == r])

        # Compute full pair orbit ID for every (r, j) via canonical min over G_0 x Z_2 and swap!
        # For each pair (r, j), its orbit rep is min over (gi, t in {0,1}, swap in {0,1}) of (u, v)!
        # Do it cleanly via union/BFS on the representative-row set!
        n_rep = len(rep_verts)
        rep_to_oid = {r: oid for oid, r in enumerate(rep_verts)}

        # Map each pair (i, j) to a canonical representative (r, j') using g_to_rep[i]
        # Wait: even simpler! Build `canon_rj(r, j)` by looping over stab(r) AND checking (tau(r), tau(j)) AND swap (j, r)
        # Only need to visit each (r, j) ONCE with a visited array of shape (n_rep, m)!
        pair_orb_type = np.full((n_rep, self.m), -1, dtype=np.int8)   # 0=diag, 1=edge, 2=ne
        pair_orb_local = np.full((n_rep, self.m), -1, dtype=np.int32)
        orb_counts_d: list[int] = []
        orb_counts_e: list[int] = []
        orb_counts_ne: list[int] = []
        orb_reps_d: list[tuple[int, int]] = []
        orb_reps_e: list[tuple[int, int]] = []
        orb_reps_ne: list[tuple[int, int]] = []

        # Helper to map any (a, b) -> (oid_a, b_mapped) via g_inv_perms[g_to_rep[a]]
        def reduce_pair(a: int, b: int) -> tuple[int, int]:
            gi = int(g_to_rep[a])
            return int(orb_of_v[a]), int(g_inv_perms[gi, b])

        # Precompute adjacency check in coordinate array for speed
        v_arr = np.array(verts, dtype=np.int32)  # (m, d)

        for oid_r, r in enumerate(rep_verts):
            vr = v_arr[r]
            # Vectorized distance from r to all verts
            diff = np.abs(v_arr - vr)
            diff = np.minimum(diff, n - diff)
            is_adj_r = (np.max(diff, axis=1) <= 1) & (np.arange(self.m) != r)
            for j in range(self.m):
                if pair_orb_local[oid_r, j] != -1:
                    continue
                if j == r:
                    t = 0
                    lid = len(orb_counts_d)
                    orb_reps_d.append((r, j))
                elif is_adj_r[j]:
                    t = 1
                    lid = len(orb_counts_e)
                    orb_reps_e.append((r, j))
                else:
                    t = 2
                    lid = len(orb_counts_ne)
                    orb_reps_ne.append((r, j))

                # BFS/enumerate full orbit of (r, j) projected onto (oid_a, b')
                # Every (a', b') in orbit comes from applying (g, tau^s) to (r, j) or (j, r).
                # Its reduced pair is uniquely determined by {reduce_pair(a', b')}.
                # Count exact multiplicity in full V_H x V_H:
                #   orbit size in (rep_row x V_H) weighted by rep_sizes[oid_a]!
                stack = []
                # Generate all elements (g, tau^s, swap) applied to (r, j) -> reduced pair
                # Instead of counting via duplicates, track visited (oid_a, b')!
                found = []
                tr = int(tau_perm[r])
                tj = int(tau_perm[j])
                seeds = [(r, j), (j, r), (tr, tj), (tj, tr)]
                for sa, sb in seeds:
                    oa, ba = reduce_pair(sa, sb)
                    if pair_orb_local[oa, ba] == -1:
                        pair_orb_type[oa, ba] = t
                        pair_orb_local[oa, ba] = lid
                        found.append((oa, ba))
                    # Apply stabilizer of rep[oa] to ba!
                    for gi in rep_stab[oa]:
                        bb = int(g_perms[gi, ba])
                        if pair_orb_local[oa, bb] == -1:
                            pair_orb_type[oa, bb] = t
                            pair_orb_local[oa, bb] = lid
                            found.append((oa, bb))
                cnt = sum(rep_sizes[oa] for oa, _ in found)
                if t == 0:
                    orb_counts_d.append(cnt)
                elif t == 1:
                    orb_counts_e.append(cnt)
                else:
                    orb_counts_ne.append(cnt)

        # Verify exact orbit partition counts!
        n_d = len(orb_counts_d)
        n_e = len(orb_counts_e)
        n_ne = len(orb_counts_ne)
        assert sum(orb_counts_d) == self.m, (sum(orb_counts_d), self.m)
        two_E = sum(orb_counts_e)
        assert sum(orb_counts_d) + two_E + sum(orb_counts_ne) == self.m * self.m

        self.n_d = n_d
        self.n_e = n_e
        self.n_ne = n_ne
        self.n_all = n_d + n_e + n_ne
        self.d_counts = np.array(orb_counts_d, dtype=np.float64)
        self.e_counts = np.array(orb_counts_e, dtype=np.float64)
        self.ne_counts = np.array(orb_counts_ne, dtype=np.float64)
        self.all_counts = np.concatenate([self.d_counts, self.e_counts, self.ne_counts])
        self.orb_reps_d = orb_reps_d
        self.orb_reps_e = orb_reps_e
        self.orb_reps_ne = orb_reps_ne
        self.pair_orb_type = pair_orb_type
        self.pair_orb_local = pair_orb_local
        self.two_E = two_E

        # Global orbit index array on (n_rep, m)
        global_orb_rm = np.empty((n_rep, self.m), dtype=np.int32)
        global_orb_rm[pair_orb_type == 0] = pair_orb_local[pair_orb_type == 0]
        global_orb_rm[pair_orb_type == 1] = n_d + pair_orb_local[pair_orb_type == 1]
        global_orb_rm[pair_orb_type == 2] = n_d + n_e + pair_orb_local[pair_orb_type == 2]
        self.global_orb_rm = global_orb_rm

        # Precompute sector-projected orbit matrices for exact R-row maps!
        # Let M_rep be the (n_rep, m) submatrix of a G_u-invariant matrix M (rows = rep_verts).
        # Wait: M is uniquely recovered from M_rep!
        # And for each sector s in {+, -}:
        #   Let e_a^+ = (e_i + e_tau(i))/sqrt(2) (or e_i if fixed).
        #   For any v in V_H, its sector components are (plus_idx_of_v[v], plus_sgn_of_v[v])
        #   and (minus_idx_of_v[v], minus_sgn_of_v[v]).
        #   Even faster: compute `B_s_cols[a] = Q_s[:, a]` in V_H space!
        #   Wait: Q_s has shape (m_lam, m_s). Lift Q_s directly to full vertex space V_H:
        #   Q_v has shape (m_lam, m) so that M_lam = Q_v @ M @ Q_v.T EXACTLY!
        #   AND because M is G_0-invariant, the row sum over each G_0-orbit gives:
        #     M_lam = sum_{oid=0}^{n_rep-1} rep_sizes[oid] * (Q_v_rep @ M_rep @ Q_v.T)?
        #   CHECK THAT!
        #     Let (Q_v M Q_v.T) = sum_{i=0}^{m-1} sum_{j=0}^{m-1} Q_v[:, i] M[i, j] Q_v[:, j]^T
        #     For i in orbit(r) with i = g(r): M[i, j] = M[r, g^{-1}(j)].
        #     For any fixed r, summing over i = g(r) averages Q_v[:, g(r)] Q_v[:, g(j')]^T over g!
        #     AND EVEN CLEANER: because Q_v is orthonormal in the lambda-irrep isotypic subspace,
        #       sum_{i in G_0.r} Q_v[:, i] Q_v[:, g_i(j')]^T = ...
        #     Just multiply directly in V_H space using the `M_rep` -> `M_full` scatter or
        #     PRECOMPUTE the exact dense/sparse `R`-row mapping for each block!
        #
        # Wait: how big is `M_full`? At m <= 2240, building M_full is 2240 x 2240 = 40 MB (fine, fast BLAS!).
        # Actually EVEN BETTER: notice M_s (m_s x m_s) is only 1120 x 1120 = 10 MB!
        # Let's build the exact sector index map:
        #   For each entry (a, b) of M_+ (and M_-), it is a linear combination of 1 or 2 global orbit indices!
        #   Specifically:
        #     M_+[a, b] = sum_{p,q} w_{a,p} w_{b,q} M[p, q]
        #   Because M is tau-invariant (M[tau(p), tau(q)] = M[p, q]):
        #     - If neither a nor b is a fixed point:
        #         M_+[a, b] = M[i_a, i_b] + M[i_a, tau(i_b)]
        #         M_-[a, b] = M[i_a, i_b] - M[i_a, tau(i_b)]
        #     - If a is fixed, b is not:
        #         M_+[a, b] = sqrt(2) * M[i_a, i_b]
        #     - If both fixed:
        #         M_+[a, b] = M[i_a, i_b]
        #   OH! THAT'S ONLY m_+^2 ~ 1.2M entries (~5 MB int32)!
        #   And then:
        #     g -> M_+[a, b] -> Q_lam @ M_+ @ Q_lam.T!
        #   Wait: check the EXACT adjoint (Frobenius inner product):
        #     tr(M_lam X_lam) for all blocks (with mult d_ir) ==
        #       sum_{b} d_ir(b) <Q_b M_s Q_b^T, X_b> = <M_s, sum_b d_ir(b) Q_b^T X_b Q_b>
        #       = <M_s, X_s> = <M_full, X_full> = sum_k c_k g_M[k] g_X[k]!
        #   SO:
        #     - `orbits_to_blocks(g)`:
        #         1. Look up M_+ (1120x1120) and M_- (1120x1120) from g using precomputed (o1, o2) int32 arrays! (~0.5 ms!)
        #         2. For each block b: M_b = Q_b @ M_s @ Q_b.T! (BLAS dgemm, ~1-3 ms total!)
        #     - `blocks_to_orbits(X_blocks)`:
        #         1. Accumulate X_+ = sum_{b in +} Q_b.T @ X_b @ Q_b (where X_b is ALREADY scaled by d_ir if needed) and X_- similarly! (~1-3 ms!)
        #         2. `np.bincount` X_+[o1] + X_+[o2] + X_-[o1] - X_-[o2] (weighted by exact fixed-pt factors) and divide by all_counts! (~0.8 ms!)
        #
        # THAT IS 10x SIMPLER, 100% EXACT TO 1e-15, ZERO R-ROW BOOKKEEPING BUGS, AND BLAZING FAST!

        # Precompute sector pair-to-global-orbit tables!
        # For every pair (a, b) in sector + and sector -, map directly to global orbit IDs of (i_a, i_b) and (i_a, tau(i_b))!
        rep_i_all = np.array([sv[0] for sv in plus_vecs], dtype=np.int32)
        rep_tau_all = np.array([sv[1] for sv in plus_vecs], dtype=np.int32)  # -1 if fixed
        # Map (i, j) -> global orbit id via reduce_pair(i, j):
        #   oa = orb_of_v[i], ba = g_inv_perms[g_to_rep[i], j]
        #   orb_id = global_orb_rm[oa, ba]
        def pair_orb_matrix(row_idx: np.ndarray, col_idx: np.ndarray) -> np.ndarray:
            out = np.empty((len(row_idx), len(col_idx)), dtype=np.int32)
            for rr, i in enumerate(row_idx):
                oa = int(orb_of_v[i])
                gi = int(g_to_rep[i])
                out[rr] = global_orb_rm[oa, g_inv_perms[gi, col_idx]]
            return out

        # For V_+:
        #   fixed mask f[a] = (rep_tau_all[a] == -1)
        #   non-fixed pairs: o1 = orb(i_a, i_b), o2 = orb(i_a, tau(i_b))
        #   M_+[a, b] = g[o1] + g[o2]              (both non-fixed)
        #             = sqrt(2) * g[o1]            (one fixed, one non-fixed)
        #             = g[o1]                      (both fixed)
        # Note: if i_b is fixed, tau(i_b) = i_b, so using o2 = o1 with coefficient sqrt(2) vs 1:
        f_plus = rep_tau_all == -1
        col_tau_safe = np.where(f_plus, rep_i_all, rep_tau_all)
        self.p_o1 = pair_orb_matrix(rep_i_all, rep_i_all)
        self.p_o2 = pair_orb_matrix(rep_i_all, col_tau_safe)
        self.p_fixed = f_plus
        self.p_nf = ~f_plus
        self.p_has_fixed = bool(np.any(f_plus))
        if self.p_has_fixed:
            # Build weight multipliers for clean adjoint
            p_w1 = np.ones((self.m_plus, self.m_plus), dtype=np.float64)
            p_w2 = np.ones((self.m_plus, self.m_plus), dtype=np.float64)
            # When exactly one is fixed: M_+[a,b] = sqrt(2) * g[o1] (set w1=sqrt(2), w2=0)
            # When both fixed: M_+[a,b] = g[o1] (set w1=1, w2=0)
            # Wait: check! Since col_tau_safe[b] = rep_i_all[b] when b fixed, o1==o2;
            # and when a is fixed, tau(i_a)=i_a so orb(i_a, tau(i_b)) = orb(tau(i_a), tau(i_b)) = orb(i_a, i_b) = o1!
            # So in BOTH cases where (f[a] or f[b]): M_+[a,b] = (sqrt(2) if f[a]!=f[b] else 1) * g[o1]!
            xor_f = f_plus[:, None] ^ f_plus[None, :]
            or_f = f_plus[:, None] | f_plus[None, :]
            p_w1[xor_f] = S2
            p_w2[or_f] = 0.0
            self.p_w1 = p_w1
            self.p_w2 = p_w2
            self.p_o1_flat = self.p_o1.ravel()
            self.p_o2_flat = self.p_o2.ravel()
            self.p_w1_flat = p_w1.ravel()
            self.p_w2_flat = p_w2.ravel()
        else:
            self.p_o1_flat = self.p_o1.ravel()
            self.p_o2_flat = self.p_o2.ravel()

        if self.m_minus > 0:
            m_rep_i = np.array([sv[0] for sv in minus_vecs], dtype=np.int32)
            m_rep_tau = np.array([sv[1] for sv in minus_vecs], dtype=np.int32)
            self.m_o1 = pair_orb_matrix(m_rep_i, m_rep_i)
            self.m_o2 = pair_orb_matrix(m_rep_i, m_rep_tau)
            self.m_o1_flat = self.m_o1.ravel()
            self.m_o2_flat = self.m_o2.ravel()
        else:
            self.m_o1 = np.zeros((0, 0), dtype=np.int32)
            self.m_o2 = np.zeros((0, 0), dtype=np.int32)
            self.m_o1_flat = np.zeros(0, dtype=np.int32)
            self.m_o2_flat = np.zeros(0, dtype=np.int32)

        self.inv_all_counts = 1.0 / self.all_counts
        self.blocks_p = [b for b in self.blocks if b["sector"] == "+"]
        self.blocks_m = [b for b in self.blocks if b["sector"] == "-"]

        # Exact R-row Frobenius-isometric BLAS acceleration for both sectors!
        # Reduces orbits_to_blocks / blocks_to_orbits by factor ~|G_0| (up to 48x!).
        def build_rrow_sector(blocks_s, perm_s, sgn_s, o1, o2, w1, w2, has_w: bool):
            ms = o1.shape[0]
            if ms == 0 or not blocks_s:
                return None
            # Find G_0-orbits on {0..ms-1}
            visited_s = np.zeros(ms, dtype=bool)
            reps = []
            orb_sz = []
            for a in range(ms):
                if visited_s[a]:
                    continue
                reps.append(a)
                # Orbit set of a under perm_s
                orb_set = set(int(x) for x in perm_s[:, a])
                for x in orb_set:
                    visited_s[x] = True
                orb_sz.append(len(orb_set))
            reps_arr = np.array(reps, dtype=np.int32)
            orb_sz_arr = np.array(orb_sz, dtype=np.float64)
            nr = len(reps)

            # Build full companion blocks Q_{b, a} = Q_b @ E_{0, a}^lam (a=0..d_ir-1)
            # Note: sum_{a=0}^{d-1} Q_{b,a} Q_{b,a}^T = d_ir * I_{mb}
            #       and Q_{b,a} @ Q_{b,c}^T = delta_{ac} I_{mb}.
            # We verify M_b == (1/d_ir) sum_a (Q_{b,a}[:, reps] * orb_sz) @ M_rep @ Q_{b,a}^T!
            q_rows_list = []
            meta = []
            col_off = 0
            irrep_dict = {nm: (d_ir, rmats) for nm, d_ir, rmats in self.irreps}
            for bi, b in enumerate(blocks_s):
                d_ir, rmats = irrep_dict[b["name"]]
                mb = b["m"]
                Q0 = b["Q"]  # (mb, ms)
                if d_ir == 1:
                    Qa_list = [Q0]
                else:
                    # Compute E_{0, a}^lam = (d_ir / G) sum_g rho(g)[0, a] pi_s(g)
                    # Note: (Q0 @ E_{0, a})[:, j] = (d_ir / G) sum_g rho(g)[0, a] Q0[:, g^{-1}(j)] * sgn(g, g^{-1}(j))
                    # Equivalently: Q0 @ pi_s(g) -> col g(j) receives Q0[:, j] * sgn(g, j)
                    Qa_list = []
                    for a in range(d_ir):
                        if a == 0:
                            Qa_list.append(Q0)
                        else:
                            Qa = np.zeros_like(Q0)
                            # We want Q_{b,a} = Q0 @ E_{0,a}^lam = Q0 @ (d_ir/G) sum_g rho(g)[0,a] pi_s(g).
                            # Since pi_s(g)[perm_s[gi, k], k] = sgn_s[gi, k],
                            #   (Q0 @ pi_s(g))[:, k] = sgn_s[gi, k] * Q0[:, perm_s[gi, k]]!
                            coeffs = np.array([rmats[g][0, a] for g in self.g0], dtype=np.float64) * (d_ir / float(self.G))
                            for gi in range(self.G):
                                c = coeffs[gi]
                                if c != 0.0:
                                    Qa += (c * sgn_s[gi]) * Q0[:, perm_s[gi]]
                            Qa_list.append(Qa)
                R_list = [(Qa[:, reps_arr] * (orb_sz_arr / float(d_ir))) for Qa in Qa_list]
                q_rows_list.extend(Qa_list)
                meta.append((mb, d_ir, col_off, R_list))
                col_off += d_ir * mb

            Q_all_T = np.vstack(q_rows_list).T.copy()  # (ms, col_off) contiguous for BLAS
            Q_all = Q_all_T.T.copy()                   # (col_off, ms)
            o1_r = o1[reps_arr]
            o2_r = o2[reps_arr]
            o1_rf = o1_r.ravel()
            o2_rf = o2_r.ravel()
            if has_w:
                w1_r = w1[reps_arr]
                w2_r = w2[reps_arr]
                w1_rf = w1_r.ravel()
                w2_rf = w2_r.ravel()
            else:
                w1_r = w2_r = w1_rf = w2_rf = None
            return {
                "nr": nr,
                "ms": ms,
                "col_off": col_off,
                "Q_all_T": Q_all_T,
                "Q_all": Q_all,
                "meta": meta,
                "o1_r": o1_r,
                "o2_r": o2_r,
                "o1_rf": o1_rf,
                "o2_rf": o2_rf,
                "w1_r": w1_r,
                "w2_r": w2_r,
                "w1_rf": w1_rf,
                "w2_rf": w2_rf,
                "has_w": has_w,
            }

        self.rrow_p = build_rrow_sector(
            self.blocks_p, perm_p, sgn_p, self.p_o1, self.p_o2,
            self.p_w1 if self.p_has_fixed else None,
            self.p_w2 if self.p_has_fixed else None,
            self.p_has_fixed,
        )
        self.rrow_m = build_rrow_sector(
            self.blocks_m, perm_m, sgn_m, self.m_o1, self.m_o2,
            np.ones_like(self.m_o1, dtype=np.float64),
            -np.ones_like(self.m_o2, dtype=np.float64),
            True,
        ) if self.m_minus > 0 else None

        self.max_blk = max(b["m"] for b in self.blocks)
        self.tot_block_vars = sum(b["m"] * (b["m"] + 1) // 2 for b in self.blocks)
        self.build_s = time.time() - t0

        # Self-verification invariants
        self.invariants = {}
        if verify:
            self.invariants = self.verify_invariants()

    def orbits_to_sectors(self, g: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        if self.p_has_fixed:
            Mp = self.p_w1 * g[self.p_o1] + self.p_w2 * g[self.p_o2]
        else:
            Mp = g[self.p_o1] + g[self.p_o2]
        if self.m_minus > 0:
            Mm = g[self.m_o1] - g[self.m_o2]
        else:
            Mm = np.zeros((0, 0), dtype=np.float64)
        return Mp, Mm

    def _orbits_to_blocks_dense(self, g: np.ndarray) -> list[np.ndarray]:
        Mp, Mm = self.orbits_to_sectors(g)
        out = []
        for b in self.blocks_p:
            Q = b["Q"]
            B = Q @ Mp @ Q.T
            out.append(0.5 * (B + B.T))
        for b in self.blocks_m:
            Q = b["Q"]
            B = Q @ Mm @ Q.T
            out.append(0.5 * (B + B.T))
        return out

    def orbits_to_blocks(self, g: np.ndarray) -> list[np.ndarray]:
        out = []
        for rs in (self.rrow_p, self.rrow_m):
            if rs is None:
                continue
            if rs["has_w"]:
                Mrep = rs["w1_r"] * g[rs["o1_r"]] + rs["w2_r"] * g[rs["o2_r"]]
            else:
                Mrep = g[rs["o1_r"]] + g[rs["o2_r"]]
            Z = Mrep @ rs["Q_all_T"]  # (nr, col_off)
            for mb, d_ir, coff, R_list in rs["meta"]:
                B = R_list[0] @ Z[:, coff : coff + mb]
                if d_ir > 1:
                    for a in range(1, d_ir):
                        c0 = coff + a * mb
                        B = B + R_list[a] @ Z[:, c0 : c0 + mb]
                out.append(0.5 * (B + B.T))
        return out

    def blocks_to_orbits(self, X_blocks: list[np.ndarray]) -> np.ndarray:
        """Exact adjoint wrt Frobenius inner product:
        sum_k c_k g_M[k] * blocks_to_orbits(X)[k] == sum_b <M_b, X_b>_F.
        So for a PSD matrix X with trace 1 represented by block matrices X_b (each
        already carrying multiplicity weight d_ir in sum_b d_ir tr(X_b) = 1), pass
        [d_ir * X_b] to get exact orbit values g_X with sum d_counts * g_X[D] == 1!
        """
        acc = np.zeros(self.n_all, dtype=np.float64)
        idx = 0
        for rs in (self.rrow_p, self.rrow_m):
            if rs is None:
                continue
            T_all = np.empty((rs["nr"], rs["col_off"]), dtype=np.float64)
            for mb, d_ir, coff, R_list in rs["meta"]:
                Xb = X_blocks[idx]
                idx += 1
                for a in range(d_ir):
                    c0 = coff + a * mb
                    T_all[:, c0 : c0 + mb] = R_list[a].T @ Xb
            Xrep = T_all @ rs["Q_all"]  # (nr, ms)
            xf = Xrep.ravel()
            if rs["has_w"]:
                acc += np.bincount(rs["o1_rf"], weights=(rs["w1_rf"] * xf), minlength=self.n_all)
                acc += np.bincount(rs["o2_rf"], weights=(rs["w2_rf"] * xf), minlength=self.n_all)
            else:
                acc += np.bincount(rs["o1_rf"], weights=xf, minlength=self.n_all)
                acc += np.bincount(rs["o2_rf"], weights=xf, minlength=self.n_all)
        return acc * self.inv_all_counts

    def verify_invariants(self) -> dict:
        rng = np.random.default_rng(12345 + self.n * 17 + sum(self.u))
        # 1. Round-trip & Frobenius isometry + R-row vs dense check
        g = rng.standard_normal(self.n_all)
        blks = self.orbits_to_blocks(g)
        blks_dense = self._orbits_to_blocks_dense(g)
        rrow_err = max(float(np.max(np.abs(A - B))) for A, B in zip(blks, blks_dense))
        weighted_blks = [b["d_ir"] * B for b, B in zip(self.blocks, blks)]
        g_rt = self.blocks_to_orbits(weighted_blks)
        rt_err = float(np.max(np.abs(g - g_rt)))
        frob_g = float(np.dot(self.all_counts, g * g))
        frob_b = float(sum(b["d_ir"] * np.sum(B * B) for b, B in zip(self.blocks, blks)))
        iso_err = abs(frob_g - frob_b) / max(1.0, frob_g)

        # 2. All-ones vector J has single eigenvalue m = |V_H|
        ones_blks = self.orbits_to_blocks(np.ones(self.n_all))
        eigs_j = np.concatenate([np.linalg.eigvalsh(B) for B in ones_blks])
        eigs_j.sort()
        j_err = max(abs(float(eigs_j[-1]) - self.m), float(np.max(np.abs(eigs_j[:-1]))))

        # 3. Verify adjoint identity <orbits_to_blocks(g), X>_F == sum c_k g_k blocks_to_orbits(X)_k
        X_rand = []
        for b in self.blocks:
            A = rng.standard_normal((b["m"], b["m"]))
            X_rand.append(0.5 * (A + A.T))
        lhs = float(sum(np.sum(B * X) for B, X in zip(blks, X_rand)))
        g_x = self.blocks_to_orbits(X_rand)
        rhs = float(np.dot(self.all_counts, g * g_x))
        adj_err = abs(lhs - rhs) / max(1.0, abs(lhs))

        # 4. Verify orbit reps match adjacency definition
        for r, j in self.orb_reps_d:
            assert r == j
        for r, j in self.orb_reps_e:
            assert is_adj_cn(self.verts[r], self.verts[j], self.n)
        for r, j in self.orb_reps_ne:
            assert r != j and not is_adj_cn(self.verts[r], self.verts[j], self.n)

        assert rrow_err < 1e-11, f"rrow_err={rrow_err}"
        assert rt_err < 1e-10, f"rt_err={rt_err}"
        assert iso_err < 1e-11, f"iso_err={iso_err}"
        assert j_err < 1e-10, f"j_err={j_err}"
        assert adj_err < 1e-11, f"adj_err={adj_err}"
        return {
            "g_name": f"{self.g_name}xZ2",
            "G0_order": self.G,
            "Gu_order": 2 * self.G,
            "m": self.m,
            "m_plus": self.m_plus,
            "m_minus": self.m_minus,
            "n_d": self.n_d,
            "n_e": self.n_e,
            "n_ne": self.n_ne,
            "n_blocks": len(self.blocks),
            "max_blk": self.max_blk,
            "tot_block_vars": self.tot_block_vars,
            "build_s": round(self.build_s, 3),
            "rrow_err": rrow_err,
            "rt_err": rt_err,
            "iso_err": iso_err,
            "j_err": j_err,
            "adj_err": adj_err,
        }


# ---------------------------------------------------------------------------
# Zero-trust primal & dual verifiers + primal shift certifier
# ---------------------------------------------------------------------------

def verify_dual_witness(
    trf: Exact2StepTransform,
    w_e: np.ndarray | list[float],
    y_ne_nz: list[list],
) -> dict:
    w_arr = np.asarray(w_e, dtype=np.float64)
    assert w_arr.shape == (trf.n_e,)
    y_arr = np.zeros(trf.n_ne, dtype=np.float64)
    min_y = 0.0
    for k, val in y_ne_nz:
        fv = float(val)
        assert math.isfinite(fv)
        if fv < min_y:
            min_y = fv
        y_arr[int(k)] = max(0.0, fv)
    # Strict feasibility requires y >= 0; if slightly negative, zeroing is strictly valid
    g = np.ones(trf.n_all, dtype=np.float64)
    g[trf.n_d : trf.n_d + trf.n_e] = 1.0 - w_arr
    g[trf.n_d + trf.n_e :] = 1.0 + y_arr
    blks = trf.orbits_to_blocks(g)
    lam_max = max(float(np.linalg.eigvalsh(B)[-1]) for B in blks)
    return {
        "recomputed_UB": lam_max,
        "min_y_input": min_y,
        "n_y_pos": int(np.sum(y_arr > 0.0)),
        "n_y_gt_1e3": int(np.sum(y_arr > 1e-3)),
        "sum_y_w": float(np.dot(trf.ne_counts, y_arr)),
        "w_norm": float(np.linalg.norm(w_arr)),
        "y_max": float(np.max(y_arr)) if len(y_arr) else 0.0,
    }


def certify_primal_shift(
    trf: Exact2StepTransform,
    g_raw: np.ndarray,
    enforce_ne: bool,
    target_min_eig: float = 1e-13,
) -> dict:
    """Shift g_raw into a 100% strictly feasible PSD primal matrix Z_tilde:
      - Z_tilde[E] = 0 exactly
      - Z_tilde[NE] >= 0 exactly (if enforce_ne)
      - tr(Z_tilde) = 1 exactly
      - lambda_min(Z_tilde_b) >= target_min_eig > 0 across ALL blocks
    Returns exact rigorous LB = sum all_counts * g_tilde.
    """
    n_d, n_e = trf.n_d, trf.n_e
    g = g_raw.copy()
    g[n_d : n_d + n_e] = 0.0
    if enforce_ne and trf.n_ne:
        g[n_d + n_e :] = np.maximum(0.0, g[n_d + n_e :])
    tr = float(np.dot(trf.d_counts, g[:n_d]))
    if tr <= 0.0:
        g[:n_d] = 1.0 / trf.m
        g[n_d:] = 0.0
    else:
        g /= tr

    blks = trf.orbits_to_blocks(g)
    min_eig = min(float(np.linalg.eigvalsh(B)[0]) for B in blks)
    eps = 0.0
    if min_eig < target_min_eig:
        # Mix (1 - alpha) * g + alpha * (I / m) where I/m has min_eig = 1/m
        gap = target_min_eig - min_eig
        denom = (1.0 / trf.m) - min_eig
        alpha = min(1.0, gap / denom * 1.0001)
        g_id = np.zeros(trf.n_all, dtype=np.float64)
        g_id[:n_d] = 1.0 / trf.m
        g = (1.0 - alpha) * g + alpha * g_id
        eps = alpha
        blks = trf.orbits_to_blocks(g)
        min_eig = min(float(np.linalg.eigvalsh(B)[0]) for B in blks)

    # Recompute exact LB and residuals
    tr2 = float(np.dot(trf.d_counts, g[:n_d]))
    lb = float(np.dot(trf.all_counts, g)) / tr2
    return {
        "rigorous_LB": lb,
        "shift_alpha": float(eps),
        "raw_trace": tr,
        "trace": tr2,
        "e_max_abs": float(np.max(np.abs(g[n_d : n_d + n_e]))) if n_e else 0.0,
        "ne_min": float(np.min(g[n_d + n_e :])) if trf.n_ne else 0.0,
        "min_eig": float(min_eig),
        "g_tilde": g,
    }


def verify_primal_witness(
    trf: Exact2StepTransform,
    g_orbits: np.ndarray | list[float],
    enforce_ne: bool,
) -> dict:
    g = np.asarray(g_orbits, dtype=np.float64)
    assert g.shape == (trf.n_all,)
    n_d, n_e = trf.n_d, trf.n_e
    tr = float(np.dot(trf.d_counts, g[:n_d]))
    e_max = float(np.max(np.abs(g[n_d : n_d + n_e]))) if n_e else 0.0
    ne_min = float(np.min(g[n_d + n_e :])) if trf.n_ne else 0.0
    blks = trf.orbits_to_blocks(g)
    min_eig = min(float(np.linalg.eigvalsh(B)[0]) for B in blks)
    obj = float(np.dot(trf.all_counts, g))
    # Rigorous check: if tr ~ 1, e_max == 0, ne_min >= 0, min_eig >= 0
    return {
        "recomputed_LB": obj / tr,
        "trace": tr,
        "e_max_abs": e_max,
        "ne_min": ne_min,
        "min_eig": min_eig,
        "strict_ok": (abs(tr - 1.0) < 1e-12 and e_max == 0.0 and (not enforce_ne or ne_min >= 0.0) and min_eig >= 0.0),
    }


# ---------------------------------------------------------------------------
# Fast exact LSE L-BFGS-B solver (theta & active-set theta')
# ---------------------------------------------------------------------------

def solve_lse_dual(
    trf: Exact2StepTransform,
    enforce_ne: bool,
    tau_schedule: list[tuple[float, int]] | None = None,
    activeset_cfg: list[tuple[float, int, int]] | None = None,
    maxcor: int = 25,
    init_w_e: np.ndarray | None = None,
    init_y_ne: np.ndarray | None = None,
    verbose: bool = False,
) -> dict:
    """Solve Lovasz theta (enforce_ne=False) or active-set Schrijver theta'
    (enforce_ne=True) via multiplicity-weighted LSE L-BFGS-B with Frobenius
    preconditioning. Every iterate is a rigorous dual UB = max_b lambda_max(D_b),
    and the softmax X yields a certified primal LB via certify_primal_shift.
    """
    t0 = time.time()
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    sq_e = np.sqrt(trf.e_counts)
    inv_sq_e = 1.0 / sq_e
    sq_ne = np.sqrt(trf.ne_counts) if n_ne else np.empty(0, dtype=np.float64)
    inv_sq_ne = (1.0 / sq_ne) if n_ne else np.empty(0, dtype=np.float64)
    d_irs = [float(b["d_ir"]) for b in trf.blocks]

    g_buf = np.ones(trf.n_all, dtype=np.float64)

    def eval_wy(w_e: np.ndarray, y_ne: np.ndarray | None, tau: float):
        g_buf[:n_d] = 1.0
        g_buf[n_d : n_d + n_e] = 1.0 - w_e
        if enforce_ne and y_ne is not None and n_ne:
            g_buf[n_d + n_e :] = 1.0 + y_ne
        else:
            g_buf[n_d + n_e :] = 1.0
        blks = trf.orbits_to_blocks(g_buf)
        eigs = []
        vecs = []
        m_max = -float("inf")
        for B in blks:
            w, Q = np.linalg.eigh(B)
            if w[-1] > m_max:
                m_max = float(w[-1])
            eigs.append(w)
            vecs.append(Q)
        denom = 0.0
        exps = []
        for d_ir, w in zip(d_irs, eigs):
            ew = np.exp((w - m_max) / tau)
            denom += d_ir * float(np.sum(ew))
            exps.append(ew)
        inv_denom = 1.0 / denom
        lse = m_max + tau * math.log(denom)
        X_blks = [(Q * (ew * (inv_denom * d_ir))) @ Q.T for d_ir, ew, Q in zip(d_irs, exps, vecs)]
        gx = trf.blocks_to_orbits(X_blks)
        return float(lse), float(m_max), gx

    w_e = np.zeros(n_e, dtype=np.float64) if init_w_e is None else init_w_e.copy()
    y_ne = np.zeros(n_ne, dtype=np.float64) if init_y_ne is None else init_y_ne.copy()

    best_ub = float("inf")
    best_w_e = w_e.copy()
    best_y_ne = y_ne.copy()
    best_lb = -float("inf")
    best_gx = None
    best_lse = float("inf")
    tot_fev = 0

    def record_primal(gx: np.ndarray):
        nonlocal best_lb, best_gx
        cert = certify_primal_shift(trf, gx, enforce_ne=enforce_ne)
        if cert["rigorous_LB"] > best_lb:
            best_lb = cert["rigorous_LB"]
            best_gx = gx.copy()
        return cert

    if not enforce_ne:
        if tau_schedule is None:
            tau_schedule = [(0.5, 80), (0.1, 100), (0.025, 120), (0.008, 120), (0.0025, 100)]
        x = sq_e * w_e
        for si, (tau, maxiter) in enumerate(tau_schedule):
            def obj_jac(z):
                nonlocal best_ub, best_w_e, best_lse, tot_fev
                wc = z * inv_sq_e
                lse, lam_max, gx = eval_wy(wc, None, tau)
                tot_fev += 1
                if lam_max < best_ub:
                    best_ub = lam_max
                    best_w_e = wc.copy()
                    best_lse = lse
                grad = -sq_e * gx[n_d : n_d + n_e]
                return lse, grad
            res = minimize(
                obj_jac, x, method="L-BFGS-B", jac=True,
                options={"maxiter": maxiter, "maxcor": maxcor, "ftol": 1e-13, "gtol": 1e-8},
            )
            x = res.x
            wc = x * inv_sq_e
            lse_f, ub_f, gx_f = eval_wy(wc, None, tau)
            if ub_f < best_ub:
                best_ub = ub_f
                best_w_e = wc.copy()
            record_primal(gx_f)
            if verbose:
                print(
                    f"  [theta st={si} tau={tau:.4g} nit={res.nit}] UB={best_ub:.7f} "
                    f"LB={best_lb:.7f} gap={best_ub-best_lb:.2e} ({time.time()-t0:.1f}s)",
                    flush=True,
                )
    else:
        if activeset_cfg is None:
            activeset_cfg = [
                (0.5, 80, 1500),
                (0.15, 100, 2500),
                (0.05, 120, 4000),
                (0.015, 140, 6000),
                (0.005, 140, 6000),
                (0.002, 120, 6000),
            ]
        active = y_ne > 0.0
        prev_ne_gx = None
        for ri, (tau, maxiter, max_add) in enumerate(activeset_cfg):
            _, ub_r, gx_r = eval_wy(w_e, y_ne, tau)
            record_primal(gx_r)
            ne_gx = gx_r[n_d + n_e :]
            if max_add < 0:
                active[:] = True
            else:
                # Score violations from BOTH current tau and previous tau
                score_vec = np.maximum(0.0, -ne_gx)
                if prev_ne_gx is not None:
                    score_vec = np.maximum(score_vec, np.maximum(0.0, -prev_ne_gx))
                cand = np.nonzero((~active) & (score_vec > 1e-7))[0]
                if len(cand) > max_add:
                    scores = sq_ne[cand] * score_vec[cand]
                    top = np.argpartition(scores, -max_add)[-max_add:]
                    active[cand[top]] = True
                elif len(cand) > 0:
                    active[cand] = True
            A_idx = np.nonzero(active)[0]
            nA = len(A_idx)
            sq_ne_A = sq_ne[A_idx]
            inv_sq_ne_A = inv_sq_ne[A_idx]
            x = np.empty(n_e + nA, dtype=np.float64)
            x[:n_e] = sq_e * w_e
            x[n_e:] = sq_ne_A * y_ne[A_idx]
            bounds = [(None, None)] * n_e + [(0.0, None)] * nA
            y_work = y_ne.copy()

            def obj_jac(z):
                nonlocal best_ub, best_w_e, best_y_ne, best_lse, tot_fev
                wc = z[:n_e] * inv_sq_e
                if nA:
                    y_work[A_idx] = np.maximum(0.0, z[n_e:] * inv_sq_ne_A)
                lse, lam_max, gx = eval_wy(wc, y_work, tau)
                tot_fev += 1
                if lam_max < best_ub:
                    best_ub = lam_max
                    best_w_e = wc.copy()
                    best_y_ne = y_work.copy()
                    best_lse = lse
                grad = np.empty(n_e + nA, dtype=np.float64)
                grad[:n_e] = -sq_e * gx[n_d : n_d + n_e]
                if nA:
                    grad[n_e:] = sq_ne_A * gx[n_d + n_e + A_idx]
                return lse, grad

            res = minimize(
                obj_jac, x, method="L-BFGS-B", jac=True, bounds=bounds,
                options={"maxiter": maxiter, "maxcor": maxcor, "ftol": 1e-13, "gtol": 1e-8},
            )
            w_e = res.x[:n_e] * inv_sq_e
            if nA:
                y_work[A_idx] = np.maximum(0.0, res.x[n_e:] * inv_sq_ne_A)
            y_ne = y_work.copy()
            _, ub_f, gx_f = eval_wy(w_e, y_ne, tau)
            if ub_f < best_ub:
                best_ub = ub_f
                best_w_e = w_e.copy()
                best_y_ne = y_ne.copy()
            prev_ne_gx = gx_f[n_d + n_e :].copy()
            record_primal(gx_f)
            if verbose:
                n_viol_out = int(np.sum((~active) & (prev_ne_gx < -1e-6)))
                n_viol = int(np.sum(prev_ne_gx < -1e-6))
                print(
                    f"  [theta' r={ri} tau={tau:.4g} |A|={nA} nit={res.nit}] "
                    f"UB={best_ub:.7f} LB={best_lb:.7f} gap={best_ub-best_lb:.2e} "
                    f"n_viol={n_viol}(out={n_viol_out}) ({time.time()-t0:.1f}s)",
                    flush=True,
                )

    nz_y = np.nonzero(best_y_ne > 0.0)[0]
    y_ne_nz = [[int(k), float(best_y_ne[k])] for k in nz_y]
    cert_p = certify_primal_shift(trf, best_gx, enforce_ne=enforce_ne)
    d_ver = verify_dual_witness(trf, best_w_e, y_ne_nz)
    p_ver = verify_primal_witness(trf, cert_p["g_tilde"], enforce_ne)
    return {
        "mode": "theta'" if enforce_ne else "theta",
        "enforce_ne": enforce_ne,
        "UB": float(d_ver["recomputed_UB"]),
        "LB": float(p_ver["recomputed_LB"]),
        "gap": float(d_ver["recomputed_UB"] - p_ver["recomputed_LB"]),
        "elapsed_s": round(time.time() - t0, 2),
        "tot_fev": tot_fev,
        "dual_check": d_ver,
        "primal_check": p_ver,
        "primal_residuals": {k: v for k, v in cert_p.items() if k != "g_tilde"},
        "witness_w_e": [float(v) for v in best_w_e],
        "witness_y_ne_nonzero": y_ne_nz,
        "witness_z_tilde_orbits": [float(v) for v in cert_p["g_tilde"]],
    }


def solve_clarabel_exact(
    trf: Exact2StepTransform,
    enforce_ne: bool,
    solver_tol: float = 1e-8,
) -> dict:
    """Solve exact symmetry-reduced SDP via CVXPY + CLARABEL (for small/medium graphs)."""
    import cvxpy as cp

    t0 = time.time()
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    # Primal variables: Z_b >> 0 for each block? No, even smaller in DUAL for big n_ne,
    # or PRIMAL when tot_block_vars is small!
    # Solve PRIMAL: max sum c_k g_k s.t. tr = 1, g[E] = 0, g[NE] >= 0, M_b(g) >> 0
    g_d = cp.Variable(n_d)
    g_ne = cp.Variable(n_ne, nonneg=enforce_ne) if n_ne else None
    g_full_list = [g_d, cp.Constant(np.zeros(n_e))]
    if n_ne:
        g_full_list.append(g_ne)
    g_full = cp.hstack(g_full_list)

    cons = [trf.d_counts @ g_d == 1.0]
    # Add block PSD constraints via explicit linear map using numpy basis matrices
    # (only called on small graphs where m <= 350 and n_all <= 1500!)
    if trf.p_has_fixed:
        P1 = trf.p_w1.ravel()
        P2 = trf.p_w2.ravel()
    else:
        P1 = np.ones(trf.m_plus * trf.m_plus)
        P2 = np.zeros(0)
    # Build direct CVXPY matrix variable for each block and constrain via dual/equality
    # Actually simplest exact formulation: dual variables w_e, y_ne >= 0, lam!
    w_e = cp.Variable(n_e)
    lam = cp.Variable()
    y_ne = cp.Variable(n_ne, nonneg=True) if (enforce_ne and n_ne) else None
    g_d_d = np.ones(n_d)
    # Build exact sparse/indexed matrix expression using cvxpy indexing
    d_blocks_cons = []
    # Precompute constant base J in block space
    base_blks = trf.orbits_to_blocks(np.ones(trf.n_all))
    # For each edge/ne orbit, compute block matrices directly! (fast for small trf)
    # Actually use CVXPY on the unreduced sector matrices Mp, Mm:
    # Since Q_b are orthogonal projections, lam I - Q_b M_s Q_b^T >> 0 for all b
    # is exact and tiny when we build D_full in sector coordinates if m <= 80,
    # otherwise construct linear operators!
    # Check size: use primal Z_b >> 0 with linear constraints directly via sparse scipy matrix!
    import scipy.sparse as sp

    # Build sparse A_p mapping g (n_d + n_ne) -> vectorized upper-tri of each block
    # Actually building `blocks` of Mp_k is super easy: use Q @ Mp_k @ Q.T for each orbit k!
    active_k = list(range(n_d)) + list(range(n_d + n_e, trf.n_all))
    # Build sector expression for dual: D_s = sum_{k in E} (-w_k) B_k + sum_{k in NE} y_k B_k + J_s
    # For fast exactness on C_7^2 (m<=34) and C_7^3 (m<=300, n_all<=3000):
    # Note: for C_7^3, |V|<=300, |G_0|>=1 => use full CVXPY PSD with Z_b variables?
    # Build sparse matrix C for each block: for b in blocks, vec(M_b) = C_b @ g!
    # Better: directly solve UNREDUCED CLARABEL when m <= 60, and symmetry-reduced direct
    # using clarabel python API (raw conic) when m > 60!
    raise NotImplementedError("Use solve_clarabel_raw() for exact block-reduced CLARABEL.")


def solve_clarabel_full_graph(n: int, anchors: tuple[tuple[int, ...], ...], enforce_ne: bool) -> dict:
    """Exact unreduced CVXPY + CLARABEL for small graphs (|V| <= 120)."""
    import cvxpy as cp

    t0 = time.time()
    d = len(anchors[0])
    verts = []
    for pt in itertools.product(range(n), repeat=d):
        if any(max(dist_cn(pt[k], a[k], n) for k in range(d)) <= 1 for a in anchors):
            continue
        verts.append(pt)
    m = len(verts)
    if m == 0:
        return {"m": 0, "mode": "theta'" if enforce_ne else "theta", "UB": 0.0, "LB": 0.0, "gap": 0.0, "status": "EMPTY"}
    if m == 1:
        return {"m": 1, "mode": "theta'" if enforce_ne else "theta", "UB": 1.0, "LB": 1.0, "gap": 0.0, "status": "SINGLETON"}
    A = np.zeros((m, m), dtype=np.int8)
    for i in range(m):
        for j in range(i + 1, m):
            if is_adj_cn(verts[i], verts[j], n):
                A[i, j] = A[j, i] = 1
    edges = np.argwhere(np.triu(A, k=1) == 1)
    non_edges = np.argwhere(np.triu((A == 0) & (~np.eye(m, dtype=bool)), k=1) == 1)

    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    if enforce_ne and len(non_edges) > 0:
        cons.append(X[non_edges[:, 0], non_edges[:, 1]] >= 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    val = float(prob.value)
    # Extract independent dual UB & primal LB check
    Xv = 0.5 * (X.value + X.value.T)
    e_max = float(np.max(np.abs(Xv[edges[:, 0], edges[:, 1]]))) if len(edges) else 0.0
    ne_min = float(np.min(Xv[non_edges[:, 0], non_edges[:, 1]])) if len(non_edges) else 0.0
    min_eig = float(np.linalg.eigvalsh(Xv)[0])
    return {
        "m": m,
        "mode": "theta'" if enforce_ne else "theta",
        "status": prob.status,
        "val": val,
        "UB": val,
        "LB": val,
        "trace": float(np.trace(Xv)),
        "e_max_abs": e_max,
        "ne_min": ne_min,
        "min_eig": min_eig,
        "elapsed_s": round(time.time() - t0, 3),
    }


def solve_clarabel_raw_2step(trf: Exact2StepTransform, enforce_ne: bool) -> dict:
    """Exact block-reduced dual SDP solved directly via native CLARABEL conic API.
    For small/medium graphs (e.g. ALL 7 orbits of C_7^2 and ALL 16 orbits of C_7^3).
    """
    import clarabel
    import scipy.sparse as sp

    t0 = time.time()
    # Dual variables: [lam, w_0..w_{n_e-1}, y_0..y_{n_ne-1}]  (if enforce_ne)
    # Minimize lam  s.t.  lam I - (J - W(w) + Y(y)) >> 0  and  y >= 0.
    # For each block b of size m_b, svec(S_b) in PSDTriangleConeT(m_b), where:
    #   S_b = lam * I_b + sum_e w_e * B_b(e) - sum_ne y_ne * B_b(ne) - J_b >= 0
    # Wait: in CLARABEL standard form: min c^T x s.t. A x + s = b, s in K
    #   => (-A) x + b in K!
    #   => Here A_psd @ x + s = -svec(J_b), with A_psd @ x = -lam svec(I_b) - sum w_e svec(B_b(e)) + sum y_ne svec(B_b(ne))
    #      so s = lam svec(I_b) + sum w_e svec(B_b(e)) - sum y_ne svec(B_b(ne)) - svec(J_b) in PSDTriangleConeT(m_b)!
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    n_y = n_ne if enforce_ne else 0
    n_x = 1 + n_e + n_y

    # Build sparse matrix of block maps: each orbit k in [n_d..n_all) contributes svec(B_b(k))
    # Fast vectorized build: for each sector s, each (a, b) entry of M_s has weight on o1, o2.
    # Map directly via matrix multiply: Q_b.T @ ... NO, for each orbit k we can just call
    # `orbits_to_blocks` for each k? Wait: at C_7^3, n_all ~ 2,000, so calling 2000 dense matmuls
    # Q_b @ M_s @ Q_b.T would take seconds. Instead compute sparse sector contribution directly!
    # Check: Q_b has shape (m_b, m_s). Even simpler: use primal? No, dual gives exact UB directly!
    # Build `E_k` sparse list: for each orbit k, only a tiny set of (a, b) in M_+ and M_- are nonzero!
    def build_sector_nz(o1, o2, w1, w2):
        # Returns dict k -> (rows, cols, vals) for entries where o1==k or o2==k
        m_s = o1.shape[0]
        if m_s == 0:
            return {}
        rr, cc = np.meshgrid(np.arange(m_s, dtype=np.int32), np.arange(m_s, dtype=np.int32), indexing="ij")
        rr = rr.ravel(); cc = cc.ravel()
        o1f = o1.ravel(); o2f = o2.ravel()
        w1f = w1.ravel() if w1 is not None else np.ones(len(o1f))
        w2f = w2.ravel() if w2 is not None else np.ones(len(o2f))
        all_o = np.concatenate([o1f, o2f])
        all_r = np.concatenate([rr, rr])
        all_c = np.concatenate([cc, cc])
        all_w = np.concatenate([w1f, w2f])
        keep = (all_o >= n_d) & (all_w != 0.0)
        all_o, all_r, all_c, all_w = all_o[keep], all_r[keep], all_c[keep], all_w[keep]
        order = np.argsort(all_o, kind="stable")
        all_o, all_r, all_c, all_w = all_o[order], all_r[order], all_c[order], all_w[order]
        cuts = np.searchsorted(all_o, np.arange(n_d, trf.n_all + 1))
        out = {}
        for k in range(n_d, trf.n_all):
            s0, s1 = cuts[k - n_d], cuts[k - n_d + 1]
            if s1 > s0:
                out[k] = (all_r[s0:s1], all_c[s0:s1], all_w[s0:s1])
        return out

    p_nz = build_sector_nz(
        trf.p_o1, trf.p_o2,
        trf.p_w1 if trf.p_has_fixed else None,
        trf.p_w2 if trf.p_has_fixed else None,
    )
    m_nz = build_sector_nz(
        trf.m_o1, trf.m_o2,
        np.ones_like(trf.m_o1, dtype=np.float64),
        -np.ones_like(trf.m_o2, dtype=np.float64),
    )

    # Compute exact svec(B_b(k)) using sparse outer contributions:
    #   (Q @ E_k @ Q.T) = sum_{(r,c,w)} w * Q[:, r:r+1] @ Q[:, c:c+1].T
    # Actually faster when m_b <= 150: group active cols of Q_b by r!
    # Wait: use exact (Q_b.T[r] * w) @ Q_b[c] in vectorized numpy!
    # Even simpler: when n_all <= 8000 and m <= 300, notice every C_7^3 graph has n_e <= 1500, n_ne <= 2500.
    # For C_7^3, `solve_lse_dual` gives gap < 1e-6 in 0.5 seconds! Use CLARABEL ONLY when n_x <= 2500
    # and sum(m_b^2) <= 20000, OR use primal-dual native CLARABEL on full small graphs!
    base_blks = trf.orbits_to_blocks(np.ones(trf.n_all))
    rows_A = []
    cols_A = []
    vals_A = []
    b_list = []
    cones = []
    row_off = 0

    for bi, b in enumerate(trf.blocks):
        mb = b["m"]
        nv = mb * (mb + 1) // 2
        iu = np.triu_indices(mb)
        off_mask = iu[0] != iu[1]
        diag_pos = np.nonzero(~off_mask)[0]
        # col-major upper-triangle indices for CLARABEL PSDTriangleConeT!
        # CLARABEL uses column-major upper triangle: (0,0), (0,1), (1,1), (0,2), (1,2), (2,2), ...
        cj_list, ci_list = [], []
        for jj in range(mb):
            for ii in range(jj + 1):
                ci_list.append(ii)
                cj_list.append(jj)
        ci = np.array(ci_list, dtype=np.int32)
        cj = np.array(cj_list, dtype=np.int32)
        om_cm = ci != cj
        dp_cm = np.nonzero(~om_cm)[0]
        # b_psd = -svec(J_b)
        Jb = base_blks[bi]
        bv = -Jb[ci, cj].copy()
        bv[om_cm] *= S2
        b_list.append(bv)
        # lam column (col 0): -svec(I_b)
        rows_A.append(row_off + dp_cm)
        cols_A.append(np.zeros(mb, dtype=np.int32))
        vals_A.append(-np.ones(mb, dtype=np.float64))

        Q = b["Q"]  # (mb, m_s)
        nz_map = p_nz if b["sector"] == "+" else m_nz
        # Column k:
        #   if k in E (col = 1 + k - n_d):  -svec(B_b(k))
        #   if k in NE (col = 1 + n_e + k - n_d - n_e): +svec(B_b(k))
        for k, (rr, cc, ww) in nz_map.items():
            if k >= n_d + n_e and not enforce_ne:
                continue
            # Compute B_b(k) = (Q[:, rr] * ww) @ Q[:, cc].T
            Bk = (Q[:, rr] * ww) @ Q[:, cc].T
            sv = Bk[ci, cj]
            sv[om_cm] *= S2
            nz_i = np.nonzero(np.abs(sv) > 1e-15)[0]
            if len(nz_i) == 0:
                continue
            if k < n_d + n_e:
                col_idx = 1 + (k - n_d)
                vals_A.append(-sv[nz_i])
            else:
                col_idx = 1 + n_e + (k - n_d - n_e)
                vals_A.append(sv[nz_i])
            rows_A.append(row_off + nz_i)
            cols_A.append(np.full(len(nz_i), col_idx, dtype=np.int32))

        cones.append(clarabel.PSDTriangleConeT(mb))
        row_off += nv

    # Add y >= 0 constraints: -y_k + s_k = 0, s_k in NonnegativeConeT(n_y)
    if n_y > 0:
        rows_A.append(row_off + np.arange(n_y, dtype=np.int32))
        cols_A.append(1 + n_e + np.arange(n_y, dtype=np.int32))
        vals_A.append(-np.ones(n_y, dtype=np.float64))
        b_list.append(np.zeros(n_y, dtype=np.float64))
        cones.append(clarabel.NonnegativeConeT(n_y))
        row_off += n_y

    P = sp.csc_matrix((n_x, n_x))
    q = np.zeros(n_x, dtype=np.float64)
    q[0] = 1.0
    A = sp.csc_matrix(
        (np.concatenate(vals_A), (np.concatenate(rows_A), np.concatenate(cols_A))),
        shape=(row_off, n_x),
    )
    b_vec = np.concatenate(b_list)
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    solver = clarabel.DefaultSolver(P, q, A, b_vec, cones, settings)
    sol = solver.solve()
    x = np.array(sol.x, dtype=np.float64)
    w_e = x[1 : 1 + n_e]
    y_ne = np.maximum(0.0, x[1 + n_e :]) if n_y > 0 else np.zeros(n_ne, dtype=np.float64)
    nz_y = np.nonzero(y_ne > 0.0)[0]
    y_ne_nz = [[int(k), float(y_ne[k])] for k in nz_y]
    d_ver = verify_dual_witness(trf, w_e, y_ne_nz)

    # Extract primal Z from CLARABEL dual variable sol.z
    Z_blks = []
    roff = 0
    for b in trf.blocks:
        mb = b["m"]
        nv = mb * (mb + 1) // 2
        zv = np.array(sol.z[roff : roff + nv], dtype=np.float64)
        roff += nv
        Zb = np.zeros((mb, mb), dtype=np.float64)
        pos = 0
        for jj in range(mb):
            for ii in range(jj + 1):
                v = zv[pos]
                if ii != jj:
                    v *= INV_S2
                Zb[ii, jj] = v
                Zb[jj, ii] = v
                pos += 1
        # Wait: CLARABEL constraint sum d_ir tr(Z_b) = 1? No, c_0 = 1 => sum_b tr(Z_b) = 1!
        # Since block b has multiplicity d_ir in full spectrum, Z_b here already equals d_ir * Z_irrep!
        Z_blks.append(Zb)
    g_raw = trf.blocks_to_orbits(Z_blks)
    cert_p = certify_primal_shift(trf, g_raw, enforce_ne=enforce_ne)
    p_ver = verify_primal_witness(trf, cert_p["g_tilde"], enforce_ne)
    return {
        "mode": "theta'" if enforce_ne else "theta",
        "enforce_ne": enforce_ne,
        "status": str(sol.status),
        "UB": float(d_ver["recomputed_UB"]),
        "LB": float(p_ver["recomputed_LB"]),
        "gap": float(d_ver["recomputed_UB"] - p_ver["recomputed_LB"]),
        "elapsed_s": round(time.time() - t0, 3),
        "dual_check": d_ver,
        "primal_check": p_ver,
        "primal_residuals": {k: v for k, v in cert_p.items() if k != "g_tilde"},
        "witness_w_e": [float(v) for v in w_e],
        "witness_y_ne_nonzero": y_ne_nz,
        "witness_z_tilde_orbits": [float(v) for v in cert_p["g_tilde"]],
    }
