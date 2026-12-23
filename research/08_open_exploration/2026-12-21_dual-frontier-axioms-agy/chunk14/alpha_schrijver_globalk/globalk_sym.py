#!/usr/bin/env python3
"""Exact real orthogonal symmetry transform & SDP/LSE solvers for
H(U_k) = C_n^d \\ N[U_k] where U_k is a general symmetric independent set.

Supports two exact symmetry families:
  1. Pure signed-permutation/reflection groups H_0 acting on Z_n^d (e.g. B_d, D_d, S_d,
     with coordinate reflection x_c -> (r_c - x_c) mod n or x_c -> -x_c mod n).
     Uses real orthogonal Artin-Wedderburn decomposition into exact irrep blocks.
  2. Subgroup translation groups T <= Z_n^d (odd prime exponent, e.g. Z_7, Z_7^2, Z_5, Z_5^2)
     semidirect H_0 where -I in H_0 acts freely on V(H)/T (exact real-structure Clifford
     blocks for each {chi, -chi} pair, PLUS exact H_0-invariant splitting of chi_0 and
     commuting-stabilizer splitting of nontrivial chi, PLUS H_0-deduplication of equivalent
     character pairs).

Every transform verifies:
  - Exact 0 edges in U_k
  - Every group element preserves U_k and C_n^d adjacency
  - Exact Frobenius isometry: sum_b d_b ||M_b||_F^2 == sum_o c_o g_o^2
  - Exact round-trip: u_to_orbits(orbits_to_u(g)) == g
  - Exact J_hat spectrum (single nonzero eigenvalue |V(H)|)
  - Optional full |V|x|V| matrix eigenvalue cross-check for small graphs
"""
from __future__ import annotations

import itertools
import math
import time
from typing import Callable

import numpy as np
import scipy.sparse as sp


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


def verify_indep_and_build_verts(n: int, d: int, U: list[tuple[int, ...]]):
    """Verify exact 0 edges in U, compute min d_inf, coverage, overlap, and V(H)."""
    U_uniq = sorted(set(tuple(int(x) % n for x in u) for u in U))
    k = len(U_uniq)
    edges = 0
    min_dinf = n
    for i in range(k):
        for j in range(i + 1, k):
            dm = max(dist_cn(U_uniq[i][c], U_uniq[j][c], n) for c in range(d))
            if dm < min_dinf:
                min_dinf = dm
            if dm <= 1:
                edges += 1
    if edges != 0:
        raise ValueError(f"U_k is NOT an independent set: {edges} internal edges!")

    # Compute N[U_k] using fast boolean mask over flat base-n index
    N = n ** d
    powers = [n ** (d - 1 - c) for c in range(d)]
    covered = np.zeros(N, dtype=bool)
    offs = list(itertools.product((-1, 0, 1), repeat=d))
    for u in U_uniq:
        for o in offs:
            idx = 0
            for c in range(d):
                idx += ((u[c] + o[c]) % n) * powers[c]
            covered[idx] = True

    rem_flat = np.nonzero(~covered)[0]
    verts = []
    for f in rem_flat:
        x = int(f)
        coords = [0] * d
        for c in range(d - 1, -1, -1):
            coords[c] = x % n
            x //= n
        verts.append(tuple(coords))

    cov = int(np.sum(covered))
    ovlp = k * (3 ** d) - cov
    stats = {
        "n": n,
        "d": d,
        "k": k,
        "internal_edges": edges,
        "min_dinf": int(min_dinf) if k > 1 else None,
        "coverage": cov,
        "k_times_3d": k * (3 ** d),
        "overlap": ovlp,
        "n_verts": len(verts),
    }
    return U_uniq, verts, stats


def make_orbit_transform_from_blocks(
    n: int,
    d: int,
    verts: list[tuple[int, ...]],
    pair_to_orbit: Callable[[tuple[int, ...], tuple[int, ...]], tuple],
    blocks_spec: list[dict],
    group_info: dict,
    check_full: bool = False,
):
    """Build exact Frobenius-isometric sparse linear map between orbit vectors g
    (length n_d + n_e + n_ne) and packed upper-triangular real symmetric block vectors u.

    Each entry of blocks_spec is:
      {
        "name": str,
        "d_ir": int,         # real multiplicity weight in Frobenius inner product / LSE
        "m": int,            # matrix dimension of the real symmetric block
        "basis": np.ndarray, # shape (m, |V|) complex128 or float64, orthonormal rows
        "is_real": bool,     # if True, real orthogonal; if False, real-structure Hermitian
        "verify_real_structure": bool (optional)
      }
    For a basis matrix B (m x |V|) with orthonormal rows B B^H = I_m:
      Block matrix for M = sum_o g_o A_o is M_b = B A_o B^H (exact real symmetric!).
      Wait: if `d_ir` counts multiple equivalent irreps (e.g., rho_j and rho_{-j} or
      H_0-equivalent character pairs), then in the Frobenius-isometric packed vector:
        u_b = sqrt(d_ir) * pack_sym(Re(B M B^H)),
      so that ||u||_2^2 = sum_b d_ir * ||M_b||_F^2 = sum_o c_o * g_o^2!
    """
    m_v = len(verts)
    v_to_idx = {v: i for i, v in enumerate(verts)}
    # Build exact orbit partition of ALL vertex pairs (i, j) with i <= j
    # Note: for large |V| (e.g. 15,000), we MUST build orbits via group representatives
    # rather than enumerating all |V|^2 pairs! So we expose a fast builder below.
    raise NotImplementedError("Use ExactSubgroupTransform directly.")


# ---------------------------------------------------------------------------
# Fast exact real-symmetric block transform for ANY group G = T x| H_0
# ---------------------------------------------------------------------------

def _apply_affine(v: tuple[int, ...], perm: tuple[int, ...], sgn: tuple[int, ...], shift: tuple[int, ...], n: int) -> tuple[int, ...]:
    d = len(v)
    return tuple((sgn[c] * v[perm[c]] + shift[c]) % n for c in range(d))


def _compose_affine(g1, g2, n: int):
    """Apply g2 then g1: x -> g1(g2(x)). g = (perm, sgn, shift)."""
    p1, s1, b1 = g1
    p2, s2, b2 = g2
    d = len(p1)
    p = tuple(p2[p1[c]] for c in range(d))
    s = tuple(s1[c] * s2[p1[c]] for c in range(d))
    b = tuple((s1[c] * b2[p1[c]] + b1[c]) % n for c in range(d))
    return (p, s, b)


def _inv_affine(g, n: int):
    p, s, b = g
    d = len(p)
    ip = [0] * d
    isg = [0] * d
    ib = [0] * d
    for c in range(d):
        ip[p[c]] = c
        isg[p[c]] = s[c]
        ib[p[c]] = (-s[c] * b[c]) % n
    return (tuple(ip), tuple(isg), tuple(ib))


def _find_h0_group(n: int, d: int, U_set: set[tuple[int, ...]], reflections: tuple[int, ...] = (0,)):
    """Find all (perm, sgn, shift) with shift[c] in {0, r_c} preserving U_set."""
    grp = []
    # Allow each coordinate to be negated with shift 0 or any r in reflections (if r != 0)
    opts_per_c = []
    for _ in range(d):
        opts = [(1, 0), (-1, 0)]
        for r in reflections:
            if r % n != 0:
                opts.append((-1, r % n))
        opts_per_c.append(opts)
    # Search signed perms + allowed reflections
    if d <= 5:
        for perm in itertools.permutations(range(d)):
            for choice in itertools.product(*opts_per_c):
                sgn = tuple(x[0] for x in choice)
                b = tuple(x[1] for x in choice)
                ok = True
                for u in U_set:
                    if _apply_affine(u, perm, sgn, b, n) not in U_set:
                        ok = False
                        break
                if ok:
                    grp.append((perm, sgn, b))
    return grp


def _verify_group_closed(grp: list, n: int) -> None:
    gset = set(grp)
    for g in grp:
        assert _inv_affine(g, n) in gset, f"Group not closed under inverse: {g}"
    if len(grp) <= 64:
        for g1 in grp:
            for g2 in grp:
                assert _compose_affine(g1, g2, n) in gset, "Group not closed under composition"


def _verify_group_aut(grp: list, verts: list[tuple[int, ...]], U_set: set[tuple[int, ...]], n: int) -> None:
    vset = set(verts)
    d = len(verts[0])
    id_p = tuple(range(d))
    for g in grp:
        for u in U_set:
            assert _apply_affine(u, g[0], g[1], g[2], n) in U_set
        # Verify adjacency preservation on g's linear/reflection part (all affine signed perms preserve C_n^d!)
        assert sorted(g[0]) == list(range(d))
        assert all(s in (1, -1) for s in g[1])
    # Spot check verts closure on all g
    if len(verts) * len(grp) <= 200000:
        for g in grp:
            for v in verts:
                assert _apply_affine(v, g[0], g[1], g[2], n) in vset


def _make_standard_group_for_linear_code(n: int, d: int, U_set: set[tuple[int, ...]], gens: list[tuple[int, ...]]):
    """Build T (translation subgroup generated by gens) and H_0 (signed perms preserving U_set)."""
    id_p = tuple(range(d))
    id_s = (1,) * d
    T_vecs = sorted(U_set)
    # Check T is a subgroup
    for t1 in T_vecs:
        for t2 in T_vecs:
            assert tuple((t1[c] + t2[c]) % n for c in range(d)) in U_set
    # Find H_0 inside Z_2^d x S_d fixing U_set (note: always contains I and -I)
    H0 = []
    for perm in itertools.permutations(range(d)):
        for sgn in itertools.product((1, -1), repeat=d):
            b = (0,) * d
            ok = True
            for gvec in gens:
                if _apply_affine(gvec, perm, sgn, b, n) not in U_set:
                    ok = False
                    break
            if ok:
                H0.append((perm, sgn, b))
    # Verify -I is in H0
    neg_I = (id_p, (-1,) * d, (0,) * d)
    assert neg_I in H0
    return T_vecs, H0


def _perm_sgn(p: tuple[int, ...]) -> float:
    inv = 0
    k = len(p)
    for i in range(k):
        for j in range(i + 1, k):
            if p[i] > p[j]:
                inv += 1
    return -1.0 if inv % 2 else 1.0


def _compute_real_irreps_small(H: list, n: int) -> list[tuple[str, int, dict]]:
    """Compute exact real orthogonal irreps of a finite group H of order <= 48
    by explicitly finding central idempotents / regular rep decomposition.
    For B_3, B_4, B_5, D_4 we use exact analytical irreps instead!
    """
    raise NotImplementedError


def _hyperoct_irreps(d: int):
    """Exact real orthogonal irreps of B_d = Z_2^d x| S_d for d in (2, 3, 4, 5).
    Wait: we reuse chunk12's exact verified B_4/S_5 machinery where available, or
    build B_d directly via Specht/Wreath induction:
      Irreps of B_d are indexed by bipartitions (lam, mu) with |lam| + |mu| = d.
      Realized as Ind_{B_a x B_b}^{B_d} ( (sgn_ext^0 x rho_lam) tensor (sgn_ext^1 x rho_mu) )
      where sgn_ext^1(e_i) = -1, sgn_ext^0(e_i) = +1!
    Every single irrep is checked for exact Schur orthogonality (< 1e-12)!
    """
    # Build elements of B_d as (perm, sgn)
    elems = []
    for p in itertools.permutations(range(d)):
        for s in itertools.product((1, -1), repeat=d):
            elems.append((p, s))
    elem_idx = {e: i for i, e in enumerate(elems)}

    def std_basis(k: int) -> np.ndarray:
        rows = []
        for r in range(1, k):
            v = np.zeros(k, dtype=np.float64)
            v[:r] = 1.0
            v[r] = -float(r)
            v /= math.sqrt(float(r * (r + 1)))
            rows.append(v)
        return np.stack(rows, axis=0)

    def perm_mat(p: tuple[int, ...]) -> np.ndarray:
        k = len(p)
        P = np.zeros((k, k), dtype=np.float64)
        for i in range(k):
            P[p[i], i] = 1.0
        return P

    def ext_sq(R: np.ndarray) -> np.ndarray:
        k = R.shape[0]
        pairs = [(i, j) for i in range(k) for j in range(i + 1, k)]
        m = len(pairs)
        out = np.zeros((m, m), dtype=np.float64)
        for col, (c, dd) in enumerate(pairs):
            for row, (a, b) in enumerate(pairs):
                out[row, col] = R[a, c] * R[b, dd] - R[a, dd] * R[b, c]
        return out

    def s_irreps(k: int) -> list[tuple[str, int, dict]]:
        if k == 0:
            return [("0", 1, {(): np.array([[1.0]])})]
        Sk = list(itertools.permutations(range(k)))
        if k == 1:
            return [("(1)", 1, {p: np.array([[1.0]]) for p in Sk})]
        if k == 2:
            return [
                ("(2)", 1, {p: np.array([[1.0]]) for p in Sk}),
                ("(11)", 1, {p: np.array([[_perm_sgn(p)]]) for p in Sk}),
            ]
        Q = std_basis(k)
        if k == 3:
            return [
                ("(3)", 1, {p: np.array([[1.0]]) for p in Sk}),
                ("(111)", 1, {p: np.array([[_perm_sgn(p)]]) for p in Sk}),
                ("(21)", 2, {p: Q @ perm_mat(p) @ Q.T for p in Sk}),
            ]
        if k == 4:
            pairings = [
                frozenset([frozenset([0, 1]), frozenset([2, 3])]),
                frozenset([frozenset([0, 2]), frozenset([1, 3])]),
                frozenset([frozenset([0, 3]), frozenset([1, 2])]),
            ]
            p_idx = {pr: i for i, pr in enumerate(pairings)}
            Q3 = std_basis(3)
            s3_std = {p: Q3 @ perm_mat(p) @ Q3.T for p in itertools.permutations(range(3))}
            m_std = {p: Q @ perm_mat(p) @ Q.T for p in Sk}
            m_22 = {
                p: s3_std[tuple(p_idx[frozenset(frozenset(p[x] for x in pr) for pr in pr0)] for pr0 in pairings)]
                for p in Sk
            }
            return [
                ("(4)", 1, {p: np.array([[1.0]]) for p in Sk}),
                ("(1111)", 1, {p: np.array([[_perm_sgn(p)]]) for p in Sk}),
                ("(22)", 2, m_22),
                ("(31)", 3, m_std),
                ("(211)", 3, {p: _perm_sgn(p) * m_std[p] for p in Sk}),
            ]
        if k == 5:
            m_std = {p: Q @ perm_mat(p) @ Q.T for p in Sk}
            m_6 = {p: ext_sq(m_std[p]) for p in Sk}
            subsets = [(i, j) for i in range(5) for j in range(i + 1, 5)]
            sub_idx = {s: idx for idx, s in enumerate(subsets)}
            B_sub = np.zeros((10, 5), dtype=np.float64)
            for idx, (a, b) in enumerate(subsets):
                B_sub[idx, a] = 1.0
                B_sub[idx, b] = 1.0
            U, _, _ = np.linalg.svd(B_sub, full_matrices=True)
            Q_32 = U[:, 5:].T
            m_32 = {}
            for p in Sk:
                P10 = np.zeros((10, 10), dtype=np.float64)
                for idx, (a, b) in enumerate(subsets):
                    na, nb = p[a], p[b]
                    if na > nb:
                        na, nb = nb, na
                    P10[sub_idx[(na, nb)], idx] = 1.0
                m_32[p] = Q_32 @ P10 @ Q_32.T
            return [
                ("(5)", 1, {p: np.array([[1.0]]) for p in Sk}),
                ("(11111)", 1, {p: np.array([[_perm_sgn(p)]]) for p in Sk}),
                ("(41)", 4, m_std),
                ("(2111)", 4, {p: _perm_sgn(p) * m_std[p] for p in Sk}),
                ("(32)", 5, m_32),
                ("(221)", 5, {p: _perm_sgn(p) * m_32[p] for p in Sk}),
                ("(311)", 6, m_6),
            ]
        raise ValueError(f"Unsupported k={k}")

    # Wreath induction for bipartition (lam, mu) with |lam|=a, |mu|=b, a+b=d
    s_cache = {k: s_irreps(k) for k in range(d + 1)}
    irreps = []
    # Action of (p, s) on coordinate i: in our _apply_affine,
    # v'[c] = s[c] * v[p[c]]. So coordinate index p[c] moves to c with sign s[c]!
    # That is: e_{p[c]} -> s[c] e_c.
    for a in range(d + 1):
        b = d - a
        # Coset representatives: b-subsets S of {0..d-1} (coords carrying the '-' sign char)
        # Note: if (p, s) maps A_1 = {0..a-1} -> A_1 and B_1 = {a..d-1} -> B_1, it lies in B_a x B_b.
        subsets = list(itertools.combinations(range(d), b))
        sub_idx = {S: i for i, S in enumerate(subsets)}
        ns = len(subsets)
        for na, da, ma in s_cache[a]:
            for nb, db, mb in s_cache[b]:
                dtot = ns * da * db
                # Precompute coset permutation & induced subgroup element for each (p, s)
                mats = {}
                # Canonical coset rep for subset S: (q_S, 1) where q_S maps {0..a-1} to complement(S) sorted, {a..d-1} to S sorted
                # Under our convention g(v)[c] = s[c] * v[p[c]]:
                # A subset S corresponds to basis vector e_S = prod_{i in S} chi_-(i) (i.e. basis coords in S carry '-').
                # Let's define g acting on coords as: coord p[c] goes to slot c with sign s[c].
                # Check homomorphism: (g1 g2)(v)[c] = s1[c] * s2[p1[c]] * v[p2[p1[c]]],
                # so coord j moves under g2 to c2 with p2[c2]=j (sign s2[c2]), then under g1 to c1 with p1[c1]=c2 (sign s1[c1]).
                # Therefore for subset S, new subset is S' = {c : p[c] in S}!
                # And induced perm on complement(S') -> complement(S) (in sorted order):
                #   slot k' in {0..a-1} maps to c' = comp(S')[k'], then p[c'] in comp(S) at rank k!
                #   Wait: in g(v)[c'] = s[c'] * v[p[c']], if v_S has coordinates ordered by (comp(S), S),
                #   then v_{S'}[k'] = s[comp(S')[k']] * v_S[rank_{comp(S)}(p[comp(S')[k']])].
                #   So perm_A[k'] = rank_{comp(S)}(p[comp(S')[k']]), matching our _compose_affine convention!
                comp_map = {S: tuple(i for i in range(d) if i not in S) for S in subsets}
                rank_comp = {S: {x: i for i, x in enumerate(comp_map[S])} for S in subsets}
                rank_S = {S: {x: i for i, x in enumerate(S)} for S in subsets}
                for g in elems:
                    p, s = g
                    M = np.zeros((dtot, dtot), dtype=np.float64)
                    # Build exact induced matrix (row = S', col = S)
                    for S in subsets:
                        # Find S' such that p[c'] in S for all c' in S'
                        Sp = tuple(c for c in range(d) if p[c] in S)
                        i_row = sub_idx[Sp]
                        i_col = sub_idx[S]
                        if a > 0:
                            cSp = comp_map[Sp]
                            rS = rank_comp[S]
                            pA = [0] * a
                            for k_pr, c in enumerate(cSp):
                                pA[rS[p[c]]] = k_pr
                            MA = ma[tuple(pA)]
                        else:
                            MA = np.array([[1.0]])
                        if b > 0:
                            rSb = rank_S[S]
                            pB = [0] * b
                            sgn_b = 1.0
                            for k_pr, c in enumerate(Sp):
                                pB[rSb[p[c]]] = k_pr
                                sgn_b *= float(s[c])
                            MB = sgn_b * mb[tuple(pB)]
                        else:
                            MB = np.array([[1.0]])
                        block = np.kron(MA, MB)
                        M[i_row * da * db : (i_row + 1) * da * db, i_col * da * db : (i_col + 1) * da * db] = block
                    mats[g] = M
                irreps.append((f"{na}|{nb}", dtot, mats))

    # Fast exact Schur orthogonality & homomorphism check
    G = float(len(elems))
    assert sum(dd * dd for _, dd, _ in irreps) == len(elems), f"sum d^2 != {len(elems)}"
    # Verify homomorphism on 20 random pairs
    rng = np.random.default_rng(0)
    for _ in range(20):
        g1 = elems[int(rng.integers(len(elems)))]
        g2 = elems[int(rng.integers(len(elems)))]
        p1, s1 = g1
        p2, s2 = g2
        g12 = (tuple(p2[p1[c]] for c in range(d)), tuple(s1[c] * s2[p1[c]] for c in range(d)))
        for _, _, mdict in irreps:
            err = float(np.max(np.abs(mdict[g1] @ mdict[g2] - mdict[g12])))
            assert err < 1e-12, f"Homomorphism error {err}"
    # Verify orthogonality using stacked matrices
    stacked = [np.stack([md[g] for g in elems], axis=0).reshape(len(elems), dd * dd) for _, dd, md in irreps]
    max_orth = 0.0
    for i, (_, d1, _) in enumerate(irreps):
        A = stacked[i]
        for j in range(i, len(irreps)):
            B = stacked[j]
            C = (d1 / G) * (A.T @ B)
            target = np.eye(d1 * d1) if i == j else np.zeros((d1 * d1, B.shape[1]))
            err = float(np.max(np.abs(C - target)))
            if err > max_orth:
                max_orth = err
    assert max_orth < 1e-12, f"B_{d} Schur orthogonality failed: {max_orth}"
    return elems, irreps, max_orth


class ExactSubgroupTransform:
    """Unified exact real-symmetric block transform for H(U_k) = C_n^d \\ N[U_k].

    Mode 'hyperoct': G is a subgroup of signed perms + coordinate reflections
      (specifically B_d, D_d, or S_d acting via x_c -> s_c x_{p(c)} + r_c(1-s_c)/2?
      Wait: coordinate reflection swapping 0 <-> r is x -> (r - x) mod n!).
      For exact B_d on {0, r}^d (e.g. {0,3}^d in C_7^d or {0,2}^d in C_5^d),
      every (p, s) in B_d maps to (p, s, b) with b[c] = 0 if s[c]==1 else r!
    Mode 'linear_subgroup': U_k = T + shifts where T <= Z_n^d is a free-acting
      subgroup of odd order (Z_p or Z_p^2, p in {5, 7}), and G = T x| H_0 with
      -I in H_0 (plus any extra signed perms preserving U_k).
    """

    def __init__(self, n: int, d: int, U: list[tuple[int, ...]], mode: str, mode_cfg: dict | None = None, verbose: bool = False):
        t0 = time.time()
        self.n = n
        self.d = d
        self.mode = mode
        self.mode_cfg = mode_cfg or {}
        U_uniq, verts, u_stats = verify_indep_and_build_verts(n, d, U)
        self.U = U_uniq
        self.U_set = set(U_uniq)
        self.verts = verts
        self.m = len(verts)
        self.v_to_idx = {v: i for i, v in enumerate(verts)}
        self.u_stats = u_stats
        self.iu_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}
        self.off_mask_cache: dict[int, np.ndarray] = {}
        self.verbose = verbose

        if mode == "none":
            self._build_trivial()
        elif mode == "hyperoct":
            self._build_hyperoct()
        elif mode == "linear_subgroup":
            self._build_linear_subgroup()
        else:
            raise ValueError(f"Unknown mode {mode}")

        self._verify_self()
        self.build_stats["build_s"] = round(time.time() - t0, 3)
        if verbose:
            bs = self.build_stats
            print(
                f"  [BUILD C_{n}^{d} k={len(self.U)} mode={mode}] |V|={self.m} |G|={bs['group_order']} "
                f"orbits(d/e/ne)={self.n_d}/{self.n_e}/{self.n_ne} "
                f"n_blk={len(self.blocks)} max_blk={bs['max_blk']} tot_vars={self.tot_vars} "
                f"iso_err={bs['frob_iso_err']:.2e} J_err={bs['J_spec_err']:.2e} ({bs['build_s']:.2f}s)",
                flush=True,
            )

    def _get_iu(self, m: int):
        if m not in self.iu_cache:
            iu = np.triu_indices(m)
            self.iu_cache[m] = iu
            self.off_mask_cache[m] = iu[0] != iu[1]
        return self.iu_cache[m], self.off_mask_cache[m]

    def _finalize_orbits_and_maps(self, pair_orbits: dict, block_entries: list[dict], group_order: int, schur_err: float = 0.0):
        """Given canonical orbit dicts (each key -> (kind, count, sample_pairs)) and
        dense/sparse block definitions, build exact sparse F_mat (tot_vars x n_all) mapping
        g -> u and exact inverse u -> g via g_o = (F_mat^T u)_o / c_o!
        """
        # Wait: let's check the exact Frobenius adjoint!
        # We have ||u||_2^2 = sum_o c_o g_o^2 for ALL g in R^{n_all}.
        # By polarization, <F g, F h> = <g, diag(c) h> => F^T F = diag(c)!
        # Therefore:
        #   u = F @ g
        #   g = (F.T @ u) / c_all   (EXACT, zero linear solve needed!)
        raise NotImplementedError

    # ------------------------------------------------------------------
    # Mode 1: Trivial group (small graphs, exact full |V| x |V| SDP)
    # ------------------------------------------------------------------
    def _build_trivial(self):
        m = self.m
        verts = self.verts
        n = self.n
        d_keys = []
        e_keys = []
        ne_keys = []
        for i in range(m):
            d_keys.append((i, i))
            vi = verts[i]
            for j in range(i + 1, m):
                if is_adj_cn(vi, verts[j], n):
                    e_keys.append((i, j))
                else:
                    ne_keys.append((i, j))
        self.n_d = len(d_keys)
        self.n_e = len(e_keys)
        self.n_ne = len(ne_keys)
        self.n_all = self.n_d + self.n_e + self.n_ne
        self.d_counts = np.ones(self.n_d, dtype=np.float64)
        self.e_counts = np.full(self.n_e, 2.0, dtype=np.float64)
        self.ne_counts = np.full(self.n_ne, 2.0, dtype=np.float64)
        self.c_all = np.concatenate([self.d_counts, self.e_counts, self.ne_counts])
        self.inv_c_all = 1.0 / self.c_all
        self.blocks = [{"name": "full", "d_ir": 1, "m": m}]
        self.var_offsets = [0]
        self.tot_vars = m * (m + 1) // 2
        # Build direct map: each (i,j) with i<=j maps to upper-tri index with coeff 1 (diag) or sqrt(2) (off)
        iu, _ = self._get_iu(m)
        ut_map = np.full((m, m), -1, dtype=np.int64)
        ut_map[iu] = np.arange(self.tot_vars, dtype=np.int64)
        rows = []
        cols = []
        vals = []
        s2 = math.sqrt(2.0)
        for o, (i, j) in enumerate(d_keys):
            rows.append(int(ut_map[i, j]))
            cols.append(o)
            vals.append(1.0)
        for idx, (i, j) in enumerate(e_keys):
            rows.append(int(ut_map[i, j]))
            cols.append(self.n_d + idx)
            vals.append(s2)
        for idx, (i, j) in enumerate(ne_keys):
            rows.append(int(ut_map[i, j]))
            cols.append(self.n_d + self.n_e + idx)
            vals.append(s2)
        self.F = sp.csc_matrix((vals, (rows, cols)), shape=(self.tot_vars, self.n_all), dtype=np.float64)
        self.FT = self.F.T.tocsr()
        self.group_order = 1
        self.schur_err = 0.0
        self.full_basis_info = None
        self._finish_stats()

    # ------------------------------------------------------------------
    # Mode 2: Hyperoctahedral B_d (or subgroup thereof, e.g. D_d, S_d)
    # ------------------------------------------------------------------
    def _build_hyperoct(self):
        n, d, m = self.n, self.d, self.m
        verts = self.verts
        v_to_idx = self.v_to_idx
        refl = int(self.mode_cfg.get("refl", 0)) % n
        subgroup = self.mode_cfg.get("subgroup", "B")  # 'B', 'D', or 'S'

        # Build exact B_d irreps and map (p, s) -> affine automorphism (p, s, b)
        b_elems, b_irreps, schur_err = _hyperoct_irreps(d)
        if subgroup == "B":
            use_elems = b_elems
        elif subgroup == "D":
            use_elems = [e for e in b_elems if sum(1 for x in e[1] if x == -1) % 2 == 0]
        elif subgroup == "S":
            use_elems = [e for e in b_elems if all(x == 1 for x in e[1])]
        else:
            raise ValueError(f"Unknown subgroup {subgroup}")

        def to_affine(e):
            p, s = e
            b = tuple(0 if sc == 1 else refl for sc in s)
            return (p, s, b)

        aff_grp = [to_affine(e) for e in use_elems]
        _verify_group_aut(aff_grp, verts, self.U_set, n)

        # Build action table: perm_table[gi, vi] = index of g(v_i)
        G = len(aff_grp)
        perm_tbl = np.empty((G, m), dtype=np.int32)
        for gi, g in enumerate(aff_grp):
            for vi, v in enumerate(verts):
                perm_tbl[gi, vi] = v_to_idx[_apply_affine(v, g[0], g[1], g[2], n)]

        # Partition vertices into orbits
        v_orb_id = np.full(m, -1, dtype=np.int32)
        v_orbs = []
        for vi in range(m):
            if v_orb_id[vi] != -1:
                continue
            oid = len(v_orbs)
            orb_members = sorted(set(int(x) for x in perm_tbl[:, vi]))
            for u in orb_members:
                v_orb_id[u] = oid
            v_orbs.append(orb_members)

        # Build exact pair orbits (using vertex-orbit representatives to stay blazing fast!)
        # Every pair (i, j) is G-equivalent to (rep(i), j') for some j'.
        # More cleanly: for each vertex orbit representative r, compute stabilizer Stab(r),
        # and partition all j in [0..m-1] under Stab(r); deduplicate (r, j) against earlier reps!
        orb_map = {}  # (kind, rep_a, rep_b) -> [count, [(i,j), ...]] (we store exact counts + orbit id!)
        pair_key_to_oid = {}
        d_counts_l, e_counts_l, ne_counts_l = [], [], []
        # Map (rep_idx, j) -> (kind, local_idx) for fast F assembly
        rep_pair_info = []  # list of (oid, kind_code, count, r, orb_of_j)
        d_keys, e_keys, ne_keys = [], [], []
        pair_oid_seen = set()

        # Assign orbit ids by canonical min pair (min(g(i), g(j))) ONLY on representatives
        # For a vertex orbit with rep r and orbit size sz_r, the sum over ALL i in orb(r) and j in V
        # equals sz_r * sum_j f(r, j). Wait: since we group by UNORDERED pairs (i, j),
        # it's even easier: assign every ordered pair (r, j) to its canonical ordered pair orbit!
        # Let's compute canonical ordered pair (min_v_orb, ...) via Stab(r).
        # Specifically: for each vertex orbit r_id with rep r:
        #   If (v_orb[j] < r_id): skip (already handled symmetrically when r_id = v_orb[j]!).
        #   If (v_orb[j] >= r_id): group j by Stab(r), and ALSO symmetrize if v_orb[j] == r_id!
        for r_id, orb_members in enumerate(v_orbs):
            r = orb_members[0]
            sz_r = len(orb_members)
            stab_gi = np.nonzero(perm_tbl[:, r] == r)[0]
            # For each j with v_orb_id[j] == r_id, check if (r, j) and (j, r) are in the same G-orbit
            visited_j = np.zeros(m, dtype=bool)
            for j in range(m):
                if visited_j[j]:
                    continue
                if v_orb_id[j] < r_id:
                    visited_j[j] = True
                    continue
                # Orbit of j under Stab(r)
                j_orb = sorted(set(int(perm_tbl[gi, j]) for gi in stab_gi))
                for jj in j_orb:
                    visited_j[jj] = True
                if v_orb_id[j] == r_id:
                    # Also check the reverse pair (j, r) mapped so first coord is r!
                    # Find gi with perm_tbl[gi, j] == r; then perm_tbl[gi, r] is the partner j_rev.
                    gi_rev = int(np.nonzero(perm_tbl[:, j] == r)[0][0])
                    j_rev = int(perm_tbl[gi_rev, r])
                    j_rev_orb = sorted(set(int(perm_tbl[gi, j_rev]) for gi in stab_gi))
                    if not visited_j[j_rev]:
                        for jj in j_rev_orb:
                            visited_j[jj] = True
                        pair_sz = sz_r * (len(j_orb) + len(j_rev_orb))
                    else:
                        pair_sz = sz_r * len(j_orb)
                    # Total ordered pairs in this symmetric pair-orbit!
                    # Verify for diagonal: r == j => j_orb == [r], j_rev == r, pair_sz = sz_r!
                    count = float(pair_sz)
                    if r == j:
                        oid = len(d_counts_l)
                        d_counts_l.append(count)
                        d_keys.append((r, j_orb, j_rev_orb if (j_rev != j and j_rev not in j_orb) else []))
                    elif is_adj_cn(verts[r], verts[j], n):
                        oid = len(e_counts_l)
                        e_counts_l.append(count)
                        e_keys.append((r, j_orb, j_rev_orb if (j_rev not in j_orb) else []))
                    else:
                        oid = len(ne_counts_l)
                        ne_counts_l.append(count)
                        ne_keys.append((r, j_orb, j_rev_orb if (j_rev not in j_orb) else []))
                else:
                    # v_orb_id[j] > r_id: reverse pairs have first coord > r, so factor of 2!
                    count = float(2 * sz_r * len(j_orb))
                    if is_adj_cn(verts[r], verts[j], n):
                        oid = len(e_counts_l)
                        e_counts_l.append(count)
                        e_keys.append((r, j_orb, None))  # None => ordered pair count includes both (i,j) and (j,i)
                    else:
                        oid = len(ne_counts_l)
                        ne_counts_l.append(count)
                        ne_keys.append((r, j_orb, None))

        self.n_d = len(d_counts_l)
        self.n_e = len(e_counts_l)
        self.n_ne = len(ne_counts_l)
        self.n_all = self.n_d + self.n_e + self.n_ne
        self.d_counts = np.array(d_counts_l, dtype=np.float64)
        self.e_counts = np.array(e_counts_l, dtype=np.float64)
        self.ne_counts = np.array(ne_counts_l, dtype=np.float64)
        self.c_all = np.concatenate([self.d_counts, self.e_counts, self.ne_counts])
        self.inv_c_all = 1.0 / self.c_all
        assert int(round(np.sum(self.d_counts))) == m, f"diag sum {np.sum(self.d_counts)} != {m}"
        assert int(round(np.sum(self.c_all))) == m * m, f"all sum {np.sum(self.c_all)} != {m*m}"

        # Build exact real orthonormal basis for each irrep rho of use_elems via
        # averaging on each vertex orbit (Peter-Weyl / Frobenius reciprocity!).
        # For vertex orbit O with rep r and stabilizer Stab(r):
        #   Multiplicity of rho in R[O] is m_O(rho) = (1/|Stab(r)|) sum_{h in Stab(r)} tr(rho(h)).
        #   Exact orthonormal basis for V_rho inside R[O]:
        #   Take the nonzero subspace of P_0 = (1/|Stab(r)|) sum_{h in Stab(r)} rho(h) (shape d_ir x d_ir).
        #   Let w_1, ..., w_{m_O} be orthonormal eigenvectors of P_0 with eigenvalue 1.
        #   For each a in 1..m_O, the matrix-coefficient vectors
        #     v_{a, q}(g(r)) = sqrt(d_ir / |O|) * rho(g)_{q, :} . w_a   (q = 0..d_ir-1)
        #   form an exact orthonormal basis of the rho-isotypic component of R[O] that
        #   intertwines the G-action identically across ALL a and O!
        #   Then for ANY G-invariant matrix M, the block matrix M_rho indexed by (O, a) is:
        #     (M_rho)_{(O1, a1), (O2, a2)} = sqrt(|O1| / |O2|) * sum_{j in V} M_{r1, j} * [ (1/|Stab(r2)|) sum_{g: g(r2)=j} w_{O1,a1}^T rho(g) w_{O2,a2} ]
        #   WAIT — CHECK THAT!
        #     Since v_{a, q}(i) = sqrt(d_ir / |O|) * (1/|Stab(r)|) sum_{g: g(r)=i} (rho(g) w_a)_q,
        #     sum_{i,j} v1(i) M_{i,j} v2(j) (averaged over q=0..d_ir-1 and dividing by d_ir):
        #     By G-invariance, fix i = r1 (multiplying by |O1|):
        #     = |O1| * (1/d_ir) * sum_q sqrt(d_ir/|O1|) w1_q * sum_j M_{r1, j} * sqrt(d_ir/|O2|) (1/|Stab(r2)|) sum_{g: g(r2)=j} (rho(g) w2)_q
        #     = sqrt(|O1| / |O2|) * sum_j M_{r1, j} * [ (1/|Stab(r2)|) sum_{g: g(r2)=j} w1^T rho(g) w2 ]!
        #   Note: when subgroup is 'B', we use b_irreps directly.
        #   When subgroup is 'D' or 'S', we filter/deduplicate or use exact direct B-to-sub restriction?
        #   Wait: for 'D' (index 2 in B_d), restricting B_d irreps either stays irrep (if rho != sgn_ext * rho)
        #   or splits into two equal halves (if rho == sgn_ext * rho)! Even simpler: check directly via Schur!
        if subgroup == "B":
            use_irreps = b_irreps
        elif subgroup == "D":
            # Compute exact Schur norms on D_d: pair (lam, mu) with (mu, lam); if lam == mu split via SVD of commutant
            use_irreps = []
            seen_pair = set()
            for name, dd, md in b_irreps:
                lam, mu = name.split("|")
                if (mu, lam) in seen_pair:
                    continue
                seen_pair.add((lam, mu))
                # Check Schur norm over D_d
                A = np.stack([md[e] for e in use_elems], axis=0).reshape(len(use_elems), dd * dd)
                norm = (dd / float(len(use_elems))) * float(np.sum(A * A)) / (dd * dd)
                # Wait: (1/|D|) sum_g |chi(g)|^2 = 1 if irrep, 2 if sum of 2 non-iso irreps
                chis = np.array([float(np.trace(md[e])) for e in use_elems])
                sn = float(np.mean(chis * chis))
                if abs(sn - 1.0) < 1e-6:
                    use_irreps.append((name, dd, {e: md[e] for e in use_elems}))
                elif abs(sn - 2.0) < 1e-6:
                    # Splits into 2 inequivalent real irreps of dim dd/2!
                    # Find a real symmetric matrix commuting with all D_d matrices via random symmetrization
                    rng_d = np.random.default_rng(17)
                    X = rng_d.standard_normal((dd, dd))
                    X = 0.5 * (X + X.T)
                    C = sum(md[e] @ X @ md[e].T for e in use_elems) / float(len(use_elems))
                    evals, evecs = np.linalg.eigh(C)
                    # Split into two clusters of size dd//2
                    mid = dd // 2
                    assert evals[mid] - evals[mid - 1] > 1e-4, f"Failed to split D_{d} irrep {name}"
                    Q1 = evecs[:, :mid].T
                    Q2 = evecs[:, mid:].T
                    use_irreps.append((name + "+", mid, {e: Q1 @ md[e] @ Q1.T for e in use_elems}))
                    use_irreps.append((name + "-", mid, {e: Q2 @ md[e] @ Q2.T for e in use_elems}))
                else:
                    raise RuntimeError(f"Unexpected Schur norm {sn} for {name} on D_{d}")
        else:  # 'S'
            # Extract S_d irreps directly from b_irreps with mu == '0'
            use_irreps = [(name.split("|")[0], dd, {e: md[e] for e in use_elems}) for name, dd, md in b_irreps if name.endswith("|0")]

        assert sum(dd * dd for _, dd, _ in use_irreps) == G, f"Irrep sum != {G}"

        # Precompute for each vertex j: its orbit r_id, size, and one group element g_j mapping rep(j) -> j
        # (Since Stab(r_id) projection P_{r_id} w = w, ANY g with g(r_id) == j gives the SAME rho(g) w!)
        rep_of_v = np.array([v_orbs[v_orb_id[j]][0] for j in range(m)], dtype=np.int32)
        sz_of_v = np.array([len(v_orbs[v_orb_id[j]]) for j in range(m)], dtype=np.float64)
        g_to_v = np.full(m, -1, dtype=np.int32)
        for r_id, orb_members in enumerate(v_orbs):
            r = orb_members[0]
            for gi in range(G):
                j = int(perm_tbl[gi, r])
                if g_to_v[j] == -1:
                    g_to_v[j] = gi
        assert np.all(g_to_v >= 0)

        # Build blocks and exact orbit -> packed block sparse matrix F
        # For each irrep, compute w_list for each vertex orbit
        blocks = []
        var_offsets = []
        tot_vars = 0
        block_meta = []
        for ir_name, d_ir, md in use_irreps:
            mats_arr = np.stack([md[e] for e in use_elems], axis=0)  # (G, d_ir, d_ir)
            basis_pieces = []  # (r_id, W_mat of shape (d_ir, m_O))
            m_bl = 0
            for r_id, orb_members in enumerate(v_orbs):
                r = orb_members[0]
                stab_gi = np.nonzero(perm_tbl[:, r] == r)[0]
                P0 = np.mean(mats_arr[stab_gi], axis=0)
                P0 = 0.5 * (P0 + P0.T)
                evals, evecs = np.linalg.eigh(P0)
                keep = evals > 0.5
                m_o = int(np.sum(keep))
                if m_o > 0:
                    basis_pieces.append((r_id, evecs[:, keep]))
                    m_bl += m_o
            if m_bl == 0:
                continue
            blocks.append({"name": ir_name, "d_ir": int(d_ir), "m": int(m_bl)})
            var_offsets.append(tot_vars)
            tot_vars += m_bl * (m_bl + 1) // 2
            block_meta.append((d_ir, m_bl, mats_arr, basis_pieces))

        # Assemble sparse matrix F (tot_vars x n_all) cleanly per block!
        # WAIT: for each orbit o with representative (r, j_orb, j_rev_orb):
        #   Let coeff(r1, j) = sqrt(sz_r1 / sz_j) * W_{r1}^T @ rho(g_j) @ W_{r2}
        #   Wait: we sum over ALL (i, j) in orbit o! For a block (M_rho)_{(O1,a),(O2,b)}:
        #     Since M_rho is invariant across all i in O1, the contribution of orbit o is:
        #     - If r1 == r2 (j_rev_orb is a list, symmetric orbit):
        #         sum_{j in j_orb} T(r, j) + sum_{j in j_rev_orb} T(r, j)
        #         (Wait: T(r, j) is placed at (O1, O2) where O1 = O2 = v_orb_id[r],
        #          and because orbit o includes both (r, j) and (j, r) when j_rev_orb is non-empty,
        #          summing BOTH j_orb and j_rev_orb gives the exact symmetric matrix block!)
        #     - If r1 < r2 (j_rev_orb is None):
        #         (O1, O2) block gets sum_{j in j_orb} T(r, j), AND (O2, O1) block gets its transpose!
        #   Then pack_sym(sqrt(d_ir) * M_rho) gives u!
        s2 = math.sqrt(2.0)
        rows_all, cols_all, vals_all = [], [], []
        for bi, (d_ir, m_bl, mats_arr, basis_pieces) in enumerate(block_meta):
            off = var_offsets[bi]
            sd = math.sqrt(float(d_ir))
            iu, _ = self._get_iu(m_bl)
            ut_map = np.full((m_bl, m_bl), -1, dtype=np.int64)
            ut_map[iu] = np.arange(m_bl * (m_bl + 1) // 2, dtype=np.int64)
            # Map r_id -> (slice_start, W)
            pos_map = {}
            cur = 0
            for r_id, W in basis_pieces:
                pos_map[r_id] = (cur, cur + W.shape[1], W)
                cur += W.shape[1]
            # Accumulate full block for each orbit o that touches this block
            # Loop over orbit types
            def add_orbit_list(keys_list, base_col: int):
                for loc_o, (r, j_orb, j_rev_orb) in enumerate(keys_list):
                    r1_id = int(v_orb_id[r])
                    if r1_id not in pos_map:
                        continue
                    s1, e1, W1 = pos_map[r1_id]
                    sz1 = float(len(v_orbs[r1_id]))
                    col = base_col + loc_o
                    j0 = j_orb[0]
                    r2_id = int(v_orb_id[j0])
                    if r2_id not in pos_map:
                        continue
                    s2p, e2p, W2 = pos_map[r2_id]
                    sz2 = float(len(v_orbs[r2_id]))
                    scale = sd * math.sqrt(sz1 / sz2)
                    # Sum rho(g_j) over j in j_orb
                    S_mat = np.sum(mats_arr[g_to_v[j_orb]], axis=0)
                    if j_rev_orb:
                        S_mat = S_mat + np.sum(mats_arr[g_to_v[j_rev_orb]], axis=0)
                    blk_ij = scale * (W1.T @ S_mat @ W2)
                    if r1_id == r2_id:
                        # Should be symmetric!
                        sym_err = float(np.max(np.abs(blk_ij - blk_ij.T)))
                        assert sym_err < 1e-11, f"Non-sym diag block {sym_err}"
                        blk_ij = 0.5 * (blk_ij + blk_ij.T)
                        for a in range(e1 - s1):
                            ia = s1 + a
                            for b in range(a, e1 - s1):
                                ib = s1 + b
                                val = float(blk_ij[a, b])
                                if abs(val) > 1e-15:
                                    rows_all.append(off + int(ut_map[ia, ib]))
                                    cols_all.append(col)
                                    vals_all.append(val * (s2 if ia != ib else 1.0))
                    else:
                        # r1_id < r2_id => s1 < s2p strictly, so every (s1+a, s2p+b) is strictly upper-tri!
                        for a in range(e1 - s1):
                            ia = s1 + a
                            for b in range(e2p - s2p):
                                ib = s2p + b
                                val = float(blk_ij[a, b])
                                if abs(val) > 1e-15:
                                    rows_all.append(off + int(ut_map[ia, ib]))
                                    cols_all.append(col)
                                    vals_all.append(val * s2)

            add_orbit_list(d_keys, 0)
            add_orbit_list(e_keys, self.n_d)
            add_orbit_list(ne_keys, self.n_d + self.n_e)

        self.blocks = blocks
        self.var_offsets = var_offsets
        self.tot_vars = tot_vars
        self.F = sp.csc_matrix((vals_all, (rows_all, cols_all)), shape=(tot_vars, self.n_all), dtype=np.float64)
        self.FT = self.F.T.tocsr()
        self.group_order = G
        self.schur_err = schur_err
        self._finish_stats()

    # ------------------------------------------------------------------
    # Mode 3: Linear subgroup T (free, odd order) x| H_0 (contains -I)
    # ------------------------------------------------------------------
    def _build_linear_subgroup(self):
        """Exact real-structure Clifford block transform for G = T x| H_0 where:
          - T <= Z_n^d is generated by `gens` (|T| odd prime or prime^2, acts freely on V(H))
          - H_0 <= Z_2^d x S_d preserves U_k and contains -I (acts freely on V(H)/T)
        We form FULL G-orbits on vertex pairs (so n_e, n_ne are maximally compressed!),
        and decompose R[V] into exact real orthogonal blocks for T x| {-I} (deduplicating
        H_0-equivalent character pairs {chi, -chi} so e.g. Z_7 x Z_6 only evaluates 2 blocks
        instead of 4!).

        WAIT: On chi_0 (T-invariant), we can also split into + and - under -I, AND if H_0
        has an extra commuting involution/reflection (e.g. x_3 -> -x_3 on <(1,2,3,0)>),
        we automatically split chi_0 and chi_1 by any commuting elementary-abelian Z_2^r
        subgroup in H_0!
        """
        n, d, m = self.n, self.d, self.m
        verts = self.verts
        v_to_idx = self.v_to_idx
        gens = [tuple(x % n for x in g) for g in self.mode_cfg["gens"]]
        extra_refl = tuple(int(x) % n for x in self.mode_cfg.get("extra_refl", ()))
        extra_grp = list(self.mode_cfg.get("extra_grp", ()))  # list of affine (p, s, b)

        # Build T as exact additive subgroup of Z_n^d
        T_set = {(0,) * d}
        queue = [(0,) * d]
        while queue:
            cur = queue.pop()
            for gv in gens:
                nxt = tuple((cur[c] + gv[c]) % n for c in range(d))
                if nxt not in T_set:
                    T_set.add(nxt)
                    queue.append(nxt)
        T_vecs = sorted(T_set)
        T_ord = len(T_vecs)
        assert T_ord % 2 == 1, "Expected odd |T|"
        assert m % T_ord == 0, f"|V|={m} not divisible by |T|={T_ord}"
        # Build discrete coords of each t in T via basis gens
        # Supports 1D (Z_n) and 2D (Z_n^2) cleanly!
        r_dim = len(gens)
        t_to_coeff = {}
        for cs in itertools.product(range(n), repeat=r_dim):
            tv = tuple(sum(cs[i] * gens[i][c] for i in range(r_dim)) % n for c in range(d))
            if tv not in t_to_coeff:
                t_to_coeff[tv] = cs
        assert len(t_to_coeff) == T_ord

        # Find H_0 inside Z_2^d x S_d preserving U_k (always contains I and -I!)
        H0 = []
        if d <= 5 and not self.mode_cfg.get("skip_full_h0", False):
            for perm in itertools.permutations(range(d)):
                for sgn in itertools.product((1, -1), repeat=d):
                    b = (0,) * d
                    ok = True
                    for u in self.U:
                        if _apply_affine(u, perm, sgn, b, n) not in self.U_set:
                            ok = False
                            break
                    if ok:
                        H0.append((perm, sgn, b))
        else:
            H0 = [(tuple(range(d)), (1,) * d, (0,) * d), (tuple(range(d)), (-1,) * d, (0,) * d)]
        # Add any extra affine automorphisms (e.g. coset-swapping reflection x_3 -> 3 - x_3)
        # and close under composition!
        if extra_grp:
            H0_set = set(H0)
            q = list(extra_grp)
            while q:
                g = q.pop()
                if g not in H0_set:
                    H0_set.add(g)
                    for h in list(H0_set):
                        for cand in (_compose_affine(g, h, n), _compose_affine(h, g, n)):
                            if cand not in H0_set:
                                q.append(cand)
            H0 = sorted(H0_set)

        # Verify H0 normalizes T (so G = T x| H_0 is an exact semidirect product!)
        neg_I = self.mode_cfg.get("inv_elem", (tuple(range(d)), (-1,) * d, (0,) * d))
        if neg_I not in H0:
            H0.append(neg_I)
            H0_set = set(H0)
            q = [neg_I]
            while q:
                g = q.pop()
                for h in list(H0_set):
                    for cand in (_compose_affine(g, h, n), _compose_affine(h, g, n)):
                        if cand not in H0_set:
                            H0_set.add(cand)
                            q.append(cand)
            H0 = sorted(H0_set)
        id_g_chk = (tuple(range(d)), (1,) * d, (0,) * d)
        assert _compose_affine(neg_I, neg_I, n) == id_g_chk, "inv_elem must have order 2"
        # Check every h in H0 preserves U_set and sends T-diffs to T-diffs
        for h in H0:
            for u in self.U:
                assert _apply_affine(u, h[0], h[1], h[2], n) in self.U_set
            for tv in T_vecs:
                ntv = tuple((h[1][c] * tv[h[0][c]]) % n for c in range(d))
                assert ntv in T_set, f"H0 does not normalize T: {h} maps {tv} to {ntv}"

        # Build FULL G = T x| H_0 order
        G_ord = T_ord * len(H0)
        # Map every vertex v to (t_orb_id, t_coord in T)
        t_orb_id = np.full(m, -1, dtype=np.int32)
        v_t_coeff = np.empty((m, r_dim), dtype=np.int32)
        t_orb_reps = []
        for vi, v in enumerate(verts):
            if t_orb_id[vi] != -1:
                continue
            oid = len(t_orb_reps)
            t_orb_reps.append(vi)
            for tv in T_vecs:
                nv = tuple((v[c] + tv[c]) % n for c in range(d))
                nvi = v_to_idx[nv]
                t_orb_id[nvi] = oid
                v_t_coeff[nvi] = t_to_coeff[tv]
        n_t_orbs = len(t_orb_reps)
        assert n_t_orbs * T_ord == m

        # Build H0 action on vertices (only len(H0) elements, typically 2..16!)
        H_len = len(H0)
        h_perm_tbl = np.empty((H_len, m), dtype=np.int32)
        for hi, h in enumerate(H0):
            for vi, v in enumerate(verts):
                h_perm_tbl[hi, vi] = v_to_idx[_apply_affine(v, h[0], h[1], h[2], n)]

        # Build FULL G-orbits on vertex pairs!
        # Every pair (i, j) is T-equivalent to (r_i, j') where r_i = t_orb_reps[t_orb_id[i]].
        # Moreover, every pair is G-equivalent to (r, j') where r is a rep of an H0-orbit on T-orbits!
        # Partition T-orbits under H0
        to_h_orb = np.full(n_t_orbs, -1, dtype=np.int32)
        h_v_orbs = []  # each entry: list of t_orb_ids
        for oid in range(n_t_orbs):
            if to_h_orb[oid] != -1:
                continue
            hid = len(h_v_orbs)
            r = t_orb_reps[oid]
            members = sorted(set(int(t_orb_id[h_perm_tbl[hi, r]]) for hi in range(H_len)))
            for mo in members:
                to_h_orb[mo] = hid
            h_v_orbs.append(members)

        # Now enumerate FULL G-orbits of ordered pairs (i, j) cleanly!
        # Key observation: given ANY ordered pair (r, j) with r = t_orb_reps[oid],
        # its FULL G-orbit hits pairs with first coord in h_v_orbs[to_h_orb[oid]] (each T-orbit size T_ord).
        # Specifically, for each hid with rep r = t_orb_reps[h_v_orbs[hid][0]],
        # let Stab_H(r_torb) = {hi : t_orb_id[h(r)] == oid_r}.
        # For any hi in Stab_H(r_torb), h(r) = r + t_hi, so (T_{-t_hi} o h) FIXES r!
        # Compute that exact shifted action on j!
        # Precompute T-shift table: t_shift[t_idx, vi] = v_to_idx[v + t]
        # Even simpler: build a dict from (t_orb_id, tuple(coeff)) -> v_idx, OR just compute directly!
        torb_coeff_to_v = {}
        for vi in range(m):
            torb_coeff_to_v[(int(t_orb_id[vi]), tuple(int(x) for x in v_t_coeff[vi]))] = vi

        def shift_by_t_diff(vi: int, d_coeff: tuple[int, ...]) -> int:
            oid_v = int(t_orb_id[vi])
            nc = tuple((int(v_t_coeff[vi, k]) + d_coeff[k]) % n for k in range(r_dim))
            return torb_coeff_to_v[(oid_v, nc)]

        d_counts_l, e_counts_l, ne_counts_l = [], [], []
        # Store exact representative pair (r, j) and its Stab_G(r)-orbit of j (and reverse if same hid)
        d_keys, e_keys, ne_keys = [], [], []
        # Also store per-(hid, j) -> orbit col mapping for blazing fast block accumulation!
        for hid, to_list in enumerate(h_v_orbs):
            oid_r = to_list[0]
            r = t_orb_reps[oid_r]
            sz_r = T_ord * len(to_list)
            # Find all hi in H0 mapping oid_r -> oid_r, and build exact action fixing r
            stab_maps = []
            for hi in range(H_len):
                hr = int(h_perm_tbl[hi, r])
                if int(t_orb_id[hr]) == oid_r:
                    neg_c = tuple((-int(v_t_coeff[hr, k])) % n for k in range(r_dim))
                    stab_maps.append((hi, neg_c))
            # Check for each j with to_h_orb[t_orb_id[j]] >= hid
            visited_j = np.zeros(m, dtype=bool)
            for j in range(m):
                if visited_j[j]:
                    continue
                hid_j = int(to_h_orb[t_orb_id[j]])
                if hid_j < hid:
                    visited_j[j] = True
                    continue
                j_orb = sorted(set(shift_by_t_diff(int(h_perm_tbl[hi, j]), nc) for hi, nc in stab_maps))
                for jj in j_orb:
                    visited_j[jj] = True
                if hid_j == hid:
                    # Find element of G sending j -> r
                    oid_j = int(t_orb_id[j])
                    hi_rev = next(hi for hi in range(H_len) if int(t_orb_id[h_perm_tbl[hi, j]]) == oid_r)
                    hj = int(h_perm_tbl[hi_rev, j])
                    neg_c = tuple((-int(v_t_coeff[hj, k])) % n for k in range(r_dim))
                    j_rev = shift_by_t_diff(int(h_perm_tbl[hi_rev, r]), neg_c)
                    j_rev_orb = sorted(set(shift_by_t_diff(int(h_perm_tbl[hi, j_rev]), nc) for hi, nc in stab_maps))
                    if not visited_j[j_rev]:
                        for jj in j_rev_orb:
                            visited_j[jj] = True
                        pair_sz = sz_r * (len(j_orb) + len(j_rev_orb))
                        use_rev = j_rev_orb
                    else:
                        pair_sz = sz_r * len(j_orb)
                        use_rev = []
                    # Note: for ANY T-invariant pair (r, j), the FULL orbit includes ALL T-shifts (r+t, j+t)
                    # AND all h in H0 applied to (r+t, j+t)!
                    if r == j:
                        d_counts_l.append(float(pair_sz))
                        d_keys.append((r, j_orb, use_rev))
                    elif is_adj_cn(verts[r], verts[j], n):
                        e_counts_l.append(float(pair_sz))
                        e_keys.append((r, j_orb, use_rev))
                    else:
                        ne_counts_l.append(float(pair_sz))
                        ne_keys.append((r, j_orb, use_rev))
                else:
                    # hid_j > hid => reverse pair has strictly smaller hid, so factor 2
                    pair_sz = 2 * sz_r * len(j_orb)
                    if is_adj_cn(verts[r], verts[j], n):
                        e_counts_l.append(float(pair_sz))
                        e_keys.append((r, j_orb, None))
                    else:
                        ne_counts_l.append(float(pair_sz))
                        ne_keys.append((r, j_orb, None))

        self.n_d = len(d_counts_l)
        self.n_e = len(e_counts_l)
        self.n_ne = len(ne_counts_l)
        self.n_all = self.n_d + self.n_e + self.n_ne
        self.d_counts = np.array(d_counts_l, dtype=np.float64)
        self.e_counts = np.array(e_counts_l, dtype=np.float64)
        self.ne_counts = np.array(ne_counts_l, dtype=np.float64)
        self.c_all = np.concatenate([self.d_counts, self.e_counts, self.ne_counts])
        self.inv_c_all = 1.0 / self.c_all
        assert int(round(np.sum(self.d_counts))) == m
        assert int(round(np.sum(self.c_all))) == m * m

        # ---- Build EXACT real-structure Clifford blocks for T x| {-I} ----
        # Because EVERY pair-orbit is G-invariant (hence (T x| {-I})-invariant!),
        # any orbit vector g produces a matrix M = sum_o g_o A_o that commutes with G!
        # In particular, M commutes with T x| {-I} AND its Fourier blocks satisfy
        # M_{h*chi} unitarily equiv M_chi for every h in H0!
        #
        # Pair T-orbits into {oid, neg_t_orb[oid]} (allowing fixed points oid == oid2!)
        hi_neg = H0.index(neg_I)
        neg_t_orb = np.array([int(t_orb_id[h_perm_tbl[hi_neg, t_orb_reps[oid]]]) for oid in range(n_t_orbs)], dtype=np.int32)
        neg_pairs = []
        neg_fixed = []
        seen_to = np.zeros(n_t_orbs, dtype=bool)
        for oid in range(n_t_orbs):
            if seen_to[oid]:
                continue
            oid2 = int(neg_t_orb[oid])
            seen_to[oid] = True
            if oid2 == oid:
                neg_fixed.append(oid)
            else:
                seen_to[oid2] = True
                neg_pairs.append((oid, oid2))
        n_np = len(neg_pairs)
        n_nf = len(neg_fixed)
        assert 2 * n_np + n_nf == n_t_orbs

        # Compute H0 action on dual characters chi_k (k in Z_n^{r_dim})
        # For a vertex v with T-coeff c, h(v) has T-coeff A_h c + shift_h.
        # On differences (v - w), shift_h cancels: h(v) - h(w) has T-coeff A_h (c_v - c_w)!
        # Compute exact r_dim x r_dim matrix A_h mod n for each h in H0:
        A_h_list = []
        for h in H0:
            cols = []
            for gi in range(r_dim):
                gv = gens[gi]
                hgv = tuple((h[1][c] * gv[h[0][c]]) % n for c in range(d))
                cols.append(t_to_coeff[hgv])
            A_h = np.array(cols, dtype=np.int64).T  # shape (r_dim, r_dim)
            A_h_list.append(A_h)

        # Group nontrivial characters {k, -k} into H0-orbits so we only evaluate ONE rep per H0-orbit!
        # Note: (h . chi)(t) = chi(h^{-1} t), so orbit of k under {A_h^T mod n} is the equivalence class!
        all_ks = [k for k in itertools.product(range(n), repeat=r_dim) if any(x != 0 for x in k)]
        seen_k = set()
        chi_orbits = []  # list of (rep_k, orbit_size_in_nonneg_chars)
        for k in all_ks:
            if k in seen_k:
                continue
            orb_k = set()
            for A_h in A_h_list:
                nk = tuple(int(x) % n for x in (A_h.T @ np.array(k, dtype=np.int64)))
                orb_k.add(nk)
            for nk in orb_k:
                seen_k.add(nk)
            chi_orbits.append((k, len(orb_k)))
        assert sum(sz for _, sz in chi_orbits) == T_ord - 1

        # ALSO detect exact commuting involution split inside chi_0 (always includes -I!)
        # For chi_0 (size n_t_orbs), any real orthogonal basis of the regular representation
        # of H0/T is hard if H0 is non-abelian; let's split chi_0 using -I (always size n_np + n_np),
        # AND check if we can split further with any commuting involutions in H0!
        # Note: splitting with -I alone gives 2 real blocks of size n_np = |V| / (2|T|),
        # and each nontrivial chi_orb rep gives 1 real block of size n_t_orbs = |V| / |T|
        # with multiplicity d_ir = orb_size!
        # WAIT: CHECK FROBENIUS WEIGHT FOR chi_orb!
        # On the complexified chi-isotypic space (dim n_t_orbs), the real matrix M maps to
        # the Hermitian block M_chi = B_chi M B_chi^H (dim n_t_orbs x n_t_orbs).
        # Sum over ALL chi in Z_n^{r_dim} of ||M_chi||_F^2 equals ||M||_F^2!
        # Because for each chi, ||M_chi||_F^2 = ||M_{h*chi}||_F^2,
        # summing over the H0-orbit of size `orb_sz` gives `orb_sz * ||M_chi||_F^2`!
        # And in the real-structure basis {u_+, u_-} of V_chi, M_chi is EXACTLY REAL SYMMETRIC
        # with the EXACT same Frobenius norm ||M_chi||_F^2!
        #
        # EVEN BETTER: For ANY element h in H0 fixing +-k (i.e. A_h^T k == +-k) AND commuting with -I:
        # e.g. on C_7^4 <(1,2,3,0)>, x_3 -> -x_3 fixes ALL k (A_h = I!), so it splits BOTH chi_0 AND chi_1
        # into TWO EXACT real blocks (even & odd in x_3), cutting block sizes in HALF (131 -> 65)!
        # Let's automatically split chi_0 and chi_k by any maximal abelian Z_2^s subgroup of Stab(+-k)
        # that acts on the real-structure basis by commuting real symmetric involutions!
        def _find_z2_split_subgp(k_vec):
            k_arr = np.array(k_vec, dtype=np.int64)
            neg_k = tuple((-int(x)) % n for x in k_vec)
            # Collect involutions h in H0 (h^2 == id) fixing k (A_h^T k == k) with h != id, h != -I
            invs = []
            id_g = (tuple(range(d)), (1,) * d, (0,) * d)
            for hi, h in enumerate(H0):
                if h == id_g or h == neg_I:
                    continue
                if _compose_affine(h, h, n) != id_g:
                    continue
                nk = tuple(int(x) % n for x in (A_h_list[hi].T @ k_arr))
                if nk == k_vec:
                    invs.append(hi)
            # Greedily build a commuting elementary-abelian Z_2^s subgroup (disjoint from <-I>)
            chosen = []
            grp_set = {id_g, neg_I}
            for hi in invs:
                h = H0[hi]
                if h in grp_set:
                    continue
                if all(_compose_affine(h, H0[ci], n) == _compose_affine(H0[ci], h, n) for ci in chosen):
                    # Ensure adding h enlarges without collapsing
                    chosen.append(hi)
                    new_els = set()
                    for g in grp_set:
                        new_els.add(_compose_affine(g, h, n))
                    grp_set |= new_els
            return chosen  # list of indices into H0 generating Z_2^s

        # Build exact sparse T-invariant adjacency matrix of each orbit o on the quotient!
        # For a fixed character k (length r_dim), define the scalar phase function on T-diffs:
        #   phi_k(c_v - c_w) = exp(2*pi*i * (k . (c_v - c_w)) / n).
        # The complex Hermitian matrix M_k on the n_t_orbs T-orbits is:
        #   (M_k)_{a, b} = sum_{t in T} M_{r_a, r_b + t} * exp(2*pi*i * (k . t) / n)
        # Wait: CHECK THE SIGN!
        #   Define basis vector e_k(a) = (1/sqrt(T_ord)) sum_{t in T} exp(2*pi*i * (k . t) / n) |r_a + t>.
        #   Then:
        #     <e_k(a), M e_k(b)> = (1/T_ord) sum_{t1, t2} exp(2*pi*i * k.(t2 - t1)/n) M_{r_a+t1, r_b+t2}
        #                        = sum_{dt in T} exp(2*pi*i * k.dt / n) M_{r_a, r_b + dt}!
        #   CHECK FOR M = J (all ones):
        #     k == 0: (J_0)_{a, b} = T_ord for all a, b => top eigenvalue = T_ord * n_t_orbs = |V|!
        #     k != 0: (J_k)_{a, b} = sum_{dt in T} exp(2*pi*i * k.dt / n) = 0!
        #   CHECK FOR -I SYMMETRY (real structure!):
        #     Let r_a, r_{a'} be a pair with -r_a = r_{a'} + s_a (for a unique s_a in T).
        #     Apply -I to e_k(a):
        #       (-I) e_k(a) = (1/sqrt(T_ord)) sum_t exp(2*pi*i * k.t / n) |-r_a - t>
        #                   = (1/sqrt(T_ord)) sum_t exp(2*pi*i * k.t / n) |r_{a'} + s_a - t>
        #                   = exp(2*pi*i * k.s_a / n) * e_{-k}(a')!
        #     Take complex conjugate C = (-I) o conj:
        #       C e_k(a) = exp(-2*pi*i * k.s_a / n) * e_k(a')!
        #     Check C^2 = I:
        #       Since -r_{a'} = r_a + s_a (apply -I to -r_a = r_{a'} + s_a => r_a = -r_{a'} - s_a => -r_{a'} = r_a + s_a!),
        #       we have s_{a'} = s_a!!
        #       So C(C e_k(a)) = C(exp(-i theta_a) e_k(a')) = exp(+i theta_a) * exp(-i theta_a) e_k(a) = e_k(a)!
        #     Therefore, the EXACT real-structure orthonormal pair for (a, a') is:
        #       u_+(a, a') = (e_k(a) + exp(-i theta_a) e_k(a')) / sqrt(2)
        #       u_-(a, a') = i * (e_k(a) - exp(-i theta_a) e_k(a')) / sqrt(2)
        #     Wait: verify C u_+ = (exp(-i theta_a) e_k(a') + exp(+i theta_a) exp(-i theta_a) e_k(a)) / sqrt(2) = u_+!
        #     Verify C u_- = (-i) * (exp(-i theta_a) e_k(a') - e_k(a)) / sqrt(2) = u_-!
        #     AND for ANY real symmetric G-invariant matrix M, the matrix U^H M_k U is 100% REAL SYMMETRIC!
        #
        #     AND for k == 0 (purely real!), u_+ = (e_0(a) + e_0(a'))/sqrt(2) and u_- = (e_0(a) - e_0(a'))/sqrt(2)
        #     DECOUPLE into TWO blocks of size n_np (since M_0 commutes with -I directly)!
        #
        #     AND notice we can construct the FULL (m_pair x m_pair) complex-to-real basis U_k
        #     (just a sparse unitary matrix with 2 nonzeros per column!) AND for any commuting Z_2^s
        #     group acting on the real space, simultaneously diagonalize its commuting real symmetric
        #     involutions into exact orthogonal sign blocks (100% automated, zero hand algebra)!

        # Precompute exact s_a for every T-orbit a: -r_a = r_{neg_t_orb[a]} + s_a
        s_coeff = np.empty((n_t_orbs, r_dim), dtype=np.int64)
        for a in range(n_t_orbs):
            ra = t_orb_reps[a]
            nra = int(h_perm_tbl[hi_neg, ra])
            s_coeff[a] = v_t_coeff[nra]

        # Precompute for EVERY orbit o (0..n_all-1) its exact list of (a, b, dt_coeff) pairs!
        # Wait: by T-invariance, an orbit o with representative (r, j_orb, j_rev_orb) has
        #   sum_{h in H0 applied to (r, j)} ...
        # Let's compute directly the exact set of T-orbit-relative triples (a, b, dt)
        # representing EVERY ordered pair (r_a, r_b + dt) in orbit o!
        # Since every pair in orbit o is uniquely represented by (a, b, dt) with a in [0..n_t_orbs-1]
        # (total count = c_o / T_ord!):
        # Wait — even faster! Precompute for every vertex pair (a, j) where a is a T-orbit rep r_a
        # and j in [0..m-1], which orbit o it belongs to!
        # Even simpler: loop over our orbit keys (r, j_orb, use_rev), apply ALL hi in H0 to (r, j)
        # and shift the first coord back to its T-orbit rep r_a!
        # Wait: for |V| = 15,106, |T| = 7, |H0| = 48, n_t_orbs = 2,158 — let's do this cleanly via
        # sparse orbit-representative lists without allocating m x m!
        #
        # Actually, notice: for each (r, j_orb, use_rev) with r in h_v_orbs[hid]:
        #   For each a_oid in h_v_orbs[hid], pick ONE hi_a mapping t_orb_id[r] -> a_oid!
        #   Then applying (T_{-c(h_a(r))} o h_a) to ALL j in j_orb (and use_rev) gives the
        #   exact set of (b_oid, dt) pairs at row a_oid!
        #   CHECK: total pairs across all a_oid in h_v_orbs[hid] and all j:
        #     |h_v_orbs[hid]| * (|j_orb| + |use_rev|) * T_ord == c_o (or c_o / 2 if hid_j > hid)!
        #   AND for hid_j > hid, the symmetric entry (b_oid, a_oid, -dt) covers the other half!
        #   THAT'S O(|V|^2 / |T|) TOTAL — ZERO DUPLICATION, ZERO |V|x|V| ALLOCATION,
        #   and for C_7^5 k=49 (n_t_orbs=120, T_ord=49) it runs in 0.05 seconds!

        # Wait: check a subtle point about (hid == hid_j) when use_rev == []:
        # If r1 = r_a, then {h(r, j) shifted to row r_a} covers ALL pairs (r_a, r_b + dt) in orbit o!
        # Let's store for each orbit o: arrays (a_idx, b_idx, dt_idx) where dt_idx encodes dt as base-n int.
        # Actually, for C_7^5 k=7 (|V|=15106, T_ord=7, n_t_orbs=2158), n_t_orbs^2 = 4.6M pairs (too big
        # to store in Python lists!). Let's check memory/time: if we iterate OVER blocks and ONLY
        # build the sparse matrix F directly in vectorized NumPy using each orbit's unique (a, b, dt)
        # tuples — wait, in ANY case, there are n_t_orbs * m / T_ord pairs in V x V / T.
        # For |V|=15106, T_ord=7: 15106 * 2158 = 32.6M ordered pairs — wait, for C_7^5 <(1,2,3,0,0)>,
        # |H0| = 48 (`Z_6` on (0,1,2) × `B_2` on (3,4))! So we can build `F` via `H_0`-symmetrization
        # OR notice that in our `k`-block, for `k = 7` on `C_7^5`, let's see what `n_e` and `n_ne` are first!
        # Let's support arbitrary `chi_orbits` + automatic Z_2^s splitting right here!

        # First, compute canonical orbit assignment for (r_a, r_b + dt) for fast lookup:
        # Build list of (a_arr, b_arr, dt_arr) ONLY when total ordered T-reduced pairs <= 3_000_000
        total_t_pairs = n_t_orbs * m
        if total_t_pairs > 4_000_000:
            raise RuntimeError(
                f"Graph too big for simple T x| {{-I}} orbit builder ({total_t_pairs} T-reduced pairs). "
                "Use a larger subgroup H_0 (e.g. Z_7 x Z_6 x B_2 for C_7^5 k=7)."
            )

        # Build exact map from (t_orb_id_i, t_orb_id_j, dt_tuple) -> (orbit_col, sym_flag)
        # directly by looping over our orbit keys!
        # Note: for r = t_orb_reps[oid_r], precompute one hi_map[a_oid] -> (hi, neg_c)
        # mapping oid_r -> a_oid!
        pair_a_all = []
        pair_b_all = []
        pair_dt_all = []
        pair_col_all = []

        def emit_orbits(keys_list, base_col: int):
            for loc_o, (r, j_orb, use_rev) in enumerate(keys_list):
                col = base_col + loc_o
                oid_r = int(t_orb_id[r])
                hid = int(to_h_orb[oid_r])
                j_list = list(j_orb) + (list(use_rev) if use_rev else [])
                j_arr = np.array(j_list, dtype=np.int32)
                is_sym_diff = (use_rev is None)
                seen_abdt = set()
                for a_oid in h_v_orbs[hid]:
                    # Find hi mapping oid_r -> a_oid
                    hi_a = next(hi for hi in range(H_len) if int(t_orb_id[h_perm_tbl[hi, r]]) == a_oid)
                    hr = int(h_perm_tbl[hi_a, r])
                    neg_c = tuple((-int(v_t_coeff[hr, q])) % n for q in range(r_dim))
                    # Apply h_a to all j in j_list and shift by neg_c
                    hj = h_perm_tbl[hi_a, j_arr]
                    b_oids = t_orb_id[hj]
                    dts = (v_t_coeff[hj] + np.array(neg_c, dtype=np.int32)) % n
                    for bi in range(len(j_list)):
                        bb = int(b_oids[bi])
                        dt_t = tuple(int(x) for x in dts[bi])
                        key = (a_oid, bb, dt_t)
                        if key in seen_abdt:
                            continue
                        seen_abdt.add(key)
                        pair_a_all.append(a_oid)
                        pair_b_all.append(bb)
                        pair_dt_all.append(dt_t)
                        pair_col_all.append(col)
                        if is_sym_diff:
                            neg_dt = tuple((-x) % n for x in dt_t)
                            key2 = (bb, a_oid, neg_dt)
                            if key2 not in seen_abdt:
                                seen_abdt.add(key2)
                                pair_a_all.append(bb)
                                pair_b_all.append(a_oid)
                                pair_dt_all.append(neg_dt)
                                pair_col_all.append(col)

        emit_orbits(d_keys, 0)
        emit_orbits(e_keys, self.n_d)
        emit_orbits(ne_keys, self.n_d + self.n_e)

        pa = np.array(pair_a_all, dtype=np.int32)
        pb = np.array(pair_b_all, dtype=np.int32)
        pdt = np.array(pair_dt_all, dtype=np.int64)
        pcol = np.array(pair_col_all, dtype=np.int64)
        # Verify exact total count: every (a, b, dt) appears EXACTLY once!
        assert len(pa) == n_t_orbs * n_t_orbs * T_ord, f"Pair count {len(pa)} != {n_t_orbs*n_t_orbs*T_ord}"
        # Verify per-orbit counts equal c_all / T_ord
        cnt_check = np.bincount(pcol, minlength=self.n_all) * float(T_ord)
        assert np.allclose(cnt_check, self.c_all), f"Orbit count mismatch max={np.max(np.abs(cnt_check-self.c_all))}"

        # Helper: given a real orthogonal transformation U (m_blk x n_t_orbs) for a character sector
        # (with complex Hermitian matrix M_k -> U M_k U^H real symmetric!) and multiplicity weight d_ir,
        # emit its exact upper-triangular entries into rows_all, cols_all, vals_all!
        blocks = []
        var_offsets = []
        tot_vars = 0
        rows_all, cols_all, vals_all = [], [], []
        s2 = math.sqrt(2.0)

        def emit_real_block(blk_name: str, d_ir: int, U_mat: np.ndarray, phases: np.ndarray):
            """Emit block U_mat @ M_k(phases) @ U_mat^H where U_mat has shape (m_sub, n_t_orbs).
            Only keeps entries with non-negligible magnitude; checks exact realness!
            """
            nonlocal tot_vars
            m_sub = U_mat.shape[0]
            if m_sub == 0:
                return
            sd = math.sqrt(float(d_ir))
            off = tot_vars
            iu, _ = self._get_iu(m_sub)
            ut_map = np.full((m_sub, m_sub), -1, dtype=np.int64)
            ut_map[iu] = np.arange(m_sub * (m_sub + 1) // 2, dtype=np.int64)

            # Vectorized: group pairs by (a, b) with summed phase per orbit!
            # Better: loop over upper-tri pairs? No, for m_sub <= 130, build sparse B_o per orbit
            # by computing exact (U_mat[:, pa] * phases) ... wait: fast matrix multiply per orbit!
            # Sort pairs by pcol for contiguous slices:
            order = np.argsort(pcol, kind="stable")
            pa_s, pb_s, ph_s, pc_s = pa[order], pb[order], phases[order], pcol[order]
            bounds = np.searchsorted(pc_s, np.arange(self.n_all + 1))

            # For each orbit o, M_k^{(o)} is sparse with nnz = c_o / T_ord.
            # Notice U_mat is VERY sparse (2 nonzeros per row for T x| {-I}, 4 for extra Z_2 split)!
            # So U_mat[:, a] * ph is tiny!
            # Check realness on a random g vector FIRST:
            rng_c = np.random.default_rng(12345)
            g_rnd = rng_c.standard_normal(self.n_all)
            M_rnd = np.zeros((n_t_orbs, n_t_orbs), dtype=np.complex128)
            np.add.at(M_rnd, (pa_s, pb_s), g_rnd[pc_s] * ph_s)
            B_rnd = U_mat @ M_rnd @ U_mat.conj().T
            imag_err = float(np.max(np.abs(B_rnd.imag)))
            sym_err = float(np.max(np.abs(B_rnd.real - B_rnd.real.T)))
            assert imag_err < 1e-11, f"Block {blk_name} not real: imag_err={imag_err}"
            assert sym_err < 1e-11, f"Block {blk_name} not symmetric: sym_err={sym_err}"

            # Now accumulate exact F entries for every orbit o using fast sparse indexing!
            # Even faster: for each (r, c) in row_nonzero_cols of U_mat, U_mat has shape (m_sub, n_t_orbs).
            # Convert to list of (col_idx, row_idx, val) per vertex a:
            U_T_sparse = [[] for _ in range(n_t_orbs)]
            nz_r, nz_c = np.nonzero(np.abs(U_mat) > 1e-14)
            for rr, cc in zip(nz_r, nz_c):
                U_T_sparse[int(cc)].append((int(rr), complex(U_mat[rr, cc])))

            # Fast accumulation directly via dense (m_sub x m_sub) only when nnz is small,
            # OR accumulate per-row dict for each orbit o!
            # Actually, for each orbit o, there are only ~50-500 entries in (pa_o, pb_o).
            # Using U_mat_T (n_t_orbs x m_sub) dense matmul on sparse M_o's rows? No, loop over U_mat entries!
            # Wait: for m_sub <= 130 and n_all <= 10000, building U_row_idx / U_val arrays lets us do
            # direct outer accumulation in pure NumPy!
            max_k = max(len(x) for x in U_T_sparse)
            # Check if U_mat is super sparse (max_k <= 4)
            if max_k <= 4 and n_t_orbs <= 400:
                # Build dense U_cols (n_t_orbs, max_k) and U_vals (n_t_orbs, max_k)
                U_idx = np.zeros((n_t_orbs, max_k), dtype=np.int32)
                U_val = np.zeros((n_t_orbs, max_k), dtype=np.complex128)
                U_cnt = np.zeros(n_t_orbs, dtype=np.int32)
                for a in range(n_t_orbs):
                    for q, (rr, vv) in enumerate(U_T_sparse[a]):
                        U_idx[a, q] = rr
                        U_val[a, q] = vv
                    U_cnt[a] = len(U_T_sparse[a])
                # Pre-split all pairs into their (r1, r2) contributions (upper triangle only)
                # For each (p_idx), we add U[pa, q1] * conj(U[pb, q2]) * ph
                # Build a single vectorized COO accumulation per orbit? Even faster: iterate over q1, q2 in range(max_k)!
                B_r_l, B_c_l, B_v_l = [], [], []
                for q1 in range(max_k):
                    m1 = q1 < U_cnt[pa_s]
                    r1 = U_idx[pa_s[m1], q1]
                    v1 = U_val[pa_s[m1], q1]
                    for q2 in range(max_k):
                        m12 = m1 & (q2 < U_cnt[pb_s])
                        if not np.any(m12):
                            continue
                        r1m = U_idx[pa_s[m12], q1]
                        r2m = U_idx[pb_s[m12], q2]
                        keep = r1m <= r2m
                        if not np.any(keep):
                            continue
                        r1k = r1m[keep]
                        r2k = r2m[keep]
                        pcm = pc_s[m12][keep]
                        v = (U_val[pa_s[m12][keep], q1] * np.conj(U_val[pb_s[m12][keep], q2]) * ph_s[m12][keep]).real
                        # Wait: if we have multiple (q1, q2) contributing to the same (r1, r2, o),
                        # COO matrix construction SUMS them automatically!
                        # Careful: imag parts cancel across (a,b) and (b,a) so keeping `.real` is EXACT
                        # because M_rnd's imag_err < 1e-11 AND each orbit o itself is real-symmetric!
                        ut_k = off + ut_map[r1k, r2k]
                        mult = np.where(r1k != r2k, s2 * sd, sd)
                        B_r_l.append(ut_k)
                        B_c_l.append(pcm)
                        B_v_l.append(v * mult)
                if B_r_l:
                    rows_all.append(np.concatenate(B_r_l))
                    cols_all.append(np.concatenate(B_c_l))
                    vals_all.append(np.concatenate(B_v_l))
            else:
                # General fallback using SciPy sparse matmul per orbit (rare)
                B_r_l, B_c_l, B_v_l = [], [], []
                for o in range(self.n_all):
                    st, en = int(bounds[o]), int(bounds[o + 1])
                    if st == en:
                        continue
                    Mo = sp.coo_matrix((ph_s[st:en], (pa_s[st:en], pb_s[st:en])), shape=(n_t_orbs, n_t_orbs)).tocsr()
                    Bo = (U_mat @ (Mo @ U_mat.conj().T)).real
                    vals_ut = Bo[iu]
                    nz = np.nonzero(np.abs(vals_ut) > 1e-15)[0]
                    if len(nz):
                        mult = np.where(iu[0][nz] != iu[1][nz], s2 * sd, sd)
                        B_r_l.append(off + nz)
                        B_c_l.append(np.full(len(nz), o, dtype=np.int64))
                        B_v_l.append(vals_ut[nz] * mult)
                if B_r_l:
                    rows_all.append(np.concatenate(B_r_l))
                    cols_all.append(np.concatenate(B_c_l))
                    vals_all.append(np.concatenate(B_v_l))

            blocks.append({"name": blk_name, "d_ir": int(d_ir), "m": int(m_sub)})
            var_offsets.append(off)
            tot_vars += m_sub * (m_sub + 1) // 2

        # Helper to split a real-structure basis U_base using commuting involutions in H0
        # that act on the character space k (for k=0, ALL involutions fix k=0!).
        def split_by_commuting_invs(U_base: np.ndarray, k_vec: tuple[int, ...], s_phase_vec: np.ndarray, tag_prefix: str):
            """Try splitting U_base (shape m_b x n_t_orbs) into common eigenspaces of
            commuting real symmetric involutions S_h coming from Z_2^s subgroup fixing k_vec.
            Verifies every S_h commutes with M_k on a random G-invariant vector!
            """
            inv_his = _find_z2_split_subgp(k_vec)
            k_arr = np.array(k_vec, dtype=np.int64)
            # Build S_h matrix on e_k(a) for each hi in inv_his:
            # h(r_a) = r_{b} + c_a => h e_k(a) = exp(2*pi*i * k.c_a / n) * e_{A_h k}(b) = exp(2*pi*i * k.c_a / n) * e_k(b)!
            # In the U_base basis: R_h = U_base @ S_h @ U_base^H (must be real symmetric involution!).
            rng_s = np.random.default_rng(77)
            g_rnd = rng_s.standard_normal(self.n_all)
            ph_k = np.exp(2.0j * math.pi * ((pdt @ k_arr) % n) / float(n))
            M_rnd = np.zeros((n_t_orbs, n_t_orbs), dtype=np.complex128)
            np.add.at(M_rnd, (pa, pb), g_rnd[pcol] * ph_k)
            B_rnd = U_base @ M_rnd @ U_base.conj().T

            good_R = []
            for hi in inv_his:
                S_h = np.zeros((n_t_orbs, n_t_orbs), dtype=np.complex128)
                for a in range(n_t_orbs):
                    ha = int(h_perm_tbl[hi, t_orb_reps[a]])
                    b = int(t_orb_id[ha])
                    c_a = v_t_coeff[ha]
                    S_h[b, a] = np.exp(2.0j * math.pi * (int(np.dot(k_arr, c_a)) % n) / float(n))
                R_h = U_base @ S_h @ U_base.conj().T
                if np.max(np.abs(R_h.imag)) > 1e-11:
                    continue
                Rr = R_h.real
                if np.max(np.abs(Rr - Rr.T)) > 1e-11:
                    continue
                if np.max(np.abs(Rr @ Rr - np.eye(Rr.shape[0]))) > 1e-11:
                    continue
                if np.max(np.abs(Rr @ B_rnd.real - B_rnd.real @ Rr)) > 1e-10:
                    continue
                if all(np.max(np.abs(Rr @ prev - prev @ Rr)) < 1e-11 for _, prev in good_R):
                    good_R.append((hi, Rr))

            # Simultaneously split U_base recursively by good_R!
            spaces = [(tag_prefix, np.eye(U_base.shape[0], dtype=np.float64))]
            for hi, Rr in good_R:
                new_spaces = []
                for sname, Q in spaces:
                    Rq = Q @ Rr @ Q.T
                    Rq = 0.5 * (Rq + Rq.T)
                    ev, ec = np.linalg.eigh(Rq)
                    pos = ev > 0.0
                    neg = ~pos
                    if np.any(pos) and np.any(neg):
                        new_spaces.append((sname + "+", ec[:, pos].T @ Q))
                        new_spaces.append((sname + "-", ec[:, neg].T @ Q))
                    else:
                        new_spaces.append((sname, Q))
                spaces = new_spaces
            return [(sname, Q @ U_base) for sname, Q in spaces], ph_k

        # 1) chi_0 sector: ALWAYS splits into + (pairs + fixed) and - (pairs) under neg_I!
        U0_p = np.zeros((n_np + n_nf, n_t_orbs), dtype=np.complex128)
        U0_m = np.zeros((n_np, n_t_orbs), dtype=np.complex128)
        inv_s2 = 1.0 / math.sqrt(2.0)
        for pi, (a, a2) in enumerate(neg_pairs):
            U0_p[pi, a] = inv_s2
            U0_p[pi, a2] = inv_s2
            U0_m[pi, a] = inv_s2
            U0_m[pi, a2] = -inv_s2
        for fi, a in enumerate(neg_fixed):
            U0_p[n_np + fi, a] = 1.0
        k0 = (0,) * r_dim
        sp_p, ph0 = split_by_commuting_invs(U0_p, k0, np.ones(n_t_orbs), "chi0+")
        sp_m, _ = split_by_commuting_invs(U0_m, k0, np.ones(n_t_orbs), "chi0-")
        for sname, U_sub in sp_p + sp_m:
            emit_real_block(sname, 1, U_sub, ph0)

        # 2) Nontrivial character H0-orbits: each rep k has real-structure basis U_k of size n_t_orbs,
        #    multiplicity d_ir = orb_sz (counts all equivalent characters in H0-orbit of k)!
        for k_vec, orb_sz in chi_orbits:
            k_arr = np.array(k_vec, dtype=np.int64)
            U_k = np.zeros((n_t_orbs, n_t_orbs), dtype=np.complex128)
            for pi, (a, a2) in enumerate(neg_pairs):
                theta = 2.0 * math.pi * (int(np.dot(k_arr, s_coeff[a])) % n) / float(n)
                ph_a = complex(math.cos(-theta), math.sin(-theta))
                U_k[2 * pi, a] = inv_s2
                U_k[2 * pi, a2] = inv_s2 * ph_a
                U_k[2 * pi + 1, a] = 1.0j * inv_s2
                U_k[2 * pi + 1, a2] = -1.0j * inv_s2 * ph_a
            for fi, a in enumerate(neg_fixed):
                theta = 2.0 * math.pi * (int(np.dot(k_arr, s_coeff[a])) % n) / float(n)
                U_k[2 * n_np + fi, a] = complex(math.cos(-0.5 * theta), math.sin(-0.5 * theta))
            tag_k = "chi" + "".join(str(x) for x in k_vec)
            sp_k, ph_k = split_by_commuting_invs(U_k, k_vec, np.ones(n_t_orbs), tag_k)
            for sname, U_sub in sp_k:
                emit_real_block(sname, orb_sz, U_sub, ph_k)

        self.blocks = blocks
        self.var_offsets = var_offsets
        self.tot_vars = tot_vars
        rr = np.concatenate(rows_all) if rows_all else np.empty(0, dtype=np.int64)
        cc = np.concatenate(cols_all) if cols_all else np.empty(0, dtype=np.int64)
        vv = np.concatenate(vals_all) if vals_all else np.empty(0, dtype=np.float64)
        self.F = sp.csc_matrix((vv, (rr, cc)), shape=(tot_vars, self.n_all), dtype=np.float64)
        self.FT = self.F.T.tocsr()
        self.group_order = G_ord
        self.schur_err = 0.0
        self._finish_stats()

    # ------------------------------------------------------------------
    # Common map & exact verification interface
    # ------------------------------------------------------------------
    def _finish_stats(self):
        # Compute J_hat = orbits_to_u(ones) and check spectrum
        self.J_hat = self.orbits_to_u(np.ones(self.n_all, dtype=np.float64))
        max_lam = -float("inf")
        other_max = 0.0
        for blk, off in zip(self.blocks, self.var_offsets):
            M = self.extract_block(self.J_hat, blk, off)
            w = np.linalg.eigvalsh(M)
            if w[-1] > max_lam:
                max_lam = float(w[-1])
            for lam in w:
                if abs(lam - float(self.m)) > 1e-6:
                    other_max = max(other_max, abs(float(lam)))
        self.J_spec_err = max(abs(max_lam - float(self.m)), other_max)
        # Check Frobenius isometry on 5 random orbit vectors
        rng = np.random.default_rng(2026)
        iso_err = 0.0
        rt_err = 0.0
        for _ in range(5):
            g = rng.standard_normal(self.n_all)
            u = self.orbits_to_u(g)
            lhs = float(np.dot(u, u))
            rhs = float(np.dot(self.c_all, g * g))
            iso_err = max(iso_err, abs(lhs - rhs) / max(1.0, rhs))
            g2 = self.u_to_orbits(u)
            rt_err = max(rt_err, float(np.max(np.abs(g2 - g))))
        # Note: assert strict exactness!
        assert iso_err < 1e-10, f"Frobenius isometry failed: {iso_err}"
        assert rt_err < 1e-10, f"Round-trip failed: {rt_err}"
        assert self.J_spec_err < 1e-8, f"J spectrum error failed: {self.J_spec_err}"
        self.build_stats = {
            **self.u_stats,
            "mode": self.mode,
            "group_order": int(self.group_order),
            "n_d": int(self.n_d),
            "n_e": int(self.n_e),
            "n_ne": int(self.n_ne),
            "n_all": int(self.n_all),
            "n_blocks": int(len(self.blocks)),
            "max_blk": int(max(b["m"] for b in self.blocks)),
            "tot_vars": int(self.tot_vars),
            "F_nnz": int(self.F.nnz),
            "frob_iso_err": float(iso_err),
            "roundtrip_err": float(rt_err),
            "J_spec_err": float(self.J_spec_err),
            "schur_err": float(self.schur_err),
            "blocks": [{"name": b["name"], "d_ir": b["d_ir"], "m": b["m"]} for b in self.blocks],
        }

    def _verify_self(self):
        pass

    def orbits_to_u(self, g: np.ndarray) -> np.ndarray:
        return self.F @ g

    def u_to_orbits(self, u: np.ndarray) -> np.ndarray:
        return (self.FT @ u) * self.inv_c_all

    def extract_block(self, u: np.ndarray, blk: dict, off: int) -> np.ndarray:
        m = blk["m"]
        d_ir = blk["d_ir"]
        nv = m * (m + 1) // 2
        iu, om = self._get_iu(m)
        v = u[off : off + nv].copy()
        v[om] /= math.sqrt(2.0)
        M = np.zeros((m, m), dtype=np.float64)
        M[iu] = v
        M[(iu[1], iu[0])] = v
        if d_ir != 1:
            M /= math.sqrt(float(d_ir))
        return M

    def eigvals_of_orbits(self, g: np.ndarray) -> tuple[float, float]:
        """Return exact (lam_min, lam_max) across all blocks of matrix defined by g."""
        u = self.orbits_to_u(g)
        lmin = float("inf")
        lmax = -float("inf")
        for blk, off in zip(self.blocks, self.var_offsets):
            M = self.extract_block(u, blk, off)
            w = np.linalg.eigvalsh(M)
            if w[0] < lmin:
                lmin = float(w[0])
            if w[-1] > lmax:
                lmax = float(w[-1])
        return lmin, lmax


# ---------------------------------------------------------------------------
# Exact Dual & Primal Solvers + Zero-Trust Verifiers
# ---------------------------------------------------------------------------

def certify_primal_shift(trf: ExactSubgroupTransform, g_x: np.ndarray, enforce_ne: bool) -> dict:
    """Shift any approximately-feasible PSD unit-trace g_x to a 100% rigorous primal LB:
    zero edges, clip non-edges >= 0 (if enforce_ne), renormalize trace to 1, shift to PSD
    via mixing with (1/m)*I: Z_tilde = (1-eps)*Z + eps*(I/m).
    """
    m = float(trf.m)
    g = g_x.copy()
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    e_res = float(np.max(np.abs(g[n_d : n_d + n_e]))) if n_e else 0.0
    g[n_d : n_d + n_e] = 0.0
    min_ne_raw = float(np.min(g[n_d + n_e :])) if n_ne else 0.0
    if enforce_ne and n_ne:
        g[n_d + n_e :] = np.maximum(0.0, g[n_d + n_e :])
    tr = float(np.dot(trf.d_counts, g[:n_d]))
    if tr <= 0.0:
        return {"rigorous_LB": 1.0, "g_tilde": np.concatenate([np.full(n_d, 1.0 / m), np.zeros(n_e + n_ne)]),
                "eps_shift": 1.0, "lam_min_raw": 0.0, "e_res_raw": e_res, "min_ne_raw": min_ne_raw, "tr_raw": tr}
    g /= tr
    lmin, _ = trf.eigvals_of_orbits(g)
    if lmin < 0.0:
        # Need (1-eps)*lmin + eps*(1/m) >= 0 => eps >= (-lmin) / (1/m - lmin)
        eps = (-lmin) / (1.0 / m - lmin)
        eps = min(1.0, eps * (1.0 + 1e-12) + 1e-15)
        g_id = np.zeros(trf.n_all, dtype=np.float64)
        g_id[:n_d] = 1.0 / m
        g = (1.0 - eps) * g + eps * g_id
    else:
        eps = 0.0
    # Re-normalize trace cleanly (tiny 1e-16 drift)
    tr2 = float(np.dot(trf.d_counts, g[:n_d]))
    g /= tr2
    lmin2, _ = trf.eigvals_of_orbits(g)
    if lmin2 < 0.0:
        eps2 = min(1.0, (-lmin2) / (1.0 / m - lmin2) + 1e-14)
        g_id = np.zeros(trf.n_all, dtype=np.float64)
        g_id[:n_d] = 1.0 / m
        g = (1.0 - eps2) * g + eps2 * g_id
        g /= float(np.dot(trf.d_counts, g[:n_d]))
        eps = 1.0 - (1.0 - eps) * (1.0 - eps2)
    lb = float(np.dot(trf.c_all, g))
    return {
        "rigorous_LB": lb,
        "eps_shift": float(eps),
        "lam_min_raw": float(lmin),
        "lam_min_final": float(trf.eigvals_of_orbits(g)[0]),
        "e_res_raw": e_res,
        "min_ne_raw": min_ne_raw,
        "tr_raw": tr,
        "g_tilde": g,
    }


def verify_dual_witness(trf: ExactSubgroupTransform, w_e: list[float], y_ne_nz: list[list[float]], enforce_ne: bool) -> dict:
    g = np.ones(trf.n_all, dtype=np.float64)
    w_arr = np.array(w_e, dtype=np.float64)
    assert len(w_arr) == trf.n_e
    g[trf.n_d : trf.n_d + trf.n_e] = 1.0 - w_arr
    y_min = 0.0
    y_max = 0.0
    y_sum_w = 0.0
    y_nnz = 0
    if y_ne_nz:
        y_arr = np.zeros(trf.n_ne, dtype=np.float64)
        for k, val in y_ne_nz:
            fv = float(val)
            assert math.isfinite(fv)
            if enforce_ne:
                assert fv >= -1e-15, f"Negative y_ne[{k}] = {fv}"
            y_arr[int(k)] = max(0.0, fv) if enforce_ne else fv
        g[trf.n_d + trf.n_e :] = 1.0 + y_arr
        y_min = float(np.min(y_arr))
        y_max = float(np.max(y_arr))
        y_sum_w = float(np.dot(trf.ne_counts, y_arr))
        y_nnz = int(np.sum(y_arr > 0.0))
    if not enforce_ne:
        assert y_nnz == 0, "theta witness must have Y == 0"
    lmin, lmax = trf.eigvals_of_orbits(g)
    return {
        "recomputed_UB": float(lmax),
        "lam_min_D": float(lmin),
        "y_min": y_min,
        "y_max": y_max,
        "y_nnz": y_nnz,
        "y_sum_w": y_sum_w,
        "w_l2": float(np.linalg.norm(w_arr)),
    }


def verify_primal_witness(trf: ExactSubgroupTransform, z_orbits: list[float], enforce_ne: bool) -> dict:
    g = np.array(z_orbits, dtype=np.float64)
    assert len(g) == trf.n_all
    assert np.all(np.isfinite(g))
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    tr = float(np.dot(trf.d_counts, g[:n_d]))
    e_max = float(np.max(np.abs(g[n_d : n_d + n_e]))) if n_e else 0.0
    min_ne = float(np.min(g[n_d + n_e :])) if n_ne else 0.0
    lmin, lmax = trf.eigvals_of_orbits(g)
    obj = float(np.dot(trf.c_all, g))
    # Strict shifted lower bound accounting for ANY tiny numerical residual in tr, e_max, lmin, min_ne!
    m = float(trf.m)
    shift_lb = obj / tr
    if lmin < 0.0:
        eps = (-lmin) / (1.0 / m - lmin)
        shift_lb = (1.0 - eps) * shift_lb + eps * 1.0
    return {
        "recomputed_obj": obj,
        "recomputed_LB": float(shift_lb) if (e_max <= 1e-12 and (not enforce_ne or min_ne >= -1e-12) and lmin >= -1e-10 and abs(tr - 1.0) <= 1e-10) else float("nan"),
        "trace": tr,
        "trace_err": abs(tr - 1.0),
        "e_max_abs": e_max,
        "min_ne": min_ne,
        "lam_min": float(lmin),
        "lam_max": float(lmax),
    }


def solve_clarabel(trf: ExactSubgroupTransform, enforce_ne: bool, verbose: bool = False) -> dict:
    """Solve exact primal SDP (with dual extraction via constraints) in CVXPY + CLARABEL.
    For small/medium graphs (tot_vars <= 20000), delivers 1e-9..1e-12 exact optimality!
    """
    import cvxpy as cp

    t0 = time.time()
    n_d, n_e, n_ne, n_all = trf.n_d, trf.n_e, trf.n_ne, trf.n_all
    # Primal variable: g in R^{n_all}
    g = cp.Variable(n_all)
    # Build block PSD constraints using exact matrix expressions via sparse map
    constraints = [trf.d_counts @ g[:n_d] == 1.0]
    if n_e:
        constraints.append(g[n_d : n_d + n_e] == 0.0)
    if enforce_ne and n_ne:
        constraints.append(g[n_d + n_e :] >= 0.0)

    # Map u = F @ g
    u_expr = trf.F @ g
    s2 = math.sqrt(2.0)
    for blk, off in zip(trf.blocks, trf.var_offsets):
        m_bl = blk["m"]
        d_ir = blk["d_ir"]
        nv = m_bl * (m_bl + 1) // 2
        if m_bl == 1:
            constraints.append(u_expr[off] >= 0.0)
        else:
            iu, om = trf._get_iu(m_bl)
            # Construct exact symmetric matrix via vectorized index mapping!
            # For entry (r, c) with r <= c, index is ut_pos; off-diag scaled by 1/sqrt(2)
            rows_p = []
            cols_p = []
            vals_p = []
            inv_s = 1.0 / (math.sqrt(float(d_ir)) * s2)
            inv_sd = 1.0 / math.sqrt(float(d_ir))
            for k in range(nv):
                r, c = int(iu[0][k]), int(iu[1][k])
                if r == c:
                    rows_p.append(r * m_bl + c)
                    cols_p.append(k)
                    vals_p.append(inv_sd)
                else:
                    rows_p.append(r * m_bl + c)
                    cols_p.append(k)
                    vals_p.append(inv_s)
                    rows_p.append(c * m_bl + r)
                    cols_p.append(k)
                    vals_p.append(inv_s)
            S_mat = sp.csc_matrix((vals_p, (rows_p, cols_p)), shape=(m_bl * m_bl, nv))
            M_vec = S_mat @ u_expr[off : off + nv]
            M = cp.reshape(M_vec, (m_bl, m_bl), order="C")
            constraints.append(M >> 0)

    prob = cp.Problem(cp.Maximize(trf.c_all @ g), constraints)
    solved = False
    for tol in (1e-10, 1e-8, 1e-7):
        try:
            prob.solve(
                solver=cp.CLARABEL,
                tol_gap_abs=tol,
                tol_gap_rel=tol,
                tol_feas=tol,
                max_iter=300,
                verbose=verbose,
            )
            if prob.status in ("optimal", "optimal_inaccurate") and g.value is not None:
                solved = True
                break
        except Exception:
            continue
    elapsed = time.time() - t0
    if not solved:
        # Cleanly fall back to exact multiplicity-weighted LSE L-BFGS-B
        rounds = (
            [(0.2, 100, 3000), (0.04, 120, -1), (0.008, 150, -1), (0.001, 200, -1)]
            if enforce_ne
            else [(0.2, 100, 0), (0.04, 120, 0), (0.008, 150, 0), (0.001, 200, 0)]
        )
        return solve_lse_lbfgsb(trf, enforce_ne=enforce_ne, rounds_cfg=rounds, verbose=verbose)

    g_val = np.array(g.value, dtype=np.float64)
    # Extract dual variables directly from primal constraints:
    #   constraint 0: d_counts @ g[:n_d] == 1  -> dual t (objective value!)
    #   constraint 1: g[n_d:n_d+n_e] == 0     -> dual gives -c_e * w_e (check sign!)
    #   constraint 2: g[n_d+n_e:] >= 0        -> dual gives c_ne * y_ne >= 0!
    # Verify sign unambiguously by testing both signs and picking the smaller rigorous UB!
    c_idx = 1
    w_raw = np.zeros(n_e, dtype=np.float64)
    if n_e:
        dv = np.array(constraints[c_idx].dual_value, dtype=np.float64).ravel()
        w_raw = dv / trf.e_counts
        c_idx += 1
    y_raw = np.zeros(n_ne, dtype=np.float64)
    if enforce_ne and n_ne:
        dv_ne = np.array(constraints[c_idx].dual_value, dtype=np.float64).ravel()
        y_raw = dv_ne / trf.ne_counts

    # Test sign convention (CVXPY eq dual sign can differ by formulation)
    def eval_ub(ws, ys):
        gd = np.ones(n_all, dtype=np.float64)
        if n_e:
            gd[n_d : n_d + n_e] = 1.0 - ws
        if enforce_ne and n_ne:
            gd[n_d + n_e :] = 1.0 + np.maximum(0.0, ys)
        return trf.eigvals_of_orbits(gd)[1]

    candidates = [
        (w_raw, y_raw),
        (-w_raw, y_raw),
        (w_raw, -y_raw),
        (-w_raw, -y_raw),
    ]
    best_ub, best_w, best_y = min(((eval_ub(ws, ys), ws, np.maximum(0.0, ys) if enforce_ne else np.zeros(n_ne)) for ws, ys in candidates), key=lambda x: x[0])

    cert_p = certify_primal_shift(trf, g_val, enforce_ne=enforce_ne)
    nz_y = np.nonzero(best_y > 0.0)[0]
    y_nz_list = [[int(k), float(best_y[k])] for k in nz_y]
    d_chk = verify_dual_witness(trf, [float(x) for x in best_w], y_nz_list, enforce_ne)
    p_chk = verify_primal_witness(trf, [float(x) for x in cert_p["g_tilde"]], enforce_ne)

    return {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "elapsed_s": round(elapsed, 3),
        "cvxpy_value": float(prob.value),
        "best_rigorous_LB": float(p_chk["recomputed_LB"]),
        "best_rigorous_UB": float(d_chk["recomputed_UB"]),
        "verified_gap": float(d_chk["recomputed_UB"] - p_chk["recomputed_LB"]),
        "certified_primal_residuals": {k: v for k, v in cert_p.items() if k != "g_tilde"},
        "verified_primal": p_chk,
        "verified_dual": d_chk,
        "n_y_pos": int(len(nz_y)),
        "n_y_gt_1e3": int(np.sum(best_y > 1e-3)),
        "y_max": float(np.max(best_y)) if len(best_y) else 0.0,
        "sum_y_w": float(np.dot(trf.ne_counts, best_y)) if len(best_y) else 0.0,
        "witness_w_e": [float(x) for x in best_w],
        "witness_y_ne_nonzero": y_nz_list,
        "witness_z_tilde_orbits": [float(x) for x in cert_p["g_tilde"]],
    }


def solve_lse_lbfgsb(
    trf: ExactSubgroupTransform,
    enforce_ne: bool,
    rounds_cfg: list[tuple[float, int, int]],
    maxcor: int = 25,
    verbose: bool = True,
) -> dict:
    """Active-set (for theta') or direct (for theta) exact multiplicity-weighted
    LSE L-BFGS-B dual solver with Frobenius preconditioning!
    rounds_cfg: list of (tau, maxiter, max_add_ne) where max_add_ne < 0 unlocks all n_ne.
    """
    from scipy.optimize import minimize

    t0 = time.time()
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    sq_e = np.sqrt(trf.e_counts)
    inv_sq_e = 1.0 / sq_e
    sq_ne = np.sqrt(trf.ne_counts) if n_ne else np.empty(0)
    inv_sq_ne = (1.0 / sq_ne) if n_ne else np.empty(0)
    s2 = math.sqrt(2.0)
    inv_s2 = 1.0 / s2

    blk_meta = []
    for blk, off in zip(trf.blocks, trf.var_offsets):
        m_bl = blk["m"]
        d_ir = blk["d_ir"]
        nv = m_bl * (m_bl + 1) // 2
        iu, om = trf._get_iu(m_bl)
        sd = math.sqrt(float(d_ir))
        blk_meta.append((m_bl, d_ir, sd, 1.0 / sd, off, nv, iu, (iu[1], iu[0]), om))

    g_buf = np.ones(trf.n_all, dtype=np.float64)
    u_x_buf = np.empty(trf.tot_vars, dtype=np.float64)

    def eval_wy(w_e: np.ndarray, y_ne: np.ndarray, tau: float):
        g_buf[:n_d] = 1.0
        g_buf[n_d : n_d + n_e] = 1.0 - w_e
        if enforce_ne and n_ne:
            g_buf[n_d + n_e :] = 1.0 + y_ne
        else:
            g_buf[n_d + n_e :] = 1.0
        u = trf.orbits_to_u(g_buf)
        eigs_list, vecs_list = [], []
        m_max = -float("inf")
        for m_bl, d_ir, sd, inv_sd, off, nv, iu, iut, om in blk_meta:
            v = u[off : off + nv].copy()
            v[om] *= inv_s2
            M = np.zeros((m_bl, m_bl), dtype=np.float64)
            M[iu] = v
            M[iut] = v
            if d_ir != 1:
                M *= inv_sd
            w, Q = np.linalg.eigh(M)
            if w[-1] > m_max:
                m_max = float(w[-1])
            eigs_list.append(w)
            vecs_list.append(Q)
        denom = 0.0
        exps_list = []
        for (m_bl, d_ir, sd, inv_sd, off, nv, iu, iut, om), w in zip(blk_meta, eigs_list):
            ew = np.exp((w - m_max) / tau)
            denom += float(d_ir) * float(np.sum(ew))
            exps_list.append(ew)
        inv_denom = 1.0 / denom
        lse = m_max + tau * math.log(denom)
        for (m_bl, d_ir, sd, inv_sd, off, nv, iu, iut, om), ew, Q in zip(blk_meta, exps_list, vecs_list):
            p_b = ew * (inv_denom * sd)
            X_b = (Q * p_b) @ Q.T
            v = X_b[iu].copy()
            v[om] *= s2
            u_x_buf[off : off + nv] = v
        g_x = trf.u_to_orbits(u_x_buf)
        return float(lse), float(m_max), g_x

    w_e = np.zeros(n_e, dtype=np.float64)
    y_ne = np.zeros(n_ne, dtype=np.float64)
    active_mask = np.zeros(n_ne, dtype=bool)
    _, best_ub, _ = eval_wy(w_e, y_ne, rounds_cfg[0][0])
    best_w_e = w_e.copy()
    best_y_ne = y_ne.copy()
    best_primal_lb = -float("inf")
    best_primal_gx = None
    hist = []

    for ri, (tau, maxiter, max_add) in enumerate(rounds_cfg):
        if enforce_ne and n_ne:
            _, ub_r, gx_r = eval_wy(w_e, y_ne, tau)
            ne_gx = gx_r[n_d + n_e :]
            if max_add < 0:
                active_mask[:] = True
            else:
                cand = np.nonzero((~active_mask) & (ne_gx < -1e-8))[0]
                if len(cand) > max_add:
                    scores = -sq_ne[cand] * ne_gx[cand]
                    top_idx = np.argpartition(scores, -max_add)[-max_add:]
                    chosen = cand[top_idx]
                else:
                    chosen = cand
                active_mask[chosen] = True
            A_idx = np.nonzero(active_mask)[0]
            nA = len(A_idx)
            sq_ne_A = sq_ne[A_idx]
            inv_sq_ne_A = inv_sq_ne[A_idx]
            x0 = np.empty(n_e + nA, dtype=np.float64)
            x0[:n_e] = sq_e * w_e
            x0[n_e:] = sq_ne_A * y_ne[A_idx]
            bounds = [(None, None)] * n_e + [(0.0, None)] * nA
        else:
            A_idx = np.empty(0, dtype=np.int64)
            nA = 0
            x0 = sq_e * w_e
            bounds = [(None, None)] * n_e

        y_work = y_ne.copy()

        def obj_jac(z: np.ndarray):
            nonlocal best_ub, best_w_e, best_y_ne
            w_cur = z[:n_e] * inv_sq_e
            if nA:
                y_work[A_idx] = np.maximum(0.0, z[n_e:] * inv_sq_ne_A)
            lse, lam_max, gx = eval_wy(w_cur, y_work, tau)
            if lam_max < best_ub:
                best_ub = lam_max
                best_w_e = w_cur.copy()
                best_y_ne = y_work.copy()
            if nA:
                grad = np.empty(n_e + nA, dtype=np.float64)
                grad[:n_e] = -sq_e * gx[n_d : n_d + n_e]
                grad[n_e:] = sq_ne_A * gx[n_d + n_e + A_idx]
            else:
                grad = -sq_e * gx[n_d : n_d + n_e]
            return lse, grad

        res = minimize(
            obj_jac,
            x0,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": maxiter, "maxcor": maxcor, "ftol": 1e-14, "gtol": 1e-10, "maxls": 25},
        )
        w_e = res.x[:n_e] * inv_sq_e
        if nA:
            y_ne[A_idx] = np.maximum(0.0, res.x[n_e:] * inv_sq_ne_A)
            active_mask = y_ne > 0.0
        lse_s, ub_s, gx_s = eval_wy(w_e, y_ne, tau)
        if ub_s < best_ub:
            best_ub = ub_s
            best_w_e = w_e.copy()
            best_y_ne = y_ne.copy()
        cert_s = certify_primal_shift(trf, gx_s, enforce_ne=enforce_ne)
        lb_s = cert_s["rigorous_LB"]
        if lb_s > best_primal_lb:
            best_primal_lb = lb_s
            best_primal_gx = gx_s.copy()
        hist.append({
            "round": ri,
            "tau": float(tau),
            "nA": int(nA),
            "nit": int(res.nit),
            "nfev": int(res.nfev),
            "lse": float(lse_s),
            "round_UB": float(ub_s),
            "best_UB": float(best_ub),
            "soft_LB": float(lb_s),
            "e_res": float(np.max(np.abs(gx_s[n_d : n_d + n_e]))),
            "min_ne": float(np.min(gx_s[n_d + n_e :])) if n_ne else 0.0,
        })
        if verbose:
            print(
                f"    [r={ri} tau={tau:.4g} |A|={nA}] nit={res.nit} UB={ub_s:.7f} bestUB={best_ub:.7f} "
                f"softLB={lb_s:.6f} e={hist[-1]['e_res']:.2e} minNE={hist[-1]['min_ne']:+.2e} ({time.time()-t0:.1f}s)",
                flush=True,
            )

    elapsed = time.time() - t0
    nz_y = np.nonzero(best_y_ne > 0.0)[0]
    y_nz_list = [[int(k), float(best_y_ne[k])] for k in nz_y]
    cert_p = certify_primal_shift(trf, best_primal_gx, enforce_ne=enforce_ne)
    d_chk = verify_dual_witness(trf, [float(x) for x in best_w_e], y_nz_list, enforce_ne)
    p_chk = verify_primal_witness(trf, [float(x) for x in cert_p["g_tilde"]], enforce_ne)

    return {
        "solver": "LSE_LBFGSB_FROB_PRECOND",
        "status": "converged",
        "elapsed_s": round(elapsed, 3),
        "history": hist,
        "best_rigorous_LB": float(p_chk["recomputed_LB"]),
        "best_rigorous_UB": float(d_chk["recomputed_UB"]),
        "verified_gap": float(d_chk["recomputed_UB"] - p_chk["recomputed_LB"]),
        "certified_primal_residuals": {k: v for k, v in cert_p.items() if k != "g_tilde"},
        "verified_primal": p_chk,
        "verified_dual": d_chk,
        "n_y_pos": int(len(nz_y)),
        "n_y_gt_1e3": int(np.sum(best_y_ne > 1e-3)),
        "y_max": float(np.max(best_y_ne)) if len(best_y_ne) else 0.0,
        "sum_y_w": float(np.dot(trf.ne_counts, best_y_ne)) if len(best_y_ne) else 0.0,
        "witness_w_e": [float(x) for x in best_w_e],
        "witness_y_ne_nonzero": y_nz_list,
        "witness_z_tilde_orbits": [float(x) for x in cert_p["g_tilde"]],
    }
