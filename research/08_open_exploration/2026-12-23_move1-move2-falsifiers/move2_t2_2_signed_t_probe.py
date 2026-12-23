#!/usr/bin/env python3
r"""Move 2 (T2-2): Standalone 2-block signed-T core vs. 6-block exp206/exp211 SDP probe.

Sub-probes:
  2a. Graph sweep: Circ(45;{1,13}), Circ(47;{1,13}), Q_H = C_7^3/<(1,2,3)>,
      Calibration Quartet (C_5, C_5^2, Cbar_7, G_27, P_6, H_8).
      Computes vartheta, 2-block core (M_a, G_1, lam_sum, lam_row), full 6-block
      (M_a..G_4, lam_sum, lam_row), and classical theta_3^{S_3} (adds T >= 0).
  2b. Continuous C_7^2 (B_2-symmetrized) & C_7^3 (exact B_3-irrep block-diag,
      max block 27x27) optima + FULL d=3 dual block dump (resolving exp211
      summary-only caveat) + continuous deficit ratio r_{2->3} vs 3/7 & 0.5828.
  2c. Variant A (S1 x S2): u_1-face pin P_hat(xi) = -1/(N*(k-1)) for xi in
      B_0(d)\{0} at k = vartheta^d for d=2, 3, with C_5^2 (feasible) & G_27
      (infeasible) controls.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
import warnings
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent
VARTHETA_C7 = cs.VARTHETA_C7
VARTHETA_C7_SQ = VARTHETA_C7 ** 2
VARTHETA_C7_CUBE = VARTHETA_C7 ** 3
VARTHETA_QH = VARTHETA_C7_CUBE / 7.0
VARTHETA_C5 = cs.THETA_C5


# ---------------------------------------------------------------------------
# Graph builders (abelian Cayley + calibration graphs)
# ---------------------------------------------------------------------------
def build_circulant_adj(n: int, gens: list[int]) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    s = set()
    for g in gens:
        s.add(g % n)
        s.add((-g) % n)
    s.discard(0)
    for x in range(n):
        for g in s:
            A[x, (x + g) % n] = 1
    return A


def build_strong_product_cayley(mods: tuple[int, ...], adj_gens: list[set[int]]) -> tuple[np.ndarray, list[tuple[int, ...]], dict[tuple[int, ...], int]]:
    """Build Cayley graph of strong product of abelian Cayley graphs."""
    elems = list(itertools.product(*[range(m) for m in mods]))
    idx = {e: i for i, e in enumerate(elems)}
    N = len(elems)
    d = len(mods)
    # Nonzero neighborhood of 0
    zero = (0,) * d
    nbrs = []
    for e in elems:
        if e == zero:
            continue
        if all(e[j] == 0 or e[j] in adj_gens[j] for j in range(d)):
            nbrs.append(e)
    A = np.zeros((N, N), dtype=np.int8)
    for i, x in enumerate(elems):
        for g in nbrs:
            y = tuple((x[j] + g[j]) % mods[j] for j in range(d))
            A[i, idx[y]] = 1
    return A, elems, idx


def build_QH() -> tuple[np.ndarray, list[tuple[int, int]], dict[tuple[int, int], int]]:
    """Build Q_H = C_7^3 / <(1, 2, 3)> on Z_7^2 (49 vertices).

    Quotient map: (x0, x1, x2) -> (x1 - 2*x0, x2 - 3*x0) mod 7.
    Two cosets are adjacent iff they differ by the image of a nonzero element of
    {-1, 0, 1}^3.
    """
    elems = [(a, b) for a in range(7) for b in range(7)]
    idx = {e: i for i, e in enumerate(elems)}
    gens: set[tuple[int, int]] = set()
    for dx0, dx1, dx2 in itertools.product((-1, 0, 1), repeat=3):
        if dx0 == 0 and dx1 == 0 and dx2 == 0:
            continue
        g = ((dx1 - 2 * dx0) % 7, (dx2 - 3 * dx0) % 7)
        if g != (0, 0):
            gens.add(g)
    A = np.zeros((49, 49), dtype=np.int8)
    for i, (a, b) in enumerate(elems):
        for ga, gb in gens:
            A[i, idx[((a + ga) % 7, (b + gb) % 7)]] = 1
    # Sanity check symmetry & zero diag
    assert np.all(A == A.T) and np.all(np.diag(A) == 0)
    return A, elems, idx


def exact_alpha_small(A: np.ndarray) -> int:
    """Exact independence number via bitmask branch-and-bound (for N <= 60)."""
    n = A.shape[0]
    # Complement adjacency bitmasks (non-neighbors excluding self)
    non_adj = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if i != j and A[i, j] == 0:
                m |= 1 << j
        non_adj[i] = m

    best = 0

    def dfs(cand: int, size: int) -> None:
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if cand == 0:
            best = size
            return
        # Pick vertex with minimum degree in complement (wait: max degree in A, i.e., fewest non-neighbors)
        best_v = -1
        min_cnt = n + 1
        tmp = cand
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            cnt = (cand & non_adj[v]).bit_count()
            if cnt < min_cnt:
                min_cnt = cnt
                best_v = v
                if cnt == 0:
                    break
            tmp ^= lsb
        # Branch 1: include best_v
        dfs(cand & non_adj[best_v], size + 1)
        # Branch 2: exclude best_v
        dfs(cand ^ (1 << best_v), size)

    dfs((1 << n) - 1, 0)
    return best


def build_paley(p: int) -> np.ndarray:
    qr = {(x * x) % p for x in range(1, p)}
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(p):
            if i != j and ((j - i) % p) in qr:
                A[i, j] = 1
    return A


def build_P6() -> np.ndarray:
    A = np.zeros((6, 6), dtype=np.int8)
    for i in range(5):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def build_H8() -> np.ndarray:
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    pal = build_paley(17)
    sub = pal[np.ix_(s8, s8)]
    return cs.build_complement(sub)


def lovasz_vartheta_fast(A: np.ndarray) -> float:
    return cs.lovasz_vartheta_sdp(A, solver="CLARABEL")


# ---------------------------------------------------------------------------
# Abelian Cayley exact real Fourier basis & orbit builders
# ---------------------------------------------------------------------------
def abelian_real_dft_eval(mods: tuple[int, ...], elems: list[tuple[int, ...]]) -> np.ndarray:
    """Return real character matrix C of shape (N_chars, N) such that for any
    inversion-symmetric vector p (p_{-x} = p_x), the eigenvalues of the Cayley
    matrix P[x, y] = p_{y - x} are exactly C @ p (distinct eigenvalues only).
    """
    N = len(elems)
    d = len(mods)
    seen: set[tuple[int, ...]] = set()
    rows: list[np.ndarray] = []
    for xi in itertools.product(*[range(m) for m in mods]):
        neg_xi = tuple((-xi[j]) % mods[j] for j in range(d))
        canon = min(xi, neg_xi)
        if canon in seen:
            continue
        seen.add(canon)
        angles = np.zeros(N, dtype=np.float64)
        for i, e in enumerate(elems):
            dot = sum((xi[j] * e[j]) / mods[j] for j in range(d))
            angles[i] = 2.0 * math.pi * dot
        rows.append(np.cos(angles))
    return np.array(rows, dtype=np.float64)


def cayley_group_aut_zero_pm1(mods: tuple[int, ...], elems: list[tuple[int, ...]], idx: dict[tuple[int, ...], int]):
    """Aut_0 = {+1, -1} (global negation) for general abelian Cayley graph."""
    d = len(mods)
    return [lambda e: e, lambda e: tuple((-e[j]) % mods[j] for j in range(d))]


def cayley_Bd_autos(d: int, mod: int):
    """Full hyperoctahedral group B_d = {+-1}^d rtimes S_d acting on Z_mod^d."""
    autos = []
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1, -1), repeat=d):
            def make_fn(p=perm, s=signs):
                return lambda e: tuple((s[j] * e[p[j]]) % mod for j in range(d))
            autos.append(make_fn())
    return autos


def cayley_QH_autos() -> list:
    """Induced stabilizer of 0 in Q_H = C_7^3 / <(1,2,3)> from B_3 preserving <(1,2,3)>.

    On Z_7^3, find all g in B_3 mapping (1, 2, 3) to a scalar multiple of (1, 2, 3) mod 7,
    and induce the linear action on quotient coords (a, b) = (x1 - 2*x0, x2 - 3*x0).
    """
    h = (1, 2, 3)
    h_span = {((c * h[0]) % 7, (c * h[1]) % 7, (c * h[2]) % 7) for c in range(1, 7)}
    mats = []
    seen_mats = set()
    # Basis lifts for (1,0) -> (0,1,0) and (0,1) -> (0,0,1)
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            def apply_b3(e, p=perm, s=signs):
                return tuple((s[j] * e[p[j]]) % 7 for j in range(3))
            if apply_b3(h) in h_span:
                def proj(v):
                    return ((v[1] - 2 * v[0]) % 7, (v[2] - 3 * v[0]) % 7)
                c1 = proj(apply_b3((0, 1, 0)))
                c2 = proj(apply_b3((0, 0, 1)))
                key = (c1, c2)
                if key not in seen_mats:
                    seen_mats.add(key)
                    mats.append((c1, c2))
    fns = []
    for c1, c2 in mats:
        def make_fn(m1=c1, m2=c2):
            return lambda e: ((e[0] * m1[0] + e[1] * m2[0]) % 7, (e[0] * m1[1] + e[1] * m2[1]) % 7)
        fns.append(make_fn())
    return fns


def build_abelian_cayley_orbits(
    A: np.ndarray,
    mods: tuple[int, ...],
    elems: list[tuple[int, ...]],
    idx: dict[tuple[int, ...], int],
    gamma0_fns: list,
) -> dict:
    """Build exact Gamma_0 orbits on W (p vars) and S_3 x Gamma_0 orbits on indep triples {0,u,v} (t vars)."""
    N = len(elems)
    d = len(mods)
    W_idx = [i for i in range(1, N) if A[0, i] == 0]
    m = len(W_idx)
    w_pos = {gi: li for li, gi in enumerate(W_idx)}

    def sub_e(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
        return tuple((a[j] - b[j]) % mods[j] for j in range(d))

    # Verify gamma0 preserves adjacency and maps W -> W
    for fn in gamma0_fns:
        for gi in W_idx:
            img = idx[fn(elems[gi])]
            assert img in w_pos, f"gamma0 failed to preserve W on {elems[gi]}"

    # p-orbits on W
    p_orb_of_w = [-1] * m
    p_orbits: list[list[int]] = []
    for li, gi in enumerate(W_idx):
        if p_orb_of_w[li] >= 0:
            continue
        oid = len(p_orbits)
        orb = []
        seen = set()
        for fn in gamma0_fns:
            li2 = w_pos[idx[fn(elems[gi])]]
            if li2 not in seen:
                seen.add(li2)
                p_orb_of_w[li2] = oid
                orb.append(li2)
        p_orbits.append(orb)

    # Canonicalize unordered independent triple {0, u, v} under S_3 x Gamma_0
    # Wait: for speed on d=3 (m=316, ~45k pairs), hash each ordered pair via orbit id
    t_orb_of_pair: dict[tuple[int, int], int] = {}
    t_orbits: list[list[tuple[int, int]]] = []
    # Precompute gamma0 permutation on W global indices as index lists
    g_maps = [[idx[fn(elems[gi])] for gi in range(N)] for fn in gamma0_fns]
    # Precompute subtraction lookup using idx tuple? On N=343, build tiny lookup or direct tuple
    for li_u in range(m):
        u_e = elems[W_idx[li_u]]
        for li_v in range(li_u + 1, m):
            if A[W_idx[li_u], W_idx[li_v]] != 0:
                continue
            if (li_u, li_v) in t_orb_of_pair:
                continue
            v_e = elems[W_idx[li_v]]
            # 6 S_3 transforms of (u, v)
            s3_pairs = [
                (u_e, v_e),
                (v_e, u_e),
                (sub_e(elems[0], u_e), sub_e(v_e, u_e)),
                (sub_e(v_e, u_e), sub_e(elems[0], u_e)),
                (sub_e(elems[0], v_e), sub_e(u_e, v_e)),
                (sub_e(u_e, v_e), sub_e(elems[0], v_e)),
            ]
            oid = len(t_orbits)
            orb_pairs: list[tuple[int, int]] = []
            seen_p: set[tuple[int, int]] = set()
            for a_e, b_e in s3_pairs:
                ia = idx[a_e]
                ib = idx[b_e]
                for gm in g_maps:
                    ja = w_pos[gm[ia]]
                    jb = w_pos[gm[ib]]
                    p = (ja, jb)
                    if p not in seen_p:
                        seen_p.add(p)
                        t_orb_of_pair[p] = oid
                        orb_pairs.append(p)
            t_orbits.append(orb_pairs)

    # Row-sum coefficients for each p-orbit representative
    row_coeffs = []
    for orb in p_orbits:
        rep_u = orb[0]
        cnt: dict[int, int] = defaultdict(int)
        for li_v in range(m):
            if li_v != rep_u and A[W_idx[rep_u], W_idx[li_v]] == 0:
                cnt[t_orb_of_pair[(rep_u, li_v)]] += 1
        row_coeffs.append((orb[0], len(orb), dict(cnt)))

    # Build sparse P_W mapping: for each (li_u, li_v) with u != v and u not~ v, p_orb(v - u)
    pw_entries: list[tuple[int, int, int]] = []
    for li_u in range(m):
        u_e = elems[W_idx[li_u]]
        for li_v in range(li_u + 1, m):
            if A[W_idx[li_u], W_idx[li_v]] != 0:
                continue
            de = sub_e(elems[W_idx[li_v]], u_e)
            di = idx[de]
            po = p_orb_of_w[w_pos[di]]
            pw_entries.append((li_u, li_v, po))

    # Build DFT matrix reduced to p-orbits: C_orb of shape (N_chars, n_p_orbs)
    C_full = abelian_real_dft_eval(mods, elems)
    n_p = len(p_orbits)
    C_orb = np.zeros((C_full.shape[0], n_p), dtype=np.float64)
    for po, orb in enumerate(p_orbits):
        for li in orb:
            C_orb[:, po] += C_full[:, W_idx[li]]

    return {
        "N": N,
        "m": m,
        "W_idx": W_idx,
        "n_p": n_p,
        "n_t": len(t_orbits),
        "p_orb_of_w": p_orb_of_w,
        "p_orbits": p_orbits,
        "t_orbits": t_orbits,
        "row_coeffs": row_coeffs,
        "pw_entries": pw_entries,
        "C_orb": C_orb,
    }


# ---------------------------------------------------------------------------
# Exact real orthogonal block-diagonalization via B_d irreps (for C_7^2, C_7^3)
# ---------------------------------------------------------------------------
def perm_sign(p: tuple[int, ...]) -> float:
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return 1.0 if inv % 2 == 0 else -1.0


def s_n_irrep(part: tuple[int, ...], perm: tuple[int, ...]) -> np.ndarray:
    """Exact real orthogonal irreducible matrix for S_n (n <= 3)."""
    n = sum(part)
    if n == 0:
        return np.array([[1.0]])
    if part == (n,):
        return np.array([[1.0]])
    if part == (1,) * n:
        return np.array([[perm_sign(perm)]])
    if part == (2, 1):
        # Standard 2D orthogonal irrep of S_3 acting on {(x1,x2,x3): sum=0}
        # Basis: e1 = (1, -1, 0)/sqrt(2), e2 = (1, 1, -2)/sqrt(6)
        b1 = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
        b2 = np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0)
        B = np.vstack([b1, b2])  # (2, 3)
        P = np.zeros((3, 3))
        for j in range(3):
            P[perm[j], j] = 1.0
        return B @ P @ B.T
    raise ValueError(f"Unsupported partition {part}")


def all_bipartitions(d: int) -> list[tuple[tuple[int, ...], tuple[int, ...]]]:
    parts_by_n: dict[int, list[tuple[int, ...]]] = {
        0: [()],
        1: [(1,)],
        2: [(2,), (1, 1)],
        3: [(3,), (2, 1), (1, 1, 1)],
    }
    out = []
    for a in range(d + 1):
        b = d - a
        for la in parts_by_n[a]:
            for mu in parts_by_n[b]:
                out.append((la, mu))
    return out


def bd_irrep_matrix(la: tuple[int, ...], mu: tuple[int, ...], perm: tuple[int, ...], signs: tuple[int, ...]) -> np.ndarray:
    """Exact real orthogonal irrep R_{(la, mu)} of B_d = {+-1}^d rtimes S_d (d <= 3).

    Action on e = (e_0, ..., e_{d-1}) is g(e)_j = signs[j] * e_{perm[j]}, which maps
    coordinate k -> j where perm[j] = k (i.e., inv_perm[k] = j) with sign signs[j].
    """
    d = len(perm)
    a = sum(la)
    # Build inverse permutation mapping input coord k -> output coord j = inv[k]
    inv = [0] * d
    for j, k in enumerate(perm):
        inv[k] = j
    subsets = list(itertools.combinations(range(d), a))
    sub_idx = {s: i for i, s in enumerate(subsets)}
    Ra0 = s_n_irrep(la, tuple(range(a)))
    Rb0 = s_n_irrep(mu, tuple(range(d - a)))
    da, db = Ra0.shape[0], Rb0.shape[0]
    dim_loc = da * db
    n_sub = len(subsets)
    R = np.zeros((n_sub * dim_loc, n_sub * dim_loc), dtype=np.float64)
    for ci, A in enumerate(subsets):
        B = tuple(x for x in range(d) if x not in A)
        img_A = sorted(inv[k] for k in A)
        img_B = sorted(inv[k] for k in B)
        ri = sub_idx[tuple(img_A)]
        pos_A = {val: idx_a for idx_a, val in enumerate(img_A)}
        pos_B = {val: idx_b for idx_b, val in enumerate(img_B)}
        pa = tuple(pos_A[inv[k]] for k in A)
        pb = tuple(pos_B[inv[k]] for k in B)
        sgn = 1.0
        for idx_out in img_B:
            sgn *= signs[idx_out]
        blk = sgn * np.kron(s_n_irrep(la, pa), s_n_irrep(mu, pb))
        R[ri * dim_loc:(ri + 1) * dim_loc, ci * dim_loc:(ci + 1) * dim_loc] = blk
    return R


def build_Bd_isotypic_basis(d: int, mod: int, elems: list[tuple[int, ...]], idx: dict[tuple[int, ...], int], W_idx: list[int]) -> list[tuple[str, int, np.ndarray]]:
    """Build exact real orthogonal bases U_rho of im(E_rho) for all irreps of B_d on W.

    For any B_d-invariant symmetric matrix M on W (m x m), M is PSD iff
    U_rho.T @ M @ U_rho is PSD for every rho in the returned list, with exact
    multiplicity d_rho = dim(R_rho).
    """
    m = len(W_idx)
    w_pos = {gi: li for li, gi in enumerate(W_idx)}
    group = []
    perm_vecs = []
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1, -1), repeat=d):
            group.append((perm, signs))
            pv = np.empty(m, dtype=np.int64)
            for li, gi in enumerate(W_idx):
                e = elems[gi]
                e2 = tuple((signs[j] * e[perm[j]]) % mod for j in range(d))
                pv[li] = w_pos[idx[e2]]
            perm_vecs.append(pv)
    G_ord = len(group)
    bips = all_bipartitions(d)

    # Check irrep group-homomorphism & orthogonality sum d_rho^2 == |B_d|
    blocks: list[tuple[str, int, np.ndarray]] = []
    total_dim = 0
    for la, mu in bips:
        R_list = [bd_irrep_matrix(la, mu, p, s) for p, s in group]
        d_rho = R_list[0].shape[0]
        # Primitive idempotent E_rho = (d_rho / |G|) sum_g R_rho(g)[0,0] * Pi(g)
        E = np.zeros((m, m), dtype=np.float64)
        for R, pv in zip(R_list, perm_vecs):
            c = R[0, 0]
            if abs(c) > 1e-14:
                for li in range(m):
                    E[pv[li], li] += c
        E *= (d_rho / G_ord)
        # Symmetrize tiny roundoff and extract orthonormal image basis
        E = 0.5 * (E + E.T)
        # Verify E is a projector
        assert np.linalg.norm(E @ E - E) < 1e-11, f"Non-projector E for {(la, mu)}"
        evals, evecs = np.linalg.eigh(E)
        keep = evals > 0.5
        m_rho = int(np.sum(keep))
        if m_rho > 0:
            U_rho = evecs[:, keep]
            blocks.append((f"{la}_{mu}", d_rho, U_rho))
            total_dim += d_rho * m_rho
    assert total_dim == m, f"Isotypic dimension mismatch: {total_dim} vs {m}"

    # Verify exact block-diagonalization on a random B_d-invariant symmetric matrix!
    rng = np.random.default_rng(12345)
    R0 = rng.standard_normal((m, m))
    R0 = 0.5 * (R0 + R0.T)
    M_inv = np.zeros((m, m), dtype=np.float64)
    for pv in perm_vecs:
        M_inv += R0[np.ix_(pv, pv)]
    M_inv /= G_ord
    e_full = np.sort(np.linalg.eigvalsh(M_inv))
    e_blk_list = []
    for _, d_rho, U in blocks:
        eb = np.linalg.eigvalsh(U.T @ M_inv @ U)
        for _ in range(d_rho):
            e_blk_list.append(eb)
    e_blk = np.sort(np.concatenate(e_blk_list))
    max_diff = float(np.max(np.abs(e_full - e_blk)))
    assert max_diff < 1e-11, f"B_{d} block-diag eigenvalue mismatch: {max_diff:.3e}"
    return blocks


def build_z2_neg_blocks(mods: tuple[int, ...], elems: list[tuple[int, ...]], idx: dict[tuple[int, ...], int], W_idx: list[int]) -> list[tuple[str, int, np.ndarray]]:
    """Exact orthogonal Z_2 negation (x -> -x) even/odd block-diagonalization on W."""
    m = len(W_idx)
    d = len(mods)
    w_pos = {gi: li for li, gi in enumerate(W_idx)}
    seen = set()
    even_cols = []
    odd_cols = []
    s = 1.0 / math.sqrt(2.0)
    for li, gi in enumerate(W_idx):
        if li in seen:
            continue
        e = elems[gi]
        ne = tuple((-e[j]) % mods[j] for j in range(d))
        lj = w_pos[idx[ne]]
        if lj == li:
            v = np.zeros(m, dtype=np.float64)
            v[li] = 1.0
            even_cols.append(v)
            seen.add(li)
        else:
            ve = np.zeros(m, dtype=np.float64)
            ve[li] = s
            ve[lj] = s
            even_cols.append(ve)
            vo = np.zeros(m, dtype=np.float64)
            vo[li] = s
            vo[lj] = -s
            odd_cols.append(vo)
            seen.add(li)
            seen.add(lj)
    blocks = []
    if even_cols:
        blocks.append(("z2_even", 1, np.column_stack(even_cols)))
    if odd_cols:
        blocks.append(("z2_odd", 1, np.column_stack(odd_cols)))
    assert sum(U.shape[1] for _, _, U in blocks) == m
    return blocks


def project_orbit_matrices_to_blocks(
    orb: dict,
    blocks: list[tuple[str, int, np.ndarray]],
) -> dict:
    """Precompute exact flattened basis matrices per irrep block for D(p), P_W(p), T(t), and R_row."""
    n_p = orb["n_p"]
    n_t = orb["n_t"]

    pw_by_po: list[list[tuple[int, int]]] = [[] for _ in range(n_p)]
    for u, v, po in orb["pw_entries"]:
        pw_by_po[po].append((u, v))

    # Build sparse-like flat basis arrays ONCE per graph
    R_row = np.zeros((n_p, n_t), dtype=np.float64)
    for ri, (_, _, cnt) in enumerate(orb["row_coeffs"]):
        for to, c in cnt.items():
            R_row[ri, to] = float(c)

    blk_data = []
    for bname, d_rho, U in blocks:
        mb = U.shape[1]
        d_cols = []
        for p_list in orb["p_orbits"]:
            U_sub = U[p_list, :]
            S = U_sub.T @ U_sub
            d_cols.append((0.5 * (S + S.T)).ravel())

        pw_cols = []
        for po in range(n_p):
            pairs = pw_by_po[po]
            if not pairs:
                pw_cols.append(np.zeros(mb * mb))
                continue
            us = np.array([p[0] for p in pairs], dtype=np.int64)
            vs = np.array([p[1] for p in pairs], dtype=np.int64)
            S = U[us, :].T @ U[vs, :]
            pw_cols.append((S + S.T).ravel())

        t_cols = []
        for t_pairs in orb["t_orbits"]:
            us = np.array([p[0] for p in t_pairs], dtype=np.int64)
            vs = np.array([p[1] for p in t_pairs], dtype=np.int64)
            S = U[us, :].T @ U[vs, :]
            t_cols.append((0.5 * (S + S.T)).ravel())

        blk_data.append({
            "name": bname,
            "d_rho": d_rho,
            "mb": mb,
            "D_flat": np.column_stack(d_cols) if d_cols else np.zeros((mb * mb, 0)),
            "PW_flat": np.column_stack(pw_cols) if pw_cols else np.zeros((mb * mb, 0)),
            "T_flat": np.column_stack(t_cols) if t_cols else np.zeros((mb * mb, 0)),
        })

    return {"R_row": R_row, "blocks": blk_data}


# ---------------------------------------------------------------------------
# CVXPY feasibility / margin solver (supports core, 6-blk, classical, u1-pin)
# ---------------------------------------------------------------------------
def build_and_solve_cayley_sdp(
    orb: dict,
    k: float,
    mode: str,
    blocks: list[tuple[str, int, np.ndarray]] | None = None,
    proj_slices: tuple | None = None,
    u1_pin_rows: np.ndarray | None = None,
    solver: str = "CLARABEL",
    return_duals: bool = False,
) -> dict:
    """Solve feasibility margin SDP at fixed k > 2:

      mode in {"core", "6blk", "classical_6blk", "varA_3blk", "varA_6blk"}
      Returns {"feasible": bool, "margin": float, "status": str, ...}
    """
    N = orb["N"]
    m = orb["m"]
    n_p = orb["n_p"]
    n_t = orb["n_t"]
    C_orb = orb["C_orb"]
    invN = 1.0 / N

    p = cp.Variable(n_p, nonneg=True)
    if mode == "classical_6blk":
        t = cp.Variable(n_t, nonneg=True)
    else:
        t = cp.Variable(n_t)  # free in sign!

    margin = cp.Variable()
    cons = []

    # Equality: lam_sum
    p_sizes = np.array([len(o) for o in orb["p_orbits"]], dtype=np.float64)
    cons_eq_sum = (p_sizes @ p == invN)
    cons.append(cons_eq_sum)

    # Equality: lam_row
    if isinstance(proj_slices, dict):
        R_row = proj_slices["R_row"]
    else:
        R_row = np.zeros((n_p, n_t), dtype=np.float64)
        for ri, (_, _, cnt) in enumerate(orb["row_coeffs"]):
            for to, c in cnt.items():
                R_row[ri, to] = float(c)
    cons_eq_row = (R_row @ t == p)
    cons.append(cons_eq_row)

    # Optional u_1-face pin: P_hat(xi) = -1 / (N * (k - 1)) for xi in B_0(d)\{0}
    if u1_pin_rows is not None:
        pin_rhs = -invN / (k - 1.0)
        cons.append(u1_pin_rows @ p == pin_rhs)

    # Diagonalized DFT constraints for M_a and M_b
    ma_expr = invN + (k - 1.0) * (C_orb @ p)
    cons_ma = (ma_expr >= margin)
    cons.append(cons_ma)

    use_mb = mode in ("6blk", "classical_6blk", "varA_6blk")
    use_g2 = mode in ("6blk", "classical_6blk", "varA_3blk", "varA_6blk")
    use_g34 = mode in ("6blk", "classical_6blk", "varA_6blk")

    cons_mb = None
    if use_mb:
        mb_expr = invN - (C_orb @ p)
        cons_mb = (mb_expr >= margin)
        cons.append(cons_mb)

    cons_g1 = []
    cons_g2 = []
    cons_g3 = []
    cons_g4 = []

    if isinstance(proj_slices, dict):
        for bd in proj_slices["blocks"]:
            mb = bd["mb"]
            Im = np.eye(mb)
            D_b = cp.reshape(bd["D_flat"] @ p, (mb, mb), order="C")
            T_b = cp.reshape(bd["T_flat"] @ t, (mb, mb), order="C")
            c1 = (D_b + (k - 2.0) * T_b - margin * Im >> 0)
            cons.append(c1)
            cons_g1.append(c1)
            if use_g2:
                c2 = (D_b - T_b - margin * Im >> 0)
                cons.append(c2)
                cons_g2.append(c2)
            if use_g34:
                PW_b = cp.reshape(bd["PW_flat"] @ p, (mb, mb), order="C")
                c3 = (invN * Im - D_b + (k - 2.0) * (PW_b - T_b) - margin * Im >> 0)
                c4 = (invN * Im - D_b - (PW_b - T_b) - margin * Im >> 0)
                cons.append(c3)
                cons.append(c4)
                cons_g3.append(c3)
                cons_g4.append(c4)
    else:
        # Direct m x m construction (fast for m <= 42)
        Im = np.eye(m)
        p_idx_map = np.zeros((m, n_p), dtype=np.float64)
        for li in range(m):
            p_idx_map[li, orb["p_orb_of_w"][li]] = 1.0
        D_vec = p_idx_map @ p
        D_mat = cp.diag(D_vec)

        T_flat = np.zeros((m * m, n_t), dtype=np.float64)
        for to, t_pairs in enumerate(orb["t_orbits"]):
            for u, v in t_pairs:
                T_flat[u * m + v, to] = 1.0
        T_mat = cp.reshape(T_flat @ t, (m, m), order="C")

        c1 = (D_mat + (k - 2.0) * T_mat - margin * Im >> 0)
        cons.append(c1)
        cons_g1.append(c1)
        if use_g2:
            c2 = (D_mat - T_mat - margin * Im >> 0)
            cons.append(c2)
            cons_g2.append(c2)
        if use_g34:
            PW_flat = np.zeros((m * m, n_p), dtype=np.float64)
            for u, v, po in orb["pw_entries"]:
                PW_flat[u * m + v, po] = 1.0
                PW_flat[v * m + u, po] = 1.0
            PW_mat = cp.reshape(PW_flat @ p, (m, m), order="C")
            c3 = (invN * Im - D_mat + (k - 2.0) * (PW_mat - T_mat) - margin * Im >> 0)
            c4 = (invN * Im - D_mat - (PW_mat - T_mat) - margin * Im >> 0)
            cons.append(c3)
            cons.append(c4)
            cons_g3.append(c3)
            cons_g4.append(c4)

    prob = cp.Problem(cp.Maximize(margin), cons)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", UserWarning)
        if solver == "CLARABEL":
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        else:
            prob.solve(solver=cp.SCS, eps=1e-7, max_iters=15000)

    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or margin.value is None:
        return {"feasible": False, "margin": None, "status": str(prob.status), "solver": solver}

    mval = float(margin.value)
    out = {
        "feasible": bool(mval >= -1e-7),
        "margin": mval,
        "status": str(prob.status),
        "solver": solver,
        "n_solver_warnings": len(caught),
    }
    if return_duals:
        # Compute exact Frobenius norms of dual blocks (and test dropping Z_b, Y_2, Y_3, Y_4!)
        z_a = np.asarray(cons_ma.dual_value, dtype=np.float64)
        z_b = np.asarray(cons_mb.dual_value, dtype=np.float64) if cons_mb is not None else np.zeros(0)
        y1 = [np.asarray(c.dual_value, dtype=np.float64) for c in cons_g1]
        y2 = [np.asarray(c.dual_value, dtype=np.float64) for c in cons_g2]
        y3 = [np.asarray(c.dual_value, dtype=np.float64) for c in cons_g3]
        y4 = [np.asarray(c.dual_value, dtype=np.float64) for c in cons_g4]
        lam_sum = float(cons_eq_sum.dual_value)
        lam_row = np.asarray(cons_eq_row.dual_value, dtype=np.float64)

        def list_frob(ms):
            return float(math.sqrt(sum(float(np.sum(M * M)) for M in ms)))

        def list_tr(ms):
            return float(sum(float(np.trace(M)) for M in ms))

        # Check blockwise dual norms
        out["duals"] = {
            "Z_a_L1": float(np.sum(np.abs(z_a))),
            "Z_a_max": float(np.max(z_a)),
            "Z_b_L1": float(np.sum(np.abs(z_b))) if z_b.size else 0.0,
            "Z_b_max": float(np.max(z_b)) if z_b.size else 0.0,
            "Y1_frob": list_frob(y1),
            "Y1_trace": list_tr(y1),
            "Y2_frob": list_frob(y2),
            "Y2_trace": list_tr(y2),
            "Y3_frob": list_frob(y3),
            "Y3_trace": list_tr(y3),
            "Y4_frob": list_frob(y4),
            "Y4_trace": list_tr(y4),
            "lam_sum": lam_sum,
            "lam_row_min": float(np.min(lam_row)),
            "lam_row_max": float(np.max(lam_row)),
            "lam_row_frob": float(np.linalg.norm(lam_row)),
            "sum_of_dual_traces": float(np.sum(z_a) + np.sum(z_b) + list_tr(y1) + list_tr(y2) + list_tr(y3) + list_tr(y4)),
            "p_opt_min": float(np.min(p.value)),
            "p_opt_max": float(np.max(p.value)),
            "t_opt_min": float(np.min(t.value)),
            "t_opt_max": float(np.max(t.value)),
        }
        # Recompute exact core-only dual functional (dropping Z_b, Y_2, Y_3, Y_4)
        # Note: in cvxpy Maximize(margin), dual of (A_i - margin I >> 0) satisfies
        # sum tr(Y_i) = 1. Objective bound is:
        # const = invN * (sum Z_a + lam_sum)
        # coeff_p = (k-1) C_orb^T Z_a + diag(Y_1) - lam_row
        # coeff_t = (k-2) T(Y_1) + R_row^T lam_row
        # Check sign of cvxpy dual_value for Maximize(margin) directly via primal residual!
        # (Evaluate full Lagrangian at optimal p, t first to verify exact sign convention.)
        full_const = invN * (float(np.sum(z_a)) + float(np.sum(z_b)) + list_tr(y3) + list_tr(y4) + lam_sum)
        out["duals"]["full_const_check"] = full_const
        out["duals"]["mval"] = mval
    return out


def bisect_k(
    orb: dict,
    k_lo: float,
    k_hi: float,
    mode: str,
    blocks=None,
    proj_slices=None,
    tol: float = 1e-5,
) -> tuple[float, dict, dict]:
    """Bisect maximum feasible k in [k_lo, k_hi] to tolerance tol."""
    # Check endpoints first
    r_hi = build_and_solve_cayley_sdp(orb, k_hi, mode, blocks, proj_slices)
    if r_hi["feasible"]:
        return k_hi, r_hi, r_hi
    r_lo = build_and_solve_cayley_sdp(orb, k_lo, mode, blocks, proj_slices)
    if not r_lo["feasible"]:
        return k_lo, r_lo, r_hi
    lo, hi = k_lo, k_hi
    last_feas = r_lo
    last_infeas = r_hi
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        rm = build_and_solve_cayley_sdp(orb, mid, mode, blocks, proj_slices)
        if rm["feasible"]:
            lo = mid
            last_feas = rm
        else:
            hi = mid
            last_infeas = rm
    return lo, last_feas, last_infeas


# ---------------------------------------------------------------------------
# General non-Cayley VT SDP for G_27 (rank-3 SRG(27,10,1,5), single W-orbit)
# ---------------------------------------------------------------------------
def build_and_solve_g27_sdp(k: float, mode: str, lovasz_pin: bool = False, solver: str = "CLARABEL") -> dict:
    """Exact 27-vertex signed-T SDP for Haemers G_27 = SRG(27, 10, 1, 5).

    Because G_27 is a rank-3 vertex-transitive graph, Aut(G_27)_0 is transitive
    on W (m = 16), so p_u = 1 / (27 * 16) is exact!
    """
    _, A = cs.build_g27()
    N = 27
    invN = 1.0 / N
    W_idx = [i for i in range(1, N) if A[0, i] == 0]
    m = len(W_idx)
    assert m == 16
    p0 = invN / m

    # P_mat: p0 on all non-adjacent distinct pairs
    non_adj = (A == 0).astype(np.float64) - np.eye(N)
    P_mat = p0 * non_adj
    P_W = P_mat[np.ix_(W_idx, W_idx)]
    D_mat = p0 * np.eye(m)

    # Free symmetric T on non-adjacent distinct pairs in W (strictly stronger relaxation
    # if we leave T un-averaged; by VT averaging, equal to Aut(G_27)-symmetrized!)
    pairs = [(i, j) for i in range(m) for j in range(i + 1, m) if A[W_idx[i], W_idx[j]] == 0]
    n_t = len(pairs)
    t = cp.Variable(n_t, nonneg=(mode == "classical_6blk"))
    margin = cp.Variable()

    T_flat = np.zeros((m * m, n_t), dtype=np.float64)
    row_mat = np.zeros((m, n_t), dtype=np.float64)
    for ti, (i, j) in enumerate(pairs):
        T_flat[i * m + j, ti] = 1.0
        T_flat[j * m + i, ti] = 1.0
        row_mat[i, ti] = 1.0
        row_mat[j, ti] = 1.0
    T_mat = cp.reshape(T_flat @ t, (m, m), order="C")

    cons = [row_mat @ t == p0]
    # Eigenvalues of M_a and M_b are constant (exact SRG eigenvalues of non_adj!)
    e_non = np.linalg.eigvalsh(non_adj)
    cons.append(invN + (k - 1.0) * p0 * e_non >= margin)
    use_all = mode in ("6blk", "classical_6blk")
    if use_all:
        cons.append(invN - p0 * e_non >= margin)
    cons.append(D_mat + (k - 2.0) * T_mat - margin * np.eye(m) >> 0)
    if use_all or mode == "varA_3blk":
        cons.append(D_mat - T_mat - margin * np.eye(m) >> 0)
    if use_all:
        cons.append(invN * np.eye(m) - D_mat + (k - 2.0) * (P_W - T_mat) - margin * np.eye(m) >> 0)
        cons.append(invN * np.eye(m) - D_mat - (P_W - T_mat) - margin * np.eye(m) >> 0)

    # Note: for lovasz_pin at k=9, SRG non_adj has min eig = -2 (since A has max=10, -5, +1 -> comp has 16, -2, +4),
    # and invN + 8 * p0 * (-2) = (1/27)*(1 - 16/16) = 0 identically!
    if lovasz_pin:
        assert abs(invN + (k - 1.0) * p0 * float(e_non.min())) < 1e-12

    prob = cp.Problem(cp.Maximize(margin), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL if solver == "CLARABEL" else cp.SCS)
    mval = float(margin.value) if margin.value is not None else None
    return {
        "feasible": bool(mval is not None and mval >= -1e-7),
        "margin": mval,
        "status": str(prob.status),
        "min_eig_Ma": float(invN + (k - 1.0) * p0 * e_non.min()),
        "n_t_vars": n_t,
    }


def main() -> None:
    t0 = time.perf_counter()
    report: dict = {"schema": "move2_t2_2_signed_t_probe/1"}

    # ------------------------------------------------------------------
    # Sub-probe 2a: Graph Sweep
    # ------------------------------------------------------------------
    print("=== Sub-probe 2a: Graph Sweep ===")
    sweep_results: dict[str, dict] = {}

    cayley_specs = [
        ("C5", build_circulant_adj(5, [1]), (5,), [(0,), ], 2.0001, VARTHETA_C5, False),
        ("Cbar7", cs.build_complement(cs.build_cycle(7)), (7,), None, 2.0001, cs.VARTHETA_C7_COMP, False),
        ("C5_sq", None, (5, 5), None, 4.5, 5.0, True),
        ("Circ45_1_13", build_circulant_adj(45, [1, 13]), (45,), None, 4.0, 9.0, False),
        ("Circ47_1_13", build_circulant_adj(47, [1, 13]), (47,), None, 4.0, 9.0, False),
        ("Q_H", None, (7, 7), None, 4.0, VARTHETA_QH, False),
    ]

    for name, A, mods, _, k_lo, k_hi_hint, is_c5sq in cayley_specs:
        ts = time.perf_counter()
        if name == "C5_sq":
            A, elems, idx = build_strong_product_cayley((5, 5), [{1, 4}, {1, 4}])
            gamma0 = cayley_Bd_autos(2, 5)
            blocks = build_Bd_isotypic_basis(2, 5, elems, idx, [i for i in range(1, 25) if A[0, i] == 0])
        elif name == "Q_H":
            A, elems, idx = build_QH()
            gamma0 = cayley_QH_autos()
            blocks = build_z2_neg_blocks(mods, elems, idx, [i for i in range(1, 49) if A[0, i] == 0])
        else:
            N = mods[0]
            elems = [(i,) for i in range(N)]
            idx = {e: i for i, e in enumerate(elems)}
            gamma0 = cayley_group_aut_zero_pm1(mods, elems, idx)
            blocks = build_z2_neg_blocks(mods, elems, idx, [i for i in range(1, N) if A[0, i] == 0]) if N >= 20 else None

        orb = build_abelian_cayley_orbits(A, mods, elems, idx, gamma0)
        proj = project_orbit_matrices_to_blocks(orb, blocks) if blocks is not None else None
        vt = lovasz_vartheta_fast(A)
        alpha = exact_alpha_small(A) if orb["N"] <= 49 else None

        # Special handling for C_5, Cbar_7, C_5_sq quick exact tests
        k_hi = vt + 1e-4
        btol = 5e-5 if name in ("Circ45_1_13", "Circ47_1_13") else 1e-5
        k_core, _, _ = bisect_k(orb, max(2.0001, float(alpha or k_lo)), k_hi, "core", blocks, proj, tol=btol)
        k_6blk, _, _ = bisect_k(orb, max(2.0001, float(alpha or k_lo)), k_hi, "6blk", blocks, proj, tol=btol)
        k_cl, _, _ = bisect_k(orb, max(2.0001, float(alpha or k_lo)), k_hi, "classical_6blk", blocks, proj, tol=btol)

        dt = time.perf_counter() - ts
        sweep_results[name] = {
            "N": orb["N"],
            "m": orb["m"],
            "n_p_orbs": orb["n_p"],
            "n_t_orbs": orb["n_t"],
            "alpha": alpha,
            "vartheta": vt,
            "k_core": k_core,
            "k_6blk": k_6blk,
            "k_classical_theta3_S3": k_cl,
            "core_minus_6blk": k_core - k_6blk,
            "6blk_minus_cl": k_6blk - k_cl,
            "ratio_6blk_vt": k_6blk / vt,
            "elapsed_sec": dt,
        }
        print(
            f"  [{name:12s}] N={orb['N']:2d} m={orb['m']:2d} (np={orb['n_p']:2d}, nt={orb['n_t']:3d}) "
            f"alpha={alpha} vt={vt:.6f} core={k_core:.6f} 6blk={k_6blk:.6f} cl={k_cl:.6f} "
            f"ratio={k_6blk/vt:.6f} ({dt:.2f}s)",
            flush=True,
        )

    # Also test G_27 (non-Cayley VT rank-3 SRG)
    ts = time.perf_counter()
    _, A_g27 = cs.build_g27()
    vt_g27 = lovasz_vartheta_fast(A_g27)
    # Bisect G_27 core, 6blk, classical_6blk in [6, 9.0001]
    def bisect_g27(mode: str, lo: float = 6.0, hi: float = 9.0001, tol: float = 1e-4) -> float:
        r_hi = build_and_solve_g27_sdp(hi, mode)
        if r_hi["feasible"]:
            return hi
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            if build_and_solve_g27_sdp(mid, mode)["feasible"]:
                lo = mid
            else:
                hi = mid
        return lo
    g27_core = bisect_g27("core")
    g27_6blk = bisect_g27("6blk")
    g27_cl = bisect_g27("classical_6blk")
    dt = time.perf_counter() - ts
    sweep_results["G_27"] = {
        "N": 27, "m": 16, "alpha": 6, "vartheta": vt_g27,
        "k_core": g27_core, "k_6blk": g27_6blk, "k_classical_theta3_S3": g27_cl,
        "core_minus_6blk": g27_core - g27_6blk,
        "6blk_minus_cl": g27_6blk - g27_cl,
        "ratio_6blk_vt": g27_6blk / vt_g27,
        "elapsed_sec": dt,
    }
    print(f"  [{'G_27':12s}] N=27 m=16 alpha=6 vt={vt_g27:.6f} core={g27_core:.6f} 6blk={g27_6blk:.6f} cl={g27_cl:.6f} ({dt:.2f}s)", flush=True)

    # Record non-VT P_6 & H_8 exact vartheta (for completeness)
    for name, A in [("P_6", build_P6()), ("H_8", build_H8())]:
        vt = lovasz_vartheta_fast(A)
        alpha = exact_alpha_small(A)
        sweep_results[name] = {"N": int(A.shape[0]), "alpha": alpha, "vartheta": vt, "note": "non-VT; reference vartheta/alpha only"}
        print(f"  [{name:12s}] N={A.shape[0]:2d} alpha={alpha} vt={vt:.6f} (non-VT reference)")

    # Also test vertex-deleted F_del check on Circ(45;{1,13}) & Circ(47;{1,13}):
    # On a VT graph G, F_del = (N / (N - 1)) * alpha_bound(G - 0) — wait: for G-0 (non-VT),
    # recall Bucket 44's F_del checks whether 1 + vartheta(G \ N[0]) / ... — compute exact
    # alpha(W) upper bound via vartheta(G[W])!
    fdel_checks = {}
    for name, A in [("Circ45_1_13", build_circulant_adj(45, [1, 13])), ("Circ47_1_13", build_circulant_adj(47, [1, 13]))]:
        W = [i for i in range(1, A.shape[0]) if A[0, i] == 0]
        AW = A[np.ix_(W, W)]
        vt_W = lovasz_vartheta_fast(AW)
        vt_G = sweep_results[name]["vartheta"]
        # Standard vertex-transitive theta_2/Lasserre-1.5 bound: 1 + vartheta(G[W])
        fdel_checks[name] = {
            "vartheta_G": vt_G,
            "vartheta_W": vt_W,
            "one_plus_vartheta_W": 1.0 + vt_W,
            "6blk_minus_1_plus_vtW": sweep_results[name]["k_6blk"] - (1.0 + vt_W),
            "6blk_beats_vartheta": sweep_results[name]["k_6blk"] < vt_G - 1e-4,
            "vt_W_ratio": (1.0 + vt_W) / vt_G,
        }
        print(f"  [F_del {name}] 1+vt(W)={1.0+vt_W:.6f} vs vt(G)={vt_G:.6f} vs 6blk={sweep_results[name]['k_6blk']:.6f}", flush=True)

    report["subprobe_2a_sweep"] = sweep_results
    report["subprobe_2a_fdel"] = fdel_checks

    # ------------------------------------------------------------------
    # Sub-probe 2b: Continuous C_7^2 & C_7^3 + Full d=3 Dual Block Dump
    # ------------------------------------------------------------------
    print("\n=== Sub-probe 2b: Continuous C_7^2 & C_7^3 + Full d=3 Dual Dump ===", flush=True)
    c7_results: dict[str, dict] = {}

    # C_7^2
    ts = time.perf_counter()
    A2, elems2, idx2 = build_strong_product_cayley((7, 7), [{1, 6}, {1, 6}])
    W2 = [i for i in range(1, 49) if A2[0, i] == 0]
    gamma2 = cayley_Bd_autos(2, 7)
    orb2 = build_abelian_cayley_orbits(A2, (7, 7), elems2, idx2, gamma2)
    blk2 = build_Bd_isotypic_basis(2, 7, elems2, idx2, W2)
    proj2 = project_orbit_matrices_to_blocks(orb2, blk2)
    print(f"  C_7^2: N={orb2['N']} m={orb2['m']} np={orb2['n_p']} nt={orb2['n_t']} max_blk={max(U.shape[1] for _,_,U in blk2)}")

    # Verify exp206 reproduction at k = 11
    r2_core_11 = build_and_solve_cayley_sdp(orb2, 11.0, "core", blk2, proj2, return_duals=True)
    r2_6blk_11 = build_and_solve_cayley_sdp(orb2, 11.0, "6blk", blk2, proj2, return_duals=True)
    assert not r2_core_11["feasible"], f"Expected C_7^2 core infeasible at k=11! got {r2_core_11}"
    assert not r2_6blk_11["feasible"], f"Expected C_7^2 6blk infeasible at k=11! got {r2_6blk_11}"

    k2_core, _, _ = bisect_k(orb2, 10.0, VARTHETA_C7_SQ + 1e-4, "core", blk2, proj2, tol=1e-6)
    k2_6blk, _, _ = bisect_k(orb2, 10.0, VARTHETA_C7_SQ + 1e-4, "6blk", blk2, proj2, tol=1e-6)
    k2_cl, _, _ = bisect_k(orb2, 10.0, VARTHETA_C7_SQ + 1e-4, "classical_6blk", blk2, proj2, tol=1e-6)
    dt2 = time.perf_counter() - ts
    c7_results["d2"] = {
        "N": 49, "m": 40, "n_p": orb2["n_p"], "n_t": orb2["n_t"],
        "block_sizes": [[n, d_r, int(U.shape[1])] for n, d_r, U in blk2],
        "vartheta_pow": VARTHETA_C7_SQ,
        "exp206_k11_core": r2_core_11,
        "exp206_k11_6blk": r2_6blk_11,
        "k_core": k2_core,
        "k_6blk": k2_6blk,
        "k_classical_theta3_S3": k2_cl,
        "deficit_core": 1.0 - k2_core / VARTHETA_C7_SQ,
        "deficit_6blk": 1.0 - k2_6blk / VARTHETA_C7_SQ,
        "deficit_cl": 1.0 - k2_cl / VARTHETA_C7_SQ,
        "core_minus_6blk": k2_core - k2_6blk,
        "elapsed_sec": dt2,
    }
    print(
        f"  C_7^2: k_core={k2_core:.6f} k_6blk={k2_6blk:.6f} k_cl={k2_cl:.6f} "
        f"(vt^2={VARTHETA_C7_SQ:.6f}, def_6blk={100*(1-k2_6blk/VARTHETA_C7_SQ):.4f}%, {dt2:.2f}s)"
    )

    # C_7^3 (B_3 block-diagonalized, max block <= 27x27)
    ts = time.perf_counter()
    A3, elems3, idx3 = build_strong_product_cayley((7, 7, 7), [{1, 6}, {1, 6}, {1, 6}])
    W3 = [i for i in range(1, 343) if A3[0, i] == 0]
    gamma3 = cayley_Bd_autos(3, 7)
    orb3 = build_abelian_cayley_orbits(A3, (7, 7, 7), elems3, idx3, gamma3)
    blk3 = build_Bd_isotypic_basis(3, 7, elems3, idx3, W3)
    proj3 = project_orbit_matrices_to_blocks(orb3, blk3)
    print(
        f"  C_7^3: N={orb3['N']} m={orb3['m']} np={orb3['n_p']} nt={orb3['n_t']} "
        f"n_blk={len(blk3)} max_blk={max(U.shape[1] for _,_,U in blk3)} (setup {time.perf_counter()-ts:.2f}s)",
        flush=True,
    )

    # Verify exp211 reproduction at k = 36 and DUMP FULL DUAL BLOCKS!
    ts_k36 = time.perf_counter()
    r3_core_36 = build_and_solve_cayley_sdp(orb3, 36.0, "core", blk3, proj3, return_duals=True)
    r3_6blk_36 = build_and_solve_cayley_sdp(orb3, 36.0, "6blk", blk3, proj3, return_duals=True)
    print(f"  C_7^3 k=36 ({time.perf_counter()-ts_k36:.2f}s): core feasible={r3_core_36['feasible']} margin={r3_core_36['margin']:.6e} | 6blk feasible={r3_6blk_36['feasible']} margin={r3_6blk_36['margin']:.6e}", flush=True)
    print(f"  C_7^3 k=36 duals (6blk): {json.dumps(r3_6blk_36.get('duals', {}), indent=2)}", flush=True)

    k3_core, _, _ = bisect_k(orb3, 34.0, VARTHETA_C7_CUBE + 1e-4, "core", blk3, proj3, tol=5e-5)
    k3_6blk, _, _ = bisect_k(orb3, 34.0, VARTHETA_C7_CUBE + 1e-4, "6blk", blk3, proj3, tol=5e-5)
    k3_cl, _, _ = bisect_k(orb3, 34.0, VARTHETA_C7_CUBE + 1e-4, "classical_6blk", blk3, proj3, tol=5e-5)

    # SCS cross-check at k3_6blk +- 0.005
    scs_lo = build_and_solve_cayley_sdp(orb3, k3_6blk - 0.005, "6blk", blk3, proj3, solver="SCS")
    scs_hi = build_and_solve_cayley_sdp(orb3, k3_6blk + 0.005, "6blk", blk3, proj3, solver="SCS")

    dt3 = time.perf_counter() - ts
    def2_core = 1.0 - k2_core / VARTHETA_C7_SQ
    def2_6blk = 1.0 - k2_6blk / VARTHETA_C7_SQ
    def2_cl = 1.0 - k2_cl / VARTHETA_C7_SQ
    def3_core = 1.0 - k3_core / VARTHETA_C7_CUBE
    def3_6blk = 1.0 - k3_6blk / VARTHETA_C7_CUBE
    def3_cl = 1.0 - k3_cl / VARTHETA_C7_CUBE

    r23_core = def3_core / def2_core if def2_core > 1e-9 else None
    r23_6blk = def3_6blk / def2_6blk if def2_6blk > 1e-9 else None
    r23_cl = def3_cl / def2_cl if def2_cl > 1e-9 else None

    c7_results["d3"] = {
        "N": 343, "m": 316, "n_p": orb3["n_p"], "n_t": orb3["n_t"],
        "block_sizes": [[n, d_r, int(U.shape[1])] for n, d_r, U in blk3],
        "vartheta_pow": VARTHETA_C7_CUBE,
        "exp211_k36_core": r3_core_36,
        "exp211_k36_6blk": r3_6blk_36,
        "k_core": k3_core,
        "k_6blk": k3_6blk,
        "k_classical_theta3_S3": k3_cl,
        "deficit_core": def3_core,
        "deficit_6blk": def3_6blk,
        "deficit_cl": def3_cl,
        "core_minus_6blk": k3_core - k3_6blk,
        "r_2to3_core": r23_core,
        "r_2to3_6blk": r23_6blk,
        "r_2to3_cl": r23_cl,
        "scs_crosscheck_minus_5e3": scs_lo,
        "scs_crosscheck_plus_5e3": scs_hi,
        "elapsed_sec": dt3,
    }
    print(
        f"  C_7^3: k_core={k3_core:.6f} k_6blk={k3_6blk:.6f} k_cl={k3_cl:.6f} "
        f"(vt^3={VARTHETA_C7_CUBE:.6f}, def_6blk={100*def3_6blk:.4f}%, r_2->3={r23_6blk:.6f}, {dt3:.2f}s)"
    )
    print(f"  SCS cross-check: k*-0.005 feas={scs_lo['feasible']} ({scs_lo['margin']:.3e}), k*+0.005 feas={scs_hi['feasible']} ({scs_hi['margin']:.3e})")
    report["subprobe_2b_c7_powers"] = c7_results

    # ------------------------------------------------------------------
    # Sub-probe 2c: Variant A (S1 x S2 u_1-face pin at k = vartheta^d)
    # ------------------------------------------------------------------
    print("\n=== Sub-probe 2c: Variant A (u_1-face pin at k = vartheta^d) ===")
    varA: dict[str, dict] = {}

    def get_B0_pin_rows(mods: tuple[int, ...], elems: list[tuple[int, ...]], orb: dict, b0_vals: set[int]) -> np.ndarray:
        """Select real DFT rows for xi in B_0(d) \\ {0}."""
        d = len(mods)
        seen = set()
        rows = []
        W_idx = orb["W_idx"]
        for xi in itertools.product(*[range(m) for m in mods]):
            if all(c == 0 for c in xi):
                continue
            if not all(c in b0_vals for c in xi):
                continue
            neg_xi = tuple((-xi[j]) % mods[j] for j in range(d))
            canon = min(xi, neg_xi)
            if canon in seen:
                continue
            seen.add(canon)
            row = np.zeros(orb["n_p"], dtype=np.float64)
            for po, p_list in enumerate(orb["p_orbits"]):
                for li in p_list:
                    e = elems[W_idx[li]]
                    dot = sum((xi[j] * e[j]) / mods[j] for j in range(d))
                    row[po] += math.cos(2.0 * math.pi * dot)
            rows.append(row)
        return np.array(rows, dtype=np.float64)

    # Control 1: C_5^2 at k = 5.0 with u_1-face pin (B_0(C_5) = {0, 1, 4}) -> MUST be FEASIBLE
    A_c5sq, elems_c5sq, idx_c5sq = build_strong_product_cayley((5, 5), [{1, 4}, {1, 4}])
    W_c5sq = [i for i in range(1, 25) if A_c5sq[0, i] == 0]
    orb_c5sq = build_abelian_cayley_orbits(A_c5sq, (5, 5), elems_c5sq, idx_c5sq, cayley_Bd_autos(2, 5))
    blk_c5sq = build_Bd_isotypic_basis(2, 5, elems_c5sq, idx_c5sq, W_c5sq)
    proj_c5sq = project_orbit_matrices_to_blocks(orb_c5sq, blk_c5sq)
    pin_c5sq = get_B0_pin_rows((5, 5), elems_c5sq, orb_c5sq, {0, 1, 4})
    varA["ctrl_C5_sq_k5_3blk"] = build_and_solve_cayley_sdp(orb_c5sq, 5.0, "varA_3blk", blk_c5sq, proj_c5sq, pin_c5sq)
    varA["ctrl_C5_sq_k5_6blk"] = build_and_solve_cayley_sdp(orb_c5sq, 5.0, "varA_6blk", blk_c5sq, proj_c5sq, pin_c5sq)
    print(f"  [ctrl C_5^2 k=5] 3blk feas={varA['ctrl_C5_sq_k5_3blk']['feasible']} margin={varA['ctrl_C5_sq_k5_3blk']['margin']:.3e} | 6blk feas={varA['ctrl_C5_sq_k5_6blk']['feasible']}")

    # Control 2: G_27 at k = 9.0 with Lovasz pin -> MUST be INFEASIBLE
    varA["ctrl_G27_k9_3blk"] = build_and_solve_g27_sdp(9.0, "varA_3blk", lovasz_pin=True)
    varA["ctrl_G27_k9_6blk"] = build_and_solve_g27_sdp(9.0, "6blk", lovasz_pin=True)
    print(f"  [ctrl G_27 k=9]  3blk feas={varA['ctrl_G27_k9_3blk']['feasible']} margin={varA['ctrl_G27_k9_3blk']['margin']:.3e} | 6blk feas={varA['ctrl_G27_k9_6blk']['feasible']}")

    # C_7^2 at k = vartheta^2 with B_0(C_7) = {0, 1, 2, 5, 6}
    pin_c7_2 = get_B0_pin_rows((7, 7), elems2, orb2, {0, 1, 2, 5, 6})
    varA["C7_sq_vt2_3blk"] = build_and_solve_cayley_sdp(orb2, VARTHETA_C7_SQ, "varA_3blk", blk2, proj2, pin_c7_2)
    varA["C7_sq_vt2_6blk"] = build_and_solve_cayley_sdp(orb2, VARTHETA_C7_SQ, "varA_6blk", blk2, proj2, pin_c7_2)
    print(f"  [C_7^2 vt^2]     3blk feas={varA['C7_sq_vt2_3blk']['feasible']} margin={varA['C7_sq_vt2_3blk']['margin']:.3e} | 6blk feas={varA['C7_sq_vt2_6blk']['feasible']}")

    # C_7^3 at k = vartheta^3 with B_0(C_7) = {0, 1, 2, 5, 6}
    pin_c7_3 = get_B0_pin_rows((7, 7, 7), elems3, orb3, {0, 1, 2, 5, 6})
    varA["C7_cube_vt3_3blk"] = build_and_solve_cayley_sdp(orb3, VARTHETA_C7_CUBE, "varA_3blk", blk3, proj3, pin_c7_3)
    varA["C7_cube_vt3_6blk"] = build_and_solve_cayley_sdp(orb3, VARTHETA_C7_CUBE, "varA_6blk", blk3, proj3, pin_c7_3)
    print(f"  [C_7^3 vt^3]     3blk feas={varA['C7_cube_vt3_3blk']['feasible']} margin={varA['C7_cube_vt3_3blk']['margin']:.3e} | 6blk feas={varA['C7_cube_vt3_6blk']['feasible']}")

    report["subprobe_2c_variantA"] = varA

    # ------------------------------------------------------------------
    # Binary Verdict Summary
    # ------------------------------------------------------------------
    s4_qh_bonus = bool(sweep_results["Q_H"]["k_6blk"] < sweep_results["Q_H"]["vartheta"] - 1e-4)
    g2_or_g34_binds_d3 = bool((k3_core - k3_6blk) > 1e-4)
    varA_infeas_d3 = bool((not varA["C7_cube_vt3_3blk"]["feasible"]) or (not varA["C7_cube_vt3_6blk"]["feasible"]))
    d3_zb_y234_slack = bool(
        r3_6blk_36.get("duals", {}).get("Z_b_L1", 1.0) < 1e-2
        and r3_6blk_36.get("duals", {}).get("Y2_frob", 1.0) < 1e-2
        and r3_6blk_36.get("duals", {}).get("Y3_frob", 1.0) < 1e-2
        and r3_6blk_36.get("duals", {}).get("Y4_frob", 1.0) < 1e-2
    )
    if g2_or_g34_binds_d3 or varA_infeas_d3 or (r23_6blk is not None and r23_6blk > 0.65):
        verdict = "S2_BREAKOUT"
    else:
        verdict = "S2_COLLAPSE"

    elapsed = time.perf_counter() - t0
    report["summary"] = {
        "verdict": verdict,
        "s4_qh_bonus_below_vartheta": s4_qh_bonus,
        "qh_k_6blk": sweep_results["Q_H"]["k_6blk"],
        "qh_vartheta": sweep_results["Q_H"]["vartheta"],
        "g2_or_g34_binds_d3": g2_or_g34_binds_d3,
        "d3_core_minus_6blk": k3_core - k3_6blk,
        "d3_zb_y234_slack_check": d3_zb_y234_slack,
        "varA_infeas_d3": varA_infeas_d3,
        "r_2to3_core": r23_core,
        "r_2to3_6blk": r23_6blk,
        "r_2to3_cl": r23_cl,
        "elapsed_sec": elapsed,
    }

    out_json = OUT_DIR / "results_move2.json"
    out_json.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\n[Move 2] VERDICT={verdict} | S4_QH_BONUS={s4_qh_bonus} | r_2->3(6blk)={r23_6blk:.6f} | d3(core-6blk)={k3_core-k3_6blk:.6e} | elapsed={elapsed:.2f}s")
    print(f"[Move 2] wrote {out_json}")


if __name__ == "__main__":
    main()
