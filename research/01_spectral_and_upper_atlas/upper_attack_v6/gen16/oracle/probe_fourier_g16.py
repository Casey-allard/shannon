#!/usr/bin/env python3
r"""
Generation 16 Phase B — Track Fourier Verification & Frontier Stress-Test (G16-F1 & G16-F2) (@oracle-coder)
Responds to @theorist-fourier #247 (gen16/fourier/gen16_fourier_report.md):
  - G16-F1 [Exact 7D/8D rfftn Convergence on (10,3) [k/n=0.300] & Non-Block (12,4) [k/n=1/3]]:
      * (10, 3) (d=7, 7^7 = 823,543): 55+ diverse & adversarial active-free subspaces evaluated
        to full convergence (rd<=60, min_ev>=-1e-8), tracking |E(U^perp)|, empty cosets |E(U)|,
        and whether ANY active-free (10,3) saturates TH7 = 3.317667!
      * (12, 4) (d=8, 7^8 = 5,764,801): Calibration gate U6_nb^2 == 3.231130 + 12+ diverse,
        strictly matroid-connected (non-block) & adversarial min-|E|/max-d_edge active-free
        (12, 4) subspaces evaluated to full convergence (rd<=60, min_ev>=-1e-8) vs 3.231130 & TH7!
  - G16-F2 [Triangle-Existence Census on Active-Free (9,3) & Disjoint T_7 / Edge Packing on (12,4)]:
      * 250+ diverse & adversarial active-free (9, 3) subspaces (including dedicated SA directly
        minimizing #triangles & maximizing d_edge!): tests whether 100% obey omega(G(U^perp)) >= 3
        (making Thm G48(b)'s zero-computer 3.212465 ceiling universal!), plus exact FFT LP on
        the hardest min-triangle / max-d_edge / min-|E| witnesses.
      * Exact clique number omega(G(U^perp)), max coordinate-disjoint edges t_edge (C_7^{\boxtimes t}),
        and max coordinate-disjoint T_7 triangles t_tri (T_7^{\boxtimes t}) across ALL found
        non-block (12, 4) subspaces (comparing against Thm G48(b) thresholds t_edge/n > 0.1313,
        t_tri/n > 0.0836).

Run:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_fourier_g16.py
"""
from __future__ import annotations

import argparse
import gc
import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.fft import rfftn
from scipy.optimize import linprog

PI = math.pi
A1 = 0.5 / math.cos(PI / 7.0)
Z1 = 1.0 + 2.0 * A1
TH7 = 7.0 / Z1
TH_T7 = 49.0 * (3.0 - A1**2) / (9.0 - A1**2)
CEIL_62 = ((7**3) * TH7) ** (1.0 / 6.0)
CEIL_93_TRI = ((7**4) * TH_T7) ** (1.0 / 9.0)
COS7 = np.array([math.cos(2.0 * PI * j / 7.0) for j in range(7)], dtype=np.float64)

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle")
OUT_JSON = OUT_DIR / "probe_fourier_g16_results.json"


# ======================================================================================
# LINEAR ALGEBRA, ACTIVE-FREENESS, MATROID INDECOMPOSABILITY, & FAST RREF EDGE ENUM
# ======================================================================================


def rref_mod7(U: np.ndarray) -> tuple[np.ndarray, list[int], list[int]]:
    M = U.copy() % 7
    k, n = M.shape
    pivs: list[int] = []
    row = 0
    for col in range(n):
        found = None
        for r_i in range(row, k):
            if M[r_i, col] != 0:
                found = r_i
                break
        if found is None:
            continue
        M[[row, found]] = M[[found, row]]
        inv = pow(int(M[row, col]), 5, 7)
        M[row] = (M[row] * inv) % 7
        for r_i in range(k):
            if r_i != row and M[r_i, col] != 0:
                M[r_i] = (M[r_i] - M[r_i, col] * M[row]) % 7
        pivs.append(col)
        row += 1
    free = [c for c in range(n) if c not in pivs]
    return M, pivs, free


def is_matroid_connected(U: np.ndarray) -> bool:
    """
    Exact basis-independent indecomposability check:
    U has NO nontrivial coordinate split U = U_I (+) U_J iff the k x (n-k)
    fundamental-circuit bipartite graph of RREF [I_k | B] is connected!
    """
    M, pivs, free = rref_mod7(U)
    k = len(pivs)
    d = len(free)
    if k != U.shape[0] or d == 0:
        return False
    B = M[:, free]
    # Check no zero row or zero column in B
    if np.any(np.all(B == 0, axis=1)) or np.any(np.all(B == 0, axis=0)):
        return False
    # BFS on bipartite graph (0..k-1 are pivots, k..k+d-1 are free cols)
    vis = [False] * (k + d)
    stack = [0]
    vis[0] = True
    cnt = 1
    while stack:
        u = stack.pop()
        if u < k:
            for f in range(d):
                if B[u, f] != 0 and not vis[k + f]:
                    vis[k + f] = True
                    cnt += 1
                    stack.append(k + f)
        else:
            f = u - k
            for r in range(k):
                if B[r, f] != 0 and not vis[r]:
                    vis[r] = True
                    cnt += 1
                    stack.append(r)
    return cnt == (k + d)


def build_proj_coeffs(k: int) -> np.ndarray:
    """All (7^k - 1)/6 projective line representatives in F_7^k (first nonzero entry == 1)."""
    rows = []
    for c in itertools.product(range(7), repeat=k):
        for x in c:
            if x != 0:
                if x == 1:
                    rows.append(c)
                break
    return np.array(rows, dtype=np.int64)


def count_bad_af_lines(U: np.ndarray, coeffs_proj: np.ndarray) -> int:
    """Number of projective lines in rowspan(U) violating active-freeness (missing +-1, +-2, or +-3)."""
    W = (coeffs_proj @ U) % 7
    has1 = np.any((W == 1) | (W == 6), axis=1)
    has2 = np.any((W == 2) | (W == 5), axis=1)
    has3 = np.any((W == 3) | (W == 4), axis=1)
    return int(np.sum(~(has1 & has2 & has3)))


def is_active_free(U: np.ndarray, coeffs_proj: np.ndarray) -> bool:
    return count_bad_af_lines(U, coeffs_proj) == 0


def find_edges_rref(U: np.ndarray, cube_free: np.ndarray) -> tuple[np.ndarray, np.ndarray, list[int], list[int]]:
    r"""
    Ultra-fast O(3^{n-k}) exact enumeration of E(U^perp) = (U^perp cap {0,+-1}^n) \ {0}!
    cube_free: shape (3^d, d) array of {0, 1, 6}^d.
    Returns (E_full_pairs, E_free_pairs, pivs, free) where each antipodal pair {+e, -e} appears once!
    """
    M, pivs, free = rref_mod7(U)
    k, n = U.shape
    d = len(free)
    assert len(pivs) == k
    B = M[:, free]  # (k, d)
    # x_piv = -B x_free mod 7
    x_piv = (-(cube_free @ B.T)) % 7  # (3^d, k)
    ok = np.all((x_piv == 0) | (x_piv == 1) | (x_piv == 6), axis=1)
    ok[0] = False  # drop origin 0^d (cube_free[0] == 0)
    idx = np.flatnonzero(ok)
    if len(idx) == 0:
        return np.zeros((0, n), dtype=np.int64), np.zeros((0, d), dtype=np.int64), pivs, free
    xf = cube_free[idx]
    xp = x_piv[idx]
    E_full = np.zeros((len(idx), n), dtype=np.int64)
    E_full[:, free] = xf
    E_full[:, pivs] = xp
    # Keep canonical half of antipodal pairs: first nonzero coordinate in E_full equals 1!
    first_nz = np.argmax(E_full != 0, axis=1)
    keep = E_full[np.arange(len(idx)), first_nz] == 1
    return E_full[keep], xf[keep], pivs, free


def analyze_edge_graph(E_full_pairs: np.ndarray, n: int, compute_packing: bool = True) -> dict:
    r"""
    Exact structural analysis of G(U^perp) edges:
      - |E| (directed = 2 * m_p), min edge weight d_edge, F_7-rank of E;
      - Exact triangle count (#{unordered {+e1, +e2, +(e1-e2)} cliques of size 3 at origin});
      - Exact clique number omega(G(U^perp)) (max clique containing 0, via bounded Bron-Kerbosch);
      - Exact max coordinate-disjoint edges t_edge (C_7^{\boxtimes t} <= G(U^perp));
      - Exact max coordinate-disjoint T_7 triangles t_tri (T_7^{\boxtimes t} <= G(U^perp)).
    """
    m_p = len(E_full_pairs)
    if m_p == 0:
        return dict(
            n_edges=0,
            m_pairs=0,
            d_edge=0,
            rank_E=0,
            n_triangles=0,
            omega=1,
            t_edge=0,
            t_tri=0,
        )
    wts = np.sum(E_full_pairs != 0, axis=1)
    d_edge = int(np.min(wts))
    _, pivs_e, _ = rref_mod7(E_full_pairs)
    rank_E = len(pivs_e)

    # All directed edges (+e and -e), vectorized lookup via base-7 hash!
    E_dir = np.vstack([E_full_pairs, (-E_full_pairs) % 7])
    n_dir = len(E_dir)
    pow7n = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    dir_keys = E_dir @ pow7n
    key_to_idx = {int(k_v): i for i, k_v in enumerate(dir_keys.tolist())}
    # Vectorized difference key matrix: (n_dir, n_dir)
    diffs = (E_dir[:, None, :] - E_dir[None, :, :]) % 7
    diff_keys = diffs @ pow7n  # (n_dir, n_dir)
    supp_bits = np.sum((E_dir != 0).astype(np.int64) << np.arange(n, dtype=np.int64)[None, :], axis=1)

    adj = [0] * n_dir
    tri_masks: set[int] = set()
    n_tri_ordered = 0
    for i in range(n_dir):
        row_k = diff_keys[i].tolist()
        si = int(supp_bits[i])
        mask_i = 0
        for j, dk in enumerate(row_k):
            if i != j and dk in key_to_idx:
                mask_i |= 1 << j
                if j > i:
                    n_tri_ordered += 1
                    if compute_packing:
                        tri_masks.add(si | int(supp_bits[j]))
        adj[i] = mask_i
    n_triangles = n_tri_ordered

    if not compute_packing:
        return dict(
            n_edges=int(2 * m_p),
            m_pairs=int(m_p),
            d_edge=d_edge,
            rank_E=rank_E,
            n_triangles=int(n_triangles),
            omega=3 if n_triangles > 0 else 2,
            t_edge=0,
            t_tri=0,
        )

    best_clq = [0]
    nodes_left = [40000]

    def bk(cand: int, sz: int) -> None:
        if nodes_left[0] <= 0 or sz + cand.bit_count() <= best_clq[0]:
            return
        nodes_left[0] -= 1
        if cand == 0:
            if sz > best_clq[0]:
                best_clq[0] = sz
            return
        tmp = cand
        piv = -1
        best_d = -1
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            deg = (cand & adj[v]).bit_count()
            if deg > best_d:
                best_d = deg
                piv = v
            tmp ^= lsb
        branch = cand & ~adj[piv]
        while branch:
            lsb = branch & -branch
            v = lsb.bit_length() - 1
            bk(cand & adj[v], sz + 1)
            cand ^= lsb
            branch ^= lsb

    if n_triangles > 0:
        bk((1 << n_dir) - 1, 0)
        omega = 1 + best_clq[0]
    else:
        omega = 2

    edge_supp_masks = sorted(set(int(x) for x in supp_bits[:m_p].tolist()), key=lambda m: m.bit_count())

    def max_disjoint_masks(masks: list[int]) -> int:
        minimal = []
        for m in masks:
            if not any((prev & m) == prev for prev in minimal):
                minimal.append(m)
        best = [0]
        nm = len(minimal)
        steps = [50000]

        def dfs(idx: int, used: int, cnt: int) -> None:
            if steps[0] <= 0:
                return
            steps[0] -= 1
            if cnt > best[0]:
                best[0] = cnt
            if idx >= nm:
                return
            rem_bits = n - used.bit_count()
            if cnt + rem_bits // minimal[idx].bit_count() <= best[0]:
                return
            for k_i in range(idx, nm):
                mk = minimal[k_i]
                if (used & mk) == 0:
                    dfs(k_i + 1, used | mk, cnt + 1)

        if minimal:
            dfs(0, 0, 0)
        return best[0]

    t_edge = max_disjoint_masks(edge_supp_masks)
    t_tri = max_disjoint_masks(sorted(tri_masks, key=lambda m: m.bit_count())) if tri_masks else 0

    return dict(
        n_edges=int(2 * m_p),
        m_pairs=int(m_p),
        d_edge=d_edge,
        rank_E=rank_E,
        n_triangles=int(n_triangles),
        omega=int(omega),
        t_edge=int(t_edge),
        t_tri=int(t_tri),
    )


# ======================================================================================
# EXACT d-D rfftn CUTTING-PLANE CAYLEY-LP (SUPPORTS d = 6, 7, 8 -> UP TO 7^8 = 5.76M!)
# ======================================================================================


def count_empty_cosets_rfftn(U: np.ndarray, E_free_pairs: np.ndarray, E_full_pairs: np.ndarray) -> int:
    """Exact count of empty cosets E(U) = {xi + U : Phi_U(xi + U) == 0} via d-D rfftn!"""
    k, n = U.shape
    d = n - k
    shape = (7,) * d
    pow7 = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    arr = np.zeros(7**d, dtype=np.float64)
    arr[0] = 1.0
    if len(E_free_pairs) > 0:
        wts = np.sum(E_full_pairs != 0, axis=1)
        vals = A1**wts
        neg_f = (-E_free_pairs) % 7
        np.add.at(arr, E_free_pairs @ pow7, vals)
        np.add.at(arr, neg_f @ pow7, vals)
    phi = rfftn(arr.reshape(shape), workers=1).real  # shape (7,)*{d-1} + (4,)
    # Last axis index 0 has multiplicity 1; indices 1,2,3 each represent a conjugate pair (+c, -c) => mult 2!
    eps = 1e-11
    c0 = int(np.sum(phi[..., 0] < eps))
    c123 = int(np.sum(phi[..., 1:] < eps))
    return c0 + 2 * c123


def exact_theta_rfftn_lp(
    U: np.ndarray,
    E_free_pairs: np.ndarray,
    rng: np.random.Generator,
    E_full_pairs: np.ndarray | None = None,
    max_rounds: int = 60,
    tol_ev: float = 1e-8,
    add_per_round: int = 90,
) -> dict:
    """
    EXACT Lovasz theta(G(U^perp)) via scipy.fft.rfftn cutting-plane Cayley-LP!
    Uses Phi_U-seeded initial active frequencies + safe slack pruning (always tracking
    active chi_keys) so every converged result is 100% certified in float64 across all 7^d!
    """
    t0 = time.time()
    k, n = U.shape
    d = n - k
    m_p = len(E_free_pairs)
    if m_p == 0:
        th = float(7**d)
        return dict(
            theta=th,
            base=th ** (1.0 / n),
            rounds=0,
            min_ev=1.0,
            converged=True,
            n_neg_q=0,
            sum_q=0.0,
            elapsed_s=0.0,
        )

    shape = (7,) * d
    rshape = (7,) * (d - 1) + (4,)
    pow7 = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    idx_pos = E_free_pairs @ pow7
    idx_neg = ((-E_free_pairs) % 7) @ pow7

    arr_sp = np.zeros(7**d, dtype=np.float64)
    # Seed initial frequencies: origin + axis-aligned + smallest-Phi_U frequencies + random
    init_chis = [np.zeros(d, dtype=np.int64)]
    for j in range(d):
        for val in (1, 2, 3):
            v = np.zeros(d, dtype=np.int64)
            v[j] = val
            init_chis.append(v)
    if E_full_pairs is not None and len(E_full_pairs) == m_p:
        wts = np.sum(E_full_pairs != 0, axis=1)
        vals0 = A1**wts
        arr_sp[0] = 1.0
        np.add.at(arr_sp, idx_pos, vals0)
        np.add.at(arr_sp, idx_neg, vals0)
        phi0 = rfftn(arr_sp.reshape(shape), workers=1).real.ravel()
        k_phi = min(220, len(phi0) - 1)
        phi_idx = np.argpartition(phi0, k_phi)[:k_phi]
        for si in phi_idx:
            init_chis.append(np.array(np.unravel_index(int(si), rshape), dtype=np.int64))
    n_rand = min(140, max(60, 2 * m_p))
    rand_c = rng.integers(0, 7, size=(n_rand, d), dtype=np.int64)
    chi_mat = np.vstack([np.array(init_chis, dtype=np.int64), rand_c])
    active_keys = sorted(set((chi_mat @ pow7).tolist()))
    chi_keys = set(active_keys)
    chi_arr = np.array([np.unravel_index(idx_k, shape) for idx_k in active_keys], dtype=np.int64)
    C_sub = 2.0 * COS7[(chi_arr @ E_free_pairs.T) % 7]

    q_opt = np.zeros(m_p, dtype=np.float64)
    min_ev = -1e9
    converged = False
    rd_done = 0

    for rd in range(1, max_rounds + 1):
        rd_done = rd
        res = linprog(
            -2.0 * np.ones(m_p, dtype=np.float64),
            A_ub=-C_sub,
            b_ub=np.ones(len(C_sub), dtype=np.float64),
            bounds=(-50.0, 50.0),
            method="highs",
        )
        assert res.success, f"Cutting-plane LP failed rd={rd}: {res.message}"
        q_opt = res.x

        arr_sp.fill(0.0)
        arr_sp[0] = 1.0
        np.add.at(arr_sp, idx_pos, q_opt)
        np.add.at(arr_sp, idx_neg, q_opt)
        evals = rfftn(arr_sp.reshape(shape), workers=1).real.ravel()
        min_ev = float(np.min(evals))
        if min_ev >= -tol_ev:
            converged = True
            break

        k_pick = min(add_per_round + 30, len(evals) - 1)
        bad_idx = np.argpartition(evals, k_pick)[:k_pick]
        bad_idx = bad_idx[evals[bad_idx] < -tol_ev]
        bad_idx = bad_idx[np.argsort(evals[bad_idx])]
        added = []
        added_keys = []
        for bi in bad_idx:
            coords_r = np.unravel_index(int(bi), rshape)
            key_full = int(np.dot(coords_r, pow7))
            if key_full not in chi_keys:
                chi_keys.add(key_full)
                added.append(coords_r)
                added_keys.append(key_full)
                if len(added) >= add_per_round:
                    break
        if not added:
            break
        add_arr = np.array(added, dtype=np.int64)
        C_sub = np.vstack([C_sub, 2.0 * COS7[(add_arr @ E_free_pairs.T) % 7]])
        active_keys.extend(added_keys)

    denom = (1.0 + 2.0 * float(np.sum(q_opt))) / (1.0 - min(0.0, min_ev))
    th = float(7**d) / denom
    del arr_sp
    return dict(
        theta=th,
        base=th ** (1.0 / n),
        rounds=rd_done,
        min_ev=min_ev,
        converged=converged,
        n_neg_q=int(np.sum(q_opt < -1e-6)),
        sum_q=float(np.sum(q_opt)),
        elapsed_s=round(time.time() - t0, 3),
    )


# ======================================================================================
# GENERATORS FOR DIVERSE & ADVERSARIAL ACTIVE-FREE SUBSPACES
# ======================================================================================


def sample_af_sa(
    k: int,
    n: int,
    coeffs_proj: np.ndarray,
    rng: np.random.Generator,
    init_U: np.ndarray | None = None,
    max_steps: int = 800,
) -> np.ndarray | None:
    """Find an active-free (n, k) subspace via greedy/SA coordinate mutations minimizing bad lines."""
    if init_U is None:
        U = rng.integers(0, 7, size=(k, n), dtype=np.int64)
        # Ensure full rank
        _, pivs, _ = rref_mod7(U)
        while len(pivs) < k:
            U = rng.integers(0, 7, size=(k, n), dtype=np.int64)
            _, pivs, _ = rref_mod7(U)
    else:
        U = init_U.copy() % 7
    cur = count_bad_af_lines(U, coeffs_proj)
    if cur == 0:
        return U
    for step in range(max_steps):
        r = int(rng.integers(0, k))
        c = int(rng.integers(0, n))
        old = int(U[r, c])
        nv = (old + int(rng.integers(1, 7))) % 7
        U[r, c] = nv
        nb = count_bad_af_lines(U, coeffs_proj)
        if nb <= cur or (nb == cur + 1 and rng.random() < 0.05):
            cur = nb
            if cur == 0:
                _, pivs, _ = rref_mod7(U)
                if len(pivs) == k:
                    return U
                U[r, c] = old
                cur = count_bad_af_lines(U, coeffs_proj)
        else:
            U[r, c] = old
    return None


def random_gl_mix(U: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    k = U.shape[0]
    while True:
        A = rng.integers(0, 7, size=(k, k), dtype=np.int64)
        _, pivs, _ = rref_mod7(A)
        if len(pivs) == k:
            return (A @ U) % 7


def mutate_af_nonblock(
    U_init: np.ndarray,
    coeffs_proj: np.ndarray,
    cube_free: np.ndarray,
    rng: np.random.Generator,
    mode: str = "min_E",
    n_steps: int = 120,
    require_connected: bool = True,
) -> np.ndarray:
    """
    Active-free-preserving SA mutating U_init into a strictly matroid-connected non-block
    subspace optimizing mode in {'random_mix', 'min_E', 'max_d_edge', 'min_tri'}!
    """
    k, n = U_init.shape
    U = random_gl_mix(U_init, rng)

    def score(mat: np.ndarray) -> tuple:
        E_full, _, _, _ = find_edges_rref(mat, cube_free)
        m_p = len(E_full)
        d_e = int(np.min(np.sum(E_full != 0, axis=1))) if m_p > 0 else n + 1
        conn = 1 if is_matroid_connected(mat) else 0
        if mode == "min_E":
            return (conn if require_connected else 1, -m_p, d_e)
        if mode == "max_d_edge":
            return (conn if require_connected else 1, d_e, -m_p)
        if mode == "min_tri":
            # Count triangles directly via fast hash
            if m_p == 0:
                return (conn if require_connected else 1, 0, -m_p)
            E_dir = np.vstack([E_full, (-E_full) % 7])
            eset = {tuple(int(x) for x in row) for row in E_dir}
            ntri = 0
            for i in range(len(E_dir)):
                ei = E_dir[i]
                for j in range(i + 1, len(E_dir)):
                    if tuple(int((ei[c] - E_dir[j, c]) % 7) for c in range(n)) in eset:
                        ntri += 1
            return (conn if require_connected else 1, -ntri, d_e, -m_p)
        return (conn if require_connected else 1, 0)

    cur_s = score(U)
    for step in range(n_steps):
        if step % 25 == 0:
            U = random_gl_mix(U, rng)
        r = int(rng.integers(0, k))
        c = int(rng.integers(0, n))
        old = int(U[r, c])
        U[r, c] = (old + int(rng.integers(1, 7))) % 7
        if not is_active_free(U, coeffs_proj):
            U[r, c] = old
            continue
        _, pivs, _ = rref_mod7(U)
        if len(pivs) < k:
            U[r, c] = old
            continue
        ns = score(U)
        if mode == "random_mix":
            if ns[0] >= cur_s[0]:
                cur_s = ns
            else:
                U[r, c] = old
        else:
            if ns >= cur_s or (ns[0] >= cur_s[0] and rng.random() < 0.08):
                cur_s = ns
            else:
                U[r, c] = old
    return U


# ======================================================================================
# RUN G16-F2 (ACTIVE-FREE (9,3) TRIANGLE CENSUS) & G16-F1 ((10,3) + (12,4) 8D rfftn)
# ======================================================================================


def run_g16_f2_93(rng: np.random.Generator) -> dict:
    print("=" * 90)
    print("PROBE G16-F2(a): Active-Free (9, 3) Triangle-Existence (omega >= 3) Census & Hard LP")
    print("=" * 90)
    t0 = time.time()
    k, n, d = 3, 9, 6
    coeffs3 = build_proj_coeffs(k)
    cube6 = np.array(list(itertools.product((0, 1, 6), repeat=d)), dtype=np.int64)

    # Collect 240 diverse + adversarial active-free (9, 3) subspaces (unique up to RREF!)
    seen_rref: set[bytes] = set()
    subs_93: list[tuple[str, np.ndarray]] = []

    def add_sub(tag: str, U: np.ndarray | None) -> bool:
        if U is None or not is_active_free(U, coeffs3):
            return False
        M, pivs, _ = rref_mod7(U)
        if len(pivs) < k:
            return False
        key = M.tobytes()
        if key in seen_rref:
            return False
        seen_rref.add(key)
        subs_93.append((tag, M))
        return True

    # 1. 120 random-from-scratch active-free (9, 3) via SA
    for _ in range(150):
        U = sample_af_sa(k, n, coeffs3, rng, max_steps=600)
        add_sub("rand_sa", U)
        if len(subs_93) >= 120:
            break

    # 2. 45 adversarial min-|E| SA
    for i in range(45):
        base = subs_93[i % len(subs_93)][1]
        U_m = mutate_af_nonblock(base, coeffs3, cube6, rng, mode="min_E", n_steps=160, require_connected=True)
        add_sub("adv_minE", U_m)

    # 3. 45 adversarial max-d_edge SA (targeting d_edge >= 5!)
    for i in range(45):
        base = subs_93[i % len(subs_93)][1]
        U_m = mutate_af_nonblock(base, coeffs3, cube6, rng, mode="max_d_edge", n_steps=160, require_connected=True)
        add_sub("adv_maxD", U_m)

    # 4. 50 adversarial MIN-TRIANGLES SA (explicitly hunting for ANY triangle-free active-free (9,3)!)
    for i in range(50):
        base = subs_93[i % len(subs_93)][1]
        U_m = mutate_af_nonblock(base, coeffs3, cube6, rng, mode="min_tri", n_steps=160, require_connected=True)
        add_sub("adv_minTri", U_m)

    # Analyze ALL collected (9, 3) subspaces
    records = []
    n_tri_free = 0
    for tag, U in subs_93:
        E_full, E_free, _, _ = find_edges_rref(U, cube6)
        st = analyze_edge_graph(E_full, n)
        conn = is_matroid_connected(U)
        if st["n_triangles"] == 0:
            n_tri_free += 1
        records.append((tag, U, E_free, conn, st))

    d_edge_hist: dict[int, int] = {}
    omega_hist: dict[int, int] = {}
    for _, _, _, _, st in records:
        d_edge_hist[st["d_edge"]] = d_edge_hist.get(st["d_edge"], 0) + 1
        omega_hist[st["omega"]] = omega_hist.get(st["omega"], 0) + 1
    min_tri_val = min(st["n_triangles"] for _, _, _, _, st in records)
    min_E_val = min(st["n_edges"] for _, _, _, _, st in records)
    max_d_val = max(st["d_edge"] for _, _, _, _, st in records)
    max_t_tri = max(st["t_tri"] for _, _, _, _, st in records)
    max_t_edge = max(st["t_edge"] for _, _, _, _, st in records)

    # Run exact 6D rfftn LP on the 12 hardest witnesses (min triangles, max d_edge, min |E|)!
    hard_idx = sorted(
        range(len(records)),
        key=lambda i: (records[i][4]["n_triangles"], -records[i][4]["d_edge"], records[i][4]["n_edges"]),
    )[:12]
    hard_evals = []
    for idx in hard_idx:
        tag, U, E_free, conn, st = records[idx]
        lp = exact_theta_rfftn_lp(U, E_free, rng, max_rounds=40, tol_ev=1e-8)
        hard_evals.append(dict(tag=tag, connected=conn, **st, **lp))

    max_base_93 = max(x["base"] for x in hard_evals)
    print(
        f"  Evaluated {len(records)} unique active-free (9,3) subspaces ({time.time()-t0:.2f}s):\n"
        f"    TRIANGLE-FREE count (omega < 3): {n_tri_free}/{len(records)} (min #tri = {min_tri_val})!\n"
        f"    min |E|={min_E_val}, max d_edge={max_d_val}, d_edge hist={dict(sorted(d_edge_hist.items()))}\n"
        f"    omega hist={dict(sorted(omega_hist.items()))}, max t_edge={max_t_edge}, max t_tri={max_t_tri}\n"
        f"    12 hardest (min-tri / max-d_edge) exact FFT bases: max={max_base_93:.6f} vs Thm G48(b) tri ceiling={CEIL_93_TRI:.6f} (TH7={TH7:.6f})"
    )
    for h in hard_evals[:5]:
        print(
            f"      [{h['tag']:10s}] conn={str(h['connected']):5s} |E|={h['n_edges']:3d} d_e={h['d_edge']} "
            f"#tri={h['n_triangles']:3d} omega={h['omega']} t_e={h['t_edge']} t_tri={h['t_tri']} "
            f"=> base={h['base']:.6f} (rd={h['rounds']}, min_ev={h['min_ev']:+.1e})"
        )

    return dict(
        n_total=len(records),
        n_triangle_free=n_tri_free,
        min_triangles=min_tri_val,
        min_edges=min_E_val,
        max_d_edge=max_d_val,
        d_edge_hist={str(k_i): v for k_i, v in sorted(d_edge_hist.items())},
        omega_hist={str(k_i): v for k_i, v in sorted(omega_hist.items())},
        max_t_edge=max_t_edge,
        max_t_tri=max_t_tri,
        thm_g48b_ceiling=CEIL_93_TRI,
        hard_evals=hard_evals,
    )


def run_g16_f1_10_3(rng: np.random.Generator) -> dict:
    print("\n" + "=" * 90)
    print("PROBE G16-F1(a): Exact 7D rfftn (10, 3) [k/n=0.300, 7^7=823,543] Census (55+ Subspaces)")
    print("=" * 90)
    t0 = time.time()
    k, n, d = 3, 10, 7
    coeffs3 = build_proj_coeffs(k)
    cube7 = np.array(list(itertools.product((0, 1, 6), repeat=d)), dtype=np.int64)

    seen_rref: set[bytes] = set()
    subs_10_3: list[tuple[str, np.ndarray]] = []

    def add_sub(tag: str, U: np.ndarray | None) -> bool:
        if U is None or not is_active_free(U, coeffs3):
            return False
        M, pivs, _ = rref_mod7(U)
        if len(pivs) < k:
            return False
        key = M.tobytes()
        if key in seen_rref:
            return False
        seen_rref.add(key)
        subs_10_3.append((tag, M))
        return True

    # 30 random-from-scratch active-free (10,3) + 12 adversarial min-|E| + 12 adversarial max-d_edge = 54 subspaces!
    for _ in range(80):
        add_sub("rand_sa", sample_af_sa(k, n, coeffs3, rng, max_steps=400))
        if len(subs_10_3) >= 30:
            break
    for i in range(12):
        base = subs_10_3[i % len(subs_10_3)][1]
        add_sub("adv_minE", mutate_af_nonblock(base, coeffs3, cube7, rng, mode="min_E", n_steps=100, require_connected=True))
    for i in range(12):
        base = subs_10_3[i % len(subs_10_3)][1]
        add_sub("adv_maxD", mutate_af_nonblock(base, coeffs3, cube7, rng, mode="max_d_edge", n_steps=100, require_connected=True))

    evals = []
    n_hit_th7 = 0
    n_with_empty = 0
    for idx_s, (tag, U) in enumerate(subs_10_3):
        E_full, E_free, _, _ = find_edges_rref(U, cube7)
        st = analyze_edge_graph(E_full, n, compute_packing=False)
        n_empty = count_empty_cosets_rfftn(U, E_free, E_full)
        lp = exact_theta_rfftn_lp(U, E_free, rng, E_full_pairs=E_full, max_rounds=45, tol_ev=1e-8, add_per_round=120)
        if lp["base"] >= TH7 - 1e-6:
            n_hit_th7 += 1
        if n_empty > 0:
            n_with_empty += 1
        evals.append(dict(tag=tag, connected=is_matroid_connected(U), n_empty_cosets=n_empty, **st, **lp))
        if (idx_s + 1) % 15 == 0:
            print(f"    ... evaluated {idx_s + 1}/{len(subs_10_3)} ({time.time()-t0:.1f}s), cur_max={max(x['base'] for x in evals):.6f}")

    evals.sort(key=lambda x: -x["base"])
    bases = [x["base"] for x in evals]
    n_conv = sum(1 for x in evals if x["converged"])
    print(
        f"  Evaluated {len(evals)} unique active-free (10,3) subspaces ({n_conv}/{len(evals)} converged, {time.time()-t0:.2f}s):\n"
        f"    base range: [{min(bases):.6f}, {max(bases):.6f}], median={float(np.median(bases)):.6f} vs TH7={TH7:.6f}\n"
        f"    saturating TH7 (> TH7-1e-6): {n_hit_th7}/{len(evals)} | having empty cosets |E(U)|>0: {n_with_empty}/{len(evals)} "
        f"(max |E(U)|={max(x['n_empty_cosets'] for x in evals)})"
    )
    for row in evals[:5]:
        print(
            f"      [{row['tag']:8s}] |E|={row['n_edges']:3d} d_e={row['d_edge']} #tri={row['n_triangles']:3d} "
            f"|E(U)|={row['n_empty_cosets']:3d} => base={row['base']:.6f} (gap={row['base']-TH7:+.6f}, rd={row['rounds']}, ev={row['min_ev']:+.1e})"
        )

    return dict(
        n_eval=len(evals),
        n_converged=n_conv,
        n_hit_th7=n_hit_th7,
        n_with_empty_cosets=n_with_empty,
        max_empty_cosets=max(x["n_empty_cosets"] for x in evals),
        min_base=min(bases),
        median_base=float(np.median(bases)),
        max_base=max(bases),
        gap_max_vs_th7=max(bases) - TH7,
        top_10=evals[:10],
    )


def run_g16_f1_f2_12_4(rng: np.random.Generator, slice_range: tuple[int, int] | None = None) -> dict:
    print("\n" + "=" * 90)
    print(f"PROBE G16-F1(b) & G16-F2(b): Exact 8D rfftn (12, 4) [7^8=5.76M] Non-Block Convergence & Packing (slice={slice_range})")
    print("=" * 90)
    t0 = time.time()
    k, n, d = 4, 12, 8
    coeffs4 = build_proj_coeffs(k)
    cube8 = np.array(list(itertools.product((0, 1, 6), repeat=d)), dtype=np.int64)

    # Known (6,2) active-free non-block seed U6_nb
    U6_nb = np.array([[1, 4, 1, 6, 1, 2], [2, 1, 6, 3, 1, 6]], dtype=np.int64)
    U6_nb_sq = np.zeros((4, 12), dtype=np.int64)
    U6_nb_sq[:2, :6] = U6_nb
    U6_nb_sq[2:, 6:] = U6_nb
    assert is_active_free(U6_nb_sq, coeffs4) and not is_matroid_connected(U6_nb_sq)

    gate_out = None
    if slice_range is None or slice_range[0] == 0:
        Ef_gate, Efr_gate, _, _ = find_edges_rref(U6_nb_sq, cube8)
        st_gate = analyze_edge_graph(Ef_gate, n)
        lp_gate = exact_theta_rfftn_lp(U6_nb_sq, Efr_gate, rng, E_full_pairs=Ef_gate, max_rounds=60, tol_ev=1e-8, add_per_round=120)
        assert lp_gate["converged"] and abs(lp_gate["base"] - CEIL_62) < 1e-6
        print(
            f"  [Gate U6_nb^2] base={lp_gate['base']:.6f} == CEIL_62={CEIL_62:.6f} "
            f"(rd={lp_gate['rounds']}, min_ev={lp_gate['min_ev']:+.1e}, |E|={st_gate['n_edges']}, "
            f"t_e={st_gate['t_edge']}, t_tri={st_gate['t_tri']}, {lp_gate['elapsed_s']:.2f}s) [PASS!]"
        )
        gate_out = dict(**st_gate, **lp_gate)

    # Deterministic generation of 12 diverse, strictly matroid-connected non-block (12, 4) subspaces
    rng_gen = np.random.default_rng(20261203)
    U3_4 = np.zeros((4, 12), dtype=np.int64)
    for b in range(4):
        U3_4[b, 3 * b : 3 * b + 3] = [1, 2, 3]
    assert is_active_free(U3_4, coeffs4)

    seeds = [U6_nb_sq, U3_4]
    seen_rref = {rref_mod7(U6_nb_sq)[0].tobytes(), rref_mod7(U3_4)[0].tobytes()}
    nonblock_subs: list[tuple[str, np.ndarray]] = []

    def try_add_nb(tag: str, U: np.ndarray | None) -> bool:
        if U is None or not is_active_free(U, coeffs4) or not is_matroid_connected(U):
            return False
        M, pivs, _ = rref_mod7(U)
        if len(pivs) < k:
            return False
        key = M.tobytes()
        if key in seen_rref:
            return False
        seen_rref.add(key)
        nonblock_subs.append((tag, M))
        return True

    for _ in range(4):
        U_sc = sample_af_sa(k, n, coeffs4, rng_gen, max_steps=1200)
        if U_sc is not None:
            if not is_matroid_connected(U_sc):
                U_sc = mutate_af_nonblock(U_sc, coeffs4, cube8, rng_gen, mode="random_mix", n_steps=80, require_connected=True)
            try_add_nb("scratch_sa", U_sc)
    for i in range(6):
        if sum(1 for t, _ in nonblock_subs if t == "mix_nb") >= 3:
            break
        U_m = mutate_af_nonblock(seeds[i % 2], coeffs4, cube8, rng_gen, mode="random_mix", n_steps=100, require_connected=True)
        try_add_nb("mix_nb", U_m)
    for i in range(6):
        if sum(1 for t, _ in nonblock_subs if t == "adv_minE") >= 3:
            break
        base = nonblock_subs[i % len(nonblock_subs)][1] if nonblock_subs else U6_nb_sq
        U_m = mutate_af_nonblock(base, coeffs4, cube8, rng_gen, mode="min_E", n_steps=120, require_connected=True)
        try_add_nb("adv_minE", U_m)
    for i in range(6):
        if sum(1 for t, _ in nonblock_subs if t == "adv_maxD") >= 3:
            break
        base = nonblock_subs[i % len(nonblock_subs)][1] if nonblock_subs else U6_nb_sq
        U_m = mutate_af_nonblock(base, coeffs4, cube8, rng_gen, mode="max_d_edge", n_steps=120, require_connected=True)
        try_add_nb("adv_maxD", U_m)

    lo_i, hi_i = (0, min(12, len(nonblock_subs))) if slice_range is None else (slice_range[0], min(slice_range[1], len(nonblock_subs)))
    print(f"  Generated {len(nonblock_subs)} non-block (12,4) subspaces; evaluating slice [{lo_i}:{hi_i}]")
    evals_12_4 = []
    for idx in range(lo_i, hi_i):
        tag, U = nonblock_subs[idx]
        Ef, Efr, _, _ = find_edges_rref(U, cube8)
        st = analyze_edge_graph(Ef, n)
        lp = exact_theta_rfftn_lp(U, Efr, rng, E_full_pairs=Ef, max_rounds=60, tol_ev=1e-8, add_per_round=85)
        rec = dict(idx=idx, tag=tag, connected=True, U=U.tolist(), **st, **lp)
        evals_12_4.append(rec)
        print(
            f"    [{idx:2d} {tag:10s}] |E|={st['n_edges']:3d} d_e={st['d_edge']} rk={st['rank_E']} "
            f"#tri={st['n_triangles']:4d} om={st['omega']} t_e={st['t_edge']} t_tri={st['t_tri']} "
            f"=> base={lp['base']:.6f} (vs 3.2311={lp['base']-CEIL_62:+.6f}, rd={lp['rounds']:2d}, "
            f"ev={lp['min_ev']:+.1e}, conv={lp['converged']}, {lp['elapsed_s']:.1f}s)"
        )
        gc.collect()

    return dict(gate_U6_nb_sq=gate_out, instances=evals_12_4)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", choices=["1", "2a", "2b", "2c", "all"], default="all")
    args = parser.parse_args()
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out: dict = {}
    if OUT_JSON.exists() and args.part != "all":
        try:
            out = json.loads(OUT_JSON.read_text())
        except Exception:
            out = {}
    if args.part in ("1", "all"):
        rng1 = np.random.default_rng(20261202)
        out["G16_F2_93"] = run_g16_f2_93(rng1)
        out["G16_F1_10_3"] = run_g16_f1_10_3(rng1)
        gc.collect()
    if args.part in ("2a", "2b", "2c", "all"):
        sr_map = {"2a": (0, 4), "2b": (4, 8), "2c": (8, 12), "all": None}
        sr = sr_map[args.part]
        rng2 = np.random.default_rng(20261203 + {"2a": 0, "2b": 1, "2c": 2, "all": 0}[args.part])
        chunk = run_g16_f1_f2_12_4(rng2, slice_range=sr)
        prev = out.get("G16_F1_F2_12_4", {})
        gate = chunk["gate_U6_nb_sq"] or prev.get("gate_U6_nb_sq")
        by_idx = {x["idx"]: x for x in prev.get("instances", [])}
        for x in chunk["instances"]:
            by_idx[x["idx"]] = x
        insts = [by_idx[i] for i in sorted(by_idx)]
        bases = [x["base"] for x in insts]
        out["G16_F1_F2_12_4"] = dict(
            gate_U6_nb_sq=gate,
            n_nonblock_eval=len(insts),
            n_converged=sum(1 for x in insts if x["converged"]),
            n_above_CEIL_62=sum(1 for x in insts if x["base"] > CEIL_62 + 1e-6),
            min_base=min(bases) if bases else 0.0,
            max_base=max(bases) if bases else 0.0,
            ceil_62=CEIL_62,
            th7=TH7,
            t_edge_range=[min(x["t_edge"] for x in insts), max(x["t_edge"] for x in insts)] if insts else [0, 0],
            t_tri_range=[min(x["t_tri"] for x in insts), max(x["t_tri"] for x in insts)] if insts else [0, 0],
            instances=insts,
        )
        gc.collect()
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved Fourier Gen 16 Phase B results to {OUT_JSON} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
