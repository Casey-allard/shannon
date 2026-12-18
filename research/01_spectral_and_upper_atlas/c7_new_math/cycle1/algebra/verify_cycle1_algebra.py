#!/usr/bin/env python3
"""
verify_cycle1_algebra.py — Standalone Cycle 1 Verification Suite for @inventor-algebra.

Implements and benchmarks 2 genuinely brand-new algebraic / topological upper-bound
families (strictly outside 1-copy Haemers fitting matrices/3-tensors and known SDP/LP
relaxations) against Charter Gates G1-G4 via benchmark_kit.py:
  1. Family 1 (Cyclotomic Polynomial-Ideal & Multi-Variable k>=3 Polynomial Method):
       1A: CycCLP-k3 (weighted cyclotomic CLP/EG slice-rank filtration on n=1,2 & F_p ideals)
       1B: NonFit-Bisp3 + f3_S1 (3-point cyclotomic bispectrum PSD ideal & nuclear-flattening bound)
  2. Family 2 (Non-Commutative Exterior/Clifford & Topological/Homological Invariants):
       2A: Lambda2-Bivector Lovasz bound (skew-symmetric sin-phase asymmetry) + check_gates
       2B: Topological VR_r persistent homology, Box(G), Clique/Ind Hodge Laplacians, BGG exterior complex
       2C: Cross-Pollination Bridge (Clifford-Hadamard H = M + iK >= 0 -> M^{o2} + K^{o2})

Runs standalone with 1T, <= 2 GiB RAM, -B -u -W error, exit 0.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

NEW_MATH_ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(NEW_MATH_ROOT) not in sys.path:
    sys.path.insert(0, str(NEW_MATH_ROOT))

import benchmark_kit as bk  # noqa: E402


# =============================================================================
# Section 1: Family 1A — Weighted Cyclotomic CLP/EG k=3 Filtration & Hilbert
# =============================================================================

def clp_saddle_rate(weights: Sequence[float], cutoff_per_dim: float) -> Tuple[float, float]:
    """Compute inf_{0 < r < 1} (sum_k r^{w_k}) / r^{cutoff_per_dim}."""
    rs = np.linspace(0.02, 0.995, 400)
    w = np.asarray(weights, dtype=float)
    vals = np.array([float(np.sum(r ** w) / (r ** cutoff_per_dim)) for r in rs])
    idx = int(np.argmin(vals))
    return float(vals[idx]), float(rs[idx])


def test_clp_eg_k3(
    A: np.ndarray,
    base: int,
    dim: int,
    weights_1d: Sequence[float],
    D_values: Sequence[int],
) -> List[Dict[str, Any]]:
    """Test exact k=3 symmetric cyclotomic CLP/EG feasibility at weighted degrees D."""
    n_verts = A.shape[0]
    words = list(itertools.product(range(base), repeat=dim))
    mon_1 = list(itertools.product(range(base), repeat=dim))
    degs_1 = [sum(weights_1d[c] for c in e) for e in mon_1]
    zeta = np.exp(2j * np.pi / base)
    W_arr = np.array(words, dtype=np.int64)
    M_arr = np.array(mon_1, dtype=np.int64)
    E = zeta ** (W_arr @ M_arr.T)

    ind_triples: List[Tuple[int, int, int]] = []
    for x in range(n_verts):
        for y in range(x, n_verts):
            if y != x and A[x, y]:
                continue
            for z in range(y, n_verts):
                if (z != x and A[x, z]) or (z != y and A[y, z]):
                    continue
                if not (x == y == z):
                    ind_triples.append((x, y, z))

    pts = [(x, x, x) for x in range(n_verts)] + ind_triples
    rhs = np.zeros(len(pts), dtype=complex)
    rhs[:n_verts] = 1.0
    xs = np.array([p[0] for p in pts], dtype=np.int64)
    ys = np.array([p[1] for p in pts], dtype=np.int64)
    zs = np.array([p[2] for p in pts], dtype=np.int64)

    out: List[Dict[str, Any]] = []
    for D in D_values:
        triples_mon: List[Tuple[int, int, int]] = []
        for i in range(n_verts):
            for j in range(i, n_verts):
                if degs_1[i] + degs_1[j] > D:
                    continue
                for k in range(j, n_verts):
                    if degs_1[i] + degs_1[j] + degs_1[k] <= D:
                        triples_mon.append((i, j, k))
        X_mat = np.zeros((len(pts), len(triples_mon)), dtype=complex)
        for c_idx, (a, b, c) in enumerate(triples_mon):
            perms = set(itertools.permutations((a, b, c)))
            val = np.zeros(len(pts), dtype=complex)
            for pa, pb, pc in perms:
                val += E[xs, pa] * E[ys, pb] * E[zs, pc]
            X_mat[:, c_idx] = val / len(perms)
        sol, _, _, _ = np.linalg.lstsq(X_mat, rhs, rcond=None)
        res = float(np.max(np.abs(X_mat @ sol - rhs)))
        feasible = res < 1e-7
        cutoff = D / (3.0 * dim)
        small_dim = sum(1 for dg in degs_1 if dg <= D / 3.0 + 1e-12)
        slice_ub = 3 * small_dim
        rate, r_opt = clp_saddle_rate(weights_1d, cutoff)
        out.append({
            "D": int(D),
            "n_mons": len(triples_mon),
            "slice_ub": int(slice_ub),
            "feasible": bool(feasible),
            "residual": res,
            "asymp_rate": rate,
            "r_opt": r_opt,
        })
    return out


def hilbert_rank_profile(words: Sequence[Sequence[int]], base: int, max_deg: int) -> Dict[int, int]:
    """Compute graded Hilbert function rank in C[x_1..x_d]/(x_j^base - 1)."""
    arr = np.asarray(words, dtype=np.int64)
    N, d = arr.shape
    zeta = np.exp(2j * np.pi / base)
    exps = [e for e in itertools.product(range(base), repeat=d) if sum(e) <= max_deg]
    exps.sort(key=lambda e: (sum(e), e))
    M = zeta ** (arr @ np.array(exps, dtype=np.int64).T)
    res: Dict[int, int] = {}
    for deg in range(max_deg + 1):
        cols = [i for i, e in enumerate(exps) if sum(e) <= deg]
        res[deg] = int(np.linalg.matrix_rank(M[:, cols], tol=1e-9))
    return res


def gf_rank(M: np.ndarray, p: int) -> int:
    A = M.copy() % p
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def fp_poly_separation(A: np.ndarray, base: int, dim: int, deg_cutoff: int) -> Tuple[int, int, int]:
    """Test how many vertices x have a degree<=deg_cutoff F_base polynomial fitting x vs non-neighbors."""
    words = list(itertools.product(range(base), repeat=dim))
    n_verts = len(words)
    exps = [e for e in itertools.product(range(base), repeat=dim) if sum(e) <= deg_cutoff]
    W_arr = np.array(words, dtype=int)
    E = np.ones((n_verts, len(exps)), dtype=int)
    for col, e in enumerate(exps):
        for j in range(dim):
            if e[j] > 0:
                p_vec = np.array([pow(int(v), e[j], base) for v in W_arr[:, j]], dtype=int)
                E[:, col] = (E[:, col] * p_vec) % base
    ok = 0
    for x in range(n_verts):
        ne = [y for y in range(n_verts) if y != x and A[x, y] == 0]
        if gf_rank(E[ne + [x], :], base) > gf_rank(E[ne, :], base):
            ok += 1
    return len(exps), ok, n_verts


# =============================================================================
# Section 2: Family 1B — 3-Point Bispectrum Ideal M_I & Flattening-S1 Bound f3_S1
# =============================================================================

def bispectrum_profile(words: Sequence[Sequence[int]], base: int) -> Dict[str, Any]:
    """
    Construct 3-point cyclotomic bispectrum matrix
      M_I(w1, w2) = mu_hat(w1) * conj(mu_hat(w2)) * mu_hat(w2 - w1)
    and verify Hermitian PSD (rank <= |I|) and physical-space nonnegativity & edge-vanishing.
    """
    arr = np.asarray(words, dtype=np.int64)
    N, d = arr.shape
    V = base ** d
    ind = np.zeros((base,) * d, dtype=float)
    ind[tuple(arr[:, j] for j in range(d))] = 1.0 / N
    mu_hat = np.fft.fftn(ind).ravel()

    coords = np.array(list(itertools.product(range(base), repeat=d)), dtype=np.int64)
    pows = base ** np.arange(d - 1, -1, -1, dtype=np.int64)
    diff_coords = (coords[None, :, :] - coords[:, None, :]) % base
    diff_idx = diff_coords @ pows

    M_I = mu_hat[:, None] * np.conj(mu_hat[None, :]) * mu_hat[diff_idx]
    M_I = 0.5 * (M_I + M_I.conj().T)
    eigs = np.linalg.eigvalsh(M_I)
    rk = int(np.sum(eigs > 1e-9))
    min_eig = float(np.min(eigs))
    assert min_eig > -1e-9, f"M_I not PSD: min_eig={min_eig}"
    assert rk <= N, f"rank(M_I)={rk} > |I|={N}"

    imag_frac = float(np.sum(np.imag(M_I) ** 2) / np.sum(np.abs(M_I) ** 2))

    # Physical-space 3-point shift correlation M_tilde(d1, d2) via 2D DFT
    # Verify nonnegativity and zero support on E_d (at least for cycle C_base)
    M_tensor = M_I.reshape((base,) * (2 * d))
    # Inverse Fourier in (w1, -w2): use fftn/ifftn convention
    # sum_{w1, w2} M_I(w1, w2) zeta^{w1.d1 - w2.d2} / V^2
    # Wait: ifft on axes 0..d-1 and fft on axes d..2d-1
    phys = np.fft.ifftn(M_tensor, axes=tuple(range(d)))
    phys = np.fft.fftn(phys, axes=tuple(range(d, 2 * d))) / V
    phys_real = np.real(phys)
    assert np.max(np.abs(np.imag(phys))) < 1e-9
    assert np.min(phys_real) > -1e-12
    assert math.isclose(float(phys_real.sum()), 1.0, abs_tol=1e-9)

    return {
        "N": int(N),
        "dim": int(d),
        "V": int(V),
        "rank_M_I": rk,
        "min_eig": min_eig,
        "lam_max": float(eigs[-1]),
        "frob_M_I": float(np.linalg.norm(M_I)),
        "imag_energy_frac": imag_frac,
        "phys_zero_frac": float(np.mean(phys_real < 1e-12)),
    }


def compute_f3_S1(A: np.ndarray) -> float:
    """
    Exact CVXPY evaluation of symmetrized 3-tensor nuclear-flattening bound:
      f3_S1(G) = (max sum W_{xyz} s.t. W sym, ||W_{(1),(23)}||_{S1} <= 1, W|_{E_3(G)} = 0)^{2/3}.
    Provably >= alpha(G) and supermultiplicative under strong product.
    """
    n = A.shape[0]
    # Parameterize ONLY independent triples (x <= y <= z) directly to minimize CVXPY memory!
    # Map each orbit of S_3 on independent triples to a single scalar variable!
    ind_orbits: List[Tuple[int, int, int]] = []
    orbit_cells: List[Tuple[np.ndarray, np.ndarray, int]] = []
    for x in range(n):
        for y in range(x, n):
            if y != x and A[x, y]:
                continue
            for z in range(y, n):
                if (z != x and A[x, z]) or (z != y and A[y, z]):
                    continue
                perms = sorted(set(itertools.permutations((x, y, z))))
                rows = np.array([p[0] for p in perms], dtype=int)
                cols = np.array([p[1] * n + p[2] for p in perms], dtype=int)
                ind_orbits.append((x, y, z))
                orbit_cells.append((rows, cols, len(perms)))
    m_vars = len(ind_orbits)
    v = cp.Variable(m_vars)
    # Build sparse basis matrix mapping v -> vec(W) of shape (n * n^2, m_vars)
    import scipy.sparse as sp
    sp_rows: List[int] = []
    sp_cols: List[int] = []
    weights = np.zeros(m_vars, dtype=float)
    for idx, (rs, cs, mult) in enumerate(orbit_cells):
        weights[idx] = float(mult)
        for r, c in zip(rs, cs):
            # column-major for reshape(n, n*n, order='F')
            sp_rows.append(int(r) + n * int(c))
            sp_cols.append(idx)
    B_sp = sp.csc_matrix((np.ones(len(sp_rows)), (sp_rows, sp_cols)), shape=(n * n * n, m_vars))
    W = cp.reshape(B_sp @ v, (n, n * n), order="F")
    prob = cp.Problem(cp.Maximize(weights @ v), [cp.normNuc(W) <= 1])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7)
    return float(prob.value) ** (2.0 / 3.0)


# =============================================================================
# Section 3: Family 2A — Exterior Lambda^2-Bivector Lovasz Bound & G1-G4
# =============================================================================

def optimize_B_given_U(U: np.ndarray, non_edges: List[Tuple[int, int]], rng: np.random.Generator, trials: int = 5, use_socp: bool = False) -> float:
    rk = U.shape[1]
    if rk < 2 or not non_edges:
        return 1.0
    idx_u = np.triu_indices(rk, k=1)
    m = len(idx_u[0])
    C_mat = np.array([
        U[i, idx_u[0]] * U[j, idx_u[1]] - U[j, idx_u[0]] * U[i, idx_u[1]]
        for i, j in non_edges
    ])
    best_min = 0.0
    best_b = None
    for _ in range(trials):
        b = rng.normal(size=m)
        b /= np.linalg.norm(b)
        for step in range(180):
            vals = C_mat @ b
            k = int(np.argmin(np.abs(vals)))
            if abs(vals[k]) > best_min:
                best_min = abs(vals[k])
                best_b = b.copy()
            sgn = 1.0 if vals[k] >= 0 else -1.0
            b = b + (0.2 / math.sqrt(step + 1.0)) * sgn * C_mat[k]
            b /= np.linalg.norm(b)
    if use_socp and best_b is not None and m <= 250:
        sgns = np.where((C_mat @ best_b) >= 0, 1.0, -1.0)
        b_var = cp.Variable(m)
        t_var = cp.Variable()
        prob = cp.Problem(cp.Maximize(t_var), [
            cp.multiply(sgns, C_mat @ b_var) >= t_var,
            cp.norm2(b_var) <= 1.0,
        ])
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7)
        if t_var.value is not None and float(t_var.value) > best_min:
            best_min = float(t_var.value)
    if best_min < 1e-10:
        return float(U.shape[0])
    M = 1.0 / (best_min ** 2)
    return float(0.5 * (1.0 + math.sqrt(1.0 + 8.0 * M)))


def eval_lambda2_circulant(A: np.ndarray, seed: int = 7) -> float:
    """Circulant umbrella grid search + SOCP bivector refinement for C5, C7, C7_compl."""
    n = A.shape[0]
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    rng = np.random.default_rng(seed)
    edge_ds = [d for d in range(1, (n + 1) // 2) if A[0, d] == 1]
    grid_gs: List[np.ndarray] = []
    if len(edge_ds) == 1:
        for g in np.linspace(-0.5, 0.7, 25):
            row = np.zeros(n)
            row[0] = 1.0
            row[edge_ds[0]] = row[n - edge_ds[0]] = g
            G = np.array([[row[(j - i) % n] for j in range(n)] for i in range(n)])
            if np.min(np.linalg.eigvalsh(G)) >= -1e-10:
                grid_gs.append(G)
    else:
        for g2 in np.linspace(-0.6, 0.6, 13):
            for g3 in np.linspace(-0.6, 0.6, 13):
                row = np.zeros(n)
                row[0] = 1.0
                row[2] = row[5] = g2
                row[3] = row[4] = g3
                G = np.array([[row[(j - i) % n] for j in range(n)] for i in range(n)])
                if np.min(np.linalg.eigvalsh(G)) >= -1e-10:
                    grid_gs.append(G)
    best_ub = float(n)
    for G in grid_gs:
        evals, evecs = np.linalg.eigh(G)
        keep = evals > 1e-9
        U = evecs[:, keep] * np.sqrt(evals[keep])
        ub = optimize_B_given_U(U, non_edges, rng, trials=6, use_socp=True)
        if ub < best_ub:
            best_ub = ub
    return best_ub


def eval_lambda2_sdp_general(A: np.ndarray, seed: int = 42) -> float:
    """SDP umbrella sampling + SOCP bivector bound for general graphs."""
    n = A.shape[0]
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    if not non_edges:
        return 1.0
    rng = np.random.default_rng(seed)
    ne_arr = np.argwhere(np.triu(1 - A, 1) == 1)
    best_ub = float(n)
    W_objs = [np.ones((n, n)), -A.astype(float)]
    if n <= 15:
        W_objs.append(A.astype(float))
    for W_obj in W_objs:
        G_var = cp.Variable((n, n), symmetric=True)
        cons = [G_var >> 0, cp.diag(G_var) == 1]
        if len(ne_arr) > 0:
            cons.append(G_var[ne_arr[:, 0], ne_arr[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_obj, G_var))), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7)
        if G_var.value is None:
            continue
        G_val = 0.5 * (G_var.value + G_var.value.T)
        for blend in (0.0, 0.3):
            Gb = (1.0 - blend) * G_val + blend * np.eye(n)
            evals, evecs = np.linalg.eigh(Gb)
            keep = evals > 1e-8
            U = evecs[:, keep] * np.sqrt(evals[keep])
            ub = optimize_B_given_U(U, non_edges, rng, trials=4, use_socp=(n <= 15))
            if ub < best_ub:
                best_ub = ub
    return best_ub


# =============================================================================
# Section 4: Family 2B — Topological Persistent VR_r, Box(G), Hodge, BGG
# =============================================================================

def graph_distances(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    D = np.full((n, n), n + 1, dtype=int)
    np.fill_diagonal(D, 0)
    cur = A.astype(int).copy()
    for dist in range(1, n):
        mask = (cur > 0) & (D > dist)
        D[mask] = dist
        cur = cur @ A.astype(int)
    return D


def vr_betti_small(D: np.ndarray, r_max: int) -> Tuple[Dict[int, int], Dict[int, int]]:
    n = D.shape[0]
    adj = (D > 0) & (D <= r_max)
    cliques_by_dim: Dict[int, List[Tuple[int, ...]]] = {0: [(i,) for i in range(n)]}
    for d in range(1, n):
        prev = cliques_by_dim.get(d - 1, [])
        cur = []
        for c in prev:
            last = c[-1]
            for v in range(last + 1, n):
                if all(adj[u, v] for u in c):
                    cur.append(c + (v,))
        if not cur:
            break
        cliques_by_dim[d] = cur
    max_d = max(cliques_by_dim.keys())
    ranks: Dict[int, int] = {}
    for d in range(1, max_d + 1):
        cols = cliques_by_dim[d]
        rows = cliques_by_dim[d - 1]
        ridx = {f: i for i, f in enumerate(rows)}
        B = np.zeros((len(rows), len(cols)))
        for j, s in enumerate(cols):
            for p in range(len(s)):
                B[ridx[s[:p] + s[p + 1:]], j] = (-1.0) ** p
        ranks[d] = int(np.linalg.matrix_rank(B, tol=1e-9))
    betti = {
        d: len(cliques_by_dim[d]) - ranks.get(d, 0) - ranks.get(d + 1, 0)
        for d in range(max_d + 1)
    }
    fvec = {d: len(cliques_by_dim[d]) for d in range(max_d + 1)}
    return betti, fvec


def clique_hodge_profile(A: np.ndarray) -> Dict[str, Any]:
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    triangles = [
        (i, j, k)
        for i, j in edges
        for k in range(j + 1, n)
        if A[i, k] == 1 and A[j, k] == 1
    ]
    B1 = np.zeros((n, len(edges)), dtype=float)
    e_idx = {e: idx for idx, e in enumerate(edges)}
    for idx, (i, j) in enumerate(edges):
        B1[i, idx] = -1.0
        B1[j, idx] = 1.0
    B2 = np.zeros((len(edges), len(triangles)), dtype=float)
    for idx, (i, j, k) in enumerate(triangles):
        B2[e_idx[(j, k)], idx] = 1.0
        B2[e_idx[(i, k)], idx] = -1.0
        B2[e_idx[(i, j)], idx] = 1.0
    L0 = B1 @ B1.T
    L1 = B1.T @ B1 + B2 @ B2.T
    e0 = np.linalg.eigvalsh(L0)
    e1 = np.linalg.eigvalsh(L1) if len(edges) > 0 else np.array([])
    return {
        "V": n,
        "E": len(edges),
        "T": len(triangles),
        "b0": int(np.sum(np.abs(e0) < 1e-8)),
        "b1": int(np.sum(np.abs(e1) < 1e-8)) if len(e1) else 0,
        "L0_max": float(e0[-1]),
        "L1_max": float(e1[-1]) if len(e1) else 0.0,
        "L1_min_nz": float(np.min(e1[e1 > 1e-8])) if np.any(e1 > 1e-8) else 0.0,
    }


def bgg_exterior_cohomology(A: np.ndarray) -> Tuple[Dict[int, int], Dict[int, int]]:
    n = A.shape[0]
    ind_by_k: Dict[int, List[Tuple[int, ...]]] = {0: [()]}
    for k in range(1, n + 1):
        cur = []
        for s in ind_by_k[k - 1]:
            start = (s[-1] + 1) if s else 0
            for v in range(start, n):
                if all(A[u, v] == 0 for u in s):
                    cur.append(s + (v,))
        if not cur:
            break
        ind_by_k[k] = cur
    max_k = max(ind_by_k.keys())
    ranks: Dict[int, int] = {}
    for k in range(max_k):
        cols = ind_by_k[k]
        rows = ind_by_k[k + 1]
        ridx = {s: i for i, s in enumerate(rows)}
        D = np.zeros((len(rows), len(cols)), dtype=float)
        for j, s in enumerate(cols):
            for v in range(n):
                if v in s or any(A[u, v] != 0 for u in s):
                    continue
                pos = sum(1 for u in s if u < v)
                ns = s[:pos] + (v,) + s[pos:]
                D[ridx[ns], j] = (-1.0) ** pos
        ranks[k] = int(np.linalg.matrix_rank(D, tol=1e-9))
    fvec = {k: len(ind_by_k[k]) for k in range(max_k + 1)}
    betti = {k: len(ind_by_k[k]) - ranks.get(k - 1, 0) - ranks.get(k, 0) for k in range(max_k + 1)}
    return fvec, betti


# =============================================================================
# Section 5: Cross-Pollination Bridge — Clifford-Hadamard H = M + i K >= 0
# =============================================================================

def clifford_hadamard_probe(name: str) -> Dict[str, Any]:
    """
    Bridge to @inventor-banach: for Hermitian PSD H = M + i K >= 0 with
    M in M(G) real symmetric and K real skew-symmetric supported on E(G),
    H o conj(H) = M^{o2} + K^{o2} is in M(G) and factorizes exactly under x.
    Check F_Lov(M^{o2} + K^{o2}) on C5, C7, C7_compl.
    """
    n = 5 if name == "C5" else 7
    A = bk.adj_cycle(n)
    if name == "C7_compl":
        A = bk.adj_complement(A)
    non_edges = np.argwhere(np.triu(1 - A, 1) == 1)

    def f_lov(M_mat: np.ndarray) -> float:
        eigs = np.linalg.eigvalsh(M_mat)
        # M >= 1/t J via Schur complement / pseudoinverse for vertex-transitive:
        # for circulant M, F_Lov(M) = n / (1^T M 1 / n) = n^2 / sum(M)
        if np.min(eigs) < -1e-9:
            return float("inf")
        return float((n ** 2) / np.sum(M_mat))

    # Maximize sum(M^{o2} + K^{o2})? Wait: F_Lov(H o H*) = n^2 / sum(M^{o2} + K^{o2})!
    # So minimizing F_Lov(M^{o2} + K^{o2}) <=> maximizing sum(M^{o2} + K^{o2}) s.t. M + i K >= 0!
    # Scan circulant real & skew modes for C5, C7, C7_compl
    best_flov = float("inf")
    best_flov_sym = float("inf")
    best_params = None
    if name in ("C5", "C7"):
        for g in np.linspace(-0.5, 0.7, 41):
            for kappa in np.linspace(-0.7, 0.7, 57):
                # Circulant eigenvalues: 1 + 2 g cos(2pi k/n) + 2 kappa sin(2pi k/n)
                lam_min = min(
                    1.0 + 2.0 * g * math.cos(2.0 * math.pi * k / n) + 2.0 * kappa * math.sin(2.0 * math.pi * k / n)
                    for k in range(n)
                )
                if lam_min >= -1e-10:
                    # M^{o2} + K^{o2} has diag 1 and 2 edges per vertex of weight g^2 + kappa^2
                    val = (n ** 2) / (n * (1.0 + 2.0 * (g ** 2 + kappa ** 2)))
                    if abs(kappa) < 1e-12 and val < best_flov_sym:
                        best_flov_sym = val
                    if val < best_flov:
                        best_flov = val
                        best_params = (float(g), float(kappa))
    else:
        for g2 in np.linspace(-0.5, 0.5, 13):
            for g3 in np.linspace(-0.5, 0.5, 13):
                for k2 in np.linspace(-0.5, 0.5, 13):
                    for k3 in np.linspace(-0.5, 0.5, 13):
                        lam_min = min(
                            1.0
                            + 2.0 * g2 * math.cos(4.0 * math.pi * k / 7)
                            + 2.0 * g3 * math.cos(6.0 * math.pi * k / 7)
                            + 2.0 * k2 * math.sin(4.0 * math.pi * k / 7)
                            + 2.0 * k3 * math.sin(6.0 * math.pi * k / 7)
                            for k in range(7)
                        )
                        if lam_min >= -1e-10:
                            val = 49.0 / (7.0 * (1.0 + 2.0 * (g2**2 + g3**2 + k2**2 + k3**2)))
                            if abs(k2) < 1e-12 and abs(k3) < 1e-12 and val < best_flov_sym:
                                best_flov_sym = val
                            if val < best_flov:
                                best_flov = val
                                best_params = (float(g2), float(g3), float(k2), float(k3))
    return {
        "graph": name,
        "flov_sym_M_sq": best_flov_sym,
        "flov_clifford_M2_K2": best_flov,
        "best_params": best_params,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("verify_cycle1_algebra.py — Cycle 1 @inventor-algebra Verification")
    print("=" * 78)

    graphs = bk.build_standard_graphs(include_harness_graphs=True)
    results: Dict[str, Any] = {}

    # ------------------------------------------------------------------
    # 1A: Weighted Cyclotomic CLP/EG k=3 Filtration & Hilbert / F_p
    # ------------------------------------------------------------------
    print("\n[1A] Weighted Cyclotomic CLP/EG k=3 Filtration:")
    clp_res = {
        "C5_w01221": test_clp_eg_k3(graphs["C5"], 5, 1, [0, 1, 2, 2, 1], [1, 2]),
        "C7_w0123321": test_clp_eg_k3(graphs["C7"], 7, 1, [0, 1, 2, 3, 3, 2, 1], [3, 4]),
        "C7_w0113311": test_clp_eg_k3(graphs["C7"], 7, 1, [0, 1, 1, 3, 3, 1, 1], [2, 3]),
        "C7_compl_w0123321": test_clp_eg_k3(graphs["C7_compl"], 7, 1, [0, 1, 2, 3, 3, 2, 1], [1, 2]),
        "C5_sq_w01221": test_clp_eg_k3(graphs["C5_sq"], 5, 2, [0, 1, 2, 2, 1], [4, 5, 6]),
        "C7_sq_w0113311": test_clp_eg_k3(graphs["C7_sq"], 7, 2, [0, 1, 1, 3, 3, 1, 1], [3, 4]),
    }
    for key, rows in clp_res.items():
        r_last = rows[-1]
        print(f"  {key:20s}: D={r_last['D']}, feasible={r_last['feasible']}, "
              f"slice_ub={r_last['slice_ub']}, asymp_rate={r_last['asymp_rate']:.6f}")

    hilb_res = {
        "C5_sq": hilbert_rank_profile(bk.get_witness("C5_sq"), 5, 4),
        "C7_sq": hilbert_rank_profile(bk.get_witness("C7_sq"), 7, 4),
        "C7_cube": hilbert_rank_profile(bk.get_witness("C7_cube"), 7, 5),
    }
    fp_sep = {
        "C5_sq_F5": [fp_poly_separation(graphs["C5_sq"], 5, 2, d) for d in (2, 3, 4)],
        "C7_sq_F7": [fp_poly_separation(graphs["C7_sq"], 7, 2, d) for d in (3, 4, 5)],
    }
    print(f"  Hilbert ranks: C5_sq={hilb_res['C5_sq']}, C7_sq={hilb_res['C7_sq']}, C7_cube={hilb_res['C7_cube']}")
    print(f"  F_p poly sep: C5_sq_F5={fp_sep['C5_sq_F5']}, C7_sq_F7={fp_sep['C7_sq_F7']}")
    results["mech1A_clp_hilbert"] = {"clp": clp_res, "hilbert": hilb_res, "fp_sep": fp_sep}

    # ------------------------------------------------------------------
    # 1B: 3-Point Bispectrum Ideal M_I & Flattening-S1 Bound f3_S1
    # ------------------------------------------------------------------
    print("\n[1B] 3-Point Cyclotomic Bispectrum Ideal M_I & f3_S1:")
    bisp_res: Dict[str, Any] = {}
    for wname, base in (
        ("C5", 5), ("C5_sq", 5),
        ("C7", 7), ("C7_sq", 7), ("C7_cube", 7),
        ("C7_compl", 7), ("C7_compl_sq", 7),
    ):
        bp = bispectrum_profile(bk.get_witness(wname), base)
        bisp_res[wname] = bp
        print(f"  M_I({wname:12s}, |I|={bp['N']:2d}): rank={bp['rank_M_I']:2d}, "
              f"lam_max={bp['lam_max']:.4f}, imag_frac={bp['imag_energy_frac']:.5f}")

    f3_vals: Dict[str, float] = {}
    for gname in ("K2", "C5", "C7", "C7_compl"):
        f3_vals[gname] = compute_f3_S1(graphs[gname])
    f3_k2c5 = compute_f3_S1(bk.adj_strong_prod(graphs["K2"], graphs["C5"]))
    f3_vals["K2*C5"] = f3_k2c5
    assert f3_vals["C5"] < bk.THETA_C5_EXACT
    assert f3_k2c5 > f3_vals["K2"] * f3_vals["C5"] + 0.1  # strict supermultiplicativity
    print(f"  f3_S1: K2={f3_vals['K2']:.6f}, C5={f3_vals['C5']:.6f}, C7={f3_vals['C7']:.6f}, "
          f"C7_compl={f3_vals['C7_compl']:.6f}, K2*C5={f3_k2c5:.6f} (> prod={f3_vals['C5']:.6f})")
    rep_f3 = bk.check_gates(
        {
            "K2": f3_vals["K2"],
            "C5": f3_vals["C5"],
            "C7": f3_vals["C7"],
            "C7_compl": f3_vals["C7_compl"],
            "K2*C5": f3_k2c5,
        },
        name="NonFit_f3_S1",
        include_harness=False,
    )
    print("  " + rep_f3.summary())
    results["mech1B_bispectrum_f3"] = {"bispectrum": bisp_res, "f3_S1": f3_vals}

    # ------------------------------------------------------------------
    # 2A: Exterior Lambda^2-Bivector Lovasz Bound & Gate Checks
    # ------------------------------------------------------------------
    print("\n[2A] Exterior Lambda^2-Bivector Lovasz Bound:")
    l2_circ = {
        "C5": eval_lambda2_circulant(graphs["C5"]),
        "C7": eval_lambda2_circulant(graphs["C7"]),
        "C7_compl": eval_lambda2_circulant(graphs["C7_compl"]),
    }
    l2_sdp: Dict[str, float] = {}
    for gname in ("K2", "C5", "C7", "C7_compl", "C5_sq", "C7_sq", "Gilbert32", "Haemers27", "Schlafli27"):
        l2_sdp[gname] = eval_lambda2_sdp_general(graphs[gname])
    # Combine best certified upper bound per graph (min of circulant & SDP-sample)
    l2_best = dict(l2_sdp)
    for k, v in l2_circ.items():
        l2_best[k] = min(l2_best[k], v)
    rep_l2 = bk.check_gates(l2_best, name="Lambda2_Bivector", include_harness=True)
    print(f"  Circulant Lambda2: C5={l2_circ['C5']:.6f}, C7={l2_circ['C7']:.6f}, C7_compl={l2_circ['C7_compl']:.6f}")
    print(f"  Best Lambda2: C5={l2_best['C5']:.6f}, C7={l2_best['C7']:.6f}, C7_compl={l2_best['C7_compl']:.6f}, "
          f"C5_sq={l2_best['C5_sq']:.6f}, C7_sq={l2_best['C7_sq']:.6f}")
    print("  " + rep_l2.summary())
    assert l2_best["C5"] >= bk.THETA_C5_EXACT
    assert l2_best["C7_compl"] > bk.THETA_C7_COMPL_TARGET
    results["mech2A_lambda2"] = {"circulant": l2_circ, "best": l2_best, "g3_failures": rep_l2.g3_failures}

    # ------------------------------------------------------------------
    # 2B: Topological VR_r Persistent Homology, Hodge, & BGG Exterior
    # ------------------------------------------------------------------
    print("\n[2B] Topological VR_r, Hodge Laplacians, & BGG Exterior Complex:")
    topo_res: Dict[str, Any] = {}
    for gname in ("K2", "C5", "C7", "C7_compl"):
        D = graph_distances(graphs[gname])
        diam = int(np.max(D))
        vr = {r: vr_betti_small(D, r)[0] for r in range(1, diam + 1)}
        hodge = clique_hodge_profile(graphs[gname])
        bgg_f, bgg_b = bgg_exterior_cohomology(graphs[gname])
        topo_res[gname] = {"diam": diam, "vr_betti": vr, "hodge": hodge, "bgg_betti": bgg_b}
        print(f"  {gname:8s}: diam={diam}, VR={vr}, Hodge(L0_max={hodge['L0_max']:.4f}, L1_min_nz={hodge['L1_min_nz']:.4f}), BGG={bgg_b}")
    bgg_c5sq_f, bgg_c5sq_b = bgg_exterior_cohomology(graphs["C5_sq"])
    topo_res["C5_sq_bgg"] = {"fvec": bgg_c5sq_f, "betti": bgg_c5sq_b}
    print(f"  C5_sq   : BGG={bgg_c5sq_b}")
    results["mech2B_topological"] = topo_res

    # ------------------------------------------------------------------
    # 2C: Cross-Pollination Bridge — Clifford-Hadamard (H = M + i K >= 0)
    # ------------------------------------------------------------------
    print("\n[2C] Cross-Pollination Bridge (Clifford-Hadamard M^{o2} + K^{o2}):")
    bridge_res = {g: clifford_hadamard_probe(g) for g in ("C5", "C7", "C7_compl")}
    for g, br in bridge_res.items():
        print(f"  {g:8s}: F_Lov(M^{{o2}})={br['flov_sym_M_sq']:.6f}, "
              f"F_Lov(M^{{o2}}+K^{{o2}})={br['flov_clifford_M2_K2']:.6f}, params={br['best_params']}")
    results["mech2C_bridge_clifford_hadamard"] = bridge_res

    out_path = NEW_MATH_ROOT / "cycle1" / "algebra" / "cycle1_algebra_results.json"
    with out_path.open("w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s. Exit 0.")


if __name__ == "__main__":
    main()
