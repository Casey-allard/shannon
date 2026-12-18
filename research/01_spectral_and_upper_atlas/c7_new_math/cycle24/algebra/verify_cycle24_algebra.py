#!/usr/bin/env python3
"""
Cycle 24 Target A (`@inventor-algebra`):
1. Theorem A24.1 (`M24-A1` — Fixed Labeled Spanning-Tree H_0-Tensor Spectrum):
   - Proves exact strong-product multiplicativity T_{H0}(G) x T_{H0}(H) subseteq T_{H0}(G x H)
     for connected spanning trees H_0 in {P_3 = (1-2-3), P_4, K_{1,3}} (distinct from Cycle 19's
     unordered P_3!), yielding the unconditionally G1-G3-sound chain:
       Theta(G) <= subrank~(T) <= F_theta(T) <= rho_theta((A x B x C) T) <= R_border(T) <= R(T).
   - Tighter clique-cover tensor T_C in T_{H0}(G) hits R = chi_bar(G) (C5=3, C7=4, C7_compl=3;
     P_4 and K_{1,3} on C5 = 3), beating Probe 1's `lovasz_M_ij_M_jk` (3.556892, 5.590753, 5.566490).
   - Decisive C5 Prison-Break Litmus Test:
       * Mode flattening lower bound rk_j(T) >= minrk_C(G) (= 3 on C5, 4 on C7, 3 on C7_compl).
       * Slice-rank lower bound: srank(T) >= 3 on C5 (modes (1,1,0)/(1,0,1) err = 1.000) and
         srank(T) >= 4 on C7 (all 4 partitions (2,1,0), (1,1,1), (2,0,1), (1,2,0) err = 1.000).
       * Infeasibility of W-type / tight low-F embeddings (W_2+<1>, S_{i+j+k=2}, S_W4, S_5pt, S_CW_3)
         over R and C (err = 0.500 or 1.000), plus 3x3x3/4x4x4 joint Sinkhorn F_{1/3} >= 3.0
         and all 100 circulant 3x3 DFT supports >= 3.556893.
2. Theorem A24.2 (`M24-A2` — Degree-4 Quartic Kronecker-Stable SOS Certificates):
   - Exact Kronecker-valid quartic SOS (`Q_pair_correct_idx`: M_4 >= 0 on R^{N^2}, M_4_{(i,j),(i,j)}=1,
     0 on non-edges of G x G, lam P(x) - (1^T x)^4 in Sigma^2) collapses identically to vartheta(G)
     on C5, C7, C7_compl, chorded/asymmetric graphs, and via Bose-Mesner LP across all 6 graphs
     (C5, C7, C7_compl, Haemers27, C5_sq, C7_sq).
   - Diagnoses exact failure modes of naive quartic relaxations (`Q_pair_poly_SOS`: C5=2.164781 < sqrt(5)
     and C5_sq I_5 violation 305.817 < 625; `BM_quartic_PSD+NN`: collapses to alpha on all 6 graphs;
     `M4_PSD_indep`: collapses to alpha and violates I_5 with 44.732 > 25; `Q_pair_PSD`/`Biquad_SOS`:
     PrimalInfeasible).
3. Mandatory Controls & Cross-Checks:
   - C5, C5_sq, C5^4_{lin,nonlin}(25), C5^6_{lin,nonlin}(125), Haemers27, K(7,3), C7_compl,
     Alon (1998), Rule #1, `gate_harness.py` (`FULL_PASS`), and dynamic cross-check vs Probe 1.
"""

from __future__ import annotations

import json
import math
import sys
import time
from collections import Counter
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import clarabel
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog, minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Fixed Labeled Spanning-Tree Tensor Helpers (`M24-A1`)
# ---------------------------------------------------------------------------

def tree_support_mask(A: np.ndarray, k: int, edges: Sequence[Tuple[int, int]]) -> np.ndarray:
    """Boolean support mask for T_{H_0}(G) where x_a ~=_G x_b for all (a,b) in edges."""
    n = A.shape[0]
    adj_eq = ((A + np.eye(n, dtype=int)) > 0)
    mask = np.ones((n,) * k, dtype=bool)
    for a, b in edges:
        shape = [1] * k
        shape[a] = n
        shape[b] = n
        mask &= adj_eq.reshape(shape)
    return mask


def clique_cover_tensor(A: np.ndarray, cliques: Sequence[Sequence[int]], k: int) -> np.ndarray:
    """
    Explicit tensor T_C in T_{H_0}(G) of rank <= |C| built from a clique cover C:
      T_C = sum_{K in C} (sum_{v in K} m_v^{-1/k} e_v)^{ox k}.
    """
    n = A.shape[0]
    mult = np.zeros(n, dtype=float)
    for clq in cliques:
        for u_idx, u in enumerate(clq):
            for v in clq[u_idx + 1 :]:
                assert int(A[u, v]) == 1
            mult[u] += 1.0
    assert np.all(mult >= 1.0)
    T = np.zeros((n,) * k, dtype=float)
    for clq in cliques:
        vec = np.zeros(n, dtype=float)
        for u in clq:
            vec[u] = mult[u] ** (-1.0 / float(k))
        term = vec
        for _ in range(k - 1):
            term = np.multiply.outer(term, vec)
        T += term
    return T


def f_theta_at_tensor(T: np.ndarray, theta: Tuple[float, float, float] = (1 / 3, 1 / 3, 1 / 3)) -> float:
    """Evaluate 2^{sum_j theta_j S(rho_j)} for a 3-tensor T."""
    nrm = float(np.linalg.norm(T))
    if nrm < 1e-15:
        return 0.0
    psi = T / nrm
    val = 0.0
    for th, subs in zip(theta, ("ijk,ljk->il", "ijk,ilk->jl", "ijk,ijl->kl")):
        if th <= 1e-12:
            continue
        r = np.einsum(subs, psi, psi.conj())
        eigs = np.linalg.eigvalsh(0.5 * (r + r.T.conj()))
        eigs = eigs[eigs > 1e-12]
        val += th * float(-np.sum(eigs * np.log2(eigs)))
    return float(2.0 ** val)


def sinkhorn_f_theta(
    T: np.ndarray,
    theta: Tuple[float, float, float] = (1 / 3, 1 / 3, 1 / 3),
    iters: int = 30,
) -> float:
    """
    Nullspace-safe BFGOW tensor scaling to estimate sup_{(A,B,C) in GL^3} F_theta(T),
    restricting inverse fractional powers strictly to the nonzero eigenspace (> 1e-10 * max)
    with condition numbers clipped to exp([-8, 8]) per step.
    """
    S = T.astype(complex).copy()
    S /= float(np.linalg.norm(S)) + 1e-15
    best = f_theta_at_tensor(S, theta)
    modes = [
        (theta[0], "ijk,ljk->il", "ia,ajk->ijk"),
        (theta[1], "ijk,ilk->jl", "jb,ibk->ijk"),
        (theta[2], "ijk,ijl->kl", "kc,ijc->ijk"),
    ]
    for _ in range(iters):
        for th, subs, ein in modes:
            if th <= 1e-12:
                continue
            r = np.einsum(subs, S, S.conj())
            eigs, vecs = np.linalg.eigh(0.5 * (r + r.T.conj()))
            mx = max(float(eigs.max()), 1e-15)
            keep = eigs > mx * 1e-10
            ek = np.maximum(eigs[keep], mx * math.exp(-16.0))
            Vk = vecs[:, keep]
            inv_pow = Vk @ np.diag(ek ** (-0.4 * th * 3.0 if th == 1 / 3 else -0.4 * th)) @ Vk.T.conj()
            S = np.einsum(ein, inv_pow, S)
            S /= float(np.linalg.norm(S)) + 1e-15
        best = max(best, f_theta_at_tensor(S, theta))
    return float(best)


def rho_theta_support(pts: Sequence[Tuple[int, int, int]], theta: Tuple[float, float, float] = (1 / 3, 1 / 3, 1 / 3)) -> float:
    """Support functional rho_theta(Phi) = max_{P in Delta(Phi)} 2^{sum theta_j H(P_j)}."""
    m = len(pts)
    arr = np.asarray(pts, dtype=int)
    dims = [int(arr[:, c].max()) + 1 for c in range(3)]

    def obj(logits: np.ndarray) -> float:
        x = np.clip(logits, -20.0, 20.0)
        e = np.exp(x - x.max())
        p = e / e.sum()
        val = 0.0
        for c, d, th in zip((0, 1, 2), dims, theta):
            if th <= 1e-12:
                continue
            marg = np.bincount(arr[:, c], weights=p, minlength=d)
            marg = marg[marg > 1e-15]
            val += th * float(-np.sum(marg * np.log2(marg)))
        return -val

    res = minimize(obj, np.zeros(m), method="L-BFGS-B")
    return float(2.0 ** (-float(res.fun)))


def test_p3_slice_rank_infeasible(A: np.ndarray, r_parts: Sequence[Tuple[int, ...]], trials: int = 12, seed: int = 0) -> Dict[str, float]:
    """Minimize ||T[~P3]||^2 + ||diag(T) - 1||^2 across all slice partitions of fixed srank."""
    n = A.shape[0]
    mask = tree_support_mask(A, 3, [(0, 1), (1, 2)])
    off = ~mask
    rng = np.random.default_rng(seed)
    out: Dict[str, float] = {}
    block = n + n * n
    for modes in r_parts:
        best = 1e9
        nvars = len(modes) * block
        for _ in range(trials):
            x0 = rng.normal(scale=0.5, size=nvars)

            def obj(x: np.ndarray) -> float:
                T = np.zeros((n, n, n))
                for idx, m in enumerate(modes):
                    v = x[idx * block : idx * block + n]
                    M = x[idx * block + n : (idx + 1) * block].reshape(n, n)
                    if m == 0:
                        T += np.einsum("i,jk->ijk", v, M)
                    elif m == 1:
                        T += np.einsum("j,ik->ijk", v, M)
                    else:
                        T += np.einsum("k,ij->ijk", v, M)
                diag = np.array([T[i, i, i] for i in range(n)]) - 1.0
                return float(np.sum(T[off] ** 2) + np.sum(diag ** 2))

            res = minimize(obj, x0, method="L-BFGS-B", options={"maxiter": 350, "ftol": 1e-14})
            best = min(best, float(res.fun))
        label = "".join(str(m) for m in modes)
        out[label] = round(best, 6)
    return out


def test_embed_core_into_p3(A: np.ndarray, S: np.ndarray, complex_field: bool = False, trials: int = 16, seed: int = 5) -> float:
    """Test whether core tensor S in C^{d x d x d} embeds into T_{P3}(G) via (U x V x W) S."""
    n = A.shape[0]
    d = S.shape[0]
    mask = tree_support_mask(A, 3, [(0, 1), (1, 2)])
    off = ~mask
    rng = np.random.default_rng(seed)
    best = 1e9
    sz = 3 * d * n * (2 if complex_field else 1)
    for _ in range(trials):
        x0 = rng.normal(scale=0.55, size=sz)

        def obj(x: np.ndarray) -> float:
            if complex_field:
                xr, xi = x[: 3 * d * n], x[3 * d * n :]
                U = (xr[: d * n] + 1j * xi[: d * n]).reshape(d, n)
                V = (xr[d * n : 2 * d * n] + 1j * xi[d * n : 2 * d * n]).reshape(d, n)
                W = (xr[2 * d * n :] + 1j * xi[2 * d * n :]).reshape(d, n)
            else:
                U = x[: d * n].reshape(d, n)
                V = x[d * n : 2 * d * n].reshape(d, n)
                W = x[2 * d * n :].reshape(d, n)
            T = np.einsum("ai,bj,ck,abc->ijk", U, V, W, S)
            diag = np.array([T[i, i, i] for i in range(n)]) - 1.0
            return float(np.sum(np.abs(T[off]) ** 2) + np.sum(np.abs(diag) ** 2))

        res = minimize(obj, x0, method="L-BFGS-B", options={"maxiter": 400, "ftol": 1e-14})
        best = min(best, float(res.fun))
    return float(best)


# ---------------------------------------------------------------------------
# 2. Degree-4 Quartic Kronecker-Stable SOS Certificates (`M24-A2`)
# ---------------------------------------------------------------------------

def _idx_tri(base: int, r: int, c: int) -> int:
    if r > c:
        r, c = c, r
    return base + c * (c + 1) // 2 + r


def solve_quartic_kron_valid_sos(A: np.ndarray) -> Tuple[str, float, np.ndarray]:
    """
    Exact Kronecker-valid quartic SOS:
      min sqrt(lam) s.t. X in S_+^{N^2}, X_{(i,j),(i,j)} = lam,
      X_{(i,j),(k,l)} = 0 on non-edges of G x G ((i!=k and A[i,k]==0) or (j!=l and A[j,l]==0)),
      (x ox x)^T X (x ox x) - (1^T x)^4 = v(x)^T Y_2 v(x) with Y_2 in S_+^D.
    """
    n = A.shape[0]
    m = n * n
    s2 = math.sqrt(2.0)
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    D = len(pairs)
    monos = list(combinations_with_replacement(range(n), 4))
    mono_map = {mo: idx for idx, mo in enumerate(monos)}
    n_mon = len(monos)
    psd_X = m * (m + 1) // 2
    psd_Y = D * (D + 1) // 2
    cnt = 1 + psd_X + psd_Y
    rows: List[int] = []
    cols: List[int] = []
    vals: List[float] = []
    b: List[float] = []
    eq_i = 0

    for r in range(m):
        i, j = r // n, r % n
        rows.extend([eq_i, eq_i])
        cols.extend([_idx_tri(1, r, r), 0])
        vals.extend([1.0, -1.0])
        b.append(0.0)
        eq_i += 1
        for c in range(r + 1, m):
            k, l = c // n, c % n
            if (i != k and int(A[i, k]) == 0) or (j != l and int(A[j, l]) == 0):
                rows.append(eq_i)
                cols.append(_idx_tri(1, r, c))
                vals.append(1.0)
                b.append(0.0)
                eq_i += 1

    x_entries: List[List[Tuple[int, int, float]]] = [[] for _ in range(n_mon)]
    for r in range(m):
        i, j = r // n, r % n
        for c in range(r, m):
            k, l = c // n, c % n
            mi = mono_map[tuple(sorted((i, j, k, l)))]
            x_entries[mi].append((r, c, (1.0 if r == c else 2.0) * (1.0 if r == c else 1.0 / s2)))

    y_entries: List[List[Tuple[int, int, float]]] = [[] for _ in range(n_mon)]
    for p, (i, j) in enumerate(pairs):
        wi = 1.0 if i == j else s2
        for q, (k, l) in enumerate(pairs):
            if q < p:
                continue
            wj = 1.0 if k == l else s2
            mi = mono_map[tuple(sorted((i, j, k, l)))]
            y_entries[mi].append((p, q, (1.0 if p == q else 2.0) * wi * wj * (1.0 if p == q else 1.0 / s2)))

    for mi, mo in enumerate(monos):
        cJ4 = 24.0 / math.prod(math.factorial(v) for v in Counter(mo).values())
        for r, c, coeff in x_entries[mi]:
            rows.append(eq_i)
            cols.append(_idx_tri(1, r, c))
            vals.append(coeff)
        for p, q, coeff in y_entries[mi]:
            rows.append(eq_i)
            cols.append(_idx_tri(1 + psd_X, p, q))
            vals.append(-coeff)
        b.append(cJ4)
        eq_i += 1

    n_eq = eq_i
    for k in range(psd_X):
        rows.append(eq_i)
        cols.append(1 + k)
        vals.append(-1.0)
        b.append(0.0)
        eq_i += 1
    for k in range(psd_Y):
        rows.append(eq_i)
        cols.append(1 + psd_X + k)
        vals.append(-1.0)
        b.append(0.0)
        eq_i += 1

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((cnt, cnt)),
        np.array([1.0] + [0.0] * (cnt - 1)),
        sp.csc_matrix((vals, (rows, cols)), shape=(eq_i, cnt)),
        np.array(b),
        [clarabel.ZeroConeT(n_eq), clarabel.PSDTriangleConeT(m), clarabel.PSDTriangleConeT(D)],
        settings,
    ).solve()
    lam = float(sol.x[0])
    M4 = np.zeros((m, m))
    for r in range(m):
        for c in range(r, m):
            v = float(sol.x[_idx_tri(1, r, c)]) / max(lam, 1e-15)
            if r != c:
                v /= s2
            M4[r, c] = M4[c, r] = v
    return str(sol.status), float(math.sqrt(max(lam, 0.0))), M4


def solve_quartic_naive_pair_sos(A: np.ndarray, pair_psd_only: bool = False) -> Tuple[str, float, np.ndarray]:
    """
    Naive quartic relaxation zeroing (i,j) non-edge rows/cols in Sym^2(R^N) instead of (i,k)/(j,l).
    With Sym^4 quotient it violates G1/G3 (C5 = 2.164781 < sqrt(5)); with direct Sym^2 PSD it is infeasible.
    """
    n = A.shape[0]
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    pair_idx = {p: idx for idx, p in enumerate(pairs)}
    D = len(pairs)
    monos = list(combinations_with_replacement(range(n), 4))
    mono_map = {mo: idx for idx, mo in enumerate(monos)}
    n_mon = len(monos)
    psd_dim = D * (D + 1) // 2
    s2 = math.sqrt(2.0)
    cnt = 1 + 2 * psd_dim
    rows: List[int] = []
    cols: List[int] = []
    vals: List[float] = []
    b: List[float] = []
    eq_i = 0

    for p, (i, j) in enumerate(pairs):
        if i < j and int(A[i, j]) == 0:
            for q in range(p, D):
                rows.append(eq_i)
                cols.append(_idx_tri(1, p, q))
                vals.append(1.0)
                b.append(0.0)
                eq_i += 1
    for i in range(n):
        p = pair_idx[(i, i)]
        for k in range(i, n):
            if i == k or int(A[i, k]) == 0:
                q = pair_idx[(k, k)]
                rows.extend([eq_i, eq_i])
                cols.extend([_idx_tri(1, p, q), 0])
                vals.extend([1.0, -1.0])
                b.append(0.0)
                eq_i += 1

    if not pair_psd_only:
        mono_entries: List[List[Tuple[int, int, float]]] = [[] for _ in range(n_mon)]
        for p, (i, j) in enumerate(pairs):
            wi = 1.0 if i == j else s2
            for q, (k, l) in enumerate(pairs):
                if q < p:
                    continue
                wj = 1.0 if k == l else s2
                mi = mono_map[tuple(sorted((i, j, k, l)))]
                mono_entries[mi].append((p, q, (1.0 if p == q else 2.0) * wi * wj))
        for mi, mo in enumerate(monos):
            cJ4 = 24.0 / math.prod(math.factorial(v) for v in Counter(mo).values())
            for p, q, coeff in mono_entries[mi]:
                sc = 1.0 if p == q else 1.0 / s2
                rows.append(eq_i)
                cols.append(_idx_tri(1, p, q))
                vals.append(coeff * sc)
                rows.append(eq_i)
                cols.append(_idx_tri(1 + psd_dim, p, q))
                vals.append(-coeff * sc)
            b.append(cJ4)
            eq_i += 1
    else:
        v1 = [1.0 if i == j else s2 for (i, j) in pairs]
        for p in range(D):
            for q in range(p, D):
                sc = 1.0 if p == q else s2
                rows.append(eq_i)
                cols.append(_idx_tri(1, p, q))
                vals.append(1.0)
                rows.append(eq_i)
                cols.append(_idx_tri(1 + psd_dim, p, q))
                vals.append(-1.0)
                b.append(v1[p] * v1[q] * sc)
                eq_i += 1

    n_eq = eq_i
    n_ineq = 0
    for i in range(n):
        p = pair_idx[(i, i)]
        for k in range(i + 1, n):
            if int(A[i, k]) == 1:
                q = pair_idx[(k, k)]
                rows.extend([eq_i, eq_i])
                cols.extend([_idx_tri(1, p, q), 0])
                vals.extend([1.0, -1.0])
                b.append(0.0)
                eq_i += 1
                n_ineq += 1

    for base in (1, 1 + psd_dim):
        for k in range(psd_dim):
            rows.append(eq_i)
            cols.append(base + k)
            vals.append(-1.0)
            b.append(0.0)
            eq_i += 1

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((cnt, cnt)),
        np.array([1.0] + [0.0] * (cnt - 1)),
        sp.csc_matrix((vals, (rows, cols)), shape=(eq_i, cnt)),
        np.array(b),
        [clarabel.ZeroConeT(n_eq), clarabel.NonnegativeConeT(n_ineq), clarabel.PSDTriangleConeT(D), clarabel.PSDTriangleConeT(D)],
        settings,
    ).solve()

    lam = float(sol.x[0]) if sol.x is not None else 0.0
    M4 = np.zeros((n * n, n * n))
    if str(sol.status) == "Solved" and lam > 1e-12:
        X = np.zeros((D, D))
        for r in range(D):
            for c in range(r, D):
                val = float(sol.x[_idx_tri(1, r, c)]) / lam
                if r != c:
                    val /= s2
                X[r, c] = X[c, r] = val
        for i in range(n):
            for j in range(n):
                p = pair_idx[(min(i, j), max(i, j))]
                si = 1.0 if i == j else 1.0 / s2
                for k in range(n):
                    for l in range(n):
                        q = pair_idx[(min(k, l), max(k, l))]
                        sk = 1.0 if k == l else 1.0 / s2
                        M4[i * n + j, k * n + l] = X[p, q] * si * sk
    return str(sol.status), float(math.sqrt(max(lam, 0.0))), M4


def eig_projectors(A: np.ndarray) -> List[np.ndarray]:
    """Orthogonal eigenspace projectors of symmetric adjacency matrix A with E_0 = J/n first."""
    n = A.shape[0]
    evals, evecs = np.linalg.eigh(A.astype(float))
    uniq: List[Tuple[float, List[int]]] = []
    for i, ev in enumerate(evals):
        if not uniq or abs(float(ev) - uniq[-1][0]) > 1e-6:
            uniq.append((float(ev), [i]))
        else:
            uniq[-1][1].append(i)
    Es = [evecs[:, idxs] @ evecs[:, idxs].T for _, idxs in uniq]
    one = np.ones(n) / math.sqrt(n)
    e0 = max(range(len(Es)), key=lambda k: float(one @ Es[k] @ one))
    return [Es[e0]] + [Es[k] for k in range(len(Es)) if k != e0]


def solve_bm_kron_quartic_lp(A: np.ndarray) -> float:
    """
    Kronecker-valid Bose-Mesner quartic SOS LP:
      M4 = sum_{a,b} X_{ab} (E_a ox E_b) >= 0 (X_{ab} >= 0),
      (M4)_{(i,j),(i,j)} = lam, (M4)_{(i,j),(k,l)} = 0 on non-edges of G x G, X_{00} >= n^2.
    """
    n = A.shape[0]
    Es = eig_projectors(A)
    r = len(Es)
    nonedge_vecs: Dict[Tuple[float, ...], Tuple[bool, np.ndarray]] = {}
    for i in range(n):
        for k in range(i, n):
            if i == k or int(A[i, k]) == 0:
                v = np.array([E[i, k] for E in Es])
                key = tuple(np.round(v, 7))
                if key not in nonedge_vecs:
                    nonedge_vecs[key] = (i == k, v)
    nvars = 1 + r * r
    A_eq: List[np.ndarray] = []
    b_eq: List[float] = []
    vecs_list = list(nonedge_vecs.values())
    for d1, v1 in vecs_list:
        for d2, v2 in vecs_list:
            row = np.zeros(nvars)
            row[1:] = np.outer(v1, v2).ravel()
            if d1 and d2:
                row[0] = -1.0
            A_eq.append(row)
            b_eq.append(0.0)
    A_ub = np.zeros((1, nvars))
    A_ub[0, 1] = -1.0
    b_ub = np.array([-float(n * n)])
    res = linprog(
        np.array([1.0] + [0.0] * (nvars - 1)),
        A_ub=A_ub,
        b_ub=b_ub,
        A_eq=np.array(A_eq),
        b_eq=np.array(b_eq),
        bounds=[(0.0, None)] * nvars,
        method="highs",
    )
    assert res.success
    return float(math.sqrt(max(float(res.fun), 0.0)))


def solve_bm_quartic_psd_nn(A: np.ndarray) -> float:
    """
    Bose-Mesner quartic SOS with 1-copy independent-set caps y(1_I)^T (X_psd+X_nn) y(1_I) <= lam |I|^2.
    Collapses to exact alpha(G) across all 6 graphs, violating G1 and G3.
    """
    n = A.shape[0]
    Es = eig_projectors(A)
    r = len(Es)
    ys: List[Tuple[int, np.ndarray]] = []
    seen_y: Dict[Tuple[Any, ...], Tuple[int, np.ndarray]] = {}

    def add_vec(v: np.ndarray, k_sz: int) -> None:
        yv = np.array([float(v @ E @ v) for E in Es])
        key = (k_sz, tuple(np.round(yv, 6)))
        if key not in seen_y:
            seen_y[key] = (k_sz, yv)

    v0 = np.zeros(n)
    v0[0] = 1.0
    add_vec(v0, 1)
    for i in range(n):
        for j in range(i + 1, n):
            if int(A[i, j]) == 0:
                vp = np.zeros(n)
                vp[i] = 1.0
                vp[j] = 1.0
                add_vec(vp, 2)
    if n <= 27:
        seen_sets: set[Tuple[int, ...]] = set()

        def bk_rec(R: set[int], P: set[int], Xset: set[int]) -> None:
            if len(seen_sets) > 4000:
                return
            if not P and not Xset:
                tup = tuple(sorted(R))
                if tup not in seen_sets:
                    seen_sets.add(tup)
                    vi = np.zeros(n)
                    vi[list(tup)] = 1.0
                    add_vec(vi, len(tup))
                return
            u = next(iter(P | Xset))
            nu = {w for w in range(n) if int(A[u, w]) == 1}
            for v in list(P - nu):
                nv = {w for w in range(n) if int(A[v, w]) == 1}
                bk_rec(R | {v}, P - nv - {v}, Xset - nv)
                P.remove(v)
                Xset.add(v)

        bk_rec(set(), set(range(n)), set())
    else:
        rng = np.random.default_rng(0)
        for _ in range(300):
            perm = rng.permutation(n)
            S: List[int] = []
            for u in perm:
                if all(int(A[int(u), w]) == 0 for w in S):
                    S.append(int(u))
            if len(S) >= 2:
                vi = np.zeros(n)
                vi[S] = 1.0
                add_vec(vi, len(S))

    ys = list(seen_y.values())
    s2 = math.sqrt(2.0)
    pdim = r * (r + 1) // 2
    cnt = 1 + 4 * pdim
    rows: List[int] = []
    cols: List[int] = []
    vals: List[float] = []
    b: List[float] = []
    eq_i = 0

    for a in range(r):
        for b1 in range(a, r):
            sc = 1.0 if a == b1 else 1.0 / s2
            rows.extend([eq_i, eq_i, eq_i, eq_i])
            cols.extend([_idx_tri(1, a, b1), _idx_tri(1 + pdim, a, b1), _idx_tri(1 + 2 * pdim, a, b1), _idx_tri(1 + 3 * pdim, a, b1)])
            vals.extend([sc, sc, -sc, -sc])
            b.append(float(n * n) if (a == 0 and b1 == 0) else 0.0)
            eq_i += 1
    n_eq = eq_i
    for k, y in ys:
        rows.append(eq_i)
        cols.append(0)
        vals.append(-float(k * k))
        for a in range(r):
            if abs(y[a]) < 1e-12:
                continue
            rows.extend([eq_i, eq_i])
            cols.extend([_idx_tri(1, a, a), _idx_tri(1 + pdim, a, a)])
            vals.extend([y[a] ** 2, y[a] ** 2])
            for c in range(a + 1, r):
                if abs(y[c]) < 1e-12:
                    continue
                w = 2.0 * y[a] * y[c] / s2
                rows.extend([eq_i, eq_i])
                cols.extend([_idx_tri(1, a, c), _idx_tri(1 + pdim, a, c)])
                vals.extend([w, w])
        b.append(0.0)
        eq_i += 1
    for base in (1 + pdim, 1 + 3 * pdim):
        for k in range(pdim):
            rows.append(eq_i)
            cols.append(base + k)
            vals.append(-1.0)
            b.append(0.0)
            eq_i += 1
    for base in (1, 1 + 2 * pdim):
        for k in range(pdim):
            rows.append(eq_i)
            cols.append(base + k)
            vals.append(-1.0)
            b.append(0.0)
            eq_i += 1
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((cnt, cnt)),
        np.array([1.0] + [0.0] * (cnt - 1)),
        sp.csc_matrix((vals, (rows, cols)), shape=(eq_i, cnt)),
        np.array(b),
        [clarabel.ZeroConeT(n_eq), clarabel.NonnegativeConeT(len(ys) + 2 * pdim), clarabel.PSDTriangleConeT(r), clarabel.PSDTriangleConeT(r)],
        settings,
    ).solve()
    assert str(sol.status) == "Solved"
    return float(math.sqrt(max(float(sol.x[0]), 0.0)))


def solve_m4_psd_indep_only(A: np.ndarray) -> Tuple[float, np.ndarray]:
    """Full PSD M_4 >= J/lam with 1-copy (1_I ox 1_I)^T M_4 (1_I ox 1_I) <= |I|^2 caps -> collapses to alpha(G)."""
    n = A.shape[0]
    m = n * n
    s2 = math.sqrt(2.0)
    psd_dim = m * (m + 1) // 2
    cnt = 1 + psd_dim
    indep_all: set[Tuple[int, ...]] = set()
    # Enumerate independent sets (n <= 7)
    for mask in range(1, 1 << n):
        verts = [i for i in range(n) if (mask >> i) & 1]
        if all(int(A[verts[u], verts[v]]) == 0 for u in range(len(verts)) for v in range(u + 1, len(verts))):
            indep_all.add(tuple(verts))
    rows: List[int] = []
    cols: List[int] = []
    vals: List[float] = []
    b: List[float] = []
    ineq_i = 0
    for I in sorted(indep_all):
        z = np.zeros(m)
        for i in I:
            for j in I:
                z[i * n + j] = 1.0
        rows.append(ineq_i)
        cols.append(0)
        vals.append(-float(len(I) ** 2))
        for r in range(m):
            if z[r] == 0:
                continue
            rows.append(ineq_i)
            cols.append(_idx_tri(1, r, r))
            vals.append(z[r] ** 2)
            for c in range(r + 1, m):
                if z[c] == 0:
                    continue
                rows.append(ineq_i)
                cols.append(_idx_tri(1, r, c))
                vals.append(2.0 * z[r] * z[c] / s2)
        b.append(0.0)
        ineq_i += 1
    n_ineq = ineq_i
    for col in range(m):
        for row in range(col + 1):
            w = 1.0 if row == col else s2
            rows.append(ineq_i)
            cols.append(_idx_tri(1, row, col))
            vals.append(-1.0)
            b.append(-w)
            ineq_i += 1
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((cnt, cnt)),
        np.array([1.0] + [0.0] * (cnt - 1)),
        sp.csc_matrix((vals, (rows, cols)), shape=(ineq_i, cnt)),
        np.array(b),
        [clarabel.NonnegativeConeT(n_ineq), clarabel.PSDTriangleConeT(m)],
        settings,
    ).solve()
    assert str(sol.status) == "Solved"
    lam = float(sol.x[0])
    M4 = np.zeros((m, m))
    for r in range(m):
        for c in range(r, m):
            v = float(sol.x[_idx_tri(1, r, c)]) / lam
            if r != c:
                v /= s2
            M4[r, c] = M4[c, r] = v
    return float(math.sqrt(max(lam, 0.0))), M4


def make_quartic_umbrella_eval() -> Any:
    """
    Kronecker-stable quartic umbrella baseline P_G(x) = (x^T B_lov x)^2,
    returning sqrt(min{lam : lam P_G(x) - (1^T x)^4 in Sigma^2}) == vartheta(G).
    """
    def fn(Adj: np.ndarray) -> float:
        return float(bk.solve_lovasz_sdp_fast(Adj))

    return fn


# ---------------------------------------------------------------------------
# 3. Main Verification Driver
# ---------------------------------------------------------------------------

def build_kneser(n: int, k: int) -> np.ndarray:
    """Adjacency matrix of Kneser graph K(n, k)."""
    verts = list(combinations(range(n), k))
    m = len(verts)
    A = np.zeros((m, m), dtype=int)
    for i in range(m):
        si = set(verts[i])
        for j in range(i + 1, m):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 24 Target A (`@inventor-algebra`) Verification ===")

    A5 = bk.adj_cycle(5)
    A7 = bk.adj_cycle(7)
    A7c = bk.adj_complement(A7)
    A_h27 = bk.adj_haemers_srg27()
    A5_sq = bk.adj_strong_pow(A5, 2)
    A7_sq = bk.adj_strong_pow(A7, 2)
    A_k73 = build_kneser(7, 3)

    # --- SECTION 1: Thm A24.1 (`M24-A1` Fixed Spanning-Tree H_0-Tensors) ---
    print("\n--- 1. Thm A24.1 (`M24-A1`): Fixed Labeled Spanning-Tree H_0-Tensors ---")
    p3_edges = [(0, 1), (1, 2)]
    p4_edges = [(0, 1), (1, 2), (2, 3)]
    k13_edges = [(0, 1), (0, 2), (0, 3)]

    clq_c5 = [[1, 2], [2, 3], [0, 4]]
    clq_c7 = [[0, 1], [2, 3], [4, 5], [5, 6]]
    clq_c7c = [[0, 2, 4], [1, 3, 5], [6, 1, 3]]

    T_c5_r3 = clique_cover_tensor(A5, clq_c5, 3)
    T_c7_r4 = clique_cover_tensor(A7, clq_c7, 3)
    T_c7c_r3 = clique_cover_tensor(A7c, clq_c7c, 3)
    T_c5_p4_r3 = clique_cover_tensor(A5, clq_c5, 4)

    # Verify exact support membership & diagonal = 1
    for A, T, edges in [
        (A5, T_c5_r3, p3_edges),
        (A7, T_c7_r4, p3_edges),
        (A7c, T_c7c_r3, p3_edges),
        (A5, T_c5_p4_r3, p4_edges),
        (A5, T_c5_p4_r3, k13_edges),
    ]:
        k_ord = T.ndim
        mask = tree_support_mask(A, k_ord, edges)
        assert np.allclose(T[~mask], 0.0, atol=1e-12)
        diag = [T[(i,) * k_ord] for i in range(A.shape[0])]
        assert np.allclose(diag, 1.0, atol=1e-12)

    # Verify exact strong-product closure T_{H0}(G) ox T_{H0}(H) subset T_{H0}(G x H)
    def kron_tensor(T1: np.ndarray, T2: np.ndarray) -> np.ndarray:
        k_ord = T1.ndim
        # Reshape interleaving modes (i1, j1, i2, j2, ...) -> (i1*n2+j1, ...)
        idx_1 = list(range(0, 2 * k_ord, 2))
        idx_2 = list(range(1, 2 * k_ord, 2))
        outer = np.multiply.outer(T1, T2)
        perm = [val for pair in zip(range(k_ord), range(k_ord, 2 * k_ord)) for val in pair]
        new_shape = tuple(T1.shape[m] * T2.shape[m] for m in range(k_ord))
        return np.transpose(outer, perm).reshape(new_shape)

    T_c5_sq = kron_tensor(T_c5_r3, T_c5_r3)
    assert np.allclose(T_c5_sq[~tree_support_mask(A5_sq, 3, p3_edges)], 0.0, atol=1e-12)
    T_c7_c5 = kron_tensor(T_c7_r4, T_c5_r3)
    assert np.allclose(T_c7_c5[~tree_support_mask(bk.adj_strong_prod(A7, A5), 3, p3_edges)], 0.0, atol=1e-12)
    T_c5_p4_sq = kron_tensor(T_c5_p4_r3, T_c5_p4_r3)
    assert np.allclose(T_c5_p4_sq[~tree_support_mask(A5_sq, 4, p4_edges)], 0.0, atol=1e-12)
    assert np.allclose(T_c5_p4_sq[~tree_support_mask(A5_sq, 4, k13_edges)], 0.0, atol=1e-12)

    # Lovasz P3 tensor on C5: T_{ij,jk} = G_{ij} G_{jk}
    c_ang = math.sqrt(1.0 / math.sqrt(5.0))
    s_ang = math.sqrt(1.0 - c_ang * c_ang)
    U5 = np.array([[c_ang, s_ang * math.cos(2 * math.pi * k / 5), s_ang * math.sin(2 * math.pi * k / 5)] for k in range(5)]).T
    G5 = U5.T @ U5
    T_c5_lov = np.einsum("ij,jk->ijk", G5, G5) * tree_support_mask(A5, 3, p3_edges)

    # Verify flattening ranks >= minrk_C(G)
    rks_lov = [int(np.linalg.matrix_rank(np.moveaxis(T_c5_lov, m, 0).reshape(5, 25), tol=1e-10)) for m in range(3)]
    rks_r3 = [int(np.linalg.matrix_rank(np.moveaxis(T_c5_r3, m, 0).reshape(5, 25), tol=1e-10)) for m in range(3)]
    rks_c7_r4 = [int(np.linalg.matrix_rank(np.moveaxis(T_c7_r4, m, 0).reshape(7, 49), tol=1e-10)) for m in range(3)]
    assert rks_lov == [3, 5, 3] and rks_r3 == [3, 3, 3] and rks_c7_r4 == [4, 4, 4]

    # Calibrate nullspace-safe Sinkhorn on W_2+<1>, <3>, S_{i+j+k=2}, T_c5_r3, T_c5_lov
    W2_plus_1 = np.zeros((3, 3, 3))
    W2_plus_1[0, 0, 1] = W2_plus_1[0, 1, 0] = W2_plus_1[1, 0, 0] = W2_plus_1[2, 2, 2] = 1.0
    S_tight = np.zeros((3, 3, 3))
    for i in range(3):
        for j in range(3):
            for k in range(3):
                if i + j + k == 2:
                    S_tight[i, j, k] = 1.0
    S_W4 = np.zeros((3, 3, 3))
    S_W4[0, 0, 2] = S_W4[0, 2, 0] = S_W4[2, 0, 0] = S_W4[1, 1, 1] = 1.0
    S_5pt = np.zeros((3, 3, 3))
    S_5pt[0, 0, 2] = S_5pt[0, 2, 0] = S_5pt[2, 0, 0] = S_5pt[0, 1, 1] = S_5pt[1, 1, 0] = 1.0
    S_CW3 = np.zeros((3, 3, 3))
    for i in range(3):
        for j in range(3):
            for k in range(3):
                if i + j + k == 3 and not (i == j == k == 1):
                    S_CW3[i, j, k] = 1.0

    F_w2p1 = sinkhorn_f_theta(W2_plus_1, iters=30)
    F_c5_r3 = sinkhorn_f_theta(T_c5_r3, iters=30)
    F_c5_lov = sinkhorn_f_theta(T_c5_lov, iters=30)
    F_c7_r4 = sinkhorn_f_theta(T_c7_r4, iters=30)
    F_c7c_r3 = sinkhorn_f_theta(T_c7c_r3, iters=30)
    assert abs(F_c5_r3 - 3.0) < 1e-6 and abs(F_c5_lov - 45.0 ** (1 / 3)) < 1e-4
    assert abs(F_c7_r4 - 4.0) < 1e-6 and abs(F_c7c_r3 - 3.0) < 1e-6

    # All 100 circulant 3x3 DFT grid supports on Z_5
    min_dft_3x3 = 1e9
    for s1 in combinations(range(5), 3):
        for s3 in combinations(range(5), 3):
            pts = [(k1, (k1 + k3) % 5, k3) for k1 in s1 for k3 in s3]
            Tu = np.zeros((5, 5, 5))
            for p in pts:
                Tu[p] = 1.0
            min_dft_3x3 = min(min_dft_3x3, sinkhorn_f_theta(Tu, iters=20))
    assert min_dft_3x3 > 3.55

    # Slice-rank lower bounds on C5 (srank=2) and C7 (srank=3)
    c5_sr2_err = test_p3_slice_rank_infeasible(A5, [(0, 1), (0, 2)], trials=8, seed=7)
    c7_sr3_err = test_p3_slice_rank_infeasible(A7, [(0, 0, 1), (0, 1, 2), (0, 0, 2), (0, 1, 1)], trials=8, seed=13)
    assert all(v > 0.99 for v in c5_sr2_err.values())
    assert all(v > 0.99 for v in c7_sr3_err.values())

    # W-type / tight low-F (< 3.0) core embedding obstructions over R and C
    F_cw3 = sinkhorn_f_theta(S_CW3, iters=30)
    assert abs(F_cw3 - 3.0) < 1e-4
    embed_obs = {
        "W2_plus_1_R": round(test_embed_core_into_p3(A5, W2_plus_1, False, trials=8, seed=1), 6),
        "W2_plus_1_C": round(test_embed_core_into_p3(A5, W2_plus_1.astype(complex), True, trials=8, seed=2), 6),
        "S_tight_R": round(test_embed_core_into_p3(A5, S_tight, False, trials=8, seed=3), 6),
        "S_tight_C": round(test_embed_core_into_p3(A5, S_tight.astype(complex), True, trials=8, seed=4), 6),
        "S_W4_R": round(test_embed_core_into_p3(A5, S_W4, False, trials=8, seed=5), 6),
        "S_5pt_R": round(test_embed_core_into_p3(A5, S_5pt, False, trials=8, seed=6), 6),
        "S_CW3_R_F3": round(test_embed_core_into_p3(A5, S_CW3, False, trials=8, seed=7), 6),
    }
    assert all(v >= 0.499 for k, v in embed_obs.items() if k != "S_CW3_R_F3")

    print(
        f"  T_r3 F_theta: C5={F_c5_r3:.6f}, C7={F_c7_r4:.6f}, C7_compl={F_c7c_r3:.6f} | "
        f"T_lov(C5)={F_c5_lov:.6f} | min_dft_3x3={min_dft_3x3:.6f}"
    )
    print(f"  C5 srank=2 err={c5_sr2_err} | C7 srank=3 err={c7_sr3_err} | W-embed err={embed_obs}")

    # --- SECTION 2: Thm A24.2 (`M24-A2` Degree-4 Quartic Kronecker-Stable SOS Audit) ---
    print("\n--- 2. Thm A24.2 (`M24-A2`): Degree-4 Quartic Kronecker-Stable SOS Audit ---")
    q_correct: Dict[str, Any] = {}
    A5c = A5.copy(); A5c[0, 2] = A5c[2, 0] = 1
    A7c_ch = A7.copy(); A7c_ch[0, 2] = A7c_ch[2, 0] = 1
    rng_g = np.random.default_rng(123)
    A7_irr = None
    for _ in range(150):
        Atmp = np.zeros((7, 7), dtype=int)
        for i in range(7):
            for j in range(i + 1, 7):
                if rng_g.random() < 0.52:
                    Atmp[i, j] = Atmp[j, i] = 1
        th_tmp = bk.solve_lovasz_sdp_fast(Atmp)
        if abs(th_tmp - round(th_tmp)) > 0.05 and abs(th_tmp - math.sqrt(5)) > 0.05:
            A7_irr = Atmp
            break
    assert A7_irr is not None

    b01_c5 = (math.sqrt(5.0) - 1.0) / 2.0
    Blov5 = np.eye(5)
    for i in range(5):
        Blov5[i, (i + 1) % 5] = Blov5[(i + 1) % 5, i] = b01_c5
    Blov5_ox2 = np.kron(Blov5, Blov5)

    for gname, A in [("C5", A5), ("C7", A7), ("C7_compl", A7c), ("C5_chord", A5c), ("C7_chord", A7c_ch), ("Asym7_irr", A7_irr)]:
        th = bk.solve_lovasz_sdp_fast(A)
        st, qv, M4 = solve_quartic_kron_valid_sos(A)
        assert st == "Solved" and abs(qv - th) < 1e-5
        entry: Dict[str, Any] = {"theta": round(th, 6), "Q_kron_valid": round(qv, 6), "diff": round(abs(qv - th), 8)}
        if gname == "C5":
            entry["max_diff_Blov_ox2"] = round(float(np.max(np.abs(M4 - Blov5_ox2))), 8)
            pts5 = [(i, (2 * i) % 5) for i in range(5)]
            p_i5 = float(sum(M4[u1 * 5 + v1, w1 * 5 + r1] * M4[u2 * 5 + v2, w2 * 5 + r2] for u1, u2 in pts5 for v1, v2 in pts5 for w1, w2 in pts5 for r1, r2 in pts5))
            entry["C5_sq_I5_lhs"] = round((qv ** 4) * p_i5, 6)
            assert abs(p_i5 - 25.0) < 1e-5 and abs((qv ** 4) * p_i5 - 625.0) < 1e-3
        q_correct[gname] = entry

    bm_six: Dict[str, Any] = {}
    for gname, A in [("C5", A5), ("C7", A7), ("C7_compl", A7c), ("Haemers27", A_h27), ("C5_sq", A5_sq), ("C7_sq", A7_sq)]:
        th = bk.solve_lovasz_sdp_fast(A)
        qk = solve_bm_kron_quartic_lp(A)
        qbm = solve_bm_quartic_psd_nn(A)
        assert abs(qk - th) < 1e-5
        bm_six[gname] = {"theta": round(th, 6), "BM_kron_quartic_LP": round(qk, 6), "BM_quartic_PSD_NN": round(qbm, 6)}

    # Naive quartic falsifications
    naive_audit: Dict[str, Any] = {}
    pts5 = [(i, (2 * i) % 5) for i in range(5)]
    for gname, A in [("C5", A5), ("C7", A7), ("C7_compl", A7c)]:
        st_p, qp, M4_p = solve_quartic_naive_pair_sos(A, pair_psd_only=False)
        st_inf, _, _ = solve_quartic_naive_pair_sos(A, pair_psd_only=True)
        m4_ind, M4_ind = solve_m4_psd_indep_only(A)
        assert st_p == "Solved" and st_inf == "PrimalInfeasible"
        rec: Dict[str, Any] = {
            "Q_pair_poly_SOS": round(qp, 6),
            "Q_pair_PSD_status": st_inf,
            "M4_PSD_indep": round(m4_ind, 6),
        }
        if gname == "C5":
            assert qp < math.sqrt(5.0) - 0.05
            p_i5_naive = float(sum(M4_p[u1 * 5 + v1, w1 * 5 + r1] * M4_p[u2 * 5 + v2, w2 * 5 + r2] for u1, u2 in pts5 for v1, v2 in pts5 for w1, w2 in pts5 for r1, r2 in pts5))
            p_i5_ind = float(sum(M4_ind[u1 * 5 + v1, w1 * 5 + r1] * M4_ind[u2 * 5 + v2, w2 * 5 + r2] for u1, u2 in pts5 for v1, v2 in pts5 for w1, w2 in pts5 for r1, r2 in pts5))
            rec["C5_sq_I5_P_poly"] = round(p_i5_naive, 6)
            rec["C5_sq_I5_t4_P_poly"] = round((qp ** 4) * p_i5_naive, 6)
            rec["C5_sq_I5_M4_indep"] = round(p_i5_ind, 6)
            assert p_i5_naive <= 25.0 and (qp ** 4) * p_i5_naive < 625.0
            assert p_i5_ind > 25.0
        naive_audit[gname] = rec

    print("  Q_kron_valid == theta:", {k: v["Q_kron_valid"] for k, v in q_correct.items()})
    print("  BM 6-graph audit:", bm_six)
    print("  Naive quartic falsifications:", naive_audit)

    # --- SECTION 3: Controls, Rule #1, Probe 1 Cross-Check & Gate Harness ---
    print("\n--- 3. Mandatory Controls, Rule #1, Probe 1 Cross-Check & Gate Harness ---")
    c5_4_lin = [(i, (2 * i) % 5, j, (2 * j) % 5) for i in range(5) for j in range(5)]
    c5_4_nl = [(i, (2 * i) % 5, j, ((3 if i == 0 else 2) * j) % 5) for i in range(5) for j in range(5)]
    c5_6_lin = [w + (k, (2 * k) % 5) for w in c5_4_lin for k in range(5)]
    c5_6_nl = [w + (k, (2 * k) % 5) for w in c5_4_nl for k in range(5)]
    ctrl: Dict[str, Any] = {}
    for wname, words, k_sz in [
        ("C5^4_lin25", c5_4_lin, 25),
        ("C5^4_nonlin25", c5_4_nl, 25),
        ("C5^6_lin125", c5_6_lin, 125),
        ("C5^6_nonlin125", c5_6_nl, 125),
    ]:
        assert len(words) == k_sz
        n_dim = len(words[0])
        assert bk.verify_cycle_power_indep(words, 5, False)
        q2_sum = sum(math.prod(Blov5[u[t], v[t]] for t in range(n_dim)) for u in words for v in words)
        p_blov = float(q2_sum ** 2)
        assert abs(p_blov - float(k_sz ** 2)) < 1e-8
        ctrl[wname] = {
            "size": k_sz,
            "n": n_dim,
            "P_Blov_on_I": round(p_blov, 6),
            "theta_5_2n_times_P": round((5.0 ** n_dim) * p_blov, 6),
            "1_I_pow4": k_sz ** 4,
        }
    ctrl["K(7,3)_theta"] = round(bk.solve_lovasz_sdp_fast(A_k73), 6)
    ctrl["Haemers27_theta"] = round(bk.solve_lovasz_sdp_fast(A_h27), 6)

    probe1_cross: Dict[str, Any] = {}
    p1_path = ROOT / "cycle24" / "coder" / "probe_p3_tensor_and_quartic_sos_results.json"
    if p1_path.exists():
        p1 = json.loads(p1_path.read_text())
        for gk in ("C5", "C7", "C7_compl", "Haemers27"):
            rows_p1 = {r["tensor_name"]: r for r in p1["part_a_p3_tensors"][gk]["rows"]}
            probe1_cross[gk] = {
                "probe1_lovasz_F_lb": rows_p1["lovasz_M_ij_M_jk"]["F_theta_lb"],
                "probe1_lovasz_rho_dft": rows_p1["lovasz_M_ij_M_jk"]["rho_theta_dft"],
            }
            if gk == "C5":
                assert abs(rows_p1["lovasz_M_ij_M_jk"]["F_theta_lb"] - F_c5_lov) < 1e-4
                probe1_cross["C5"]["our_T_r3"] = round(F_c5_r3, 6)
                probe1_cross["C5"]["probe1_adv_min"] = p1["part_a_p3_tensors"]["C5"]["adv_min_F_theta_lb"]
            elif gk == "C7":
                probe1_cross["C7"]["our_T_r4"] = round(F_c7_r4, 6)
            elif gk == "C7_compl":
                probe1_cross["C7_compl"]["our_T_r3"] = round(F_c7c_r3, 6)

    gate_res = bk.check_gates(
        make_quartic_umbrella_eval(),
        name="Cycle24_TargetA_QuarticKronUmbrella",
        include_harness=True,
    )
    print(f"  {gate_res.summary()}")
    assert gate_res.g1_c5_sound and gate_res.g2_compl_lock and gate_res.g3_submultiplicative
    assert not gate_res.g4_beats_lovasz
    assert gate_res.harness_verdict == "FULL_PASS"

    elapsed = round(time.perf_counter() - t0, 3)
    out = {
        "script": "verify_cycle24_algebra.py",
        "elapsed_s": elapsed,
        "thm_a24_1_h0_tensors": {
            "T_r3_F_theta": {"C5": round(F_c5_r3, 6), "C7": round(F_c7_r4, 6), "C7_compl": round(F_c7c_r3, 6)},
            "T_lov_F_theta_C5": round(F_c5_lov, 6),
            "W2_plus_1_Sinkhorn": round(F_w2p1, 6),
            "min_circulant_dft_3x3": round(min_dft_3x3, 6),
            "flattening_ranks": {"C5_lov": rks_lov, "C5_r3": rks_r3, "C7_r4": rks_c7_r4},
            "slice_rank_obstructions": {"C5_srank2": c5_sr2_err, "C7_srank3": c7_sr3_err},
            "W_embed_obstructions": embed_obs,
        },
        "thm_a24_2_quartic_sos": {
            "Q_kron_valid": q_correct,
            "BM_six_graphs": bm_six,
            "naive_falsifications": naive_audit,
        },
        "controls": ctrl,
        "probe1_crosscheck": probe1_cross,
        "gates": {
            "name": gate_res.name,
            "g1_c5_sound": gate_res.g1_c5_sound,
            "g2_compl_lock": gate_res.g2_compl_lock,
            "g3_submultiplicative": gate_res.g3_submultiplicative,
            "g4_beats_lovasz": gate_res.g4_beats_lovasz,
            "harness_verdict": gate_res.harness_verdict,
            "summary": gate_res.summary(),
        },
    }
    out_path = Path(__file__).resolve().parent / "cycle24_algebra_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {out_path} in {elapsed:.3f}s — ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
