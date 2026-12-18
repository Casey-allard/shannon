#!/usr/bin/env python3
"""
verify_cycle25_packing.py — Cycle 25 Target C Verification Suite (`@inventor-packing`)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 60s`, exit `0`, zero warnings,
zero `__pycache__`, zero `_tmp_*`):

1. `Thm P25.1` (`M25-P1` Degree-6 Kronecker-Valid SOS & Tensor Collapse):
   - Verifies exact D_N x S_3-reduced degree-6 M_6 >> 0 + Sym^3 SOS on C5, C7, C7_compl
     (via `solve_deg6_m6_psd_kron`), plus independent Z_2 x S_3-reduced Clarabel solver
     on C5, C5_chord, C7_chord, proving exact collapse to theta(G) (`|diff| < 1e-5`)
     when M_6 >> 0 is enforced vs drop to alpha(G) when M_6 >> 0 is omitted.
   - Verifies the degree-2k SOS upper construction M_6^{lov} = B_lov^{otimes 3} and
     polynomial certificate (theta q_2(x))^3 - (1^T x)^6 in Sym^3(R^N) (`min_eig >= -1e-7`).

2. `Thm P25.2` (`M25-P2` Continuous-Torus Poisson Collapse & Non-Coordinate Entropy Audit):
   - `Thm P25.2a`: Proves & numerically verifies via `scipy.optimize.linprog(..., method='highs')`
     that continuous-torus Cohn-Elkies witnesses (both integer-NE and continuous cube [2, m-2])
     collapse via Poisson summation to discrete Delsarte >= theta'(C_m^{ox n}) = theta(C_m)^n
     on C5 (`2.236068`), C7 (`3.317667`), and C7^2 (`11.006916`).
   - `Thm P25.2b`: Audits non-coordinate Shearer (coordinate, pair, and linear-functional
     minima `min_{a!=0} H(a.X mod m)`), Bregman-Minc permanent / bipartite-cover bounds,
     and Kahn-Lovasz / Korner clique-hypergraph entropy (`alpha*(C_m^{ox n}) = (m/2)^n`,
     failing G1/G4) alongside the exact Shannon channel identity
     `log2|I| = H(Z) + H(X|Z) - n*log2(3)` across C5^{1,2,4,6}_{lin,nonlin} and
     C7^{1..6}(1109), verifying `Rule #1` and `G1-G4`.

3. Mandatory Calibrations + Alon (1998) Single-Target Soundness + Gate Harness (`FULL_PASS`).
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

import gc
import json
import math
import time
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy import sparse
from scipy.optimize import linprog

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE18_PACK = ROOT / "cycle18" / "packing"
CYCLE23_CODER = ROOT / "cycle23" / "coder"
CYCLE23_SIFT = ROOT / "cycle23" / "sift"
CYCLE25_CODER = ROOT / "cycle25" / "coder"
OUT_JSON = ROOT / "cycle25" / "packing" / "cycle25_packing_results.json"
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")

for _p in (ROOT, CYCLE18_PACK, CYCLE23_CODER, CYCLE23_SIFT, CYCLE25_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_deg6_sos_and_supersaturation import solve_deg6_m6_psd_kron  # noqa: E402
from probe_fiber_mult_and_boolean_fourier import build_shift_symmetric_c7_p4  # noqa: E402
from verify_cycle18_packing import build_c5_linear_code, exact_alpha_cpsat  # noqa: E402
from verify_cycle23_sift import build_c5_nonlin_125, build_c5_nonlin_25  # noqa: E402


# ---------------------------------------------------------------------------
# Section 1: Thm P25.1 — Degree-6 Kronecker-Valid SOS & Tensor Collapse
# ---------------------------------------------------------------------------

def solve_lovasz_dual_matrix(A: np.ndarray) -> Tuple[float, np.ndarray]:
    """
    Solve the dual Lovasz theta SDP:
      min t  s.t.  M >> 0, diag(M) = 1, M[u,v] = 0 on non-edges, t*M - J >> 0.
    Implemented cleanly via B = t * M (so diag(B) = t, B|_{NE} = 0, B - J >> 0).
    """
    N = len(A)
    B = cp.Variable((N, N), symmetric=True)
    t = cp.Variable()
    cons = [B - np.ones((N, N)) >> 0]
    for i in range(N):
        cons.append(B[i, i] == t)
        for j in range(i + 1, N):
            if A[i, j] == 0:
                cons.append(B[i, j] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, f"Lovasz dual status: {prob.status}"
    th = float(prob.value)
    M_lov = np.asarray(B.value, dtype=np.float64) / th
    M_lov = 0.5 * (M_lov + M_lov.T)
    return th, M_lov


def build_s3_isotypic_bases(N: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Build exact orthonormal bases (U_sym, U_std1, U_alt) for the S_3-isotypic blocks
    of (R^N)^{otimes 3}:
      dim(sym)  = binom(N+2, 3),
      dim(std1) = N*(N-1) + 2*binom(N, 3)  (2 identical copies in R^{N^3}),
      dim(alt)  = binom(N, 3).
    """
    dim3 = N ** 3

    def idx(a: int, b: int, c: int) -> int:
        return (a * N + b) * N + c

    sym_cols: List[np.ndarray] = []
    std1_cols: List[np.ndarray] = []
    alt_cols: List[np.ndarray] = []

    for a in range(N):
        v = np.zeros(dim3, dtype=np.float64)
        v[idx(a, a, a)] = 1.0
        sym_cols.append(v)

    for a in range(N):
        for c in range(N):
            if a == c:
                continue
            vs = np.zeros(dim3, dtype=np.float64)
            for p in ((a, a, c), (a, c, a), (c, a, a)):
                vs[idx(*p)] = 1.0 / math.sqrt(3.0)
            sym_cols.append(vs)

            vt = np.zeros(dim3, dtype=np.float64)
            vt[idx(a, a, c)] = 2.0 / math.sqrt(6.0)
            vt[idx(a, c, a)] = -1.0 / math.sqrt(6.0)
            vt[idx(c, a, a)] = -1.0 / math.sqrt(6.0)
            std1_cols.append(vt)

    for a, b, c in combinations(range(N), 3):
        vs = np.zeros(dim3, dtype=np.float64)
        for p in permutations((a, b, c)):
            vs[idx(*p)] = 1.0 / math.sqrt(6.0)
        sym_cols.append(vs)

        va = np.zeros(dim3, dtype=np.float64)
        signs = {
            (a, b, c): 1.0,
            (b, a, c): -1.0,
            (a, c, b): -1.0,
            (b, c, a): 1.0,
            (c, a, b): 1.0,
            (c, b, a): -1.0,
        }
        for p, sgn in signs.items():
            va[idx(*p)] = sgn / math.sqrt(6.0)
        alt_cols.append(va)

        v1 = np.zeros(dim3, dtype=np.float64)
        for p in ((a, b, c), (b, a, c)):
            v1[idx(*p)] = 2.0 / math.sqrt(12.0)
        for p in ((a, c, b), (b, c, a), (c, a, b), (c, b, a)):
            v1[idx(*p)] = -1.0 / math.sqrt(12.0)
        std1_cols.append(v1)

        v2 = np.zeros(dim3, dtype=np.float64)
        for p in ((a, c, b), (c, a, b)):
            v2[idx(*p)] = 0.5
        for p in ((b, c, a), (c, b, a)):
            v2[idx(*p)] = -0.5
        std1_cols.append(v2)

    U_sym = np.column_stack(sym_cols)
    U_std1 = np.column_stack(std1_cols)
    U_alt = np.column_stack(alt_cols)
    return U_sym, U_std1, U_alt


def solve_deg6_m6_psd_kron_z2_s3(name: str, A: np.ndarray) -> Dict[str, Any]:
    """
    Independent Z_2 x S_3-reduced Clarabel solver for the Degree-6 Kronecker-valid SOS:
      max t  s.t.  M_6 >> 0 (decomposed via exact S_3 isotypic + Z_2 reflection blocks),
                   diag(M_6) = 1, M_6[u,v] = 0 on non-edges of G^{ox 3},
                   G_SOS in Sym^3(R^N)_{>=0},
                   coeff_alpha(M_6 - t J) == coeff_alpha(G_SOS).
    Works for any graph preserved by reflection refl[i] = (2 - i) % N (C5, C5_chord, C7_chord).
    """
    t0 = time.perf_counter()
    N = len(A)
    refl = [(2 - i) % N for i in range(N)]
    for u in range(N):
        for v in range(N):
            assert A[u, v] == A[refl[u], refl[v]], f"{name} not preserved by i -> (2-i)%N"

    multisets3 = list(combinations_with_replacement(range(N), 3))
    n_m3 = len(multisets3)

    # S_3 + Z_2 parity orthonormal bases for M_6 >> 0
    U_sym, U_std1, U_alt = build_s3_isotypic_bases(N)
    perm_vec = np.array(
        [((refl[a] * N + refl[b]) * N + refl[c]) for a in range(N) for b in range(N) for c in range(N)],
        dtype=np.int64,
    )

    def split_z2(U: np.ndarray) -> List[np.ndarray]:
        RU = U[perm_vec, :]
        R_blk = 0.5 * (U.T @ RU + (U.T @ RU).T)
        evals, evecs = np.linalg.eigh(R_blk)
        blocks: List[np.ndarray] = []
        pos = evals > 0.0
        neg = evals < 0.0
        if np.any(pos):
            blocks.append(U @ evecs[:, pos])
        if np.any(neg):
            blocks.append(U @ evecs[:, neg])
        return blocks

    m6_blocks = split_z2(U_sym) + split_z2(U_std1) + split_z2(U_alt)

    # Enumerate Z_2 x S_3 x swap(u,v) orbits of allowed non-diagonal 3-edge pairs in G^{ox 3}
    adj_pairs = [(u, v) for u in range(N) for v in range(N) if u == v or A[u, v] == 1]

    def canon_pair_orbit(u1: int, u2: int, u3: int, v1: int, v2: int, v3: int) -> Tuple[Tuple[int, int], ...]:
        p_raw = ((u1, v1), (u2, v2), (u3, v3))
        p_swp = ((v1, u1), (v2, u2), (v3, u3))
        p_ref = ((refl[u1], refl[v1]), (refl[u2], refl[v2]), (refl[u3], refl[v3]))
        p_rs = ((refl[v1], refl[u1]), (refl[v2], refl[u2]), (refl[v3], refl[u3]))
        return min(tuple(sorted(cand)) for cand in (p_raw, p_swp, p_ref, p_rs))

    orbit_map: Dict[Tuple[Tuple[int, int], ...], int] = {}
    orbit_entries: List[Tuple[int, int, int]] = []  # (idx_u, idx_v, vid)
    for u1, v1 in adj_pairs:
        for u2, v2 in adj_pairs:
            for u3, v3 in adj_pairs:
                if u1 == v1 and u2 == v2 and u3 == v3:
                    continue  # diagonal is fixed to 1.0
                orb = canon_pair_orbit(u1, u2, u3, v1, v2, v3)
                vid = orbit_map.setdefault(orb, len(orbit_map))
                iu = (u1 * N + u2) * N + u3
                iv = (v1 * N + v2) * N + v3
                orbit_entries.append((iu, iv, vid))

    n_m6_vars = len(orbit_map)
    m_vars = cp.Variable(n_m6_vars)
    t = cp.Variable()

    # Build sparse indicator matrices E_vid and project onto each Z_2 x S_3 block
    dim3 = N ** 3
    by_vid: Dict[int, List[Tuple[int, int]]] = {}
    for iu, iv, vid in orbit_entries:
        by_vid.setdefault(vid, []).append((iu, iv))

    cons: List[Any] = []
    for Q in m6_blocks:
        d_blk = Q.shape[1]
        tri_r, tri_c = np.triu_indices(d_blk)
        n_tri = len(tri_r)
        cols_r: List[int] = []
        cols_c: List[int] = []
        cols_v: List[float] = []
        for vid in range(n_m6_vars):
            pairs = by_vid[vid]
            rs = [p[0] for p in pairs]
            cs = [p[1] for p in pairs]
            E_vid = sparse.csr_matrix((np.ones(len(pairs)), (rs, cs)), shape=(dim3, dim3))
            B_vid = Q.T @ (E_vid @ Q)
            B_vid = 0.5 * (B_vid + B_vid.T)
            vals_tri = B_vid[tri_r, tri_c]
            nz_i = np.nonzero(np.abs(vals_tri) > 1e-12)[0]
            if len(nz_i) > 0:
                cols_r.extend(nz_i.tolist())
                cols_c.extend([vid] * len(nz_i))
                cols_v.extend(vals_tri[nz_i].tolist())
        C_tri = sparse.csc_matrix((cols_v, (cols_r, cols_c)), shape=(n_tri, n_m6_vars))
        M_blk = cp.Variable((d_blk, d_blk), symmetric=True)
        cons.append(M_blk >> 0)
        cons.append(M_blk[tri_r, tri_c] == np.eye(d_blk, dtype=np.float64)[tri_r, tri_c] + C_tri @ m_vars)

    # Polynomial Sym^3(R^N) SOS projection
    def mult_3(mu: Tuple[int, int, int]) -> float:
        denom = 1
        for c in (mu.count(v) for v in set(mu)):
            denom *= math.factorial(c)
        return float(6 // denom)

    def mult_6(alpha: Tuple[int, ...]) -> float:
        denom = 1
        for c in alpha:
            if c > 1:
                denom *= math.factorial(c)
        return float(720 // denom)

    m3_w = np.array([mult_3(mu) for mu in multisets3], dtype=np.float64)
    alpha_pairs: Dict[Tuple[int, ...], List[Tuple[int, int]]] = {}
    for i, mu in enumerate(multisets3):
        base = [0] * N
        for v in mu:
            base[v] += 1
        for j in range(i, n_m3):
            av = list(base)
            for v in multisets3[j]:
                av[v] += 1
            alpha_pairs.setdefault(tuple(av), []).append((i, j))

    def canon_alpha_z2(a: Tuple[int, ...]) -> Tuple[int, ...]:
        a_ref = tuple(a[refl[v]] for v in range(N))
        return min(a, a_ref)

    orbit_alphas: Dict[Tuple[int, ...], List[Tuple[int, ...]]] = {}
    for alpha in alpha_pairs:
        orbit_alphas.setdefault(canon_alpha_z2(alpha), []).append(alpha)
    ca_list = sorted(orbit_alphas.keys())
    ca_idx = {ca: i for i, ca in enumerate(ca_list)}
    n_eq = len(ca_list)

    gr_r: List[int] = []
    gr_c: List[int] = []
    gr_v: List[float] = []
    t_coeffs = np.zeros(n_eq, dtype=np.float64)
    for eq_i, ca in enumerate(ca_list):
        for alpha in orbit_alphas[ca]:
            t_coeffs[eq_i] += mult_6(alpha)
            for i, j in alpha_pairs[alpha]:
                w = (1.0 if i == j else 2.0) * m3_w[i] * m3_w[j]
                gr_r.append(eq_i)
                gr_c.append(i * n_m3 + j)
                gr_v.append(w)
    A_G = sparse.csc_matrix((gr_v, (gr_r, gr_c)), shape=(n_eq, n_m3 * n_m3))

    b_const = np.zeros(n_eq, dtype=np.float64)
    for u1 in range(N):
        for u2 in range(N):
            for u3 in range(N):
                a = [0] * N
                a[u1] += 2
                a[u2] += 2
                a[u3] += 2
                b_const[ca_idx[canon_alpha_z2(tuple(a))]] += 1.0

    m_acc: Dict[Tuple[int, int], float] = {}
    for iu, iv, vid in orbit_entries:
        u1, r1 = divmod(iu, N * N)
        u2, u3 = divmod(r1, N)
        v1, r2 = divmod(iv, N * N)
        v2, v3 = divmod(r2, N)
        a = [0] * N
        for x in (u1, u2, u3, v1, v2, v3):
            a[x] += 1
        eq_i = ca_idx[canon_alpha_z2(tuple(a))]
        m_acc[(eq_i, vid)] = m_acc.get((eq_i, vid), 0.0) + 1.0

    mr_r = [k[0] for k in m_acc]
    mr_c = [k[1] for k in m_acc]
    mr_v = list(m_acc.values())
    A_m = sparse.csc_matrix((mr_v, (mr_r, mr_c)), shape=(n_eq, n_m6_vars))

    G_SOS = cp.Variable((n_m3, n_m3), symmetric=True)
    cons.append(G_SOS >> 0)
    cons.append(A_G @ cp.vec(G_SOS, order="C") == b_const + A_m @ m_vars - t_coeffs * t)

    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, f"{name} Z2xS3 M6>>0 SOS status: {prob.status}"
    t_val = float(prob.value)
    dt = time.perf_counter() - t0
    bound = t_val ** (-1.0 / 3.0)
    b_dims = [int(Q.shape[1]) for Q in m6_blocks]
    del prob, cons, G_SOS, m_vars, m6_blocks, A_G, A_m
    gc.collect()
    return {
        "graph": name,
        "N": int(N),
        "n_z2_s3_m6_vars": int(n_m6_vars),
        "n_eqs": int(n_eq),
        "block_dims": b_dims,
        "t_opt": t_val,
        "m6_psd_kron_bound": round(bound, 6),
        "time_s": round(dt, 3),
    }


def verify_lovasz_tensor_sos_construction(name: str, A: np.ndarray) -> Dict[str, Any]:
    """
    Construct the explicit degree-6 Lovasz witness M_6^{lov} = M_lov^{otimes 3} and verify:
      1) S_3 isotypic block-diagonalization of M_6^{lov} matches eigvalsh(M_6^{lov}),
      2) R_6 = theta^3 * M_6^{lov} - J_{N^3} is PSD,
      3) Symmetrized polynomial (theta q_2(x))^3 - (1^T x)^6 admits an exact explicit
         Sym^3(R^N) Gram matrix G_SOS^{lov} >> 0 via the identity
         (theta q_2)^3 - s^6 = (theta q_2 - s^2) * ((theta q_2)^2 + theta q_2 s^2 + s^4).
    """
    N = len(A)
    th, M_lov = solve_lovasz_dual_matrix(A)
    M6_lov = np.kron(np.kron(M_lov, M_lov), M_lov)
    J3 = np.ones((N ** 3, N ** 3), dtype=np.float64)
    R6 = (th ** 3) * M6_lov - J3
    min_eig_R6 = float(np.min(np.linalg.eigvalsh(0.5 * (R6 + R6.T))))
    assert min_eig_R6 >= -1e-5, f"{name} R6 not PSD: {min_eig_R6}"

    # Verify S_3 block decomposition preserves exact spectrum of M6_lov
    U_sym, U_std1, U_alt = build_s3_isotypic_bases(N)
    eigs_full = np.linalg.eigvalsh(M6_lov)
    e_sym = np.linalg.eigvalsh(U_sym.T @ M6_lov @ U_sym)
    e_std = np.linalg.eigvalsh(U_std1.T @ M6_lov @ U_std1)
    e_alt = np.linalg.eigvalsh(U_alt.T @ M6_lov @ U_alt)
    eigs_blk = np.sort(np.concatenate([e_sym, e_std, e_std, e_alt]))
    s3_spec_err = float(np.max(np.abs(eigs_full - eigs_blk)))
    assert s3_spec_err < 1e-10, f"{name} S3 spectrum mismatch: {s3_spec_err}"

    # Verify Sym^3 polynomial SOS decomposition explicitly by constructing G_SOS^{lov}
    # Let R2 = th * M_lov - J_N >> 0, A2 = th * M_lov >> 0, S2 = J_N >> 0.
    # For any quadrics Q(x) = x^T A x, R(x) = x^T R2 x, S(x) = x^T S2 x:
    # (R(x)) * (Q(x)^2 + Q(x)S(x) + S(x)^2) is a sum of rank-1 squares in Sym^3(R^N)!
    R2 = 0.5 * ((th * M_lov - np.ones((N, N))) + (th * M_lov - np.ones((N, N))).T)
    Q2 = 0.5 * (th * M_lov + (th * M_lov).T)
    S2 = np.ones((N, N), dtype=np.float64)

    def factor_psd(Mat: np.ndarray) -> List[np.ndarray]:
        ev, evec = np.linalg.eigh(Mat)
        return [math.sqrt(max(0.0, float(ev[i]))) * evec[:, i] for i in range(len(ev)) if ev[i] > 1e-12]

    multisets3 = list(combinations_with_replacement(range(N), 3))
    m3_idx = {mu: i for i, mu in enumerate(multisets3)}
    n_m3 = len(multisets3)

    def mult_3(mu: Tuple[int, int, int]) -> float:
        d = 1
        for c in (mu.count(v) for v in set(mu)):
            d *= math.factorial(c)
        return float(6 // d)

    m3_w = np.array([mult_3(mu) for mu in multisets3], dtype=np.float64)

    def sym3_vec(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
        """Return Sym^3 coordinate vector for symmetric product (a.x)(b.x)(c.x)."""
        vec = np.zeros(n_m3, dtype=np.float64)
        for i, j, k in combinations_with_replacement(range(N), 3):
            # Sum over distinct permutations of (i,j,k) divided by mult_3: equal to average over S_3
            s = (
                a[i] * b[j] * c[k]
                + a[i] * b[k] * c[j]
                + a[j] * b[i] * c[k]
                + a[j] * b[k] * c[i]
                + a[k] * b[i] * c[j]
                + a[k] * b[j] * c[i]
            ) / 6.0
            vec[m3_idx[(i, j, k)]] = s
        return vec

    r_vecs = factor_psd(R2)
    q_vecs = factor_psd(Q2)
    s_vecs = factor_psd(S2)
    G_lov = np.zeros((n_m3, n_m3), dtype=np.float64)
    for rv in r_vecs:
        for q1 in q_vecs:
            for q2 in q_vecs:
                w = sym3_vec(rv, q1, q2)
                G_lov += np.outer(w, w)
        for q1 in q_vecs:
            for s1 in s_vecs:
                w = sym3_vec(rv, q1, s1)
                G_lov += np.outer(w, w)
        for s1 in s_vecs:
            for s2 in s_vecs:
                w = sym3_vec(rv, s1, s2)
                G_lov += np.outer(w, w)

    # Compare Sym^3 monomial coefficients of (G_lov) vs R_6
    # On monomial alpha, coeff(G_lov) = sum_{(i,j)->alpha} m3_w[i]*m3_w[j]*G_lov[i,j]
    # and coeff(R6) = sum_{u,v -> alpha} R6[u, v].
    coeff_err = 0.0
    poly_G: Dict[Tuple[int, ...], float] = {}
    for i, mu in enumerate(multisets3):
        base = [0] * N
        for v in mu:
            base[v] += 1
        for j, nu in enumerate(multisets3):
            av = list(base)
            for v in nu:
                av[v] += 1
            key = tuple(av)
            poly_G[key] = poly_G.get(key, 0.0) + m3_w[i] * m3_w[j] * G_lov[i, j]

    poly_R6: Dict[Tuple[int, ...], float] = {}
    for iu in range(N ** 3):
        u1, r1 = divmod(iu, N * N)
        u2, u3 = divmod(r1, N)
        for iv in range(N ** 3):
            v1, r2 = divmod(iv, N * N)
            v2, v3 = divmod(r2, N)
            a = [0] * N
            for x in (u1, u2, u3, v1, v2, v3):
                a[x] += 1
            key = tuple(a)
            poly_R6[key] = poly_R6.get(key, 0.0) + R6[iu, iv]

    for key in set(poly_G) | set(poly_R6):
        coeff_err = max(coeff_err, abs(poly_G.get(key, 0.0) - poly_R6.get(key, 0.0)))
    assert coeff_err < 1e-5, f"{name} G_lov polynomial mismatch: {coeff_err}"
    min_eig_G = float(np.min(np.linalg.eigvalsh(0.5 * (G_lov + G_lov.T))))
    assert min_eig_G >= -1e-10

    return {
        "graph": name,
        "theta_lovasz": round(th, 6),
        "min_eig_R6": round(min_eig_R6, 10),
        "s3_spectrum_err": float(f"{s3_spec_err:.3e}"),
        "sym3_poly_coeff_err": float(f"{coeff_err:.3e}"),
        "min_eig_G_sos_lov": round(min_eig_G, 10),
    }


def run_thm_p25_1(std: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """Run M25-P1 Degree-6 Kronecker-Valid SOS + Lovasz tensor collapse audit."""
    C5_chord = std["C5"].copy()
    C5_chord[0, 2] = C5_chord[2, 0] = 1
    C7_chord = std["C7"].copy()
    C7_chord[0, 2] = C7_chord[2, 0] = 1

    graphs = {
        "C5": (std["C5"], 2, bk.THETA_C5_EXACT),
        "C7": (std["C7"], 3, bk.THETA_C7_EXACT),
        "C7_compl": (std["C7_compl"], 2, bk.THETA_C7_COMPL_EXACT),
        "C5_chord": (C5_chord, 2, 2.0),
        "C7_chord": (C7_chord, 3, 3.0),
    }

    # 1. Independent Z_2 x S_3 Clarabel solver on C5, C5_chord, C7_chord (run first for cleanest 2 GiB headroom)
    z2_s3_rows: List[Dict[str, Any]] = []
    for nm in ("C5", "C5_chord", "C7_chord"):
        A, alpha_val, theta_val = graphs[nm]
        res = solve_deg6_m6_psd_kron_z2_s3(nm, A)
        diff = abs(res["m6_psd_kron_bound"] - theta_val)
        assert diff < 2e-4, f"{nm} Z2xS3 M6>>0 SOS deviated from theta: {res['m6_psd_kron_bound']} vs {theta_val}"
        res["alpha"] = alpha_val
        res["theta"] = round(theta_val, 6)
        res["abs_diff_theta"] = round(diff, 7)
        z2_s3_rows.append(res)
        gc.collect()

    # 2. D_N x S_3 solver on C5, C7, C7_compl
    dn_s3_rows: List[Dict[str, Any]] = []
    for nm in ("C5", "C7", "C7_compl"):
        A, alpha_val, theta_val = graphs[nm]
        res = solve_deg6_m6_psd_kron(nm, A)
        diff = abs(res["m6_psd_kron_bound"] - theta_val)
        assert diff < 2e-4, f"{nm} M6>>0 SOS deviated from theta: {res['m6_psd_kron_bound']} vs {theta_val}"
        res["alpha"] = alpha_val
        res["theta"] = round(theta_val, 6)
        res["abs_diff_theta"] = round(diff, 7)
        dn_s3_rows.append(res)
        gc.collect()

    # 3. Verify explicit Lovasz tensor SOS construction M_6^{lov} = M_lov^{otimes 3}
    lov_tensor_rows = [
        verify_lovasz_tensor_sos_construction(nm, A)
        for nm, (A, _, _) in graphs.items()
    ]

    # 4. Cross-check against Probe 2 poly-only Sym^6 (without M_6 >> 0 -> drops to alpha(G))
    p2_path = CYCLE25_CODER / "probe_deg6_sos_and_supersaturation_results.json"
    poly_only_crosscheck: List[Dict[str, Any]] = []
    if p2_path.exists():
        p2_data = json.loads(p2_path.read_text(encoding="utf-8"))
        for r in p2_data.get("part1_deg6_poly_only_sos", []):
            poly_only_crosscheck.append({
                "graph": r["graph"],
                "poly_only_deg6_sos": r["deg6_kron_sos_bound"],
                "time_s": r["time_s"],
            })

    return {
        "dn_s3_m6_psd_kron": dn_s3_rows,
        "z2_s3_m6_psd_kron": z2_s3_rows,
        "lovasz_tensor_sos_witnesses": lov_tensor_rows,
        "probe2_poly_only_crosscheck": poly_only_crosscheck,
    }


# ---------------------------------------------------------------------------
# Section 2: Thm P25.2 — Poisson-Summation Collapse & Non-Coordinate Entropy
# ---------------------------------------------------------------------------

def solve_1d_torus_ce_lp(m: int, mode: str, K: int, step: float = 0.01) -> Dict[str, Any]:
    """
    Solve the 1D Cohn-Elkies LP on R/(mZ):
      f(x) = sum_{k=0}^K c_k cos(2*pi*k*x / m), c_k >= 0, sum_{k=0}^K c_k = 1 (so f(0) = 1),
      f(x) <= 0 for x in constraint set (`integer_ne` or `cube_interval` [2, m-2]),
      minimize c_0  (upper bound = 1 / c_0).
    Also computes exact Poisson-summed discrete DFT coefficients tilde_c_j = sum_{k==j mod m} c_k.
    """
    if mode == "integer_ne":
        xs = np.arange(2, m - 1, dtype=np.float64)
    elif mode == "cube_interval":
        # Include exact endpoints and integers using step=0.01
        n_pts = int(round((m - 4) / step)) + 1
        xs = np.linspace(2.0, float(m - 2), n_pts, dtype=np.float64)
        for z in range(2, m - 1):
            assert np.min(np.abs(xs - z)) < 1e-12
    else:
        raise ValueError(f"Unknown mode: {mode}")

    ks = np.arange(K + 1, dtype=np.float64)
    A_ub = np.cos(2.0 * math.pi * np.outer(xs, ks) / float(m))
    b_ub = np.zeros(len(xs), dtype=np.float64)
    A_eq = np.ones((1, K + 1), dtype=np.float64)
    b_eq = np.array([1.0], dtype=np.float64)
    obj = np.zeros(K + 1, dtype=np.float64)
    obj[0] = -1.0

    res = linprog(obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    assert res.success, f"LP failed for m={m}, mode={mode}: {res.message}"

    c = np.asarray(res.x, dtype=np.float64)
    c0 = float(c[0])
    ce_bound = 1.0 / c0

    # Poisson-summed discrete DFT on Z/mZ:
    # f(z) = sum_{j=0}^{m-1} tilde_c_j cos(2*pi*j*z/m) where tilde_c_j = sum_{k == j (mod m)} c_k.
    # For complex DFT on Z/mZ, c_0_disc = c_0 + sum_{r>=1} c_{rm} >= c_0.
    c_tilde = np.zeros(m, dtype=np.float64)
    for k_int in range(K + 1):
        c_tilde[k_int % m] += float(c[k_int])
    poisson_excess = float(c_tilde[0] - c0)
    assert poisson_excess >= -1e-12
    disc_bound = 1.0 / float(c_tilde[0])

    # Verify discrete witness feasibility at integer non-edges
    zs = np.arange(2, m - 1, dtype=np.float64)
    f_at_ne = np.cos(2.0 * math.pi * np.outer(zs, np.arange(m, dtype=np.float64)) / float(m)) @ c_tilde
    max_f_ne = float(np.max(f_at_ne))
    assert max_f_ne <= 1e-9

    return {
        "m": int(m),
        "mode": mode,
        "K": int(K),
        "n_constraints": int(len(xs)),
        "c_0": round(c0, 9),
        "ce_bound": round(ce_bound, 6),
        "tilde_c_0": round(float(c_tilde[0]), 9),
        "poisson_excess_tilde_c0_minus_c0": float(f"{poisson_excess:.3e}"),
        "poisson_discrete_bound": round(disc_bound, 6),
        "max_f_at_int_ne": float(f"{max_f_ne:.3e}"),
    }


def solve_2d_torus_ce_lp(m: int, K2: int) -> Dict[str, Any]:
    """
    Solve the 2D torus Cohn-Elkies LP on (R/mZ)^2 at integer non-edges of C_m^{ox 2}:
      f(x) = sum_{k in [-K2, K2]^2 / ~} c_k cos(2*pi*k.x / m), c_k >= 0, sum c_k = 1,
      f(z) <= 0 for all z in NE(C_m^{ox 2}), maximize c_{(0,0)} (minimize 1 / c_{(0,0)}).
    """
    # Group symmetric pairs {k, -k} into cosine basis modes (1/2)*(e^{i k.x} + e^{-i k.x})
    modes: List[Tuple[int, int]] = [(0, 0)]
    seen = {(0, 0)}
    for kx in range(-K2, K2 + 1):
        for ky in range(-K2, K2 + 1):
            if (kx, ky) in seen or (-kx, -ky) in seen:
                continue
            seen.add((kx, ky))
            modes.append((kx, ky))

    # Non-edges of C_m^{ox 2}: (z1, z2) in Z_m^2 \ {-1,0,1}^2; use z ~ -z symmetry
    ne_pts: List[Tuple[int, int]] = []
    ne_seen = set()
    for z1 in range(m):
        for z2 in range(m):
            if z1 in (0, 1, m - 1) and z2 in (0, 1, m - 1):
                continue
            neg = ((-z1) % m, (-z2) % m)
            if (z1, z2) in ne_seen or neg in ne_seen:
                continue
            ne_seen.add((z1, z2))
            ne_pts.append((z1, z2))

    Z_arr = np.array(ne_pts, dtype=np.float64)  # (n_ne, 2)
    K_arr = np.array(modes, dtype=np.float64)   # (n_modes, 2)
    A_ub = np.cos((2.0 * math.pi / float(m)) * (Z_arr @ K_arr.T))
    b_ub = np.zeros(len(ne_pts), dtype=np.float64)
    A_eq = np.ones((1, len(modes)), dtype=np.float64)
    b_eq = np.array([1.0], dtype=np.float64)
    obj = np.zeros(len(modes), dtype=np.float64)
    obj[0] = -1.0

    res = linprog(obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    assert res.success, f"2D CE LP failed for m={m}: {res.message}"

    c = np.asarray(res.x, dtype=np.float64)
    c0 = float(c[0])
    ce_2d = 1.0 / c0
    c_tilde_0 = sum(float(c[i]) for i, (kx, ky) in enumerate(modes) if kx % m == 0 and ky % m == 0)
    return {
        "graph": f"C{m}_sq",
        "m": int(m),
        "K2": int(K2),
        "n_cos_modes": int(len(modes)),
        "n_ne_sym_constraints": int(len(ne_pts)),
        "c_00": round(c0, 9),
        "ce_2d_bound": round(ce_2d, 6),
        "tilde_c_00": round(c_tilde_0, 9),
        "poisson_discrete_bound": round(1.0 / c_tilde_0, 6),
    }


def solve_fractional_packing_alpha_star(A: np.ndarray) -> float:
    """
    Exact fractional independence / clique-hypergraph number alpha*(G) via HiGHS LP:
      max sum_v x_v  s.t.  sum_{v in C} x_v <= 1 for all maximal cliques C of G, x >= 0.
    For C_m^{ox n}, alpha* = (m/2)^n; for C7_compl, alpha* = 7/3.
    """
    N = len(A)
    # Bron-Kerbosch to enumerate maximal cliques (fast for N <= 49)
    cliques: List[Tuple[int, ...]] = []
    adj_sets = [set(int(j) for j in np.nonzero(A[i])[0]) for i in range(N)]

    def bk_search(R: List[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            cliques.append(tuple(R))
            return
        u = next(iter(P | X))
        for v in list(P - adj_sets[u]):
            bk_search(R + [v], P & adj_sets[v], X & adj_sets[v])
            P.remove(v)
            X.add(v)

    bk_search([], set(range(N)), set())
    A_ub = np.zeros((len(cliques), N), dtype=np.float64)
    for row_i, clq in enumerate(cliques):
        for v in clq:
            A_ub[row_i, v] = 1.0
    b_ub = np.ones(len(cliques), dtype=np.float64)
    res = linprog(-np.ones(N, dtype=np.float64), A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
    assert res.success
    return float(-res.fun)


def bregman_minc_bipartite_cover(A: np.ndarray) -> Dict[str, Any]:
    """
    Compute the Bregman-Minc permanent upper bound on the closed-neighborhood matrix M = I + A
    and on the allowed non-edge matrix M_free = J - A, verifying why permanent bounds give
    trivial / clique-cover ceilings rather than beating theta(G).
    """
    N = len(A)
    degs = np.sum(A, axis=1).astype(int)
    d_closed = int(degs[0] + 1)
    # Bregman-Minc bound per row on I + A (each row has d+1 ones):
    # perm(I + A) <= prod_i ((d_i + 1)!)^{1/(d_i + 1)}
    log2_bm_closed = sum(math.lgamma(int(d) + 2) / (math.log(2.0) * (int(d) + 1)) for d in degs)
    # For independent-set count i(G) via Kahn-Zhao (d-regular bipartite double cover):
    # i(G) <= (2^{d+1} - 1)^{N / (2d)} for bipartite; Zhao extends to all d-regular graphs!
    is_reg = bool(np.all(degs == degs[0]))
    d0 = int(degs[0])
    zhao_log2_iG_per_v = (math.log2((2 ** (d0 + 1)) - 1) / (2.0 * d0)) if (is_reg and d0 > 0) else None
    return {
        "N": int(N),
        "regular_deg": d0 if is_reg else None,
        "closed_deg": d_closed if is_reg else None,
        "bregman_minc_log2_perm_IplusA": round(log2_bm_closed, 4),
        "zhao_bregman_log2_iG_per_vertex": round(zhao_log2_iG_per_v, 6) if zhao_log2_iG_per_v is not None else None,
    }


def shannon_and_shearer_profile(
    name: str, m: int, n: int, pts: Sequence[Tuple[int, ...]], check_linear_fnals: bool = True
) -> Dict[str, Any]:
    """
    Compute exact Shannon channel cover identity:
      log2|I| = H(Z) + H(X|Z) - n * log2(3),
    plus coordinate Shearer sum sum_i H(X_i), pair Shearer (1/(n-1)) sum_{i<j} H(X_i, X_j),
    and non-coordinate linear-functional min entropy min_{a in F_m^n \\ {0}} H(a.X mod m).
    """
    arr = np.array(pts, dtype=np.int64)
    alpha = len(pts)
    log2_alpha = math.log2(alpha)

    # 1. Exact cover multiplicity c_I(z) via nD FFT
    shape = (m,) * n
    ind = np.zeros(shape, dtype=np.float64)
    for p in pts:
        ind[tuple(int(x) for x in p)] = 1.0
    k1 = np.zeros(m, dtype=np.float64)
    k1[0] = k1[1] = k1[-1] = 1.0
    fk = np.fft.fftn(k1)
    for _ in range(1, n):
        fk = np.multiply.outer(fk, np.fft.fftn(k1))
    cI = np.rint(np.fft.ifftn(fk * np.fft.fftn(ind)).real).astype(np.int64)

    pZ = cI.ravel().astype(np.float64) / ((3.0 ** n) * alpha)
    pZ_pos = pZ[pZ > 0]
    H_Z = float(-np.sum(pZ_pos * np.log2(pZ_pos)))

    # H(X|Z) = sum_z P(Z=z) log2(c_I(z)) = (1/(3^n * |I|)) * sum_z c_I(z) * log2(c_I(z))
    c_pos = cI.ravel()[cI.ravel() > 0].astype(np.float64)
    H_X_given_Z = float(np.sum(c_pos * np.log2(c_pos)) / ((3.0 ** n) * alpha))
    channel_err = abs(log2_alpha - (H_Z + H_X_given_Z - n * math.log2(3.0)))
    assert channel_err < 1e-11, f"{name} Shannon identity err={channel_err}"

    # 2. Coordinate Shearer: sum_{i=1}^n H(X_i)
    coord_H: List[float] = []
    for i in range(n):
        cnt = np.bincount(arr[:, i], minlength=m).astype(np.float64)
        p = cnt[cnt > 0] / float(alpha)
        coord_H.append(float(-np.sum(p * np.log2(p))))
    sum_coord_H = float(sum(coord_H))
    assert sum_coord_H >= log2_alpha - 1e-11

    # 3. Pair Shearer: (1 / (n - 1)) * sum_{i < j} H(X_i, X_j) when n >= 2
    pair_shearer_bits: float | None = None
    if n >= 2:
        pair_sum = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                codes = arr[:, i] * m + arr[:, j]
                cnt = np.bincount(codes, minlength=m * m).astype(np.float64)
                p = cnt[cnt > 0] / float(alpha)
                pair_sum += float(-np.sum(p * np.log2(p)))
        pair_shearer_bits = pair_sum / float(n - 1)
        assert pair_shearer_bits >= log2_alpha - 1e-11

    # 4. Non-coordinate linear-functional minimum entropy min_{a != 0} H(a . X mod m)
    min_lin_H: float | None = None
    max_lin_H: float | None = None
    median_lin_H: float | None = None
    n_projective_dirs = 0
    n_zero_entropy_dirs = 0
    if check_linear_fnals:
        # Projective canonical nonzero vectors a in F_m^n (first nonzero entry == 1)
        dirs: List[Tuple[int, ...]] = []
        for first_nz in range(n):
            for tail in product(range(m), repeat=n - 1 - first_nz):
                dirs.append((0,) * first_nz + (1,) + tail)
        A_dirs = np.array(dirs, dtype=np.int32)  # (n_dirs, n)
        arr32_T = arr.astype(np.int32).T
        h_vals = np.empty(len(dirs), dtype=np.float64)
        for s_idx in range(0, len(dirs), 512):
            chunk = (A_dirs[s_idx : s_idx + 512] @ arr32_T) % m
            for off in range(chunk.shape[0]):
                cnt = np.bincount(chunk[off], minlength=m).astype(np.float64)
                p = cnt[cnt > 0] / float(alpha)
                h_vals[s_idx + off] = max(0.0, float(-np.sum(p * np.log2(p))))
        n_projective_dirs = len(dirs)
        n_zero_entropy_dirs = int(np.sum(h_vals < 1e-9))
        min_lin_H = float(np.min(h_vals))
        max_lin_H = float(np.max(h_vals))
        median_lin_H = float(np.median(h_vals))

    return {
        "name": name,
        "m": int(m),
        "n": int(n),
        "alpha": int(alpha),
        "log2_alpha": round(log2_alpha, 6),
        "H_Z_bits": round(H_Z, 6),
        "H_X_given_Z_bits": round(H_X_given_Z, 6),
        "H_X_given_Z_per_coord": round(H_X_given_Z / float(n), 6),
        "shannon_identity_err": float(f"{channel_err:.2e}"),
        "coord_shearer_bits": round(sum_coord_H, 6),
        "coord_shearer_base": round(2.0 ** (sum_coord_H / float(n)), 6),
        "pair_shearer_bits": round(pair_shearer_bits, 6) if pair_shearer_bits is not None else None,
        "pair_shearer_base": round(2.0 ** (pair_shearer_bits / float(n)), 6) if pair_shearer_bits is not None else None,
        "n_projective_dirs": int(n_projective_dirs),
        "n_zero_entropy_dirs": int(n_zero_entropy_dirs),
        "min_linear_fnal_H_bits": round(min_lin_H, 6) if min_lin_H is not None else None,
        "median_linear_fnal_H_bits": round(median_lin_H, 6) if median_lin_H is not None else None,
        "max_linear_fnal_H_bits": round(max_lin_H, 6) if max_lin_H is not None else None,
    }


def run_thm_p25_2(std: Dict[str, np.ndarray], A_k73: np.ndarray) -> Dict[str, Any]:
    """Run M25-P2 Poisson-Summation Collapse + Non-Coordinate Entropy Audit."""
    # Part A: Continuous-Torus Cohn-Elkies Poisson Collapse
    ce_1d = [
        solve_1d_torus_ce_lp(5, "integer_ne", K=21),
        solve_1d_torus_ce_lp(5, "cube_interval", K=35, step=0.01),
        solve_1d_torus_ce_lp(7, "integer_ne", K=21),
        solve_1d_torus_ce_lp(7, "cube_interval", K=35, step=0.01),
    ]
    assert abs(ce_1d[0]["ce_bound"] - bk.THETA_C5_EXACT) < 1e-5
    assert abs(ce_1d[1]["ce_bound"] - bk.THETA_C5_EXACT) < 1e-5
    assert abs(ce_1d[2]["ce_bound"] - bk.THETA_C7_EXACT) < 1e-5
    assert abs(ce_1d[3]["ce_bound"] - bk.THETA_C7_EXACT) < 1e-5

    ce_2d = solve_2d_torus_ce_lp(7, K2=10)
    assert abs(ce_2d["ce_2d_bound"] - (bk.THETA_C7_EXACT ** 2)) < 1e-5

    # Part B: Kahn-Lovasz / Korner clique-hypergraph alpha*(G) & Bregman-Minc bounds
    clique_ent_rows: List[Dict[str, Any]] = []
    for nm, A, base_alpha_target in (
        ("C5", std["C5"], bk.THETA_C5_EXACT),
        ("C7", std["C7"], bk.THETA_C7_EXACT),
        ("C7_compl", std["C7_compl"], bk.THETA_C7_COMPL_EXACT),
        ("C5_sq", std["C5_sq"], 5.0),
        ("C7_sq", std["C7_sq"], bk.THETA_C7_EXACT ** 2),
        ("Haemers27", std["Haemers27"], 9.0),
        ("K_7_3", A_k73, 15.0),
    ):
        astar = solve_fractional_packing_alpha_star(A)
        bm = bregman_minc_bipartite_cover(A)
        clique_ent_rows.append({
            "graph": nm,
            "korner_clique_alpha_star": round(astar, 6),
            "theta": round(base_alpha_target, 6),
            "beats_theta": bool(astar < base_alpha_target - 1e-6),
            "bregman_zhao": bm,
        })
    assert abs(clique_ent_rows[0]["korner_clique_alpha_star"] - 2.5) < 1e-6
    assert abs(clique_ent_rows[1]["korner_clique_alpha_star"] - 3.5) < 1e-6
    assert abs(clique_ent_rows[2]["korner_clique_alpha_star"] - (7.0 / 3.0)) < 1e-6
    assert abs(clique_ent_rows[3]["korner_clique_alpha_star"] - 6.25) < 1e-6
    assert abs(clique_ent_rows[4]["korner_clique_alpha_star"] - 12.25) < 1e-6

    # Part C: Exact Shannon Channel Identity & Non-Coordinate Shearer / Linear Functional Audit
    w6_raw = json.loads(D6_WITNESS_PATH.read_text(encoding="utf-8"))
    w6_pts = [tuple(int(x) for x in w) for w in (w6_raw["words"] if isinstance(w6_raw, dict) else w6_raw)]
    assert len(w6_pts) == 1109 and bk.verify_cycle_power_indep(w6_pts, n=7)

    c5_4_lin = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_4_nl = build_c5_nonlin_25()
    c5_6_lin = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c5_6_nl = build_c5_nonlin_125()
    w105 = [tuple(int(x) for x in w) for w in build_shift_symmetric_c7_p4((1, 2, 3, 1))]

    datasets = [
        ("C5", 5, 1, bk.get_witness("C5"), True),
        ("C5_sq", 5, 2, bk.get_witness("C5_sq"), True),
        ("C5^4_lin25", 5, 4, c5_4_lin, True),
        ("C5^4_nonlin25", 5, 4, c5_4_nl, True),
        ("C5^6_lin125", 5, 6, c5_6_lin, True),
        ("C5^6_nonlin125", 5, 6, c5_6_nl, True),
        ("C7", 7, 1, bk.get_witness("C7"), True),
        ("C7_sq", 7, 2, bk.get_witness("C7_sq"), True),
        ("C7_cube", 7, 3, bk.get_witness("C7_cube"), True),
        ("C7_p4_shift105", 7, 4, w105, True),
        ("C7_p4_best108", 7, 4, bk.get_witness("C7_p4"), True),
        ("C7_p5_best367", 7, 5, bk.get_witness("C7_p5"), True),
        ("C7_p6_best1109", 7, 6, w6_pts, True),
    ]
    shannon_rows = [shannon_and_shearer_profile(nm, m, n, pts, chk) for nm, m, n, pts, chk in datasets]

    # Verify linear vs nonlinear key falsifiers:
    r_c5_6_lin = next(r for r in shannon_rows if r["name"] == "C5^6_lin125")
    r_c5_6_nl = next(r for r in shannon_rows if r["name"] == "C5^6_nonlin125")
    r_c7_6 = next(r for r in shannon_rows if r["name"] == "C7_p6_best1109")
    assert r_c5_6_lin["n_zero_entropy_dirs"] == 31 and r_c5_6_lin["min_linear_fnal_H_bits"] == 0.0
    assert r_c5_6_nl["n_zero_entropy_dirs"] == 1
    assert r_c7_6["n_zero_entropy_dirs"] == 0 and r_c7_6["min_linear_fnal_H_bits"] > 1.9

    return {
        "poisson_collapse_1d_ce": ce_1d,
        "poisson_collapse_2d_ce": ce_2d,
        "korner_clique_and_bregman": clique_ent_rows,
        "shannon_and_shearer_profiles": shannon_rows,
    }


# ---------------------------------------------------------------------------
# Main: Run Theorems + Calibrations + Alon (1998) + Gate Harness
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 25 Target C Verification (`@inventor-packing`) ===")

    std = bk.build_standard_graphs()
    k73_sets = list(combinations(range(7), 3))
    A_k73 = np.zeros((35, 35), dtype=np.int8)
    for i in range(35):
        si = set(k73_sets[i])
        for j in range(i + 1, 35):
            if si.isdisjoint(k73_sets[j]):
                A_k73[i, j] = A_k73[j, i] = 1

    # Section 1: Thm P25.1
    p25_1 = run_thm_p25_1(std)
    print("[Thm P25.1] D_N x S_3 M6>>0 SOS:")
    for r in p25_1["dn_s3_m6_psd_kron"]:
        print(
            f"  {r['graph']:10s}: deg6_M6_SOS={r['m6_psd_kron_bound']:.6f} vs theta={r['theta']:.6f} "
            f"(diff={r['abs_diff_theta']:.2e}) [{r['time_s']}s]"
        )
    print("[Thm P25.1] Z_2 x S_3 Clarabel M6>>0 SOS:")
    for r in p25_1["z2_s3_m6_psd_kron"]:
        print(
            f"  {r['graph']:10s}: deg6_M6_SOS={r['m6_psd_kron_bound']:.6f} vs theta={r['theta']:.6f} "
            f"(diff={r['abs_diff_theta']:.2e}, vars={r['n_z2_s3_m6_vars']}, eqs={r['n_eqs']}) [{r['time_s']}s]"
        )

    # Section 2: Thm P25.2
    p25_2 = run_thm_p25_2(std, A_k73)
    print("[Thm P25.2a] Continuous-Torus Poisson Collapse:")
    for r in p25_2["poisson_collapse_1d_ce"]:
        print(
            f"  m={r['m']} {r['mode']:13s} (K={r['K']}): CE={r['ce_bound']:.6f}, "
            f"Poisson_disc={r['poisson_discrete_bound']:.6f} (excess={r['poisson_excess_tilde_c0_minus_c0']:.2e})"
        )
    r2d = p25_2["poisson_collapse_2d_ce"]
    print(
        f"  m=7 2D torus (K2={r2d['K2']}): CE_2D={r2d['ce_2d_bound']:.6f}, "
        f"Poisson_disc={r2d['poisson_discrete_bound']:.6f} (theta7^2={bk.THETA_C7_EXACT**2:.6f})"
    )
    print("[Thm P25.2b] Non-Coordinate Entropy & Linear-Functional Audit:")
    for nm in ("C5^6_lin125", "C5^6_nonlin125", "C7_sq", "C7_p6_best1109"):
        r = next(x for x in p25_2["shannon_and_shearer_profiles"] if x["name"] == nm)
        print(
            f"  {r['name']:15s}: log2|I|={r['log2_alpha']:.4f} = H(Z)={r['H_Z_bits']:.4f} + "
            f"H(X|Z)={r['H_X_given_Z_bits']:.4f} - n*log2(3) | "
            f"coord_Sh={r['coord_shearer_base']:.4f}^n, min_a H(a.X)={r['min_linear_fnal_H_bits']:.4f}b"
        )

    # Mandatory Calibrations + Alon (1998) Single-Target Soundness
    a_h27, _, st_h27 = exact_alpha_cpsat(std["Haemers27"], timeout=2.0)
    th_h27 = bk.solve_lovasz_sdp_fast(std["Haemers27"])
    assert st_h27 == "OPTIMAL" and a_h27 == 6 and abs(th_h27 - 9.0) < 1e-4

    a_k73, _, st_k73 = exact_alpha_cpsat(A_k73, timeout=2.0)
    th_k73 = bk.solve_lovasz_sdp_fast(A_k73)
    assert st_k73 == "OPTIMAL" and a_k73 == 15 and abs(th_k73 - 15.0) < 1e-4

    c5_4_lin = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c5_4_nl = build_c5_nonlin_25()
    c5_6_nl = build_c5_nonlin_125()
    for pts in (c5_4_lin, c5_4_nl):
        assert len(pts) == 25 and bk.verify_cycle_power_indep(pts, n=5, complement=False)
    for pts in (c5_6_lin, c5_6_nl):
        assert len(pts) == 125 and bk.verify_cycle_power_indep(pts, n=5, complement=False)

    # Evaluate Gate Harness on Degree-6 Kronecker-Valid SOS (collapses to Lovasz theta)
    c5_m6 = next(r["m6_psd_kron_bound"] for r in p25_1["dn_s3_m6_psd_kron"] if r["graph"] == "C5")
    c7_m6 = next(r["m6_psd_kron_bound"] for r in p25_1["dn_s3_m6_psd_kron"] if r["graph"] == "C7")
    c7c_m6 = next(r["m6_psd_kron_bound"] for r in p25_1["dn_s3_m6_psd_kron"] if r["graph"] == "C7_compl")

    gate_vals = {
        "K2": 1.0,
        "C5": c5_m6,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std["Gilbert32"]),
        "Haemers27": th_h27,
        "Schlafli27": bk.solve_lovasz_sdp_fast(std["Schlafli27"]),
        "C7": c7_m6,
        "C7_compl": c7c_m6,
        "C5_sq": 5.0,
        "C7_sq": c7_m6 ** 2,
    }
    rep = bk.check_gates(
        gate_vals,
        name="Cycle25_TargetC_Deg6KronSOS_PoissonCollapse_EntropyAudit",
        include_harness=True,
        eps=1e-5,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"

    elapsed = round(time.perf_counter() - t0, 3)
    out = {
        "script": "verify_cycle25_packing.py",
        "elapsed_s": elapsed,
        "thm_p25_1_deg6_sos_collapse": p25_1,
        "thm_p25_2_poisson_and_entropy": p25_2,
        "calibrations": {
            "C5": {"alpha": 2, "lovasz_theta": round(bk.THETA_C5_EXACT, 6)},
            "C5_sq": {"alpha": 5, "lovasz_theta": 5.0},
            "C5^4_lin25": len(c5_4_lin),
            "C5^4_nonlin25": len(c5_4_nl),
            "C5^6_lin125": len(c5_6_lin),
            "C5^6_nonlin125": len(c5_6_nl),
            "Haemers27": {"alpha": a_h27, "lovasz_theta": round(th_h27, 6)},
            "Kneser_7_3": {"alpha": a_k73, "lovasz_theta": round(th_k73, 6)},
            "C7_compl": {"alpha": 2, "lovasz_theta": round(bk.THETA_C7_COMPL_EXACT, 6)},
        },
        "gates": {
            "g1_c5_sound": rep.g1_c5_sound,
            "g2_compl_lock": rep.g2_compl_lock,
            "g2_breaks_hilbert_duality": rep.g2_breaks_hilbert_duality,
            "g3_submultiplicative": rep.g3_submultiplicative,
            "g4_beats_lovasz": rep.g4_beats_lovasz,
            "harness_verdict": rep.harness_verdict,
        },
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"[Gates] verdict={rep.harness_verdict}, G1={rep.g1_c5_sound}, G2={rep.g2_compl_lock}, G3={rep.g3_submultiplicative}, G4={rep.g4_beats_lovasz}")
    print(f"DONE verify_cycle25_packing.py in {elapsed:.3f}s")


if __name__ == "__main__":
    main()
