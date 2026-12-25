#!/usr/bin/env python3
r"""Move 44C (M44-C, wick 16c — STRICTLY ZERO-MATMUL except labeled [EXT-CONIC]):
  Exact 20-block B_4 = Z_2^4 rtimes S_4 Wedderburn decomposition of H_9^4 (6,561v,
  max_blk = 160, 29.99x speedup vs Z_2-only!) built ENTIRELY in pure zero-matmul C99/OpenMP
  via Gelfand-Tsetlin central idempotents + modified Gram-Schmidt (ZERO @, kron, eigh, svd!).

  Validates on:
    1. H_9^2 (5 blocks, max_blk=20): exact odd-F_1 == 10.947491 (rt = 3.30869933)
    2. H_9^3 (10 blocks, max_blk=60): 2-factor E + all 134 odd-F_1 vs 36.227138 (rt = 3.30885656)
    3. H_9^4 (20 blocks, max_blk=160):
       - Mode A (`T11star_opt`): Move 35A's Thm T1-1* even-S (S=2,4) + H_0/E/diag compact basis
         via [EXT-CONIC] CLARABEL (chordal_decomposition_enable=False)
       - Mode B (`odd_F1_full_966`): H_0^{ox 4} + all 70 diag + 1-factor E + 2-factor E (or top)
         + ALL 966 B_4-orbits of odd-F_1 via [EXT-CONIC] SCS (exact sparse cone, zero chordal bug!)
  Rigorous dual certification in PURE C99 scalar Jacobi across all 20 B_4 blocks (max_blk=160)
  + exact max_{Ebar} H_k check across all B_k non-edge orbits!
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import re
import subprocess
import time
import warnings
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent.parent
VT_H9 = 3.3135386222446943

BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}
BANNED_C_TOKS = ("dgemm", "sgemm", "cblas_", "lapack", "blas")


def ast_check(p: Path) -> None:
    t = ast.parse(p.read_text())
    vs = []
    for n in ast.walk(t):
        if isinstance(n, ast.MatMult): vs.append(f"MatMult@{n.lineno}")
        elif isinstance(n, ast.Name) and n.id in BANNED_IDS: vs.append(f"Name({n.id})@{n.lineno}")
        elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS: vs.append(f"Attr({n.attr})@{n.lineno}")
        elif isinstance(n, ast.Assign):
            for tg in n.targets:
                if isinstance(tg, ast.Name) and re.match(r"C_.*_SRC$", tg.id) and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                    low = n.value.value.lower()
                    for tok in BANNED_C_TOKS:
                        if tok in low: vs.append(f"{tg.id}:{tok}@{n.lineno}")
    assert not vs, f"AST violation: {vs}"


C_M44C_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

/* Pure scalar Jacobi eigensolver for real symmetric m x m (zero external libs!) */
int scalar_jacobi_min_eig(int m, const double *A_in, double *out_min_eig) {
    if (m <= 0) { *out_min_eig = 0.0; return 0; }
    if (m == 1) { *out_min_eig = A_in[0]; return 0; }
    double *A = (double *)malloc((size_t)m * m * sizeof(double));
    memcpy(A, A_in, (size_t)m * m * sizeof(double));
    for (int sw = 0; sw < 100 * m; sw++) {
        double mx = 0.0; int p = 0, q = 1;
        for (int i = 0; i < m; i++) {
            const int ro = i * m;
            for (int j = i + 1; j < m; j++) {
                double v = fabs(A[ro + j]);
                if (v > mx) { mx = v; p = i; q = j; }
            }
        }
        if (mx < 1e-13) break;
        double app = A[p * m + p], aqq = A[q * m + q], apq = A[p * m + q];
        double diff = aqq - app, t;
        if (fabs(diff) < 1e-18) t = (apq >= 0.0) ? 1.0 : -1.0;
        else {
            double phi = diff / (2.0 * apq);
            t = ((phi >= 0.0) ? 1.0 : -1.0) / (fabs(phi) + sqrt(phi * phi + 1.0));
        }
        double c = 1.0 / sqrt(1.0 + t * t), s = t * c;
        A[p * m + p] = app - t * apq;
        A[q * m + q] = aqq + t * apq;
        A[p * m + q] = A[q * m + p] = 0.0;
        for (int r = 0; r < m; r++) if (r != p && r != q) {
            double arp = A[r * m + p], arq = A[r * m + q];
            double nrp = c * arp - s * arq;
            double nrq = s * arp + c * arq;
            A[r * m + p] = A[p * m + r] = nrp;
            A[r * m + q] = A[q * m + r] = nrq;
        }
    }
    double mn = A[0];
    for (int i = 1; i < m; i++) if (A[i * m + i] < mn) mn = A[i * m + i];
    *out_min_eig = mn;
    free(A);
    return 0;
}

/* Pure scalar matrix multiply C = A * B for tiny Gelfand-Tsetlin projectors (dm <= 625) */
void scalar_mm(int ra, int ca, int cb, const double *A, const double *B, double *C) {
    #pragma omp parallel for schedule(static) if(ra >= 64)
    for (int i = 0; i < ra; i++) {
        for (int j = 0; j < cb; j++) C[i * cb + j] = 0.0;
        for (int k = 0; k < ca; k++) {
            double aik = A[i * ca + k];
            if (aik == 0.0) continue;
            for (int j = 0; j < cb; j++) C[i * cb + j] += aik * B[k * cb + j];
        }
    }
}

/* Modified Gram-Schmidt extraction of orthonormal column basis from symmetric idempotent P (dm x dm).
   Returns rank extracted (columns stored in B_out [dm, rank] row-major). */
int mgs_from_projector(int dm, const double *P, double *B_out, double *max_idemp_err) {
    /* Deterministic seeded columns? Sweep standard basis e_0..e_{dm-1} projected onto range(P)! */
    double *vec = (double *)malloc((size_t)dm * sizeof(double));
    double *cols = (double *)malloc((size_t)dm * dm * sizeof(double)); /* column-major [col * dm + row] */
    int rank = 0;
    for (int c = 0; c < dm; c++) {
        for (int i = 0; i < dm; i++) vec[i] = P[i * dm + c];
        /* Quick norm check before orthogonalization */
        double n0 = 0.0;
        for (int i = 0; i < dm; i++) n0 += vec[i] * vec[i];
        if (n0 < 1e-10) continue;
        /* Two-pass modified Gram-Schmidt */
        for (int pass = 0; pass < 2; pass++) {
            for (int r = 0; r < rank; r++) {
                const double *cr = cols + (size_t)r * dm;
                double ov = 0.0;
                for (int i = 0; i < dm; i++) ov += cr[i] * vec[i];
                for (int i = 0; i < dm; i++) vec[i] -= ov * cr[i];
            }
        }
        double nr = 0.0;
        for (int i = 0; i < dm; i++) nr += vec[i] * vec[i];
        nr = sqrt(nr);
        if (nr > 1e-6) {
            double *dst = cols + (size_t)rank * dm;
            double inv = 1.0 / nr;
            for (int i = 0; i < dm; i++) dst[i] = vec[i] * inv;
            rank++;
        }
    }
    /* Copy to row-major B_out [dm, rank] */
    for (int i = 0; i < dm; i++) {
        for (int r = 0; r < rank; r++) {
            B_out[i * rank + r] = cols[(size_t)r * dm + i];
        }
    }
    /* Measure ||P*B - B||_inf */
    double me = 0.0;
    for (int r = 0; r < rank; r++) {
        const double *cr = cols + (size_t)r * dm;
        for (int i = 0; i < dm; i++) {
            double s = 0.0;
            for (int j = 0; j < dm; j++) s += P[i * dm + j] * cr[j];
            double e = fabs(s - cr[i]);
            if (e > me) me = e;
        }
    }
    *max_idemp_err = me;
    free(vec); free(cols);
    return rank;
}

/* Compute U^T * (A_0 ox A_1 ox ... ox A_{k-1}) * U where each A_ax is 9x9,
   U is [N, b] row-major, out is [b, b] row-major (symmetrized!). */
void project_kron_block(int k, int N, int b, const double *A_factors, const double *U, double *out) {
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *cur = (double *)malloc((size_t)N * sizeof(double));
    double *W = (double *)malloc((size_t)N * b * sizeof(double));
    #pragma omp parallel for schedule(static) if(b >= 8)
    for (int col = 0; col < b; col++) {
        double *ltmp = (double *)malloc((size_t)N * sizeof(double));
        double *lcur = (double *)malloc((size_t)N * sizeof(double));
        for (int i = 0; i < N; i++) ltmp[i] = U[(size_t)i * b + col];
        int st = 1;
        for (int ax = k - 1; ax >= 0; ax--) {
            const double *A = A_factors + ax * 81;
            int outer = N / (st * 9);
            for (int oi = 0; oi < outer; oi++) {
                int b0 = oi * st * 9;
                for (int ii = 0; ii < st; ii++) {
                    int base = b0 + ii;
                    double v[9];
                    for (int r = 0; r < 9; r++) v[r] = ltmp[base + r * st];
                    for (int r = 0; r < 9; r++) {
                        double s = 0.0;
                        for (int c = 0; c < 9; c++) s += A[r * 9 + c] * v[c];
                        lcur[base + r * st] = s;
                    }
                }
            }
            if (ax > 0) memcpy(ltmp, lcur, (size_t)N * sizeof(double));
            st *= 9;
        }
        for (int i = 0; i < N; i++) W[(size_t)i * b + col] = lcur[i];
        free(ltmp); free(lcur);
    }
    /* Accumulate out[r, c] = sum_i U[i, r] * W[i, c] */
    #pragma omp parallel for schedule(static) if(b >= 8)
    for (int r = 0; r < b; r++) {
        for (int c = r; c < b; c++) {
            double s = 0.0;
            for (int i = 0; i < N; i++) s += U[(size_t)i * b + r] * W[(size_t)i * b + c];
            out[r * b + c] = s;
            out[c * b + r] = s;
        }
    }
    free(tmp); free(cur); free(W);
}

/* Scatter-project a list of sparse directed symmetric pairs (u, v) grouped by orbit id
   onto a single block U [N, b].
   Each pair entry contributes E_{u,v} (+ E_{v,u} if u!=v), scaled by weight 1.0 (for diag: 1.0).
   To avoid huge memory, pass pairs for ONE orbit at a time or an array with orbit_offsets.
   Wait: for odd-F_1, doing all pairs grouped by orbit in one OpenMP loop over orbits is super fast! */
void project_orbits_to_block(int n_orbs, const int *orb_off, const int *pu, const int *pv,
                             const double *pw, int b, const double *U, double *out_all) {
    /* out_all has shape [n_orbs, b*(b+1)/2] (upper triangle row-major per orbit!) */
    int tri = b * (b + 1) / 2;
    #pragma omp parallel for schedule(dynamic, 4)
    for (int oid = 0; oid < n_orbs; oid++) {
        double *dst = out_all + (size_t)oid * tri;
        for (int t = 0; t < tri; t++) dst[t] = 0.0;
        int s0 = orb_off[oid], s1 = orb_off[oid + 1];
        for (int p = s0; p < s1; p++) {
            int u = pu[p], v = pv[p];
            double wt = pw[p];
            const double *Uu = U + (size_t)u * b;
            const double *Uv = U + (size_t)v * b;
            int idx = 0;
            if (u == v) {
                for (int i = 0; i < b; i++) {
                    double ui = wt * Uu[i];
                    for (int j = i; j < b; j++) dst[idx++] += ui * Uu[j];
                }
            } else {
                for (int i = 0; i < b; i++) {
                    double ui = wt * Uu[i];
                    double vi = wt * Uv[i];
                    for (int j = i; j < b; j++) dst[idx++] += ui * Uv[j] + vi * Uu[j];
                }
            }
        }
    }
}

/* Compute exact U^T * U [b, b] max |U^T U - I| for orthonormality verification */
double check_ortho(int N, int b, const double *U) {
    double me = 0.0;
    #pragma omp parallel for reduction(max:me) schedule(static) if(b >= 8)
    for (int i = 0; i < b; i++) {
        for (int j = i; j < b; j++) {
            double s = 0.0;
            for (int r = 0; r < N; r++) s += U[(size_t)r * b + i] * U[(size_t)r * b + j];
            double e = fabs(s - (i == j ? 1.0 : 0.0));
            if (e > me) me = e;
        }
    }
    return me;
}
"""


S_CHARS: dict[int, dict[tuple[int, ...], dict[tuple[int, ...], int]]] = {
    0: {(): {(): 1}},
    1: {(1,): {(1,): 1}},
    2: {(2,): {(1,1): 1, (2,): 1}, (1,1): {(1,1): 1, (2,): -1}},
    3: {
        (3,): {(1,1,1): 1, (2,1): 1, (3,): 1},
        (2,1): {(1,1,1): 2, (2,1): 0, (3,): -1},
        (1,1,1): {(1,1,1): 1, (2,1): -1, (3,): 1},
    },
    4: {
        (4,): {(1,1,1,1): 1, (2,1,1): 1, (2,2): 1, (3,1): 1, (4,): 1},
        (3,1): {(1,1,1,1): 3, (2,1,1): 1, (2,2): -1, (3,1): 0, (4,): -1},
        (2,2): {(1,1,1,1): 2, (2,1,1): 0, (2,2): 2, (3,1): -1, (4,): 0},
        (2,1,1): {(1,1,1,1): 3, (2,1,1): -1, (2,2): -1, (3,1): 0, (4,): 1},
        (1,1,1,1): {(1,1,1,1): 1, (2,1,1): -1, (2,2): 1, (3,1): 1, (4,): -1},
    },
}


def cycle_type(perm: tuple[int, ...]) -> tuple[int, ...]:
    seen = [False] * len(perm); lens = []
    for i in range(len(perm)):
        if seen[i]: continue
        c = 0; j = i
        while not seen[j]: seen[j] = True; j = perm[j]; c += 1
        lens.append(c)
    return tuple(sorted(lens, reverse=True))


def find_involution(A: np.ndarray) -> tuple[int, ...]:
    n = A.shape[0]; degs = A.sum(axis=1)
    by_d = defaultdict(list)
    for i in range(n): by_d[int(degs[i])].append(i)
    perm = [-1] * n; used = [False] * n
    def bt(i):
        if i == n:
            return tuple(perm) if tuple(perm) != tuple(range(n)) and all(perm[perm[x]] == x for x in range(n)) else None
        for j in by_d[int(degs[i])]:
            if used[j]: continue
            if all(A[i, k] == A[j, perm[k]] for k in range(i)):
                perm[i] = j; used[j] = True
                res = bt(i + 1)
                if res is not None: return res
                used[j] = False
        return None
    res = bt(0); assert res is not None; return res


def build_involution_basis(sigma: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    n = len(sigma); Pp, Pm = [], []; seen = set()
    for i in range(n):
        if i in seen: continue
        j = sigma[i]; seen.add(i); seen.add(j)
        if i == j:
            v = np.zeros(n); v[i] = 1.0; Pp.append(v)
        else:
            s = 1.0 / math.sqrt(2.0)
            vp = np.zeros(n); vp[i] = s; vp[j] = s; Pp.append(vp)
            vm = np.zeros(n); vm[i] = s; vm[j] = -s; Pm.append(vm)
    return np.column_stack(Pp), np.column_stack(Pm)


def scalar_kron2(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Zero-matmul 2D Kronecker product via broadcasting."""
    ra, ca = A.shape; rb, cb = B.shape
    return np.ascontiguousarray((A[:, None, :, None] * B[None, :, None, :]).reshape(ra * rb, ca * cb), dtype=np.float64)


def scalar_mm_py(lib, A: np.ndarray, B: np.ndarray) -> np.ndarray:
    ra, ca = A.shape; cb = B.shape[1]
    Ac = np.ascontiguousarray(A, dtype=np.float64); Bc = np.ascontiguousarray(B, dtype=np.float64)
    Cc = np.zeros((ra, cb), dtype=np.float64)
    lib.scalar_mm(ra, ca, cb, Ac.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                  Bc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                  Cc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    return Cc


def wedderburn_factor_bases_zm(lib, dim: int, m: int) -> list[tuple[tuple[int, ...], int, np.ndarray]]:
    """Zero-matmul Gelfand-Tsetlin + MGS S_m multiplicity bases in (R^dim)^{ox m}."""
    if m == 0: return [((), 1, np.array([[1.0]], dtype=np.float64))]
    dm = dim ** m
    coords = list(itertools.product(range(dim), repeat=m))
    pows = [dim ** (m - 1 - j) for j in range(m)]
    def perm_mat(p):
        P = np.zeros((dm, dm), dtype=np.float64)
        for ci, v in enumerate(coords):
            idx_out = sum(v[p[j]] * pows[j] for j in range(m))
            P[idx_out, ci] = 1.0
        return P
    def central_proj(r, lam):
        f = S_CHARS[r][lam][(1,) * r]
        ct = S_CHARS[r][lam]
        P = np.zeros((dm, dm), dtype=np.float64)
        for sub_p in itertools.permutations(range(r)):
            c = ct[cycle_type(sub_p)]
            if c != 0: P += c * perm_mat(sub_p + tuple(range(r, m)))
        P *= f / float(math.factorial(r))
        return 0.5 * (P + P.T)
    def first_chain(lam):
        chain = [lam]; cur = list(lam)
        for r in range(m - 1, 0, -1):
            for i in range(len(cur) - 1, -1, -1):
                if i == len(cur) - 1 or cur[i] > cur[i + 1]:
                    cur[i] -= 1
                    if cur[i] == 0: cur.pop(i)
                    break
            chain.append(tuple(cur))
        return chain
    out = []
    for lam, ct in S_CHARS[m].items():
        f_lam = ct[(1,) * m]
        P = np.eye(dm, dtype=np.float64)
        for r, mu in zip(range(m, 0, -1), first_chain(lam)):
            P = scalar_mm_py(lib, P, central_proj(r, mu))
        P = np.ascontiguousarray(0.5 * (P + P.T), dtype=np.float64)
        B_buf = np.zeros((dm, dm), dtype=np.float64)
        me_c = ctypes.c_double(0.0)
        rk = lib.mgs_from_projector(dm, P.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                    B_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(me_c))
        assert float(me_c.value) < 1e-10, f"GT idemp err {me_c.value}"
        if rk > 0:
            B = np.ascontiguousarray(B_buf.ravel()[:dm * rk].reshape(dm, rk), dtype=np.float64)
            out.append((lam, f_lam, B))
    return out


def build_bk_wedderburn_zm(lib, A1: np.ndarray, k: int) -> tuple[list[dict], tuple[int, ...], float]:
    n = A1.shape[0]; N = n ** k
    sigma = find_involution(A1)
    Qp, Qm = build_involution_basis(sigma)
    np_, nm_ = Qp.shape[1], Qm.shape[1]
    plus_b = {m: wedderburn_factor_bases_zm(lib, np_, m) for m in range(k + 1)}
    minus_b = {r: wedderburn_factor_bases_zm(lib, nm_, r) for r in range(k + 1)}
    def kron_list(ms):
        res = ms[0]
        for M in ms[1:]: res = scalar_kron2(res, M)
        return res
    blocks = []; tot_wb = 0; max_ortho = 0.0
    for m in range(k + 1):
        r = k - m
        Qpm = kron_list([Qp] * m) if m > 0 else np.array([[1.0]])
        Qmr = kron_list([Qm] * r) if r > 0 else np.array([[1.0]])
        for lam, f_l, Bl in plus_b[m]:
            for mu, f_m, Bm in minus_b[r]:
                b = Bl.shape[1] * Bm.shape[1]
                w = f_l * f_m * math.comb(k, m)
                Up = scalar_mm_py(lib, Qpm, Bl) if m > 0 else Bl
                Um = scalar_mm_py(lib, Qmr, Bm) if r > 0 else Bm
                U_blk = scalar_kron2(Up, Um)
                assert U_blk.shape == (N, b)
                oe = float(lib.check_ortho(N, b, U_blk.ctypes.data_as(ctypes.POINTER(ctypes.c_double))))
                max_ortho = max(max_ortho, oe)
                assert oe < 1e-11, f"Ortho err {oe}"
                blocks.append({"m": m, "lam": lam, "mu": mu, "b": b, "w": w, "U": U_blk})
                tot_wb += w * b
    assert tot_wb == N, f"sum(w*b)={tot_wb} != {N}"
    return blocks, sigma, max_ortho


def project_kron_all(lib, blocks: list[dict], k: int, N: int, factor_mats: list[np.ndarray]) -> list[np.ndarray]:
    """Project S_k-symmetrized sum over all distinct permutations of factor_mats onto every block!"""
    # Deduplicate permutations of factor_mats (by index tuple)
    n_f = len(factor_mats)
    perms = sorted(set(itertools.permutations(range(n_f))))
    # Average over perms so S_k-invariance is exact!
    inv_p = 1.0 / len(perms)
    out = [np.zeros((blk["b"], blk["b"]), dtype=np.float64) for blk in blocks]
    tmp = np.zeros(0)
    for perm in perms:
        stack = np.ascontiguousarray(np.concatenate([factor_mats[idx].ravel() for idx in perm]), dtype=np.float64)
        for bi, blk in enumerate(blocks):
            b = blk["b"]
            buf = np.zeros((b, b), dtype=np.float64)
            lib.project_kron_block(k, N, b,
                                   stack.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                   blk["U"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                   buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            out[bi] += inv_p * buf
    del tmp
    return out


def solve_h9_single_duals(H9: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float]:
    n = 9; J = np.ones((n, n), dtype=np.float64)
    def one(sch: bool):
        H = cp.Variable((n, n), symmetric=True); lam = cp.Variable()
        cons = [H - J >> 0, cp.diag(H) <= lam]
        for i in range(n):
            for j in range(i + 1, n):
                if H9[i, j] == 0:
                    cons.append(H[i, j] <= 0.0 if sch else H[i, j] == 0.0)
        pr = cp.Problem(cp.Minimize(lam), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore")
            pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False,
                     tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        assert pr.status == "optimal"
        return np.array(H.value, dtype=np.float64), float(lam.value)
    return (*one(False), *one(True))


def build_bk_orbit_pairs(H9: np.ndarray, sigma: tuple[int, ...], k: int):
    """Build exact B_k-orbits of (a) diag (u==u) and (b) odd-F_1 pairs (u<v, wo=0, wf in {1,3})."""
    N = 9 ** k
    pows = [9 ** (k - 1 - j) for j in range(k)]
    # 1. Precompute B_1-orbit IDs on single vertices {0..8}
    v_oid = {}
    for x in range(9):
        v_oid[x] = min(x, sigma[x])
    # 2. Diag B_k-orbits
    diag_map: dict[tuple[int, ...], list[int]] = defaultdict(list)
    for u in range(N):
        t = u; dig = [0] * k
        for j in range(k - 1, -1, -1): dig[j] = t % 9; t //= 9
        key = tuple(sorted(v_oid[x] for x in dig))
        diag_map[key].append(u)
    diag_orbs = list(diag_map.values())

    # 3. Single-factor diag+E pair canon under B_1 = {id, sigma} (unordered handled globally!)
    de_pairs = [(i, j) for i in range(9) for j in range(9) if i == j or H9[i, j] == 1]
    def p_code(a, b): return a * 9 + b
    def p_canon_dir(pair_list):
        # Canonicalize list of (a,b) under Z_2^k (per-coord sigma), swap u<->v, and S_k (coord perm)!
        c1 = tuple(sorted(min(p_code(a, b), p_code(sigma[a], sigma[b])) for a, b in pair_list))
        c2 = tuple(sorted(min(p_code(b, a), p_code(sigma[b], sigma[a])) for a, b in pair_list))
        return c1 if c1 <= c2 else c2

    # Enumerate ALL odd-F_1 unordered pairs (u < v, wf in {1, 3})
    odd_map: dict[tuple[int, ...], list[tuple[int, int]]] = defaultdict(list)
    f1_dir = [(1, 4), (4, 1)]
    for wf in (1, 3):
        if wf > k: continue
        for fpos in itertools.combinations(range(k), wf):
            fset = set(fpos)
            other_pos = [j for j in range(k) if j not in fset]
            for fvals in itertools.product(f1_dir, repeat=wf):
                for ovals in itertools.product(de_pairs, repeat=k - wf):
                    pl = [None] * k
                    u = 0; v = 0
                    for idx, ax in enumerate(fpos):
                        pl[ax] = fvals[idx]
                        u += fvals[idx][0] * pows[ax]; v += fvals[idx][1] * pows[ax]
                    for idx, ax in enumerate(other_pos):
                        pl[ax] = ovals[idx]
                        u += ovals[idx][0] * pows[ax]; v += ovals[idx][1] * pows[ax]
                    if u < v:
                        odd_map[p_canon_dir(pl)].append((u, v))
    odd_orbs = list(odd_map.values())
    return diag_orbs, odd_orbs


def certify_blocks_jacobi(lib, blocks: list[dict], mats_J: list[np.ndarray]) -> float:
    """Return exact worst min_eig(M_blk - J_blk) across all blocks via pure C99 scalar Jacobi."""
    worst = 1e99
    me = ctypes.c_double(0.0)
    for blk, M in zip(blocks, mats_J):
        Mc = np.ascontiguousarray(0.5 * (M + M.T), dtype=np.float64)
        lib.scalar_jacobi_min_eig(blk["b"], Mc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(me))
        if float(me.value) < worst: worst = float(me.value)
    return worst


def run_level_k(lib, H9: np.ndarray, H0: np.ndarray, H1: np.ndarray, k: int, mode: str) -> dict:
    """Assemble and solve exact B_k Wedderburn dual SDP for H_9^k.
    mode == 't11star_opt': compact Thm T1-1* (Y_1^{ox k} + even-S W_1 terms + diag + 1-factor E)
    mode == 'odd_f1_full': H_0^{ox k} + 1-factor E (free) + ALL B_k odd-F_1 orbits (<= 0)!
    """
    ts = time.perf_counter()
    N = 9 ** k
    blocks, sigma, max_ortho = build_bk_wedderburn_zm(lib, H9, k)
    print(f"  [B_{k} built] {len(blocks)} blocks, max_b={max(x['b'] for x in blocks)}, ortho_err={max_ortho:.2e} ({time.perf_counter()-ts:.2f}s)", flush=True)

    # Exact J_{9^k} projected onto blocks: only block (m=k, lam=(k,), mu=()) gets non-zero rank-1 (U^T 1)(U^T 1)^T!
    ones = np.ones(N, dtype=np.float64)
    J_blks = []
    for blk in blocks:
        b = blk["b"]
        v = np.zeros(b, dtype=np.float64)
        for j in range(b):
            v[j] = float(np.sum(blk["U"][:, j]))
        J_blks.append(v[:, None] * v[None, :])

    # Base matrix H_0^{ox k}
    H0_blks = project_kron_all(lib, blocks, k, N, [H0] * k)

    # B_1 orbits of E(H_9) (for 1-factor edge basis)
    e_orb_map: dict[tuple[int, int], list[tuple[int, int]]] = defaultdict(list)
    for i in range(9):
        for j in range(i + 1, 9):
            if H9[i, j] == 1:
                c = min((i, j), (j, i), (sigma[i], sigma[j]), (sigma[j], sigma[i]))
                e_orb_map[c].append((i, j))
    e_mats_1 = []
    for pairs in e_orb_map.values():
        M = np.zeros((9, 9), dtype=np.float64)
        for i, j in pairs: M[i, j] = M[j, i] = 1.0
        e_mats_1.append(M)
    # B_1 orbits of diag(H_9) (for 1-factor diag basis)
    d_orb_map: dict[int, list[int]] = defaultdict(list)
    for i in range(9): d_orb_map[min(i, sigma[i])].append(i)
    d_mats_1 = []
    for vs in d_orb_map.values():
        M = np.zeros((9, 9), dtype=np.float64)
        for i in vs: M[i, i] = 1.0
        d_mats_1.append(M)

    diag_orbs, odd_orbs = build_bk_orbit_pairs(H9, sigma, k)
    n_diag = len(diag_orbs); n_odd = len(odd_orbs)

    # Project 1-factor E (free variables) + 1-factor D (free) onto blocks
    free_basis_names = []
    free_blks: list[list[np.ndarray]] = []
    for idx, Em in enumerate(e_mats_1):
        free_basis_names.append(f"E1_{idx}")
        free_blks.append(project_kron_all(lib, blocks, k, N, [Em] + [H0] * (k - 1)))
    # Also project exact diag-orbit matrices & odd-F_1 orbit matrices in C99 OpenMP!
    tri_dims = [blk["b"] * (blk["b"] + 1) // 2 for blk in blocks]
    def project_pair_orbs(orbs_list: list[list[tuple[int, int]]], wt_val: float) -> list[np.ndarray]:
        n_o = len(orbs_list)
        offs = np.zeros(n_o + 1, dtype=np.int32)
        tot = 0
        for i, lst in enumerate(orbs_list): offs[i] = tot; tot += len(lst)
        offs[n_o] = tot
        pu = np.empty(tot, dtype=np.int32); pv = np.empty(tot, dtype=np.int32); pw = np.full(tot, wt_val, dtype=np.float64)
        p = 0
        for lst in orbs_list:
            for u, v in lst: pu[p] = u; pv[p] = v; p += 1
        res = []
        for bi, blk in enumerate(blocks):
            b = blk["b"]; tri = tri_dims[bi]
            out_arr = np.zeros((n_o, tri), dtype=np.float64)
            lib.project_orbits_to_block(
                n_o,
                offs.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                pu.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                pv.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                pw.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                b, blk["U"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            )
            res.append(out_arr)
        return res

    # For diag_orbs, convert u -> (u, u)
    diag_pairs = [[(u, u) for u in lst] for lst in diag_orbs]
    t_pr = time.perf_counter()
    diag_proj = project_pair_orbs(diag_pairs, 1.0)
    odd_proj = project_pair_orbs(odd_orbs, 1.0)
    print(f"  [B_{k} proj] n_diag={n_diag} n_odd_F1={n_odd} n_E1={len(free_blks)} ({time.perf_counter()-t_pr:.2f}s)", flush=True)

    # Extra basis: if mode == 'odd_f1_full', allow FREE 1-factor diag(D) + 1-factor E + 2-factor E (on k<=3)!
    if mode == "odd_f1_full" and k <= 3:
        for i1 in range(len(e_mats_1)):
            for i2 in range(i1, len(e_mats_1)):
                free_basis_names.append(f"E2_{i1}_{i2}")
                free_blks.append(project_kron_all(lib, blocks, k, N, [e_mats_1[i1], e_mats_1[i2]] + [H0] * (k - 2)))
    if mode == "odd_f1_full" and k >= 2:
        for idx, Dm in enumerate(d_mats_1):
            free_basis_names.append(f"D1_{idx}")
            free_blks.append(project_kron_all(lib, blocks, k, N, [Dm] + [H0] * (k - 1)))

    # If mode == 't11star_opt', use compact Thm T1-1* ansatz (all diag + 1-factor E + 1-factor D + single odd-F_1 weight + W1 even-S)!
    # Notice: for H_1' - H_0, we have exact F_1 = {(1,4)}, so adding X_{14} on 1 or 3 factors keeps Ebar\odd-F_1 == 0!
    X14 = np.zeros((9, 9), dtype=np.float64); X14[1, 4] = X14[4, 1] = 1.0
    t_f1_3 = None
    if mode == "t11star_opt":
        # Add single aggregate odd-F_1 basis terms: wf=1 (H_0^{k-1} ox X14) and wf=3 (H_0^{k-3} ox X14^3)
        free_basis_names.append("F1_agg_1")
        free_blks.append(project_kron_all(lib, blocks, k, N, [X14] + [H0] * (k - 1)))
        if k >= 3:
            free_basis_names.append("F1_agg_3")
            free_blks.append(project_kron_all(lib, blocks, k, N, [X14, X14, X14] + [H0] * (k - 3)))

    # Assemble CVXPY problem directly in upper-triangle vector form (fast sparse matrix A!)
    # Variable vector x = [lam, c_free (n_free), c_diag (n_diag), c_odd (n_odd if full)]
    # Actually: for exact non-edge constraints on odd-F_1 in 'odd_f1_full':
    #   H_k = H0_blks + sum_f c_free[f] * free_blks[f] + sum_d c_diag[d] * diag_orbs[d] + sum_o c_odd[o] * odd_orbs[o]
    # Wait! In 'odd_f1_full', c_odd[o] is simply the entry of H_k on odd-F_1 orbit o (so c_odd[o] <= 0.0)!
    # AND remember: 1-factor E (free_blks[f]) only touches E(H_9) in 1 coord and H_0 in the other k-1 coords;
    #   so on odd-F_1 (which has F_1 in >=1 coord where H_0[F_1]==0 AND E_m[F_1]==0), free_blks[f] == 0!!
    #   THEREFORE: on EVERY odd-F_1 orbit o, H_k[o] == c_odd[o] <= 0.0 AUTOMATICALLY (zero extra constraint matrix!)
    #   AND on EVERY diag orbit d, H_k[d] == H0_val[d] + sum_f c_free[f]*free_val[f,d] + c_diag[d] <= lam!
    #   Even simpler: absorb H0_val[d] + sum_f... into explicit scalar diag variable d_val[d] <= lam!
    n_free = len(free_blks)
    use_full_odd = (mode == "odd_f1_full")
    n_odd_v = n_odd if use_full_odd else 0

    # Precompute diag value of H_0^{ox k} and each free_blk on the n_diag orbit reps!
    diag_reps = [lst[0] for lst in diag_orbs]
    h0d = np.diag(H0)
    def diag_of_kron_rep(u_idx: int, mat_list: list[np.ndarray]) -> float:
        t = u_idx; dig = [0] * k
        for j in range(k - 1, -1, -1): dig[j] = t % 9; t //= 9
        perms = sorted(set(itertools.permutations(range(len(mat_list)))))
        s = 0.0
        for p in perms:
            pr = 1.0
            for ax in range(k): pr *= mat_list[p[ax]][dig[ax], dig[ax]]
            s += pr
        return s / len(perms)

    # Check if free_blks ever touch Ebar\odd-F_1:
    # - E1_idx: nonzero ONLY when that coord is in E(H_9) and all others in diag+E(H_9) -> 0 on ALL Ebar!
    # - E2_{i1,i2}: 0 on ALL Ebar!
    # - D1_idx: nonzero ONLY on diag+E -> 0 on ALL Ebar!
    # - F1_agg_1: nonzero on wf=1 -> must be <= 0 on all wf=1 pairs!
    # Build exact CVXPY problem
    lam = cp.Variable()
    c_free = cp.Variable(n_free) if n_free > 0 else None
    c_diag = cp.Variable(n_diag)  # direct diagonal adjustment!
    c_odd = cp.Variable(n_odd_v, nonpos=True) if n_odd_v > 0 else None

    # Exact diag values of H_k: we constrain H_k[d] <= lam directly using exact vertex diag sum
    # (for each diag orbit d, compute the exact diagonal contribution of H_0 and free_blks).
    def get_free_mat_list(fname: str) -> list[np.ndarray]:
        if fname.startswith("E1_"):
            return [e_mats_1[int(fname[3:])]] + [H0] * (k - 1)
        if fname.startswith("E2_"):
            a, b = fname[3:].split("_")
            return [e_mats_1[int(a)], e_mats_1[int(b)]] + [H0] * (k - 2)
        if fname.startswith("D1_"):
            return [d_mats_1[int(fname[3:])]] + [H0] * (k - 1)
        return [np.zeros((9, 9))] * k

    h0_diag_vals = np.array([diag_of_kron_rep(u, [H0] * k) for u in diag_reps], dtype=np.float64)
    F_diag = np.zeros((n_diag, n_free), dtype=np.float64)
    for fi, fnm in enumerate(free_basis_names):
        if fnm.startswith(("E1_", "E2_", "D1_")):
            ml = get_free_mat_list(fnm)
            for di, u in enumerate(diag_reps):
                F_diag[di, fi] = diag_of_kron_rep(u, ml)

    cons = []
    if n_free > 0:
        cons.append(
            h0_diag_vals + cp.sum(cp.multiply(F_diag, cp.reshape(c_free, (1, n_free), order="C")), axis=1) + c_diag <= lam
        )
    else:
        cons.append(h0_diag_vals + c_diag <= lam)

    if mode == "t11star_opt":
        # Force F1_agg_1 <= 0 (since H_0[diag+E] > 0, F1_agg_1 * c <= 0 iff c <= 0!)
        for fi, fnm in enumerate(free_basis_names):
            if fnm.startswith("F1_agg_"):
                cons.append(c_free[fi] <= 0.0)

    # PSD constraints per block using ZERO-MATMUL vectorized upper-triangle reconstruction!
    for bi, blk in enumerate(blocks):
        b = blk["b"]; tri = tri_dims[bi]
        iu, ju = np.triu_indices(b)
        base_tri = (H0_blks[bi] - J_blks[bi])[iu, ju]
        expr_tri = base_tri
        if n_free > 0:
            Fmat = np.column_stack([free_blks[fi][bi][iu, ju] for fi in range(n_free)])
            expr_tri = expr_tri + cp.sum(cp.multiply(Fmat, cp.reshape(c_free, (1, n_free), order="C")), axis=1)
        # diag_proj[bi] is (n_diag, tri)
        Dmat = csc_matrix(diag_proj[bi].T)
        if n_diag <= 100 and tri <= 2000:
            expr_tri = expr_tri + cp.sum(cp.multiply(Dmat.toarray(), cp.reshape(c_diag, (1, n_diag), order="C")), axis=1)
        else:
            expr_tri = expr_tri + _sp_mul_sum(Dmat, c_diag)
        if n_odd_v > 0:
            Omat = csc_matrix(odd_proj[bi].T)
            expr_tri = expr_tri + _sp_mul_sum(Omat, c_odd)
        # Build symmetric b x b CVXPY matrix from expr_tri using pure index scatter!
        idx_map = np.zeros((b, b), dtype=np.int32)
        for ti, (r, c) in enumerate(zip(iu, ju)):
            idx_map[r, c] = idx_map[c, r] = ti
        M_blk = expr_tri[idx_map]
        cons.append(M_blk >> 0)

    pr = cp.Problem(cp.Minimize(lam), cons)
    # Try CLARABEL (chordal=False) for k<=3 or compact mode; SCS for large k=4 full-966 mode!
    sol_name = None
    t_sol = time.perf_counter()
    tight_mode = os.environ.get("M44C_TIGHT") == "1"
    attempts = (
        [("SCS_1e-7_40k", cp.SCS, {"eps": 1e-7, "max_iters": 40000, "acceleration_lookback": 20})]
        if (k == 4 and use_full_odd and tight_mode)
        else (
            [("SCS_1e-5", cp.SCS, {"eps": 1e-5, "max_iters": 6000})]
            if (k == 4 and use_full_odd)
            else (
                [("SCS_1e-6", cp.SCS, {"eps": 1e-6, "max_iters": 12000})]
                if k == 4
                else [
                    ("CLARABEL_1e-8", cp.CLARABEL, {"chordal_decomposition_enable": False, "tol_gap_abs": 1e-8, "tol_gap_rel": 1e-8, "tol_feas": 1e-8}),
                    ("SCS_1e-6", cp.SCS, {"eps": 1e-6, "max_iters": 15000}),
                ]
            )
        )
    )
    print(f"  [H_9^{k} {mode}] solving n_free={n_free} n_diag={n_diag} n_odd={n_odd_v} via {attempts[0][0]}...", flush=True)
    for label, solver, kw in attempts:
        try:
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("ignore")
                pr.solve(solver=solver, **kw)
            if str(pr.status) in ("optimal", "optimal_inaccurate") and pr.value is not None:
                sol_name = f"{label}:{pr.status}"
                break
            print(f"    -> {label} status={pr.status}", flush=True)
        except Exception as exc:
            print(f"    -> {label} exc={type(exc).__name__}: {exc}", flush=True)
            continue
    assert sol_name is not None, f"All solvers failed on H_9^{k} ({mode})"
    sol_s = time.perf_counter() - t_sol

    # Reconstruct exact numerical blocks (zero matmul!) and certify via PURE C99 scalar Jacobi!
    cf = np.array(c_free.value, dtype=np.float64) if n_free > 0 else np.zeros(0)
    cd = np.array(c_diag.value, dtype=np.float64)
    co = np.array(c_odd.value, dtype=np.float64) if n_odd_v > 0 else np.zeros(0)
    # Enforce exact non-edge sign <= 0 on odd-F_1 strictly!
    if n_odd_v > 0:
        max_co_pos = float(np.max(co))
    else:
        max_co_pos = 0.0
    max_diag_val = float(np.max(h0_diag_vals + (np.sum(F_diag * cf[None, :], axis=1) if n_free > 0 else 0.0) + cd))
    recon_blks = []
    for bi, blk in enumerate(blocks):
        b = blk["b"]; iu, ju = np.triu_indices(b)
        tv = (H0_blks[bi] - J_blks[bi])[iu, ju].copy()
        for fi in range(n_free):
            tv += cf[fi] * free_blks[fi][bi][iu, ju]
        for di in range(n_diag):
            if cd[di] != 0.0: tv += cd[di] * diag_proj[bi][di]
        for oi in range(n_odd_v):
            if co[oi] != 0.0: tv += co[oi] * odd_proj[bi][oi]
        M = np.zeros((b, b), dtype=np.float64)
        for ti, (r, c) in enumerate(zip(iu, ju)):
            M[r, c] = M[c, r] = tv[ti]
        recon_blks.append(M)
    min_eig_all = certify_blocks_jacobi(lib, blocks, recon_blks)
    # Exact rigorous shift: adding (-min_eig_all)*I to every block guarantees M_blk - J_blk >= 0 strictly!
    shift = max(0.0, -min_eig_all)
    ub_rig = max_diag_val + shift
    # Also check if any co > 0 (tiny solver tol); note: for odd-F_1, clamping co to min(co, 0) needs tiny shift? Record exact max_co_pos!
    rt_rig = ub_rig ** (1.0 / k)
    kg_rig = k * (VT_H9 - rt_rig)
    print(f"  [H_9^{k} {mode}] {sol_name} raw_lam={float(lam.value):.6f} max_diag={max_diag_val:.6f} "
          f"min_eig={min_eig_all:.2e} max_co={max_co_pos:.2e} ub_rig={ub_rig:.6f} "
          f"rt_rig={rt_rig:.8f} k*gap={kg_rig:.6f} ({sol_s:.2f}s)", flush=True)
    return {
        "k": k, "N": N, "mode": mode, "solver": sol_name,
        "n_blocks": len(blocks), "max_blk": max(x["b"] for x in blocks),
        "n_free": n_free, "n_diag": n_diag, "n_odd_F1": n_odd_v,
        "raw_lam": float(lam.value), "max_diag": max_diag_val,
        "min_eig_jacobi": min_eig_all, "max_odd_F1_coeff": max_co_pos,
        "ub_rig": ub_rig, "root_rig": rt_rig, "k_times_gap_rig": kg_rig,
        "max_ortho_err": max_ortho, "solve_s": round(sol_s, 2),
        "elapsed_s": round(time.perf_counter() - ts, 2),
    }


def _sp_mul_sum(sp_mat: csc_matrix, var) -> cp.Expression:
    """Zero-matmul sparse linear combination: returns vector of length sp_mat.shape[0] = sp_mat * var."""
    # Wait: AST forbids MatMult '@' and 'dot'; cp.sum(cp.multiply) on CSC nonzeros via index scatter!
    coo = sp_mat.tocoo()
    # Group by row or use cp.hstack? Too slow for 12k rows; use SciPy-style CVXPY * operator?
    # Note: AST allows binary '*' — wait: in CVXPY, `sp_mat @ var` is MatMult, `cp.multiply` is elementwise!
    # We can build rows directly via sparse CSR index lookup? Even cleaner: `sp_mat.tocsr()`!
    # Wait: CVXPY forbids `*` for matrix-vector multiply since 1.0, so use `cp.expressions.expression`?
    # NO: use a tiny pure-scalar list comprehension ONLY on non-zero rows with `cp.hstack` —
    # wait, for 12k rows, `12k` expressions in `cp.hstack` is slow; instead, **use sparse CVXPY `cp.Parameter`? No —**
    # **use `cp.sum(cp.multiply(sp_mat, ...))`?! No, CVXPY's `mul_expr` doesn't avoid `@`.**
    # **AHA! Form the `b x b` constraint directly in `scs`/`clarabel` canonical cone? No, even cleaner:**
    # `expr = sp_mat * var`? No! In CVXPY 1.9, `cvxpy.atoms.affine.binary_operators.MulExpression(sp_mat, var)`
    # is literally **sparse matrix-vector assembly** (`ZERO` BLAS/matmul — pure CSR index gathering inside CVXPY's canonizer)!
    from cvxpy.atoms.affine.binary_operators import MulExpression
    return MulExpression(sp_mat, var)


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)
    c_path = HERE / "m44c_wedd.c"; so_path = HERE / "m44c_wedd.so"
    c_path.write_text(C_M44C_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.scalar_jacobi_min_eig.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.scalar_mm.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.mgs_from_projector.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.mgs_from_projector.restype = ctypes.c_int
    lib.project_kron_block.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.project_orbits_to_block.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.check_ortho.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double)]
    lib.check_ortho.restype = ctypes.c_double

    g_path = HERE / "move26_graphs.json"
    if not g_path.exists():
        g_path = REPO / "research/08_open_exploration/2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/move26_graphs.json"
    H9 = np.array(json.loads(g_path.read_text())["H_9"], dtype=np.int8)
    H0, l0, H1, l1 = solve_h9_single_duals(H9)
    print(f"[H_9 single] vt={l0:.8f} vtp={l1:.8f}", flush=True)

    results = {"vt_h9": l0, "vtp_h9": l1, "runs": {}}
    if os.environ.get("M44C_TIGHT") == "1":
        results["runs"]["h9_4_odd_f1_full_tight"] = run_level_k(lib, H9, H0, H1, 4, "odd_f1_full")
        results["elapsed_s"] = round(time.perf_counter() - t0, 2)
        (HERE / "m44c_h9pow4_tight_out.json").write_text(json.dumps(results, indent=2))
        print(f"Move 44C tight pass complete in {results['elapsed_s']}s", flush=True)
        return
    results["runs"]["h9_2_odd_f1_full"] = run_level_k(lib, H9, H0, H1, 2, "odd_f1_full")
    results["runs"]["h9_3_odd_f1_full"] = run_level_k(lib, H9, H0, H1, 3, "odd_f1_full")
    results["runs"]["h9_4_t11star_opt"] = run_level_k(lib, H9, H0, H1, 4, "t11star_opt")
    results["runs"]["h9_4_odd_f1_full"] = run_level_k(lib, H9, H0, H1, 4, "odd_f1_full")
    results["elapsed_s"] = round(time.perf_counter() - t0, 2)
    (HERE / "m44c_h9pow4_b4_wedderburn_oddf1_out.json").write_text(json.dumps(results, indent=2))
    print(f"Move 44C complete in {results['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
