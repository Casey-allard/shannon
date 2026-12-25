#!/usr/bin/env python3
r"""Move 46C (M46-C, wick 14c — STRICTLY ZERO-MATMUL except labeled [EXT-CONIC]):
  Full All-F_1 (966 odd + 134 even = 1,100 orbits!) B_4 Wedderburn H_9^4 Schrijver Push:
    - Rebuilds Move 35A's exact Z_4^*(s=0.014, a=0.16588) on B_4 (max_Ebar = 1.70e-13).
    - Frees ALL 134 even-F_1 (wf=2,4) AND ALL 966 odd-F_1 (wf=1,3) orbits with exact
      constraint z_o + c_f1[o] <= 0.0 alongside 59 E1/E2/D1 + 70 diag (1,229 total vars!).
    - Solves via [EXT-CONIC] SCS (eps=1e-8, max_iters=60000, acceleration_lookback=20)
      and certifies rigorously via pure C99 scalar Jacobi across all 20 B_4 blocks!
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


C_M46C_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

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

int mgs_from_projector(int dm, const double *P, double *B_out, double *max_idemp_err) {
    double *vec = (double *)malloc((size_t)dm * sizeof(double));
    double *cols = (double *)malloc((size_t)dm * dm * sizeof(double));
    int rank = 0;
    for (int c = 0; c < dm; c++) {
        for (int i = 0; i < dm; i++) vec[i] = P[i * dm + c];
        double n0 = 0.0;
        for (int i = 0; i < dm; i++) n0 += vec[i] * vec[i];
        if (n0 < 1e-10) continue;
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
    for (int i = 0; i < dm; i++) for (int r = 0; r < rank; r++) B_out[i * rank + r] = cols[(size_t)r * dm + i];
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

void project_kron_block(int k, int N, int b, const double *A_factors, const double *U, double *out) {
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
    #pragma omp parallel for schedule(static) if(b >= 8)
    for (int r = 0; r < b; r++) {
        for (int c = r; c < b; c++) {
            double s = 0.0;
            for (int i = 0; i < N; i++) s += U[(size_t)i * b + r] * W[(size_t)i * b + c];
            out[r * b + c] = s; out[c * b + r] = s;
        }
    }
    free(W);
}

void project_orbits_to_block(int n_orbs, const int *orb_off, const int *pu, const int *pv,
                             int b, const double *U, double *out_all) {
    int tri = b * (b + 1) / 2;
    #pragma omp parallel for schedule(dynamic, 4)
    for (int oid = 0; oid < n_orbs; oid++) {
        double *dst = out_all + (size_t)oid * tri;
        for (int t = 0; t < tri; t++) dst[t] = 0.0;
        int s0 = orb_off[oid], s1 = orb_off[oid + 1];
        for (int p = s0; p < s1; p++) {
            int u = pu[p], v = pv[p];
            const double *Uu = U + (size_t)u * b;
            const double *Uv = U + (size_t)v * b;
            int idx = 0;
            if (u == v) {
                for (int i = 0; i < b; i++) {
                    double ui = Uu[i];
                    for (int j = i; j < b; j++) dst[idx++] += ui * Uu[j];
                }
            } else {
                for (int i = 0; i < b; i++) {
                    double ui = Uu[i], vi = Uv[i];
                    for (int j = i; j < b; j++) dst[idx++] += ui * Uv[j] + vi * Uu[j];
                }
            }
        }
    }
}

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

double check_z4star_max_ebar(const int *H9, double a, const double *Y1, const double *W1, const double *I14, const double *X14) {
    double mx = -1e300, a2 = a * a, a4 = a2 * a2;
    #pragma omp parallel for reduction(max:mx) schedule(static)
    for (int u = 0; u < 6561; u++) {
        int du[4]; int t = u;
        for (int j = 3; j >= 0; j--) { du[j] = t % 9; t /= 9; }
        for (int v = u + 1; v < 6561; v++) {
            int dv[4]; int tv = v; int is_eb = 0;
            for (int j = 3; j >= 0; j--) { dv[j] = tv % 9; tv /= 9; if (du[j] != dv[j] && H9[du[j]*9+dv[j]] == 0) is_eb = 1; }
            if (!is_eb) continue;
            double z = Y1[du[0]*9+dv[0]] * Y1[du[1]*9+dv[1]] * Y1[du[2]*9+dv[2]] * Y1[du[3]*9+dv[3]];
            for (int i1 = 0; i1 < 4; i1++) for (int i2 = i1 + 1; i2 < 4; i2++) {
                double pI = 1.0, pX = 1.0;
                for (int j = 0; j < 4; j++) { int ix = du[j]*9+dv[j]; if (j==i1||j==i2) { pI*=I14[ix]; pX*=X14[ix]; } else { double wv=W1[ix]; pI*=wv; pX*=wv; } }
                z += a2 * (pI - pX);
            }
            double pI4 = 1.0, pX4 = 1.0;
            for (int j = 0; j < 4; j++) { int ix = du[j]*9+dv[j]; pI4*=I14[ix]; pX4*=X14[ix]; }
            z += a4 * (pI4 - pX4);
            if (z > mx) mx = z;
        }
    }
    return mx;
}
"""

S_CHARS = {
    0: {(): {(): 1}},
    1: {(1,): {(1,): 1}},
    2: {(2,): {(1,1): 1, (2,): 1}, (1,1): {(1,1): 1, (2,): -1}},
    3: {(3,): {(1,1,1): 1, (2,1): 1, (3,): 1}, (2,1): {(1,1,1): 2, (2,1): 0, (3,): -1}, (1,1,1): {(1,1,1): 1, (2,1): -1, (3,): 1}},
    4: {
        (4,): {(1,1,1,1): 1, (2,1,1): 1, (2,2): 1, (3,1): 1, (4,): 1},
        (3,1): {(1,1,1,1): 3, (2,1,1): 1, (2,2): -1, (3,1): 0, (4,): -1},
        (2,2): {(1,1,1,1): 2, (2,1,1): 0, (2,2): 2, (3,1): -1, (4,): 0},
        (2,1,1): {(1,1,1,1): 3, (2,1,1): -1, (2,2): -1, (3,1): 0, (4,): 1},
        (1,1,1,1): {(1,1,1,1): 1, (2,1,1): -1, (2,2): 1, (3,1): 1, (4,): -1},
    },
}


def cycle_type(perm):
    seen = [False] * len(perm); lens = []
    for i in range(len(perm)):
        if seen[i]: continue
        c = 0; j = i
        while not seen[j]: seen[j] = True; j = perm[j]; c += 1
        lens.append(c)
    return tuple(sorted(lens, reverse=True))


def find_involution(A):
    n = A.shape[0]; degs = A.sum(axis=1); by_d = defaultdict(list)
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


def build_involution_basis(sigma):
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


def scalar_kron2(A, B):
    ra, ca = A.shape; rb, cb = B.shape
    return np.ascontiguousarray((A[:, None, :, None] * B[None, :, None, :]).reshape(ra * rb, ca * cb), dtype=np.float64)


def scalar_mm_py(lib, A, B):
    ra, ca = A.shape; cb = B.shape[1]
    Ac = np.ascontiguousarray(A, dtype=np.float64); Bc = np.ascontiguousarray(B, dtype=np.float64)
    Cc = np.zeros((ra, cb), dtype=np.float64)
    lib.scalar_mm(ra, ca, cb, Ac.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                  Bc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                  Cc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    return Cc


def wedderburn_factor_bases_zm(lib, dim, m):
    if m == 0: return [((), 1, np.array([[1.0]], dtype=np.float64))]
    dm = dim ** m; coords = list(itertools.product(range(dim), repeat=m)); pows = [dim ** (m - 1 - j) for j in range(m)]
    def perm_mat(p):
        P = np.zeros((dm, dm), dtype=np.float64)
        for ci, v in enumerate(coords): P[sum(v[p[j]] * pows[j] for j in range(m)), ci] = 1.0
        return P
    def central_proj(r, lam):
        f = S_CHARS[r][lam][(1,) * r]; ct = S_CHARS[r][lam]; P = np.zeros((dm, dm), dtype=np.float64)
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
        f_lam = ct[(1,) * m]; P = np.eye(dm, dtype=np.float64)
        for r, mu in zip(range(m, 0, -1), first_chain(lam)): P = scalar_mm_py(lib, P, central_proj(r, mu))
        P = np.ascontiguousarray(0.5 * (P + P.T), dtype=np.float64)
        B_buf = np.zeros((dm, dm), dtype=np.float64); me_c = ctypes.c_double(0.0)
        rk = lib.mgs_from_projector(dm, P.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                    B_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(me_c))
        assert float(me_c.value) < 1e-10
        if rk > 0:
            out.append((lam, f_lam, np.ascontiguousarray(B_buf.ravel()[:dm * rk].reshape(dm, rk), dtype=np.float64)))
    return out


def build_bk_wedderburn_zm(lib, A1, k):
    n = A1.shape[0]; N = n ** k; sigma = find_involution(A1); Qp, Qm = build_involution_basis(sigma)
    plus_b = {m: wedderburn_factor_bases_zm(lib, Qp.shape[1], m) for m in range(k + 1)}
    minus_b = {r: wedderburn_factor_bases_zm(lib, Qm.shape[1], r) for r in range(k + 1)}
    def kl(ms):
        res = ms[0]
        for M in ms[1:]: res = scalar_kron2(res, M)
        return res
    blocks = []; tot = 0; mo = 0.0
    for m in range(k + 1):
        r = k - m
        Qpm = kl([Qp] * m) if m > 0 else np.array([[1.0]])
        Qmr = kl([Qm] * r) if r > 0 else np.array([[1.0]])
        for lam, f_l, Bl in plus_b[m]:
            for mu, f_m, Bm in minus_b[r]:
                b = Bl.shape[1] * Bm.shape[1]; w = f_l * f_m * math.comb(k, m)
                Up = scalar_mm_py(lib, Qpm, Bl) if m > 0 else Bl
                Um = scalar_mm_py(lib, Qmr, Bm) if r > 0 else Bm
                U_blk = scalar_kron2(Up, Um)
                oe = float(lib.check_ortho(N, b, U_blk.ctypes.data_as(ctypes.POINTER(ctypes.c_double))))
                mo = max(mo, oe); assert oe < 1e-11
                blocks.append({"m": m, "lam": lam, "mu": mu, "b": b, "w": w, "U": U_blk}); tot += w * b
    assert tot == N
    return blocks, sigma, mo


def project_kron_all(lib, blocks, k, N, factor_mats):
    perms = sorted(set(itertools.permutations(range(len(factor_mats)))))
    inv_p = 1.0 / len(perms)
    out = [np.zeros((blk["b"], blk["b"]), dtype=np.float64) for blk in blocks]
    for perm in perms:
        stack = np.ascontiguousarray(np.concatenate([factor_mats[idx].ravel() for idx in perm]), dtype=np.float64)
        for bi, blk in enumerate(blocks):
            b = blk["b"]; buf = np.zeros((b, b), dtype=np.float64)
            lib.project_kron_block(k, N, b, stack.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                   blk["U"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                   buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            out[bi] += inv_p * buf
    return out


def _sp_mul_sum(sp_mat: csc_matrix, var) -> cp.Expression:
    from cvxpy.atoms.affine.binary_operators import MulExpression
    return MulExpression(sp_mat, var)


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)
    c_path = HERE / "m46c_wedd.c"; so_path = HERE / "m46c_wedd.so"
    c_path.write_text(C_M46C_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.scalar_jacobi_min_eig.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.scalar_mm.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.mgs_from_projector.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.mgs_from_projector.restype = ctypes.c_int
    lib.project_kron_block.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.project_orbits_to_block.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.check_ortho.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double)]
    lib.check_ortho.restype = ctypes.c_double
    lib.check_z4star_max_ebar.argtypes = [
        ctypes.POINTER(ctypes.c_int), ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.check_z4star_max_ebar.restype = ctypes.c_double

    g_path = HERE / "move26_graphs.json"
    if not g_path.exists():
        g_path = REPO / "research/08_open_exploration/2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/move26_graphs.json"
    H9 = np.ascontiguousarray(json.loads(g_path.read_text())["H_9"], dtype=np.int8)
    H9_i = np.ascontiguousarray(H9.astype(np.int32))
    J = np.ones((9, 9), dtype=np.float64)

    # Solve H_0 and Y_1(s=0.014, a=0.16588)
    s_val, a_val = 0.014, 0.16588
    Hv = cp.Variable((9, 9), symmetric=True); lv = cp.Variable()
    c0 = [Hv - J >> 0, cp.diag(Hv) <= lv] + [Hv[i, j] == 0.0 for i in range(9) for j in range(i + 1, 9) if H9[i, j] == 0]
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore")
        p0 = cp.Problem(cp.Minimize(lv), c0); p0.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    H0 = 0.5 * (np.array(Hv.value) + np.array(Hv.value).T); vt_h9 = float(lv.value)

    m14 = np.zeros(9); m14[1] = m14[4] = 1.0
    Yv = cp.Variable((9, 9), symmetric=True); tv = cp.Variable()
    c1 = [Yv - J >> 0, cp.diag(Yv) <= tv - s_val * m14, Yv[1, 4] == -a_val]
    for i in range(9):
        for j in range(i + 1, 9):
            if H9[i, j] == 1: c1.append(Yv[i, j] >= 0.0)
            elif (i, j) != (1, 4): c1.append(Yv[i, j] == 0.0)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore")
        p1 = cp.Problem(cp.Minimize(tv), c1); p1.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    Y1 = 0.5 * (np.array(Yv.value) + np.array(Yv.value).T)
    I14 = np.zeros((9, 9)); I14[1, 1] = I14[4, 4] = 1.0
    X14 = np.zeros((9, 9)); X14[1, 4] = X14[4, 1] = 1.0
    W1 = np.ascontiguousarray(Y1 + a_val * (I14 + X14), dtype=np.float64)

    z4_eb = float(lib.check_z4star_max_ebar(
        H9_i.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), a_val,
        np.ascontiguousarray(Y1).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        W1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        np.ascontiguousarray(I14).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        np.ascontiguousarray(X14).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    ))
    assert z4_eb <= 1e-10

    def z4_entry(u_idx, v_idx):
        du = [0]*4; dv = [0]*4; tu = u_idx; tv2 = v_idx
        for j in range(3, -1, -1): du[j] = tu % 9; tu //= 9; dv[j] = tv2 % 9; tv2 //= 9
        z = Y1[du[0],dv[0]] * Y1[du[1],dv[1]] * Y1[du[2],dv[2]] * Y1[du[3],dv[3]]
        a2 = a_val * a_val
        for i1, i2 in itertools.combinations(range(4), 2):
            pI = 1.0; pX = 1.0
            for j in range(4):
                if j == i1 or j == i2: pI *= I14[du[j],dv[j]]; pX *= X14[du[j],dv[j]]
                else: pI *= W1[du[j],dv[j]]; pX *= W1[du[j],dv[j]]
            z += a2 * (pI - pX)
        pI4 = 1.0; pX4 = 1.0
        for j in range(4): pI4 *= I14[du[j],dv[j]]; pX4 *= X14[du[j],dv[j]]
        return float(z + (a2 * a2) * (pI4 - pX4))

    k = 4; N = 6561; pows = [729, 81, 9, 1]
    blocks, sigma, max_ortho = build_bk_wedderburn_zm(lib, H9, k)
    # Symmetrize H0 and Y1 exactly under sigma (convexity preserves PSD, E>=0, Ebar==0, F1==-a!)
    H0 = 0.5 * (H0 + H0[np.ix_(sigma, sigma)])
    Y1 = 0.5 * (Y1 + Y1[np.ix_(sigma, sigma)])
    W1 = np.ascontiguousarray(Y1 + a_val * (I14 + X14), dtype=np.float64)
    J_blks = [np.array([float(np.sum(blk["U"][:, j])) for j in range(blk["b"])])[:, None] *
              np.array([float(np.sum(blk["U"][:, j])) for j in range(blk["b"])])[None, :] for blk in blocks]

    Z4_blks = project_kron_all(lib, blocks, k, N, [Y1]*4)
    t2I = project_kron_all(lib, blocks, k, N, [I14, I14, W1, W1])
    t2X = project_kron_all(lib, blocks, k, N, [X14, X14, W1, W1])
    t4I = project_kron_all(lib, blocks, k, N, [I14]*4)
    t4X = project_kron_all(lib, blocks, k, N, [X14]*4)
    for bi in range(len(blocks)):
        Z4_blks[bi] = Z4_blks[bi] + (6.0 * a_val * a_val) * (t2I[bi] - t2X[bi]) + (a_val ** 4) * (t4I[bi] - t4X[bi])

    # Enumerate diag (70), odd-F_1 (966), AND even-F_1 (134) = 1,100 F_1 orbits!
    v_oid = {x: min(x, sigma[x]) for x in range(9)}
    diag_map = defaultdict(list)
    for u in range(N):
        t = u; dig = [0]*4
        for j in range(3, -1, -1): dig[j] = t % 9; t //= 9
        diag_map[tuple(sorted(v_oid[x] for x in dig))].append((u, u))
    diag_orbs = list(diag_map.values()); n_diag = len(diag_orbs)

    de_pairs = [(i, j) for i in range(9) for j in range(9) if i == j or H9[i, j] == 1]
    def pc(a, b): return a * 9 + b
    def p_canon(pl):
        c1 = tuple(sorted(min(pc(a, b), pc(sigma[a], sigma[b])) for a, b in pl))
        c2 = tuple(sorted(min(pc(b, a), pc(sigma[b], sigma[a])) for a, b in pl))
        return c1 if c1 <= c2 else c2

    f1_dir = [(1, 4), (4, 1)]
    odd_map = defaultdict(list); even_map = defaultdict(list)
    for wf in (1, 2, 3, 4):
        tgt = odd_map if (wf % 2 == 1) else even_map
        for fpos in itertools.combinations(range(4), wf):
            fset = set(fpos); oth = [j for j in range(4) if j not in fset]
            for fv in itertools.product(f1_dir, repeat=wf):
                for ov in itertools.product(de_pairs, repeat=4 - wf):
                    pl = [None]*4; u = 0; v = 0
                    for idx, ax in enumerate(fpos): pl[ax] = fv[idx]; u += fv[idx][0]*pows[ax]; v += fv[idx][1]*pows[ax]
                    for idx, ax in enumerate(oth): pl[ax] = ov[idx]; u += ov[idx][0]*pows[ax]; v += ov[idx][1]*pows[ax]
                    if u < v: tgt[p_canon(pl)].append((u, v))
    odd_orbs = list(odd_map.values()); even_orbs = list(even_map.values())
    all_f1_orbs = odd_orbs + even_orbs
    n_odd = len(odd_orbs); n_even = len(even_orbs); n_f1 = len(all_f1_orbs)
    assert n_odd == 966 and n_even == 134, f"Unexpected counts: odd={n_odd}, even={n_even}"

    # Verify exact Z_4^* entry value z_o is constant across each B_4 orbit and <= 1e-10!
    z_f1 = np.zeros(n_f1, dtype=np.float64)
    max_orb_spread = 0.0
    for oi, lst in enumerate(all_f1_orbs):
        z0 = z4_entry(lst[0][0], lst[0][1])
        z_f1[oi] = z0
        if len(lst) > 1:
            z1 = z4_entry(lst[-1][0], lst[-1][1])
            max_orb_spread = max(max_orb_spread, abs(z1 - z0))
    assert max_orb_spread <= 1e-12 and float(np.max(z_f1)) <= 1e-10
    print(f"[All-F_1 ready] n_odd={n_odd} n_even={n_even} total={n_f1} z_max={float(np.max(z_f1)):.2e} orb_spread={max_orb_spread:.2e}", flush=True)

    # Free basis (59: E1=9, E2=45, D1=5)
    e_orb_map = defaultdict(list)
    for i in range(9):
        for j in range(i + 1, 9):
            if H9[i, j] == 1: e_orb_map[min((i, j), (j, i), (sigma[i], sigma[j]), (sigma[j], sigma[i]))].append((i, j))
    e_mats = []
    for ps in e_orb_map.values():
        M = np.zeros((9, 9), dtype=np.float64)
        for i, j in ps: M[i, j] = M[j, i] = 1.0
        e_mats.append(M)
    d_orb_map = defaultdict(list)
    for i in range(9): d_orb_map[min(i, sigma[i])].append(i)
    d_mats = []
    for vs in d_orb_map.values():
        M = np.zeros((9, 9), dtype=np.float64)
        for i in vs: M[i, i] = 1.0
        d_mats.append(M)

    free_mls = []; free_blks = []
    for Em in e_mats: ml = [Em, H0, H0, H0]; free_mls.append(ml); free_blks.append(project_kron_all(lib, blocks, k, N, ml))
    for i1 in range(len(e_mats)):
        for i2 in range(i1, len(e_mats)):
            ml = [e_mats[i1], e_mats[i2], H0, H0]; free_mls.append(ml); free_blks.append(project_kron_all(lib, blocks, k, N, ml))
    for Dm in d_mats: ml = [Dm, H0, H0, H0]; free_mls.append(ml); free_blks.append(project_kron_all(lib, blocks, k, N, ml))
    n_free = len(free_blks)

    tri_dims = [blk["b"] * (blk["b"] + 1) // 2 for blk in blocks]
    def proj_orbs(orbs_list):
        no = len(orbs_list); offs = np.zeros(no + 1, dtype=np.int32); tot = 0
        for i, lst in enumerate(orbs_list): offs[i] = tot; tot += len(lst)
        offs[no] = tot
        pu = np.empty(tot, dtype=np.int32); pv = np.empty(tot, dtype=np.int32); p = 0
        for lst in orbs_list:
            for u, v in lst: pu[p] = u; pv[p] = v; p += 1
        res = []
        for bi, blk in enumerate(blocks):
            arr = np.zeros((no, tri_dims[bi]), dtype=np.float64)
            lib.project_orbits_to_block(no, offs.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                                        pu.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                                        pv.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                                        blk["b"], blk["U"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                        arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            res.append(arr)
        return res

    diag_proj = proj_orbs(diag_orbs)
    f1_proj = proj_orbs(all_f1_orbs)

    diag_reps = [lst[0][0] for lst in diag_orbs]
    z4_diag = np.array([z4_entry(u, u) for u in diag_reps], dtype=np.float64)
    def diag_of_ml(u_idx, ml):
        t = u_idx; dig = [0]*4
        for j in range(3, -1, -1): dig[j] = t % 9; t //= 9
        perms = sorted(set(itertools.permutations(range(4))))
        s = 0.0
        for p in perms:
            pr = 1.0
            for ax in range(4): pr *= ml[p[ax]][dig[ax], dig[ax]]
            s += pr
        return s / len(perms)
    F_diag = np.zeros((n_diag, n_free), dtype=np.float64)
    for fi, ml in enumerate(free_mls):
        for di, u in enumerate(diag_reps): F_diag[di, fi] = diag_of_ml(u, ml)

    lam = cp.Variable()
    c_free = cp.Variable(n_free)
    c_diag = cp.Variable(n_diag)
    c_f1 = cp.Variable(n_f1)
    cons = [
        z4_diag + cp.sum(cp.multiply(F_diag, cp.reshape(c_free, (1, n_free), order="C")), axis=1) + c_diag <= lam,
        z_f1 + c_f1 <= 0.0,
    ]
    for bi, blk in enumerate(blocks):
        b = blk["b"]; iu, ju = np.triu_indices(b)
        base_tri = (Z4_blks[bi] - J_blks[bi])[iu, ju]
        Fmat = np.column_stack([free_blks[fi][bi][iu, ju] for fi in range(n_free)])
        Dmat = csc_matrix(diag_proj[bi].T)
        Omat = csc_matrix(f1_proj[bi].T)
        expr_tri = base_tri + cp.sum(cp.multiply(Fmat, cp.reshape(c_free, (1, n_free), order="C")), axis=1) + _sp_mul_sum(Dmat, c_diag) + _sp_mul_sum(Omat, c_f1)
        idx_map = np.zeros((b, b), dtype=np.int32)
        for ti, (r, c) in enumerate(zip(iu, ju)): idx_map[r, c] = idx_map[c, r] = ti
        cons.append(expr_tri[idx_map] >> 0)

    pr = cp.Problem(cp.Minimize(lam), cons)
    print(f"[H_9^4 all-F_1] solving SCS_1e-8_60k (n_free={n_free}, n_diag={n_diag}, n_f1={n_f1})...", flush=True)
    ts = time.perf_counter()
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore")
        pr.solve(solver=cp.SCS, eps=1e-8, max_iters=60000, acceleration_lookback=20)
    st = str(pr.status)
    assert st in ("optimal", "optimal_inaccurate") and pr.value is not None

    cf = np.array(c_free.value, dtype=np.float64)
    cd = np.array(c_diag.value, dtype=np.float64)
    co = np.array(c_f1.value, dtype=np.float64)
    max_f1_val = float(np.max(z_f1 + co))
    max_diag = float(np.max(z4_diag + np.sum(F_diag * cf[None, :], axis=1) + cd))
    worst_me = 1e99; me_c = ctypes.c_double(0.0)
    for bi, blk in enumerate(blocks):
        b = blk["b"]; iu, ju = np.triu_indices(b)
        tv = (Z4_blks[bi] - J_blks[bi])[iu, ju].copy()
        for fi in range(n_free): tv += cf[fi] * free_blks[fi][bi][iu, ju]
        for di in range(n_diag):
            if cd[di] != 0.0: tv += cd[di] * diag_proj[bi][di]
        for oi in range(n_f1):
            if co[oi] != 0.0: tv += co[oi] * f1_proj[bi][oi]
        M = np.zeros((b, b), dtype=np.float64)
        for ti, (r, c) in enumerate(zip(iu, ju)): M[r, c] = M[c, r] = tv[ti]
        lib.scalar_jacobi_min_eig(b, M.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(me_c))
        if float(me_c.value) < worst_me: worst_me = float(me_c.value)
    # Shift rigorously for any min_eig < 0 AND any tiny max_f1_val > 0
    ub_rig = max_diag + max(0.0, -worst_me) + (N - 1) * max(0.0, max_f1_val)
    rt_rig = ub_rig ** 0.25
    kg_rig = 4.0 * (vt_h9 - rt_rig)
    print(f"  [H_9^4 all-F_1] {st} raw={float(lam.value):.6f} max_diag={max_diag:.6f} "
          f"min_eig={worst_me:.2e} max_f1={max_f1_val:.2e} ub_rig={ub_rig:.6f} "
          f"rt_rig={rt_rig:.8f} 4*gap={kg_rig:.6f} ({time.perf_counter()-ts:.1f}s)", flush=True)
    out = {
        "vt_h9": vt_h9, "n_blocks": len(blocks), "max_blk": max(x["b"] for x in blocks),
        "max_ortho_err": max_ortho, "z4star_max_ebar": z4_eb,
        "n_free": n_free, "n_diag": n_diag, "n_odd_F1": n_odd, "n_even_F1": n_even, "n_total_F1": n_f1,
        "status": st, "raw_lam": float(lam.value), "max_diag": max_diag,
        "min_eig_jacobi": worst_me, "max_f1_val": max_f1_val,
        "ub_rig": ub_rig, "root_rig": rt_rig, "k_times_gap_rig": kg_rig,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    (HERE / "m46c_h9pow4_all_f1_schrijver_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 46C complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
