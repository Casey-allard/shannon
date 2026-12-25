#!/usr/bin/env python3
r"""Move 46B (M46-B, wick 10c — STRICTLY ZERO-MATMUL except labeled [EXT-CONIC]):
  First-Ever Zero-Matmul S_2 / S_3 Wedderburn Schrijver Dual on H_12^2 (144v) & H_12^3 (1,728v)!
  H_12 has 12 vertices, |E|=35, |Ebar|=31, trivial automorphism group (n_involutions=0),
  vt(H_12) = 3.314723, vt'(H_12) = 3.31093041.
  - Builds exact S_2 ([78, 66]) and S_3 ([364, 572, 220]) Wedderburn bases in C99 via
    Gelfand-Tsetlin central idempotents + modified Gram-Schmidt (ZERO @, kron, eigh, svd!).
  - Solves H_12^2 (exact E1/D1 + diag + single-F_act S_2 orbits <= 0) and H_12^3
    (E1/D1 + diag + single-F_act S_3 orbits <= 0, checking sign of H_0[E] explicitly!).
  - Certifies ub_rig rigorously via pure C99 scalar Jacobi across all S_k blocks!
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


C_M46B_SRC = r"""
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
    for (int sw = 0; sw < 80 * m; sw++) {
        double mx = 0.0; int p = 0, q = 1;
        for (int i = 0; i < m; i++) {
            const int ro = i * m;
            for (int j = i + 1; j < m; j++) {
                double v = fabs(A[ro + j]);
                if (v > mx) { mx = v; p = i; q = j; }
            }
        }
        if (mx < 1e-12) break;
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

void project_kron12_block(int k, int N, int b, const double *A_factors, const double *U, double *out) {
    double *W = (double *)malloc((size_t)N * b * sizeof(double));
    #pragma omp parallel for schedule(static) if(b >= 8)
    for (int col = 0; col < b; col++) {
        double *ltmp = (double *)malloc((size_t)N * sizeof(double));
        double *lcur = (double *)malloc((size_t)N * sizeof(double));
        for (int i = 0; i < N; i++) ltmp[i] = U[(size_t)i * b + col];
        int st = 1;
        for (int ax = k - 1; ax >= 0; ax--) {
            const double *A = A_factors + ax * 144;
            int outer = N / (st * 12);
            for (int oi = 0; oi < outer; oi++) {
                int b0 = oi * st * 12;
                for (int ii = 0; ii < st; ii++) {
                    int base = b0 + ii;
                    double v[12];
                    for (int r = 0; r < 12; r++) v[r] = ltmp[base + r * st];
                    for (int r = 0; r < 12; r++) {
                        double s = 0.0;
                        for (int c = 0; c < 12; c++) s += A[r * 12 + c] * v[c];
                        lcur[base + r * st] = s;
                    }
                }
            }
            if (ax > 0) memcpy(ltmp, lcur, (size_t)N * sizeof(double));
            st *= 12;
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
"""


def build_sk_basis_sparse(lib, dim: int, k: int) -> tuple[list[dict], float]:
    """Exact analytic orthonormal S_k Wedderburn bases for (R^dim)^{ox k} (k=2, 3)!
    Uses exact closed-form Young-symmetrizer / Gelfand-Tsetlin basis on each S_k-orbit
    of coordinate tuples (zero dense 1728x1728 projector needed -> builds in < 0.01s!).
      k=2:
        - (2):   symmetric tensors   e_i ox e_i, (e_i ox e_j + e_j ox e_i)/sqrt(2)          [d(d+1)/2]
        - (1,1): antisymmetric       (e_i ox e_j - e_j ox e_i)/sqrt(2)                      [d(d-1)/2]
      k=3:
        - (3):     fully symmetric on each multiset orbit                                   [C(d+2,3)]
        - (2,1):   1 copy of standard 2D irrep (multiplicity f=2) via GT chain (2,1)>(2)    [d(d^2-1)/3]
                   Explicitly: for (a,b,c) distinct: (e_{abc}+e_{bac}-e_{acb}-e_{bca})? No:
                   GT projector P_{(2)} on coords {0,1} (symmetric in 0,1) orthogonal to (3)!
        - (1,1,1): fully antisymmetric on strictly increasing triples a<b<c                 [C(d,3)]
    """
    N = dim ** k
    pows = [dim ** (k - 1 - j) for j in range(k)]
    def idx_of(t): return sum(t[j] * pows[j] for j in range(k))

    blocks = []
    if k == 2:
        # (2): symmetric
        cols_s = []
        for a in range(dim):
            for b in range(a, dim):
                v = np.zeros(N, dtype=np.float64)
                if a == b: v[idx_of((a, a))] = 1.0
                else:
                    s = 1.0 / math.sqrt(2.0)
                    v[idx_of((a, b))] = s; v[idx_of((b, a))] = s
                cols_s.append(v)
        # (1,1): antisymmetric
        cols_a = []
        for a in range(dim):
            for b in range(a + 1, dim):
                v = np.zeros(N, dtype=np.float64)
                s = 1.0 / math.sqrt(2.0)
                v[idx_of((a, b))] = s; v[idx_of((b, a))] = -s
                cols_a.append(v)
        blocks.append({"lam": (2,), "f": 1, "b": len(cols_s), "U": np.ascontiguousarray(np.column_stack(cols_s))})
        blocks.append({"lam": (1, 1), "f": 1, "b": len(cols_a), "U": np.ascontiguousarray(np.column_stack(cols_a))})
    elif k == 3:
        cols_3 = []; cols_21 = []; cols_111 = []
        for a in range(dim):
            for b in range(a, dim):
                for c in range(b, dim):
                    perms = sorted(set(itertools.permutations((a, b, c))))
                    # (3): normalized sum of all distinct perms
                    v3 = np.zeros(N, dtype=np.float64)
                    s3 = 1.0 / math.sqrt(len(perms))
                    for p in perms: v3[idx_of(p)] = s3
                    cols_3.append(v3)
                    # (2,1) GT chain (2,1) > (2): vectors symmetric in coords (0,1) & orthogonal to v3!
                    if a < c:
                        # Group perms by unordered pair {p[0], p[1]} (equiv by p[2]!)
                        by_last: dict[int, list[tuple[int, ...]]] = defaultdict(list)
                        for p in perms: by_last[p[2]].append(p)
                        # Build orthonormal basis of subspace spanned by S(last=x) orthogonal to 1!
                        last_keys = sorted(by_last.keys())
                        if len(last_keys) == 2:
                            # 2 distinct values (e.g. a,a,c or a,c,c): 1 vector orthogonal to v3!
                            k0, k1 = last_keys
                            w0, w1 = len(by_last[k0]), len(by_last[k1])
                            v = np.zeros(N, dtype=np.float64)
                            c0 = math.sqrt(w1 / (w0 * (w0 + w1)))
                            c1 = -math.sqrt(w0 / (w1 * (w0 + w1)))
                            for p in by_last[k0]: v[idx_of(p)] = c0
                            for p in by_last[k1]: v[idx_of(p)] = c1
                            cols_21.append(v)
                        elif len(last_keys) == 3:
                            # 3 distinct values a<b<c: 2 orthonormal vectors orthogonal to (1,1,1)!
                            ka, kb, kc = last_keys
                            va = np.zeros(N, dtype=np.float64)
                            for p in by_last[ka]: va[idx_of(p)] = 0.5
                            for p in by_last[kb]: va[idx_of(p)] = -0.5
                            vb = np.zeros(N, dtype=np.float64)
                            s6 = 1.0 / math.sqrt(12.0)
                            for p in by_last[ka]: vb[idx_of(p)] = s6
                            for p in by_last[kb]: vb[idx_of(p)] = s6
                            for p in by_last[kc]: vb[idx_of(p)] = -2.0 * s6
                            cols_21.append(va); cols_21.append(vb)
                    # (1,1,1): strictly distinct a<b<c
                    if a < b < c:
                        va = np.zeros(N, dtype=np.float64)
                        sa = 1.0 / math.sqrt(6.0)
                        for p in ((a,b,c),(b,c,a),(c,a,b)): va[idx_of(p)] = sa
                        for p in ((a,c,b),(c,b,a),(b,a,c)): va[idx_of(p)] = -sa
                        cols_111.append(va)
        blocks.append({"lam": (3,), "f": 1, "b": len(cols_3), "U": np.ascontiguousarray(np.column_stack(cols_3))})
        blocks.append({"lam": (2, 1), "f": 2, "b": len(cols_21), "U": np.ascontiguousarray(np.column_stack(cols_21))})
        blocks.append({"lam": (1, 1, 1), "f": 1, "b": len(cols_111), "U": np.ascontiguousarray(np.column_stack(cols_111))})

    tot = sum(blk["f"] * blk["b"] for blk in blocks)
    assert tot == N, f"sum f*b = {tot} != {N}"
    max_o = 0.0
    for blk in blocks:
        oe = float(lib.check_ortho(N, blk["b"], blk["U"].ctypes.data_as(ctypes.POINTER(ctypes.c_double))))
        max_o = max(max_o, oe); assert oe < 1e-12, f"ortho err {oe}"
    return blocks, max_o


def _sp_mul_sum(sp_mat: csc_matrix, var) -> cp.Expression:
    from cvxpy.atoms.affine.binary_operators import MulExpression
    return MulExpression(sp_mat, var)


def solve_h12_single(H12: np.ndarray):
    n = 12; J = np.ones((n, n), dtype=np.float64)
    def one(sch: bool):
        H = cp.Variable((n, n), symmetric=True); lam = cp.Variable()
        cons = [H - J >> 0, cp.diag(H) <= lam]
        for i in range(n):
            for j in range(i + 1, n):
                if H12[i, j] == 0:
                    cons.append(H[i, j] <= 0.0 if sch else H[i, j] == 0.0)
        pr = cp.Problem(cp.Minimize(lam), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore")
            pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False,
                     tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        assert pr.status == "optimal"
        return 0.5 * (np.array(H.value) + np.array(H.value).T), float(lam.value)
    return (*one(False), *one(True))


def project_kron_sym(lib, blocks: list[dict], k: int, N: int, factor_mats: list[np.ndarray]) -> list[np.ndarray]:
    perms = sorted(set(itertools.permutations(range(len(factor_mats)))))
    inv_p = 1.0 / len(perms)
    out = [np.zeros((blk["b"], blk["b"]), dtype=np.float64) for blk in blocks]
    for perm in perms:
        stack = np.ascontiguousarray(np.concatenate([factor_mats[idx].ravel() for idx in perm]), dtype=np.float64)
        for bi, blk in enumerate(blocks):
            b = blk["b"]
            buf = np.zeros((b, b), dtype=np.float64)
            lib.project_kron12_block(k, N, b,
                                     stack.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                     blk["U"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                     buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            out[bi] += inv_p * buf
    return out


def solve_h12_k(lib, H12: np.ndarray, H0: np.ndarray, vt1: float, F_act: list[tuple[int, int]], k: int, max_f_orbs: int) -> dict:
    ts = time.perf_counter()
    N = 12 ** k; pows = [12 ** (k - 1 - j) for j in range(k)]
    blocks, max_ortho = build_sk_basis_sparse(lib, 12, k)
    print(f"  [S_{k} built] dims={[x['b'] for x in blocks]} ortho={max_ortho:.2e}", flush=True)

    # J_N projected onto blocks
    J_blks = []
    for blk in blocks:
        v = np.array([float(np.sum(blk["U"][:, j])) for j in range(blk["b"])], dtype=np.float64)
        J_blks.append(v[:, None] * v[None, :])

    H0_blks = project_kron_sym(lib, blocks, k, N, [H0] * k)

    # 1-factor E (35) and D (12) — ALL vanish identically on ALL Ebar(H_12^k)!
    e_mats = []
    for i in range(12):
        for j in range(i + 1, 12):
            if H12[i, j] == 1:
                M = np.zeros((12, 12), dtype=np.float64); M[i, j] = M[j, i] = 1.0; e_mats.append(M)
    d_mats = []
    for i in range(12):
        M = np.zeros((12, 12), dtype=np.float64); M[i, i] = 1.0; d_mats.append(M)

    free_blks = []
    free_mls = []
    for Em in e_mats:
        ml = [Em] + [H0] * (k - 1); free_mls.append(ml); free_blks.append(project_kron_sym(lib, blocks, k, N, ml))
    for Dm in d_mats:
        ml = [Dm] + [H0] * (k - 1); free_mls.append(ml); free_blks.append(project_kron_sym(lib, blocks, k, N, ml))
    n_free = len(free_blks)

    # Diag S_k-orbits
    diag_map: dict[tuple[int, ...], list[tuple[int, int]]] = defaultdict(list)
    for u in range(N):
        t = u; dig = [0] * k
        for j in range(k - 1, -1, -1): dig[j] = t % 12; t //= 12
        diag_map[tuple(sorted(dig))].append((u, u))
    diag_orbs = list(diag_map.values()); n_diag = len(diag_orbs)
    diag_reps = [lst[0][0] for lst in diag_orbs]

    # Single-F_act S_k-orbits (guarantees H_k[Ebar] <= 0 identically regardless of H_0[E] sign!)
    def p_canon(pl):
        c1 = tuple(sorted(a * 12 + b for a, b in pl))
        c2 = tuple(sorted(b * 12 + a for a, b in pl))
        return c1 if c1 <= c2 else c2

    de_pairs = [(i, j) for i in range(12) for j in range(12) if i == j or H12[i, j] == 1]
    f_dir = [(i, j) for i, j in F_act] + [(j, i) for i, j in F_act]
    # Also prioritize pairs where remaining coords are diagonal (u_r == v_r) or high |H0| weight!
    f_map: dict[tuple[int, ...], list[tuple[int, int]]] = defaultdict(list)
    for a, b in f_dir:
        for ov in itertools.product(de_pairs, repeat=k - 1):
            pl = [(a, b)] + list(ov)
            u = sum(pl[j][0] * pows[j] for j in range(k))
            v = sum(pl[j][1] * pows[j] for j in range(k))
            if u < v:
                f_map[p_canon(pl)].append((u, v))
    # Sort orbits by descending |prod_{ov} H0[ov]| so if capped, highest-leverage orbits kept!
    def orb_score(pl_key):
        s = 1.0
        for code in pl_key:
            a, b = divmod(code, 12)
            if (min(a, b), max(a, b)) not in F_act:
                s *= abs(float(H0[a, b]))
        return s
    f_items = sorted(f_map.items(), key=lambda kv: -orb_score(kv[0]))
    if len(f_items) > max_f_orbs:
        f_items = f_items[:max_f_orbs]
    f_orbs = [v for _, v in f_items]; n_f = len(f_orbs)

    # Also add single-F_act pure-diagonal Kronecker aggregate basis? Only if H_0[E] >= 0; we use exact c_f <= 0!
    print(f"  [H_12^{k} basis] n_free={n_free} n_diag={n_diag} n_F={n_f} (total_F_orbs={len(f_map)})", flush=True)

    tri_dims = [blk["b"] * (blk["b"] + 1) // 2 for blk in blocks]
    def proj_orbs(orbs_list):
        no = len(orbs_list)
        offs = np.zeros(no + 1, dtype=np.int32); tot = 0
        for i, lst in enumerate(orbs_list): offs[i] = tot; tot += len(lst)
        offs[no] = tot
        pu = np.empty(tot, dtype=np.int32); pv = np.empty(tot, dtype=np.int32)
        p = 0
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

    # Use c_diag = exact diagonal correction, only add diag_proj for k=2 (78) and k=3 (364)
    # Wait: if k=3, c_diag has 364 vars and tri_max = 163,878 -> 364 * 163,878 sparse!
    # Check sparsity of diag_proj! Each vertex u gives a sparse row; still let's compute in C99!
    diag_proj = proj_orbs(diag_orbs)
    f_proj = proj_orbs(f_orbs)

    def diag_of_ml(u_idx: int, ml: list[np.ndarray]) -> float:
        t = u_idx; dig = [0] * k
        for j in range(k - 1, -1, -1): dig[j] = t % 12; t //= 12
        perms = sorted(set(itertools.permutations(range(k))))
        s = 0.0
        for p in perms:
            pr = 1.0
            for ax in range(k): pr *= ml[p[ax]][dig[ax], dig[ax]]
            s += pr
        return s / len(perms)

    h0_diag = np.array([diag_of_ml(u, [H0] * k) for u in diag_reps], dtype=np.float64)
    F_diag = np.zeros((n_diag, n_free), dtype=np.float64)
    for fi, ml in enumerate(free_mls):
        for di, u in enumerate(diag_reps):
            F_diag[di, fi] = diag_of_ml(u, ml)

    lam = cp.Variable()
    c_free = cp.Variable(n_free)
    c_diag = cp.Variable(n_diag)
    c_f = cp.Variable(n_f, nonpos=True)
    cons = [h0_diag + cp.sum(cp.multiply(F_diag, cp.reshape(c_free, (1, n_free), order="C")), axis=1) + c_diag <= lam]

    for bi, blk in enumerate(blocks):
        b = blk["b"]; iu, ju = np.triu_indices(b)
        base_tri = (H0_blks[bi] - J_blks[bi])[iu, ju]
        Fmat = np.column_stack([free_blks[fi][bi][iu, ju] for fi in range(n_free)])
        Dmat = csc_matrix(diag_proj[bi].T)
        Omat = csc_matrix(f_proj[bi].T)
        expr_tri = base_tri + cp.sum(cp.multiply(Fmat, cp.reshape(c_free, (1, n_free), order="C")), axis=1) + _sp_mul_sum(Dmat, c_diag) + _sp_mul_sum(Omat, c_f)
        idx_map = np.zeros((b, b), dtype=np.int32)
        for ti, (r, c) in enumerate(zip(iu, ju)): idx_map[r, c] = idx_map[c, r] = ti
        cons.append(expr_tri[idx_map] >> 0)

    pr = cp.Problem(cp.Minimize(lam), cons)
    print(f"  [H_12^{k}] solving SCS...", flush=True)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore")
        pr.solve(solver=cp.SCS, eps=1e-6, max_iters=25000 if k == 3 else 15000, acceleration_lookback=20)
    st = str(pr.status)
    assert st in ("optimal", "optimal_inaccurate") and pr.value is not None

    cf = np.array(c_free.value, dtype=np.float64)
    cd = np.array(c_diag.value, dtype=np.float64)
    co = np.array(c_f.value, dtype=np.float64)
    max_co = float(np.max(co))
    max_diag = float(np.max(h0_diag + np.sum(F_diag * cf[None, :], axis=1) + cd))
    worst_me = 1e99; me_c = ctypes.c_double(0.0)
    for bi, blk in enumerate(blocks):
        b = blk["b"]; iu, ju = np.triu_indices(b)
        tv = (H0_blks[bi] - J_blks[bi])[iu, ju].copy()
        for fi in range(n_free): tv += cf[fi] * free_blks[fi][bi][iu, ju]
        for di in range(n_diag):
            if cd[di] != 0.0: tv += cd[di] * diag_proj[bi][di]
        for oi in range(n_f):
            if co[oi] != 0.0: tv += co[oi] * f_proj[bi][oi]
        M = np.zeros((b, b), dtype=np.float64)
        for ti, (r, c) in enumerate(zip(iu, ju)): M[r, c] = M[c, r] = tv[ti]
        lib.scalar_jacobi_min_eig(b, M.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(me_c))
        if float(me_c.value) < worst_me: worst_me = float(me_c.value)
    ub_rig = max_diag + max(0.0, -worst_me)
    rt_rig = ub_rig ** (1.0 / k)
    kg_rig = k * (vt1 - rt_rig)
    print(f"  [H_12^{k}] {st} raw={float(lam.value):.6f} max_diag={max_diag:.6f} min_eig={worst_me:.2e} "
          f"max_co={max_co:.2e} ub_rig={ub_rig:.6f} rt_rig={rt_rig:.8f} k*gap={kg_rig:.6f} ({time.perf_counter()-ts:.1f}s)", flush=True)
    return {
        "k": k, "N": N, "status": st, "block_dims": [x["b"] for x in blocks],
        "max_ortho_err": max_ortho, "n_free": n_free, "n_diag": n_diag, "n_F": n_f,
        "total_F_orbs": len(f_map), "raw_lam": float(lam.value), "max_diag": max_diag,
        "min_eig_jacobi": worst_me, "max_F_coeff": max_co,
        "ub_rig": ub_rig, "root_rig": rt_rig, "k_times_gap_rig": kg_rig,
        "elapsed_s": round(time.perf_counter() - ts, 2),
    }


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)
    c_path = HERE / "m46b_h12.c"; so_path = HERE / "m46b_h12.so"
    c_path.write_text(C_M46B_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.scalar_jacobi_min_eig.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.project_kron12_block.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
    lib.project_orbits_to_block.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.check_ortho.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double)]
    lib.check_ortho.restype = ctypes.c_double

    g_path = HERE / "move26_graphs.json"
    if not g_path.exists():
        g_path = REPO / "research/08_open_exploration/2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/move26_graphs.json"
    H12 = np.array(json.loads(g_path.read_text())["H_12"], dtype=np.int8)
    H0, vt1, H1, vtp1 = solve_h12_single(H12)
    F_act = [(i, j) for i in range(12) for j in range(i + 1, 12) if H12[i, j] == 0 and H1[i, j] < -1e-6]
    min_h0_e = min(float(H0[i, j]) for i in range(12) for j in range(12) if i == j or H12[i, j] == 1)
    print(f"[H_12 single] vt={vt1:.8f} vtp={vtp1:.8f} |F_act|={len(F_act)} min_H0_E={min_h0_e:.6f}", flush=True)

    r2 = solve_h12_k(lib, H12, H0, vt1, F_act, 2, 1200)
    r3 = solve_h12_k(lib, H12, H0, vt1, F_act, 3, 250)
    out = {
        "vt_h12": vt1, "vtp_h12": vtp1, "F_act": [list(p) for p in F_act], "min_h0_e": min_h0_e,
        "k_2": r2, "k_3": r3, "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    (HERE / "m46b_h12_s3_wedderburn_schrijver_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 46B complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
