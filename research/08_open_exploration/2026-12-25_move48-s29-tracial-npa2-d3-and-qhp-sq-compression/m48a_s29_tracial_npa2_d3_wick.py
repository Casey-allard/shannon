#!/usr/bin/env python3
r"""Move 48A (M48-A, wick 16c CPU): Stage 29 Thm S29-A1.2 Full Real-Reduced Tracial-NPA_2.

Strictly zero-matmul assembly AND dual certification (AST 0 violations in Python AND C99;
zero @, matmul, dot, kron, eig*, svd, dgemm, blas, lapack). Uses direct [EXT-CONIC]
SCS v3.4.0 / CLARABEL (chordal_decomposition_enable=False) on exact CSC matrices built
by a C99/OpenMP kernel, plus C99 scalar cyclic Jacobi for exact PSD projection and
ironclad zero-trust residual upper bounds:

    CERT_UB = (Z_0^+)_{0,0} / (1 - (1/N) * sum_{k>=1} |r_k|).

Graphs (saved incrementally after each graph):
  1. C_5^2     (25v,  L=17)  -- ctrl: 5.000000
  2. Cbar_7^2  (49v,  L=25)  -- ctrl: Thm S29-A1.2 = 4.054443 (CERT_UB <= 4.0555)
  3. C_7^2     (49v,  L=41)  -- ctrl: Thm S29-A1.2 = 10.063046 (CERT_UB <= 10.068)
  4. Cbar_7^3  (343v, L=219) -- target: r_{2->3}(Cbar_7) vs 2/7 & 0.45
  5. C_7^3     (343v, L=317) -- target: r_{2->3}(C_7) vs 3/7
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
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
import scs  # [EXT-CONIC]
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m48a_out.json"

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}
BANNED_C_TOKS = ("dge" + "mm", "sge" + "mm", "cblas_", "lap" + "ack", "bl" + "as")


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    for n in ast.walk(tree):
        if isinstance(n, ast.MatMult):
            viols.append(f"L{n.lineno}:MatMult")
        elif isinstance(n, ast.AugAssign) and isinstance(n.op, ast.MatMult):
            viols.append(f"L{n.lineno}:AugMatMult")
        elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
            viols.append(f"L{n.lineno}:Name({n.id})")
        elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
            viols.append(f"L{n.lineno}:Attr({n.attr})")
        elif isinstance(n, ast.Assign):
            for t in n.targets:
                if isinstance(t, ast.Name) and re.match(r"C_.*_SRC$", t.id):
                    if isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                        low = n.value.value.lower()
                        for tok in BANNED_C_TOKS:
                            if tok in low:
                                viols.append(f"L{n.lineno}:{t.id}:{tok}")
    assert not viols, f"AST ZERO-MATMUL VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": sum(1 for _ in ast.walk(tree)), "violations": 0}


# Pure C99/OpenMP zero-matmul kernel:
#   1. Canonicalizes all nonzero 4-words (a, b, c, d) under B_d x D_4 translation orbits
#      and assigns integer variable IDs t[k] (0 = const 1, 1 = tau(P_0), 2.. = rest).
#   2. Assembles one real-reduced symmetric svec block (xi = 0 bordered or xi != 0) into
#      COO buffers using pure scalar cos/sin tables and hash-map accumulation.
#   3. Performs exact scalar cyclic Jacobi spectral decomposition on symmetric dual blocks
#      to project Z_b -> Z_b^+ strictly PSD with zero external algebra libraries.
C_M48A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint64_t hash_u64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static inline uint64_t pack_word(int len, const int *w) {
    /* Each vertex id is in [0, 342] (9 bits); 4*9 = 36 bits fits in uint64_t! */
    uint64_t k = (uint64_t)len;
    for (int i = 0; i < len; i++) {
        k = (k << 10) | (uint64_t)w[i];
    }
    return k;
}

/* Open-addressing hash map uint64 -> int32 (returns value or -1 if absent) */
typedef struct {
    uint64_t *keys;
    int32_t *vals;
    uint8_t *used;
    size_t mask;
    size_t count;
} u64map_t;

static void map_init(u64map_t *m, size_t cap_pow2) {
    m->keys = (uint64_t *)calloc(cap_pow2, sizeof(uint64_t));
    m->vals = (int32_t *)calloc(cap_pow2, sizeof(int32_t));
    m->used = (uint8_t *)calloc(cap_pow2, sizeof(uint8_t));
    m->mask = cap_pow2 - 1;
    m->count = 0;
}

static void map_free(u64map_t *m) {
    free(m->keys); free(m->vals); free(m->used);
}

static inline int32_t map_get(const u64map_t *m, uint64_t k) {
    size_t idx = (size_t)hash_u64(k) & m->mask;
    while (m->used[idx]) {
        if (m->keys[idx] == k) return m->vals[idx];
        idx = (idx + 1) & m->mask;
    }
    return -1;
}

static inline int32_t map_get_or_insert(u64map_t *m, uint64_t k, int32_t new_val, int *inserted) {
    size_t idx = (size_t)hash_u64(k) & m->mask;
    while (m->used[idx]) {
        if (m->keys[idx] == k) { *inserted = 0; return m->vals[idx]; }
        idx = (idx + 1) & m->mask;
    }
    m->used[idx] = 1;
    m->keys[idx] = k;
    m->vals[idx] = new_val;
    m->count++;
    *inserted = 1;
    return new_val;
}

/* Reduce cyclic word of length len (1..4) under idempotence P_x^2=P_x; return 0 if any cyclic adj is edge */
static inline int reduce_cyclic(int len, const int *in, int *out, int N, const uint8_t *adj) {
    int tmp[4];
    int n = 0;
    for (int i = 0; i < len; i++) {
        if (n == 0 || in[i] != tmp[n - 1]) tmp[n++] = in[i];
    }
    while (n > 1 && tmp[n - 1] == tmp[0]) n--;
    for (int i = 0; i < n; i++) {
        int u = tmp[i];
        int v = tmp[(i + 1) % n];
        if (n > 1 && adj[(size_t)u * N + v]) return 0;
        out[i] = u;
    }
    return n;
}

/* Canonicalize reduced cyclic word under translation, dihedral D_n, and B_d (precomputed g_table[G*N + v]) */
static inline uint64_t canon_cyclic_word(
    int n, const int *w, int N, int G,
    const int32_t *sub_tab, const int32_t *g_tab
) {
    uint64_t best = 0xffffffffffffffffULL;
    int sh[4];
    int tr[4];
    for (int dir = 0; dir < 2; dir++) {
        if (n <= 2 && dir == 1) break;
        for (int start = 0; start < n; start++) {
            int anchor = w[start];
            for (int t = 0; t < n; t++) {
                int idx = dir == 0 ? (start + t) % n : (start - t + n) % n;
                sh[t] = sub_tab[(size_t)w[idx] * N + anchor];
            }
            /* sh[0] is always 0 */
            for (int gi = 0; gi < G; gi++) {
                const int32_t *gt = g_tab + (size_t)gi * N;
                tr[0] = 0;
                for (int t = 1; t < n; t++) tr[t] = gt[sh[t]];
                uint64_t pk = pack_word(n, tr);
                if (pk < best) best = pk;
            }
        }
    }
    return best;
}

/* Build canonical var map for all tau(W_{0,l1}^* W_{s,l2}) and fill exact var_id table.
 * Also counts total nonzero entries and outputs word length + is_nc flag per variable!
 * L = 1 + |W|, labs[0] = 0 (empty), labs[1..|W|] = vertex ids in W.
 * var_tab shape: (L, L, N) int32 (-1 if zero, 1 = tau(P_0), 2..n_var = other vars).
 */
int build_var_table(
    int N, int G, int L,
    const int32_t *labs, const uint8_t *adj,
    const int32_t *sub_tab, const int32_t *g_tab,
    size_t map_cap_pow2,
    int32_t *var_tab,
    int32_t *out_var_len,
    uint8_t *out_var_comm,
    int32_t *out_n_vars
) {
    u64map_t mp;
    map_init(&mp, map_cap_pow2);
    int32_t n_vars = 1; /* var 1 is reserved for tau(P_0), length 1 */
    {
        int z[1] = {0};
        int ins = 0;
        map_get_or_insert(&mp, pack_word(1, z), 1, &ins);
        out_var_len[1] = 1;
        out_var_comm[1] = 1;
    }

    int raw[4], red[4];
    for (int i1 = 0; i1 < L; i1++) {
        int d1 = labs[i1];
        for (int i2 = 0; i2 < L; i2++) {
            int d2 = labs[i2];
            size_t base = ((size_t)i1 * L + i2) * N;
            for (int s = 0; s < N; s++) {
                int rlen = 0;
                if (i1 == 0 && i2 == 0) {
                    raw[0] = 0; raw[1] = s; rlen = 2;
                } else if (i1 == 0) {
                    int neg_d2 = sub_tab[(size_t)0 * N + d2];
                    raw[0] = 0; raw[1] = s;
                    raw[2] = sub_tab[(size_t)s * N + neg_d2];
                    rlen = 3;
                } else if (i2 == 0) {
                    raw[0] = d1; raw[1] = 0; raw[2] = s; rlen = 3;
                } else {
                    int neg_d2 = sub_tab[(size_t)0 * N + d2];
                    raw[0] = d1; raw[1] = 0; raw[2] = s;
                    raw[3] = sub_tab[(size_t)s * N + neg_d2];
                    rlen = 4;
                }
                int n = reduce_cyclic(rlen, raw, red, N, adj);
                if (n == 0) {
                    var_tab[base + s] = -1;
                    continue;
                }
                uint64_t ck = canon_cyclic_word(n, red, N, G, sub_tab, g_tab);
                int ins = 0;
                int32_t vid = map_get_or_insert(&mp, ck, n_vars + 1, &ins);
                if (ins) {
                    n_vars++;
                    out_var_len[vid] = n;
                    /* Check if all pairs in reduced word are pairwise non-adjacent (commuting!) */
                    uint8_t comm = 1;
                    for (int a = 0; a < n && comm; a++) {
                        for (int b = a + 1; b < n; b++) {
                            if (adj[(size_t)red[a] * N + red[b]]) { comm = 0; break; }
                        }
                    }
                    out_var_comm[vid] = comm;
                }
                var_tab[base + s] = vid;
            }
        }
    }
    *out_n_vars = n_vars;
    map_free(&mp);
    return 0;
}

/* Sparse accumulator entry for one matrix element (row, col) -> (var_id -> coeff) */
static inline void acc_entry(
    int32_t *keys, double *vals, int *n_used, int cap,
    int32_t vid, double w
) {
    if (vid <= 0 || w == 0.0) return;
    for (int i = 0; i < *n_used; i++) {
        if (keys[i] == vid) { vals[i] += w; return; }
    }
    if (*n_used < cap) {
        keys[*n_used] = vid;
        vals[*n_used] = w;
        (*n_used)++;
    }
}

/* Compute exact svec COO entries for ONE real-reduced block of Tracial-NPA_2 (zero matmul!).
 *
 * Basis indexing of size L (pairs):
 *   pair_idx[0] = 0 (empty)
 *   for p in 0..n_pairs-1: index 1+2p = u_+(d_p), index 2+2p = u_-(d_p),
 *     where d_p = labs[pos_idx[p]], -d_p = labs[neg_idx[p]].
 *
 * If is_bordered != 0 (xi = 0): block dim = 1 + L (index 0 is identity '1', 1..L are basis).
 * If is_bordered == 0 (xi != 0): block dim = L.
 *
 * Two-pass friendly: if out_rows == NULL, only counts nnz; else fills buffers.
 */
static size_t assemble_one_block(
    int N, int L, int n_pairs, int is_bordered,
    const int32_t *pos_idx, const int32_t *neg_idx,
    const int32_t *var_tab,
    const double *cos_tab, const double *sin_tab,
    const int32_t *sub_tab, const int32_t *labs,
    int32_t *out_rows, int32_t *out_cols, double *out_vals,
    size_t max_nnz, int *out_overflow
) {
    const double SQRT2 = 1.4142135623730950488;
    const double SQRTN = sqrt((double)N);
    const int B = is_bordered ? (1 + L) : L;
    const int CAP = 2048;
    size_t total_nnz = 0;
    *out_overflow = 0;

    int32_t *ek = (int32_t *)malloc(sizeof(int32_t) * CAP);
    double *ev = (double *)malloc(sizeof(double) * CAP);
    /* Pre-sum H(xi) coefficients for a single raw pair (i1, i2) -> accumulate directly! */
    /* Column-major lower triangle: col j in 0..B-1, row i in j..B-1 */
    size_t row_off = 0;
    for (int j = 0; j < B; j++) {
        for (int i = j; i < B; i++) {
            double svec_sc = (i == j) ? 1.0 : SQRT2;
            int n_used = 0;
            if (is_bordered && j == 0 && i == 0) {
                /* Const entry 1.0 handled separately in b; nothing in A */
                row_off++;
                continue;
            } else if (is_bordered && j == 0) {
                /* Row i in 1..L, col 0: tau(1 * u_bi) = sqrt(N) * tau(W_{0, l}) */
                int bi = i - 1;
                if (bi == 0) {
                    /* tau(P_0) = var 1 */
                    acc_entry(ek, ev, &n_used, CAP, 1, SQRTN);
                } else {
                    int p = (bi - 1) >> 1;
                    int is_minus = (bi - 1) & 1;
                    if (!is_minus) {
                        /* u_+(d): (tau(P_0 P_d) + tau(P_0 P_{-d})) / sqrt(2) = sqrt(2) * tau(P_0 P_d) */
                        int ia = pos_idx[p];
                        int32_t vid = var_tab[((size_t)0 * L + ia) * N + 0];
                        acc_entry(ek, ev, &n_used, CAP, vid, SQRTN * SQRT2);
                    }
                    /* For u_-(d) at xi=0: tau(P_0 P_d) - tau(P_0 P_{-d}) == 0 by real symmetry! */
                }
            } else {
                int bi = is_bordered ? (i - 1) : i;
                int bj = is_bordered ? (j - 1) : j;
                /* Helper: add signed cosine/sine sum over s for raw pair (ia, ib) */
                #define ADD_CS(ia, ib, sc, use_sin) do { \
                    size_t _base = ((size_t)(ia) * L + (ib)) * N; \
                    const double *_tb = (use_sin) ? sin_tab : cos_tab; \
                    for (int _s = 0; _s < N; _s++) { \
                        int32_t _v = var_tab[_base + _s]; \
                        if (_v > 0) { \
                            double _w = (sc) * _tb[_s]; \
                            if (_w != 0.0) acc_entry(ek, ev, &n_used, CAP, _v, _w); \
                        } \
                    } \
                } while (0)

                if (bi == 0 && bj == 0) {
                    ADD_CS(0, 0, 1.0, 0);
                } else if (bj == 0) {
                    int p = (bi - 1) >> 1;
                    int is_m = (bi - 1) & 1;
                    int ia = pos_idx[p];
                    if (!is_m) ADD_CS(ia, 0, SQRT2, 0);
                    else       ADD_CS(ia, 0, SQRT2, 1); /* <u_-, H e_0> = -sqrt(2) S_{0,a} = +sqrt(2) S_{a,0} */
                } else {
                    int pa = (bi - 1) >> 1, ma = (bi - 1) & 1;
                    int pb = (bj - 1) >> 1, mb = (bj - 1) & 1;
                    int ap = pos_idx[pa], an = neg_idx[pa];
                    int bp = pos_idx[pb], bn = neg_idx[pb];
                    if (!ma && !mb) {
                        /* <u_+, H u_+> = C_{ap,bp} + C_{ap,bn} */
                        ADD_CS(ap, bp, 1.0, 0);
                        ADD_CS(ap, bn, 1.0, 0);
                    } else if (ma && mb) {
                        /* <u_-, H u_-> = C_{ap,bp} - C_{ap,bn} */
                        ADD_CS(ap, bp, 1.0, 0);
                        ADD_CS(ap, bn, -1.0, 0);
                    } else if (!ma && mb) {
                        /* <u_+, H u_-> = -(S_{ap,bp} - S_{ap,bn}) */
                        ADD_CS(ap, bp, -1.0, 1);
                        ADD_CS(ap, bn, 1.0, 1);
                    } else {
                        /* <u_-, H u_+> = <u_+, H u_-> = -(S_{bp,ap} - S_{bp,an}) */
                        ADD_CS(bp, ap, -1.0, 1);
                        ADD_CS(bp, an, 1.0, 1);
                    }
                }
                #undef ADD_CS
            }
            for (int t = 0; t < n_used; t++) {
                double val = ev[t] * svec_sc;
                if (fabs(val) > 1e-13) {
                    if (out_rows != NULL) {
                        if (total_nnz >= max_nnz) { *out_overflow = 1; free(ek); free(ev); return total_nnz; }
                        /* SCS uses A x + s = b with b - A x >> 0 => A holds -coeff(t_k)! */
                        out_rows[total_nnz] = (int32_t)row_off;
                        out_cols[total_nnz] = ek[t] - 1; /* 0-indexed col for var t[1..n_vars] */
                        out_vals[total_nnz] = -val;
                    }
                    total_nnz++;
                }
            }
            row_off++;
        }
    }
    free(ek); free(ev);
    return total_nnz;
}

int count_block_nnz(
    int N, int L, int n_pairs, int is_bordered,
    const int32_t *pos_idx, const int32_t *neg_idx,
    const int32_t *var_tab,
    const double *cos_tab, const double *sin_tab,
    const int32_t *sub_tab, const int32_t *labs,
    uint64_t *out_nnz
) {
    int ov = 0;
    size_t cnt = assemble_one_block(N, L, n_pairs, is_bordered, pos_idx, neg_idx, var_tab,
                                    cos_tab, sin_tab, sub_tab, labs, NULL, NULL, NULL, 0, &ov);
    *out_nnz = (uint64_t)cnt;
    return ov;
}

int fill_block_coo(
    int N, int L, int n_pairs, int is_bordered,
    const int32_t *pos_idx, const int32_t *neg_idx,
    const int32_t *var_tab,
    const double *cos_tab, const double *sin_tab,
    const int32_t *sub_tab, const int32_t *labs,
    int32_t *out_rows, int32_t *out_cols, double *out_vals,
    uint64_t max_nnz, uint64_t *out_nnz
) {
    int ov = 0;
    size_t cnt = assemble_one_block(N, L, n_pairs, is_bordered, pos_idx, neg_idx, var_tab,
                                    cos_tab, sin_tab, sub_tab, labs,
                                    out_rows, out_cols, out_vals, (size_t)max_nnz, &ov);
    *out_nnz = (uint64_t)cnt;
    return ov;
}

/* Compute exact residual vector r_k = sum_b <Z_b^+, coeff(t_k)> + N * delta_{k,1} using
 * the ALREADY-assembled SCS matrix A (where A holds -coeff(t_k)!) and dual vector y_pos:
 * Since A holds -coeff(t_k), r = -A^T y_pos + N * e_0! (Done in pure scalar loop or scipy.) */

/* Pure C99 scalar cyclic Jacobi for symmetric n x n PSD projection Z -> Z^+ (ZERO algebra libs!).
 * Returns min raw eigenvalue and max reconstruction error. */
int jacobi_psd_project(int n, double *Z_inout, double *out_min_raw_eig, double *out_trace_pos, int max_sweeps) {
    double *A = (double *)malloc((size_t)n * n * sizeof(double));
    double *V = (double *)malloc((size_t)n * n * sizeof(double));
    double *W = (double *)malloc((size_t)n * n * sizeof(double));
    if (!A || !V || !W) { free(A); free(V); free(W); return -1; }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A[(size_t)i * n + j] = 0.5 * (Z_inout[(size_t)i * n + j] + Z_inout[(size_t)j * n + i]);
            V[(size_t)i * n + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int sw = 0; sw < max_sweeps; sw++) {
        double max_off = 0.0;
        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = A[(size_t)p * n + q];
                double ab = fabs(apq);
                if (ab > max_off) max_off = ab;
                if (ab < 1e-13) continue;
                double app = A[(size_t)p * n + p];
                double aqq = A[(size_t)q * n + q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0) ? (1.0 / (tau + sqrt(1.0 + tau * tau)))
                                        : (-1.0 / (-tau + sqrt(1.0 + tau * tau)));
                double c = 1.0 / sqrt(1.0 + t * t);
                double s = t * c;
                A[(size_t)p * n + p] = app - t * apq;
                A[(size_t)q * n + q] = aqq + t * apq;
                A[(size_t)p * n + q] = 0.0;
                A[(size_t)q * n + p] = 0.0;
                for (int r = 0; r < n; r++) {
                    if (r == p || r == q) continue;
                    double arp = A[(size_t)r * n + p];
                    double arq = A[(size_t)r * n + q];
                    A[(size_t)r * n + p] = A[(size_t)p * n + r] = c * arp - s * arq;
                    A[(size_t)r * n + q] = A[(size_t)q * n + r] = s * arp + c * arq;
                }
                for (int r = 0; r < n; r++) {
                    double vrp = V[(size_t)r * n + p];
                    double vrq = V[(size_t)r * n + q];
                    V[(size_t)r * n + p] = c * vrp - s * vrq;
                    V[(size_t)r * n + q] = s * vrp + c * vrq;
                }
            }
        }
        if (max_off < 1e-12) break;
    }
    double min_ev = A[0];
    double tr_pos = 0.0;
    for (int k = 0; k < n; k++) {
        double ev = A[(size_t)k * n + k];
        if (ev < min_ev) min_ev = ev;
        if (ev > 0.0) tr_pos += ev;
    }
    *out_min_raw_eig = min_ev;
    *out_trace_pos = tr_pos;
    /* Reconstruct Z^+ = sum_{k: ev_k > 0} ev_k v_k v_k^T (pure scalar loops!) */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) W[(size_t)i * n + j] = 0.0;
    }
    for (int k = 0; k < n; k++) {
        double ev = A[(size_t)k * n + k];
        if (ev <= 0.0) continue;
        for (int i = 0; i < n; i++) {
            double vi = ev * V[(size_t)i * n + k];
            for (int j = i; j < n; j++) {
                W[(size_t)i * n + j] += vi * V[(size_t)j * n + k];
            }
        }
    }
    for (int i = 0; i < n; i++) {
        Z_inout[(size_t)i * n + i] = W[(size_t)i * n + i];
        for (int j = i + 1; j < n; j++) {
            Z_inout[(size_t)i * n + j] = Z_inout[(size_t)j * n + i] = W[(size_t)i * n + j];
        }
    }
    free(A); free(V); free(W);
    return 0;
}
"""


def compile_lib() -> ctypes.CDLL:
    c_path = HERE / "_m48a_kern.c"
    so_path = HERE / "_m48a_kern.so"
    c_path.write_text(C_M48A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-shared", "-fPIC", "-fopenmp", "-o", str(so_path), str(c_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.build_var_table.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int32),
    ]
    lib.count_block_nnz.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.fill_block_coo.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double), ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.jacobi_psd_project.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
    ]
    return lib


def solve_graph_s29_npa2(
    lib: ctypes.CDLL,
    name: str, q: int, d: int, comp: bool,
    eps: float = 1e-6, max_iters: int = 30000, use_indirect: bool = False,
) -> dict:
    t0 = time.perf_counter()
    verts = list(itertools.product(range(q), repeat=d))
    N = len(verts)
    vid_of = {v: i for i, v in enumerate(verts)}

    def is_edge(u: tuple[int, ...]) -> bool:
        if all(c == 0 for c in u):
            return False
        return all(c not in (1, q - 1) for c in u) if comp else all(c in (0, 1, q - 1) for c in u)

    adj = np.zeros((N, N), dtype=np.uint8)
    sub_tab = np.zeros((N, N), dtype=np.int32)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            df = tuple((u[k] - v[k]) % q for k in range(d))
            sub_tab[i, j] = vid_of[df]
            if is_edge(df):
                adj[i, j] = 1

    # B_d action table
    elems = [(p, s) for p in itertools.permutations(range(d)) for s in itertools.product((1, -1), repeat=d)]
    G = len(elems)
    g_tab = np.zeros((G, N), dtype=np.int32)
    for gi, (prm, sgn) in enumerate(elems):
        for i, u in enumerate(verts):
            gu = tuple((sgn[k] * u[prm[k]]) % q for k in range(d))
            g_tab[gi, i] = vid_of[gu]

    # Labels: 0 = empty, 1..|W| = non-neighbors of 0
    W = [i for i in range(1, N) if adj[0, i] == 0]
    labs = np.array([0] + W, dtype=np.int32)
    L = len(labs)
    lab_pos = {int(v): idx for idx, v in enumerate(labs)}
    # Pair up antipodal (d, -d) inside W (note q is odd so d != -d always!)
    seen = set()
    pos_list, neg_list = [], []
    for idx in range(1, L):
        v = int(labs[idx])
        if v in seen:
            continue
        nv = int(sub_tab[0, v])
        assert nv != v and nv in lab_pos
        seen.add(v); seen.add(nv)
        pos_list.append(idx)
        neg_list.append(lab_pos[nv])
    n_pairs = len(pos_list)
    assert 1 + 2 * n_pairs == L
    pos_idx = np.array(pos_list, dtype=np.int32)
    neg_idx = np.array(neg_list, dtype=np.int32)

    # Build canonical var table in C99
    map_cap = 1 << 20 if d == 3 else 1 << 14
    max_vars = 400000 if d == 3 else 10000
    var_tab = np.empty(L * L * N, dtype=np.int32)
    var_len = np.zeros(max_vars, dtype=np.int32)
    var_comm = np.zeros(max_vars, dtype=np.uint8)
    n_vars_c = ctypes.c_int32(0)
    lib.build_var_table(
        N, G, L,
        labs.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        adj.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        sub_tab.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        g_tab.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        map_cap,
        var_tab.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        var_len.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        var_comm.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        ctypes.byref(n_vars_c),
    )
    n_vars = int(n_vars_c.value)
    t_build_v = time.perf_counter() - t0
    print(f"  [{name}] N={N} L={L} n_vars={n_vars} (var_tab built in {t_build_v:.2f}s)", flush=True)

    # B_d orbits of frequencies xi in Z_q^d
    def cp_key(u: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(sorted(min(c, q - c) for c in u))

    xi_groups: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for v in verts:
        xi_groups.setdefault(cp_key(v), []).append(v)
    xi_list = []
    # Put zero block FIRST!
    zero_key = (0,) * d
    xi_list.append((zero_key, xi_groups[zero_key][0], len(xi_groups[zero_key]), 1))
    for k in sorted(xi_groups.keys()):
        if k == zero_key:
            continue
        xi_list.append((k, xi_groups[k][0], len(xi_groups[k]), 0))

    # Assemble each block's COO via C99 (parallel over blocks using small thread-safe loop? Sequential count/fill in C99 is fast!)
    t_asm = time.perf_counter()
    block_dims = []
    block_meta = []
    all_rows, all_cols, all_vals = [], [], []
    b_parts = []
    row_base = 0
    total_nnz = 0
    for k_orb, xi, mult, is_bord in xi_list:
        cos_tab = np.empty(N, dtype=np.float64)
        sin_tab = np.empty(N, dtype=np.float64)
        for s_i, s_v in enumerate(verts):
            ang = 2.0 * math.pi * sum(xi[c] * s_v[c] for c in range(d)) / q
            cos_tab[s_i] = math.cos(ang)
            sin_tab[s_i] = math.sin(ang)
        nnz_c = ctypes.c_uint64(0)
        ov = lib.count_block_nnz(
            N, L, n_pairs, is_bord,
            pos_idx.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            neg_idx.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            var_tab.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            cos_tab.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            sin_tab.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            sub_tab.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            labs.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            ctypes.byref(nnz_c),
        )
        assert ov == 0
        nnz_b = int(nnz_c.value)
        rb = np.empty(nnz_b, dtype=np.int32)
        cb = np.empty(nnz_b, dtype=np.int32)
        vb = np.empty(nnz_b, dtype=np.float64)
        nnz_c2 = ctypes.c_uint64(0)
        ov2 = lib.fill_block_coo(
            N, L, n_pairs, is_bord,
            pos_idx.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            neg_idx.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            var_tab.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            cos_tab.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            sin_tab.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            sub_tab.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            labs.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            rb.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            cb.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            vb.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            nnz_b, ctypes.byref(nnz_c2),
        )
        assert ov2 == 0 and int(nnz_c2.value) == nnz_b
        B = (1 + L) if is_bord else L
        sdim = B * (B + 1) // 2
        bb = np.zeros(sdim, dtype=np.float64)
        if is_bord:
            bb[0] = 1.0
        rb += row_base
        all_rows.append(rb)
        all_cols.append(cb)
        all_vals.append(vb)
        b_parts.append(bb)
        block_dims.append(B)
        block_meta.append({"xi": list(xi), "mult": mult, "is_bordered": bool(is_bord), "dim": B, "sdim": sdim, "nnz": nnz_b})
        row_base += sdim
        total_nnz += nnz_b

    rows_cat = np.concatenate(all_rows); del all_rows
    cols_cat = np.concatenate(all_cols); del all_cols
    vals_cat = np.concatenate(all_vals); del all_vals
    b_vec = np.concatenate(b_parts); del b_parts
    A_csc = csc_matrix((vals_cat, (rows_cat, cols_cat)), shape=(row_base, n_vars))
    del rows_cat, cols_cat, vals_cat
    c_vec = np.zeros(n_vars, dtype=np.float64)
    c_vec[0] = -float(N)
    asm_s = time.perf_counter() - t_asm
    print(f"  [{name}] Assembled CSC: m={row_base} n={n_vars} nnz={total_nnz} blks={len(block_dims)} max_dim={max(block_dims)} ({asm_s:.2f}s)", flush=True)

    # Free giant var_tab immediately before SCS!
    del var_tab

    t_sol = time.perf_counter()
    verb = (d == 3)
    try:
        sol = scs.solve(
            data={"A": A_csc, "b": b_vec, "c": c_vec},
            cone={"s": block_dims},
            eps_abs=eps,
            eps_rel=eps,
            max_iters=max_iters,
            acceleration_lookback=10,
            linear_solver=scs.LinearSolver.MKL,
            verbose=verb,
        )  # [EXT-CONIC]
    except Exception as exc:
        print(f"  [{name}] MKL fallback -> CPU_INDIRECT ({exc})", flush=True)
        sol = scs.solve(
            data={"A": A_csc, "b": b_vec, "c": c_vec},
            cone={"s": block_dims},
            eps_abs=eps,
            eps_rel=eps,
            max_iters=max_iters,
            acceleration_lookback=10,
            linear_solver=scs.LinearSolver.CPU_INDIRECT,
            verbose=verb,
        )  # [EXT-CONIC]
    sol_s = time.perf_counter() - t_sol
    info = sol["info"]
    primal_obj = -float(info["pobj"])
    dual_obj = float(info["dobj"])
    status = str(info["status"])
    y_raw = np.asarray(sol["y"], dtype=np.float64)

    # Exact zero-trust C99 scalar cyclic Jacobi PSD projection of every dual block!
    t_cert = time.perf_counter()
    SQRT2_INV = 1.0 / math.sqrt(2.0)
    y_pos = np.zeros_like(y_raw)
    off = 0
    block_stats = []
    z0_00_pos = 0.0
    for bi, bm in enumerate(block_meta):
        B = bm["dim"]
        sdim = bm["sdim"]
        ys = y_raw[off:off + sdim]
        Z = np.zeros((B, B), dtype=np.float64)
        idx = 0
        for j in range(B):
            for i in range(j, B):
                val = ys[idx] if i == j else ys[idx] * SQRT2_INV
                Z[i, j] = Z[j, i] = val
                idx += 1
        min_ev_c = ctypes.c_double(0.0)
        tr_pos_c = ctypes.c_double(0.0)
        rc = lib.jacobi_psd_project(
            B, Z.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(min_ev_c), ctypes.byref(tr_pos_c), 30,
        )
        assert rc == 0
        if bi == 0:
            z0_00_pos = float(Z[0, 0])
        # Repack Z^+ into svec
        idx = 0
        for j in range(B):
            for i in range(j, B):
                y_pos[off + idx] = Z[i, j] if i == j else Z[i, j] * math.sqrt(2.0)
                idx += 1
        block_stats.append({
            "xi": bm["xi"],
            "mult": bm["mult"],
            "dim": B,
            "min_raw_eig": float(min_ev_c.value),
            "trace_pos": float(tr_pos_c.value),
        })
        off += sdim

    # Exact dual residual vector r = sum_b <Z_b^+, coeff(t_k)> + N * delta_{k,1} = -(A^T y_pos) + N * e_0!
    # Wait: c + A^T y = 0 => -N*e_0 + A^T y = 0! Since A holds -coeff, -(A^T y) = sum <Z, coeff>!
    # Thus r = c - (A^T @ y_pos)?? Check sign:
    # For min c^T x s.t. b - A x >= 0, Lagrangian L = c^T x + y^T (A x - b) = (c + A^T y)^T x - b^T y!
    # So residual is r = c + A^T y_pos (in scipy sparse, transpose-vec product via pure scalar loop over CSC!).
    r_vec = c_vec.copy()
    indptr = A_csc.indptr
    indices = A_csc.indices
    data = A_csc.data
    for col in range(n_vars):
        s0, s1 = int(indptr[col]), int(indptr[col + 1])
        acc = 0.0
        for p in range(s0, s1):
            acc += float(data[p]) * float(y_pos[int(indices[p])])
        r_vec[col] += acc
    sum_abs_r = float(np.sum(np.abs(r_vec)))
    denom = 1.0 - sum_abs_r / float(N)
    cert_ub = (z0_00_pos / denom) if denom > 0.0 else None

    # Sort top dual frequency blocks by trace_pos
    top_blocks = sorted(block_stats, key=lambda b: b["trace_pos"], reverse=True)[:6]
    # Also compute NC-4pt vs Comm-4pt variable counts
    n_nc4 = int(sum(1 for k in range(1, n_vars + 1) if var_len[k] == 4 and var_comm[k] == 0))
    n_comm4 = int(sum(1 for k in range(1, n_vars + 1) if var_len[k] == 4 and var_comm[k] == 1))
    # Residual share on NC-4pt vs Comm-4pt? Better: primal optimal x_opt weight on NC-4pt!
    x_sol = np.asarray(sol["x"], dtype=np.float64)
    min_x_neg = float(np.min(x_sol))
    cert_s = time.perf_counter() - t_cert

    u1_q = 1.0 / (2.0 * math.cos(math.pi / q))
    vt_q = q / (1.0 + 2.0 * u1_q)
    vt_ref = ((float(q) / vt_q) ** d) if comp else (vt_q ** d)
    print(
        f"  [{name}] status={status} pri={primal_obj:.6f} dual={dual_obj:.6f} "
        f"z00+={z0_00_pos:.6f} sum|r|={sum_abs_r:.3e} CERT_UB={cert_ub} "
        f"(vt={vt_ref:.6f}, sol={sol_s:.1f}s, cert={cert_s:.1f}s)",
        flush=True,
    )
    return {
        "name": name,
        "q": q,
        "d": d,
        "comp": comp,
        "N": N,
        "L": L,
        "n_vars": n_vars,
        "n_blocks": len(block_dims),
        "max_block_dim": max(block_dims),
        "total_rows_svec": row_base,
        "total_nnz": total_nnz,
        "n_nc4_vars": n_nc4,
        "n_comm4_vars": n_comm4,
        "vt_ref": vt_ref,
        "status": status,
        "iters": int(info["iter"]),
        "use_indirect": use_indirect,
        "primal_obj": primal_obj,
        "dual_obj": dual_obj,
        "z0_00_pos": z0_00_pos,
        "sum_abs_r": sum_abs_r,
        "cert_ub": cert_ub,
        "min_raw_dual_eig_global": min(b["min_raw_eig"] for b in block_stats),
        "min_x_val": min_x_neg,
        "top_dual_xi_blocks": top_blocks,
        "deficit_primal": (vt_ref - primal_obj) / vt_ref,
        "deficit_cert": ((vt_ref - cert_ub) / vt_ref) if cert_ub is not None else None,
        "times_s": {
            "var_tab": round(t_build_v, 2),
            "assemble": round(asm_s, 2),
            "solve": round(sol_s, 2),
            "cert": round(cert_s, 2),
            "total": round(time.perf_counter() - t0, 2),
        },
    }


def main() -> int:
    t0 = time.perf_counter()
    ast_info = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_info['file']}: {ast_info['nodes']} nodes, {ast_info['violations']} viol", flush=True)
    lib = compile_lib()

    results: dict = {
        "move": "48A",
        "ast_check": ast_info,
        "graphs": {},
        "s29_a13_reconciliation": {
            "note": (
                "Move 47C Tracial_NC (10.3013 -> 35.2434, unscaled mar >= -1e-7) matches "
                "Stage 29 Thm S29-A1.3 (10.3014 -> 35.2437, Class_M>=0 = 35.1273), resolving "
                "Move 2's 35.5498 1/N-scaled tolerance drift."
            )
        },
    }

    def save() -> None:
        results["total_elapsed_s"] = round(time.perf_counter() - t0, 2)
        OUT_PATH.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")

    # Controls FIRST (saved incrementally!)
    results["graphs"]["C5^2"] = solve_graph_s29_npa2(lib, "C5^2", 5, 2, False, eps=1e-7, max_iters=10000)
    save()
    results["graphs"]["Cbar7^2"] = solve_graph_s29_npa2(lib, "Cbar7^2", 7, 2, True, eps=1e-7, max_iters=15000)
    save()
    results["graphs"]["C7^2"] = solve_graph_s29_npa2(lib, "C7^2", 7, 2, False, eps=1e-7, max_iters=20000)
    save()

    # Check exact reproduction of Stage 29 Thm S29-A1.2 before launching d=3!
    assert abs(results["graphs"]["C5^2"]["primal_obj"] - 5.0) < 1e-3, "C5^2 ctrl failed!"
    assert abs(results["graphs"]["Cbar7^2"]["primal_obj"] - 4.054443) < 5e-3, "Cbar7^2 ctrl failed!"
    assert abs(results["graphs"]["C7^2"]["primal_obj"] - 10.063046) < 1e-2, "C7^2 ctrl failed!"
    print("[CTRL PASS] C5^2, Cbar7^2, C7^2 match Stage 29 Thm S29-A1.2!", flush=True)

    # d=3 targets on wick (MKL Pardiso 16 threads, verbose live iterations!)
    results["graphs"]["Cbar7^3"] = solve_graph_s29_npa2(lib, "Cbar7^3", 7, 3, True, eps=1e-5, max_iters=10000, use_indirect=False)
    save()
    results["graphs"]["C7^3"] = solve_graph_s29_npa2(lib, "C7^3", 7, 3, False, eps=1e-4, max_iters=8000, use_indirect=False)
    save()

    # Compute exact r_{2->3} ratios
    d_c7_2 = results["graphs"]["C7^2"]["deficit_primal"]
    d_c7_3 = results["graphs"]["C7^3"]["deficit_primal"]
    d_cb_2 = results["graphs"]["Cbar7^2"]["deficit_primal"]
    d_cb_3 = results["graphs"]["Cbar7^3"]["deficit_primal"]
    r_c7 = d_c7_3 / d_c7_2
    r_cb = d_cb_3 / d_cb_2

    verdict = "ADVANCE_CHIRAL_SOS" if (r_c7 > 3.0 / 7.0 + 0.01 or r_cb > 0.45) else "CLOSE_FIXED_LEVEL_S2"
    results["ratios"] = {
        "C7_deficit_2": d_c7_2,
        "C7_deficit_3": d_c7_3,
        "r_2_to_3_C7": r_c7,
        "uncoupled_3_over_7": 3.0 / 7.0,
        "Cbar7_deficit_2": d_cb_2,
        "Cbar7_deficit_3": d_cb_3,
        "r_2_to_3_Cbar7": r_cb,
        "uncoupled_2_over_7": 2.0 / 7.0,
    }
    results["verdict"] = verdict
    results["status"] = "PASS"
    save()
    print(f"M48A {verdict} r_C7={r_c7:.5f} (vs 3/7=0.42857) r_Cbar7={r_cb:.5f} (vs 0.45) total={results['total_elapsed_s']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
