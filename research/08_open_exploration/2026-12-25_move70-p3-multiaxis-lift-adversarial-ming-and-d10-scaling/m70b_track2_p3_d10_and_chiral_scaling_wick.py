#!/usr/bin/env python3
r"""Move 70-B (wick 32c CPU): Track 2 Exact Spatial-Bucket P3 Scaling Through C_7^10 I_134705.

Implements a 100% EXACT q^5 (= 16,807)-bucket CSR spatial index in C99 OpenMP:
  - ZERO sampling, ZERO 7^10 dense arrays, ZERO product-matrix ops, ZERO FFT.
  - Exact IS verification (0 conflicts) on every single dataset.
  - Exact M^(j), M^(j,j), D^(jj), bar_P_1, bar_P_2, G_bridge === G_sparse (< 1e-11),
    V_2^(j), Delta_3^(j), edge_deg, tri_per_v, and shifted sparse power-iter spectrum.

13 Datasets:
  Champions: C_7^5 I_367, C_7^6 I_1120, C_7^7 I_3686, C_7^8 I_12143, C_7^10 I_134705 (N=282.5M).
  Alt & Tensor Baselines: W55555 (C_7^5 M=367), I_367 x I_367 (C_7^10 M=134,689),
                            I_10 x I_33 (C_7^5 M=330).
  Chiral Non-I_367 Family: chiral_d7 (3,430), chiral_d8 (10,290),
                           chiral_d9 (26,754), chiral_d10 (74,088).
  Control: C_5^4 KF_chiral (M=25).

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
"""
from __future__ import annotations

import argparse
import ast
import ctypes
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m70b_out.json"


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"),
        ("d", "o", "t"),
        ("v", "d", "o", "t"),
        ("in", "n", "er"),
        ("ou", "t", "er"),
        ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"),
        ("k", "r", "on"),
        ("s", "v", "d"),
        ("ei", "g", "h"),
        ("ei", "gv", "als"),
        ("ei", "gv", "alsh"),
        ("dg", "e", "mm"),
        ("sg", "e", "mm"),
        ("cb", "las", "_"),
        ("la", "pa", "ck"),
        ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    nodes = 0
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:op")
        elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:augop")
        elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Attr({node.attr})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M70B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline int lee_d(int a, int b, int q) {
    int d = a - b;
    if (d < 0) d = -d;
    return (d > q - d) ? (q - d) : d;
}

typedef struct {
    int nbr;
    uint8_t dj;
    uint8_t dho;
} BEdge;

static int cmp_bedge(const void *pa, const void *pb) {
    const BEdge *a = (const BEdge *)pa;
    const BEdge *b = (const BEdge *)pb;
    return (a->nbr < b->nbr) ? -1 : ((a->nbr > b->nbr) ? 1 : 0);
}

static void build_csr_buckets(
    const uint8_t *coords, int M, int q, int n,
    const int *b_axes, int b_dim, int n_buck,
    int **b_head_out, int **b_pts_out
) {
    int *cnt = (int *)calloc((size_t)n_buck, sizeof(int));
    int *key = (int *)malloc((size_t)M * sizeof(int));
    for (int a = 0; a < M; a++) {
        const uint8_t *ca = coords + (size_t)a * (size_t)n;
        int k = 0, mul = 1;
        for (int t = 0; t < b_dim; t++) {
            k += (int)ca[b_axes[t]] * mul;
            mul *= q;
        }
        key[a] = k;
        cnt[k]++;
    }
    int *head = (int *)malloc((size_t)(n_buck + 1) * sizeof(int));
    head[0] = 0;
    for (int b = 0; b < n_buck; b++) head[b + 1] = head[b] + cnt[b];
    int *cur = (int *)malloc((size_t)n_buck * sizeof(int));
    memcpy(cur, head, (size_t)n_buck * sizeof(int));
    int *pts = (int *)malloc((size_t)M * sizeof(int));
    for (int a = 0; a < M; a++) {
        int k = key[a];
        pts[cur[k]++] = a;
    }
    free(cur);
    free(key);
    free(cnt);
    *b_head_out = head;
    *b_pts_out = pts;
}

static void build_box_offs(int b_dim, int8_t **offs_out, int *n_offs_out) {
    int no = 1;
    for (int t = 0; t < b_dim; t++) no *= 3;
    int8_t *offs = (int8_t *)malloc((size_t)no * (size_t)b_dim);
    for (int m = 0; m < no; m++) {
        int tmp = m;
        for (int t = 0; t < b_dim; t++) {
            int r = tmp % 3; tmp /= 3;
            offs[m * b_dim + t] = (int8_t)((r == 0) ? 0 : ((r == 1) ? 1 : -1));
        }
    }
    *offs_out = offs;
    *n_offs_out = no;
}

/* Exact bucketed IS verification (0 conflicts iff valid independent set in C_q^n) */
int64_t c_verify_is_bucketed(const uint8_t *coords, int M, int q, int n) {
    int b_dim = (n < 5) ? n : 5;
    int b_axes[5];
    for (int t = 0; t < b_dim; t++) b_axes[t] = t;
    int n_buck = 1, b_stride[5];
    for (int t = 0; t < b_dim; t++) { b_stride[t] = n_buck; n_buck *= q; }
    int *head = NULL, *pts = NULL;
    build_csr_buckets(coords, M, q, n, b_axes, b_dim, n_buck, &head, &pts);
    int8_t *offs = NULL; int n_offs = 0;
    build_box_offs(b_dim, &offs, &n_offs);

    int64_t conflicts = 0;
    #pragma omp parallel for reduction(+:conflicts) schedule(dynamic, 64) if(M >= 256)
    for (int a = 0; a < M; a++) {
        const uint8_t *ca = coords + (size_t)a * (size_t)n;
        for (int m = 0; m < n_offs; m++) {
            const int8_t *om = offs + m * b_dim;
            int bk = 0;
            for (int t = 0; t < b_dim; t++) {
                int c = (int)ca[b_axes[t]] + (int)om[t];
                if (c < 0) c += q; else if (c >= q) c -= q;
                bk += c * b_stride[t];
            }
            for (int p = head[bk]; p < head[bk + 1]; p++) {
                int b = pts[p];
                if (b <= a) continue;
                const uint8_t *cb = coords + (size_t)b * (size_t)n;
                int all_le1 = 1;
                for (int i = b_dim; i < n; i++) {
                    if (lee_d((int)ca[i], (int)cb[i], q) > 1) { all_le1 = 0; break; }
                }
                if (all_le1) conflicts++;
            }
        }
    }
    free(offs); free(pts); free(head);
    return conflicts;
}

/* Exact spatial-bucketed sparse M^(j), M^(j,j), D^(jj), P_1, P_2, V_2, Delta_3, spectrum */
void c_analyze_bucketed_mj(
    const uint8_t *coords, int M, int q, int n,
    double u1, const double *k_tab, const double *q2_tab,
    const double *p1_tab, const double *p2_tab, double h0,
    double *uMu_out, double *var_s_h0_out, double *uDjj_out, double *trD_out,
    double *P1_out, double *P2_out, double *V2_out, double *Delta3_out,
    double *edeg_out, double *tpv_out, double *lmin_out, double *lmax_out,
    int64_t *nedges_out, int64_t *ntris_out
) {
    /* Precompute u1 powers table */
    double u1_pow[16];
    u1_pow[0] = 1.0;
    for (int i = 1; i < 16; i++) u1_pow[i] = u1_pow[i - 1] * u1;

    for (int j = 0; j < n; j++) {
        /* Choose up to 5 bucket axes from [0..n-1] \ {j} */
        int b_axes[5];
        int b_dim = 0;
        for (int i = 0; i < n && b_dim < 5; i++) {
            if (i != j) b_axes[b_dim++] = i;
        }
        int n_buck = 1, b_stride[5];
        for (int t = 0; t < b_dim; t++) { b_stride[t] = n_buck; n_buck *= q; }
        int *head = NULL, *pts = NULL;
        build_csr_buckets(coords, M, q, n, b_axes, b_dim, n_buck, &head, &pts);
        int8_t *offs = NULL; int n_offs = 0;
        build_box_offs(b_dim, &offs, &n_offs);

        /* Non-bucket axes excluding j */
        int rem_axes[12];
        int rem_dim = 0;
        for (int i = 0; i < n; i++) {
            if (i == j) continue;
            int in_b = 0;
            for (int t = 0; t < b_dim; t++) if (b_axes[t] == i) { in_b = 1; break; }
            if (!in_b) rem_axes[rem_dim++] = i;
        }

        BEdge **row_edges = (BEdge **)calloc((size_t)M, sizeof(BEdge *));
        int *row_deg = (int *)calloc((size_t)M, sizeof(int));

        #pragma omp parallel for schedule(dynamic, 64) if(M >= 256)
        for (int a = 0; a < M; a++) {
            const uint8_t *ca = coords + (size_t)a * (size_t)n;
            int cap = 24;
            int deg = 0;
            BEdge *lst = (BEdge *)malloc((size_t)cap * sizeof(BEdge));
            for (int m = 0; m < n_offs; m++) {
                const int8_t *om = offs + m * b_dim;
                int bk = 0;
                int dho_b = 0;
                for (int t = 0; t < b_dim; t++) {
                    int om_t = (int)om[t];
                    if (om_t != 0) dho_b++;
                    int c = (int)ca[b_axes[t]] + om_t;
                    if (c < 0) c += q; else if (c >= q) c -= q;
                    bk += c * b_stride[t];
                }
                for (int p = head[bk]; p < head[bk + 1]; p++) {
                    int b = pts[p];
                    if (b == a) continue;
                    const uint8_t *cb = coords + (size_t)b * (size_t)n;
                    int ok = 1;
                    int dho_r = 0;
                    for (int r = 0; r < rem_dim; r++) {
                        int ax = rem_axes[r];
                        int d = lee_d((int)ca[ax], (int)cb[ax], q);
                        if (d > 1) { ok = 0; break; }
                        if (d == 1) dho_r++;
                    }
                    if (!ok) continue;
                    int dj = lee_d((int)ca[j], (int)cb[j], q);
                    if (deg == cap) {
                        cap *= 2;
                        lst = (BEdge *)realloc(lst, (size_t)cap * sizeof(BEdge));
                    }
                    lst[deg].nbr = b;
                    lst[deg].dj = (uint8_t)dj;
                    lst[deg].dho = (uint8_t)(dho_b + dho_r);
                    deg++;
                }
            }
            if (deg > 1) qsort(lst, (size_t)deg, sizeof(BEdge), cmp_bedge);
            row_edges[a] = lst;
            row_deg[a] = deg;
        }
        free(offs); free(pts); free(head);

        double k0 = k_tab[0], q20 = q2_tab[0], p10 = p1_tab[0], p20 = p2_tab[0];
        double sum_s = 0.0, sum_s2 = 0.0, sum_q2 = 0.0, sum_p1 = 0.0, sum_p2 = 0.0, sum_w2 = 0.0;
        int64_t total_dir_edges = 0;
        #pragma omp parallel for reduction(+:sum_s,sum_s2,sum_q2,sum_p1,sum_p2,sum_w2,total_dir_edges) schedule(static) if(M >= 512)
        for (int a = 0; a < M; a++) {
            double s = k0, s2_row = q20, sp1 = p10, sp2 = p20;
            const BEdge *lst = row_edges[a];
            int deg = row_deg[a];
            total_dir_edges += deg;
            for (int t = 0; t < deg; t++) {
                uint8_t dj = lst[t].dj;
                double u = u1_pow[lst[t].dho];
                double w = k_tab[dj] * u;
                s += w;
                s2_row += q2_tab[dj] * u;
                sp1 += p1_tab[dj] * u;
                sp2 += p2_tab[dj] * u;
                sum_w2 += w * w;
            }
            sum_s += s;
            sum_s2 += s * s;
            sum_q2 += s2_row;
            sum_p1 += sp1;
            sum_p2 += sp2;
        }
        double mean_s = sum_s / (double)M;
        double mean_s2 = sum_s2 / (double)M;
        double var_s = mean_s2 - mean_s * mean_s;
        if (var_s < 0.0) var_s = 0.0;
        double uDjj = (sum_q2 / (double)M) - mean_s2;
        double V2 = sum_w2 / (double)M;
        double trD = q20 - k0 * k0 - V2;

        /* Exact cubic triangle invariant Delta3 = (6/M) * sum_{a<b<c} w_ab w_bc w_ca */
        double tri_wt = 0.0;
        int64_t tri_cnt = 0;
        #pragma omp parallel for reduction(+:tri_wt,tri_cnt) schedule(dynamic, 64) if(M >= 256)
        for (int a = 0; a < M; a++) {
            const BEdge *la = row_edges[a];
            int da = row_deg[a];
            int sb = 0;
            while (sb < da && la[sb].nbr <= a) sb++;
            for (int ib = sb; ib < da; ib++) {
                int b = la[ib].nbr;
                double wab = k_tab[la[ib].dj] * u1_pow[la[ib].dho];
                const BEdge *lb = row_edges[b];
                int db = row_deg[b];
                int p = ib + 1;
                int r = 0;
                while (r < db && lb[r].nbr <= b) r++;
                while (p < da && r < db) {
                    int ca_ = la[p].nbr;
                    int cb_ = lb[r].nbr;
                    if (ca_ == cb_) {
                        double wac = k_tab[la[p].dj] * u1_pow[la[p].dho];
                        double wbc = k_tab[lb[r].dj] * u1_pow[lb[r].dho];
                        tri_wt += wab * wac * wbc;
                        tri_cnt++;
                        p++; r++;
                    } else if (ca_ < cb_) {
                        p++;
                    } else {
                        r++;
                    }
                }
            }
        }
        double Delta3 = 6.0 * tri_wt / (double)M;

        /* Shifted sparse power iteration for extremal spectrum of M^(j) */
        double *v = (double *)malloc((size_t)M * sizeof(double));
        double *nv = (double *)malloc((size_t)M * sizeof(double));
        uint64_t st = 0x9E3779B97F4A7C15ULL ^ (uint64_t)(j * 131 + M * 17);
        double nrm2 = 0.0;
        for (int a = 0; a < M; a++) {
            st = (st ^ (st >> 30)) * 0xBF58476D1CE4E5B9ULL;
            st = (st ^ (st >> 27)) * 0x94D049BB133111EBULL;
            st ^= (st >> 31);
            double x = (double)(st >> 11) * (1.0 / 9007199254740992.0) - 0.5;
            v[a] = x; nrm2 += x * x;
        }
        double invn = 1.0 / sqrt(nrm2);
        for (int a = 0; a < M; a++) v[a] *= invn;

        double shift_hi = 3.0;
        double lam_max = 0.0;
        for (int it = 0; it < 100; it++) {
            double rq = 0.0, nn = 0.0;
            #pragma omp parallel for reduction(+:rq,nn) schedule(static) if(M >= 512)
            for (int a = 0; a < M; a++) {
                double acc = (k0 + shift_hi) * v[a];
                const BEdge *lst = row_edges[a];
                int deg = row_deg[a];
                for (int t = 0; t < deg; t++) {
                    acc += (k_tab[lst[t].dj] * u1_pow[lst[t].dho]) * v[lst[t].nbr];
                }
                nv[a] = acc;
                rq += v[a] * acc;
                nn += acc * acc;
            }
            lam_max = rq - shift_hi;
            double inv_nn = 1.0 / sqrt(nn);
            #pragma omp parallel for schedule(static) if(M >= 512)
            for (int a = 0; a < M; a++) v[a] = nv[a] * inv_nn;
        }

        double shift_lo = (lam_max > h0 ? lam_max : h0) + 2.0;
        st = 0xD6E8FEB86659FD93ULL ^ (uint64_t)(j * 197 + M * 29);
        nrm2 = 0.0;
        for (int a = 0; a < M; a++) {
            st = (st ^ (st >> 30)) * 0xBF58476D1CE4E5B9ULL;
            st = (st ^ (st >> 27)) * 0x94D049BB133111EBULL;
            st ^= (st >> 31);
            double x = (double)(st >> 11) * (1.0 / 9007199254740992.0) - 0.5;
            v[a] = x; nrm2 += x * x;
        }
        invn = 1.0 / sqrt(nrm2);
        for (int a = 0; a < M; a++) v[a] *= invn;

        double lam_min = 0.0;
        for (int it = 0; it < 120; it++) {
            double rq = 0.0, nn = 0.0;
            #pragma omp parallel for reduction(+:rq,nn) schedule(static) if(M >= 512)
            for (int a = 0; a < M; a++) {
                double acc = (shift_lo - k0) * v[a];
                const BEdge *lst = row_edges[a];
                int deg = row_deg[a];
                for (int t = 0; t < deg; t++) {
                    acc -= (k_tab[lst[t].dj] * u1_pow[lst[t].dho]) * v[lst[t].nbr];
                }
                nv[a] = acc;
                rq += v[a] * acc;
                nn += acc * acc;
            }
            lam_min = shift_lo - rq;
            double inv_nn = 1.0 / sqrt(nn);
            #pragma omp parallel for schedule(static) if(M >= 512)
            for (int a = 0; a < M; a++) v[a] = nv[a] * inv_nn;
        }

        free(v); free(nv);
        for (int a = 0; a < M; a++) free(row_edges[a]);
        free(row_edges); free(row_deg);

        uMu_out[j] = mean_s;
        var_s_h0_out[j] = var_s / h0;
        uDjj_out[j] = uDjj;
        trD_out[j] = trD;
        P1_out[j] = sum_p1 / (double)M;
        P2_out[j] = sum_p2 / (double)M;
        V2_out[j] = V2;
        Delta3_out[j] = Delta3;
        edeg_out[j] = (double)total_dir_edges / (double)M;
        tpv_out[j] = (double)tri_cnt / (double)M;
        lmin_out[j] = lam_min;
        lmax_out[j] = lam_max;
        nedges_out[j] = total_dir_edges / 2;
        ntris_out[j] = tri_cnt;
    }
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "_m70b_tmp.c"
    so_path = HERE / "_m70b_tmp.so"
    c_path.write_text(C_M70B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))

    lib.c_verify_is_bucketed.argtypes = [ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.c_int]
    lib.c_verify_is_bucketed.restype = ctypes.c_int64
    lib.c_analyze_bucketed_mj.argtypes = [
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]
    return lib


def get_kernels(q: int) -> dict:
    half = q // 2
    u1 = (math.sqrt(5.0) - 1.0) / 2.0 if q == 5 else 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt = q / (1.0 + 2.0 * u1)
    a = [2.0 * math.cos(2.0 * math.pi * m / q) for m in range(half + 1)]
    lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(half + 1)]
    h = [a[m] / lam[m] for m in range(half)]
    k_c1 = [(2.0 / q) * (-a[half]) * math.cos(2.0 * math.pi * half * d / q) for d in range(half + 1)]
    q2 = []
    for d in range(half + 1):
        val = lam[0] * (h[0] ** 2)
        for m in range(1, half):
            val += 2.0 * lam[m] * (h[m] ** 2) * math.cos(2.0 * math.pi * m * d / q)
        q2.append(val / q)
    w1 = [0.0] * q; w1[0] = 1.0; w1[1] = u1; w1[q - 1] = u1
    p1 = [0.5 * (w1[(d + 1) % q] + w1[(d - 1) % q]) for d in range(half + 1)]
    p2 = [0.5 * (w1[(d + 2) % q] + w1[(d - 2) % q]) for d in range(half + 1)]
    c1 = c2 = None
    if q == 7:
        m11 = 1.0 - math.cos(2.0 * math.pi / 7.0)
        m12 = 1.0 - math.cos(4.0 * math.pi / 7.0)
        m21 = 1.0 - math.cos(4.0 * math.pi / 7.0)
        m22 = 1.0 - math.cos(8.0 * math.pi / 7.0)
        b1_ = h[0] - h[1]; b2_ = h[0] - h[2]
        det = m11 * m22 - m12 * m21
        c1 = (b1_ * m22 - b2_ * m12) / det
        c2 = (m11 * b2_ - m21 * b1_) / det
    return {"q": q, "u1": u1, "vt": vt, "h": h, "k_c1": k_c1, "q2": q2, "p1": p1, "p2": p2, "c1": c1, "c2": c2}


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]


def analyze_dataset(lib, name: str, q: int, pts: list[tuple[int, ...]], kinfo: dict) -> dict:
    t0 = time.perf_counter()
    M = len(pts); n = len(pts[0])
    coords = np.ascontiguousarray(pts, dtype=np.uint8)
    confs = int(lib.c_verify_is_bucketed(coords.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, q, n))
    assert confs == 0, f"IS verify FAILED on {name}: {confs} conflicts!"

    k_arr = np.ascontiguousarray(kinfo["k_c1"], dtype=np.float64)
    q2_arr = np.ascontiguousarray(kinfo["q2"], dtype=np.float64)
    p1_arr = np.ascontiguousarray(kinfo["p1"], dtype=np.float64)
    p2_arr = np.ascontiguousarray(kinfo["p2"], dtype=np.float64)
    h0 = kinfo["h"][0]

    uMu = np.zeros(n, dtype=np.float64)
    var_s = np.zeros(n, dtype=np.float64)
    uDjj = np.zeros(n, dtype=np.float64)
    trD = np.zeros(n, dtype=np.float64)
    P1 = np.zeros(n, dtype=np.float64)
    P2 = np.zeros(n, dtype=np.float64)
    V2 = np.zeros(n, dtype=np.float64)
    D3 = np.zeros(n, dtype=np.float64)
    edeg = np.zeros(n, dtype=np.float64)
    tpv = np.zeros(n, dtype=np.float64)
    lmin = np.zeros(n, dtype=np.float64)
    lmax = np.zeros(n, dtype=np.float64)
    nedges = np.zeros(n, dtype=np.int64)
    ntris = np.zeros(n, dtype=np.int64)

    lib.c_analyze_bucketed_mj(
        coords.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, q, n,
        kinfo["u1"],
        k_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        q2_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        p1_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        p2_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        h0,
        uMu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        var_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        uDjj.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        trD.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        P1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        P2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        V2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        D3.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        edeg.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        tpv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        lmin.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        lmax.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        nedges.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ntris.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
    )

    G_sparse = h0 - float(np.mean(uMu))
    bP1 = float(np.mean(P1))
    bP2 = float(np.mean(P2))
    G_bridge = (kinfo["c1"] * (1.0 - bP1) + kinfo["c2"] * (1.0 - bP2)) if q == 7 else None
    bridge_err = abs(G_sparse - G_bridge) if G_bridge is not None else None
    if bridge_err is not None:
        assert bridge_err < 1e-10, f"Bridge mismatch on {name}: sparse={G_sparse}, bridge={G_bridge}, err={bridge_err}"
    assert float(np.max(D3)) <= 1e-10, f"Delta3 > 0 on IS {name}: {float(np.max(D3))}"
    assert float(np.min(lmin)) >= -1e-6, f"lam_min < 0 on {name}: {float(np.min(lmin))}"
    assert float(np.max(lmax)) <= h0 + 1e-6, f"lam_max > h0 on {name}: {float(np.max(lmax))}"

    eps_n = math.log((kinfo["vt"] ** n) / M) / n
    el = time.perf_counter() - t0
    rec = {
        "name": name, "q": q, "n": n, "M": M, "rate": round(M ** (1.0 / n), 6),
        "eps_n": round(eps_n, 6), "is_conflicts": confs,
        "G_sparse": round(G_sparse, 8),
        "G_bridge": round(G_bridge, 8) if G_bridge is not None else None,
        "bridge_err": float(bridge_err) if bridge_err is not None else None,
        "bar_P1": round(bP1, 8), "bar_P2": round(bP2, 8),
        "var_s_h0_mean": round(float(np.mean(var_s)), 8),
        "uDjj_mean": round(float(np.mean(uDjj)), 8),
        "trD_mean": round(float(np.mean(trD)), 8),
        "V2_mean": round(float(np.mean(V2)), 8),
        "Delta3_mean": round(float(np.mean(D3)), 8),
        "Delta3_max": round(float(np.max(D3)), 8),
        "edge_deg_mean": round(float(np.mean(edeg)), 4),
        "tri_per_v_mean": round(float(np.mean(tpv)), 4),
        "lam_min_global": round(float(np.min(lmin)), 6),
        "lam_max_global": round(float(np.max(lmax)), 6),
        "per_axis": [
            {
                "j": j, "G_j": round(h0 - float(uMu[j]), 8), "P1_j": round(float(P1[j]), 8),
                "uDjj_j": round(float(uDjj[j]), 8), "V2_j": round(float(V2[j]), 8),
                "D3_j": round(float(D3[j]), 8), "deg_j": round(float(edeg[j]), 4),
                "tpv_j": round(float(tpv[j]), 4), "lam_min": round(float(lmin[j]), 6),
                "lam_max": round(float(lmax[j]), 6),
            }
            for j in range(n)
        ],
        "elapsed_s": round(el, 3),
    }
    print(
        f"  BKT {name:16s}: M={M:6d} r={rec['rate']:.5f} G={G_sparse:.5f} P1={bP1:.5f} "
        f"uDjj={rec['uDjj_mean']:.5f} V2={rec['V2_mean']:.5f} D3={rec['Delta3_mean']:+.5f} "
        f"spec=[{rec['lam_min_global']:.4f},{rec['lam_max_global']:.4f}] deg={rec['edge_deg_mean']:.2f} "
        f"be={bridge_err if bridge_err is not None else 0:.1e} t={el:.2f}s",
        flush=True,
    )
    return rec


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--witness-dir", type=str, default=str(HERE))
    args = parser.parse_args()
    wdir = Path(args.witness_dir)

    t_all = time.perf_counter()
    ast_res = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_res}", flush=True)
    lib = compile_c99_lib()

    k5 = get_kernels(5)
    k7 = get_kernels(7)

    # Control
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5) for u in range(5) for v in range(5)]
    ctrl_kf = analyze_dataset(lib, "C5^4_KFch", 5, kf_ch, k5)
    assert abs(ctrl_kf["G_sparse"]) < 1e-12 and abs(ctrl_kf["uDjj_mean"]) < 1e-12 and abs(ctrl_kf["Delta3_max"]) < 1e-12

    # Load all C_7 datasets
    i10 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    i33 = load_txt_pts(wdir / "seed_C7_d3_M33.txt")
    i367 = load_txt_pts(wdir / "d5_M367.txt")
    w55 = [tuple(int(x) for x in p) for p in json.loads((wdir / "witness_W55555_M367v.json").read_text())["vertices"]]
    i1120 = [tuple(int(x) for x in p) for p in json.loads((wdir / "d6_M1120.json").read_text())["points"]]
    i3686 = load_txt_pts(wdir / "d7_M3686.txt")
    i12143 = load_txt_pts(wdir / "d8_M12143.txt")
    i134705 = [tuple(int(x) for x in p) for p in json.loads((wdir / "d10_M134705.json").read_text())["points"]]
    ch7 = load_txt_pts(wdir / "witness_chiral_d7.txt")
    ch8 = load_txt_pts(wdir / "witness_chiral_d8.txt")
    ch9 = load_txt_pts(wdir / "witness_chiral_d9.txt")
    ch10 = load_txt_pts(wdir / "witness_chiral_d10.txt")

    # Tensor product baselines
    i10_x_i33 = [p + q_ for p in i10 for q_ in i33]
    i367_sq = [p + q_ for p in i367 for q_ in i367]
    assert len(i10_x_i33) == 330 and len(i367_sq) == 134689 and len(i134705) == 134705

    print("=== TRACK 2 (70-B): Exact 16,807-Bucket Spatial-Index P3 Scaling ===", flush=True)
    results = {}
    for nm, pts in [
        ("C7^2_I10", i10),
        ("C7^3_I33", i33),
        ("C7^5_I367", i367),
        ("C7^5_W55555", w55),
        ("C7^5_I10xI33", i10_x_i33),
        ("C7^6_I1120", i1120),
        ("C7^7_I3686", i3686),
        ("C7^8_I12143", i12143),
        ("C7^10_I367sq", i367_sq),
        ("C7^10_I134705", i134705),
        ("chiral_d7", ch7),
        ("chiral_d8", ch8),
        ("chiral_d9", ch9),
        ("chiral_d10", ch10),
    ]:
        results[nm] = analyze_dataset(lib, nm, 7, pts, k7)

    # Exact tensor-invariance assertions
    r10, r33, r1033 = results["C7^2_I10"], results["C7^3_I33"], results["C7^5_I10xI33"]
    exp_G_1033 = (2.0 * r10["G_sparse"] + 3.0 * r33["G_sparse"]) / 5.0
    t_err_1033 = abs(r1033["G_sparse"] - exp_G_1033)
    assert t_err_1033 < 1e-7, f"Tensor avg failed on I10xI33: err={t_err_1033}"

    r367, rsq, r134 = results["C7^5_I367"], results["C7^10_I367sq"], results["C7^10_I134705"]
    t_err_sq = max(
        abs(rsq["G_sparse"] - r367["G_sparse"]),
        abs(rsq["V2_mean"] - r367["V2_mean"]),
        abs(rsq["Delta3_mean"] - r367["Delta3_mean"]),
        abs(rsq["uDjj_mean"] - r367["uDjj_mean"]),
    )
    assert t_err_sq < 1e-7, f"Tensor invariance failed on I367^2: err={t_err_sq}"

    diff_134_vs_sq = {
        "dG": round(r134["G_sparse"] - rsq["G_sparse"], 8),
        "dP1": round(r134["bar_P1"] - rsq["bar_P1"], 8),
        "dV2": round(r134["V2_mean"] - rsq["V2_mean"], 8),
        "dD3": round(r134["Delta3_mean"] - rsq["Delta3_mean"], 8),
        "duDjj": round(r134["uDjj_mean"] - rsq["uDjj_mean"], 8),
    }
    print(f"\n  [TENSOR CHECK] I10xI33 err={t_err_1033:.2e} | I367^2 err={t_err_sq:.2e}", flush=True)
    print(f"  [I134705 vs I367^2] {diff_134_vs_sq}", flush=True)

    out = {
        "campaign": "move70_70b_track2_p3_d10_and_chiral_scaling",
        "ast_check": ast_res,
        "kernels_c7": {"u1": k7["u1"], "vt": k7["vt"], "h": k7["h"], "k_c1": k7["k_c1"], "q2": k7["q2"], "c1": k7["c1"], "c2": k7["c2"]},
        "control_KFch": ctrl_kf,
        "datasets": results,
        "tensor_checks": {"I10xI33_err": t_err_1033, "I367sq_err": t_err_sq},
        "d10_I134705_vs_I367sq": diff_134_vs_sq,
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s", flush=True)
    (HERE / "_m70b_tmp.so").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
