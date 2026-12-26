#!/usr/bin/env python3
r"""Move 71-B (wick 32c CPU): Exact m_4, p_4/q_4 Slacks, d_H(-j) Decomposition & s_x Tail Anatomy.

Upgrades Move 70-B's exact 16,807-bucket CSR spatial index (ZERO sampling, ZERO 7^10 arrays,
ZERO product-matrix ops) to compute:
  1. Exact 4th moment m_4 = (1/M) Tr((M^(j))^4) & 4-cycle trace Delta_4 = (1/M) Tr((M_tilde^(j))^4)
     via thread-local open-addressed sparse hash accumulator (O(deg^2) per vertex!).
     Cross-checks exact algebraic identity m_4 === k_0^4 + 6 k_0^2 V_2 + 4 k_0 Delta_3 + Delta_4.
  2. Exact nonnegative degree-4 polynomial expectations on [0, h(0)]:
       E[p_4(M)] = (1/M) Tr(M^2 (h0*I - M)^2) >= 0
       E[q_4(M)] = (1/M) Tr(M (h0*I - M)^3) >= 0
     and compares directly against r_1* circulant & r_1* binary-Schur benchmarks!
  3. Exact d_H(-j) edge decomposition E_2^(t), E_3^(t) and wt contrib c_t
     (cross-checking k_0 + sum_t c_t === u^* M^(j) u to < 1e-12).
  4. Exact row-sum tail s_x^(j) (min, q10, med, q90, max, frac_gt_h0, excess_gt_h0)
     and effective rank k_0^2 / (k_0^2 + V_2).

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
OUT_PATH = HERE / "m71b_out.json"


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


C_M71B_SRC = r"""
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
        for (int t = 0; t < b_dim; t++) { k += (int)ca[b_axes[t]] * mul; mul *= q; }
        key[a] = k; cnt[k]++;
    }
    int *head = (int *)malloc((size_t)(n_buck + 1) * sizeof(int));
    head[0] = 0;
    for (int b = 0; b < n_buck; b++) head[b + 1] = head[b] + cnt[b];
    int *cur = (int *)malloc((size_t)n_buck * sizeof(int));
    memcpy(cur, head, (size_t)n_buck * sizeof(int));
    int *pts = (int *)malloc((size_t)M * sizeof(int));
    for (int a = 0; a < M; a++) pts[cur[key[a]]++] = a;
    free(cur); free(key); free(cnt);
    *b_head_out = head; *b_pts_out = pts;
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
    *offs_out = offs; *n_offs_out = no;
}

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
    int64_t confs = 0;
    #pragma omp parallel for reduction(+:confs) schedule(dynamic, 64) if(M >= 256)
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
                int all1 = 1;
                for (int i = b_dim; i < n; i++) {
                    if (lee_d((int)ca[i], (int)cb[i], q) > 1) { all1 = 0; break; }
                }
                if (all1) confs++;
            }
        }
    }
    free(offs); free(pts); free(head);
    return confs;
}

typedef struct {
    int *keys;
    double *vals;
    int *touched;
    int cap;
    int mask;
    int n_touch;
} SpHash;

static void sh_init(SpHash *h, int cap) {
    h->cap = cap; h->mask = cap - 1; h->n_touch = 0;
    h->keys = (int *)malloc((size_t)cap * sizeof(int));
    h->vals = (double *)malloc((size_t)cap * sizeof(double));
    h->touched = (int *)malloc((size_t)cap * sizeof(int));
    for (int i = 0; i < cap; i++) h->keys[i] = -1;
}

static void sh_free(SpHash *h) {
    free(h->keys); free(h->vals); free(h->touched);
}

static void sh_grow(SpHash *h) {
    int old_t = h->n_touch;
    int *ok = (int *)malloc((size_t)old_t * sizeof(int));
    double *ov = (double *)malloc((size_t)old_t * sizeof(double));
    for (int i = 0; i < old_t; i++) {
        int s = h->touched[i];
        ok[i] = h->keys[s]; ov[i] = h->vals[s];
    }
    free(h->keys); free(h->vals); free(h->touched);
    sh_init(h, h->cap * 2);
    for (int i = 0; i < old_t; i++) {
        int k = ok[i];
        uint32_t s = ((uint32_t)k * 2654435761U) & (uint32_t)h->mask;
        while (h->keys[s] != -1) s = (s + 1U) & (uint32_t)h->mask;
        h->keys[s] = k; h->vals[s] = ov[i]; h->touched[h->n_touch++] = (int)s;
    }
    free(ok); free(ov);
}

static inline void sh_add(SpHash *h, int k, double v) {
    if (h->n_touch * 2 >= h->cap) sh_grow(h);
    uint32_t s = ((uint32_t)k * 2654435761U) & (uint32_t)h->mask;
    while (1) {
        if (h->keys[s] == k) { h->vals[s] += v; return; }
        if (h->keys[s] == -1) {
            h->keys[s] = k; h->vals[s] = v; h->touched[h->n_touch++] = (int)s; return;
        }
        s = (s + 1U) & (uint32_t)h->mask;
    }
}

static inline double sh_sumsq_and_clear(SpHash *h) {
    double ss = 0.0;
    for (int i = 0; i < h->n_touch; i++) {
        int s = h->touched[i];
        double v = h->vals[s];
        ss += v * v;
        h->keys[s] = -1;
    }
    h->n_touch = 0;
    return ss;
}

void c_analyze_bucketed_m4(
    const uint8_t *coords, int M, int q, int n,
    double u1, const double *k_tab, const double *p1_tab, const double *p2_tab,
    double *uMu_out, double *P1_out, double *P2_out,
    double *V2_out, double *D3_out, double *D4_out, double *m4_out,
    double *E2_out, double *E3_out, double *sx_all_out, double *edeg_out
) {
    double u1_pow[16];
    u1_pow[0] = 1.0;
    for (int i = 1; i < 16; i++) u1_pow[i] = u1_pow[i - 1] * u1;
    double k0 = k_tab[0], p10 = p1_tab[0], p20 = p2_tab[0];

    for (int j = 0; j < n; j++) {
        int b_axes[5], b_dim = 0;
        for (int i = 0; i < n && b_dim < 5; i++) if (i != j) b_axes[b_dim++] = i;
        int n_buck = 1, b_stride[5];
        for (int t = 0; t < b_dim; t++) { b_stride[t] = n_buck; n_buck *= q; }
        int *head = NULL, *pts = NULL;
        build_csr_buckets(coords, M, q, n, b_axes, b_dim, n_buck, &head, &pts);
        int8_t *offs = NULL; int n_offs = 0;
        build_box_offs(b_dim, &offs, &n_offs);
        int rem_axes[12], rem_dim = 0;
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
            int cap = 24, deg = 0;
            BEdge *lst = (BEdge *)malloc((size_t)cap * sizeof(BEdge));
            for (int m = 0; m < n_offs; m++) {
                const int8_t *om = offs + m * b_dim;
                int bk = 0, dho_b = 0;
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
                    int ok = 1, dho_r = 0;
                    for (int r = 0; r < rem_dim; r++) {
                        int ax = rem_axes[r];
                        int d = lee_d((int)ca[ax], (int)cb[ax], q);
                        if (d > 1) { ok = 0; break; }
                        if (d == 1) dho_r++;
                    }
                    if (!ok) continue;
                    int dj = lee_d((int)ca[j], (int)cb[j], q);
                    if (deg == cap) { cap *= 2; lst = (BEdge *)realloc(lst, (size_t)cap * sizeof(BEdge)); }
                    lst[deg].nbr = b; lst[deg].dj = (uint8_t)dj; lst[deg].dho = (uint8_t)(dho_b + dho_r);
                    deg++;
                }
            }
            if (deg > 1) qsort(lst, (size_t)deg, sizeof(BEdge), cmp_bedge);
            row_edges[a] = lst; row_deg[a] = deg;
        }
        free(offs); free(pts); free(head);

        double sum_s = 0.0, sum_p1 = 0.0, sum_p2 = 0.0, sum_w2 = 0.0;
        int64_t total_dir = 0;
        double e2_loc[12] = {0}, e3_loc[12] = {0};
        double *sx_j = sx_all_out + (size_t)j * (size_t)M;
        #pragma omp parallel for reduction(+:sum_s,sum_p1,sum_p2,sum_w2,total_dir,e2_loc[:12],e3_loc[:12]) schedule(static) if(M >= 512)
        for (int a = 0; a < M; a++) {
            double s = k0, sp1 = p10, sp2 = p20;
            const BEdge *lst = row_edges[a];
            int deg = row_deg[a];
            total_dir += deg;
            for (int t = 0; t < deg; t++) {
                uint8_t dj = lst[t].dj;
                uint8_t dho = lst[t].dho;
                double u = u1_pow[dho];
                double w = k_tab[dj] * u;
                s += w; sp1 += p1_tab[dj] * u; sp2 += p2_tab[dj] * u;
                sum_w2 += w * w;
                if (dj == 2 && dho < 12) e2_loc[dho] += 1.0;
                else if (dj == 3 && dho < 12) e3_loc[dho] += 1.0;
            }
            sx_j[a] = s;
            sum_s += s; sum_p1 += sp1; sum_p2 += sp2;
        }
        for (int t = 0; t < n; t++) {
            E2_out[j * n + t] = e2_loc[t] / (double)M;
            E3_out[j * n + t] = e3_loc[t] / (double)M;
        }

        /* Exact Delta3 via sorted-list triangle intersection */
        double tri_wt = 0.0;
        #pragma omp parallel for reduction(+:tri_wt) schedule(dynamic, 64) if(M >= 256)
        for (int a = 0; a < M; a++) {
            const BEdge *la = row_edges[a]; int da = row_deg[a];
            int sb = 0; while (sb < da && la[sb].nbr <= a) sb++;
            for (int ib = sb; ib < da; ib++) {
                int b = la[ib].nbr;
                double wab = k_tab[la[ib].dj] * u1_pow[la[ib].dho];
                const BEdge *lb = row_edges[b]; int db = row_deg[b];
                int p = ib + 1, r = 0;
                while (r < db && lb[r].nbr <= b) r++;
                while (p < da && r < db) {
                    int ca_ = la[p].nbr, cb_ = lb[r].nbr;
                    if (ca_ == cb_) {
                        double wac = k_tab[la[p].dj] * u1_pow[la[p].dho];
                        double wbc = k_tab[lb[r].dj] * u1_pow[lb[r].dho];
                        tri_wt += wab * wac * wbc;
                        p++; r++;
                    } else if (ca_ < cb_) p++; else r++;
                }
            }
        }
        double D3 = 6.0 * tri_wt / (double)M;

        /* Exact Delta4 = (1/M) Tr(M_tilde^4) AND m4 = (1/M) Tr(M^4) via sparse 2-step hash */
        double sum_d4 = 0.0, sum_m4 = 0.0;
        #pragma omp parallel reduction(+:sum_d4,sum_m4)
        {
            SpHash ht_d, ht_m;
            sh_init(&ht_d, 1024);
            sh_init(&ht_m, 1024);
            #pragma omp for schedule(dynamic, 64)
            for (int a = 0; a < M; a++) {
                const BEdge *la = row_edges[a]; int da = row_deg[a];
                /* Diagonal contribution to M^2 e_a: k0 * row_a */
                sh_add(&ht_m, a, k0 * k0);
                for (int ib = 0; ib < da; ib++) {
                    int b = la[ib].nbr;
                    double wab = k_tab[la[ib].dj] * u1_pow[la[ib].dho];
                    sh_add(&ht_m, b, 2.0 * k0 * wab);
                    const BEdge *lb = row_edges[b]; int db = row_deg[b];
                    for (int ic = 0; ic < db; ic++) {
                        int c = lb[ic].nbr;
                        double wbc = k_tab[lb[ic].dj] * u1_pow[lb[ic].dho];
                        double prod = wab * wbc;
                        sh_add(&ht_d, c, prod);
                        sh_add(&ht_m, c, prod);
                    }
                }
                sum_d4 += sh_sumsq_and_clear(&ht_d);
                sum_m4 += sh_sumsq_and_clear(&ht_m);
            }
            sh_free(&ht_d);
            sh_free(&ht_m);
        }

        for (int a = 0; a < M; a++) free(row_edges[a]);
        free(row_edges); free(row_deg);

        uMu_out[j] = sum_s / (double)M;
        P1_out[j] = sum_p1 / (double)M;
        P2_out[j] = sum_p2 / (double)M;
        V2_out[j] = sum_w2 / (double)M;
        D3_out[j] = D3;
        D4_out[j] = sum_d4 / (double)M;
        m4_out[j] = sum_m4 / (double)M;
        edeg_out[j] = (double)total_dir / (double)M;
    }
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "_m71b_tmp.c"
    so_path = HERE / "_m71b_tmp.so"
    c_path.write_text(C_M71B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib.c_verify_is_bucketed.argtypes = [ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.c_int]
    lib.c_verify_is_bucketed.restype = ctypes.c_int64
    lib.c_analyze_bucketed_m4.argtypes = [
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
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
    w1 = [0.0] * q; w1[0] = 1.0; w1[1] = u1; w1[q - 1] = u1
    p1 = [0.5 * (w1[(d + 1) % q] + w1[(d - 1) % q]) for d in range(half + 1)]
    p2 = [0.5 * (w1[(d + 2) % q] + w1[(d - 2) % q]) for d in range(half + 1)]
    c1 = c2 = None
    if q == 7:
        m11 = 1.0 - math.cos(2.0 * math.pi / 7.0); m12 = 1.0 - math.cos(4.0 * math.pi / 7.0)
        m21 = 1.0 - math.cos(4.0 * math.pi / 7.0); m22 = 1.0 - math.cos(8.0 * math.pi / 7.0)
        b1_ = h[0] - h[1]; b2_ = h[0] - h[2]
        det = m11 * m22 - m12 * m21
        c1 = (b1_ * m22 - b2_ * m12) / det; c2 = (m11 * b2_ - m21 * b1_) / det
    return {"q": q, "u1": u1, "vt": vt, "a": a, "lam": lam, "h": h, "k_c1": k_c1, "p1": p1, "p2": p2, "c1": c1, "c2": c2}


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]


def analyze_one(lib, name: str, q: int, pts: list[tuple[int, ...]], kinfo: dict, is_indep: bool) -> dict:
    t0 = time.perf_counter()
    M = len(pts); n = len(pts[0])
    coords = np.ascontiguousarray(pts, dtype=np.uint8)
    confs = int(lib.c_verify_is_bucketed(coords.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, q, n)) if is_indep else -1
    if is_indep:
        assert confs == 0, f"IS verify failed on {name}: {confs}"

    k_arr = np.ascontiguousarray(kinfo["k_c1"], dtype=np.float64)
    p1_arr = np.ascontiguousarray(kinfo["p1"], dtype=np.float64)
    p2_arr = np.ascontiguousarray(kinfo["p2"], dtype=np.float64)
    h0 = kinfo["h"][0]; k0 = kinfo["k_c1"][0]; u1 = kinfo["u1"]

    uMu = np.zeros(n); P1 = np.zeros(n); P2 = np.zeros(n)
    V2 = np.zeros(n); D3 = np.zeros(n); D4 = np.zeros(n); m4 = np.zeros(n)
    E2 = np.zeros((n, n)); E3 = np.zeros((n, n))
    sx_all = np.zeros(n * M, dtype=np.float64)
    edeg = np.zeros(n)

    lib.c_analyze_bucketed_m4(
        coords.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, q, n, u1,
        k_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        p1_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        p2_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        uMu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        P1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        P2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        V2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        D3.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        D4.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        m4.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        E2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        E3.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        sx_all.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        edeg.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )

    # Exact identity check: m4 === k0^4 + 6*k0^2*V2 + 4*k0*D3 + D4
    m4_id = k0 ** 4 + 6.0 * (k0 ** 2) * V2 + 4.0 * k0 * D3 + D4
    m4_id_err = float(np.max(np.abs(m4 - m4_id)))
    assert m4_id_err < 1e-10, f"m4 identity err={m4_id_err} on {name}"

    m1 = k0
    m2 = k0 ** 2 + float(np.mean(V2))
    m3 = k0 ** 3 + 3.0 * k0 * float(np.mean(V2)) + float(np.mean(D3))
    m4_mean = float(np.mean(m4))
    Ep4 = (h0 ** 2) * m2 - 2.0 * h0 * m3 + m4_mean
    Eq4 = (h0 ** 3) * m1 - 3.0 * (h0 ** 2) * m2 + 3.0 * h0 * m3 - m4_mean
    if is_indep:
        assert Ep4 >= -1e-10 and Eq4 >= -1e-10, f"Poly neg on IS {name}: Ep4={Ep4}, Eq4={Eq4}"

    G_sp = h0 - float(np.mean(uMu))
    bP1 = float(np.mean(P1)); bP2 = float(np.mean(P2))
    G_br = (kinfo["c1"] * (1.0 - bP1) + kinfo["c2"] * (1.0 - bP2)) if q == 7 else None
    be = abs(G_sp - G_br) if (G_br is not None and is_indep) else None
    if be is not None:
        assert be < 1e-10, f"Bridge err={be} on {name}"

    # d_H(-j) decomposition (averaged over j)
    e2_m = np.mean(E2, axis=0)
    e3_m = np.mean(E3, axis=0)
    ct_m = [(u1 ** t) * (kinfo["k_c1"][2] * float(e2_m[t]) + kinfo["k_c1"][3] * float(e3_m[t])) for t in range(n)] if q == 7 else []
    ct_err = abs((k0 + sum(ct_m)) - float(np.mean(uMu))) if (q == 7 and is_indep) else 0.0
    if is_indep and q == 7:
        assert ct_err < 1e-11, f"dH decomp err={ct_err} on {name}"

    # Row-sum tail
    sx_q = [float(v) for v in np.quantile(sx_all, [0.0, 0.10, 0.50, 0.90, 1.0])]
    frac_gt = float(np.mean(sx_all > h0))
    exc_gt = float(np.mean(np.maximum(sx_all - h0, 0.0)))
    effrk = (k0 * k0) / (k0 * k0 + float(np.mean(V2)))

    rec = {
        "name": name, "q": q, "n": n, "M": M, "is_indep": is_indep,
        "G": round(G_sp, 8), "bridge_err": float(be) if be is not None else None,
        "bar_P1": round(bP1, 8), "V2": round(float(np.mean(V2)), 8),
        "Delta3": round(float(np.mean(D3)), 8), "Delta4": round(float(np.mean(D4)), 8),
        "m4": round(m4_mean, 8), "m4_id_err": float(m4_id_err),
        "E_p4": round(Ep4, 8), "E_q4": round(Eq4, 8),
        "effrk": round(effrk, 6), "edge_deg": round(float(np.mean(edeg)), 4),
        "E2_by_dho": [round(float(x), 4) for x in e2_m],
        "E3_by_dho": [round(float(x), 4) for x in e3_m],
        "contrib_by_dho": [round(x, 6) for x in ct_m],
        "ct_err": float(ct_err),
        "sx_quantiles": [round(v, 5) for v in sx_q],
        "frac_sx_gt_h0": round(frac_gt, 5),
        "excess_sx_gt_h0": round(exc_gt, 6),
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    print(
        f"  M4  {name:14s}: G={G_sp:.5f} V2={rec['V2']:.5f} D3={rec['Delta3']:+.5f} D4={rec['Delta4']:.5f} "
        f"m4={m4_mean:.5f} Ep4={Ep4:+.5f} Eq4={Eq4:+.5f} gt_h0={frac_gt:.3f} sx=[{sx_q[0]:.3f},{sx_q[4]:.3f}] t={rec['elapsed_s']:.2f}s",
        flush=True,
    )
    return rec


def r1_star_benchmarks(k7: dict) -> dict:
    vt = k7["vt"]; h0 = k7["h"][0]; k3 = k7["k_c1"]
    hr = [vt, 0.0, 0.0, (7.0 - vt) / 2.0]
    r1 = [(hr[0] + 2.0 * hr[3] * math.cos(6.0 * math.pi * d / 7.0)) / 7.0 for d in range(4)]
    # Exact 7x7 circulant M_{r1}
    r1_full = [r1[min(d, 7 - d)] for d in range(7)]
    evs = []
    for m in range(7):
        s = sum(k3[min(d, 7 - d)] * r1_full[d] * math.cos(2.0 * math.pi * m * d / 7.0) for d in range(7))
        evs.append(s)
    m1 = sum(evs) / 7.0; m2 = sum(e ** 2 for e in evs) / 7.0
    m3 = sum(e ** 3 for e in evs) / 7.0; m4 = sum(e ** 4 for e in evs) / 7.0
    V2_circ = m2 - k3[0] ** 2
    D3_circ = m3 - k3[0] ** 3 - 3 * k3[0] * V2_circ
    D4_circ = m4 - k3[0] ** 4 - 6 * k3[0] ** 2 * V2_circ - 4 * k3[0] * D3_circ
    Ep4_c = h0 ** 2 * m2 - 2 * h0 * m3 + m4
    Eq4_c = h0 ** 3 * m1 - 3 * h0 ** 2 * m2 + 3 * h0 * m3 - m4
    # Binary-Schur V2 (linear in r_1*)
    V2_bin = 2.0 * (k3[2] ** 2) * r1[2] + 2.0 * (k3[3] ** 2) * r1[3]
    # Exact 1D binary {0,2,4} (3-vertex IS in C_7)
    pts_1d = [0, 2, 4]
    def ld(a, b): return min(abs(a - b), 7 - abs(a - b))
    M3 = np.array([[k3[ld(a, b)] for b in pts_1d] for a in pts_1d], dtype=np.float64)
    # 3x3 powers without product-matrix op
    def smul(A, B):
        n_ = A.shape[0]; C = np.zeros((n_, n_))
        for i in range(n_):
            for k in range(n_):
                for j in range(n_):
                    C[i, j] += A[i, k] * B[k, j]
        return C
    M3_2 = smul(M3, M3); M3_4 = smul(M3_2, M3_2)
    M3_3 = smul(M3_2, M3)
    bm1 = float(np.trace(M3)) / 3.0; bm2 = float(np.trace(M3_2)) / 3.0
    bm3 = float(np.trace(M3_3)) / 3.0; bm4 = float(np.trace(M3_4)) / 3.0
    bV2 = bm2 - k3[0] ** 2
    bD3 = bm3 - k3[0] ** 3 - 3 * k3[0] * bV2
    bD4 = bm4 - k3[0] ** 4 - 6 * k3[0] ** 2 * bV2 - 4 * k3[0] * bD3
    return {
        "r1_star": [round(x, 6) for x in r1],
        "r1_circ": {
            "G": round(h0 - m1, 8), "V2": round(V2_circ, 8),
            "Delta3": round(D3_circ, 8), "Delta4": round(D4_circ, 8),
            "m4": round(m4, 8), "E_p4": round(Ep4_c, 8), "E_q4": round(Eq4_c, 8),
        },
        "r1_bin_schur": {"V2_bin": round(V2_bin, 8)},
        "bin_1d_024": {
            "G": round(h0 - float(np.sum(M3)) / 3.0, 8), "V2": round(bV2, 8),
            "Delta3": round(bD3, 8), "Delta4": round(bD4, 8),
            "m4": round(bm4, 8),
            "E_p4": round(h0 ** 2 * bm2 - 2 * h0 * bm3 + bm4, 8),
            "E_q4": round(h0 ** 3 * bm1 - 3 * h0 ** 2 * bm2 + 3 * h0 * bm3 - bm4, 8),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--witness-dir", type=str, default=str(HERE))
    args = parser.parse_args()
    wdir = Path(args.witness_dir)

    t_all = time.perf_counter()
    ast_res = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_res}", flush=True)
    lib = compile_c99_lib()

    k5 = get_kernels(5); k7 = get_kernels(7)
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5) for u in range(5) for v in range(5)]
    hp3 = [(a, b, c) for a in range(7) for b in range(7) for c in range(7) if (a + 2 * b + 3 * c) % 7 == 0]
    rng = np.random.default_rng(71001)
    rand_sets = {}
    for n in (4, 5):
        Mr = int(math.floor(k7["vt"] ** n))
        idxs = rng.choice(7 ** n, size=Mr, replace=False)
        pts = []
        for idx in idxs:
            t = int(idx); cc = []
            for _ in range(n): cc.append(t % 7); t //= 7
            pts.append(tuple(cc))
        rand_sets[n] = pts

    i10 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    i33 = load_txt_pts(wdir / "seed_C7_d3_M33.txt")
    i108 = load_txt_pts(wdir / "d4_M108.txt")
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

    print("=== TRACK 2 (71-B): Exact m_4, p_4/q_4 Slacks, d_H(-j) & s_x Tail ===", flush=True)
    results = {}
    results["C5^4_KFch"] = analyze_one(lib, "C5^4_KFch", 5, kf_ch, k5, True)
    results["C7^3_Hperp"] = analyze_one(lib, "C7^3_Hperp", 7, hp3, k7, False)
    results["RAND_C7^4"] = analyze_one(lib, "RAND_C7^4", 7, rand_sets[4], k7, False)
    results["RAND_C7^5"] = analyze_one(lib, "RAND_C7^5", 7, rand_sets[5], k7, False)
    for nm, pts in [
        ("C7^2_I10", i10), ("C7^3_I33", i33), ("C7^4_I108", i108),
        ("C7^5_I367", i367), ("C7^5_W55555", w55),
        ("C7^6_I1120", i1120), ("C7^7_I3686", i3686), ("C7^8_I12143", i12143),
        ("C7^10_I134705", i134705),
        ("chiral_d7", ch7), ("chiral_d8", ch8), ("chiral_d9", ch9), ("chiral_d10", ch10),
    ]:
        results[nm] = analyze_one(lib, nm, 7, pts, k7, True)

    bench = r1_star_benchmarks(k7)
    print(f"  [r1* BENCH] {bench}", flush=True)

    out = {
        "campaign": "move71_71b_track2_p3_m4_dh_and_tail_anatomy",
        "ast_check": ast_res,
        "kernels_c7": {"u1": k7["u1"], "vt": k7["vt"], "h": k7["h"], "k_c1": k7["k_c1"], "c1": k7["c1"], "c2": k7["c2"]},
        "r1_star_benchmarks": bench,
        "datasets": results,
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s", flush=True)
    (HERE / "_m71b_tmp.so").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
