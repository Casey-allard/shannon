#!/usr/bin/env python3
r"""Move 69-B (wick 32c CPU): Track 1B P2 Self-Energy Schur-Gibbs & Track 1C P3 Sparse M^(j) Scaling.

Part 1 (P2 Kill/Pass Gate): Unconfounded Lemma P2-SCHUR-GIBBS strictly above uniform 7/(1+2s_0):
    C_7^5 I_367  @ 0.580 (3.2578 > 3.2407)
    C_7^6 I_1120 @ 0.590 (3.2230 > 3.2110)
    C_7^7 I_3686 @ 0.585 (3.2321 > 3.2258)
    C_7^8 I_12143@ 0.582 (3.2400 > 3.2347)
  plus C_7^{3,4} @ 0.580 and controls (C_5^2 I_5, C_5^4 KF_chiral, C_5^5 defect, RAND_C7^{3..5}).
  Evaluates BOTH pure Donsker-Varadhan Gibbs tilt p_H^(beta)(y) ~ exp(-beta * d_I(y))
  AND self-energy-coupled hole tilt p_H* = argmin_{p in Delta(V^n \ I)} [p^T W p + 2*lam*bar_d_I(p)]
  via log-sum-exp stabilized entropic mirror descent with Armijo backtracking (zero product-matrix).
  Also runs P2's RAND R_phi crossover check on n = 3, 4, 5, 6 at s_0 = u_1 vs 0.580.

Part 2 (P3 Kill/Pass Gate): Exact sparse coordinate-derivative compression M^(j) = P_I K_{C_1}^(j) P_I,
  exact stencil bridge G(I) = c_1*(1 - bar_P_1) + c_2*(1 - bar_P_2), variance Var(s_x^(j))/h(0),
  V_2^(j), cubic triangle law Delta_3^(j) <= 0, and extremal spectrum via sparse power iteration
  across C_7^{2..8} (I_10..I_12143) plus controls (C_5^2 I_5, KF_chiral, C_5^5 defect, H^perp, RAND).

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP, ZERO Galois closure.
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
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m69b_out.json"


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


C_M69B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static void stencil_axis_1d(
    const double *src, double *dst, int q, int n, int j, double sj,
    int stride_j, int N
) {
    int block = stride_j * q;
    int n_blocks = N / block;
    #pragma omp parallel for schedule(static) if(N >= 16384)
    for (int b = 0; b < n_blocks; b++) {
        int base = b * block;
        for (int c = 0; c < q; c++) {
            int cp = (c + 1 == q) ? 0 : c + 1;
            int cm = (c == 0) ? q - 1 : c - 1;
            int off_c = base + c * stride_j;
            int off_p = base + cp * stride_j;
            int off_m = base + cm * stride_j;
            for (int r = 0; r < stride_j; r++) {
                dst[off_c + r] = src[off_c + r] + sj * (src[off_p + r] + src[off_m + r]);
            }
        }
    }
}

/* dst = W_{s0}^n src */
void c_apply_W_iso(const double *src_in, double *dst_out, int q, int n, int N, double s0) {
    int stride[12];
    stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;
    double *buf0 = (double *)malloc((size_t)N * sizeof(double));
    double *buf1 = (double *)malloc((size_t)N * sizeof(double));
    memcpy(buf0, src_in, (size_t)N * sizeof(double));
    double *a = buf0, *b = buf1;
    for (int j = 0; j < n; j++) {
        stencil_axis_1d(a, b, q, n, j, s0, stride[j], N);
        double *sw = a; a = b; b = sw;
    }
    memcpy(dst_out, a, (size_t)N * sizeof(double));
    free(buf0);
    free(buf1);
}

/* Exact Q and isotropic activity bar_mu(p; s0^n) = (1/n) * s0 * d/ds0 ln Q(p; s0^n) */
void c_eval_dist_iso_mu(
    const double *p, int q, int n, int N, double s0,
    double *Q_out, double *mu_out
) {
    int stride[12];
    stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;

    double **pref = (double **)malloc((size_t)(n + 1) * sizeof(double *));
    for (int j = 0; j <= n; j++) pref[j] = (double *)malloc((size_t)N * sizeof(double));
    memcpy(pref[0], p, (size_t)N * sizeof(double));
    for (int j = 0; j < n; j++) {
        stencil_axis_1d(pref[j], pref[j + 1], q, n, j, s0, stride[j], N);
    }
    double Q = 0.0;
    const double *Wp = pref[n];
    #pragma omp parallel for reduction(+:Q) schedule(static) if(N >= 16384)
    for (int i = 0; i < N; i++) Q += p[i] * Wp[i];

    double *suf = (double *)malloc((size_t)N * sizeof(double));
    double *w_suf = (double *)malloc((size_t)N * sizeof(double));
    memcpy(suf, p, (size_t)N * sizeof(double));
    double act_sum = 0.0;
    for (int j = n - 1; j >= 0; j--) {
        stencil_axis_1d(suf, w_suf, q, n, j, s0, stride[j], N);
        const double *pj = pref[j];
        double sj = 0.0;
        #pragma omp parallel for reduction(+:sj) schedule(static) if(N >= 16384)
        for (int i = 0; i < N; i++) sj += pj[i] * (w_suf[i] - suf[i]);
        act_sum += sj;
        double *sw = suf; suf = w_suf; w_suf = sw;
    }
    free(w_suf); free(suf);
    for (int j = 0; j <= n; j++) free(pref[j]);
    free(pref);
    *Q_out = Q;
    *mu_out = (Q > 0.0) ? (act_sum / ((double)n * Q)) : 0.0;
}

/* Entropic mirror descent (exponentiated gradient) with Armijo backtracking on
   f(p) = p^T W_{s0}^n p + 2 * lam * p^T d_I over Delta(V^n \ I). */
void c_solve_hole_tilt_emd(
    const uint8_t *I_ind, const double *d_I, const double *p_init,
    int q, int n, int N, double s0, double lam, int max_iters,
    double *p_out, double *Q_H_out, double *bar_dI_out, double *obj_init_out,
    double *obj_final_out, int *iters_done_out
) {
    int stride[12];
    stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;

    double *p = (double *)malloc((size_t)N * sizeof(double));
    double *logp = (double *)malloc((size_t)N * sizeof(double));
    double *Wp = (double *)malloc((size_t)N * sizeof(double));
    double *p_try = (double *)malloc((size_t)N * sizeof(double));
    double *Wp_try = (double *)malloc((size_t)N * sizeof(double));
    double *buf0 = (double *)malloc((size_t)N * sizeof(double));
    double *buf1 = (double *)malloc((size_t)N * sizeof(double));

    double psum = 0.0;
    for (int i = 0; i < N; i++) {
        if (!I_ind[i] && p_init[i] > 0.0) { p[i] = p_init[i]; psum += p[i]; }
        else p[i] = 0.0;
    }
    double inv = 1.0 / psum;
    #pragma omp parallel for schedule(static) if(N >= 16384)
    for (int i = 0; i < N; i++) {
        p[i] *= inv;
        logp[i] = (!I_ind[i] && p[i] > 0.0) ? log(p[i]) : -1e300;
    }

    /* Compute initial Wp */
    memcpy(buf0, p, (size_t)N * sizeof(double));
    double *a = buf0, *b = buf1;
    for (int j = 0; j < n; j++) {
        stencil_axis_1d(a, b, q, n, j, s0, stride[j], N);
        double *sw = a; a = b; b = sw;
    }
    memcpy(Wp, a, (size_t)N * sizeof(double));

    double Q = 0.0, bd = 0.0;
    #pragma omp parallel for reduction(+:Q,bd) schedule(static) if(N >= 16384)
    for (int i = 0; i < N; i++) {
        Q += p[i] * Wp[i];
        bd += p[i] * d_I[i];
    }
    double obj = Q + 2.0 * lam * bd;
    *obj_init_out = obj;

    double eta = 2.0;
    int done = 0;
    for (int it = 0; it < max_iters; it++) {
        /* Try multiplicative step with log-sum-exp stabilization + backtracking */
        int accepted = 0;
        double eta_try = eta;
        for (int bt = 0; bt < 20; bt++) {
            double max_z = -1e300;
            #pragma omp parallel for reduction(max:max_z) schedule(static) if(N >= 16384)
            for (int i = 0; i < N; i++) {
                if (!I_ind[i] && p[i] > 0.0) {
                    double g = Wp[i] + lam * d_I[i];
                    double z = logp[i] - eta_try * g;
                    if (z > max_z) max_z = z;
                }
            }
            double Z = 0.0;
            #pragma omp parallel for reduction(+:Z) schedule(static) if(N >= 16384)
            for (int i = 0; i < N; i++) {
                if (!I_ind[i] && p[i] > 0.0) {
                    double g = Wp[i] + lam * d_I[i];
                    double z = logp[i] - eta_try * g - max_z;
                    double ev = (z > -700.0) ? exp(z) : 0.0;
                    p_try[i] = ev;
                    Z += ev;
                } else {
                    p_try[i] = 0.0;
                }
            }
            if (!(Z > 0.0) || !isfinite(Z)) {
                eta_try *= 0.5;
                continue;
            }
            double invZ = 1.0 / Z;
            #pragma omp parallel for schedule(static) if(N >= 16384)
            for (int i = 0; i < N; i++) p_try[i] *= invZ;

            memcpy(buf0, p_try, (size_t)N * sizeof(double));
            a = buf0; b = buf1;
            for (int j = 0; j < n; j++) {
                stencil_axis_1d(a, b, q, n, j, s0, stride[j], N);
                double *sw = a; a = b; b = sw;
            }
            memcpy(Wp_try, a, (size_t)N * sizeof(double));

            double Q_t = 0.0, bd_t = 0.0;
            #pragma omp parallel for reduction(+:Q_t,bd_t) schedule(static) if(N >= 16384)
            for (int i = 0; i < N; i++) {
                Q_t += p_try[i] * Wp_try[i];
                bd_t += p_try[i] * d_I[i];
            }
            double obj_t = Q_t + 2.0 * lam * bd_t;
            if (obj_t < obj - 1e-14 * (fabs(obj) + 1.0)) {
                double rel_impr = (obj - obj_t) / (fabs(obj) + 1e-15);
                memcpy(p, p_try, (size_t)N * sizeof(double));
                memcpy(Wp, Wp_try, (size_t)N * sizeof(double));
                #pragma omp parallel for schedule(static) if(N >= 16384)
                for (int i = 0; i < N; i++) {
                    logp[i] = (!I_ind[i] && p[i] > 0.0) ? log(p[i]) : -1e300;
                }
                Q = Q_t; bd = bd_t; obj = obj_t;
                eta = (bt == 0 && eta_try < 1e4) ? (eta_try * 1.5) : eta_try;
                accepted = 1;
                done++;
                if (rel_impr < 1e-9 && it >= 10) goto finished;
                break;
            } else {
                eta_try *= 0.5;
            }
        }
        if (!accepted) break;
    }

finished:
    memcpy(p_out, p, (size_t)N * sizeof(double));
    *Q_H_out = Q;
    *bar_dI_out = bd;
    *obj_final_out = obj;
    *iters_done_out = done;
    free(buf1); free(buf0); free(Wp_try); free(p_try); free(Wp); free(logp); free(p);
}

/* Exact sparse M^(j) = P_I K_{C_1}^(j) P_I analyzer for BOTH IS and non-IS sets on C_q^n.
   Supports arbitrary q in {5, 7}, n <= 8, M <= 20000.
   Zero product-matrix: purely sparse sorted adjacency lists + triangle intersection + sparse power iter. */
typedef struct {
    int nbr;
    double w;
} Edge;

static int cmp_edge(const void *pa, const void *pb) {
    const Edge *a = (const Edge *)pa;
    const Edge *b = (const Edge *)pb;
    return (a->nbr < b->nbr) ? -1 : ((a->nbr > b->nbr) ? 1 : 0);
}

void c_analyze_sparse_mj(
    const uint8_t *coords, int M, int q, int n,
    double u1, const double *k_tab, double h0,
    double *uMu_out, double *var_s_over_h0_out, double *V2_out,
    double *Delta3_out, double *edge_deg_out, double *tri_per_v_out,
    double *lam_min_out, double *lam_max_out, int64_t *n_edges_out, int64_t *n_tris_out
) {
    /* Pre-check each coordinate j independently */
    for (int j = 0; j < n; j++) {
        /* Build sparse adjacency list for coordinate j using OpenMP per-row collection */
        Edge **row_edges = (Edge **)calloc((size_t)M, sizeof(Edge *));
        int *row_deg = (int *)calloc((size_t)M, sizeof(int));

        #pragma omp parallel for schedule(dynamic, 32) if(M >= 256)
        for (int a = 0; a < M; a++) {
            const uint8_t *ca = coords + (size_t)a * (size_t)n;
            int cap = 32;
            int deg = 0;
            Edge *lst = (Edge *)malloc((size_t)cap * sizeof(Edge));
            for (int b = 0; b < M; b++) {
                if (a == b) continue;
                const uint8_t *cb = coords + (size_t)b * (size_t)n;
                int ok = 1;
                int dh_other = 0;
                int dj = 0;
                for (int i = 0; i < n; i++) {
                    int d = (int)ca[i] - (int)cb[i];
                    if (d < 0) d = -d;
                    if (d > q - d) d = q - d;
                    if (i == j) {
                        dj = d;
                    } else {
                        if (d > 1) { ok = 0; break; }
                        if (d == 1) dh_other++;
                    }
                }
                if (!ok) continue;
                double w = k_tab[dj];
                for (int t = 0; t < dh_other; t++) w *= u1;
                if (deg == cap) {
                    cap *= 2;
                    lst = (Edge *)realloc(lst, (size_t)cap * sizeof(Edge));
                }
                lst[deg].nbr = b;
                lst[deg].w = w;
                deg++;
            }
            /* List is already sorted ascending by b! */
            row_edges[a] = lst;
            row_deg[a] = deg;
        }

        double k0 = k_tab[0];
        double sum_s = 0.0, sum_s2 = 0.0, sum_w2 = 0.0;
        int64_t total_dir_edges = 0;
        for (int a = 0; a < M; a++) {
            double s = k0;
            const Edge *lst = row_edges[a];
            int deg = row_deg[a];
            total_dir_edges += deg;
            for (int t = 0; t < deg; t++) {
                double w = lst[t].w;
                s += w;
                sum_w2 += w * w;
            }
            sum_s += s;
            sum_s2 += s * s;
        }
        double mean_s = sum_s / (double)M;
        double var_s = sum_s2 / (double)M - mean_s * mean_s;
        if (var_s < 0.0) var_s = 0.0;
        double V2 = sum_w2 / (double)M;

        /* Exact cubic triangle invariant Delta3 = (1/M) * Tr((M - k0*I)^3)
           Since off-diagonal of M~ is symmetric, Tr(M~^3) = 6 * sum_{a < b < c} w_ab w_bc w_ca. */
        double tri_wt_sum = 0.0;
        int64_t tri_cnt = 0;
        #pragma omp parallel for reduction(+:tri_wt_sum,tri_cnt) schedule(dynamic, 32) if(M >= 256)
        for (int a = 0; a < M; a++) {
            const Edge *la = row_edges[a];
            int da = row_deg[a];
            /* Find first index with nbr > a */
            int start_b = 0;
            while (start_b < da && la[start_b].nbr <= a) start_b++;
            for (int ib = start_b; ib < da; ib++) {
                int b = la[ib].nbr;
                double wab = la[ib].w;
                const Edge *lb = row_edges[b];
                int db = row_deg[b];
                /* Intersect la[ib+1..da-1] with lb[0..db-1] (both sorted ascending) */
                int p = ib + 1;
                int r = 0;
                while (r < db && lb[r].nbr <= b) r++;
                while (p < da && r < db) {
                    int ca_ = la[p].nbr;
                    int cb_ = lb[r].nbr;
                    if (ca_ == cb_) {
                        tri_wt_sum += wab * la[p].w * lb[r].w;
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
        double Delta3 = 6.0 * tri_wt_sum / (double)M;

        /* Extremal spectrum via shifted sparse power iteration (zero product-matrix, 100% sparse sums) */
        double *v = (double *)malloc((size_t)M * sizeof(double));
        double *nv = (double *)malloc((size_t)M * sizeof(double));
        /* Deterministic pseudo-random init */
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

        /* Power iter for max eigenvalue (with small positive shift so negative spectrum cannot dominate) */
        double shift_hi = 3.0;
        double lam_max = 0.0;
        for (int it = 0; it < 100; it++) {
            double rq = 0.0, nn = 0.0;
            #pragma omp parallel for reduction(+:rq,nn) schedule(static) if(M >= 512)
            for (int a = 0; a < M; a++) {
                double acc = (k0 + shift_hi) * v[a];
                const Edge *lst = row_edges[a];
                int deg = row_deg[a];
                for (int t = 0; t < deg; t++) acc += lst[t].w * v[lst[t].nbr];
                nv[a] = acc;
                rq += v[a] * acc;
                nn += acc * acc;
            }
            lam_max = rq - shift_hi;
            double inv_nn = 1.0 / sqrt(nn);
            #pragma omp parallel for schedule(static) if(M >= 512)
            for (int a = 0; a < M; a++) v[a] = nv[a] * inv_nn;
        }

        /* Power iter on (shift_lo * I - M) for min eigenvalue */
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
                const Edge *lst = row_edges[a];
                int deg = row_deg[a];
                for (int t = 0; t < deg; t++) acc -= lst[t].w * v[lst[t].nbr];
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
        var_s_over_h0_out[j] = var_s / h0;
        V2_out[j] = V2;
        Delta3_out[j] = Delta3;
        edge_deg_out[j] = (double)total_dir_edges / (double)M;
        tri_per_v_out[j] = (double)tri_cnt / (double)M;
        lam_min_out[j] = lam_min;
        lam_max_out[j] = lam_max;
        n_edges_out[j] = total_dir_edges / 2;
        n_tris_out[j] = tri_cnt;
    }
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "_m69b_tmp.c"
    so_path = HERE / "_m69b_tmp.so"
    c_path.write_text(C_M69B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))

    lib.c_apply_W_iso.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
    ]
    lib.c_eval_dist_iso_mu.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.c_solve_hole_tilt_emd.argtypes = [
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
    ]
    lib.c_analyze_sparse_mj.argtypes = [
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.POINTER(ctypes.c_double), ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]
    return lib


def coords_to_idx(c: tuple[int, ...], q: int) -> int:
    idx = 0
    mul = 1
    for v in c:
        idx += int(v) * mul
        mul *= q
    return idx


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    pts = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(tok) for tok in s.split()))
    return pts


def build_i7_2() -> list[tuple[int, ...]]:
    return [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]


def apply_W_iso(lib, x: np.ndarray, q: int, n: int, s0: float) -> np.ndarray:
    N = q ** n
    src = np.ascontiguousarray(x, dtype=np.float64)
    dst = np.zeros(N, dtype=np.float64)
    lib.c_apply_W_iso(
        src.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        dst.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        q, n, N, s0,
    )
    return dst


def eval_dist_iso_mu(lib, p: np.ndarray, q: int, n: int, s0: float) -> tuple[float, float]:
    N = q ** n
    pa = np.ascontiguousarray(p, dtype=np.float64)
    Q = ctypes.c_double(0.0)
    mu = ctypes.c_double(0.0)
    lib.c_eval_dist_iso_mu(
        pa.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        q, n, N, s0, ctypes.byref(Q), ctypes.byref(mu),
    )
    return float(Q.value), float(mu.value)


def schur_gibbs_eval(lib, ind_I: np.ndarray, p_H: np.ndarray, d_I: np.ndarray, q: int, n: int, s0: float, Q_H: float, bd_I: float) -> dict:
    M = int(ind_I.sum())
    psi_H = 1.0 / Q_H
    r_H = M * Q_H # = M / Psi_H
    if bd_I >= 1.0:
        tau = 0.0
        gain = 1.0
    elif bd_I >= r_H:
        tau = 1.0
        gain = psi_H / M
    else:
        tau = (1.0 - bd_I) / (1.0 + r_H - 2.0 * bd_I)
        gain = 1.0 + ((1.0 - bd_I) ** 2) / (r_H - bd_I * bd_I)
    p_I = ind_I.astype(np.float64) / float(M)
    p_mix = (1.0 - tau) * p_I + tau * p_H
    Q_mix, mu_mix = eval_dist_iso_mu(lib, p_mix, q, n, s0)
    psi_mix = 1.0 / Q_mix
    return {
        "M": M, "psi_H_over_M": round(psi_H / M, 6), "psi_H": round(psi_H, 6),
        "r_H": round(r_H, 6), "bar_d_I": round(bd_I, 6), "tau_star": round(tau, 6),
        "gain_formula": round(gain, 6), "gain_exact": round(psi_mix / M, 6),
        "formula_err": round(abs(gain - psi_mix / M), 12),
        "psi_mix": round(psi_mix, 6), "rate_mix": round(psi_mix ** (1.0 / n), 6),
        "bar_mu_mix": round(mu_mix, 6),
    }


def phi_3sym(C: float) -> float:
    if C >= 1.0 - 1e-15:
        return 0.0
    if C <= 1.0 / 3.0 + 1e-15:
        return math.log(3.0)
    if C >= 0.5:
        a = 0.5 * (1.0 + math.sqrt(max(0.0, 2.0 * C - 1.0)))
        b = 1.0 - a
        h = 0.0
        if a > 1e-15: h -= a * math.log(a)
        if b > 1e-15: h -= b * math.log(b)
        return h
    q = (2.0 + math.sqrt(max(0.0, 6.0 * C - 2.0))) / 6.0
    r = 1.0 - 2.0 * q
    h = 0.0
    if q > 1e-15: h -= 2.0 * q * math.log(q)
    if r > 1e-15: h -= r * math.log(r)
    return h


def exact_rphi_sparse(q: int, n: int, s0: float, pts: list[tuple[int, ...]], name: str) -> dict:
    """Fast exact R_phi via hash-table lookup for n <= 6 (supports RAND_C7^6 M=1,334!)."""
    by_coord = {p: i for i, p in enumerate(pts)}
    # Generate 3^n offsets once if n <= 5, or bucket-scan pairs for n == 6
    adj_x: list[list[tuple[tuple[int, ...], float]]] = [[] for _ in pts]
    Q = 0.0
    dH_sum = 0.0
    if n <= 5:
        grid = np.array(np.meshgrid(*[[-1, 0, 1]] * n, indexing="ij")).reshape(n, -1).T
        offs = [tuple(int(v) for v in row) for row in grid]
        for xi, xc in enumerate(pts):
            lst = adj_x[xi]
            for d in offs:
                yc = tuple((xc[j] + d[j]) % q for j in range(n))
                if yc in by_coord:
                    dh = sum(1 for j in range(n) if d[j] != 0)
                    w = s0 ** dh
                    lst.append((yc, w))
                    Q += w
                    dH_sum += w * dh
    else:
        # Pairwise O(M^2) for n=6, M=1,334 (~1.78M pairs, fast!)
        M = len(pts)
        for a in range(M):
            xa = pts[a]
            for b in range(a, M):
                xb = pts[b]
                dh = 0
                ok = True
                for j in range(n):
                    d = abs(xa[j] - xb[j])
                    if d > q - d:
                        d = q - d
                    if d > 1:
                        ok = False
                        break
                    if d == 1:
                        dh += 1
                if not ok:
                    continue
                w = s0 ** dh
                adj_x[a].append((xb, w))
                Q += w
                dH_sum += w * dh
                if b != a:
                    adj_x[b].append((xa, w))
                    Q += w
                    dH_sum += w * dh

    E_dH = dH_sum / Q
    pen = E_dH * math.log(1.0 / s0)
    sum_phi = 0.0
    sum_H = 0.0
    for lst in adj_x:
        if len(lst) == 1:
            continue
        pref_mass: list[dict[tuple[int, ...], float]] = [defaultdict(float) for _ in range(n + 1)]
        for yc, w in lst:
            p = ()
            pref_mass[0][p] += w
            for i in range(n):
                p = p + (yc[i],)
                pref_mass[i + 1][p] += w
        for i in range(n):
            pm = pref_mass[i]
            cm = pref_mass[i + 1]
            children: dict[tuple[int, ...], list[float]] = defaultdict(list)
            for p_full, w_full in cm.items():
                children[p_full[:-1]].append(w_full)
            for p_par, ws in children.items():
                w_par = pm[p_par]
                if len(ws) == 1:
                    continue
                C_i = 0.0
                h_i = 0.0
                for wf in ws:
                    pr = wf / w_par
                    C_i += pr * pr
                    if pr > 1e-15:
                        h_i -= pr * math.log(pr)
                prob = w_par / Q
                sum_phi += prob * phi_3sym(C_i)
                sum_H += prob * h_i
    H_dir = 0.0
    for lst in adj_x:
        qx = sum(w for _, w in lst)
        px = qx / Q
        hx = 0.0
        for _, w in lst:
            pr = w / qx
            if pr > 1e-15:
                hx -= pr * math.log(pr)
        H_dir += px * hx
    R_phi = sum_phi - pen
    H_minus_L = H_dir - pen
    return {
        "name": name, "n": n, "s0": round(s0, 6), "M": len(pts),
        "E_dH": round(E_dH, 6), "R_phi": round(R_phi, 6), "R_phi_per_dim": round(R_phi / n, 6),
        "H_minus_L": round(H_minus_L, 6), "H_minus_L_per_dim": round(H_minus_L / n, 6),
        "chain_err": float(abs(sum_H - H_dir)),
    }


def run_part1_p2(lib, i7_pts: dict[int, list[tuple[int, ...]]], i7_ind: dict[int, np.ndarray]) -> dict:
    print("=== PART 1 (P2): Schur-Gibbs & Self-Energy-Coupled Hole Tilt ===", flush=True)
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)

    # Build control masks
    i5_2_pts = [(u, (2 * u) % 5) for u in range(5)]
    i5_2_ind = np.zeros(5 ** 2, dtype=np.uint8)
    for p in i5_2_pts: i5_2_ind[coords_to_idx(p, 5)] = 1
    kf_ch_pts = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
                 for u in range(5) for v in range(5)]
    kf_ch_ind = np.zeros(5 ** 4, dtype=np.uint8)
    for p in kf_ch_pts: kf_ch_ind[coords_to_idx(p, 5)] = 1
    c5_def_pts = [p + q_ + (z,) for p in i5_2_pts for q_ in i5_2_pts for z in (0, 2)]
    c5_def_ind = np.zeros(5 ** 5, dtype=np.uint8)
    for p in c5_def_pts: c5_def_ind[coords_to_idx(p, 5)] = 1

    rng = np.random.default_rng(69001)
    rand_inds = {}
    rand_pts = {}
    for n in (3, 4, 5, 6):
        Mr = int(math.floor(vt_7 ** n))
        idxs = rng.choice(7 ** n, size=Mr, replace=False)
        ri = np.zeros(7 ** n, dtype=np.uint8)
        ri[idxs] = 1
        rand_inds[n] = ri
        pts = []
        for idx in idxs:
            t = int(idx); c = []
            for _ in range(n): c.append(t % 7); t //= 7
            pts.append(tuple(c))
        rand_pts[n] = pts

    def eval_case(name: str, q: int, n: int, s0: float, ind_I: np.ndarray, lams: list[float], max_iters: int) -> dict:
        t0 = time.perf_counter()
        N = q ** n
        M = int(ind_I.sum())
        unif_rate = q / (1.0 + 2.0 * s0)
        d_I = apply_W_iso(lib, ind_I.astype(np.float64), q, n, s0)
        non_i = (ind_I == 0)

        # Pure Gibbs tilt p_H^(beta)
        gibbs_rows = []
        best_g = -1.0
        best_p_init = None
        for beta in (2.0, 4.0, 8.0, 12.0):
            z = np.full(N, -1e300, dtype=np.float64)
            z[non_i] = -beta * d_I[non_i]
            mz = float(np.max(z[non_i]))
            w = np.zeros(N, dtype=np.float64)
            w[non_i] = np.exp(np.maximum(z[non_i] - mz, -700.0))
            p_H = w / float(np.sum(w))
            Wp = apply_W_iso(lib, p_H, q, n, s0)
            Q_H = float(np.sum(p_H * Wp))
            bd_I = float(np.sum(p_H * d_I))
            rec = schur_gibbs_eval(lib, ind_I, p_H, d_I, q, n, s0, Q_H, bd_I)
            rec["beta"] = beta
            gibbs_rows.append(rec)
            if rec["gain_exact"] > best_g:
                best_g = rec["gain_exact"]
                best_p_init = p_H.copy()

        # Self-energy-coupled hole tilt via entropic mirror descent
        emd_rows = []
        p_unif = np.zeros(N, dtype=np.float64)
        p_unif[non_i] = 1.0 / float(np.sum(non_i))
        s_arr = ctypes.c_double(s0)
        for lam in lams:
            p_init = best_p_init if lam > 0 else p_unif
            # Test starting from best Gibbs tilt for lam > 0 (and also uniform at lam = 0.5, 1.0)
            starts = [("gibbs", p_init)]
            if lam in (0.5, 1.0):
                starts.append(("unif", p_unif))
            for st_name, pi in starts:
                p_out = np.zeros(N, dtype=np.float64)
                Q_H = ctypes.c_double(0.0); bd = ctypes.c_double(0.0)
                oi = ctypes.c_double(0.0); of = ctypes.c_double(0.0)
                itd = ctypes.c_int(0)
                lib.c_solve_hole_tilt_emd(
                    ind_I.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                    d_I.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    pi.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    q, n, N, s0, lam, max_iters,
                    p_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    ctypes.byref(Q_H), ctypes.byref(bd), ctypes.byref(oi), ctypes.byref(of), ctypes.byref(itd),
                )
                rec = schur_gibbs_eval(lib, ind_I, p_out, d_I, q, n, s0, float(Q_H.value), float(bd.value))
                rec["lam"] = lam
                rec["init"] = st_name
                rec["iters"] = int(itd.value)
                rec["obj_init"] = round(float(oi.value), 8)
                rec["obj_final"] = round(float(of.value), 8)
                rec["obj_decreased"] = bool(of.value <= oi.value + 1e-12)
                emd_rows.append(rec)

        best_gibbs = max(gibbs_rows, key=lambda r: r["gain_exact"])
        best_emd = max(emd_rows, key=lambda r: r["gain_exact"])
        el = time.perf_counter() - t0
        above_unif = (M ** (1.0 / n)) > unif_rate
        print(
            f"  P2 {name} (above_V={above_unif}, M^1/n={M**(1/n):.5f} vs V={unif_rate:.5f}): "
            f"Gibbs(b={best_gibbs['beta']}): g={best_gibbs['gain_exact']:.5f} psiH/M={best_gibbs['psi_H_over_M']:.4f} dI={best_gibbs['bar_d_I']:.4f} mu={best_gibbs['bar_mu_mix']:.4f} "
            f"| EMD(l={best_emd['lam']},{best_emd['init']}): g={best_emd['gain_exact']:.5f} psiH/M={best_emd['psi_H_over_M']:.4f} dI={best_emd['bar_d_I']:.4f} mu={best_emd['bar_mu_mix']:.4f} t={el:.2f}s",
            flush=True,
        )
        return {
            "name": name, "q": q, "n": n, "s0": s0, "M": M,
            "M_root": round(M ** (1.0 / n), 6), "unif_rate": round(unif_rate, 6),
            "above_uniform": above_unif, "elapsed_s": round(el, 3),
            "gibbs": gibbs_rows, "emd": emd_rows,
            "best_gibbs": best_gibbs, "best_emd": best_emd,
        }

    # Controls
    controls = {}
    controls["C5^2_I5@0.65"] = eval_case("C5^2_I5@0.65", 5, 2, 0.65, i5_2_ind, [0.5, 1.0], 80)
    controls["C5^4_KFch@0.65"] = eval_case("C5^4_KFch@0.65", 5, 4, 0.65, kf_ch_ind, [0.5, 1.0], 80)
    controls["C5^5_def@0.65"] = eval_case("C5^5_def@0.65", 5, 5, 0.65, c5_def_ind, [0.5, 1.0], 60)
    for n in (3, 4, 5):
        controls[f"RAND_C7^{n}@0.580"] = eval_case(f"RAND_C7^{n}@0.580", 7, n, 0.580, rand_inds[n], [0.5, 1.0], 60)
    assert abs(controls["C5^2_I5@0.65"]["best_gibbs"]["gain_exact"] - 1.0) < 1e-9
    assert abs(controls["C5^4_KFch@0.65"]["best_gibbs"]["gain_exact"] - 1.0) < 1e-9

    # Main C_7 cases (strictly above uniform for n = 5, 6, 7, 8!)
    lams_std = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0]
    c7_cases = []
    for n, s0, max_it in [
        (3, 0.580, 100),
        (4, 0.580, 100),
        (5, 0.580, 100),
        (6, 0.590, 80),
        (7, 0.585, 50),
        (8, 0.582, 25),
    ]:
        lams_use = lams_std if n <= 7 else [0.0, 0.5, 1.0, 2.0]
        rec = eval_case(f"C7^{n}@s0={s0:.3f}", 7, n, s0, i7_ind[n], lams_use, max_it)
        c7_cases.append(rec)

    # P2 RAND R_phi crossover audit (n = 3, 4, 5, 6)
    print("\n  -- P2 RAND R_phi crossover audit (s_0 = u_1 vs 0.580, n = 3..6) --", flush=True)
    rand_rphi = []
    for n in (3, 4, 5, 6):
        for tag, s0 in (("u1", u1_7), ("0.580", 0.580)):
            rr = exact_rphi_sparse(7, n, s0, rand_pts[n], f"RAND_C7^{n}@{tag}")
            assert rr["chain_err"] < 1e-10, f"chain_err={rr['chain_err']}"
            rand_rphi.append(rr)
            print(f"  {rr['name']}: M={rr['M']} R_phi={rr['R_phi']:.5f} ({rr['R_phi_per_dim']:+.5f}/dim) H-L={rr['H_minus_L']:.5f} ({rr['H_minus_L_per_dim']:+.5f}/dim)", flush=True)

    above_cases = [r for r in c7_cases if r["above_uniform"]]
    verdict = {
        "criterion": "Track whether Psi_H*/M and bar_mu_mix hold non-decaying or decay across C_7^{5..8} strictly above uniform 7/(1+2s_0)",
        "controls_pass": True,
        "above_uniform_summary": [
            {
                "name": r["name"],
                "best_gibbs_gain": r["best_gibbs"]["gain_exact"],
                "best_gibbs_psiH_over_M": r["best_gibbs"]["psi_H_over_M"],
                "best_gibbs_mu": r["best_gibbs"]["bar_mu_mix"],
                "best_emd_gain": r["best_emd"]["gain_exact"],
                "best_emd_psiH_over_M": r["best_emd"]["psi_H_over_M"],
                "best_emd_mu": r["best_emd"]["bar_mu_mix"],
            }
            for r in above_cases
        ],
    }
    return {"controls": controls, "c7_above_uniform": c7_cases, "rand_rphi_crossover": rand_rphi, "p2_summary": verdict}


def run_part2_p3(lib, i7_pts: dict[int, list[tuple[int, ...]]], i7_ind: dict[int, np.ndarray]) -> dict:
    print("\n=== PART 2 (P3): Sparse M^(j), G(I) <-> P_1 Bridge & Cubic Triangle Law ===", flush=True)

    # First-principles C_7 constants
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    a7 = [2.0 * math.cos(2.0 * math.pi * m / 7.0) for m in range(4)]
    lam7 = [1.0 + 2.0 * u1_7 * math.cos(2.0 * math.pi * m / 7.0) for m in range(4)]
    h7 = [a7[m] / lam7[m] for m in range(3)]
    k3_tab = [(2.0 / 7.0) * (-a7[3]) * math.cos(6.0 * math.pi * d / 7.0) for d in range(4)]
    # Solve 2x2 for (c1, c2): c1*(1 - cos(2pi*m/7)) + c2*(1 - cos(4pi*m/7)) = h(0) - h(m), m=1,2
    m11 = 1.0 - math.cos(2.0 * math.pi / 7.0)
    m12 = 1.0 - math.cos(4.0 * math.pi / 7.0)
    m21 = 1.0 - math.cos(4.0 * math.pi / 7.0)
    m22 = 1.0 - math.cos(8.0 * math.pi / 7.0)
    b1 = h7[0] - h7[1]
    b2 = h7[0] - h7[2]
    det = m11 * m22 - m12 * m21
    c1 = (b1 * m22 - b2 * m12) / det
    c2 = (m11 * b2 - m21 * b1) / det

    # First-principles C_5 constants
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    a5 = [2.0 * math.cos(2.0 * math.pi * m / 5.0) for m in range(3)]
    lam5 = [1.0 + 2.0 * u1_5 * math.cos(2.0 * math.pi * m / 5.0) for m in range(3)]
    h5 = [a5[m] / lam5[m] for m in range(2)]
    k2_tab = [(2.0 / 5.0) * (-a5[2]) * math.cos(4.0 * math.pi * d / 5.0) for d in range(3)]

    print(f"  C_7 constants: h={tuple(round(v,6) for v in h7)} k3={tuple(round(v,6) for v in k3_tab)} c1={c1:.6f} c2={c2:.6f}", flush=True)
    print(f"  C_5 constants: h={tuple(round(v,6) for v in h5)} k2={tuple(round(v,6) for v in k2_tab)}", flush=True)

    def analyze_one(name: str, q: int, n: int, u1: float, k_tab: list[float], h0: float, pts: list[tuple[int, ...]], ind: np.ndarray, is_indep: bool) -> dict:
        t0 = time.perf_counter()
        M = len(pts)
        # 1. Exact stencil bar_P_1, bar_P_2 (for C_7)
        d_I = apply_W_iso(lib, ind.astype(np.float64), q, n, u1)
        idx_arr = np.array([coords_to_idx(p, q) for p in pts], dtype=np.int32)
        strides = [q ** j for j in range(n)]
        p1_sum = 0.0
        p2_sum = 0.0
        for j in range(n):
            st = strides[j]
            blk = st * q
            base = (idx_arr // blk) * blk
            cj = (idx_arr // st) % q
            for r, acc in ((1, "p1"), (2, "p2")):
                ip = base + ((cj + r) % q) * st + (idx_arr % st)
                im = base + ((cj - r) % q) * st + (idx_arr % st)
                val = 0.5 * (float(np.mean(d_I[ip])) + float(np.mean(d_I[im])))
                if acc == "p1": p1_sum += val
                else: p2_sum += val
        bar_P1 = p1_sum / n
        bar_P2 = p2_sum / n
        G_stencil = (c1 * (1.0 - bar_P1) + c2 * (1.0 - bar_P2)) if q == 7 else None

        # 2. Exact sparse M^(j) via C99 OpenMP
        coords_arr = np.ascontiguousarray(pts, dtype=np.uint8)
        k_arr = np.ascontiguousarray(k_tab, dtype=np.float64)
        uMu = np.zeros(n, dtype=np.float64)
        var_s = np.zeros(n, dtype=np.float64)
        V2 = np.zeros(n, dtype=np.float64)
        D3 = np.zeros(n, dtype=np.float64)
        edeg = np.zeros(n, dtype=np.float64)
        tpv = np.zeros(n, dtype=np.float64)
        lmin = np.zeros(n, dtype=np.float64)
        lmax = np.zeros(n, dtype=np.float64)
        nedges = np.zeros(n, dtype=np.int64)
        ntris = np.zeros(n, dtype=np.int64)

        lib.c_analyze_sparse_mj(
            coords_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            M, q, n, u1, k_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), h0,
            uMu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            var_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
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
        bridge_err = abs(G_sparse - G_stencil) if (G_stencil is not None and is_indep) else None
        if bridge_err is not None:
            assert bridge_err < 1e-10, f"Bridge mismatch in {name}: sparse={G_sparse}, stencil={G_stencil}, err={bridge_err}"
        el = time.perf_counter() - t0
        rec = {
            "name": name, "q": q, "n": n, "M": M, "is_indep": is_indep,
            "bar_P1": round(bar_P1, 6), "bar_P2": round(bar_P2, 6),
            "G_sparse": round(G_sparse, 6),
            "G_stencil": round(G_stencil, 6) if G_stencil is not None else None,
            "bridge_err": float(bridge_err) if bridge_err is not None else None,
            "uMu_mean": round(float(np.mean(uMu)), 6),
            "var_s_over_h0_mean": round(float(np.mean(var_s)), 6),
            "var_s_over_h0_min": round(float(np.min(var_s)), 6),
            "V2_mean": round(float(np.mean(V2)), 6),
            "Delta3_mean": round(float(np.mean(D3)), 6),
            "Delta3_max": round(float(np.max(D3)), 6),
            "Delta3_min": round(float(np.min(D3)), 6),
            "edge_deg_mean": round(float(np.mean(edeg)), 4),
            "tri_per_v_mean": round(float(np.mean(tpv)), 4),
            "lam_min_global": round(float(np.min(lmin)), 6),
            "lam_max_global": round(float(np.max(lmax)), 6),
            "per_axis": [
                {
                    "j": j, "uMu": round(float(uMu[j]), 6), "var_s_h0": round(float(var_s[j]), 6),
                    "V2": round(float(V2[j]), 6), "Delta3": round(float(D3[j]), 6),
                    "n_edges": int(nedges[j]), "n_tris": int(ntris[j]),
                    "lam_min": round(float(lmin[j]), 6), "lam_max": round(float(lmax[j]), 6),
                }
                for j in range(n)
            ],
            "elapsed_s": round(el, 3),
        }
        print(
            f"  P3 {name}: M={M} P1={bar_P1:.5f} G={G_sparse:.5f} var/h0={rec['var_s_over_h0_mean']:.5f} "
            f"V2={rec['V2_mean']:.5f} D3={rec['Delta3_mean']:+.5f} (max={rec['Delta3_max']:+.5f}) "
            f"spec=[{rec['lam_min_global']:.4f},{rec['lam_max_global']:.4f}] deg={rec['edge_deg_mean']:.2f} tpv={rec['tri_per_v_mean']:.2f} t={el:.2f}s",
            flush=True,
        )
        return rec

    # Controls
    i5_2_pts = [(u, (2 * u) % 5) for u in range(5)]
    i5_2_ind = np.zeros(5 ** 2, dtype=np.uint8)
    for p in i5_2_pts: i5_2_ind[coords_to_idx(p, 5)] = 1
    kf_ch_pts = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
                 for u in range(5) for v in range(5)]
    kf_ch_ind = np.zeros(5 ** 4, dtype=np.uint8)
    for p in kf_ch_pts: kf_ch_ind[coords_to_idx(p, 5)] = 1
    c5_def_pts = [p + q_ + (z,) for p in i5_2_pts for q_ in i5_2_pts for z in (0, 2)]
    c5_def_ind = np.zeros(5 ** 5, dtype=np.uint8)
    for p in c5_def_pts: c5_def_ind[coords_to_idx(p, 5)] = 1

    hp3_pts = [(a, b, c) for a in range(7) for b in range(7) for c in range(7) if (a + 2 * b + 3 * c) % 7 == 0]
    hp3_ind = np.zeros(7 ** 3, dtype=np.uint8)
    for p in hp3_pts: hp3_ind[coords_to_idx(p, 7)] = 1

    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)
    rng = np.random.default_rng(69001)
    controls = {}
    controls["C5^2_I5"] = analyze_one("C5^2_I5", 5, 2, u1_5, k2_tab, h5[0], i5_2_pts, i5_2_ind, True)
    controls["C5^4_KFch"] = analyze_one("C5^4_KFch", 5, 4, u1_5, k2_tab, h5[0], kf_ch_pts, kf_ch_ind, True)
    controls["C5^5_def"] = analyze_one("C5^5_def", 5, 5, u1_5, k2_tab, h5[0], c5_def_pts, c5_def_ind, True)
    controls["C7^3_Hperp"] = analyze_one("C7^3_Hperp", 7, 3, u1_7, k3_tab, h7[0], hp3_pts, hp3_ind, False)
    for n in (3, 4, 5):
        Mr = int(math.floor(vt_7 ** n))
        idxs = rng.choice(7 ** n, size=Mr, replace=False)
        ri = np.zeros(7 ** n, dtype=np.uint8)
        ri[idxs] = 1
        pts = []
        for idx in idxs:
            t = int(idx); cc = []
            for _ in range(n): cc.append(t % 7); t //= 7
            pts.append(tuple(cc))
        controls[f"RAND_C7^{n}"] = analyze_one(f"RAND_C7^{n}", 7, n, u1_7, k3_tab, h7[0], pts, ri, False)

    # Main C_7^{2..8}
    c7_main = []
    for n in (2, 3, 4, 5, 6, 7, 8):
        rec = analyze_one(f"C7^{n}_I{len(i7_pts[n])}", 7, n, u1_7, k3_tab, h7[0], i7_pts[n], i7_ind[n], True)
        c7_main.append(rec)

    # Assertions on exact Thm P3-1 laws
    for r in c7_main:
        assert r["lam_min_global"] >= -1e-6, f"lam_min < 0 in {r['name']}: {r['lam_min_global']}"
        assert r["lam_max_global"] <= h7[0] + 1e-6, f"lam_max > h(0) in {r['name']}: {r['lam_max_global']}"
        assert r["Delta3_max"] <= 1e-10, f"Delta3 > 0 on IS {r['name']}: {r['Delta3_max']}"
    assert abs(controls["C5^2_I5"]["Delta3_max"]) < 1e-12
    assert abs(controls["C5^4_KFch"]["Delta3_max"]) < 1e-12
    assert abs(controls["C5^5_def"]["Delta3_max"]) < 1e-12
    assert controls["C7^3_Hperp"]["Delta3_mean"] > 0.0
    assert controls["RAND_C7^4"]["Delta3_mean"] > 0.0

    # P3 Verdict
    u1_over_058 = u1_7 / 0.580
    all_G_ge_005 = all(r["G_sparse"] >= 0.05 for r in c7_main)
    all_P1_le_0945 = all(r["bar_P1"] <= 0.945 for r in c7_main)
    any_G_lt_003 = any(r["G_sparse"] < 0.03 for r in c7_main)
    any_P1_gt_thr = any(r["bar_P1"] > u1_over_058 for r in c7_main)
    status = "PASS" if (all_G_ge_005 and all_P1_le_0945) else ("KILL" if (any_G_lt_003 or any_P1_gt_thr) else "MIXED")
    verdict = {
        "criterion": "PASS if G(I_n) >= 0.05 and bar_P1 <= 0.945 < u1/0.580 (=0.9568) across C_7^{2..8}; KILL if G < 0.03 or bar_P1 > 0.9568",
        "u1_over_058": round(u1_over_058, 6),
        "all_G_ge_005": all_G_ge_005,
        "all_P1_le_0945": all_P1_le_0945,
        "G_series": [r["G_sparse"] for r in c7_main],
        "P1_series": [r["bar_P1"] for r in c7_main],
        "Delta3_series": [r["Delta3_mean"] for r in c7_main],
        "status": status,
    }
    print(f"\n  [P3 VERDICT] {verdict}", flush=True)
    return {
        "constants": {"h7": h7, "k3_tab": k3_tab, "c1": c1, "c2": c2, "h5": h5, "k2_tab": k2_tab},
        "controls": controls, "c7_main": c7_main, "p3_verdict": verdict,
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

    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)

    i7_pts = {
        2: build_i7_2(),
        3: load_txt_pts(wdir / "seed_C7_d3_M33.txt"),
        4: load_txt_pts(wdir / "d4_M108.txt"),
        5: load_txt_pts(wdir / "d5_M367.txt"),
        6: [tuple(int(x) for x in p) for p in json.loads((wdir / "d6_M1120.json").read_text())["points"]],
        7: load_txt_pts(wdir / "d7_M3686.txt"),
        8: load_txt_pts(wdir / "d8_M12143.txt"),
    }
    assert [len(i7_pts[d]) for d in (2, 3, 4, 5, 6, 7, 8)] == [10, 33, 108, 367, 1120, 3686, 12143]
    i7_ind = {}
    for d in (2, 3, 4, 5, 6, 7, 8):
        ind = np.zeros(7 ** d, dtype=np.uint8)
        for p in i7_pts[d]:
            ind[coords_to_idx(p, 7)] = 1
        d_u1 = apply_W_iso(lib, ind.astype(np.float64), 7, d, u1_7)
        err = float(np.max(np.abs(d_u1[ind == 1] - 1.0)))
        assert err < 1e-12, f"IS verify failed on C7^{d}: err={err}"
        i7_ind[d] = ind
    print("[WITNESSES] Verified C_7^{2..8} (I_10..I_12143) exact independent sets (< 1e-12).", flush=True)

    p1_p2 = run_part1_p2(lib, i7_pts, i7_ind)
    p2_p3 = run_part2_p3(lib, i7_pts, i7_ind)

    out = {
        "campaign": "move69_69b_track1_schur_gibbs_and_sparse_mj_scaling",
        "ast_check": ast_res,
        "u1_7": u1_7, "vt_7": vt_7,
        "part1_p2": p1_p2,
        "part2_p3": p2_p3,
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s", flush=True)

    (HERE / "_m69b_tmp.so").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
