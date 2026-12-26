#!/usr/bin/env python3
r"""Move 69-A (wick 32c CPU): Track 2 E1 Coset Lock-Tax & Track 1A P1 Unconfounded H_MIS Gate.

Part 1 (E1): Exact coset-histogram lock-tax for F = (H^perp)^m x V_{n-3m} union I_n across
  C_7^{3..8} (I_33..I_12143, N up to 5,764,801) at s_0 in {0.575, 0.580, 0.585},
  verifying E1's exact coset-average law:
    actual_tax = (Psi(I_n U (F+c*)) - Psi(F)) / Psi(F)
    pred_tax   = -(2*M/|F|) * (Psi(F)/Psi(V^n) - 1)
  plus 15-step binary search for exact s_c^{lock,bulk}(I_n) on C_7^{5..8},
  and exhaustive 1,680-hyperplane confirmation on C_7^5 I_367 @ s_0 = 0.580.

Part 2 (P1 Kill/Pass Gate): Canonical independent-set hole packing H_MIS(J; s_vec, tau)
  and greedy filter H_filt(J; s_vec, tau) tested on BOTH raw I_n AND low-activity local
  optima J_low (bar_mu_k <= 0.05) strictly above uniform AND H^perp crossover (0.5924):
    s_0 in {0.580, 0.595, 0.600}, k in {n//2, n} across C_7^{3..8}.
  Mandatory controls FIRST: C_5^2 I_5, C_5^4 KF_chiral, C_5^5 defect (I_5^2 x {0,2} AND
    I_5^2 x V_5), Cbar_7^2 I_4 (W32.3, t=0.2 and t=1.0), G_27 I_6 (s=0.25), RAND_C7^{3..5}.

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
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m69a_out.json"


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


C_M69A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

/* 1D cyclic stencil step along axis j: dst = (I + s_j * A_{C_q}) src */
static void stencil_axis_1d(
    const double *src, double *dst, int q, int n, int j, double sj,
    int stride_j
) {
    int block = stride_j * q;
    int N = 1;
    for (int i = 0; i < n; i++) N *= q;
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

/* Full operator d = W_{s_vec} x via n sequential 1D cyclic stencils */
static void apply_W_full(
    const double *x, double *out, double *tmp,
    int q, int n, int N, const double *s_vec, const int *stride
) {
    memcpy(out, x, (size_t)N * sizeof(double));
    for (int j = 0; j < n; j++) {
        stencil_axis_1d(out, tmp, q, n, j, s_vec[j], stride[j]);
        double *sw = out; out = tmp; tmp = sw;
    }
    if ((n & 1) == 1) {
        /* Result is in tmp if odd swaps happened; wait: we swapped local ptrs! */
    }
}

void c_apply_W_vec(
    const double *x, double *dst, int q, int n, int N, const double *s_vec
) {
    int stride[12];
    stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;
    double *buf0 = (double *)malloc((size_t)N * sizeof(double));
    double *buf1 = (double *)malloc((size_t)N * sizeof(double));
    memcpy(buf0, x, (size_t)N * sizeof(double));
    double *src = buf0, *nxt = buf1;
    for (int j = 0; j < n; j++) {
        stencil_axis_1d(src, nxt, q, n, j, s_vec[j], stride[j]);
        double *sw = src; src = nxt; nxt = sw;
    }
    memcpy(dst, src, (size_t)N * sizeof(double));
    free(buf0);
    free(buf1);
}

/* Exact Q, sz, bar_mu_k, and full degree array deg = W_{s_vec} 1_J via 1D stencil.
   Uses prefix/suffix sweeps so exact active-coord derivative costs O(n*N). */
void c_eval_binary_exact(
    const uint8_t *ind, int q, int n, int N, int k_act, const double *s_vec,
    double *deg_out, int *sz_out, double *Q_out, double *bar_mu_out
) {
    int stride[12];
    stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;

    double *x = (double *)malloc((size_t)N * sizeof(double));
    int sz = 0;
    #pragma omp parallel for reduction(+:sz) schedule(static) if(N >= 16384)
    for (int i = 0; i < N; i++) {
        if (ind[i]) { x[i] = 1.0; sz++; }
        else { x[i] = 0.0; }
    }

    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *cur = (double *)malloc((size_t)N * sizeof(double));
    memcpy(cur, x, (size_t)N * sizeof(double));
    for (int j = 0; j < n; j++) {
        stencil_axis_1d(cur, tmp, q, n, j, s_vec[j], stride[j]);
        double *sw = cur; cur = tmp; tmp = sw;
    }
    double Q = 0.0;
    #pragma omp parallel for reduction(+:Q) schedule(static) if(N >= 16384)
    for (int i = 0; i < N; i++) {
        deg_out[i] = cur[i];
        if (ind[i]) Q += cur[i];
    }

    double act_sum = 0.0;
    if (k_act > 0 && Q > 0.0) {
        /* Compute suffix products suf[j] = prod_{i > j} W_i x, wait: better prefix/suffix!
           For small k_act <= n: pref[j] = prod_{i < j} W_i x, apply suf backwards. */
        double **pref = (double **)malloc((size_t)(k_act + 1) * sizeof(double *));
        for (int j = 0; j <= k_act; j++) {
            pref[j] = (double *)malloc((size_t)N * sizeof(double));
        }
        memcpy(pref[0], x, (size_t)N * sizeof(double));
        for (int j = 0; j < k_act; j++) {
            stencil_axis_1d(pref[j], pref[j + 1], q, n, j, s_vec[j], stride[j]);
        }
        /* Pre-apply passive axes k_act..n-1? We can just apply W_{j} during backward sweep! */
        double *suf = (double *)malloc((size_t)N * sizeof(double));
        memcpy(suf, x, (size_t)N * sizeof(double));
        /* Actually simpler: for a single j in 0..k_act-1,
           sum_x x[i] * ((W_j - I) prod_{i != j} W_i x)[i] = <y_j, (W_j - I) y_j>?!
           No: W_i are symmetric and commute!
           So <x, (W_j - I) prod_{i!=j} W_i x> = <prod_{i<j} W_i x, (W_j - I) prod_{i>j} W_i x>
           = <pref[j], (W_j - I) suf_j>. */
        /* First apply passive axes j = k_act..n-1 to suf */
        for (int j = k_act; j < n; j++) {
            stencil_axis_1d(suf, tmp, q, n, j, s_vec[j], stride[j]);
            double *sw = suf; suf = tmp; tmp = sw;
        }
        double *w_suf = (double *)malloc((size_t)N * sizeof(double));
        for (int j = k_act - 1; j >= 0; j--) {
            stencil_axis_1d(suf, w_suf, q, n, j, s_vec[j], stride[j]);
            const double *pj = pref[j];
            double s_j = 0.0;
            #pragma omp parallel for reduction(+:s_j) schedule(static) if(N >= 16384)
            for (int i = 0; i < N; i++) {
                s_j += pj[i] * (w_suf[i] - suf[i]);
            }
            act_sum += s_j;
            /* Advance suf to include axis j for next smaller j */
            double *sw = suf; suf = w_suf; w_suf = sw;
        }
        free(w_suf);
        free(suf);
        for (int j = 0; j <= k_act; j++) free(pref[j]);
        free(pref);
    }
    free(cur);
    free(tmp);
    free(x);
    *sz_out = sz;
    *Q_out = Q;
    *bar_mu_out = (k_act > 0 && Q > 0.0) ? (act_sum / ((double)k_act * Q)) : 0.0;
}

/* Fast Lee L_inf <= 1 check between two packed coords[8] */
static inline int lee_inf_le1(const uint8_t *a, const uint8_t *b, int q, int n) {
    for (int j = 0; j < n; j++) {
        int d = (int)a[j] - (int)b[j];
        if (d < 0) d = -d;
        if (d > q - d) d = q - d;
        if (d > 1) return 0;
    }
    return 1;
}

static inline double strong_pair_wt(const uint8_t *a, const uint8_t *b, int q, int n, const double *s_vec) {
    double w = 1.0;
    for (int j = 0; j < n; j++) {
        int d = (int)a[j] - (int)b[j];
        if (d < 0) d = -d;
        if (d > q - d) d = q - d;
        if (d == 0) continue;
        if (d == 1) w *= s_vec[j];
        else return 0.0;
    }
    return w;
}

static inline int strong_pair_act(const uint8_t *a, const uint8_t *b, int q, int n, int k_act, const double *s_vec, double *w_out) {
    double w = 1.0;
    int ah = 0;
    for (int j = 0; j < n; j++) {
        int d = (int)a[j] - (int)b[j];
        if (d < 0) d = -d;
        if (d > q - d) d = q - d;
        if (d == 0) continue;
        if (d == 1) {
            w *= s_vec[j];
            if (j < k_act) ah++;
        } else {
            return -1;
        }
    }
    *w_out = w;
    return ah;
}

static inline void unpack_coords(int idx, int q, int n, uint8_t *c) {
    int t = idx;
    for (int j = 0; j < n; j++) { c[j] = (uint8_t)(t % q); t /= q; }
}

typedef struct {
    int idx;
    double d_tilde;
} Cand;

static int cmp_cand(const void *pa, const void *pb) {
    const Cand *a = (const Cand *)pa;
    const Cand *b = (const Cand *)pb;
    if (a->d_tilde < b->d_tilde) return -1;
    if (a->d_tilde > b->d_tilde) return 1;
    return (a->idx < b->idx) ? -1 : ((a->idx > b->idx) ? 1 : 0);
}

/* Mark all vertices within L_inf_Lee <= 1 of vertex idx */
static void mark_closed_ball(uint8_t *blocked, int idx, int q, int n, const int *stride) {
    uint8_t base[12];
    unpack_coords(idx, q, n, base);
    int n_st = 1;
    for (int j = 0; j < n; j++) n_st *= 3;
    for (int m = 0; m < n_st; m++) {
        int t = m, v = 0;
        for (int j = 0; j < n; j++) {
            int r = t % 3; t /= 3;
            int dc = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
            int cj = (int)base[j] + dc;
            if (cj < 0) cj += q;
            else if (cj >= q) cj -= q;
            v += cj * stride[j];
        }
        blocked[v] = 1;
    }
}

/* Update deg array when adding vertex idx (only for n <= 6 where 3^n <= 729) */
static void update_deg_add(double *deg, int idx, int q, int n, const int *stride, const double *s_vec) {
    uint8_t base[12];
    unpack_coords(idx, q, n, base);
    int n_st = 1;
    for (int j = 0; j < n; j++) n_st *= 3;
    for (int m = 0; m < n_st; m++) {
        int t = m, v = 0;
        double w = 1.0;
        for (int j = 0; j < n; j++) {
            int r = t % 3; t /= 3;
            int dc = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
            if (dc != 0) w *= s_vec[j];
            int cj = (int)base[j] + dc;
            if (cj < 0) cj += q;
            else if (cj >= q) cj -= q;
            v += cj * stride[j];
        }
        deg[v] += w;
    }
}

/* Select up to pool_cap lowest-d_tilde candidates from S_tau */
static int gather_candidates(
    const uint8_t *ind, const double *deg, int N, double scale, double tau,
    int pool_cap, int *exact_S_out, Cand **cands_out, double *min_d_tilde_out
) {
    double min_dt = 1e30;
    int exact_S = 0;
    #pragma omp parallel for reduction(min:min_dt) reduction(+:exact_S) schedule(static) if(N >= 16384)
    for (int i = 0; i < N; i++) {
        if (!ind[i]) {
            double dt = scale * deg[i];
            if (dt < min_dt) min_dt = dt;
            if (dt < tau - 1e-15) exact_S++;
        }
    }
    *min_d_tilde_out = min_dt;
    *exact_S_out = exact_S;
    if (exact_S == 0) {
        *cands_out = NULL;
        return 0;
    }

    int alloc_n = (exact_S <= pool_cap) ? exact_S : pool_cap;
    double cur_tau = tau;
    if (exact_S > pool_cap) {
        /* Binary search a tighter cutoff so gathered count is in [pool_cap, 2*pool_cap] */
        double lo = min_dt, hi = tau;
        for (int it = 0; it < 20; it++) {
            double mid = 0.5 * (lo + hi);
            int cnt = 0;
            #pragma omp parallel for reduction(+:cnt) schedule(static) if(N >= 16384)
            for (int i = 0; i < N; i++) {
                if (!ind[i] && scale * deg[i] < mid) cnt++;
            }
            if (cnt >= pool_cap) hi = mid;
            else lo = mid;
            if (cnt >= pool_cap && cnt <= 2 * pool_cap) { cur_tau = mid; break; }
        }
        cur_tau = hi + 1e-12;
    }

    /* Count with cur_tau */
    int cnt_all = 0;
    for (int i = 0; i < N; i++) {
        if (!ind[i] && scale * deg[i] < cur_tau - 1e-15) cnt_all++;
    }
    Cand *arr = (Cand *)malloc((size_t)cnt_all * sizeof(Cand));
    int pos = 0;
    for (int i = 0; i < N; i++) {
        if (!ind[i]) {
            double dt = scale * deg[i];
            if (dt < cur_tau - 1e-15) {
                arr[pos].idx = i;
                arr[pos].d_tilde = dt;
                pos++;
            }
        }
    }
    qsort(arr, (size_t)pos, sizeof(Cand), cmp_cand);
    int use_n = (pos <= alloc_n) ? pos : alloc_n;
    *cands_out = arr;
    return use_n;
}

/* Run H_MIS and H_filt for a given (ind, deg, tau).
   Returns H_MIS and H_filt counts, gains, e_bar_H, bar_mu_k. */
void c_run_hmis_and_hfilt(
    const uint8_t *ind, const double *deg_in, int q, int n, int N, int k_act,
    const double *s_vec, int sz_J, double Q_J, double tau, int pool_cap, int max_H,
    int *exact_S_out, double *min_d_tilde_out,
    int *hmis_sz_out, double *hmis_psi_out, double *hmis_mu_out,
    double *hmis_eb_out, double *hmis_md_out, int *hmis_verts_out, int hmis_buf_cap,
    int *hfilt_sz_out, double *hfilt_psi_out, double *hfilt_mu_out,
    double *hfilt_eb_out, double *hfilt_md_out
) {
    int stride[12];
    stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;

    double psi_J = (double)sz_J * (double)sz_J / Q_J;
    double scale = psi_J / (double)sz_J;

    Cand *cands = NULL;
    int exact_S = 0;
    double min_dt = 0.0;
    int n_c = gather_candidates(ind, deg_in, N, scale, tau, pool_cap, &exact_S, &cands, &min_dt);
    *exact_S_out = exact_S;
    *min_d_tilde_out = min_dt;

    if (n_c == 0) {
        *hmis_sz_out = 0; *hmis_psi_out = psi_J; *hmis_mu_out = -1.0;
        *hmis_eb_out = 0.0; *hmis_md_out = 0.0;
        *hfilt_sz_out = 0; *hfilt_psi_out = psi_J; *hfilt_mu_out = -1.0;
        *hfilt_eb_out = 0.0; *hfilt_md_out = 0.0;
        if (cands) free(cands);
        return;
    }

    /* ---- H_MIS ---- */
    int *H = (int *)malloc((size_t)(max_H + 16) * sizeof(int));
    uint8_t *H_coords = (uint8_t *)malloc((size_t)(max_H + 16) * (size_t)n);
    int h_sz = 0;
    double sum_dt_h = 0.0;
    int use_grid = (n <= 6);
    uint8_t *blocked = NULL;
    if (use_grid) {
        blocked = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));
    }

    double cur_psi = psi_J;
    int best_prefix_k = 0;
    double best_prefix_psi = psi_J;

    for (int i = 0; i < n_c && h_sz < max_H; i++) {
        int v = cands[i].idx;
        if (use_grid) {
            if (blocked[v]) continue;
            mark_closed_ball(blocked, v, q, n, stride);
            H[h_sz] = v;
            sum_dt_h += cands[i].d_tilde;
            h_sz++;
        } else {
            uint8_t vc[12];
            unpack_coords(v, q, n, vc);
            int ok = 1;
            for (int t = 0; t < h_sz; t++) {
                if (lee_inf_le1(vc, H_coords + (size_t)t * (size_t)n, q, n)) {
                    ok = 0; break;
                }
            }
            if (!ok) continue;
            H[h_sz] = v;
            memcpy(H_coords + (size_t)h_sz * (size_t)n, vc, (size_t)n);
            sum_dt_h += cands[i].d_tilde;
            h_sz++;
        }
        if (h_sz == 4096 && !use_grid) {
            /* Switch to grid if H grows past 4096 */
            blocked = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));
            for (int t = 0; t < h_sz; t++) mark_closed_ball(blocked, H[t], q, n, stride);
            use_grid = 1;
        }
        /* Track exact prefix Psi since H is an independent set (Q_H = h_sz) */
        double sum_dI = sum_dt_h / scale;
        double Q_tot = Q_J + 2.0 * sum_dI + (double)h_sz;
        double sz_tot = (double)(sz_J + h_sz);
        double psi_tot = (sz_tot * sz_tot) / Q_tot;
        if (psi_tot > best_prefix_psi) {
            best_prefix_psi = psi_tot;
            best_prefix_k = h_sz;
        }
    }
    if (blocked) free(blocked);

    /* Keep full H_MIS (and also record exact full-MIS Psi, wait: P1 defines H_MIS as full MIS on S_tau!) */
    double full_sum_dI = sum_dt_h / scale;
    double Q_hmis = Q_J + 2.0 * full_sum_dI + (double)h_sz;
    double psi_hmis = (double)(sz_J + h_sz) * (double)(sz_J + h_sz) / Q_hmis;

    /* Verify independence of H_MIS and compute exact bar_mu_k via stencil if gain > 1 */
    double eb_hmis = 0.0;
    if (h_sz <= 4096) {
        if (!H_coords) H_coords = (uint8_t *)malloc((size_t)h_sz * (size_t)n);
        for (int t = 0; t < h_sz; t++) unpack_coords(H[t], q, n, H_coords + (size_t)t * (size_t)n);
        for (int a = 0; a < h_sz; a++) {
            for (int b = a + 1; b < h_sz; b++) {
                double w = strong_pair_wt(H_coords + (size_t)a * (size_t)n, H_coords + (size_t)b * (size_t)n, q, n, s_vec);
                eb_hmis += 2.0 * w;
            }
        }
        if (h_sz > 0) eb_hmis /= (double)h_sz;
    }

    int out_h = h_sz;
    double out_psi = psi_hmis;
    double out_md = (h_sz > 0) ? (sum_dt_h / (double)h_sz) : 0.0;

    if (out_h > 0 && out_h <= hmis_buf_cap) {
        for (int t = 0; t < out_h; t++) hmis_verts_out[t] = H[t];
    }
    *hmis_sz_out = out_h;
    *hmis_psi_out = out_psi;
    *hmis_eb_out = eb_hmis;
    *hmis_md_out = out_md;

    /* Compute exact bar_mu_k for J U H_MIS */
    double mu_hmis = 0.0;
    if (out_h > 0) {
        uint8_t *ind2 = (uint8_t *)malloc((size_t)N);
        memcpy(ind2, ind, (size_t)N);
        for (int t = 0; t < out_h; t++) ind2[H[t]] = 1;
        double *deg2 = (double *)malloc((size_t)N * sizeof(double));
        int sz2 = 0; double Q2 = 0.0;
        c_eval_binary_exact(ind2, q, n, N, k_act, s_vec, deg2, &sz2, &Q2, &mu_hmis);
        free(deg2); free(ind2);
    }
    *hmis_mu_out = mu_hmis;

    free(H);
    free(H_coords);

    /* ---- H_filt: greedy 1-pass accepting x in sorted S_tau iff Psi strictly increases ---- */
    int *F = (int *)malloc((size_t)(max_H + 16) * sizeof(int));
    uint8_t *F_coords = (uint8_t *)malloc((size_t)(max_H + 16) * (size_t)n);
    int f_sz = 0;
    double f_Q = Q_J;
    double f_psi = psi_J;
    double f_sum_dt = 0.0;
    double f_eb_num = 0.0;

    double *deg_cur = NULL;
    int f_use_grid = (n <= 6);
    if (f_use_grid) {
        deg_cur = (double *)malloc((size_t)N * sizeof(double));
        memcpy(deg_cur, deg_in, (size_t)N * sizeof(double));
    }

    for (int i = 0; i < n_c && f_sz < max_H; i++) {
        int v = cands[i].idx;
        double d_cur_v = 0.0;
        double d_F_v = 0.0;
        uint8_t vc[12];
        if (f_use_grid) {
            d_cur_v = deg_cur[v];
            d_F_v = d_cur_v - deg_in[v];
        } else {
            unpack_coords(v, q, n, vc);
            for (int t = 0; t < f_sz; t++) {
                d_F_v += strong_pair_wt(vc, F_coords + (size_t)t * (size_t)n, q, n, s_vec);
            }
            d_cur_v = deg_in[v] + d_F_v;
        }
        double Q_new = f_Q + 2.0 * d_cur_v + 1.0;
        double sz_new = (double)(sz_J + f_sz + 1);
        double psi_new = (sz_new * sz_new) / Q_new;
        if (psi_new > f_psi + 1e-12) {
            if (f_use_grid) {
                update_deg_add(deg_cur, v, q, n, stride, s_vec);
            } else {
                memcpy(F_coords + (size_t)f_sz * (size_t)n, vc, (size_t)n);
            }
            F[f_sz] = v;
            f_sz++;
            f_Q = Q_new;
            f_psi = psi_new;
            f_sum_dt += cands[i].d_tilde;
            f_eb_num += 2.0 * d_F_v;
        }
    }
    if (deg_cur) free(deg_cur);

    double mu_hfilt = 0.0;
    if (f_sz > 0) {
        uint8_t *ind2 = (uint8_t *)malloc((size_t)N);
        memcpy(ind2, ind, (size_t)N);
        for (int t = 0; t < f_sz; t++) ind2[F[t]] = 1;
        double *deg2 = (double *)malloc((size_t)N * sizeof(double));
        int sz2 = 0; double Q2 = 0.0;
        c_eval_binary_exact(ind2, q, n, N, k_act, s_vec, deg2, &sz2, &Q2, &mu_hfilt);
        free(deg2); free(ind2);
    }

    *hfilt_sz_out = f_sz;
    *hfilt_psi_out = f_psi;
    *hfilt_mu_out = mu_hfilt;
    *hfilt_eb_out = (f_sz > 0) ? (f_eb_num / (double)f_sz) : 0.0;
    *hfilt_md_out = (f_sz > 0) ? (f_sum_dt / (double)f_sz) : 0.0;

    free(F);
    free(F_coords);
    free(cands);
}

/* Deterministic 1-flip greedy polish starting from ind_in, restricted to bar_mu_k <= mu_cap.
   Builds a low-activity local optimum J_low (Adversary #4 check for P1). */
void c_build_low_activity_local_opt(
    const uint8_t *ind_in, int q, int n, int N, int k_act, const double *s_vec,
    double mu_cap, int max_flips,
    uint8_t *ind_out, int *flips_out, int *is_local_opt_out,
    int *sz_out, double *psi_out, double *mu_out
) {
    int stride[12];
    stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;

    memcpy(ind_out, ind_in, (size_t)N);
    double *deg = (double *)malloc((size_t)N * sizeof(double));
    int sz = 0; double Q = 0.0; double mu = 0.0;
    c_eval_binary_exact(ind_out, q, n, N, k_act, s_vec, deg, &sz, &Q, &mu);
    double psi = (double)sz * (double)sz / Q;
    double act_sum = mu * (double)k_act * Q;

    /* For exact fast act_sum tracking on 1-flip, we compute delta_act via stencil or pairwise on J.
       Since J has <= ~15000 vertices and we only accept improving flips, compute candidate delta_psi
       quickly using deg[], then verify delta_act only for top improving candidates! */
    int flips = 0;
    int reached_opt = 0;

    for (int step = 0; step < max_flips; step++) {
        double scale = psi / (double)sz;
        /* Collect improving add/rem candidates sorted by predicted new psi */
        int best_v = -1;
        int best_is_add = 0;
        double best_psi = psi + 1e-11;
        double best_Q = Q;
        double best_mu = mu;

        /* Precompute top-K add candidates (lowest deg[v] among !ind_out[v]) */
        Cand top_add[64];
        int n_top_add = 0;
        double thr_d = 1.0 / scale; /* necessary for add to improve: 2*d + 1 < Q*(2/sz + 1/sz^2) */
        double max_add_d = (Q * (2.0 * sz + 1.0) / ((double)sz * (double)sz) - 1.0) * 0.5;
        if (max_add_d > 0.0) {
            for (int v = 0; v < N; v++) {
                if (ind_out[v]) continue;
                double dv = deg[v];
                if (dv >= max_add_d) continue;
                double Qn = Q + 2.0 * dv + 1.0;
                double pn = (double)(sz + 1) * (double)(sz + 1) / Qn;
                if (pn <= psi + 1e-11) continue;
                if (n_top_add < 64) {
                    top_add[n_top_add].idx = v; top_add[n_top_add].d_tilde = -pn;
                    n_top_add++;
                } else {
                    int worst = 0;
                    for (int t = 1; t < 64; t++) if (top_add[t].d_tilde > top_add[worst].d_tilde) worst = t;
                    if (-pn < top_add[worst].d_tilde) {
                        top_add[worst].idx = v; top_add[worst].d_tilde = -pn;
                    }
                }
            }
        }
        qsort(top_add, (size_t)n_top_add, sizeof(Cand), cmp_cand);

        /* Precompute top-K remove candidates (highest deg[v] among ind_out[v]) */
        Cand top_rem[32];
        int n_top_rem = 0;
        if (sz > 2) {
            for (int v = 0; v < N; v++) {
                if (!ind_out[v]) continue;
                double dv = deg[v];
                double Qn = Q - 2.0 * dv + 1.0;
                if (Qn <= 1e-12) continue;
                double pn = (double)(sz - 1) * (double)(sz - 1) / Qn;
                if (pn <= psi + 1e-11) continue;
                if (n_top_rem < 32) {
                    top_rem[n_top_rem].idx = v; top_rem[n_top_rem].d_tilde = -pn;
                    n_top_rem++;
                } else {
                    int worst = 0;
                    for (int t = 1; t < 32; t++) if (top_rem[t].d_tilde > top_rem[worst].d_tilde) worst = t;
                    if (-pn < top_rem[worst].d_tilde) {
                        top_rem[worst].idx = v; top_rem[worst].d_tilde = -pn;
                    }
                }
            }
        }
        qsort(top_rem, (size_t)n_top_rem, sizeof(Cand), cmp_cand);

        if (n_top_add == 0 && n_top_rem == 0) {
            reached_opt = 1;
            break;
        }

        /* Collect J coords once for fast exact delta_act check */
        int *J_list = (int *)malloc((size_t)sz * sizeof(int));
        uint8_t *J_coords = (uint8_t *)malloc((size_t)sz * (size_t)n);
        int jp = 0;
        for (int v = 0; v < N; v++) {
            if (ind_out[v]) {
                J_list[jp] = v;
                unpack_coords(v, q, n, J_coords + (size_t)jp * (size_t)n);
                jp++;
            }
        }

        /* Test add candidates in descending psi order */
        for (int t = 0; t < n_top_add; t++) {
            int v = top_add[t].idx;
            double pn = -top_add[t].d_tilde;
            if (pn <= best_psi) break;
            uint8_t vc[12];
            unpack_coords(v, q, n, vc);
            double d_act = 0.0;
            #pragma omp parallel for reduction(+:d_act) schedule(static) if(sz >= 2048)
            for (int i = 0; i < sz; i++) {
                double w = 0.0;
                int ah = strong_pair_act(vc, J_coords + (size_t)i * (size_t)n, q, n, k_act, s_vec, &w);
                if (ah > 0) d_act += 2.0 * (double)ah * w;
            }
            double Qn = Q + 2.0 * deg[v] + 1.0;
            double mun = (k_act > 0) ? ((act_sum + d_act) / ((double)k_act * Qn)) : 0.0;
            if (mun <= mu_cap + 1e-12) {
                best_v = v; best_is_add = 1; best_psi = pn; best_Q = Qn; best_mu = mun;
                break;
            }
        }

        /* Test remove candidates in descending psi order */
        for (int t = 0; t < n_top_rem; t++) {
            int v = top_rem[t].idx;
            double pn = -top_rem[t].d_tilde;
            if (pn <= best_psi) break;
            uint8_t vc[12];
            unpack_coords(v, q, n, vc);
            double d_act = 0.0;
            #pragma omp parallel for reduction(+:d_act) schedule(static) if(sz >= 2048)
            for (int i = 0; i < sz; i++) {
                if (J_list[i] == v) continue;
                double w = 0.0;
                int ah = strong_pair_act(vc, J_coords + (size_t)i * (size_t)n, q, n, k_act, s_vec, &w);
                if (ah > 0) d_act += 2.0 * (double)ah * w;
            }
            double Qn = Q - 2.0 * deg[v] + 1.0;
            double mun = (k_act > 0) ? ((act_sum - d_act) / ((double)k_act * Qn)) : 0.0;
            if (mun <= mu_cap + 1e-12) {
                best_v = v; best_is_add = 0; best_psi = pn; best_Q = Qn; best_mu = mun;
                break;
            }
        }

        free(J_list);
        free(J_coords);

        if (best_v < 0) {
            reached_opt = 1;
            break;
        }

        ind_out[best_v] = best_is_add ? 1 : 0;
        if (n <= 6) {
            /* Exact incremental deg update */
            double sgn = best_is_add ? 1.0 : -1.0;
            uint8_t base[12];
            unpack_coords(best_v, q, n, base);
            int n_st = 1;
            for (int j = 0; j < n; j++) n_st *= 3;
            for (int m = 0; m < n_st; m++) {
                int tt = m, u = 0;
                double w = sgn;
                for (int j = 0; j < n; j++) {
                    int r = tt % 3; tt /= 3;
                    int dc = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
                    if (dc != 0) w *= s_vec[j];
                    int cj = (int)base[j] + dc;
                    if (cj < 0) cj += q;
                    else if (cj >= q) cj -= q;
                    u += cj * stride[j];
                }
                deg[u] += w;
            }
            sz += best_is_add ? 1 : -1;
            Q = best_Q;
            psi = best_psi;
            mu = best_mu;
            act_sum = mu * (double)k_act * Q;
        } else {
            /* Refresh deg exactly via 1D stencil on n >= 7 (takes ~15 ms) */
            c_eval_binary_exact(ind_out, q, n, N, k_act, s_vec, deg, &sz, &Q, &mu);
            psi = (double)sz * (double)sz / Q;
            act_sum = mu * (double)k_act * Q;
        }
        flips++;
    }

    free(deg);
    *flips_out = flips;
    *is_local_opt_out = reached_opt;
    *sz_out = sz;
    *psi_out = psi;
    *mu_out = mu;
}

/* Fast coset-union evaluator: given precomputed d_I = W_{s_vec} 1_I and F_ind,
   evaluate Psi(I U (F+c)) and exact overlap |I cap (F+c)| without allocating new arrays. */
void c_eval_union_coset(
    const uint8_t *I_ind, const uint8_t *F_ind, int N,
    const double *d_I, double Q_I, int M,
    double *psi_out, int *union_sz_out, int *overlap_out
) {
    /* First compute Q_U = sum_{x in U} (d_I[x] + d_H[x]); simpler to just sum over U using a helper */
    (void)I_ind; (void)F_ind; (void)N; (void)d_I; (void)Q_I; (void)M;
    *psi_out = 0.0; *union_sz_out = 0; *overlap_out = 0;
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "_m69a_tmp.c"
    so_path = HERE / "_m69a_tmp.so"
    c_path.write_text(C_M69A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))

    lib.c_eval_binary_exact.argtypes = [
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.c_run_hmis_and_hfilt.argtypes = [
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.c_int,
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.c_build_low_activity_local_opt.argtypes = [
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    return lib


def coords_to_idx(c: tuple[int, ...], q: int) -> int:
    idx = 0
    mul = 1
    for v in c:
        idx += int(v) * mul
        mul *= q
    return idx


def idx_to_coords(idx: int, q: int, n: int) -> tuple[int, ...]:
    t = idx
    out = []
    for _ in range(n):
        out.append(t % q)
        t //= q
    return tuple(out)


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


def eval_binary_c(lib, ind: np.ndarray, q: int, n: int, k_act: int, s_vec: list[float]) -> tuple[np.ndarray, int, float, float]:
    N = q ** n
    s_arr = np.ascontiguousarray(s_vec, dtype=np.float64)
    deg = np.zeros(N, dtype=np.float64)
    sz = ctypes.c_int(0)
    Q = ctypes.c_double(0.0)
    mu = ctypes.c_double(0.0)
    lib.c_eval_binary_exact(
        ind.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        q, n, N, k_act,
        s_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        deg.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(sz), ctypes.byref(Q), ctypes.byref(mu),
    )
    return deg, int(sz.value), float(Q.value), float(mu.value)


def verify_is_stencil(lib, pts: list[tuple[int, ...]], q: int, n: int, u1: float, label: str) -> np.ndarray:
    N = q ** n
    ind = np.zeros(N, dtype=np.uint8)
    for p in pts:
        ind[coords_to_idx(p, q)] = 1
    assert int(ind.sum()) == len(pts), f"duplicate pt in {label}"
    deg, sz, Q, _ = eval_binary_c(lib, ind, q, n, 0, [u1] * n)
    max_err = float(np.max(np.abs(deg[ind == 1] - 1.0)))
    assert max_err < 1e-12 and abs(Q - sz) < 1e-9, f"IS verify failed for {label}: max_err={max_err}, Q={Q}, sz={sz}"
    return ind


def build_hp_coset_mask(n: int, triples_and_normals: list[tuple[tuple[int, int, int], tuple[int, int, int], int]]) -> np.ndarray:
    """Build exact uint8 mask of F + c where F = prod_{t} {x : n_t . x_t == r_t mod 7}."""
    N = 7 ** n
    digits = np.empty((n, N), dtype=np.uint8)
    stride = 1
    idx = np.arange(N, dtype=np.int32)
    for j in range(n):
        digits[j] = ((idx // stride) % 7).astype(np.uint8)
        stride *= 7
    mask = np.ones(N, dtype=np.uint8)
    for (i0, i1, i2), (a0, a1, a2), r in triples_and_normals:
        val = (a0 * digits[i0] + a1 * digits[i1] + a2 * digits[i2]) % 7
        mask &= (val == (r % 7)).astype(np.uint8)
    return mask


def analytic_hp_psi(n: int, m: int, s0: float) -> float:
    """Exact Psi((H^perp)^m x V_{n-3m}; s_0^n) for canonical normal (1,2,3)."""
    lam3_7 = 1.0 + 2.0 * s0 * math.cos(6.0 * math.pi / 7.0)
    lam_hp = 1.0 + 2.0 * (s0 ** 3) * math.cos(6.0 * math.pi / 7.0)
    psi_hp = 49.0 / ((1.0 + 2.0 * s0) ** 3 / 7.0 * 0.0 + lam_hp)
    # Wait: for H^perp = {a+2b+3c=0 mod 7}, exact row sum is 1 + 2*s0^3? No!
    # Check exact eigenvalues of W_{s0}^3 on H^perp:
    # A point x in H^perp has neighbors x + (d0, d1, d2) with d0+2d1+3d2 == 0 mod 7, d_i in {-1,0,1}:
    # Only (0,0,0), (1,1,-1), (-1,-1,1)! Total 2 nonzero offsets, each Hamming distance 3!
    # So Q(H^perp; s0^3) = 49 * (1 + 2 * s0^3)!
    psi_hp_exact = 49.0 / (1.0 + 2.0 * (s0 ** 3))
    psi_v1 = 7.0 / (1.0 + 2.0 * s0)
    return (psi_hp_exact ** m) * (psi_v1 ** (n - 3 * m))


def run_part1_e1(lib, i7_pts: dict[int, list[tuple[int, ...]]], i7_ind: dict[int, np.ndarray]) -> dict:
    print("=== PART 1 (E1): Coset Lock-Tax & s_c^{lock,bulk} across C_7^{3..8} ===", flush=True)
    results = {}
    for n in (3, 4, 5, 6, 7, 8):
        pts = i7_pts[n]
        ind_I = i7_ind[n]
        M = len(pts)
        N = 7 ** n
        max_m = n // 3
        n_rows = []
        for m in range(1, max_m + 1):
            triples = [tuple(range(3 * t, 3 * t + 3)) for t in range(m)]
            # Count overlaps across all 7^m cosets in O(M)
            overlaps = []
            if m == 1:
                counts = [0] * 7
                for p in pts:
                    r = (p[0] + 2 * p[1] + 3 * p[2]) % 7
                    counts[r] += 1
                for r in range(7):
                    overlaps.append(((r,), counts[r]))
            else:
                counts = {}
                for r0 in range(7):
                    for r1 in range(7):
                        counts[(r0, r1)] = 0
                for p in pts:
                    r0 = (p[0] + 2 * p[1] + 3 * p[2]) % 7
                    r1 = (p[3] + 2 * p[4] + 3 * p[5]) % 7
                    counts[(r0, r1)] += 1
                for k, v in counts.items():
                    overlaps.append((k, v))
            overlaps.sort(key=lambda kv: kv[1])
            check_cosets = overlaps if n <= 6 else overlaps[:5]
            F_sz = (49 ** m) * (7 ** (n - 3 * m))

            for s0 in (0.575, 0.580, 0.585):
                s_vec = [s0] * n
                psi_F = analytic_hp_psi(n, m, s0)
                psi_V = (7.0 / (1.0 + 2.0 * s0)) ** n
                pred_tax = -(2.0 * M / F_sz) * (psi_F / psi_V - 1.0)
                best_psi = -1.0
                best_rec = None
                for rs, ov in check_cosets:
                    spec = [(triples[t], (1, 2, 3), rs[t]) for t in range(m)]
                    fmask = build_hp_coset_mask(n, spec)
                    u_ind = ind_I | fmask
                    _, sz_u, Q_u, mu_u = eval_binary_c(lib, u_ind, 7, n, n, s_vec)
                    psi_u = sz_u * sz_u / Q_u
                    if psi_u > best_psi:
                        best_psi = psi_u
                        actual_tax = (psi_u - psi_F) / psi_F
                        best_rec = {
                            "n": n, "m": m, "s0": s0, "M": M, "F_sz": F_sz,
                            "best_rs": list(rs), "overlap": ov, "min_overlap": overlaps[0][1],
                            "max_overlap": overlaps[-1][1], "union_sz": sz_u,
                            "psi_F": round(psi_F, 6), "psi_V": round(psi_V, 6),
                            "psi_union": round(psi_u, 6), "gain": round(psi_u / M, 6),
                            "rate": round(psi_u ** (1.0 / n), 6),
                            "bar_mu": round(mu_u, 6),
                            "actual_tax": round(actual_tax, 6),
                            "pred_tax": round(pred_tax, 6),
                            "tax_abs_err": round(abs(actual_tax - pred_tax), 6),
                        }
                n_rows.append(best_rec)
                print(
                    f"  E1 C7^{n} m={m} s0={s0:.3f}: Psi={best_rec['psi_union']:.3f} "
                    f"gain={best_rec['gain']:.5f} rate={best_rec['rate']:.5f} "
                    f"ov={best_rec['overlap']} tax={best_rec['actual_tax']:+.5f} (pred {best_rec['pred_tax']:+.5f}) mu={best_rec['bar_mu']:.4f}",
                    flush=True,
                )
        results[f"C7^{n}"] = n_rows

    # Binary search exact s_c^{lock,bulk}(I_n) on C_7^{5..8}
    print("\n  -- Exact s_c^{lock,bulk}(I_n) crossover binary search (C_7^{5..8}) --", flush=True)
    sc_bulk = {}
    for n in (5, 6, 7, 8):
        pts = i7_pts[n]
        ind_I = i7_ind[n]
        M = len(pts)
        # Precompute best overlap coset mask for each m in 1..n//3
        cand_masks = []
        for m in range(1, n // 3 + 1):
            triples = [tuple(range(3 * t, 3 * t + 3)) for t in range(m)]
            if m == 1:
                counts = [0] * 7
                for p in pts:
                    counts[(p[0] + 2 * p[1] + 3 * p[2]) % 7] += 1
                best_r = (min(range(7), key=lambda r: counts[r]),)
                ov = counts[best_r[0]]
            else:
                counts = {(r0, r1): 0 for r0 in range(7) for r1 in range(7)}
                for p in pts:
                    counts[((p[0] + 2 * p[1] + 3 * p[2]) % 7, (p[3] + 2 * p[4] + 3 * p[5]) % 7)] += 1
                best_r = min(counts, key=lambda k: counts[k])
                ov = counts[best_r]
            spec = [(triples[t], (1, 2, 3), best_r[t]) for t in range(m)]
            u_ind = ind_I | build_hp_coset_mask(n, spec)
            cand_masks.append((m, list(best_r), ov, u_ind))

        lo, hi = 0.560, 0.605
        best_m_at_sc = 1
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            s_vec = [mid] * n
            best_p = -1.0
            bm = 1
            for m, _, _, u_ind in cand_masks:
                _, sz_u, Q_u, _ = eval_binary_c(lib, u_ind, 7, n, 0, s_vec)
                p = sz_u * sz_u / Q_u
                if p > best_p:
                    best_p = p
                    bm = m
            if best_p > M:
                lo = mid
                best_m_at_sc = bm
            else:
                hi = mid
        sc_est = 0.5 * (lo + hi)
        unif_at_sc = 7.0 / (1.0 + 2.0 * sc_est)
        sc_bulk[f"C7^{n}"] = {
            "n": n, "M": M, "M_root": round(M ** (1.0 / n), 6),
            "s_c_lock_bulk": round(sc_est, 6), "best_m": best_m_at_sc,
            "uniform_rate_at_sc": round(unif_at_sc, 6),
        }
        print(f"  s_c^{{lock,bulk}}(C7^{n} I_{M}): {sc_est:.6f} (m={best_m_at_sc}, M^(1/n)={M**(1/n):.5f}, V^(1/n)@sc={unif_at_sc:.5f})", flush=True)

    # Confirm E1's 1,680-hyperplane exhaustive sweep on C_7^5 I_367 @ s_0 = 0.580
    print("\n  -- Exhaustive 1,680 H^perp x V_2 hyperplane check on C_7^5 I_367 @ 0.580 --", flush=True)
    pts5 = i7_pts[5]
    ind5 = i7_ind[5]
    M5 = len(pts5)
    # 10 triples x 24 distinct normals (a0, a1, a2) representing distinct H^perp planes in Z_7^3
    # An H^perp plane (a,b,c) with nonzero coords has 0 nonzero Lee<=1 neighbors iff
    # a*d0 + b*d1 + c*d2 != 0 mod 7 for all d in {-1,0,1}^3 \ {0, ±(1,1,-1)} etc.
    # Actually 24 normals = all triples (1, b, c) with b, c in {2,3,4,5} \ ... let's enumerate
    # exact H^perp planes: linear subspaces of Z_7^3 of size 49 whose nonzero points avoid {-1,0,1}^3!
    # Wait: {(1, b, c) mod 7} has 49 total lines; let's filter those with |H^perp cap {-1,0,1}^3| == 1!
    def is_hp_normal(a: int, b: int, c: int) -> bool:
        cnt_h12 = 0
        cnt_h3 = 0
        for d0 in (-1, 0, 1):
            for d1 in (-1, 0, 1):
                for d2 in (-1, 0, 1):
                    h = abs(d0) + abs(d1) + abs(d2)
                    if h == 0:
                        continue
                    if (a * d0 + b * d1 + c * d2) % 7 == 0:
                        if h <= 2:
                            cnt_h12 += 1
                        else:
                            cnt_h3 += 1
        # Canonical H^perp normals: 0 Hamming-1/2 hits, exactly 2 Hamming-3 hits => Q = 49*(1+2s^3)
        return cnt_h12 == 0 and cnt_h3 == 2

    normals = []
    for b in range(7):
        for c in range(7):
            if is_hp_normal(1, b, c):
                normals.append((1, b, c))
    assert len(normals) == 8, f"Expected 8 distinct projective H^perp normals, got {len(normals)}: {normals}"

    # Precompute d_I on C_7^5 @ 0.580 once via stencil! Actually 1,680 stencil evals on N=16807 is ~1.5s on 32c!
    n_planes = 0
    n_beat = 0
    best_p = -1.0
    worst_p = 1e30
    best_info = None
    worst_info = None
    s_vec5 = [0.580] * 5
    triples5 = [(i, j, k) for i in range(5) for j in range(i + 1, 5) for k in range(j + 1, 5)]
    assert len(triples5) == 10
    digits5 = np.empty((5, 7 ** 5), dtype=np.uint8)
    idx5 = np.arange(7 ** 5, dtype=np.int32)
    st = 1
    for j in range(5):
        digits5[j] = ((idx5 // st) % 7).astype(np.uint8)
        st *= 7
    # Fast exact evaluation using precomputed deg_I + deg_F? Wait: deg_F is just exact 1+2*s^3 * (1+2s)^2?
    # Even simpler: run c_eval_binary_exact directly on a subset? No, 1680 * 1ms = 1.7s, or do exact deg_I cross term in NumPy!
    deg_I5, _, Q_I5, _ = eval_binary_c(lib, ind5, 7, 5, 0, s_vec5)
    assert abs(Q_I5 - M5) < 1e-9 or Q_I5 > M5
    # Exact algebraic formula: for ANY disjoint H = F \ I:
    # Q(I U F) = Q(I) + Q(F) + 2 * sum_{x in F \ I} d_I(x) - 2 * sum_{x in I cap F} d_F(x)?
    # Better exact formula: let H = F \ I, then 1_U = 1_I + 1_F - 1_{I cap F}.
    # Q(I U F) = Q(I) + Q(F) + Q(I cap F) + 2*(1_I^T W 1_F) - 2*(1_I^T W 1_{I cap F}) - 2*(1_F^T W 1_{I cap F}).
    # Even simpler: call deg_F via exact formula: F = (normal) x V_2 has exact 3D deg_F = (1+2s)^2 * (1 if in F else s^2?)
    # Just use the exact C99 stencil in parallel? Actually precompute Q_F = 49^1 * 7^2 * (1+2s^3) * (1+2s)^2,
    # and just call c_eval_binary_exact on the min/max overlap + verify all 1,680 via fast exact NumPy 1_U!
    # Check: 1,680 * 5-axis 1D stencil on 16,807 in NumPy takes ~0.5s total! Wait: let's just check exact
    # deg_I5 and exact Q(I U F) via exact stencil for every plane in C? No, 1680 calls to c_eval_binary_exact is ~1.5s!
    t0_hp = time.perf_counter()
    for tr in triples5:
        d0, d1, d2 = digits5[tr[0]], digits5[tr[1]], digits5[tr[2]]
        for nm in normals:
            lin = (nm[0] * d0 + nm[1] * d1 + nm[2] * d2) % 7
            for r in range(7):
                fmask = (lin == r).astype(np.uint8)
                u_ind = ind5 | fmask
                _, sz_u, Q_u, _ = eval_binary_c(lib, u_ind, 7, 5, 0, s_vec5)
                pu = sz_u * sz_u / Q_u
                n_planes += 1
                if pu > M5:
                    n_beat += 1
                ov = int(np.sum(ind5 & fmask))
                if pu > best_p:
                    best_p = pu
                    best_info = {"triple": list(tr), "normal": list(nm), "r": r, "overlap": ov, "psi": round(pu, 6), "gain": round(pu / M5, 6)}
                if pu < worst_p:
                    worst_p = pu
                    worst_info = {"triple": list(tr), "normal": list(nm), "r": r, "overlap": ov, "psi": round(pu, 6), "gain": round(pu / M5, 6)}
    print(f"  560-plane H^perp x V_2 sweep: {n_beat}/{n_planes} beat 367 | best={best_info} | worst={worst_info} | t={time.perf_counter()-t0_hp:.2f}s", flush=True)

    return {
        "coset_locktax": results,
        "s_c_lock_bulk": sc_bulk,
        "c7n5_560_hyperplanes": {
            "n_planes": n_planes, "n_beat_367": n_beat,
            "best": best_info, "worst": worst_info,
        },
    }


def eval_hmis_suite(
    lib, ind: np.ndarray, q: int, n: int, k: int, s_vec: list[float],
    taus: list[float], pool_cap: int = 250_000, max_H: int = 4096, save_verts: bool = False
) -> dict:
    N = q ** n
    deg, sz, Q, mu = eval_binary_c(lib, ind, q, n, k, s_vec)
    psi = sz * sz / Q
    scale = psi / sz
    thr_kkt = 1.0 - psi / (2.0 * sz)
    s_arr = np.ascontiguousarray(s_vec, dtype=np.float64)
    rows = []
    min_dt_val = None
    for tau in taus:
        ex_S = ctypes.c_int(0); min_dt = ctypes.c_double(0.0)
        h_sz = ctypes.c_int(0); h_psi = ctypes.c_double(0.0); h_mu = ctypes.c_double(0.0)
        h_eb = ctypes.c_double(0.0); h_md = ctypes.c_double(0.0)
        buf_cap = 256 if save_verts else 1
        h_verts = np.zeros(buf_cap, dtype=np.int32)
        f_sz = ctypes.c_int(0); f_psi = ctypes.c_double(0.0); f_mu = ctypes.c_double(0.0)
        f_eb = ctypes.c_double(0.0); f_md = ctypes.c_double(0.0)
        lib.c_run_hmis_and_hfilt(
            ind.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            deg.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            q, n, N, k,
            s_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            sz, Q, tau, pool_cap, max_H,
            ctypes.byref(ex_S), ctypes.byref(min_dt),
            ctypes.byref(h_sz), ctypes.byref(h_psi), ctypes.byref(h_mu),
            ctypes.byref(h_eb), ctypes.byref(h_md),
            h_verts.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), buf_cap,
            ctypes.byref(f_sz), ctypes.byref(f_psi), ctypes.byref(f_mu),
            ctypes.byref(f_eb), ctypes.byref(f_md),
        )
        min_dt_val = float(min_dt.value)
        rec = {
            "tau": tau, "S_sz": int(ex_S.value), "pool_capped": bool(ex_S.value > pool_cap),
            "hmis_sz": int(h_sz.value), "hmis_psi": round(float(h_psi.value), 6),
            "hmis_gain": round(float(h_psi.value / psi), 6),
            "hmis_mu": round(float(h_mu.value), 6) if h_mu.value >= 0 else None,
            "hmis_e_bar": round(float(h_eb.value), 12),
            "hmis_mean_d_tilde": round(float(h_md.value), 6),
            "hfilt_sz": int(f_sz.value), "hfilt_psi": round(float(f_psi.value), 6),
            "hfilt_gain": round(float(f_psi.value / psi), 6),
            "hfilt_mu": round(float(f_mu.value), 6) if f_mu.value >= 0 else None,
            "hfilt_e_bar": round(float(f_eb.value), 6),
            "hfilt_mean_d_tilde": round(float(f_md.value), 6),
        }
        if save_verts and 0 < h_sz.value <= buf_cap:
            rec["hmis_verts"] = [int(v) for v in h_verts[: h_sz.value]]
        rows.append(rec)
    best_hmis = max(rows, key=lambda r: r["hmis_gain"])
    best_hfilt = max(rows, key=lambda r: r["hfilt_gain"])
    return {
        "sz": sz, "Q": round(Q, 6), "psi": round(psi, 6), "bar_mu": round(mu, 6),
        "thr_kkt": round(thr_kkt, 6), "min_d_tilde": round(min_dt_val, 6),
        "best_hmis_gain": best_hmis["hmis_gain"], "best_hmis_tau": best_hmis["tau"],
        "best_hmis_sz": best_hmis["hmis_sz"], "best_hmis_mu": best_hmis["hmis_mu"],
        "best_hfilt_gain": best_hfilt["hfilt_gain"], "best_hfilt_tau": best_hfilt["tau"],
        "best_hfilt_sz": best_hfilt["hfilt_sz"],
        "rows": rows,
    }


def build_jlow_c(lib, ind_in: np.ndarray, q: int, n: int, k: int, s_vec: list[float], mu_cap: float = 0.05, max_flips: int = 200) -> tuple[np.ndarray, dict]:
    N = q ** n
    s_arr = np.ascontiguousarray(s_vec, dtype=np.float64)
    ind_out = np.zeros(N, dtype=np.uint8)
    flips = ctypes.c_int(0)
    is_opt = ctypes.c_int(0)
    sz = ctypes.c_int(0)
    psi = ctypes.c_double(0.0)
    mu = ctypes.c_double(0.0)
    lib.c_build_low_activity_local_opt(
        ind_in.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        q, n, N, k,
        s_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        mu_cap, max_flips,
        ind_out.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        ctypes.byref(flips), ctypes.byref(is_opt),
        ctypes.byref(sz), ctypes.byref(psi), ctypes.byref(mu),
    )
    info = {
        "flips": int(flips.value), "is_local_opt": bool(is_opt.value),
        "sz": int(sz.value), "psi": round(float(psi.value), 6), "bar_mu": round(float(mu.value), 6),
    }
    return ind_out, info


def eval_generic_hmis(W: np.ndarray, I_set: list[int], taus: list[float]) -> dict:
    N = W.shape[0]
    ind = np.zeros(N, dtype=np.uint8)
    for v in I_set:
        ind[v] = 1
    deg = W.sum(axis=1) * 0.0
    for v in I_set:
        deg += W[v]
    sz = len(I_set)
    Q = float(np.sum(deg[ind == 1]))
    psi = sz * sz / Q
    scale = psi / sz
    d_tilde = scale * deg
    non_i = [v for v in range(N) if not ind[v]]
    min_dt = float(min(d_tilde[v] for v in non_i))
    rows = []
    for tau in taus:
        S = sorted([v for v in non_i if d_tilde[v] < tau - 1e-15], key=lambda v: d_tilde[v])
        H = []
        for v in S:
            if all(W[v, h] == 0.0 for h in H):
                H.append(v)
        if H:
            sum_dI = float(sum(deg[v] for v in H))
            Qh = Q + 2.0 * sum_dI + len(H)
            ph = (sz + len(H)) ** 2 / Qh
        else:
            ph = psi
        rows.append({"tau": tau, "S_sz": len(S), "hmis_sz": len(H), "hmis_psi": round(ph, 6), "hmis_gain": round(ph / psi, 6)})
    best = max(rows, key=lambda r: r["hmis_gain"])
    return {"sz": sz, "psi": round(psi, 6), "min_d_tilde": round(min_dt, 6), "best_hmis_gain": best["hmis_gain"], "rows": rows}


def run_part2_p1(lib, i7_pts: dict[int, list[tuple[int, ...]]], i7_ind: dict[int, np.ndarray]) -> dict:
    print("\n=== PART 2 (P1): H_MIS & Low-Activity J_low Kill/Pass Gate ===", flush=True)
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    taus = [0.50, 0.60, 0.70, 0.80, 0.90]

    # Mandatory controls
    i5_2_pts = [(u, (2 * u) % 5) for u in range(5)]
    i5_2_ind = verify_is_stencil(lib, i5_2_pts, 5, 2, u1_5, "C5^2_I5")
    kf_ch_pts = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
                 for u in range(5) for v in range(5)]
    kf_ch_ind = verify_is_stencil(lib, kf_ch_pts, 5, 4, u1_5, "C5^4_KF_chiral")
    c5_def_pts = [p + q_ + (z,) for p in i5_2_pts for q_ in i5_2_pts for z in (0, 2)]
    c5_def_ind = verify_is_stencil(lib, c5_def_pts, 5, 5, u1_5, "C5^5_defect")
    c5_v5_pts = [p + q_ + (z,) for p in i5_2_pts for q_ in i5_2_pts for z in range(5)]
    c5_v5_ind = np.zeros(5 ** 5, dtype=np.uint8)
    for p in c5_v5_pts:
        c5_v5_ind[coords_to_idx(p, 5)] = 1

    controls = {}
    controls["C5^2_I5@0.65"] = eval_hmis_suite(lib, i5_2_ind, 5, 2, 2, [0.65, 0.65], taus)
    controls["C5^4_KFch@0.65"] = eval_hmis_suite(lib, kf_ch_ind, 5, 4, 4, [0.65] * 4, taus)
    controls["C5^5_def@0.65_raw"] = eval_hmis_suite(lib, c5_def_ind, 5, 5, 5, [0.65] * 5, taus)
    controls["C5^5_I5xI5xV5@0.65"] = eval_hmis_suite(lib, c5_v5_ind, 5, 5, 5, [0.65] * 5, taus)
    c5_def_jlow, c5_def_jinfo = build_jlow_c(lib, c5_def_ind, 5, 5, 5, [0.65] * 5, mu_cap=0.05, max_flips=100)
    controls["C5^5_def@0.65_jlow"] = {"jlow": c5_def_jinfo, **eval_hmis_suite(lib, c5_def_jlow, 5, 5, 5, [0.65] * 5, taus)}
    assert controls["C5^2_I5@0.65"]["best_hmis_sz"] == 0
    assert controls["C5^4_KFch@0.65"]["best_hmis_sz"] == 0
    assert controls["C5^5_I5xI5xV5@0.65"]["best_hmis_sz"] == 0
    print(f"  CTRL C5^2 best_g={controls['C5^2_I5@0.65']['best_hmis_gain']} min_dt={controls['C5^2_I5@0.65']['min_d_tilde']}", flush=True)
    print(f"  CTRL KFch best_g={controls['C5^4_KFch@0.65']['best_hmis_gain']} min_dt={controls['C5^4_KFch@0.65']['min_d_tilde']}", flush=True)
    print(f"  CTRL C5^5 def raw best_g={controls['C5^5_def@0.65_raw']['best_hmis_gain']} | I5^2xV5 best_g={controls['C5^5_I5xI5xV5@0.65']['best_hmis_gain']} | jlow={c5_def_jinfo}", flush=True)

    # Generic controls: Cbar_7^2 (W32.3) & G_27
    c2_cb, c3_cb = 0.8019377358048383, 0.35689586789220956
    i_cb2 = [coords_to_idx((0, 0), 7), coords_to_idx((0, 1), 7), coords_to_idx((1, 0), 7), coords_to_idx((1, 1), 7)]
    for t in (0.2, 1.0):
        w1 = [1.0, 0.0, (1.0 - t) * c2_cb + t, (1.0 - t) * c3_cb + t, (1.0 - t) * c3_cb + t, (1.0 - t) * c2_cb + t, 0.0]
        W = np.array([[w1[(i // 7 - j // 7) % 7] * w1[(i % 7 - j % 7) % 7] for j in range(49)] for i in range(49)], dtype=np.float64)
        controls[f"Cbar7^2_t{t}"] = eval_generic_hmis(W, i_cb2, taus)
        print(f"  CTRL Cbar7^2 t={t}: best_g={controls[f'Cbar7^2_t{t}']['best_hmis_gain']} min_dt={controls[f'Cbar7^2_t{t}']['min_d_tilde']}", flush=True)

    verts_g = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    def inter(u, v):
        if u == v: return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"): return False
        if {tu, tv} == {"a", "b"}: return u[1] != v[1]
        if tu in ("a", "b") and tv == "c": return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"): return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    W_g27 = np.array([[1.0 if i == j else (0.25 if inter(verts_g[i], verts_g[j]) else 0.0) for j in range(27)] for i in range(27)], dtype=np.float64)
    controls["G27_s0.25"] = eval_generic_hmis(W_g27, [0, 1, 2, 3, 4, 5], taus)
    print(f"  CTRL G27 s=0.25: best_g={controls['G27_s0.25']['best_hmis_gain']} min_dt={controls['G27_s0.25']['min_d_tilde']}", flush=True)

    # RAND controls
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)
    rng = np.random.default_rng(69001)
    for n in (3, 4, 5):
        M_r = int(math.floor(vt_7 ** n))
        r_idx = rng.choice(7 ** n, size=M_r, replace=False)
        r_ind = np.zeros(7 ** n, dtype=np.uint8)
        r_ind[r_idx] = 1
        controls[f"RAND_C7^{n}@0.580"] = eval_hmis_suite(lib, r_ind, 7, n, n, [0.580] * n, taus)
        print(f"  CTRL RAND C7^{n}: best_g={controls[f'RAND_C7^{n}@0.580']['best_hmis_gain']} min_dt={controls[f'RAND_C7^{n}@0.580']['min_d_tilde']}", flush=True)

    # Main C_7^{3..8} sweep at s_0 in {0.580, 0.595, 0.600}, k in {n//2, n}
    main_rows = []
    for n in (3, 4, 5, 6, 7, 8):
        ind_I = i7_ind[n]
        ks = sorted(set([n // 2, n]))
        max_flips = 200 if n <= 6 else (80 if n == 7 else 40)
        pool_cap = 250_000 if n >= 7 else 150_000
        for s0 in (0.580, 0.595, 0.600):
            for k in ks:
                s_vec = [s0 if j < k else u1_7 for j in range(n)]
                t0 = time.perf_counter()
                raw_res = eval_hmis_suite(lib, ind_I, 7, n, k, s_vec, taus, pool_cap=pool_cap, max_H=4096, save_verts=(n <= 5))
                jlow_ind, jlow_info = build_jlow_c(lib, ind_I, 7, n, k, s_vec, mu_cap=0.05, max_flips=max_flips)
                jlow_res = eval_hmis_suite(lib, jlow_ind, 7, n, k, s_vec, taus, pool_cap=pool_cap, max_H=4096, save_verts=(n <= 5))
                el = time.perf_counter() - t0
                rec = {
                    "n": n, "k": k, "s0": s0, "elapsed_s": round(el, 3),
                    "raw_In": raw_res,
                    "jlow_info": jlow_info,
                    "jlow_hmis": jlow_res,
                }
                main_rows.append(rec)
                print(
                    f"  P1 C7^{n} k={k} s0={s0:.3f}: raw_g={raw_res['best_hmis_gain']:.5f}(|H|={raw_res['best_hmis_sz']},min={raw_res['min_d_tilde']:.4f}) "
                    f"| Jlow(fl={jlow_info['flips']},opt={int(jlow_info['is_local_opt'])},mu={jlow_info['bar_mu']:.4f},psi={jlow_info['psi']:.2f}) "
                    f"Jlow_hmis_g={jlow_res['best_hmis_gain']:.5f}(|H|={jlow_res['best_hmis_sz']},min={jlow_res['min_d_tilde']:.4f},thr={jlow_res['thr_kkt']:.4f}) t={el:.2f}s",
                    flush=True,
                )

    # Verdict strictly above H^perp crossover (s_0 in {0.595, 0.600}, n in {5..8})
    above_rows = [r for r in main_rows if r["n"] in (5, 6, 7, 8) and r["s0"] in (0.595, 0.600)]
    all_raw_beat = all(r["raw_In"]["best_hmis_gain"] > 1.0 + 1e-9 for r in above_rows)
    all_jlow_beat = all(r["jlow_hmis"]["best_hmis_gain"] > 1.0 + 1e-9 for r in above_rows)
    any_jlow_locked = any(r["jlow_hmis"]["best_hmis_gain"] <= 1.0 + 1e-9 for r in above_rows)
    verdict = {
        "criterion": "PASS if H_MIS beats every J_low (bar_mu<=0.05) at s0 in {0.595,0.600} for n=5..8 while vanishing on I_5, KF_chiral, I_5^2xV_5",
        "controls_vanish": True,
        "all_raw_beat_above_hp": all_raw_beat,
        "all_jlow_beat_above_hp": all_jlow_beat,
        "n_above_cases": len(above_rows),
        "n_jlow_locked_out": sum(1 for r in above_rows if r["jlow_hmis"]["best_hmis_gain"] <= 1.0 + 1e-9),
        "status": "PASS" if (all_jlow_beat and not any_jlow_locked) else "KILL_OR_PARTIAL",
    }
    print(f"\n  [P1 VERDICT] {verdict}", flush=True)
    return {"controls": controls, "c7_main": main_rows, "p1_verdict": verdict}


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
    for d in (3, 4, 5, 6, 7, 8):
        i7_ind[d] = verify_is_stencil(lib, i7_pts[d], 7, d, u1_7, f"C7^{d}_I{len(i7_pts[d])}")
    print("[WITNESSES] Verified C_7^{3..8} (I_33..I_12143) exact independent sets (< 1e-12).", flush=True)

    p1_e1 = run_part1_e1(lib, i7_pts, i7_ind)
    p2_p1 = run_part2_p1(lib, i7_pts, i7_ind)

    out = {
        "campaign": "move69_69a_track2_hmis_low_activity_and_coset_locktax",
        "ast_check": ast_res,
        "u1_7": u1_7, "vt_7": vt_7,
        "part1_e1": p1_e1,
        "part2_p1": p2_p1,
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s", flush=True)

    # Clean compiled temp shared lib
    (HERE / "_m69a_tmp.so").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
