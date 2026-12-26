#!/usr/bin/env python3
r"""Move 67-B (wick 32c CPU): One-Shot < 2 min K_n^Gal Tombstone Gate (Convocation 14 T3#1).

Formally closes Move 61-66's K_n^Gal chapter (zero follow-up moves):
  0. Calibration Gate (C_5^3, unrestricted asymmetric — NO Z_2!):
     MUST catch BOTH max ||u||_2^2 >= 0.046399 (29/625) AND min mu <= 0.184263 (W_1 = 12.3607).
  1. Check 1 (C_7^4, N=2,401): Unrestricted asymmetric max ||u||_2^2 (256 starts) vs 1/343.
  2. Check 2 (C_7^5, N=16,807): Calibrated min mu / max W_1 (64 Z_2 + 64 asymmetric starts)
     where LP-B2 collapsed to 0.125840! Tests against mu(H^perp x V_2) = 0.363269 and mu_{H^perp} = 0.254749.
  3. Check 3 (C_7^5, binary M=490): Native C99 bitwise counter search on 1,441 Galois-bad lines
     (first calibrated on C_7^5 M=2,401 perturbed H^perp x V_2 -> MUST hit E_line === 0!).

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP.
"""
from __future__ import annotations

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
OUT_PATH = HERE / "m67b_out.json"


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


C_M67B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static inline double u01(uint64_t *s) {
    return (double)(splitmix64(s) >> 11) * (1.0 / 9007199254740992.0);
}

static void proj_simplex(double *v, int n, double *tmp) {
    memcpy(tmp, v, (size_t)n * sizeof(double));
    int gap = n / 2;
    while (gap > 0) {
        for (int i = gap; i < n; i++) {
            double val = tmp[i];
            int j = i;
            while (j >= gap && tmp[j - gap] < val) { tmp[j] = tmp[j - gap]; j -= gap; }
            tmp[j] = val;
        }
        gap /= 2;
    }
    double cs = 0.0, theta = 0.0;
    for (int i = 0; i < n; i++) {
        cs += tmp[i];
        double t = (cs - 1.0) / (double)(i + 1);
        if (tmp[i] - t > 0.0) theta = t;
    }
    for (int i = 0; i < n; i++) {
        double y = v[i] - theta;
        v[i] = (y > 0.0) ? y : 0.0;
    }
}

static void dft_rad(double *re, double *im, int q, int n_dim, int sign,
                    const double *cs, const double *sn) {
    int N = 1;
    for (int d = 0; d < n_dim; d++) N *= q;
    int span = 1;
    double xr[7], xi[7], yr[7], yi[7];
    for (int ax = 0; ax < n_dim; ax++) {
        int qspan = span * q;
        int nblk = N / qspan;
        for (int o = 0; o < nblk; o++) {
            int base = o * qspan;
            for (int r = 0; r < span; r++) {
                for (int c = 0; c < q; c++) {
                    int idx = base + c * span + r;
                    xr[c] = re[idx]; xi[c] = im[idx];
                }
                for (int k = 0; k < q; k++) {
                    double sr = 0.0, si = 0.0;
                    const double *csk = cs + k * q;
                    const double *snk = sn + k * q;
                    for (int c = 0; c < q; c++) {
                        sr += xr[c] * csk[c] - xi[c] * snk[c];
                        si += xr[c] * snk[c] + xi[c] * csk[c];
                    }
                    yr[k] = sr; yi[k] = si;
                }
                for (int k = 0; k < q; k++) {
                    int idx = base + k * span + r;
                    re[idx] = yr[k]; im[idx] = yi[k];
                }
            }
        }
        span = qspan;
    }
    if (sign > 0) {
        double invN = 1.0 / (double)N;
        for (int i = 0; i < N; i++) { re[i] *= invN; im[i] *= invN; }
    }
}

static void init_trig(int q, double *csm, double *snm, double *csp, double *snp) {
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) {
        double ang = 2.0 * M_PI * (double)(a * b) / (double)q;
        csm[a * q + b] = cos(-ang); snm[a * q + b] = sin(-ang);
        csp[a * q + b] = cos( ang); snp[a * q + b] = sin( ang);
    }
}

static double project_gal(
    double *u, int N, int q, int n_dim, int use_z2,
    const uint8_t *gal_bad, const int *neg_idx,
    const double *csm, const double *snm, const double *csp, const double *snp,
    int max_dyk, double tol,
    double *re, double *im, double *p1, double *p2, double *y, double *tmp
) {
    for (int i = 0; i < N; i++) { p1[i] = 0.0; p2[i] = 0.0; }
    for (int it = 0; it < max_dyk; it++) {
        if (use_z2) {
            for (int i = 0; i < N; i++) {
                re[i] = 0.5 * (u[i] + p1[i] + u[neg_idx[i]] + p1[neg_idx[i]]);
                im[i] = 0.0;
            }
        } else {
            for (int i = 0; i < N; i++) { re[i] = u[i] + p1[i]; im[i] = 0.0; }
        }
        dft_rad(re, im, q, n_dim, -1, csm, snm);
        re[0] = 1.0; im[0] = 0.0;
        double max_gal = 0.0;
        for (int i = 1; i < N; i++) {
            if (gal_bad[i]) {
                double mag = sqrt(re[i] * re[i] + im[i] * im[i]);
                if (mag > max_gal) max_gal = mag;
                re[i] = 0.0; im[i] = 0.0;
            } else if (use_z2) {
                im[i] = 0.0;
            }
        }
        dft_rad(re, im, q, n_dim, +1, csp, snp);
        if (use_z2) {
            for (int i = 0; i < N; i++) {
                y[i] = 0.5 * (re[i] + re[neg_idx[i]]);
                p1[i] = u[i] + p1[i] - y[i];
            }
        } else {
            for (int i = 0; i < N; i++) { y[i] = re[i]; p1[i] = u[i] + p1[i] - y[i]; }
        }
        for (int i = 0; i < N; i++) u[i] = y[i] + p2[i];
        proj_simplex(u, N, tmp);
        double diff_max = 0.0;
        for (int i = 0; i < N; i++) {
            p2[i] = y[i] + p2[i] - u[i];
            double d = fabs(u[i] - y[i]);
            if (d > diff_max) diff_max = d;
        }
        if (it >= 4 && max_gal < tol && diff_max < tol) break;
    }
    for (int i = 0; i < N; i++) { re[i] = u[i]; im[i] = 0.0; }
    dft_rad(re, im, q, n_dim, -1, csm, snm);
    double gfin = 0.0;
    for (int i = 1; i < N; i++) {
        if (gal_bad[i]) {
            double mag = sqrt(re[i] * re[i] + im[i] * im[i]);
            if (mag > gfin) gfin = mag;
        }
    }
    return gfin;
}

static double eval_obj_grad(
    const double *u, int N, int q, int n_dim, int obj_mode,
    const double *w_freq, const double *csm, const double *snm,
    const double *csp, const double *snp,
    double *re, double *im, double *grad
) {
    if (obj_mode == 0) {
        double s = 0.0;
        for (int i = 0; i < N; i++) { s += u[i] * u[i]; grad[i] = 2.0 * u[i]; }
        return s;
    }
    for (int i = 0; i < N; i++) { re[i] = u[i]; im[i] = 0.0; }
    dft_rad(re, im, q, n_dim, -1, csm, snm);
    double invN = 1.0 / (double)N;
    double val = 0.0;
    for (int i = 0; i < N; i++) {
        double wi = w_freq[i];
        if (wi != 0.0) {
            double p2 = re[i] * re[i] + im[i] * im[i];
            val += wi * p2 * invN;
            re[i] *= wi; im[i] *= wi;
        } else {
            re[i] = 0.0; im[i] = 0.0;
        }
    }
    dft_rad(re, im, q, n_dim, +1, csp, snp);
    for (int i = 0; i < N; i++) grad[i] = 2.0 * re[i];
    return val;
}

void run_gal_pgd_multistart(
    int N, int q, int n_dim, int obj_mode, int use_z2,
    const uint8_t *gal_bad, const int *neg_idx,
    const double *w_freq, const double *base_subg,
    const int *rep_pts, int n_rep_pts,
    int n_starts, int n_threads, int n_iters, int max_dyk, uint64_t base_seed,
    double *best_val_out, double *best_gal_out, double *best_u_out
) {
    double csm[49], snm[49], csp[49], snp[49];
    init_trig(q, csm, snm, csp, snp);
    double best_val = -1.0, best_gal = 1.0;
    double *best_u = (double *)calloc((size_t)N, sizeof(double));
    omp_set_num_threads(n_threads);

    #pragma omp parallel
    {
        double *u = (double *)malloc((size_t)N * sizeof(double));
        double *u_new = (double *)malloc((size_t)N * sizeof(double));
        double *grad = (double *)malloc((size_t)N * sizeof(double));
        double *re = (double *)malloc((size_t)N * sizeof(double));
        double *im = (double *)malloc((size_t)N * sizeof(double));
        double *p1 = (double *)malloc((size_t)N * sizeof(double));
        double *p2 = (double *)malloc((size_t)N * sizeof(double));
        double *y = (double *)malloc((size_t)N * sizeof(double));
        double *tmp = (double *)malloc((size_t)N * sizeof(double));
        double *u_best_s = (double *)malloc((size_t)N * sizeof(double));

        #pragma omp for schedule(dynamic, 1)
        for (int s = 0; s < n_starts; s++) {
            uint64_t rng = base_seed + (uint64_t)(s + 1) * 0x9E3779B97F4A7C15ULL;
            int fam = s % 4;
            for (int i = 0; i < N; i++) u[i] = 0.0;
            if (fam == 0) {
                double pw = 1.5 + 3.5 * u01(&rng);
                for (int i = 0; i < N; i++) u[i] = pow(-log(1e-12 + u01(&rng)), pw);
            } else if (fam == 1) {
                double t = 0.20 + 0.75 * u01(&rng);
                int p = (int)(splitmix64(&rng) % (uint64_t)N);
                for (int i = 0; i < N; i++) u[i] = (1.0 - t) / (double)N;
                if (use_z2) { u[p] += 0.5 * t; u[neg_idx[p]] += 0.5 * t; }
                else { u[p] += t; }
            } else if (fam == 2) {
                int r_idx = (s / 4) % n_rep_pts;
                int p = rep_pts[r_idx];
                double t = 0.15 + 0.65 * u01(&rng);
                for (int i = 0; i < N; i++) u[i] = (1.0 - t) * base_subg[i];
                if (use_z2) { u[p] += 0.5 * t; u[neg_idx[p]] += 0.5 * t; }
                else { u[p] += t; }
            } else {
                int k = 1 + (int)(splitmix64(&rng) % 10);
                for (int j = 0; j < k; j++) {
                    int p = (int)(splitmix64(&rng) % (uint64_t)N);
                    double amp = 0.3 + u01(&rng);
                    if (use_z2) { u[p] += 0.5 * amp; u[neg_idx[p]] += 0.5 * amp; }
                    else { u[p] += amp; }
                }
                double eps = 0.02 * u01(&rng);
                for (int i = 0; i < N; i++) u[i] += eps / (double)N;
            }
            double sm = 0.0;
            for (int i = 0; i < N; i++) {
                y[i] = use_z2 ? (0.5 * (u[i] + u[neg_idx[i]])) : u[i];
                sm += y[i];
            }
            for (int i = 0; i < N; i++) u[i] = y[i] / sm;

            double gal_err = project_gal(u, N, q, n_dim, use_z2, gal_bad, neg_idx, csm, snm, csp, snp, max_dyk, 1e-11, re, im, p1, p2, y, tmp);
            double cur_val = eval_obj_grad(u, N, q, n_dim, obj_mode, w_freq, csm, snm, csp, snp, re, im, grad);
            double step_sz = (obj_mode == 0) ? ((q == 5) ? 2.0 : 5.0) : ((q == 5) ? 0.30 : 0.25);
            if (q == 7 && n_dim == 5) step_sz = 0.15;

            double best_s_val = cur_val, best_s_gal = gal_err;
            memcpy(u_best_s, u, (size_t)N * sizeof(double));
            int stag = 0;
            for (int it = 0; it < n_iters; it++) {
                double use_a = (it < 40) ? (step_sz * 1.5) : step_sz;
                double trial_val = cur_val, trial_gal = gal_err;
                for (int ls = 0; ls < 5; ls++) {
                    for (int i = 0; i < N; i++) u_new[i] = u[i] + use_a * grad[i];
                    trial_gal = project_gal(u_new, N, q, n_dim, use_z2, gal_bad, neg_idx, csm, snm, csp, snp, max_dyk, 1e-11, re, im, p1, p2, y, tmp);
                    trial_val = eval_obj_grad(u_new, N, q, n_dim, obj_mode, w_freq, csm, snm, csp, snp, re, im, tmp);
                    if (trial_val > cur_val - 1e-10 || ls == 4) break;
                    use_a *= 0.4;
                }
                double du_max = 0.0;
                for (int i = 0; i < N; i++) {
                    double d = fabs(u_new[i] - u[i]);
                    if (d > du_max) du_max = d;
                    u[i] = u_new[i];
                }
                double dv = trial_val - cur_val;
                cur_val = trial_val; gal_err = trial_gal;
                eval_obj_grad(u, N, q, n_dim, obj_mode, w_freq, csm, snm, csp, snp, re, im, grad);
                if (cur_val > best_s_val) {
                    best_s_val = cur_val; best_s_gal = gal_err;
                    memcpy(u_best_s, u, (size_t)N * sizeof(double));
                }
                if (du_max < 1e-8 && fabs(dv) < 1e-11) { stag++; if (stag >= 4) break; }
                else stag = 0;
            }
            best_s_gal = project_gal(u_best_s, N, q, n_dim, use_z2, gal_bad, neg_idx, csm, snm, csp, snp, max_dyk * 4, 1e-13, re, im, p1, p2, y, tmp);
            best_s_val = eval_obj_grad(u_best_s, N, q, n_dim, obj_mode, w_freq, csm, snm, csp, snp, re, im, grad);
            #pragma omp critical
            {
                if (best_s_val > best_val) {
                    best_val = best_s_val; best_gal = best_s_gal;
                    memcpy(best_u, u_best_s, (size_t)N * sizeof(double));
                }
            }
        }
        free(u); free(u_new); free(grad); free(re); free(im);
        free(p1); free(p2); free(y); free(tmp); free(u_best_s);
    }
    *best_val_out = best_val;
    *best_gal_out = best_gal;
    memcpy(best_u_out, best_u, (size_t)N * sizeof(double));
    free(best_u);
}

/* Fast bitwise incremental-counter SA on C_7^5 Galois-bad projective lines (1,441 lines) */
void run_c7n5_line_sa(
    int N, int M, int L_cnt, const uint8_t *res,
    int init_mode, const uint16_t *seed_J, int n_perturb,
    int n_threads, int64_t steps_per_thread, uint64_t base_seed,
    int64_t *best_E_out, int *best_unsat_out, int *hits_zero_out, int *drift_out
) {
    int tgt = M / 7;
    int nwords = (N + 63) >> 6;
    int64_t g_best_E = (int64_t)1 << 60;
    int g_best_unsat = L_cnt;
    int g_hits = 0, g_drift = 0;
    volatile int found = 0;
    omp_set_num_threads(n_threads);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t rng = base_seed + (uint64_t)(tid + 1) * 0xD1B54A32D192ED03ULL;
        uint64_t *bits = (uint64_t *)calloc((size_t)nwords, sizeof(uint64_t));
        uint16_t *in_list = (uint16_t *)malloc((size_t)M * sizeof(uint16_t));
        uint16_t *out_list = (uint16_t *)malloc((size_t)(N - M) * sizeof(uint16_t));
        uint16_t *perm = (uint16_t *)malloc((size_t)N * sizeof(uint16_t));
        int16_t *diff = (int16_t *)malloc((size_t)(L_cnt * 7) * sizeof(int16_t));

        if (init_mode == 0) {
            for (int i = 0; i < N; i++) perm[i] = (uint16_t)i;
            for (int i = N - 1; i > 0; i--) {
                int j = (int)(splitmix64(&rng) % (uint64_t)(i + 1));
                uint16_t tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
            }
            for (int i = 0; i < M; i++) {
                uint16_t x = perm[i]; in_list[i] = x; bits[x >> 6] |= (1ULL << (x & 63));
            }
            for (int i = M; i < N; i++) out_list[i - M] = perm[i];
        } else {
            for (int i = 0; i < M; i++) bits[seed_J[i] >> 6] |= (1ULL << (seed_J[i] & 63));
            int ni = 0, no = 0;
            for (int x = 0; x < N; x++) {
                if ((bits[x >> 6] >> (x & 63)) & 1ULL) in_list[ni++] = (uint16_t)x;
                else out_list[no++] = (uint16_t)x;
            }
            for (int p = 0; p < n_perturb; p++) {
                int io = (int)(splitmix64(&rng) % (uint64_t)M);
                int ii = (int)(splitmix64(&rng) % (uint64_t)(N - M));
                uint16_t xo = in_list[io], xi = out_list[ii];
                bits[xo >> 6] ^= (1ULL << (xo & 63));
                bits[xi >> 6] ^= (1ULL << (xi & 63));
                in_list[io] = xi; out_list[ii] = xo;
            }
        }
        for (int i = 0; i < L_cnt * 7; i++) diff[i] = (int16_t)(-tgt);
        for (int i = 0; i < M; i++) {
            const uint8_t *rx = res + (size_t)in_list[i] * (size_t)L_cnt;
            for (int L = 0; L < L_cnt; L++) diff[L * 7 + rx[L]]++;
        }
        int64_t E = 0;
        for (int i = 0; i < L_cnt * 7; i++) E += (int64_t)diff[i] * (int64_t)diff[i];
        int64_t best_loc = E;
        int best_u_loc = L_cnt;
        double T_hi = 15.0 + 40.0 * u01(&rng);
        double T_lo = 0.2;

        for (int64_t step = 0; step < steps_per_thread; step++) {
            if (found) break;
            if (E == 0) { best_loc = 0; best_u_loc = 0; found = 1; break; }
            double temp = T_hi * pow(T_lo / T_hi, (double)step / (double)steps_per_thread);
            int io = (int)(splitmix64(&rng) % (uint64_t)M);
            int ii = (int)(splitmix64(&rng) % (uint64_t)(N - M));
            uint16_t xo = in_list[io], xi = out_list[ii];
            const uint8_t *rxo = res + (size_t)xo * (size_t)L_cnt;
            const uint8_t *rxi = res + (size_t)xi * (size_t)L_cnt;
            int64_t dE = 0;
            for (int L = 0; L < L_cnt; L++) {
                int ro = rxo[L], ri = rxi[L];
                if (ro != ri) {
                    const int16_t *dp = diff + L * 7;
                    dE += 2 * ((int64_t)dp[ri] - (int64_t)dp[ro] + 1);
                }
            }
            if (dE <= 0 || (-(double)dE / temp > -40.0 && u01(&rng) < exp(-(double)dE / temp))) {
                for (int L = 0; L < L_cnt; L++) {
                    int ro = rxo[L], ri = rxi[L];
                    if (ro != ri) { diff[L * 7 + ro]--; diff[L * 7 + ri]++; }
                }
                bits[xo >> 6] ^= (1ULL << (xo & 63));
                bits[xi >> 6] ^= (1ULL << (xi & 63));
                in_list[io] = xi; out_list[ii] = xo;
                E += dE;
                if (E < best_loc) {
                    best_loc = E;
                    int us = 0;
                    for (int L = 0; L < L_cnt; L++) {
                        for (int r = 0; r < 7; r++) if (diff[L * 7 + r] != 0) { us++; break; }
                    }
                    best_u_loc = us;
                }
            }
        }
        /* Drift check */
        int pc = 0;
        for (int w = 0; w < nwords; w++) pc += __builtin_popcountll(bits[w]);
        for (int i = 0; i < L_cnt * 7; i++) diff[i] = (int16_t)(-tgt);
        for (int w = 0; w < nwords; w++) {
            uint64_t m = bits[w];
            while (m) {
                int b = __builtin_ctzll(m); int x = (w << 6) + b; m &= m - 1ULL;
                const uint8_t *rx = res + (size_t)x * (size_t)L_cnt;
                for (int L = 0; L < L_cnt; L++) diff[L * 7 + rx[L]]++;
            }
        }
        int64_t Ec = 0;
        for (int i = 0; i < L_cnt * 7; i++) Ec += (int64_t)diff[i] * (int64_t)diff[i];
        int my_d = (pc != M || Ec != E) ? 1 : 0;

        #pragma omp critical
        {
            if (my_d) g_drift = 1;
            if (best_loc == 0) g_hits++;
            if (best_loc < g_best_E) { g_best_E = best_loc; g_best_unsat = best_u_loc; }
        }
        free(bits); free(in_list); free(out_list); free(perm); free(diff);
    }
    *best_E_out = g_best_E;
    *best_unsat_out = g_best_unsat;
    *hits_zero_out = g_hits;
    *drift_out = g_drift;
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "lib_m67b.c"
    so_path = HERE / "lib_m67b.so"
    c_path.write_text(C_M67B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.run_gal_pgd_multistart.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.run_gal_pgd_multistart.restype = None
    lib.run_c7n5_line_sa.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint16), ctypes.c_int,
        ctypes.c_int, ctypes.c_int64, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.run_c7n5_line_sa.restype = None
    return lib


def lee_val(x: int, q: int) -> int:
    return x if x <= q // 2 else q - x


def is_gal_bad(xi: tuple[int, ...], q: int) -> bool:
    rm = q // 2
    for a in range(1, q):
        if all(lee_val((a * c) % q, q) < rm for c in xi):
            return True
    return False


def idx_to_coords(idx: int, q: int, n: int) -> tuple[int, ...]:
    out = [0] * n
    t = idx
    for j in range(n):
        out[j] = t % q
        t //= q
    return tuple(out)


def coords_to_idx(c: tuple[int, ...], q: int) -> int:
    v = 0
    mul = 1
    for x in c:
        v += (x % q) * mul
        mul *= q
    return v


def build_freq_data(q: int, n: int) -> dict:
    N = q ** n
    rm = q // 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    ck = [2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
    lk = [1.0 + u1 * ck[k] for k in range(q)]
    l0 = 1.0 + 2.0 * u1
    gal_bad = np.zeros(N, dtype=np.uint8)
    neg_idx = np.zeros(N, dtype=np.int32)
    w_W1 = np.zeros(N, dtype=np.float64)
    seen = set()
    rep_pts = []
    for idx in range(N):
        c = idx_to_coords(idx, q, n)
        neg_idx[idx] = coords_to_idx(tuple((-v) % q for v in c), q)
        if idx > 0:
            if is_gal_bad(c, q):
                gal_bad[idx] = 1
            lt = tuple(sorted(lee_val(v, q) for v in c))
            if lt not in seen:
                seen.add(lt)
                rep_pts.append(idx)
            if gal_bad[idx] == 0 and sum(1 for v in c if lee_val(v, q) == rm) == 1:
                prod = 1.0
                for v in c:
                    if lee_val(v, q) < rm:
                        prod *= lk[v]
                w_W1[idx] = prod
    return {
        "N": N, "q": q, "n": n, "u1": u1, "l0": l0, "lk": lk,
        "gal_bad": gal_bad, "neg_idx": neg_idx, "w_W1": w_W1,
        "rep_pts": np.array(rep_pts, dtype=np.int32),
    }


def eval_mu_and_gal(u: np.ndarray, fd: dict) -> dict:
    q, n = fd["q"], fd["n"]
    uh = np.fft.fftn(u.reshape((q,) * n, order="F")).reshape(-1, order="F")
    p2 = uh.real ** 2 + uh.imag ** 2
    gal_err = float(np.max(np.sqrt(p2[fd["gal_bad"] == 1])))
    W1 = float(np.sum(fd["w_W1"] * p2))
    mu = float(2.0 * fd["u1"] / fd["l0"] - W1 / (n * (fd["l0"] ** n)))
    return {
        "l2": float(np.sum(u * u)), "W1": W1, "mu": mu,
        "gal_err": gal_err, "min_u": float(np.min(u)), "sum_u": float(np.sum(u)),
    }


def make_base_subg(q: int, n: int) -> np.ndarray:
    N = q ** n
    u = np.zeros(N, dtype=np.float64)
    if q == 5 and n == 3:
        for idx in range(N):
            c = idx_to_coords(idx, 5, 3)
            if (c[1] + 2 * c[2]) % 5 == 0:
                u[idx] = 1.0 / 25.0
    elif q == 7 and n in (4, 5):
        sz = 49 * (7 ** (n - 3))
        for idx in range(N):
            c = idx_to_coords(idx, 7, n)
            if (c[0] + 2 * c[1] + 3 * c[2]) % 7 == 0:
                u[idx] = 1.0 / sz
    return u


def run_pgd(lib: ctypes.CDLL, name: str, fd: dict, obj_mode: int, use_z2: int, base_u: np.ndarray,
            n_starts: int, n_iters: int, max_dyk: int, seed: int) -> tuple[dict, np.ndarray]:
    N = fd["N"]
    w = np.ones(N, dtype=np.float64) if obj_mode == 0 else fd["w_W1"]
    bv = ctypes.c_double(0.0)
    bg = ctypes.c_double(0.0)
    bu = np.zeros(N, dtype=np.float64)
    t0 = time.perf_counter()
    lib.run_gal_pgd_multistart(
        N, fd["q"], fd["n"], obj_mode, use_z2,
        fd["gal_bad"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        fd["neg_idx"].ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        w.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        base_u.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        fd["rep_pts"].ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        len(fd["rep_pts"]), n_starts, 32, n_iters, max_dyk, seed,
        ctypes.byref(bv), ctypes.byref(bg), bu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    elapsed = time.perf_counter() - t0
    ev = eval_mu_and_gal(bu, fd)
    print(f"[{name}] l2={ev['l2']:.8f} W1={ev['W1']:.6f} mu={ev['mu']:.8f} gal={ev['gal_err']:.2e} min_u={ev['min_u']:.2e} t={elapsed:.2f}s", flush=True)
    return {"name": name, "use_z2": use_z2, "n_starts": n_starts, "elapsed_s": round(elapsed, 3), "eval": ev}, bu


def build_c7n5_bad_lines() -> tuple[list[tuple[int, ...]], np.ndarray]:
    N = 7 ** 5
    seen = set()
    lines = []
    for idx in range(1, N):
        c = idx_to_coords(idx, 7, 5)
        if not is_gal_bad(c, 7):
            continue
        inv = 1
        for x in c:
            if x != 0:
                inv = pow(x, 5, 7)
                break
        cl = tuple((inv * x) % 7 for x in c)
        if cl not in seen:
            seen.add(cl)
            lines.append(cl)
    lines.sort()
    L = len(lines)
    res = np.zeros((N, L), dtype=np.uint8)
    for idx in range(N):
        c = idx_to_coords(idx, 7, 5)
        for lid, xi in enumerate(lines):
            res[idx, lid] = (xi[0] * c[0] + xi[1] * c[1] + xi[2] * c[2] + xi[3] * c[3] + xi[4] * c[4]) % 7
    return lines, np.ascontiguousarray(res)


def main() -> None:
    t_all = time.perf_counter()
    ast_res = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_res}", flush=True)
    lib = compile_c99_lib()

    # 0. Mandatory Calibration Gate: C_5^3 unrestricted asymmetric
    f5 = build_freq_data(5, 3)
    b5 = make_base_subg(5, 3)
    cal5_l2, u5_l2 = run_pgd(lib, "cal_c5_3_asym_max_l2", f5, 0, 0, b5, 256, 600, 600, 67801)
    cal5_W1, _ = run_pgd(lib, "cal_c5_3_asym_max_W1", f5, 1, 0, b5, 256, 600, 600, 67802)
    cal_ok = (cal5_l2["eval"]["l2"] >= 0.046399) and (cal5_W1["eval"]["mu"] <= 0.184263)
    print(f"[CAL C5^3 ASYM] caught_29_625={cal5_l2['eval']['l2'] >= 0.046399} caught_mu={cal5_W1['eval']['mu'] <= 0.184263}", flush=True)

    # 1. Check 1: C_7^4 unrestricted asymmetric max ||u||_2^2 (256 starts)
    f4 = build_freq_data(7, 4)
    b4 = make_base_subg(7, 4)
    c4_l2, u4_l2 = run_pgd(lib, "c7_4_asym_max_l2", f4, 0, 0, b4, 256, 400, 400, 67811)
    beats_1_343 = c4_l2["eval"]["l2"] > (1.0 / 343.0) + 1e-6

    # 2. Check 2: C_7^5 calibrated min mu / max W_1 (64 Z_2 + 64 asymmetric)
    f5_7 = build_freq_data(7, 5)
    b5_7 = make_base_subg(7, 5)
    ev_hpv2 = eval_mu_and_gal(b5_7, f5_7)
    print(f"[C7^5 H^perp x V2] {ev_hpv2}", flush=True)
    c5_7_z2, u5_7_z2 = run_pgd(lib, "c7_5_z2_max_W1", f5_7, 1, 1, b5_7, 64, 160, 80, 67821)
    c5_7_as, u5_7_as = run_pgd(lib, "c7_5_asym_max_W1", f5_7, 1, 0, b5_7, 64, 160, 80, 67822)
    mu_hp = 2.0 * (f5_7["u1"] ** 3) / (1.0 + 2.0 * (f5_7["u1"] ** 3))
    beats_hpv2 = min(c5_7_z2["eval"]["mu"], c5_7_as["eval"]["mu"]) < ev_hpv2["mu"] - 1e-5
    beats_mu_hp = min(c5_7_z2["eval"]["mu"], c5_7_as["eval"]["mu"]) < mu_hp - 1e-5

    # 3. Check 3: C_7^5 binary M=490 bitwise SA on Galois-bad projective lines
    lines_75, res_75 = build_c7n5_bad_lines()
    L_75 = len(lines_75)
    print(f"[C7^5 Galois-bad projective lines] L={L_75}", flush=True)
    seed_hpv2 = np.array([i for i in range(7 ** 5) if b5_7[i] > 0], dtype=np.uint16)
    assert len(seed_hpv2) == 2401

    e_cal = ctypes.c_int64(0); u_cal = ctypes.c_int(0); h_cal = ctypes.c_int(0); d_cal = ctypes.c_int(0)
    t0 = time.perf_counter()
    lib.run_c7n5_line_sa(
        7 ** 5, 2401, L_75, res_75.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        1, seed_hpv2.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)), 50,
        32, 20_000, 67831, ctypes.byref(e_cal), ctypes.byref(u_cal), ctypes.byref(h_cal), ctypes.byref(d_cal),
    )
    t_cal = time.perf_counter() - t0
    assert d_cal.value == 0
    print(f"[cal_c7_5_M2401_pert50] E={e_cal.value} unsat={u_cal.value}/{L_75} hits0={h_cal.value}/32 t={t_cal:.2f}s", flush=True)

    dummy = np.zeros(1, dtype=np.uint16)
    e_490 = ctypes.c_int64(0); u_490 = ctypes.c_int(0); h_490 = ctypes.c_int(0); d_490 = ctypes.c_int(0)
    t0 = time.perf_counter()
    lib.run_c7n5_line_sa(
        7 ** 5, 490, L_75, res_75.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        0, dummy.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)), 0,
        32, 300_000, 67832, ctypes.byref(e_490), ctypes.byref(u_490), ctypes.byref(h_490), ctypes.byref(d_490),
    )
    t_490 = time.perf_counter() - t0
    assert d_490.value == 0
    print(f"[main_c7_5_M490_cold] E={e_490.value} unsat={u_490.value}/{L_75} hits0={h_490.value}/32 t={t_490:.2f}s", flush=True)

    out = {
        "campaign": "move67_67b_c7n5_galois_tombstone",
        "ast_check": ast_res,
        "cal_c5_3_asym": {
            "ok": bool(cal_ok),
            "max_l2": cal5_l2,
            "max_W1": cal5_W1,
            "u_l2": [round(float(x), 10) for x in u5_l2.tolist()],
        },
        "c7_4_asym_max_l2": {
            "run": c4_l2,
            "beats_1_343": bool(beats_1_343),
        },
        "c7_5_min_mu": {
            "mu_hp": mu_hp,
            "hp_x_V2": ev_hpv2,
            "z2": c5_7_z2,
            "asym": c5_7_as,
            "beats_hpv2": bool(beats_hpv2),
            "beats_mu_hp": bool(beats_mu_hp),
        },
        "c7_5_binary_lines": {
            "L_cnt": L_75,
            "cal_M2401_pert50": {"E_line": int(e_cal.value), "unsat": int(u_cal.value), "hits0": int(h_cal.value), "drift": int(d_cal.value), "elapsed_s": round(t_cal, 3)},
            "main_M490_cold": {"E_line": int(e_490.value), "unsat": int(u_490.value), "hits0": int(h_490.value), "drift": int(d_490.value), "elapsed_s": round(t_490, 3)},
        },
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    if beats_1_343:
        out["c7_4_asym_max_l2"]["u_best"] = [round(float(x), 10) for x in u4_l2.tolist()]
    if beats_hpv2:
        which = u5_7_z2 if c5_7_z2["eval"]["mu"] < c5_7_as["eval"]["mu"] else u5_7_as
        out["c7_5_min_mu"]["u_best"] = [round(float(x), 10) for x in which.tolist()]
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
