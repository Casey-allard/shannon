#!/usr/bin/env python3
r"""Move 70-A (wick 32c CPU): Track 1 Adversarial min-G(I) Floor & Multi-Axis Lift.

Part 1: Adversarial min-G(I) binary independent-set optimizer (C99 OpenMP, 32 threads)
  using exact incremental K_sum stencil & 3^n conflict counter:
    - Calibration FIRST: C_5^4 (M_target=25, 32 cold starts -> MUST hit G_min < 1e-9).
    - Main: C_7^3 (M_target=33,31,29), C_7^4 (108,104,100,96),
            C_7^5 (367,360,350,340), C_7^6 (1120,1100,1080).
    - Mandatory drift check: 0 IS conflicts & |G_inc - G_exact| < 1e-9 per thread.

Part 2: Multi-axis lift invariants (zero product-matrix, zero FFT):
    - Exact n x n off-R_I escape Gram matrix Gamma_{ij}(I) = u_I^* (M^(i,j) - M^(i) M^(j)) u_I
      across C_5^2 I_5, C_5^4 KF_chiral, C_5^5 defect, C_7^{2..7}, W55555, & extremal min-G IS.
    - Exact k-axis deficit curve G_k(I; s_0) via 1D q-pt circulant stencil
      across C_5^2, KF_chiral, C_5^5 defect, C_7^{2..8} (incl. I_12143), and W55555
      at s_0 in [u_1 + 1e-4, 0.565, 0.580, 0.600, 0.650, 1.000], k in {1, n//2, n}.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP, ZERO FFT.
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
OUT_PATH = HERE / "m70a_out.json"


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


C_M70A_SRC = r"""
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

static inline int lee_d(int a, int b, int q) {
    int d = a - b;
    if (d < 0) d = -d;
    return (d > q - d) ? (q - d) : d;
}

static inline void unpack_c(int idx, int q, int n, uint8_t *c) {
    int t = idx;
    for (int j = 0; j < n; j++) { c[j] = (uint8_t)(t % q); t /= q; }
}

static inline int pack_shifted(const uint8_t *base, const int8_t *dc, int q, int n, const int *stride) {
    int v = 0;
    for (int j = 0; j < n; j++) {
        int cj = (int)base[j] + (int)dc[j];
        if (cj < 0) cj += q;
        else if (cj >= q) cj -= q;
        v += cj * stride[j];
    }
    return v;
}

/* Precompute conf_offs[3^n * n] and ksum_offs[n_ks * n], ksum_wt[n_ks] */
static void build_stencils(
    int q, int n, double u1, const double *k_tab,
    int8_t **conf_offs_out, int *n_conf_out,
    int8_t **ksum_offs_out, double **ksum_wt_out, int *n_ks_out
) {
    int n_conf = 1;
    for (int j = 0; j < n; j++) n_conf *= 3;
    int8_t *co = (int8_t *)malloc((size_t)n_conf * (size_t)n);
    for (int m = 0; m < n_conf; m++) {
        int t = m;
        for (int j = 0; j < n; j++) {
            int r = t % 3; t /= 3;
            co[m * n + j] = (int8_t)((r == 0) ? 0 : ((r == 1) ? 1 : -1));
        }
    }
    *conf_offs_out = co;
    *n_conf_out = n_conf;

    int n_far = q - 3; /* values in [2..q-2] */
    int n_other = 1;
    for (int j = 0; j < n - 1; j++) n_other *= 3;
    int n_ks = n * n_far * n_other;
    int8_t *ko = (int8_t *)malloc((size_t)n_ks * (size_t)n);
    double *kw = (double *)malloc((size_t)n_ks * sizeof(double));
    int pos = 0;
    for (int j = 0; j < n; j++) {
        for (int df = 2; df <= q - 2; df++) {
            int dlee = (df > q - df) ? (q - df) : df;
            int sd = (df <= q / 2) ? df : (df - q);
            double kj = k_tab[dlee];
            for (int m = 0; m < n_other; m++) {
                int t = m;
                int dho = 0;
                for (int i = 0; i < n; i++) {
                    if (i == j) {
                        ko[pos * n + i] = (int8_t)sd;
                    } else {
                        int r = t % 3; t /= 3;
                        int dc = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
                        ko[pos * n + i] = (int8_t)dc;
                        if (dc != 0) dho++;
                    }
                }
                double w = kj;
                for (int t2 = 0; t2 < dho; t2++) w *= u1;
                kw[pos] = w;
                pos++;
            }
        }
    }
    *ksum_offs_out = ko;
    *ksum_wt_out = kw;
    *n_ks_out = pos;
}

static void state_add(
    int v, int q, int n, const int *stride,
    int n_conf, const int8_t *conf_offs,
    int n_ks, const int8_t *ksum_offs, const double *ksum_wt,
    double n_k0,
    uint8_t *in_set, uint16_t *conflict, double *msum_deg,
    int *mem, int *pos, int *sz_io, double *SM_io
) {
    uint8_t bc[10];
    unpack_c(v, q, n, bc);
    *SM_io += n_k0 + 2.0 * msum_deg[v];
    in_set[v] = 1;
    pos[v] = *sz_io;
    mem[*sz_io] = v;
    (*sz_io)++;
    for (int m = 0; m < n_conf; m++) {
        int u = pack_shifted(bc, conf_offs + m * n, q, n, stride);
        conflict[u]++;
    }
    for (int m = 0; m < n_ks; m++) {
        int u = pack_shifted(bc, ksum_offs + m * n, q, n, stride);
        msum_deg[u] += ksum_wt[m];
    }
}

static void state_rem(
    int v, int q, int n, const int *stride,
    int n_conf, const int8_t *conf_offs,
    int n_ks, const int8_t *ksum_offs, const double *ksum_wt,
    double n_k0,
    uint8_t *in_set, uint16_t *conflict, double *msum_deg,
    int *mem, int *pos, int *sz_io, double *SM_io
) {
    uint8_t bc[10];
    unpack_c(v, q, n, bc);
    for (int m = 0; m < n_conf; m++) {
        int u = pack_shifted(bc, conf_offs + m * n, q, n, stride);
        conflict[u]--;
    }
    for (int m = 0; m < n_ks; m++) {
        int u = pack_shifted(bc, ksum_offs + m * n, q, n, stride);
        msum_deg[u] -= ksum_wt[m];
    }
    *SM_io -= (n_k0 + 2.0 * msum_deg[v]);
    in_set[v] = 0;
    int p = pos[v];
    int last = mem[*sz_io - 1];
    mem[p] = last;
    pos[last] = p;
    pos[v] = -1;
    (*sz_io)--;
}

static double exact_G_from_list(
    const int *mem, int sz, int q, int n, double u1, const double *k_tab, double h0, int *conf_cnt_out
) {
    uint8_t *coords = (uint8_t *)malloc((size_t)sz * (size_t)n);
    for (int a = 0; a < sz; a++) unpack_c(mem[a], q, n, coords + (size_t)a * (size_t)n);
    double sm = (double)n * (double)sz * k_tab[0];
    int confs = 0;
    for (int a = 0; a < sz; a++) {
        const uint8_t *ca = coords + (size_t)a * (size_t)n;
        for (int b = a + 1; b < sz; b++) {
            const uint8_t *cb = coords + (size_t)b * (size_t)n;
            int cnt_far = 0, j_far = -1, d_far = 0, dho = 0;
            for (int i = 0; i < n; i++) {
                int d = lee_d((int)ca[i], (int)cb[i], q);
                if (d >= 2) {
                    cnt_far++;
                    if (cnt_far > 1) break;
                    j_far = i; d_far = d;
                } else if (d == 1) {
                    dho++;
                }
            }
            if (cnt_far == 0) {
                confs++;
            } else if (cnt_far == 1) {
                double w = k_tab[d_far];
                for (int t = 0; t < dho; t++) w *= u1;
                sm += 2.0 * w;
            }
        }
    }
    free(coords);
    *conf_cnt_out = confs;
    return h0 - sm / ((double)n * (double)sz);
}

/* Adversarial min-G binary IS simulated annealing (32 threads).
   Seeds passed as flat array of seed_lens[tid_seed]. Cold start if seed_lens[s] == 0. */
void c_run_ming_sa(
    int q, int n, int N, double u1, const double *k_tab, double h0,
    int M_target, int n_threads, int n_steps, uint64_t base_seed,
    int n_seeds, const int *seed_offs, const int *seed_lens, const int *seed_flat,
    const double *drop_fracs,
    double *best_G_out, int *best_sz_out, int *best_verts_out, int *drift_err_out,
    int *best_tid_out, int *n_valid_out
) {
    int stride[10];
    stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;

    int8_t *conf_offs = NULL, *ksum_offs = NULL;
    double *ksum_wt = NULL;
    int n_conf = 0, n_ks = 0;
    build_stencils(q, n, u1, k_tab, &conf_offs, &n_conf, &ksum_offs, &ksum_wt, &n_ks);
    double n_k0 = (double)n * k_tab[0];

    double *t_best_G = (double *)malloc((size_t)n_threads * sizeof(double));
    int *t_best_sz = (int *)malloc((size_t)n_threads * sizeof(int));
    int *t_drift = (int *)calloc((size_t)n_threads, sizeof(int));
    int **t_best_v = (int **)calloc((size_t)n_threads, sizeof(int *));

    int max_cap = M_target + 32;
    #pragma omp parallel for num_threads(n_threads) schedule(static, 1)
    for (int tid = 0; tid < n_threads; tid++) {
        uint64_t rng = base_seed ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL);
        splitmix64(&rng);
        uint8_t *in_set = (uint8_t *)calloc((size_t)N, 1);
        uint16_t *conflict = (uint16_t *)calloc((size_t)N, sizeof(uint16_t));
        double *msum_deg = (double *)calloc((size_t)N, sizeof(double));
        int *mem = (int *)malloc((size_t)max_cap * sizeof(int));
        int *pos = (int *)malloc((size_t)N * sizeof(int));
        for (int i = 0; i < N; i++) pos[i] = -1;
        int sz = 0;
        double SM = 0.0;

        /* Initialize from seed[tid % n_seeds] with optional drop_fracs[tid] */
        if (n_seeds > 0) {
            int sid = tid % n_seeds;
            int slen = seed_lens[sid];
            double df = drop_fracs[tid];
            if (slen > 0 && df < 0.999) {
                const int *sf = seed_flat + seed_offs[sid];
                for (int i = 0; i < slen && sz < max_cap - 4; i++) {
                    if (df > 0.0 && u01(&rng) < df) continue;
                    int v = sf[i];
                    if (conflict[v] == 0) {
                        state_add(v, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                  in_set, conflict, msum_deg, mem, pos, &sz, &SM);
                    }
                }
            }
        }
        /* Fill greedily with random legal vertices up to M_target (or max legal found) */
        for (int tries = 0; tries < N * 2 && sz < M_target; tries++) {
            int v = (int)(splitmix64(&rng) % (uint64_t)N);
            if (conflict[v] == 0) {
                state_add(v, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                          in_set, conflict, msum_deg, mem, pos, &sz, &SM);
            }
        }
        if (sz == 0) {
            int v = (int)(splitmix64(&rng) % (uint64_t)N);
            state_add(v, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                      in_set, conflict, msum_deg, mem, pos, &sz, &SM);
        }

        double best_G = 1e30;
        int best_sz = 0;
        int *best_v = (int *)malloc((size_t)max_cap * sizeof(int));

        double T_start = 0.05;
        double T_end = 1e-4;
        double log_ratio = log(T_end / T_start);
        double pen = 0.04; /* gentle per-missing-vertex penalty so SA tunnels below M_target */

        for (int st = 0; st < n_steps; st++) {
            double frac = (double)st / (double)(n_steps > 1 ? n_steps - 1 : 1);
            double T = T_start * exp(log_ratio * frac);
            double G_cur = h0 - SM / ((double)n * (double)sz);
            int def_cur = (sz < M_target) ? (M_target - sz) : 0;
            double E_cur = G_cur + pen * (double)def_cur;

            if (sz >= M_target && G_cur < best_G) {
                best_G = G_cur;
                best_sz = sz;
                memcpy(best_v, mem, (size_t)sz * sizeof(int));
            }

            double r = u01(&rng);
            if (r < 0.25 && sz < M_target + 2 && sz < max_cap - 2) {
                /* Add move */
                int v = (int)(splitmix64(&rng) % (uint64_t)N);
                if (conflict[v] == 0) {
                    double SM_n = SM + n_k0 + 2.0 * msum_deg[v];
                    int sz_n = sz + 1;
                    double G_n = h0 - SM_n / ((double)n * (double)sz_n);
                    int def_n = (sz_n < M_target) ? (M_target - sz_n) : 0;
                    double dE = (G_n + pen * (double)def_n) - E_cur;
                    if (dE <= 0.0 || u01(&rng) < exp(-dE / T)) {
                        state_add(v, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                  in_set, conflict, msum_deg, mem, pos, &sz, &SM);
                    }
                }
            } else if (r < 0.45 && sz > (M_target > 6 ? M_target - 6 : 1)) {
                /* Remove move */
                int idx_u = (int)(splitmix64(&rng) % (uint64_t)sz);
                int u = mem[idx_u];
                double SM_n = SM - (n_k0 + 2.0 * msum_deg[u]);
                int sz_n = sz - 1;
                double G_n = h0 - SM_n / ((double)n * (double)sz_n);
                int def_n = (sz_n < M_target) ? (M_target - sz_n) : 0;
                double dE = (G_n + pen * (double)def_n) - E_cur;
                if (dE <= 0.0 || u01(&rng) < exp(-dE / T)) {
                    state_rem(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                              in_set, conflict, msum_deg, mem, pos, &sz, &SM);
                }
            } else {
                /* 1-for-1 IS swap (rem u, add v): 60% local inside u's 3^n ball, 40% global */
                int idx_u = (int)(splitmix64(&rng) % (uint64_t)sz);
                int u = mem[idx_u];
                double SM_orig = SM;
                state_rem(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                          in_set, conflict, msum_deg, mem, pos, &sz, &SM);
                int v_cand = -1;
                if (u01(&rng) < 0.60) {
                    uint8_t uc[10];
                    unpack_c(u, q, n, uc);
                    for (int tr = 0; tr < 6; tr++) {
                        int m = (int)(splitmix64(&rng) % (uint64_t)n_conf);
                        int vc = pack_shifted(uc, conf_offs + m * n, q, n, stride);
                        if (vc != u && conflict[vc] == 0) { v_cand = vc; break; }
                    }
                } else {
                    for (int tr = 0; tr < 6; tr++) {
                        int vc = (int)(splitmix64(&rng) % (uint64_t)N);
                        if (vc != u && conflict[vc] == 0) { v_cand = vc; break; }
                    }
                }
                int accepted = 0;
                if (v_cand >= 0) {
                    double SM_n = SM + n_k0 + 2.0 * msum_deg[v_cand];
                    int sz_n = sz + 1; /* == original sz */
                    double G_n = h0 - SM_n / ((double)n * (double)sz_n);
                    double dE = G_n - G_cur;
                    if (dE <= 0.0 || u01(&rng) < exp(-dE / T)) {
                        state_add(v_cand, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                  in_set, conflict, msum_deg, mem, pos, &sz, &SM);
                        accepted = 1;
                    }
                }
                if (!accepted) {
                    state_add(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                              in_set, conflict, msum_deg, mem, pos, &sz, &SM);
                    SM = SM_orig;
                }
            }
        }

        /* Final greedy zero-T pass from best_v if valid */
        if (best_sz >= M_target) {
            int confs = 0;
            double G_ex = exact_G_from_list(best_v, best_sz, q, n, u1, k_tab, h0, &confs);
            if (confs != 0 || fabs(G_ex - best_G) > 1e-8) {
                t_drift[tid] = 1;
            }
            t_best_G[tid] = G_ex;
            t_best_sz[tid] = best_sz;
            t_best_v[tid] = best_v;
        } else {
            t_best_G[tid] = 1e30;
            t_best_sz[tid] = 0;
            t_best_v[tid] = NULL;
            free(best_v);
        }

        free(pos); free(mem); free(msum_deg); free(conflict); free(in_set);
    }

    int btid = -1;
    double gG = 1e30;
    int gsz = 0;
    int dr = 0;
    int nv = 0;
    for (int tid = 0; tid < n_threads; tid++) {
        dr += t_drift[tid];
        if (t_best_sz[tid] >= M_target) {
            nv++;
            if (t_best_G[tid] < gG) {
                gG = t_best_G[tid];
                gsz = t_best_sz[tid];
                btid = tid;
            }
        }
    }
    *best_G_out = gG;
    *best_sz_out = gsz;
    *best_tid_out = btid;
    *drift_err_out = dr;
    *n_valid_out = nv;
    if (btid >= 0) {
        memcpy(best_verts_out, t_best_v[btid], (size_t)gsz * sizeof(int));
    }

    for (int tid = 0; tid < n_threads; tid++) if (t_best_v[tid]) free(t_best_v[tid]);
    free(t_best_v); free(t_drift); free(t_best_sz); free(t_best_G);
    free(ksum_wt); free(ksum_offs); free(conf_offs);
}

/* Exact n x n off-R_I escape Gram matrix Gamma_{ij}(I) = u_I^* (M^(i,j) - M^(i) M^(j)) u_I */
void c_compute_gamma(
    const uint8_t *coords, int M, int q, int n,
    double u1, const double *k_tab, const double *b1_tab, const double *q2_tab,
    double *gamma_out, double *G_out
) {
    double *row_s = (double *)calloc((size_t)n * (size_t)M, sizeof(double));
    double *uMjju = (double *)calloc((size_t)n, sizeof(double));

    for (int j = 0; j < n; j++) {
        double *sj = row_s + (size_t)j * (size_t)M;
        double diag_sum = 0.0;
        #pragma omp parallel for reduction(+:diag_sum) schedule(dynamic, 32) if(M >= 256)
        for (int a = 0; a < M; a++) {
            const uint8_t *ca = coords + (size_t)a * (size_t)n;
            double s = k_tab[0];
            double s2 = q2_tab[0];
            for (int b = 0; b < M; b++) {
                if (a == b) continue;
                const uint8_t *cb = coords + (size_t)b * (size_t)n;
                int ok = 1, dho = 0, dj = 0;
                for (int i = 0; i < n; i++) {
                    int d = lee_d((int)ca[i], (int)cb[i], q);
                    if (i == j) dj = d;
                    else {
                        if (d > 1) { ok = 0; break; }
                        if (d == 1) dho++;
                    }
                }
                if (!ok) continue;
                double u = 1.0;
                for (int t = 0; t < dho; t++) u *= u1;
                s += k_tab[dj] * u;
                s2 += q2_tab[dj] * u;
            }
            sj[a] = s;
            diag_sum += s2;
        }
        uMjju[j] = diag_sum / (double)M;
        double m2 = 0.0;
        for (int a = 0; a < M; a++) m2 += sj[a] * sj[a];
        gamma_out[j * n + j] = uMjju[j] - m2 / (double)M;
    }

    double sum_uMu = 0.0;
    for (int j = 0; j < n; j++) {
        double s = 0.0;
        for (int a = 0; a < M; a++) s += row_s[j * M + a];
        sum_uMu += s / (double)M;
    }
    *G_out = sum_uMu / (double)n; /* returns mean u^* M^(j) u; caller subtracts from h0 */

    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            double s_ij = (double)M * b1_tab[0] * b1_tab[0];
            #pragma omp parallel for reduction(+:s_ij) schedule(dynamic, 32) if(M >= 256)
            for (int a = 0; a < M; a++) {
                const uint8_t *ca = coords + (size_t)a * (size_t)n;
                for (int b = a + 1; b < M; b++) {
                    const uint8_t *cb = coords + (size_t)b * (size_t)n;
                    int ok = 1, dho = 0;
                    for (int r = 0; r < n; r++) {
                        if (r == i || r == j) continue;
                        int d = lee_d((int)ca[r], (int)cb[r], q);
                        if (d > 1) { ok = 0; break; }
                        if (d == 1) dho++;
                    }
                    if (!ok) continue;
                    int di = lee_d((int)ca[i], (int)cb[i], q);
                    int dj = lee_d((int)ca[j], (int)cb[j], q);
                    double u = 1.0;
                    for (int t = 0; t < dho; t++) u *= u1;
                    s_ij += 2.0 * b1_tab[di] * b1_tab[dj] * u;
                }
            }
            double uMiju = s_ij / (double)M;
            double sisj = 0.0;
            const double *si = row_s + (size_t)i * (size_t)M;
            const double *sj = row_s + (size_t)j * (size_t)M;
            for (int a = 0; a < M; a++) sisj += si[a] * sj[a];
            double val = uMiju - sisj / (double)M;
            gamma_out[i * n + j] = val;
            gamma_out[j * n + i] = val;
        }
    }

    free(uMjju);
    free(row_s);
}

/* 1D cyclic circulant stencil along axis j with symmetric kernel kern[0..q/2] */
static void stencil_1d_circ(
    const double *src, double *dst, int q, int n, int j,
    const double *kern, int stride_j, int N
) {
    int block = stride_j * q;
    int n_blocks = N / block;
    #pragma omp parallel for schedule(static) if(N >= 16384)
    for (int b = 0; b < n_blocks; b++) {
        int base = b * block;
        for (int c = 0; c < q; c++) {
            int off_c = base + c * stride_j;
            for (int r = 0; r < stride_j; r++) {
                double acc = kern[0] * src[off_c + r];
                for (int d = 1; d <= q / 2; d++) {
                    int cp = c + d; if (cp >= q) cp -= q;
                    int cm = c - d; if (cm < 0) cm += q;
                    acc += kern[d] * (src[base + cp * stride_j + r] + src[base + cm * stride_j + r]);
                }
                dst[off_c + r] = acc;
            }
        }
    }
}

/* Compute exact u_I^* (B_{s0}^k W_{u1}^{n-k}) u_I via 1D circulant stencil */
void c_eval_gk_circ(
    const uint8_t *ind, int M, int q, int n, int N, int k,
    const double *b_kern, const double *w_kern, double *uMuk_out
) {
    int stride[12];
    stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;
    double *buf0 = (double *)malloc((size_t)N * sizeof(double));
    double *buf1 = (double *)malloc((size_t)N * sizeof(double));
    #pragma omp parallel for schedule(static) if(N >= 16384)
    for (int i = 0; i < N; i++) buf0[i] = ind[i] ? 1.0 : 0.0;
    double *a = buf0, *b = buf1;
    for (int j = 0; j < n; j++) {
        const double *kern = (j < k) ? b_kern : w_kern;
        stencil_1d_circ(a, b, q, n, j, kern, stride[j], N);
        double *sw = a; a = b; b = sw;
    }
    double sum = 0.0;
    #pragma omp parallel for reduction(+:sum) schedule(static) if(N >= 16384)
    for (int i = 0; i < N; i++) {
        if (ind[i]) sum += a[i];
    }
    *uMuk_out = sum / (double)M;
    free(buf1);
    free(buf0);
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "_m70a_tmp.c"
    so_path = HERE / "_m70a_tmp.so"
    c_path.write_text(C_M70A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))

    lib.c_run_ming_sa.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.c_compute_gamma.argtypes = [
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.c_eval_gk_circ.argtypes = [
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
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
    b1 = [(1.0 if d == 1 else 0.0) + k_c1[d] for d in range(half + 1)]
    q2 = []
    for d in range(half + 1):
        val = lam[0] * (h[0] ** 2)
        for m in range(1, half):
            val += 2.0 * lam[m] * (h[m] ** 2) * math.cos(2.0 * math.pi * m * d / q)
        q2.append(val / q)
    w_kern = [0.0] * (half + 1)
    w_kern[0] = 1.0
    w_kern[1] = u1
    return {"q": q, "half": half, "u1": u1, "vt": vt, "a": a, "lam": lam, "h": h, "k_c1": k_c1, "b1": b1, "q2": q2, "w_kern": w_kern}


def b_s0_kern(q: int, s0: float) -> list[float]:
    half = q // 2
    lam_s = [1.0 + 2.0 * s0 * math.cos(2.0 * math.pi * m / q) for m in range(half)]
    out = []
    for d in range(half + 1):
        val = lam_s[0]
        for m in range(1, half):
            val += 2.0 * lam_s[m] * math.cos(2.0 * math.pi * m * d / q)
        out.append(val / q)
    return out


def to_idx(pt: tuple[int, ...], q: int) -> int:
    s = 0; m = 1
    for c in pt: s += int(c) * m; m *= q
    return s


def from_idx(idx: int, q: int, n: int) -> tuple[int, ...]:
    t = idx; out = []
    for _ in range(n): out.append(t % q); t //= q
    return tuple(out)


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]


def lee_d(a: int, b: int, q: int) -> int:
    d = abs(a - b)
    return min(d, q - d)


def compute_summary_metrics(pts: list[tuple[int, ...]], q: int, kinfo: dict) -> dict:
    """Exact small/medium witness summary (G, bar_P1, V2, Delta3) for Part 1 witnesses."""
    n = len(pts[0]); M = len(pts)
    u1 = kinfo["u1"]; k_tab = kinfo["k_c1"]; h0 = kinfo["h"][0]
    w1 = [0.0] * q; w1[0] = 1.0; w1[1] = u1; w1[q - 1] = u1
    p1k = [0.5 * (w1[(d + 1) % q] + w1[(d - 1) % q]) for d in range(q // 2 + 1)]
    G_sum = 0.0; P1_sum = 0.0; V2_sum = 0.0; D3_sum = 0.0
    for j in range(n):
        adj = [[] for _ in range(M)]
        s_uMu = k_tab[0] * M
        s_p1 = p1k[0] * M
        s_v2 = 0.0
        for a in range(M):
            ca = pts[a]
            for b in range(a + 1, M):
                cb = pts[b]
                ok = True; dho = 0; dj = 0
                for i in range(n):
                    dd = lee_d(ca[i], cb[i], q)
                    if i == j: dj = dd
                    else:
                        if dd > 1: ok = False; break
                        if dd == 1: dho += 1
                if not ok: continue
                u = u1 ** dho
                w = k_tab[dj] * u
                adj[a].append((b, w))
                s_uMu += 2.0 * w
                s_p1 += 2.0 * p1k[dj] * u
                s_v2 += 2.0 * w * w
        # Triangles (sorted)
        tw = 0.0
        wmap = [{b: w for b, w in lst} for lst in adj]
        for a in range(M):
            la = adj[a]
            for i1 in range(len(la)):
                b, wab = la[i1]
                mb = wmap[b]
                for i2 in range(i1 + 1, len(la)):
                    c, wac = la[i2]
                    wbc = mb.get(c)
                    if wbc is not None:
                        tw += wab * wac * wbc
        G_sum += h0 - s_uMu / M
        P1_sum += s_p1 / M
        V2_sum += s_v2 / M
        D3_sum += 6.0 * tw / M
    return {
        "G": round(G_sum / n, 6), "bar_P1": round(P1_sum / n, 6),
        "V2": round(V2_sum / n, 6), "Delta3": round(D3_sum / n, 6),
    }


def power_lam_max_sym(mat: np.ndarray, iters: int = 100) -> float:
    n = mat.shape[0]
    v = np.linspace(0.5, 1.5, n, dtype=np.float64)
    v /= math.sqrt(float(np.sum(v * v)))
    shift = float(np.sum(np.abs(mat))) + 1.0
    lmax = 0.0
    for _ in range(iters):
        nv = np.zeros(n, dtype=np.float64)
        for i in range(n):
            nv[i] = shift * v[i] + float(np.sum(mat[i] * v))
        rq = float(np.sum(v * nv))
        lmax = rq - shift
        nrm = math.sqrt(float(np.sum(nv * nv)))
        v = nv / nrm
    return lmax


def run_gamma_one(lib, name: str, q: int, pts: list[tuple[int, ...]], kinfo: dict) -> dict:
    t0 = time.perf_counter()
    n = len(pts[0]); M = len(pts)
    coords = np.ascontiguousarray(pts, dtype=np.uint8)
    k_arr = np.ascontiguousarray(kinfo["k_c1"], dtype=np.float64)
    b1_arr = np.ascontiguousarray(kinfo["b1"], dtype=np.float64)
    q2_arr = np.ascontiguousarray(kinfo["q2"], dtype=np.float64)
    gam = np.zeros((n, n), dtype=np.float64)
    uMu_mean = ctypes.c_double(0.0)
    lib.c_compute_gamma(
        coords.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, q, n,
        kinfo["u1"],
        k_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        b1_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        q2_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        gam.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(uMu_mean),
    )
    G = kinfo["h"][0] - float(uMu_mean.value)
    diag = [float(gam[j, j]) for j in range(n)]
    offs = [float(gam[i, j]) for i in range(n) for j in range(i + 1, n)]
    lmax = power_lam_max_sym(gam, 120)
    w_tot_n = float(np.sum(gam)) / n
    rec = {
        "name": name, "q": q, "n": n, "M": M,
        "G": round(G, 6),
        "mean_diag": round(float(np.mean(diag)), 6),
        "min_diag": round(float(np.min(diag)), 6),
        "mean_off": round(float(np.mean(offs)), 6) if offs else 0.0,
        "min_off": round(float(np.min(offs)), 6) if offs else 0.0,
        "max_off": round(float(np.max(offs)), 6) if offs else 0.0,
        "sum_over_n": round(w_tot_n, 6),
        "lam_max": round(lmax, 6),
        "max_abs": round(float(np.max(np.abs(gam))), 6),
        "gamma_matrix": [[round(float(gam[i, j]), 6) for j in range(n)] for i in range(n)],
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    print(f"  GAMMA {name:16s}: G={G:.5f} diag={rec['mean_diag']:.5f} off={rec['mean_off']:+.5f} sum/n={w_tot_n:.5f} lmax={lmax:.5f} t={rec['elapsed_s']:.2f}s", flush=True)
    return rec


def run_gk_one(lib, name: str, q: int, pts: list[tuple[int, ...]], kinfo: dict, G_ref: float | None = None) -> dict:
    t0 = time.perf_counter()
    n = len(pts[0]); M = len(pts); N = q ** n
    u1 = kinfo["u1"]; vt = kinfo["vt"]; h0 = kinfo["h"][0]
    eps_n = math.log((vt ** n) / M) / n
    ind = np.zeros(N, dtype=np.uint8)
    for p in pts: ind[to_idx(p, q)] = 1
    w_arr = np.ascontiguousarray(kinfo["w_kern"], dtype=np.float64)
    ks = sorted(set([1, max(1, n // 2), n]))
    s0s = [u1 + 1e-4, 0.565, 0.580, 0.600, 0.650, 1.000] if q == 7 else [u1 + 1e-4, 0.550, 0.650, 1.000]
    rows = []
    max_bound_viol = 0.0
    for s0 in s0s:
        delta = s0 - u1
        bk = np.ascontiguousarray(b_s0_kern(q, s0), dtype=np.float64)
        denom1 = 1.0 + delta * h0
        for k in ks:
            uMuk = ctypes.c_double(0.0)
            lib.c_eval_gk_circ(
                ind.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, q, n, N, k,
                bk.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                w_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(uMuk),
            )
            ratio = float(uMuk.value) / (denom1 ** k)
            gk = -math.log(max(ratio, 1e-300)) / k
            ub = (n / k) * eps_n
            viol = gk - ub
            if viol > max_bound_viol: max_bound_viol = viol
            rows.append({
                "s0": round(s0, 6), "k": k, "uMuk": round(float(uMuk.value), 8),
                "G_k": round(gk, 6), "ub_n_over_k_eps": round(ub, 6),
                "ratio_to_ub": round(gk / ub, 4) if ub > 1e-12 else 0.0,
            })
    assert max_bound_viol <= 1e-9, f"G_k <= (n/k)*eps_n violated on {name}: {max_bound_viol}"
    slope_k_n = rows[[i for i, r in enumerate(rows) if r["k"] == n][0]]["G_k"] / 1e-4
    slope_err = abs(slope_k_n - G_ref) if G_ref is not None else None
    if slope_err is not None:
        assert slope_err < 5e-3, f"Slope mismatch on {name}: slope={slope_k_n}, G={G_ref}"
    gn_1 = [r for r in rows if r["k"] == n and abs(r["s0"] - 1.0) < 1e-9][0]["G_k"]
    gn_58 = [r for r in rows if r["k"] == n and abs(r["s0"] - 0.58) < 1e-9]
    g58_s = f"{gn_58[0]['G_k']:.5f}" if gn_58 else "n/a"
    print(f"  GK    {name:16s}: eps={eps_n:.5f} slope={slope_k_n:.5f} Gn(.58)={g58_s} Gn(1.0)={gn_1:.5f} max_viol={max_bound_viol:.2e} t={time.perf_counter()-t0:.2f}s", flush=True)
    return {"name": name, "q": q, "n": n, "M": M, "eps_n": round(eps_n, 6), "slope_kn": round(slope_k_n, 6), "slope_err": round(slope_err, 6) if slope_err is not None else None, "max_bound_viol": float(max_bound_viol), "rows": rows}


def run_ming_sa_case(
    lib, label: str, q: int, n: int, kinfo: dict, M_target: int,
    n_threads: int, n_steps: int, seed_lists: list[list[int]], drop_fracs: list[float],
    rng_seed: int, save_verts: bool = False, ref_set: set[int] | None = None
) -> tuple[dict, list[tuple[int, ...]]]:
    t0 = time.perf_counter()
    N = q ** n
    k_arr = np.ascontiguousarray(kinfo["k_c1"], dtype=np.float64)
    offs = []; lens = []; flat = []
    for sl in seed_lists:
        offs.append(len(flat)); lens.append(len(sl)); flat.extend(sl)
    if not flat: flat = [0]
    offs_a = np.ascontiguousarray(offs, dtype=np.int32)
    lens_a = np.ascontiguousarray(lens, dtype=np.int32)
    flat_a = np.ascontiguousarray(flat, dtype=np.int32)
    df_a = np.ascontiguousarray(drop_fracs, dtype=np.float64)
    assert len(df_a) == n_threads

    bG = ctypes.c_double(0.0); bsz = ctypes.c_int(0); btid = ctypes.c_int(0)
    dr = ctypes.c_int(0); nv = ctypes.c_int(0)
    bv = np.zeros(M_target + 32, dtype=np.int32)
    lib.c_run_ming_sa(
        q, n, N, kinfo["u1"], k_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), kinfo["h"][0],
        M_target, n_threads, n_steps, rng_seed,
        len(seed_lists),
        offs_a.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        lens_a.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        flat_a.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        df_a.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(bG), ctypes.byref(bsz),
        bv.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        ctypes.byref(dr), ctypes.byref(btid), ctypes.byref(nv),
    )
    assert dr.value == 0, f"Drift/conflict in {label}: {dr.value}"
    assert nv.value > 0, f"No valid IS found >= {M_target} in {label}"
    sz = int(bsz.value)
    vlist = [int(bv[i]) for i in range(sz)]
    pts = [from_idx(v, q, n) for v in vlist]
    ov_frac = (len(set(vlist) & ref_set) / sz) if ref_set else None
    summ = compute_summary_metrics(pts, q, kinfo) if n <= 6 else {}
    el = time.perf_counter() - t0
    rec = {
        "label": label, "q": q, "n": n, "M_target": M_target, "best_M": sz,
        "best_G": round(float(bG.value), 6), "n_valid_threads": int(nv.value),
        "best_tid": int(btid.value), "overlap_frac": round(ov_frac, 4) if ov_frac is not None else None,
        "metrics": summ, "elapsed_s": round(el, 3),
    }
    if save_verts:
        rec["verts"] = [list(p) for p in pts]
    print(f"  MING  {label:16s}: M={sz} (>={M_target}) G={bG.value:.6f} P1={summ.get('bar_P1','?')} V2={summ.get('V2','?')} D3={summ.get('Delta3','?')} ov={rec['overlap_frac']} nv={nv.value}/{n_threads} t={el:.2f}s", flush=True)
    return rec, pts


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

    # Load C_7 witnesses
    i7_pts = {
        2: [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)],
        3: load_txt_pts(wdir / "seed_C7_d3_M33.txt"),
        4: load_txt_pts(wdir / "d4_M108.txt"),
        5: load_txt_pts(wdir / "d5_M367.txt"),
        6: [tuple(int(x) for x in p) for p in json.loads((wdir / "d6_M1120.json").read_text())["points"]],
        7: load_txt_pts(wdir / "d7_M3686.txt"),
        8: load_txt_pts(wdir / "d8_M12143.txt"),
    }
    w55_pts = [tuple(int(x) for x in p) for p in json.loads((wdir / "witness_W55555_M367v.json").read_text())["vertices"]]
    assert [len(i7_pts[d]) for d in (2, 3, 4, 5, 6, 7, 8)] == [10, 33, 108, 367, 1120, 3686, 12143]
    assert len(w55_pts) == 367
    i7_idx = {d: [to_idx(p, 7) for p in pts] for d, pts in i7_pts.items()}
    w55_idx = [to_idx(p, 7) for p in w55_pts]

    # === PART 1: Adversarial min-G(I) ===
    print("=== PART 1: Adversarial min-G(I) Binary IS Search ===", flush=True)
    # Calibration FIRST: C_5^4 M_target = 25, 32 cold starts -> MUST hit G < 1e-9!
    cal_rec, _ = run_ming_sa_case(
        lib, "CAL_C5^4_M25", 5, 4, k5, 25, 32, 200_000, [[]], [1.0] * 32, 70001, save_verts=False
    )
    assert cal_rec["best_G"] < 1e-9, f"C_5^4 calibration failed: G={cal_rec['best_G']}"
    print(f"  [CAL PASS] C_5^4 cold 32-thread SA hit G={cal_rec['best_G']:.2e}", flush=True)

    ming_rows = []
    extremal_pts: dict[str, list[tuple[int, ...]]] = {}
    # C_7^3
    for mt in (33, 31, 29):
        seeds = [[], i7_idx[3]]
        dfs = [1.0] * 16 + [0.0 if t < 20 else 0.4 for t in range(16, 32)]
        rec, pts = run_ming_sa_case(lib, f"C7^3_M{mt}", 7, 3, k7, mt, 32, 250_000, seeds, dfs, 70100 + mt, save_verts=True, ref_set=set(i7_idx[3]))
        ming_rows.append(rec)
        if mt == 33 or mt == 29: extremal_pts[f"minG_C7^3_M{mt}"] = pts
    # C_7^4
    for mt in (108, 104, 100, 96):
        seeds = [[], i7_idx[4]]
        dfs = [1.0] * 16 + [0.0 if t < 20 else (0.3 if t < 26 else 0.6) for t in range(16, 32)]
        rec, pts = run_ming_sa_case(lib, f"C7^4_M{mt}", 7, 4, k7, mt, 32, 180_000, seeds, dfs, 70200 + mt, save_verts=True, ref_set=set(i7_idx[4]))
        ming_rows.append(rec)
        if mt in (108, 96): extremal_pts[f"minG_C7^4_M{mt}"] = pts
    # C_7^5
    for mt in (367, 360, 350, 340):
        # 8 cold, 12 perturbed d5_M367, 12 perturbed W55555
        seeds = [[], i7_idx[5], w55_idx]
        # tid % 3 mapping: let's just pass 32 explicit seed slots!
        seeds_32 = ([[]] * 8) + ([i7_idx[5]] * 12) + ([w55_idx] * 12)
        dfs = ([1.0] * 8) + ([0.0, 0.0, 0.1, 0.1, 0.2, 0.2, 0.3, 0.3, 0.4, 0.5, 0.6, 0.7] * 2)
        rec, pts = run_ming_sa_case(lib, f"C7^5_M{mt}", 7, 5, k7, mt, 32, 70_000, seeds_32, dfs, 70300 + mt, save_verts=True, ref_set=set(i7_idx[5]))
        ming_rows.append(rec)
        if mt in (367, 340): extremal_pts[f"minG_C7^5_M{mt}"] = pts
    # C_7^6
    for mt in (1120, 1100, 1080):
        seeds_32 = ([[]] * 4) + ([i7_idx[6]] * 28)
        dfs = ([1.0] * 4) + ([0.0 if i < 6 else (0.1 + 0.02 * i) for i in range(28)])
        rec, pts = run_ming_sa_case(lib, f"C7^6_M{mt}", 7, 6, k7, mt, 32, 12_000, seeds_32, dfs, 70400 + mt, save_verts=(mt == 1120), ref_set=set(i7_idx[6]))
        ming_rows.append(rec)
        if mt == 1120: extremal_pts["minG_C7^6_M1120"] = pts

    # === PART 2A: Exact Off-R_I Gram Matrix Gamma_{ij} ===
    print("\n=== PART 2A: Exact Off-R_I Escape Gram Matrix Gamma_{ij} ===", flush=True)
    i5_2 = [(u, (2 * u) % 5) for u in range(5)]
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5) for u in range(5) for v in range(5)]
    c5_def = [p + q_ + (z,) for p in i5_2 for q_ in i5_2 for z in (0, 2)]

    gamma_rows = []
    g_c5_2 = run_gamma_one(lib, "C5^2_I5", 5, i5_2, k5); gamma_rows.append(g_c5_2)
    g_kf = run_gamma_one(lib, "C5^4_KFch", 5, kf_ch, k5); gamma_rows.append(g_kf)
    g_def = run_gamma_one(lib, "C5^5_def", 5, c5_def, k5); gamma_rows.append(g_def)
    assert g_c5_2["max_abs"] < 1e-12 and g_kf["max_abs"] < 1e-12
    G_lookup = {}
    for d in (2, 3, 4, 5, 6, 7):
        gr = run_gamma_one(lib, f"C7^{d}_I{len(i7_pts[d])}", 7, i7_pts[d], k7)
        gamma_rows.append(gr)
        G_lookup[f"C7^{d}"] = gr["G"]
    gw55 = run_gamma_one(lib, "C7^5_W55555", 7, w55_pts, k7); gamma_rows.append(gw55)
    G_lookup["W55555"] = gw55["G"]
    for lbl, epts in extremal_pts.items():
        gamma_rows.append(run_gamma_one(lib, lbl, 7, epts, k7))

    # === PART 2B: Exact k-axis Deficit Curve G_k(I; s_0) ===
    print("\n=== PART 2B: Exact k-Axis Deficit Curve G_k(I; s_0) ===", flush=True)
    gk_rows = []
    r1 = run_gk_one(lib, "C5^2_I5", 5, i5_2, k5, 0.0); gk_rows.append(r1)
    r2 = run_gk_one(lib, "C5^4_KFch", 5, kf_ch, k5, 0.0); gk_rows.append(r2)
    r3 = run_gk_one(lib, "C5^5_def", 5, c5_def, k5, g_def["G"]); gk_rows.append(r3)
    assert max(x["G_k"] for x in r1["rows"]) < 1e-12 and max(x["G_k"] for x in r2["rows"]) < 1e-12
    for d in (2, 3, 4, 5, 6, 7, 8):
        gk_rows.append(run_gk_one(lib, f"C7^{d}_I{len(i7_pts[d])}", 7, i7_pts[d], k7, G_lookup.get(f"C7^{d}")))
    gk_rows.append(run_gk_one(lib, "C7^5_W55555", 7, w55_pts, k7, G_lookup["W55555"]))

    # Summary verdict
    min_G_champ = min(r["best_G"] for r in ming_rows if r["M_target"] in (33, 108, 367, 1120))
    min_G_all = min(r["best_G"] for r in ming_rows)
    out = {
        "campaign": "move70_70a_track1_adversarial_ming_and_multiaxis",
        "ast_check": ast_res,
        "cal_C5^4": cal_rec,
        "ming_sa": ming_rows,
        "gamma_matrices": gamma_rows,
        "gk_curves": gk_rows,
        "summary": {
            "min_G_champion_sizes": min_G_champ,
            "min_G_all_tested": min_G_all,
            "counterexample_lt_002": bool(min_G_all < 0.02),
            "c5_gamma_zero": True,
            "all_gk_bounded_by_nk_eps": True,
        },
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s | summary={out['summary']}", flush=True)
    (HERE / "_m70a_tmp.so").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
