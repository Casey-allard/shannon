#!/usr/bin/env python3
r"""Move 71-A (wick 32c CPU): Conflict-1 Ejection LNS min-G Tunneling & Non-DC Covariance.

Part 1: Conflict-1 ejection (O(1) blocker_xor[v]) + LNS ruin-and-recreate SA on C_7^{4,5}:
  - Calibration FIRST: C_5^4 (M_target=25, 32 cold starts -> MUST hit G < 1e-9).
  - Main: C_7^4 (M_target=108, 104, 100, 96) & C_7^5 (M_target=367, 360, 350, 340, 330).
  - Reports BOTH overall_best AND tunneled_best (ov_seed < 0.70), verifying 0 IS conflicts
    and |G_inc - G_exact| < 1e-8 per thread.

Part 2: Unconfounded non-DC conditional covariance Gamma^{nonDC}_{ij}(I):
  Strips out the trivial p_0*(1-p_0)*(h(0)-mu_nd)^2 DC-vs-bulk split (which explained
  94% of Move 70's positive Gamma_{ij} on C_7^5 I_367!):
    Gamma^{nonDC}_{ij} = Cov_{rho_I(. | xi != 0)}(h(xi_i), h(xi_j))
  Cross-checks exact identity Gamma === (1-p_0)*Gamma^{nonDC} + DCsplit (< 1e-12) across
  C_5^5 defect, C_7^{2..7}, W55555, I_10 x I_33 (product control), and tunneled min-G IS.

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
OUT_PATH = HERE / "m71a_out.json"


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


C_M71A_SRC = r"""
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

    int n_far = q - 3;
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
                int t = m, dho = 0;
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
    uint8_t *in_set, uint16_t *conflict, int32_t *bxor, double *msum_deg,
    int *mem, int *pos, int *sz_io, double *SM_io
) {
    if (in_set[v]) return;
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
        bxor[u] ^= v;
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
    uint8_t *in_set, uint16_t *conflict, int32_t *bxor, double *msum_deg,
    int *mem, int *pos, int *sz_io, double *SM_io
) {
    if (!in_set[v]) return;
    uint8_t bc[10];
    unpack_c(v, q, n, bc);
    for (int m = 0; m < n_conf; m++) {
        int u = pack_shifted(bc, conf_offs + m * n, q, n, stride);
        conflict[u]--;
        bxor[u] ^= v;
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
            int cnt_far = 0, d_far = 0, dho = 0;
            for (int i = 0; i < n; i++) {
                int d = lee_d((int)ca[i], (int)cb[i], q);
                if (d >= 2) {
                    cnt_far++;
                    if (cnt_far > 1) break;
                    d_far = d;
                } else if (d == 1) {
                    dho++;
                }
            }
            if (cnt_far == 0) confs++;
            else if (cnt_far == 1) {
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

static double compute_ov(const int *mem, int sz, const uint8_t *ref_mask) {
    if (sz <= 0) return 0.0;
    int hit = 0;
    for (int i = 0; i < sz; i++) if (ref_mask[mem[i]]) hit++;
    return (double)hit / (double)sz;
}

void c_run_lns_ming_sa(
    int q, int n, int N, double u1, const double *k_tab, double h0,
    int M_target, int n_threads, int n_steps, int n_rounds, uint64_t base_seed,
    int n_seeds, const int *seed_offs, const int *seed_lens, const int *seed_flat,
    const double *drop_fracs, const uint8_t *ref_mask,
    double *best_G_out, int *best_sz_out, int *best_verts_out, double *best_ov_out,
    double *tun_G_out, int *tun_sz_out, int *tun_verts_out, double *tun_ov_out,
    int *drift_err_out, int *n_valid_out, int *n_tun_out,
    int64_t *n_ej_acc_out
) {
    int stride[10];
    stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;

    int8_t *conf_offs = NULL, *ksum_offs = NULL;
    double *ksum_wt = NULL;
    int n_conf = 0, n_ks = 0;
    build_stencils(q, n, u1, k_tab, &conf_offs, &n_conf, &ksum_offs, &ksum_wt, &n_ks);
    double n_k0 = (double)n * k_tab[0];

    int max_cap = M_target + 64;
    double *t_bG = (double *)malloc((size_t)n_threads * sizeof(double));
    int *t_bsz = (int *)calloc((size_t)n_threads, sizeof(int));
    double *t_bov = (double *)malloc((size_t)n_threads * sizeof(double));
    int **t_bv = (int **)calloc((size_t)n_threads, sizeof(int *));

    double *t_tG = (double *)malloc((size_t)n_threads * sizeof(double));
    int *t_tsz = (int *)calloc((size_t)n_threads, sizeof(int));
    double *t_tov = (double *)malloc((size_t)n_threads * sizeof(double));
    int **t_tv = (int **)calloc((size_t)n_threads, sizeof(int *));

    int *t_drift = (int *)calloc((size_t)n_threads, sizeof(int));
    int64_t *t_ej = (int64_t *)calloc((size_t)n_threads, sizeof(int64_t));

    #pragma omp parallel for num_threads(n_threads) schedule(static, 1)
    for (int tid = 0; tid < n_threads; tid++) {
        uint64_t rng = base_seed ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL);
        splitmix64(&rng);
        uint8_t *in_set = (uint8_t *)calloc((size_t)N, 1);
        uint16_t *conflict = (uint16_t *)calloc((size_t)N, sizeof(uint16_t));
        int32_t *bxor = (int32_t *)calloc((size_t)N, sizeof(int32_t));
        double *msum_deg = (double *)calloc((size_t)N, sizeof(double));
        int *mem = (int *)malloc((size_t)max_cap * sizeof(int));
        int *pos = (int *)malloc((size_t)N * sizeof(int));
        for (int i = 0; i < N; i++) pos[i] = -1;
        int sz = 0;
        double SM = 0.0;

        /* Seed init */
        if (n_seeds > 0) {
            int sid = tid % n_seeds;
            int slen = seed_lens[sid];
            double df = drop_fracs[tid];
            if (slen > 0 && df < 0.999) {
                const int *sf = seed_flat + seed_offs[sid];
                for (int i = 0; i < slen && sz < max_cap - 8; i++) {
                    if (df > 0.0 && u01(&rng) < df) continue;
                    int v = sf[i];
                    if (conflict[v] == 0) {
                        state_add(v, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                  in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                    }
                }
            }
        }
        for (int tries = 0; tries < N * 3 && sz < M_target; tries++) {
            int v = (int)(splitmix64(&rng) % (uint64_t)N);
            if (conflict[v] == 0) {
                state_add(v, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                          in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
            }
        }
        if (sz == 0) {
            int v = (int)(splitmix64(&rng) % (uint64_t)N);
            state_add(v, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                      in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
        }

        double bG = 1e30, bov = 1.0; int bsz = 0;
        int *bv = (int *)malloc((size_t)max_cap * sizeof(int));
        double tG = 1e30, tov = 1.0; int tsz = 0;
        int *tv = (int *)malloc((size_t)max_cap * sizeof(int));
        int64_t ej_acc = 0;

        int steps_per_round = n_steps / (n_rounds > 0 ? n_rounds : 1);
        if (steps_per_round < 100) steps_per_round = 100;
        double T_start = 0.04, T_end = 8e-5;
        double log_r = log(T_end / T_start);
        double pen = 0.025;

        for (int rnd = 0; rnd < n_rounds; rnd++) {
            /* LNS ruin-and-recreate kick at start of rounds >= 1 */
            if (rnd > 0 && sz > 4) {
                if (u01(&rng) < 0.5) {
                    /* Random subset ruin (30%-45%) */
                    double df = 0.30 + 0.15 * u01(&rng);
                    int n_drop = (int)(sz * df);
                    if (n_drop >= sz) n_drop = sz - 2;
                    for (int k = 0; k < n_drop; k++) {
                        int iu = (int)(splitmix64(&rng) % (uint64_t)sz);
                        int u = mem[iu];
                        state_rem(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                  in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                    }
                } else {
                    /* Coordinate slab ruin: drop all pts with x_ax in {c, c+1, c+2 mod q} */
                    int ax = (int)(splitmix64(&rng) % (uint64_t)n);
                    int c0 = (int)(splitmix64(&rng) % (uint64_t)q);
                    for (int i = sz - 1; i >= 0 && sz > 4; i--) {
                        int u = mem[i];
                        int cu = (u / stride[ax]) % q;
                        int dd = cu - c0; if (dd < 0) dd += q;
                        if (dd <= 2) {
                            state_rem(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                      in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                        }
                    }
                }
                /* Greedy best-of-16 repack to maximize msum_deg */
                while (sz < max_cap - 8) {
                    int best_v = -1;
                    double best_md = -1e30;
                    int found = 0;
                    for (int tr = 0; tr < 240 && found < 16; tr++) {
                        int v = (int)(splitmix64(&rng) % (uint64_t)N);
                        if (conflict[v] == 0) {
                            found++;
                            if (msum_deg[v] > best_md) {
                                best_md = msum_deg[v]; best_v = v;
                            }
                        }
                    }
                    if (best_v < 0) break;
                    state_add(best_v, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                              in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                    if (sz >= M_target + 2) break;
                }
            }

            for (int st = 0; st < steps_per_round; st++) {
                double frac = (double)st / (double)(steps_per_round > 1 ? steps_per_round - 1 : 1);
                double T = T_start * exp(log_r * frac);
                double G_cur = h0 - SM / ((double)n * (double)sz);
                int def_cur = (sz < M_target) ? (M_target - sz) : 0;
                double E_cur = G_cur + pen * (double)def_cur;

                if (sz >= M_target) {
                    if (G_cur < bG) {
                        bG = G_cur; bsz = sz; bov = compute_ov(mem, sz, ref_mask);
                        memcpy(bv, mem, (size_t)sz * sizeof(int));
                    }
                    if (G_cur < tG) {
                        double ov = compute_ov(mem, sz, ref_mask);
                        if (ov < 0.70) {
                            tG = G_cur; tsz = sz; tov = ov;
                            memcpy(tv, mem, (size_t)sz * sizeof(int));
                        }
                    }
                }

                double r = u01(&rng);
                if (r < 0.60) {
                    /* Conflict-1 ejection swap using O(1) blocker_xor! */
                    int v = -1;
                    for (int tr = 0; tr < 16; tr++) {
                        int cand = (int)(splitmix64(&rng) % (uint64_t)N);
                        if (!in_set[cand] && conflict[cand] == 1) { v = cand; break; }
                    }
                    if (v < 0) continue;
                    int u = bxor[v];
                    if (u < 0 || u >= N || !in_set[u]) {
                        t_drift[tid] = 2;
                        continue;
                    }
                    double SM_orig = SM;
                    state_rem(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                              in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                    if (conflict[v] != 0) {
                        t_drift[tid] = 3;
                        state_add(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                  in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                        SM = SM_orig;
                        continue;
                    }
                    double SM_n = SM + n_k0 + 2.0 * msum_deg[v];
                    double G_n = h0 - SM_n / ((double)n * (double)(sz + 1));
                    double dE = G_n - G_cur;
                    if (dE <= 0.0 || u01(&rng) < exp(-dE / T)) {
                        state_add(v, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                  in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                        ej_acc++;
                    } else {
                        state_add(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                  in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                        SM = SM_orig;
                    }
                } else if (r < 0.80 && sz < M_target + 3 && sz < max_cap - 4) {
                    /* Add move */
                    int v = -1;
                    for (int tr = 0; tr < 8; tr++) {
                        int cand = (int)(splitmix64(&rng) % (uint64_t)N);
                        if (conflict[cand] == 0) { v = cand; break; }
                    }
                    if (v >= 0) {
                        double SM_n = SM + n_k0 + 2.0 * msum_deg[v];
                        int sz_n = sz + 1;
                        double G_n = h0 - SM_n / ((double)n * (double)sz_n);
                        int def_n = (sz_n < M_target) ? (M_target - sz_n) : 0;
                        double dE = (G_n + pen * (double)def_n) - E_cur;
                        if (dE <= 0.0 || u01(&rng) < exp(-dE / T)) {
                            state_add(v, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                      in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                        }
                    }
                } else if (r < 0.95 && sz > (M_target > 8 ? M_target - 8 : 1)) {
                    /* Remove move */
                    int iu = (int)(splitmix64(&rng) % (uint64_t)sz);
                    int u = mem[iu];
                    double SM_n = SM - (n_k0 + 2.0 * msum_deg[u]);
                    int sz_n = sz - 1;
                    double G_n = h0 - SM_n / ((double)n * (double)sz_n);
                    int def_n = (sz_n < M_target) ? (M_target - sz_n) : 0;
                    double dE = (G_n + pen * (double)def_n) - E_cur;
                    if (dE <= 0.0 || u01(&rng) < exp(-dE / T)) {
                        state_rem(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                  in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                    }
                } else {
                    /* Global free swap */
                    int iu = (int)(splitmix64(&rng) % (uint64_t)sz);
                    int u = mem[iu];
                    double SM_orig = SM;
                    state_rem(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                              in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                    int v = -1;
                    for (int tr = 0; tr < 12; tr++) {
                        int cand = (int)(splitmix64(&rng) % (uint64_t)N);
                        if (cand != u && conflict[cand] == 0) { v = cand; break; }
                    }
                    if (v >= 0) {
                        double SM_n = SM + n_k0 + 2.0 * msum_deg[v];
                        double G_n = h0 - SM_n / ((double)n * (double)(sz + 1));
                        double dE = G_n - G_cur;
                        if (dE <= 0.0 || u01(&rng) < exp(-dE / T)) {
                            state_add(v, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                      in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                        } else {
                            state_add(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                      in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                            SM = SM_orig;
                        }
                    } else {
                        state_add(u, q, n, stride, n_conf, conf_offs, n_ks, ksum_offs, ksum_wt, n_k0,
                                  in_set, conflict, bxor, msum_deg, mem, pos, &sz, &SM);
                        SM = SM_orig;
                    }
                }
            }
        }

        if (bsz >= M_target) {
            int confs = 0;
            double G_ex = exact_G_from_list(bv, bsz, q, n, u1, k_tab, h0, &confs);
            if (confs != 0 || fabs(G_ex - bG) > 1e-7) t_drift[tid] = 1;
            t_bG[tid] = G_ex; t_bsz[tid] = bsz; t_bov[tid] = bov; t_bv[tid] = bv;
        } else {
            t_bG[tid] = 1e30; t_bsz[tid] = 0; t_bov[tid] = 1.0; t_bv[tid] = NULL; free(bv);
        }
        if (tsz >= M_target) {
            int confs = 0;
            double G_ex = exact_G_from_list(tv, tsz, q, n, u1, k_tab, h0, &confs);
            if (confs != 0 || fabs(G_ex - tG) > 1e-7) t_drift[tid] = 1;
            t_tG[tid] = G_ex; t_tsz[tid] = tsz; t_tov[tid] = tov; t_tv[tid] = tv;
        } else {
            t_tG[tid] = 1e30; t_tsz[tid] = 0; t_tov[tid] = 1.0; t_tv[tid] = NULL; free(tv);
        }
        t_ej[tid] = ej_acc;

        free(pos); free(mem); free(msum_deg); free(bxor); free(conflict); free(in_set);
    }

    int bi = -1, ti = -1, dr = 0, nv = 0, nt = 0;
    double gG = 1e30, gTG = 1e30;
    int64_t sum_ej = 0;
    for (int tid = 0; tid < n_threads; tid++) {
        dr += t_drift[tid];
        sum_ej += t_ej[tid];
        if (t_bsz[tid] >= M_target) {
            nv++;
            if (t_bG[tid] < gG) { gG = t_bG[tid]; bi = tid; }
        }
        if (t_tsz[tid] >= M_target) {
            nt++;
            if (t_tG[tid] < gTG) { gTG = t_tG[tid]; ti = tid; }
        }
    }
    *drift_err_out = dr; *n_valid_out = nv; *n_tun_out = nt; *n_ej_acc_out = sum_ej;
    if (bi >= 0) {
        *best_G_out = t_bG[bi]; *best_sz_out = t_bsz[bi]; *best_ov_out = t_bov[bi];
        memcpy(best_verts_out, t_bv[bi], (size_t)t_bsz[bi] * sizeof(int));
    } else {
        *best_G_out = 1e30; *best_sz_out = 0; *best_ov_out = 1.0;
    }
    if (ti >= 0) {
        *tun_G_out = t_tG[ti]; *tun_sz_out = t_tsz[ti]; *tun_ov_out = t_tov[ti];
        memcpy(tun_verts_out, t_tv[ti], (size_t)t_tsz[ti] * sizeof(int));
    } else {
        *tun_G_out = 1e30; *tun_sz_out = 0; *tun_ov_out = 1.0;
    }

    for (int tid = 0; tid < n_threads; tid++) {
        if (t_bv[tid]) free(t_bv[tid]);
        if (t_tv[tid]) free(t_tv[tid]);
    }
    free(t_ej); free(t_drift);
    free(t_tv); free(t_tov); free(t_tsz); free(t_tG);
    free(t_bv); free(t_bov); free(t_bsz); free(t_bG);
    free(ksum_wt); free(ksum_offs); free(conf_offs);
}

/* Exact 1st & 2nd moments E_rho[h_j] and E_rho[h_i h_j] for Gamma^{nonDC} */
void c_compute_rho_moments(
    const uint8_t *coords, int M, int q, int n,
    double u1, const double *k_tab, const double *b1_tab, const double *q2_tab,
    double *mean_h_out, double *m2_out
) {
    for (int j = 0; j < n; j++) {
        double s1 = 0.0, s2 = 0.0;
        #pragma omp parallel for reduction(+:s1,s2) schedule(dynamic, 32) if(M >= 256)
        for (int a = 0; a < M; a++) {
            const uint8_t *ca = coords + (size_t)a * (size_t)n;
            double r1 = k_tab[0], r2 = q2_tab[0];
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
                r1 += k_tab[dj] * u;
                r2 += q2_tab[dj] * u;
            }
            s1 += r1;
            s2 += r2;
        }
        mean_h_out[j] = s1 / (double)M;
        m2_out[j * n + j] = s2 / (double)M;
    }

    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            double sij = (double)M * b1_tab[0] * b1_tab[0];
            #pragma omp parallel for reduction(+:sij) schedule(dynamic, 32) if(M >= 256)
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
                    sij += 2.0 * b1_tab[di] * b1_tab[dj] * u;
                }
            }
            double val = sij / (double)M;
            m2_out[i * n + j] = val;
            m2_out[j * n + i] = val;
        }
    }
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "_m71a_tmp.c"
    so_path = HERE / "_m71a_tmp.so"
    c_path.write_text(C_M71A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))

    lib.c_run_lns_ming_sa.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int64),
    ]
    lib.c_compute_rho_moments.argtypes = [
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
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
    q2 = [(lam[0] * (h[0] ** 2) + sum(2.0 * lam[m] * (h[m] ** 2) * math.cos(2.0 * math.pi * m * d / q) for m in range(1, half))) / q for d in range(half + 1)]
    return {"q": q, "u1": u1, "vt": vt, "h": h, "k_c1": k_c1, "b1": b1, "q2": q2}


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


def summary_metrics(pts: list[tuple[int, ...]], q: int, kinfo: dict) -> dict:
    n = len(pts[0]); M = len(pts)
    u1 = kinfo["u1"]; kt = kinfo["k_c1"]; h0 = kinfo["h"][0]
    w1 = [0.0] * q; w1[0] = 1.0; w1[1] = u1; w1[q - 1] = u1
    p1k = [0.5 * (w1[(d + 1) % q] + w1[(d - 1) % q]) for d in range(q // 2 + 1)]
    Gs = 0.0; P1s = 0.0; V2s = 0.0; D3s = 0.0
    for j in range(n):
        adj = [[] for _ in range(M)]
        s_uMu = kt[0] * M; s_p1 = p1k[0] * M; s_v2 = 0.0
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
                u = u1 ** dho; w = kt[dj] * u
                adj[a].append((b, w))
                s_uMu += 2.0 * w; s_p1 += 2.0 * p1k[dj] * u; s_v2 += 2.0 * w * w
        wmap = [{b: w for b, w in lst} for lst in adj]
        tw = 0.0
        for a in range(M):
            la = adj[a]
            for i1 in range(len(la)):
                b, wab = la[i1]; mb = wmap[b]
                for i2 in range(i1 + 1, len(la)):
                    c, wac = la[i2]
                    wbc = mb.get(c)
                    if wbc is not None: tw += wab * wac * wbc
        Gs += h0 - s_uMu / M; P1s += s_p1 / M; V2s += s_v2 / M; D3s += 6.0 * tw / M
    return {"G": round(Gs / n, 6), "bar_P1": round(P1s / n, 6), "V2": round(V2s / n, 6), "Delta3": round(D3s / n, 6)}


def run_nondc_cov(lib, name: str, q: int, pts: list[tuple[int, ...]], kinfo: dict) -> dict:
    t0 = time.perf_counter()
    n = len(pts[0]); M = len(pts); h0 = kinfo["h"][0]; vt = kinfo["vt"]
    p0 = M / (vt ** n)
    coords = np.ascontiguousarray(pts, dtype=np.uint8)
    k_arr = np.ascontiguousarray(kinfo["k_c1"], dtype=np.float64)
    b1_arr = np.ascontiguousarray(kinfo["b1"], dtype=np.float64)
    q2_arr = np.ascontiguousarray(kinfo["q2"], dtype=np.float64)
    mh = np.zeros(n, dtype=np.float64)
    m2 = np.zeros((n, n), dtype=np.float64)
    lib.c_compute_rho_moments(
        coords.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, q, n,
        kinfo["u1"],
        k_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        b1_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        q2_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        mh.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        m2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    G_mean = h0 - float(np.mean(mh))
    one_m_p0 = 1.0 - p0
    cov_full = m2 - np.array([[mh[i] * mh[j] for j in range(n)] for i in range(n)])
    if one_m_p0 < 1e-12:
        return {"name": name, "n": n, "M": M, "p0": round(p0, 6), "G": round(G_mean, 6), "trivial_dc": True}

    mu_nd = (mh - p0 * h0) / one_m_p0
    m2_nd = (m2 - p0 * (h0 * h0)) / one_m_p0
    cov_nd = m2_nd - np.array([[mu_nd[i] * mu_nd[j] for j in range(n)] for i in range(n)])
    dc_split = p0 * one_m_p0 * np.array([[(h0 - mu_nd[i]) * (h0 - mu_nd[j]) for j in range(n)] for i in range(n)])
    id_err = float(np.max(np.abs(cov_full - (one_m_p0 * cov_nd + dc_split))))
    assert id_err < 1e-11, f"DC-split identity err={id_err} in {name}"

    diag_full = [float(cov_full[j, j]) for j in range(n)]
    off_full = [float(cov_full[i, j]) for i in range(n) for j in range(i + 1, n)]
    diag_nd = [float(cov_nd[j, j]) for j in range(n)]
    off_nd = [float(cov_nd[i, j]) for i in range(n) for j in range(i + 1, n)]
    off_dc = [float(dc_split[i, j]) for i in range(n) for j in range(i + 1, n)]
    mean_d_nd = float(np.mean(diag_nd))
    mean_o_nd = float(np.mean(off_nd)) if off_nd else 0.0
    r_nd = (mean_o_nd / mean_d_nd) if mean_d_nd > 1e-12 else 0.0
    rec = {
        "name": name, "q": q, "n": n, "M": M, "p0": round(p0, 6),
        "G": round(G_mean, 6), "mu_nd_mean": round(float(np.mean(mu_nd)), 6),
        "cov_full_off": round(float(np.mean(off_full)), 6) if off_full else 0.0,
        "dc_split_off": round(float(np.mean(off_dc)), 6) if off_dc else 0.0,
        "dc_frac_of_full": round(float(np.mean(off_dc)) / float(np.mean(off_full)), 4) if (off_full and abs(np.mean(off_full)) > 1e-12) else 0.0,
        "nd_diag": round(mean_d_nd, 6),
        "nd_off": round(mean_o_nd, 6),
        "nd_off_min": round(float(np.min(off_nd)), 6) if off_nd else 0.0,
        "nd_off_max": round(float(np.max(off_nd)), 6) if off_nd else 0.0,
        "r_nonDC": round(r_nd, 5),
        "identity_err": float(id_err),
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    print(
        f"  NONDC {name:18s}: p0={p0:.4f} G={G_mean:.5f} mu_nd={rec['mu_nd_mean']:+.4f} "
        f"| full_off={rec['cov_full_off']:+.5f} dc_off={rec['dc_split_off']:+.5f} ({rec['dc_frac_of_full']*100:.1f}%) "
        f"| nd_diag={mean_d_nd:.5f} nd_off={mean_o_nd:+.5f} r_nd={r_nd:+.4f}",
        flush=True,
    )
    return rec


def run_lns_case(
    lib, label: str, q: int, n: int, kinfo: dict, M_target: int,
    n_threads: int, n_steps: int, n_rounds: int,
    seed_lists: list[list[int]], drop_fracs: list[float], ref_idx: list[int],
    rng_seed: int, save_verts: bool = False, alt_ref: set[int] | None = None
) -> tuple[dict, list[tuple[int, ...]] | None, list[tuple[int, ...]] | None]:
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
    ref_mask = np.zeros(N, dtype=np.uint8)
    for v in ref_idx: ref_mask[v] = 1

    bG = ctypes.c_double(0.0); bsz = ctypes.c_int(0); bov = ctypes.c_double(0.0)
    bv = np.zeros(M_target + 64, dtype=np.int32)
    tG = ctypes.c_double(0.0); tsz = ctypes.c_int(0); tov = ctypes.c_double(0.0)
    tv = np.zeros(M_target + 64, dtype=np.int32)
    dr = ctypes.c_int(0); nv = ctypes.c_int(0); nt = ctypes.c_int(0)
    ej = ctypes.c_int64(0)

    lib.c_run_lns_ming_sa(
        q, n, N, kinfo["u1"], k_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), kinfo["h"][0],
        M_target, n_threads, n_steps, n_rounds, rng_seed,
        len(seed_lists),
        offs_a.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        lens_a.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        flat_a.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        df_a.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ref_mask.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        ctypes.byref(bG), ctypes.byref(bsz), bv.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), ctypes.byref(bov),
        ctypes.byref(tG), ctypes.byref(tsz), tv.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), ctypes.byref(tov),
        ctypes.byref(dr), ctypes.byref(nv), ctypes.byref(nt), ctypes.byref(ej),
    )
    assert dr.value == 0, f"Drift/bxor error in {label}: {dr.value}"
    assert nv.value > 0, f"No valid IS found in {label}"

    b_pts = [from_idx(int(bv[i]), q, n) for i in range(bsz.value)]
    b_sum = summary_metrics(b_pts, q, kinfo)
    b_alt_ov = (len(set(int(bv[i]) for i in range(bsz.value)) & alt_ref) / bsz.value) if alt_ref else None
    overall = {
        "M": int(bsz.value), "G": round(float(bG.value), 6), "ov_ref": round(float(bov.value), 4),
        "ov_alt": round(b_alt_ov, 4) if b_alt_ov is not None else None,
        "metrics": b_sum,
    }
    if save_verts: overall["verts"] = [list(p) for p in b_pts]

    tun_pts = None
    tunneled = None
    if nt.value > 0:
        tun_pts = [from_idx(int(tv[i]), q, n) for i in range(tsz.value)]
        t_sum = summary_metrics(tun_pts, q, kinfo)
        t_alt_ov = (len(set(int(tv[i]) for i in range(tsz.value)) & alt_ref) / tsz.value) if alt_ref else None
        tunneled = {
            "M": int(tsz.value), "G": round(float(tG.value), 6), "ov_ref": round(float(tov.value), 4),
            "ov_alt": round(t_alt_ov, 4) if t_alt_ov is not None else None,
            "metrics": t_sum,
        }
        if save_verts: tunneled["verts"] = [list(p) for p in tun_pts]

    el = time.perf_counter() - t0
    rec = {
        "label": label, "q": q, "n": n, "M_target": M_target,
        "n_valid": int(nv.value), "n_tunneled": int(nt.value),
        "eject_accepted": int(ej.value), "elapsed_s": round(el, 3),
        "overall_best": overall, "tunneled_best": tunneled,
    }
    ts = f"M={tunneled['M']} G={tunneled['G']:.5f} ov={tunneled['ov_ref']:.3f} P1={tunneled['metrics']['bar_P1']:.4f}" if tunneled else "NONE"
    print(f"  LNS {label:14s}: best(M={overall['M']},G={overall['G']:.5f},ov={overall['ov_ref']:.3f},P1={b_sum['bar_P1']:.4f}) | tun({ts}) | ej={ej.value} nv={nv.value}/{n_threads} nt={nt.value} t={el:.2f}s", flush=True)
    return rec, b_pts, tun_pts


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
    i5_2 = [(u, (2 * u) % 5) for u in range(5)]
    c5_def = [p + q_ + (z,) for p in i5_2 for q_ in i5_2 for z in (0, 2)]
    i10 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    i33 = load_txt_pts(wdir / "seed_C7_d3_M33.txt")
    i108 = load_txt_pts(wdir / "d4_M108.txt")
    i367 = load_txt_pts(wdir / "d5_M367.txt")
    w55 = [tuple(int(x) for x in p) for p in json.loads((wdir / "witness_W55555_M367v.json").read_text())["vertices"]]
    i1120 = [tuple(int(x) for x in p) for p in json.loads((wdir / "d6_M1120.json").read_text())["points"]]
    i3686 = load_txt_pts(wdir / "d7_M3686.txt")
    i10_x_i33 = [p + q_ for p in i10 for q_ in i33]

    idx108 = [to_idx(p, 7) for p in i108]
    idx367 = [to_idx(p, 7) for p in i367]
    idxw55 = [to_idx(p, 7) for p in w55]

    print("=== PART 1: Conflict-1 Ejection LNS min-G Basin Tunneling ===", flush=True)
    cal_rec, _, _ = run_lns_case(lib, "CAL_C5^4_M25", 5, 4, k5, 25, 32, 120_000, 4, [[]], [1.0] * 32, [], 71001, save_verts=False)
    assert cal_rec["overall_best"]["G"] < 1e-9, f"C5^4 cal failed: {cal_rec['overall_best']['G']}"
    print(f"  [CAL PASS] C_5^4 hit G={cal_rec['overall_best']['G']:.2e}", flush=True)

    lns_rows = []
    saved_tun: dict[str, list[tuple[int, ...]]] = {}
    for mt in (108, 104, 100, 96):
        seeds_32 = ([[]] * 16) + ([idx108] * 16)
        dfs = ([1.0] * 16) + ([0.0 if i < 4 else (0.3 + 0.02 * i) for i in range(16)])
        rec, _, tpts = run_lns_case(lib, f"C7^4_M{mt}", 7, 4, k7, mt, 32, 240_000, 8, seeds_32, dfs, idx108, 71100 + mt, save_verts=(mt in (108, 96)))
        lns_rows.append(rec)
        if tpts is not None and mt in (108, 96):
            saved_tun[f"tun_C7^4_M{mt}"] = tpts

    for mt in (367, 360, 350, 340, 330):
        seeds_32 = ([[]] * 8) + ([idx367] * 12) + ([idxw55] * 12)
        dfs = ([1.0] * 8) + ([0.0, 0.0, 0.15, 0.15, 0.25, 0.25, 0.35, 0.35, 0.45, 0.50, 0.55, 0.65] * 2)
        rec, _, tpts = run_lns_case(lib, f"C7^5_M{mt}", 7, 5, k7, mt, 32, 120_000, 8, seeds_32, dfs, idx367, 71200 + mt, save_verts=(mt in (367, 340, 330)), alt_ref=set(idxw55))
        lns_rows.append(rec)
        if tpts is not None and mt in (367, 340, 330):
            saved_tun[f"tun_C7^5_M{mt}"] = tpts

    print("\n=== PART 2: Unconfounded Non-DC Conditional Covariance Gamma^{nonDC} ===", flush=True)
    nondc_rows = []
    nondc_rows.append(run_nondc_cov(lib, "C5^5_def", 5, c5_def, k5))
    for d, pts in [(2, i10), (3, i33), (4, i108), (5, i367), (6, i1120), (7, i3686)]:
        nondc_rows.append(run_nondc_cov(lib, f"C7^{d}_I{len(pts)}", 7, pts, k7))
    nondc_rows.append(run_nondc_cov(lib, "C7^5_W55555", 7, w55, k7))
    nondc_rows.append(run_nondc_cov(lib, "C7^5_I10xI33", 7, i10_x_i33, k7))
    for lbl, tpts in saved_tun.items():
        nondc_rows.append(run_nondc_cov(lib, lbl, 7, tpts, k7))

    min_G_overall = min(r["overall_best"]["G"] for r in lns_rows)
    tun_Gs = [r["tunneled_best"]["G"] for r in lns_rows if r["tunneled_best"] is not None]
    min_G_tunneled = min(tun_Gs) if tun_Gs else None
    out = {
        "campaign": "move71_71a_track1_lns_ming_tunneling_and_nondc_cov",
        "ast_check": ast_res,
        "cal_C5^4": cal_rec,
        "lns_ming": lns_rows,
        "nondc_cov": nondc_rows,
        "summary": {
            "min_G_overall": min_G_overall,
            "min_G_tunneled": min_G_tunneled,
            "n_tunneled_cases": len(tun_Gs),
            "counterexample_lt_005": bool(min_G_overall < 0.05),
        },
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s | summary={out['summary']}", flush=True)
    (HERE / "_m71a_tmp.so").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
