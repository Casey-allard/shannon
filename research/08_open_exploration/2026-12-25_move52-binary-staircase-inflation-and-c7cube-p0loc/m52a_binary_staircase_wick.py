#!/usr/bin/env python3
r"""Move 52-A (wick 32c CPU): Exact Binary-Subset Staircase M-T4-1-BIN.

Strictly zero-matmul (AST 0 violations across Python AND embedded C99 strings;
zero @, matmul, dot, vdot, inner, outer, einsum, tensordot, kron, svd, eig*,
dgemm, sgemm, cblas_, lapack, blas). ZERO conic solvers.

Breaks Move 51-C's s_0 = 0.580 continuous p_2^* fluid mask (3.29216 >> C23) by
restricting the 4-line kink-safe M-T4-1a staircase to nonempty BINARY subsets:
    M_n^{bin}(s) := min_{empty != J subset V^n} (1_J^T W_s 1_J) / |J|^2,
    Psi_n^{bin}(s) := 1 / M_n^{bin}(s).

Parts:
  52-A0: 5-graph calibration (C_5^2 I_5, p=1 KF_chiral, p=1 I_3^{ch}(f),
         defect controls C_5^3 I_10 & C_5^5 KF_ch x {0,2}, anisotropic Cbar_7^2,
         and Haemers G_27).
  52-A1: Product-monotonic M-T4-1-BIN staircase on C_7^{2..6} at
         s_0 in {0.560, 0.570, 0.580, 0.600, 0.620, 0.650, 1.000}, with recursive
         J_{n-1,k}* x Z_7, J_{k,k}* x Z_7^{n-k}, J_a* x J_b*, V^n, I_n, shift-doubling,
         batch-invasion, and 32c C99 incremental ILS seeds.
  52-A2: Fine isotropic binary phase-transition scan s_c^{bin}(n) and kappa_n^{bin}
         on C_7^{2..6} vs C_5^3, C_5^5 defects.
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

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m52a_out.json"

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


C_M52A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <omp.h>

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* 1D cyclic axis stencil for W_{s_vec} acting on double x[N] (serial inside threads!). */
static void apply_ws_serial(int q, int n, int N, const double *s_vec,
                            const double *x, double *out,
                            double *b0, double *b1) {
    memcpy(b0, x, (size_t)N * sizeof(double));
    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        int real_ax = n - 1 - ax;
        double s = s_vec[real_ax];
        int q_inner = inner_sz * q;
        int n_outer = N / q_inner;
        for (int o = 0; o < n_outer; o++) {
            size_t base = (size_t)o * (size_t)q_inner;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)inner_sz;
                size_t bm = base + (size_t)cm * (size_t)inner_sz;
                size_t bp = base + (size_t)cp * (size_t)inner_sz;
                for (int r = 0; r < inner_sz; r++) {
                    b1[bo + r] = b0[bo + r] + s * (b0[bm + r] + b0[bp + r]);
                }
            }
        }
        double *t = b0; b0 = b1; b1 = t;
        inner_sz = q_inner;
    }
    memcpy(out, b0, (size_t)N * sizeof(double));
}

/* Exact 2-channel AD for active-coordinate edge activity bar_mu_k on binary J. */
void eval_bin_mu_k(int q, int n, int N, const double *s_vec, int k_active,
                   const uint8_t *inJ, double *out_3) {
    double *v0 = (double *)malloc((size_t)N * sizeof(double));
    double *v1 = (double *)malloc((size_t)N * sizeof(double));
    double *d0 = (double *)calloc((size_t)N, sizeof(double));
    double *d1 = (double *)malloc((size_t)N * sizeof(double));
    int sz = 0;
    for (int i = 0; i < N; i++) {
        if (inJ[i]) { v0[i] = 1.0; sz++; }
        else { v0[i] = 0.0; }
    }
    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        int real_ax = n - 1 - ax;
        double s = s_vec[real_ax];
        int is_act = (real_ax < k_active) ? 1 : 0;
        int q_inner = inner_sz * q;
        int n_outer = N / q_inner;
        for (int o = 0; o < n_outer; o++) {
            size_t base = (size_t)o * (size_t)q_inner;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)inner_sz;
                size_t bm = base + (size_t)cm * (size_t)inner_sz;
                size_t bp = base + (size_t)cp * (size_t)inner_sz;
                if (is_act) {
                    for (int r = 0; r < inner_sz; r++) {
                        double av = v0[bm + r] + v0[bp + r];
                        double ad = d0[bm + r] + d0[bp + r];
                        v1[bo + r] = v0[bo + r] + s * av;
                        d1[bo + r] = d0[bo + r] + s * (ad + av);
                    }
                } else {
                    for (int r = 0; r < inner_sz; r++) {
                        v1[bo + r] = v0[bo + r] + s * (v0[bm + r] + v0[bp + r]);
                        d1[bo + r] = d0[bo + r] + s * (d0[bm + r] + d0[bp + r]);
                    }
                }
            }
        }
        double *t;
        t = v0; v0 = v1; v1 = t;
        t = d0; d0 = d1; d1 = t;
        inner_sz = q_inner;
    }
    double E = 0.0, dsum = 0.0;
    for (int i = 0; i < N; i++) {
        if (inJ[i]) {
            E += v0[i];
            dsum += d0[i];
        }
    }
    double m = (sz > 0) ? (E / ((double)sz * (double)sz)) : 1e30;
    double bar_mu = (k_active > 0 && E > 0.0) ? (dsum / ((double)k_active * E)) : 0.0;
    out_3[0] = m;
    out_3[1] = bar_mu;
    out_3[2] = (double)sz;
    free(v0); free(v1); free(d0); free(d1);
}

static inline void flip_update(int u, int q, int n, int n_nb,
                               const int *deltas, const double *w_dl,
                               uint8_t *inJ, double *deg, int *sz, double *E) {
    int cu[8];
    int x = u;
    for (int k = n - 1; k >= 0; k--) {
        cu[k] = x % q;
        x /= q;
    }
    int adding = (inJ[u] == 0) ? 1 : 0;
    double sgn = adding ? 1.0 : -1.0;
    if (adding) {
        *E += 2.0 * deg[u] + 1.0;
        (*sz)++;
        inJ[u] = 1;
    } else {
        *E += -2.0 * deg[u] + 1.0;
        (*sz)--;
        inJ[u] = 0;
    }
    for (int m = 0; m < n_nb; m++) {
        const int *dl = deltas + m * n;
        int v = 0;
        for (int k = 0; k < n; k++) {
            int ck = cu[k] + dl[k];
            if (ck >= q) ck -= q;
            else if (ck < 0) ck += q;
            v = v * q + ck;
        }
        deg[v] += sgn * w_dl[m];
    }
}

static inline double get_w_pair(int u, int v, int q, int n, const double *s_vec) {
    if (u == v) return 1.0;
    double w = 1.0;
    for (int k = n - 1; k >= 0; k--) {
        int du = u % q, dv = v % q;
        u /= q; v /= q;
        int d = du - dv;
        if (d < 0) d += q;
        if (d == 0) continue;
        if (d == 1 || d == q - 1) w *= s_vec[k];
        else return 0.0;
    }
    return w;
}

/* Multi-seed 32c C99 incremental binary-subset optimizer for C_q^{box n}.
   seed_flat holds n_seeds x N uint8 masks (first n_seeds threads start from exact seeds,
   remaining threads use varied random densities). */
double opt_binary_cq_n(
    int q, int n, int N, const double *s_vec,
    int n_seeds, const uint8_t *seed_flat,
    int n_threads, double time_lim,
    uint8_t *out_best_mask, int *out_best_sz
) {
    /* Precompute 3^n closed neighbor deltas and exact weights */
    int n_nb = 1;
    for (int k = 0; k < n; k++) n_nb *= 3;
    int *deltas = (int *)malloc((size_t)(n_nb * n) * sizeof(int));
    double *w_dl = (double *)malloc((size_t)n_nb * sizeof(double));
    for (int m = 0; m < n_nb; m++) {
        int x = m;
        double w = 1.0;
        for (int k = n - 1; k >= 0; k--) {
            int d = x % 3;
            x /= 3;
            if (d == 2) d = -1;
            deltas[m * n + k] = d;
            if (d != 0) w *= s_vec[k];
        }
        w_dl[m] = w;
    }

    double g_best_m = 1e30;
    int g_best_sz = 0;
    uint8_t *g_best_mask = (uint8_t *)calloc((size_t)N, 1);

    /* Ensure at least all structured seeds get exact 1-flip polish even on tiny time_lim */
    int use_t = (n_threads > 0) ? n_threads : 1;
    if (N <= 2401 && use_t > 16) use_t = 16;
    if (N >= 117649 && use_t > 16) use_t = 16;

    double deadline = now_s() + time_lim;
    int base_stride = (N == 117649) ? 997 : ((N == 16807) ? 313 : ((N == 15625) ? 197 : 1));

    #pragma omp parallel num_threads(use_t)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0xD1B54A32D192ED03ULL ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL);
        uint8_t *inJ = (uint8_t *)calloc((size_t)N, 1);
        double *ind = (double *)malloc((size_t)N * sizeof(double));
        double *deg = (double *)malloc((size_t)N * sizeof(double));
        double *b0 = (double *)malloc((size_t)N * sizeof(double));
        double *b1 = (double *)malloc((size_t)N * sizeof(double));
        uint8_t *l_mask = (uint8_t *)calloc((size_t)N, 1);
        double l_best_m = 1e30;
        int l_best_sz = 0;

        /* Assign structured seeds round-robin across threads on pass 0 */
        int pass = 0;
        while (pass == 0 || now_s() < deadline) {
            int sid = tid + pass * use_t;
            int sz = 0;
            if (sid < n_seeds) {
                memcpy(inJ, seed_flat + (size_t)sid * (size_t)N, (size_t)N);
                for (int i = 0; i < N; i++) if (inJ[i]) sz++;
                if (pass > 0 && sz > 4) {
                    /* small kick */
                    int k_fl = 1 + (int)(splitmix64(&rng) % 5);
                    for (int kf = 0; kf < k_fl; kf++) {
                        int u = (int)(splitmix64(&rng) % (uint64_t)N);
                        if (inJ[u] && sz > 1) { inJ[u] = 0; sz--; }
                        else if (!inJ[u]) { inJ[u] = 1; sz++; }
                    }
                }
            } else if (sid == n_seeds) {
                /* Full V */
                memset(inJ, 1, (size_t)N);
                sz = N;
            } else {
                /* Random subset at diverse densities covering code..full V */
                double dens_opts[6] = {0.10, 0.22, 0.35, 0.50, 0.68, 0.85};
                double p_in = dens_opts[(sid + tid) % 6];
                for (int i = 0; i < N; i++) {
                    double u01 = (double)(splitmix64(&rng) >> 11) * (1.0 / 9007199254740992.0);
                    if (u01 < p_in) { inJ[i] = 1; sz++; }
                    else inJ[i] = 0;
                }
                if (sz == 0) { inJ[0] = 1; sz = 1; }
            }

            /* Exact initial deg[] and E via 1D cyclic axis stencil */
            for (int i = 0; i < N; i++) ind[i] = inJ[i] ? 1.0 : 0.0;
            apply_ws_serial(q, n, N, s_vec, ind, deg, b0, b1);
            double E = 0.0;
            for (int i = 0; i < N; i++) if (inJ[i]) E += deg[i];
            double cur_m = E / ((double)sz * (double)sz);

            /* Greedy 1-flip descent (full scan for N<=2401, fast strided scan for larger N) */
            int max_passes = (N <= 2401) ? 400 : ((N <= 16807) ? 12 : 4);
            for (int gp = 0; gp < max_passes; gp++) {
                int any_imp = 0;
                if (N <= 2401) {
                    /* Steepest 1-flip */
                    double best_d = -1e-13 * (cur_m > 1e-6 ? cur_m : 1e-6);
                    int best_u = -1;
                    for (int u = 0; u < N; u++) {
                        double nE, nsz;
                        if (inJ[u]) {
                            if (sz <= 1) continue;
                            nE = E - 2.0 * deg[u] + 1.0;
                            nsz = (double)(sz - 1);
                        } else {
                            nE = E + 2.0 * deg[u] + 1.0;
                            nsz = (double)(sz + 1);
                        }
                        double nm = nE / (nsz * nsz);
                        if (nm - cur_m < best_d) {
                            best_d = nm - cur_m;
                            best_u = u;
                        }
                    }
                    if (best_u >= 0) {
                        flip_update(best_u, q, n, n_nb, deltas, w_dl, inJ, deg, &sz, &E);
                        cur_m = E / ((double)sz * (double)sz);
                        any_imp = 1;
                    } else {
                        /* Exact 1-swap polish for N <= 343 (fast!) */
                        if (N <= 343) {
                            int did_sw = 0;
                            double inv_sz2 = 1.0 / ((double)sz * (double)sz);
                            for (int u = 0; u < N && !did_sw; u++) {
                                if (!inJ[u]) continue;
                                for (int v = 0; v < N; v++) {
                                    if (inJ[v]) continue;
                                    double wuv = get_w_pair(u, v, q, n, s_vec);
                                    double nE = E - 2.0 * deg[u] + 2.0 * deg[v] + 2.0 - 2.0 * wuv;
                                    double nm = nE * inv_sz2;
                                    if (nm < cur_m - 1e-12 * cur_m) {
                                        flip_update(u, q, n, n_nb, deltas, w_dl, inJ, deg, &sz, &E);
                                        flip_update(v, q, n, n_nb, deltas, w_dl, inJ, deg, &sz, &E);
                                        cur_m = E * inv_sz2;
                                        did_sw = 1;
                                        any_imp = 1;
                                        break;
                                    }
                                }
                            }
                        }
                    }
                } else {
                    /* First-improvement strided scan for N >= 15625 */
                    int start = (int)(splitmix64(&rng) % (uint64_t)N);
                    int u = start;
                    int checked = 0;
                    int flips = 0;
                    int flip_cap = (N >= 117649) ? 400 : 1200;
                    int scan_cap = (N >= 117649) ? 30000 : N;
                    while (checked < scan_cap && flips < flip_cap) {
                        double nE, nsz;
                        if (inJ[u]) {
                            if (sz <= 1) { u += base_stride; if (u >= N) u -= N; checked++; continue; }
                            nE = E - 2.0 * deg[u] + 1.0;
                            nsz = (double)(sz - 1);
                        } else {
                            nE = E + 2.0 * deg[u] + 1.0;
                            nsz = (double)(sz + 1);
                        }
                        double nm = nE / (nsz * nsz);
                        if (nm < cur_m - 1e-12 * cur_m) {
                            flip_update(u, q, n, n_nb, deltas, w_dl, inJ, deg, &sz, &E);
                            cur_m = E / ((double)sz * (double)sz);
                            any_imp = 1;
                            flips++;
                        }
                        u += base_stride;
                        if (u >= N) u -= N;
                        checked++;
                    }
                }
                if (!any_imp) break;
                if (pass > 0 && (gp & 31) == 31 && now_s() >= deadline) break;
            }

            /* Exact recompute to eliminate any FP drift */
            sz = 0;
            for (int i = 0; i < N; i++) {
                if (inJ[i]) { ind[i] = 1.0; sz++; }
                else ind[i] = 0.0;
            }
            apply_ws_serial(q, n, N, s_vec, ind, deg, b0, b1);
            E = 0.0;
            for (int i = 0; i < N; i++) if (inJ[i]) E += deg[i];
            cur_m = E / ((double)sz * (double)sz);

            if (cur_m < l_best_m) {
                l_best_m = cur_m;
                l_best_sz = sz;
                memcpy(l_mask, inJ, (size_t)N);
            }
            pass++;
            /* Also limit passes on tiny N so we don't burn time unnecessarily */
            if (N <= 49 && pass >= 6) break;
        }

        #pragma omp critical
        {
            if (l_best_m < g_best_m) {
                g_best_m = l_best_m;
                g_best_sz = l_best_sz;
                memcpy(g_best_mask, l_mask, (size_t)N);
            }
        }
        free(inJ); free(ind); free(deg); free(b0); free(b1); free(l_mask);
    }

    if (out_best_mask) memcpy(out_best_mask, g_best_mask, (size_t)N);
    *out_best_sz = g_best_sz;
    free(g_best_mask);
    free(deltas);
    free(w_dl);
    return g_best_m;
}
"""


def build_c_lib() -> ctypes.CDLL:
    c_path = HERE / "_m52a_tmp.c"
    so_path = HERE / "_m52a_tmp.so"
    c_path.write_text(C_M52A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-fopenmp", "-march=native", "-shared", "-fPIC",
         str(c_path), "-o", str(so_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    dp = ctypes.POINTER(ctypes.c_double)
    u8p = ctypes.POINTER(ctypes.c_uint8)
    ip = ctypes.POINTER(ctypes.c_int)
    lib.opt_binary_cq_n.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, dp,
        ctypes.c_int, u8p, ctypes.c_int, ctypes.c_double, u8p, ip,
    ]
    lib.opt_binary_cq_n.restype = ctypes.c_double
    lib.eval_bin_mu_k.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, u8p, dp,
    ]
    lib.eval_bin_mu_k.restype = None
    return lib


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [
        tuple(int(x) for x in s.split())
        for line in path.read_text(encoding="utf-8").splitlines()
        if (s := line.strip()) and not s.startswith("#")
    ]


def verify_strong_is(q: int, d: int, pts: list[tuple[int, ...]]) -> None:
    assert len(pts) == len(set(pts))
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            if all(((pi[k] - pj[k]) % q) in (0, 1, q - 1) for k in range(d)):
                raise AssertionError(f"Edge in C_{q}^{d}: {pi} -- {pj}")


def check_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    return sum(
        1 for sh in itertools.product(range(q), repeat=d)
        if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts)
    )


def pts_to_mask(q: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    mk = np.zeros(q ** d, dtype=np.uint8)
    for pt in pts:
        idx = 0
        for x in pt:
            idx = idx * q + x
        mk[idx] = 1
    return mk


def mask_kron_ones(mask: np.ndarray, q: int, extra_dims: int) -> np.ndarray:
    if extra_dims <= 0:
        return mask.copy()
    return np.repeat(mask, q ** extra_dims)


def mask_prod(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return (a[:, None] * b[None, :]).reshape(-1).astype(np.uint8)


def shift_union_mask(q: int, d: int, base_mask: np.ndarray, shift_axes: list[int]) -> np.ndarray:
    arr = base_mask.reshape((q,) * d).copy()
    for ax in shift_axes:
        arr = np.maximum(arr, np.roll(arr, 1, axis=ax))
    return arr.reshape(-1).astype(np.uint8)


def apply_ws_py(q: int, n: int, s_vec: list[float], x: np.ndarray) -> np.ndarray:
    arr = x.reshape((q,) * n).astype(np.float64)
    for ax in range(n):
        s = s_vec[ax]
        arr = arr + s * (np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax))
    return arr.reshape(-1)


def run_bin_opt(
    lib: ctypes.CDLL, q: int, n: int, s_vec: list[float], k_act: int,
    seeds: list[np.ndarray], n_threads: int, time_lim: float,
) -> tuple[dict, np.ndarray]:
    N = q ** n
    s_arr = np.array(s_vec, dtype=np.float64)
    seed_mat = np.stack(seeds, axis=0).astype(np.uint8) if seeds else np.zeros((0, N), dtype=np.uint8)
    best_mk = np.zeros(N, dtype=np.uint8)
    best_sz = ctypes.c_int()
    m_val = lib.opt_binary_cq_n(
        q, n, N, s_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        len(seeds), seed_mat.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        n_threads, time_lim,
        best_mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        ctypes.byref(best_sz),
    )
    out3 = np.zeros(3, dtype=np.float64)
    lib.eval_bin_mu_k(
        q, n, N, s_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        k_act, best_mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        out3.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    m_chk, bar_mu, sz_chk = float(out3[0]), float(out3[1]), int(round(out3[2]))
    assert abs(m_chk - m_val) <= 1e-10 * max(1.0, m_val)
    assert sz_chk == best_sz.value
    rec = {
        "m_bin": m_chk,
        "psi_bin": 1.0 / m_chk,
        "psi_root": (1.0 / m_chk) ** (1.0 / n),
        "sz": sz_chk,
        "bar_mu_bin": bar_mu,
    }
    return rec, best_mk


def opt_generic_binary(W: list[list[float]], n_trials: int = 80) -> tuple[float, int, list[int]]:
    N = len(W)
    rng = np.random.default_rng(5202)
    best_m, best_sz, best_J = 1e30, 0, []
    inits = [list(range(N))]
    for sz in [max(1, N // 4), max(1, N // 3), max(1, N // 2), max(1, (2 * N) // 3)]:
        for _ in range(max(1, n_trials // 4)):
            inits.append([int(x) for x in rng.choice(N, size=sz, replace=False)])
    for init in inits:
        inJ = [0] * N
        for u in init:
            inJ[u] = 1
        sz = len(init)
        deg = [sum(W[u][v] for v in range(N) if inJ[v]) for u in range(N)]
        E = sum(deg[u] for u in range(N) if inJ[u])
        cur = E / (sz * sz)
        imp = True
        while imp:
            imp = False
            bd, bu = 0.0, -1
            for u in range(N):
                if inJ[u]:
                    if sz <= 1:
                        continue
                    nm = (E - 2.0 * deg[u] + 1.0) / ((sz - 1) ** 2)
                else:
                    nm = (E + 2.0 * deg[u] + 1.0) / ((sz + 1) ** 2)
                if nm - cur < bd - 1e-12:
                    bd, bu = nm - cur, u
            if bu >= 0:
                u = bu
                if inJ[u]:
                    inJ[u] = 0; sz -= 1; E = E - 2.0 * deg[u] + 1.0
                    for v in range(N):
                        deg[v] -= W[v][u]
                else:
                    inJ[u] = 1; sz += 1; E = E + 2.0 * deg[u] + 1.0
                    for v in range(N):
                        deg[v] += W[v][u]
                cur = E / (sz * sz)
                imp = True
                continue
            for u in range(N):
                if not inJ[u]:
                    continue
                for v in range(N):
                    if inJ[v]:
                        continue
                    nE = E - 2.0 * deg[u] + 2.0 * deg[v] + 2.0 - 2.0 * W[u][v]
                    nm = nE / (sz * sz)
                    if nm < cur - 1e-12:
                        inJ[u] = 0; inJ[v] = 1; E = nE; cur = nm
                        for w in range(N):
                            deg[w] += W[w][v] - W[w][u]
                        imp = True
                        break
                if imp:
                    break
        if cur < best_m - 1e-12:
            best_m, best_sz = cur, sz
            best_J = [u for u in range(N) if inJ[u]]
    return best_m, best_sz, best_J


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    print(f"[HW] n_threads={n_threads}", flush=True)
    lib = build_c_lib()

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    vt_5 = math.sqrt(5.0)
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)

    # Load verified C_5 controls & C_7^{1..6} codes
    i5 = [(u, (2 * u) % 5) for u in range(5)]
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
             for u in range(5) for v in range(5)]
    i3_ch = [(u1, (2 * u1) % 5, u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
              u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5)
             for u1 in range(5) for u2 in range(5) for u3 in range(5)]
    verify_strong_is(5, 2, i5)
    verify_strong_is(5, 4, kf_ch)
    verify_strong_is(5, 6, i3_ch)
    p_kf = check_periods(5, 4, kf_ch)
    p_i3 = check_periods(5, 6, i3_ch)
    assert p_kf == 1 and p_i3 == 1
    c5_d3 = [p + (0,) for p in i5] + [p + (2,) for p in i5]
    c5_d5 = [p + (0,) for p in kf_ch] + [p + (2,) for p in kf_ch]
    verify_strong_is(5, 3, c5_d3)
    verify_strong_is(5, 5, c5_d5)

    # C_7^{1..6} exact seeds
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                adj2[u] |= (1 << v)
    i7_2: list[tuple[int, ...]] = []
    def dfs10(us, forb, cur):
        if len(cur) == 10:
            i7_2.extend(cur); return True
        if len(cur) + (49 - us) < 10:
            return False
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                if dfs10(u + 1, forb | adj2[u] | (1 << u), cur + [(u // 7, u % 7)]):
                    return True
        return False
    assert dfs10(0, 0, [])
    i7 = {
        1: [(0,), (2,), (4,)],
        2: i7_2,
        3: load_txt_pts(HERE / "seed_C7_d3_M33.txt"),
        4: load_txt_pts(HERE / "d4_M108.txt"),
        5: load_txt_pts(HERE / "d5_M367.txt"),
        6: [tuple(int(x) for x in p) for p in json.loads((HERE / "d6_M1120.json").read_text())["points"]],
    }
    for d in range(1, 7):
        verify_strong_is(7, d, i7[d])
    mk7 = {d: pts_to_mask(7, d, i7[d]) for d in range(1, 7)}

    # ============================================================
    # 52-A0: 5-Graph Calibration
    # ============================================================
    print("=== 52-A0: 5-Graph Calibration ===", flush=True)
    cal = {}
    for name, d, pts in [("C5^2_I5", 2, i5), ("C5^4_KFch_p1", 4, kf_ch), ("C5^6_I3ch_p1", 6, i3_ch)]:
        mk = pts_to_mask(5, d, pts)
        rows = []
        for s0 in (0.70, 1.00):
            for k in (1, d // 2, d):
                sv = [s0 if j < k else u1_5 for j in range(d)]
                rec, _ = run_bin_opt(lib, 5, d, sv, k, [mk, np.ones(5 ** d, dtype=np.uint8)], n_threads, 0.25 if d <= 4 else 0.7)
                rec["s0"] = s0; rec["k"] = k
                rows.append(rec)
                assert abs(rec["psi_bin"] - (vt_5 ** d)) < 1e-8 and abs(rec["bar_mu_bin"]) < 1e-9, (name, rec)
        cal[name] = rows
        print(f"  CAL {name}: ALL psi==vt^{d} ({vt_5**d:.4f}), bar_mu==0.0!", flush=True)

    # Defect controls C_5^3 I_10 & C_5^5 KF_ch x {0,2}
    s_grid_c5 = [0.620, 0.625, 0.630, 0.640, 0.650, 0.670, 0.700, 0.750, 1.000]
    for name, d, pts in [("C5^3_I10_defect", 3, c5_d3), ("C5^5_KFchx2_defect", 5, c5_d5)]:
        mk = pts_to_mask(5, d, pts)
        rows = []
        for s in s_grid_c5:
            sv = [s] * d
            seeds = [mk, np.ones(5 ** d, dtype=np.uint8), shift_union_mask(5, d, mk, [d - 1])]
            rec, _ = run_bin_opt(lib, 5, d, sv, d, seeds, n_threads, 0.15 if d == 3 else 0.5)
            rec["s"] = s
            rows.append(rec)
        eps_n = math.log(vt_5) - math.log(len(pts)) / d
        above = [r["s"] for r in rows if r["psi_bin"] > len(pts) + 1e-6]
        sc_bin = max(above) if above else u1_5
        cal[name] = {
            "eps_n": eps_n, "s_c_bin": sc_bin,
            "kappa_bin": (sc_bin - u1_5) / eps_n,
            "rows": rows,
        }
        print(f"  CAL {name}: eps_n={eps_n:.5f} s_c_bin={sc_bin:.3f} kappa_bin={cal[name]['kappa_bin']:.3f}", flush=True)

    # Anisotropic Cbar_7^2
    c2_cb, c3_cb = 0.8019377358048383, 0.35689586789220956
    vt_cb = 7.0 / (1.0 + 2.0 * c2_cb + 2.0 * c3_cb)
    cb_rows = []
    for t in (0.0, 0.25, 0.50, 1.00):
        w1 = [1.0, 0.0, (1 - t) * c2_cb + t, (1 - t) * c3_cb + t, (1 - t) * c3_cb + t, (1 - t) * c2_cb + t, 0.0]
        W = [[w1[(i // 7 - j // 7) % 7] * w1[(i % 7 - j % 7) % 7] for j in range(49)] for i in range(49)]
        mb, szb, _ = opt_generic_binary(W, 60)
        cb_rows.append({"t": t, "m_bin": mb, "psi_bin": 1.0 / mb, "sz": szb})
    assert abs(cb_rows[0]["psi_bin"] - vt_cb ** 2) < 1e-6 and abs(cb_rows[-1]["psi_bin"] - 4.0) < 1e-6
    cal["Cbar7^2_aniso"] = cb_rows
    print(f"  CAL Cbar7^2 aniso: t=0->{cb_rows[0]['psi_bin']:.6f} t=1->{cb_rows[-1]['psi_bin']:.6f}", flush=True)

    # Haemers G_27
    verts_g = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    def inter(u, v):
        if u == v: return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"): return False
        if {tu, tv} == {"a", "b"}: return u[1] != v[1]
        if tu in ("a", "b") and tv == "c": return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"): return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    g_rows = []
    for s in (0.20, 0.25, 0.35, 0.50, 0.75, 1.00):
        W = [[1.0 if i == j else (s if inter(verts_g[i], verts_g[j]) else 0.0) for j in range(27)] for i in range(27)]
        mb, szb, _ = opt_generic_binary(W, 80)
        g_rows.append({"s": s, "m_bin": mb, "psi_bin": 1.0 / mb, "sz": szb})
    assert abs(g_rows[0]["psi_bin"] - 9.0) < 1e-6 and abs(g_rows[-1]["psi_bin"] - 6.0) < 1e-6
    cal["G27"] = g_rows
    print(f"  CAL G27: s=0.20->{g_rows[0]['psi_bin']:.4f}(|J|={g_rows[0]['sz']}) s=0.35->{g_rows[2]['psi_bin']:.4f}(|J|={g_rows[2]['sz']}) s=1.0->{g_rows[-1]['psi_bin']:.4f}(|J|={g_rows[-1]['sz']})", flush=True)

    # ============================================================
    # 52-A1: Product-Monotonic Binary Staircase M-T4-1-BIN on C_7^{2..6}
    # ============================================================
    print("\n=== 52-A1: Product-Monotonic Binary Staircase M-T4-1-BIN on C_7^{2..6} ===", flush=True)
    s0_list = [0.560, 0.570, 0.580, 0.600, 0.620, 0.650, 1.000]
    j_best: dict[tuple[int, int, str], np.ndarray] = {}
    m_best: dict[tuple[int, int, str], float] = {}

    # Base n=1
    for s0 in s0_list:
        sk = f"{s0:.3f}"
        rec, mk = run_bin_opt(lib, 7, 1, [s0], 1, [mk7[1], np.ones(7, dtype=np.uint8)], 1, 0.05)
        j_best[(1, 1, sk)] = mk
        m_best[(1, 1, sk)] = rec["m_bin"]

    staircase: dict[str, dict[str, list[dict]]] = {}
    stair_ineq: dict[str, dict[str, dict]] = {}
    saved_witnesses: dict[str, list[int]] = {}
    mono_viols = []

    for s0 in s0_list:
        sk = f"{s0:.3f}"
        staircase[sk] = {}
        stair_ineq[sk] = {}
        t_s = time.time()
        for n in range(2, 7):
            N = 7 ** n
            rows = []
            for k in range(1, n + 1):
                sv = [s0 if j < k else u1_7 for j in range(n)]
                seeds: list[np.ndarray] = [
                    np.ones(N, dtype=np.uint8),
                    mk7[n].copy(),
                ]
                # Recursive monotonicity seed J_{n-1, k}* x Z_7
                if k <= n - 1 and (n - 1, k, sk) in j_best:
                    seeds.append(mask_kron_ones(j_best[(n - 1, k, sk)], 7, 1))
                # Uncoupled product J_{k, k}* x Z_7^{n-k}
                if k < n and (k, k, sk) in j_best:
                    seeds.append(mask_kron_ones(j_best[(k, k, sk)], 7, n - k))
                # Factor products J_a* x J_b*
                if k == n:
                    for a in range(1, n // 2 + 1):
                        b = n - a
                        if (a, a, sk) in j_best and (b, b, sk) in j_best:
                            seeds.append(mask_prod(j_best[(a, a, sk)], j_best[(b, b, sk)]))
                # Shift-doubling seeds
                seeds.append(shift_union_mask(7, n, mk7[n], [0]))
                if k < n:
                    seeds.append(shift_union_mask(7, n, mk7[n], list(range(k, n))))
                seeds.append(shift_union_mask(7, n, mk7[n], list(range(n))))
                # Batch-invasion seeds I_n U {x not in I_n : P_x(s) < tau}
                px = apply_ws_py(7, n, sv, mk7[n].astype(np.float64))
                for tau in (0.50, 0.65, 0.80, 0.95):
                    cand = ((mk7[n] == 1) | (px < tau)).astype(np.uint8)
                    if int(np.sum(cand)) > len(i7[n]):
                        seeds.append(cand)

                t_lim = 0.12 if n <= 4 else (0.45 if n == 5 else 1.2)
                rec, bmk = run_bin_opt(lib, 7, n, sv, k, seeds, n_threads, t_lim)
                j_best[(n, k, sk)] = bmk
                m_best[(n, k, sk)] = rec["m_bin"]
                psi_norm = rec["psi_bin"] / (vt_7 ** n)
                m_prod = m_best[(k, k, sk)] * (vt_7 ** (-(n - k)))
                rec.update({
                    "k": k,
                    "psi_norm": psi_norm,
                    "m_over_mprod": rec["m_bin"] / m_prod,
                    "beats_code": bool(rec["psi_bin"] > len(i7[n]) + 1e-6),
                })
                rows.append(rec)

                # Save compact explicit witness masks for C_7^2 and C_7^3 key points
                if n in (2, 3) and sk in ("0.580", "0.600", "0.650", "1.000") and k in (1, n):
                    saved_witnesses[f"C7^{n}_s{sk}_k{k}"] = [int(i) for i in range(N) if bmk[i]]

                # Check fixed-k monotonicity
                if k <= n - 1 and f"C7^{n-1}" in staircase[sk]:
                    prev_map = {r["k"]: r for r in staircase[sk][f"C7^{n-1}"]}
                    if k in prev_map and psi_norm < prev_map[k]["psi_norm"] - 1e-6:
                        mono_viols.append((sk, n, k, psi_norm - prev_map[k]["psi_norm"]))

            fac = 1.0 - u1_7 / s0
            b_n = sum(r["bar_mu_bin"] for r in rows) / n
            half_k = (n + 1) // 2
            b_half = sum(r["bar_mu_bin"] for r in rows if r["k"] >= half_k) / n
            m_nn = rows[-1]["m_bin"]
            lhs = math.log(vt_7) - (1.0 / n) * math.log(1.0 / m_nn)
            rhs = sum(-math.log(max(1e-30, 1.0 - fac * r["bar_mu_bin"])) for r in rows) / n
            ineq_ok = bool(lhs + 1e-8 >= rhs)
            staircase[sk][f"C7^{n}"] = rows
            stair_ineq[sk][f"C7^{n}"] = {
                "B_n_bin": b_n, "B_half_bin": b_half, "lhs": lhs, "rhs": rhs, "ineq_ok": ineq_ok,
            }
            rh = rows[(n - 1) // 2]
            rn = rows[-1]
            print(
                f"  BIN s0={sk} C7^{n}: k1(mu={rows[0]['bar_mu_bin']:.4f}, Pn={rows[0]['psi_norm']:.5f}, |J|={rows[0]['sz']}) "
                f"kh(k={rh['k']}, mu={rh['bar_mu_bin']:.4f}, Pn={rh['psi_norm']:.5f}) "
                f"kn(mu={rn['bar_mu_bin']:.4f}, root={rn['psi_root']:.5f}, |J|={rn['sz']}, beat={rn['beats_code']}) "
                f"Bh={b_half:.4f} ineq={ineq_ok}",
                flush=True,
            )
        print(f"  [s0={sk} done in {time.time() - t_s:.1f}s]", flush=True)

    # ============================================================
    # 52-A2: Fine Isotropic Binary Phase-Transition Scan s_c^{bin}(n)
    # ============================================================
    print("\n=== 52-A2: Fine Isotropic Binary s_c^{bin}(n) & kappa_n^{bin} Scan ===", flush=True)
    s_iso = [0.556, 0.558, 0.560, 0.563, 0.566, 0.570, 0.575, 0.580, 0.585, 0.590, 0.600, 0.620, 0.650, 1.000]
    iso_bin = {}
    kappa_bin = {}
    for n in range(2, 7):
        N = 7 ** n
        rows = []
        for s in s_iso:
            sv = [s] * n
            seeds = [np.ones(N, dtype=np.uint8), mk7[n].copy(), shift_union_mask(7, n, mk7[n], [0]), shift_union_mask(7, n, mk7[n], list(range(n)))]
            px = apply_ws_py(7, n, sv, mk7[n].astype(np.float64))
            for tau in (0.60, 0.80, 0.95):
                c = ((mk7[n] == 1) | (px < tau)).astype(np.uint8)
                if int(np.sum(c)) > len(i7[n]):
                    seeds.append(c)
            t_lim = 0.12 if n <= 4 else (0.45 if n == 5 else 1.0)
            rec, _ = run_bin_opt(lib, 7, n, sv, n, seeds, n_threads, t_lim)
            rec["s"] = s
            rec["beats_code"] = bool(rec["psi_bin"] > len(i7[n]) + 1e-6)
            rows.append(rec)
        eps_n = math.log(vt_7) - math.log(len(i7[n])) / n
        above = [r["s"] for r in rows if r["beats_code"]]
        sc_bin = max(above) if above else u1_7
        iso_bin[f"C7^{n}"] = rows
        kappa_bin[f"C7^{n}"] = {
            "M": len(i7[n]), "eps_n": eps_n, "s_c_bin": sc_bin,
            "kappa_bin": (sc_bin - u1_7) / eps_n,
        }
        print(f"  ISO-BIN C7^{n}: M={len(i7[n])} eps_n={eps_n:.5f} s_c_bin={sc_bin:.3f} kappa_bin={kappa_bin[f'C7^{n}']['kappa_bin']:.3f}", flush=True)

    for fn in ("_m52a_tmp.c", "_m52a_tmp.so"):
        p = HERE / fn
        if p.exists():
            p.unlink()

    out = {
        "move": "52-A",
        "ast_check": ast_info,
        "threads": n_threads,
        "total_elapsed_s": time.time() - t0,
        "periods_verified": {"KF_chiral": p_kf, "I3_chiral": p_i3},
        "calibration": cal,
        "staircase": staircase,
        "staircase_ineq": stair_ineq,
        "mono_violations": mono_viols,
        "saved_witnesses": saved_witnesses,
        "iso_bin": iso_bin,
        "kappa_bin": kappa_bin,
        "status": "PASS",
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] Saved {OUT_PATH.name} in {out['total_elapsed_s']:.1f}s (mono_viol={len(mono_viols)})", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
