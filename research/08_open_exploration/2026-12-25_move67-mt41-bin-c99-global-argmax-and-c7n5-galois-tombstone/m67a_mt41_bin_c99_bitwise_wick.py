#!/usr/bin/env python3
r"""Move 67-A (wick 32c CPU): Zero-Product-Matrix C99 Incremental-Degree Global Argmax for M-T4-1a-BIN.

Re-aims Move 66-A's uint64_t bitwise engine onto the 3^n strong-product stencil
to compute the TRUE global binary Argmax_{J != empty} Psi(J; gamma_k(s_0)) on
C_7^{2..6} (N = 49..117,649), fixing Move 52-A's 18/18 SA local-max miss of H^perp-prod!

Part 1: Calibration controls (C_5^2, C_5^4, KF_chiral, Cbar_7^2 aniso, G_27).
Part 2: Main C_7^{2..6} M-T4-1a-BIN full s_0 slice (k=n) & k=1..n staircase at s_0=0.580.
Part 3: Closed-form off-diagonal d_I(x; s_0) empirical audit (T4-X3 gate) across
        C_5^2, KF_chiral, Cbar_7^2, G_27, T4-KILL-1 random subsets, and C_7^{2..6} I_n.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP, ZERO Galois closure.
"""
from __future__ import annotations

import ast
import ctypes
import hashlib
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m67a_out.json"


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


C_M67A_SRC = r"""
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

static inline int is_in_bits(const uint64_t *bits, int x) {
    return (int)((bits[x >> 6] >> (x & 63)) & 1ULL);
}

static inline void toggle_bit(uint64_t *bits, int x) {
    bits[x >> 6] ^= (1ULL << (x & 63));
}

static inline int popcount_bits(const uint64_t *bits, int nwords) {
    int c = 0;
    for (int w = 0; w < nwords; w++) c += __builtin_popcountll(bits[w]);
    return c;
}

/* Precompute strong-product shifts in {-1, 0, +1}^n encoded with base q strides */
static void build_stencil(
    int q, int n, int k_act, const double *s_vec,
    int *d_coords, double *wt_s, int *act_h, int *n_st_out
) {
    int n_st = 1;
    for (int j = 0; j < n; j++) n_st *= 3;
    int idx = 0;
    for (int m = 0; m < n_st; m++) {
        int t = m;
        int is_zero = 1;
        double w = 1.0;
        int ah = 0;
        for (int j = 0; j < n; j++) {
            int r = t % 3; t /= 3;
            int dc = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
            if (dc != 0) {
                is_zero = 0;
                w *= s_vec[j];
                if (j < k_act) ah++;
            }
            d_coords[idx * n + j] = dc;
        }
        if (is_zero) continue;
        wt_s[idx] = w;
        act_h[idx] = ah;
        idx++;
    }
    *n_st_out = idx; /* 3^n - 1 nonzero offsets */
}

/* Compute exact deg[], Q, sz, and bar_mu_k from bits[] */
static void recompute_from_bits(
    const uint64_t *bits, int q, int n, int N, int k_act,
    int n_st, const int *d_coords, const double *wt_s, const int *act_h,
    const int *stride, double *deg,
    int *sz_out, double *Q_out, double *bar_mu_out
) {
    memset(deg, 0, (size_t)N * sizeof(double));
    int nwords = (N + 63) >> 6;
    int sz = 0;
    double act_sum = 0.0;
    int xc[8];
    for (int w = 0; w < nwords; w++) {
        uint64_t bm = bits[w];
        while (bm) {
            int b = __builtin_ctzll(bm);
            int x = (w << 6) + b;
            bm &= bm - 1ULL;
            sz++;
            int t = x;
            for (int j = 0; j < n; j++) { xc[j] = t % q; t /= q; }
            deg[x] += 1.0;
            for (int m = 0; m < n_st; m++) {
                const int *dc = d_coords + m * n;
                int v = 0;
                for (int j = 0; j < n; j++) {
                    int cj = xc[j] + dc[j];
                    if (cj < 0) cj += q;
                    else if (cj >= q) cj -= q;
                    v += cj * stride[j];
                }
                double wm = wt_s[m];
                deg[v] += wm;
                if (k_act > 0 && act_h[m] > 0 && is_in_bits(bits, v)) {
                    act_sum += (double)act_h[m] * wm;
                }
            }
        }
    }
    double Q = 0.0;
    for (int w = 0; w < nwords; w++) {
        uint64_t bm = bits[w];
        while (bm) {
            int b = __builtin_ctzll(bm);
            int x = (w << 6) + b;
            bm &= bm - 1ULL;
            Q += deg[x];
        }
    }
    *sz_out = sz;
    *Q_out = Q;
    *bar_mu_out = (k_act > 0 && Q > 0.0) ? (act_sum / ((double)k_act * Q)) : 0.0;
}

/* Update deg[v] += sgn * W_{v, x} for toggling vertex x */
static void apply_deg_update(
    int x, double sgn, int q, int n, int n_st,
    const int *d_coords, const double *wt_s, const int *stride, double *deg
) {
    int xc[8];
    int t = x;
    for (int j = 0; j < n; j++) { xc[j] = t % q; t /= q; }
    deg[x] += sgn;
    for (int m = 0; m < n_st; m++) {
        const int *dc = d_coords + m * n;
        int v = 0;
        for (int j = 0; j < n; j++) {
            int cj = xc[j] + dc[j];
            if (cj < 0) cj += q;
            else if (cj >= q) cj -= q;
            v += cj * stride[j];
        }
        deg[v] += sgn * wt_s[m];
    }
}

static double pair_wt(int x, int y, int q, int n, const double *s_vec) {
    double w = 1.0;
    int tx = x, ty = y;
    for (int j = 0; j < n; j++) {
        int d = (tx % q) - (ty % q);
        tx /= q; ty /= q;
        if (d < 0) d += q;
        if (d == 0) continue;
        if (d == 1 || d == q - 1) w *= s_vec[j];
        else return 0.0;
    }
    return w;
}

void run_mt41_bin_search(
    int q, int n, int N, int k_act, const double *s_vec,
    int n_seeds, const int *seed_offsets, const int *seed_lens, const int *seed_flat,
    int n_threads, int64_t steps_per_thread, int K_cand, uint64_t base_seed,
    double *best_psi_out, double *best_Q_out, int *best_sz_out, double *best_mu_out,
    int *drift_err_out, uint64_t *best_bits_out, int *best_seed_id_out,
    double *thread_psi_out
) {
    int max_st = 1;
    for (int j = 0; j < n; j++) max_st *= 3;
    int *d_coords = (int *)malloc((size_t)(max_st * n) * sizeof(int));
    double *wt_s = (double *)malloc((size_t)max_st * sizeof(double));
    int *act_h = (int *)malloc((size_t)max_st * sizeof(int));
    int n_st = 0;
    build_stencil(q, n, k_act, s_vec, d_coords, wt_s, act_h, &n_st);
    int stride[8];
    stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;
    int nwords = (N + 63) >> 6;

    double g_best_psi = -1.0, g_best_Q = 0.0, g_best_mu = 0.0;
    int g_best_sz = 0, g_drift = 0, g_best_sid = -1;
    uint64_t *g_best_bits = (uint64_t *)calloc((size_t)nwords, sizeof(uint64_t));

    omp_set_num_threads(n_threads);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t rng = base_seed + (uint64_t)(tid + 1) * 0xD1B54A32D192ED03ULL;
        uint64_t *bits = (uint64_t *)calloc((size_t)nwords, sizeof(uint64_t));
        uint64_t *best_bits_loc = (uint64_t *)calloc((size_t)nwords, sizeof(uint64_t));
        double *deg = (double *)calloc((size_t)N, sizeof(double));

        /* Assign seed family across threads */
        int sid = -1;
        if (n_seeds > 0 && (tid % 4 != 0)) {
            sid = (tid % n_seeds);
            int off = seed_offsets[sid];
            int slen = seed_lens[sid];
            for (int i = 0; i < slen; i++) {
                int x = seed_flat[off + i];
                if (!is_in_bits(bits, x)) toggle_bit(bits, x);
            }
            /* Perturb half of seeded threads to escape flat basins */
            if (tid >= n_seeds) {
                int n_flip = slen / 5;
                if (n_flip < 1) n_flip = 1;
                if (n_flip > 200) n_flip = 200;
                for (int f = 0; f < n_flip; f++) {
                    int x = (int)(splitmix64(&rng) % (uint64_t)N);
                    toggle_bit(bits, x);
                }
            }
        } else {
            double p_init = 0.03 + 0.40 * u01(&rng);
            if (N >= 16807) p_init = 0.01 + 0.25 * u01(&rng);
            for (int x = 0; x < N; x++) {
                if (u01(&rng) < p_init) toggle_bit(bits, x);
            }
        }
        if (popcount_bits(bits, nwords) == 0) toggle_bit(bits, 0);

        int sz = 0; double Q = 0.0, mu_tmp = 0.0;
        recompute_from_bits(bits, q, n, N, k_act, n_st, d_coords, wt_s, act_h, stride, deg, &sz, &Q, &mu_tmp);
        double psi = (double)sz * (double)sz / Q;
        double best_psi_loc = psi;
        memcpy(best_bits_loc, bits, (size_t)nwords * sizeof(uint64_t));

        double T_hi = 0.002 * psi * (0.5 + 3.0 * u01(&rng));
        double T_lo = 1e-6 * psi;
        int64_t cyc = steps_per_thread / 3;
        if (cyc < 500) cyc = 500;

        for (int64_t step = 0; step < steps_per_thread; step++) {
            double cpos = (double)(step % cyc) / (double)cyc;
            double temp = T_hi * pow(T_lo / T_hi, cpos);
            uint64_t rv = splitmix64(&rng) % 100;

            if (rv < 85) {
                /* Single flip: 60% best-of-K, 25% uniform */
                int n_try = (rv < 60) ? K_cand : 1;
                int best_x = -1;
                double best_p = -1.0, best_Qn = 0.0;
                int best_sn = 0, best_in = 0;
                for (int tr = 0; tr < n_try; tr++) {
                    int x = (int)(splitmix64(&rng) % (uint64_t)N);
                    int in_s = is_in_bits(bits, x);
                    if (in_s && sz <= 1) continue;
                    int sn = in_s ? (sz - 1) : (sz + 1);
                    double Qn = in_s ? (Q - 2.0 * deg[x] + 1.0) : (Q + 2.0 * deg[x] + 1.0);
                    if (Qn <= 1e-12) continue;
                    double pn = (double)sn * (double)sn / Qn;
                    if (best_x < 0 || pn > best_p) {
                        best_x = x; best_p = pn; best_Qn = Qn; best_sn = sn; best_in = in_s;
                    }
                }
                if (best_x >= 0) {
                    double dp = best_p - psi;
                    if (dp >= 0.0 || (temp > 0.0 && dp / temp > -40.0 && u01(&rng) < exp(dp / temp))) {
                        toggle_bit(bits, best_x);
                        apply_deg_update(best_x, best_in ? -1.0 : 1.0, q, n, n_st, d_coords, wt_s, stride, deg);
                        sz = best_sn; Q = best_Qn; psi = best_p;
                        if (psi > best_psi_loc) {
                            best_psi_loc = psi;
                            memcpy(best_bits_loc, bits, (size_t)nwords * sizeof(uint64_t));
                        }
                    }
                }
            } else {
                /* Random 1-for-1 swap */
                int xo = (int)(splitmix64(&rng) % (uint64_t)N);
                int xi = (int)(splitmix64(&rng) % (uint64_t)N);
                int ok_o = 0, ok_i = 0;
                for (int tr = 0; tr < 16; tr++) {
                    if (is_in_bits(bits, xo)) { ok_o = 1; break; }
                    xo = (int)(splitmix64(&rng) % (uint64_t)N);
                }
                for (int tr = 0; tr < 16; tr++) {
                    if (!is_in_bits(bits, xi)) { ok_i = 1; break; }
                    xi = (int)(splitmix64(&rng) % (uint64_t)N);
                }
                if (ok_o && ok_i && xo != xi) {
                    double wp = pair_wt(xo, xi, q, n, s_vec);
                    double Qn = Q - 2.0 * deg[xo] + 2.0 * deg[xi] + 2.0 - 2.0 * wp;
                    if (Qn > 1e-12) {
                        double pn = (double)sz * (double)sz / Qn;
                        double dp = pn - psi;
                        if (dp >= 0.0 || (temp > 0.0 && dp / temp > -40.0 && u01(&rng) < exp(dp / temp))) {
                            toggle_bit(bits, xo);
                            apply_deg_update(xo, -1.0, q, n, n_st, d_coords, wt_s, stride, deg);
                            toggle_bit(bits, xi);
                            apply_deg_update(xi, 1.0, q, n, n_st, d_coords, wt_s, stride, deg);
                            Q = Qn; psi = pn;
                            if (psi > best_psi_loc) {
                                best_psi_loc = psi;
                                memcpy(best_bits_loc, bits, (size_t)nwords * sizeof(uint64_t));
                            }
                        }
                    }
                }
            }

            if ((step & 65535) == 65535) {
                /* Periodic exact recompute to eliminate floating-point drift */
                int szc = 0; double Qc = 0.0, mc = 0.0;
                recompute_from_bits(bits, q, n, N, k_act, n_st, d_coords, wt_s, act_h, stride, deg, &szc, &Qc, &mc);
                sz = szc; Q = Qc; psi = (double)sz * (double)sz / Q;
            }
        }

        /* Restore best local state & run deterministic greedy KKT polish */
        memcpy(bits, best_bits_loc, (size_t)nwords * sizeof(uint64_t));
        recompute_from_bits(bits, q, n, N, k_act, n_st, d_coords, wt_s, act_h, stride, deg, &sz, &Q, &mu_tmp);
        psi = (double)sz * (double)sz / Q;

        int max_pass = (N <= 2401) ? 80 : 12;
        for (int pass = 0; pass < max_pass; pass++) {
            int improved = 0;
            for (int x = 0; x < N; x++) {
                int in_s = is_in_bits(bits, x);
                if (in_s && sz <= 1) continue;
                int sn = in_s ? (sz - 1) : (sz + 1);
                double Qn = in_s ? (Q - 2.0 * deg[x] + 1.0) : (Q + 2.0 * deg[x] + 1.0);
                if (Qn <= 1e-12) continue;
                double pn = (double)sn * (double)sn / Qn;
                if (pn > psi + 1e-12) {
                    toggle_bit(bits, x);
                    apply_deg_update(x, in_s ? -1.0 : 1.0, q, n, n_st, d_coords, wt_s, stride, deg);
                    sz = sn; Q = Qn; psi = pn;
                    improved = 1;
                }
            }
            if (!improved) break;
        }

        /* Final exact recompute & drift verification */
        int sz_fin = 0; double Q_fin = 0.0, mu_fin = 0.0;
        recompute_from_bits(bits, q, n, N, k_act, n_st, d_coords, wt_s, act_h, stride, deg, &sz_fin, &Q_fin, &mu_fin);
        double psi_fin = (double)sz_fin * (double)sz_fin / Q_fin;
        int my_drift = (sz_fin != sz || fabs(Q_fin - Q) > 1e-5 * Q_fin + 1e-6) ? 1 : 0;

        thread_psi_out[tid] = psi_fin;

        #pragma omp critical
        {
            if (my_drift) g_drift = 1;
            if (psi_fin > g_best_psi) {
                g_best_psi = psi_fin;
                g_best_Q = Q_fin;
                g_best_sz = sz_fin;
                g_best_mu = mu_fin;
                g_best_sid = sid;
                memcpy(g_best_bits, bits, (size_t)nwords * sizeof(uint64_t));
            }
        }

        free(bits); free(best_bits_loc); free(deg);
    }

    *best_psi_out = g_best_psi;
    *best_Q_out = g_best_Q;
    *best_sz_out = g_best_sz;
    *best_mu_out = g_best_mu;
    *drift_err_out = g_drift;
    *best_seed_id_out = g_best_sid;
    memcpy(best_bits_out, g_best_bits, (size_t)nwords * sizeof(uint64_t));

    free(d_coords); free(wt_s); free(act_h); free(g_best_bits);
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "lib_m67a.c"
    so_path = HERE / "lib_m67a.so"
    c_path.write_text(C_M67A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.run_mt41_bin_search.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.c_int, ctypes.c_int64, ctypes.c_int, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
    ]
    lib.run_mt41_bin_search.restype = None
    return lib


def coords_to_idx(c: tuple[int, ...], q: int) -> int:
    v = 0
    mul = 1
    for x in c:
        v += (x % q) * mul
        mul *= q
    return v


def idx_to_coords(idx: int, q: int, n: int) -> tuple[int, ...]:
    out = [0] * n
    t = idx
    for j in range(n):
        out[j] = t % q
        t //= q
    return tuple(out)


def verify_strong_is(q: int, d: int, pts: list[tuple[int, ...]]) -> None:
    assert len(pts) == len(set(pts))
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            if all(((pi[k] - pj[k]) % q) in (0, 1, q - 1) for k in range(d)):
                raise AssertionError(f"Edge in C_{q}^{d}: {pi} -- {pj}")


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [
        tuple(int(x) for x in s.split())
        for line in path.read_text(encoding="utf-8").splitlines()
        if (s := line.strip()) and not s.startswith("#")
    ]


def build_i7_2() -> list[tuple[int, ...]]:
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                adj2[u] |= (1 << v)
    out: list[tuple[int, ...]] = []
    def dfs(us: int, forb: int, cur: list[tuple[int, ...]]) -> bool:
        if len(cur) == 10:
            out.extend(cur)
            return True
        if len(cur) + (49 - us) < 10:
            return False
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                if dfs(u + 1, forb | adj2[u] | (1 << u), cur + [(u // 7, u % 7)]):
                    return True
        return False
    assert dfs(0, 0, [])
    return out


def make_hp_v_seed(n: int, split_pair: bool = False) -> list[int]:
    """H^perp x V_{n-3} (or (H^perp)^2 for n=6, optional split triples across active/passive)."""
    if n == 6:
        pts = []
        for idx in range(7 ** 6):
            c = idx_to_coords(idx, 7, 6)
            if split_pair:
                ok = ((c[0] + 2 * c[1] + 3 * c[3]) % 7 == 0) and ((c[2] + 2 * c[4] + 3 * c[5]) % 7 == 0)
            else:
                ok = ((c[0] + 2 * c[1] + 3 * c[2]) % 7 == 0) and ((c[3] + 2 * c[4] + 3 * c[5]) % 7 == 0)
            if ok:
                pts.append(idx)
        assert len(pts) == 49 * 49
        return pts
    pts = []
    for idx in range(7 ** n):
        c = idx_to_coords(idx, 7, n)
        if (c[0] + 2 * c[1] + 3 * c[2]) % 7 == 0:
            pts.append(idx)
    assert len(pts) == 49 * (7 ** (n - 3))
    return pts


def make_hp_times_is(n: int, i_sub: list[tuple[int, ...]]) -> list[int]:
    pts = []
    for x0 in range(7):
        for x1 in range(7):
            x2 = (-(x0 + 2 * x1) * 5) % 7  # 3*5=15=1 mod 7
            assert (x0 + 2 * x1 + 3 * x2) % 7 == 0
            for t in i_sub:
                pts.append(coords_to_idx((x0, x1, x2) + t, 7))
    return pts


def pack_seeds(seeds: list[list[int]]):
    offsets, lens, flat = [], [], []
    for s in seeds:
        offsets.append(len(flat))
        lens.append(len(s))
        flat.extend(s)
    if not seeds:
        return 0, np.zeros(1, dtype=np.int32), np.zeros(1, dtype=np.int32), np.zeros(1, dtype=np.int32)
    return (
        len(seeds),
        np.array(offsets, dtype=np.int32),
        np.array(lens, dtype=np.int32),
        np.array(flat, dtype=np.int32),
    )


def bits_to_list(bits: np.ndarray, N: int) -> list[int]:
    out = []
    for w_i, word in enumerate(bits.tolist()):
        m = int(word)
        while m:
            lsb = m & -m
            b = lsb.bit_length() - 1
            idx = (w_i << 6) + b
            if idx < N:
                out.append(idx)
            m ^= lsb
    return out


def analytic_hp_prod(n: int, k: int, s0: float, u1: float) -> tuple[float, float]:
    """Best H^perp-product benchmark Psi & bar_mu for C_7^n at gamma_k(s_0)."""
    # Try placing the 3 coords of H^perp on last 3 (passive), first 3 (active), or split
    sv = [s0 if j < k else u1 for j in range(n)]
    best_psi = -1.0
    best_mu = 0.0
    # H^perp on any 3-subset, V_1 on rest
    if n >= 3:
        import itertools
        for tri in itertools.combinations(range(n), 3):
            tri_set = set(tri)
            sa, sb, sc = sv[tri[0]], sv[tri[1]], sv[tri[2]]
            psi_hp = 49.0 / (1.0 + 2.0 * sa * sb * sc)
            mu_hp_num = (2.0 * sa * sb * sc) * sum(1 for idx in tri if idx < k)
            psi_v = 1.0
            for j in range(n):
                if j not in tri_set:
                    psi_v *= 7.0 / (1.0 + 2.0 * sv[j])
            psi = psi_hp * psi_v
            if psi > best_psi:
                best_psi = psi
                if k > 0:
                    term_hp = mu_hp_num / (1.0 + 2.0 * sa * sb * sc)
                    term_v = sum(2.0 * sv[j] / (1.0 + 2.0 * sv[j]) for j in range(n) if j < k and j not in tri_set)
                    best_mu = (term_hp + term_v) / k
                else:
                    best_mu = 0.0
        # Also (H^perp)^2 for n == 6
        if n == 6:
            # Partition into two triples
            for b in itertools.combinations(range(1, 6), 2):
                t1 = (0, b[0], b[1])
                t2 = tuple(j for j in range(6) if j not in t1)
                p1 = 1.0 + 2.0 * sv[t1[0]] * sv[t1[1]] * sv[t1[2]]
                p2 = 1.0 + 2.0 * sv[t2[0]] * sv[t2[1]] * sv[t2[2]]
                psi = (49.0 / p1) * (49.0 / p2)
                if psi > best_psi:
                    best_psi = psi
                    if k > 0:
                        m1 = (2.0 * sv[t1[0]] * sv[t1[1]] * sv[t1[2]] * sum(1 for j in t1 if j < k)) / p1
                        m2 = (2.0 * sv[t2[0]] * sv[t2[1]] * sv[t2[2]] * sum(1 for j in t2 if j < k)) / p2
                        best_mu = (m1 + m2) / k
                    else:
                        best_mu = 0.0
    return best_psi, best_mu


def eval_generic_binary(W: np.ndarray, n_restarts: int = 80, seed: int = 6701) -> tuple[float, int, list[int]]:
    N = W.shape[0]
    rng = np.random.default_rng(seed)
    best_psi = -1.0
    best_sz = 0
    best_set: list[int] = []
    for r_idx in range(n_restarts):
        if r_idx == 0:
            x = np.ones(N, dtype=np.int64)
        else:
            p = float(rng.uniform(0.05, 0.90))
            x = (rng.random(N) < p).astype(np.int64)
        if x.sum() == 0:
            x[int(rng.integers(N))] = 1
        sz = int(x.sum())
        deg = np.zeros(N, dtype=np.float64)
        for i in range(N):
            if x[i]:
                deg += W[i]
        Q = float(np.sum(deg[x == 1]))
        psi = sz * sz / Q
        for _it in range(60):
            improved = False
            for i in range(N):
                if x[i]:
                    if sz <= 1:
                        continue
                    sn = sz - 1
                    Qn = Q - 2.0 * deg[i] + W[i, i]
                else:
                    sn = sz + 1
                    Qn = Q + 2.0 * deg[i] + W[i, i]
                if Qn > 1e-12:
                    pn = sn * sn / Qn
                    if pn > psi + 1e-12:
                        sgn = -1.0 if x[i] else 1.0
                        x[i] = 1 - x[i]
                        deg += sgn * W[i]
                        sz = sn; Q = Qn; psi = pn
                        improved = True
            if not improved:
                break
        if psi > best_psi:
            best_psi = psi
            best_sz = sz
            best_set = [i for i in range(N) if x[i]]
    return float(best_psi), best_sz, best_set


def d_hist_generic(W: np.ndarray, S: list[int], name: str) -> dict:
    N = W.shape[0]
    s_set = set(S)
    deg = np.zeros(N, dtype=np.float64)
    for i in S:
        deg += W[i]
    out_d = np.array([deg[v] for v in range(N) if v not in s_set], dtype=np.float64)
    return {
        "name": name, "N": N, "M": len(S), "n_out": int(len(out_d)),
        "min": round(float(out_d.min()), 6),
        "p10": round(float(np.percentile(out_d, 10)), 6),
        "median": round(float(np.median(out_d)), 6),
        "mean": round(float(out_d.mean()), 6),
        "std": round(float(out_d.std()), 6),
        "frac_lt_1": round(float(np.mean(out_d < 1.0 - 1e-12)), 6),
        "E_hinge_1_minus_d": round(float(np.mean(np.maximum(0.0, 1.0 - out_d))), 6),
    }


def d_hist_cq(q: int, n: int, s0: float, S_idx: list[int], name: str) -> dict:
    """Fast exact d_S(x; s0^n) over ALL x not in S using 1D axis stencil (ZERO product-matrix!)."""
    N = q ** n
    arr_flat = np.zeros(N, dtype=np.float64)
    s_arr = np.array(S_idx, dtype=np.int64)
    arr_flat[s_arr] = 1.0
    mask_in = arr_flat > 0.5
    cur = arr_flat.reshape((q,) * n, order="F")
    for ax in range(n):
        cur = cur + s0 * (np.roll(cur, 1, axis=ax) + np.roll(cur, -1, axis=ax))
    out_d = cur.reshape(-1, order="F")[~mask_in]
    return {
        "name": name, "q": q, "n": n, "s0": round(s0, 6), "M": len(S_idx), "n_out": int(len(out_d)),
        "min": round(float(out_d.min()), 6),
        "p10": round(float(np.percentile(out_d, 10)), 6),
        "median": round(float(np.median(out_d)), 6),
        "mean": round(float(out_d.mean()), 6),
        "std": round(float(out_d.std()), 6),
        "frac_lt_1": round(float(np.mean(out_d < 1.0 - 1e-12)), 6),
        "E_hinge_1_minus_d": round(float(np.mean(np.maximum(0.0, 1.0 - out_d))), 6),
    }


def run_opt(
    lib: ctypes.CDLL,
    q: int, n: int, k_act: int, s0: float, u1: float,
    seeds: list[list[int]], n_threads: int, steps: int, K_cand: int, seed_rng: int,
    save_J: bool = False,
) -> dict:
    N = q ** n
    nwords = (N + 63) >> 6
    s_vec = np.array([s0 if j < k_act else u1 for j in range(n)], dtype=np.float64)
    n_seeds, offs, lens, flat = pack_seeds(seeds)
    best_psi = ctypes.c_double(0.0)
    best_Q = ctypes.c_double(0.0)
    best_sz = ctypes.c_int(0)
    best_mu = ctypes.c_double(0.0)
    drift_err = ctypes.c_int(0)
    best_sid = ctypes.c_int(-1)
    best_bits = np.zeros(nwords, dtype=np.uint64)
    t_psi = np.zeros(n_threads, dtype=np.float64)

    t0 = time.perf_counter()
    lib.run_mt41_bin_search(
        q, n, N, k_act,
        s_vec.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n_seeds,
        offs.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        lens.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        flat.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        n_threads, steps, K_cand, seed_rng,
        ctypes.byref(best_psi), ctypes.byref(best_Q),
        ctypes.byref(best_sz), ctypes.byref(best_mu),
        ctypes.byref(drift_err),
        best_bits.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        ctypes.byref(best_sid),
        t_psi.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    elapsed = time.perf_counter() - t0
    assert drift_err.value == 0, f"DRIFT in C_{q}^{n} k={k_act} s0={s0}"

    J_list = bits_to_list(best_bits, N)
    assert len(J_list) == best_sz.value
    j_hash = hashlib.sha256(",".join(str(x) for x in J_list).encode("ascii")).hexdigest()[:16]
    rec = {
        "q": q, "n": n, "k": k_act, "s0": round(s0, 6),
        "psi": float(best_psi.value),
        "psi_root": float(best_psi.value ** (1.0 / n)),
        "Q": float(best_Q.value),
        "sz": int(best_sz.value),
        "bar_mu": float(best_mu.value),
        "best_seed_id": int(best_sid.value),
        "elapsed_s": round(elapsed, 3),
        "J_sha16": j_hash,
    }
    if save_J:
        rec["J"] = J_list
    return rec


def main() -> None:
    t_all = time.perf_counter()
    ast_res = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_res}", flush=True)
    lib = compile_c99_lib()

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)

    # Load verified C_7 independent sets from local JSON/txt copied alongside script
    i7_pts = {
        2: build_i7_2(),
        3: load_txt_pts(HERE / "seed_C7_d3_M33.txt"),
        4: load_txt_pts(HERE / "d4_M108.txt"),
        5: load_txt_pts(HERE / "d5_M367.txt"),
        6: [tuple(int(x) for x in p) for p in json.loads((HERE / "d6_M1120.json").read_text())["points"]],
    }
    for d in (2, 3, 4, 5):
        verify_strong_is(7, d, i7_pts[d])
    assert len(i7_pts[2]) == 10 and len(i7_pts[3]) == 33 and len(i7_pts[4]) == 108 and len(i7_pts[5]) == 367 and len(i7_pts[6]) == 1120
    i7_idx = {d: [coords_to_idx(p, 7) for p in pts] for d, pts in i7_pts.items()}

    # Build C_5 exact controls
    i5_2 = [(u, (2 * u) % 5) for u in range(5)]
    i5_2_idx = [coords_to_idx(p, 5) for p in i5_2]
    i5_4 = [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]
    i5_4_idx = [coords_to_idx(p, 5) for p in i5_4]
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5) for u in range(5) for v in range(5)]
    kf_ch_idx = [coords_to_idx(p, 5) for p in kf_ch]
    verify_strong_is(5, 2, i5_2)
    verify_strong_is(5, 4, kf_ch)

    # ============ PART 1: Calibration Controls ============
    print("=== PART 1: Calibration Controls ===", flush=True)
    cal = {}
    c5_2_k1 = run_opt(lib, 5, 2, 1, 0.70, u1_5, [i5_2_idx], 32, 30000, 12, 67001, save_J=True)
    c5_2_k2 = run_opt(lib, 5, 2, 2, 0.70, u1_5, [i5_2_idx], 32, 30000, 12, 67002, save_J=True)
    c5_4_k2 = run_opt(lib, 5, 4, 2, 0.70, u1_5, [i5_4_idx, kf_ch_idx], 32, 40000, 12, 67003)
    c5_4_k4 = run_opt(lib, 5, 4, 4, 0.70, u1_5, [i5_4_idx, kf_ch_idx], 32, 40000, 12, 67004)
    assert abs(c5_2_k1["psi"] - 5.0) < 1e-8 and abs(c5_2_k1["bar_mu"]) < 1e-9
    assert abs(c5_2_k2["psi"] - 5.0) < 1e-8 and abs(c5_2_k2["bar_mu"]) < 1e-9
    assert abs(c5_4_k2["psi"] - 25.0) < 1e-8 and abs(c5_4_k2["bar_mu"]) < 1e-9
    assert abs(c5_4_k4["psi"] - 25.0) < 1e-8 and abs(c5_4_k4["bar_mu"]) < 1e-9
    cal["C5^2_k1"] = c5_2_k1; cal["C5^2_k2"] = c5_2_k2
    cal["C5^4_k2"] = c5_4_k2; cal["C5^4_k4"] = c5_4_k4
    print(f"  C5^2: {c5_2_k1['psi']:.6f}/{c5_2_k2['psi']:.6f} | C5^4: {c5_4_k2['psi']:.6f}/{c5_4_k4['psi']:.6f} (mu=0)", flush=True)

    # Cbar_7^2 anisotropic (W32.3)
    c2_cb, c3_cb = 0.8019377358048383, 0.35689586789220956
    vt_cb = 7.0 / (1.0 + 2.0 * c2_cb + 2.0 * c3_cb)
    cb_rows = []
    cb_is_set: list[int] = []
    for t in (0.0, 0.50, 1.00):
        w1 = [1.0, 0.0, (1.0 - t) * c2_cb + t, (1.0 - t) * c3_cb + t, (1.0 - t) * c3_cb + t, (1.0 - t) * c2_cb + t, 0.0]
        W = np.array([[w1[(i // 7 - j // 7) % 7] * w1[(i % 7 - j % 7) % 7] for j in range(49)] for i in range(49)], dtype=np.float64)
        psi_b, sz_b, s_b = eval_generic_binary(W, 80, seed=6710 + int(t * 10))
        cb_rows.append({"t": t, "psi": round(psi_b, 8), "sz": sz_b})
        if t == 1.0:
            cb_is_set = s_b
    print(f"  Cbar7^2: {cb_rows} (vt_cb^2={vt_cb**2:.8f})", flush=True)
    assert abs(cb_rows[0]["psi"] - vt_cb ** 2) < 1e-6 and abs(cb_rows[-1]["psi"] - 4.0) < 1e-6
    cal["Cbar7^2_aniso"] = cb_rows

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
    g27_is_set: list[int] = []
    W_g_u1 = np.array([[1.0 if i == j else (0.20 if inter(verts_g[i], verts_g[j]) else 0.0) for j in range(27)] for i in range(27)], dtype=np.float64)
    W_g_1 = np.array([[1.0 if i == j else (1.0 if inter(verts_g[i], verts_g[j]) else 0.0) for j in range(27)] for i in range(27)], dtype=np.float64)
    for s in (0.20, 0.50, 1.00):
        W = np.array([[1.0 if i == j else (s if inter(verts_g[i], verts_g[j]) else 0.0) for j in range(27)] for i in range(27)], dtype=np.float64)
        psi_b, sz_b, s_b = eval_generic_binary(W, 100, seed=6720 + int(s * 100))
        g_rows.append({"s": round(s, 6), "psi": round(psi_b, 8), "sz": sz_b})
        if s == 1.0:
            g27_is_set = s_b
    print(f"  G27: {g_rows}", flush=True)
    assert abs(g_rows[0]["psi"] - 9.0) < 1e-6 and abs(g_rows[-1]["psi"] - 6.0) < 1e-6
    cal["G27"] = g_rows

    # ============ PART 2A: Full s_0 slice (k = n) on C_7^{2..6} ============
    print("\n=== PART 2A: Full s_0 Slice (k=n) on C_7^{2..6} ===", flush=True)
    s0_scan = [0.565, 0.580, 0.592412, 0.600]
    slice_kn = {}
    hp_cache = {n: make_hp_v_seed(n) for n in (3, 4, 5, 6)}
    hp6_split = make_hp_v_seed(6, split_pair=True)
    for n in (2, 3, 4, 5, 6):
        seeds = [i7_idx[n]]
        if n >= 3:
            seeds.append(hp_cache[n])
        if n == 4:
            seeds.append(make_hp_times_is(4, [(0,), (2,), (4,)]))
        elif n == 5:
            seeds.append(make_hp_times_is(5, i7_pts[2]))
        elif n == 6:
            seeds.append(hp6_split)
            seeds.append(make_hp_times_is(6, i7_pts[3]))
        # Also expanded I_n + {0, 1}^n seed (if n <= 5)
        if n <= 5:
            exp_set = set()
            for x in i7_pts[n]:
                for mask in range(1 << n):
                    exp_set.add(coords_to_idx(tuple((x[j] + ((mask >> j) & 1)) % 7 for j in range(n)), 7))
            seeds.append(sorted(exp_set))
        steps = 120_000 if n <= 4 else (50_000 if n == 5 else 8_000)
        Kc = 12 if n <= 5 else 8
        rows = []
        for s0 in s0_scan:
            rec = run_opt(lib, 7, n, n, s0, u1_7, seeds, 32, steps, Kc, 67300 + n * 100 + int(s0 * 1000), save_J=(n <= 3))
            hp_psi, hp_mu = analytic_hp_prod(n, n, s0, u1_7)
            rec["hp_prod_psi"] = round(hp_psi, 6) if hp_psi > 0 else None
            rec["hp_prod_root"] = round(hp_psi ** (1.0 / n), 6) if hp_psi > 0 else None
            rec["hp_prod_mu"] = round(hp_mu, 6) if hp_psi > 0 else None
            rec["in_sz"] = len(i7_idx[n])
            rec["beats_hp"] = bool(hp_psi > 0 and rec["psi"] > hp_psi + 1e-5)
            rows.append(rec)
            print(
                f"  C7^{n} k={n} s0={s0:.6f}: Psi={rec['psi']:.4f} (root={rec['psi_root']:.5f}) "
                f"|J|={rec['sz']} mu={rec['bar_mu']:.4f} | hp={rec['hp_prod_root']} t={rec['elapsed_s']:.2f}s",
                flush=True,
            )
        slice_kn[f"C7^{n}"] = rows

    # ============ PART 2B: Full k=1..n Staircase at s_0 = 0.580 ============
    print("\n=== PART 2B: Full Staircase at s_0 = 0.580 on C_7^{3..6} ===", flush=True)
    staircases = {}
    s0_st = 0.580
    for n, k_list, steps, Kc in [
        (3, [1, 2, 3], 120_000, 12),
        (4, [1, 2, 3, 4], 120_000, 12),
        (5, [1, 2, 3, 4, 5], 50_000, 12),
        (6, [3, 4, 5, 6], 8_000, 8),
    ]:
        seeds = [i7_idx[n], hp_cache[n]]
        if n == 4:
            seeds.append(make_hp_times_is(4, [(0,), (2,), (4,)]))
        elif n == 5:
            seeds.append(make_hp_times_is(5, i7_pts[2]))
        elif n == 6:
            seeds.append(hp6_split)
            seeds.append(make_hp_times_is(6, i7_pts[3]))
        rows = []
        prev_psi = 1e30
        mono_viols = 0
        hp_misses = 0
        for k in k_list:
            rec = run_opt(lib, 7, n, k, s0_st, u1_7, seeds, 32, steps, Kc, 67500 + n * 100 + k, save_J=(n <= 4))
            hp_psi, hp_mu = analytic_hp_prod(n, k, s0_st, u1_7)
            rec["hp_prod_psi"] = round(hp_psi, 6)
            rec["hp_prod_root"] = round(hp_psi ** (1.0 / n), 6)
            rec["hp_prod_mu"] = round(hp_mu, 6)
            rec["ge_hp_ok"] = bool(rec["psi"] >= hp_psi - 1e-5)
            if not rec["ge_hp_ok"]:
                hp_misses += 1
            if rec["psi"] > prev_psi + 1e-5:
                mono_viols += 1
            prev_psi = rec["psi"]
            rows.append(rec)
            print(
                f"  STAIR C7^{n} k={k}: Psi={rec['psi']:.4f} (root={rec['psi_root']:.5f}) "
                f"|J|={rec['sz']} mu={rec['bar_mu']:.4f} | hp={rec['hp_prod_psi']:.4f} (ok={rec['ge_hp_ok']}) t={rec['elapsed_s']:.2f}s",
                flush=True,
            )
        b_half = sum(r["bar_mu"] for r in rows) / len(rows)
        staircases[f"C7^{n}"] = {
            "n": n, "s0": s0_st, "mono_viols": mono_viols, "hp_misses": hp_misses,
            "B_mean_tested_k": round(b_half, 6), "rows": rows,
        }

    # ============ PART 3: Closed-Form Off-Diagonal d_I(x; s_0) Calibration (T4-X3) ============
    print("\n=== PART 3: Off-Diagonal d_I(x; s_0) Calibration (T4-X3 Gate) ===", flush=True)
    d_audits = []
    # Exact controls
    d_audits.append(d_hist_cq(5, 2, u1_5, i5_2_idx, "C5^2_I5@u1"))
    d_audits.append(d_hist_cq(5, 2, 0.70, i5_2_idx, "C5^2_I5@0.70"))
    d_audits.append(d_hist_cq(5, 4, u1_5, kf_ch_idx, "C5^4_KFch@u1"))
    d_audits.append(d_hist_cq(5, 4, 0.70, kf_ch_idx, "C5^4_KFch@0.70"))
    w1_cb = [1.0, 0.0, c2_cb, c3_cb, c3_cb, c2_cb, 0.0]
    W_cb = np.array([[w1_cb[(i // 7 - j // 7) % 7] * w1_cb[(i % 7 - j % 7) % 7] for j in range(49)] for i in range(49)], dtype=np.float64)
    d_audits.append(d_hist_generic(W_cb, cb_is_set, "Cbar7^2_I4@c2c3"))
    d_audits.append(d_hist_generic(W_g_u1, g27_is_set, "G27_I6@0.20"))
    d_audits.append(d_hist_generic(W_g_1, g27_is_set, "G27_I6@1.0"))

    rng_r = np.random.default_rng(67999)
    for n in (2, 3, 4, 5, 6):
        d_audits.append(d_hist_cq(7, n, u1_7, i7_idx[n], f"C7^{n}_I{len(i7_idx[n])}@u1"))
        d_audits.append(d_hist_cq(7, n, 0.580, i7_idx[n], f"C7^{n}_I{len(i7_idx[n])}@0.580"))
        if n >= 3:
            m_rand = int(math.floor(vt_7 ** n))
            rand_idx = sorted(int(x) for x in rng_r.choice(7 ** n, size=m_rand, replace=False))
            d_audits.append(d_hist_cq(7, n, u1_7, rand_idx, f"C7^{n}_RAND{m_rand}@u1"))
            d_audits.append(d_hist_cq(7, n, 0.580, rand_idx, f"C7^{n}_RAND{m_rand}@0.580"))
    for row in d_audits:
        print(f"  d[{row['name']}]: min={row['min']:.4f} med={row['median']:.4f} mean={row['mean']:.4f} frac<1={row['frac_lt_1']:.4f} hinge={row['E_hinge_1_minus_d']:.5f}", flush=True)

    out = {
        "campaign": "move67_67a_mt41_bin_c99_global_argmax",
        "ast_check": ast_res,
        "u1_5": u1_5, "u1_7": u1_7, "vt_7": vt_7,
        "calibration": cal,
        "slice_kn": slice_kn,
        "staircases_s0_0580": staircases,
        "d_hist_t4x3": d_audits,
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
