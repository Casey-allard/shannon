#!/usr/bin/env python3
r"""Move 68-A (wick 32c CPU): Erratum-Fixed M-T4-1a-BIN C99 Engine, s_c^bin Scan & C_7^7.

Fixes Move 67-A's tid % 4 seed-skipping erratum (where sid=0 [I_n] was skipped whenever
n_seeds == 4, causing C_7^5 s0=0.5924, 0.600 to miss I_367 = 367.0000!) AND adds the
balanced 2+2 split-triple (H^perp)^2 seed for C_7^6 k=4 (exact 1272.9559).

Runs:
  0. Calibration controls: C_5^2 (5.0, mu=0) and C_5^4 (25.0, mu=0, KF_chiral & I_5^2).
  1. Erratum-fixed s_0 phase-transition scan (k=n) on C_7^{2..6}:
     s_0 in [0.565, 0.575, 0.580, 0.582, 0.585, 0.592412, 0.600].
  2. Erratum-fixed k=1..n staircase at s_0=0.580 on C_7^{3,4,5,6} (0 misses vs hp & I_n).
  3. NEW C_7^7 (N=823,543, I_3686, 16c OpenMP): k=7 s_0 scan + staircase k=4,5,6,7 @ 0.580.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP, ZERO Galois closure.
"""
from __future__ import annotations

import ast
import ctypes
import hashlib
import itertools
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m68a_out.json"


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


C_M68A_SRC = r"""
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

static void build_stencil(
    int q, int n, int k_act, const double *s_vec,
    int *d_coords, double *wt_s, int *act_h, int *n_st_out
) {
    int n_st = 1;
    for (int j = 0; j < n; j++) n_st *= 3;
    int idx = 0;
    for (int m = 0; m < n_st; m++) {
        int t = m, is_zero = 1, ah = 0;
        double w = 1.0;
        for (int j = 0; j < n; j++) {
            int r = t % 3; t /= 3;
            int dc = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
            if (dc != 0) {
                is_zero = 0; w *= s_vec[j];
                if (j < k_act) ah++;
            }
            d_coords[idx * n + j] = dc;
        }
        if (is_zero) continue;
        wt_s[idx] = w; act_h[idx] = ah; idx++;
    }
    *n_st_out = idx;
}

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

void run_mt41_bin_fixed(
    int q, int n, int N, int k_act, const double *s_vec,
    int n_seeds, const int *seed_offsets, const int *seed_lens, const int *seed_flat,
    int n_threads, int64_t steps_per_thread, int K_cand, int max_pass, uint64_t base_seed,
    double *best_psi_out, double *best_Q_out, int *best_sz_out, double *best_mu_out,
    int *drift_err_out, uint64_t *best_bits_out, int *best_seed_id_out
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

        /* FIXED SEED ASSIGNMENT: every seed runs UNPERTURBED on tid < n_seeds! */
        int sid = -1;
        int n_pert_cap = (n_threads >= 24) ? 24 : (n_threads * 3 / 4);
        if (n_seeds > 0 && tid < n_seeds) {
            sid = tid;
            int off = seed_offsets[sid], slen = seed_lens[sid];
            for (int i = 0; i < slen; i++) {
                int x = seed_flat[off + i];
                if (!is_in_bits(bits, x)) toggle_bit(bits, x);
            }
        } else if (n_seeds > 0 && tid < n_pert_cap) {
            sid = tid % n_seeds;
            int off = seed_offsets[sid], slen = seed_lens[sid];
            for (int i = 0; i < slen; i++) {
                int x = seed_flat[off + i];
                if (!is_in_bits(bits, x)) toggle_bit(bits, x);
            }
            int n_flip = slen / 6;
            if (n_flip < 1) n_flip = 1;
            if (n_flip > 250) n_flip = 250;
            for (int f = 0; f < n_flip; f++) {
                toggle_bit(bits, (int)(splitmix64(&rng) % (uint64_t)N));
            }
        } else {
            double p_init = (N >= 16807) ? (0.005 + 0.15 * u01(&rng)) : (0.04 + 0.35 * u01(&rng));
            for (int x = 0; x < N; x++) if (u01(&rng) < p_init) toggle_bit(bits, x);
        }
        if (popcount_bits(bits, nwords) == 0) toggle_bit(bits, 0);

        int sz = 0; double Q = 0.0, mu_tmp = 0.0;
        recompute_from_bits(bits, q, n, N, k_act, n_st, d_coords, wt_s, act_h, stride, deg, &sz, &Q, &mu_tmp);
        double psi = (double)sz * (double)sz / Q;
        double best_psi_loc = psi;
        memcpy(best_bits_loc, bits, (size_t)nwords * sizeof(uint64_t));

        double T_hi = (tid < n_seeds) ? (0.0005 * psi) : (0.002 * psi * (0.5 + 3.0 * u01(&rng)));
        double T_lo = 1e-6 * psi;
        int64_t cyc = steps_per_thread / 3;
        if (cyc < 500) cyc = 500;

        for (int64_t step = 0; step < steps_per_thread; step++) {
            double cpos = (double)(step % cyc) / (double)cyc;
            double temp = T_hi * pow(T_lo / T_hi, cpos);
            uint64_t rv = splitmix64(&rng) % 100;

            if (rv < 85) {
                int n_try = (rv < 60) ? K_cand : 1;
                int best_x = -1, best_sn = 0, best_in = 0;
                double best_p = -1.0, best_Qn = 0.0;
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
                int szc = 0; double Qc = 0.0, mc = 0.0;
                recompute_from_bits(bits, q, n, N, k_act, n_st, d_coords, wt_s, act_h, stride, deg, &szc, &Qc, &mc);
                sz = szc; Q = Qc; psi = (double)sz * (double)sz / Q;
            }
        }

        memcpy(bits, best_bits_loc, (size_t)nwords * sizeof(uint64_t));
        recompute_from_bits(bits, q, n, N, k_act, n_st, d_coords, wt_s, act_h, stride, deg, &sz, &Q, &mu_tmp);
        psi = (double)sz * (double)sz / Q;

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

        int sz_fin = 0; double Q_fin = 0.0, mu_fin = 0.0;
        recompute_from_bits(bits, q, n, N, k_act, n_st, d_coords, wt_s, act_h, stride, deg, &sz_fin, &Q_fin, &mu_fin);
        double psi_fin = (double)sz_fin * (double)sz_fin / Q_fin;
        int my_drift = (sz_fin != sz || fabs(Q_fin - Q) > 1e-5 * Q_fin + 1e-6) ? 1 : 0;

        #pragma omp critical
        {
            if (my_drift) g_drift = 1;
            if (psi_fin > g_best_psi) {
                g_best_psi = psi_fin; g_best_Q = Q_fin;
                g_best_sz = sz_fin; g_best_mu = mu_fin; g_best_sid = sid;
                memcpy(g_best_bits, bits, (size_t)nwords * sizeof(uint64_t));
            }
        }
        free(bits); free(best_bits_loc); free(deg);
    }

    *best_psi_out = g_best_psi; *best_Q_out = g_best_Q;
    *best_sz_out = g_best_sz; *best_mu_out = g_best_mu;
    *drift_err_out = g_drift; *best_seed_id_out = g_best_sid;
    memcpy(best_bits_out, g_best_bits, (size_t)nwords * sizeof(uint64_t));
    free(d_coords); free(wt_s); free(act_h); free(g_best_bits);
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "lib_m68a.c"
    so_path = HERE / "lib_m68a.so"
    c_path.write_text(C_M68A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.run_mt41_bin_fixed.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.c_int, ctypes.c_int64, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int),
    ]
    lib.run_mt41_bin_fixed.restype = None
    return lib


def coords_to_idx(c: tuple[int, ...], q: int) -> int:
    v = 0; mul = 1
    for x in c:
        v += (x % q) * mul; mul *= q
    return v


def idx_to_coords(idx: int, q: int, n: int) -> tuple[int, ...]:
    out = [0] * n; t = idx
    for j in range(n):
        out[j] = t % q; t //= q
    return tuple(out)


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


def build_i7_2() -> list[tuple[int, ...]]:
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                adj2[u] |= (1 << v)
    out: list[tuple[int, ...]] = []
    def dfs(us: int, forb: int, cur: list[tuple[int, ...]]) -> bool:
        if len(cur) == 10:
            out.extend(cur); return True
        if len(cur) + (49 - us) < 10:
            return False
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                if dfs(u + 1, forb | adj2[u] | (1 << u), cur + [(u // 7, u % 7)]):
                    return True
        return False
    assert dfs(0, 0, [])
    return out


def make_hp_lin(n: int, tri1: tuple[int, int, int], tri2: tuple[int, int, int] | None = None) -> list[int]:
    """Build exact H^perp x V_{n-3} or (H^perp)^2 x V_{n-6} placed on arbitrary triples."""
    a, b, c = tri1
    pts = []
    if tri2 is None:
        free_ax = [j for j in range(n) if j not in (a, b, c)]
        for x in itertools.product(range(7), repeat=n - 1):
            vals = [0] * n
            p = 0
            for j in range(n):
                if j == c:
                    continue
                vals[j] = x[p]; p += 1
            vals[c] = (-(vals[a] + 2 * vals[b]) * 5) % 7
            pts.append(coords_to_idx(tuple(vals), 7))
    else:
        d, e, f = tri2
        for x in itertools.product(range(7), repeat=n - 2):
            vals = [0] * n
            p = 0
            for j in range(n):
                if j in (c, f):
                    continue
                vals[j] = x[p]; p += 1
            vals[c] = (-(vals[a] + 2 * vals[b]) * 5) % 7
            vals[f] = (-(vals[d] + 2 * vals[e]) * 5) % 7
            pts.append(coords_to_idx(tuple(vals), 7))
    return pts


def make_hp_times_is(i_sub: list[tuple[int, ...]]) -> list[int]:
    pts = []
    for x0 in range(7):
        for x1 in range(7):
            x2 = (-(x0 + 2 * x1) * 5) % 7
            for t in i_sub:
                pts.append(coords_to_idx((x0, x1, x2) + t, 7))
    return pts


def pack_seeds(seeds: list[list[int]]):
    offsets, lens, flat = [], [], []
    for s in seeds:
        offsets.append(len(flat)); lens.append(len(s)); flat.extend(s)
    return (
        len(seeds),
        np.array(offsets, dtype=np.int32),
        np.array(lens, dtype=np.int32),
        np.array(flat, dtype=np.int32),
    )


def bits_to_list(bits: np.ndarray, N: int) -> list[int]:
    out = []
    for wi, word in enumerate(bits.tolist()):
        m = int(word)
        while m:
            lsb = m & -m
            idx = (wi << 6) + lsb.bit_length() - 1
            if idx < N:
                out.append(idx)
            m ^= lsb
    return out


def analytic_hp_prod(n: int, k: int, s0: float, u1: float) -> tuple[float, float]:
    sv = [s0 if j < k else u1 for j in range(n)]
    best_psi = -1.0; best_mu = 0.0
    if n >= 3:
        for tri in itertools.combinations(range(n), 3):
            ts = set(tri)
            p1 = 1.0 + 2.0 * sv[tri[0]] * sv[tri[1]] * sv[tri[2]]
            psi = 49.0 / p1
            for j in range(n):
                if j not in ts:
                    psi *= 7.0 / (1.0 + 2.0 * sv[j])
            if psi > best_psi:
                best_psi = psi
                if k > 0:
                    m1 = 2.0 * sv[tri[0]] * sv[tri[1]] * sv[tri[2]] * sum(1 for j in tri if j < k) / p1
                    mv = sum(2.0 * sv[j] / (1.0 + 2.0 * sv[j]) for j in range(n) if j < k and j not in ts)
                    best_mu = (m1 + mv) / k
                else:
                    best_mu = 0.0
        if n in (6, 7):
            for t1 in itertools.combinations(range(n), 3):
                rem = [j for j in range(n) if j not in t1]
                for t2 in itertools.combinations(rem, 3):
                    p1 = 1.0 + 2.0 * sv[t1[0]] * sv[t1[1]] * sv[t1[2]]
                    p2 = 1.0 + 2.0 * sv[t2[0]] * sv[t2[1]] * sv[t2[2]]
                    psi = (49.0 / p1) * (49.0 / p2)
                    extra = [j for j in rem if j not in t2]
                    for j in extra:
                        psi *= 7.0 / (1.0 + 2.0 * sv[j])
                    if psi > best_psi:
                        best_psi = psi
                        if k > 0:
                            m1 = 2.0 * sv[t1[0]] * sv[t1[1]] * sv[t1[2]] * sum(1 for j in t1 if j < k) / p1
                            m2 = 2.0 * sv[t2[0]] * sv[t2[1]] * sv[t2[2]] * sum(1 for j in t2 if j < k) / p2
                            mv = sum(2.0 * sv[j] / (1.0 + 2.0 * sv[j]) for j in extra if j < k)
                            best_mu = (m1 + m2 + mv) / k
                        else:
                            best_mu = 0.0
    return best_psi, best_mu


def run_opt(lib, q, n, k, s0, u1, seeds, n_threads, steps, Kc, max_pass, rng_seed, save_J=False) -> dict:
    N = q ** n
    nwords = (N + 63) >> 6
    s_vec = np.array([s0 if j < k else u1 for j in range(n)], dtype=np.float64)
    n_s, offs, lens, flat = pack_seeds(seeds)
    bp = ctypes.c_double(0.0); bq = ctypes.c_double(0.0); bs = ctypes.c_int(0)
    bm = ctypes.c_double(0.0); dr = ctypes.c_int(0); bsid = ctypes.c_int(-1)
    bb = np.zeros(nwords, dtype=np.uint64)
    t0 = time.perf_counter()
    lib.run_mt41_bin_fixed(
        q, n, N, k, s_vec.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n_s, offs.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        lens.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        flat.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        n_threads, steps, Kc, max_pass, rng_seed,
        ctypes.byref(bp), ctypes.byref(bq), ctypes.byref(bs), ctypes.byref(bm),
        ctypes.byref(dr), bb.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)), ctypes.byref(bsid),
    )
    elapsed = time.perf_counter() - t0
    assert dr.value == 0, f"DRIFT in C_{q}^{n} k={k} s0={s0}"
    J = bits_to_list(bb, N)
    assert len(J) == bs.value
    rec = {
        "q": q, "n": n, "k": k, "s0": round(s0, 6),
        "psi": float(bp.value), "psi_root": float(bp.value ** (1.0 / n)),
        "Q": float(bq.value), "sz": int(bs.value), "bar_mu": float(bm.value),
        "best_seed_id": int(bsid.value), "elapsed_s": round(elapsed, 3),
        "J_sha16": hashlib.sha256(",".join(str(x) for x in J).encode("ascii")).hexdigest()[:16],
    }
    if save_J:
        rec["J"] = J
    return rec


def main() -> None:
    t_all = time.perf_counter()
    ast_res = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_res}", flush=True)
    lib = compile_c99_lib()

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)

    i7_pts = {
        2: build_i7_2(),
        3: load_txt_pts(HERE / "seed_C7_d3_M33.txt"),
        4: load_txt_pts(HERE / "d4_M108.txt"),
        5: load_txt_pts(HERE / "d5_M367.txt"),
        6: [tuple(int(x) for x in p) for p in json.loads((HERE / "d6_M1120.json").read_text())["points"]],
        7: load_txt_pts(HERE / "d7_M3686.txt"),
    }
    for d in (2, 3, 4, 5):
        verify_strong_is(7, d, i7_pts[d])
    assert [len(i7_pts[d]) for d in (2, 3, 4, 5, 6, 7)] == [10, 33, 108, 367, 1120, 3686]
    i7_idx = {d: [coords_to_idx(p, 7) for p in pts] for d, pts in i7_pts.items()}

    # 0. C_5 Controls
    i5_2 = [coords_to_idx((u, (2 * u) % 5), 5) for u in range(5)]
    kf_ch = [coords_to_idx((u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5), 5)
             for u in range(5) for v in range(5)]
    c5_2_r = run_opt(lib, 5, 2, 2, 0.70, u1_5, [i5_2], 32, 30000, 12, 60, 68001, save_J=True)
    c5_4_r = run_opt(lib, 5, 4, 4, 0.70, u1_5, [kf_ch], 32, 40000, 12, 60, 68002)
    assert abs(c5_2_r["psi"] - 5.0) < 1e-8 and abs(c5_4_r["psi"] - 25.0) < 1e-8
    print(f"[CAL] C5^2={c5_2_r['psi']:.6f} C5^4={c5_4_r['psi']:.6f} (mu=0)", flush=True)

    # Precompute H^perp seeds
    hp3 = make_hp_lin(3, (0, 1, 2))
    hp4 = make_hp_lin(4, (0, 1, 2))
    hp4_is = make_hp_times_is([(0,), (2,), (4,)])
    hp5 = make_hp_lin(5, (0, 1, 2))
    hp5_is = make_hp_times_is(i7_pts[2])
    hp6_std = make_hp_lin(6, (0, 1, 2), (3, 4, 5))
    hp6_split_3 = make_hp_lin(6, (0, 1, 3), (2, 4, 5)) # 2+1 & 1+2 for k=3
    hp6_split_4 = make_hp_lin(6, (0, 1, 4), (2, 3, 5)) # 2+1 & 2+1 for k=4!
    hp6_is = make_hp_times_is(i7_pts[3])
    hp7_std = make_hp_lin(7, (0, 1, 2), (3, 4, 5))
    hp7_s4 = make_hp_lin(7, (0, 1, 4), (2, 3, 5))      # balanced 2+2 for k=4
    hp7_s5 = make_hp_lin(7, (0, 1, 5), (2, 3, 4))      # 2+3 for k=5
    hp7_s6 = make_hp_lin(7, (0, 1, 2), (3, 4, 6))      # 3+2+1 for k=6
    hp7_is = make_hp_times_is(i7_pts[4][:108])

    seeds_map = {
        2: [i7_idx[2]],
        3: [i7_idx[3], hp3],
        4: [i7_idx[4], hp4, hp4_is],
        5: [i7_idx[5], hp5, hp5_is],
        6: [i7_idx[6], hp6_std, hp6_split_3, hp6_split_4, hp6_is],
        7: [i7_idx[7], hp7_std, hp7_s4, hp7_s5, hp7_s6, hp7_is],
    }

    # 1. Erratum-Fixed Phase Transition Scan (k=n) on C_7^{2..6}
    print("=== 68-A1: Erratum-Fixed s_c^bin Scan (k=n) on C_7^{2..6} ===", flush=True)
    s0_grid = [0.565, 0.575, 0.580, 0.582, 0.585, 0.592412, 0.600]
    slice_kn = {}
    misses_total = 0
    for n in (2, 3, 4, 5, 6):
        steps = 100_000 if n <= 4 else (40_000 if n == 5 else 8_000)
        Kc = 12 if n <= 5 else 8
        mp = 60 if n <= 4 else (20 if n == 5 else 6)
        rows = []
        for s0 in s0_grid:
            r = run_opt(lib, 7, n, n, s0, u1_7, seeds_map[n], 32, steps, Kc, mp, 68100 + n * 100 + int(s0 * 1000), save_J=(n <= 3))
            hp_psi, hp_mu = analytic_hp_prod(n, n, s0, u1_7)
            in_sz = len(i7_idx[n])
            ref = max(float(in_sz), hp_psi if hp_psi > 0 else 0.0)
            ok = r["psi"] >= ref - 1e-5
            if not ok:
                misses_total += 1
            r["hp_prod_psi"] = round(hp_psi, 6) if hp_psi > 0 else None
            r["hp_prod_root"] = round(hp_psi ** (1.0 / n), 6) if hp_psi > 0 else None
            r["in_sz"] = in_sz
            r["ge_ref_ok"] = bool(ok)
            r["regime"] = "INDEP_SET" if r["bar_mu"] < 1e-9 else ("LOW_MU_HALO" if r["bar_mu"] < 0.15 else "FLUID")
            rows.append(r)
            print(f"  C7^{n} k={n} s0={s0:.6f}: Psi={r['psi']:.4f} (root={r['psi_root']:.5f}) |J|={r['sz']} mu={r['bar_mu']:.4f} [{r['regime']}] sid={r['best_seed_id']} ok={ok}", flush=True)
        slice_kn[f"C7^{n}"] = rows

    # 2. Erratum-Fixed Staircase at s_0=0.580 on C_7^{3,4,5,6}
    print("\n=== 68-A2: Erratum-Fixed Staircase s_0=0.580 on C_7^{3..6} ===", flush=True)
    staircases = {}
    for n, ks, steps, Kc, mp in [
        (3, [1, 2, 3], 100_000, 12, 60),
        (4, [1, 2, 3, 4], 100_000, 12, 60),
        (5, [1, 2, 3, 4, 5], 40_000, 12, 20),
        (6, [3, 4, 5, 6], 8_000, 8, 6),
    ]:
        rows = []
        prev = 1e30; mono_v = 0; hp_m = 0
        for k in ks:
            r = run_opt(lib, 7, n, k, 0.580, u1_7, seeds_map[n], 32, steps, Kc, mp, 68300 + n * 100 + k, save_J=(n <= 4))
            hp_psi, hp_mu = analytic_hp_prod(n, k, 0.580, u1_7)
            ok = r["psi"] >= max(hp_psi, float(len(i7_idx[n]))) - 1e-5
            if not ok:
                hp_m += 1; misses_total += 1
            if r["psi"] > prev + 1e-5:
                mono_v += 1
            prev = r["psi"]
            r["hp_prod_psi"] = round(hp_psi, 6); r["hp_prod_mu"] = round(hp_mu, 6); r["ge_ref_ok"] = bool(ok)
            rows.append(r)
            print(f"  STAIR C7^{n} k={k}: Psi={r['psi']:.4f} (root={r['psi_root']:.5f}) |J|={r['sz']} mu={r['bar_mu']:.4f} hp={hp_psi:.4f} ok={ok}", flush=True)
        staircases[f"C7^{n}"] = {"n": n, "s0": 0.580, "mono_viols": mono_v, "misses": hp_m, "rows": rows}

    # 3. NEW C_7^7 (N = 823,543, I_3686, 16 OpenMP threads)
    print("\n=== 68-A3: NEW C_7^7 (N=823,543, I_3686) ===", flush=True)
    c7_7_kn = []
    for s0 in (0.565, 0.580, 0.592412, 0.600):
        r = run_opt(lib, 7, 7, 7, s0, u1_7, seeds_map[7], 16, 4000, 6, 2, 68500 + int(s0 * 1000), save_J=False)
        hp_psi, hp_mu = analytic_hp_prod(7, 7, s0, u1_7)
        ok = r["psi"] >= max(hp_psi, 3686.0) - 1e-4
        if not ok:
            misses_total += 1
        r["hp_prod_psi"] = round(hp_psi, 6); r["hp_prod_root"] = round(hp_psi ** (1.0 / 7.0), 6)
        r["in_sz"] = 3686; r["ge_ref_ok"] = bool(ok)
        c7_7_kn.append(r)
        print(f"  C7^7 k=7 s0={s0:.6f}: Psi={r['psi']:.4f} (root={r['psi_root']:.5f}) |J|={r['sz']} mu={r['bar_mu']:.4f} hp={r['hp_prod_root']} ok={ok} t={r['elapsed_s']:.2f}s", flush=True)
    slice_kn["C7^7"] = c7_7_kn

    c7_7_st = []
    prev = 1e30; mv7 = 0; hm7 = 0
    for k in (4, 5, 6, 7):
        r = run_opt(lib, 7, 7, k, 0.580, u1_7, seeds_map[7], 16, 4000, 6, 2, 68600 + k, save_J=False)
        hp_psi, hp_mu = analytic_hp_prod(7, k, 0.580, u1_7)
        ok = r["psi"] >= max(hp_psi, 3686.0) - 1e-4
        if not ok:
            hm7 += 1; misses_total += 1
        if r["psi"] > prev + 1e-4:
            mv7 += 1
        prev = r["psi"]
        r["hp_prod_psi"] = round(hp_psi, 6); r["hp_prod_mu"] = round(hp_mu, 6); r["ge_ref_ok"] = bool(ok)
        c7_7_st.append(r)
        print(f"  STAIR C7^7 k={k}: Psi={r['psi']:.4f} (root={r['psi_root']:.5f}) |J|={r['sz']} mu={r['bar_mu']:.4f} hp={hp_psi:.4f} ok={ok} t={r['elapsed_s']:.2f}s", flush=True)
    staircases["C7^7"] = {"n": 7, "s0": 0.580, "mono_viols": mv7, "misses": hm7, "rows": c7_7_st}

    assert misses_total == 0, f"Reference misses detected: {misses_total}"

    out = {
        "campaign": "move68_68a_mt41_bin_c7n7_and_sc_transition",
        "ast_check": ast_res,
        "erratum_fixed": "Move 67-A tid%4 skipped sid=0 (I_n) when n_seeds==4; fixed via tid<n_seeds exact unperturbed seeds",
        "u1_5": u1_5, "u1_7": u1_7, "vt_7": vt_7,
        "calibration": {"C5^2": c5_2_r, "C5^4": c5_4_r},
        "misses_total": misses_total,
        "slice_kn": slice_kn,
        "staircases_s0_0580": staircases,
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
