#!/usr/bin/env python3
r"""Move 68-B (wick 32c CPU): Locked-I_n Binary Hole Expansion I_n U H* & Exact R_phi(s_0) Audit.

Part 1: Native C99 uint64_t bitwise incremental-degree optimizer with I_n PERMANENTLY LOCKED
  (cannot jump to H^perp; optimizes ONLY H subseteq V^n \ I_n!).
  Controls FIRST: C_5^2 I_5, C_5^4 KF_chiral (MUST give |H*|=0, gain=1, mu=0),
                  G_27 I_6 (s=0.20->9.0, 0.50->6.6667, 1.0->6.0), Cbar_7^2 I_4 (t=0->4.4517, t=1->4.0).
  Main: C_7^{2..7} (I_10..I_3686) at s_0=u_1 (k=0) and s_0=0.580 (k=n//2, n-1, n).

Part 2: Exact R_phi(J; s_0) sequential full-row collision bound (3-symbol exact phi(C)):
  Calibrated against PHASE14_SYNTHESIS.md exact benchmark R_phi(H^perp; u_1) === +0.15249066!
  Evaluated across C_5^2, KF_chiral, H^perp, H^perp x V_1, locked I_n U H*, and T4-KILL-1 RAND.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP, ZERO Galois closure.
"""
from __future__ import annotations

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
OUT_PATH = HERE / "m68b_out.json"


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


C_M68B_SRC = r"""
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
    *sz_out = sz; *Q_out = Q;
    *bar_mu_out = (k_act > 0 && Q > 0.0) ? (act_sum / ((double)k_act * Q)) : 0.0;
}

static void apply_deg_update(
    int x, double sgn, int q, int n, int n_st,
    const int *d_coords, const double *wt_s, const int *stride, double *deg
) {
    int xc[8]; int t = x;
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

void run_locked_hole_expansion(
    int q, int n, int N, int k_act, const double *s_vec,
    const int *I_list, int M,
    const double *d_I, /* precomputed d_{I_n}(v; s_vec) for all v */
    int n_threads, int64_t steps_per_thread, int K_cand, int max_pass, uint64_t base_seed,
    double *best_psi_out, double *best_Q_out, int *best_sz_out, double *best_mu_out,
    int *drift_err_out, uint64_t *best_bits_out
) {
    int max_st = 1;
    for (int j = 0; j < n; j++) max_st *= 3;
    int *d_coords = (int *)malloc((size_t)(max_st * n) * sizeof(int));
    double *wt_s = (double *)malloc((size_t)max_st * sizeof(double));
    int *act_h = (int *)malloc((size_t)max_st * sizeof(int));
    int n_st = 0;
    build_stencil(q, n, k_act, s_vec, d_coords, wt_s, act_h, &n_st);
    int stride[8]; stride[0] = 1;
    for (int j = 1; j < n; j++) stride[j] = stride[j - 1] * q;
    int nwords = (N + 63) >> 6;

    uint64_t *locked = (uint64_t *)calloc((size_t)nwords, sizeof(uint64_t));
    for (int i = 0; i < M; i++) toggle_bit(locked, I_list[i]);

    /* Precompute S_1 = {v not in I : d_I(v) < 1.0} for focused candidate sampling */
    int *s1_list = (int *)malloc((size_t)N * sizeof(int));
    int n_s1 = 0;
    for (int v = 0; v < N; v++) {
        if (!is_in_bits(locked, v) && d_I[v] < 1.0 + 1e-9) s1_list[n_s1++] = v;
    }

    double g_best_psi = (double)M;
    double g_best_Q = (double)M;
    double g_best_mu = 0.0;
    int g_best_sz = M, g_drift = 0;
    uint64_t *g_best_bits = (uint64_t *)calloc((size_t)nwords, sizeof(uint64_t));
    memcpy(g_best_bits, locked, (size_t)nwords * sizeof(uint64_t));

    omp_set_num_threads(n_threads);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t rng = base_seed + (uint64_t)(tid + 1) * 0xD1B54A32D192ED03ULL;
        uint64_t *bits = (uint64_t *)calloc((size_t)nwords, sizeof(uint64_t));
        uint64_t *best_bits_loc = (uint64_t *)calloc((size_t)nwords, sizeof(uint64_t));
        double *deg = (double *)calloc((size_t)N, sizeof(double));
        memcpy(bits, locked, (size_t)nwords * sizeof(uint64_t));

        /* Diverse hole initializations H subseteq V^n \ I */
        if (tid == 0) {
            /* Pure I_n baseline (H = empty) */
        } else if (tid <= 4) {
            double taus[4] = {0.50, 0.65, 0.80, 0.95};
            double tau = taus[tid - 1];
            for (int v = 0; v < N; v++) {
                if (!is_in_bits(locked, v) && d_I[v] < tau) toggle_bit(bits, v);
            }
        } else if (tid <= 12 && n_s1 > 0) {
            double p = 0.08 + 0.55 * u01(&rng);
            for (int i = 0; i < n_s1; i++) {
                if (u01(&rng) < p) toggle_bit(bits, s1_list[i]);
            }
        } else {
            double p = (N >= 16807) ? (0.002 + 0.08 * u01(&rng)) : (0.02 + 0.25 * u01(&rng));
            for (int v = 0; v < N; v++) {
                if (!is_in_bits(locked, v) && u01(&rng) < p) toggle_bit(bits, v);
            }
        }

        int sz = 0; double Q = 0.0, mu_tmp = 0.0;
        recompute_from_bits(bits, q, n, N, k_act, n_st, d_coords, wt_s, act_h, stride, deg, &sz, &Q, &mu_tmp);
        double psi = (double)sz * (double)sz / Q;
        double best_psi_loc = psi;
        memcpy(best_bits_loc, bits, (size_t)nwords * sizeof(uint64_t));

        double T_hi = 0.0015 * psi * (0.3 + 2.5 * u01(&rng));
        double T_lo = 1e-6 * psi;
        int64_t cyc = steps_per_thread / 3;
        if (cyc < 500) cyc = 500;

        for (int64_t step = 0; step < steps_per_thread; step++) {
            double temp = T_hi * pow(T_lo / T_hi, (double)(step % cyc) / (double)cyc);
            int use_s1 = (n_s1 > 0 && (splitmix64(&rng) % 100) < 70);
            int n_try = ((splitmix64(&rng) % 100) < 65) ? K_cand : 1;
            int best_x = -1, best_sn = 0, best_in = 0;
            double best_p = -1.0, best_Qn = 0.0;
            for (int tr = 0; tr < n_try; tr++) {
                int x = use_s1 ? s1_list[splitmix64(&rng) % (uint64_t)n_s1]
                               : (int)(splitmix64(&rng) % (uint64_t)N);
                if (is_in_bits(locked, x)) continue;
                int in_s = is_in_bits(bits, x);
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
                if (is_in_bits(locked, x)) continue;
                int in_s = is_in_bits(bits, x);
                int sn = in_s ? (sz - 1) : (sz + 1);
                double Qn = in_s ? (Q - 2.0 * deg[x] + 1.0) : (Q + 2.0 * deg[x] + 1.0);
                if (Qn <= 1e-12) continue;
                double pn = (double)sn * (double)sn / Qn;
                if (pn > psi + 1e-12) {
                    toggle_bit(bits, x);
                    apply_deg_update(x, in_s ? -1.0 : 1.0, q, n, n_st, d_coords, wt_s, stride, deg);
                    sz = sn; Q = Qn; psi = pn; improved = 1;
                }
            }
            if (!improved) break;
        }

        /* Verify I_n is still 100% locked & zero drift */
        int lock_ok = 1;
        for (int w = 0; w < nwords; w++) if ((bits[w] & locked[w]) != locked[w]) lock_ok = 0;
        int sz_fin = 0; double Q_fin = 0.0, mu_fin = 0.0;
        recompute_from_bits(bits, q, n, N, k_act, n_st, d_coords, wt_s, act_h, stride, deg, &sz_fin, &Q_fin, &mu_fin);
        double psi_fin = (double)sz_fin * (double)sz_fin / Q_fin;
        int my_drift = (!lock_ok || sz_fin != sz || fabs(Q_fin - Q) > 1e-5 * Q_fin + 1e-6) ? 1 : 0;

        #pragma omp critical
        {
            if (my_drift) g_drift = 1;
            if (psi_fin > g_best_psi) {
                g_best_psi = psi_fin; g_best_Q = Q_fin; g_best_sz = sz_fin; g_best_mu = mu_fin;
                memcpy(g_best_bits, bits, (size_t)nwords * sizeof(uint64_t));
            }
        }
        free(bits); free(best_bits_loc); free(deg);
    }

    *best_psi_out = g_best_psi; *best_Q_out = g_best_Q;
    *best_sz_out = g_best_sz; *best_mu_out = g_best_mu; *drift_err_out = g_drift;
    memcpy(best_bits_out, g_best_bits, (size_t)nwords * sizeof(uint64_t));
    free(d_coords); free(wt_s); free(act_h); free(locked); free(s1_list); free(g_best_bits);
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "lib_m68b.c"
    so_path = HERE / "lib_m68b.so"
    c_path.write_text(C_M68B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.run_locked_hole_expansion.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int64, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.run_locked_hole_expansion.restype = None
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


def compute_d_I_stencil(q: int, n: int, s_vec: list[float], I_idx: list[int]) -> np.ndarray:
    N = q ** n
    flat = np.zeros(N, dtype=np.float64)
    flat[I_idx] = 1.0
    cur = flat.reshape((q,) * n, order="F")
    for ax in range(n):
        s = s_vec[ax]
        cur = cur + s * (np.roll(cur, 1, axis=ax) + np.roll(cur, -1, axis=ax))
    return np.ascontiguousarray(cur.reshape(-1, order="F"))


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


def eval_generic_locked(W: np.ndarray, I_set: list[int], n_restarts: int = 80, seed: int = 6890) -> tuple[float, list[int]]:
    N = W.shape[0]
    locked = set(I_set)
    rng = np.random.default_rng(seed)
    best_psi = -1.0
    best_J: list[int] = list(I_set)
    for r_i in range(n_restarts):
        x = np.zeros(N, dtype=np.int64)
        for v in I_set:
            x[v] = 1
        if r_i == 1:
            x[:] = 1
        elif r_i >= 2:
            p = float(rng.uniform(0.05, 0.85))
            for v in range(N):
                if v not in locked and rng.random() < p:
                    x[v] = 1
        sz = int(x.sum())
        deg = np.zeros(N, dtype=np.float64)
        for v in range(N):
            if x[v]:
                deg += W[v]
        Q = float(np.sum(deg[x == 1]))
        psi = sz * sz / Q
        for _ in range(60):
            imp = False
            for v in range(N):
                if v in locked:
                    continue
                if x[v]:
                    sn = sz - 1; Qn = Q - 2.0 * deg[v] + W[v, v]
                else:
                    sn = sz + 1; Qn = Q + 2.0 * deg[v] + W[v, v]
                if Qn > 1e-12:
                    pn = sn * sn / Qn
                    if pn > psi + 1e-12:
                        sgn = -1.0 if x[v] else 1.0
                        x[v] = 1 - x[v]; deg += sgn * W[v]
                        sz = sn; Q = Qn; psi = pn; imp = True
            if not imp:
                break
        if psi > best_psi:
            best_psi = psi; best_J = [v for v in range(N) if x[v]]
    return float(best_psi), best_J


def phi_3sym(C: float) -> float:
    """Exact minimum Shannon entropy (nats) of a 3-symbol distribution with sum p_i^2 = C."""
    if C >= 1.0 - 1e-15:
        return 0.0
    if C <= 1.0 / 3.0 + 1e-15:
        return math.log(3.0)
    if C >= 0.5:
        a = 0.5 * (1.0 + math.sqrt(max(0.0, 2.0 * C - 1.0)))
        b = 1.0 - a
        h = 0.0
        if a > 1e-15:
            h -= a * math.log(a)
        if b > 1e-15:
            h -= b * math.log(b)
        return h
    # C in (1/3, 1/2): two large equal entries (q, q, 1-2q)
    q = (2.0 + math.sqrt(max(0.0, 6.0 * C - 2.0))) / 6.0
    r = 1.0 - 2.0 * q
    h = 0.0
    if q > 1e-15:
        h -= 2.0 * q * math.log(q)
    if r > 1e-15:
        h -= r * math.log(r)
    return h


def exact_rphi_cq(q: int, n: int, s0: float, J_idx: list[int], name: str) -> dict:
    """Exact sequential row-collision bound R_phi(J; s_0^n) with chain-rule check (ZERO product-matrix)."""
    j_set = set(J_idx)
    j_coords = [idx_to_coords(idx, q, n) for idx in J_idx]
    # Map each x in J to list of (y_coords, wt) with y in J and y - x in {-1,0,+1}^n
    # Use recursive prefix enumeration for fast neighbor lookup!
    by_coord = {c: i for i, c in enumerate(j_coords)}
    offs = [tuple(d) for d in np.array(np.meshgrid(*[[-1, 0, 1]] * n, indexing="ij")).reshape(n, -1).T] if n <= 5 else []

    Q = 0.0
    dH_sum = 0.0
    # Store edges grouped by x_id
    adj_x: list[list[tuple[tuple[int, ...], float]]] = [[] for _ in J_idx]
    if n <= 5:
        for xi, xc in enumerate(j_coords):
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
        # Pairwise fast fallback? Better: coordinate-wise bucket for n=6 not run here
        raise ValueError("exact_rphi_cq supports n <= 5")

    E_dH = dH_sum / Q
    pen = E_dH * math.log(1.0 / s0)

    # Canonical coordinate order 0..n-1
    sum_phi = 0.0
    sum_H = 0.0
    for xi, lst in enumerate(adj_x):
        if len(lst) == 1:
            continue
        # Build prefix mass trees: pref_mass[level][prefix_tuple] = sum of wt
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
            # Group children by parent prefix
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
                prob_prefix = w_par / Q
                sum_phi += prob_prefix * phi_3sym(C_i)
                sum_H += prob_prefix * h_i

    # Direct H_q(Y|X) = sum_x q(x) H(q(.|x)) for chain-rule residual
    H_dir = 0.0
    for xi, lst in enumerate(adj_x):
        qx = sum(w for _, w in lst)
        px = qx / Q
        hx = 0.0
        for _, w in lst:
            pr = w / qx
            if pr > 1e-15:
                hx -= pr * math.log(pr)
        H_dir += px * hx

    chain_err = abs(sum_H - H_dir)
    R_phi = sum_phi - pen
    H_minus_L = H_dir - pen
    return {
        "name": name, "q": q, "n": n, "s0": round(s0, 6), "sz": len(J_idx),
        "E_dH": round(E_dH, 8), "sum_phi": round(sum_phi, 8), "pen": round(pen, 8),
        "R_phi": float(R_phi), "R_phi_per_dim": float(R_phi / n),
        "H_minus_L": float(H_minus_L), "chain_err": float(chain_err),
    }


def run_locked_case(lib, name, q, n, k, s0, u1, vt, I_idx, n_threads, steps, Kc, mp, rng_seed) -> tuple[dict, list[int]]:
    N = q ** n
    nwords = (N + 63) >> 6
    s_vec = [s0 if j < k else u1 for j in range(n)]
    d_I = compute_d_I_stencil(q, n, s_vec, I_idx)
    I_arr = np.array(I_idx, dtype=np.int32)
    s_arr = np.array(s_vec, dtype=np.float64)
    bp = ctypes.c_double(0.0); bq = ctypes.c_double(0.0); bs = ctypes.c_int(0)
    bm = ctypes.c_double(0.0); dr = ctypes.c_int(0)
    bb = np.zeros(nwords, dtype=np.uint64)
    t0 = time.perf_counter()
    lib.run_locked_hole_expansion(
        q, n, N, k, s_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        I_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), len(I_idx),
        d_I.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n_threads, steps, Kc, mp, rng_seed,
        ctypes.byref(bp), ctypes.byref(bq), ctypes.byref(bs), ctypes.byref(bm),
        ctypes.byref(dr), bb.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
    )
    elapsed = time.perf_counter() - t0
    assert dr.value == 0, f"LOCK/DRIFT ERR in {name}"
    J = bits_to_list(bb, N)
    i_set = set(I_idx)
    H = [x for x in J if x not in i_set]
    M = len(I_idx)
    gain = float(bp.value) / M
    eps_n = math.log((vt ** n) / M) / n
    ln_g_per_dim = math.log(max(gain, 1.0)) / n
    recov = (ln_g_per_dim / eps_n) if eps_n > 1e-9 else 0.0
    if H:
        d_H = d_I[H]
        d_h_stats = {
            "min": round(float(d_H.min()), 5), "med": round(float(np.median(d_H)), 5),
            "mean": round(float(d_H.mean()), 5), "max": round(float(d_H.max()), 5),
        }
    else:
        d_h_stats = None
    rec = {
        "name": name, "q": q, "n": n, "k": k, "s0": round(s0, 6),
        "M": M, "H_sz": len(H), "H_over_M": round(len(H) / M, 4),
        "psi": float(bp.value), "gain": float(gain),
        "ln_g_per_dim": round(ln_g_per_dim, 6), "eps_n": round(eps_n, 6),
        "recovery_frac": round(recov, 4), "bar_mu": float(bm.value),
        "d_I_on_H": d_h_stats, "elapsed_s": round(elapsed, 3),
    }
    print(f"[{name}] M={M} |H|={len(H)} ({rec['H_over_M']:.2f}x) gain={gain:.5f} (recov={recov:.3f}) mu={bm.value:.4f} d_H={d_h_stats} t={elapsed:.2f}s", flush=True)
    return rec, J


def main() -> None:
    t_all = time.perf_counter()
    ast_res = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_res}", flush=True)
    lib = compile_c99_lib()

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    vt_5 = math.sqrt(5.0)
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)

    # Controls
    i5_2 = [coords_to_idx((u, (2 * u) % 5), 5) for u in range(5)]
    kf_ch = [coords_to_idx((u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5), 5)
             for u in range(5) for v in range(5)]
    print("=== PART 1A: Locked-I_n Controls ===", flush=True)
    ctrls = []
    for nm, q, n, k, s0, u1, vt, I_idx in [
        ("C5^2_I5@u1", 5, 2, 0, u1_5, u1_5, vt_5, i5_2),
        ("C5^2_I5@0.70_k2", 5, 2, 2, 0.70, u1_5, vt_5, i5_2),
        ("C5^4_KFch@u1", 5, 4, 0, u1_5, u1_5, vt_5, kf_ch),
        ("C5^4_KFch@0.70_k4", 5, 4, 4, 0.70, u1_5, vt_5, kf_ch),
    ]:
        r, _ = run_locked_case(lib, nm, q, n, k, s0, u1, vt, I_idx, 32, 30000, 12, 40, 68700 + len(ctrls))
        assert r["H_sz"] == 0 and abs(r["gain"] - 1.0) < 1e-9
        ctrls.append(r)

    # Generic controls: Cbar_7^2 & G_27
    c2_cb, c3_cb = 0.8019377358048383, 0.35689586789220956
    vt_cb = 7.0 / (1.0 + 2.0 * c2_cb + 2.0 * c3_cb)
    i_cb2 = [coords_to_idx((0, 0), 7), coords_to_idx((0, 1), 7), coords_to_idx((1, 0), 7), coords_to_idx((1, 1), 7)]
    cb_ctrl = []
    for t in (0.0, 1.0):
        w1 = [1.0, 0.0, (1.0 - t) * c2_cb + t, (1.0 - t) * c3_cb + t, (1.0 - t) * c3_cb + t, (1.0 - t) * c2_cb + t, 0.0]
        W = np.array([[w1[(i // 7 - j // 7) % 7] * w1[(i % 7 - j % 7) % 7] for j in range(49)] for i in range(49)], dtype=np.float64)
        psi_b, J_b = eval_generic_locked(W, i_cb2, 80, seed=68750 + int(t * 10))
        cb_ctrl.append({"t": t, "psi": round(psi_b, 8), "H_sz": len(J_b) - 4})
    assert abs(cb_ctrl[0]["psi"] - vt_cb ** 2) < 1e-6 and abs(cb_ctrl[1]["psi"] - 4.0) < 1e-6
    print(f"  CTRL Cbar7^2 locked I_4: {cb_ctrl}", flush=True)

    verts_g = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    def inter(u, v):
        if u == v: return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"): return False
        if {tu, tv} == {"a", "b"}: return u[1] != v[1]
        if tu in ("a", "b") and tv == "c": return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"): return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    i_g27 = [0, 1, 2, 3, 4, 5] # a_0..a_5 is an exact 6-vertex IS in G_27
    g_ctrl = []
    for s in (0.20, 0.50, 1.00):
        W = np.array([[1.0 if i == j else (s if inter(verts_g[i], verts_g[j]) else 0.0) for j in range(27)] for i in range(27)], dtype=np.float64)
        psi_b, J_b = eval_generic_locked(W, i_g27, 80, seed=68770 + int(s * 100))
        g_ctrl.append({"s": s, "psi": round(psi_b, 8), "H_sz": len(J_b) - 6})
    assert abs(g_ctrl[0]["psi"] - 9.0) < 1e-6 and abs(g_ctrl[2]["psi"] - 6.0) < 1e-6
    print(f"  CTRL G27 locked I_6: {g_ctrl}", flush=True)

    # Load C_7^{2..7}
    i7_pts = {
        2: build_i7_2(),
        3: load_txt_pts(HERE / "seed_C7_d3_M33.txt"),
        4: load_txt_pts(HERE / "d4_M108.txt"),
        5: load_txt_pts(HERE / "d5_M367.txt"),
        6: [tuple(int(x) for x in p) for p in json.loads((HERE / "d6_M1120.json").read_text())["points"]],
        7: load_txt_pts(HERE / "d7_M3686.txt"),
    }
    i7_idx = {d: [coords_to_idx(p, 7) for p in pts] for d, pts in i7_pts.items()}

    # Main Locked-I_n expansion
    print("\n=== PART 1B: Locked-I_n Expansion C_7^{2..7} ===", flush=True)
    locked_rows = []
    expanded_J: dict[str, list[int]] = {}
    for n in (2, 3, 4, 5, 6, 7):
        nt = 32 if n <= 6 else 16
        steps = 80_000 if n <= 4 else (35_000 if n == 5 else (8_000 if n == 6 else 2_500))
        Kc = 12 if n <= 5 else (8 if n == 6 else 6)
        mp = 40 if n <= 4 else (16 if n == 5 else (6 if n == 6 else 2))
        cases = [(0, u1_7, f"C7^{n}_I{len(i7_idx[n])}@u1")]
        if n >= 3:
            cases.append((n // 2, 0.580, f"C7^{n}_I{len(i7_idx[n])}@0.580_k{n//2}"))
            if n - 1 != n // 2:
                cases.append((n - 1, 0.580, f"C7^{n}_I{len(i7_idx[n])}@0.580_k{n-1}"))
        cases.append((n, 0.580, f"C7^{n}_I{len(i7_idx[n])}@0.580_k{n}"))
        for k, s0, nm in cases:
            r, J = run_locked_case(lib, nm, 7, n, k, s0, u1_7, vt_7, i7_idx[n], nt, steps, Kc, mp, 68800 + n * 100 + k + (0 if s0 < 0.57 else 50))
            locked_rows.append(r)
            if n <= 5 and k in (0, n):
                expanded_J[nm] = J

    # Part 2: Exact R_phi(J; s_0) Sequential Row-Collision Audit
    print("\n=== PART 2: Exact R_phi(J; s_0) Audit ===", flush=True)
    rphi_rows = []
    hp3 = [coords_to_idx((x0, x1, (-(x0 + 2 * x1) * 5) % 7), 7) for x0 in range(7) for x1 in range(7)]
    hp4 = [coords_to_idx((x0, x1, (-(x0 + 2 * x1) * 5) % 7, x3), 7) for x0 in range(7) for x1 in range(7) for x3 in range(7)]

    # Exact calibration vs PHASE14_SYNTHESIS.md: R_phi(H^perp; u_1) = +0.15249066!
    rp_hp_u1 = exact_rphi_cq(7, 3, u1_7, hp3, "CAL_Hperp@u1")
    print(f"  CAL {rp_hp_u1}", flush=True)
    assert abs(rp_hp_u1["R_phi"] - 0.15249066) < 1e-5, f"R_phi H^perp mismatch: {rp_hp_u1['R_phi']}"
    assert rp_hp_u1["chain_err"] < 1e-12
    rphi_rows.append(rp_hp_u1)
    rphi_rows.append(exact_rphi_cq(7, 3, 0.580, hp3, "Hperp@0.580"))
    rphi_rows.append(exact_rphi_cq(5, 2, u1_5, i5_2, "CAL_C5^2_I5@u1"))
    rphi_rows.append(exact_rphi_cq(5, 4, u1_5, kf_ch, "CAL_C5^4_KFch@u1"))
    rphi_rows.append(exact_rphi_cq(7, 4, u1_7, hp4, "Hperp_x_V1@u1"))
    rphi_rows.append(exact_rphi_cq(7, 4, 0.580, hp4, "Hperp_x_V1@0.580"))

    for nm, J in expanded_J.items():
        n = int(nm.split("^")[1].split("_")[0])
        s0 = u1_7 if "@u1" in nm else 0.580
        rr = exact_rphi_cq(7, n, s0, J, f"EXP_{nm}")
        assert rr["chain_err"] < 1e-11
        rphi_rows.append(rr)
        print(f"  R_phi[{rr['name']}]: sz={rr['sz']} R_phi={rr['R_phi']:.6f} (/n={rr['R_phi_per_dim']:.6f}) H-L={rr['H_minus_L']:.6f}", flush=True)

    # T4-KILL-1 random subsets at s_0 = u_1 and 0.580
    rng_r = np.random.default_rng(68999)
    for n in (3, 4, 5):
        m_r = int(math.floor(vt_7 ** n))
        r_idx = sorted(int(x) for x in rng_r.choice(7 ** n, size=m_r, replace=False))
        for s0, tag in ((u1_7, "u1"), (0.580, "0.580")):
            rr = exact_rphi_cq(7, n, s0, r_idx, f"RAND_C7^{n}_{m_r}@{tag}")
            assert rr["chain_err"] < 1e-11
            rphi_rows.append(rr)
            print(f"  R_phi[{rr['name']}]: R_phi={rr['R_phi']:.6f} (/n={rr['R_phi_per_dim']:.6f}) H-L={rr['H_minus_L']:.6f}", flush=True)

    out = {
        "campaign": "move68_68b_locked_in_hole_expansion_and_rphi",
        "ast_check": ast_res,
        "controls_locked": ctrls,
        "controls_cbar7_2": cb_ctrl,
        "controls_g27": g_ctrl,
        "locked_expansions": locked_rows,
        "rphi_audit": rphi_rows,
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
