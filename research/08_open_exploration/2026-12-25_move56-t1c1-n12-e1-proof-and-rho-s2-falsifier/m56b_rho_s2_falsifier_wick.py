#!/usr/bin/env python3
r"""Move 56-B (wick 32c CPU): Decisive Falsifier on rho_{S_2/1} & k1_S2/H_1 + e58_k1/k0 Conservation Proof.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers.

Implements:
  56-B1: Exact analytic closed-form ladder benchmarks for n = 2..12:
         - r_1^{tensor n} (exact u_1-tight Fourier model: rho_{S_2/1} = 0, n*H_0/H_1 = 1/(2u_1))
         - I_3^{tensor n} (defective 1D product I_3 = {0,2,4} in C_7)
         - I_10^{tensor k} (n = 2k) and I_33^{tensor k} (n = 3k)
         - Uniform random subset S of size M in Z_7^n (exact expected values:
           E[q(S_2)]/E[H_1] = (5^n - 3^n)/(2n*5^{n-1}), E[k1_S2]/E[H_1] = 1 - (3/5)^{n-1})
  56-B2: Full empirical comparison across C_7^{2..8} + I_10^3 + I_33^2, 16 un-subsampled
         high-density SA/ILS random IS (C_7^{4..6}), and 16 matched-size uniform random
         subsets (non-IS, C_7^{4..6}).
  56-B3: Exact C_5 controls (I_5, p=1 KF_chiral, p=1 I_3^{ch}(f) with assert len(periods)==1)
         + C_5^{3,5} defects, verifying exact conservation identity sum_k e_{s,k} === 1
         and retiring e58_k1/e58_k0 as a C_7-vs-C_5 separator.
"""
from __future__ import annotations

import ast
import cmath
import ctypes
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
OUT_PATH = HERE / "m56b_out.json"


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
    for n in ast.walk(tree):
        nodes += 1
        if type(n).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:op")
        elif isinstance(n, ast.AugAssign) and type(n.op).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:augop")
        elif isinstance(n, ast.Name) and n.id.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Name({n.id})")
        elif isinstance(n, ast.Attribute) and n.attr.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Attr({n.attr})")
        elif isinstance(n, ast.Constant) and isinstance(n.value, str):
            low = n.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"L{n.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M56B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint64_t smix64(uint64_t *st) {
    uint64_t z = (*st += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* Fast conflict-count (1,2)-swap ILS grower for C_7^n (n<=6). */
void grow_high_density_mis_c7(
    int n, int N, int n_runs, int n_kicks, int n_threads,
    uint8_t *masks_out, int *sizes_out
) {
    int deg = 1;
    for (int j = 0; j < n; j++) deg *= 3;
    deg -= 1;
    int pw[8]; pw[n - 1] = 1;
    for (int j = n - 2; j >= 0; j--) pw[j] = pw[j + 1] * 7;
    int *dc = (int *)malloc((size_t)deg * (size_t)n * sizeof(int));
    int cnt = 0;
    for (int code = 1; code <= deg; code++) {
        int tmp = code;
        for (int j = n - 1; j >= 0; j--) {
            int r = tmp % 3; tmp /= 3;
            dc[cnt * n + j] = (r == 0) ? 0 : ((r == 1) ? 1 : -1);
        }
        cnt++;
    }
    uint8_t *vc = (uint8_t *)malloc((size_t)N * (size_t)n);
    for (int v = 0; v < N; v++) {
        int tmp = v;
        for (int j = n - 1; j >= 0; j--) { vc[v * n + j] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    int use_adj = ((size_t)N * (size_t)deg * sizeof(int) <= 220000000ULL) ? 1 : 0;
    int *adj = NULL;
    if (use_adj) {
        adj = (int *)malloc((size_t)N * (size_t)deg * sizeof(int));
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (int v = 0; v < N; v++) {
            const uint8_t *cv = vc + (size_t)v * (size_t)n;
            int *av = adj + (size_t)v * (size_t)deg;
            for (int e = 0; e < deg; e++) {
                const int *d = dc + (size_t)e * (size_t)n;
                int u = 0;
                for (int j = 0; j < n; j++) {
                    int cj = (int)cv[j] + d[j];
                    if (cj < 0) cj += 7; else if (cj >= 7) cj -= 7;
                    u += cj * pw[j];
                }
                av[e] = u;
            }
        }
    }

    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (int ri = 0; ri < n_runs; ri++) {
        uint64_t rng = 0x56b056b0ULL ^ ((uint64_t)(ri + 1) * 0xbf58476d1ce4e5b9ULL) ^ ((uint64_t)n * 1315423911ULL);
        uint8_t *inI = (uint8_t *)calloc((size_t)N, 1);
        uint16_t *conf = (uint16_t *)calloc((size_t)N, sizeof(uint16_t));
        int *cur_list = (int *)malloc((size_t)N * sizeof(int));
        int *pos_in_list = (int *)malloc((size_t)N * sizeof(int));
        int *free_q = (int *)malloc((size_t)N * sizeof(int));
        uint8_t *best_mk = (uint8_t *)calloc((size_t)N, 1);
        for (int i = 0; i < N; i++) pos_in_list[i] = -1;
        int sz = 0, best_sz = 0;

        #define ADD_V(vv) do { \
            int _v = (vv); inI[_v] = 1; pos_in_list[_v] = sz; cur_list[sz++] = _v; conf[_v]++; \
            if (use_adj) { const int *_av = adj + (size_t)_v * (size_t)deg; for (int _e = 0; _e < deg; _e++) conf[_av[_e]]++; } \
            else { const uint8_t *_cv = vc + (size_t)_v * (size_t)n; for (int _e = 0; _e < deg; _e++) { const int *_d = dc + (size_t)_e * (size_t)n; int _u = 0; for (int _j = 0; _j < n; _j++) { int _c = (int)_cv[_j] + _d[_j]; if (_c < 0) _c += 7; else if (_c >= 7) _c -= 7; _u += _c * pw[_j]; } conf[_u]++; } } \
        } while (0)
        #define REM_V(vv) do { \
            int _v = (vv); int _p = pos_in_list[_v]; int _last = cur_list[--sz]; cur_list[_p] = _last; pos_in_list[_last] = _p; pos_in_list[_v] = -1; inI[_v] = 0; conf[_v]--; \
            if (use_adj) { const int *_av = adj + (size_t)_v * (size_t)deg; for (int _e = 0; _e < deg; _e++) conf[_av[_e]]--; } \
            else { const uint8_t *_cv = vc + (size_t)_v * (size_t)n; for (int _e = 0; _e < deg; _e++) { const int *_d = dc + (size_t)_e * (size_t)n; int _u = 0; for (int _j = 0; _j < n; _j++) { int _c = (int)_cv[_j] + _d[_j]; if (_c < 0) _c += 7; else if (_c >= 7) _c -= 7; _u += _c * pw[_j]; } conf[_u]--; } } \
        } while (0)

        int *ord = (int *)malloc((size_t)N * sizeof(int));
        for (int i = 0; i < N; i++) ord[i] = i;
        for (int i = N - 1; i > 0; i--) { int j = (int)(smix64(&rng) % (uint64_t)(i + 1)); int tp = ord[i]; ord[i] = ord[j]; ord[j] = tp; }
        for (int i = 0; i < N; i++) if (conf[ord[i]] == 0) ADD_V(ord[i]);
        best_sz = sz; memcpy(best_mk, inI, (size_t)N); free(ord);

        for (int ki = 0; ki < n_kicks; ki++) {
            int u_pick = -1, tries = (n <= 5) ? 64 : 128;
            for (int t = 0; t < tries; t++) {
                int u = (int)(smix64(&rng) % (uint64_t)N);
                if (!inI[u] && conf[u] == 1) { u_pick = u; break; }
            }
            if (u_pick < 0) {
                int nrm = (sz > 2 && (smix64(&rng) & 3ULL) == 0) ? 2 : 1, nf = 0;
                for (int r = 0; r < nrm; r++) {
                    int v = cur_list[smix64(&rng) % (uint64_t)sz]; REM_V(v);
                    if (use_adj) { const int *av = adj + (size_t)v * (size_t)deg; for (int e = 0; e < deg; e++) if (conf[av[e]] == 0 && !inI[av[e]]) free_q[nf++] = av[e]; }
                    else { const uint8_t *cv = vc + (size_t)v * (size_t)n; for (int e = 0; e < deg; e++) { const int *d = dc + (size_t)e * (size_t)n; int u = 0; for (int j = 0; j < n; j++) { int c = (int)cv[j] + d[j]; if (c < 0) c += 7; else if (c >= 7) c -= 7; u += c * pw[j]; } if (conf[u] == 0 && !inI[u]) free_q[nf++] = u; } }
                }
                for (int i = nf - 1; i > 0; i--) { int j = (int)(smix64(&rng) % (uint64_t)(i + 1)); int tp = free_q[i]; free_q[i] = free_q[j]; free_q[j] = tp; }
                for (int i = 0; i < nf; i++) if (conf[free_q[i]] == 0 && !inI[free_q[i]]) ADD_V(free_q[i]);
            } else {
                int w = -1;
                if (use_adj) { const int *au = adj + (size_t)u_pick * (size_t)deg; for (int e = 0; e < deg; e++) if (inI[au[e]]) { w = au[e]; break; } }
                else { const uint8_t *cu = vc + (size_t)u_pick * (size_t)n; for (int e = 0; e < deg; e++) { const int *d = dc + (size_t)e * (size_t)n; int u = 0; for (int j = 0; j < n; j++) { int c = (int)cu[j] + d[j]; if (c < 0) c += 7; else if (c >= 7) c -= 7; u += c * pw[j]; } if (inI[u]) { w = u; break; } } }
                if (w >= 0) {
                    REM_V(w); ADD_V(u_pick); int nf = 0;
                    if (use_adj) { const int *aw = adj + (size_t)w * (size_t)deg; for (int e = 0; e < deg; e++) if (conf[aw[e]] == 0 && !inI[aw[e]]) free_q[nf++] = aw[e]; }
                    else { const uint8_t *cw = vc + (size_t)w * (size_t)n; for (int e = 0; e < deg; e++) { const int *d = dc + (size_t)e * (size_t)n; int u = 0; for (int j = 0; j < n; j++) { int c = (int)cw[j] + d[j]; if (c < 0) c += 7; else if (c >= 7) c -= 7; u += c * pw[j]; } if (conf[u] == 0 && !inI[u]) free_q[nf++] = u; } }
                    for (int i = nf - 1; i > 0; i--) { int j = (int)(smix64(&rng) % (uint64_t)(i + 1)); int tp = free_q[i]; free_q[i] = free_q[j]; free_q[j] = tp; }
                    for (int i = 0; i < nf; i++) if (conf[free_q[i]] == 0 && !inI[free_q[i]]) ADD_V(free_q[i]);
                }
            }
            if (sz > best_sz) { best_sz = sz; memcpy(best_mk, inI, (size_t)N); }
        }
        #undef ADD_V
        #undef REM_V

        memcpy(masks_out + (size_t)ri * (size_t)N, best_mk, (size_t)N);
        sizes_out[ri] = best_sz;
        free(best_mk); free(free_q); free(pos_in_list); free(cur_list); free(conf); free(inI);
    }
    if (adj) free(adj);
    free(vc); free(dc);
}

static void dft_q_inplace(int q, int n, int N, double *re, double *im, int n_threads) {
    double cs[7][7], sn[7][7];
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) {
        double ang = -2.0 * M_PI * (double)(a * b) / (double)q;
        cs[a][b] = cos(ang); sn[a][b] = sin(ang);
    }
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int qspan = span * q;
        int nblk = N / qspan;
        #pragma omp parallel for if(N >= 117649 && nblk >= 4) num_threads(n_threads) schedule(static)
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            double xr[7], xi[7], yr[7], yi[7];
            for (int r = 0; r < span; r++) {
                for (int c = 0; c < q; c++) { size_t idx = base + (size_t)c * (size_t)span + (size_t)r; xr[c] = re[idx]; xi[c] = im[idx]; }
                for (int k = 0; k < q; k++) {
                    double sr = 0.0, si = 0.0;
                    for (int c = 0; c < q; c++) { sr += xr[c] * cs[k][c] - xi[c] * sn[k][c]; si += xr[c] * sn[k][c] + xi[c] * cs[k][c]; }
                    yr[k] = sr; yi[k] = si;
                }
                for (int k = 0; k < q; k++) { size_t idx = base + (size_t)k * (size_t)span + (size_t)r; re[idx] = yr[k]; im[idx] = yi[k]; }
            }
        }
        span = qspan;
    }
}

void m56_n3_ladder(
    int q, int n, int N, const uint8_t *in_I, int M, int n_threads,
    double *H_out, double *k0_split, double *k1_split, double *e_58_out
) {
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    for (int i = 0; i < N; i++) re[i] = in_I[i] ? 1.0 : 0.0;
    dft_q_inplace(q, n, N, re, im, n_threads);
    int neg_lee = (q == 7) ? 3 : 2;
    double s58 = (q == 7) ? 0.580 : 0.650;
    double l58[7];
    for (int xi = 0; xi < q; xi++) l58[xi] = 1.0 + 2.0 * s58 * cos(2.0 * M_PI * (double)xi / (double)q);
    double inv_NM = 1.0 / ((double)N * (double)M);
    double inv_NM2 = 1.0 / ((double)N * (double)M * (double)M);
    double gH[16] = {0}, gk0[3] = {0}, gk1[3] = {0}, ge58[3] = {0};

    #pragma omp parallel num_threads(n_threads)
    {
        double lH[16] = {0}, lk0[3] = {0}, lk1[3] = {0}, le58[3] = {0};
        #pragma omp for schedule(static)
        for (int idx = 0; idx < N; idx++) {
            double p2 = re[idx] * re[idx] + im[idx] * im[idx];
            if (p2 < 1e-30) continue;
            int tmp = idx, n_neg = 0, has1 = 0, has2 = 0;
            double p58 = 1.0;
            for (int j = n - 1; j >= 0; j--) {
                int xi = tmp % q; tmp /= q;
                int lee = (xi <= q / 2) ? xi : (q - xi);
                if (lee >= neg_lee) n_neg++;
                else if (lee == 1) has1 = 1;
                else if (q == 7 && lee == 2) has2 = 1;
                p58 *= l58[xi];
            }
            double qv = p2 * inv_NM;
            double e5 = p2 * p58 * inv_NM2;
            lH[n_neg] += qv;
            if (n_neg == 0) {
                if (has2) lk0[2] += qv;
                else if (has1) lk0[1] += qv;
                else lk0[0] += qv;
                le58[0] += e5;
            } else if (n_neg == 1) {
                if (has2) lk1[2] += qv;
                else if (has1) lk1[1] += qv;
                else lk1[0] += qv;
                le58[1] += e5;
            } else {
                le58[2] += e5;
            }
        }
        #pragma omp critical
        {
            for (int k = 0; k <= n; k++) gH[k] += lH[k];
            for (int i = 0; i < 3; i++) { gk0[i] += lk0[i]; gk1[i] += lk1[i]; ge58[i] += le58[i]; }
        }
    }
    for (int k = 0; k <= n; k++) H_out[k] = gH[k];
    for (int i = 0; i < 3; i++) { k0_split[i] = gk0[i]; k1_split[i] = gk1[i]; e_58_out[i] = ge58[i]; }
    free(re); free(im);
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    cp = tmp_dir / "_m56b_tmp.c"
    sp = tmp_dir / "_m56b_tmp.so"
    cp.write_text(C_M56B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.grow_high_density_mis_c7.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int),
    ]
    lib.m56_n3_ladder.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    return lib


def find_witness_path(name: str) -> Path:
    for p in (HERE / name, HERE / "seeds" / name, Path(os.environ.get("TMPDIR", "/tmp")) / "seeds" / name):
        if p.exists():
            return p
    repo = HERE.parent.parent.parent
    for hit in repo.rglob(name):
        if "scratch" not in hit.parts:
            return hit
    raise FileNotFoundError(f"Missing witness: {name}")


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in s.split()) for line in path.read_text().splitlines() if (s := line.strip()) and not s.startswith("#")]


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    return sum(1 for sh in itertools.product(range(q), repeat=d) if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts))


def enumerate_c7_i10_canon() -> list[list[tuple[int, ...]]]:
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                adj2[u] |= 1 << v
    seen, reps = set(), []

    def canon(pts):
        best = None
        for sw in (False, True):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    mp = [((s0 * p[1]) % 7, (s1 * p[0]) % 7) if sw else ((s0 * p[0]) % 7, (s1 * p[1]) % 7) for p in pts]
                    for a in mp:
                        tr = tuple(sorted(((x - a[0]) % 7, (y - a[1]) % 7) for x, y in mp))
                        if best is None or tr < best:
                            best = tr
        return best

    def dfs(us, forb, cur):
        if len(cur) == 10:
            pts = [(u // 7, u % 7) for u in cur]
            c = canon(pts)
            if c not in seen:
                seen.add(c)
                reps.append(pts)
            return
        if len(cur) + (49 - us) < 10:
            return
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                dfs(u + 1, forb | adj2[u] | (1 << u), cur + [u])

    dfs(1, adj2[0] | 1, [0])
    return reps


def pts_to_mask(q: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    mk = np.zeros(q ** d, dtype=np.uint8)
    for pt in pts:
        idx = 0
        for x in pt:
            idx = idx * q + x
        mk[idx] = 1
    return mk


def prod_pts(pa: list[tuple[int, ...]], pb: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    return [a + b for a in pa for b in pb]


def run_ladder(lib, q: int, n: int, mk: np.ndarray, M: int, n_threads: int) -> dict:
    H = np.zeros(n + 1, dtype=np.float64)
    k0 = np.zeros(3, dtype=np.float64)
    k1 = np.zeros(3, dtype=np.float64)
    e5 = np.zeros(3, dtype=np.float64)
    lib.m56_n3_ladder(
        q, n, q ** n, mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M, n_threads,
        H.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        k0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        k1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        e5.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    assert abs(float(H.sum()) - 1.0) < 1e-8
    h0 = float(H[0])
    h1 = float(H[1])
    e58_sum = float(e5.sum())
    return {
        "n": n, "M": M,
        "H0": h0, "H1": h1, "H2": float(H[2]) if n >= 2 else 0.0,
        "k0_S_dc": float(k0[0]), "k0_S_1": float(k0[1]), "k0_S_2": float(k0[2]),
        "k1_S0": float(k1[0]), "k1_S1": float(k1[1]), "k1_S2": float(k1[2]),
        "rho_0_over_1": float((k0[1] + k0[2]) / h1) if h1 > 1e-18 else 0.0,
        "rho_S2_over_1": float(k0[2] / h1) if h1 > 1e-18 else 0.0,
        "qS2_over_H0": float(k0[2] / h0) if h0 > 1e-18 else 0.0,
        "n_H0_over_H1": float(n * h0 / h1) if h1 > 1e-18 else 0.0,
        "k1_S2_over_H1": float(k1[2] / h1) if h1 > 1e-18 else 0.0,
        "e_58_k0": float(e5[0]), "e_58_k1": float(e5[1]), "e_58_kge2": float(e5[2]),
        "e_58_sum": e58_sum,
        "e58_k1_over_k0": float(e5[1] / e5[0]) if abs(e5[0]) > 1e-18 else 0.0,
    }


def factor_model_curve(name: str, d_base: int, p0: float, p1: float, p2: float, p3: float, k_max: int) -> list[dict]:
    r"""Exact closed-form ladder curve for P^{\otimes k} where n = d_base * k.
    Here (p0, p1, p2, p3) are total masses on Lee-class {0, {1}, {2}, {3}} in 1 block of d_base coords!
    """
    rows = []
    # Actually track (p_dc, p_s1, p_s2, p_neg) on one factor of d_base coords!
    # Wait: if d_base > 1, we need the distribution of (n_neg, has1, has2) in one factor.
    # For d_base == 1, simple multinomial!
    assert d_base == 1
    p01 = p0 + p1
    p012 = p0 + p1 + p2
    for n in range(2, k_max + 1):
        h0 = p012 ** n
        k0_dc = p0 ** n
        k0_s1 = p01 ** n - p0 ** n
        k0_s2 = p012 ** n - p01 ** n
        h1 = n * p3 * (p012 ** (n - 1))
        k1_s0 = n * p3 * (p0 ** (n - 1))
        k1_s1 = n * p3 * (p01 ** (n - 1) - p0 ** (n - 1))
        k1_s2 = n * p3 * (p012 ** (n - 1) - p01 ** (n - 1))
        rows.append({
            "model": name, "n": n,
            "H0": h0, "H1": h1, "k0_S_2": k0_s2,
            "rho_S2_over_1": (k0_s2 / h1) if h1 > 1e-18 else 0.0,
            "qS2_over_H0": (k0_s2 / h0) if h0 > 1e-18 else 0.0,
            "n_H0_over_H1": (n * h0 / h1) if h1 > 1e-18 else 0.0,
            "k1_S2_over_H1": (k1_s2 / h1) if h1 > 1e-18 else 0.0,
        })
    return rows


def block_power_curve(name: str, d_base: int, pts: list[tuple[int, ...]], k_max: int) -> list[dict]:
    r"""Exact closed-form ladder curve for I_base^{\otimes k} via 1-block generating polynomial convolution!"""
    N = 7 ** d_base
    M = len(pts)
    # Exact DFT of 1 block in pure Python
    arr = [0j] * N
    for pt in pts:
        idx = 0
        for x in pt:
            idx = idx * 7 + x
        arr[idx] = 1.0 + 0j
    tw = [[cmath.exp(-2j * math.pi * a * b / 7.0) for b in range(7)] for a in range(7)]
    sp = 1
    for _ in range(d_base):
        qsp = sp * 7
        for o in range(N // qsp):
            base = o * qsp
            for r in range(sp):
                vs = [arr[base + c * sp + r] for c in range(7)]
                for k in range(7):
                    arr[base + k * sp + r] = sum(vs[c] * tw[k][c] for c in range(7))
        sp = qsp
    # Accumulate 1-block mass by (n_neg, max_lee_pos) where max_lee_pos in {0, 1, 2}
    blk: dict[tuple[int, int], float] = {}
    for idx in range(N):
        qv = (arr[idx].real ** 2 + arr[idx].imag ** 2) / (N * M)
        if qv < 1e-24:
            continue
        tmp = idx
        nn = 0
        ml = 0
        for _ in range(d_base):
            xi = tmp % 7
            tmp //= 7
            lee = xi if xi <= 3 else 7 - xi
            if lee == 3:
                nn += 1
            elif lee > ml:
                ml = lee
        key = (nn, ml)
        blk[key] = blk.get(key, 0.0) + qv
    # Convolve up to k_max, keeping only nn in {0, 1}
    dist: dict[tuple[int, int], float] = {(0, 0): 1.0}
    rows = []
    for k in range(1, k_max + 1):
        nd: dict[tuple[int, int], float] = {}
        for (n1, m1), v1 in dist.items():
            for (n2, m2), v2 in blk.items():
                nn = n1 + n2
                if nn <= 1:
                    key = (nn, max(m1, m2))
                    nd[key] = nd.get(key, 0.0) + v1 * v2
        dist = nd
        n = d_base * k
        if n < 2:
            continue
        k0_dc = dist.get((0, 0), 0.0)
        k0_s1 = dist.get((0, 1), 0.0)
        k0_s2 = dist.get((0, 2), 0.0)
        h0 = k0_dc + k0_s1 + k0_s2
        k1_s0 = dist.get((1, 0), 0.0)
        k1_s1 = dist.get((1, 1), 0.0)
        k1_s2 = dist.get((1, 2), 0.0)
        h1 = k1_s0 + k1_s1 + k1_s2
        rows.append({
            "model": name, "n": n, "k": k,
            "H0": h0, "H1": h1, "k0_S_2": k0_s2,
            "rho_S2_over_1": (k0_s2 / h1) if h1 > 1e-18 else 0.0,
            "qS2_over_H0": (k0_s2 / h0) if h0 > 1e-18 else 0.0,
            "n_H0_over_H1": (n * h0 / h1) if h1 > 1e-18 else 0.0,
            "k1_S2_over_H1": (k1_s2 / h1) if h1 > 1e-18 else 0.0,
        })
    return rows


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    lib = build_c_lib()

    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    # Load C_7 witnesses
    i10_orbs = enumerate_c7_i10_canon()
    assert len(i10_orbs) == 3
    i7 = {
        2: i10_orbs[0],
        3: load_txt_pts(find_witness_path("seed_C7_d3_M33.txt")),
        4: load_txt_pts(find_witness_path("d4_M108.txt")),
        5: load_txt_pts(find_witness_path("d5_M367.txt")),
        6: [tuple(int(x) for x in p) for p in json.loads(find_witness_path("d6_M1120.json").read_text())["points"]],
        7: load_txt_pts(find_witness_path("d7_M3686.txt")),
        8: load_txt_pts(find_witness_path("d8_M12143.txt")),
    }

    # === 56-B1: Exact Analytic Benchmarks ===
    print("=== 56-B1: Exact Analytic Benchmarks (r_1^n, I_3^n, I_10^k, I_33^k, Uniform Random) ===", flush=True)
    r1_curve = factor_model_curve("r1_tight", 1, 1.0 / (1.0 + 2.0 * u1), 0.0, 0.0, 2.0 * u1 / (1.0 + 2.0 * u1), 12)
    # Exact I_3 = {0, 2, 4} in C_7 spectrum q_1(xi) = |sum_{x in I_3} e^{-2pi i xi x/7}|^2 / (7*3)
    i3_q = []
    for xi in range(7):
        val = sum(cmath.exp(-2j * math.pi * xi * x / 7.0) for x in (0, 2, 4))
        i3_q.append((val.real ** 2 + val.imag ** 2) / 21.0)
    i3_curve = factor_model_curve("I3_prod", 1, i3_q[0], 2.0 * i3_q[1], 2.0 * i3_q[2], 2.0 * i3_q[3], 12)
    unif_curve = factor_model_curve("uniform_random", 1, 1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 12)
    i10_curve = block_power_curve("I10_prod", 2, i7[2], 6)
    i33_curve = block_power_curve("I33_prod", 3, i7[3], 4)

    for nm, crv in [("r1_tight", r1_curve), ("I3_prod", i3_curve), ("uniform_random", unif_curve), ("I10_prod", i10_curve), ("I33_prod", i33_curve)]:
        pts_s = " | ".join(f"n={r['n']}: rho={r['rho_S2_over_1']:.4f},k1S2={r['k1_S2_over_H1']:.3f},nH0/H1={r['n_H0_over_H1']:.3f}" for r in crv if r["n"] in (2, 4, 6, 8))
        print(f"  {nm:15s}: {pts_s}", flush=True)

    # === 56-B2: Empirical C_7^{2..8}, Un-Subsampled SA, and Uniform Random Subsets ===
    print("\n=== 56-B2: Empirical C_7^{2..8} vs Un-Subsampled SA & Matched-Size Random Subsets ===", flush=True)
    emp_c7 = {}
    for nm, d, pts in (
        [(f"C7^2_orb{oi}", 2, i10_orbs[oi]) for oi in range(3)]
        + [(f"C7^{d}", d, i7[d]) for d in range(3, 9)]
        + [("C7^6_I10xI10xI10", 6, prod_pts(prod_pts(i7[2], i7[2]), i7[2])),
           ("C7^6_I33xI33", 6, prod_pts(i7[3], i7[3]))]
    ):
        mk = pts_to_mask(7, d, pts)
        emp_c7[nm] = run_ladder(lib, 7, d, mk, len(pts), n_threads)
        r = emp_c7[nm]
        print(
            f"  EMP {nm:17s}: rhoS2/1={r['rho_S2_over_1']:.4f} qS2/H0={r['qS2_over_H0']:.4f} "
            f"nH0/H1={r['n_H0_over_H1']:.4f} k1S2/H1={r['k1_S2_over_H1']:.4f} e58_k1/k0={r['e58_k1_over_k0']:.4f}",
            flush=True,
        )

    def summarize_group(rows: list[dict], real_r: dict) -> dict:
        out_g: dict = {"n_runs": len(rows)}
        for key in ("rho_S2_over_1", "qS2_over_H0", "n_H0_over_H1", "k1_S2_over_H1", "e58_k1_over_k0", "H0", "H1"):
            vals = [r[key] for r in rows]
            mu = sum(vals) / len(vals)
            sd = math.sqrt(max(1e-18, sum((v - mu) ** 2 for v in vals) / len(vals)))
            out_g[key] = {
                "mean": mu, "sd": sd, "min": min(vals), "max": max(vals),
                "z_real": (real_r[key] - mu) / sd if sd > 1e-12 else 0.0,
            }
        out_g["size_min"] = min(r["M"] for r in rows)
        out_g["size_max"] = max(r["M"] for r in rows)
        out_g["size_mean"] = sum(r["M"] for r in rows) / len(rows)
        return out_g

    sa_ladder = {}
    rand_ladder = {}
    rng = np.random.default_rng(5602)
    for d, n_runs, n_kicks in [(4, 16, 4000), (5, 16, 8000), (6, 16, 10000)]:
        N = 7 ** d
        masks = np.zeros(n_runs * N, dtype=np.uint8)
        sizes = np.zeros(n_runs, dtype=np.int32)
        lib.grow_high_density_mis_c7(
            d, N, n_runs, n_kicks, n_threads,
            masks.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            sizes.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        )
        sa_rows = []
        for ri in range(n_runs):
            mk = masks[ri * N:(ri + 1) * N]
            sa_rows.append(run_ladder(lib, 7, d, mk, int(sizes[ri]), n_threads))
        sa_ladder[f"C7^{d}"] = summarize_group(sa_rows, emp_c7[f"C7^{d}"])

        M_match = len(i7[d])
        rand_rows = []
        for _ in range(16):
            mk = np.zeros(N, dtype=np.uint8)
            sel = rng.choice(N, size=M_match, replace=False)
            mk[sel] = 1
            rand_rows.append(run_ladder(lib, 7, d, mk, M_match, n_threads))
        rand_ladder[f"C7^{d}"] = summarize_group(rand_rows, emp_c7[f"C7^{d}"])

        sr = sa_ladder[f"C7^{d}"]
        rr = rand_ladder[f"C7^{d}"]
        er = emp_c7[f"C7^{d}"]
        print(
            f"  CMP C7^{d} | rhoS2/1: I_n={er['rho_S2_over_1']:.4f} vs SA={sr['rho_S2_over_1']['mean']:.4f}±{sr['rho_S2_over_1']['sd']:.4f} (z={sr['rho_S2_over_1']['z_real']:+.2f}) "
            f"vs RAND={rr['rho_S2_over_1']['mean']:.4f}±{rr['rho_S2_over_1']['sd']:.4f} (z={rr['rho_S2_over_1']['z_real']:+.2f})",
            flush=True,
        )
        print(
            f"  CMP C7^{d} | k1S2/H1: I_n={er['k1_S2_over_H1']:.4f} vs SA={sr['k1_S2_over_H1']['mean']:.4f}±{sr['k1_S2_over_H1']['sd']:.4f} (z={sr['k1_S2_over_H1']['z_real']:+.2f}) "
            f"vs RAND={rr['k1_S2_over_H1']['mean']:.4f}±{rr['k1_S2_over_H1']['sd']:.4f} (z={rr['k1_S2_over_H1']['z_real']:+.2f})",
            flush=True,
        )
        print(
            f"  CMP C7^{d} | nH0/H1 : I_n={er['n_H0_over_H1']:.4f} vs SA={sr['n_H0_over_H1']['mean']:.4f}±{sr['n_H0_over_H1']['sd']:.4f} (z={sr['n_H0_over_H1']['z_real']:+.2f}) "
            f"vs RAND={rr['n_H0_over_H1']['mean']:.4f}±{rr['n_H0_over_H1']['sd']:.4f} (z={rr['n_H0_over_H1']['z_real']:+.2f})",
            flush=True,
        )

    # === 56-B3: Exact C_5 Controls & e58_k1/k0 Conservation Retirement ===
    print("\n=== 56-B3: C_5 Controls & e58_k1/k0 Conservation Identity ===", flush=True)
    i5 = [(u, (2 * u) % 5) for u in range(5)]
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
             for u in range(5) for v in range(5)]
    i3_ch = [(u1_, (2 * u1_) % 5, u2_, ((2 if u1_ in (0, 1) else 3) * u2_ + u1_ * u1_) % 5,
              u3_, ((2 if (u1_ + u2_) % 2 == 0 else 3) * u3_ + u1_ * u2_) % 5)
             for u1_ in range(5) for u2_ in range(5) for u3_ in range(5)]
    p_kf = count_periods(5, 4, kf_ch)
    p_i3 = count_periods(5, 6, i3_ch)
    assert p_kf == 1 and p_i3 == 1
    c5_d3 = [p + (0,) for p in i5] + [p + (2,) for p in i5]
    c5_d5 = [p + (0,) for p in kf_ch] + [p + (2,) for p in kf_ch]
    emp_c5 = {}
    for nm, d, pts, is_ex in [
        ("C5^2_I5", 2, i5, True),
        ("C5^4_KFch_p1", 4, kf_ch, True),
        ("C5^6_I3ch_p1", 6, i3_ch, True),
        ("C5^3_I10_defect", 3, c5_d3, False),
        ("C5^5_KFchx2_defect", 5, c5_d5, False),
    ]:
        mk = pts_to_mask(5, d, pts)
        r = run_ladder(lib, 5, d, mk, len(pts), n_threads)
        if is_ex:
            assert r["k0_S_1"] + r["k0_S_2"] < 1e-12
            assert abs(r["e_58_sum"] - 1.0 / len(pts)) < 1e-9
        emp_c5[nm] = r
        print(f"  C5 {nm:20s}: rho01={r['rho_0_over_1']:.4f} e58_sum={r['e_58_sum']:.10f} e58_k1/k0={r['e58_k1_over_k0']:.4f}", flush=True)

    # Decisive verdict logic
    rho_z_d6 = sa_ladder["C7^6"]["rho_S2_over_1"]["z_real"]
    rho_rand_z_d6 = rand_ladder["C7^6"]["rho_S2_over_1"]["z_real"]
    k1_z_d6 = sa_ladder["C7^6"]["k1_S2_over_H1"]["z_real"]
    # Compare I_n rho_S2/1 to I_3^n and uniform_random at n=6, 8
    unif_6 = next(r for r in unif_curve if r["n"] == 6)
    unif_8 = next(r for r in unif_curve if r["n"] == 8)
    i3_8 = next(r for r in i3_curve if r["n"] == 8)
    verdict_rho = (
        "KILL_INVERTED_BELOW_SA_AND_RAND"
        if (rho_z_d6 <= -2.5 and rho_rand_z_d6 <= -2.5)
        else (
            "KILL_GENERIC_DECAY"
            if (abs(rho_z_d6) < 2.5 and emp_c7["C7^8"]["rho_S2_over_1"] <= max(unif_8["rho_S2_over_1"], i3_8["rho_S2_over_1"]) * 1.15)
            else ("PASS_EXCESS" if (rho_z_d6 >= 3.0 and emp_c7["C7^6"]["rho_S2_over_1"] > unif_6["rho_S2_over_1"] * 1.25) else "SPLIT_ONLY_VOLUME_RATIO")
        )
    )
    out = {
        "move": "56-B",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": round(time.time() - t0, 3),
        "periods_verified": {"KF_chiral": p_kf, "I3_chiral": p_i3},
        "analytic_curves": {
            "r1_tight": r1_curve,
            "I3_prod": i3_curve,
            "uniform_random": unif_curve,
            "I10_prod": i10_curve,
            "I33_prod": i33_curve,
        },
        "emp_c7": emp_c7,
        "sa_ladder": sa_ladder,
        "rand_ladder": rand_ladder,
        "emp_c5": emp_c5,
        "verdicts": {
            "e58_k1_over_k0": "RETIRED_TRIVIAL_CONSERVATION",
            "rho_S2_over_1": verdict_rho,
            "d6_rho_z_vs_sa": rho_z_d6,
            "d6_rho_z_vs_rand": rho_rand_z_d6,
            "d6_k1S2_z_vs_sa": k1_z_d6,
        },
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 56-B saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s | verdicts={out['verdicts']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
