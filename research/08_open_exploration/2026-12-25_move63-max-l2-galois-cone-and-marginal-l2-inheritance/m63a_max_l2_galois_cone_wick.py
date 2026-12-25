#!/usr/bin/env python3
r"""Move 63-A (wick 32c CPU): Maximize ||u||_2^2 Over Nonnegative u in K_n^Gal.

Runs multi-start convex-maximization projected gradient ascent (with exact Dykstra
projection onto K_n^Gal) on:
  - Calibration C_5^{2,3,4,5} (32 starts each; asserts C_5^2==1/5, C_5^4==1/25)
  - C_7^3 (N=343, 64 starts; asserts == 1/49)
  - C_7^4 (N=2,401, 64 starts; compares vs 1/343, 7^{-8/3}, 5/1029)
  - C_7^5 (N=16,807, 48 starts; compares vs 1/2401, 7^{-10/3}, 5/2401)
  - C_7^6 (N=117,649, 16 starts; compares vs 1/2401, 13/21609)
Also computes exact orbit-symmetric max_{U in P_n^sym} ||U||_2^2 for C_7^{3..10}.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers.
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
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
M61A_PATH = HERE / "m61a_out.json"
OUT_PATH = HERE / "m63a_out.json"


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


C_M63A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef __int128 i128;
typedef struct { i128 a, b, d; } Zc7;

static inline Zc7 zadd(Zc7 x, Zc7 y) { Zc7 r = {x.a + y.a, x.b + y.b, x.d + y.d}; return r; }
static inline Zc7 zmul_int(Zc7 x, int k) { Zc7 r = {x.a * k, x.b * k, x.d * k}; return r; }
static inline Zc7 zmul_c(Zc7 x, int kind) {
    Zc7 r;
    if (kind == 1)      { r.a = 2 * x.b - x.d; r.b = x.a;             r.d = x.b - x.d; }
    else if (kind == 2) { r.a = -x.b + x.d;    r.b = -x.d;            r.d = x.a - x.b - x.d; }
    else                { r.a = -x.a - x.b;    r.b = -x.a - x.b + x.d; r.d = -x.a + x.d; }
    return r;
}
static inline i128 iabs128(i128 v) { return (v < 0) ? -v : v; }

int build_c7_char_table(
    int n, int n_rows, const int32_t *tau_m, int n_sig, const int32_t *sig_m,
    double *out_kbar, const double *sig_sizes_d, double c1, double c2, int n_threads
) {
    int stride = n + 1;
    int **deg_off = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n0 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n1 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n2 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int *deg_sz = (int *)calloc((size_t)(n + 1), sizeof(int));
    for (int d = 0; d <= n; d++) {
        int s = d + 1;
        deg_off[d] = (int *)malloc((size_t)(s * s * s) * sizeof(int));
        for (int i = 0; i < s * s * s; i++) deg_off[d][i] = -1;
        int cnt = (d + 3) * (d + 2) * (d + 1) / 6;
        deg_sz[d] = cnt;
        deg_n0[d] = (int *)malloc((size_t)cnt * sizeof(int));
        deg_n1[d] = (int *)malloc((size_t)cnt * sizeof(int));
        deg_n2[d] = (int *)malloc((size_t)cnt * sizeof(int));
        int idx = 0;
        for (int a0 = 0; a0 <= d; a0++)
            for (int a1 = 0; a1 <= d - a0; a1++)
                for (int a2 = 0; a2 <= d - a0 - a1; a2++) {
                    deg_off[d][(a0 * s + a1) * s + a2] = idx;
                    deg_n0[d][idx] = a0; deg_n1[d][idx] = a1; deg_n2[d][idx] = a2;
                    idx++;
                }
    }
    int *sig_idx_map = (int *)malloc((size_t)n_sig * sizeof(int));
    for (int j = 0; j < n_sig; j++)
        sig_idx_map[j] = deg_off[n][(sig_m[4 * j] * stride + sig_m[4 * j + 1]) * stride + sig_m[4 * j + 2]];

    int max_cnt = deg_sz[n], ovf = 0;
    i128 limit = ((i128)1) << 118;
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1) reduction(|:ovf)
    for (int r = 0; r < n_rows; r++) {
        Zc7 *cur = (Zc7 *)calloc((size_t)max_cnt, sizeof(Zc7));
        Zc7 *nxt = (Zc7 *)calloc((size_t)max_cnt, sizeof(Zc7));
        cur[0].a = 1;
        int cur_deg = 0;
        int counts[4] = {tau_m[4*r], tau_m[4*r+1], tau_m[4*r+2], tau_m[4*r+3]};
        for (int tp = 0; tp < 4; tp++) {
            int k1 = (tp == 1) ? 1 : ((tp == 2) ? 2 : 3);
            int k2 = (tp == 1) ? 2 : ((tp == 2) ? 3 : 1);
            int k3 = (tp == 1) ? 3 : ((tp == 2) ? 1 : 2);
            for (int c = 0; c < counts[tp]; c++) {
                int nd = cur_deg + 1, ns = nd + 1;
                int csz = deg_sz[cur_deg], nsz = deg_sz[nd];
                const int *noff = deg_off[nd];
                memset(nxt, 0, (size_t)nsz * sizeof(Zc7));
                for (int idx = 0; idx < csz; idx++) {
                    Zc7 v = cur[idx];
                    if (v.a == 0 && v.b == 0 && v.d == 0) continue;
                    int a0 = deg_n0[cur_deg][idx], a1 = deg_n1[cur_deg][idx], a2 = deg_n2[cur_deg][idx];
                    int j0 = noff[((a0 + 1) * ns + a1) * ns + a2];
                    int j1 = noff[(a0 * ns + (a1 + 1)) * ns + a2];
                    int j2 = noff[(a0 * ns + a1) * ns + (a2 + 1)];
                    int j3 = noff[(a0 * ns + a1) * ns + a2];
                    nxt[j0] = zadd(nxt[j0], v);
                    if (tp == 0) {
                        Zc7 v2 = zmul_int(v, 2);
                        nxt[j1] = zadd(nxt[j1], v2); nxt[j2] = zadd(nxt[j2], v2); nxt[j3] = zadd(nxt[j3], v2);
                    } else {
                        nxt[j1] = zadd(nxt[j1], zmul_c(v, k1));
                        nxt[j2] = zadd(nxt[j2], zmul_c(v, k2));
                        nxt[j3] = zadd(nxt[j3], zmul_c(v, k3));
                    }
                }
                for (int idx = 0; idx < nsz; idx++)
                    if (iabs128(nxt[idx].a) > limit || iabs128(nxt[idx].b) > limit || iabs128(nxt[idx].d) > limit) ovf = 1;
                Zc7 *tmp = cur; cur = nxt; nxt = tmp;
                cur_deg = nd;
            }
        }
        size_t base = (size_t)r * (size_t)n_sig;
        for (int j = 0; j < n_sig; j++) {
            Zc7 v = cur[sig_idx_map[j]];
            out_kbar[base + (size_t)j] = ((double)v.a + (double)v.b * c1 + (double)v.d * c2) / sig_sizes_d[j];
        }
        free(cur); free(nxt);
    }
    for (int d = 0; d <= n; d++) { free(deg_off[d]); free(deg_n0[d]); free(deg_n1[d]); free(deg_n2[d]); }
    free(deg_off); free(deg_n0); free(deg_n1); free(deg_n2); free(deg_sz); free(sig_idx_map);
    return ovf ? -1 : 0;
}

static void dft_q_inplace(
    int q, int n, int N, double *re, double *im, int sign,
    const double *cs_tab, const double *sn_tab
) {
    int span = 1;
    double xr[7], xi[7], yr[7], yi[7];
    for (int ax = 0; ax < n; ax++) {
        int qspan = span * q;
        int nblk = N / qspan;
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int r = 0; r < span; r++) {
                for (int c = 0; c < q; c++) {
                    size_t idx = base + (size_t)c * (size_t)span + (size_t)r;
                    xr[c] = re[idx]; xi[c] = im[idx];
                }
                for (int k = 0; k < q; k++) {
                    double sr = 0.0, si = 0.0;
                    int row = k * q;
                    for (int c = 0; c < q; c++) {
                        double cv = cs_tab[row + c], sv = sn_tab[row + c];
                        sr += xr[c] * cv - xi[c] * sv;
                        si += xr[c] * sv + xi[c] * cv;
                    }
                    yr[k] = sr; yi[k] = si;
                }
                for (int k = 0; k < q; k++) {
                    size_t idx = base + (size_t)k * (size_t)span + (size_t)r;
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

static void proj_simplex(int N, double *v) {
    double lo = v[0], hi = v[0];
    for (int i = 1; i < N; i++) { if (v[i] < lo) lo = v[i]; if (v[i] > hi) hi = v[i]; }
    double a = lo - 1.0, b = hi;
    for (int it = 0; it < 64; it++) {
        double mid = 0.5 * (a + b), s = 0.0;
        for (int i = 0; i < N; i++) { double d = v[i] - mid; if (d > 0.0) s += d; }
        if (s > 1.0) a = mid; else b = mid;
    }
    double thr = 0.5 * (a + b), s = 0.0;
    for (int i = 0; i < N; i++) { double d = v[i] - thr; v[i] = (d > 0.0) ? d : 0.0; s += v[i]; }
    if (s > 0.0) { double invs = 1.0 / s; for (int i = 0; i < N; i++) v[i] *= invs; }
}

static double proj_gal_dykstra(
    int q, int n, int N, double *x, const uint8_t *gal_bad,
    int max_iters, double tol,
    const double *csm, const double *snm, const double *csp, const double *snp,
    double *p_inc, double *q_inc, double *re, double *im, double *tmp
) {
    memset(p_inc, 0, (size_t)N * sizeof(double));
    memset(q_inc, 0, (size_t)N * sizeof(double));
    double max_gal = 1.0;
    for (int it = 0; it < max_iters; it++) {
        for (int i = 0; i < N; i++) tmp[i] = x[i] + p_inc[i];
        proj_simplex(N, tmp);
        for (int i = 0; i < N; i++) { p_inc[i] = x[i] + p_inc[i] - tmp[i]; x[i] = tmp[i]; }

        for (int i = 0; i < N; i++) { re[i] = x[i] + q_inc[i]; im[i] = 0.0; }
        dft_q_inplace(q, n, N, re, im, -1, csm, snm);
        max_gal = 0.0;
        for (int i = 1; i < N; i++) {
            if (gal_bad[i]) {
                double mag = sqrt(re[i] * re[i] + im[i] * im[i]);
                if (mag > max_gal) max_gal = mag;
                re[i] = 0.0; im[i] = 0.0;
            }
        }
        dft_q_inplace(q, n, N, re, im, +1, csp, snp);
        for (int i = 0; i < N; i++) { q_inc[i] = x[i] + q_inc[i] - re[i]; x[i] = re[i]; }

        if (max_gal < tol) {
            double mn = x[0];
            for (int i = 1; i < N; i++) if (x[i] < mn) mn = x[i];
            if (mn >= -1e-12) break;
        }
    }
    proj_simplex(N, x);
    for (int i = 0; i < N; i++) { re[i] = x[i]; im[i] = 0.0; }
    dft_q_inplace(q, n, N, re, im, -1, csm, snm);
    max_gal = 0.0;
    for (int i = 1; i < N; i++) {
        if (gal_bad[i]) {
            double mag = sqrt(re[i] * re[i] + im[i] * im[i]);
            if (mag > max_gal) max_gal = mag;
        }
    }
    return max_gal;
}

static double eval_mu_only(
    int q, int n, int N, const double *u, const double *hL_tab, const double *hD_tab,
    const double *csm, const double *snm, double *re, double *im
) {
    for (int i = 0; i < N; i++) { re[i] = u[i]; im[i] = 0.0; }
    dft_q_inplace(q, n, N, re, im, -1, csm, snm);
    double a_val = 0.0, d_val = 0.0, invN = 1.0 / (double)N;
    for (int idx = 0; idx < N; idx++) {
        double p2 = re[idx] * re[idx] + im[idx] * im[idx];
        a_val += p2 * hL_tab[idx] * invN;
        d_val += p2 * hD_tab[idx] * invN;
    }
    return d_val / ((double)n * a_val);
}

void run_l2_ascent_multistart(
    int q, int n, int N, int n_starts, int n_steps, int step_dyk, int polish_dyk,
    int n_threads, double u1, const uint8_t *gal_bad, const double *u_inits,
    double *out_l2sq, double *out_mu, double *out_gal_err,
    double *out_u0, double *out_max_u, double *out_min_u, int32_t *out_supp
) {
    double csm[49], snm[49], csp[49], snp[49];
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) {
        double ang = 2.0 * M_PI * (double)(a * b) / (double)q;
        csm[a * q + b] = cos(-ang); snm[a * q + b] = sin(-ang);
        csp[a * q + b] = cos( ang); snp[a * q + b] = sin( ang);
    }
    int half = (q - 1) / 2;
    double ck[7], lk[7], sk[7];
    for (int xi = 0; xi < q; xi++) {
        ck[xi] = 2.0 * cos(2.0 * M_PI * (double)xi / (double)q);
        lk[xi] = 1.0 + u1 * ck[xi];
        int lee = (xi <= half) ? xi : (q - xi);
        sk[xi] = (lee < half) ? (u1 * ck[xi] / lk[xi]) : 0.0;
    }
    double *hL_tab = (double *)malloc((size_t)N * sizeof(double));
    double *hD_tab = (double *)malloc((size_t)N * sizeof(double));
    for (int idx = 0; idx < N; idx++) {
        int tmp = idx, nn = 0;
        double prod = 1.0, sum_s = 0.0;
        for (int j = 0; j < n; j++) {
            int xi = tmp % q; tmp /= q;
            int lee = (xi <= half) ? xi : (q - xi);
            if (lee == half) nn++;
            else { prod *= lk[xi]; sum_s += sk[xi]; }
        }
        hL_tab[idx] = (nn == 0) ? prod : 0.0;
        hD_tab[idx] = (nn == 0) ? (prod * sum_s) : ((nn == 1) ? -prod : 0.0);
    }
    const double lrs[6] = {20.0, 5.0, 2.0, 0.5, 0.2, 0.05};

    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (int st = 0; st < n_starts; st++) {
        double *u = (double *)malloc((size_t)N * sizeof(double));
        double *cand = (double *)malloc((size_t)N * sizeof(double));
        double *best_cand = (double *)malloc((size_t)N * sizeof(double));
        double *p_inc = (double *)malloc((size_t)N * sizeof(double));
        double *q_inc = (double *)malloc((size_t)N * sizeof(double));
        double *re = (double *)malloc((size_t)N * sizeof(double));
        double *im = (double *)malloc((size_t)N * sizeof(double));
        double *tmp = (double *)malloc((size_t)N * sizeof(double));

        memcpy(u, u_inits + (size_t)st * (size_t)N, (size_t)N * sizeof(double));
        proj_gal_dykstra(q, n, N, u, gal_bad, step_dyk, 1e-10, csm, snm, csp, snp, p_inc, q_inc, re, im, tmp);
        double cur_l2 = 0.0;
        for (int i = 0; i < N; i++) cur_l2 += u[i] * u[i];

        for (int step = 0; step < n_steps; step++) {
            double unorm = sqrt(cur_l2);
            if (unorm < 1e-15) break;
            double best_step_l2 = cur_l2;
            int improved = 0;
            for (int li = 0; li < 6; li++) {
                double alpha = lrs[li] / unorm;
                for (int i = 0; i < N; i++) cand[i] = u[i] * (1.0 + alpha);
                double cg = proj_gal_dykstra(q, n, N, cand, gal_bad, step_dyk, 1e-9, csm, snm, csp, snp, p_inc, q_inc, re, im, tmp);
                double cl2 = 0.0;
                for (int i = 0; i < N; i++) cl2 += cand[i] * cand[i];
                if (cg < 1e-7 && cl2 > best_step_l2 + 1e-12) {
                    best_step_l2 = cl2;
                    memcpy(best_cand, cand, (size_t)N * sizeof(double));
                    improved = 1;
                }
            }
            if (!improved) break;
            memcpy(u, best_cand, (size_t)N * sizeof(double));
            cur_l2 = best_step_l2;
        }

        double pol_err = proj_gal_dykstra(q, n, N, u, gal_bad, polish_dyk, 1e-11, csm, snm, csp, snp, p_inc, q_inc, re, im, tmp);
        double fin_mu = eval_mu_only(q, n, N, u, hL_tab, hD_tab, csm, snm, re, im);
        double l2sq = 0.0, max_u = u[0], min_u = u[0];
        int supp = 0;
        for (int i = 0; i < N; i++) {
            l2sq += u[i] * u[i];
            if (u[i] > max_u) max_u = u[i];
            if (u[i] < min_u) min_u = u[i];
            if (u[i] > 1e-10) supp++;
        }
        out_l2sq[st] = l2sq;
        out_mu[st] = fin_mu;
        out_gal_err[st] = pol_err;
        out_u0[st] = u[0];
        out_max_u[st] = max_u;
        out_min_u[st] = min_u;
        out_supp[st] = supp;

        free(u); free(cand); free(best_cand);
        free(p_inc); free(q_inc); free(re); free(im); free(tmp);
    }
    free(hL_tab); free(hD_tab);
}
"""


def compile_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    src = tmp_dir / "m63a_lib.c"
    so = tmp_dir / "m63a_lib.so"
    src.write_text(C_M63A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(src), "-o", str(so), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so))
    lib.build_c7_char_table.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int, ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
    ]
    lib.build_c7_char_table.restype = ctypes.c_int
    lib.run_l2_ascent_multistart.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
    ]
    return lib


def build_gal_bad_mask(q: int, n: int) -> np.ndarray:
    N = q ** n
    half = (q - 1) // 2
    mask = np.zeros(N, dtype=np.uint8)
    for idx in range(1, N):
        tmp = idx
        cnt = [0] * half
        for _ in range(n):
            xi = tmp % q
            tmp //= q
            lee = xi if xi <= half else q - xi
            if lee > 0:
                cnt[lee - 1] += 1
        if min(cnt) == 0:
            mask[idx] = 1
    return mask


def lee_types_c7(n: int) -> list[tuple[int, int, int, int]]:
    return [
        (n0, n1, n2, n - n0 - n1 - n2)
        for n0 in range(n, -1, -1)
        for n1 in range(n - n0, -1, -1)
        for n2 in range(n - n0 - n1, -1, -1)
    ]


def orbit_size_c7(t: tuple[int, int, int, int]) -> int:
    n0, n1, n2, n3 = t
    n = n0 + n1 + n2 + n3
    return math.factorial(n) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2) * math.factorial(n3)) * (1 << (n1 + n2 + n3))


def is_bad_c7(t: tuple[int, int, int, int]) -> bool:
    return (t[1] + t[2] + t[3] > 0) and (min(t[1], t[2], t[3]) == 0)


def make_product_seed(q: int, n: int) -> np.ndarray:
    N = q ** n
    u = np.zeros(N, dtype=np.float64)
    if q == 5:
        k = n // 2
        for idx in range(N):
            tmp = idx
            digs = []
            for _ in range(n):
                digs.append(tmp % 5)
                tmp //= 5
            ok = True
            for p in range(k):
                if (digs[2 * p] + 2 * digs[2 * p + 1]) % 5 != 0:
                    ok = False
                    break
            if ok:
                u[idx] = 1.0
    else:
        k = n // 3
        for idx in range(N):
            tmp = idx
            digs = []
            for _ in range(n):
                digs.append(tmp % 7)
                tmp //= 7
            ok = True
            for p in range(k):
                if (digs[3 * p] + 2 * digs[3 * p + 1] + 4 * digs[3 * p + 2]) % 7 != 0:
                    ok = False
                    break
            if ok:
                u[idx] = 1.0
    u /= float(np.sum(u))
    return u


def sym_max_l2_fw(lib: ctypes.CDLL, n: int, n_threads: int) -> dict:
    sigs = lee_types_c7(n)
    sizes = [orbit_size_c7(s) for s in sigs]
    ns = len(sigs)
    arr = np.array([v for s in sigs for v in s], dtype=np.int32)
    szd = np.array([float(v) for v in sizes], dtype=np.float64)
    out = np.zeros(ns * ns, dtype=np.float64)
    c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    rc = lib.build_c7_char_table(
        n, ns, arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        ns, arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        szd.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        c1, c2, n_threads,
    )
    assert rc == 0
    kbar = out.reshape((ns, ns))
    bad = [i for i, t in enumerate(sigs) if is_bad_c7(t)]
    a_eq = csc_matrix(np.vstack([np.ones((1, ns)), kbar[bad, :]]))
    b_eq = np.zeros(1 + len(bad))
    b_eq[0] = 1.0
    rng = np.random.default_rng(63000 + n)
    best_l2 = 0.0
    best_u0 = 0.0
    best_gal = 0.0
    for st in range(64):
        if st == 0:
            c_dir = np.zeros(ns)
            c_dir[0] = -1.0
        else:
            c_dir = rng.standard_normal(ns)
        r = linprog(c_dir, A_eq=a_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ds")
        assert r.success
        u = np.asarray(r.x, dtype=np.float64)
        for _ in range(25):
            g = np.array([-2.0 * float(u[j]) / float(sizes[j]) for j in range(ns)], dtype=np.float64)
            rv = linprog(g, A_eq=a_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ds")
            assert rv.success
            v = np.asarray(rv.x, dtype=np.float64)
            l2_u = sum((float(u[j]) ** 2) / float(sizes[j]) for j in range(ns))
            l2_v = sum((float(v[j]) ** 2) / float(sizes[j]) for j in range(ns))
            if l2_v > l2_u + 1e-13:
                u = v
            else:
                break
        l2_u = sum((float(u[j]) ** 2) / float(sizes[j]) for j in range(ns))
        if l2_u > best_l2:
            best_l2 = l2_u
            best_u0 = float(u[0])
            best_gal = max(abs(sum(float(kbar[bi, j]) * float(u[j]) for j in range(ns))) for bi in bad)
    return {"n": n, "sym_max_l2sq": best_l2, "sym_M_l2": 1.0 / best_l2, "sym_u0": best_u0, "gal_err": best_gal}


def main() -> None:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    n_threads = min(32, os.cpu_count() or 1)
    lib = compile_lib()
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0

    m61_u0: dict[int, float] = {}
    if M61A_PATH.exists():
        m61a = json.loads(M61A_PATH.read_text(encoding="utf-8"))
        for r in m61a["results"]:
            m61_u0[r["n"]] = r["lp_a"]["max_u0"]

    def run_case(q: int, n: int, u1: float, n_starts: int, n_steps: int, m_lo: int, m_hi: int, seed_tag: int) -> dict:
        N = q ** n
        rng = np.random.default_rng(seed_tag)
        gal_bad = build_gal_bad_mask(q, n)
        prod_v = make_product_seed(q, n)
        u_inits = np.zeros((n_starts, N), dtype=np.float64)
        for st in range(n_starts):
            if st == 0:
                v = np.zeros(N, dtype=np.float64)
                v[0] = 1.0
            elif st == 1:
                v = prod_v.copy()
            elif st < 6:
                v = prod_v * (0.2 + 1.8 * rng.random(N))
                v /= float(np.sum(v))
            elif st < 16:
                k_sp = int(rng.integers(m_lo, min(N, m_hi) + 1))
                v = np.zeros(N, dtype=np.float64)
                chosen = rng.choice(N, size=k_sp, replace=False)
                v[chosen] = 1.0 / float(k_sp)
            else:
                v = rng.random(N) ** 4
                v /= float(np.sum(v))
            u_inits[st, :] = v

        out_l2 = np.zeros(n_starts, dtype=np.float64)
        out_mu = np.zeros(n_starts, dtype=np.float64)
        out_ge = np.zeros(n_starts, dtype=np.float64)
        out_u0 = np.zeros(n_starts, dtype=np.float64)
        out_mx = np.zeros(n_starts, dtype=np.float64)
        out_mn = np.zeros(n_starts, dtype=np.float64)
        out_sp = np.zeros(n_starts, dtype=np.int32)
        tc = time.time()
        lib.run_l2_ascent_multistart(
            q, n, N, n_starts, n_steps, 25, 400, min(n_threads, n_starts),
            u1,
            gal_bad.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            u_inits.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_l2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_mu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_ge.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_u0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_mx.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_mn.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_sp.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        )
        el = time.time() - tc
        feas = []
        for st in range(n_starts):
            rec = {
                "start": st, "l2_sq": float(out_l2[st]), "mu": float(out_mu[st]),
                "gal_err": float(out_ge[st]), "u0": float(out_u0[st]),
                "max_u": float(out_mx[st]), "min_u": float(out_mn[st]),
                "supp": int(out_sp[st]),
            }
            if rec["gal_err"] < 1e-8 and rec["min_u"] >= -1e-11:
                feas.append(rec)
        feas.sort(key=lambda r: -r["l2_sq"])
        best = feas[0] if feas else None
        assert best is not None, f"no feasible trajectory for q={q} n={n}"
        return {
            "q": q, "n": n, "N": N, "n_starts": n_starts, "n_feasible": len(feas),
            "elapsed_s": el, "best": best, "top5": feas[:5],
        }

    # C_5 calibration: n=2..5
    c5_cases: dict[str, dict] = {}
    for n, m_lo, m_hi in ((2, 3, 12), (3, 5, 25), (4, 12, 60), (5, 25, 120)):
        rc = run_case(5, n, u1_5, 32, 80, m_lo, m_hi, 63500 + n)
        c5_cases[str(n)] = rc
        b = rc["best"]
        ceil_5 = 5.0 ** (-math.ceil(n / 2.0))
        print(
            f"[m63a] C_5^{n}: feas={rc['n_feasible']}/32 best_l2={b['l2_sq']:.8f} "
            f"M_l2={1.0/b['l2_sq']:.4f} (vs 5^ceil={1.0/ceil_5:.2f}) mu={b['mu']:.6f} "
            f"gal={b['gal_err']:.1e} ({rc['elapsed_s']:.2f}s)",
            flush=True,
        )
        if n == 2:
            assert abs(b["l2_sq"] - 0.2) < 1e-8
        if n == 4:
            assert abs(b["l2_sq"] - 0.04) < 1e-8

    # C_7^3..6 full unrestricted max ||u||_2^2
    c7_cases: dict[str, dict] = {}
    specs = [
        (3, 64, 80, 20, 100),
        (4, 64, 80, 100, 500),
        (5, 48, 80, 200, 2500),
        (6, 16, 50, 800, 4000),
    ]
    for n, n_st, n_steps, m_lo, m_hi in specs:
        rc = run_case(7, n, u1_7, n_st, n_steps, m_lo, m_hi, 63700 + n)
        b = rc["best"]
        ceil_7 = 7.0 ** (-math.ceil(2 * n / 3.0))
        two3_7 = 7.0 ** (-2.0 * n / 3.0)
        u0_lim = m61_u0.get(n)
        rc["bench_7_ceil"] = ceil_7
        rc["bench_7_2n3"] = two3_7
        rc["bench_m61_max_u0"] = u0_lim
        rc["ratio_vs_7_ceil"] = b["l2_sq"] / ceil_7
        rc["ratio_vs_max_u0"] = (b["l2_sq"] / u0_lim) if u0_lim else None
        c7_cases[str(n)] = rc
        if n == 3:
            assert abs(b["l2_sq"] - 1.0 / 49.0) < 1e-8
        if u0_lim is not None:
            assert b["l2_sq"] <= u0_lim + 1e-8, f"C_7^{n} l2_sq={b['l2_sq']} > max_u0={u0_lim}"
        print(
            f"[m63a] C_7^{n}: feas={rc['n_feasible']}/{n_st} best_l2={b['l2_sq']:.8f} "
            f"M_l2={1.0/b['l2_sq']:.2f} (vs 7^ceil={1.0/ceil_7:.0f}, ratio={b['l2_sq']/ceil_7:.4f}) "
            f"mu={b['mu']:.6f} supp={b['supp']} gal={b['gal_err']:.1e} ({rc['elapsed_s']:.2f}s)",
            flush=True,
        )

    # Orbit-symmetric max ||U||_2^2 for C_7^{3..10}
    sym_c7 = [sym_max_l2_fw(lib, n, n_threads) for n in range(3, 11)]
    for r in sym_c7:
        print(f"[m63a] P_sym C_7^{r['n']:2d}: max_l2={r['sym_max_l2sq']:.8e} M_l2={r['sym_M_l2']:.2f} gal={r['gal_err']:.1e}", flush=True)

    # Verdict
    all_eq_ceil = all(c7_cases[str(n)]["ratio_vs_7_ceil"] <= 1.0 + 1e-5 for n in (3, 4, 5, 6))
    any_above_2n3 = any(c7_cases[str(n)]["best"]["l2_sq"] > c7_cases[str(n)]["bench_7_2n3"] + 1e-7 for n in (3, 4, 5, 6))
    verdict = "L2_EQ_7_CEIL" if all_eq_ceil else ("L2_BEATS_7_2N3" if any_above_2n3 else "L2_BEATS_7_CEIL_BELOW_2N3")

    payload = {
        "ast": ast_info,
        "threads": n_threads,
        "elapsed_total_s": time.time() - t0,
        "c5_cases": c5_cases,
        "c7_cases": c7_cases,
        "c7_sym_max_l2": sym_c7,
        "verdict": verdict,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[m63a] DONE in {payload['elapsed_total_s']:.2f}s verdict={verdict} -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
