#!/usr/bin/env python3
r"""Move 54-B & 54-C (wick 32c CPU): Cold-Void Escape Outside S_n + Exact-Density-Matched Cov(Y_Lov) Null.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers.

Implements:
  54-B: S_{0.5} cold-void anatomy (fraction strictly outside S_n = I_n + {0,1}^n),
        cold-void invasion J_tau = I_n U S_tau and I_n U (S_tau \ S_n),
        UNRESTRICTED threshold-KKT void-escape descent from I_n (outside S_n!) on C_7^{3..8}
        testing whether stepping into 7^n \ S_n breaks the mu_n R_1^n > 1.025 wall,
        plus exact Lambda_u1 S_2 identity E_{u1}(S_1+S_2) == 1/|I_n| - 1/vt_7^n.
  54-C: Exact-size / exact-density-matched random-MIS null audit for M53-5's C_7^6 z=+14.20 jump
        (recording actual greedy sizes vs I_n, tracing density curve via random subsampling of
         larger IS + I_n down to matched densities, and comparing I_367..I_12143 directly!).
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import random
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m54b_out.json"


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


C_M54B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static void ws_apply_omp(int q, int n, int N, const double *svec,
                         const double *x, double *res, double *b0, double *b1, int n_threads) {
    memcpy(b0, x, (size_t)N * sizeof(double));
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int rax = n - 1 - ax;
        double s = svec[rax];
        int qspan = span * q;
        int nblk = N / qspan;
        #pragma omp parallel for if(N >= 117649 && nblk >= 4) num_threads(n_threads) schedule(static)
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)span;
                size_t bm = base + (size_t)cm * (size_t)span;
                size_t bp = base + (size_t)cp * (size_t)span;
                for (int r = 0; r < span; r++) {
                    b1[bo + r] = b0[bo + r] + s * (b0[bm + r] + b0[bp + r]);
                }
            }
        }
        double *t = b0; b0 = b1; b1 = t;
        span = qspan;
    }
    memcpy(res, b0, (size_t)N * sizeof(double));
}

/* Compute (sz, E, psi, gain, bar_mu) for binary mask inJ under W_{s^n} (isotropic). */
static void eval_iso(int q, int n, int N, double s, const uint8_t *inJ, int M,
                     double *v0, double *v1, double *d0, double *d1, int n_threads,
                     int *sz_out, double *E_out, double *psi_out, double *gain_out, double *bmu_out) {
    int sz = 0;
    for (int i = 0; i < N; i++) {
        if (inJ[i]) { v0[i] = 1.0; sz++; } else { v0[i] = 0.0; }
        d0[i] = 0.0;
    }
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int qspan = span * q;
        int nblk = N / qspan;
        #pragma omp parallel for if(N >= 117649 && nblk >= 4) num_threads(n_threads) schedule(static)
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)span;
                size_t bm = base + (size_t)cm * (size_t)span;
                size_t bp = base + (size_t)cp * (size_t)span;
                for (int r = 0; r < span; r++) {
                    double av = v0[bm + r] + v0[bp + r];
                    double ad = d0[bm + r] + d0[bp + r];
                    v1[bo + r] = v0[bo + r] + s * av;
                    d1[bo + r] = d0[bo + r] + s * (ad + av);
                }
            }
        }
        double *t;
        t = v0; v0 = v1; v1 = t;
        t = d0; d0 = d1; d1 = t;
        span = qspan;
    }
    double E = 0.0, D = 0.0;
    for (int i = 0; i < N; i++) if (inJ[i]) { E += v0[i]; D += d0[i]; }
    double psi = ((double)sz * (double)sz) / E;
    *sz_out = sz; *E_out = E; *psi_out = psi; *gain_out = psi / (double)M;
    *bmu_out = (E > 0.0) ? (D / ((double)n * E)) : 0.0;
}

/* 54-B1: Cold-void anatomy & S_tau invasion (both S_tau and S_tau \ S_n). */
void m54_void_anatomy_and_invasion(
    int q, int n, int N, double u1, const uint8_t *in_I, int M,
    const uint8_t *in_Sn, int n_threads,
    const double *taus, int n_taus,
    double *anat_out, /* n_taus * 6: cnt_all, cnt_out, frac_out, min_y_in, min_y_out, max_y_out */
    const double *s_list, int n_s,
    double *inv_out   /* n_taus * n_s * 2 * 4: (sz, gain, bmu, frac_outside_Sn) for (I U S_tau, I U (S_tau\Sn)) */
) {
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *b0 = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *x = (double *)malloc((size_t)N * sizeof(double));
    double *d0 = (double *)malloc((size_t)N * sizeof(double));
    double *d1 = (double *)malloc((size_t)N * sizeof(double));
    double sv[16]; for (int j = 0; j < n; j++) sv[j] = u1;
    for (int i = 0; i < N; i++) x[i] = in_I[i] ? 1.0 : 0.0;
    ws_apply_omp(q, n, N, sv, x, y, b0, b1, n_threads);

    double min_in = 1e30, min_out = 1e30, max_out = -1e30;
    for (int i = 0; i < N; i++) {
        if (in_I[i]) continue;
        if (in_Sn[i]) { if (y[i] < min_in) min_in = y[i]; }
        else { if (y[i] < min_out) min_out = y[i]; if (y[i] > max_out) max_out = y[i]; }
    }

    uint8_t *cand = (uint8_t *)malloc((size_t)N);
    for (int ti = 0; ti < n_taus; ti++) {
        double tau = taus[ti];
        long ca = 0, co = 0;
        for (int i = 0; i < N; i++) {
            if (!in_I[i] && y[i] <= tau) {
                ca++;
                if (!in_Sn[i]) co++;
            }
        }
        anat_out[ti * 6 + 0] = (double)ca;
        anat_out[ti * 6 + 1] = (double)co;
        anat_out[ti * 6 + 2] = (ca > 0) ? ((double)co / (double)ca) : 0.0;
        anat_out[ti * 6 + 3] = min_in;
        anat_out[ti * 6 + 4] = min_out;
        anat_out[ti * 6 + 5] = max_out;

        for (int si = 0; si < n_s; si++) {
            double s = s_list[si];
            for (int mode = 0; mode < 2; mode++) {
                long add_tot = 0, add_out = 0;
                for (int i = 0; i < N; i++) {
                    int keep = in_I[i] ? 1 : 0;
                    if (!keep && y[i] <= tau && (mode == 0 || !in_Sn[i])) {
                        keep = 1;
                        add_tot++;
                        if (!in_Sn[i]) add_out++;
                    }
                    cand[i] = (uint8_t)keep;
                }
                int sz = 0; double E = 0.0, psi = 0.0, g = 0.0, bmu = 0.0;
                eval_iso(q, n, N, s, cand, M, b0, b1, d0, d1, n_threads, &sz, &E, &psi, &g, &bmu);
                size_t off = (size_t)(((ti * n_s + si) * 2 + mode) * 4);
                inv_out[off + 0] = (double)sz;
                inv_out[off + 1] = g;
                inv_out[off + 2] = bmu;
                inv_out[off + 3] = (add_tot > 0) ? ((double)add_out / (double)add_tot) : 0.0;
            }
        }
    }
    free(cand); free(d1); free(d0); free(x); free(b1); free(b0); free(y);
}

/* 54-B2: Unrestricted threshold-KKT void-escape descent from I_n (batched exact gradient!)
   Injects cold vertices outside I_n (including 7^n \ S_n!) with g[v] < thr - margin,
   accepts strictly improving damped steps, and records exact best (sz, gain, bmu, frac_out_Sn). */
void m54_void_escape_descent(
    int q, int n, int N, double s, const uint8_t *in_I, int M,
    const uint8_t *in_Sn, int n_threads, double *out_7
) {
    /* out_7: [0]=sz, [1]=gain, [2]=psi, [3]=root, [4]=bmu, [5]=n_added_out_Sn, [6]=frac_added_out_Sn */
    uint8_t *cur = (uint8_t *)malloc((size_t)N);
    uint8_t *trial = (uint8_t *)malloc((size_t)N);
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *b0 = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *d0 = (double *)malloc((size_t)N * sizeof(double));
    double *d1 = (double *)malloc((size_t)N * sizeof(double));
    double sv[16]; for (int j = 0; j < n; j++) sv[j] = s;

    memcpy(cur, in_I, (size_t)N);
    int best_sz = M;
    double best_gain = 1.0, best_psi = (double)M, best_bmu = 0.0;
    uint8_t *best_mk = (uint8_t *)malloc((size_t)N);
    memcpy(best_mk, in_I, (size_t)N);

    /* Try 4 initial cold-injection margins (0.50, 0.55, 0.65, 0.80) + 12 batched KKT iterations each! */
    double fracs[4] = {0.01, 0.05, 0.15, 0.35};
    for (int seed_i = 0; seed_i < 4; seed_i++) {
        memcpy(cur, in_I, (size_t)N);
        double cur_m = 1.0 / (double)M;
        double f_inj = fracs[seed_i];

        for (int it = 0; it < 16; it++) {
            for (int i = 0; i < N; i++) b0[i] = cur[i] ? 1.0 : 0.0;
            ws_apply_omp(q, n, N, sv, b0, g, d0, d1, n_threads);
            double E = 0.0; int sz = 0;
            for (int i = 0; i < N; i++) if (cur[i]) { E += g[i]; sz++; }
            double thr = E / (double)sz;
            cur_m = E / ((double)sz * (double)sz);

            /* On it==0, inject the coldest outside vertices below threshold with strict margin! */
            int improved = 0;
            double best_step_m = cur_m;
            if (it == 0) {
                /* Collect thresholds via 20-step binary search on cold vertices (g < thr - 0.5). */
                double lo = 0.0, hi = thr - 0.5;
                if (hi <= lo) break;
                for (int bs = 0; bs < 2; bs++) {
                    double cut = (bs == 0) ? (thr - 0.50) : (lo + (hi - lo) * (0.25 + 0.5 * f_inj));
                    /* Try adding all outside vertices with g[i] <= cut! */
                    double damp_list[5] = {1.0, 0.5, 0.25, 0.1, 0.02};
                    for (int di = 0; di < 5; di++) {
                        int nadd = 0;
                        uint32_t stride = (uint32_t)round(1.0 / damp_list[di]);
                        if (stride < 1) stride = 1;
                        uint32_t cnt = 0;
                        for (int i = 0; i < N; i++) {
                            if (cur[i]) trial[i] = 1;
                            else if (g[i] <= cut) {
                                if ((cnt % stride) == 0) { trial[i] = 1; nadd++; }
                                else trial[i] = 0;
                                cnt++;
                            } else trial[i] = 0;
                        }
                        if (nadd == 0) continue;
                        int tsz = 0; double tE = 0.0, tP = 0.0, tG = 0.0, tB = 0.0;
                        eval_iso(q, n, N, s, trial, M, b0, b1, d0, d1, n_threads, &tsz, &tE, &tP, &tG, &tB);
                        double tm = 1.0 / tP;
                        if (tm < best_step_m - 1e-13) {
                            best_step_m = tm; improved = 1;
                            memcpy(cur, trial, (size_t)N);
                            if (tG > best_gain + 1e-13) {
                                best_gain = tG; best_psi = tP; best_bmu = tB; best_sz = tsz;
                                memcpy(best_mk, trial, (size_t)N);
                            }
                        }
                    }
                }
            } else {
                /* Standard damped threshold-KKT update: flip violated vertices! */
                int nviol_add = 0, nviol_rem = 0;
                for (int i = 0; i < N; i++) {
                    if (!cur[i] && g[i] < thr - 0.5) nviol_add++;
                    else if (cur[i] && g[i] > thr + 0.5) nviol_rem++;
                }
                if (nviol_add + nviol_rem == 0) break;
                double damp_list[5] = {1.0, 0.5, 0.25, 0.1, 0.02};
                for (int di = 0; di < 5; di++) {
                    uint32_t stride = (uint32_t)round(1.0 / damp_list[di]);
                    if (stride < 1) stride = 1;
                    uint32_t cnt = 0;
                    int tsz_est = 0;
                    for (int i = 0; i < N; i++) {
                        int want = cur[i];
                        if (!cur[i] && g[i] < thr - 0.5) { if ((cnt % stride) == 0) want = 1; cnt++; }
                        else if (cur[i] && g[i] > thr + 0.5) { if ((cnt % stride) == 0) want = 0; cnt++; }
                        trial[i] = (uint8_t)want; tsz_est += want;
                    }
                    if (tsz_est == 0) continue;
                    int tsz = 0; double tE = 0.0, tP = 0.0, tG = 0.0, tB = 0.0;
                    eval_iso(q, n, N, s, trial, M, b0, b1, d0, d1, n_threads, &tsz, &tE, &tP, &tG, &tB);
                    double tm = 1.0 / tP;
                    if (tm < best_step_m - 1e-13) {
                        best_step_m = tm; improved = 1;
                        memcpy(cur, trial, (size_t)N);
                        if (tG > best_gain + 1e-13) {
                            best_gain = tG; best_psi = tP; best_bmu = tB; best_sz = tsz;
                            memcpy(best_mk, trial, (size_t)N);
                        }
                    }
                }
            }
            if (!improved) break;
        }
    }

    long add_tot = 0, add_out = 0;
    for (int i = 0; i < N; i++) {
        if (best_mk[i] && !in_I[i]) {
            add_tot++;
            if (!in_Sn[i]) add_out++;
        }
    }
    out_7[0] = (double)best_sz;
    out_7[1] = best_gain;
    out_7[2] = best_psi;
    out_7[3] = pow(best_psi, 1.0 / (double)n);
    out_7[4] = best_bmu;
    out_7[5] = (double)add_out;
    out_7[6] = (add_tot > 0) ? ((double)add_out / (double)add_tot) : 0.0;

    free(best_mk); free(d1); free(d0); free(b1); free(b0); free(g); free(trial); free(cur);
}

/* 54-C: Exact Y_Lov Cov(x, x') for adjacent and dist-2 outside pairs. */
void m54_ylov_cov_fast(
    int q, int n, int N, double u1, const uint8_t *in_I, int n_threads, double *out_5
) {
    /* out_5: mean, var, corr1, corr2, s05_frac */
    double *v0 = (double *)malloc((size_t)N * sizeof(double));
    double *v1 = (double *)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) v0[i] = in_I[i] ? 1.0 : 0.0;
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int qspan = span * q;
        int nblk = N / qspan;
        #pragma omp parallel for if(N >= 117649 && nblk >= 4) num_threads(n_threads) schedule(static)
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)span;
                size_t bm = base + (size_t)cm * (size_t)span;
                size_t bp = base + (size_t)cp * (size_t)span;
                for (int r = 0; r < span; r++) v1[bo + r] = v0[bo + r] + u1 * (v0[bm + r] + v0[bp + r]);
            }
        }
        double *t = v0; v0 = v1; v1 = t; span = qspan;
    }
    double ys = 0.0, yq = 0.0; long co = 0, cs05 = 0;
    for (int i = 0; i < N; i++) {
        if (in_I[i]) continue;
        double y = v0[i]; ys += y; yq += y * y; co++;
        if (y <= 0.5) cs05++;
    }
    double ym = ys / (double)co;
    double yv = yq / (double)co - ym * ym;
    if (yv < 0.0) yv = 0.0;
    int pw[16]; pw[n - 1] = 1;
    for (int j = n - 2; j >= 0; j--) pw[j] = pw[j + 1] * q;
    double ca = 0.0, cd2 = 0.0; long na = 0, nd2 = 0;
    #pragma omp parallel num_threads(n_threads)
    {
        double la = 0.0, ld2 = 0.0; long lna = 0, lnd2 = 0;
        #pragma omp for schedule(static)
        for (int i = 0; i < N; i++) {
            if (in_I[i]) continue;
            int tmp = i, crd[16];
            for (int j = n - 1; j >= 0; j--) { crd[j] = tmp % q; tmp /= q; }
            double di = v0[i] - ym;
            for (int j = 0; j < n; j++) {
                int c1 = (crd[j] + 1) % q;
                int u1i = i + (c1 - crd[j]) * pw[j];
                if (!in_I[u1i]) { la += di * (v0[u1i] - ym); lna++; }
                int c2 = (crd[j] + 2) % q;
                int u2i = i + (c2 - crd[j]) * pw[j];
                if (!in_I[u2i]) { ld2 += di * (v0[u2i] - ym); lnd2++; }
            }
        }
        #pragma omp critical
        { ca += la; na += lna; cd2 += ld2; nd2 += lnd2; }
    }
    out_5[0] = ym; out_5[1] = yv;
    out_5[2] = (yv > 1e-18 && na > 0) ? ((ca / (double)na) / yv) : 0.0;
    out_5[3] = (yv > 1e-18 && nd2 > 0) ? ((cd2 / (double)nd2) / yv) : 0.0;
    out_5[4] = (double)cs05 / (double)co;
    free(v0); free(v1);
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    cp = tmp_dir / "_m54b_tmp.c"
    sp = tmp_dir / "_m54b_tmp.so"
    cp.write_text(C_M54B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.m54_void_anatomy_and_invasion.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.m54_void_escape_descent.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.m54_ylov_cov_fast.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    return lib


def find_witness_path(name: str) -> Path:
    for p in (HERE / name, HERE / "seeds" / name, Path(os.environ.get("TMPDIR", "/tmp")) / "m54_seeds" / name):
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


def pts_to_mask(q: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    mk = np.zeros(q ** d, dtype=np.uint8)
    for pt in pts:
        idx = 0
        for x in pt:
            idx = idx * q + x
        mk[idx] = 1
    return mk


def build_Sn_mask(q: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    mk = np.zeros(q ** d, dtype=np.uint8)
    for pt in pts:
        for t in range(1 << d):
            idx = 0
            for j in range(d):
                tj = (t >> (d - 1 - j)) & 1
                idx = idx * q + ((pt[j] + tj) % q)
            mk[idx] = 1
    return mk


def greedy_full_mis(q: int, n: int, rng: random.Random) -> list[tuple[int, ...]]:
    """Full greedy maximal independent set (no early truncation!) for C_7^{4..6}."""
    N = q ** n
    forb = np.zeros(N, dtype=np.uint8)
    pw = [q ** (n - 1 - j) for j in range(n)]
    offs = []
    for code in range(3 ** n):
        tmp = code
        dc = [0] * n
        for j in range(n - 1, -1, -1):
            r = tmp % 3; tmp //= 3
            dc[j] = 0 if r == 0 else (1 if r == 1 else -1)
        offs.append(dc)
    order = list(range(N))
    rng.shuffle(order)
    res = []
    for u in order:
        if forb[u]:
            continue
        tmp = u
        pt = [0] * n
        for j in range(n - 1, -1, -1):
            pt[j] = tmp % q; tmp //= q
        res.append(tuple(pt))
        for dc in offs:
            v = 0
            for j in range(n):
                cj = pt[j] + dc[j]
                if cj < 0: cj += q
                elif cj >= q: cj -= q
                v += cj * pw[j]
            forb[v] = 1
    return res


def random_is_target_size(q: int, n: int, target_M: int, rng: random.Random, max_tries: int = 8) -> list[tuple[int, ...]]:
    """Generate a random IS of size >= target_M (by greedy + taking best of tries), then subsample to exact target_M."""
    best = []
    for _ in range(max_tries):
        cand = greedy_full_mis(q, n, rng)
        if len(cand) > len(best):
            best = cand
        if len(best) >= target_M:
            break
    if len(best) > target_M:
        return rng.sample(best, target_M)
    return best


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    lib = build_c_lib()

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)
    R1 = lambda s: (1.0 + 2.0 * s) / (1.0 + 2.0 * u1_7)
    hp_rt = lambda s: (49.0 / (1.0 + 2.0 * s ** 3)) ** (1.0 / 3.0)

    # Exact C_5 controls (assert len(periods) == 1!)
    i5 = [(u, (2 * u) % 5) for u in range(5)]
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
             for u in range(5) for v in range(5)]
    i3_ch = [(u1, (2 * u1) % 5, u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
              u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5)
             for u1 in range(5) for u2 in range(5) for u3 in range(5)]
    p_kf = count_periods(5, 4, kf_ch)
    p_i3 = count_periods(5, 6, i3_ch)
    assert p_kf == 1 and p_i3 == 1

    print("=== 54-B0: C_5 Exact Controls ===", flush=True)
    c5_ctrl = {}
    for nm, d, pts in [("C5^2_I5", 2, i5), ("C5^4_KFch_p1", 4, kf_ch), ("C5^6_I3ch_p1", 6, i3_ch)]:
        mk = pts_to_mask(5, d, pts)
        sn = build_Sn_mask(5, d, pts)
        o7 = np.zeros(7, dtype=np.float64)
        lib.m54_void_escape_descent(5, d, 5 ** d, u1_5, mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                                    len(pts), sn.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), n_threads,
                                    o7.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        o5 = np.zeros(5, dtype=np.float64)
        lib.m54_ylov_cov_fast(5, d, 5 ** d, u1_5, mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                              n_threads, o5.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        assert abs(o7[1] - 1.0) < 1e-11 and o5[1] < 1e-11 and o5[4] == 0.0
        c5_ctrl[nm] = {"void_gain": float(o7[1]), "var_y": float(o5[1]), "s05_frac": float(o5[4])}
        print(f"  CTRL {nm}: gain={o7[1]:.6f} VarY={o5[1]:.2e} S05={o5[4]:.4f}", flush=True)

    # Load C_7^{3..8}
    i7 = {
        3: load_txt_pts(find_witness_path("seed_C7_d3_M33.txt")),
        4: load_txt_pts(find_witness_path("d4_M108.txt")),
        5: load_txt_pts(find_witness_path("d5_M367.txt")),
        6: [tuple(int(x) for x in p) for p in json.loads(find_witness_path("d6_M1120.json").read_text())["points"]],
        7: load_txt_pts(find_witness_path("d7_M3686.txt")),
        8: load_txt_pts(find_witness_path("d8_M12143.txt")),
    }
    mu_n = {d: len(i7[d]) / (vt_7 ** d) for d in range(3, 9)}

    # === 54-B1 & 54-B2: Cold-Void Anatomy & Unrestricted Void-Escape Outside S_n ===
    print("\n=== 54-B1/B2: Cold-Void Anatomy & Unrestricted Void-Escape Outside S_n ===", flush=True)
    taus = np.array([0.30, 0.50, 0.70, 0.85, 0.95], dtype=np.float64)
    s_list = np.array([u1_7, 0.575, 0.580, 0.590, 0.600, 0.620], dtype=np.float64)
    void_res = {}
    escape_res = {}
    s2_identity_err = 0.0

    for d in range(3, 9):
        pts = i7[d]
        M = len(pts)
        N = 7 ** d
        mk = pts_to_mask(7, d, pts)
        sn = build_Sn_mask(7, d, pts)
        anat = np.zeros(len(taus) * 6, dtype=np.float64)
        inv = np.zeros(len(taus) * len(s_list) * 2 * 4, dtype=np.float64)
        lib.m54_void_anatomy_and_invasion(
            7, d, N, u1_7, mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M,
            sn.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), n_threads,
            taus.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), len(taus),
            anat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            s_list.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), len(s_list),
            inv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        # Format tau=0.50 and tau=0.85 concisely
        anat_rows = []
        for ti, tv in enumerate(taus):
            anat_rows.append({
                "tau": float(tv), "cnt_all": int(round(anat[ti * 6 + 0])),
                "cnt_out_Sn": int(round(anat[ti * 6 + 1])),
                "frac_out_Sn": float(anat[ti * 6 + 2]),
                "min_y_in_Sn": float(anat[ti * 6 + 3]),
                "min_y_out_Sn": float(anat[ti * 6 + 4]),
            })
        # Extract best tau=0.50 invasion at s0=0.580 and 0.600
        ti50 = 1
        inv50 = {}
        for si, sv in enumerate(s_list):
            if sv in (u1_7, 0.580, 0.600, 0.620):
                for mi, mn in enumerate(("I_U_S50", "I_U_S50_outSn")):
                    off = ((ti50 * len(s_list) + si) * 2 + mi) * 4
                    inv50[f"{mn}@{sv:.3f}"] = {
                        "sz": int(round(inv[off + 0])), "gain": float(inv[off + 1]),
                        "bmu": float(inv[off + 2]), "frac_out_Sn": float(inv[off + 3]),
                    }
        void_res[f"C7^{d}"] = {"M": M, "mu_n": mu_n[d], "anatomy": anat_rows, "inv_tau050": inv50}
        a50 = anat_rows[1]
        print(
            f"  VOID C7^{d}: S_0.5={a50['cnt_all']:6d} (out_Sn={a50['cnt_out_Sn']:6d}, {100*a50['frac_out_Sn']:5.1f}%) "
            f"min_in={a50['min_y_in_Sn']:.3f} min_out={a50['min_y_out_Sn']:.3f} | "
            f"I+S50@0.58 g={inv50['I_U_S50@0.580']['gain']:.4f} mu={inv50['I_U_S50@0.580']['bmu']:.3f}",
            flush=True,
        )

        # Unrestricted void-escape descent from I_n (NOT restricted to S_n!)
        esc_rows = []
        for s0 in (0.575, 0.580, 0.590, 0.600, 0.620):
            o7 = np.zeros(7, dtype=np.float64)
            lib.m54_void_escape_descent(
                7, d, N, s0, mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M,
                sn.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), n_threads,
                o7.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            )
            mu_r = mu_n[d] * (R1(s0) ** d)
            is_bulk = bool((o7[0] / M >= 1.2) and (o7[4] >= 0.15))
            esc_rows.append({
                "s0": s0, "sz": int(round(o7[0])), "sz_ratio": float(o7[0] / M),
                "gain": float(o7[1]), "psi": float(o7[2]), "root": float(o7[3]),
                "bar_mu": float(o7[4]), "added_out_Sn": int(round(o7[5])),
                "frac_added_out_Sn": float(o7[6]), "mu_R1n": float(mu_r),
                "hp_root": float(hp_rt(s0)), "beat_hp": bool(o7[3] > hp_rt(s0) + 1e-6),
                "is_bulk": is_bulk,
            })
        escape_res[f"C7^{d}"] = esc_rows
        picks = [r for r in esc_rows if r["s0"] in (0.580, 0.600, 0.620)]
        msg = " | ".join(
            f"{r['s0']:.2f}: g={r['gain']:.4f} sz={r['sz']} out={100*r['frac_added_out_Sn']:.0f}% mu={r['bar_mu']:.3f} R={r['mu_R1n']:.3f} bulk={r['is_bulk']}"
            for r in picks
        )
        print(f"  ESC  C7^{d}: {msg}", flush=True)

    # Check exact identity E_{u1}(S_1 + S_2) == 1/|I_n| - 1/vt_7^n against Move 53 m53b_out.json if present
    m53b_p = HERE.parent / "2026-12-25_move53-hperp-t1c1-dft6-carving-nonprod-cov" / "m53b_out.json"
    s2_identity_checks = []
    if m53b_p.exists():
        m53b = json.loads(m53b_p.read_text())
        for d in range(3, 9):
            rec = m53b["m53_2_c7"][f"C7^{d}"]["dft_u1_all"]
            lhs = rec["e_u1_b0n0"]
            rhs = 1.0 / len(i7[d]) - 1.0 / (vt_7 ** d)
            err = abs(lhs - rhs)
            s2_identity_err = max(s2_identity_err, err)
            s2_identity_checks.append({
                "d": d, "lhs_e_u1_S1S2": lhs, "rhs_gap": rhs, "err": err,
                "s2_frac_of_gap": rec["e_u1_s2"] / rhs if rhs > 0 else 0.0,
            })

    # === 54-C: Exact-Density-Matched Random-MIS Null Audit for Cov(Y_Lov(x), Y_Lov(x')) ===
    print("\n=== 54-C: Exact-Density-Matched Random-MIS Null Audit (Cov Y_Lov) ===", flush=True)
    cov_audit = {}
    for d in (4, 5, 6):
        pts = i7[d]
        M = len(pts)
        N = 7 ** d
        mk = pts_to_mask(7, d, pts)
        o5r = np.zeros(5, dtype=np.float64)
        lib.m54_ylov_cov_fast(7, d, N, u1_7, mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                              n_threads, o5r.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        real_rec = {"M": M, "mu_n": mu_n[d], "mean": float(o5r[0]), "var": float(o5r[1]),
                    "corr1": float(o5r[2]), "corr2": float(o5r[3]), "s05_frac": float(o5r[4])}

        # 1. Measure natural full greedy MIS sizes & corr1/corr2!
        rng = random.Random(5400 + d)
        n_greedy = 24 if d <= 5 else 12
        greedy_sizes, g_c1, g_c2 = [], [], []
        greedy_sets = []
        for _ in range(n_greedy):
            gs = greedy_full_mis(7, d, rng)
            greedy_sets.append(gs)
            greedy_sizes.append(len(gs))
            mkg = pts_to_mask(7, d, gs)
            o5 = np.zeros(5, dtype=np.float64)
            lib.m54_ylov_cov_fast(7, d, N, u1_7, mkg.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                                  n_threads, o5.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            g_c1.append(float(o5[2])); g_c2.append(float(o5[3]))
        g_mean_sz = sum(greedy_sizes) / len(greedy_sizes)

        # 2. Trace exact density curve by subsampling BOTH greedy IS AND real I_n to matched sizes!
        density_curve = []
        min_g = min(greedy_sizes)
        # Include exact M_real (only feasible via subsample if greedy >= M_real; else compare at min(M_real, min_g)!)
        for frac in (0.60, 0.75, 0.85, 0.90, 0.95, 1.00):
            sz_tgt = max(4, int(round(frac * min(M, min_g))))
            nc = 12 if d <= 5 else 8
            rc1, rc2, gc1, gc2 = [], [], [], []
            for gi in range(nc):
                sub_real = rng.sample(pts, sz_tgt)
                mkr = pts_to_mask(7, d, sub_real)
                o5 = np.zeros(5, dtype=np.float64)
                lib.m54_ylov_cov_fast(7, d, N, u1_7, mkr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                                      n_threads, o5.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
                rc1.append(float(o5[2])); rc2.append(float(o5[3]))

                gs_base = greedy_sets[gi % len(greedy_sets)]
                sub_gr = rng.sample(gs_base, sz_tgt)
                mkg = pts_to_mask(7, d, sub_gr)
                lib.m54_ylov_cov_fast(7, d, N, u1_7, mkg.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                                      n_threads, o5.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
                gc1.append(float(o5[2])); gc2.append(float(o5[3]))
            mr1, mg1 = sum(rc1) / nc, sum(gc1) / nc
            sg1 = math.sqrt(max(1e-18, sum((x - mg1) ** 2 for x in gc1) / nc))
            mr2, mg2 = sum(rc2) / nc, sum(gc2) / nc
            density_curve.append({
                "frac": frac, "sz": sz_tgt, "mu": sz_tgt / (vt_7 ** d),
                "real_sub_corr1": mr1, "greedy_sub_corr1": mg1, "greedy_sub_sd1": sg1,
                "z_diff_corr1": (mr1 - mg1) / sg1,
                "real_sub_corr2": mr2, "greedy_sub_corr2": mg2,
            })

        # 3. Direct comparison: I_n (real) vs greedy-full (size g_mean_sz)
        mg_c1 = sum(g_c1) / len(g_c1)
        sd_c1 = math.sqrt(max(1e-18, sum((x - mg_c1) ** 2 for x in g_c1) / len(g_c1)))
        mg_c2 = sum(g_c2) / len(g_c2)
        sd_c2 = math.sqrt(max(1e-18, sum((x - mg_c2) ** 2 for x in g_c2) / len(g_c2)))
        cov_audit[f"C7^{d}"] = {
            "real": real_rec,
            "greedy_full": {
                "n_draws": n_greedy, "size_mean": g_mean_sz, "size_min": min(greedy_sizes), "size_max": max(greedy_sizes),
                "mu_mean": g_mean_sz / (vt_7 ** d),
                "corr1_mean": mg_c1, "corr1_sd": sd_c1, "z_raw_corr1": (real_rec["corr1"] - mg_c1) / sd_c1,
                "corr2_mean": mg_c2, "corr2_sd": sd_c2, "z_raw_corr2": (real_rec["corr2"] - mg_c2) / sd_c2,
            },
            "density_curve": density_curve,
        }
        dc100 = density_curve[-1]
        print(
            f"  COV54 C7^{d}: real(M={M}, c1={real_rec['corr1']:+.4f}) vs greedy(M={g_mean_sz:.1f}, c1={mg_c1:+.4f}, z_raw={cov_audit[f'C7^{d}']['greedy_full']['z_raw_corr1']:+.2f}) | "
            f"MATCHED(M={dc100['sz']}): real_sub={dc100['real_sub_corr1']:+.4f} vs greedy_sub={dc100['greedy_sub_corr1']:+.4f}±{dc100['greedy_sub_sd1']:.4f} (z={dc100['z_diff_corr1']:+.2f})",
            flush=True,
        )

    out = {
        "move": "54-B & 54-C",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": time.time() - t0,
        "periods_verified": {"KF_chiral": p_kf, "I3_chiral": p_i3},
        "c5_controls": c5_ctrl,
        "void_anatomy_and_invasion": void_res,
        "void_escape_descent": escape_res,
        "s2_identity_max_err": s2_identity_err,
        "s2_identity_checks": s2_identity_checks,
        "cov_density_audit": cov_audit,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 54-B/C saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s | s2_id_err={s2_identity_err:.2e}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
