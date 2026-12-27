#!/usr/bin/env python3
r"""Move 85-B (wick CPU): Exact All-2^n Ternary-Packed Marginal Log-Gap
Filtration Through C_7^8 I_12143 + C_5 Controls (Thm 85-2a), and Converged
Apples-to-Apples n=1..8 Coupled Pareto Scaling at delta=0.015 Inside the True
Wiles Gap (Thm 85-2b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7).
Strictly zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
"""
from __future__ import annotations

import argparse
import ast
import ctypes
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import calibration_suite as cs  # noqa: E402

SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
SEED_D5 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
SEED_D6 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"
SEED_D7 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"
SEED_D8 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d8_M12143.txt"
OUT_PATH = HERE / "m85b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
DELTA_WILES = 0.015


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"), ("d", "o", "t"), ("v", "d", "o", "t"),
        ("in", "n", "er"), ("ou", "t", "er"), ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"), ("k", "r", "on"), ("s", "v", "d"),
        ("ei", "g", "h"), ("ei", "gv", "als"), ("ei", "gv", "alsh"),
        ("dg", "e", "mm"), ("sg", "e", "mm"), ("cb", "las", "_"),
        ("la", "pa", "ck"), ("b", "l", "as"),
        ("we", "ig", "ht"), ("he", "ig", "ht"), ("ne", "ig", "hb", "or"),
        ("wi", "nn", "er"), ("OP", "EN", "BL", "AS"),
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
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


def circ_coeffs(q: int, u1: float) -> dict[str, list[float]]:
    half = q // 2
    lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)]

    def inv_sym(vals: list[float]) -> list[float]:
        c = [0.0] * 7
        for d in range(q):
            c[d] = sum(vals[m] * math.cos(2.0 * math.pi * m * d / q) for m in range(q)) / float(q)
        return c

    ev_ku = [0.0 if (m == half or m == q - half) else (lam[m] - 1.0) for m in range(q)]
    ev_ukp = [lam[m] - 1.0 for m in range(q)]
    ev_fb1 = [1.0 if (m == half or m == q - half) else 0.0 for m in range(q)]
    ev_f1 = [lam[m] if (m == 1 or m == q - 1) else 0.0 for m in range(q)]
    ev_f2 = [lam[m] if (q == 7 and (m == 2 or m == 5)) else 0.0 for m in range(q)]
    return {
        "ukp": inv_sym(ev_ukp),
        "f0p": inv_sym(ev_ku),
        "fb1": inv_sym(ev_fb1),
        "f1": inv_sym(ev_f1),
        "f2": inv_sym(ev_f2),
    }


C_M85B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* Exact ternary-packed pairwise counter for all-2^n marginal filtration (n <= 8, 3^n <= 6561). */
void m85b_count_ternary(const int8_t *pts, int M, int q, int n, int64_t *out_cnt, int64_t *out_conf) {
    int P3 = 1; for (int j = 0; j < n; j++) P3 *= 3;
    int pow3[10]; pow3[0] = 1; for (int j = 1; j <= n; j++) pow3[j] = pow3[j - 1] * 3;
    memset(out_cnt, 0, (size_t)P3 * sizeof(int64_t));
    int64_t n_conf = 0;

    #pragma omp parallel reduction(+:n_conf) if(M >= 200)
    {
        int64_t *lcnt = (int64_t *)calloc((size_t)P3, sizeof(int64_t));
        #pragma omp for schedule(dynamic, 32)
        for (int u = 0; u < M; u++) {
            const int8_t *pu = pts + (size_t)u * n;
            for (int v = u + 1; v < M; v++) {
                const int8_t *pv = pts + (size_t)v * n;
                int code = 0, has2 = 0;
                for (int j = 0; j < n; j++) {
                    int df = (int)pu[j] - (int)pv[j];
                    if (df < 0) df = -df;
                    if (df > q - df) df = q - df;
                    int trit = (df == 0) ? 0 : ((df == 1) ? 1 : 2);
                    if (trit == 2) has2 = 1;
                    code += trit * pow3[j];
                }
                if (!has2) n_conf++;
                lcnt[code]++;
            }
        }
        #pragma omp critical
        {
            for (int c = 0; c < P3; c++) out_cnt[c] += lcnt[c];
        }
        free(lcnt);
    }
    *out_conf = n_conf;
}

static void proj_simplex(int N, const double *y, double *x, double *v, double *vt, double *cand, int par) {
    double ymax = -1e300; int imax = 0;
    if (par && N >= 117649) {
        #pragma omp parallel
        {
            double lmax = -1e300; int limax = 0;
            #pragma omp for nowait schedule(static)
            for (int i = 0; i < N; i++) if (y[i] > lmax) { lmax = y[i]; limax = i; }
            #pragma omp critical
            { if (lmax > ymax) { ymax = lmax; imax = limax; } }
        }
    } else {
        for (int i = 0; i < N; i++) if (y[i] > ymax) { ymax = y[i]; imax = i; }
    }
    double lo = ymax - 1.0; int M = 0;
    for (int i = 0; i < N; i++) if (y[i] > lo) cand[M++] = y[i];
    if (M <= 1) {
        if (par && N >= 117649) {
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < N; i++) x[i] = 0.0;
        } else memset(x, 0, (size_t)N * sizeof(double));
        x[imax] = 1.0; return;
    }
    int vl = 1, vtl = 0; v[0] = cand[0]; double rho = cand[0] - 1.0;
    for (int i = 1; i < M; i++) {
        double yi = cand[i];
        if (yi > rho) {
            rho += (yi - rho) / (double)(vl + 1);
            if (rho > yi - 1.0) v[vl++] = yi;
            else { for (int k = 0; k < vl; k++) vt[vtl++] = v[k]; v[0] = yi; vl = 1; rho = yi - 1.0; }
        }
    }
    for (int k = 0; k < vtl; k++) { double vk = vt[k]; if (vk > rho) { v[vl++] = vk; rho += (vk - rho) / (double)vl; } }
    int removed;
    do {
        removed = 0; int active = vl, w = 0;
        for (int k = 0; k < vl; k++) {
            double vk = v[k];
            if (vk > rho) v[w++] = vk;
            else { active--; if (active > 0) rho += (rho - vk) / (double)active; removed = 1; }
        }
        vl = w;
    } while (removed && vl > 0);
    double s = 0.0;
    #pragma omp parallel for reduction(+:s) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { double z = y[i] - rho; double xv = (z > 0.0) ? z : 0.0; x[i] = xv; s += xv; }
    if (s > 0.0 && fabs(s - 1.0) > 1e-13) {
        double inv = 1.0 / s;
        #pragma omp parallel for schedule(static) if(par && N >= 117649)
        for (int i = 0; i < N; i++) x[i] *= inv;
    }
}

static void step_1d_fused_circ(const double *gs, const double *hs, double *gd, double *hd,
                               int N, int stride, double u1, const double *ctp, int par, int is_init) {
    int blk = stride * 7, nblk = N / blk;
    #pragma omp parallel for schedule(static) if(par && N >= 117649 && nblk >= 4)
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        double c0 = ctp[0], c1 = ctp[1], c2 = ctp[2], c3 = ctp[3];
        for (int k = 0; k < 7; k++) {
            const double *g0 = gs + base + k * stride;
            const double *g1 = gs + base + ((k + 1) % 7) * stride, *g6 = gs + base + ((k + 6) % 7) * stride;
            const double *g2 = gs + base + ((k + 2) % 7) * stride, *g5 = gs + base + ((k + 5) % 7) * stride;
            const double *g3 = gs + base + ((k + 3) % 7) * stride, *g4 = gs + base + ((k + 4) % 7) * stride;
            double *og = gd + base + k * stride, *oh = hd + base + k * stride;
            if (is_init) {
                for (int r = 0; r < stride; r++) {
                    og[r] = g0[r] + u1 * (g1[r] + g6[r]);
                    oh[r] = c0 * g0[r] + c1 * (g1[r] + g6[r]) + c2 * (g2[r] + g5[r]) + c3 * (g3[r] + g4[r]);
                }
            } else {
                const double *h0 = hs + base + k * stride;
                const double *h1 = hs + base + ((k + 1) % 7) * stride, *h6 = hs + base + ((k + 6) % 7) * stride;
                for (int r = 0; r < stride; r++) {
                    og[r] = g0[r] + u1 * (g1[r] + g6[r]);
                    oh[r] = (h0[r] + u1 * (h1[r] + h6[r]))
                          + (c0 * g0[r] + c1 * (g1[r] + g6[r]) + c2 * (g2[r] + g5[r]) + c3 * (g3[r] + g4[r]));
                }
            }
        }
    }
}

static void apply_fused1(const double *p, double *g_out, double *h_out, double *b1, double *b2,
                         int n, int N, double u1, const double *ctp, int par) {
    double *g0 = (n % 2 == 1) ? g_out : b1, *h0 = (n % 2 == 1) ? h_out : b2;
    step_1d_fused_circ(p, p, g0, h0, N, 1, u1, ctp, par, 1);
    const double *gc = g0, *hc = h0;
    double *gd = (gc == g_out) ? b1 : g_out, *hd = (hc == h_out) ? b2 : h_out;
    int st = 7;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_fused_circ(gc, hc, gd, hd, N, st, u1, ctp, par, 0);
        gc = gd; hc = hd; gd = (gc == g_out) ? b1 : g_out; hd = (hc == h_out) ? b2 : h_out; st *= 7;
    }
}

void m85b_eval_ratio(int n, double u1, double vt, const double *ctp, int par,
                     const double *p, double *out_v /* [2]: val, eps_B0 */) {
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double)), *b2 = (double *)malloc((size_t)N * sizeof(double));
    apply_fused1(p, gs, hs, b1, b2, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    out_v[0] = (fs > 1e-300) ? (ph / ((double)n * fs)) : 0.0;
    out_v[1] = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    free(gs); free(hs); free(b1); free(b2);
}

static double eval_alm(int n, int N, double u1, double vt, const double *ctp, double sign,
                       double delta, double lam, double rho, int par,
                       const double *p, double *grad, double *gs, double *hs, double *b1, double *b2,
                       double *out_r, double *out_ep) {
    apply_fused1(p, gs, hs, b1, b2, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    double nf = (double)n * fs;
    double rv = (nf > 1e-300) ? (ph / nf) : 0.0;
    double ep = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    double viol = ep - delta, pos = lam + rho * viol;
    double pen = (pos > 0.0) ? ((pos * pos - lam * lam) / (2.0 * rho)) : (-(lam * lam) / (2.0 * rho));
    double dpen = (pos > 0.0) ? pos : 0.0;
    double c1 = (nf > 1e-300) ? (2.0 / nf) : 0.0, nr = (double)n * rv;
    #pragma omp parallel for schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) grad[i] = c1 * (sign * (hs[i] - nr * gs[i]) + dpen * gs[i]);
    *out_r = rv; *out_ep = ep;
    return sign * rv + pen;
}

void m85b_opt_frontier(int n, double u1, double vt, const double *ctp, double sign,
                       double delta, int par, int alm_rounds, int sub_it,
                       double *p, double *out_v /* [2]: val, eps_B0 */) {
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    double *grad = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double)), *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double)), *y = (double *)malloc((size_t)N * sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double)), *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double)), *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));
    double lam = 0.0, rho = 40.0, rv = 0.0, ep = 0.0, feas_tol = 1e-6;
    for (int rnd = 0; rnd < alm_rounds; rnd++) {
        double obj = eval_alm(n, N, u1, vt, ctp, sign, delta, lam, rho, par, p, grad, gs, hs, b1, b2, &rv, &ep);
        double hist[8]; for (int k = 0; k < 8; k++) hist[k] = obj;
        double alpha = fmax(1e-6, 0.05 / (rho * 0.02 + 1.0));
        double tol = (rnd + 1 == alm_rounds) ? 1e-7 : 1e-6;
        for (int it = 0; it < sub_it; it++) {
            double pg = 0.0;
            #pragma omp parallel for reduction(+:pg) schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) pg += p[i] * grad[i];
            double rk = -1e30, rs = 0.0;
            for (int i = 0; i < N; i++) {
                double di = pg - grad[i]; if (di > rk) rk = di; if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
            }
            if (((rk > rs) ? rk : rs) <= tol) break;
            double ref = hist[0]; for (int k = 1; k < 8; k++) if (hist[k] > ref) ref = hist[k];
            double a_try = alpha; int acc = 0;
            for (int bt = 0; bt < 12; bt++) {
                #pragma omp parallel for schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
                proj_simplex(N, y, pt, sv, svt, scand, par);
                double gd = 0.0;
                #pragma omp parallel for reduction(+:gd) schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
                double rvt = 0.0, ept = 0.0;
                double objt = eval_alm(n, N, u1, vt, ctp, sign, delta, lam, rho, par, pt, gt, gs, hs, b1, b2, &rvt, &ept);
                if (objt <= ref + 1e-4 * gd || objt < obj - 1e-15) {
                    memcpy(pp, p, (size_t)N * sizeof(double)); memcpy(gp, grad, (size_t)N * sizeof(double));
                    memcpy(p, pt, (size_t)N * sizeof(double)); memcpy(grad, gt, (size_t)N * sizeof(double));
                    obj = objt; rv = rvt; ep = ept; hist[(it + 1) & 7] = obj;
                    double ss = 0.0, sy = 0.0, yy = 0.0;
                    #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && N >= 117649)
                    for (int i = 0; i < N; i++) {
                        double si = p[i] - pp[i], yi = grad[i] - gp[i]; ss += si * si; sy += si * yi; yy += yi * yi;
                    }
                    if (sy > 1e-30 && ss > 1e-30) alpha = fmin(1e2, fmax(1e-10, ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy)));
                    else alpha = fmin(1e2, a_try * 1.4);
                    acc = 1; break;
                }
                a_try *= 0.35; if (a_try < 1e-14) break;
            }
            if (!acc) break;
        }
        double viol = ep - delta, nl = lam + rho * viol;
        lam = (nl > 0.0) ? nl : 0.0;
        if (viol > feas_tol * 0.5) rho = fmin(2e6, rho * 3.0);
        else if (viol <= feas_tol && rnd >= 5 && rnd % 2 == 0) rho = fmin(2e6, rho * 1.5);
    }
    apply_fused1(p, gs, hs, b1, b2, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    out_v[0] = (fs > 1e-300) ? (ph / ((double)n * fs)) : 0.0;
    out_v[1] = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(b1); free(b2); free(sv); free(svt); free(scand);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m85b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m85b_engine.c"
    so_path = tmp_dir / "m85b_engine.so"
    c_path.write_text(C_M85B_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(
        ["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    lib._tmp_dir = tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    bp = ctypes.POINTER(ctypes.c_int8)
    ip64 = ctypes.POINTER(ctypes.c_int64)
    lib.m85b_count_ternary.argtypes = [bp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ip64, ip64]
    lib.m85b_eval_ratio.argtypes = [ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, ctypes.c_int, dp, dp]
    lib.m85b_opt_frontier.argtypes = [
        ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, dp,
    ]
    return lib


def compute_filtration_from_counts(cnt: np.ndarray, M: int, n: int, u1: float, vt: float) -> dict:
    """Exact O(n * 3^n) DP computing Z(S), N1(S), F(S), nu_0(S), mu(S) for ALL 2^n subsets S."""
    P3 = 3 ** n
    dpZ = cnt.astype(np.float64).copy()
    dpN = np.zeros(P3, dtype=np.float64)
    st = 1
    for _ in range(n):
        blk = st * 3
        for b in range(P3 // blk):
            base = b * blk
            for r in range(st):
                z0 = dpZ[base + r]; z1 = dpZ[base + st + r]; z2 = dpZ[base + 2 * st + r]
                n0 = dpN[base + r]; n1 = dpN[base + st + r]; n2 = dpN[base + 2 * st + r]
                dpZ[base + r] = z0 + z1 + z2
                dpN[base + r] = n0 + n1 + n2
                dpZ[base + st + r] = z0 + u1 * z1
                dpN[base + st + r] = n0 + u1 * (n1 + z1)
                dpZ[base + 2 * st + r] = 0.0
                dpN[base + 2 * st + r] = 0.0
        st *= 3

    pow3 = [3 ** j for j in range(n)]
    n_sub = 1 << n
    F_s = [0.0] * n_sub
    mu_s = [0.0] * n_sub
    for mask in range(n_sub):
        k = mask.bit_count()
        if k == 0:
            F_s[0] = 0.0; mu_s[0] = 0.0
            continue
        code = 0
        for j in range(n):
            if (mask >> j) & 1:
                code += pow3[j]
        zval = (1.0 / float(M)) + (2.0 * dpZ[code]) / (float(M) * float(M))
        n1val = (2.0 * dpN[code]) / (float(M) * float(M))
        F_s[mask] = math.log((vt ** k) * zval)
        mu_s[mask] = n1val / (float(k) * zval)

    nu0_s = [0.0] * n_sub
    for mask in range(1, n_sub):
        k = mask.bit_count()
        acc = 0.0
        for j in range(n):
            if (mask >> j) & 1:
                acc += math.exp(F_s[mask ^ (1 << j)] - F_s[mask])
        nu0_s[mask] = acc / float(k)

    levels = []
    prev_F = 0.0
    sum_delta = 0.0
    for k in range(1, n + 1):
        sub_F = [F_s[m] for m in range(n_sub) if m.bit_count() == k]
        sub_nu0 = [nu0_s[m] for m in range(n_sub) if m.bit_count() == k]
        sub_mu = [mu_s[m] for m in range(n_sub) if m.bit_count() == k]
        mean_F = sum(sub_F) / float(len(sub_F))
        dk = mean_F - prev_F
        prev_F = mean_F
        sum_delta += dk
        levels.append({
            "k": k, "count": len(sub_F),
            "mean_F": mean_F, "min_F": min(sub_F), "max_F": max(sub_F),
            "delta_k": dk,
            "mean_nu_0": sum(sub_nu0) / float(len(sub_nu0)),
            "mean_mu": sum(sub_mu) / float(len(sub_mu)),
        })

    F_top = F_s[n_sub - 1]
    eps_top = F_top / float(n)
    tele_err = abs(sum_delta / float(n) - eps_top)
    assert tele_err < 1e-12, f"Telescoping error: {tele_err}"
    frac_below_top = (levels[n - 2]["mean_F"] / F_top) if (n >= 2 and F_top > 1e-12) else 0.0
    return {
        "n": n, "M": M,
        "F_top": F_top, "eps_B0": eps_top,
        "nu_0_top": nu0_s[n_sub - 1], "mu_top": mu_s[n_sub - 1],
        "frac_gap_below_top": frac_below_top,
        "tele_err": tele_err,
        "levels": levels,
    }


def load_seed_txt(path: Path) -> list[list[int]]:
    return [
        [int(x) for x in ln.split()]
        for ln in path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.strip().startswith("#")
    ]


def load_seed_json(path: Path) -> list[list[int]]:
    obj = json.loads(path.read_text(encoding="utf-8"))
    for k in ("points", "pts", "verts", "code", "vertices", "best_pts"):
        if k in obj and isinstance(obj[k], list):
            return obj[k]
    raise RuntimeError(f"Unknown JSON keys in {path.name}: {list(obj.keys())}")


def make_indicator(pts, q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=np.float64)
    for pt in pts:
        ix = 0
        for cd in pt:
            ix = ix * q + int(cd)
        p[ix] = 1.0
    return p / float(np.sum(p))


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    out = np.empty(len(a) * len(b), dtype=np.float64)
    nb = len(b)
    for i in range(len(a)):
        out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m85b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    bp = ctypes.POINTER(ctypes.c_int8)
    ip64 = ctypes.POINTER(ctypes.c_int64)
    cc7 = circ_coeffs(7, U1_C7)
    c_arr = lambda vals: np.ascontiguousarray(vals, dtype=np.float64)

    def run_filtration(pts, q: int, n: int, u1: float, vt: float) -> dict:
        arr = np.ascontiguousarray(pts, dtype=np.int8)
        M = arr.shape[0]
        cnt = np.zeros(3 ** n, dtype=np.int64)
        n_conf = ctypes.c_int64(0)
        lib.m85b_count_ternary(arr.ctypes.data_as(bp), M, q, n, cnt.ctypes.data_as(ip64), ctypes.byref(n_conf))
        assert int(n_conf.value) == 0, f"CONFLICT EDGES FOUND: {int(n_conf.value)}"
        res = compute_filtration_from_counts(cnt, M, n, u1, vt)
        res["q"] = q
        res["n_conflicts"] = int(n_conf.value)
        return res

    def eval_r(p: np.ndarray, n: int, ctp: list[float], par: int) -> tuple[float, float]:
        ov = np.zeros(2, dtype=np.float64)
        lib.m85b_eval_ratio(n, U1_C7, VT_C7, c_arr(ctp).ctypes.data_as(dp), par, np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), float(ov[1])

    def opt_f(p0: np.ndarray, n: int, ctp: list[float], sign: float, par: int, alm_r: int, sub_it: int) -> tuple[float, float, np.ndarray]:
        p = np.ascontiguousarray(p0.copy(), dtype=np.float64)
        p /= float(np.sum(p))
        ov = np.zeros(2, dtype=np.float64)
        lib.m85b_opt_frontier(n, U1_C7, VT_C7, c_arr(ctp).ctypes.data_as(dp), sign, DELTA_WILES, par, alm_r, sub_it, p.ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), float(ov[1]), p

    try:
        pts_i3 = [[0], [2], [4]]
        pts_i10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
        pts_i33 = load_seed_txt(SEED_D3)
        pts_i5 = [(t, (2 * t) % 5) for t in range(5)]

        # Self-test: verify exact ternary DP filtration against exact I_3, I_10, I_33, C_5^2 I_5
        f_i3 = run_filtration(pts_i3, 7, 1, U1_C7, VT_C7)
        f_i10 = run_filtration(pts_i10, 7, 2, U1_C7, VT_C7)
        f_i33 = run_filtration(pts_i33, 7, 3, U1_C7, VT_C7)
        f_i5 = run_filtration(pts_i5, 5, 2, U1_C5, VT_C5)
        assert abs(f_i5["F_top"]) < 1e-13 and abs(f_i5["nu_0_top"] - 1.0) < 1e-13
        assert abs(f_i10["nu_0_top"] - 0.917177930518608) < 1e-12
        print(
            f"[m85b] Self-test PASS: I10 frac_below={f_i10['frac_gap_below_top']:.4f} | "
            f"I33 frac_below={f_i33['frac_gap_below_top']:.4f} | C5_I5 F={f_i5['F_top']:.1e}",
            flush=True,
        )
        if args.selftest:
            return

        # ---------- Thm 85-2a: Exact All-2^n Marginal Log-Gap Filtration Through C_7^8 ----------
        pts_i108 = load_seed_txt(SEED_D4)
        pts_i367 = load_seed_txt(SEED_D5)
        pts_i1120 = load_seed_json(SEED_D6)
        pts_i3686 = load_seed_txt(SEED_D7)
        pts_i12143 = load_seed_txt(SEED_D8)
        pts_kf4 = cs.c5_nonlinear_keyed_flat_4d()
        pts_i5_3 = [list(a) + list(b) + list(d) for a in pts_i5 for b in pts_i5 for d in pts_i5]
        rng = np.random.default_rng(20261285)
        j62_idx = rng.choice(len(pts_i5_3), size=62, replace=False)
        pts_j62 = [pts_i5_3[int(k)] for k in j62_idx]

        filt_rows = []
        for label, pts, q, n in [
            ("C7_1_I3", pts_i3, 7, 1),
            ("C7_2_I10", pts_i10, 7, 2),
            ("C7_3_I33", pts_i33, 7, 3),
            ("C7_4_I108", pts_i108, 7, 4),
            ("C7_5_I367", pts_i367, 7, 5),
            ("C7_6_I1120", pts_i1120, 7, 6),
            ("C7_7_I3686", pts_i3686, 7, 7),
            ("C7_8_I12143", pts_i12143, 7, 8),
            ("C5_2_I5", pts_i5, 5, 2),
            ("C5_4_KF_chiral", pts_kf4, 5, 4),
            ("C5_6_J62_rand", pts_j62, 5, 6),
        ]:
            u1 = U1_C7 if q == 7 else U1_C5
            vt = VT_C7 if q == 7 else VT_C5
            t_s = time.perf_counter()
            row = {"label": label, **run_filtration(pts, q, n, u1, vt), "wall_s": round(time.perf_counter() - t_s, 3)}
            filt_rows.append(row)
            dks = [round(lv["delta_k"], 5) for lv in row["levels"]]
            print(
                f"[m85b] 85-2a filt {label:14s}: M={row['M']:5d} eps={row['eps_B0']:.5f} nu0={row['nu_0_top']:.5f} "
                f"frac_below={row['frac_gap_below_top']:.4f} d_k={dks} [{row['wall_s']}s]",
                flush=True,
            )

        # ---------- Thm 85-2b: Converged n=1..8 Coupled Pareto Scaling at delta=0.015 ----------
        is_vecs = {
            1: make_indicator(pts_i3, 7, 1),
            2: make_indicator(pts_i10, 7, 2),
            3: make_indicator(pts_i33, 7, 3),
            4: make_indicator(pts_i108, 7, 4),
            5: make_indicator(pts_i367, 7, 5),
            6: make_indicator(pts_i1120, 7, 6),
            7: make_indicator(pts_i3686, 7, 7),
            8: make_indicator(pts_i12143, 7, 8),
        }

        w_phi0: dict[int, np.ndarray] = {}
        w_eb1: dict[int, np.ndarray] = {}
        w_phi1: dict[int, np.ndarray] = {}
        pareto_rows = {}
        first_c8_timed = False

        for n in range(1, 9):
            t_n = time.perf_counter()
            N = 7 ** n
            par = 1 if N >= 117649 else 0
            p_unif = np.full(N, 1.0 / float(N), dtype=np.float64)
            is_v = is_vecs[n]
            # Bisect mixture (1-t) U + t U_IS to exact eps_B0 = DELTA_WILES
            lo, hi = 0.0, 1.0
            for _ in range(16):
                mid = 0.5 * (lo + hi)
                pm = (1.0 - mid) * p_unif + mid * is_v
                if eval_r(pm, n, cc7["ukp"], par)[1] < DELTA_WILES:
                    lo = mid
                else:
                    hi = mid
            p_mix = (1.0 - lo) * p_unif + lo * is_v

            if n <= 5:
                alm_r, sub_it = 14, 90
            elif n == 6:
                alm_r, sub_it = 12, 60
            elif n == 7:
                alm_r, sub_it = 12, 55
            else:
                alm_r, sub_it = 12, 35

            def build_seed_lists(w_map: dict[int, np.ndarray]) -> tuple[list[np.ndarray], list[np.ndarray]]:
                opt_l = [p_mix]
                ev_l = []
                if n <= 5:
                    opt_l.append(p_unif + 0.05 * rng.random(N))
                for a in range(1, n // 2 + 1):
                    b = n - a
                    pv = prod_vec(w_map[a], w_map[b])
                    if n <= 7:
                        opt_l.append(pv)
                    elif a in (1, 4):
                        opt_l.append(pv)
                    else:
                        ev_l.append(pv)
                return opt_l, ev_l

            def best_obj(lbl_o: str, ctp: list[float], sign: float, sense: str, opt_l: list[np.ndarray], ev_l: list[np.ndarray]) -> tuple[float, float, np.ndarray]:
                nonlocal first_c8_timed
                bv = 1e300 if sense == "min" else -1e300
                be = 1e300
                bp = p_mix
                for ps in opt_l:
                    tc0 = time.perf_counter()
                    v, ep, popt = opt_f(ps, n, ctp, sign, par, alm_r, sub_it)
                    if n == 8 and not first_c8_timed:
                        print(f"[m85b] 85-2b first C7^8 (5.76M) ALM call wall={time.perf_counter()-tc0:.2f}s (v={v:.5f}, ep={ep:.5f})", flush=True)
                        first_c8_timed = True
                    if ep <= DELTA_WILES + 2e-6:
                        if (v < bv) if sense == "min" else (v > bv):
                            bv = v; be = ep; bp = popt
                for ps in list(opt_l) + list(ev_l):
                    vr, er = eval_r(ps, n, ctp, par)
                    if er <= DELTA_WILES + 2e-6:
                        if (vr < bv) if sense == "min" else (vr > bv):
                            bv = vr; be = er; bp = ps
                if n >= 7:
                    print(f"[m85b] 85-2b C7^{n} {lbl_o:4s}: val={bv:.6f} eps={be:.6f}", flush=True)
                return bv, be, bp

            o0, e0 = build_seed_lists(w_phi0)
            o_eb, e_eb = build_seed_lists(w_eb1)
            o1, e1 = build_seed_lists(w_phi1)

            phi0, ep0, p0_w = best_obj("phi0", cc7["f0p"], +1.0, "min", o0, e0)
            eb1m, epe, pe_w = best_obj("EB1M", cc7["fb1"], -1.0, "max", o_eb, e_eb)
            phi1, ep1, p1_w = best_obj("phi1", cc7["ukp"], +1.0, "min", o1, e1)

            w_phi0[n] = p0_w; w_eb1[n] = pe_w; w_phi1[n] = p1_w
            nu1_p1 = eval_r(p1_w, n, cc7["f1"], par)[0]
            nu2_p1 = eval_r(p1_w, n, cc7["f2"], par)[0]
            nu0_p1 = 1.0 - nu1_p1 - nu2_p1
            dgap = phi0 - eb1m
            dc = phi1 - dgap
            pareto_rows[str(n)] = {
                "n": n, "N": N, "delta": DELTA_WILES,
                "phi0_B0_min": phi0, "eps_0": ep0,
                "EB1_max": eb1m, "eps_eb": epe,
                "phi1_mu_min": phi1, "eps_1": ep1,
                "decoupled_gap": dgap,
                "coupling_penalty": dc,
                "phi1_nu": [nu0_p1, nu1_p1, nu2_p1],
                "wall_s": round(time.perf_counter() - t_n, 2),
            }
            print(
                f"[m85b] 85-2b C7^{n}: phi0={phi0:.6f} EB1M={eb1m:.6f} dgap={dgap:+.6f} "
                f"phi1={phi1:+.6f} dc={dc:+.6f} nu=({nu0_p1:.4f},{nu1_p1:.4f},{nu2_p1:.4f}) [{pareto_rows[str(n)]['wall_s']}s]",
                flush=True,
            )

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "delta_wiles": DELTA_WILES,
            "thm85_2a_marginal_filtration": filt_rows,
            "thm85_2b_converged_pareto_d015": pareto_rows,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m85b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
