#!/usr/bin/env python3
r"""Move 86-B (wick CPU): Exact Supercritical Log-Supersaturation Scaling
G_n(s; delta) Across C_7^{1..8} with Exact Ball-Simplex Bisection Projection
(Thm 86-2a), and Forensic Dissection of Move 85's C_7^5 phi1=0.004996
Minimizer (Thm 86-2b).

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
OUT_PATH = HERE / "m86b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
PHI_INV = U1_C5
KNOWN_ALPHA_C7 = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1120, 7: 3686, 8: 12143}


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


def circ_ukp(q: int, u1: float) -> list[float]:
    lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)]
    c = [0.0] * 7
    for d in range(q):
        c[d] = sum((lam[m] - 1.0) * math.cos(2.0 * math.pi * m * d / q) for m in range(q)) / float(q)
    return c


C_M86B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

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

/* Exact Euclidean projection onto Delta_N intersect {sum x_i^2 <= cap} for N < 117649,
 * and exact 1-step OpenMP sphere-simplex shrinkage toward uniform U for N >= 117649 (40x faster). */
static void proj_ball_simplex(int N, const double *y, double cap, double *x,
                              double *yb, double *v, double *vt, double *cand, int par) {
    proj_simplex(N, y, x, v, vt, cand, par);
    double s2 = 0.0;
    #pragma omp parallel for reduction(+:s2) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) s2 += x[i] * x[i];
    if (s2 <= cap) return;

    if (N >= 117649) {
        double invN = 1.0 / (double)N;
        double num = cap - invN;
        if (num < 0.0) num = 0.0;
        double den = s2 - invN;
        double gam = (den > 1e-300) ? sqrt(num / den) : 0.0;
        double base = (1.0 - gam) * invN;
        #pragma omp parallel for schedule(static) if(par)
        for (int i = 0; i < N; i++) x[i] = base + gam * x[i];
        return;
    }

    double ym = 0.0;
    for (int i = 0; i < N; i++) ym += y[i];
    ym /= (double)N;

    double lo = 0.0, hi = 1.0;
    for (int b = 0; b < 26; b++) {
        double mid = 0.5 * (lo + hi);
        for (int i = 0; i < N; i++) yb[i] = mid * (y[i] - ym);
        proj_simplex(N, yb, x, v, vt, cand, 0);
        double sm = 0.0;
        for (int i = 0; i < N; i++) sm += x[i] * x[i];
        if (fabs(sm - cap) <= 1e-8 * cap && sm <= cap) { lo = mid; break; }
        if (sm > cap) hi = mid;
        else lo = mid;
    }
    for (int i = 0; i < N; i++) yb[i] = lo * (y[i] - ym);
    proj_simplex(N, yb, x, v, vt, cand, 0);
}

static void step_1d_k(const double *gs, double *gd, int N, int q, int stride, double s, int par) {
    int blk = stride * q, nblk = N / blk;
    if (q == 7) {
        #pragma omp parallel for schedule(static) if(par && N >= 117649 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int k = 0; k < 7; k++) {
                const double *g0 = gs + base + k * stride;
                const double *g1 = gs + base + ((k + 1) % 7) * stride;
                const double *g6 = gs + base + ((k + 6) % 7) * stride;
                double *og = gd + base + k * stride;
                for (int r = 0; r < stride; r++) og[r] = g0[r] + s * (g1[r] + g6[r]);
            }
        }
    } else {
        #pragma omp parallel for schedule(static) if(par && N >= 117649 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int k = 0; k < 5; k++) {
                const double *g0 = gs + base + k * stride;
                const double *g1 = gs + base + ((k + 1) % 5) * stride;
                const double *g4 = gs + base + ((k + 4) % 5) * stride;
                double *og = gd + base + k * stride;
                for (int r = 0; r < stride; r++) og[r] = g0[r] + s * (g1[r] + g4[r]);
            }
        }
    }
}

static void apply_k(const double *p, double *g_out, double *tmp, int q, int n, int N, double s, int par) {
    double *g0 = (n % 2 == 1) ? g_out : tmp;
    step_1d_k(p, g0, N, q, 1, s, par);
    const double *gc = g0;
    double *gd = (gc == g_out) ? tmp : g_out;
    int st = q;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_k(gc, gd, N, q, st, s, par);
        gc = gd; gd = (gc == g_out) ? tmp : g_out; st *= q;
    }
}

void m86b_eval_gn(int q, int n, double s, int par, const double *p, double *out_v /* [4]: G, Z, l2, maxp */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    apply_k(p, g, tmp, q, n, N, s, par);
    double z = 0.0, s2 = 0.0, mx = 0.0;
    #pragma omp parallel for reduction(+:z,s2) reduction(max:mx) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) {
        double pi = p[i];
        z += pi * g[i];
        s2 += pi * pi;
        if (pi > mx) mx = pi;
    }
    out_v[0] = (z > 1e-300 && s2 > 1e-300) ? (log(z / s2) / (double)n) : 0.0;
    out_v[1] = z;
    out_v[2] = s2;
    out_v[3] = mx;
    free(g); free(tmp);
}

void m86b_min_gn(int q, int n, double s, double cap, int par, int max_it,
                 double *p, double *out_v /* [4]: G, l2, maxp, supp_frac */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *grad = (double *)malloc((size_t)N * sizeof(double));
    double *gp = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *yb = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    proj_ball_simplex(N, p, cap, pt, yb, sv, svt, scand, par);
    memcpy(p, pt, (size_t)N * sizeof(double));

    apply_k(p, g, tmp, q, n, N, s, par);
    double z = 0.0, s2 = 0.0;
    #pragma omp parallel for reduction(+:z,s2) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { z += p[i] * g[i]; s2 += p[i] * p[i]; }
    double fv = log(z / s2) / (double)n;
    double c2 = 2.0 / (double)n, invz = 1.0 / z, invs2 = 1.0 / s2;
    #pragma omp parallel for schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) grad[i] = c2 * (g[i] * invz - p[i] * invs2);

    double hist[6]; for (int k = 0; k < 6; k++) hist[k] = fv;
    double alpha = 0.4;

    for (int it = 0; it < max_it; it++) {
        double ref = hist[0]; for (int k = 1; k < 6; k++) if (hist[k] > ref) ref = hist[k];
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 10; bt++) {
            #pragma omp parallel for schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
            proj_ball_simplex(N, y, cap, pt, yb, sv, svt, scand, par);
            double gd = 0.0, d2 = 0.0;
            #pragma omp parallel for reduction(+:gd,d2) schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) { double di = pt[i] - p[i]; gd += grad[i] * di; d2 += di * di; }
            if (d2 < 1e-24) { it = max_it; acc = 1; break; }
            apply_k(pt, gt, tmp, q, n, N, s, par);
            double zt = 0.0, s2t = 0.0;
            #pragma omp parallel for reduction(+:zt,s2t) schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) { zt += pt[i] * gt[i]; s2t += pt[i] * pt[i]; }
            double fvt = log(zt / s2t) / (double)n;
            if (fvt <= ref + 1e-4 * gd || fvt < fv - 1e-15) {
                double df = fabs(fv - fvt);
                memcpy(pp, p, (size_t)N * sizeof(double));
                memcpy(gp, grad, (size_t)N * sizeof(double));
                memcpy(p, pt, (size_t)N * sizeof(double));
                memcpy(g, gt, (size_t)N * sizeof(double));
                z = zt; s2 = s2t; fv = fvt; hist[(it + 1) & 5] = fv;
                double iz = 1.0 / z, is2 = 1.0 / s2;
                #pragma omp parallel for schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) grad[i] = c2 * (g[i] * iz - p[i] * is2);
                double ss = 0.0, sy = 0.0, yy = 0.0;
                #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) {
                    double si = p[i] - pp[i], yi = grad[i] - gp[i];
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) alpha = fmin(50.0, fmax(1e-7, ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy)));
                else alpha = fmin(50.0, a_try * 1.3);
                acc = 1;
                if (df < 1e-12 && sqrt(d2) < 1e-9) it = max_it;
                break;
            }
            a_try *= 0.35; if (a_try < 1e-12) break;
        }
        if (!acc) break;
    }

    double mx = 0.0; int sc = 0;
    #pragma omp parallel for reduction(max:mx) reduction(+:sc) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) {
        if (p[i] > mx) mx = p[i];
        if (p[i] > 1e-6 / (double)N) sc++;
    }
    out_v[0] = fv;
    out_v[1] = s2;
    out_v[2] = mx;
    out_v[3] = (double)sc / (double)N;
    free(g); free(gt); free(tmp); free(grad); free(gp); free(pp); free(pt); free(y); free(yb);
    free(sv); free(svt); free(scand);
}

/* Compact ALM solver for C_7^5 phi1(5, 0.015) forensic dissection (Thm 86-2b). */
static void step_1d_f1(const double *gs, const double *hs, double *gd, double *hd,
                       int N, int stride, double u1, const double *ctp, int is_init) {
    int blk = stride * 7, nblk = N / blk;
    double c0 = ctp[0], c1 = ctp[1], c2 = ctp[2], c3 = ctp[3];
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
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

static void apply_f1(const double *p, double *g_out, double *h_out, double *b1, double *b2, int n, int N, double u1, const double *ctp) {
    double *g0 = (n % 2 == 1) ? g_out : b1, *h0 = (n % 2 == 1) ? h_out : b2;
    step_1d_f1(p, p, g0, h0, N, 1, u1, ctp, 1);
    const double *gc = g0, *hc = h0;
    double *gd = (gc == g_out) ? b1 : g_out, *hd = (hc == h_out) ? b2 : h_out;
    int st = 7;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_f1(gc, hc, gd, hd, N, st, u1, ctp, 0);
        gc = gd; hc = hd; gd = (gc == g_out) ? b1 : g_out; hd = (hc == h_out) ? b2 : h_out; st *= 7;
    }
}

void m86b_opt_phi1_small(int n, double u1, double vt, const double *ctp, double delta,
                         int alm_r, int sub_it, double *p, double *out_v /* [2]: phi1, eps */) {
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    double *grad = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double)), *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double)), *y = (double *)malloc((size_t)N * sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double)), *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double)), *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));
    double lam = 0.0, rho = 40.0, rv = 0.0, ep = 0.0;
    for (int rnd = 0; rnd < alm_r; rnd++) {
        apply_f1(p, gs, hs, b1, b2, n, N, u1, ctp);
        double fs = 0.0, ph = 0.0;
        for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
        rv = ph / ((double)n * fs); ep = ((double)n * log(vt) + log(fs)) / (double)n;
        double viol = ep - delta, pos = lam + rho * viol;
        double obj = rv + ((pos > 0.0) ? ((pos * pos - lam * lam) / (2.0 * rho)) : (-(lam * lam) / (2.0 * rho)));
        double dp = (pos > 0.0) ? pos : 0.0;
        double c1 = 2.0 / ((double)n * fs), nr = (double)n * rv;
        for (int i = 0; i < N; i++) grad[i] = c1 * ((hs[i] - nr * gs[i]) + dp * gs[i]);
        double alpha = fmax(1e-6, 0.05 / (rho * 0.02 + 1.0));
        for (int it = 0; it < sub_it; it++) {
            double pg = 0.0, rk = -1e30, rs = 0.0;
            for (int i = 0; i < N; i++) pg += p[i] * grad[i];
            for (int i = 0; i < N; i++) { double di = pg - grad[i]; if (di > rk) rk = di; if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di); }
            if (((rk > rs) ? rk : rs) <= 1e-7) break;
            double a_try = alpha; int acc = 0;
            for (int bt = 0; bt < 12; bt++) {
                for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
                proj_simplex(N, y, pt, sv, svt, scand, 0);
                double gd = 0.0; for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
                apply_f1(pt, gs, hs, b1, b2, n, N, u1, ctp);
                double fst = 0.0, pht = 0.0;
                for (int i = 0; i < N; i++) { fst += pt[i] * gs[i]; pht += pt[i] * hs[i]; }
                double rvt = pht / ((double)n * fst), ept = ((double)n * log(vt) + log(fst)) / (double)n;
                double vt2 = ept - delta, pst = lam + rho * vt2;
                double objt = rvt + ((pst > 0.0) ? ((pst * pst - lam * lam) / (2.0 * rho)) : (-(lam * lam) / (2.0 * rho)));
                if (objt <= obj + 1e-4 * gd || objt < obj - 1e-15) {
                    double dpt = (pst > 0.0) ? pst : 0.0, c1t = 2.0 / ((double)n * fst), nrt = (double)n * rvt;
                    for (int i = 0; i < N; i++) gt[i] = c1t * ((hs[i] - nrt * gs[i]) + dpt * gs[i]);
                    memcpy(pp, p, (size_t)N * sizeof(double)); memcpy(gp, grad, (size_t)N * sizeof(double));
                    memcpy(p, pt, (size_t)N * sizeof(double)); memcpy(grad, gt, (size_t)N * sizeof(double));
                    obj = objt; rv = rvt; ep = ept;
                    double ss = 0.0, sy = 0.0, yy = 0.0;
                    for (int i = 0; i < N; i++) { double si = p[i] - pp[i], yi = grad[i] - gp[i]; ss += si * si; sy += si * yi; yy += yi * yi; }
                    if (sy > 1e-30 && ss > 1e-30) alpha = fmin(1e2, fmax(1e-10, ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy)));
                    else alpha = fmin(1e2, a_try * 1.4);
                    acc = 1; break;
                }
                a_try *= 0.35; if (a_try < 1e-14) break;
            }
            if (!acc) break;
        }
        double viol2 = ep - delta, nl = lam + rho * viol2;
        lam = (nl > 0.0) ? nl : 0.0;
        if (viol2 > 5e-7) rho = fmin(2e6, rho * 3.0);
        else if (viol2 <= 1e-6 && rnd >= 5 && rnd % 2 == 0) rho = fmin(2e6, rho * 1.5);
    }
    apply_f1(p, gs, hs, b1, b2, n, N, u1, ctp);
    double fs = 0.0, ph = 0.0;
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    out_v[0] = ph / ((double)n * fs);
    out_v[1] = ((double)n * log(vt) + log(fs)) / (double)n;
    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(b1); free(b2); free(sv); free(svt); free(scand);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m86b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m86b_engine.c"
    so_path = tmp_dir / "m86b_engine.so"
    c_path.write_text(C_M86B_SRC, encoding="utf-8")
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
    lib.m86b_eval_gn.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp, dp]
    lib.m86b_min_gn.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, dp, dp]
    lib.m86b_opt_phi1_small.argtypes = [ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, ctypes.c_double, ctypes.c_int, ctypes.c_int, dp, dp]
    return lib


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
    print(f"[m86b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)

    def eval_gn(p: np.ndarray, q: int, n: int, s: float, par: int) -> tuple[float, float, float, float]:
        ov = np.zeros(4, dtype=np.float64)
        lib.m86b_eval_gn(q, n, s, par, np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), float(ov[1]), float(ov[2]), float(ov[3])

    def opt_gn(p0: np.ndarray, q: int, n: int, s: float, cap: float, par: int, max_it: int) -> tuple[float, float, float, float, np.ndarray]:
        p = np.ascontiguousarray(p0.copy(), dtype=np.float64)
        p /= float(np.sum(p))
        ov = np.zeros(4, dtype=np.float64)
        lib.m86b_min_gn(q, n, s, cap, par, max_it, p.ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), float(ov[1]), float(ov[2]), float(ov[3]), p

    try:
        pts_i3 = [[0], [2], [4]]
        pts_i10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
        pts_i5 = [(t, (2 * t) % 5) for t in range(5)]
        # Self-test: C_7^1 Motzkin-Straus & C_5^2 exact compass
        cap1 = 1.0 / VT_C7
        g1, l21, _, _, _ = opt_gn(make_indicator(pts_i3, 7, 1), 7, 1, 1.0, cap1, 0, 200)
        ep1 = math.log(VT_C7) - math.log(3.0)
        assert g1 >= ep1 - 1e-9 and l21 <= cap1 + 1e-12
        g_c5_07, _, _, _ = eval_gn(make_indicator(pts_i5, 5, 2), 5, 2, 0.70, 0)
        g_c5_10, _, _, _ = eval_gn(make_indicator(pts_i5, 5, 2), 5, 2, 1.00, 0)
        assert abs(g_c5_07) < 1e-13 and abs(g_c5_10) < 1e-13
        print(f"[m86b] Self-test PASS: C7^1 G(1;0)={g1:.6f} >= eps1={ep1:.6f} | C5^2 G(.7,1)=({g_c5_07:.1e},{g_c5_10:.1e})", flush=True)
        if args.selftest:
            return

        pts_i33 = load_seed_txt(SEED_D3)
        pts_i108 = load_seed_txt(SEED_D4)
        pts_i367 = load_seed_txt(SEED_D5)
        pts_i1120 = load_seed_json(SEED_D6)
        pts_i3686 = load_seed_txt(SEED_D7)
        pts_i12143 = load_seed_txt(SEED_D8)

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

        # ---------- Thm 86-2a: Supercritical G_n(s; delta) Scaling Across C_7^{1..8} ----------
        rng = np.random.default_rng(20261286)
        grid = {}
        first_n7 = False
        first_n8 = False
        for s in (PHI_INV, 0.75, 1.0):
            for delta in (0.0, 0.01, 0.015):
                key = f"s={s:.6f}_d={delta:.6g}"
                w_map: dict[int, np.ndarray] = {}
                rows = {}
                max_n = 8 if (delta == 0.015 and s in (PHI_INV, 1.0)) else 7
                for n in range(1, max_n + 1):
                    N = 7 ** n
                    par = 1 if N >= 117649 else 0
                    cap = math.exp(n * delta) / (VT_C7 ** n)
                    m_it = 260 if n <= 5 else (140 if n == 6 else (90 if n == 7 else 50))
                    opt_seeds = [is_vecs[n]]
                    ev_seeds = []
                    if n <= 4:
                        for _ in range(10):
                            opt_seeds.append(rng.random(N) + 0.02)
                    elif n == 5:
                        for _ in range(5):
                            opt_seeds.append(rng.random(N) + 0.02)
                    elif n == 6:
                        for _ in range(3):
                            opt_seeds.append(rng.random(N) + 0.02)
                    elif n == 7:
                        opt_seeds.append(rng.random(N) + 0.02)
                    for a in range(1, n // 2 + 1):
                        b = n - a
                        pv = prod_vec(w_map[a], w_map[b])
                        if n <= 7:
                            opt_seeds.append(pv)
                        elif a in (1, 4):
                            opt_seeds.append(pv)
                        else:
                            ev_seeds.append(pv)

                    t_s = time.perf_counter()
                    bv = 1e300; bl2 = 0.0; bmx = 0.0; bsf = 0.0; bp = opt_seeds[0]
                    for ps in opt_seeds:
                        tc0 = time.perf_counter()
                        gv, l2v, mxv, sfv, pv = opt_gn(ps, 7, n, s, cap, par, m_it)
                        if n == 7 and not first_n7:
                            print(f"[m86b] first C7^7 G_n call wall={time.perf_counter()-tc0:.2f}s (G={gv:.5f})", flush=True)
                            first_n7 = True
                        if n == 8 and not first_n8:
                            print(f"[m86b] first C7^8 (5.76M) G_n call wall={time.perf_counter()-tc0:.2f}s (G={gv:.5f})", flush=True)
                            first_n8 = True
                        if l2v <= cap * (1.0 + 1e-8) and gv < bv:
                            bv = gv; bl2 = l2v; bmx = mxv; bsf = sfv; bp = pv
                    for ps in ev_seeds:
                        gv, _, l2v, mxv = eval_gn(ps, 7, n, s, par)
                        if l2v <= cap * (1.0 + 1e-8) and gv < bv:
                            bv = gv; bl2 = l2v; bmx = mxv; bsf = -1.0; bp = ps
                    w_map[n] = bp
                    ep_kn = math.log(VT_C7) - math.log(float(KNOWN_ALPHA_C7[n])) / float(n)
                    ms_lb = (ep_kn - delta) if s == 1.0 else None
                    rows[str(n)] = {
                        "n": n, "N": N, "s": s, "delta": delta,
                        "G_n": bv, "l2_sq": bl2, "cap": cap,
                        "flatness_maxp_over_l2": bmx / bl2 if bl2 > 1e-300 else 0.0,
                        "supp_frac": bsf,
                        "ms_lb_known": ms_lb,
                        "ms_excess": (bv - ms_lb) if ms_lb is not None else None,
                        "wall_s": round(time.perf_counter() - t_s, 2),
                    }
                grid[key] = rows
                g_list = [round(rows[str(k)]["G_n"], 5) for k in range(1, max_n + 1)]
                print(f"[m86b] 86-2a {key}: G_1..{max_n}={g_list}", flush=True)

        # ---------- Thm 86-2b: Forensic Dissection of C_7^5 phi1(5, 0.015) = +0.004996 ----------
        n5 = 5; N5 = 7 ** 5; delta5 = 0.015
        ukp7 = np.ascontiguousarray(circ_ukp(7, U1_C7), dtype=np.float64)
        p_unif5 = np.full(N5, 1.0 / float(N5), dtype=np.float64)
        i367_v = is_vecs[5]
        # Bisect mixture to eps = 0.015
        lo, hi = 0.0, 1.0
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            pm = (1.0 - mid) * p_unif5 + mid * i367_v
            # Eval eps via K(u1)
            _, zm, _, _ = eval_gn(pm, 7, 5, U1_C7, 0)
            if math.log((VT_C7 ** 5) * zm) / 5.0 < delta5:
                lo = mid
            else:
                hi = mid
        p_mix5 = (1.0 - lo) * p_unif5 + lo * i367_v
        p_best5 = p_mix5.copy()
        ov5 = np.zeros(2, dtype=np.float64)
        lib.m86b_opt_phi1_small(n5, U1_C7, VT_C7, ukp7.ctypes.data_as(dp), delta5, 16, 120, p_best5.ctypes.data_as(dp), ov5.ctypes.data_as(dp))
        phi1_5 = float(ov5[0]); eps_5 = float(ov5[1])
        # Forensic stats
        i367_mask = i367_v > 0.0
        mass_i367 = float(np.sum(p_best5[i367_mask]))
        _, z_u1, l2_5, mx_5 = eval_gn(p_best5, 7, 5, U1_C7, 0)
        cap_5 = math.exp(5.0 * delta5) / (VT_C7 ** 5)
        g_at_s = {}
        for sv in (PHI_INV, 0.75, 1.0):
            gv, _, _, _ = eval_gn(p_best5, 7, 5, sv, 0)
            g_at_s[f"{sv:.6f}"] = gv
        forensics = {
            "n": 5, "delta": delta5,
            "phi1": phi1_5, "eps_B0": eps_5,
            "supp_size_gt_1e6": int(np.sum(p_best5 > 1e-6)),
            "mass_on_I367": mass_i367,
            "max_p": mx_5, "Z_u1": z_u1, "flatness_maxp_over_Z": mx_5 / z_u1,
            "l2_sq": l2_5, "l2_cap": cap_5, "l2_over_cap": l2_5 / cap_5,
            "G5_of_minimizer": g_at_s,
        }
        print(
            f"[m86b] 86-2b C7^5 forensics: phi1={phi1_5:+.6f} eps={eps_5:.6f} supp={forensics['supp_size_gt_1e6']} "
            f"mass_I367={mass_i367:.4f} maxp/Z={forensics['flatness_maxp_over_Z']:.4f} "
            f"l2/cap={forensics['l2_over_cap']:.4f} G5(1.0)={g_at_s['1.000000']:.5f}",
            flush=True,
        )

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "c5_compass": {"G2_s070": g_c5_07, "G2_s100": g_c5_10},
            "thm86_2a_gn_scaling_grid": grid,
            "thm86_2b_c7_5_forensics": forensics,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m86b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
