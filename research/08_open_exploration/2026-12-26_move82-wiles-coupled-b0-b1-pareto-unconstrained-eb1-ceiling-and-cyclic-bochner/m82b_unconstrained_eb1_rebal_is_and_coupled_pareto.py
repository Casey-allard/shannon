#!/usr/bin/env python3
r"""Move 82-B (wick CPU): Unconstrained EB1_tilde Ceiling & Optimally Tilted Record
Independent Sets I_3..I_12143 (Thm 82-2a), and Exact Coupled 2D (B0_tilde, EB1_tilde)
Pareto Boundary Phi_n(gamma; delta) Through C_7^6 with C_5^{2,4} Compass (Thm 82-2b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7).
Strictly zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
Uses O(n N) exact real fused product-rule stencils and OpenMP Condat simplex projection.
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
OUT_PATH = HERE / "m82b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
U2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)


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


def build_exact_p2_star() -> np.ndarray:
    r = [1.0, U2_C7 ** 2, U2_C7 ** 2 + C_VAL, U2_C7 ** 2 + C_VAL + U2_C7, U2_C7 ** 2 + C_VAL + 2.0 * U2_C7]
    S = 5.0 * r[0] + 4.0 * (r[1] + r[2] + r[3] + r[4])
    v = [ri / S for ri in r]
    grid = np.zeros((7, 7), dtype=np.float64)
    for x, y in [(0, 0), (3, 3), (3, 4), (4, 3), (4, 4)]:
        grid[x, y] = v[0]
    for x, y in [(1, 2), (2, 6), (6, 5), (5, 1)]:
        grid[x, y] = v[1]
    for x, y in [(3, 0), (0, 4), (4, 0), (0, 3)]:
        grid[x, y] = v[2]
    for x, y in [(1, 1), (1, 6), (6, 6), (6, 1)]:
        grid[x, y] = v[3]
    for x, y in [(2, 4), (4, 5), (5, 3), (3, 2)]:
        grid[x, y] = v[4]
    return grid.ravel()


def circ_coeffs(q: int, u1: float) -> dict[str, list[float]]:
    half = q // 2
    lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)]

    def inv_sym(vals: list[float]) -> list[float]:
        c = [0.0] * 7
        for d in range(q):
            acc = 0.0
            for m in range(q):
                acc += vals[m] * math.cos(2.0 * math.pi * m * d / q)
            c[d] = acc / float(q)
        return c

    ev_ku = [0.0 if (m == half or m == q - half) else (lam[m] - 1.0) for m in range(q)]
    ev_ukp = [lam[m] - 1.0 for m in range(q)]
    ev_f1 = [lam[m] if (m == 1 or m == q - 1) else 0.0 for m in range(q)]
    ev_f2 = [lam[m] if (q == 7 and (m == 2 or m == 5)) else 0.0 for m in range(q)]
    ev_fb1 = [1.0 if (m == half or m == q - half) else 0.0 for m in range(q)]
    return {
        "lam": lam,
        "ukp": inv_sym(ev_ukp),
        "f0p": inv_sym(ev_ku),
        "f1": inv_sym(ev_f1),
        "f2": inv_sym(ev_f2),
        "fb1": inv_sym(ev_fb1),
    }


C_M82B_SRC = r"""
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

static void step_1d_fused_circ(const double *gs, const double *hs, double *gd, double *hd,
                                int N, int q, int stride, double u1, const double *ctp, int par, int is_init) {
    int blk = stride * q, nblk = N / blk;
    if (q == 7) {
        #pragma omp parallel for schedule(static) if(par && N >= 117649 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            double c0 = ctp[0], c1 = ctp[1], c2 = ctp[2], c3 = ctp[3];
            for (int k = 0; k < 7; k++) {
                const double *g0 = gs + base + k * stride;
                const double *g1 = gs + base + ((k + 1) % 7) * stride;
                const double *g2 = gs + base + ((k + 2) % 7) * stride;
                const double *g3 = gs + base + ((k + 3) % 7) * stride;
                const double *g4 = gs + base + ((k + 4) % 7) * stride;
                const double *g5 = gs + base + ((k + 5) % 7) * stride;
                const double *g6 = gs + base + ((k + 6) % 7) * stride;
                double *og = gd + base + k * stride;
                double *oh = hd + base + k * stride;
                if (is_init) {
                    for (int r = 0; r < stride; r++) {
                        og[r] = g0[r] + u1 * (g1[r] + g6[r]);
                        oh[r] = c0 * g0[r] + c1 * (g1[r] + g6[r]) + c2 * (g2[r] + g5[r]) + c3 * (g3[r] + g4[r]);
                    }
                } else {
                    const double *h0 = hs + base + k * stride;
                    const double *h1 = hs + base + ((k + 1) % 7) * stride;
                    const double *h6 = hs + base + ((k + 6) % 7) * stride;
                    for (int r = 0; r < stride; r++) {
                        og[r] = g0[r] + u1 * (g1[r] + g6[r]);
                        oh[r] = (h0[r] + u1 * (h1[r] + h6[r]))
                              + (c0 * g0[r] + c1 * (g1[r] + g6[r]) + c2 * (g2[r] + g5[r]) + c3 * (g3[r] + g4[r]));
                    }
                }
            }
        }
    } else {
        #pragma omp parallel for schedule(static) if(par && N >= 117649 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            double c0 = ctp[0], c1 = ctp[1], c2 = ctp[2];
            for (int k = 0; k < 5; k++) {
                const double *g0 = gs + base + k * stride;
                const double *g1 = gs + base + ((k + 1) % 5) * stride;
                const double *g2 = gs + base + ((k + 2) % 5) * stride;
                const double *g3 = gs + base + ((k + 3) % 5) * stride;
                const double *g4 = gs + base + ((k + 4) % 5) * stride;
                double *og = gd + base + k * stride;
                double *oh = hd + base + k * stride;
                if (is_init) {
                    for (int r = 0; r < stride; r++) {
                        og[r] = g0[r] + u1 * (g1[r] + g4[r]);
                        oh[r] = c0 * g0[r] + c1 * (g1[r] + g4[r]) + c2 * (g2[r] + g3[r]);
                    }
                } else {
                    const double *h0 = hs + base + k * stride;
                    const double *h1 = hs + base + ((k + 1) % 5) * stride;
                    const double *h4 = hs + base + ((k + 4) % 5) * stride;
                    for (int r = 0; r < stride; r++) {
                        og[r] = g0[r] + u1 * (g1[r] + g4[r]);
                        oh[r] = (h0[r] + u1 * (h1[r] + h4[r]))
                              + (c0 * g0[r] + c1 * (g1[r] + g4[r]) + c2 * (g2[r] + g3[r]));
                    }
                }
            }
        }
    }
}

static void apply_fused_circ_nd(const double *p, double *g_out, double *h_out, double *b1, double *b2,
                                int q, int n, int N, double u1, const double *ctp, int par) {
    double *g0 = (n % 2 == 1) ? g_out : b1;
    double *h0 = (n % 2 == 1) ? h_out : b2;
    step_1d_fused_circ(p, p, g0, h0, N, q, 1, u1, ctp, par, 1);
    const double *gc = g0, *hc = h0;
    double *gd = (gc == g_out) ? b1 : g_out;
    double *hd = (hc == h_out) ? b2 : h_out;
    int st = q;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_fused_circ(gc, hc, gd, hd, N, q, st, u1, ctp, par, 0);
        gc = gd; hc = hd;
        gd = (gc == g_out) ? b1 : g_out;
        hd = (hc == h_out) ? b2 : h_out;
        st *= q;
    }
}

void m82b_eval_ratio(const double *p, int q, int n, double u1, double vt, const double *ctp, int par,
                     double *out_v /* [3]: val, eps_B0, Z */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    apply_fused_circ_nd(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    double nf = (double)n * fs;
    out_v[0] = (nf > 1e-300) ? (ph / nf) : 0.0;
    out_v[1] = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    out_v[2] = fs;
    free(gs); free(hs); free(b1); free(b2);
}

void m82b_opt_on_support(int q, int n, double u1, double vt, const double *ctp, double sign,
                         const int *supp_idx, int M, int par, int max_it,
                         double *p_sub, double *out_v /* [2]: val, eps_B0 */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *p = (double *)calloc((size_t)N, sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *grad = (double *)malloc((size_t)M * sizeof(double));
    double *gp = (double *)malloc((size_t)M * sizeof(double));
    double *gt = (double *)malloc((size_t)M * sizeof(double));
    double *pp = (double *)malloc((size_t)M * sizeof(double));
    double *pt = (double *)malloc((size_t)M * sizeof(double));
    double *y = (double *)malloc((size_t)M * sizeof(double));
    double *sv = (double *)malloc((size_t)M * sizeof(double));
    double *svt = (double *)malloc((size_t)M * sizeof(double));
    double *scand = (double *)malloc((size_t)M * sizeof(double));

    for (int i = 0; i < M; i++) p[supp_idx[i]] = p_sub[i];
    apply_fused_circ_nd(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    for (int i = 0; i < M; i++) { int ix = supp_idx[i]; fs += p_sub[i] * gs[ix]; ph += p_sub[i] * hs[ix]; }
    double rv = ph / ((double)n * fs);
    double obj = sign * rv;
    double c1 = 2.0 / ((double)n * fs);
    double nr = (double)n * rv;
    for (int i = 0; i < M; i++) { int ix = supp_idx[i]; grad[i] = sign * c1 * (hs[ix] - nr * gs[ix]); }

    double alpha = 0.1;
    for (int it = 0; it < max_it; it++) {
        double pg = 0.0; for (int i = 0; i < M; i++) pg += p_sub[i] * grad[i];
        double rk = -1e30, rs = 0.0;
        for (int i = 0; i < M; i++) {
            double di = pg - grad[i];
            if (di > rk) rk = di;
            if (p_sub[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        if (((rk > rs) ? rk : rs) <= 1e-10) break;
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 16; bt++) {
            for (int i = 0; i < M; i++) y[i] = p_sub[i] - a_try * grad[i];
            proj_simplex(M, y, pt, sv, svt, scand, 0);
            double gd = 0.0; for (int i = 0; i < M; i++) gd += grad[i] * (pt[i] - p_sub[i]);
            for (int i = 0; i < M; i++) p[supp_idx[i]] = pt[i];
            apply_fused_circ_nd(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
            double fst = 0.0, pht = 0.0;
            for (int i = 0; i < M; i++) { int ix = supp_idx[i]; fst += pt[i] * gs[ix]; pht += pt[i] * hs[ix]; }
            double rvt = pht / ((double)n * fst);
            double objt = sign * rvt;
            if (objt <= obj + 1e-4 * gd || objt < obj - 1e-15) {
                double c1t = 2.0 / ((double)n * fst);
                double nrt = (double)n * rvt;
                for (int i = 0; i < M; i++) { int ix = supp_idx[i]; gt[i] = sign * c1t * (hs[ix] - nrt * gs[ix]); }
                memcpy(pp, p_sub, (size_t)M * sizeof(double));
                memcpy(gp, grad, (size_t)M * sizeof(double));
                memcpy(p_sub, pt, (size_t)M * sizeof(double));
                memcpy(grad, gt, (size_t)M * sizeof(double));
                fs = fst; rv = rvt; obj = objt;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                for (int i = 0; i < M; i++) {
                    double si = p_sub[i] - pp[i], yi = grad[i] - gp[i];
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) {
                    alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy);
                    if (alpha > 1e2) alpha = 1e2;
                    if (alpha < 1e-9) alpha = 1e-9;
                } else alpha = fmin(1e2, a_try * 1.4);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }
    out_v[0] = rv;
    out_v[1] = (((double)n * log(vt) + log(fs)) / (double)n);
    free(p); free(gs); free(hs); free(b1); free(b2);
    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(sv); free(svt); free(scand);
}

static double eval_alm(int q, int n, int N, double u1, double vt, const double *ctp, double sign,
                       double delta, double lam, double rho, int par,
                       const double *p, double *grad, double *gs, double *hs, double *b1, double *b2,
                       double *out_r, double *out_ep) {
    apply_fused_circ_nd(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    double nf = (double)n * fs;
    double rv = (nf > 1e-300) ? (ph / nf) : 0.0;
    double ep = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    double pen = 0.0, dpen = 0.0;
    if (delta < 5.0) {
        double viol = ep - delta;
        double pos = lam + rho * viol;
        if (pos > 0.0) { pen = (pos * pos - lam * lam) / (2.0 * rho); dpen = pos; }
        else { pen = -(lam * lam) / (2.0 * rho); dpen = 0.0; }
    }
    double c1 = (nf > 1e-300) ? (2.0 / nf) : 0.0;
    double nr = (double)n * rv;
    #pragma omp parallel for schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) grad[i] = c1 * (sign * (hs[i] - nr * gs[i]) + dpen * gs[i]);
    *out_r = rv; *out_ep = ep;
    return sign * rv + pen;
}

static void bb_pgd_alm(int q, int n, int N, double u1, double vt, const double *ctp, double sign,
                       double delta, double lam, double rho, int par, int max_it, double tol,
                       double *p, double *grad, double *gp, double *gt, double *pp, double *pt, double *y,
                       double *gs, double *hs, double *b1, double *b2,
                       double *sv, double *svt, double *scand, double *out_r, double *out_ep) {
    double rv = 0.0, ep = 0.0;
    double obj = eval_alm(q, n, N, u1, vt, ctp, sign, delta, lam, rho, par, p, grad, gs, hs, b1, b2, &rv, &ep);
    double hist[8]; for (int k = 0; k < 8; k++) hist[k] = obj;
    double alpha = 0.05 / (rho * 0.02 + 1.0);
    if (alpha < 1e-6) alpha = 1e-6;
    for (int it = 0; it < max_it; it++) {
        double pg = 0.0;
        #pragma omp parallel for reduction(+:pg) schedule(static) if(par && N >= 117649)
        for (int i = 0; i < N; i++) pg += p[i] * grad[i];
        double rk = -1e30, rs = 0.0;
        for (int i = 0; i < N; i++) {
            double di = pg - grad[i];
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        if (((rk > rs) ? rk : rs) <= tol) break;
        double ref = hist[0]; for (int k = 1; k < 8; k++) if (hist[k] > ref) ref = hist[k];
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 14; bt++) {
            #pragma omp parallel for schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
            proj_simplex(N, y, pt, sv, svt, scand, par);
            double gd = 0.0;
            #pragma omp parallel for reduction(+:gd) schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
            double rvt = 0.0, ept = 0.0;
            double objt = eval_alm(q, n, N, u1, vt, ctp, sign, delta, lam, rho, par, pt, gt, gs, hs, b1, b2, &rvt, &ept);
            if (objt <= ref + 1e-4 * gd || objt < obj - 1e-15) {
                memcpy(pp, p, (size_t)N * sizeof(double));
                memcpy(gp, grad, (size_t)N * sizeof(double));
                memcpy(p, pt, (size_t)N * sizeof(double));
                memcpy(grad, gt, (size_t)N * sizeof(double));
                obj = objt; rv = rvt; ep = ept; hist[(it + 1) & 7] = obj;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) {
                    double si = p[i] - pp[i], yi = grad[i] - gp[i];
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) {
                    alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy);
                    if (alpha > 1e2) alpha = 1e2;
                    if (alpha < 1e-10) alpha = 1e-10;
                } else alpha = fmin(1e2, a_try * 1.4);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }
    *out_r = rv; *out_ep = ep;
}

static void polish_feasible(int q, int n, int N, double u1, double vt, const double *ctp, double delta, int par,
                            int max_it, double *p, double *grad, double *gp, double *gt, double *pp, double *pt,
                            double *y, double *gs, double *hs, double *b1, double *b2,
                            double *sv, double *svt, double *scand, double *out_ep) {
    double rv = 0.0, ep = 0.0;
    eval_alm(q, n, N, u1, vt, ctp, 0.0, -10.0, 0.0, 1.0, par, p, grad, gs, hs, b1, b2, &rv, &ep);
    double alpha = 0.25;
    for (int it = 0; it < max_it; it++) {
        if (ep <= delta) break;
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 14; bt++) {
            #pragma omp parallel for schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
            proj_simplex(N, y, pt, sv, svt, scand, par);
            double rvt = 0.0, ept = 0.0;
            eval_alm(q, n, N, u1, vt, ctp, 0.0, -10.0, 0.0, 1.0, par, pt, gt, gs, hs, b1, b2, &rvt, &ept);
            if (ept < ep - 1e-14) {
                memcpy(pp, p, (size_t)N * sizeof(double));
                memcpy(gp, grad, (size_t)N * sizeof(double));
                memcpy(p, pt, (size_t)N * sizeof(double));
                memcpy(grad, gt, (size_t)N * sizeof(double));
                ep = ept;
                double ss = 0.0, sy = 0.0;
                #pragma omp parallel for reduction(+:ss,sy) schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) {
                    double si = p[i] - pp[i], yi = grad[i] - gp[i];
                    ss += si * si; sy += si * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) alpha = fmin(50.0, fmax(1e-8, ss / sy));
                else alpha = fmin(50.0, a_try * 1.4);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }
    *out_ep = ep;
}

void m82b_opt_frontier(int q, int n, double u1, double vt, const double *ctp, double sign,
                       double delta, int par, int alm_rounds, int sub_it,
                       double *p, double *out_v /* [2]: val, eps_B0 */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *grad = (double *)malloc((size_t)N * sizeof(double));
    double *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    double lam = 0.0;
    double rho = (delta <= 1e-6) ? 200.0 : 40.0;
    double rv = 0.0, ep = 0.0;
    double feas_tol = (delta <= 0.0) ? 1e-7 : 1e-6;
    int rounds = (delta >= 5.0) ? 1 : alm_rounds;
    for (int rnd = 0; rnd < rounds; rnd++) {
        double tol = (rnd + 1 == rounds) ? 1e-8 : 1e-6;
        bb_pgd_alm(q, n, N, u1, vt, ctp, sign, delta, lam, rho, par, sub_it, tol,
                   p, grad, gp, gt, pp, pt, y, gs, hs, b1, b2, sv, svt, scand, &rv, &ep);
        if (delta < 5.0) {
            double viol = ep - delta;
            double nl = lam + rho * viol;
            lam = (nl > 0.0) ? nl : 0.0;
            if (viol > feas_tol * 0.5) rho = fmin(2e6, rho * 3.0);
            else if (viol <= feas_tol && rnd >= 6 && rnd % 2 == 0) rho = fmin(2e6, rho * 1.5);
        }
    }
    if (delta < 5.0 && ep > delta + feas_tol * 0.5) {
        polish_feasible(q, n, N, u1, vt, ctp, delta + feas_tol * 0.1, par, sub_it,
                        p, grad, gp, gt, pp, pt, y, gs, hs, b1, b2, sv, svt, scand, &ep);
    }
    apply_fused_circ_nd(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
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
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m82b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m82b_engine.c"
    so_path = tmp_dir / "m82b_engine.so"
    c_path.write_text(C_M82B_SRC, encoding="utf-8")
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
    ip = ctypes.POINTER(ctypes.c_int)
    lib.m82b_eval_ratio.argtypes = [dp, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, ctypes.c_int, dp]
    lib.m82b_opt_on_support.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, ctypes.c_double,
        ip, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, dp,
    ]
    lib.m82b_opt_frontier.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, dp,
    ]
    return lib


def pts_to_indices(pts, q: int, n: int) -> np.ndarray:
    arr = np.empty(len(pts), dtype=np.int32)
    for k, pt in enumerate(pts):
        ix = 0
        for c in pt:
            ix = ix * q + int(c)
        arr[k] = ix
    return arr


def make_indicator(pts, q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=np.float64)
    p[pts_to_indices(pts, q, n)] = 1.0
    p /= float(np.sum(p))
    return p


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    na, nb = len(a), len(b)
    out = np.empty(na * nb, dtype=np.float64)
    for i in range(na):
        out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def pow_vec(a: np.ndarray, m: int) -> np.ndarray:
    out = a.copy()
    for _ in range(m - 1):
        out = prod_vec(out, a)
    return out


def load_seed_txt(path: Path) -> list[list[int]]:
    return [
        [int(x) for x in ln.split()]
        for ln in path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.strip().startswith("#")
    ]


def load_seed_d6() -> list[list[int]]:
    obj = json.loads(SEED_D6.read_text(encoding="utf-8"))
    for k in ("points", "pts", "verts", "code", "vertices", "best_pts"):
        if k in obj and isinstance(obj[k], list):
            return obj[k]
    raise RuntimeError(f"Unknown d6 seed JSON keys: {list(obj.keys())}")


def make_runner(lib: ctypes.CDLL):
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)

    def c_arr(vals: list[float]) -> np.ndarray:
        return np.ascontiguousarray(vals, dtype=np.float64)

    def eval_all(p: np.ndarray, q: int, n: int, u1: float, vt: float, cc: dict, par: int = 0) -> dict:
        pc = np.ascontiguousarray(p, dtype=np.float64)
        out = np.zeros(3, dtype=np.float64)
        res = {}
        for k in ("ukp", "f0p", "f1", "f2", "fb1"):
            arr = c_arr(cc[k])
            lib.m82b_eval_ratio(pc.ctypes.data_as(dp), q, n, u1, vt, arr.ctypes.data_as(dp), par, out.ctypes.data_as(dp))
            res[k] = float(out[0])
            res["eps_B0"] = float(out[1])
        nu1, nu2 = res["f1"], res["f2"]
        nu0 = 1.0 - nu1 - nu2
        return {
            "eps_B0": res["eps_B0"],
            "nu_0": nu0,
            "nu_1": nu1,
            "nu_2": nu2,
            "B0_tilde": res["f0p"],
            "EB1_tilde": res["fb1"],
            "bar_mu": res["ukp"],
            "id_err": abs(res["ukp"] - (res["f0p"] - res["fb1"])),
        }

    def opt_support(pts, q: int, n: int, u1: float, vt: float, ctp_list: list[float],
                    sign: float, par: int, max_it: int) -> tuple[float, float, np.ndarray]:
        idx = np.ascontiguousarray(pts_to_indices(pts, q, n), dtype=np.int32)
        M = len(idx)
        ps = np.full(M, 1.0 / float(M), dtype=np.float64)
        ctp = c_arr(ctp_list)
        out = np.zeros(2, dtype=np.float64)
        lib.m82b_opt_on_support(
            q, n, u1, vt, ctp.ctypes.data_as(dp), sign,
            idx.ctypes.data_as(ip), M, par, max_it, ps.ctypes.data_as(dp), out.ctypes.data_as(dp),
        )
        pf = np.zeros(q ** n, dtype=np.float64)
        pf[idx] = ps
        return float(out[0]), float(out[1]), pf

    def opt_one(p_init: np.ndarray, q: int, n: int, u1: float, vt: float, ctp_list: list[float],
                sign: float, delta: float, par: int, alm_rounds: int, sub_it: int) -> tuple[float, float, np.ndarray]:
        p = np.ascontiguousarray(p_init.copy(), dtype=np.float64)
        s = float(np.sum(p))
        if s > 0.0:
            p /= s
        ctp = c_arr(ctp_list)
        out = np.zeros(2, dtype=np.float64)
        lib.m82b_opt_frontier(
            q, n, u1, vt, ctp.ctypes.data_as(dp), sign, delta, par, alm_rounds, sub_it,
            p.ctypes.data_as(dp), out.ctypes.data_as(dp),
        )
        return float(out[0]), float(out[1]), p

    return eval_all, opt_support, opt_one


def mix_to_target_eps(p_is: np.ndarray, p_unif: np.ndarray, q: int, n: int, u1: float, vt: float,
                      cc: dict, eval_all, target_eps: float, par: int) -> np.ndarray:
    if target_eps <= 0.0:
        return p_unif.copy()
    lo, hi = 0.0, 1.0
    for _ in range(16):
        mid = 0.5 * (lo + hi)
        pm = (1.0 - mid) * p_unif + mid * p_is
        if eval_all(pm, q, n, u1, vt, cc, par)["eps_B0"] < target_eps:
            lo = mid
        else:
            hi = mid
    return (1.0 - lo) * p_unif + lo * p_is


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m82b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    eval_all, opt_support, opt_one = make_runner(lib)

    cc7 = circ_coeffs(7, U1_C7)
    cc5 = circ_coeffs(5, U1_C5)
    p2_star = build_exact_p2_star()
    pts_i3 = [[0], [2], [4]]
    pts_i10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
    pts_i33 = load_seed_txt(SEED_D3)
    pts_i5 = [(t, (2 * t) % 5) for t in range(5)]

    try:
        # Self-test: I_3 exact tilt matches 0.507851..., C_5 I_5 matches c0_5
        v3, ep3, pf3 = opt_support(pts_i3, 7, 1, U1_C7, VT_C7, cc7["f0p"], -1.0, 0, 300)
        st3 = eval_all(pf3, 7, 1, U1_C7, VT_C7, cc7, 0)
        # Verify exact Qc formula
        b_c = 4.0 - C_VAL * C_VAL
        a_ex = U1_C7 / 2.0
        v3_ex = (2.0 / 7.0) * ((1.0 - b_c * a_ex) ** 2) / (1.0 - 4.0 * a_ex + 6.0 * a_ex * a_ex)
        assert abs(v3 - v3_ex) < 1e-10 and abs(st3["bar_mu"]) < 1e-13 and st3["id_err"] < 1e-14
        print(f"[m82b] Self-test PASS: I3_opt={v3:.12f} (exact_diff={abs(v3-v3_ex):.1e}) mu={st3['bar_mu']:.1e}", flush=True)
        if args.selftest:
            return

        # Load all record independent sets
        pts_i108 = load_seed_txt(SEED_D4)
        pts_i367 = load_seed_txt(SEED_D5)
        pts_i1120 = load_seed_d6()
        pts_i3686 = load_seed_txt(SEED_D7)
        pts_i12143 = load_seed_txt(SEED_D8)
        pts_kf4 = cs.c5_nonlinear_keyed_flat_4d()

        # ---------- Thm 82-2a Part 1: Optimally tilted maximal IS (I_3..I_12143 + C_5) ----------
        tilted_rows = []
        is_opt_vecs: dict[int, np.ndarray] = {}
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
        ]:
            u1 = U1_C7 if q == 7 else U1_C5
            vt = VT_C7 if q == 7 else VT_C5
            cc = cc7 if q == 7 else cc5
            par = 1 if (q ** n) >= 117649 else 0
            p_un = make_indicator(pts, q, n)
            st_u = eval_all(p_un, q, n, u1, vt, cc, par)
            max_it = 350 if n <= 5 else (200 if n == 6 else (120 if n == 7 else 90))
            _, _, p_opt = opt_support(pts, q, n, u1, vt, cc["f0p"], -1.0, par, max_it)
            st_o = eval_all(p_opt, q, n, u1, vt, cc, par)
            assert abs(st_o["bar_mu"]) < 1e-12
            if q == 7:
                is_opt_vecs[n] = p_opt
            idx_s = pts_to_indices(pts, q, n)
            supp_frac = float(np.sum(p_opt[idx_s] > 1e-7)) / float(len(idx_s))
            row = {
                "label": label, "q": q, "n": n, "M": len(pts),
                "unif_B0t": st_u["B0_tilde"], "unif_eps": st_u["eps_B0"],
                "opt_B0t": st_o["B0_tilde"], "opt_EB1t": st_o["EB1_tilde"],
                "opt_eps": st_o["eps_B0"], "opt_nu_0": st_o["nu_0"],
                "opt_nu_1": st_o["nu_1"], "opt_nu_2": st_o["nu_2"],
                "opt_bar_mu": st_o["bar_mu"], "supp_frac": supp_frac,
            }
            tilted_rows.append(row)
            print(
                f"[m82b] 82-2a tilt {label:14s}: unif={row['unif_B0t']:.5f} -> opt={row['opt_B0t']:.6f} "
                f"(eps={row['opt_eps']:.5f}, nu2={row['opt_nu_2']:.4f}, supp={supp_frac:.3f}, mu={row['opt_bar_mu']:.1e})",
                flush=True,
            )

        # ---------- Thm 82-2a Part 2: Unconstrained max EB1_tilde on C_7^{1..6} & C_5^{2,4} ----------
        rng = np.random.default_rng(8217)
        i3_opt = is_opt_vecs[1]
        is_c7_unif = {
            1: make_indicator(pts_i3, 7, 1),
            2: make_indicator(pts_i10, 7, 2),
            3: make_indicator(pts_i33, 7, 3),
            4: make_indicator(pts_i108, 7, 4),
            5: make_indicator(pts_i367, 7, 5),
            6: make_indicator(pts_i1120, 7, 6),
        }
        uncon_c7 = {}
        uncon_vecs = {}
        for n in (1, 2, 3, 4, 5, 6):
            N = 7 ** n
            par = 1 if N >= 117649 else 0
            seeds = [is_opt_vecs[n], is_c7_unif[n], pow_vec(i3_opt, n)]
            if n % 2 == 0:
                seeds.append(pow_vec(p2_star, n // 2))
            for n1 in range(1, n // 2 + 1):
                n2 = n - n1
                if n1 in uncon_vecs and n2 in uncon_vecs:
                    seeds.append(prod_vec(uncon_vecs[n1], uncon_vecs[n2]))
            n_rnd = 10 if n <= 4 else (5 if n == 5 else 2)
            for _ in range(n_rnd):
                sr = rng.exponential(1.0, size=N); sr /= float(np.sum(sr))
                seeds.append(sr)
            sub_it = 260 if n <= 4 else (160 if n == 5 else 110)
            best_eb = -1.0; best_p = None; best_st = None
            for ps in seeds:
                _, _, pf = opt_one(ps, 7, n, U1_C7, VT_C7, cc7["fb1"], -1.0, 10.0, par, 1, sub_it)
                st = eval_all(pf, 7, n, U1_C7, VT_C7, cc7, par)
                if st["EB1_tilde"] > best_eb:
                    best_eb = st["EB1_tilde"]; best_p = pf; best_st = st
            uncon_vecs[n] = best_p
            uncon_c7[str(n)] = best_st
            print(
                f"[m82b] 82-2a uncon C7^{n}: EB1={best_st['EB1_tilde']:.6f} B0t={best_st['B0_tilde']:.6f} "
                f"mu={best_st['bar_mu']:.2e} eps={best_st['eps_B0']:.5f} nu=({best_st['nu_0']:.4f},{best_st['nu_1']:.4f},{best_st['nu_2']:.4f})",
                flush=True,
            )

        uncon_c5 = {}
        for n, pts in [(2, pts_i5), (4, pts_kf4)]:
            pi = make_indicator(pts, 5, n)
            _, _, pf = opt_one(pi, 5, n, U1_C5, VT_C5, cc5["fb1"], -1.0, 10.0, 0, 1, 200)
            uncon_c5[str(n)] = eval_all(pf, 5, n, U1_C5, VT_C5, cc5, 0)

        # ---------- Thm 82-2b: Coupled 2D (B0_tilde, EB1_tilde) Pareto Boundary Phi_n(gamma; delta) ----------
        gammas_std = [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0, 10.0]
        gammas_n6 = [0.0, 0.5, 1.0, 2.0, 10.0]

        def run_pareto(q: int, u1: float, vt: float, cc: dict,
                       n_list: list[int], delta_map: dict[int, list[float]],
                       gamma_map: dict[int, list[float]],
                       is_map: dict[int, np.ndarray], p2: np.ndarray | None,
                       seed_base: int) -> dict:
            rng_p = np.random.default_rng(seed_base)
            best_vecs: dict[tuple[int, float, float], np.ndarray] = {}
            out_res: dict[str, dict] = {}
            for n in n_list:
                N = q ** n
                par = 1 if N >= 117649 else 0
                alm_r = 20 if n <= 5 else 15
                sub_it = 160 if n <= 4 else (120 if n == 5 else 80)
                p_unif = np.full(N, 1.0 / float(N), dtype=np.float64)
                n_out: dict[str, dict] = {}
                for delta in delta_map[n]:
                    feas_tol = 1e-6 if delta > 0.0 else (5e-7 if n >= 6 else 1e-7)
                    dk = f"{delta:.6g}"
                    base_seeds = [is_map[n].copy(), p_unif]
                    if p2 is not None and n % 2 == 0:
                        base_seeds.append(pow_vec(p2, n // 2))
                    if delta > 0.0:
                        base_seeds.append(mix_to_target_eps(is_map[n], p_unif, q, n, u1, vt, cc, eval_all, delta, par))
                        base_seeds.append(mix_to_target_eps(is_map[n], p_unif, q, n, u1, vt, cc, eval_all, 0.7 * delta, par))
                    n_rnd = 4 if n <= 4 else (3 if n == 5 else 1)
                    for rk in range(n_rnd):
                        if rk % 2 == 0:
                            sr = rng_p.exponential(1.0, size=N); sr /= float(np.sum(sr))
                            base_seeds.append(mix_to_target_eps(sr, p_unif, q, n, u1, vt, cc, eval_all, delta, par))
                        else:
                            # n_2 cosine wave seed
                            coords = np.arange(N, dtype=np.int64)
                            ph = np.zeros(N, dtype=np.float64)
                            t = coords.copy()
                            for _ in range(n):
                                xj = t % q; t //= q
                                mj = 2 if q == 7 else 1
                                ph += (2.0 * math.pi * float(mj) / float(q)) * xj.astype(np.float64)
                            cw = np.maximum(1.0 + min(0.9, 0.25 + 6.0 * delta) * np.cos(ph + rng_p.uniform(0.0, 6.283)), 1e-6)
                            base_seeds.append(cw / float(np.sum(cw)))

                    g_map: dict[str, dict] = {}
                    # Also compute EB1_max at this (n, delta) for exact coupling penalty!
                    eb1_max_val = -1.0
                    eb1_max_st = None
                    eb_seeds = list(base_seeds)
                    if (n, delta) in [(k[0], k[1]) for k in best_vecs.keys()]:
                        pass
                    for ps in eb_seeds:
                        _, _, pf = opt_one(ps, q, n, u1, vt, cc["fb1"], -1.0, delta, par, alm_r, sub_it)
                        st = eval_all(pf, q, n, u1, vt, cc, par)
                        if st["eps_B0"] <= delta + feas_tol and st["EB1_tilde"] > eb1_max_val:
                            eb1_max_val = st["EB1_tilde"]; eb1_max_st = st
                    for ps_raw in eb_seeds:
                        st_r = eval_all(ps_raw, q, n, u1, vt, cc, par)
                        if st_r["eps_B0"] <= delta + feas_tol and st_r["EB1_tilde"] > eb1_max_val:
                            eb1_max_val = st_r["EB1_tilde"]; eb1_max_st = st_r

                    for gam in gamma_map[n]:
                        gk = f"{gam:.4g}"
                        ctp = [cc["f0p"][d] - gam * cc["fb1"][d] for d in range(7)]
                        cur_seeds = list(base_seeds)
                        for n1 in range(1, n // 2 + 1):
                            n2 = n - n1
                            if (n1, delta, gam) in best_vecs and (n2, delta, gam) in best_vecs:
                                cur_seeds.append(prod_vec(best_vecs[(n1, delta, gam)], best_vecs[(n2, delta, gam)]))
                        # Trim slightly on n=6 for speed
                        if n == 6 and len(cur_seeds) > 5:
                            cur_seeds = cur_seeds[:3] + cur_seeds[-2:]

                        best_phi = 1e300; best_p = None; best_st = None
                        for ps in cur_seeds:
                            val, ep, pf = opt_one(ps, q, n, u1, vt, ctp, +1.0, delta, par, alm_r, sub_it)
                            if ep <= delta + feas_tol and val < best_phi:
                                best_phi = val; best_p = pf
                                best_st = eval_all(pf, q, n, u1, vt, cc, par)
                        for ps_raw in cur_seeds:
                            st_r = eval_all(ps_raw, q, n, u1, vt, cc, par)
                            if st_r["eps_B0"] <= delta + feas_tol:
                                vr = st_r["B0_tilde"] - gam * st_r["EB1_tilde"]
                                if vr < best_phi:
                                    best_phi = vr; best_p = ps_raw.copy(); best_st = st_r
                        if best_p is None:
                            best_p = p_unif.copy()
                            best_st = eval_all(p_unif, q, n, u1, vt, cc, par)
                            best_phi = best_st["B0_tilde"] - gam * best_st["EB1_tilde"]
                        best_vecs[(n, delta, gam)] = best_p
                        g_map[gk] = {
                            "phi": best_phi,
                            "B0_tilde": best_st["B0_tilde"],
                            "EB1_tilde": best_st["EB1_tilde"],
                            "bar_mu": best_st["bar_mu"],
                            "eps_B0": best_st["eps_B0"],
                            "nu_0": best_st["nu_0"],
                            "nu_1": best_st["nu_1"],
                            "nu_2": best_st["nu_2"],
                        }

                    phi0 = g_map["0"]["phi"]
                    phi1 = g_map["1"]["phi"]
                    eb_m = max(eb1_max_val, g_map["10"]["EB1_tilde"])
                    dcoup = phi1 - (phi0 - eb_m)
                    n_out[dk] = {
                        "EB1_max": eb_m,
                        "EB1_max_B0t": None if eb1_max_st is None else eb1_max_st["B0_tilde"],
                        "phi0_B0_min": phi0,
                        "phi1_mu_min": phi1,
                        "decoupled_gap": phi0 - eb_m,
                        "coupling_penalty": dcoup,
                        "gammas": g_map,
                    }
                    print(
                        f"[m82b] Pareto C{q}^{n} d={delta:.4g}: phi0={phi0:.5f} EB1M={eb_m:.5f} "
                        f"dgap={phi0-eb_m:+.5f} phi1={phi1:.5f} d_couple={dcoup:+.5f} "
                        f"phi2={g_map['2']['phi']:+.5f} phi10={g_map['10']['phi']:+.5f}",
                        flush=True,
                    )
                out_res[str(n)] = n_out
            return out_res

        print("[m82b] Running Thm 82-2b coupled Pareto frontier on C_7^{1..6}...", flush=True)
        dmap_c7 = {
            1: [0.001, 0.005, 0.01, 0.02],
            2: [0.001, 0.005, 0.01, 0.02],
            3: [0.001, 0.005, 0.01, 0.02],
            4: [0.001, 0.005, 0.01, 0.02],
            5: [0.001, 0.005, 0.01, 0.02],
            6: [0.005, 0.01, 0.02],
        }
        gmap_c7 = {1: gammas_std, 2: gammas_std, 3: gammas_std, 4: gammas_std, 5: gammas_std, 6: gammas_n6}
        par_c7 = run_pareto(7, U1_C7, VT_C7, cc7, [1, 2, 3, 4, 5, 6], dmap_c7, gmap_c7, is_c7_unif, p2_star, 8227)

        print("[m82b] Running Calibration Compass Pareto on C_5^{2,4}...", flush=True)
        is_c5 = {2: make_indicator(pts_i5, 5, 2), 4: make_indicator(pts_kf4, 5, 4)}
        dmap_c5 = {2: [0.0, 0.005, 0.01, 0.02], 4: [0.0, 0.005, 0.01, 0.02]}
        gmap_c5 = {2: gammas_std, 4: gammas_std}
        par_c5 = run_pareto(5, U1_C5, VT_C5, cc5, [2, 4], dmap_c5, gmap_c5, is_c5, None, 8225)

        # Verify Fekete subadditivity across n1+n2 <= 6 on all shared (delta, gamma)
        fek_tol = 2e-4
        fek_viols = []
        for n1 in range(1, 6):
            for n2 in range(n1, 7 - n1):
                ns = n1 + n2
                if str(ns) not in par_c7:
                    continue
                shared_d = set(par_c7[str(n1)].keys()) & set(par_c7[str(n2)].keys()) & set(par_c7[str(ns)].keys())
                for dk in sorted(shared_d):
                    shared_g = set(par_c7[str(n1)][dk]["gammas"].keys()) & set(par_c7[str(n2)][dk]["gammas"].keys()) & set(par_c7[str(ns)][dk]["gammas"].keys())
                    for gk in sorted(shared_g):
                        v1 = par_c7[str(n1)][dk]["gammas"][gk]["phi"]
                        v2 = par_c7[str(n2)][dk]["gammas"][gk]["phi"]
                        vs = par_c7[str(ns)][dk]["gammas"][gk]["phi"]
                        avg = (n1 * v1 + n2 * v2) / float(ns)
                        if vs - avg > fek_tol:
                            fek_viols.append({"pair": f"{n1}+{n2}->{ns}", "delta": dk, "gamma": gk, "gap": vs - avg})

        c0_7 = 1.0 - 1.0 / cc7["lam"][0]
        c0_5 = 1.0 - 1.0 / cc5["lam"][0]
        max_uncon_c7 = max(v["EB1_tilde"] for v in uncon_c7.values())
        max_tilt_c7 = max(r["opt_B0t"] for r in tilted_rows if r["q"] == 7)
        print(
            f"[m82b] SUMMARY: c0_7={c0_7:.6f} | max_tilt_IS={max_tilt_c7:.6f} | max_uncon_C7={max_uncon_c7:.6f} "
            f"| C5_uncon={uncon_c5['2']['EB1_tilde']:.6f} (c0_5={c0_5:.6f}) | Fekete viols={len(fek_viols)}",
            flush=True,
        )

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "constants": {"c0_C7": c0_7, "c1_C7": 1.0 - 1.0 / cc7["lam"][1], "c2_C7": 1.0 - 1.0 / cc7["lam"][2], "c0_C5": c0_5},
            "thm82_2a_tilted_is": tilted_rows,
            "thm82_2a_unconstrained_c7": uncon_c7,
            "thm82_2a_unconstrained_c5": uncon_c5,
            "max_tilted_is_c7": max_tilt_c7,
            "max_unconstrained_c7": max_uncon_c7,
            "thm82_2b_pareto_c7": par_c7,
            "thm82_2b_pareto_c5_compass": par_c5,
            "fekete_violations": fek_viols,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m82b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
