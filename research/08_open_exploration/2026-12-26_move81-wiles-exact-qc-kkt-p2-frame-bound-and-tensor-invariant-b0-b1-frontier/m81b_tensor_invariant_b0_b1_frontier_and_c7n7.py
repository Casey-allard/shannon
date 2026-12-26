#!/usr/bin/env python3
r"""Move 81-B (wick CPU): Exact Tensor-Invariant (eps_B0, nu_0, nu_1, nu_2, B0_tilde, EB1_tilde, bar_mu)
Anatomy Through C_7^8 I_12143 (Thm 81-2a) & 4-Curve Tensor-Invariant Fekete Frontier Through C_7^7 (Thm 81-2b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7).
Strictly zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
Uses O(n N) exact real fused product-rule stencils and OpenMP Rockafellar ALM + Condat simplex projection.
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
OUT_PATH = HERE / "m81b_out.json"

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


def build_p1_star(q: int) -> np.ndarray:
    if q == 7:
        u1 = U1_C7
        u2 = U2_C7
        v0 = 1.0
        v1 = u2
        v2 = u2
        S = v0 + 2.0 * v1
        # Wait: exact P_1^* on C_7 is [1, 0, u_2, 0, 0, u_2, 0] / (1 + 2 u_2)? Verify:
        # Check hat(p)(k) = 1 + 2 u2 cos(2 pi 2 k / 7) -> at k=1: 1 + 2 u2 cos(4pi/7) = 1 - u2 * c = 1 - c(c^2-1)?
        # Better: solve exact 3-site support (0, 2, 5) or (0, 3, 4) with hat(p)(1)=hat(p)(2)=0!
        # Let's compute exact a, b with [a, 0, b, 0, 0, b, 0] and hat(p)(1)=0, hat(p)(2)=0:
        # p(0)=a, p(2)=p(5)=b => a + 2b cos(4pi/7)=0, a + 2b cos(8pi/7)=0 impossible with 2 vars.
        # Use [a, 0, b, c, c, b, 0]: hat(p)(1)=a+2b cos(4pi/7)+2c cos(6pi/7)=0, hat(p)(2)=a+2b cos(8pi/7)+2c cos(12pi/7)=0.
        # At (0, 3, 4): a + 2c cos(6pi/7) = a - c_val * c = 0 => c = a / c_val = u1 * a! Wait that hits hat(p)(2) = a + 2 u1 a cos(12pi/7) != 0.
        # Exact P_1^* is 3-orbit symmetric: p(0)=x0, p(1)=p(6)=x1, p(2)=p(5)=x2, p(3)=p(4)=x3, with 1 zero: x1=0 (5-site!).
        c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
        c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
        c3 = 2.0 * math.cos(6.0 * math.pi / 7.0)
        # x0 + x2*c2 + x3*c3 = 0, x0 + x2*c3 + x3*c1 = 0
        # Solve for x2, x3 with x0 = 1
        det = c2 * c1 - c3 * c3
        x2 = (-c1 + c3) / det
        x3 = (-c2 + c3) / det
        p = np.array([1.0, 0.0, max(0.0, x2), max(0.0, x3), max(0.0, x3), max(0.0, x2), 0.0], dtype=np.float64)
        p /= float(np.sum(p))
        return p
    else:
        # C_5 P_1^* = [1, 0, 1/phi, 1/phi, 0] / (1 + 2/phi) -> wait I_5 is [1,0,1,0,0]
        p = np.array([1.0, 0.0, U1_C5, U1_C5, 0.0], dtype=np.float64)
        p /= float(np.sum(p))
        return p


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

    # Eigenvalues of T' for each operator
    ev_ku = [0.0 if (m == half or m == q - half) else (lam[m] - 1.0) for m in range(q)]
    # Full u1 * K'_{u1} has eigenvalues lam[m] - 1 for ALL m (including -1 on bad indices)
    ev_ukp = [lam[m] - 1.0 for m in range(q)]
    ev_f1 = [lam[m] if (m == 1 or m == q - 1) else 0.0 for m in range(q)]
    ev_f2 = [lam[m] if (q == 7 and (m == 2 or m == 5)) else 0.0 for m in range(q)]
    ev_fb1 = [1.0 if (m == half or m == q - half) else 0.0 for m in range(q)]

    return {
        "lam": lam,
        "ukp": inv_sym(ev_ukp),      # bar_mu
        "f0p": inv_sym(ev_ku),       # B0_tilde
        "f1": inv_sym(ev_f1),        # nu_1
        "f2": inv_sym(ev_f2),        # nu_2
        "fb1": inv_sym(ev_fb1),      # EB1_tilde
    }


C_M81B_SRC = r"""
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
        #pragma omp parallel for schedule(static) if(par && N >= 16807 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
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
                double c0 = ctp[0], c1 = ctp[1], c2 = ctp[2], c3 = ctp[3];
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
        #pragma omp parallel for schedule(static) if(par && N >= 16807 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int k = 0; k < 5; k++) {
                const double *g0 = gs + base + k * stride;
                const double *g1 = gs + base + ((k + 1) % 5) * stride;
                const double *g2 = gs + base + ((k + 2) % 5) * stride;
                const double *g3 = gs + base + ((k + 3) % 5) * stride;
                const double *g4 = gs + base + ((k + 4) % 5) * stride;
                double *og = gd + base + k * stride;
                double *oh = hd + base + k * stride;
                double c0 = ctp[0], c1 = ctp[1], c2 = ctp[2];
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

void m81b_eval_ratio(const double *p, int q, int n, double u1, double vt, const double *ctp, int par,
                     double *out_v /* [3]: val, eps_B0, Z */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    apply_fused_circ_nd(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    double nf = (double)n * fs;
    out_v[0] = (nf > 1e-300) ? (ph / nf) : 0.0;
    out_v[1] = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    out_v[2] = fs;
    free(gs); free(hs); free(b1); free(b2);
}

void m81b_eval_ratio_and_grad(const double *p, int q, int n, double u1, double vt, const double *ctp, int par,
                              double *out_v /* [3] */, double *grad_r, double *grad_ep) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    apply_fused_circ_nd(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    double nf = (double)n * fs;
    double rv = (nf > 1e-300) ? (ph / nf) : 0.0;
    double ep = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    double c1 = (nf > 1e-300) ? (2.0 / nf) : 0.0;
    double nr = (double)n * rv;
    #pragma omp parallel for schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) { grad_r[i] = c1 * (hs[i] - nr * gs[i]); grad_ep[i] = c1 * gs[i]; }
    out_v[0] = rv; out_v[1] = ep; out_v[2] = fs;
    free(gs); free(hs); free(b1); free(b2);
}

static double eval_alm(int q, int n, int N, double u1, double vt, const double *ctp, double sign,
                       double delta, double lam, double rho, int par,
                       const double *p, double *grad, double *gs, double *hs, double *b1, double *b2,
                       double *out_r, double *out_ep) {
    apply_fused_circ_nd(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    double nf = (double)n * fs;
    double rv = (nf > 1e-300) ? (ph / nf) : 0.0;
    double ep = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    double viol = ep - delta;
    double pos = lam + rho * viol;
    double pen = 0.0, dpen = 0.0;
    if (pos > 0.0) { pen = (pos * pos - lam * lam) / (2.0 * rho); dpen = pos; }
    else { pen = -(lam * lam) / (2.0 * rho); dpen = 0.0; }
    double c1 = (nf > 1e-300) ? (2.0 / nf) : 0.0;
    double nr = (double)n * rv;
    #pragma omp parallel for schedule(static) if(par && N >= 16807)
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
        #pragma omp parallel for reduction(+:pg) schedule(static) if(par && N >= 16807)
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
            #pragma omp parallel for schedule(static) if(par && N >= 16807)
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
            proj_simplex(N, y, pt, sv, svt, scand, par);
            double gd = 0.0;
            #pragma omp parallel for reduction(+:gd) schedule(static) if(par && N >= 16807)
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
                #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && N >= 16807)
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
    /* Minimize eps_B0(p) directly until eps_B0(p) <= delta */
    double rv = 0.0, ep = 0.0;
    double obj = eval_alm(q, n, N, u1, vt, ctp, 0.0, -10.0, 0.0, 1.0, par, p, grad, gs, hs, b1, b2, &rv, &ep);
    (void)obj;
    double alpha = 0.25;
    for (int it = 0; it < max_it; it++) {
        if (ep <= delta) break;
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 14; bt++) {
            #pragma omp parallel for schedule(static) if(par && N >= 16807)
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
                #pragma omp parallel for reduction(+:ss,sy) schedule(static) if(par && N >= 16807)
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

void m81b_opt_frontier(int q, int n, double u1, double vt, const double *ctp, double sign,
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
    for (int rnd = 0; rnd < alm_rounds; rnd++) {
        double tol = (rnd + 1 == alm_rounds) ? 1e-8 : 1e-6;
        bb_pgd_alm(q, n, N, u1, vt, ctp, sign, delta, lam, rho, par, sub_it, tol,
                   p, grad, gp, gt, pp, pt, y, gs, hs, b1, b2, sv, svt, scand, &rv, &ep);
        double viol = ep - delta;
        double nl = lam + rho * viol;
        lam = (nl > 0.0) ? nl : 0.0;
        if (viol > feas_tol * 0.5) rho = fmin(2e6, rho * 3.0);
        else if (viol <= feas_tol && rnd >= 6 && rnd % 2 == 0) rho = fmin(2e6, rho * 1.5);
    }
    if (ep > delta + feas_tol * 0.5) {
        polish_feasible(q, n, N, u1, vt, ctp, delta + feas_tol * 0.1, par, sub_it,
                        p, grad, gp, gt, pp, pt, y, gs, hs, b1, b2, sv, svt, scand, &ep);
    }
    apply_fused_circ_nd(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    out_v[0] = (fs > 1e-300) ? (ph / ((double)n * fs)) : 0.0;
    out_v[1] = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;

    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(b1); free(b2); free(sv); free(svt); free(scand);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m81b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m81b_engine.c"
    so_path = tmp_dir / "m81b_engine.so"
    c_path.write_text(C_M81B_SRC, encoding="utf-8")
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
    lib.m81b_eval_ratio.argtypes = [dp, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, ctypes.c_int, dp]
    lib.m81b_eval_ratio_and_grad.argtypes = [dp, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, ctypes.c_int, dp, dp, dp]
    lib.m81b_opt_frontier.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, dp,
    ]
    return lib


def make_indicator(pts, q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=np.float64)
    for pt in pts:
        ix = 0
        for c in pt:
            ix = ix * q + int(c)
        p[ix] = 1.0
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


def fft_ref_invariants(p: np.ndarray, q: int, n: int, u1: float) -> dict:
    half = q // 2
    lam = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)], dtype=np.float64)
    lam0 = lam[0]
    vt = float(q) / lam0
    mu1 = np.array([0.0 if (m == half or m == q - half) else (1.0 - 1.0 / lam[m]) for m in range(q)], dtype=np.float64)
    c0 = 2.0 * u1 / lam0
    F = np.fft.fftn(p.reshape((q,) * n))
    N = q ** n
    Z = 0.0
    num_nu1 = 0.0
    num_nu2 = 0.0
    num_b0 = 0.0
    num_eb1 = 0.0
    for idx in range(N):
        t = idx
        hc = 0
        c_n1 = 0
        c_n2 = 0
        pw_l = 1.0
        sum_mu = 0.0
        for _ in range(n):
            m = t % q
            t //= q
            if m == half or m == q - half:
                hc += 1
            else:
                if m == 1 or m == q - 1:
                    c_n1 += 1
                elif q == 7 and (m == 2 or m == 5):
                    c_n2 += 1
                pw_l *= lam[m]
                sum_mu += mu1[m]
        pw = float(abs(F.flat[idx]) ** 2)
        if hc == 0:
            tw = pw * pw_l
            Z += tw
            num_nu1 += tw * (float(c_n1) / float(n))
            num_nu2 += tw * (float(c_n2) / float(n))
            num_b0 += tw * (sum_mu / float(n))
        elif hc == 1:
            # 1 bad mode: prod over remaining n-1 modes of lam[m]
            p_rem = 1.0
            t = idx
            for _ in range(n):
                m = t % q
                t //= q
                if m != half and m != q - half:
                    p_rem *= lam[m]
            num_eb1 += pw * p_rem / float(n)
    Z /= float(N)
    nu1 = (num_nu1 / float(N)) / Z
    nu2 = (num_nu2 / float(N)) / Z
    nu0 = 1.0 - nu1 - nu2
    b0t = (num_b0 / float(N)) / Z
    eb1t = (num_eb1 / float(N)) / Z
    eps = (float(n) * math.log(vt) + math.log(Z)) / float(n)
    return {
        "eps_B0": eps,
        "nu_0": nu0,
        "nu_1": nu1,
        "nu_2": nu2,
        "B0_tilde": b0t,
        "EB1_tilde": eb1t,
        "bar_mu": b0t - eb1t,
        "c0": c0,
    }


def make_runner(lib: ctypes.CDLL):
    dp = ctypes.POINTER(ctypes.c_double)

    def c_arr(vals: list[float]) -> np.ndarray:
        return np.ascontiguousarray(vals, dtype=np.float64)

    def eval_all(p: np.ndarray, q: int, n: int, u1: float, vt: float, cc: dict, par: int = 0) -> dict:
        p_c = np.ascontiguousarray(p, dtype=np.float64)
        out = np.zeros(3, dtype=np.float64)
        res = {}
        for key in ("ukp", "f0p", "f1", "f2", "fb1"):
            arr = c_arr(cc[key])
            lib.m81b_eval_ratio(p_c.ctypes.data_as(dp), q, n, u1, vt, arr.ctypes.data_as(dp), par, out.ctypes.data_as(dp))
            res[key] = float(out[0])
            res["eps_B0"] = float(out[1])
            res["Z"] = float(out[2])
        nu1 = res["f1"]
        nu2 = res["f2"]
        nu0 = 1.0 - nu1 - nu2
        b0t = res["f0p"]
        eb1t = res["fb1"]
        mu = res["ukp"]
        lam = cc["lam"]
        c0 = 1.0 - 1.0 / lam[0]
        c1 = 1.0 - 1.0 / lam[1]
        c2 = (1.0 - 1.0 / lam[2]) if q == 7 else 0.0
        b0_lin = c0 * nu0 + c1 * nu1 + c2 * nu2
        id_err = max(abs(mu - (b0t - eb1t)), abs(b0t - b0_lin))
        return {
            "eps_B0": res["eps_B0"],
            "nu_0": nu0,
            "nu_1": nu1,
            "nu_2": nu2,
            "B0_tilde": b0t,
            "EB1_tilde": eb1t,
            "bar_mu": mu,
            "id_err": id_err,
            "Z": res["Z"],
        }

    def eval_ratio_grad(p: np.ndarray, q: int, n: int, u1: float, vt: float, ctp_list: list[float], par: int = 0):
        p_c = np.ascontiguousarray(p, dtype=np.float64)
        ctp = c_arr(ctp_list)
        out = np.zeros(3, dtype=np.float64)
        gr = np.zeros(len(p_c), dtype=np.float64)
        ge = np.zeros(len(p_c), dtype=np.float64)
        lib.m81b_eval_ratio_and_grad(
            p_c.ctypes.data_as(dp), q, n, u1, vt, ctp.ctypes.data_as(dp), par,
            out.ctypes.data_as(dp), gr.ctypes.data_as(dp), ge.ctypes.data_as(dp),
        )
        return float(out[0]), float(out[1]), gr, ge

    def opt_one(p_init: np.ndarray, q: int, n: int, u1: float, vt: float, ctp_list: list[float],
                sign: float, delta: float, par: int, alm_rounds: int, sub_it: int) -> tuple[float, float, np.ndarray]:
        p = np.ascontiguousarray(p_init.copy(), dtype=np.float64)
        s = float(np.sum(p))
        if s > 0.0:
            p /= s
        ctp = c_arr(ctp_list)
        out = np.zeros(2, dtype=np.float64)
        lib.m81b_opt_frontier(
            q, n, u1, vt, ctp.ctypes.data_as(dp), sign, delta, par, alm_rounds, sub_it,
            p.ctypes.data_as(dp), out.ctypes.data_as(dp),
        )
        return float(out[0]), float(out[1]), p

    return eval_all, eval_ratio_grad, opt_one


def mix_to_target_eps(p_is: np.ndarray, p_unif: np.ndarray, q: int, n: int, u1: float, vt: float, cc: dict,
                      eval_all, target_eps: float, par: int = 0) -> np.ndarray:
    """Binary search t in [0, 1] so eps_B0((1-t)*p_unif + t*p_is) ~ target_eps."""
    if target_eps <= 0.0:
        return p_unif.copy()
    lo, hi = 0.0, 1.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        pm = (1.0 - mid) * p_unif + mid * p_is
        ep = eval_all(pm, q, n, u1, vt, cc, par)["eps_B0"]
        if ep < target_eps:
            lo = mid
        else:
            hi = mid
    return (1.0 - lo) * p_unif + lo * p_is


def fit_loglog_exponent(deltas: list[float], vals: list[float], v0: float, eps_floor: float = 1e-10) -> dict | None:
    xs = []
    ys = []
    for d, v in zip(deltas, vals):
        dv = v - v0
        if d > 0.0 and d <= 0.025 and dv > eps_floor:
            xs.append(math.log(d))
            ys.append(math.log(dv))
    if len(xs) < 2:
        return None
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    if den < 1e-18:
        return None
    slope = num / den
    intercept = my - slope * mx
    return {"alpha": slope, "C": math.exp(intercept), "n_pts": len(xs)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--fast-n5", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m81b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    eval_all, eval_ratio_grad, opt_one = make_runner(lib)

    cc7 = circ_coeffs(7, U1_C7)
    cc5 = circ_coeffs(5, U1_C5)
    p2_star = build_exact_p2_star()
    p1_c7 = build_p1_star(7)
    p1_c5 = build_p1_star(5)
    i3 = make_indicator([[0], [2], [4]], 7, 1)
    i10 = make_indicator([(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], 7, 2)
    i33 = make_indicator(load_seed_txt(SEED_D3), 7, 3)
    i5_2 = make_indicator([(t, (2 * t) % 5) for t in range(5)], 5, 2)

    try:
        # ---------- Selftest: exact FFT cross-check + finite-diff gradient check ----------
        max_fft_err = 0.0
        rng = np.random.default_rng(8181)
        for q, n, u1, vt, cc, p_t in [
            (7, 1, U1_C7, VT_C7, cc7, i3),
            (7, 2, U1_C7, VT_C7, cc7, p2_star),
            (7, 2, U1_C7, VT_C7, cc7, i10),
            (7, 3, U1_C7, VT_C7, cc7, i33),
            (5, 2, U1_C5, VT_C5, cc5, i5_2),
            (5, 2, U1_C5, VT_C5, cc5, rng.exponential(1.0, size=25)),
        ]:
            p_n = p_t / float(np.sum(p_t))
            e_c = eval_all(p_n, q, n, u1, vt, cc, par=0)
            e_f = fft_ref_invariants(p_n, q, n, u1)
            for k in ("eps_B0", "nu_0", "nu_1", "nu_2", "B0_tilde", "EB1_tilde", "bar_mu"):
                max_fft_err = max(max_fft_err, abs(e_c[k] - e_f[k]))
            assert e_c["id_err"] < 1e-13

        # Finite-difference gradient check on random C_7^2 and C_5^2 vectors
        max_fd_err = 0.0
        h_fd = 1e-7
        for q, n, u1, vt, cc in [(7, 2, U1_C7, VT_C7, cc7), (5, 2, U1_C5, VT_C5, cc5)]:
            p_r = rng.uniform(0.2, 1.0, size=q ** n)
            p_r /= float(np.sum(p_r))
            for key in ("ukp", "f0p", "f2", "fb1"):
                v0, e0, gr, ge = eval_ratio_grad(p_r, q, n, u1, vt, cc[key], par=0)
                for idx in (0, 3, 7, 11):
                    pp = p_r.copy(); pp[idx] += h_fd
                    pm = p_r.copy(); pm[idx] -= h_fd
                    vp, ep_p, _, _ = eval_ratio_grad(pp, q, n, u1, vt, cc[key], par=0)
                    vm, ep_m, _, _ = eval_ratio_grad(pm, q, n, u1, vt, cc[key], par=0)
                    max_fd_err = max(max_fd_err, abs((vp - vm) / (2 * h_fd) - gr[idx]))
                    max_fd_err = max(max_fd_err, abs((ep_p - ep_m) / (2 * h_fd) - ge[idx]))
        assert max_fft_err < 1e-13 and max_fd_err < 1e-8
        print(f"[m81b] Self-test PASS: max_fft_err={max_fft_err:.2e} max_fd_err={max_fd_err:.2e}", flush=True)
        if args.selftest:
            return

        # ---------- Load remaining seeds ----------
        i108 = make_indicator(load_seed_txt(SEED_D4), 7, 4)
        i367 = make_indicator(load_seed_txt(SEED_D5), 7, 5)
        i1120 = make_indicator(load_seed_d6(), 7, 6)
        i3686 = make_indicator(load_seed_txt(SEED_D7), 7, 7)
        i12143 = make_indicator(load_seed_txt(SEED_D8), 7, 8)
        kf_c5_4 = make_indicator(cs.c5_nonlinear_keyed_flat_4d(), 5, 4)

        # ---------- Thm 81-2a: Tensor-Invariant Anatomy & Power-Invariance Audit ----------
        c0_7 = 1.0 - 1.0 / cc7["lam"][0]
        c2_7 = 1.0 - 1.0 / cc7["lam"][2]
        nu2_bound = c0_7 / (c0_7 - c2_7)
        anat_rows = []
        for label, q, n, u1, vt, cc, p in [
            ("C7_1_I3", 7, 1, U1_C7, VT_C7, cc7, i3),
            ("C7_2_I10", 7, 2, U1_C7, VT_C7, cc7, i10),
            ("C7_3_I33", 7, 3, U1_C7, VT_C7, cc7, i33),
            ("C7_4_I108", 7, 4, U1_C7, VT_C7, cc7, i108),
            ("C7_5_I367", 7, 5, U1_C7, VT_C7, cc7, i367),
            ("C7_6_I1120", 7, 6, U1_C7, VT_C7, cc7, i1120),
            ("C7_7_I3686", 7, 7, U1_C7, VT_C7, cc7, i3686),
            ("C7_8_I12143", 7, 8, U1_C7, VT_C7, cc7, i12143),
            ("C5_2_I5", 5, 2, U1_C5, VT_C5, cc5, i5_2),
            ("C5_4_KF_chiral", 5, 4, U1_C5, VT_C5, cc5, kf_c5_4),
            ("C7_2_P2star", 7, 2, U1_C7, VT_C7, cc7, p2_star),
            ("C7_4_P2star2", 7, 4, U1_C7, VT_C7, cc7, pow_vec(p2_star, 2)),
            ("C7_6_P2star3", 7, 6, U1_C7, VT_C7, cc7, pow_vec(p2_star, 3)),
            ("C7_8_P2star4", 7, 8, U1_C7, VT_C7, cc7, pow_vec(p2_star, 4)),
            ("C7_4_I10sq", 7, 4, U1_C7, VT_C7, cc7, pow_vec(i10, 2)),
            ("C7_6_I10cu", 7, 6, U1_C7, VT_C7, cc7, pow_vec(i10, 3)),
        ]:
            par = 1 if len(p) >= 16807 else 0
            st = eval_all(p, q, n, u1, vt, cc, par=par)
            assert st["id_err"] < 1e-12
            assert st["B0_tilde"] >= st["EB1_tilde"] - 1e-13 and st["EB1_tilde"] >= -1e-13
            if q == 7:
                assert st["nu_2"] <= nu2_bound + 1e-12
            else:
                assert abs(st["nu_2"]) < 1e-14
            row = {"label": label, "q": q, "n": n, **st}
            anat_rows.append(row)
            print(
                f"[m81b] 81-2a {label:14s}: eps={st['eps_B0']:.6f} nu=({st['nu_0']:.4f},{st['nu_1']:.4f},{st['nu_2']:.4f}) "
                f"B0t={st['B0_tilde']:.6f} EB1t={st['EB1_tilde']:.6f} mu={st['bar_mu']:.6f} err={st['id_err']:.1e}",
                flush=True,
            )

        # Verify exact tensor-power invariance drift
        by_lbl = {r["label"]: r for r in anat_rows}
        p2_drift = max(
            abs(by_lbl[lbl][k] - by_lbl["C7_2_P2star"][k])
            for lbl in ("C7_4_P2star2", "C7_6_P2star3", "C7_8_P2star4")
            for k in ("eps_B0", "nu_0", "nu_1", "nu_2", "B0_tilde", "EB1_tilde", "bar_mu")
        )
        i10_drift = max(
            abs(by_lbl[lbl][k] - by_lbl["C7_2_I10"][k])
            for lbl in ("C7_4_I10sq", "C7_6_I10cu")
            for k in ("eps_B0", "nu_0", "nu_1", "nu_2", "B0_tilde", "EB1_tilde", "bar_mu")
        )
        assert p2_drift < 1e-12 and i10_drift < 1e-12
        print(f"[m81b] Power-invariance drift: P2*={p2_drift:.2e}, I10={i10_drift:.2e}", flush=True)

        # ---------- Thm 81-2b: 4-Curve Tensor-Invariant Fekete Frontier ----------
        def make_n2_cosine(q: int, n: int, rng_loc: np.random.Generator, amp: float) -> np.ndarray:
            N = q ** n
            coords = np.arange(N, dtype=np.int64)
            phase = np.zeros(N, dtype=np.float64)
            t = coords.copy()
            for j in range(n):
                xj = t % q
                t //= q
                mj = 2 if (q == 7 and rng_loc.random() < 0.7) else 1
                phase += (2.0 * math.pi * float(mj) / float(q)) * xj.astype(np.float64)
            p = 1.0 + amp * np.cos(phase + rng_loc.uniform(0.0, 2.0 * math.pi))
            p = np.maximum(p, 1e-6)
            return p / float(np.sum(p))

        def run_frontier(q: int, u1: float, vt: float, cc: dict,
                         n_list: list[int], delta_map: dict[int, list[float]],
                         is_map: dict[int, np.ndarray], p1: np.ndarray, p2: np.ndarray | None,
                         seed_base: int) -> dict:
            rng_f = np.random.default_rng(seed_base)
            # Store best feasible vector per (n, delta, obj_key) for tensor-product seeding of higher n!
            obj_defs = [
                ("mu_min", "ukp", +1.0, "min"),
                ("B0_min", "f0p", +1.0, "min"),
                ("nu2_max", "f2", -1.0, "max"),
                ("EB1_max", "fb1", -1.0, "max"),
            ]
            best_vecs: dict[tuple[int, float, str], np.ndarray] = {}
            results: dict[str, dict] = {}
            is_unif_cache: dict[int, np.ndarray] = {}

            for n in n_list:
                N = q ** n
                par = 1 if N >= 117649 else 0
                alm_r = 22 if n <= 5 else (18 if n == 6 else 14)
                in_it = 180 if n <= 4 else (140 if n == 5 else (95 if n == 6 else 65))
                n_res: dict[str, dict] = {}
                p_unif = np.full(N, 1.0 / float(N), dtype=np.float64)
                is_unif_cache[n] = p_unif

                for delta in delta_map[n]:
                    feas_tol = 1e-6 if delta > 0.0 else (5e-7 if n >= 6 else 1e-7)
                    d_key = f"{delta:.6g}"
                    entry: dict[str, dict] = {}

                    # Build shared seed pool for (n, delta)
                    seeds: list[np.ndarray] = []
                    if p2 is not None and n % 2 == 0:
                        seeds.append(pow_vec(p2, n // 2))
                    if n <= 5:
                        seeds.append(pow_vec(p1, n))
                    if n in is_map:
                        seeds.append(is_map[n].copy())
                        seeds.append(mix_to_target_eps(is_map[n], p_unif, q, n, u1, vt, cc, eval_all, delta, par))
                        if delta > 0.0:
                            seeds.append(mix_to_target_eps(is_map[n], p_unif, q, n, u1, vt, cc, eval_all, 0.7 * delta, par))
                    # Random perturbations & n_2 cosine wave seeds
                    n_rand = 6 if n <= 4 else (4 if n == 5 else (2 if n == 6 else 1))
                    for rk in range(n_rand):
                        if rk % 2 == 0:
                            seeds.append(make_n2_cosine(q, n, rng_f, amp=min(0.95, 0.25 + 6.0 * delta)))
                        else:
                            sr = rng_f.exponential(1.0, size=N)
                            sr /= float(np.sum(sr))
                            seeds.append(mix_to_target_eps(sr, p_unif, q, n, u1, vt, cc, eval_all, delta, par))

                    for o_name, c_key, sign, sense in obj_defs:
                        if q == 5 and o_name == "nu2_max":
                            entry[o_name] = {"val": 0.0, "eps_B0": 0.0, "feasible": True}
                            continue
                        cur_seeds = list(seeds)
                        # Add tensor products of lower-n optimal solutions at the same delta
                        for n1 in range(1, n // 2 + 1):
                            n2 = n - n1
                            k1 = (n1, delta, o_name)
                            k2 = (n2, delta, o_name)
                            if k1 in best_vecs and k2 in best_vecs:
                                cur_seeds.append(prod_vec(best_vecs[k1], best_vecs[k2]))
                        # Also perturb P_2^{*n/2} if even
                        if p2 is not None and n % 2 == 0 and delta > 0.0 and n <= 6:
                            pp2 = pow_vec(p2, n // 2) + 0.03 * rng_f.standard_normal(N)
                            pp2 = np.maximum(pp2, 0.0)
                            pp2 /= float(np.sum(pp2))
                            cur_seeds.append(pp2)
                        # Trim excess seeds cleanly on n=7 for speed
                        if n == 7 and len(cur_seeds) > 4:
                            # Keep IS mix, n1+n2 tensor products, and 1 cosine
                            cur_seeds = cur_seeds[-3:] + [cur_seeds[0]]

                        best_val = 1e300 if sense == "min" else -1e300
                        best_ep = 1e300
                        best_p = None
                        for ps in cur_seeds:
                            val, ep, pf = opt_one(ps, q, n, u1, vt, cc[c_key], sign, delta, par, alm_r, in_it)
                            if ep <= delta + feas_tol:
                                better = (val < best_val) if sense == "min" else (val > best_val)
                                if better:
                                    best_val = val
                                    best_ep = ep
                                    best_p = pf
                        # Fallback: always include uniform (eps=0, feasible for every delta >= 0)
                        if best_p is None:
                            st_u = eval_all(p_unif, q, n, u1, vt, cc, par)
                            map_k = {"mu_min": "bar_mu", "B0_min": "B0_tilde", "nu2_max": "nu_2", "EB1_max": "EB1_tilde"}
                            best_val = st_u[map_k[o_name]]
                            best_ep = st_u["eps_B0"]
                            best_p = p_unif.copy()
                        # Direct feasibility check on raw un-optimized seeds (e.g. exact IS at eps=0!)
                        for ps_raw in cur_seeds:
                            st_r = eval_all(ps_raw, q, n, u1, vt, cc, par)
                            if st_r["eps_B0"] <= delta + feas_tol:
                                map_k = {"mu_min": "bar_mu", "B0_min": "B0_tilde", "nu2_max": "nu_2", "EB1_max": "EB1_tilde"}
                                vr = st_r[map_k[o_name]]
                                better_r = (vr < best_val) if sense == "min" else (vr > best_val)
                                if better_r:
                                    best_val = vr
                                    best_ep = st_r["eps_B0"]
                                    best_p = ps_raw.copy()
                        # Check exact full anatomy of best_p for mu_min / EB1_max
                        best_vecs[(n, delta, o_name)] = best_p
                        entry[o_name] = {
                            "val": best_val,
                            "eps_B0": best_ep,
                            "feasible": bool(best_ep <= delta + feas_tol),
                        }
                        if o_name in ("mu_min", "EB1_max", "nu2_max") and n <= 7:
                            st_b = eval_all(best_p, q, n, u1, vt, cc, par)
                            entry[o_name]["nu_0"] = st_b["nu_0"]
                            entry[o_name]["nu_1"] = st_b["nu_1"]
                            entry[o_name]["nu_2"] = st_b["nu_2"]
                            entry[o_name]["B0_tilde"] = st_b["B0_tilde"]
                            entry[o_name]["EB1_tilde"] = st_b["EB1_tilde"]

                    entry["decoupled_gap"] = entry["B0_min"]["val"] - entry["EB1_max"]["val"]
                    n_res[d_key] = entry
                    print(
                        f"[m81b] C{q}^{n} d={delta:.4g}: mu={entry['mu_min']['val']:.5f} "
                        f"B0m={entry['B0_min']['val']:.5f} nu2M={entry['nu2_max']['val']:.5f} "
                        f"EB1M={entry['EB1_max']['val']:.5f} dgap={entry['decoupled_gap']:.5f}",
                        flush=True,
                    )
                results[str(n)] = n_res
            return results

        deltas_c7_std = [0.0, 1e-4, 5e-4, 1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 3e-2, 5e-2]
        if args.fast_n5:
            n_c7_list = [1, 2, 3, 4, 5]
            dmap_c7 = {1: deltas_c7_std, 2: deltas_c7_std, 3: deltas_c7_std, 4: deltas_c7_std, 5: deltas_c7_std}
            print("[m81b] Running C_7^{1..5} (--fast-n5) 4-curve tensor-invariant Fekete frontier...", flush=True)
        else:
            n_c7_list = [1, 2, 3, 4, 5, 6, 7]
            dmap_c7 = {
                1: deltas_c7_std,
                2: deltas_c7_std,
                3: deltas_c7_std,
                4: deltas_c7_std,
                5: deltas_c7_std,
                6: [0.0, 1e-3, 5e-3, 1e-2, 2e-2, 3e-2],
                7: [5e-3, 1e-2, 2e-2, 3e-2],
            }
            print("[m81b] Running C_7^{1..7} 4-curve tensor-invariant Fekete frontier...", flush=True)
        is_c7 = {1: i3, 2: i10, 3: i33, 4: i108, 5: i367, 6: i1120, 7: i3686}
        front_c7 = run_frontier(7, U1_C7, VT_C7, cc7, n_c7_list, dmap_c7, is_c7, p1_c7, p2_star, 8117)

        deltas_c5 = [0.0, 1e-3, 5e-3, 1e-2, 2e-2, 5e-2]
        dmap_c5 = {2: deltas_c5, 4: deltas_c5}
        is_c5 = {2: i5_2, 4: kf_c5_4}
        print("[m81b] Running C_5^{2,4} Calibration Compass frontier...", flush=True)
        front_c5 = run_frontier(5, U1_C5, VT_C5, cc5, [2, 4], dmap_c5, is_c5, p1_c5, None, 8115)

        # Fekete audit across all shared (n1, n2, delta) pairs
        fek_tol = 2e-4
        fek_viols = []
        for n1 in range(1, 7):
            for n2 in range(n1, 8 - n1):
                ns = n1 + n2
                if str(ns) not in front_c7:
                    continue
                shared_d = set(front_c7[str(n1)].keys()) & set(front_c7[str(n2)].keys()) & set(front_c7[str(ns)].keys())
                for dk in sorted(shared_d):
                    for o_name, sense in [("mu_min", "min"), ("B0_min", "min"), ("nu2_max", "max"), ("EB1_max", "max")]:
                        v1 = front_c7[str(n1)][dk][o_name]["val"]
                        v2 = front_c7[str(n2)][dk][o_name]["val"]
                        vs = front_c7[str(ns)][dk][o_name]["val"]
                        avg = (n1 * v1 + n2 * v2) / float(ns)
                        gap = (vs - avg) if sense == "min" else (avg - vs)
                        if gap > fek_tol:
                            fek_viols.append({"pair": f"{n1}+{n2}->{ns}", "delta": dk, "obj": o_name, "gap": gap})

        # Exponent fits as delta -> 0+
        exponents = {}
        for n_s in ("1", "2", "3", "4", "5", "6"):
            if n_s not in front_c7 or "0" not in front_c7[n_s]:
                continue
            d_list = sorted([float(dk) for dk in front_c7[n_s].keys() if float(dk) > 0.0])
            eb1_v = [front_c7[n_s][f"{d:.6g}"]["EB1_max"]["val"] for d in d_list]
            eb1_0 = front_c7[n_s]["0"]["EB1_max"]["val"]
            b0_v = [front_c7[n_s][f"{d:.6g}"]["B0_min"]["val"] for d in d_list]
            b0_0 = front_c7[n_s]["0"]["B0_min"]["val"]
            nu2_v = [front_c7[n_s][f"{d:.6g}"]["nu2_max"]["val"] for d in d_list]
            exponents[n_s] = {
                "EB1_minus_EB1_0": fit_loglog_exponent(d_list, eb1_v, eb1_0),
                "c0_minus_B0_min": fit_loglog_exponent(d_list, [c0_7 - x for x in b0_v], c0_7 - b0_0),
                "nu2_max": fit_loglog_exponent(d_list, nu2_v, 0.0),
            }

        # Verify C_5 Calibration Compass
        c0_5 = 1.0 - 1.0 / cc5["lam"][0]
        c5_mu0_2 = front_c5["2"]["0"]["mu_min"]["val"]
        c5_eb0_2 = front_c5["2"]["0"]["EB1_max"]["val"]
        c5_mu0_4 = front_c5["4"]["0"]["mu_min"]["val"]
        assert c5_mu0_2 < 1e-6 and abs(c5_eb0_2 - c0_5) < 1e-5
        print(
            f"[m81b] C_5 Compass PASS: c0={c0_5:.6f} | C5^2 mu(0)={c5_mu0_2:.2e} EB1(0)={c5_eb0_2:.6f} | "
            f"C5^4 mu(0)={c5_mu0_4:.2e} | Fekete viols={len(fek_viols)}",
            flush=True,
        )

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "selftest": {"max_fft_err": max_fft_err, "max_fd_err": max_fd_err},
            "constants": {"c0_C7": c0_7, "c1_C7": 1.0 - 1.0 / cc7["lam"][1], "c2_C7": c2_7, "nu2_upper_bound": nu2_bound, "c0_C5": c0_5},
            "thm81_2a_anatomy": anat_rows,
            "power_invariance_drift": {"P2star": p2_drift, "I10": i10_drift},
            "thm81_2b_frontier_c7": front_c7,
            "thm81_2b_frontier_c5_compass": front_c5,
            "fekete_violations": fek_viols,
            "exponents_delta_to_0": exponents,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m81b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
