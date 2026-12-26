#!/usr/bin/env python3
r"""Move 80-A (wick CPU): Exact Two-Sided Wiles Sandwich J_n(beta_0; u_1) <= M_n(s_0) <= J_n(beta_0; s_0),
2-Shell J_n(beta; u_1) Compass & T4-KILL-1 Audit (Thm 80-1a), and Full C_7^8 Spinodal s_cross(8) (Thm 80-1b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  Let beta_0(s_0) := 1 / ln(s_0 / u_1) and M_n(s_0) := beta_0(s_0) * ln(vt_7 / COP_n(s_0)^{1/n}).
  Then for EVERY n >= 1 and s_0 > u_1:
    J_n(beta_0(s_0); u_1) <= M_n(s_0) <= J_n(beta_0(s_0); s_0).

Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
Uses exact O(n) fused product-rule stencil, exact 1-eval closed-form quadratic step for COP_n(s_0),
and OpenMP y_max - 1 pre-filtered Condat simplex projection.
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
OUT_PATH = HERE / "m80a_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
U2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
VT_CBAR7 = 7.0 / VT_C7
VT_G27 = 9.0
U1_G27 = 0.2
INV_PHI = (math.sqrt(5.0) - 1.0) / 2.0
BETA0_0580 = 1.0 / math.log(0.580 / U1_C7)
BETA0_0600 = 1.0 / math.log(0.600 / U1_C7)


def solve_cbar7_lovasz_params() -> tuple[float, float]:
    c = lambda m, k: 2.0 * math.cos(2.0 * math.pi * m * k / 7.0)
    a11, a12 = c(2, 1), c(3, 1)
    a21, a22 = c(2, 2), c(3, 2)
    det = a11 * a22 - a12 * a21
    w2 = (-a22 + a12) / det
    w3 = (-a11 + a21) / det
    lams = [1.0 + w2 * c(2, k) + w3 * c(3, k) for k in range(7)]
    assert abs(min(lams)) < 1e-12 and abs(7.0 / lams[0] - VT_CBAR7) < 1e-12
    return w2, w3


W2_CBAR7, W3_CBAR7 = solve_cbar7_lovasz_params()


def build_exact_p2_star() -> np.ndarray:
    """Canonical C_4-symmetric 21-site pinwheel P_2^* in Q(cos(pi/7)), centered at (0,0)."""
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
    assert abs(float(np.sum(grid)) - 1.0) < 1e-14
    return grid.ravel()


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


C_M80A_SRC = r"""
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
            for (int i = 0; i < N; i++) {
                if (y[i] > lmax) { lmax = y[i]; limax = i; }
            }
            #pragma omp critical
            {
                if (lmax > ymax) { ymax = lmax; imax = limax; }
            }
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

typedef struct {
    int kind; /* 0=C_q^n, 1=Cbar_7^n, 2=CSR(G_27) */
    int q, n, N, par;
    double w2, w3, w2u, w3u, vt;
    const int *ap, *ai;
} Op80;

static void step_1d_gen(const double *src, double *dst, int N, int q, int stride, int kind, double c2, double c3, int par) {
    int blk = stride * q, nblk = N / blk;
    if (kind == 0) {
        if (par && N >= 16807) {
            if (nblk >= 8) {
                #pragma omp parallel for schedule(static)
                for (int b = 0; b < nblk; b++) {
                    int base = b * blk;
                    for (int k = 0; k < q; k++) {
                        int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
                        const double *sc = src + base + k * stride, *sp = src + base + kp * stride, *sm = src + base + km * stride;
                        double *dc = dst + base + k * stride;
                        for (int r = 0; r < stride; r++) dc[r] = sc[r] + c2 * (sp[r] + sm[r]);
                    }
                }
            } else {
                for (int b = 0; b < nblk; b++) {
                    int base = b * blk;
                    for (int k = 0; k < q; k++) {
                        int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
                        const double *sc = src + base + k * stride, *sp = src + base + kp * stride, *sm = src + base + km * stride;
                        double *dc = dst + base + k * stride;
                        #pragma omp parallel for schedule(static)
                        for (int r = 0; r < stride; r++) dc[r] = sc[r] + c2 * (sp[r] + sm[r]);
                    }
                }
            }
        } else {
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int k = 0; k < q; k++) {
                    int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
                    const double *sc = src + base + k * stride, *sp = src + base + kp * stride, *sm = src + base + km * stride;
                    double *dc = dst + base + k * stride;
                    for (int r = 0; r < stride; r++) dc[r] = sc[r] + c2 * (sp[r] + sm[r]);
                }
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int k = 0; k < 7; k++) {
                int c2p = (k + 2) % 7, c2m = (k + 5) % 7, c3p = (k + 3) % 7, c3m = (k + 4) % 7;
                const double *sc = src + base + k * stride;
                const double *s2p = src + base + c2p * stride, *s2m = src + base + c2m * stride;
                const double *s3p = src + base + c3p * stride, *s3m = src + base + c3m * stride;
                double *dc = dst + base + k * stride;
                for (int r = 0; r < stride; r++) dc[r] = sc[r] + c2 * (s2p[r] + s2m[r]) + c3 * (s3p[r] + s3m[r]);
            }
        }
    }
}

static void step_1d_fused_gen(const double *gs, const double *hs, double *gd, double *hd,
                              int N, int q, int stride, int kind, double c2, double c3, int par) {
    int blk = stride * q, nblk = N / blk;
    if (kind == 0) {
        if (par && N >= 16807) {
            if (nblk >= 8) {
                #pragma omp parallel for schedule(static)
                for (int b = 0; b < nblk; b++) {
                    int base = b * blk;
                    for (int k = 0; k < q; k++) {
                        int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
                        const double *gc = gs + base + k * stride, *gp = gs + base + kp * stride, *gm = gs + base + km * stride;
                        const double *hc = hs + base + k * stride, *hp = hs + base + kp * stride, *hm = hs + base + km * stride;
                        double *og = gd + base + k * stride, *oh = hd + base + k * stride;
                        for (int r = 0; r < stride; r++) {
                            double gv = c2 * (gp[r] + gm[r]);
                            og[r] = gc[r] + gv; oh[r] = hc[r] + c2 * (hp[r] + hm[r]) + gv;
                        }
                    }
                }
            } else {
                for (int b = 0; b < nblk; b++) {
                    int base = b * blk;
                    for (int k = 0; k < q; k++) {
                        int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
                        const double *gc = gs + base + k * stride, *gp = gs + base + kp * stride, *gm = gs + base + km * stride;
                        const double *hc = hs + base + k * stride, *hp = hs + base + kp * stride, *hm = hs + base + km * stride;
                        double *og = gd + base + k * stride, *oh = hd + base + k * stride;
                        #pragma omp parallel for schedule(static)
                        for (int r = 0; r < stride; r++) {
                            double gv = c2 * (gp[r] + gm[r]);
                            og[r] = gc[r] + gv; oh[r] = hc[r] + c2 * (hp[r] + hm[r]) + gv;
                        }
                    }
                }
            }
        } else {
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int k = 0; k < q; k++) {
                    int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
                    const double *gc = gs + base + k * stride, *gp = gs + base + kp * stride, *gm = gs + base + km * stride;
                    const double *hc = hs + base + k * stride, *hp = hs + base + kp * stride, *hm = hs + base + km * stride;
                    double *og = gd + base + k * stride, *oh = hd + base + k * stride;
                    for (int r = 0; r < stride; r++) {
                        double gv = c2 * (gp[r] + gm[r]);
                        og[r] = gc[r] + gv; oh[r] = hc[r] + c2 * (hp[r] + hm[r]) + gv;
                    }
                }
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int k = 0; k < 7; k++) {
                int c2p = (k + 2) % 7, c2m = (k + 5) % 7, c3p = (k + 3) % 7, c3m = (k + 4) % 7;
                const double *gc = gs + base + k * stride;
                const double *g2p = gs + base + c2p * stride, *g2m = gs + base + c2m * stride;
                const double *g3p = gs + base + c3p * stride, *g3m = gs + base + c3m * stride;
                const double *hc = hs + base + k * stride;
                const double *h2p = hs + base + c2p * stride, *h2m = hs + base + c2m * stride;
                const double *h3p = hs + base + c3p * stride, *h3m = hs + base + c3m * stride;
                double *og = gd + base + k * stride, *oh = hd + base + k * stride;
                for (int r = 0; r < stride; r++) {
                    double gv = c2 * (g2p[r] + g2m[r]) + c3 * (g3p[r] + g3m[r]);
                    double hv = c2 * (h2p[r] + h2m[r]) + c3 * (h3p[r] + h3m[r]);
                    og[r] = gc[r] + gv; oh[r] = hc[r] + hv + gv;
                }
            }
        }
    }
}

static void apply_gen(const Op80 *op, const double *x, double *y, double *buf, double c2, double c3) {
    if (op->kind == 2) {
        int N = op->N;
        for (int i = 0; i < N; i++) {
            double acc = 0.0;
            for (int e = op->ap[i]; e < op->ap[i + 1]; e++) acc += x[op->ai[e]];
            y[i] = x[i] + c2 * acc;
        }
        return;
    }
    int st = 1; const double *cur = x; double *dst = (op->n % 2 == 1) ? y : buf;
    for (int j = op->n - 1; j >= 0; j--) {
        step_1d_gen(cur, dst, op->N, op->q, st, op->kind, c2, c3, op->par);
        cur = dst; dst = (cur == y) ? buf : y; st *= op->q;
    }
}

static void apply_gen_and_dk_fused(const Op80 *op, const double *x, double *g, double *h, double *b1, double *b2) {
    int N = op->N;
    if (op->kind == 2) {
        for (int i = 0; i < N; i++) {
            double acc = 0.0;
            for (int e = op->ap[i]; e < op->ap[i + 1]; e++) acc += x[op->ai[e]];
            double d = op->w2 * acc; g[i] = x[i] + d; h[i] = d;
        }
        return;
    }
    int n = op->n, q = op->q, st = 1, blk = q, nblk = N / blk;
    double *g0 = (n % 2 == 1) ? g : b1;
    double *h0 = (n % 2 == 1) ? h : b2;
    if (op->kind == 0) {
        if (op->par && N >= 16807 && nblk >= 8) {
            #pragma omp parallel for schedule(static)
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int k = 0; k < q; k++) {
                    int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
                    double gv = op->w2 * (x[base + kp] + x[base + km]);
                    g0[base + k] = x[base + k] + gv; h0[base + k] = gv;
                }
            }
        } else {
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int k = 0; k < q; k++) {
                    int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
                    double gv = op->w2 * (x[base + kp] + x[base + km]);
                    g0[base + k] = x[base + k] + gv; h0[base + k] = gv;
                }
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int k = 0; k < 7; k++) {
                int c2p = (k + 2) % 7, c2m = (k + 5) % 7, c3p = (k + 3) % 7, c3m = (k + 4) % 7;
                double gv = op->w2 * (x[base + c2p] + x[base + c2m]) + op->w3 * (x[base + c3p] + x[base + c3m]);
                g0[base + k] = x[base + k] + gv; h0[base + k] = gv;
            }
        }
    }
    const double *gc = g0, *hc = h0;
    double *gd = (gc == g) ? b1 : g, *hd = (hc == h) ? b2 : h;
    st *= q;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_fused_gen(gc, hc, gd, hd, N, q, st, op->kind, op->w2, op->w3, op->par);
        gc = gd; hc = hd;
        gd = (gc == g) ? b1 : g; hd = (hc == h) ? b2 : h;
        st *= q;
    }
}

static double eval_J_gen(const Op80 *op, const double *p, double beta,
                         double *grad, double *gs, double *hs, double *gu, double *b1, double *b2,
                         double *out_bm, double *out_eps, double *out_fs, double *out_fu) {
    int N = op->N, neff = (op->kind == 2) ? 1 : op->n;
    apply_gen_and_dk_fused(op, p, gs, hs, b1, b2);
    apply_gen(op, p, gu, b1, op->w2u, op->w3u);
    double fs = 0.0, ph = 0.0, fu = 0.0;
    #pragma omp parallel for reduction(+:fs,ph,fu) schedule(static) if(op->par && N >= 16807)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; fu += p[i] * gu[i]; }
    double nf = (double)neff * fs;
    double bm = (nf > 1e-30) ? (ph / nf) : 0.0;
    double eps_b0 = (fu > 1e-300) ? (((double)neff * log(op->vt) + log(fu)) / (double)neff) : 0.0;
    double J = bm + beta * eps_b0;
    double c1 = (nf > 1e-30) ? (2.0 / nf) : 0.0;
    double nbm = (double)neff * bm;
    double c2 = (fu > 1e-300) ? (2.0 * beta / ((double)neff * fu)) : 0.0;
    #pragma omp parallel for schedule(static) if(op->par && N >= 16807)
    for (int i = 0; i < N; i++) grad[i] = c1 * (hs[i] - nbm * gs[i]) + c2 * gu[i];
    *out_bm = bm; *out_eps = eps_b0; *out_fs = fs; *out_fu = fu;
    return J;
}

void m80a_eval_J_grad(int kind, int q, int n, double w2, double w3, double w2u, double w3u, double vt,
                      double beta, const int *ap, const int *ai, const double *p, double *out_sc, double *out_grad) {
    int N = (kind == 2) ? 27 : 1; if (kind != 2) for (int j = 0; j < n; j++) N *= q;
    Op80 op = {kind, q, n, N, 0, w2, w3, w2u, w3u, vt, ap, ai};
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *gu = (double *)malloc((size_t)N * sizeof(double)), *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0;
    out_sc[0] = eval_J_gen(&op, p, beta, out_grad, gs, hs, gu, b1, b2, &bm, &ep, &fs, &fu);
    out_sc[1] = bm; out_sc[2] = ep; out_sc[3] = fs; out_sc[4] = fu;
    free(gs); free(hs); free(gu); free(b1); free(b2);
}

void m80a_minimize_J(int kind, int q, int n, double w2, double w3, double w2u, double w3u, double vt,
                     double beta, int par, const int *ap, const int *ai, double *p,
                     int max_iters, double tol, double *out_st /* [7]: J, bm, eps, fs, fu, kkt, iters */) {
    int N = (kind == 2) ? 27 : 1; if (kind != 2) for (int j = 0; j < n; j++) N *= q;
    Op80 op = {kind, q, n, N, par, w2, w3, w2u, w3u, vt, ap, ai};
    double *grad = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double)), *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double)), *y = (double *)malloc((size_t)N * sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *gu = (double *)malloc((size_t)N * sizeof(double)), *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double)), *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0;
    double J = eval_J_gen(&op, p, beta, grad, gs, hs, gu, b1, b2, &bm, &ep, &fs, &fu);
    double hist[8]; for (int k = 0; k < 8; k++) hist[k] = J;
    double alpha = 0.02 / (beta + 1.0); if (alpha < 1e-5) alpha = 1e-5;
    double kkt = 1e30; int it = 0;
    for (it = 0; it < max_iters; it++) {
        double pg = 0.0;
        #pragma omp parallel for reduction(+:pg) schedule(static) if(par && N >= 16807)
        for (int i = 0; i < N; i++) pg += p[i] * grad[i];
        double rk = -1e30, rs = 0.0;
        #pragma omp parallel for reduction(max:rk,rs) schedule(static) if(par && N >= 16807)
        for (int i = 0; i < N; i++) {
            double di = pg - grad[i]; if (di > rk) rk = di; if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        kkt = (rk > rs) ? rk : rs;
        if (kkt <= tol) break;
        double J_ref = hist[0]; for (int k = 1; k < 8; k++) if (hist[k] > J_ref) J_ref = hist[k];
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 16; bt++) {
            #pragma omp parallel for schedule(static) if(par && N >= 16807)
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
            proj_simplex(N, y, pt, sv, svt, scand, par);
            double gd = 0.0;
            #pragma omp parallel for reduction(+:gd) schedule(static) if(par && N >= 16807)
            for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
            double bmt = 0.0, ept = 0.0, fst = 0.0, fut = 0.0;
            double Jt = eval_J_gen(&op, pt, beta, gt, gs, hs, gu, b1, b2, &bmt, &ept, &fst, &fut);
            if (Jt <= J_ref + 1e-4 * gd || Jt < J - 1e-15) {
                if (par && N >= 117649) {
                    #pragma omp parallel for schedule(static)
                    for (int i = 0; i < N; i++) { pp[i] = p[i]; gp[i] = grad[i]; p[i] = pt[i]; grad[i] = gt[i]; }
                } else {
                    memcpy(pp, p, (size_t)N * sizeof(double)); memcpy(gp, grad, (size_t)N * sizeof(double));
                    memcpy(p, pt, (size_t)N * sizeof(double)); memcpy(grad, gt, (size_t)N * sizeof(double));
                }
                J = Jt; bm = bmt; ep = ept; fs = fst; fu = fut; hist[(it + 1) & 7] = J;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && N >= 16807)
                for (int i = 0; i < N; i++) {
                    double si = p[i] - pp[i], yi = grad[i] - gp[i];
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) {
                    alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy);
                    if (alpha > 1e3) alpha = 1e3; if (alpha < 1e-9) alpha = 1e-9;
                } else alpha = fmin(1e3, a_try * 1.5);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }
    J = eval_J_gen(&op, p, beta, grad, gs, hs, gu, b1, b2, &bm, &ep, &fs, &fu);
    double pg = 0.0; for (int i = 0; i < N; i++) pg += p[i] * grad[i];
    double rk = -1e30, rs = 0.0;
    for (int i = 0; i < N; i++) {
        double di = pg - grad[i]; if (di > rk) rk = di; if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
    }
    kkt = (rk > rs) ? rk : rs;
    out_st[0] = J; out_st[1] = bm; out_st[2] = ep; out_st[3] = fs; out_st[4] = fu; out_st[5] = kkt; out_st[6] = (double)it;
    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(gu); free(b1); free(b2); free(sv); free(svt); free(scand);
}

/* Fast exact 1-eval closed-form quadratic solver for COP_n(s0): min_{p in Delta} p^T K_{s0}^{ox n} p */
void m80a_apply_K_dense(int q, int n, double s0, int par, const double *x, double *y) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    Op80 op = {0, q, n, N, par, s0, s0, s0, s0, 1.0, NULL, NULL};
    double *buf = (double *)malloc((size_t)N * sizeof(double));
    apply_gen(&op, x, y, buf, s0, s0);
    free(buf);
}

void m80a_minimize_cop_dense(int q, int n, double s0, int par, double *p, int max_iters, double tol,
                             double *out_st /* [6]: m, bm, kkt, iters, m_eff, iso_cnt */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    Op80 op = {0, q, n, N, par, s0, s0, s0, s0, 1.0, NULL, NULL};
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *gd = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
    double *d = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    apply_gen(&op, p, g, b1, s0, s0);
    double f = 0.0;
    #pragma omp parallel for reduction(+:f) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) f += p[i] * g[i];

    double alpha = 2.0, kkt = 1e30; int it = 0;
    for (it = 0; it < max_iters; it++) {
        double pg = f;
        double rk = -1e30, rs = 0.0;
        #pragma omp parallel for reduction(max:rk,rs) schedule(static) if(par && N >= 16807)
        for (int i = 0; i < N; i++) {
            double di = 2.0 * (pg - g[i]);
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        kkt = (rk > rs) ? rk : rs;
        if (kkt <= tol) break;
        #pragma omp parallel for schedule(static) if(par && N >= 16807)
        for (int i = 0; i < N; i++) pt[i] = p[i] - 2.0 * alpha * g[i];
        proj_simplex(N, pt, d, sv, svt, scand, par);
        double dg = 0.0;
        #pragma omp parallel for reduction(+:dg) schedule(static) if(par && N >= 16807)
        for (int i = 0; i < N; i++) { double dv = d[i] - p[i]; d[i] = dv; dg += dv * g[i]; }
        if (dg >= -1e-16) { alpha *= 0.5; if (alpha < 1e-10) break; continue; }
        apply_gen(&op, d, gd, b1, s0, s0);
        double dgd = 0.0;
        #pragma omp parallel for reduction(+:dgd) schedule(static) if(par && N >= 16807)
        for (int i = 0; i < N; i++) dgd += d[i] * gd[i];
        double t = (dgd > 1e-30) ? (-dg / dgd) : 1.0;
        if (t > 1.0) t = 1.0;
        if (t < 0.0) t = 0.0;
        double fn = 0.0;
        #pragma omp parallel for reduction(+:fn) schedule(static) if(par && N >= 16807)
        for (int i = 0; i < N; i++) { p[i] += t * d[i]; g[i] += t * gd[i]; fn += p[i] * g[i]; }
        double df = f - fn; f = fn;
        if (t > 0.99) alpha = fmin(50.0, alpha * 1.6);
        else if (t < 0.25) alpha = fmax(1e-8, alpha * 0.5);
        else alpha = fmax(1e-8, fmin(50.0, alpha * (0.8 + 0.4 * t)));
        if (df < 1e-15 && it > 15 && kkt < 1e-6) break;
    }

    double *h = gd;
    apply_gen_and_dk_fused(&op, p, g, h, b1, d);
    double fs = 0.0, ph = 0.0, l2 = 0.0;
    #pragma omp parallel for reduction(+:fs,ph,l2) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) { fs += p[i] * g[i]; ph += p[i] * h[i]; l2 += p[i] * p[i]; }
    double m_eff = (l2 > 1e-30) ? (1.0 / l2) : 0.0;
    double p_thr = (m_eff > 0.0) ? (0.5 / m_eff) : 1.0;
    int64_t iso_cnt = 0;
    #pragma omp parallel for reduction(+:iso_cnt) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) {
        if (p[i] > p_thr && g[i] > 0.0 && (p[i] / g[i]) > 0.90) iso_cnt++;
    }
    double bm = (fs > 1e-30) ? (ph / ((double)n * fs)) : 0.0;
    double rk = -1e30, rs = 0.0;
    #pragma omp parallel for reduction(max:rk,rs) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) {
        double di = 2.0 * (fs - g[i]); if (di > rk) rk = di; if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
    }
    out_st[0] = fs; out_st[1] = bm; out_st[2] = (rk > rs) ? rk : rs;
    out_st[3] = (double)it; out_st[4] = m_eff; out_st[5] = (double)iso_cnt;
    free(g); free(gd); free(pt); free(d); free(b1); free(sv); free(svt); free(scand);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m80a_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m80a_engine.c"
    so_path = tmp_dir / "m80a_engine.so"
    c_path.write_text(C_M80A_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)], check=True)
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    lib._tmp_dir = tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    lib.m80a_eval_J_grad.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ip, ip, dp, dp, dp]
    lib.m80a_minimize_J.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, ip, ip, dp, ctypes.c_int, ctypes.c_double, dp]
    lib.m80a_apply_K_dense.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp, dp]
    lib.m80a_minimize_cop_dense.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp, ctypes.c_int, ctypes.c_double, dp]
    return lib


def build_g27_csr() -> tuple[np.ndarray, np.ndarray]:
    _, adj = cs.build_g27()
    ptr = [0]; idx = []
    for i in range(27):
        for j in range(27):
            if adj[i, j]: idx.append(j)
        ptr.append(len(idx))
    assert all(ptr[i + 1] - ptr[i] == 10 for i in range(27))
    return np.array(ptr, dtype=np.int32), np.array(idx, dtype=np.int32)


def load_txt_pts(path: Path) -> np.ndarray:
    return np.ascontiguousarray(
        [[int(x) for x in ln.split()] for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.strip().startswith("#")],
        dtype=np.int64,
    )


def make_indicator(pts: np.ndarray | list[tuple[int, ...]], q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=np.float64)
    for pt in pts:
        ix = 0
        for c in pt: ix = ix * q + int(c)
        p[ix] = 1.0
    p /= float(np.sum(p))
    return p


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    na, nb = len(a), len(b)
    out = np.empty(na * nb, dtype=np.float64)
    for i in range(na): out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def two_shell_J_u1_py(p: np.ndarray, q: int, n: int, u1: float, vt: float, beta: float) -> float:
    """Exact 2-shell (B_0 cup B_1) Fourier formula for J_n(beta; u_1; p)."""
    N = q ** n
    ph = np.fft.fftn(p.reshape((q,) * n))
    pw = (ph.real * ph.real + ph.imag * ph.imag).ravel()
    half = q // 2
    lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)]
    lam0 = lam[0]
    mu1 = [1.0 - 1.0 / lam[m] if m not in (half, q - half) else 0.0 for m in range(q)]
    c0 = 2.0 * u1 / (1.0 + 2.0 * u1)
    w0 = 0.0; b0_num = 0.0; eb1 = 0.0
    for idx in range(1, N):
        t = idx; hc = 0; prod_w = 1.0; sum_mu = 0.0; prod_non = 1.0
        for _ in range(n):
            m = t % q; t //= q
            if m == half or m == q - half: hc += 1
            else:
                r = lam[m] / lam0
                prod_w *= r; prod_non *= r; sum_mu += mu1[m]
        if hc == 0:
            t_w = float(pw[idx]) * prod_w
            w0 += t_w; b0_num += t_w * (sum_mu / float(n))
        elif hc == 1:
            eb1 += float(pw[idx]) * prod_non
    eb1 /= (float(n) * lam0)
    bm = (c0 + b0_num - eb1) / (1.0 + w0)
    return bm + (beta / float(n)) * math.log(1.0 + w0)


def gibbs_pair_identity_check(p: np.ndarray, q: int, n: int, s0: float, lib: ctypes.CDLL) -> dict:
    """Verify exact Gibbs-pair entropy identity on small n: H(X,Y) = ln Z - 2 sum q_X ln p + n bm ln(1/s0)."""
    dp = ctypes.POINTER(ctypes.c_double)
    N = q ** n
    g = np.zeros(N, dtype=np.float64)
    lib.m80a_apply_K_dense(q, n, s0, 0, np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), g.ctypes.data_as(dp))
    Z = float(np.sum(p * g))
    qx = p * g / Z
    nz = p > 1e-30
    H_p = float(-np.sum(p[nz] * np.log(p[nz])))
    nzq = qx > 1e-30
    H_qx = float(-np.sum(qx[nzq] * np.log(qx[nzq])))
    dkl = float(np.sum(qx[nzq] * np.log(qx[nzq] / np.maximum(p[nzq], 1e-300))))
    # Direct adjacent-pair H(X,Y) and mean Hamming distance for n <= 3
    err = None; bm = None
    if N <= 343:
        hxy = 0.0; edh = 0.0; qs = 0.0
        def coords(ix):
            out = [0] * n; t = ix
            for j in range(n - 1, -1, -1): out[j] = t % q; t //= q
            return out
        cs_list = [coords(i) for i in range(N)]
        for i in range(N):
            if p[i] <= 1e-30: continue
            ci = cs_list[i]
            for j in range(N):
                if p[j] <= 1e-30: continue
                cj = cs_list[j]; h = 0; ok = True
                for k in range(n):
                    d = abs(ci[k] - cj[k])
                    if d > q - d: d = q - d
                    if d > 1: ok = False; break
                    h += d
                if ok:
                    qv = p[i] * p[j] * (s0 ** h) / Z
                    if qv > 1e-300:
                        hxy -= qv * math.log(qv)
                        edh += qv * float(h)
                        qs += qv
        bm = edh / float(n)
        rhs = math.log(Z) - 2.0 * float(np.sum(qx[nzq] * np.log(np.maximum(p[nzq], 1e-300)))) + edh * math.log(1.0 / s0)
        err = abs(hxy - rhs)
        assert abs(qs - 1.0) < 1e-12
    # Exact algebraic KKT R_Gibbs/n = (H(qx) + 2 DKL(qx||p) - ln(1/Z)) / n
    r_gibbs_n = (H_qx + 2.0 * dkl + math.log(Z)) / float(n)
    return {
        "ln_Rmax": -math.log(Z) / float(n),
        "H_p_n": H_p / float(n),
        "H_qx_n": H_qx / float(n),
        "DKL_n": dkl / float(n),
        "R_gibbs_n": r_gibbs_n,
        "bm": bm,
        "pair_id_err": err,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m80a] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    null_i = ctypes.cast(0, ip)
    ap_g, ai_g = build_g27_csr()
    p2_ex = build_exact_p2_star()

    try:
        # 1. Self-tests: central FD + exact 2-shell identity + Gibbs pair identity + C_5^2 control
        rng = np.random.default_rng(80001)
        fd_errs = {}
        sh2_errs = {}
        for n in (2, 3):
            N = 7 ** n
            pt = np.ascontiguousarray(rng.random(N) + 0.1, dtype=np.float64); pt /= pt.sum()
            dv = rng.standard_normal(N); dv -= dv.mean(); dv /= math.sqrt(float(np.sum(dv * dv)))
            sc = np.zeros(5, dtype=np.float64); gr = np.zeros(N, dtype=np.float64)
            lib.m80a_eval_J_grad(0, 7, n, U1_C7, 0.0, U1_C7, 0.0, VT_C7, 10.0, null_i, null_i, pt.ctypes.data_as(dp), sc.ctypes.data_as(dp), gr.ctypes.data_as(dp))
            sh2 = two_shell_J_u1_py(pt, 7, n, U1_C7, VT_C7, 10.0)
            sh2_errs[f"C7_{n}"] = abs(sc[0] - sh2)
            assert sh2_errs[f"C7_{n}"] < 1e-13
            an = float(np.sum(gr * dv)); ep = 1e-7
            sc1 = np.zeros(5, dtype=np.float64); sc2 = np.zeros(5, dtype=np.float64); gt = np.zeros(N, dtype=np.float64)
            lib.m80a_eval_J_grad(0, 7, n, U1_C7, 0.0, U1_C7, 0.0, VT_C7, 10.0, null_i, null_i, np.ascontiguousarray(pt + ep * dv).ctypes.data_as(dp), sc1.ctypes.data_as(dp), gt.ctypes.data_as(dp))
            lib.m80a_eval_J_grad(0, 7, n, U1_C7, 0.0, U1_C7, 0.0, VT_C7, 10.0, null_i, null_i, np.ascontiguousarray(pt - ep * dv).ctypes.data_as(dp), sc2.ctypes.data_as(dp), gt.ctypes.data_as(dp))
            fd = (sc1[0] - sc2[0]) / (2.0 * ep)
            fd_errs[f"C7_{n}"] = abs(an - fd) / max(1e-12, abs(fd))
            assert fd_errs[f"C7_{n}"] < 1e-7

        i5_2 = make_indicator([(t, (2 * t) % 5) for t in range(5)], 5, 2)
        g_c5 = gibbs_pair_identity_check(i5_2, 5, 2, 0.650, lib)
        g_c7 = gibbs_pair_identity_check(p2_ex, 7, 2, 0.580, lib)
        assert g_c5["pair_id_err"] < 1e-13 and g_c7["pair_id_err"] < 1e-13
        st_c5 = np.zeros(7, dtype=np.float64)
        lib.m80a_minimize_J(0, 5, 2, U1_C5, 0.0, U1_C5, 0.0, VT_C5, 10.0, 0, null_i, null_i, i5_2.copy().ctypes.data_as(dp), 200, 1e-12, st_c5.ctypes.data_as(dp))
        assert abs(st_c5[0]) <= 1e-13
        # Quick two-sided sandwich selftest on C_7^2 @ s_0 = 0.580
        pc2 = p2_ex.copy(); stc2 = np.zeros(6, dtype=np.float64)
        lib.m80a_minimize_cop_dense(7, 2, 0.580, 0, pc2.ctypes.data_as(dp), 400, 1e-11, stc2.ctypes.data_as(dp))
        M2 = BETA0_0580 * math.log(VT_C7 / (stc2[0] ** -0.5))
        pj_lo = p2_ex.copy(); sj_lo = np.zeros(7, dtype=np.float64)
        lib.m80a_minimize_J(0, 7, 2, U1_C7, 0.0, U1_C7, 0.0, VT_C7, BETA0_0580, 0, null_i, null_i, pj_lo.ctypes.data_as(dp), 500, 1e-11, sj_lo.ctypes.data_as(dp))
        pj_hi = p2_ex.copy(); sj_hi = np.zeros(7, dtype=np.float64)
        lib.m80a_minimize_J(0, 7, 2, 0.580, 0.0, U1_C7, 0.0, VT_C7, BETA0_0580, 0, null_i, null_i, pj_hi.ctypes.data_as(dp), 500, 1e-11, sj_hi.ctypes.data_as(dp))
        assert sj_lo[0] - 1e-5 <= M2 <= sj_hi[0] + 1e-5
        print(f"[m80a] Self-test PASS: fd={fd_errs} sh2={sh2_errs} gibbs=({g_c5['pair_id_err']:.2e},{g_c7['pair_id_err']:.2e}) C5={st_c5[0]:.2e} sand2=[{sj_lo[0]:.5f},{M2:.5f},{sj_hi[0]:.5f}]", flush=True)
        if args.selftest:
            print("[m80a] --selftest complete!", flush=True)
            return

        def min_J(kind, q, n, w2, w3, w2u, w3u, vt, beta, p_init, max_it=800, tol=1e-9, par=0):
            p = np.ascontiguousarray(np.maximum(p_init.copy(), 0.0), dtype=np.float64)
            p /= float(np.sum(p))
            st = np.zeros(7, dtype=np.float64)
            ap = ap_g.ctypes.data_as(ip) if kind == 2 else null_i
            ai = ai_g.ctypes.data_as(ip) if kind == 2 else null_i
            lib.m80a_minimize_J(kind, q, n, w2, w3, w2u, w3u, vt, beta, par, ap, ai, p.ctypes.data_as(dp), max_it, tol, st.ctypes.data_as(dp))
            return p, st

        def min_cop(q, n, s0, p_init, max_it=400, tol=1e-9, par=0):
            p = np.ascontiguousarray(np.maximum(p_init.copy(), 0.0), dtype=np.float64)
            p /= float(np.sum(p))
            st = np.zeros(6, dtype=np.float64)
            lib.m80a_minimize_cop_dense(q, n, s0, par, p.ctypes.data_as(dp), max_it, tol, st.ctypes.data_as(dp))
            return p, st

        # 2. Calibration Compass for J_n(beta; u_1)
        c5_kf = [tuple(int(x) for x in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
        c5_asym = [(t, (2 * t) % 5, u, (2 * u + [0, 0, 1, 3, 2][t]) % 5) for t in range(5) for u in range(5)]
        controls = {}
        for nm, pts, n in [("C5_2_I5", [(t, (2 * t) % 5) for t in range(5)], 2), ("C5_4_KF_chiral", c5_kf, 4), ("C5_4_Asym_M25", c5_asym, 4)]:
            pi = make_indicator(pts, 5, n)
            vals = {}
            for beta in (1.0, 10.0, 100.0):
                _, st = min_J(0, 5, n, U1_C5, 0.0, U1_C5, 0.0, VT_C5, beta, pi, 300, 1e-12, 0)
                vals[str(beta)] = float(st[0])
            controls[nm] = vals
        for nm, kind, q, n, w2, w3, vt in [
            ("Cbar7_2", 1, 7, 2, W2_CBAR7, W3_CBAR7, VT_CBAR7),
            ("G27", 2, 27, 1, U1_G27, 0.0, VT_G27),
        ]:
            N = 27 if kind == 2 else q ** n
            vals = {}
            for beta in (1.0, 5.0, 25.0):
                best_j = 1e30
                for s in range(6):
                    rp = rng.random(N) ** (1 + s % 3)
                    _, st = min_J(kind, q, n, w2, w3, w2, w3, vt, beta, rp, 800, 1e-10, 0)
                    if st[0] < best_j: best_j = float(st[0])
                vals[str(beta)] = best_j
            controls[nm] = vals
        print(f"[80-A1 CTRL] {controls}", flush=True)

        # 3. T4-KILL-1 Random-Subset Immunity at exact s = u_1 (beta = 10.0)
        rand_imm = {}
        for n in (3, 4, 5):
            N = 7 ** n
            M = int(math.ceil(VT_C7 ** n))
            js, bms, epss = [], [], []
            for trial in range(10):
                idx = rng.choice(N, size=M, replace=False)
                pr = np.zeros(N, dtype=np.float64); pr[idx] = 1.0 / float(M)
                sc = np.zeros(5, dtype=np.float64); gr = np.zeros(N, dtype=np.float64)
                lib.m80a_eval_J_grad(0, 7, n, U1_C7, 0.0, U1_C7, 0.0, VT_C7, 10.0, null_i, null_i, pr.ctypes.data_as(dp), sc.ctypes.data_as(dp), gr.ctypes.data_as(dp))
                js.append(float(sc[0])); bms.append(float(sc[1])); epss.append(float(sc[2]))
            rand_imm[f"n{n}"] = {"M": M, "min_J": min(js), "mean_J": float(np.mean(js)), "min_bm_u1": min(bms), "max_eps_B0": max(epss)}
            print(f"[80-A1 T4-KILL-1] C7^{n} (M={M}): min_J={min(js):.4f} mean_J={np.mean(js):.4f} min_bm={min(bms):.4f}", flush=True)

        # 4. Full J_n(beta; u_1) sweep across C_7^{1..7}
        is_pts = {
            2: np.array([(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], dtype=np.int64),
            3: load_txt_pts(SEED_D3),
            4: load_txt_pts(SEED_D4),
            5: load_txt_pts(SEED_D5),
            6: np.array(json.loads(SEED_D6.read_text(encoding="utf-8"))["points"], dtype=np.int64),
            7: load_txt_pts(SEED_D7),
        }
        p_is = {n: make_indicator(is_pts[n], 7, n) for n in range(2, 8)}
        p_is_sm = {n: 0.9999 * p_is[n] + 0.0001 / float(7 ** n) for n in range(2, 8)}
        p2_sq = prod_vec(p2_ex, p2_ex)
        p2_cube = prod_vec(p2_sq, p2_ex)
        p2_pow4 = prod_vec(p2_sq, p2_sq)
        p1_star = np.array([1.0 + 2.0 * U1_C7, 0.0, 2.0 * U1_C7 * math.cos(2.0 * math.pi / 7.0) + 1.0, 0.0, 0.0, 2.0 * U1_C7 * math.cos(2.0 * math.pi / 7.0) + 1.0, 0.0])
        p1_star = np.full(7, 1.0 / 7.0, dtype=np.float64)
        p1_star, _ = min_J(0, 7, 1, U1_C7, 0.0, U1_C7, 0.0, VT_C7, 100.0, p1_star, 400, 1e-12, 0)
        p_p2_p1 = prod_vec(p2_ex, p1_star)
        p_p2sq_p1 = prod_vec(p2_sq, p1_star)
        p_p2cube_p1 = prod_vec(p2_cube, p1_star)

        betas = [1.0, 2.0, 5.0, 10.0, BETA0_0600, BETA0_0580, 25.0, 50.0, 100.0]
        j_u1_table: dict[str, list[dict]] = {f"n{n}": [] for n in range(1, 8)}
        best_vecs: dict[tuple[int, float], np.ndarray] = {}
        for beta in betas:
            for n in range(1, 8):
                par = 1 if n >= 5 else 0
                max_it = 400 if n >= 6 else 700
                tol = 1e-7 if n == 7 else (1e-8 if n >= 5 else 1e-10)
                seeds = []
                if n == 1:
                    seeds = [("unif", np.full(7, 1.0 / 7.0)), ("p1", p1_star), ("pair", np.array([1, 0, 0, 1, 0, 0, 0], dtype=np.float64) / 2.0)]
                elif n == 2:
                    seeds = [("I_10", p_is_sm[2]), ("p2_ex", p2_ex), ("p1sq", prod_vec(p1_star, p1_star))]
                    for k in range(4):
                        rp = rng.random(49) ** 2; seeds.append((f"r{k}", rp))
                elif n == 3:
                    seeds = [("I_33", p_is_sm[3]), ("p2_p1", p_p2_p1), ("prod_1x2", prod_vec(best_vecs[(1, beta)], best_vecs[(2, beta)]))]
                    for k in range(2):
                        rp = rng.random(343) ** 2; seeds.append((f"r{k}", rp))
                elif n == 4:
                    seeds = [("I_108", p_is_sm[4]), ("p2sq", p2_sq), ("prod_2x2", prod_vec(best_vecs[(2, beta)], best_vecs[(2, beta)])), ("prod_1x3", prod_vec(best_vecs[(1, beta)], best_vecs[(3, beta)]))]
                elif n == 5:
                    seeds = [("I_367", p_is_sm[5]), ("p2sq_p1", p_p2sq_p1), ("prod_2x3", prod_vec(best_vecs[(2, beta)], best_vecs[(3, beta)])), ("prod_1x4", prod_vec(best_vecs[(1, beta)], best_vecs[(4, beta)]))]
                elif n == 6:
                    seeds = [("I_1120", p_is_sm[6]), ("p2cube", p2_cube), ("prod_2x4", prod_vec(best_vecs[(2, beta)], best_vecs[(4, beta)])), ("prod_3x3", prod_vec(best_vecs[(3, beta)], best_vecs[(3, beta)]))]
                else:
                    seeds = [("I_3686", p_is_sm[7]), ("p2cube_p1", p_p2cube_p1), ("prod_2x5", prod_vec(best_vecs[(2, beta)], best_vecs[(5, beta)])), ("prod_3x4", prod_vec(best_vecs[(3, beta)], best_vecs[(4, beta)]))]
                if j_u1_table[f"n{n}"]:
                    # warm start from previous beta
                    prev_b = betas[len(j_u1_table[f"n{n}"]) - 1]
                    if (n, prev_b) in best_vecs:
                        seeds.append(("warm", best_vecs[(n, prev_b)]))
                best_st = None; best_p = None; best_src = ""
                for sname, sp in seeds:
                    pc, st = min_J(0, 7, n, U1_C7, 0.0, U1_C7, 0.0, VT_C7, beta, sp, max_it, tol, par)
                    if best_st is None or st[0] < best_st[0]:
                        best_st = st.copy(); best_p = pc.copy(); best_src = sname
                assert best_st is not None and best_p is not None
                best_vecs[(n, beta)] = best_p
                j_u1_table[f"n{n}"].append({
                    "beta": beta, "J_u1": float(best_st[0]), "bm_u1": float(best_st[1]),
                    "eps_B0": float(best_st[2]), "kkt": float(best_st[5]), "src": best_src,
                })
            if beta in (1.0, 5.0, 10.0, BETA0_0600, BETA0_0580, 100.0):
                row_s = " ".join(f"n{n}:{j_u1_table[f'n{n}'][-1]['J_u1']:.5f}" for n in range(1, 8))
                print(f"[80-A1 J_u1] b={beta:6.2f} | {row_s}", flush=True)

        # 5. Exact Two-Sided Sandwich Verification & Gibbs-Pair Identity (n=1..7, s0 in {0.580, 0.600})
        sandwich = []
        sand_viols = 0
        gibbs_rows = {}
        for s0, b0 in [(0.580, BETA0_0580), (0.600, BETA0_0600)]:
            best_cop_vecs: dict[int, np.ndarray] = {}
            for n in range(1, 8):
                par = 1 if n >= 5 else 0
                max_it = 300 if n >= 6 else 500
                tol = 1e-7 if n == 7 else (1e-8 if n >= 5 else 1e-10)
                c_seeds = [("unif", np.full(7 ** n, 1.0 / (7 ** n)))]
                if n >= 2: c_seeds.append(("IS", p_is_sm[n]))
                if n == 2: c_seeds.append(("p2_ex", p2_ex))
                if n == 3: c_seeds += [("p2_p1", p_p2_p1), ("prod_1x2", prod_vec(best_cop_vecs[1], best_cop_vecs[2]))]
                if n == 4: c_seeds += [("p2sq", p2_sq), ("prod_2x2", prod_vec(best_cop_vecs[2], best_cop_vecs[2]))]
                if n == 5: c_seeds += [("p2sq_p1", p_p2sq_p1), ("prod_2x3", prod_vec(best_cop_vecs[2], best_cop_vecs[3]))]
                if n == 6: c_seeds += [("p2cube", p2_cube), ("prod_2x4", prod_vec(best_cop_vecs[2], best_cop_vecs[4]))]
                if n == 7: c_seeds += [("p2cube_p1", p_p2cube_p1), ("prod_2x5", prod_vec(best_cop_vecs[2], best_cop_vecs[5]))]
                c_seeds.append(("j_u1_opt", best_vecs[(n, b0)]))
                best_cp = None; best_cst = None; best_csrc = ""
                for sname, sp in c_seeds:
                    pc, st = min_cop(7, n, s0, sp, max_it, tol, par)
                    if best_cst is None or st[0] < best_cst[0]:
                        best_cst = st.copy(); best_cp = pc.copy(); best_csrc = sname
                assert best_cst is not None and best_cp is not None
                best_cop_vecs[n] = best_cp
                R_max = float(best_cst[0]) ** (-1.0 / float(n))
                M_mid = b0 * math.log(VT_C7 / R_max)
                # J_n(b0; u_1) from table
                j_lo = next(r["J_u1"] for r in j_u1_table[f"n{n}"] if abs(r["beta"] - b0) < 1e-9)
                # J_n(b0; s0) starting from best_cop_vec and IS and best_vecs
                hi_seeds = [("cop_opt", best_cp), ("j_u1_opt", best_vecs[(n, b0)])]
                if n >= 2: hi_seeds.append(("IS", p_is_sm[n]))
                best_hi = 1e30; best_hi_src = ""
                for sname, sp in hi_seeds:
                    _, sth = min_J(0, 7, n, s0, 0.0, U1_C7, 0.0, VT_C7, b0, sp, max_it, tol, par)
                    if sth[0] < best_hi: best_hi = float(sth[0]); best_hi_src = sname
                ok = (j_lo - 1e-4 <= M_mid <= best_hi + 1e-4)
                if not ok: sand_viols += 1
                sandwich.append({
                    "s0": s0, "beta0": b0, "n": n,
                    "J_lo_u1": j_lo, "M_mid_cop": M_mid, "J_hi_s0": best_hi,
                    "R_max": R_max, "bm_cop": float(best_cst[1]), "m_eff": float(best_cst[4]),
                    "cop_src": best_csrc, "hi_src": best_hi_src, "ok": ok,
                })
                if s0 == 0.580 and n <= 5:
                    gibbs_rows[f"n{n}"] = gibbs_pair_identity_check(best_cp, 7, n, s0, lib)
                print(f"[80-A1 SAND] s0={s0:.3f} n={n}: [{j_lo:.5f} <= {M_mid:.5f} <= {best_hi:.5f}] R={R_max:.5f} [{best_csrc}] ok={int(ok)}", flush=True)
        # Free large vecs before C_7^8
        best_vecs.clear()

        # 6. Part A2: Full Dense C_7^8 (N = 5,764,801) Soft-Core Spinodal & s_cross(8)
        t_a2 = time.perf_counter()
        pts8 = load_txt_pts(SEED_D8)
        assert pts8.shape == (12143, 8)
        N8 = 7 ** 8
        idx8 = np.zeros(12143, dtype=np.int64)
        for j in range(8): idx8 = idx8 * 7 + pts8[:, j]
        p8_is = np.zeros(N8, dtype=np.float64); p8_is[idx8] = 1.0 / 12143.0
        # Exact stencil 0-edge check
        ind8 = p8_is * 12143.0
        chk8 = np.zeros(N8, dtype=np.float64)
        lib.m80a_apply_K_dense(7, 8, 1.0, 1, ind8.ctypes.data_as(dp), chk8.ctypes.data_as(dp))
        assert float(np.max(np.abs(chk8[idx8] - 1.0))) < 1e-12
        del ind8, chk8
        p8_is_sm = np.ascontiguousarray(0.9999 * p8_is + 0.0001 / float(N8), dtype=np.float64)
        p8_fl0 = np.ascontiguousarray(p2_pow4, dtype=np.float64)
        # Tiny deterministic symmetry-breaking kick so crystallization can trigger at 1/phi
        kick = rng.random(N8)
        p8_fl_kick = np.ascontiguousarray(0.99999 * p8_fl0 + 0.00001 * (kick / float(np.sum(kick))), dtype=np.float64)
        del kick
        p8_mix0 = np.ascontiguousarray(0.5 * p8_fl0 + 0.5 * p8_is_sm, dtype=np.float64)
        del p8_is, p8_fl0

        s_grid = [0.565, 0.580, 0.590, 0.600, 0.610, INV_PHI, 0.630, 0.650]
        c7_8_spinodal = []
        p_code_cur = p8_is_sm.copy()
        p_fl_cur = p8_fl_kick.copy()
        for s0 in s_grid:
            branches = {}
            for bname, bp in [("code_I12143", p_code_cur), ("fluid_P2pow4", p_fl_cur), ("mix_fluid_code", p8_mix0.copy())]:
                pc = bp.copy(); st = np.zeros(6, dtype=np.float64)
                lib.m80a_minimize_cop_dense(7, 8, s0, 1, pc.ctypes.data_as(dp), 220, 1e-7, st.ctypes.data_as(dp))
                R = float(st[0]) ** (-1.0 / 8.0)
                branches[bname] = {
                    "m8": float(st[0]), "R_max": R, "bm": float(st[1]),
                    "kkt": float(st[2]), "iters": int(st[3]),
                    "m_eff": float(st[4]), "iso_cnt": int(st[5]),
                    "supp_1e9": int(np.sum(pc > 1e-9)),
                }
                if bname == "code_I12143": p_code_cur = pc
                elif bname == "fluid_P2pow4": p_fl_cur = pc
            best_b = min(branches.items(), key=lambda kv: kv[1]["m8"])[0]
            c7_8_spinodal.append({"s0": s0, "best_branch": best_b, "branches": branches})
            bc, bf, bm = branches["code_I12143"], branches["fluid_P2pow4"], branches["mix_fluid_code"]
            print(
                f"[80-A2 C7^8] s0={s0:.6f} [{best_b:14s}] | code R={bc['R_max']:.5f} (iso={bc['iso_cnt']:5d}) "
                f"| fluid R={bf['R_max']:.5f} (iso={bf['iso_cnt']:5d}) | mix R={bm['R_max']:.5f} (iso={bm['iso_cnt']:5d})",
                flush=True,
            )
        t_a2_s = time.perf_counter() - t_a2

        # Estimate s_cross(8) bracket where code beats fluid
        s_lo_cr, s_hi_cr = None, None
        for r in c7_8_spinodal:
            if r["branches"]["fluid_P2pow4"]["R_max"] >= r["branches"]["code_I12143"]["R_max"]:
                s_lo_cr = r["s0"]
            elif s_hi_cr is None:
                s_hi_cr = r["s0"]

        out = {
            "meta": {
                "campaign": "move80-wiles-jn-cop-sandwich-exact-cubic-p2-and-c7n8-spinodal",
                "script": Path(__file__).name,
                "ast": ast_info, "elapsed_s": time.perf_counter() - t0, "t_a2_s": t_a2_s,
                "fd_errs": fd_errs, "sh2_errs": sh2_errs,
                "beta0_0580": BETA0_0580, "beta0_0600": BETA0_0600,
            },
            "controls": controls,
            "rand_immunity_u1": rand_imm,
            "j_u1_table": j_u1_table,
            "sandwich": {"viols": sand_viols, "rows": sandwich},
            "gibbs_pair_id": {"C5_2_I5": g_c5, "C7_2_P2": g_c7, "C7_cop_0580": gibbs_rows},
            "c7_8_spinodal": {"s_cross_bracket": [s_lo_cr, s_hi_cr], "rows": c7_8_spinodal},
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m80a] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} B) | {time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try: tmp_dir.rmdir()
        except OSError: pass


if __name__ == "__main__":
    main()
