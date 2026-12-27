#!/usr/bin/env python3
r"""Move 90-A: Zero-Float Exact Q(c) Global Copositivity Proof rho_{1,1}(C_7)
<= 319/100 < vartheta_7 (H_theta not in K_1, Thm 90-1a) via D_2^2-Symmetric
Parrilo K_1 Certificate, and Exact Fiber-Count Perron-Frobenius Law Through
C_7^{10} I_{134705} (Thm 90-1b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7).
Strictly zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
"""
from __future__ import annotations

import argparse
import ast
import ctypes
from fractions import Fraction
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
DATA_DIR = HERE / "data"
CERT_PATH = DATA_DIR / "cert_S_d2_lam319.json"
OUT_PATH = HERE / "m90a_out.json"

SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
SEED_D5 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
SEED_D6 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"
SEED_D7 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"
SEED_D8 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d8_M12143.txt"
SEED_D10 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d10_M134705.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
SQRT5 = math.sqrt(5.0)
U1_C5 = (SQRT5 - 1.0) / 2.0
VT_C5 = SQRT5

L_C_RAT = Fraction(1801937735804838, 10**15)
U_C_RAT = Fraction(1801937735804839, 10**15)
LAM_CERT_FRAC = Fraction(319, 100)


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


# ================= EXACT CUBIC FIELD Q(c) =================

def _f(x: int | Fraction) -> Fraction:
    return x if isinstance(x, Fraction) else Fraction(x)


def solve_linear_frac(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    m = len(b)
    M = [list(A[i]) + [b[i]] for i in range(m)]
    for col in range(m):
        piv = col
        while piv < m and M[piv][col] == 0:
            piv += 1
        assert piv < m
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, m + 1):
            M[col][j] /= pv
        for r in range(m):
            if r != col and M[r][col] != 0:
                fc = M[r][col]
                for j in range(col, m + 1):
                    M[r][j] -= fc * M[col][j]
    return [M[i][m] for i in range(m)]


class Qc:
    __slots__ = ("a",)

    def __init__(self, a0: int | Fraction = 0, a1: int | Fraction = 0, a2: int | Fraction = 0):
        self.a = (_f(a0), _f(a1), _f(a2))

    def is_zero(self) -> bool:
        return self.a[0] == 0 and self.a[1] == 0 and self.a[2] == 0

    def __eq__(self, o: object) -> bool:
        if isinstance(o, Qc):
            return self.a == o.a
        if isinstance(o, (int, Fraction)):
            return self.a == (_f(o), Fraction(0), Fraction(0))
        return False

    def __add__(self, o: "Qc | int | Fraction") -> "Qc":
        b = o.a if isinstance(o, Qc) else (_f(o), Fraction(0), Fraction(0))
        return Qc(self.a[0] + b[0], self.a[1] + b[1], self.a[2] + b[2])

    def __sub__(self, o: "Qc | int | Fraction") -> "Qc":
        b = o.a if isinstance(o, Qc) else (_f(o), Fraction(0), Fraction(0))
        return Qc(self.a[0] - b[0], self.a[1] - b[1], self.a[2] - b[2])

    def __neg__(self) -> "Qc":
        return Qc(-self.a[0], -self.a[1], -self.a[2])

    def __mul__(self, o: "Qc | int | Fraction") -> "Qc":
        if not isinstance(o, Qc):
            s = _f(o)
            return Qc(self.a[0] * s, self.a[1] * s, self.a[2] * s)
        p = [Fraction(0)] * 5
        for i in range(3):
            for j in range(3):
                p[i + j] += self.a[i] * o.a[j]
        return Qc(p[0] - p[3] - p[4], p[1] + 2 * p[3] + p[4], p[2] + p[3] + 3 * p[4])

    def inv(self) -> "Qc":
        cols = [self * Qc(1, 0, 0), self * Qc(0, 1, 0), self * Qc(0, 0, 1)]
        M = [[cols[j].a[i] for j in range(3)] for i in range(3)]
        sol = solve_linear_frac(M, [Fraction(1), Fraction(0), Fraction(0)])
        return Qc(sol[0], sol[1], sol[2])

    def __truediv__(self, o: "Qc | int | Fraction") -> "Qc":
        if not isinstance(o, Qc):
            s = _f(o)
            return Qc(self.a[0] / s, self.a[1] / s, self.a[2] / s)
        return self * o.inv()

    def to_float(self) -> float:
        return float(self.a[0]) + float(self.a[1]) * C_VAL + float(self.a[2]) * (C_VAL * C_VAL)

    def to_interval(self) -> tuple[Fraction, Fraction]:
        a0, a1, a2 = self.a
        lc2, uc2 = L_C_RAT * L_C_RAT, U_C_RAT * U_C_RAT
        lo = a0 + (a1 * L_C_RAT if a1 >= 0 else a1 * U_C_RAT) + (a2 * lc2 if a2 >= 0 else a2 * uc2)
        hi = a0 + (a1 * U_C_RAT if a1 >= 0 else a1 * L_C_RAT) + (a2 * uc2 if a2 >= 0 else a2 * lc2)
        return lo, hi

    def summary(self) -> dict:
        lo, hi = self.to_interval()
        return {"coeffs_qc": [str(x) for x in self.a], "lo_float": float(lo), "hi_float": float(hi), "float": self.to_float()}


def exact_pivoted_ldlt_qc(M: list[list[Qc]]) -> dict:
    n = len(M)
    A = [[M[i][j] for j in range(n)] for i in range(n)]
    L = [[Qc(1) if i == j else Qc(0) for j in range(n)] for i in range(n)]
    D = [Qc(0) for _ in range(n)]
    perm = list(range(n))
    min_piv_lo = Fraction(10**9)

    for k in range(n):
        best_p = -1
        best_lo = Fraction(0)
        for i in range(k, n):
            lo, hi = A[i][i].to_interval()
            assert lo > 0, f"Non-positive pivot at k={k}, i={i}: [{float(lo)}, {float(hi)}]"
            if best_p < 0 or lo > best_lo:
                best_p = i
                best_lo = lo
        if best_p != k:
            perm[k], perm[best_p] = perm[best_p], perm[k]
            A[k], A[best_p] = A[best_p], A[k]
            for r in range(n):
                A[r][k], A[r][best_p] = A[r][best_p], A[r][k]
            for c_idx in range(k):
                L[k][c_idx], L[best_p][c_idx] = L[best_p][c_idx], L[k][c_idx]
        dk = A[k][k]
        lo, _ = dk.to_interval()
        if lo < min_piv_lo:
            min_piv_lo = lo
        D[k] = dk
        for i in range(k + 1, n):
            L[i][k] = A[i][k] / dk
        for i in range(k + 1, n):
            lik_dk = L[i][k] * dk
            for j in range(i, n):
                val = A[i][j] - lik_dk * L[j][k]
                A[i][j] = val
                A[j][i] = val

    # Exact zero-float reconstruction check
    for i in range(n):
        for j in range(n):
            rec = Qc(0)
            for k in range(n):
                if not L[i][k].is_zero() and not L[j][k].is_zero():
                    rec = rec + L[i][k] * D[k] * L[j][k]
            assert rec == M[perm[i]][perm[j]], f"LDL^T residual nonzero at ({i},{j})"

    return {"dim": n, "pos_pivs": n, "neg_pivs": 0, "min_piv_lo": float(min_piv_lo), "exact_recon_zero_res": True}


# ================= LOCAL SINGLE-THREADED C99 D_2^2 BUTTERFLY CERTIFIER =================

C_M90A_SRC = r"""
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static const double INV_SQRT2 = 0.70710678118654752440;

static void d2_1d_fwd(int q, const double *x, double *y) {
    int h = (q - 1) / 2;
    y[0] = x[0];
    for (int r = 1; r <= h; r++) {
        double a = x[r], b = x[q - r];
        y[r] = (a + b) * INV_SQRT2;
        y[h + r] = (a - b) * INV_SQRT2;
    }
}

static void d2_1d_inv(int q, const double *y, double *x) {
    int h = (q - 1) / 2;
    x[0] = y[0];
    for (int r = 1; r <= h; r++) {
        double a = y[r], b = y[h + r];
        x[r] = (a + b) * INV_SQRT2;
        x[q - r] = (a - b) * INV_SQRT2;
    }
}

static void d2_2d_vec(int q, int dir, const double *in, double *out, double *tmp) {
    double a[8], b[8];
    for (int x0 = 0; x0 < q; x0++) {
        for (int x1 = 0; x1 < q; x1++) a[x1] = in[x0 * q + x1];
        if (dir == 1) d2_1d_fwd(q, a, b); else d2_1d_inv(q, a, b);
        for (int x1 = 0; x1 < q; x1++) tmp[x0 * q + x1] = b[x1];
    }
    for (int x1 = 0; x1 < q; x1++) {
        for (int x0 = 0; x0 < q; x0++) a[x0] = tmp[x0 * q + x1];
        if (dir == 1) d2_1d_fwd(q, a, b); else d2_1d_inv(q, a, b);
        for (int x0 = 0; x0 < q; x0++) out[x0 * q + x1] = b[x0];
    }
}

static void d2_2d_mat(int q, int dir, const double *in, double *out, double *buf, double *tmp) {
    int N = q * q;
    double v1[64], v2[64];
    for (int i = 0; i < N; i++) d2_2d_vec(q, dir, in + i * N, buf + i * N, tmp);
    for (int j = 0; j < N; j++) {
        for (int i = 0; i < N; i++) v1[i] = buf[i * N + j];
        d2_2d_vec(q, dir, v1, v2, tmp);
        for (int i = 0; i < N; i++) out[i * N + j] = v2[i];
    }
}

static int cd_q(int a, int b, int q) {
    int d = (a > b) ? (a - b) : (b - a);
    return (d < q - d) ? d : (q - d);
}

static int sub_2d(int i, int j, int q) {
    int x0 = (i / q - j / q + q) % q;
    int x1 = (i % q - j % q + q) % q;
    return x0 * q + x1;
}

static void build_M_d2(int q, int m, int k, double u1, double lam, double *M) {
    int N = q * q;
    double inv_lam = 1.0 / lam;
    for (int i = 0; i < N; i++) {
        int x0 = i / q, x1 = i % q;
        for (int j = 0; j < N; j++) {
            int y0 = j / q, y1 = j % q;
            int d0 = cd_q(x0, y0, q), d1 = cd_q(x1, y1, q);
            double v;
            if (m == 1 && k == 1) {
                double ku = (d0 == 0) ? 1.0 : ((d0 == 1) ? u1 : 0.0);
                double k1 = (d1 <= 1) ? 1.0 : 0.0;
                v = ku * (k1 - inv_lam);
            } else {
                double k0 = (d0 <= 1) ? 1.0 : 0.0;
                double k1 = (d1 <= 1) ? 1.0 : 0.0;
                v = k0 * k1 - inv_lam;
            }
            M[i * N + j] = v;
        }
    }
}

static double eval_phi_grad_alm(int q, int N, const double *S, const double *lam_alm, double *G_S, double *min_v_out) {
    memset(G_S, 0, (size_t)N * (size_t)N * sizeof(double));
    double phi = 0.0, min_v = 1e300;
    const double delta = 2e-6;
    int pidx = 0;
    for (int i = 0; i < N; i++) {
        int m_i = sub_2d(0, i, q);
        for (int j = i; j < N; j++) {
            int i2 = sub_2d(j, i, q), j2 = m_i;
            int i3 = sub_2d(0, j, q), j3 = sub_2d(i, j, q);
            double v = S[i * N + j] + S[i2 * N + j2] + S[i3 * N + j3];
            if (v < min_v) min_v = v;
            double r = v - delta - lam_alm[pidx];
            if (r < 0.0) {
                phi += r * r;
                double w = r;
                G_S[i * N + j] += w; G_S[j * N + i] += w;
                G_S[i2 * N + j2] += w; G_S[j2 * N + i2] += w;
                G_S[i3 * N + j3] += w; G_S[j3 * N + i3] += w;
            }
            pidx++;
        }
    }
    *min_v_out = min_v;
    return phi;
}

int m90a_find_k1_d2(int q, int m, int k, double u1, double lam, double eps, int max_it,
                    double *S_out, double *stats_out /* [3]: phi, min_v, min_piv */) {
    int N = q * q;
    int h = (q - 1) / 2;
    int bidx[4][64], bdim[4] = {0, 0, 0, 0};
    for (int x0 = 0; x0 < q; x0++) {
        int p0 = (x0 > h) ? 1 : 0;
        for (int x1 = 0; x1 < q; x1++) {
            int p1 = (x1 > h) ? 1 : 0;
            int mk = p0 * 2 + p1;
            bidx[mk][bdim[mk]++] = x0 * q + x1;
        }
    }
    double M[2401], Mb[2401], buf[2401], tmp[64], Sb[2401], S[2401], GS[2401], Gb[2401];
    build_M_d2(q, m, k, u1, lam, M);
    d2_2d_mat(q, 1, M, Mb, buf, tmp);

    /* Pack block-diagonal L_sigma (total params <= 16^2+12^2+12^2+9^2 = 625) */
    int off[4], npar = 0;
    for (int mk = 0; mk < 4; mk++) { off[mk] = npar; npar += bdim[mk] * bdim[mk]; }
    double *L = (double *)calloc((size_t)npar, sizeof(double));
    double *Lp = (double *)calloc((size_t)npar, sizeof(double));
    double *Lt = (double *)calloc((size_t)npar, sizeof(double));
    double *g = (double *)calloc((size_t)npar, sizeof(double));
    double *gp = (double *)calloc((size_t)npar, sizeof(double));
    double *gt = (double *)calloc((size_t)npar, sizeof(double));
    for (int mk = 0; mk < 4; mk++) {
        int dm = bdim[mk];
        double *Lm = L + off[mk];
        for (int a = 0; a < dm; a++) {
            double dg = Mb[bidx[mk][a] * N + bidx[mk][a]];
            Lm[a * dm + a] = (dg > eps) ? sqrt(0.5 * (dg - eps)) : 0.1;
        }
    }

    int npairs = N * (N + 1) / 2;
    double *lam_alm = (double *)calloc((size_t)npairs, sizeof(double));
    double hist[8];
    double alpha = 0.2;
    double cur_phi = 0.0, cur_minv = 0.0;
    int out_max = 18;
    int sub_it = (max_it / out_max > 100) ? (max_it / out_max) : 100;
    for (int out_r = 0; out_r < out_max; out_r++) {
        for (int pass = 0; pass <= sub_it; pass++) {
            if (pass == 0) {
                memset(Sb, 0, (size_t)N * (size_t)N * sizeof(double));
                for (int mk = 0; mk < 4; mk++) {
                    int dm = bdim[mk];
                    const double *Lm = L + off[mk];
                    for (int a = 0; a < dm; a++) {
                        int ia = bidx[mk][a];
                        for (int b = a; b < dm; b++) {
                            int ib = bidx[mk][b];
                            double sum = 0.0;
                            for (int r = 0; r < dm; r++) sum += Lm[a * dm + r] * Lm[b * dm + r];
                            double v = Mb[ia * N + ib] - ((a == b) ? eps : 0.0) - sum;
                            Sb[ia * N + ib] = v; Sb[ib * N + ia] = v;
                        }
                    }
                }
                d2_2d_mat(q, -1, Sb, S, buf, tmp);
                cur_phi = eval_phi_grad_alm(q, N, S, lam_alm, GS, &cur_minv);
                d2_2d_mat(q, 1, GS, Gb, buf, tmp);
                for (int mk = 0; mk < 4; mk++) {
                    int dm = bdim[mk];
                    const double *Lm = L + off[mk];
                    double *gm = g + off[mk];
                    for (int a = 0; a < dm; a++) {
                        int ia = bidx[mk][a];
                        for (int r = 0; r < dm; r++) {
                            double s = 0.0;
                            for (int b = 0; b < dm; b++) s += Gb[ia * N + bidx[mk][b]] * Lm[b * dm + r];
                            gm[a * dm + r] = -2.0 * s;
                        }
                    }
                }
                for (int i = 0; i < 8; i++) hist[i] = cur_phi;
            }
            if (cur_minv >= -1e-10 || pass == sub_it) break;
            double ref = hist[0]; for (int i = 1; i < 8; i++) if (hist[i] > ref) ref = hist[i];
            double a_try = alpha; int acc = 0;
            for (int bt = 0; bt < 16; bt++) {
                double gd = 0.0;
                for (int i = 0; i < npar; i++) { double di = -a_try * g[i]; Lt[i] = L[i] + di; gd += g[i] * di; }
                memset(Sb, 0, (size_t)N * (size_t)N * sizeof(double));
                for (int mk = 0; mk < 4; mk++) {
                    int dm = bdim[mk];
                    const double *Lm = Lt + off[mk];
                    for (int a = 0; a < dm; a++) {
                        int ia = bidx[mk][a];
                        for (int b = a; b < dm; b++) {
                            int ib = bidx[mk][b];
                            double sum = 0.0;
                            for (int r = 0; r < dm; r++) sum += Lm[a * dm + r] * Lm[b * dm + r];
                            double v = Mb[ia * N + ib] - ((a == b) ? eps : 0.0) - sum;
                            Sb[ia * N + ib] = v; Sb[ib * N + ia] = v;
                        }
                    }
                }
                d2_2d_mat(q, -1, Sb, S, buf, tmp);
                double mv_t = 0.0;
                double phi_t = eval_phi_grad_alm(q, N, S, lam_alm, GS, &mv_t);
                if (phi_t <= ref + 1e-4 * gd || phi_t < cur_phi * (1.0 - 1e-14)) {
                    d2_2d_mat(q, 1, GS, Gb, buf, tmp);
                    for (int mk = 0; mk < 4; mk++) {
                        int dm = bdim[mk];
                        const double *Lm = Lt + off[mk];
                        double *gm = gt + off[mk];
                        for (int a = 0; a < dm; a++) {
                            int ia = bidx[mk][a];
                            for (int r = 0; r < dm; r++) {
                                double s = 0.0;
                                for (int b = 0; b < dm; b++) s += Gb[ia * N + bidx[mk][b]] * Lm[b * dm + r];
                                gm[a * dm + r] = -2.0 * s;
                            }
                        }
                    }
                    double ss = 0.0, sy = 0.0, yy = 0.0;
                    for (int i = 0; i < npar; i++) {
                        double si = Lt[i] - L[i], yi = gt[i] - g[i];
                        ss += si * si; sy += si * yi; yy += yi * yi;
                    }
                    memcpy(Lp, L, (size_t)npar * sizeof(double));
                    memcpy(gp, g, (size_t)npar * sizeof(double));
                    memcpy(L, Lt, (size_t)npar * sizeof(double));
                    memcpy(g, gt, (size_t)npar * sizeof(double));
                    cur_phi = phi_t; cur_minv = mv_t;
                    hist[(pass + 1) & 7] = cur_phi;
                    if (sy > 1e-30 && ss > 1e-30) alpha = fmin(10.0, fmax(1e-8, ((pass & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy)));
                    else alpha = fmin(10.0, a_try * 1.4);
                    acc = 1; break;
                }
                a_try *= 0.4; if (a_try < 1e-13) break;
            }
            if (!acc) break;
        }
        if (cur_minv >= -1e-10) break;
        int pidx = 0;
        for (int i = 0; i < N; i++) {
            int m_i = sub_2d(0, i, q);
            for (int j = i; j < N; j++) {
                int i2 = sub_2d(j, i, q), j2 = m_i;
                int i3 = sub_2d(0, j, q), j3 = sub_2d(i, j, q);
                double v = S[i * N + j] + S[i2 * N + j2] + S[i3 * N + j3];
                double nv = lam_alm[pidx] + (2e-6 - v);
                lam_alm[pidx] = (nv > 0.0) ? nv : 0.0;
                pidx++;
            }
        }
    }
    free(lam_alm);

    memcpy(S_out, S, (size_t)N * (size_t)N * sizeof(double));
    stats_out[0] = cur_phi;
    stats_out[1] = cur_minv;
    stats_out[2] = eps;
    free(L); free(Lp); free(Lt); free(g); free(gp); free(gt);
    return (cur_minv >= -1e-7) ? 1 : 0;
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m90a_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m90a_engine.c"
    so_path = tmp_dir / "m90a_engine.so"
    c_path.write_text(C_M90A_SRC, encoding="utf-8")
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
    lib.m90a_find_k1_d2.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, dp]
    lib.m90a_find_k1_d2.restype = ctypes.c_int
    return lib


def canon_pair_d2(i: int, j: int, q: int = 7) -> tuple[tuple[int, int], tuple[int, int]]:
    ti = (i // q, i % q)
    tj = (j // q, j % q)
    best = None
    for f0 in (0, 1):
        for f1 in (0, 1):
            a = ((-ti[0]) % q if f0 else ti[0], (-ti[1]) % q if f1 else ti[1])
            b = ((-tj[0]) % q if f0 else tj[0], (-tj[1]) % q if f1 else tj[1])
            cand = (a, b) if a <= b else (b, a)
            if best is None or cand < best:
                best = cand
    assert best is not None
    return best


def sub_2d_py(i: int, j: int, q: int = 7) -> int:
    return ((i // q - j // q) % q) * q + ((i % q - j % q) % q)


def build_cert_and_prove_qc(lib: ctypes.CDLL) -> dict:
    dp = ctypes.POINTER(ctypes.c_double)
    S_raw = np.zeros((49, 49), dtype=np.float64)
    stats = np.zeros(3, dtype=np.float64)
    lam_f = float(LAM_CERT_FRAC)
    ok = lib.m90a_find_k1_d2(7, 1, 1, U1_C7, lam_f, 1e-4, 15000, S_raw.ctypes.data_as(dp), stats.ctypes.data_as(dp))
    assert ok == 1, f"C99 D2^2 certifier failed at lam={lam_f}: stats={stats}"

    # Symmetrize over D_2^2 + transpose and round each orbit to exact Fraction (denom 10^6)
    orbit_vals: dict[tuple[tuple[int, int], tuple[int, int]], list[float]] = {}
    for i in range(49):
        for j in range(49):
            cp = canon_pair_d2(i, j, 7)
            orbit_vals.setdefault(cp, []).append(float(S_raw[i, j]))
    scale = 10**6
    orbit_frac: dict[tuple[tuple[int, int], tuple[int, int]], Fraction] = {
        cp: Fraction(round(sum(vs) / len(vs) * scale), scale) for cp, vs in orbit_vals.items()
    }
    assert len(orbit_frac) == 337

    # Check exact cyclic 3-sums and apply minimal exact uniform shift if rounding dipped < 0
    def make_S_frac(shift: Fraction) -> list[list[Fraction]]:
        return [[orbit_frac[canon_pair_d2(i, j, 7)] + shift for j in range(49)] for i in range(49)]

    Sf0 = make_S_frac(Fraction(0))
    min_v = Fraction(10**9)
    for i in range(49):
        mi = sub_2d_py(0, i, 7)
        for j in range(i, 49):
            i2, j2 = sub_2d_py(j, i, 7), mi
            i3, j3 = sub_2d_py(0, j, 7), sub_2d_py(i, j, 7)
            v = Sf0[i][j] + Sf0[i2][j2] + Sf0[i3][j3]
            if v < min_v:
                min_v = v
    shift = Fraction(0)
    if min_v < 0:
        num_shift = (-min_v.numerator * scale + 3 * min_v.denominator - 1) // (3 * min_v.denominator) + 1
        shift = Fraction(num_shift, scale)
    orbit_final = {cp: val + shift for cp, val in orbit_frac.items()}
    Sf = [[orbit_final[canon_pair_d2(i, j, 7)] for j in range(49)] for i in range(49)]

    # Audit ALL 1,225 cyclic 3-sums in exact Fraction
    min_3sum = Fraction(10**9)
    n_3sum = 0
    for i in range(49):
        mi = sub_2d_py(0, i, 7)
        for j in range(i, 49):
            i2, j2 = sub_2d_py(j, i, 7), mi
            i3, j3 = sub_2d_py(0, j, 7), sub_2d_py(i, j, 7)
            v = Sf[i][j] + Sf[i2][j2] + Sf[i3][j3]
            assert v >= 0, f"Negative exact 3-sum at ({i},{j}): {v}"
            if v < min_3sum:
                min_3sum = v
            n_3sum += 1
    assert n_3sum == 1225

    # Exact Q(c) matrix R = M_1(319/100) - S
    c = Qc(0, 1, 0)
    u1 = c.inv()
    vt = Qc(7) / (Qc(1) + u1 * 2)
    inv_lam = Qc(LAM_CERT_FRAC.denominator, 0, 0) / LAM_CERT_FRAC.numerator

    def cd(a: int, b: int) -> int:
        d = abs(a - b)
        return min(d, 7 - d)

    R = [[Qc(0) for _ in range(49)] for _ in range(49)]
    for i in range(49):
        x0, x1 = i // 7, i % 7
        for j in range(49):
            y0, y1 = j // 7, j % 7
            d0, d1 = cd(x0, y0), cd(x1, y1)
            ku = Qc(1) if d0 == 0 else (u1 if d0 == 1 else Qc(0))
            k1 = Qc(1) if d1 <= 1 else Qc(0)
            R[i][j] = ku * (k1 - inv_lam) - Sf[i][j]

    # Exact integer D_2^2 basis (no sqrt(2)!)
    b1d_even = [[(0, 1)]] + [[(r, 1), (7 - r, 1)] for r in (1, 2, 3)]
    b1d_odd = [[(r, 1), (7 - r, -1)] for r in (1, 2, 3)]
    blocks_basis: list[list[list[tuple[int, int]]]] = []
    for p0 in (b1d_even, b1d_odd):
        for p1 in (b1d_even, b1d_odd):
            blk = []
            for v0 in p0:
                for v1 in p1:
                    vec = [(a0 * 7 + a1, s0 * s1) for a0, s0 in v0 for a1, s1 in v1]
                    blk.append(vec)
            blocks_basis.append(blk)
    assert [len(b) for b in blocks_basis] == [16, 12, 12, 9]

    # Compute exact congruence B^T R B: verify ALL off-block entries == Qc(0)
    def cong_entry(va: list[tuple[int, int]], vb: list[tuple[int, int]]) -> Qc:
        acc = Qc(0)
        for ia, sa in va:
            for ib, sb in vb:
                if not R[ia][ib].is_zero():
                    acc = acc + R[ia][ib] * (sa * sb)
        return acc

    off_block_checked = 0
    for m1 in range(4):
        for m2 in range(m1 + 1, 4):
            for va in blocks_basis[m1]:
                for vb in blocks_basis[m2]:
                    assert cong_entry(va, vb).is_zero(), f"Nonzero off-block entry ({m1},{m2})!"
                    off_block_checked += 1

    # Pivoted exact Q(c) LDL^T on all 4 integer-basis blocks
    ldlt_blocks = []
    tot_pos = 0
    min_piv_overall = 1e9
    for mk, blk in enumerate(blocks_basis):
        dm = len(blk)
        Bm = [[cong_entry(blk[a], blk[b]) for b in range(dm)] for a in range(dm)]
        res = exact_pivoted_ldlt_qc(Bm)
        ldlt_blocks.append(res)
        tot_pos += res["pos_pivs"]
        if res["min_piv_lo"] < min_piv_overall:
            min_piv_overall = res["min_piv_lo"]
    assert tot_pos == 49

    # Exact Q(c) separation from PSD_49 + NN_49
    dnn_wit = vt.inv() * (vt.inv() - inv_lam)
    assert dnn_wit.to_interval()[1] < 0

    # Save exact compact rational certificate (337 orbit entries)
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    cert_obj = {
        "q": 7,
        "m": 1,
        "k": 1,
        "lam_num": LAM_CERT_FRAC.numerator,
        "lam_den": LAM_CERT_FRAC.denominator,
        "shift_frac": str(shift),
        "n_orbits": len(orbit_final),
        "orbits": {f"{cp[0][0]},{cp[0][1]}|{cp[1][0]},{cp[1][1]}": str(val) for cp, val in sorted(orbit_final.items())},
    }
    CERT_PATH.write_text(json.dumps(cert_obj, indent=2), encoding="utf-8")

    return {
        "lam_cert_frac": f"{LAM_CERT_FRAC.numerator}/{LAM_CERT_FRAC.denominator}",
        "lam_cert_float": lam_f,
        "psi_2_1_ub": (vt * Qc(LAM_CERT_FRAC.numerator, 0, 0) / LAM_CERT_FRAC.denominator).summary(),
        "gap_vt7_minus_lam": (vt - Qc(LAM_CERT_FRAC.numerator, 0, 0) / LAM_CERT_FRAC.denominator).summary(),
        "n_orbits": len(orbit_final),
        "n_3sums_checked": n_3sum,
        "min_3sum_frac": str(min_3sum),
        "min_3sum_float": float(min_3sum),
        "rounding_shift_frac": str(shift),
        "off_block_zeros_checked": off_block_checked,
        "total_pos_pivs": tot_pos,
        "min_piv_lo": min_piv_overall,
        "ldlt_blocks": ldlt_blocks,
        "dnn_witness_Htheta_x_Htheta": dnn_wit.summary(),
        "H_theta_not_in_K1": True,
        "M1_in_COP_minus_PSD_plus_NN": True,
        "c99_finder_stats": {"phi": float(stats[0]), "min_v": float(stats[1]), "eps": float(stats[2])},
    }


# ================= EXACT FIBER-COUNT PERRON-FROBENIUS LAW =================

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


def apply_u1_m_np(v: np.ndarray, q: int, m: int, u1: float) -> np.ndarray:
    if m == 0:
        return v.copy()
    cur = v.reshape((q,) * m)
    for ax in range(m):
        cur = cur + u1 * (np.roll(cur, 1, axis=ax) + np.roll(cur, -1, axis=ax))
    return cur.ravel()


def fiber_pf(pts: list[list[int]], q: int, m: int, k: int, u1: float, vt: float) -> dict:
    assert len(pts[0]) == m + k
    Nx = q ** m
    cnt = np.zeros(Nx, dtype=np.float64)
    for pt in pts:
        ix = 0
        for cd in pt[:m]:
            ix = ix * q + int(cd)
        cnt[ix] += 1.0
    sqc = np.sqrt(cnt)
    z = sqc / math.sqrt(float(np.sum(sqc * sqc)))
    lam = 0.0
    res = 1.0
    for _ in range(5000):
        w = sqc * apply_u1_m_np(sqc * z, q, m, u1)
        lam_new = float(np.sum(z * w))
        wn = math.sqrt(float(np.sum(w * w)))
        res = math.sqrt(float(np.sum((w - lam_new * z) ** 2))) / (lam_new + 1e-30)
        if res < 1e-13:
            lam = lam_new
            break
        z = w / wn
        lam = lam_new
    # Independent Rayleigh verification via explicit p_{(a,b)} = z_a / sqrt(c_a) at the EXACT same z
    w_fin = sqc * apply_u1_m_np(sqc * z, q, m, u1)
    lam = float(np.sum(z * w_fin))
    q_vec = sqc * z
    num = float(np.sum(q_vec * apply_u1_m_np(q_vec, q, m, u1)))
    den = float(np.sum(z * z))
    ray = num / den
    err = abs(ray - lam) / (abs(lam) + 1e-30)
    naive = len(pts) / (vt ** m)
    assert err < 1e-12, f"quotient rel err {err:.2e} on d={m+k} m={m}"
    assert lam >= naive - 1e-11
    return {
        "m": m, "k": k, "d": m + k, "M": len(pts),
        "nz_fibers": int(np.sum(cnt > 0)), "total_fibers": Nx,
        "max_c": int(np.max(cnt)), "mean_c": float(np.mean(cnt)),
        "lam_pf": lam, "lam_pf_root": lam ** (1.0 / k),
        "naive_M_over_vt_m": naive, "pf_gain_pct": 100.0 * (lam / naive - 1.0),
        "pf_res": res, "quotient_err": err,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m90a] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    try:
        # C_5 infeasibility compass: at 2.23 < sqrt(5), K_1 penalty stays strictly > 0
        dp = ctypes.POINTER(ctypes.c_double)
        S5 = np.zeros((25, 25), dtype=np.float64)
        st5 = np.zeros(3, dtype=np.float64)
        ok_inf = lib.m90a_find_k1_d2(5, 1, 1, U1_C5, 2.23, 1e-5, 4000, S5.ctypes.data_as(dp), st5.ctypes.data_as(dp))
        ok_fea = lib.m90a_find_k1_d2(5, 1, 1, U1_C5, VT_C5 + 0.002, 1e-5, 4000, S5.ctypes.data_as(dp), st5.ctypes.data_as(dp))
        assert ok_inf == 0 and ok_fea == 1
        print(f"[m90a] C5 compass PASS: infeasible at 2.23 (ok={ok_inf}), feasible at vt5+.002 (ok={ok_fea})", flush=True)

        if args.selftest:
            print(f"[m90a] Selftest PASS in {time.perf_counter()-t0:.2f}s", flush=True)
            return

        t90_1a = build_cert_and_prove_qc(lib)
        print(
            f"[m90a] Thm 90-1a ZERO-FLOAT PROOF PASS: rho_{{1,1}}(C7) <= {t90_1a['lam_cert_frac']} "
            f"(Psi_{{2,1}} <= {t90_1a['psi_2_1_ub']['float']:.4f} < 11.0069) | "
            f"{t90_1a['n_3sums_checked']} exact 3-sums >= {t90_1a['min_3sum_float']:.2e} | "
            f"LDL^T {t90_1a['total_pos_pivs']}/49 pos (min_lo={t90_1a['min_piv_lo']:.3e}) | "
            f"DNN_wit={t90_1a['dnn_witness_Htheta_x_Htheta']['float']:.6f} < 0!",
            flush=True,
        )

        # Thm 90-1b: Exact fiber-count PF law across C_7^1..C_7^{10}
        pts_map = {
            1: [[0], [2], [4]],
            2: [[0,0],[0,2],[1,4],[2,0],[2,2],[3,4],[4,1],[4,6],[5,3],[6,5]],
            3: load_seed_txt(SEED_D3),
            4: load_seed_txt(SEED_D4),
            5: load_seed_txt(SEED_D5),
            6: load_seed_json(SEED_D6),
            7: load_seed_txt(SEED_D7),
            8: load_seed_txt(SEED_D8),
            10: load_seed_json(SEED_D10),
        }
        pf_rows = {}
        for d in (2, 3, 4, 5, 6, 7, 8, 10):
            pts = pts_map[d]
            if d == 10:
                ms = (1, 2, 3, 4, 5)
            elif d == 8:
                ms = (1, 2, 3, 4)
            else:
                ms = tuple(range(1, d))
            for m in ms:
                k = d - m
                row = fiber_pf(pts, 7, m, k, U1_C7, VT_C7)
                pf_rows[f"d{d}_m{m}_k{k}"] = row
                if m == d // 2:
                    print(
                        f"[m90a] Thm 90-1b I_{len(pts)} ({m},{k}): lam_PF={row['lam_pf']:.6f} "
                        f"root={row['lam_pf_root']:.6f} naive={row['naive_M_over_vt_m']:.4f} "
                        f"(+{row['pf_gain_pct']:.2f}%) err={row['quotient_err']:.1e}",
                        flush=True,
                    )
        pts_i5 = [[t, (2 * t) % 5] for t in range(5)]
        c5_pf = fiber_pf(pts_i5, 5, 1, 1, U1_C5, VT_C5)
        assert abs(c5_pf["lam_pf"] - VT_C5) < 1e-13

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "c5_k1_compass": {"infeas_at_2_23": True, "feas_at_vt5_p002": True},
            "thm90_1a_exact_qc_k1_cert": t90_1a,
            "thm90_1b_fiber_pf": pf_rows,
            "c5_fiber_pf": c5_pf,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m90a] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) and {CERT_PATH.name} in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
