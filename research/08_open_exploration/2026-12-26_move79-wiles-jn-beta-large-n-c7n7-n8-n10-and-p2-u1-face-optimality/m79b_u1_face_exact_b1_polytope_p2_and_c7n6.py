#!/usr/bin/env python3
r"""Move 79-B (wick CPU): Exact B_1-Shell Identity, Complete 4D P_2^{D_4} Polytope
Vertex Enumeration, Unrestricted 24D P_2 / 343D P_3 Global Audit, and
Exact delta=0 u_1-Face Floor mu_6^P(0.580) on C_7^6 (N=117,649) (Thm 79-2).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  On P_n = Delta(Z_q^n) cap {phat(k) = 0 for all k in B_0 \ {0}}:
    bar_mu(p; u_1) = 2*u_1 / (1 + 2*u_1) - E_{B_1}(p).

Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
Uses pure 4x4 partial-pivot Gaussian elimination, Dykstra projection onto
Delta cap V_{B_0^perp} via exact C99 radix-7/radix-5 DFT, and OpenMP Rockafellar ALM
with fused O(n) (K_s p, dK_s p) stencil and pre-filtered Condat simplex projection.
"""
from __future__ import annotations

import argparse
import ast
import ctypes
import itertools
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

IN_M78B = REPO / "research/08_open_exploration/2026-12-26_move78-wiles-fekete-functional-jn-beta-and-u1-face-s0580-floor/m78b_out.json"
SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D6 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"
OUT_PATH = HERE / "m79b_out.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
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


def solve_linear_small(A: list[list[float]], b: list[float]) -> list[float] | None:
    """Exact small partial-pivot Gaussian elimination (zero external linalg)."""
    m = len(b)
    M = [list(A[i]) + [b[i]] for i in range(m)]
    for col in range(m):
        piv = col
        best = abs(M[col][col])
        for r in range(col + 1, m):
            if abs(M[r][col]) > best:
                best = abs(M[r][col]); piv = r
        if best < 1e-12:
            return None
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, m + 1):
            M[col][j] /= pv
        for r in range(m):
            if r == col:
                continue
            f = M[r][col]
            if f != 0.0:
                for j in range(col, m + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][m] for i in range(m)]


def d4_orbits(q: int) -> list[tuple[int, int]]:
    half = q // 2
    orbs = []
    for a in range(half + 1):
        for b in range(a, half + 1):
            orbs.append((a, b))
    return orbs


def orbit_rep(x: int, y: int, q: int) -> tuple[int, int]:
    dx = min(x % q, (q - (x % q)) % q)
    dy = min(y % q, (q - (y % q)) % q)
    return (dx, dy) if dx <= dy else (dy, dx)


def d4_basis_vec(x: int, y: int, q: int, mode: tuple[int, int]) -> float:
    """Symmetrized D_4 real cosine basis Phi_{k1, k2}(x, y) over sign flips and swap."""
    k1, k2 = mode
    ang1 = 2.0 * math.pi * k1 / q
    ang2 = 2.0 * math.pi * k2 / q
    return 0.5 * (math.cos(ang1 * x) * math.cos(ang2 * y) + math.cos(ang2 * x) * math.cos(ang1 * y))


def build_p2_d4_model(q: int):
    half = q // 2
    orbs = d4_orbits(q)
    # B_1 cup B_2 D_4-modes: (k1, half) for k1 = 0..half
    modes = [(k1, half) for k1 in range(half + 1)]
    orb_sizes = []
    for o in orbs:
        cnt = sum(1 for x in range(q) for y in range(q) if orbit_rep(x, y, q) == o)
        orb_sizes.append(cnt)
    B = [[d4_basis_vec(o[0], o[1], q, mk) for mk in modes] for o in orbs]
    return orbs, orb_sizes, modes, B


def coeffs_to_grid(coeffs: list[float], q: int, modes: list[tuple[int, int]]) -> np.ndarray:
    p = np.empty(q * q, dtype=np.float64)
    invN = 1.0 / float(q * q)
    for x in range(q):
        for y in range(q):
            val = 1.0
            for c, mk in zip(coeffs, modes):
                val += c * d4_basis_vec(x, y, q, mk)
            p[x * q + y] = val * invN
    return p


def b1_shell_stats_py(p: np.ndarray, q: int, n: int, u1: float, s0: float) -> dict:
    """Direct np.fft.fftn evaluation of exact B_1-shell identity and bar_mu (n<=3)."""
    N = q ** n
    arr = p.reshape((q,) * n)
    ph = np.fft.fftn(arr)
    pw = (ph.real * ph.real + ph.imag * ph.imag)
    half = q // 2
    lam_u1 = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)]
    lam_s0 = [1.0 + 2.0 * s0 * math.cos(2.0 * math.pi * m / q) for m in range(q)]
    dl_u1 = [2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)]
    dl_s0 = [2.0 * s0 * math.cos(2.0 * math.pi * m / q) for m in range(q)]
    lam0_u1 = lam_u1[0]
    lam0_s0 = lam_s0[0]
    fs_u1 = 0.0; ph_u1 = 0.0; eb1 = 0.0; eb0_u1 = 0.0; max_b0 = 0.0
    fs_s0 = 0.0; ph_s0 = 0.0
    for idx in range(N):
        t = idx
        kn = 0
        lu = 1.0; ls = 1.0
        du_sum = 0.0; ds_sum = 0.0
        prod_non = 1.0
        for _ in range(n):
            m = t % q; t //= q
            is_h = (m == half or m == q - half)
            if is_h:
                kn += 1
            else:
                prod_non *= (lam_u1[m] / lam0_u1)
            lu *= lam_u1[m]
            ls *= lam_s0[m]
            if abs(lam_u1[m]) > 1e-13:
                du_sum += dl_u1[m] / lam_u1[m]
            if abs(lam_s0[m]) > 1e-13:
                ds_sum += dl_s0[m] / lam_s0[m]
        w = float(pw.flat[idx]) / float(N)
        fs_u1 += w * lu
        fs_s0 += w * ls
        # exact derivative sum_j dl_j * prod_{r!=j} lam_r
        if kn == 0:
            ph_u1 += w * lu * du_sum
            if idx != 0:
                eb0_u1 += w * lu
                amp = math.sqrt(float(pw.flat[idx]))
                if amp > max_b0: max_b0 = amp
        elif kn == 1:
            # only the single half-mode factor has lam_u1 == 0
            t2 = idx; pl = 1.0; d_h = 0.0
            for _ in range(n):
                m = t2 % q; t2 //= q
                if m == half or m == q - half:
                    d_h = dl_u1[m]
                else:
                    pl *= lam_u1[m]
            ph_u1 += w * d_h * pl
            eb1 += float(pw.flat[idx]) * prod_non
        # s0 exact derivative (no zero-modes for s0 > u1)
        if abs(s0 - u1) > 1e-13:
            ph_s0 += w * ls * ds_sum
    if abs(s0 - u1) <= 1e-13:
        ph_s0 = ph_u1
    bm_u1 = ph_u1 / (float(n) * fs_u1)
    bm_s0 = ph_s0 / (float(n) * fs_s0)
    eb1_norm = eb1 / (float(n) * lam0_u1)
    c0 = 2.0 * u1 / (1.0 + 2.0 * u1)
    vt = float(q) / lam0_u1
    eps_b0 = (float(n) * math.log(vt) + math.log(max(fs_u1, 1e-300))) / float(n)
    return {
        "bar_mu_u1": bm_u1,
        "bar_mu_s0": bm_s0,
        "E_B1": eb1_norm,
        "c0_minus_EB1": c0 - eb1_norm,
        "b1_id_err": abs(bm_u1 - (c0 - eb1_norm)),
        "E_B0_u1": eb0_u1,
        "max_phat_B0": max_b0,
        "eps_B0": eps_b0,
        "fs_u1": fs_u1,
        "fs_s0": fs_s0,
    }


def enumerate_p2_d4_polytope(q: int, u1: float, s0: float) -> dict:
    orbs, orb_sizes, modes, B = build_p2_d4_model(q)
    dim = len(modes)
    verts = []
    for comb in itertools.combinations(range(len(orbs)), dim):
        A = [B[i] for i in comb]
        rhs = [-1.0 for _ in comb]
        sol = solve_linear_small(A, rhs)
        if sol is None:
            continue
        p_orbs = [1.0 + sum(B[i][j] * sol[j] for j in range(dim)) for i in range(len(orbs))]
        if min(p_orbs) < -1e-11:
            continue
        # dedup
        dup = False
        for v in verts:
            if max(abs(sol[j] - v["coeffs"][j]) for j in range(dim)) < 1e-9:
                dup = True; break
        if dup:
            continue
        pg = coeffs_to_grid(sol, q, modes)
        assert abs(float(np.sum(pg)) - 1.0) < 1e-13
        st = b1_shell_stats_py(pg, q, 2, u1, s0)
        assert st["max_phat_B0"] < 1e-13
        verts.append({
            "coeffs": [float(x) for x in sol],
            "p_orbs": [float(max(0.0, v) / float(q * q)) for v in p_orbs],
            "zero_orbs": [list(orbs[i]) for i in range(len(orbs)) if p_orbs[i] <= 1e-9],
            "supp": int(np.sum(pg > 1e-11)),
            **st,
        })
    verts.sort(key=lambda r: (r["bar_mu_u1"], r["bar_mu_s0"]))
    return {
        "q": q, "dim": dim, "modes": [list(m) for m in modes],
        "orbs": [list(o) for o in orbs], "orb_sizes": orb_sizes,
        "n_combos": math.comb(len(orbs), dim),
        "n_vertices": len(verts),
        "vertices": verts,
    }


C_M79B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define PI_VAL 3.1415926535897932384626433832795

static int dft_ready = 0;
static double C5[5][5], S5[5][5], C7[7][7], S7[7][7];

static void init_dft(void) {
    if (dft_ready) return;
    for (int k = 0; k < 5; k++) for (int x = 0; x < 5; x++) {
        double a = 2.0 * PI_VAL * (double)((k * x) % 5) / 5.0;
        C5[k][x] = cos(a); S5[k][x] = sin(a);
    }
    for (int k = 0; k < 7; k++) for (int x = 0; x < 7; x++) {
        double a = 2.0 * PI_VAL * (double)((k * x) % 7) / 7.0;
        C7[k][x] = cos(a); S7[k][x] = sin(a);
    }
    dft_ready = 1;
}

static void proj_simplex(int N, const double *y, double *x, double *v, double *vt, double *cand, int par) {
    double ymax = -1e300; int imax = 0;
    for (int i = 0; i < N; i++) if (y[i] > ymax) { ymax = y[i]; imax = i; }
    double lo = ymax - 1.0; int M = 0;
    for (int i = 0; i < N; i++) if (y[i] > lo) cand[M++] = y[i];
    if (M <= 1) { memset(x, 0, (size_t)N * sizeof(double)); x[imax] = 1.0; return; }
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

static void fft_nd_q(double *re, double *im, int q, int n, int N, int inv, int par) {
    init_dft();
    double sgn = inv ? 1.0 : -1.0;
    int stride = 1;
    for (int j = n - 1; j >= 0; j--) {
        int block = stride * q, nblk = N / block;
        if (par && N >= 16807 && nblk >= 4) {
            #pragma omp parallel for schedule(static)
            for (int b = 0; b < nblk; b++) {
                int base = b * block;
                for (int r = 0; r < stride; r++) {
                    double ir[7], ii[7];
                    for (int x = 0; x < q; x++) { int ix = base + x * stride + r; ir[x] = re[ix]; ii[x] = im[ix]; }
                    for (int k = 0; k < q; k++) {
                        double sr = ir[0], si = ii[0];
                        for (int x = 1; x < q; x++) {
                            double c = (q == 7) ? C7[k][x] : C5[k][x];
                            double s = sgn * ((q == 7) ? S7[k][x] : S5[k][x]);
                            sr += ir[x] * c - ii[x] * s; si += ir[x] * s + ii[x] * c;
                        }
                        int ix = base + k * stride + r; re[ix] = sr; im[ix] = si;
                    }
                }
            }
        } else {
            for (int b = 0; b < nblk; b++) {
                int base = b * block;
                for (int r = 0; r < stride; r++) {
                    double ir[7], ii[7];
                    for (int x = 0; x < q; x++) { int ix = base + x * stride + r; ir[x] = re[ix]; ii[x] = im[ix]; }
                    for (int k = 0; k < q; k++) {
                        double sr = ir[0], si = ii[0];
                        for (int x = 1; x < q; x++) {
                            double c = (q == 7) ? C7[k][x] : C5[k][x];
                            double s = sgn * ((q == 7) ? S7[k][x] : S5[k][x]);
                            sr += ir[x] * c - ii[x] * s; si += ir[x] * s + ii[x] * c;
                        }
                        int ix = base + k * stride + r; re[ix] = sr; im[ix] = si;
                    }
                }
            }
        }
        stride *= q;
    }
    if (inv) {
        double invN = 1.0 / (double)N;
        #pragma omp parallel for schedule(static) if(par && N >= 16807)
        for (int i = 0; i < N; i++) { re[i] *= invN; im[i] *= invN; }
    }
}

/* Exact orthogonal projection onto V_{B_0^perp}: zero all k in B_0 \ {0} */
static void proj_b0_zero(int q, int n, int N, const double *x, double *out, double *re, double *im, const uint8_t *is_b0nz) {
    memcpy(re, x, (size_t)N * sizeof(double));
    memset(im, 0, (size_t)N * sizeof(double));
    fft_nd_q(re, im, q, n, N, 0, 0);
    for (int i = 0; i < N; i++) {
        if (is_b0nz[i]) { re[i] = 0.0; im[i] = 0.0; }
    }
    fft_nd_q(re, im, q, n, N, 1, 0);
    memcpy(out, re, (size_t)N * sizeof(double));
}

/* Dykstra projection onto Delta cap V_{B_0^perp} for small N (49, 343). Returns final diff. */
static double dykstra_proj_Pn(int q, int n, int N, const double *y, double *x,
                              const uint8_t *is_b0nz, double *p_d, double *q_d,
                              double *z, double *tmp, double *re, double *im,
                              double *sv, double *svt, double *scand, int max_it) {
    memcpy(x, y, (size_t)N * sizeof(double));
    memset(p_d, 0, (size_t)N * sizeof(double));
    memset(q_d, 0, (size_t)N * sizeof(double));
    double diff = 1e30;
    for (int it = 0; it < max_it; it++) {
        for (int i = 0; i < N; i++) tmp[i] = x[i] + p_d[i];
        proj_b0_zero(q, n, N, tmp, z, re, im, is_b0nz);
        for (int i = 0; i < N; i++) p_d[i] = tmp[i] - z[i];
        for (int i = 0; i < N; i++) tmp[i] = z[i] + q_d[i];
        proj_simplex(N, tmp, x, sv, svt, scand, 0);
        for (int i = 0; i < N; i++) q_d[i] = tmp[i] - x[i];
        diff = 0.0;
        for (int i = 0; i < N; i++) { double d = fabs(x[i] - z[i]); if (d > diff) diff = d; }
        if (diff < 1e-13) break;
    }
    return diff;
}

static void step_1d_q(const double *src, double *dst, int N, int q, int stride, double s0, int par) {
    int blk = stride * q, nblk = N / blk;
    if (par && N >= 16807 && nblk >= 8) {
        #pragma omp parallel for schedule(static)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1, cm = (c == 0) ? (q - 1) : c - 1;
                const double *sc = src + base + c * stride, *sp = src + base + cp * stride, *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1, cm = (c == 0) ? (q - 1) : c - 1;
                const double *sc = src + base + c * stride, *sp = src + base + cp * stride, *sm = src + base + cm * stride;
                double *dc = dst + base + c * stride;
                for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
            }
        }
    }
}

static void step_1d_fused(const double *gsrc, const double *hsrc, double *gdst, double *hdst,
                          int N, int q, int stride, double s0, int par) {
    int blk = stride * q, nblk = N / blk;
    if (par && N >= 16807 && nblk >= 8) {
        #pragma omp parallel for schedule(static)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1, cm = (c == 0) ? (q - 1) : c - 1;
                const double *gc = gsrc + base + c * stride, *gp = gsrc + base + cp * stride, *gm = gsrc + base + cm * stride;
                const double *hc = hsrc + base + c * stride, *hp = hsrc + base + cp * stride, *hm = hsrc + base + cm * stride;
                double *gd = gdst + base + c * stride, *hd = hdst + base + c * stride;
                for (int r = 0; r < stride; r++) {
                    double gsum = s0 * (gp[r] + gm[r]);
                    gd[r] = gc[r] + gsum; hd[r] = hc[r] + s0 * (hp[r] + hm[r]) + gsum;
                }
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1, cm = (c == 0) ? (q - 1) : c - 1;
                const double *gc = gsrc + base + c * stride, *gp = gsrc + base + cp * stride, *gm = gsrc + base + cm * stride;
                const double *hc = hsrc + base + c * stride, *hp = hsrc + base + cp * stride, *hm = hsrc + base + cm * stride;
                double *gd = gdst + base + c * stride, *hd = hdst + base + c * stride;
                for (int r = 0; r < stride; r++) {
                    double gsum = s0 * (gp[r] + gm[r]);
                    gd[r] = gc[r] + gsum; hd[r] = hc[r] + s0 * (hp[r] + hm[r]) + gsum;
                }
            }
        }
    }
}

static void apply_K_q(const double *x, double *y, int q, int n, int N, double s0, double *buf, int par) {
    int st = 1; const double *cur = x; double *dst = (n % 2 == 1) ? y : buf;
    for (int j = n - 1; j >= 0; j--) {
        step_1d_q(cur, dst, N, q, st, s0, par);
        cur = dst; dst = (cur == y) ? buf : y; st *= q;
    }
}

static void apply_K_and_dK_fused(const double *x, double *g, double *h, double *b1, double *b2,
                                 int q, int n, int N, double s0, int par) {
    double *g0 = (n % 2 == 1) ? g : b1;
    double *h0 = (n % 2 == 1) ? h : b2;
    int st = 1, blk = st * q, nblk = N / blk;
    if (par && N >= 16807 && nblk >= 8) {
        #pragma omp parallel for schedule(static)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1, cm = (c == 0) ? (q - 1) : c - 1;
                const double *xc = x + base + c * st, *xp = x + base + cp * st, *xm = x + base + cm * st;
                double *og = g0 + base + c * st, *oh = h0 + base + c * st;
                for (int r = 0; r < st; r++) {
                    double gs = s0 * (xp[r] + xm[r]);
                    og[r] = xc[r] + gs; oh[r] = gs;
                }
            }
        }
    } else {
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1, cm = (c == 0) ? (q - 1) : c - 1;
                const double *xc = x + base + c * st, *xp = x + base + cp * st, *xm = x + base + cm * st;
                double *og = g0 + base + c * st, *oh = h0 + base + c * st;
                for (int r = 0; r < st; r++) {
                    double gs = s0 * (xp[r] + xm[r]);
                    og[r] = xc[r] + gs; oh[r] = gs;
                }
            }
        }
    }
    const double *gc = g0, *hc = h0;
    double *gd = (gc == g) ? b1 : g, *hd = (hc == h) ? b2 : h;
    st *= q;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_fused(gc, hc, gd, hd, N, q, st, s0, par);
        gc = gd; hc = hd;
        gd = (gc == g) ? b1 : g; hd = (hc == h) ? b2 : h;
        st *= q;
    }
}

/* Exact projected gradient on P_n = Delta cap V_{B_0^perp} using Dykstra (for n=2,3) */
void m79b_opt_Pn_dykstra(int q, int n, double s0, double *p, int max_iters, double *out_st /* [4]: bm, fs, kkt, max_b0 */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    int half = q / 2;
    uint8_t *is_b0nz = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));
    for (int i = 1; i < N; i++) {
        int t = i, kn = 0;
        for (int j = 0; j < n; j++) { int m = t % q; t /= q; if (m == half || m == q - half) kn++; }
        if (kn == 0) is_b0nz[i] = 1;
    }
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double)), *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *grad = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double)), *pt = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double)), *pd = (double *)malloc((size_t)N * sizeof(double));
    double *qd = (double *)malloc((size_t)N * sizeof(double)), *z = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double)), *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)malloc((size_t)N * sizeof(double)), *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double)), *sc = (double *)malloc((size_t)N * sizeof(double));

    dykstra_proj_Pn(q, n, N, p, pt, is_b0nz, pd, qd, z, tmp, re, im, sv, svt, sc, 2500);
    memcpy(p, pt, (size_t)N * sizeof(double));

    double bm = 0.0, fs = 0.0, ph = 0.0;
    apply_K_and_dK_fused(p, gs, hs, b1, b2, q, n, N, s0, 0);
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    bm = ph / ((double)n * fs);
    double c1 = 2.0 / ((double)n * fs), nbm = (double)n * bm;
    for (int i = 0; i < N; i++) grad[i] = c1 * (hs[i] - nbm * gs[i]);

    double hist[8]; for (int k = 0; k < 8; k++) hist[k] = bm;
    double alpha = 0.25;
    for (int it = 0; it < max_iters; it++) {
        double ref = hist[0]; for (int k = 1; k < 8; k++) if (hist[k] > ref) ref = hist[k];
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 18; bt++) {
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
            double pdiff = dykstra_proj_Pn(q, n, N, y, pt, is_b0nz, pd, qd, z, tmp, re, im, sv, svt, sc, 2000);
            if (pdiff > 1e-10) {
                a_try *= 0.35; if (a_try < 1e-13) break;
                continue;
            }
            double gd = 0.0, sn2 = 0.0;
            for (int i = 0; i < N; i++) { double d = pt[i] - p[i]; gd += grad[i] * d; sn2 += d * d; }
            if (sqrt(sn2) < 1e-13 * a_try) { acc = 0; break; }
            apply_K_and_dK_fused(pt, gs, hs, b1, b2, q, n, N, s0, 0);
            double fst = 0.0, pht = 0.0;
            for (int i = 0; i < N; i++) { fst += pt[i] * gs[i]; pht += pt[i] * hs[i]; }
            double bmt = pht / ((double)n * fst);
            if (bmt <= ref + 1e-4 * gd || bmt < bm - 1e-15) {
                memcpy(pp, p, (size_t)N * sizeof(double));
                memcpy(gp, grad, (size_t)N * sizeof(double));
                memcpy(p, pt, (size_t)N * sizeof(double));
                bm = bmt; fs = fst;
                c1 = 2.0 / ((double)n * fs); nbm = (double)n * bm;
                for (int i = 0; i < N; i++) grad[i] = c1 * (hs[i] - nbm * gs[i]);
                hist[(it + 1) & 7] = bm;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                for (int i = 0; i < N; i++) { double si = p[i] - pp[i], yi = grad[i] - gp[i]; ss += si * si; sy += si * yi; yy += yi * yi; }
                if (sy > 1e-30 && ss > 1e-30) {
                    alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy);
                    if (alpha > 5.0) alpha = 5.0; if (alpha < 1e-7) alpha = 1e-7;
                } else alpha = fmin(5.0, a_try * 1.5);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-13) break;
        }
        if (!acc) break;
    }
    /* Final feasibility polish + exact projected step residual & max |phat(B_0\0)| */
    memcpy(re, p, (size_t)N * sizeof(double)); memset(im, 0, (size_t)N * sizeof(double));
    fft_nd_q(re, im, q, n, N, 0, 0);
    double mb0 = 0.0;
    for (int i = 1; i < N; i++) if (is_b0nz[i]) { double a = hypot(re[i], im[i]); if (a > mb0) mb0 = a; }
    if (mb0 > 1e-11) {
        dykstra_proj_Pn(q, n, N, p, pt, is_b0nz, pd, qd, z, tmp, re, im, sv, svt, sc, 2500);
        memcpy(p, pt, (size_t)N * sizeof(double));
        apply_K_and_dK_fused(p, gs, hs, b1, b2, q, n, N, s0, 0);
        double fst = 0.0, pht = 0.0;
        for (int i = 0; i < N; i++) { fst += p[i] * gs[i]; pht += p[i] * hs[i]; }
        fs = fst; bm = pht / ((double)n * fs);
        c1 = 2.0 / ((double)n * fs); nbm = (double)n * bm;
        for (int i = 0; i < N; i++) grad[i] = c1 * (hs[i] - nbm * gs[i]);
        memcpy(re, p, (size_t)N * sizeof(double)); memset(im, 0, (size_t)N * sizeof(double));
        fft_nd_q(re, im, q, n, N, 0, 0);
        mb0 = 0.0;
        for (int i = 1; i < N; i++) if (is_b0nz[i]) { double a = hypot(re[i], im[i]); if (a > mb0) mb0 = a; }
    }
    for (int i = 0; i < N; i++) y[i] = p[i] - 0.5 * grad[i];
    dykstra_proj_Pn(q, n, N, y, pt, is_b0nz, pd, qd, z, tmp, re, im, sv, svt, sc, 2000);
    double sn = 0.0; for (int i = 0; i < N; i++) { double d = pt[i] - p[i]; sn += d * d; }
    out_st[0] = bm; out_st[1] = fs; out_st[2] = sqrt(sn); out_st[3] = mb0;

    free(is_b0nz); free(gs); free(hs); free(b1); free(b2); free(grad); free(gp);
    free(pp); free(pt); free(y); free(pd); free(qd); free(z); free(tmp); free(re); free(im);
    free(sv); free(svt); free(sc);
}

static double eval_rev_alm(const double *p, int q, int n, int N, double s0, double u1, double vt,
                           double lam, double rho, int par,
                           double *grad, double *gs, double *hs, double *gu, double *b1, double *b2,
                           double *out_bm, double *out_ep, double *out_fs, double *out_fu) {
    apply_K_and_dK_fused(p, gs, hs, b1, b2, q, n, N, s0, par);
    apply_K_q(p, gu, q, n, N, u1, b1, par);
    double fs = 0.0, ph = 0.0, fu = 0.0;
    #pragma omp parallel for reduction(+:fs,ph,fu) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; fu += p[i] * gu[i]; }
    double nf = (double)n * fs;
    double bm = (nf > 1e-30) ? (ph / nf) : 0.0;
    double ep = (fu > 1e-300) ? (((double)n * log(vt) + log(fu)) / (double)n) : 0.0;
    double u = lam + rho * ep;
    double w = (u > 0.0) ? u : 0.0;
    double phi = bm + (w * w - lam * lam) / (2.0 * rho);
    double c1 = (nf > 1e-30) ? (2.0 / nf) : 0.0;
    double nbm = (double)n * bm;
    double c2 = (fu > 1e-300) ? (2.0 * w / ((double)n * fu)) : 0.0;
    #pragma omp parallel for schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) grad[i] = c1 * (hs[i] - nbm * gs[i]) + c2 * gu[i];
    *out_bm = bm; *out_ep = ep; *out_fs = fs; *out_fu = fu;
    return phi;
}

void m79b_eval_alm_grad(const double *p, int q, int n, double s0, double u1, double vt,
                        double lam, double rho, double *out_sc, double *out_grad) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *gu = (double *)malloc((size_t)N * sizeof(double)), *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0;
    out_sc[0] = eval_rev_alm(p, q, n, N, s0, u1, vt, lam, rho, 0, out_grad, gs, hs, gu, b1, b2, &bm, &ep, &fs, &fu);
    out_sc[1] = bm; out_sc[2] = ep; out_sc[3] = fs; out_sc[4] = fu;
    free(gs); free(hs); free(gu); free(b1); free(b2);
}

void m79b_solve_rev_alm(int q, int n, double s0, double u1, double vt, int par, double *p,
                        int alm_stages, int sub_steps, double *out_st /* [6]: bm, eps, fs, fu, kkt, lam */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *grad = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double)), *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double)), *y = (double *)malloc((size_t)N * sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *gu = (double *)malloc((size_t)N * sizeof(double)), *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double)), *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    double lam = 0.0, rho = 50.0, prev_viol = 1e30;
    double bm = 0.0, ep = 0.0, fs = 0.0, fu = 0.0, kkt = 1e30;
    for (int os = 0; os < alm_stages; os++) {
        double phi = eval_rev_alm(p, q, n, N, s0, u1, vt, lam, rho, par, grad, gs, hs, gu, b1, b2, &bm, &ep, &fs, &fu);
        double hist[8]; for (int k = 0; k < 8; k++) hist[k] = phi;
        double alpha = fmin(0.5, 1.0 / (rho * 0.25 + 1.0));
        for (int it = 0; it < sub_steps; it++) {
            double pg = 0.0;
            #pragma omp parallel for reduction(+:pg) schedule(static) if(par && N >= 16807)
            for (int i = 0; i < N; i++) pg += p[i] * grad[i];
            double rk = -1e30, rs = 0.0;
            #pragma omp parallel for reduction(max:rk,rs) schedule(static) if(par && N >= 16807)
            for (int i = 0; i < N; i++) {
                double di = pg - grad[i];
                if (di > rk) rk = di;
                if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
            }
            kkt = (rk > rs) ? rk : rs;
            if (kkt <= 1e-9) break;
            double ref = hist[0]; for (int k = 1; k < 8; k++) if (hist[k] > ref) ref = hist[k];
            double a_try = alpha; int acc = 0;
            for (int bt = 0; bt < 16; bt++) {
                #pragma omp parallel for schedule(static) if(par && N >= 16807)
                for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
                proj_simplex(N, y, pt, sv, svt, scand, par);
                double gd = 0.0;
                #pragma omp parallel for reduction(+:gd) schedule(static) if(par && N >= 16807)
                for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
                double bmt = 0.0, ept = 0.0, fst = 0.0, fut = 0.0;
                double phit = eval_rev_alm(pt, q, n, N, s0, u1, vt, lam, rho, par, gt, gs, hs, gu, b1, b2, &bmt, &ept, &fst, &fut);
                if (phit <= ref + 1e-4 * gd || phit < phi - 1e-15) {
                    memcpy(pp, p, (size_t)N * sizeof(double)); memcpy(gp, grad, (size_t)N * sizeof(double));
                    memcpy(p, pt, (size_t)N * sizeof(double)); memcpy(grad, gt, (size_t)N * sizeof(double));
                    phi = phit; bm = bmt; ep = ept; fs = fst; fu = fut;
                    hist[(it + 1) & 7] = phi;
                    double ss = 0.0, sy = 0.0, yy = 0.0;
                    #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && N >= 16807)
                    for (int i = 0; i < N; i++) {
                        double si = p[i] - pp[i], yi = grad[i] - gp[i];
                        ss += si * si; sy += si * yi; yy += yi * yi;
                    }
                    if (sy > 1e-30 && ss > 1e-30) {
                        alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy);
                        if (alpha > 1e3) alpha = 1e3; if (alpha < 1e-10) alpha = 1e-10;
                    } else alpha = fmin(1e3, a_try * 1.5);
                    acc = 1; break;
                }
                a_try *= 0.35; if (a_try < 1e-14) break;
            }
            if (!acc) break;
        }
        double u = lam + rho * ep;
        lam = (u > 0.0) ? u : 0.0;
        if (ep <= 1e-10 && kkt <= 1e-7) break;
        if (ep > 1e-10 && ep > 0.3 * prev_viol) rho = fmin(1e10, rho * 5.0);
        prev_viol = (ep > 0.0) ? ep : 0.0;
    }
    eval_rev_alm(p, q, n, N, s0, u1, vt, lam, rho, par, grad, gs, hs, gu, b1, b2, &bm, &ep, &fs, &fu);
    double pg = 0.0;
    for (int i = 0; i < N; i++) pg += p[i] * grad[i];
    double rk = -1e30, rs = 0.0;
    for (int i = 0; i < N; i++) {
        double di = pg - grad[i]; if (di > rk) rk = di; if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
    }
    kkt = (rk > rs) ? rk : rs;
    out_st[0] = bm; out_st[1] = ep; out_st[2] = fs; out_st[3] = fu; out_st[4] = kkt; out_st[5] = lam;

    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(gu); free(b1); free(b2); free(sv); free(svt); free(scand);
}

/* Exact nd DFT B_1-shell & B_0 diagnostic (supports C_7^6, N=117,649 with OpenMP) */
void m79b_b1_diag_nd(const double *p, int q, int n, double u1, int par, double *out_v /* [4]: E_B1, E_B0_u1, max_phat_B0, fs_u1 */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    memcpy(re, p, (size_t)N * sizeof(double));
    fft_nd_q(re, im, q, n, N, 0, par);

    int half = q / 2;
    double lam_tab[7];
    for (int m = 0; m < q; m++) lam_tab[m] = 1.0 + 2.0 * u1 * cos(2.0 * PI_VAL * (double)m / (double)q);
    double lam0 = lam_tab[0];
    double eb1 = 0.0, eb0 = 0.0, mb0 = 0.0, fsu = 0.0;
    #pragma omp parallel for reduction(+:eb1,eb0,fsu) reduction(max:mb0) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) {
        int t = i, kn = 0; double lm = 1.0, pn = 1.0;
        for (int j = 0; j < n; j++) {
            int m = t % q; t /= q;
            lm *= lam_tab[m];
            if (m == half || m == q - half) kn++;
            else pn *= (lam_tab[m] / lam0);
        }
        double pw_raw = re[i] * re[i] + im[i] * im[i];
        double pw = pw_raw / (double)N;
        fsu += pw * lm;
        if (i != 0 && kn == 0) {
            eb0 += pw * lm;
            double amp = hypot(re[i], im[i]);
            if (amp > mb0) mb0 = amp;
        } else if (kn == 1) {
            eb1 += pw_raw * pn;
        }
    }
    out_v[0] = eb1 / ((double)n * lam0);
    out_v[1] = eb0;
    out_v[2] = mb0;
    out_v[3] = fsu;
    free(re); free(im);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m79b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m79b_engine.c"
    so_path = tmp_dir / "m79b_engine.so"
    c_path.write_text(C_M79B_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)], check=True)
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    lib._tmp_dir = tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    lib.m79b_opt_Pn_dykstra.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, dp, ctypes.c_int, dp]
    lib.m79b_eval_alm_grad.argtypes = [dp, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, dp, dp]
    lib.m79b_solve_rev_alm.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, ctypes.c_int, ctypes.c_int, dp]
    lib.m79b_b1_diag_nd.argtypes = [dp, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp]
    return lib


def make_indicator(pts: list[tuple[int, ...]], q: int, n: int) -> np.ndarray:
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


def refine_p2_d4_s0580(poly: dict, u1: float, s0: float) -> dict:
    """Exact 4D projected gradient refinement over P_2^{D_4}(C_7) at s_0 = 0.580."""
    q = poly["q"]
    modes = [tuple(m) for m in poly["modes"]]
    best_v = poly["vertices"][0]
    best_c = list(best_v["coeffs"])
    best_bm = best_v["bar_mu_s0"]
    # Also scan 1D segment of optimal u_1 minimizers by varying d = coeffs[-1]
    orbs, _, _, B = build_p2_d4_model(q)
    dim = len(modes)
    d_lo, d_hi = -1e30, 1e30
    for i in range(len(orbs)):
        base = 1.0 + sum(B[i][j] * best_c[j] for j in range(dim - 1))
        coeff_d = B[i][dim - 1]
        if coeff_d > 1e-12:
            d_lo = max(d_lo, -base / coeff_d)
        elif coeff_d < -1e-12:
            d_hi = min(d_hi, -base / coeff_d)
    seg_pts = []
    if d_lo < d_hi:
        for t in np.linspace(0.0, 1.0, 21):
            c_try = list(best_c[:-1]) + [float((1.0 - t) * d_lo + t * d_hi)]
            pg = coeffs_to_grid(c_try, q, modes)
            st = b1_shell_stats_py(pg, q, 2, u1, s0)
            seg_pts.append({"d": c_try[-1], "bar_mu_u1": st["bar_mu_u1"], "bar_mu_s0": st["bar_mu_s0"], "min_p": float(np.min(pg))})
            if st["bar_mu_s0"] < best_bm:
                best_bm = st["bar_mu_s0"]; best_c = c_try
    # Also check all vertices sorted by bar_mu_s0
    verts_s0 = sorted(poly["vertices"], key=lambda r: r["bar_mu_s0"])
    if verts_s0[0]["bar_mu_s0"] < best_bm:
        best_bm = verts_s0[0]["bar_mu_s0"]; best_c = list(verts_s0[0]["coeffs"])
    # Check local 4D simplex-like coordinate descent across top 5 vertices for interior s_0 optimality
    # Convex hull sampling of top vertices
    top = [np.array(v["coeffs"], dtype=np.float64) for v in verts_s0[:12]]
    rng = np.random.default_rng(79022)
    for _ in range(400):
        w = rng.random(len(top)) ** 2; w /= w.sum()
        c_try = np.zeros(dim, dtype=np.float64)
        for wi, vi in zip(w, top):
            c_try += wi * vi
        pg = coeffs_to_grid(list(c_try), q, modes)
        if float(np.min(pg)) < -1e-12:
            continue
        st = b1_shell_stats_py(pg, q, 2, u1, s0)
        if st["bar_mu_s0"] < best_bm - 1e-14:
            best_bm = st["bar_mu_s0"]; best_c = [float(x) for x in c_try]
    # Fine pattern search in 4D around best_c inside P_2^{D_4}
    step = 0.05
    c_cur = np.array(best_c, dtype=np.float64)
    val_cur = best_bm
    for _ in range(45):
        improved = False
        for d in range(dim):
            for sgn in (1.0, -1.0):
                c_try = c_cur.copy(); c_try[d] += sgn * step
                pg = coeffs_to_grid(list(c_try), q, modes)
                if float(np.min(pg)) < -1e-13:
                    continue
                v = b1_shell_stats_py(pg, q, 2, u1, s0)["bar_mu_s0"]
                if v < val_cur - 1e-15:
                    val_cur = v; c_cur = c_try; improved = True
        if not improved:
            step *= 0.5
    pg_best = coeffs_to_grid(list(c_cur), q, modes)
    st_best = b1_shell_stats_py(pg_best, q, 2, u1, s0)
    return {
        "best_vertex_u1": best_v,
        "best_vertex_s0580": verts_s0[0],
        "d_segment_at_u1_opt": {"d_lo": float(d_lo), "d_hi": float(d_hi), "samples": [seg_pts[0], seg_pts[len(seg_pts)//2], seg_pts[-1]] if seg_pts else []},
        "best_interior_s0580": {
            "coeffs": [float(x) for x in c_cur],
            "p_orbs": [float(max(0.0, 1.0 + sum(B[i][j] * c_cur[j] for j in range(dim))) / float(q * q)) for i in range(len(orbs))],
            "zero_orbs": [list(orbs[i]) for i in range(len(orbs)) if 1.0 + sum(B[i][j] * c_cur[j] for j in range(dim)) <= 1e-9],
            "supp": int(np.sum(pg_best > 1e-11)),
            **st_best,
        },
        "p_grid_s0580": pg_best,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m79b] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)

    try:
        # 1. Exact P_2^{D_4} polytope vertex enumeration on C_5^2 and C_7^2
        #    (Plus direct I_5 chiral control check on C_5^2)
        i5_st = b1_shell_stats_py(make_indicator([(t, (2 * t) % 5) for t in range(5)], 5, 2), 5, 2, U1_C5, 0.650)
        assert abs(i5_st["bar_mu_u1"]) < 1e-14 and i5_st["b1_id_err"] < 1e-14
        poly_c5 = enumerate_p2_d4_polytope(5, U1_C5, 0.650)
        assert max(v["b1_id_err"] for v in poly_c5["vertices"]) < 1e-14
        poly_c7 = enumerate_p2_d4_polytope(7, U1_C7, 0.580)
        ref_c7 = refine_p2_d4_s0580(poly_c7, U1_C7, 0.580)
        p2_star_grid = ref_c7["p_grid_s0580"]
        assert max(v["b1_id_err"] for v in poly_c7["vertices"]) < 1e-13

        # 2. Central FD gradient check on ALM (C_7^2)
        rng = np.random.default_rng(79002)
        pt = np.ascontiguousarray(rng.random(49) + 0.1, dtype=np.float64); pt /= pt.sum()
        dv = rng.standard_normal(49); dv -= dv.mean(); dv /= math.sqrt(float(np.sum(dv * dv)))
        sc = np.zeros(5, dtype=np.float64); gr = np.zeros(49, dtype=np.float64)
        lib.m79b_eval_alm_grad(pt.ctypes.data_as(dp), 7, 2, 0.580, U1_C7, VT_C7, 2.0, 100.0, sc.ctypes.data_as(dp), gr.ctypes.data_as(dp))
        an = float(np.sum(gr * dv))
        ep = 1e-7
        sc1 = np.zeros(5, dtype=np.float64); sc2 = np.zeros(5, dtype=np.float64); gt = np.zeros(49, dtype=np.float64)
        lib.m79b_eval_alm_grad(np.ascontiguousarray(pt + ep * dv).ctypes.data_as(dp), 7, 2, 0.580, U1_C7, VT_C7, 2.0, 100.0, sc1.ctypes.data_as(dp), gt.ctypes.data_as(dp))
        lib.m79b_eval_alm_grad(np.ascontiguousarray(pt - ep * dv).ctypes.data_as(dp), 7, 2, 0.580, U1_C7, VT_C7, 2.0, 100.0, sc2.ctypes.data_as(dp), gt.ctypes.data_as(dp))
        fd = (sc1[0] - sc2[0]) / (2.0 * ep)
        fd_err = abs(an - fd) / max(1e-12, abs(fd))
        assert fd_err < 1e-7

        # 3. Dykstra P_2 feasibility & B_1-shell check (from I_10 and random start)
        i10_t = make_indicator([(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], 7, 2)
        rp_t = rng.random(49) ** 2; rp_t /= rp_t.sum()
        for nm_t, p_t in [("I10", i10_t), ("rand", rp_t)]:
            pc_t = np.ascontiguousarray(p_t.copy(), dtype=np.float64)
            st_t = np.zeros(4, dtype=np.float64)
            lib.m79b_opt_Pn_dykstra(7, 2, U1_C7, pc_t.ctypes.data_as(dp), 400, st_t.ctypes.data_as(dp))
            b1_t = b1_shell_stats_py(pc_t, 7, 2, U1_C7, 0.580)
            assert st_t[3] < 1e-10, f"Dykstra {nm_t} maxB0={st_t[3]}"
            assert b1_t["b1_id_err"] < 1e-10, f"Dykstra {nm_t} b1_err={b1_t['b1_id_err']}"
            assert st_t[0] > 0.15, f"Dykstra {nm_t} bm={st_t[0]}"

        print(
            f"[m79b] Self-test PASS: fd={fd_err:.2e} | C5^2 verts={poly_c5['n_vertices']} min_u1={poly_c5['vertices'][0]['bar_mu_u1']:.2e} | "
            f"C7^2 verts={poly_c7['n_vertices']} best_v_u1={ref_c7['best_vertex_u1']['bar_mu_u1']:.8f} best_s058={ref_c7['best_interior_s0580']['bar_mu_s0']:.8f} "
            f"b1_err={ref_c7['best_interior_s0580']['b1_id_err']:.2e} | dyk_ok=1",
            flush=True,
        )
        if args.selftest:
            print("[m79b] --selftest complete!", flush=True)
            return

        # 3. Exact B_1-shell identity check on C_7^{1..4} saved_face from Move 78 and C_5^4 KF_chiral
        m78b = json.loads(IN_M78B.read_text(encoding="utf-8"))
        b1_verify = {}
        c5_4_pts = [tuple(int(x) for x in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
        p_c5_4 = make_indicator(c5_4_pts, 5, 4)
        dv5 = np.zeros(4, dtype=np.float64)
        lib.m79b_b1_diag_nd(p_c5_4.ctypes.data_as(dp), 5, 4, U1_C5, 0, dv5.ctypes.data_as(dp))
        c0_c5 = 2.0 * U1_C5 / (1.0 + 2.0 * U1_C5)
        b1_verify["C5_4_KF_chiral"] = {"E_B1": float(dv5[0]), "c0_minus_EB1": float(c0_c5 - dv5[0]), "max_phat_B0": float(dv5[2])}
        for k in ("C7_2_delta0", "C7_3_delta0"):
            pk = np.array(m78b["saved_face"][k]["p"], dtype=np.float64)
            n = int(m78b["saved_face"][k]["n"])
            b1_verify[k] = b1_shell_stats_py(pk, 7, n, U1_C7, 0.580)
        p4_78 = np.array(m78b["saved_face"]["C7_4_delta0"]["p"], dtype=np.float64)
        dv4 = np.zeros(4, dtype=np.float64)
        lib.m79b_b1_diag_nd(p4_78.ctypes.data_as(dp), 7, 4, U1_C7, 0, dv4.ctypes.data_as(dp))
        c0_c7 = 2.0 * U1_C7 / (1.0 + 2.0 * U1_C7)
        b1_verify["C7_4_delta0"] = {"E_B1": float(dv4[0]), "c0_minus_EB1": float(c0_c7 - dv4[0]), "E_B0_u1": float(dv4[1]), "max_phat_B0": float(dv4[2])}
        hp3 = make_indicator([(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 2 * y + 4 * z) % 7 == 0], 7, 3)
        b1_verify["C7_3_Hperp"] = b1_shell_stats_py(hp3, 7, 3, U1_C7, 0.580)
        b1_verify["C7_1_unif"] = b1_shell_stats_py(np.full(7, 1.0 / 7.0), 7, 1, U1_C7, 0.580)
        print(f"[79-B1] B1 identity C5_4={b1_verify['C5_4_KF_chiral']['c0_minus_EB1']:.2e} C7_2={b1_verify['C7_2_delta0']['b1_id_err']:.2e} C7_3={b1_verify['C7_3_delta0']['b1_id_err']:.2e} Hperp={b1_verify['C7_3_Hperp']['bar_mu_u1']:.6f}", flush=True)

        # 4. Unrestricted 24D P_2 global audit (200 starts) at s_0 = u_1 and s_0 = 0.580
        i10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
        def opt_pn_multi(q, n, s0, starts, max_it):
            best = None; best_p = None; best_src = ""
            for sname, p0 in starts:
                pc = np.ascontiguousarray(np.maximum(p0, 0.0), dtype=np.float64); pc /= pc.sum()
                st = np.zeros(4, dtype=np.float64)
                lib.m79b_opt_Pn_dykstra(q, n, s0, pc.ctypes.data_as(dp), max_it, st.ctypes.data_as(dp))
                if st[3] >= 1e-8:
                    continue
                if best is None or st[0] < best["bm"]:
                    best = {"bm": float(st[0]), "fs": float(st[1]), "proj_kkt": float(st[2]), "max_B0": float(st[3]), "supp": int(np.sum(pc > 1e-10))}
                    best_p = pc.copy(); best_src = sname
            assert best is not None and best_p is not None
            best["src"] = best_src
            return best, best_p

        # Also check C_7^2 optimal from m78b saved_face inside starts_p2!
        p2_m78 = np.array(m78b["saved_face"]["C7_2_delta0"]["p"], dtype=np.float64)
        starts_p2 = [("p2_m78", p2_m78), ("p2_d4", p2_star_grid), ("unif", np.full(49, 1.0 / 49.0))]
        for k in range(150):
            rp = rng.random(49) ** (1.0 + 3.0 * (k % 3))
            starts_p2.append((f"rand_{k}", rp / rp.sum()))
        for k in range(20):
            shx, shy = int(rng.integers(0, 7)), int(rng.integers(0, 7))
            pts_sh = [((x + shx) % 7, (y + shy) % 7) for x, y in i10]
            pi = make_indicator(pts_sh, 7, 2)
            starts_p2.append((f"I10_sh_{k}", 0.9 * pi + 0.1 * rng.random(49) / 49.0))
        for k in range(20):
            noise = rng.random(49)
            starts_p2.append((f"p2_pert_{k}", 0.7 * p2_star_grid + 0.3 * (noise / noise.sum())))
        for k in range(8):
            sp = np.zeros(49, dtype=np.float64)
            idx_s = rng.choice(49, size=8 + k * 2, replace=False)
            sp[idx_s] = rng.random(len(idx_s)) + 0.1
            starts_p2.append((f"sparse_{k}", sp / sp.sum()))

        p2_24d_u1, p2_24d_u1_vec = opt_pn_multi(7, 2, U1_C7, starts_p2, 600)
        p2_24d_s058, p2_24d_s058_vec = opt_pn_multi(7, 2, 0.580, starts_p2, 600)
        p2_24d_s058_st = b1_shell_stats_py(p2_24d_s058_vec, 7, 2, U1_C7, 0.580)
        p2_d4_u1 = ref_c7["best_vertex_u1"]["bar_mu_u1"]
        p2_d4_s058 = ref_c7["best_interior_s0580"]["bar_mu_s0"]
        print(f"[79-B1] Unrestricted 24D P_2 (200 starts): u1={p2_24d_u1['bm']:.8f} vs D4={p2_d4_u1:.8f} (gap={p2_24d_u1['bm']-p2_d4_u1:+.2e}) | s058={p2_24d_s058['bm']:.8f} vs D4={p2_d4_s058:.8f} (gap={p2_24d_s058['bm']-p2_d4_s058:+.2e}) b1_err={p2_24d_s058_st['b1_id_err']:.2e}", flush=True)

        # 5. Unrestricted 3D P_3 global audit (50 starts via fast ALM + exact Dykstra polish on winner)
        p3_78 = np.array(m78b["saved_face"]["C7_3_delta0"]["p"], dtype=np.float64)
        i33 = [tuple(int(x) for x in ln.split()) for ln in SEED_D3.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]
        p_i33 = make_indicator(i33, 7, 3)
        p2_unif = prod_vec(p2_24d_s058_vec, np.full(7, 1.0 / 7.0))
        starts_p3 = [("S87_m78", p3_78), ("Hperp", hp3), ("I33", p_i33), ("p2_unif", p2_unif), ("unif", np.full(343, 1.0 / 343.0))]
        for k in range(45):
            if k < 25:
                rp = rng.random(343) ** (1.0 + 3.0 * (k % 3))
                starts_p3.append((f"rand_{k}", rp / rp.sum()))
            elif k < 35:
                rp = rng.random(343); rp /= rp.sum()
                starts_p3.append((f"S87_pert_{k}", 0.7 * p3_78 + 0.3 * rp))
            else:
                rp = rng.random(343); rp /= rp.sum()
                starts_p3.append((f"Hp_pert_{k}", 0.6 * hp3 + 0.4 * rp))

        def opt_p3_alm_then_dykstra(s0: float):
            best_r = None; best_p = None; best_src = ""
            for sname, sp in starts_p3:
                pc = np.ascontiguousarray(np.maximum(sp, 0.0), dtype=np.float64); pc /= pc.sum()
                st = np.zeros(6, dtype=np.float64)
                lib.m79b_solve_rev_alm(7, 3, s0, U1_C7, VT_C7, 0, pc.ctypes.data_as(dp), 18, 800, st.ctypes.data_as(dp))
                if st[1] > 1e-6:
                    continue
                if best_r is None or st[0] < best_r[0]:
                    best_r = st.copy(); best_p = pc.copy(); best_src = sname
            assert best_r is not None and best_p is not None
            # Polish winner onto exact u_1-face via Dykstra
            pc_pol = best_p.copy()
            st_pol = np.zeros(4, dtype=np.float64)
            lib.m79b_opt_Pn_dykstra(7, 3, s0, pc_pol.ctypes.data_as(dp), 250, st_pol.ctypes.data_as(dp))
            if st_pol[3] < 1e-8:
                return {"bm": float(st_pol[0]), "fs": float(st_pol[1]), "proj_kkt": float(st_pol[2]), "max_B0": float(st_pol[3]), "supp": int(np.sum(pc_pol > 1e-10)), "src": best_src, "alm_bm": float(best_r[0]), "alm_eps": float(best_r[1]), "polished": True}, pc_pol
            dv3 = np.zeros(4, dtype=np.float64)
            lib.m79b_b1_diag_nd(best_p.ctypes.data_as(dp), 7, 3, U1_C7, 0, dv3.ctypes.data_as(dp))
            return {"bm": float(best_r[0]), "fs": float(best_r[2]), "proj_kkt": float(best_r[4]), "max_B0": float(dv3[2]), "supp": int(np.sum(best_p > 1e-10)), "src": best_src, "alm_bm": float(best_r[0]), "alm_eps": float(best_r[1]), "polished": False}, best_p

        p3_u1, p3_u1_vec = opt_p3_alm_then_dykstra(U1_C7)
        p3_s058, p3_s058_vec = opt_p3_alm_then_dykstra(0.580)
        p3_s058_st = b1_shell_stats_py(p3_s058_vec, 7, 3, U1_C7, 0.580)
        print(f"[79-B1] Unrestricted P_3 (50 starts): u1={p3_u1['bm']:.8f} [{p3_u1['src']}] | s058={p3_s058['bm']:.8f} [{p3_s058['src']}] maxB0={p3_s058['max_B0']:.2e} pol={int(p3_s058['polished'])}", flush=True)

        # 6. Part B2: Exact delta = 0 u_1-face floor on C_7^6 (N = 117,649) and C_5^4 control
        def solve_alm(q, n, s0, u1, vt, p_init, par):
            p = np.ascontiguousarray(np.maximum(p_init.copy(), 0.0), dtype=np.float64); p /= p.sum()
            st = np.zeros(6, dtype=np.float64)
            lib.m79b_solve_rev_alm(q, n, s0, u1, vt, par, p.ctypes.data_as(dp), 18, 1200, st.ctypes.data_as(dp))
            dv = np.zeros(4, dtype=np.float64)
            lib.m79b_b1_diag_nd(p.ctypes.data_as(dp), q, n, u1, par, dv.ctypes.data_as(dp))
            c0 = 2.0 * u1 / (1.0 + 2.0 * u1)
            return p, {
                "bar_mu": float(st[0]), "eps_B0": float(st[1]),
                "rate_s0": float(st[2]) ** (-1.0 / n), "rate_u1": float(st[3]) ** (-1.0 / n),
                "kkt": float(st[4]), "lam_alm": float(st[5]),
                "E_B1": float(dv[0]), "c0_minus_EB1": float(c0 - dv[0]),
                "E_B0_u1": float(dv[1]), "max_phat_B0": float(dv[2]),
                "supp_1e12": int(np.sum(p > 1e-12)),
                "feasible": bool(float(st[1]) <= 1e-6),
            }

        _, c5_4_alm_065 = solve_alm(5, 4, 0.650, U1_C5, VT_C5, p_c5_4, 0)
        _, c5_4_alm_u1 = solve_alm(5, 4, U1_C5, U1_C5, VT_C5, p_c5_4, 0)
        print(f"[79-B2 CTRL] C5^4 KF_chiral: @0.650 bm={c5_4_alm_065['bar_mu']:.2e} eps={c5_4_alm_065['eps_B0']:.2e} | @u1 bm={c5_4_alm_u1['bar_mu']:.2e}", flush=True)

        p2_sq = prod_vec(p2_24d_s058_vec, p2_24d_s058_vec)
        p2_cube = prod_vec(p2_sq, p2_24d_s058_vec)
        rp6 = rng.random(7 ** 6) ** 2; rp6 /= rp6.sum()
        p2_cube_pert = 0.90 * p2_cube + 0.10 * rp6
        p3_sq = prod_vec(p3_s058_vec, p3_s058_vec)
        hp_sq = prod_vec(hp3, hp3)
        d6_pts = [tuple(int(x) for x in pt) for pt in json.loads(SEED_D6.read_text(encoding="utf-8"))["points"]]
        assert len(d6_pts) == 1120
        p_i1120 = make_indicator(d6_pts, 7, 6)

        seeds6 = [
            ("P2_cube", p2_cube),
            ("P2_cube_pert", p2_cube_pert),
            ("P3_sq", p3_sq),
            ("Hperp_sq", hp_sq),
            ("I_1120", p_i1120),
            ("rand_entangled", rp6),
        ]

        c7_6_s058_rows = {}
        c7_6_u1_rows = {}
        best6_s058 = None; best6_s058_src = ""
        best6_u1 = None; best6_u1_src = ""
        for sname, sp in seeds6:
            p_s, r_s = solve_alm(7, 6, 0.580, U1_C7, VT_C7, sp, 1)
            r_s["src"] = sname
            c7_6_s058_rows[sname] = r_s
            if best6_s058 is None or (r_s["feasible"] and (not best6_s058["feasible"] or r_s["bar_mu"] < best6_s058["bar_mu"])):
                best6_s058 = r_s; best6_s058_src = sname
            _, r_u = solve_alm(7, 6, U1_C7, U1_C7, VT_C7, p_s, 1)
            r_u["src"] = sname
            r_u["b1_id_err"] = abs(r_u["bar_mu"] - r_u["c0_minus_EB1"])
            c7_6_u1_rows[sname] = r_u
            if best6_u1 is None or (r_u["feasible"] and (not best6_u1["feasible"] or r_u["bar_mu"] < best6_u1["bar_mu"])):
                best6_u1 = r_u; best6_u1_src = sname
            print(
                f"[79-B2] C7^6 [{sname:14s}]: @0.580 bm={r_s['bar_mu']:.6f} eps={r_s['eps_B0']:.2e} maxB0={r_s['max_phat_B0']:.2e} ok={int(r_s['feasible'])} | "
                f"@u1 bm={r_u['bar_mu']:.6f} b1_err={r_u['b1_id_err']:.2e}",
                flush=True,
            )

        out = {
            "meta": {
                "campaign": "move79-wiles-jn-beta-large-n-c7n7-n8-n10-and-p2-u1-face-optimality",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": time.perf_counter() - t0,
                "fd_grad_err": fd_err,
            },
            "poly_c5_d4": {k: v for k, v in poly_c5.items() if k != "vertices"} | {"i5_chiral_stats": i5_st, "best_vertex": poly_c5["vertices"][0], "top5": poly_c5["vertices"][:5]},
            "poly_c7_d4": {
                "q": poly_c7["q"], "dim": poly_c7["dim"], "modes": poly_c7["modes"],
                "orbs": poly_c7["orbs"], "orb_sizes": poly_c7["orb_sizes"],
                "n_combos": poly_c7["n_combos"], "n_vertices": poly_c7["n_vertices"],
                "top10_u1": poly_c7["vertices"][:10],
                "top10_s0580": sorted(poly_c7["vertices"], key=lambda r: r["bar_mu_s0"])[:10],
                "best_vertex_u1": ref_c7["best_vertex_u1"],
                "best_vertex_s0580": ref_c7["best_vertex_s0580"],
                "d_segment_at_u1_opt": ref_c7["d_segment_at_u1_opt"],
                "best_interior_s0580": ref_c7["best_interior_s0580"],
                "p2_star_grid": [float(x) for x in p2_star_grid],
            },
            "b1_verify": b1_verify,
            "p2_24d_audit": {
                "n_starts": len(starts_p2),
                "u1": p2_24d_u1,
                "s0580": p2_24d_s058,
                "s0580_b1_stats": p2_24d_s058_st,
                "gap_vs_d4_u1": float(p2_24d_u1["bm"] - p2_d4_u1),
                "gap_vs_d4_s0580": float(p2_24d_s058["bm"] - p2_d4_s058),
                "p2_u1_vec": [float(x) for x in p2_24d_u1_vec],
                "p2_s0580_vec": [float(x) for x in p2_24d_s058_vec],
            },
            "p3_audit": {
                "n_starts": len(starts_p3),
                "u1": p3_u1,
                "s0580": p3_s058,
                "s0580_b1_stats": p3_s058_st,
                "p3_s0580_vec": [float(x) for x in p3_s058_vec],
            },
            "c5_4_ctrl": {"s0650": c5_4_alm_065, "su1": c5_4_alm_u1},
            "c7_6_face": {
                "best_s0580": best6_s058,
                "best_u1": best6_u1,
                "s0580_seeds": c7_6_s058_rows,
                "u1_seeds": c7_6_u1_rows,
            },
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m79b] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} B) | {time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
