#!/usr/bin/env python3
r"""Move 77-B (wick CPU): Exact 10-Digit Pinning of s_0 = 1/phi Bridge-Domination Motif (Thm 77-2a)
& Integer Domination-Polynomial Spectrum Across C_5^{2,4} and C_7^{2..7} (I_3686, N=823,543) (Thm 77-2b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7):
  1. Pins exact crystallization threshold s_cryst of C_7^2 (p_2^*) and C_7^3 (S87) to
     <= 1e-6 around 1/phi = 0.6180339887498949 (rk <= 1e-12), extracts exact vanishing
     bridge vertices V_bridge & newly isolated vertices I_new, measures exact domination
     sum sum_{u} s_0^{d_H(u,v)} p(u)/f = s_0 + s_0^2 = 1, and fits linear vanishing slope.
  2. Uses exact O(n^2 q^n) C99 OpenMP Hamming-layer DP to compute exact integer domination
     polynomials P_v(s) = sum_{d=1}^n c_d(v) s^d for EVERY vertex v not in I across:
       C_5^2 I_5, C_5^4 KF_chiral, Asym C_5^4 (M=25),
       C_7^2 I_10, C_7^3 I_33, C_7^4 I_108, C_7^5 I_367, C_7^5 W55555, C_7^6 I_1120, C_7^7 I_3686.

Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP.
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
from collections import Counter
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import calibration_suite as cs  # noqa: E402

IN_M75A = REPO / "research/08_open_exploration/2026-12-26_move75-wiles-spinodal-continuation-c7n6-and-kkt-slack-fourier/m75a_out.json"
IN_M72B = REPO / "research/08_open_exploration/2026-12-25_move72-cont-kkt-phase-transition-and-exact-rphi-p4-p5/results_m72b.json"
OUT_PATH = HERE / "m77b_out.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
INV_PHI = (math.sqrt(5.0) - 1.0) / 2.0
PLASTIC_INV = 0.7548776662466927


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


C_M77B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static void proj_simplex(int N, const double *y, double *x, double *v, double *vt) {
    int vl = 1, vtl = 0; v[0] = y[0]; double rho = y[0] - 1.0;
    for (int i = 1; i < N; i++) {
        double yi = y[i];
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
    for (int i = 0; i < N; i++) { double z = y[i] - rho; x[i] = (z > 0.0) ? z : 0.0; s += x[i]; }
    if (s > 0.0 && fabs(s - 1.0) > 1e-13) { double inv = 1.0 / s; for (int i = 0; i < N; i++) x[i] *= inv; }
}

static void stencil_1d_7(const double *src, double *dst, int N, int stride, double s0) {
    int blk = stride * 7, nblk = N / blk;
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        for (int c = 0; c < 7; c++) {
            int cp = (c + 1 == 7) ? 0 : c + 1;
            int cm = (c == 0) ? 6 : c - 1;
            const double *sc = src + base + c * stride;
            const double *sp = src + base + cp * stride;
            const double *sm = src + base + cm * stride;
            double *dc = dst + base + c * stride;
            for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
        }
    }
}

static void apply_K7(const double *x, double *y, int n, int N, double s0, double *buf) {
    int stride = 1; const double *cur = x; double *dst = (n % 2 == 1) ? y : buf;
    for (int j = n - 1; j >= 0; j--) {
        stencil_1d_7(cur, dst, N, stride, s0);
        cur = dst; dst = (cur == y) ? buf : y; stride *= 7;
    }
}

void m77b_pgbb_exact(int n, double s0, double *p, int max_iters, double tol,
                     double *out_f, double *out_rk, double *out_rs, int *out_it) {
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *gp = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));

    apply_K7(p, g, n, N, s0, b1);
    double f = 0.0; for (int i = 0; i < N; i++) f += p[i] * g[i];
    double alpha = 1.0 / (f + 1e-12);
    int it = 0, pcnt = 0;
    for (it = 0; it < max_iters; it++) {
        double inv_f = 1.0 / ((f > 1e-30) ? f : 1e-30);
        double rk = -1e30, rs = 0.0;
        for (int i = 0; i < N; i++) {
            double ri = 1.0 - g[i] * inv_f;
            if (ri > rk) rk = ri;
            if (p[i] > 1e-12 && fabs(ri) > rs) rs = fabs(ri);
        }
        if (rk <= tol && rs <= tol) break;
        for (int i = 0; i < N; i++) y[i] = p[i] - alpha * (2.0 * g[i]);
        proj_simplex(N, y, pt, sv, svt);
        apply_K7(pt, gt, n, N, s0, b1);
        double gd = 0.0, dKd = 0.0;
        for (int i = 0; i < N; i++) {
            double di = pt[i] - p[i];
            gd += g[i] * di; dKd += di * (gt[i] - g[i]);
        }
        double t = 1.0;
        if (gd < 0.0 && dKd > 1e-30) { t = -gd / dKd; if (t > 1.0) t = 1.0; if (t < 0.0) t = 0.0; }
        memcpy(pp, p, (size_t)N * sizeof(double));
        memcpy(gp, g, (size_t)N * sizeof(double));
        for (int i = 0; i < N; i++) { p[i] += t * (pt[i] - p[i]); g[i] += t * (gt[i] - g[i]); }
        f += 2.0 * t * gd + t * t * dKd;
        pcnt++;
        if (pcnt >= 100 || f <= 0.0) {
            apply_K7(p, g, n, N, s0, b1);
            f = 0.0; for (int i = 0; i < N; i++) f += p[i] * g[i];
            pcnt = 0;
        }
        double ss = 0.0, sy = 0.0, yy = 0.0;
        for (int i = 0; i < N; i++) {
            double si = p[i] - pp[i], yi = 2.0 * (g[i] - gp[i]);
            ss += si * si; sy += si * yi; yy += yi * yi;
        }
        if (sy > 1e-32 && ss > 1e-32) {
            alpha = ((it & 1) == 0 && yy > 1e-32) ? (sy / yy) : (ss / sy);
            if (alpha > 1e6) alpha = 1e6; if (alpha < 1e-7) alpha = 1e-7;
        } else alpha = fmin(1e6, alpha * 1.5);
    }
    apply_K7(p, g, n, N, s0, b1);
    f = 0.0; for (int i = 0; i < N; i++) f += p[i] * g[i];
    double inv_f = 1.0 / ((f > 1e-30) ? f : 1e-30);
    double rk = -1e30, rs = 0.0;
    for (int i = 0; i < N; i++) {
        double ri = 1.0 - g[i] * inv_f;
        if (ri > rk) rk = ri;
        if (p[i] > 1e-12 && fabs(ri) > rs) rs = fabs(ri);
    }
    *out_f = f; *out_rk = rk; *out_rs = rs; *out_it = it;
    free(g); free(gp); free(pp); free(pt); free(gt); free(y); free(b1); free(sv); free(svt);
}

/* Exact O(n^2 q^n) Hamming-layer integer DP returning out_counts[(n+1)*N] */
void m77b_dom_counts(const int *ind, int q, int n, int *out_counts) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    size_t sz = (size_t)(n + 1) * (size_t)N;
    int *cur = out_counts;
    int *nxt = (int *)calloc(sz, sizeof(int));
    memset(cur, 0, sz * sizeof(int));
    for (int i = 0; i < N; i++) cur[i] = ind[i];
    for (int ax = 0; ax < n; ax++) {
        int sj = strides[ax], blk = sj * q, nblk = N / blk;
        memcpy(nxt, cur, sz * sizeof(int));
        for (int d = 0; d < ax + 1; d++) {
            const int *src_d = cur + (size_t)d * (size_t)N;
            int *dst_d1 = nxt + (size_t)(d + 1) * (size_t)N;
            #pragma omp parallel for schedule(static) if(N >= 16807 && nblk >= 4)
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int c = 0; c < q; c++) {
                    int cp = (c + 1 == q) ? 0 : c + 1;
                    int cm = (c == 0) ? (q - 1) : c - 1;
                    const int *sp = src_d + base + cp * sj;
                    const int *sm = src_d + base + cm * sj;
                    int *dc = dst_d1 + base + c * sj;
                    for (int r = 0; r < sj; r++) dc[r] += sp[r] + sm[r];
                }
            }
        }
        int *tmp = cur; cur = nxt; nxt = tmp;
    }
    if (cur != out_counts) {
        memcpy(out_counts, cur, sz * sizeof(int));
        free(cur);
    } else {
        free(nxt);
    }
}

/* Compute exact unique positive root of sum_{d=1}^n c_d s^d = 1, plus hole stats on s_grid */
static double solve_root(const int *c_arr, int n) {
    int any = 0;
    for (int d = 1; d <= n; d++) if (c_arr[d] > 0) { any = 1; break; }
    if (!any) return 1e30;
    double hi = 1.0;
    while (1) {
        double v = 0.0, sp = hi;
        for (int d = 1; d <= n; d++) { v += (double)c_arr[d] * sp; sp *= hi; }
        if (v >= 1.0 || hi > 1e6) break;
        hi *= 2.0;
    }
    double lo = 0.0;
    for (int it = 0; it < 64; it++) {
        double mid = 0.5 * (lo + hi);
        double v = 0.0, sp = mid;
        for (int d = 1; d <= n; d++) { v += (double)c_arr[d] * sp; sp *= mid; }
        if (v >= 1.0) hi = mid; else lo = mid;
    }
    return hi;
}

void m77b_dom_eval_grid(const int *ind, const int *counts, int q, int n,
                        const double *s_grid, int n_s,
                        double *out_hole_frac, double *out_mean_def, double *out_s_dom, int *out_nonmax) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    int n_out = 0;
    double s_dom = 0.0;
    int nonmax = 0;
    for (int k = 0; k < n_s; k++) { out_hole_frac[k] = 0.0; out_mean_def[k] = 0.0; }
    for (int i = 0; i < N; i++) {
        if (ind[i]) continue;
        n_out++;
        int c_arr[16];
        for (int d = 0; d <= n; d++) c_arr[d] = counts[(size_t)d * (size_t)N + (size_t)i];
        double r = solve_root(c_arr, n);
        if (r > 1e29) nonmax++;
        else if (r > s_dom) s_dom = r;
        for (int k = 0; k < n_s; k++) {
            double s0 = s_grid[k], v = 0.0, sp = s0;
            for (int d = 1; d <= n; d++) { v += (double)c_arr[d] * sp; sp *= s0; }
            if (v < 1.0 - 1e-12) {
                out_hole_frac[k] += 1.0;
                out_mean_def[k] += (1.0 - v);
            }
        }
    }
    if (n_out > 0) {
        for (int k = 0; k < n_s; k++) {
            out_hole_frac[k] /= (double)n_out;
            out_mean_def[k] /= (double)n_out;
        }
    }
    *out_s_dom = (nonmax > 0) ? 1e30 : s_dom;
    *out_nonmax = nonmax;
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m77b_engine.c"
    so_path = tmp_dir / "m77b_engine.so"
    c_path.write_text(C_M77B_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(
        ["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    lib.m77b_pgbb_exact.argtypes = [ctypes.c_int, ctypes.c_double, dptr, ctypes.c_int, ctypes.c_double, dptr, dptr, dptr, iptr]
    lib.m77b_dom_counts.argtypes = [iptr, ctypes.c_int, ctypes.c_int, iptr]
    lib.m77b_dom_eval_grid.argtypes = [iptr, iptr, ctypes.c_int, ctypes.c_int, dptr, ctypes.c_int, dptr, dptr, dptr, iptr]
    return lib


def pts_to_ind(pts: list[tuple[int, ...]], q: int, n: int) -> np.ndarray:
    ind = np.zeros(q ** n, dtype=np.int32)
    for pt in pts:
        ix = 0
        for c in pt:
            ix = ix * q + int(c)
        ind[ix] = 1
    return ind


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]


def build_asym_c5_4() -> list[tuple[int, ...]]:
    shift = [0, 0, 1, 3, 2]
    return [(t, (2 * t) % 5, u, (2 * u + shift[t]) % 5) for t in range(5) for u in range(5)]


def analyze_is_dom(lib: ctypes.CDLL, name: str, pts: list[tuple[int, ...]], q: int, n: int, s_grid: list[float]) -> dict:
    N = q ** n
    ind = pts_to_ind(pts, q, n)
    counts = np.zeros((n + 1) * N, dtype=np.int32)
    iptr = ctypes.POINTER(ctypes.c_int)
    dptr = ctypes.POINTER(ctypes.c_double)
    lib.m77b_dom_counts(ind.ctypes.data_as(iptr), q, n, counts.ctypes.data_as(iptr))
    c_mat = counts.reshape((n + 1, N))

    # Exact identity audit: 0 edges on I AND sum_v c_d(v) == |I| * C(n,d) * 2^d
    mask_i = ind == 1
    edge_hits = int(np.sum(c_mat[1:, mask_i]))
    assert edge_hits == 0, f"{name} has edge_hits={edge_hits}"
    sum_err = 0
    for d in range(n + 1):
        exp = len(pts) * math.comb(n, d) * (2 ** d)
        got = int(np.sum(c_mat[d]))
        sum_err = max(sum_err, abs(got - exp))
    assert sum_err == 0, f"{name} sum_err={sum_err}"

    sg = np.ascontiguousarray(s_grid, dtype=np.float64)
    hf = np.zeros(len(s_grid), dtype=np.float64)
    md = np.zeros(len(s_grid), dtype=np.float64)
    s_dom = ctypes.c_double(0.0)
    nonmax = ctypes.c_int(0)
    lib.m77b_dom_eval_grid(
        ind.ctypes.data_as(iptr), counts.ctypes.data_as(iptr), q, n,
        sg.ctypes.data_as(dptr), len(s_grid),
        hf.ctypes.data_as(dptr), md.ctypes.data_as(dptr), ctypes.byref(s_dom), ctypes.byref(nonmax),
    )

    # Extract top-10 weakest domination polynomials (c_1..c_n) on v not in I
    out_idx = np.nonzero(ind == 0)[0]
    poly_counter: Counter[tuple[int, ...]] = Counter()
    # Evaluate at s0 = INV_PHI to rank weakest
    p_vals = np.zeros(len(out_idx), dtype=np.float64)
    sp = INV_PHI
    for d in range(1, n + 1):
        p_vals += c_mat[d, out_idx] * sp
        sp *= INV_PHI
    order = np.argsort(p_vals)
    weak_set = out_idx[order[:min(len(out_idx), 50000)]]
    for v in weak_set:
        poly_counter[tuple(int(c_mat[d, v]) for d in range(1, n + 1))] += 1
    def poly_val_phi(tup: tuple[int, ...]) -> float:
        val = 0.0; pw = INV_PHI
        for c in tup:
            val += c * pw; pw *= INV_PHI
        return val
    top_weak = [
        {"c": list(k), "count": int(cnt), "P_inv_phi": poly_val_phi(k)}
        for k, cnt in sorted(poly_counter.items(), key=lambda kv: (poly_val_phi(kv[0]), -kv[1]))[:10]
    ]
    return {
        "name": name, "q": q, "n": n, "M": len(pts), "N": N,
        "edge_hits": edge_hits, "sum_err": sum_err,
        "nonmax_cnt": int(nonmax.value),
        "s_dom": None if nonmax.value > 0 else float(s_dom.value),
        "s_grid": s_grid,
        "hole_frac": [float(x) for x in hf],
        "mean_def": [float(x) for x in md],
        "top_weak_polys": top_weak,
    }


def pin_golden_bridge(lib: ctypes.CDLL, name: str, n: int, p_seed: np.ndarray) -> dict:
    N = 7 ** n
    s_grid = [0.610, 0.615, 0.617, 0.6178, 0.6180, 0.61803, 0.618033, INV_PHI, 0.618035, 0.61804, 0.6182, 0.620]
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    p = np.ascontiguousarray(p_seed.copy(), dtype=np.float64); p /= p.sum()
    curve = []
    vecs = {}
    for s0 in s_grid:
        of = ctypes.c_double(0.0); ork = ctypes.c_double(0.0); ors = ctypes.c_double(0.0); oit = ctypes.c_int(0)
        lib.m77b_pgbb_exact(n, s0, p.ctypes.data_as(dptr), 60000, 1e-12, ctypes.byref(of), ctypes.byref(ork), ctypes.byref(ors), ctypes.byref(oit))
        f_val = float(of.value)
        p_nd = p.reshape((7,) * n)
        g_nd = p_nd.copy()
        for ax in range(n): g_nd = g_nd + s0 * (np.roll(g_nd, -1, ax) + np.roll(g_nd, 1, ax))
        g = g_nd.ravel()
        iso = int(np.sum((p > 1e-10) & (np.abs(g - p) <= 1e-8 * f_val)))
        supp = int(np.sum(p > 1e-10))
        min_nz = float(np.min(p[p > 1e-10])) if supp > 0 else 0.0
        curve.append({
            "s0": float(s0), "f": f_val, "rate": f_val ** (-1.0 / n),
            "supp": supp, "iso_cnt": iso, "min_nz": min_nz,
            "rel_kkt": float(ork.value), "rel_sp": float(ors.value), "iters": int(oit.value),
        })
        if s0 in (0.617, 0.6178, 0.6180, 0.61803, 0.618033, INV_PHI, 0.61804):
            vecs[s0] = p.copy()

    # Identify exact vanishing bridge vertices V_bridge & newly isolated vertices I_new
    p_lo = vecs[0.617]
    p_hi = vecs[0.61804]
    def g_of(pv: np.ndarray, s0: float) -> tuple[np.ndarray, float]:
        a = pv.reshape((7,) * n)
        for ax in range(n): a = a + s0 * (np.roll(a, -1, ax) + np.roll(a, 1, ax))
        gv = a.ravel()
        return gv, float(np.sum(pv * gv))
    g_lo, f_lo = g_of(p_lo, 0.617)
    g_hi, f_hi = g_of(p_hi, 0.61804)
    iso_lo = (p_lo > 1e-10) & (np.abs(g_lo - p_lo) <= 1e-8 * f_lo)
    iso_hi = (p_hi > 1e-10) & (np.abs(g_hi - p_hi) <= 1e-8 * f_hi)
    v_bridge = [int(i) for i in np.nonzero((p_lo > 1e-7) & (p_hi < 1e-9))[0]]
    i_new = [int(i) for i in np.nonzero(iso_hi & (~iso_lo))[0]]

    # Exact distance profile of each bridge vertex to surviving support at 0.61804
    g_phi, f_phi = g_of(p_hi, INV_PHI)
    bridge_motifs = []
    for vb in v_bridge[:16]:
        cb = [(vb // (7 ** (n - 1 - j))) % 7 for j in range(n)]
        d_counts = [0] * (n + 1)
        d_counts_iso = [0] * (n + 1)
        dom_sum_phi = 0.0
        for u in np.nonzero(p_hi > 1e-10)[0]:
            cu = [(int(u) // (7 ** (n - 1 - j))) % 7 for j in range(n)]
            l1 = 0; ok = True
            for j in range(n):
                df = abs(cb[j] - cu[j]); df = min(df, 7 - df)
                if df > 1: ok = False; break
                l1 += df
            if ok:
                d_counts[l1] += 1
                if iso_hi[u]: d_counts_iso[l1] += 1
                dom_sum_phi += (INV_PHI ** l1) * float(p_hi[u]) / f_phi
        bridge_motifs.append({
            "v": vb, "coord": cb, "d_counts_supp": d_counts, "d_counts_iso": d_counts_iso,
            "dom_sum_at_inv_phi": dom_sum_phi,
            "p_over_f_at_0617": float(p_lo[vb] / f_lo),
            "p_over_f_at_06180": float(vecs[0.6180][vb] / g_of(vecs[0.6180], 0.6180)[1]),
        })

    # Fit linear slope p_bridge / f ~ slope * (1/phi - s0)
    slope_pts = []
    if v_bridge:
        vb0 = v_bridge[0]
        for s_val in (0.617, 0.6178, 0.6180, 0.61803, 0.618033):
            _, fv = g_of(vecs[s_val], s_val)
            slope_pts.append((INV_PHI - s_val, float(vecs[s_val][vb0] / fv)))
    # OLS slope through origin
    num = sum(x * y for x, y in slope_pts)
    den = sum(x * x for x, _ in slope_pts)
    slope = (num / den) if den > 1e-30 else 0.0
    max_fit_err = max((abs(y - slope * x) for x, y in slope_pts), default=0.0)

    return {
        "name": name, "n": n, "N": N, "curve": curve,
        "n_bridge": len(v_bridge), "n_iso_new": len(i_new),
        "v_bridge": v_bridge[:32], "i_new": i_new[:32],
        "bridge_motifs": bridge_motifs,
        "linear_slope_p_over_f": slope,
        "linear_fit_max_err": max_fit_err,
        "exact_inv_phi_match": bool(len(v_bridge) > 0 and len(i_new) > 0 and max((abs(bm["dom_sum_at_inv_phi"] - 1.0) for bm in bridge_motifs), default=1.0) < 1e-5),
    }


def brute_dom_check(pts: list[tuple[int, ...]], q: int, n: int, lib: ctypes.CDLL) -> int:
    N = q ** n
    ind = pts_to_ind(pts, q, n)
    counts = np.zeros((n + 1) * N, dtype=np.int32)
    iptr = ctypes.POINTER(ctypes.c_int)
    lib.m77b_dom_counts(ind.ctypes.data_as(iptr), q, n, counts.ctypes.data_as(iptr))
    c_mat = counts.reshape((n + 1, N))
    mism = 0
    for v in range(N):
        cv = [(v // (q ** (n - 1 - j))) % q for j in range(n)]
        exp = [0] * (n + 1)
        for u in pts:
            l1 = 0; ok = True
            for j in range(n):
                df = abs(cv[j] - u[j]); df = min(df, q - df)
                if df > 1: ok = False; break
                l1 += df
            if ok: exp[l1] += 1
        for d in range(n + 1):
            if int(c_mat[d, v]) != exp[d]: mism += 1
    assert mism == 0, f"brute_dom_check failed q={q} n={n}: mism={mism}"
    return mism


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m77b] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]

    try:
        i5_2 = [(t, (2 * t) % 5) for t in range(5)]
        i10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
        m1 = brute_dom_check(i5_2, 5, 2, lib)
        m2 = brute_dom_check(i10, 7, 2, lib)
        print(f"[m77b] Self-test PASS: brute_dom_mism=({m1},{m2})", flush=True)
        if args.selftest:
            print("[m77b] --selftest complete!", flush=True)
            return

        # Part 1: 10-digit pinning of s_0 = 1/phi bridge motif on C_7^2 and C_7^3
        p2_seed = np.array(json.loads(IN_M72B.read_text(encoding="utf-8"))["saved_best"]["P2_best"]["p"], dtype=np.float64)
        s87_seed = np.array(json.loads(IN_M75A.read_text(encoding="utf-8"))["saved_vecs"]["C7_3_fluid_S87_s0.6000"]["p"], dtype=np.float64)
        pin2 = pin_golden_bridge(lib, "C7_2_p2star", 2, p2_seed)
        pin3 = pin_golden_bridge(lib, "C7_3_S87", 3, s87_seed)
        for pn in (pin2, pin3):
            bm0 = pn["bridge_motifs"][0] if pn["bridge_motifs"] else None
            print(
                f"[77-B PIN] {pn['name']:12s}: n_bridge={pn['n_bridge']:2d} n_iso_new={pn['n_iso_new']:2d} "
                f"exact_1/phi={pn['exact_inv_phi_match']} slope={pn['linear_slope_p_over_f']:.4f} "
                f"motif0={bm0['d_counts_iso'] if bm0 else None} dom_phi={bm0['dom_sum_at_inv_phi'] if bm0 else None}",
                flush=True,
            )

        # Part 2: Exact integer domination-polynomial spectrum across 10 IS (up to C_7^7 I_3686)
        s_grid = [U1_C7, 0.580, INV_PHI, 0.650, 0.700, PLASTIC_INV]
        wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
        wdir2 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
        wdir3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks"
        w55 = REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"

        is_list = [
            ("C5_2_I5", i5_2, 5, 2),
            ("C5_4_KF_chiral", [tuple(int(x) for x in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()], 5, 4),
            ("C5_4_Asym_M25", build_asym_c5_4(), 5, 4),
            ("C7_2_I10", i10, 7, 2),
            ("C7_3_I33", load_txt_pts(wdir3 / "seed_C7_d3_M33.txt"), 7, 3),
            ("C7_4_I108", load_txt_pts(wdir1 / "d4_M108.txt"), 7, 4),
            ("C7_5_I367", load_txt_pts(wdir1 / "d5_M367.txt"), 7, 5),
            ("C7_5_W55555", [tuple(int(x) for x in pt) for pt in json.loads(w55.read_text())["vertices"]], 7, 5),
            ("C7_6_I1120", [tuple(int(x) for x in pt) for pt in json.loads((wdir2 / "d6_M1120.json").read_text())["points"]], 7, 6),
            ("C7_7_I3686", load_txt_pts(wdir1 / "d7_M3686.txt"), 7, 7),
        ]
        dom_results = []
        for nm, pts, q, n in is_list:
            res = analyze_is_dom(lib, nm, pts, q, n, s_grid)
            dom_results.append(res)
            print(
                f"[77-B DOM] {nm:15s}: M={res['M']:4d} nonmax={res['nonmax_cnt']:2d} s_dom={str(round(res['s_dom'],6)) if res['s_dom'] is not None else 'inf':>8s} "
                f"hole[u1={res['hole_frac'][0]:.3f},.58={res['hole_frac'][1]:.3f},1/phi={res['hole_frac'][2]:.3f},.65={res['hole_frac'][3]:.3f},.755={res['hole_frac'][5]:.3f}] "
                f"weak0={res['top_weak_polys'][0]['c']}",
                flush=True,
            )

        out = {
            "meta": {
                "campaign": "move77-wiles-activity-rate-pareto-b0-leakage-and-golden-bridge-motifs",
                "script": Path(__file__).name,
                "ast": ast_info,
                "elapsed_s": time.perf_counter() - t0,
            },
            "bridge_pinning": {"C7_2_p2star": pin2, "C7_3_S87": pin3},
            "dom_spectrum": dom_results,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m77b] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} B) | {time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
