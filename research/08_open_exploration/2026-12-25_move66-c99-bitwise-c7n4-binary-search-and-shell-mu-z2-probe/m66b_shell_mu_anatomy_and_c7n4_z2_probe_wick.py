#!/usr/bin/env python3
r"""Move 66-B (wick 32c CPU): Exact C_5^3 Fourier-Shell min-mu Anatomy & Calibrated C_7^4 Z_2 Spike Probe.

Part 1: Exact C_5^3 (125 vars, 13 Galois-bad lines) Fourier-shell decomposition:
  - Verifies exact W_1 <-> mu identity and shell partition (24+24+24 = 72).
  - Compares 3-shell Parseval energies of I_5 x V_1, 29/625 max-L2 vertex, and LP-B2 (autocorr LP).
  - Runs 128-start exact Frank-Wolfe for each shell (S_012, S_112, S_122) and W_1.
  - Computes single-frequency LP maxima max Re(u_hat(xi)) across all 3 shells.

Part 2: Calibrated native C99 32-core Z_2-symmetric Dykstra+BB+spike-seeded optimizer:
  - Mandatory calibration on C_5^3 (256 starts): MUST catch max ||u||_2^2 >= 0.046399 (29/625)!
  - Main run on C_7^4 (1,201 Z_2 orbits, 256 starts max ||u||_2^2, 256 starts min mu, 128 starts max S_0123).
  - Computes exact 4-shell + LP-B2(C_7^4) comparison.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers (pure HiGHS LP + native C99 OpenMP radix-q DFT).
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import subprocess
import time
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m66b_out.json"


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


C_M66B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static inline double u01(uint64_t *s) {
    return (double)(splitmix64(s) >> 11) * (1.0 / 9007199254740992.0);
}

static void proj_simplex(double *v, int n, double *tmp) {
    memcpy(tmp, v, (size_t)n * sizeof(double));
    /* simple descending qsort via local helper? Use heapsort/shellsort to stay thread-safe & fast */
    int gap = n / 2;
    while (gap > 0) {
        for (int i = gap; i < n; i++) {
            double val = tmp[i];
            int j = i;
            while (j >= gap && tmp[j - gap] < val) {
                tmp[j] = tmp[j - gap];
                j -= gap;
            }
            tmp[j] = val;
        }
        gap /= 2;
    }
    double cs = 0.0, theta = 0.0;
    for (int i = 0; i < n; i++) {
        cs += tmp[i];
        double t = (cs - 1.0) / (double)(i + 1);
        if (tmp[i] - t > 0.0) theta = t;
    }
    for (int i = 0; i < n; i++) {
        double y = v[i] - theta;
        v[i] = (y > 0.0) ? y : 0.0;
    }
}

static void dft_rad(double *re, double *im, int q, int n_dim, int sign,
                    const double *cs, const double *sn) {
    int N = 1;
    for (int d = 0; d < n_dim; d++) N *= q;
    int span = 1;
    double xr[7], xi[7], yr[7], yi[7];
    for (int ax = 0; ax < n_dim; ax++) {
        int qspan = span * q;
        int nblk = N / qspan;
        for (int o = 0; o < nblk; o++) {
            int base = o * qspan;
            for (int r = 0; r < span; r++) {
                for (int c = 0; c < q; c++) {
                    int idx = base + c * span + r;
                    xr[c] = re[idx]; xi[c] = im[idx];
                }
                for (int k = 0; k < q; k++) {
                    double sr = 0.0, si = 0.0;
                    const double *csk = cs + k * q;
                    const double *snk = sn + k * q;
                    for (int c = 0; c < q; c++) {
                        sr += xr[c] * csk[c] - xi[c] * snk[c];
                        si += xr[c] * snk[c] + xi[c] * csk[c];
                    }
                    yr[k] = sr; yi[k] = si;
                }
                for (int k = 0; k < q; k++) {
                    int idx = base + k * span + r;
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

static void init_trig(int q, double *csm, double *snm, double *csp, double *snp) {
    for (int a = 0; a < q; a++) {
        for (int b = 0; b < q; b++) {
            double ang = 2.0 * M_PI * (double)(a * b) / (double)q;
            csm[a * q + b] = cos(-ang); snm[a * q + b] = sin(-ang);
            csp[a * q + b] = cos( ang); snp[a * q + b] = sin( ang);
        }
    }
}

/* Enforce Z_2 symmetry + sum=1 + u_hat(xi)=0 on gal_bad via Dykstra alternating projections */
static double project_z2_gal(
    double *u, int N, int q, int n_dim,
    const uint8_t *gal_bad, const int *neg_idx,
    const double *csm, const double *snm, const double *csp, const double *snp,
    int max_dyk, double tol,
    double *re, double *im, double *p1, double *p2, double *y, double *tmp
) {
    double max_gal = 0.0;
    for (int i = 0; i < N; i++) { p1[i] = 0.0; p2[i] = 0.0; }
    for (int it = 0; it < max_dyk; it++) {
        /* Halfspace/affine projection: Z_2 + gal_bad=0 + u_hat(0)=1 */
        for (int i = 0; i < N; i++) {
            double sym = 0.5 * (u[i] + p1[i] + u[neg_idx[i]] + p1[neg_idx[i]]);
            re[i] = sym; im[i] = 0.0;
        }
        dft_rad(re, im, q, n_dim, -1, csm, snm);
        re[0] = 1.0; im[0] = 0.0;
        max_gal = 0.0;
        for (int i = 1; i < N; i++) {
            if (gal_bad[i]) {
                double mag = sqrt(re[i] * re[i] + im[i] * im[i]);
                if (mag > max_gal) max_gal = mag;
                re[i] = 0.0; im[i] = 0.0;
            } else {
                im[i] = 0.0; /* Z_2 real spectrum */
            }
        }
        dft_rad(re, im, q, n_dim, +1, csp, snp);
        for (int i = 0; i < N; i++) {
            y[i] = 0.5 * (re[i] + re[neg_idx[i]]);
            p1[i] = u[i] + p1[i] - y[i];
        }
        /* Simplex projection: u >= 0, sum = 1 */
        for (int i = 0; i < N; i++) u[i] = y[i] + p2[i];
        proj_simplex(u, N, tmp);
        double diff_max = 0.0;
        for (int i = 0; i < N; i++) {
            p2[i] = y[i] + p2[i] - u[i];
            double d = fabs(u[i] - y[i]);
            if (d > diff_max) diff_max = d;
        }
        if (it >= 4 && max_gal < tol && diff_max < tol) break;
    }
    /* Final check of gal_err of current u */
    for (int i = 0; i < N; i++) { re[i] = 0.5 * (u[i] + u[neg_idx[i]]); im[i] = 0.0; }
    dft_rad(re, im, q, n_dim, -1, csm, snm);
    double gfin = 0.0;
    for (int i = 1; i < N; i++) {
        if (gal_bad[i]) {
            double mag = fabs(re[i]);
            if (mag > gfin) gfin = mag;
        }
    }
    return gfin;
}

/* obj_mode: 0 = max ||u||_2^2, 1 = max W_1(u) (=== min mu), 2 = max shell_mask(u) */
static double eval_obj_grad(
    const double *u, int N, int q, int n_dim, int obj_mode,
    const double *w_freq, const double *csm, const double *snm,
    const double *csp, const double *snp,
    double *re, double *im, double *grad
) {
    if (obj_mode == 0) {
        double s = 0.0;
        for (int i = 0; i < N; i++) {
            s += u[i] * u[i];
            grad[i] = 2.0 * u[i];
        }
        return s;
    }
    for (int i = 0; i < N; i++) { re[i] = u[i]; im[i] = 0.0; }
    dft_rad(re, im, q, n_dim, -1, csm, snm);
    double invN = 1.0 / (double)N;
    double val = 0.0;
    for (int i = 0; i < N; i++) {
        double wi = w_freq[i];
        if (wi != 0.0) {
            double p2 = re[i] * re[i] + im[i] * im[i];
            val += wi * p2 * invN;
            re[i] *= wi; im[i] *= wi;
        } else {
            re[i] = 0.0; im[i] = 0.0;
        }
    }
    dft_rad(re, im, q, n_dim, +1, csp, snp);
    for (int i = 0; i < N; i++) grad[i] = 2.0 * re[i];
    return val;
}

void run_z2_pgd_multistart(
    int N, int q, int n_dim,
    int obj_mode,
    const uint8_t *gal_bad,
    const int *neg_idx,
    const double *w_freq,
    const double *base_subg,
    const int *rep_pts,
    int n_rep_pts,
    int n_starts,
    int n_threads,
    int n_iters,
    int max_dyk,
    uint64_t base_seed,
    double *best_val_out,
    double *best_gal_out,
    double *best_u_out,
    double *start_vals_out
) {
    double csm[49], snm[49], csp[49], snp[49];
    init_trig(q, csm, snm, csp, snp);
    double best_val = -1.0;
    double best_gal = 1.0;
    double *best_u = (double *)calloc((size_t)N, sizeof(double));
    omp_set_num_threads(n_threads);

    #pragma omp parallel
    {
        double *u = (double *)malloc((size_t)N * sizeof(double));
        double *u_new = (double *)malloc((size_t)N * sizeof(double));
        double *u_prev = (double *)malloc((size_t)N * sizeof(double));
        double *grad = (double *)malloc((size_t)N * sizeof(double));
        double *g_prev = (double *)malloc((size_t)N * sizeof(double));
        double *re = (double *)malloc((size_t)N * sizeof(double));
        double *im = (double *)malloc((size_t)N * sizeof(double));
        double *p1 = (double *)malloc((size_t)N * sizeof(double));
        double *p2 = (double *)malloc((size_t)N * sizeof(double));
        double *y = (double *)malloc((size_t)N * sizeof(double));
        double *tmp = (double *)malloc((size_t)N * sizeof(double));

        #pragma omp for schedule(dynamic, 1)
        for (int s = 0; s < n_starts; s++) {
            uint64_t rng = base_seed + (uint64_t)(s + 1) * 0x9E3779B97F4A7C15ULL;
            int fam = s % 4;
            for (int i = 0; i < N; i++) u[i] = 0.0;
            if (fam == 0) {
                /* Sparse Dirichlet/Pareto Z_2-sym */
                double pw = 1.5 + 3.0 * u01(&rng);
                for (int i = 0; i < N; i++) {
                    double e = -log(1e-12 + u01(&rng));
                    u[i] = pow(e, pw);
                }
            } else if (fam == 1) {
                /* 2-spike on uniform */
                double t = 0.15 + 0.80 * u01(&rng);
                int p = (int)(splitmix64(&rng) % (uint64_t)N);
                for (int i = 0; i < N; i++) u[i] = (1.0 - t) / (double)N;
                u[p] += 0.5 * t;
                u[neg_idx[p]] += 0.5 * t;
            } else if (fam == 2) {
                /* 2-spike on base subgroup (scanning rep_pts systematically!) */
                int r_idx = (s / 4) % n_rep_pts;
                int p = rep_pts[r_idx];
                double t = 0.10 + 0.50 * (((s / 4) / n_rep_pts) % 5) * 0.25;
                if (t > 0.90) t = 0.20 + 0.65 * u01(&rng);
                for (int i = 0; i < N; i++) u[i] = (1.0 - t) * base_subg[i];
                u[p] += 0.5 * t;
                u[neg_idx[p]] += 0.5 * t;
            } else {
                /* k-spike sparse Z_2 (k in 3..12) */
                int k = 3 + (int)(splitmix64(&rng) % 10);
                for (int j = 0; j < k; j++) {
                    int p = (int)(splitmix64(&rng) % (uint64_t)N);
                    double amp = 0.2 + u01(&rng);
                    u[p] += 0.5 * amp;
                    u[neg_idx[p]] += 0.5 * amp;
                }
                double eps = 0.02 * u01(&rng);
                for (int i = 0; i < N; i++) u[i] += eps / (double)N;
            }
            /* Symmetrize & normalize */
            double sm = 0.0;
            for (int i = 0; i < N; i++) {
                y[i] = 0.5 * (u[i] + u[neg_idx[i]]);
                sm += y[i];
            }
            for (int i = 0; i < N; i++) u[i] = y[i] / sm;

            double gal_err = project_z2_gal(
                u, N, q, n_dim, gal_bad, neg_idx, csm, snm, csp, snp,
                max_dyk, 1e-11, re, im, p1, p2, y, tmp
            );
            double cur_val = eval_obj_grad(
                u, N, q, n_dim, obj_mode, w_freq, csm, snm, csp, snp, re, im, grad
            );
            double step_sz = (obj_mode == 0) ? 1.5 : 0.25;
            if (q == 7 && n_dim == 4) {
                step_sz = (obj_mode == 0) ? 4.0 : 0.20;
            }
            int has_prev = 0;
            double best_s_val = cur_val;
            double best_s_gal = gal_err;
            double *u_best_s = (double *)malloc((size_t)N * sizeof(double));
            memcpy(u_best_s, u, (size_t)N * sizeof(double));

            int stag = 0;
            for (int it = 0; it < n_iters; it++) {
                double gnorm = 0.0;
                for (int i = 0; i < N; i++) gnorm += grad[i] * grad[i];
                if (gnorm < 1e-24) break;

                double alpha = step_sz;
                if (has_prev) {
                    double sy = 0.0, ss = 0.0;
                    for (int i = 0; i < N; i++) {
                        double dx = u[i] - u_prev[i];
                        double dg = grad[i] - g_prev[i];
                        ss += dx * dx;
                        sy += dx * dg;
                    }
                    if (sy < -1e-18 && ss > 1e-24) {
                        double bb = -ss / sy;
                        if (bb > 1e-3 && bb < 100.0) alpha = bb;
                    }
                }
                /* Non-monotone line search (2 tries) + Frank-Wolfe-like aggressive step */
                double use_a = (it < 40) ? (alpha * 1.5) : alpha;
                int ok_acc = 0;
                double trial_val = cur_val, trial_gal = gal_err;
                for (int ls = 0; ls < 5; ls++) {
                    for (int i = 0; i < N; i++) u_new[i] = u[i] + use_a * grad[i];
                    trial_gal = project_z2_gal(
                        u_new, N, q, n_dim, gal_bad, neg_idx, csm, snm, csp, snp,
                        max_dyk, 1e-11, re, im, p1, p2, y, tmp
                    );
                    trial_val = eval_obj_grad(
                        u_new, N, q, n_dim, obj_mode, w_freq, csm, snm, csp, snp, re, im, tmp
                    );
                    if (trial_val > cur_val - 1e-10 || ls == 4) {
                        ok_acc = 1;
                        break;
                    }
                    use_a *= 0.4;
                }
                if (!ok_acc) break;
                memcpy(u_prev, u, (size_t)N * sizeof(double));
                memcpy(g_prev, grad, (size_t)N * sizeof(double));
                has_prev = 1;
                double du_max = 0.0;
                for (int i = 0; i < N; i++) {
                    double d = fabs(u_new[i] - u[i]);
                    if (d > du_max) du_max = d;
                    u[i] = u_new[i];
                }
                double dv = trial_val - cur_val;
                cur_val = trial_val;
                gal_err = trial_gal;
                eval_obj_grad(
                    u, N, q, n_dim, obj_mode, w_freq, csm, snm, csp, snp, re, im, grad
                );
                if (cur_val > best_s_val) {
                    best_s_val = cur_val;
                    best_s_gal = gal_err;
                    memcpy(u_best_s, u, (size_t)N * sizeof(double));
                }
                if (du_max < 1e-9 && fabs(dv) < 1e-12) {
                    stag++;
                    if (stag >= 5) break;
                } else {
                    stag = 0;
                }
            }
            /* High-precision final polish */
            best_s_gal = project_z2_gal(
                u_best_s, N, q, n_dim, gal_bad, neg_idx, csm, snm, csp, snp,
                max_dyk * 4, 1e-13, re, im, p1, p2, y, tmp
            );
            best_s_val = eval_obj_grad(
                u_best_s, N, q, n_dim, obj_mode, w_freq, csm, snm, csp, snp, re, im, grad
            );
            start_vals_out[s] = best_s_val;

            #pragma omp critical
            {
                if (best_s_val > best_val) {
                    best_val = best_s_val;
                    best_gal = best_s_gal;
                    memcpy(best_u, u_best_s, (size_t)N * sizeof(double));
                }
            }
            free(u_best_s);
        }

        free(u); free(u_new); free(u_prev); free(grad); free(g_prev);
        free(re); free(im); free(p1); free(p2); free(y); free(tmp);
    }

    *best_val_out = best_val;
    *best_gal_out = best_gal;
    memcpy(best_u_out, best_u, (size_t)N * sizeof(double));
    free(best_u);
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "lib_m66b.c"
    so_path = HERE / "lib_m66b.so"
    c_path.write_text(C_M66B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.run_z2_pgd_multistart.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.run_z2_pgd_multistart.restype = None
    return lib


def lee_val(x: int, q: int) -> int:
    return x if x <= q // 2 else q - x


def is_gal_bad(xi: tuple[int, ...], q: int) -> bool:
    r = q // 2
    for a in range(1, q):
        if all(lee_val((a * c) % q, q) < r for c in xi):
            return True
    return False


def canon_line(xi: tuple[int, ...], q: int) -> tuple[int, ...]:
    for c in xi:
        if c != 0:
            inv = pow(c, q - 2, q)
            return tuple((inv * v) % q for v in xi)
    raise ValueError("zero")


def lee_type(xi: tuple[int, ...], q: int) -> tuple[int, ...]:
    return tuple(sorted(lee_val(c, q) for c in xi))


def idx_to_coords(idx: int, q: int, n: int) -> tuple[int, ...]:
    out = [0] * n
    t = idx
    for j in range(n):
        out[j] = t % q
        t //= q
    return tuple(out)


def coords_to_idx(c: tuple[int, ...], q: int) -> int:
    v = 0
    mul = 1
    for x in c:
        v += (x % q) * mul
        mul *= q
    return v


def build_c5_3_lp():
    q, n = 5, 3
    N = 125
    seen = set()
    lines = []
    for idx in range(1, N):
        xi = idx_to_coords(idx, q, n)
        if is_gal_bad(xi, q):
            cl = canon_line(xi, q)
            if cl not in seen:
                seen.add(cl)
                lines.append(cl)
    lines.sort()
    assert len(lines) == 13
    rows, cols, vals, b = [], [], [], []
    # sum = 1
    for x in range(N):
        rows.append(0); cols.append(x); vals.append(1.0)
    b.append(1.0)
    r_idx = 1
    for xi in lines:
        for res_v in range(q - 1):
            for x in range(N):
                c = idx_to_coords(x, q, n)
                s = (xi[0] * c[0] + xi[1] * c[1] + xi[2] * c[2]) % q
                if s == res_v:
                    rows.append(r_idx); cols.append(x); vals.append(1.0)
            b.append(1.0 / q)
            r_idx += 1
    A = csc_matrix((vals, (rows, cols)), shape=(r_idx, N))
    b_arr = np.array(b, dtype=np.float64)
    return A, b_arr, lines


def build_freq_data(q: int, n: int):
    N = q ** n
    r_max = q // 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    ck = [2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
    lk = [1.0 + u1 * ck[k] for k in range(q)]
    l0 = 1.0 + 2.0 * u1
    gal_bad = np.zeros(N, dtype=np.uint8)
    neg_idx = np.zeros(N, dtype=np.int32)
    w_W1 = np.zeros(N, dtype=np.float64)
    shells: dict[tuple[int, ...], list[int]] = defaultdict(list)
    for idx in range(N):
        c = idx_to_coords(idx, q, n)
        neg_idx[idx] = coords_to_idx(tuple((-v) % q for v in c), q)
        if idx > 0:
            if is_gal_bad(c, q):
                gal_bad[idx] = 1
            else:
                lt = lee_type(c, q)
                shells[lt].append(idx)
                nr = sum(1 for v in c if lee_val(v, q) == r_max)
                if nr == 1:
                    prod = 1.0
                    for v in c:
                        if lee_val(v, q) < r_max:
                            prod *= lk[v]
                    w_W1[idx] = prod
    return {
        "N": N, "q": q, "n": n, "u1": u1, "l0": l0, "lk": lk, "ck": ck,
        "gal_bad": gal_bad, "neg_idx": neg_idx, "w_W1": w_W1,
        "shells": {k: v for k, v in sorted(shells.items())},
    }


def eval_shells_and_mu(u: np.ndarray, fdata: dict) -> dict:
    q, n, N = fdata["q"], fdata["n"], fdata["N"]
    shape = (q,) * n
    arr = u.reshape(shape, order="F")
    uhat = np.fft.fftn(arr).reshape(-1, order="F")
    p2 = (uhat.real ** 2 + uhat.imag ** 2)
    gal_err = float(np.max(np.sqrt(p2[fdata["gal_bad"] == 1])))
    shell_vals = {}
    s_all = 0.0
    for lt, idxs in fdata["shells"].items():
        sv = float(np.sum(p2[idxs]))
        shell_vals[str(lt)] = round(sv, 10)
        s_all += sv
    W1 = float(np.sum(fdata["w_W1"] * p2))
    mu_from_W1 = float(2.0 * fdata["u1"] / fdata["l0"] - W1 / (n * (fdata["l0"] ** n)))
    # Direct check
    lk = fdata["lk"]
    ck = fdata["ck"]
    u1 = fdata["u1"]
    r_max = q // 2
    sk = [(u1 * ck[k] / lk[k]) if lee_val(k, q) < r_max else 0.0 for k in range(q)]
    a_val = 0.0
    d_val = 0.0
    for idx in range(N):
        c = idx_to_coords(idx, q, n)
        nn = 0; prod = 1.0; ss = 0.0
        for v in c:
            if lee_val(v, q) == r_max:
                nn += 1
            else:
                prod *= lk[v]; ss += sk[v]
        hL = prod if nn == 0 else 0.0
        hD = (prod * ss) if nn == 0 else (-prod if nn == 1 else 0.0)
        a_val += float(p2[idx]) * hL / N
        d_val += float(p2[idx]) * hD / N
    mu_dir = d_val / (n * a_val)
    return {
        "l2": float(np.sum(u * u)),
        "min_u": float(np.min(u)),
        "max_u": float(np.max(u)),
        "sum_u": float(np.sum(u)),
        "gal_err": gal_err,
        "shells": shell_vals,
        "S_all": float(s_all),
        "W1": float(W1),
        "mu_from_W1": float(mu_from_W1),
        "mu_direct": float(mu_dir),
        "mu_id_err": float(abs(mu_from_W1 - mu_dir)),
    }


def fw_quad_c5_3(A: csc_matrix, b: np.ndarray, w_freq: np.ndarray, n_starts: int = 128, n_iters: int = 40) -> dict:
    """Exact Frank-Wolfe maximizing sum_xi w_freq[xi] |u_hat(xi)|^2 over K_3^Gal(C_5)."""
    q, n, N = 5, 3, 125
    rng = np.random.default_rng(6601)
    best_val = -1.0
    best_u = None
    vals = []
    # Pre-run 1 feasible point for warm diversity
    for s in range(n_starts):
        c_rand = rng.standard_normal(N)
        if s < 8:
            c_rand = -np.abs(c_rand) ** 2
        res0 = linprog(c_rand, A_eq=A, b_eq=b, bounds=(0.0, 1.0), method="highs")
        assert res0.success
        u = res0.x.copy()
        for it in range(n_iters):
            uhat = np.fft.fftn(u.reshape((5, 5, 5), order="F")).reshape(-1, order="F")
            # grad_u (sum w_freq[xi] |uhat[xi]|^2) = 2 * Re(ifftn(w_freq * uhat) * N)
            g_freq = (w_freq * uhat).reshape((5, 5, 5), order="F")
            grad = 2.0 * np.fft.ifftn(g_freq).real.reshape(-1, order="F") * N
            res = linprog(-grad, A_eq=A, b_eq=b, bounds=(0.0, 1.0), method="highs")
            assert res.success
            v = res.x
            d = v - u
            if float(np.sum(grad * d)) < 1e-12:
                break
            # Exact 1D quadratic maximization along u + t*d: f(t) = f0 + t*g1 + t^2*q2 with q2 >= 0 -> endpoint t=1!
            # Convex quadratic max on convex polytope always maximizes at vertex v (t=1)!
            u = v
        uhat = np.fft.fftn(u.reshape((5, 5, 5), order="F")).reshape(-1, order="F")
        val = float(np.sum(w_freq * (uhat.real ** 2 + uhat.imag ** 2)))
        vals.append(val)
        if val > best_val:
            best_val = val
            best_u = u.copy()
    return {"max_val": best_val, "best_u": best_u, "top5": sorted(vals, reverse=True)[:5]}


def solve_lp_b2_shells(q: int, n: int) -> dict:
    """Lee-type orbit autocorrelation LP-B2 (from Moves 61-62) returning exact shell breakdown."""
    r_max = q // 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    ck = [2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
    lk = [1.0 + u1 * ck[k] for k in range(q)]
    l0 = 1.0 + 2.0 * u1
    N = q ** n
    # Orbits of Z_q^n under S_n x Z_2^n (Lee type!)
    orbs = []
    orb_id = {}
    orb_reps = []
    orb_sizes = []
    for idx in range(N):
        lt = lee_type(idx_to_coords(idx, q, n), q)
        if lt not in orb_id:
            orb_id[lt] = len(orbs)
            orbs.append(lt)
            orb_reps.append(idx_to_coords(idx, q, n))
            orb_sizes.append(0)
        orb_sizes[orb_id[lt]] += 1
    K = len(orbs)
    # Build real character table M[freq_orb, space_orb] = sum_{x in space_orb} cos(2pi <xi, x>/q)
    # Wait: u_hat(xi)^2 = sum_x p(x) cos(2pi <xi, x>/q), where p = u * u~ is Lee-symmetrized (real even).
    # For each Galois-bad freq orbit (excluding 0), enforce u_hat(xi)^2 == 0!
    # Wait: for p(x) >= 0, sum_x p(x) = 1, p(0) = ||u||_2^2.
    # For each freq xi (take 1 rep per freq orbit, actually check ALL Gal-bad coords in Z_q^n?
    # Since p is invariant under S_n x Z_2^n, wait: is the LP-B2 extremizer invariant under full Z_2^n?
    # Move 61 used Lee-type orbits (S_n x Z_2^n invariant) where cos sums only depend on orbits!
    # Check: if p is invariant under S_n x Z_2^n, then sum_{x in O} cos(2pi <xi, x>/q) is constant on xi in O_f!
    M = np.zeros((K, K), dtype=np.float64)
    for fi in range(K):
        xi = orb_reps[fi]
        for si in range(K):
            if orb_sizes[si] == 1 and orbs[si] == (0,) * n:
                M[fi, si] = 1.0
    # Compute full orbit sums
    for x in range(N):
        c = idx_to_coords(x, q, n)
        si = orb_id[lee_type(c, q)]
        for fi in range(K):
            xi = orb_reps[fi]
            ip = sum(xi[j] * c[j] for j in range(n)) % q
            M[fi, si] += math.cos(2.0 * math.pi * ip / q)
    # Remove duplicate 1.0 at si=0 (already added above)
    M[:, 0] -= 1.0
    # Constraint: p(0) fixed or free; sum_si p_tot[si] = 1; p_tot[si] >= 0
    # Wait: in terms of orbit totals P_tot[si] = orb_sizes[si] * p_val[si],
    # |u_hat(xi)|^2 = sum_si (M[fi, si] / orb_sizes[si]) * P_tot[si].
    A_coef = np.zeros((K, K), dtype=np.float64)
    for fi in range(K):
        for si in range(K):
            A_coef[fi, si] = M[fi, si] / orb_sizes[si]
    A_eq_rows = [np.ones(K)]
    b_eq_rows = [1.0]
    A_ub_rows = []
    b_ub_rows = []
    bad_fis = []
    good_fis = []
    for fi in range(1, K):
        if is_gal_bad(orb_reps[fi], q):
            A_eq_rows.append(A_coef[fi])
            b_eq_rows.append(0.0)
            bad_fis.append(fi)
        else:
            # PSD: |u_hat(xi)|^2 >= 0
            A_ub_rows.append(-A_coef[fi])
            b_ub_rows.append(0.0)
            good_fis.append(fi)
    # Objective: maximize W1(p) = sum_{xi in good, nr==1} w(xi) |u_hat(xi)|^2
    # Wait: because p is S_n x Z_2^n symmetric, w(xi) is averaged over the orbit!
    w_orb = np.zeros(K, dtype=np.float64)
    for idx in range(1, N):
        c = idx_to_coords(idx, q, n)
        if not is_gal_bad(c, q):
            nr = sum(1 for v in c if lee_val(v, q) == r_max)
            if nr == 1:
                prod = 1.0
                for v in c:
                    if lee_val(v, q) < r_max:
                        prod *= lk[v]
                w_orb[orb_id[lee_type(c, q)]] += prod
    c_obj = np.zeros(K, dtype=np.float64)
    for fi in good_fis:
        c_obj -= w_orb[fi] * A_coef[fi]
    res = linprog(
        c_obj,
        A_ub=np.array(A_ub_rows) if A_ub_rows else None,
        b_ub=np.array(b_ub_rows) if b_ub_rows else None,
        A_eq=np.array(A_eq_rows),
        b_eq=np.array(b_eq_rows),
        bounds=(0.0, 1.0),
        method="highs",
    )
    assert res.success, f"LP-B2({q},{n}) failed: {res.message}"
    P = res.x
    p2_orb = np.array([float(np.sum(A_coef[fi] * P)) for fi in range(K)])
    shell_vals = {}
    s_all = 0.0
    for fi in good_fis:
        sv = float(orb_sizes[fi] * p2_orb[fi])
        shell_vals[str(orbs[fi])] = round(sv, 10)
        s_all += sv
    W1 = float(np.sum(w_orb * p2_orb))
    mu = float(2.0 * u1 / l0 - W1 / (n * (l0 ** n)))
    return {
        "q": q, "n": n, "n_orbs": K, "p0": float(P[0]),
        "shells": shell_vals, "S_all": float(s_all), "W1": float(W1), "mu": float(mu),
    }


def make_base_c5_3() -> np.ndarray:
    """I_5 x V_1 = {(x0, x1, x2) : x1 + 2*x2 === 0 mod 5} (25 pts)."""
    u = np.zeros(125, dtype=np.float64)
    for x0 in range(5):
        for x1 in range(5):
            for x2 in range(5):
                if (x1 + 2 * x2) % 5 == 0:
                    u[coords_to_idx((x0, x1, x2), 5)] = 1.0 / 25.0
    return u


def make_base_c7_4() -> np.ndarray:
    """H^perp x V_1 = {(x0,x1,x2,x3) : x0 + 2*x1 + 3*x2 === 0 mod 7} (343 pts)."""
    u = np.zeros(2401, dtype=np.float64)
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                if (x0 + 2 * x1 + 3 * x2) % 7 == 0:
                    for x3 in range(7):
                        u[coords_to_idx((x0, x1, x2, x3), 7)] = 1.0 / 343.0
    return u


def run_z2_task(
    lib: ctypes.CDLL,
    name: str,
    fdata: dict,
    obj_mode: int,
    w_freq: np.ndarray,
    base_subg: np.ndarray,
    rep_pts: np.ndarray,
    n_starts: int,
    n_threads: int,
    n_iters: int,
    max_dyk: int,
    seed: int,
) -> dict:
    N = fdata["N"]
    best_val = ctypes.c_double(0.0)
    best_gal = ctypes.c_double(0.0)
    best_u = np.zeros(N, dtype=np.float64)
    start_vals = np.zeros(n_starts, dtype=np.float64)
    t0 = time.perf_counter()
    lib.run_z2_pgd_multistart(
        N, fdata["q"], fdata["n"], obj_mode,
        fdata["gal_bad"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        fdata["neg_idx"].ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        w_freq.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        base_subg.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        rep_pts.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        len(rep_pts), n_starts, n_threads, n_iters, max_dyk, seed,
        ctypes.byref(best_val), ctypes.byref(best_gal),
        best_u.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        start_vals.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    elapsed = time.perf_counter() - t0
    info = eval_shells_and_mu(best_u, fdata)
    top_idx = np.argsort(best_u)[::-1][:10]
    top_atoms = [
        {"coords": list(idx_to_coords(int(i), fdata["q"], fdata["n"])), "val": round(float(best_u[i]), 8)}
        for i in top_idx if best_u[i] > 1e-6
    ]
    rec = {
        "name": name,
        "obj_mode": obj_mode,
        "n_starts": n_starts,
        "elapsed_s": round(elapsed, 3),
        "best_val_c": float(best_val.value),
        "best_gal_c": float(best_gal.value),
        "top5_starts": [round(float(x), 8) for x in sorted(start_vals.tolist(), reverse=True)[:5]],
        "eval": info,
        "top_atoms": top_atoms,
    }
    print(
        f"[{name}] l2={info['l2']:.8f} W1={info['W1']:.6f} mu={info['mu_direct']:.8f} "
        f"gal={info['gal_err']:.2e} min_u={info['min_u']:.2e} S_all={info['S_all']:.6f} t={elapsed:.2f}s",
        flush=True,
    )
    return rec, best_u


def main() -> None:
    t_all = time.perf_counter()
    ast_res = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_res}", flush=True)
    lib = compile_c99_lib()

    # ============ PART 1: Exact C_5^3 Fourier-Shell Anatomy ============
    f5 = build_freq_data(5, 3)
    shell_sizes_5 = {str(k): len(v) for k, v in f5["shells"].items()}
    assert sum(len(v) for v in f5["shells"].values()) == 72, shell_sizes_5
    A5, b5, lines5 = build_c5_3_lp()
    base5 = make_base_c5_3()
    base5_info = eval_shells_and_mu(base5, f5)
    print(f"[C5^3 I5xV1] {base5_info}", flush=True)

    # Exact FW for max ||u||_2^2 (to recover 29/625), each shell, and W_1
    w_all_5 = np.zeros(125, dtype=np.float64)
    for idxs in f5["shells"].values():
        for i in idxs:
            w_all_5[i] = 1.0
    fw_l2_5 = fw_quad_c5_3(A5, b5, w_all_5, n_starts=128, n_iters=40)
    u_29_625 = fw_l2_5["best_u"]
    info_29_625 = eval_shells_and_mu(u_29_625, f5)
    print(f"[C5^3 max_l2 FW] l2={info_29_625['l2']:.8f} mu={info_29_625['mu_direct']:.8f} shells={info_29_625['shells']}", flush=True)

    fw_shells_5 = {}
    for lt, idxs in f5["shells"].items():
        w_sh = np.zeros(125, dtype=np.float64)
        for i in idxs:
            w_sh[i] = 1.0
        r = fw_quad_c5_3(A5, b5, w_sh, n_starts=128, n_iters=40)
        ei = eval_shells_and_mu(r["best_u"], f5)
        fw_shells_5[str(lt)] = {
            "max_shell": r["max_val"],
            "top5": [round(x, 8) for x in r["top5"]],
            "eval": ei,
        }
        print(f"[C5^3 FW max {lt}] val={r['max_val']:.8f} mu={ei['mu_direct']:.8f} l2={ei['l2']:.8f} shells={ei['shells']}", flush=True)

    fw_W1_5 = fw_quad_c5_3(A5, b5, f5["w_W1"], n_starts=128, n_iters=40)
    info_W1_5 = eval_shells_and_mu(fw_W1_5["best_u"], f5)
    print(f"[C5^3 FW max W1] W1={fw_W1_5['max_val']:.8f} mu={info_W1_5['mu_direct']:.8f} shells={info_W1_5['shells']}", flush=True)

    # Single-frequency LP maxima max_{u in K_3^Gal} Re(u_hat(xi)) for each shell rep
    single_freq_lp_5 = {}
    for lt, idxs in f5["shells"].items():
        xi = idx_to_coords(idxs[0], 5, 3)
        c_vec = np.array([
            math.cos(2.0 * math.pi * sum(xi[j] * idx_to_coords(x, 5, 3)[j] for j in range(3)) / 5.0)
            for x in range(125)
        ])
        r_max = linprog(-c_vec, A_eq=A5, b_eq=b5, bounds=(0.0, 1.0), method="highs")
        r_min = linprog(c_vec, A_eq=A5, b_eq=b5, bounds=(0.0, 1.0), method="highs")
        assert r_max.success and r_min.success
        single_freq_lp_5[str(lt)] = {
            "xi": list(xi),
            "max_Re_uhat": float(-r_max.fun),
            "min_Re_uhat": float(r_min.fun),
            "max_Re_sq": float(max(abs(-r_max.fun), abs(r_min.fun)) ** 2),
        }
        print(f"[C5^3 single-freq LP {lt} xi={xi}] max={-r_max.fun:.6f} min={r_min.fun:.6f}", flush=True)

    # LP-B2 shell comparisons
    lpb2_5 = solve_lp_b2_shells(5, 3)
    lpb2_7 = solve_lp_b2_shells(7, 4)
    print(f"[LP-B2 C5^3] mu={lpb2_5['mu']:.8f} W1={lpb2_5['W1']:.6f} S_all={lpb2_5['S_all']:.6f} shells={lpb2_5['shells']}", flush=True)
    print(f"[LP-B2 C7^4] mu={lpb2_7['mu']:.8f} W1={lpb2_7['W1']:.6f} S_all={lpb2_7['S_all']:.6f} shells={lpb2_7['shells']}", flush=True)

    # ============ PART 2: Calibrated C99 Z_2 Optimizer ============
    # Rep pts: one point per distinct Lee type (scanning ALL Galois-good & bad types)
    rep5 = []
    seen5 = set()
    for idx in range(1, 125):
        lt = lee_type(idx_to_coords(idx, 5, 3), 5)
        if lt not in seen5:
            seen5.add(lt); rep5.append(idx)
    rep5_arr = np.array(rep5, dtype=np.int32)

    cal_c5_l2, cal_c5_u_l2 = run_z2_task(
        lib, "cal_c5_3_z2_max_l2", f5, 0, np.ones(125), base5, rep5_arr,
        n_starts=256, n_threads=32, n_iters=600, max_dyk=600, seed=6611,
    )
    cal_c5_W1, cal_c5_u_W1 = run_z2_task(
        lib, "cal_c5_3_z2_max_W1", f5, 1, f5["w_W1"], base5, rep5_arr,
        n_starts=256, n_threads=32, n_iters=600, max_dyk=600, seed=6612,
    )
    cal_c5_caught_29_625 = cal_c5_l2["eval"]["l2"] >= 0.046399
    cal_c5_mu_holds = cal_c5_W1["eval"]["mu_direct"] >= base5_info["mu_direct"] - 1e-6
    print(f"[CAL C5^3 Z2] caught_29_625={cal_c5_caught_29_625} mu_holds={cal_c5_mu_holds}", flush=True)

    # Main C_7^4 Z_2 run (N = 2,401)
    f7 = build_freq_data(7, 4)
    shell_sizes_7 = {str(k): len(v) for k, v in f7["shells"].items()}
    base7 = make_base_c7_4()
    base7_info = eval_shells_and_mu(base7, f7)
    print(f"[C7^4 H^perp x V1] {base7_info}", flush=True)

    rep7 = []
    seen7 = set()
    for idx in range(1, 2401):
        lt = lee_type(idx_to_coords(idx, 7, 4), 7)
        if lt not in seen7:
            seen7.add(lt); rep7.append(idx)
    rep7_arr = np.array(rep7, dtype=np.int32)

    w_s0123 = np.zeros(2401, dtype=np.float64)
    for i in f7["shells"][(0, 1, 2, 3)]:
        w_s0123[i] = 1.0

    c7_l2, c7_u_l2 = run_z2_task(
        lib, "main_c7_4_z2_max_l2", f7, 0, np.ones(2401), base7, rep7_arr,
        n_starts=256, n_threads=32, n_iters=400, max_dyk=400, seed=6621,
    )
    c7_W1, c7_u_W1 = run_z2_task(
        lib, "main_c7_4_z2_max_W1", f7, 1, f7["w_W1"], base7, rep7_arr,
        n_starts=256, n_threads=32, n_iters=400, max_dyk=400, seed=6622,
    )
    c7_s0123, c7_u_s0123 = run_z2_task(
        lib, "main_c7_4_z2_max_S0123", f7, 2, w_s0123, base7, rep7_arr,
        n_starts=128, n_threads=32, n_iters=400, max_dyk=400, seed=6623,
    )

    out = {
        "campaign": "move66_66b_shell_mu_anatomy_and_c7n4_z2_probe",
        "ast_check": ast_res,
        "part1_c5_3": {
            "shell_sizes": shell_sizes_5,
            "I5_x_V1": base5_info,
            "fw_max_l2_29_625": info_29_625,
            "u_29_625": [round(float(x), 12) for x in u_29_625.tolist()],
            "fw_shells": fw_shells_5,
            "fw_max_W1": info_W1_5,
            "single_freq_lp": single_freq_lp_5,
            "lp_b2": lpb2_5,
        },
        "part2_cal_c5_3_z2": {
            "caught_29_625": bool(cal_c5_caught_29_625),
            "mu_holds": bool(cal_c5_mu_holds),
            "max_l2": cal_c5_l2,
            "max_W1": cal_c5_W1,
            "u_l2": [round(float(x), 12) for x in cal_c5_u_l2.tolist()],
        },
        "part2_main_c7_4_z2": {
            "shell_sizes": shell_sizes_7,
            "Hperp_x_V1": base7_info,
            "lp_b2": lpb2_7,
            "max_l2": c7_l2,
            "max_W1": c7_W1,
            "max_S0123": c7_s0123,
            "beats_1_343": bool(c7_l2["eval"]["l2"] > (1.0 / 343.0) + 1e-6),
            "beats_mu_hpv1": bool(c7_W1["eval"]["mu_direct"] < base7_info["mu_direct"] - 1e-6),
            "beats_S0123_6": bool(c7_s0123["eval"]["shells"]["(0, 1, 2, 3)"] > 6.0 + 1e-5),
        },
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    if out["part2_main_c7_4_z2"]["beats_1_343"]:
        out["part2_main_c7_4_z2"]["u_l2_best"] = [round(float(x), 12) for x in c7_u_l2.tolist()]
    if out["part2_main_c7_4_z2"]["beats_mu_hpv1"]:
        out["part2_main_c7_4_z2"]["u_W1_best"] = [round(float(x), 12) for x in c7_u_W1.tolist()]
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
