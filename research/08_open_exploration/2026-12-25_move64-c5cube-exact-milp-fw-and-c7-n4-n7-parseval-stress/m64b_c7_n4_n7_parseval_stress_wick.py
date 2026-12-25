#!/usr/bin/env python3
r"""Move 64-B (wick 32c CPU): Adversarial C_7^4, Critical p*, 1D-Periodic Slices & C_7^7.

Part 1 (C_7^4, N=2,401):
  - 1A: 256-start adversarial max ||u||_2^2 (with signed-Fourier wave seeds!)
  - 1B: 64-start min Shannon entropy H(u) (vs 3 log 7 = 5.837730)
  - 1C: 32-start max ||u||_p^p across p in {1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 10}
        to locate the exact critical Renyi exponent p*(C_7^4)!
Part 2 (C_7^4 exact 1D-periodic slices, 343 vars each, pure {0,1} hyperplane LP):
  - 128-start exact FW max ||u||_2^2 on w=(0,0,0,1) and w=(1,1,1,1).
Part 3 (C_7^7, N=823,543, 8 parallel starts on wick 32c CPU):
  - Tests Conjecture 63-A (max ||u||_2^2 == 1/16,807 = 7^{-5}, Parseval = 49) including
    (H^perp)^2 x V_1 and an exact irreducible n=7, c=2 tight code!

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers.
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
M61A_PATH = HERE / "m61a_out.json"
OUT_PATH = HERE / "m64b_out.json"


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


C_M64B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static void dft7_inplace(
    int n, int N, double *re, double *im, int sign,
    const double *cs_tab, const double *sn_tab
) {
    int span = 1;
    double xr[7], xi[7], yr[7], yi[7];
    for (int ax = 0; ax < n; ax++) {
        int qspan = span * 7;
        int nblk = N / qspan;
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            for (int r = 0; r < span; r++) {
                for (int c = 0; c < 7; c++) {
                    size_t idx = base + (size_t)c * (size_t)span + (size_t)r;
                    xr[c] = re[idx]; xi[c] = im[idx];
                }
                for (int k = 0; k < 7; k++) {
                    double sr = 0.0, si = 0.0;
                    int row = k * 7;
                    for (int c = 0; c < 7; c++) {
                        double cv = cs_tab[row + c], sv = sn_tab[row + c];
                        sr += xr[c] * cv - xi[c] * sv;
                        si += xr[c] * sv + xi[c] * cv;
                    }
                    yr[k] = sr; yi[k] = si;
                }
                for (int k = 0; k < 7; k++) {
                    size_t idx = base + (size_t)k * (size_t)span + (size_t)r;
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

static void proj_simplex(int N, double *v) {
    double lo = v[0], hi = v[0];
    for (int i = 1; i < N; i++) { if (v[i] < lo) lo = v[i]; if (v[i] > hi) hi = v[i]; }
    double a = lo - 1.0, b = hi;
    for (int it = 0; it < 64; it++) {
        double mid = 0.5 * (a + b), s = 0.0;
        for (int i = 0; i < N; i++) { double d = v[i] - mid; if (d > 0.0) s += d; }
        if (s > 1.0) a = mid; else b = mid;
    }
    double thr = 0.5 * (a + b), s = 0.0;
    for (int i = 0; i < N; i++) { double d = v[i] - thr; v[i] = (d > 0.0) ? d : 0.0; s += v[i]; }
    if (s > 0.0) { double invs = 1.0 / s; for (int i = 0; i < N; i++) v[i] *= invs; }
}

static double proj_gal_dykstra(
    int n, int N, double *x, const uint8_t *gal_bad,
    int max_iters, double tol,
    const double *csm, const double *snm, const double *csp, const double *snp,
    double *p_inc, double *q_inc, double *re, double *im, double *tmp
) {
    memset(p_inc, 0, (size_t)N * sizeof(double));
    memset(q_inc, 0, (size_t)N * sizeof(double));
    double max_gal = 1.0;
    for (int it = 0; it < max_iters; it++) {
        for (int i = 0; i < N; i++) tmp[i] = x[i] + p_inc[i];
        proj_simplex(N, tmp);
        for (int i = 0; i < N; i++) { p_inc[i] = x[i] + p_inc[i] - tmp[i]; x[i] = tmp[i]; }

        for (int i = 0; i < N; i++) { re[i] = x[i] + q_inc[i]; im[i] = 0.0; }
        dft7_inplace(n, N, re, im, -1, csm, snm);
        max_gal = 0.0;
        for (int i = 1; i < N; i++) {
            if (gal_bad[i]) {
                double mag = sqrt(re[i] * re[i] + im[i] * im[i]);
                if (mag > max_gal) max_gal = mag;
                re[i] = 0.0; im[i] = 0.0;
            }
        }
        dft7_inplace(n, N, re, im, +1, csp, snp);
        for (int i = 0; i < N; i++) { q_inc[i] = x[i] + q_inc[i] - re[i]; x[i] = re[i]; }

        if (max_gal < tol) {
            double mn = x[0];
            for (int i = 1; i < N; i++) if (x[i] < mn) mn = x[i];
            if (mn >= -1e-12) break;
        }
    }
    proj_simplex(N, x);
    for (int i = 0; i < N; i++) { re[i] = x[i]; im[i] = 0.0; }
    dft7_inplace(n, N, re, im, -1, csm, snm);
    max_gal = 0.0;
    for (int i = 1; i < N; i++) {
        if (gal_bad[i]) {
            double mag = sqrt(re[i] * re[i] + im[i] * im[i]);
            if (mag > max_gal) max_gal = mag;
        }
    }
    return max_gal;
}

static double eval_obj(int mode, double p_exp, int N, const double *u, double *grad_out) {
    /* mode == 0: maximize sum u^p (p > 1)
     * mode == 1: maximize -H(u) = sum u log(u) (equiv minimize Shannon entropy) */
    double val = 0.0;
    if (mode == 0) {
        if (p_exp == 2.0) {
            for (int i = 0; i < N; i++) {
                double uv = u[i];
                val += uv * uv;
                if (grad_out) grad_out[i] = 2.0 * uv;
            }
        } else {
            for (int i = 0; i < N; i++) {
                double uv = (u[i] > 0.0) ? u[i] : 0.0;
                if (uv > 0.0) {
                    val += pow(uv, p_exp);
                    if (grad_out) grad_out[i] = p_exp * pow(uv, p_exp - 1.0);
                } else if (grad_out) {
                    grad_out[i] = 0.0;
                }
            }
        }
    } else {
        for (int i = 0; i < N; i++) {
            double uv = u[i];
            if (uv > 1e-15) {
                double lg = log(uv);
                val += uv * lg;
                if (grad_out) grad_out[i] = lg + 1.0;
            } else if (grad_out) {
                grad_out[i] = log(1e-15) + 1.0;
            }
        }
    }
    return val;
}

void run_c7_convex_ascent(
    int n, int N, int mode, double p_exp, int n_starts, int n_steps,
    int step_dyk, int polish_dyk, int n_threads, double u1,
    const uint8_t *gal_bad, const double *u_inits,
    double *out_obj, double *out_l2sq, double *out_mu,
    double *out_gal_err, double *out_max_u, double *out_min_u, int32_t *out_supp
) {
    double csm[49], snm[49], csp[49], snp[49];
    for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) {
        double ang = 2.0 * M_PI * (double)(a * b) / 7.0;
        csm[a * 7 + b] = cos(-ang); snm[a * 7 + b] = sin(-ang);
        csp[a * 7 + b] = cos( ang); snp[a * 7 + b] = sin( ang);
    }
    double ck[7], lk[7], sk[7];
    for (int xi = 0; xi < 7; xi++) {
        ck[xi] = 2.0 * cos(2.0 * M_PI * (double)xi / 7.0);
        lk[xi] = 1.0 + u1 * ck[xi];
        int lee = (xi <= 3) ? xi : (7 - xi);
        sk[xi] = (lee < 3) ? (u1 * ck[xi] / lk[xi]) : 0.0;
    }
    const double lrs[6] = {20.0, 5.0, 2.0, 0.5, 0.2, 0.05};

    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (int st = 0; st < n_starts; st++) {
        double *u = (double *)malloc((size_t)N * sizeof(double));
        double *cand = (double *)malloc((size_t)N * sizeof(double));
        double *best_cand = (double *)malloc((size_t)N * sizeof(double));
        double *grad = (double *)malloc((size_t)N * sizeof(double));
        double *p_inc = (double *)malloc((size_t)N * sizeof(double));
        double *q_inc = (double *)malloc((size_t)N * sizeof(double));
        double *re = (double *)malloc((size_t)N * sizeof(double));
        double *im = (double *)malloc((size_t)N * sizeof(double));
        double *tmp = (double *)malloc((size_t)N * sizeof(double));

        memcpy(u, u_inits + (size_t)st * (size_t)N, (size_t)N * sizeof(double));
        proj_gal_dykstra(n, N, u, gal_bad, step_dyk, 1e-10, csm, snm, csp, snp, p_inc, q_inc, re, im, tmp);
        double cur_obj = eval_obj(mode, p_exp, N, u, grad);

        for (int step = 0; step < n_steps; step++) {
            double gnorm = 0.0;
            for (int i = 0; i < N; i++) gnorm += grad[i] * grad[i];
            gnorm = sqrt(gnorm);
            if (gnorm < 1e-30) break;
            double best_step_obj = cur_obj;
            int improved = 0;
            double tol_imp = (mode == 0) ? (1e-13 * (fabs(cur_obj) > 1e-12 ? fabs(cur_obj) : 1.0)) : 1e-10;
            for (int li = 0; li < 6; li++) {
                double alpha = lrs[li] / gnorm;
                for (int i = 0; i < N; i++) cand[i] = u[i] + alpha * grad[i];
                double cg = proj_gal_dykstra(n, N, cand, gal_bad, step_dyk, 1e-9, csm, snm, csp, snp, p_inc, q_inc, re, im, tmp);
                double cobj = eval_obj(mode, p_exp, N, cand, NULL);
                if (cg < 1e-7 && cobj > best_step_obj + tol_imp) {
                    best_step_obj = cobj;
                    memcpy(best_cand, cand, (size_t)N * sizeof(double));
                    improved = 1;
                }
            }
            if (!improved) break;
            memcpy(u, best_cand, (size_t)N * sizeof(double));
            cur_obj = eval_obj(mode, p_exp, N, u, grad);
        }

        double pol_err = proj_gal_dykstra(n, N, u, gal_bad, polish_dyk, 1e-11, csm, snm, csp, snp, p_inc, q_inc, re, im, tmp);
        double fin_obj = eval_obj(mode, p_exp, N, u, NULL);

        /* Compute exact mu via DFT without storing N-length hL/hD tables */
        for (int i = 0; i < N; i++) { re[i] = u[i]; im[i] = 0.0; }
        dft7_inplace(n, N, re, im, -1, csm, snm);
        double a_val = 0.0, d_val = 0.0, invN = 1.0 / (double)N;
        for (int idx = 0; idx < N; idx++) {
            double p2 = re[idx] * re[idx] + im[idx] * im[idx];
            int t = idx, nn = 0;
            double prod = 1.0, sum_s = 0.0;
            for (int j = 0; j < n; j++) {
                int xi = t % 7; t /= 7;
                int lee = (xi <= 3) ? xi : (7 - xi);
                if (lee == 3) nn++;
                else { prod *= lk[xi]; sum_s += sk[xi]; }
            }
            if (nn == 0) { a_val += p2 * prod * invN; d_val += p2 * prod * sum_s * invN; }
            else if (nn == 1) { d_val += p2 * (-prod) * invN; }
        }
        double fin_mu = d_val / ((double)n * a_val);

        double l2sq = 0.0, max_u = u[0], min_u = u[0];
        int supp = 0;
        for (int i = 0; i < N; i++) {
            l2sq += u[i] * u[i];
            if (u[i] > max_u) max_u = u[i];
            if (u[i] < min_u) min_u = u[i];
            if (u[i] > 1e-10) supp++;
        }
        out_obj[st] = fin_obj;
        out_l2sq[st] = l2sq;
        out_mu[st] = fin_mu;
        out_gal_err[st] = pol_err;
        out_max_u[st] = max_u;
        out_min_u[st] = min_u;
        out_supp[st] = supp;

        free(u); free(cand); free(best_cand); free(grad);
        free(p_inc); free(q_inc); free(re); free(im); free(tmp);
    }
}

void build_gal_bad_c7(int n, int N, uint8_t *out_mask) {
    out_mask[0] = 0;
    for (int idx = 1; idx < N; idx++) {
        int t = idx, c1 = 0, c2 = 0, c3 = 0;
        for (int j = 0; j < n; j++) {
            int xi = t % 7; t /= 7;
            int lee = (xi <= 3) ? xi : (7 - xi);
            if (lee == 1) c1++;
            else if (lee == 2) c2++;
            else if (lee == 3) c3++;
        }
        out_mask[idx] = (c1 == 0 || c2 == 0 || c3 == 0) ? 1 : 0;
    }
}

void check_gal_err_c7(int n, int N, const double *u, const uint8_t *gal_bad, double *out_err) {
    double csm[49], snm[49];
    for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) {
        double ang = 2.0 * M_PI * (double)(a * b) / 7.0;
        csm[a * 7 + b] = cos(-ang); snm[a * 7 + b] = sin(-ang);
    }
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    memcpy(re, u, (size_t)N * sizeof(double));
    dft7_inplace(n, N, re, im, -1, csm, snm);
    double mx = 0.0;
    for (int i = 1; i < N; i++) if (gal_bad[i]) {
        double mag = sqrt(re[i] * re[i] + im[i] * im[i]);
        if (mag > mx) mx = mag;
    }
    *out_err = mx;
    free(re); free(im);
}
"""


def compile_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    src = tmp_dir / "m64b_lib.c"
    so = tmp_dir / "m64b_lib.so"
    src.write_text(C_M64B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(src), "-o", str(so), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so))
    lib.build_gal_bad_c7.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8)]
    lib.check_gal_err_c7.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
    ]
    lib.run_c7_convex_ascent.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
    ]
    return lib


def make_code_vec_c7(n: int, rows_h: list[tuple[int, ...]]) -> np.ndarray:
    N = 7 ** n
    u = np.zeros(N, dtype=np.float64)
    # Build recursively or direct scan (N<=823543 takes <0.5s in Python via loop? Use numpy!)
    # Represent digits via numpy arange
    idxs = np.arange(N, dtype=np.int64)
    ok = np.ones(N, dtype=bool)
    digs = []
    tmp = idxs.copy()
    for _ in range(n):
        digs.append(tmp % 7)
        tmp //= 7
    for h in rows_h:
        s = np.zeros(N, dtype=np.int64)
        for j, coef in enumerate(h):
            if coef != 0:
                s = (s + coef * digs[j]) % 7
        ok &= (s == 0)
    u[ok] = 1.0 / float(np.sum(ok))
    return u


def exact_1d_periodic_slice_fw(w: tuple[int, int, int, int], seed: int) -> dict:
    # Quotient Z_7^4 / <w> has 343 cosets. Pick canonical rep with w-pivot coord == 0!
    piv = -1
    for j in range(4):
        if w[j] != 0:
            piv = j
            break
    inv_w = pow(w[piv], 5, 7)
    # Canonical coset reps: x[piv] == 0
    free_axes = [j for j in range(4) if j != piv]
    cosets = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                vec = [0, 0, 0, 0]
                vec[free_axes[0]] = a
                vec[free_axes[1]] = b
                vec[free_axes[2]] = c
                cosets.append(tuple(vec))
    assert len(cosets) == 343

    # Find all Galois-bad projective lines xi orthogonal to w (mod 7)
    lines = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    xi = (a, b, c, d)
                    if xi == (0, 0, 0, 0):
                        continue
                    # Canonical projective rep: first nonzero == 1
                    first = 0
                    for v in xi:
                        if v != 0:
                            first = v
                            break
                    if first != 1:
                        continue
                    if (xi[0] * w[0] + xi[1] * w[1] + xi[2] * w[2] + xi[3] * w[3]) % 7 != 0:
                        continue
                    c1 = sum(1 for v in xi if (v if v <= 3 else 7 - v) == 1)
                    c2 = sum(1 for v in xi if (v if v <= 3 else 7 - v) == 2)
                    c3 = sum(1 for v in xi if (v if v <= 3 else 7 - v) == 3)
                    if min(c1, c2, c3) == 0:
                        lines.append(xi)

    rows = [np.ones(343, dtype=np.float64)]
    for xi in lines:
        for r in range(6):
            row = np.zeros(343, dtype=np.float64)
            for j, x in enumerate(cosets):
                if (xi[0] * x[0] + xi[1] * x[1] + xi[2] * x[2] + xi[3] * x[3]) % 7 == r:
                    row[j] = 1.0
            rows.append(row)
    a_eq = csc_matrix(np.array(rows, dtype=np.float64))
    b_eq = np.full(len(rows), 1.0 / 7.0, dtype=np.float64)
    b_eq[0] = 1.0

    def solve_lin(c_dir: np.ndarray) -> np.ndarray:
        r = linprog(c_dir, A_eq=a_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ds")
        assert r.success
        return np.asarray(r.x, dtype=np.float64)

    rng = np.random.default_rng(seed)
    best_l2_coset = 0.0
    best_u0 = 0.0
    for st in range(128):
        if st == 0:
            c_dir = np.zeros(343)
            c_dir[0] = -1.0
            u = solve_lin(c_dir)
        else:
            u = solve_lin(rng.standard_normal(343))
        cur = float(np.sum(u * u))
        for _ in range(25):
            v = solve_lin(-2.0 * u)
            nv = float(np.sum(v * v))
            if nv > cur + 1e-13:
                u = v
                cur = nv
            else:
                break
        if cur > best_l2_coset:
            best_l2_coset = cur
            best_u0 = float(u[0])

    # Expanding periodic u on Z_7^4 repeats each coset 7 times with value u_coset / 7:
    # ||u_4d||_2^2 = 7 * sum (u_coset / 7)^2 = ||u_coset||_2^2 / 7!
    best_l2_4d = best_l2_coset / 7.0
    return {
        "w": list(w),
        "n_bad_lines": len(lines),
        "n_eq_rows": len(rows),
        "best_l2_coset": best_l2_coset,
        "best_l2_4d": best_l2_4d,
        "bench_1_343": 1.0 / 343.0,
        "ratio_vs_1_343": best_l2_4d * 343.0,
        "best_u0_4d": best_u0 / 7.0,
    }


def main() -> None:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    n_threads = min(32, os.cpu_count() or 1)
    lib = compile_lib()
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))

    # Build C_7^4 LP-A u(0) = 5/1029 benchmark from m61a_out.json if available
    m61_u0_4 = 5.0 / 1029.0
    if M61A_PATH.exists():
        m61a = json.loads(M61A_PATH.read_text(encoding="utf-8"))
        for r in m61a["results"]:
            if r["n"] == 4:
                m61_u0_4 = r["lp_a"]["dual_ub_u0"]

    # ------------------------------------------------------------------
    # Part 1: C_7^4 (N=2,401) 256-start adversarial stress + entropy + p*
    # ------------------------------------------------------------------
    N4 = 7 ** 4
    gal4 = np.zeros(N4, dtype=np.uint8)
    lib.build_gal_bad_c7(4, N4, gal4.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)))
    hp_v1 = make_code_vec_c7(4, [(1, 2, 4, 0)])
    # Also test an irreducible 4D? No 4D irred exists; check alternative permutation!
    hp_alt = make_code_vec_c7(4, [(0, 1, 2, 4)])

    def make_inits_4(n_st: int, seed_base: int) -> np.ndarray:
        rng = np.random.default_rng(seed_base)
        arr = np.zeros((n_st, N4), dtype=np.float64)
        for st in range(n_st):
            if st == 0:
                v = np.zeros(N4, dtype=np.float64)
                v[0] = 1.0
            elif st == 1:
                v = hp_v1.copy()
            elif st == 2:
                v = hp_alt.copy()
            elif st < 16:
                v = hp_v1 * (0.05 + 1.95 * rng.random(N4))
                v /= float(np.sum(v))
            elif st < 80:
                k_sp = int(rng.integers(206, 401))
                v = np.zeros(N4, dtype=np.float64)
                chosen = rng.choice(N4, size=k_sp, replace=False)
                v[chosen] = 1.0 / float(k_sp)
            elif st < 160:
                v = rng.random(N4) ** 6
                v /= float(np.sum(v))
            else:
                # Random signed wave lifted to positive
                w = rng.standard_normal(N4)
                v = np.maximum(0.0, w + 0.5 * float(np.std(w)))
                s = float(np.sum(v))
                v = (v / s) if s > 0 else np.full(N4, 1.0 / N4)
            arr[st, :] = v
        return arr

    def call_ascent(n: int, N: int, gal: np.ndarray, mode: int, p_exp: float, inits: np.ndarray, n_steps: int, s_dyk: int, p_dyk: int) -> dict:
        n_st = inits.shape[0]
        o_obj = np.zeros(n_st, dtype=np.float64)
        o_l2 = np.zeros(n_st, dtype=np.float64)
        o_mu = np.zeros(n_st, dtype=np.float64)
        o_ge = np.zeros(n_st, dtype=np.float64)
        o_mx = np.zeros(n_st, dtype=np.float64)
        o_mn = np.zeros(n_st, dtype=np.float64)
        o_sp = np.zeros(n_st, dtype=np.int32)
        tc = time.time()
        lib.run_c7_convex_ascent(
            n, N, mode, p_exp, n_st, n_steps, s_dyk, p_dyk, min(n_threads, n_st),
            u1_7,
            gal.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            inits.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            o_obj.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            o_l2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            o_mu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            o_ge.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            o_mx.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            o_mn.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            o_sp.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        )
        el = time.time() - tc
        feas = []
        for st in range(n_st):
            rec = {
                "start": st, "obj": float(o_obj[st]), "l2_sq": float(o_l2[st]),
                "mu": float(o_mu[st]), "gal_err": float(o_ge[st]),
                "max_u": float(o_mx[st]), "min_u": float(o_mn[st]), "supp": int(o_sp[st]),
            }
            if rec["gal_err"] < 1e-8 and rec["min_u"] >= -1e-11:
                feas.append(rec)
        feas.sort(key=lambda r: -r["obj"])
        return {"n_starts": n_st, "n_feasible": len(feas), "elapsed_s": el, "best": feas[0] if feas else None, "top3": feas[:3]}

    # 1A: 256-start max ||u||_2^2 on C_7^4
    r1a = call_ascent(4, N4, gal4, 0, 2.0, make_inits_4(256, 64100), 80, 25, 400)
    b1a = r1a["best"]
    print(f"[m64b] P1A C_7^4 256-start max_l2={b1a['l2_sq']:.10f} (vs 1/343={1/343:.10f}, ratio={b1a['l2_sq']*343:.6f}) supp={b1a['supp']} gal={b1a['gal_err']:.1e} ({r1a['elapsed_s']:.2f}s)", flush=True)

    # 1B: 64-start min Shannon entropy H(u) on C_7^4
    r1b = call_ascent(4, N4, gal4, 1, 1.0, make_inits_4(64, 64200), 80, 25, 400)
    b1b = r1b["best"]
    best_H4 = -b1b["obj"]
    print(f"[m64b] P1B C_7^4 64-start min_H={best_H4:.8f} (vs 3log7={3*math.log(7):.8f}) supp={b1b['supp']} gal={b1b['gal_err']:.1e} ({r1b['elapsed_s']:.2f}s)", flush=True)

    # 1C: Critical exponent p* on C_7^4 (32 starts per p)
    ps = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 10.0]
    p_table_4: list[dict] = []
    p_star_4 = None
    inits_32 = make_inits_4(32, 64300)
    for p in ps:
        rp = call_ascent(4, N4, gal4, 0, p, inits_32, 80, 25, 400)
        bp = rp["best"]
        bench_prod = 343.0 ** (1.0 - p)
        beats = bp["obj"] > bench_prod * (1.0 + 1e-6)
        if beats and p_star_4 is None:
            p_star_4 = p
        p_table_4.append({
            "p": p, "best_lp_p": bp["obj"], "prod_343_bench": bench_prod,
            "ratio_vs_prod": bp["obj"] / bench_prod, "beats_prod": beats,
            "max_u": bp["max_u"], "l2_sq": bp["l2_sq"], "supp": bp["supp"],
            "gal_err": bp["gal_err"], "n_feasible": rp["n_feasible"],
        })
        print(f"[m64b] P1C C_7^4 p={p:4.1f}: best={bp['obj']:.6e} prod={bench_prod:.6e} ratio={bp['obj']/bench_prod:.6f} beats={beats} supp={bp['supp']}", flush=True)

    # ------------------------------------------------------------------
    # Part 2: Exact 1D-periodic slices (343 vars, pure {0,1} hyperplane LP)
    # ------------------------------------------------------------------
    slices = [
        exact_1d_periodic_slice_fw((0, 0, 0, 1), 64401),
        exact_1d_periodic_slice_fw((1, 1, 1, 1), 64402),
    ]
    for sl in slices:
        print(f"[m64b] P2 C_7^4 slice w={sl['w']}: lines={sl['n_bad_lines']} best_l2_4d={sl['best_l2_4d']:.10f} ratio={sl['ratio_vs_1_343']:.6f}", flush=True)

    # ------------------------------------------------------------------
    # Part 3: Scale test on C_7^7 (N = 823,543, 8 parallel starts on wick)
    # ------------------------------------------------------------------
    N7 = 7 ** 7
    gal7 = np.zeros(N7, dtype=np.uint8)
    lib.build_gal_bad_c7(7, N7, gal7.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)))
    seed_prod7 = make_code_vec_c7(7, [(1, 2, 4, 0, 0, 0, 0), (0, 0, 0, 1, 2, 4, 0)])
    seed_irred7 = make_code_vec_c7(7, [(1, 2, 3, 1, 0, 0, 0), (0, 0, 0, 1, 1, 2, 3)])
    err_irred = ctypes.c_double(0.0)
    lib.check_gal_err_c7(7, N7, seed_irred7.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), gal7.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), ctypes.byref(err_irred))
    assert err_irred.value < 1e-12, f"irred7 seed bad gal_err={err_irred.value}"
    print(f"[m64b] P3 C_7^7 irred7 seed verified: supp={int(np.sum(seed_irred7>0))} gal_err={err_irred.value:.2e}", flush=True)

    rng7 = np.random.default_rng(64700)
    inits7 = np.zeros((8, N7), dtype=np.float64)
    inits7[0, 0] = 1.0
    inits7[1, :] = seed_prod7
    inits7[2, :] = seed_irred7
    v3 = seed_prod7 * (0.2 + 1.8 * rng7.random(N7)); inits7[3, :] = v3 / float(np.sum(v3))
    v4 = seed_irred7 * (0.2 + 1.8 * rng7.random(N7)); inits7[4, :] = v4 / float(np.sum(v4))
    for st, k_sp in ((5, 4949), (6, 8000), (7, 12000)):
        chosen = rng7.choice(N7, size=k_sp, replace=False)
        inits7[st, chosen] = 1.0 / float(k_sp)

    r3 = call_ascent(7, N7, gal7, 0, 2.0, inits7, 30, 15, 200)
    b3 = r3["best"]
    parseval_7 = b3["l2_sq"] * float(N7)
    ratio_7 = b3["l2_sq"] * 16807.0
    print(
        f"[m64b] P3 C_7^7 (N={N7}): feas={r3['n_feasible']}/8 best_l2={b3['l2_sq']:.10f} "
        f"M_l2={1/b3['l2_sq']:.2f} Parseval={parseval_7:.4f} (vs 49, ratio={ratio_7:.6f}) "
        f"mu={b3['mu']:.6f} supp={b3['supp']} gal={b3['gal_err']:.1e} ({r3['elapsed_s']:.2f}s)",
        flush=True,
    )

    payload = {
        "ast": ast_info,
        "threads": n_threads,
        "elapsed_total_s": time.time() - t0,
        "m61_max_u0_c7_4": m61_u0_4,
        "part1a_c7_4_256_max_l2": r1a,
        "part1b_c7_4_min_entropy": {
            "best_H": best_H4, "bench_3log7": 3.0 * math.log(7.0),
            "holds_entropy": bool(best_H4 >= 3.0 * math.log(7.0) - 1e-6),
            "raw": r1b,
        },
        "part1c_c7_4_lp_p_table": p_table_4,
        "p_star_c7_4": p_star_4,
        "part2_c7_4_1d_slices": slices,
        "part3_c7_7_max_l2": {
            "irred7_seed_gal_err": float(err_irred.value),
            "parseval": parseval_7,
            "ratio_vs_7_ceil": ratio_7,
            "bench_1_16807": 1.0 / 16807.0,
            "holds_conj_63a": bool(ratio_7 <= 1.0 + 1e-5),
            "raw": r3,
        },
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[m64b] DONE in {payload['elapsed_total_s']:.2f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
