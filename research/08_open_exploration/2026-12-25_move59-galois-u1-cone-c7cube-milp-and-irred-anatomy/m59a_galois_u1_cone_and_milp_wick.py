#!/usr/bin/env python3
r"""Move 59-A (wick 32c CPU): Move 58-B Erratum Fix, Thm 59-A1 Galois-Closed u_1-Tight Cone K_n^Gal,
Exact C_7^3 LP/MILP (max u(0) & M=42 vs 49), and C_7^6 K_6^Gal Test.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers (pure LP/MILP via scipy.optimize HiGHS only).
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m59a_out.json"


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
    for n in ast.walk(tree):
        nodes += 1
        if type(n).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:op")
        elif isinstance(n, ast.AugAssign) and type(n.op).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:augop")
        elif isinstance(n, ast.Name) and n.id.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Name({n.id})")
        elif isinstance(n, ast.Attribute) and n.attr.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Attr({n.attr})")
        elif isinstance(n, ast.Constant) and isinstance(n.value, str):
            low = n.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"L{n.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M59A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static void dft7_inplace(int n, int N, double *re, double *im, int sign) {
    static int tab_ok = 0;
    static double cs_m[7][7], sn_m[7][7], cs_p[7][7], sn_p[7][7];
    if (!tab_ok) {
        for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) {
            double ang = 2.0 * M_PI * (double)(a * b) / 7.0;
            cs_m[a][b] = cos(-ang); sn_m[a][b] = sin(-ang);
            cs_p[a][b] = cos( ang); sn_p[a][b] = sin( ang);
        }
        tab_ok = 1;
    }
    double (*cs)[7] = (sign < 0) ? cs_m : cs_p;
    double (*sn)[7] = (sign < 0) ? sn_m : sn_p;
    int span = 1;
    for (int ax = 0; ax < n; ax++) {
        int qspan = span * 7;
        int nblk = N / qspan;
        for (int o = 0; o < nblk; o++) {
            size_t base = (size_t)o * (size_t)qspan;
            double xr[7], xi[7], yr[7], yi[7];
            for (int r = 0; r < span; r++) {
                for (int c = 0; c < 7; c++) { size_t idx = base + (size_t)c * (size_t)span + (size_t)r; xr[c] = re[idx]; xi[c] = im[idx]; }
                for (int k = 0; k < 7; k++) {
                    double sr = 0.0, si = 0.0;
                    for (int c = 0; c < 7; c++) { sr += xr[c] * cs[k][c] - xi[c] * sn[k][c]; si += xr[c] * sn[k][c] + xi[c] * cs[k][c]; }
                    yr[k] = sr; yi[k] = si;
                }
                for (int k = 0; k < 7; k++) { size_t idx = base + (size_t)k * (size_t)span + (size_t)r; re[idx] = yr[k]; im[idx] = yi[k]; }
            }
        }
        span = qspan;
    }
    if (sign > 0) {
        double invN = 1.0 / (double)N;
        for (int i = 0; i < N; i++) { re[i] *= invN; im[i] *= invN; }
    }
}

void eval_mu_gal(
    int n, int N, const double *u, double u1, const uint8_t *gal_bad,
    double *grad_out, double *mu_out, double *u1_err_out, double *gal_err_out
) {
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    memcpy(re, u, (size_t)N * sizeof(double));
    dft7_inplace(n, N, re, im, -1);

    double ck[7], lk[7], sk[7];
    for (int xi = 0; xi < 7; xi++) {
        ck[xi] = 2.0 * cos(2.0 * M_PI * (double)xi / 7.0);
        lk[xi] = 1.0 + u1 * ck[xi];
        int lee = (xi <= 3) ? xi : (7 - xi);
        sk[xi] = (lee < 3) ? (u1 * ck[xi] / lk[xi]) : 0.0;
    }
    double max_u1 = 0.0, max_gal = 0.0, a_val = 0.0, d_val = 0.0;
    double invN = 1.0 / (double)N;
    for (int idx = 0; idx < N; idx++) {
        double p2 = re[idx] * re[idx] + im[idx] * im[idx];
        double mag = sqrt(p2);
        if (idx != 0 && gal_bad[idx] && mag > max_gal) max_gal = mag;
        int tmp = idx, nn = 0;
        double prod = 1.0, sum_s = 0.0;
        for (int j = 0; j < n; j++) {
            int xi = tmp % 7; tmp /= 7;
            int lee = (xi <= 3) ? xi : (7 - xi);
            if (lee == 3) nn++;
            else { prod *= lk[xi]; sum_s += sk[xi]; }
        }
        double hL = 0.0, hD = 0.0;
        if (nn == 0) {
            if (idx != 0 && mag > max_u1) max_u1 = mag;
            hL = prod;
            hD = prod * sum_s;
        } else if (nn == 1) {
            hD = -prod;
        }
        a_val += p2 * hL * invN;
        d_val += p2 * hD * invN;
        re[idx] *= hD;
        im[idx] *= hD;
    }
    dft7_inplace(n, N, re, im, +1);
    double denom = (double)n * a_val;
    for (int i = 0; i < N; i++) grad_out[i] = (2.0 / denom) * re[i];
    *mu_out = d_val / denom;
    *u1_err_out = max_u1;
    *gal_err_out = max_gal;
    free(re); free(im);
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
    double tau = 0.5 * (a + b), s = 0.0;
    for (int i = 0; i < N; i++) { double d = v[i] - tau; v[i] = (d > 0.0) ? d : 0.0; s += v[i]; }
    if (s > 0.0) { double inv = 1.0 / s; for (int i = 0; i < N; i++) v[i] *= inv; }
}

void proj_gal_cone(int n, int N, double *x, const uint8_t *gal_bad, int max_iter, double *err_out) {
    double *p = (double *)calloc((size_t)N, sizeof(double));
    double *q = (double *)calloc((size_t)N, sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *z = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    double max_bad = 1.0;

    for (int it = 0; it < max_iter; it++) {
        for (int i = 0; i < N; i++) { y[i] = x[i] + p[i]; im[i] = 0.0; }
        dft7_inplace(n, N, y, im, -1);
        max_bad = 0.0;
        for (int i = 1; i < N; i++) {
            if (gal_bad[i]) {
                double m = sqrt(y[i] * y[i] + im[i] * im[i]);
                if (m > max_bad) max_bad = m;
                y[i] = 0.0; im[i] = 0.0;
            }
        }
        y[0] = 1.0; im[0] = 0.0;
        dft7_inplace(n, N, y, im, +1);
        for (int i = 0; i < N; i++) p[i] = x[i] + p[i] - y[i];
        for (int i = 0; i < N; i++) z[i] = y[i] + q[i];
        proj_simplex(N, z);
        for (int i = 0; i < N; i++) { q[i] = y[i] + q[i] - z[i]; x[i] = z[i]; }
        if (max_bad < 1e-8 && it >= 3) break;
    }
    for (int i = 0; i < N; i++) { y[i] = x[i]; im[i] = 0.0; }
    dft7_inplace(n, N, y, im, -1);
    max_bad = 0.0;
    for (int i = 1; i < N; i++) if (gal_bad[i]) {
        double m = sqrt(y[i] * y[i] + im[i] * im[i]);
        if (m > max_bad) max_bad = m;
    }
    *err_out = max_bad;
    free(im); free(z); free(y); free(q); free(p);
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    cp = tmp_dir / "_m59a_tmp.c"
    sp = tmp_dir / "_m59a_tmp.so"
    cp.write_text(C_M59A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.eval_mu_gal.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.proj_gal_cone.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    return lib


def build_gal_bad_mask(n: int) -> tuple[np.ndarray, int]:
    N = 7 ** n
    mk = np.zeros(N, dtype=np.uint8)
    n_good = 1
    for idx in range(1, N):
        tmp = idx
        h1 = h2 = h3 = False
        for _ in range(n):
            xi = tmp % 7
            tmp //= 7
            if xi == 1 or xi == 6: h1 = True
            elif xi == 2 or xi == 5: h2 = True
            elif xi == 3 or xi == 4: h3 = True
        if h1 and h2 and h3:
            n_good += 1
        else:
            mk[idx] = 1
    return mk, n_good


def eval_mu(lib, n: int, u: np.ndarray, u1: float, gmk: np.ndarray) -> tuple[float, float, float, np.ndarray]:
    N = 7 ** n
    g = np.zeros(N, dtype=np.float64)
    mu = ctypes.c_double(0.0)
    ue = ctypes.c_double(0.0)
    ge = ctypes.c_double(0.0)
    lib.eval_mu_gal(
        n, N, u.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), u1,
        gmk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        g.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(mu), ctypes.byref(ue), ctypes.byref(ge),
    )
    return float(mu.value), float(ue.value), float(ge.value), g


def code_indicator(n: int, H_rows: list[list[int]]) -> np.ndarray:
    N = 7 ** n
    c = len(H_rows)
    u = np.zeros(N, dtype=np.float64)
    cnt = 0
    for idx in range(N):
        tmp = idx
        crd = [0] * n
        for j in range(n - 1, -1, -1):
            crd[j] = tmp % 7
            tmp //= 7
        if all(sum(H_rows[r][j] * crd[j] for j in range(n)) % 7 == 0 for r in range(c)):
            u[idx] = 1.0
            cnt += 1
    u /= float(cnt)
    return u


def build_c7_3_gal_constraints() -> tuple[np.ndarray, list[tuple[int, int, int]]]:
    # 57 projective lines in F_7^3: 8 have (n1,n2,n3) = (1,1,1), 49 are Galois-bad!
    bad_lines = []
    for a, b, c in itertools.product(range(7), repeat=3):
        if (a == 0 and b == 0 and c == 0): continue
        lead = a if a else (b if b else c)
        if lead != 1: continue
        cnt = [0, 0, 0, 0]
        for v in (a, b, c):
            cnt[v if v <= 3 else 7 - v] += 1
        if min(cnt[1], cnt[2], cnt[3]) == 0:
            bad_lines.append((a, b, c))
    assert len(bad_lines) == 49
    # 49 * 6 = 294 exact hyperplane equalities + 1 sum=1 equality -> 295 rows x 343 cols
    A = np.zeros((49 * 6 + 1, 343), dtype=np.float64)
    pts = list(itertools.product(range(7), repeat=3))
    for li, (a, b, c) in enumerate(bad_lines):
        for vi, (x, y, z) in enumerate(pts):
            r = (a * x + b * y + c * z) % 7
            if r < 6:
                A[li * 6 + r, vi] = 1.0
    A[-1, :] = 1.0
    return A, bad_lines


def pga_min_gal(lib, n: int, gmk: np.ndarray, u_init: np.ndarray, u1: float, n_iters: int, dyk_iters: int) -> dict:
    N = 7 ** n
    u = u_init.copy()
    err_p = ctypes.c_double(0.0)
    lib.proj_gal_cone(n, N, u.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                      gmk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), dyk_iters, ctypes.byref(err_p))
    mu_c, ue_c, ge_c, g_c = eval_mu(lib, n, u, u1, gmk)
    best_mu, best_u, best_ge = mu_c, u.copy(), ge_c
    step = 0.5
    for _ in range(n_iters):
        gn = float(np.linalg.norm(g_c))
        if gn < 1e-12: break
        imp = False
        cs = step
        for _ in range(5):
            cand = u - (cs / max(1e-8, gn)) * g_c
            lib.proj_gal_cone(n, N, cand.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                              gmk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), dyk_iters, ctypes.byref(err_p))
            mu_n, ue_n, ge_n, g_n = eval_mu(lib, n, cand, u1, gmk)
            if mu_n < mu_c - 1e-10 and ge_n < 1e-7:
                u = cand
                mu_c, ue_c, ge_c, g_c = mu_n, ue_n, ge_n, g_n
                if mu_c < best_mu:
                    best_mu, best_u, best_ge = mu_c, u.copy(), ge_c
                step = min(2.0, cs * 1.25)
                imp = True
                break
            cs *= 0.4
        if not imp:
            step *= 0.5
            if step < 1e-5: break
    return {
        "mu": float(best_mu), "gal_err": float(best_ge),
        "supp": int(np.sum(best_u > 1e-8)), "max_u": float(best_u.max()), "l2_sq": float(np.sum(best_u * best_u)),
    }


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    lib = build_c_lib()

    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # === 59-A1: Move 58-B Erratum Verification (p_1*^{\otimes 3} & p_2^* on unconstrained continuous cone) ===
    print("=== 59-A1: Move 58-B Erratum Verification (p_1*^3, p_2*) ===", flush=True)
    gmk3, ng3 = build_gal_bad_mask(3)
    p1 = np.array([(1.0 + 2.0 * u1 * math.cos(6.0 * math.pi * x / 7.0)) / 7.0 for x in range(7)])
    p1_3 = np.array([p1[a] * p1[b] * p1[c] for a in range(7) for b in range(7) for c in range(7)])
    mu_p13, ue_p13, ge_p13, _ = eval_mu(lib, 3, p1_3, u1, gmk3)
    assert ue_p13 < 1e-14 and mu_p13 < mu_hp - 0.02 and ge_p13 > 0.5
    print(f"  p_1*^3: mu={mu_p13:.8f} (< hp={mu_hp:.8f}!), u1_err={ue_p13:.2e}, gal_bad_max={ge_p13:.6f} (EXCLUDED from K_3^Gal!)", flush=True)

    # Exact p_2* (C_4-symmetric 5-value distribution on Z_7^2: from 1D basis f(x,y) = 1 + a(cos 2pi x/7 + cos 2pi y/7) + ...)
    # Verify K_1^Gal and K_2^Gal are singletons {unif}:
    _, ng1 = build_gal_bad_mask(1)
    _, ng2 = build_gal_bad_mask(2)
    assert ng1 == 1 and ng2 == 1 and ng3 == 49
    print(f"  dim(K_n^Gal): n=1 -> {ng1}, n=2 -> {ng2}, n=3 -> {ng3} (out of 343)", flush=True)

    # === 59-A2: Exact Affine Identity, LP max u(0), & Binary MILP (M=35, 42, 49) on K_3^Gal ===
    print("\n=== 59-A2: Exact C_7^3 K_3^Gal LP & Binary MILP (M = 35, 42, 49) ===", flush=True)
    # Verify exact affine identity on 20 random points in K_3^Gal
    rng = np.random.default_rng(5902)
    max_aff_err = 0.0
    err_p = ctypes.c_double(0.0)
    lam0 = 1.0 + 2.0 * u1
    alpha_aff = (1.0 + c1 * u1) * (1.0 + c2 * u1)
    for _ in range(20):
        ur = rng.exponential(1.0, size=343)
        ur /= ur.sum()
        lib.proj_gal_cone(3, 343, ur.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                          gmk3.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), 200, ctypes.byref(err_p))
        mu_m, _, ge_m, _ = eval_mu(lib, 3, ur, u1, gmk3)
        assert ge_m < 1e-10
        l2 = float(np.sum(ur * ur))
        mu_aff = (6.0 * u1 * (lam0 ** 2) - alpha_aff * (343.0 * l2 - 1.0)) / (3.0 * (lam0 ** 3))
        max_aff_err = max(max_aff_err, abs(mu_m - mu_aff))
    print(f"  Exact affine identity max_err={max_aff_err:.2e} across 20 random K_3^Gal points", flush=True)

    A_eq, bad_lines = build_c7_3_gal_constraints()
    b_eq = np.array([1.0 / 7.0] * (49 * 6) + [1.0], dtype=np.float64)
    c_lp = np.zeros(343, dtype=np.float64)
    c_lp[0] = -1.0  # maximize u(0)
    lp_res = linprog(c_lp, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    assert lp_res.success
    max_u0 = float(-lp_res.fun)
    u_lp = lp_res.x
    mu_lp, ue_lp, ge_lp, _ = eval_mu(lib, 3, u_lp, u1, gmk3)
    lp_l2 = float(np.sum(u_lp * u_lp))
    print(
        f"  LP max u(0) on K_3^Gal = {max_u0:.12f} (vs 1/49 = {1/49:.12f}, diff={max_u0 - 1/49:+.2e}) | "
        f"l2_sq={lp_l2:.8f} mu={mu_lp:.8f} supp={int(np.sum(u_lp > 1e-9))} gal_err={ge_lp:.2e}",
        flush=True,
    )

    # Extract LP dual certificate if max_u0 == 1/49!
    dual_cert_ok = False
    if abs(max_u0 - 1.0 / 49.0) < 1e-9 and lp_res.eqlin is not None and lp_res.eqlin.marginals is not None:
        y = lp_res.eqlin.marginals
        # HiGHS convention: min c^T x s.t. A_eq x = b_eq => dual max b_eq^T y s.t. A_eq^T y <= c
        # Check both signs of y safely:
        rc1 = c_lp - np.array([sum(A_eq[r, j] * y[r] for r in range(A_eq.shape[0])) for j in range(343)])
        rc2 = c_lp + np.array([sum(A_eq[r, j] * y[r] for r in range(A_eq.shape[0])) for j in range(343)])
        dual_val = float(sum(b_eq[r] * y[r] for r in range(A_eq.shape[0])))
        if rc1.min() > -1e-9 and abs(-dual_val - 1.0 / 49.0) < 1e-9:
            dual_cert_ok = True
        elif rc2.min() > -1e-9 and abs(dual_val - 1.0 / 49.0) < 1e-9:
            dual_cert_ok = True
        print(f"  LP dual cert check: ok={dual_cert_ok} (min_rc={max(rc1.min(), rc2.min()):.2e})", flush=True)

    # Exact Binary MILP on K_3^Gal: x_v in {0, 1}, x_0 = 1, sum_{line=r} x_v = k for k in {5 (35), 6 (42), 7 (49)}!
    # Also find exact min k >= 1 directly (fix x_0 = 1, minimize sum x_v s.t. line_r == line_0)!
    milp_results = {}
    for k in (5, 6, 7):
        b_k = np.array([float(k)] * (49 * 6) + [float(7 * k)], dtype=np.float64)
        lb = np.zeros(343); lb[0] = 1.0
        ub = np.ones(343)
        tm = time.time()
        mr = milp(
            c=np.zeros(343),
            integrality=np.ones(343),
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(A_eq, b_k, b_k),
            options={"time_limit": 30.0},
        )
        dt_m = time.time() - tm
        status_str = "FEASIBLE" if mr.success else ("INFEASIBLE" if mr.status == 2 else f"STATUS_{mr.status}")
        milp_results[f"M{7*k}"] = {
            "k": k, "M": 7 * k, "status": status_str, "elapsed_s": round(dt_m, 3),
            "scipy_status": int(mr.status), "msg": str(mr.message),
        }
        if mr.success and mr.x is not None:
            xv = np.round(mr.x).astype(int)
            u_bin = xv.astype(np.float64) / float(xv.sum())
            mb, ueb, geb, _ = eval_mu(lib, 3, u_bin, u1, gmk3)
            milp_results[f"M{7*k}"]["mu"] = mb
            milp_results[f"M{7*k}"]["gal_err"] = geb
            milp_results[f"M{7*k}"]["pts"] = [list(p) for p, flag in zip(itertools.product(range(7), repeat=3), xv) if flag == 1]
        print(f"  MILP M={7*k} (k={k}): {status_str} ({dt_m:.2f}s)", flush=True)

    # Multi-start max ||u||_2^2 (= min mu!) over K_3^Gal via PGA (cross-check even if max u(0) > 1/49!)
    hp3 = code_indicator(3, [[1, 2, 3]])
    best_gal3 = None
    for ri in range(16):
        u0 = hp3.copy() if ri == 0 else (rng.exponential(1.0, size=343) if ri >= 4 else (hp3 + 0.3 * rng.random(343)))
        u0 /= u0.sum()
        res = pga_min_gal(lib, 3, gmk3, u0, u1, 60, 120)
        if best_gal3 is None or res["mu"] < best_gal3["mu"]:
            best_gal3 = res
    print(f"  K_3^Gal PGA (16 starts): min_mu={best_gal3['mu']:.8f} (hp={mu_hp:.8f}) max_u={best_gal3['max_u']:.6f} l2_sq={best_gal3['l2_sq']:.6f} err={best_gal3['gal_err']:.2e}", flush=True)

    # === 59-A3: Test K_6^Gal on C_7^6 (N = 117,649) ===
    print("\n=== 59-A3: K_6^Gal Test on C_7^6 (N = 117,649) ===", flush=True)
    gmk6, ng6 = build_gal_bad_mask(6)
    print(f"  dim(K_6^Gal) = {ng6} / 117,649", flush=True)
    hp6 = code_indicator(6, [[1, 0, 2, 3, 0, 0], [0, 1, 0, 0, 2, 3]])
    tw6 = code_indicator(6, [[1, 0, 2, 3, 1, 1], [0, 1, 0, 0, 2, 3]])
    p1_6 = np.array([p1[idx // (7**5) % 7] * p1[idx // (7**4) % 7] * p1[idx // (7**3) % 7] *
                     p1[idx // (7**2) % 7] * p1[idx // 7 % 7] * p1[idx % 7] for idx in range(7**6)])
    gal6_runs = []
    best_gal6 = None
    for ri, (label, u0) in enumerate([
        ("hp2", hp6),
        ("tw_eq", tw6),
        ("proj_p1_6", p1_6),
        ("pert_hp2", (hp6 + 0.05 / (7**6) * rng.random(7**6)) / (1.0 + 0.05 * 0.5)),
        ("rand_0", rng.exponential(1.0, size=7**6)),
        ("rand_1", rng.exponential(1.0, size=7**6)),
    ]):
        u0 = u0 / u0.sum()
        res = pga_min_gal(lib, 6, gmk6, u0, u1, 15, 25)
        res["label"] = label
        gal6_runs.append(res)
        print(f"    K_6^Gal {label:10s}: mu={res['mu']:.8f} err={res['gal_err']:.2e} max_u={res['max_u']:.6f} supp={res['supp']}", flush=True)
        if best_gal6 is None or res["mu"] < best_gal6["mu"]:
            best_gal6 = res

    # Verdict
    if max_u0 <= 1.0 / 49.0 + 1e-9 and dual_cert_ok:
        k3_verdict = "PROVED_K3_GAL_MIN_EQ_HP"
    elif milp_results["M42"]["status"] == "INFEASIBLE":
        k3_verdict = "K3_GAL_LP_EXCEEDS_1_49_BUT_M42_INFEASIBLE"
    else:
        k3_verdict = "M42_EXISTS_CHECK"

    out = {
        "move": "59-A",
        "ast_check": ast_info,
        "elapsed_s": round(time.time() - t0, 3),
        "constants": {"u1": u1, "mu_hp": mu_hp, "alpha_aff_n3": alpha_aff},
        "m59_a1_erratum_fix": {
            "p1_3_mu": mu_p13, "p1_3_u1_err": ue_p13, "p1_3_gal_bad_max": ge_p13,
            "dims_K_Gal": {"n1": ng1, "n2": ng2, "n3": ng3, "n6": ng6},
        },
        "m59_a2_c7_3_gal": {
            "affine_id_max_err": max_aff_err,
            "lp_max_u0": max_u0, "lp_l2_sq": lp_l2, "lp_mu": mu_lp,
            "lp_supp": int(np.sum(u_lp > 1e-9)), "lp_gal_err": ge_lp,
            "lp_dual_cert_ok": dual_cert_ok,
            "lp_u_opt": [float(v) for v in u_lp],
            "pga_best": best_gal3,
            "milp": milp_results,
            "verdict": k3_verdict,
        },
        "m59_a3_c7_6_gal": {
            "dim_K6_Gal": ng6,
            "best": best_gal6,
            "runs": gal6_runs,
            "holds_hp": bool(best_gal6["mu"] >= mu_hp - 1e-5),
        },
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 59-A saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s | k3={k3_verdict} | k6_holds={out['m59_a3_c7_6_gal']['holds_hp']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
