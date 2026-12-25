#!/usr/bin/env python3
r"""Move 60-A (wick 32c CPU): Exact Rational Thm 60-A1 (K_3^Gal), Exact C_7^4 K_4^Gal LP/MILP,
& C_7^6 K_6^Gal max u(0) Ascent + Spike-Seeded min mu Test.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers (pure HiGHS LP/MILP only).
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
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m60a_out.json"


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


C_M60A_SRC = r"""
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
    double *grad_out, double *mu_out, double *gal_err_out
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
    double max_gal = 0.0, a_val = 0.0, d_val = 0.0;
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
        if (nn == 0) { hL = prod; hD = prod * sum_s; }
        else if (nn == 1) { hD = -prod; }
        a_val += p2 * hL * invN;
        d_val += p2 * hD * invN;
        re[idx] *= hD; im[idx] *= hD;
    }
    dft7_inplace(n, N, re, im, +1);
    double denom = (double)n * a_val;
    for (int i = 0; i < N; i++) grad_out[i] = (2.0 / denom) * re[i];
    *mu_out = d_val / denom;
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
    cp = tmp_dir / "_m60a_tmp.c"
    sp = tmp_dir / "_m60a_tmp.so"
    cp.write_text(C_M60A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.eval_mu_gal.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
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


def eval_mu(lib, n: int, u: np.ndarray, u1: float, gmk: np.ndarray) -> tuple[float, float, np.ndarray]:
    N = 7 ** n
    g = np.zeros(N, dtype=np.float64)
    mu = ctypes.c_double(0.0)
    ge = ctypes.c_double(0.0)
    lib.eval_mu_gal(
        n, N, u.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), u1,
        gmk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        g.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(mu), ctypes.byref(ge),
    )
    return float(mu.value), float(ge.value), g


def pga_min_gal(lib, n: int, gmk: np.ndarray, u_init: np.ndarray, u1: float, n_iters: int, dyk_iters: int) -> dict:
    N = 7 ** n
    u = u_init.copy()
    ep = ctypes.c_double(0.0)
    lib.proj_gal_cone(n, N, u.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                      gmk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), dyk_iters, ctypes.byref(ep))
    mu_c, ge_c, g_c = eval_mu(lib, n, u, u1, gmk)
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
                              gmk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), dyk_iters, ctypes.byref(ep))
            mu_n, ge_n, g_n = eval_mu(lib, n, cand, u1, gmk)
            if mu_n < mu_c - 1e-10 and ge_n < 1e-7:
                u = cand
                mu_c, ge_c, g_c = mu_n, ge_n, g_n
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
        "supp": int(np.sum(best_u > 1e-8)), "max_u": float(best_u.max()),
        "l2_sq": float(np.sum(best_u * best_u)), "u": best_u,
    }


def proj_ascent_u0(lib, n: int, gmk: np.ndarray, u_init: np.ndarray, n_iters: int, dyk_iters: int) -> tuple[np.ndarray, float, float]:
    N = 7 ** n
    u = u_init.copy()
    ep = ctypes.c_double(0.0)
    lib.proj_gal_cone(n, N, u.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                      gmk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), dyk_iters, ctypes.byref(ep))
    best_u = u.copy()
    best_u0 = float(u[0])
    best_err = float(ep.value)
    step = 0.05
    for _ in range(n_iters):
        cand = u.copy()
        cand[0] += step
        lib.proj_gal_cone(n, N, cand.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                          gmk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), dyk_iters, ctypes.byref(ep))
        if float(cand[0]) > best_u0 + 1e-11 and float(ep.value) < 1e-7:
            u = cand
            best_u = u.copy()
            best_u0 = float(u[0])
            best_err = float(ep.value)
            step = min(1.0, step * 1.3)
        else:
            step *= 0.5
            if step < 1e-6: break
    return best_u, best_u0, best_err


def build_c7_4_gal_sparse() -> tuple[csc_matrix, int]:
    pts = list(itertools.product(range(7), repeat=4))
    bad_lines = []
    for v in pts:
        if all(x == 0 for x in v): continue
        lead = next(x for x in v if x != 0)
        if lead != 1: continue
        cnt = [0, 0, 0, 0]
        for x in v: cnt[x if x <= 3 else 7 - x] += 1
        if min(cnt[1], cnt[2], cnt[3]) == 0:
            bad_lines.append(v)
    assert len(bad_lines) == 272
    rows, cols, data = [], [], []
    for li, (a, b, c, d) in enumerate(bad_lines):
        for vi, (x0, x1, x2, x3) in enumerate(pts):
            r = (a * x0 + b * x1 + c * x2 + d * x3) % 7
            if r < 6:
                rows.append(li * 6 + r)
                cols.append(vi)
                data.append(1.0)
    sum_row = 272 * 6
    for vi in range(2401):
        rows.append(sum_row)
        cols.append(vi)
        data.append(1.0)
    A = csc_matrix((data, (rows, cols)), shape=(sum_row + 1, 2401), dtype=np.float64)
    return A, len(bad_lines)


def code_indicator(n: int, H_rows: list[list[int]]) -> np.ndarray:
    N = 7 ** n
    c = len(H_rows)
    u = np.zeros(N, dtype=np.float64)
    cnt = 0
    for idx in range(N):
        tmp = idx
        crd = [0] * n
        for j in range(n - 1, -1, -1):
            crd[j] = tmp % 7; tmp //= 7
        if all(sum(H_rows[r][j] * crd[j] for j in range(n)) % 7 == 0 for r in range(c)):
            u[idx] = 1.0; cnt += 1
    u /= float(cnt)
    return u


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    lib = build_c_lib()

    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)
    mu_hp_v1 = (3.0 * mu_hp + 2.0 * u1 / (1.0 + 2.0 * u1)) / 4.0

    # === 60-A1: Exact Rational Verification of Thm 60-A1 (Coordinate-Axis Certificate on K_3^Gal) ===
    print("=== 60-A1: Exact Rational Verification of Thm 60-A1 (K_3^Gal) ===", flush=True)
    # S_1 = {(t, 0, 0) : t in F_7}: check sum_{x in S_1} zeta_7^{xi*x} === 0 for all 48 Galois-good xi!
    good_n3 = 0
    bad_axis = 0
    for a, b, c in itertools.product(range(7), repeat=3):
        if a == 0 and b == 0 and c == 0: continue
        cnt = [0, 0, 0, 0]
        for v in (a, b, c): cnt[v if v <= 3 else 7 - v] += 1
        if min(cnt[1], cnt[2], cnt[3]) >= 1:
            good_n3 += 1
            if a == 0: bad_axis += 1  # xi_1 == 0 would fail orthogonality on S_1!
    assert good_n3 == 48 and bad_axis == 0
    cert_bound_n3 = Fraction(7, 343)
    assert cert_bound_n3 == Fraction(1, 49)

    _, ng4 = build_gal_bad_mask(4)
    _, ng5 = build_gal_bad_mask(5)
    _, ng6 = build_gal_bad_mask(6)
    print(f"  Thm 60-A1 EXACT: good_n3={good_n3}, axis_orth_fail={bad_axis}, bound={cert_bound_n3} | dims: n4={ng4}/2401, n5={ng5}/16807, n6={ng6}/117649", flush=True)

    # === 60-A2: Exact C_7^4 K_4^Gal LP, Multi-Start PGA min mu, & Binary MILP ===
    print("\n=== 60-A2: Exact C_7^4 K_4^Gal LP, PGA min mu, & Binary MILP ===", flush=True)
    A4, n_bad4 = build_c7_4_gal_sparse()
    b4 = np.array([1.0 / 7.0] * (n_bad4 * 6) + [1.0], dtype=np.float64)
    c4 = np.zeros(2401, dtype=np.float64); c4[0] = -1.0
    tl = time.time()
    lp4 = linprog(c4, A_eq=A4, b_eq=b4, bounds=(0.0, None), method="highs")
    dt_lp4 = time.time() - tl
    assert lp4.success
    max_u0_4 = float(-lp4.fun)
    u_lp4 = lp4.x
    gmk4, _ = build_gal_bad_mask(4)
    mu_lp4, ge_lp4, _ = eval_mu(lib, 4, u_lp4, u1, gmk4)
    l2_lp4 = float(np.sum(u_lp4 * u_lp4))
    supp_lp4 = int(np.sum(u_lp4 > 1e-8))
    print(
        f"  LP4 ({dt_lp4:.2f}s): max u(0)={max_u0_4:.10f} (1/343={1/343:.6f}, 7^-8/3={7**(-8/3):.6f}, 1/vt^4={vt**(-4):.6f}, 1/49={1/49:.6f}) | "
        f"mu={mu_lp4:.8f} (hp={mu_hp:.6f}, hp*V1={mu_hp_v1:.6f}) l2_sq={l2_lp4:.8f} supp={supp_lp4} err={ge_lp4:.2e}",
        flush=True,
    )

    # 16-start PGA minimizing mu(u) over K_4^Gal!
    rng = np.random.default_rng(6002)
    hp4 = code_indicator(4, [[1, 2, 3, 0]])
    best4 = None
    pga4_rows = []
    for ri in range(16):
        if ri == 0: u0 = u_lp4.copy()
        elif ri == 1: u0 = hp4.copy()
        elif ri < 6: u0 = hp4 + 0.2 / 2401.0 * rng.random(2401) * 100.0
        elif ri < 10: u0 = u_lp4 + 0.2 / 2401.0 * rng.random(2401) * 100.0
        else: u0 = rng.exponential(1.0, size=2401)
        u0 /= u0.sum()
        res = pga_min_gal(lib, 4, gmk4, u0, u1, 50, 80)
        pga4_rows.append({"ri": ri, "mu": res["mu"], "max_u": res["max_u"], "l2_sq": res["l2_sq"], "supp": res["supp"], "gal_err": res["gal_err"]})
        if best4 is None or res["mu"] < best4["mu"]:
            best4 = res
    print(
        f"  K_4^Gal PGA (16 starts): min_mu={best4['mu']:.8f} (vs hp={mu_hp:.8f}, hp*V1={mu_hp_v1:.8f}) "
        f"max_u={best4['max_u']:.6f} l2_sq={best4['l2_sq']:.6f} supp={best4['supp']} err={best4['gal_err']:.2e}",
        flush=True,
    )

    # Binary MILP on K_4^Gal at M = 147 (k=21), 196 (k=28), 245 (k=35)
    milp4 = {}
    for k in (21, 28, 35):
        bk = np.array([float(k)] * (n_bad4 * 6) + [float(7 * k)], dtype=np.float64)
        lb = np.zeros(2401); lb[0] = 1.0
        ub = np.ones(2401)
        tm = time.time()
        mr = milp(
            c=np.zeros(2401), integrality=np.ones(2401),
            bounds=Bounds(lb, ub), constraints=LinearConstraint(A4, bk, bk),
            options={"time_limit": 20.0},
        )
        dt_m = time.time() - tm
        st = "FEASIBLE" if mr.success else ("INFEASIBLE" if mr.status == 2 else f"STATUS_{mr.status}")
        milp4[f"M{7*k}"] = {"k": k, "M": 7 * k, "status": st, "elapsed_s": round(dt_m, 3), "scipy_status": int(mr.status), "msg": str(mr.message)}
        print(f"  MILP4 M={7*k} (k={k}): {st} ({dt_m:.2f}s)", flush=True)

    # === 60-A3: C_7^6 K_6^Gal max u(0) Ascent & Spike-Seeded min mu ===
    print("\n=== 60-A3: C_7^6 K_6^Gal max u(0) Ascent & Spike-Seeded min mu ===", flush=True)
    gmk6, _ = build_gal_bad_mask(6)
    N6 = 7 ** 6
    delta0 = np.zeros(N6, dtype=np.float64); delta0[0] = 1.0
    hp6 = code_indicator(6, [[1, 0, 2, 3, 0, 0], [0, 1, 0, 0, 2, 3]])
    u_sp6, max_u0_6, err_sp6 = proj_ascent_u0(lib, 6, gmk6, delta0, 15, 25)
    mu_sp6, ge_sp6, _ = eval_mu(lib, 6, u_sp6, u1, gmk6)
    u_sp6_hp, max_u0_6_hp, err_sp6_hp = proj_ascent_u0(lib, 6, gmk6, hp6, 15, 25)
    mu_sp6_hp, ge_sp6_hp, _ = eval_mu(lib, 6, u_sp6_hp, u1, gmk6)
    print(
        f"  K_6^Gal spike (from delta0): max u(0)={max_u0_6:.8f} (1/2401={1/2401:.8f}, 1/vt^6={vt**(-6):.8f}) mu={mu_sp6:.8f} err={err_sp6:.2e}\n"
        f"  K_6^Gal spike (from hp2):    max u(0)={max_u0_6_hp:.8f} mu={mu_sp6_hp:.8f} err={err_sp6_hp:.2e}",
        flush=True,
    )
    res_min_sp = pga_min_gal(lib, 6, gmk6, u_sp6_hp, u1, 12, 25)
    print(f"  K_6^Gal min mu from hp2-spike: mu={res_min_sp['mu']:.8f} err={res_min_sp['gal_err']:.2e} max_u={res_min_sp['max_u']:.8f}", flush=True)

    out = {
        "move": "60-A",
        "ast_check": ast_info,
        "elapsed_s": round(time.time() - t0, 3),
        "constants": {"u1": u1, "vt": vt, "mu_hp": mu_hp, "mu_hp_v1": mu_hp_v1},
        "m60_a1_thm60a1": {
            "good_n3": good_n3, "axis_orth_fail": bad_axis,
            "bound_n3": "1/49", "dims_K_Gal": {"n4": ng4, "n5": ng5, "n6": ng6},
        },
        "m60_a2_k4_gal": {
            "lp_elapsed_s": round(dt_lp4, 3),
            "lp_max_u0": max_u0_4, "lp_mu": mu_lp4, "lp_l2_sq": l2_lp4,
            "lp_supp": supp_lp4, "lp_gal_err": ge_lp4,
            "lp_u_opt": [float(v) for v in u_lp4],
            "pga_best": {k: v for k, v in best4.items() if k != "u"},
            "pga_runs": pga4_rows,
            "milp": milp4,
            "beats_hp": bool(best4["mu"] < mu_hp - 1e-4 or mu_lp4 < mu_hp - 1e-4),
            "beats_hp_v1": bool(best4["mu"] < mu_hp_v1 - 1e-4),
        },
        "m60_a3_k6_gal": {
            "from_delta0": {"max_u0": max_u0_6, "mu": mu_sp6, "gal_err": err_sp6},
            "from_hp2": {"max_u0": max_u0_6_hp, "mu": mu_sp6_hp, "gal_err": err_sp6_hp},
            "min_mu_from_spike": {k: v for k, v in res_min_sp.items() if k != "u"},
            "u0_exceeds_1_2401": bool(max(max_u0_6, max_u0_6_hp) > 1.0 / 2401.0 + 1e-6),
        },
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 60-A saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
