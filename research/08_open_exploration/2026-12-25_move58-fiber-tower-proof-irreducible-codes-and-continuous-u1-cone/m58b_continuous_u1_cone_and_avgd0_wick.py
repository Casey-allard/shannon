#!/usr/bin/env python3
r"""Move 58-B (wick 32c CPU): Continuous u_1-Tight Cone Test for T1-C1 (C_7^3 & C_7^6)
via Pure Radix-7 FFT Dykstra/PGA + Clean avg_d0 Decomposition Audit.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers.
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

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m58b_out.json"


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


C_M58B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static void dft7_inplace(int n, int N, double *re, double *im, int sign, int n_threads) {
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
    (void)n_threads;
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

/* Apply exact linear operator D_{u1} = s d/ds (W_s^n)|_{s=u1} via radix-7 FFT, and return (mu, tight_err). */
void eval_u1_mu_and_grad(
    int n, int N, const double *u, double u1, int n_threads,
    double *grad_out, double *mu_out, double *tight_err_out, double *A_out
) {
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    memcpy(re, u, (size_t)N * sizeof(double));
    dft7_inplace(n, N, re, im, -1, n_threads);

    double ck[7], lk[7], sk[7];
    for (int xi = 0; xi < 7; xi++) {
        ck[xi] = 2.0 * cos(2.0 * M_PI * (double)xi / 7.0);
        lk[xi] = 1.0 + u1 * ck[xi];
        int lee = (xi <= 3) ? xi : (7 - xi);
        sk[xi] = (lee < 3) ? (u1 * ck[xi] / lk[xi]) : 0.0;
    }
    double max_bad = 0.0, a_val = 0.0, d_val = 0.0;
    double invN = 1.0 / (double)N;
    for (int idx = 0; idx < N; idx++) {
        double p2 = re[idx] * re[idx] + im[idx] * im[idx];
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
            if (idx != 0) {
                double mag = sqrt(p2);
                if (mag > max_bad) max_bad = mag;
            }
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
    dft7_inplace(n, N, re, im, +1, n_threads);
    double denom = (double)n * a_val;
    for (int i = 0; i < N; i++) grad_out[i] = (2.0 / denom) * re[i];
    *mu_out = d_val / denom;
    *tight_err_out = max_bad;
    *A_out = a_val;
    free(re); free(im);
}

/* Exact Euclidean projection onto the probability simplex {v >= 0, sum v = 1}. */
static void proj_simplex(int N, double *v, double *tmp) {
    memcpy(tmp, v, (size_t)N * sizeof(double));
    /* Sort descending? For N=343/117649 use O(N) Duchi-Condat randomized or simple qsort! */
    /* Actually simple O(N log N) or binary search on tau is super fast and O(N)! */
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

/* Dykstra projection onto {u >= 0, sum u = 1} cap {hat{u}(xi)=0 for n_3==0, xi!=0; hat{u}(0)=1}. */
void proj_u1_tight_cone(int n, int N, double *x, const uint8_t *bad_mask, int max_iter, int n_threads, double *err_out) {
    double *p = (double *)calloc((size_t)N, sizeof(double));
    double *q = (double *)calloc((size_t)N, sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *z = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double invN = 1.0 / (double)N;
    double max_bad = 1.0;

    for (int it = 0; it < max_iter; it++) {
        /* 1. Project x + p onto affine subspace A (via FFT). */
        for (int i = 0; i < N; i++) { y[i] = x[i] + p[i]; im[i] = 0.0; }
        dft7_inplace(n, N, y, im, -1, n_threads);
        max_bad = 0.0;
        for (int i = 1; i < N; i++) {
            if (bad_mask[i]) {
                double m = sqrt(y[i] * y[i] + im[i] * im[i]);
                if (m > max_bad) max_bad = m;
                y[i] = 0.0; im[i] = 0.0;
            }
        }
        y[0] = 1.0; im[0] = 0.0;
        dft7_inplace(n, N, y, im, +1, n_threads);
        for (int i = 0; i < N; i++) p[i] = x[i] + p[i] - y[i];

        /* 2. Project y + q onto simplex S. */
        for (int i = 0; i < N; i++) z[i] = y[i] + q[i];
        proj_simplex(N, z, tmp);
        for (int i = 0; i < N; i++) { q[i] = y[i] + q[i] - z[i]; x[i] = z[i]; }
        if (max_bad < 1e-8 && it >= 3) {
            double mn = 0.0;
            for (int i = 0; i < N; i++) if (x[i] < mn) mn = x[i];
            if (mn >= -1e-12) break;
        }
    }
    /* One final check on tight error */
    for (int i = 0; i < N; i++) { y[i] = x[i]; im[i] = 0.0; }
    dft7_inplace(n, N, y, im, -1, n_threads);
    max_bad = 0.0;
    for (int i = 1; i < N; i++) if (bad_mask[i]) {
        double m = sqrt(y[i] * y[i] + im[i] * im[i]);
        if (m > max_bad) max_bad = m;
    }
    (void)invN;
    *err_out = max_bad;
    free(tmp); free(im); free(z); free(y); free(q); free(p);
}

/* Avg_d0 decomposition helper (exact DC + S1 + S2 shares). */
void m58_avg_d0_decomp(int n, int N, const uint8_t *in_I, int M, int n_threads, double *out_6) {
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    for (int i = 0; i < N; i++) re[i] = in_I[i] ? 1.0 : 0.0;
    dft7_inplace(n, N, re, im, -1, n_threads);
    double u1 = 1.0 / (2.0 * cos(M_PI / 7.0));
    double ck[7], lk[7], dk[7];
    for (int xi = 0; xi < 7; xi++) {
        ck[xi] = 2.0 * cos(2.0 * M_PI * (double)xi / 7.0);
        lk[xi] = 1.0 + u1 * ck[xi];
        int lee = (xi <= 3) ? xi : (7 - xi);
        dk[xi] = (lee < 3) ? (ck[xi] / lk[xi]) : 0.0;
    }
    double invNM = 1.0 / ((double)N * (double)M);
    double H0 = 0.0, l0 = 0.0, l1 = 0.0, l2 = 0.0, H1 = 0.0;
    #pragma omp parallel num_threads(n_threads)
    {
        double sH0 = 0.0, sl0 = 0.0, sl1 = 0.0, sl2 = 0.0, sH1 = 0.0;
        #pragma omp for schedule(static)
        for (int idx = 0; idx < N; idx++) {
            double p2 = re[idx] * re[idx] + im[idx] * im[idx];
            if (p2 < 1e-30) continue;
            double qv = p2 * invNM;
            int tmp = idx, nn = 0, h1 = 0, h2 = 0;
            double prod = 1.0, sd = 0.0;
            for (int j = 0; j < n; j++) {
                int xi = tmp % 7; tmp /= 7;
                int lee = (xi <= 3) ? xi : (7 - xi);
                if (lee == 3) nn++;
                else { prod *= lk[xi]; sd += dk[xi]; if (lee == 1) h1 = 1; else if (lee == 2) h2 = 1; }
            }
            if (nn == 0) {
                sH0 += qv;
                double t = qv * prod * sd;
                if (h2) sl2 += t; else if (h1) sl1 += t; else sl0 += t;
            } else if (nn == 1) sH1 += qv;
        }
        #pragma omp critical
        { H0 += sH0; l0 += sl0; l1 += sl1; l2 += sl2; H1 += sH1; }
    }
    double sc = (double)n * H0 * pow(1.0 + 2.0 * u1, n - 1);
    out_6[0] = H0; out_6[1] = H1;
    out_6[2] = l0 / sc; out_6[3] = l1 / sc; out_6[4] = l2 / sc; out_6[5] = (l0 + l1 + l2) / sc;
    free(re); free(im);
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    cp = tmp_dir / "_m58b_tmp.c"
    sp = tmp_dir / "_m58b_tmp.so"
    cp.write_text(C_M58B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.eval_u1_mu_and_grad.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.proj_u1_tight_cone.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.m58_avg_d0_decomp.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    return lib


def build_bad_mask(n: int) -> np.ndarray:
    N = 7 ** n
    mk = np.zeros(N, dtype=np.uint8)
    for idx in range(1, N):
        tmp = idx
        has3 = False
        for _ in range(n):
            xi = tmp % 7
            tmp //= 7
            if xi == 3 or xi == 4:
                has3 = True
                break
        if not has3:
            mk[idx] = 1
    return mk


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
        ok = True
        for r in range(c):
            if sum(H_rows[r][j] * crd[j] for j in range(n)) % 7 != 0:
                ok = False
                break
        if ok:
            u[idx] = 1.0
            cnt += 1
    u /= float(cnt)
    return u


def eval_mu(lib, n: int, u: np.ndarray, u1: float, n_threads: int) -> tuple[float, float, np.ndarray]:
    N = 7 ** n
    g = np.zeros(N, dtype=np.float64)
    mu = ctypes.c_double(0.0)
    err = ctypes.c_double(0.0)
    av = ctypes.c_double(0.0)
    lib.eval_u1_mu_and_grad(
        n, N, u.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), u1, n_threads,
        g.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(mu), ctypes.byref(err), ctypes.byref(av),
    )
    return float(mu.value), float(err.value), g


def pga_minimize(lib, n: int, bad_mask: np.ndarray, u_init: np.ndarray, u1: float, n_iters: int, n_threads: int, dyk_iters: int = 80) -> dict:
    N = 7 ** n
    u = u_init.copy()
    err_p = ctypes.c_double(0.0)
    lib.proj_u1_tight_cone(n, N, u.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                           bad_mask.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                           dyk_iters, n_threads, ctypes.byref(err_p))
    mu_cur, te_cur, g_cur = eval_mu(lib, n, u, u1, n_threads)
    best_mu = mu_cur
    best_u = u.copy()
    best_te = te_cur
    step = 0.5
    for _ in range(n_iters):
        gnorm = float(np.linalg.norm(g_cur))
        if gnorm < 1e-12:
            break
        improved = False
        cur_step = step
        for _ in range(8):
            cand = u - (cur_step / max(1e-8, gnorm)) * g_cur
            lib.proj_u1_tight_cone(n, N, cand.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                   bad_mask.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                                   dyk_iters, n_threads, ctypes.byref(err_p))
            mu_n, te_n, g_n = eval_mu(lib, n, cand, u1, n_threads)
            if mu_n < mu_cur - 1e-10 and te_n < 1e-7:
                u = cand
                mu_cur, te_cur, g_cur = mu_n, te_n, g_n
                if mu_cur < best_mu:
                    best_mu = mu_cur
                    best_u = u.copy()
                    best_te = te_cur
                step = min(2.0, cur_step * 1.25)
                improved = True
                break
            cur_step *= 0.45
        if not improved:
            step *= 0.5
            if step < 1e-5:
                break
    return {
        "mu": float(best_mu), "tight_err": float(best_te),
        "min_entry": float(best_u.min()), "sum_u": float(best_u.sum()),
        "supp": int(np.sum(best_u > 1e-8)), "l2_sq": float(np.sum(best_u * best_u)),
        "u": best_u,
    }


def find_witness_path(name: str) -> Path:
    for p in (HERE / name, HERE / "seeds" / name, Path(os.environ.get("TMPDIR", "/tmp")) / "seeds" / name):
        if p.exists():
            return p
    repo = HERE.parent.parent.parent
    for hit in repo.rglob(name):
        if "scratch" not in hit.parts:
            return hit
    raise FileNotFoundError(f"Missing witness: {name}")


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in s.split()) for line in path.read_text().splitlines() if (s := line.strip()) and not s.startswith("#")]


def enumerate_c7_i10_first() -> list[tuple[int, ...]]:
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                adj2[u] |= 1 << v
    res = []
    def dfs(us, forb, cur):
        if len(cur) == 10: res.extend([(u // 7, u % 7) for u in cur]); return True
        if len(cur) + (49 - us) < 10: return False
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                if dfs(u + 1, forb | adj2[u] | (1 << u), cur + [u]): return True
        return False
    assert dfs(1, adj2[0] | 1, [0])
    return res


def pts_to_mask(n: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    mk = np.zeros(7 ** n, dtype=np.uint8)
    for pt in pts:
        idx = 0
        for x in pt: idx = idx * 7 + x
        mk[idx] = 1
    return mk


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    lib = build_c_lib()

    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # === 58-B1a: Exact Convex Combinations of Tight Codes (n=3 and n=6) ===
    print("=== 58-B1a: Convex Combinations of Tight Codes ===", flush=True)
    lines3 = [[1, 2, 3], [1, 3, 2], [1, 2, 4], [1, 4, 2], [1, 3, 5], [1, 5, 3], [1, 4, 5], [1, 5, 4]]
    u3_codes = [code_indicator(3, [ln]) for ln in lines3]
    conv3 = []
    # Pairwise 50/50 & 25/75 + uniform all 8
    u_all8 = sum(u3_codes) / 8.0
    mu_all8, te_all8, _ = eval_mu(lib, 3, u_all8, u1, n_threads)
    conv3.append({"label": "unif_all_8", "mu": mu_all8, "tight_err": te_all8})
    min_conv3 = mu_all8
    for i in range(len(u3_codes)):
        for j in range(i + 1, len(u3_codes)):
            for t in (0.25, 0.5):
                um = (1.0 - t) * u3_codes[i] + t * u3_codes[j]
                mu_m, te_m, _ = eval_mu(lib, 3, um, u1, n_threads)
                if mu_m < min_conv3:
                    min_conv3 = mu_m
                conv3.append({"label": f"L{i}_{j}_t{t}", "mu": mu_m, "tight_err": te_m})
    print(f"  n=3 convex combos ({len(conv3)}): min_mu={min_conv3:.8f} (hp={mu_hp:.8f}), unif_all_8={mu_all8:.8f}", flush=True)

    # n=6 convex combinations
    h6_list = [
        ("hp2", [[1, 0, 2, 3, 0, 0], [0, 1, 0, 0, 2, 3]]),
        ("tw_eq", [[1, 0, 2, 3, 1, 1], [0, 1, 0, 0, 2, 3]]),
        ("hp2_perm", [[1, 0, 0, 2, 3, 0], [0, 1, 2, 0, 0, 3]]),
        ("hp2_sign", [[1, 0, 2, 4, 0, 0], [0, 1, 0, 0, 2, 4]]),
    ]
    u6_codes = [(nm, code_indicator(6, H)) for nm, H in h6_list]
    conv6 = []
    for nm, u in u6_codes:
        mu_m, te_m, _ = eval_mu(lib, 6, u, u1, n_threads)
        conv6.append({"label": nm, "mu": mu_m, "tight_err": te_m})
    for i in range(len(u6_codes)):
        for j in range(i + 1, len(u6_codes)):
            um = 0.5 * (u6_codes[i][1] + u6_codes[j][1])
            mu_m, te_m, _ = eval_mu(lib, 6, um, u1, n_threads)
            conv6.append({"label": f"{u6_codes[i][0]}+{u6_codes[j][0]}_0.5", "mu": mu_m, "tight_err": te_m})
    min_conv6 = min(r["mu"] for r in conv6)
    print(f"  n=6 convex combos ({len(conv6)}): min_mu={min_conv6:.8f} (hp={mu_hp:.8f})", flush=True)

    # === 58-B1b: Unrestricted Continuous u_1-Tight Cone PGA (C_7^3 & C_7^6) ===
    print("\n=== 58-B1b: Unrestricted Continuous u_1-Tight Cone Minimization (Pure-FFT Dykstra/PGA) ===", flush=True)
    rng = np.random.default_rng(5805)
    bm3 = build_bad_mask(3)
    best_c3 = None
    c3_runs = []
    for ri in range(32):
        if ri == 0:
            u0 = u3_codes[0].copy()
        elif ri < 6:
            u0 = u3_codes[0] + 0.15 * rng.random(343)
            u0 /= u0.sum()
        elif ri < 12:
            u0 = 0.5 * u3_codes[ri % 8] + 0.5 * u3_codes[(ri + 1) % 8] + 0.05 * rng.random(343)
            u0 /= u0.sum()
        else:
            u0 = rng.exponential(1.0, size=343)
            u0 /= u0.sum()
        res = pga_minimize(lib, 3, bm3, u0, u1, 60, n_threads, dyk_iters=120)
        c3_runs.append({"ri": ri, "mu": res["mu"], "tight_err": res["tight_err"], "supp": res["supp"], "l2_sq": res["l2_sq"]})
        if best_c3 is None or res["mu"] < best_c3["mu"]:
            best_c3 = res
    print(
        f"  C_7^3 (32 starts): min_mu={best_c3['mu']:.8f} (hp={mu_hp:.8f}, diff={best_c3['mu']-mu_hp:+.6f}) "
        f"tight_err={best_c3['tight_err']:.2e} supp={best_c3['supp']} l2_sq={best_c3['l2_sq']:.6f}",
        flush=True,
    )

    bm6 = build_bad_mask(6)
    N6 = 7 ** 6
    best_c6 = None
    c6_runs = []
    for ri in range(8):
        if ri == 0:
            u0 = u6_codes[0][1].copy()
        elif ri == 1:
            u0 = u6_codes[1][1].copy()
        elif ri < 5:
            u0 = u6_codes[ri % 2][1] + (0.05 / N6) * rng.random(N6) * N6 * 0.002
            u0 /= u0.sum()
        else:
            u0 = rng.exponential(1.0, size=N6)
            u0 /= u0.sum()
        res = pga_minimize(lib, 6, bm6, u0, u1, 12, 1, dyk_iters=20)
        c6_runs.append({"ri": ri, "mu": res["mu"], "tight_err": res["tight_err"], "supp": res["supp"], "l2_sq": res["l2_sq"]})
        print(f"    C_7^6 start {ri}: mu={res['mu']:.8f} err={res['tight_err']:.2e} supp={res['supp']}", flush=True)
        if best_c6 is None or res["mu"] < best_c6["mu"]:
            best_c6 = res
    print(
        f"  C_7^6 (8 starts):  min_mu={best_c6['mu']:.8f} (hp={mu_hp:.8f}, diff={best_c6['mu']-mu_hp:+.6f}) "
        f"tight_err={best_c6['tight_err']:.2e} supp={best_c6['supp']} l2_sq={best_c6['l2_sq']:.6f}",
        flush=True,
    )

    # === 58-B2: Clean avg_d0 Decomposition Audit ===
    print("\n=== 58-B2: avg_d0 DC-Share Decomposition Audit ===", flush=True)
    i10 = enumerate_c7_i10_first()
    i7 = {
        2: i10,
        3: load_txt_pts(find_witness_path("seed_C7_d3_M33.txt")),
        4: load_txt_pts(find_witness_path("d4_M108.txt")),
        5: load_txt_pts(find_witness_path("d5_M367.txt")),
        6: [tuple(int(x) for x in p) for p in json.loads(find_witness_path("d6_M1120.json").read_text())["points"]],
        7: load_txt_pts(find_witness_path("d7_M3686.txt")),
        8: load_txt_pts(find_witness_path("d8_M12143.txt")),
    }
    avg_rows = {}
    for nm, d, pts in (
        [(f"C7^{d}", d, i7[d]) for d in range(2, 9)]
        + [("C7^6_I10xI10xI10", 6, [a + b + c for a in i10 for b in i10 for c in i10]),
           ("C7^6_I33xI33", 6, [a + b for a in i7[3] for b in i7[3]])]
    ):
        mk = pts_to_mask(d, pts)
        o6 = np.zeros(6, dtype=np.float64)
        lib.m58_avg_d0_decomp(d, 7 ** d, mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), len(pts), n_threads,
                              o6.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        dc_s, s1_s, s2_s, tot = float(o6[2]), float(o6[3]), float(o6[4]), float(o6[5])
        avg_rows[nm] = {
            "d": d, "M": len(pts), "H0": float(o6[0]), "H1": float(o6[1]),
            "dc_share": dc_s, "S1_share": s1_s, "S2_share": s2_s, "avg_d0": tot,
            "dc_frac": dc_s / tot if abs(tot) > 1e-18 else 0.0,
        }
        print(f"  {nm:17s}: avg_d0={tot:.4f} = DC({dc_s:.4f}) + S1({s1_s:+.4f}) + S2({s2_s:+.4f}) | DC/tot={dc_s/tot:.3f}", flush=True)

    cone_verdict = (
        "CONTINUOUS_CONE_BEATS_HP"
        if (min(best_c3["mu"], best_c6["mu"]) < mu_hp - 1e-4)
        else "CONTINUOUS_CONE_HOLDS"
    )
    avg_verdict = (
        "RETIRED_DC_PROXY"
        if (avg_rows["C7^6_I10xI10xI10"]["avg_d0"] > avg_rows["C7^6"]["avg_d0"] and avg_rows["C7^6_I33xI33"]["avg_d0"] > avg_rows["C7^6"]["avg_d0"])
        else "SURVIVES"
    )

    out = {
        "move": "58-B",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": round(time.time() - t0, 3),
        "mu_hp": mu_hp,
        "convex_n3": {"n_tested": len(conv3), "min_mu": min_conv3, "unif_all_8": mu_all8, "top_5": sorted(conv3, key=lambda r: r["mu"])[:5]},
        "convex_n6": {"n_tested": len(conv6), "min_mu": min_conv6, "rows": conv6},
        "cone_c3": {
            "n_starts": 32, "min_mu": best_c3["mu"], "diff_vs_hp": best_c3["mu"] - mu_hp,
            "tight_err": best_c3["tight_err"], "supp": best_c3["supp"], "l2_sq": best_c3["l2_sq"],
            "u_best": [float(v) for v in best_c3["u"]],
            "runs": c3_runs[:10],
        },
        "cone_c6": {
            "n_starts": 8, "min_mu": best_c6["mu"], "diff_vs_hp": best_c6["mu"] - mu_hp,
            "tight_err": best_c6["tight_err"], "supp": best_c6["supp"], "l2_sq": best_c6["l2_sq"],
            "runs": c6_runs,
        },
        "avg_d0_decomp": avg_rows,
        "verdicts": {"continuous_u1_cone": cone_verdict, "avg_d0": avg_verdict},
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 58-B saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s | verdicts={out['verdicts']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
