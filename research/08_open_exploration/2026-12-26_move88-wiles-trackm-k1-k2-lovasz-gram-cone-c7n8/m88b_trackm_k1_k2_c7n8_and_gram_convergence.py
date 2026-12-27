#!/usr/bin/env python3
r"""Move 88-B (wick 32c CPU): High-d Fixed k=1 and k=2 Track M Scaling Through
C_7^8 (5.76M States, Thm 88-2a) and Exact 7x7 Gram Matrix H_d Convergence
Trajectory Toward H_theta(C_7) (Thm 88-2b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7).
Strictly zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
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
SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
SEED_D5 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
SEED_D6 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"
SEED_D7 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"
SEED_D8 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d8_M12143.txt"
OUT_PATH = HERE / "m88b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
SQRT5 = math.sqrt(5.0)
U1_C5 = (SQRT5 - 1.0) / 2.0
VT_C5 = SQRT5
PHI_INV = U1_C5
KNOWN_ALPHA_C7 = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1120, 7: 3686, 8: 12143}

ISO_7 = [(0, 6), (1, 1), (2, 6), (3, 1), (4, 5), (5, 0), (6, 4)]
WAVE_6 = [(1, 4), (2, 3), (3, 3), (4, 3), (5, 2), (6, 2)]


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


C_M88B_SRC = r"""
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

static void apply_mix(const double *p, double *g_out, double *tmp, int q, int d, int k, int N, double u1, double s_hi, int par) {
    if (d == 0) { g_out[0] = p[0]; return; }
    const double *src = p;
    double *dst = (d % 2 == 1) ? g_out : tmp;
    int st = 1;
    for (int j = d - 1; j >= 0; j--) {
        double sw = (j >= d - k) ? s_hi : u1;
        int blk = st * q, nblk = N / blk;
        if (q == 7) {
            #pragma omp parallel for schedule(static) if(par && N >= 117649 && nblk >= 4)
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int c = 0; c < 7; c++) {
                    const double *g0 = src + base + c * st;
                    const double *gp = src + base + ((c + 1) % 7) * st;
                    const double *gm = src + base + ((c + 6) % 7) * st;
                    double *og = dst + base + c * st;
                    for (int r = 0; r < st; r++) og[r] = g0[r] + sw * (gp[r] + gm[r]);
                }
            }
        } else {
            for (int b = 0; b < nblk; b++) {
                int base = b * blk;
                for (int c = 0; c < 5; c++) {
                    const double *g0 = src + base + c * st;
                    const double *gp = src + base + ((c + 1) % 5) * st;
                    const double *gm = src + base + ((c + 4) % 5) * st;
                    double *og = dst + base + c * st;
                    for (int r = 0; r < st; r++) og[r] = g0[r] + sw * (gp[r] + gm[r]);
                }
            }
        }
        src = dst; dst = (src == g_out) ? tmp : g_out; st *= q;
    }
}

void m88b_eval_mix(int q, int d, int k, double u1, double s_hi, int par, const double *p, double *out_val) {
    int N = 1; for (int j = 0; j < d; j++) N *= q;
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    apply_mix(p, g, tmp, q, d, k, N, u1, s_hi, par);
    double z = 0.0, s2 = 0.0, mx = 0.0;
    #pragma omp parallel for reduction(+:z,s2) reduction(max:mx) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { double pi = p[i]; z += pi * g[i]; s2 += pi * pi; if (pi > mx) mx = pi; }
    out_val[0] = z; out_val[1] = s2; out_val[2] = mx;
    free(g); free(tmp);
}

void m88b_extract_gram_k1(int q, int d, double u1, int par, const double *p, double *G_out) {
    int Ns = 1; for (int j = 0; j < d - 1; j++) Ns *= q;
    int sp = (par && Ns >= 117649) ? 1 : 0;
    double *slice = (double *)malloc((size_t)Ns * sizeof(double));
    double *qbuf = (double *)malloc((size_t)q * (size_t)Ns * sizeof(double));
    double *tmp = (double *)malloc((size_t)Ns * sizeof(double));
    for (int y = 0; y < q; y++) {
        #pragma omp parallel for schedule(static) if(sp)
        for (int x = 0; x < Ns; x++) slice[x] = p[(size_t)x * (size_t)q + (size_t)y];
        apply_mix(slice, qbuf + (size_t)y * (size_t)Ns, tmp, q, d - 1, 0, Ns, u1, u1, sp);
    }
    for (int y = 0; y < q; y++) {
        for (int yp = y; yp < q; yp++) {
            const double *qy = qbuf + (size_t)yp * (size_t)Ns;
            double s = 0.0;
            #pragma omp parallel for reduction(+:s) schedule(static) if(sp)
            for (int x = 0; x < Ns; x++) s += p[(size_t)x * (size_t)q + (size_t)y] * qy[x];
            G_out[y * q + yp] = s;
            G_out[yp * q + y] = s;
        }
    }
    free(slice); free(qbuf); free(tmp);
}

void m88b_min_mix(int q, int d, int k, double u1, double s_hi, int par, int max_it,
                  double *p, double *out_val) {
    int N = 1; for (int j = 0; j < d; j++) N *= q;
    double *g = (double *)malloc((size_t)N * sizeof(double)), *gt = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double)), *pt = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double)), *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double)), *scand = (double *)malloc((size_t)N * sizeof(double));

    apply_mix(p, g, tmp, q, d, k, N, u1, s_hi, par);
    double fv = 0.0;
    #pragma omp parallel for reduction(+:fv) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) fv += p[i] * g[i];

    double hist[6]; for (int m = 0; m < 6; m++) hist[m] = fv;
    double alpha = 0.5;
    for (int it = 0; it < max_it; it++) {
        double pg = 0.0;
        #pragma omp parallel for reduction(+:pg) schedule(static) if(par && N >= 117649)
        for (int i = 0; i < N; i++) pg += p[i] * (2.0 * g[i]);
        double rk = -1e30, rs = 0.0;
        #pragma omp parallel for reduction(max:rk,rs) schedule(static) if(par && N >= 117649)
        for (int i = 0; i < N; i++) {
            double di = pg - 2.0 * g[i];
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        if (((rk > rs) ? rk : rs) <= 1e-11 * (1.0 + fabs(fv))) break;
        double ref = hist[0]; for (int m = 1; m < 6; m++) if (hist[m] > ref) ref = hist[m];
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 12; bt++) {
            #pragma omp parallel for schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * (2.0 * g[i]);
            proj_simplex(N, y, pt, sv, svt, scand, par);
            double gd = 0.0;
            #pragma omp parallel for reduction(+:gd) schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) gd += 2.0 * g[i] * (pt[i] - p[i]);
            apply_mix(pt, gt, tmp, q, d, k, N, u1, s_hi, par);
            double fvt = 0.0;
            #pragma omp parallel for reduction(+:fvt) schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) fvt += pt[i] * gt[i];
            if (fvt <= ref + 1e-4 * gd || fvt < fv - 1e-15) {
                memcpy(pp, p, (size_t)N * sizeof(double)); memcpy(gp, g, (size_t)N * sizeof(double));
                memcpy(p, pt, (size_t)N * sizeof(double)); memcpy(g, gt, (size_t)N * sizeof(double));
                fv = fvt; hist[(it + 1) & 5] = fv;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) {
                    double si = p[i] - pp[i], yi = 2.0 * (g[i] - gp[i]);
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) alpha = fmin(1e4, fmax(1e-7, ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy)));
                else alpha = fmin(1e4, a_try * 1.4);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }

    double s2 = 0.0, mx = 0.0; int sc = 0;
    #pragma omp parallel for reduction(+:s2,sc) reduction(max:mx) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) {
        double pi = p[i]; s2 += pi * pi; if (pi > mx) mx = pi;
        if (pi > 1e-6 / (double)N) sc++;
    }
    out_val[0] = fv; out_val[1] = s2; out_val[2] = mx; out_val[3] = (double)sc / (double)N;
    free(g); free(gt); free(tmp); free(gp); free(pp); free(pt); free(y); free(sv); free(svt); free(scand);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m88b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m88b_engine.c"
    so_path = tmp_dir / "m88b_engine.so"
    c_path.write_text(C_M88B_SRC, encoding="utf-8")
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
    lib.m88b_eval_mix.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, dp]
    lib.m88b_extract_gram_k1.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp, dp]
    lib.m88b_min_mix.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, dp, dp]
    return lib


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


def make_ind(pts, q: int, n: int) -> np.ndarray:
    v = np.zeros(q ** n, dtype=np.float64)
    for pt in pts:
        ix = 0
        for cd in pt:
            ix = ix * q + int(cd)
        v[ix] = 1.0
    return v / float(np.sum(v))


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    out = np.empty(len(a) * len(b), dtype=np.float64)
    nb = len(b)
    for i in range(len(a)):
        out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def prod_mix_grouped(p1: np.ndarray, d1: int, k1: int, p2: np.ndarray, d2: int, k2: int, q: int = 7) -> np.ndarray:
    n1u = q ** (d1 - k1); n1s = q ** k1
    n2u = q ** (d2 - k2); n2s = q ** k2
    raw = prod_vec(p1, p2).reshape(n1u, n1s, n2u, n2s)
    return np.ascontiguousarray(np.transpose(raw, (0, 2, 1, 3))).ravel()


def build_p21_exact() -> np.ndarray:
    p = np.zeros(49, dtype=np.float64)
    v_s = 1.0 / (7.0 + VT_C7)
    for x0, x1 in ISO_7:
        p[x0 * 7 + x1] = v_s
    for j_idx, (x0, x1) in enumerate(WAVE_6, start=1):
        p[x0 * 7 + x1] = (VT_C7 * v_s) * ((1.0 - math.cos(6.0 * math.pi * j_idx / 7.0)) / 7.0)
    return p


def build_H_theta(q: int, u1: float) -> np.ndarray:
    if q == 7:
        row = [(1.0 + 2.0 * u1 * math.cos(6.0 * math.pi * d / 7.0)) / 49.0 for d in range(7)]
    else:
        row = [(1.0 + 2.0 * u1 * math.cos(4.0 * math.pi * d / 5.0)) / 25.0 for d in range(5)]
    return np.array([[row[(j - i) % q] for j in range(q)] for i in range(q)], dtype=np.float64)


def gram_metrics(H: np.ndarray, H_theta: np.ndarray, q: int, L1: float) -> dict:
    tr = float(np.trace(H))
    L_edge = float(sum(H[y, (y + 1) % q] + H[y, (y + q - 1) % q] for y in range(q)))
    S_marg = float(np.sum(H) - 1.0)
    row_circ = [float(sum(H[y, (y + d) % q] for y in range(q)) / float(q)) for d in range(q)]
    H_circ = np.array([[row_circ[(j - i) % q] for j in range(q)] for i in range(q)], dtype=np.float64)
    frob = float(math.sqrt(np.sum((H_circ - H_theta) ** 2)))
    return {
        "tr_H": tr,
        "L_edge": L_edge,
        "S_marg": S_marg,
        "tr_plus_Ledge_err": abs((tr + L_edge) - 1.0 / L1),
        "H_circ_row": row_circ,
        "H_full": H.tolist(),
        "frob_circ_to_H_theta": frob,
        "ratio_d2_over_d0": row_circ[2] / row_circ[0] if row_circ[0] > 0 else 0.0,
        "ratio_d3_over_d0": row_circ[3] / row_circ[0] if (q >= 7 and row_circ[0] > 0) else 0.0,
    }


def move_axis_last(p: np.ndarray, d: int, ax: int, q: int = 7) -> np.ndarray:
    if ax == d - 1:
        return p.copy()
    arr = p.reshape((q,) * d)
    perm = [i for i in range(d) if i != ax] + [ax]
    return np.ascontiguousarray(np.transpose(arr, perm)).ravel()


def move_axes_last2(p: np.ndarray, d: int, ax1: int, ax2: int, q: int = 7) -> np.ndarray:
    if ax1 == d - 2 and ax2 == d - 1:
        return p.copy()
    arr = p.reshape((q,) * d)
    perm = [i for i in range(d) if i not in (ax1, ax2)] + [ax1, ax2]
    return np.ascontiguousarray(np.transpose(arr, perm)).ravel()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m88b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)

    def eval_m(q: int, d: int, k: int, u1: float, s_hi: float, p: np.ndarray, par: int) -> tuple[float, float, float]:
        ov = np.zeros(3, dtype=np.float64)
        lib.m88b_eval_mix(q, d, k, u1, s_hi, par, np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), float(ov[1]), float(ov[2])

    def extract_g(q: int, d: int, u1: float, p: np.ndarray, par: int) -> np.ndarray:
        G = np.zeros((q, q), dtype=np.float64)
        lib.m88b_extract_gram_k1(q, d, u1, par, np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), G.ctypes.data_as(dp))
        return G

    def opt_m(q: int, d: int, k: int, u1: float, s_hi: float, p0: np.ndarray, par: int, max_it: int) -> tuple[float, float, float, float, np.ndarray]:
        p = np.ascontiguousarray(p0 / float(np.sum(p0)), dtype=np.float64)
        ov = np.zeros(4, dtype=np.float64)
        lib.m88b_min_mix(q, d, k, u1, s_hi, par, max_it, p.ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), float(ov[1]), float(ov[2]), float(ov[3]), p

    try:
        H7_theta = build_H_theta(7, U1_C7)
        H5_theta = build_H_theta(5, U1_C5)
        p21 = build_p21_exact()

        # Self-test: wave13 exact + Gram identity + C_5 exact realization
        z21, _, _ = eval_m(7, 2, 1, U1_C7, 1.0, p21, 0)
        assert abs(1.0 / z21 - (7.0 + VT_C7)) < 1e-12
        G21 = extract_g(7, 2, U1_C7, p21, 0)
        g21_id = float(sum(G21[y, (y + dy) % 7] for y in range(7) for dy in (0, 1, 6)))
        assert abs(g21_id - z21) < 1e-13

        pts_i5 = [(t, (2 * t) % 5) for t in range(5)]
        p_i5 = make_ind(pts_i5, 5, 2)
        c5_compass = {}
        for d in (2, 3, 4):
            p5 = prod_vec(np.full(5 ** (d - 2), 1.0 / (5 ** (d - 2))), p_i5) if d > 2 else p_i5
            z5, _, _ = eval_m(5, d, 1, U1_C5, 1.0, p5, 0)
            L1_5 = (1.0 / z5) / (VT_C5 ** (d - 1))
            G5 = extract_g(5, d, U1_C5, p5, 0)
            H5 = (VT_C5 ** (d - 1)) * G5
            gm5 = gram_metrics(H5, H5_theta, 5, L1_5)
            assert abs(L1_5 - VT_C5) < 1e-12
            assert abs(gm5["L_edge"]) < 1e-13
            assert abs(gm5["frob_circ_to_H_theta"]) < 1e-13
            c5_compass[str(d)] = {"L1": L1_5, "L_edge": gm5["L_edge"], "frob": gm5["frob_circ_to_H_theta"]}
        print(f"[m88b] Self-test PASS: Psi_2_1={1.0/z21:.12f}, gram_err={abs(g21_id-z21):.2e}, C5 compass exact", flush=True)
        if args.selftest:
            return

        # Load verified C_7 independent set seeds
        pts_i3 = [[0], [2], [4]]
        pts_i10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
        pts_i33 = load_seed_txt(SEED_D3)
        pts_i108 = load_seed_txt(SEED_D4)
        pts_i367 = load_seed_txt(SEED_D5)
        pts_i1120 = load_seed_json(SEED_D6)
        pts_i3686 = load_seed_txt(SEED_D7)
        pts_i12143 = load_seed_txt(SEED_D8)
        is_vecs = {
            1: make_ind(pts_i3, 7, 1),
            2: make_ind(pts_i10, 7, 2),
            3: make_ind(pts_i33, 7, 3),
            4: make_ind(pts_i108, 7, 4),
            5: make_ind(pts_i367, 7, 5),
            6: make_ind(pts_i1120, 7, 6),
            7: make_ind(pts_i3686, 7, 7),
            8: make_ind(pts_i12143, 7, 8),
        }

        rng = np.random.default_rng(20261288)
        u7 = np.full(7, 1.0 / 7.0, dtype=np.float64)

        # ============ SWEEP 1: k = 1, s_hi = 1.0, d = 1..8 ============
        k1_s1 = {}
        w_k1: dict[int, np.ndarray] = {}
        first_d7 = False
        first_d8 = False

        for d in range(1, 9):
            t_s = time.perf_counter()
            N = 7 ** d
            par = 1 if N >= 117649 else 0
            m_it = 550 if d <= 4 else (320 if d == 5 else (200 if d == 6 else (110 if d == 7 else 60)))

            opt_seeds: list[tuple[str, np.ndarray]] = []
            raw_only: list[tuple[str, np.ndarray]] = []

            if d == 1:
                opt_seeds.append(("I3", is_vecs[1]))
            elif d == 2:
                opt_seeds.append(("wave13", p21))
                opt_seeds.append(("U_x_I3", prod_vec(u7, is_vecs[1])))
                opt_seeds.append(("I10", is_vecs[2]))
            else:
                ml = prod_vec(u7, w_k1[d - 1])
                opt_seeds.append(("mono_lift", ml))
                opt_seeds.append(("pert_mono_03", 0.97 * ml + 0.03 * (rng.random(N) + 0.01)))
                opt_seeds.append(("pert_mono_15", 0.85 * ml + 0.15 * (rng.random(N) + 0.01)))
                if d <= 7:
                    opt_seeds.append(("pert_mono_35", 0.65 * ml + 0.35 * (rng.random(N) + 0.01)))
                w_lift = prod_vec(np.full(7 ** (d - 2), 1.0 / (7 ** (d - 2))), p21)
                if d <= 6:
                    opt_seeds.append(("U_x_wave13", w_lift))
                else:
                    raw_only.append(("U_x_wave13", w_lift))
                # I_{m} x wave13 (has K(1) on last coord)
                m_sub = d - 2
                im_w = prod_vec(is_vecs[m_sub], p21)
                opt_seeds.append((f"I{KNOWN_ALPHA_C7[m_sub]}_x_wave13", im_w))
                # Axis-shifted record IS seeds: optimize ALL axes for d<=6, top 3 raw for d>=7
                ax_scored = []
                for ax in range(d):
                    p_ax = move_axis_last(is_vecs[d], d, ax)
                    zr, _, _ = eval_m(7, d, 1, U1_C7, 1.0, p_ax, par)
                    ax_scored.append((zr, ax, p_ax))
                ax_scored.sort(key=lambda t: t[0])
                n_opt_ax = d if d <= 6 else 3
                for _, ax, p_ax in ax_scored[:n_opt_ax]:
                    opt_seeds.append((f"I{KNOWN_ALPHA_C7[d]}_ax{ax}", p_ax))
                for _, ax, p_ax in ax_scored[n_opt_ax:]:
                    raw_only.append((f"I{KNOWN_ALPHA_C7[d]}_ax{ax}", p_ax))
                best_is_ax = ax_scored[0][2]
                best_ax = ax_scored[0][1]
                if d <= 7:
                    opt_seeds.append((f"pert_I{KNOWN_ALPHA_C7[d]}_15", 0.85 * best_is_ax + 0.15 * (rng.random(N) + 0.01)))
                if d >= 6:
                    pm5 = prod_vec(np.full(7 ** (d - 5), 1.0 / (7 ** (d - 5))), is_vecs[5])
                    raw_only.append(("U_x_I367", pm5))
                    if d == 8:
                        opt_seeds.append(("pert_U_x_I367_10", 0.90 * pm5 + 0.10 * (rng.random(N) + 0.01)))

            n_rand = 200 if d == 3 else (60 if d <= 2 else (32 if d == 4 else (10 if d == 5 else (6 if d == 6 else (4 if d == 7 else 2)))))
            for ri in range(n_rand):
                u = rng.random(N)
                opt_seeds.append((f"rand_{ri}", (u ** 4) + 1e-5 if ri % 3 == 1 else ((u ** 2) + 1e-3 if ri % 3 == 2 else (u + 0.01))))

            bv = 1e300; bl2 = 0.0; bmx = 0.0; bsf = 0.0; bp = opt_seeds[0][1]; bsrc = ""
            for tag, ps in raw_only:
                pn = ps / float(np.sum(ps))
                zr, l2r, mxr = eval_m(7, d, 1, U1_C7, 1.0, pn, par)
                if zr < bv:
                    bv = zr; bl2 = l2r; bmx = mxr; bsf = -1.0; bp = pn; bsrc = f"raw_{tag}"
            for tag, ps in opt_seeds:
                pn = ps / float(np.sum(ps))
                zr, l2r, mxr = eval_m(7, d, 1, U1_C7, 1.0, pn, par)
                if zr < bv:
                    bv = zr; bl2 = l2r; bmx = mxr; bsf = -1.0; bp = pn; bsrc = f"raw_{tag}"
                tc0 = time.perf_counter()
                zv, l2v, mxv, sfv, pv = opt_m(7, d, 1, U1_C7, 1.0, pn, par, m_it)
                if d == 7 and not first_d7:
                    print(f"[m88b] first C7^7 (1,k) call wall={time.perf_counter()-tc0:.2f}s (L1={1.0/(zv*VT_C7**(d-1)):.5f})", flush=True)
                    first_d7 = True
                if d == 8 and not first_d8:
                    print(f"[m88b] first C7^8 (5.76M) call wall={time.perf_counter()-tc0:.2f}s (L1={1.0/(zv*VT_C7**(d-1)):.5f})", flush=True)
                    first_d8 = True
                if zv < bv:
                    bv = zv; bl2 = l2v; bmx = mxv; bsf = sfv; bp = pv; bsrc = tag

            w_k1[d] = bp
            psi = 1.0 / bv
            L1 = psi / (VT_C7 ** (d - 1))
            G = extract_g(7, d, U1_C7, bp, par)
            g_id = float(sum(G[y, (y + dy) % 7] for y in range(7) for dy in (0, 1, 6)))
            gram_err = abs(g_id - bv)
            H = (VT_C7 ** (d - 1)) * G
            gm = gram_metrics(H, H7_theta, 7, L1)
            chord_m5 = max([3.0 * (VT_C7 ** (d - 1))] + ([367.0 * (VT_C7 ** (d - 5))] if d >= 5 else []))
            row = {
                "d": d, "k": 1, "N": N, "s_hi": 1.0, "min_val": bv, "psi": psi,
                "L1": L1, "rate": psi ** (1.0 / d), "ratio_vs_3": L1 / 3.0,
                "ratio_vs_chord_m5": psi / chord_m5,
                "l2_sq": bl2, "max_p": bmx, "supp_frac": bsf,
                "best_seed": bsrc, "gram_id_err": gram_err,
                "wall_s": round(time.perf_counter() - t_s, 2), **gm,
            }
            k1_s1[str(d)] = row
            print(
                f"[m88b] k=1 s=1 ({d},1): L1={L1:.8f} Psi={psi:10.4f} tr={gm['tr_H']:.6f} "
                f"L_edge={gm['L_edge']:.6f} S_marg={gm['S_marg']:.6f} frob={gm['frob_circ_to_H_theta']:.6f} "
                f"gerr={gram_err:.2e} src={bsrc} [{row['wall_s']}s]",
                flush=True,
            )

        # ============ SWEEP 1b: k = 1, s_hi = 1/phi reference (d = 1..6) ============
        k1_sphi = {}
        w_k1_phi: dict[int, np.ndarray] = {}
        for d in range(1, 7):
            N = 7 ** d
            par = 1 if N >= 117649 else 0
            m_it = 350 if d <= 4 else (220 if d == 5 else 140)
            seeds = []
            if d == 1:
                seeds.append(("I3", is_vecs[1]))
            else:
                ml = prod_vec(u7, w_k1_phi[d - 1])
                seeds.append(("mono_lift", ml))
                seeds.append(("pert_mono_10", 0.90 * ml + 0.10 * (rng.random(N) + 0.01)))
                seeds.append(("I_m", is_vecs[d]))
                if d >= 2:
                    seeds.append(("U_x_wave13", prod_vec(np.full(7 ** (d - 2), 1.0 / (7 ** (d - 2))), p21)))
            for ri in range(6 if d <= 4 else 4):
                seeds.append((f"rand_{ri}", rng.random(N) + 0.01))
            bv = 1e300; bp = seeds[0][1]; bsrc = ""
            for tag, ps in seeds:
                pn = ps / float(np.sum(ps))
                zv, _, _, _, pv = opt_m(7, d, 1, U1_C7, PHI_INV, pn, par, m_it)
                if zv < bv:
                    bv = zv; bp = pv; bsrc = tag
            w_k1_phi[d] = bp
            psi = 1.0 / bv
            L1_phi = psi / (VT_C7 ** (d - 1))
            k1_sphi[str(d)] = {"d": d, "k": 1, "s_hi": PHI_INV, "psi": psi, "L1": L1_phi, "rate": psi ** (1.0 / d), "best_seed": bsrc}
            print(f"[m88b] k=1 s=1/phi ({d},1): L1={L1_phi:.8f} Psi={psi:10.4f} src={bsrc}", flush=True)

        # ============ SWEEP 2: k = 2, s_hi = 1.0, d = 2..8 ============
        k2_s1 = {}
        w_k2: dict[int, np.ndarray] = {}
        for d in range(2, 9):
            t_s = time.perf_counter()
            N = 7 ** d
            par = 1 if N >= 117649 else 0
            m_it = 500 if d <= 4 else (300 if d == 5 else (180 if d == 6 else (100 if d == 7 else 55)))

            opt_seeds = []
            raw_only = []
            if d == 2:
                opt_seeds.append(("I10", is_vecs[2]))
                opt_seeds.append(("I3_x_I3", prod_vec(is_vecs[1], is_vecs[1])))
            else:
                ml = prod_vec(u7, w_k2[d - 1])
                opt_seeds.append(("mono_lift", ml))
                opt_seeds.append(("pert_mono_05", 0.95 * ml + 0.05 * (rng.random(N) + 0.01)))
                opt_seeds.append(("pert_mono_20", 0.80 * ml + 0.20 * (rng.random(N) + 0.01)))
                # Grouped splits (d1, 1) x (d2, 1)
                for d1 in range(1, d):
                    d2 = d - d1
                    if d1 <= d2:
                        sp = prod_mix_grouped(w_k1[d1], d1, 1, w_k1[d2], d2, 1)
                        tag = f"split_{d1}_{d2}"
                        if d <= 6 or d1 == d // 2:
                            opt_seeds.append((tag, sp))
                        else:
                            raw_only.append((tag, sp))
                # Axis-pair-shifted record IS seeds: optimize ALL pairs for d<=5, top 4 raw for d>=6
                pair_scored = []
                for ax1 in range(d):
                    for ax2 in range(ax1 + 1, d):
                        p_ax = move_axes_last2(is_vecs[d], d, ax1, ax2)
                        zr, _, _ = eval_m(7, d, 2, U1_C7, 1.0, p_ax, par)
                        pair_scored.append((zr, ax1, ax2, p_ax))
                pair_scored.sort(key=lambda t: t[0])
                n_opt_pr = len(pair_scored) if d <= 5 else 4
                for _, ax1, ax2, p_ax in pair_scored[:n_opt_pr]:
                    opt_seeds.append((f"I{KNOWN_ALPHA_C7[d]}_p{ax1}_{ax2}", p_ax))
                for _, ax1, ax2, p_ax in pair_scored[n_opt_pr:]:
                    raw_only.append((f"I{KNOWN_ALPHA_C7[d]}_p{ax1}_{ax2}", p_ax))
                if d <= 7:
                    opt_seeds.append((f"pert_I{KNOWN_ALPHA_C7[d]}_15", 0.85 * pair_scored[0][3] + 0.15 * (rng.random(N) + 0.01)))
                if d >= 5:
                    pm5 = prod_vec(np.full(7 ** (d - 5), 1.0 / (7 ** (d - 5))), is_vecs[5])
                    raw_only.append(("U_x_I367", pm5))
                if d == 8:
                    opt_seeds.append(("I367_x_wave13_x_I3", prod_mix_grouped(prod_vec(is_vecs[5], p21), 7, 1, is_vecs[1], 1, 1)))

            n_rand = 12 if d <= 4 else (6 if d == 5 else (4 if d == 6 else (3 if d == 7 else 2)))
            for ri in range(n_rand):
                opt_seeds.append((f"rand_{ri}", rng.random(N) + 0.01))

            bv = 1e300; bl2 = 0.0; bmx = 0.0; bsf = 0.0; bp = opt_seeds[0][1]; bsrc = ""
            for tag, ps in raw_only:
                pn = ps / float(np.sum(ps))
                zr, l2r, mxr = eval_m(7, d, 2, U1_C7, 1.0, pn, par)
                if zr < bv:
                    bv = zr; bl2 = l2r; bmx = mxr; bsf = -1.0; bp = pn; bsrc = f"raw_{tag}"
            for tag, ps in opt_seeds:
                pn = ps / float(np.sum(ps))
                zr, l2r, mxr = eval_m(7, d, 2, U1_C7, 1.0, pn, par)
                if zr < bv:
                    bv = zr; bl2 = l2r; bmx = mxr; bsf = -1.0; bp = pn; bsrc = f"raw_{tag}"
                zv, l2v, mxv, sfv, pv = opt_m(7, d, 2, U1_C7, 1.0, pn, par, m_it)
                if zv < bv:
                    bv = zv; bl2 = l2v; bmx = mxv; bsf = sfv; bp = pv; bsrc = tag

            w_k2[d] = bp
            psi = 1.0 / bv
            L2 = math.sqrt(psi / (VT_C7 ** (d - 2)))
            row = {
                "d": d, "k": 2, "N": N, "s_hi": 1.0, "min_val": bv, "psi": psi,
                "L2": L2, "rate": psi ** (1.0 / d), "ratio_vs_10": psi / (10.0 * (VT_C7 ** (d - 2))),
                "l2_sq": bl2, "max_p": bmx, "supp_frac": bsf,
                "best_seed": bsrc, "wall_s": round(time.perf_counter() - t_s, 2),
            }
            k2_s1[str(d)] = row
            print(
                f"[m88b] k=2 s=1 ({d},2): L2={L2:.8f} Psi={psi:10.4f} ratio10={row['ratio_vs_10']:.5f} "
                f"src={bsrc} [{row['wall_s']}s]",
                flush=True,
            )

        # ============ MONOTONICITY & SUPERMULTIPLICATIVITY AUDITS ============
        mono_viol_k1 = max(k1_s1[str(d - 1)]["L1"] - k1_s1[str(d)]["L1"] for d in range(2, 9))
        mono_viol_k2 = max(k2_s1[str(d - 1)]["L2"] - k2_s1[str(d)]["L2"] for d in range(3, 9))
        supermult_viol = max(
            k1_s1[str(d1)]["psi"] * k1_s1[str(d - d1)]["psi"] - k2_s1[str(d)]["psi"]
            for d in range(2, 9) for d1 in range(1, d)
        )
        max_gram_err = max(k1_s1[str(d)]["gram_id_err"] for d in range(1, 9))
        L1_seq = [k1_s1[str(d)]["L1"] for d in range(1, 9)]
        L2_seq = [k2_s1[str(d)]["L2"] for d in range(2, 9)]
        L_edge_seq = [k1_s1[str(d)]["L_edge"] for d in range(1, 9)]
        frob_seq = [k1_s1[str(d)]["frob_circ_to_H_theta"] for d in range(1, 9)]
        S_marg_seq = [k1_s1[str(d)]["S_marg"] for d in range(1, 9)]

        verdict = {
            "L1_seq_d1_8": L1_seq,
            "L2_seq_d2_8": L2_seq,
            "L_edge_seq_d1_8": L_edge_seq,
            "frob_seq_d1_8": frob_seq,
            "S_marg_seq_d1_8": S_marg_seq,
            "crossed_lower_bound": bool(L1_seq[-1] > 3.2588407547461085),
            "crossed_lower_bound_k2": bool(L2_seq[-1] > 3.2588407547461085),
            "gap_to_vt7_k1": VT_C7 - L1_seq[-1],
            "gap_to_vt7_k2": VT_C7 - L2_seq[-1],
            "L_edge_ratio_d8_over_d2": L_edge_seq[-1] / L_edge_seq[1] if L_edge_seq[1] > 0 else 0.0,
            "frob_ratio_d8_over_d2": frob_seq[-1] / frob_seq[1] if frob_seq[1] > 0 else 0.0,
            "max_mono_viol_k1": mono_viol_k1,
            "max_mono_viol_k2": mono_viol_k2,
            "max_supermult_viol": supermult_viol,
            "max_gram_id_err": max_gram_err,
        }
        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "c5_compass": c5_compass,
            "thm88_2a_k1_s1": k1_s1,
            "thm88_2a_k1_sphi": k1_sphi,
            "thm88_2a_k2_s1": k2_s1,
            "thm88_2b_summary": verdict,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m88b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
