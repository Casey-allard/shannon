#!/usr/bin/env python3
r"""Move 89-B (wick 32c CPU): Scale-Invariant Cone Norm rho_{m,k}(C_7)^{1/k}
Through C_7^8 (5.76M States) — Fixed k=1 (m=0..7), Fixed k=2 (m=0..6), and
Proportional theta=1/2 (m,k)=(1,1),(2,2),(3,3),(4,4) (Thm 89-2a & Thm 89-2b).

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
OUT_PATH = HERE / "m89b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
SQRT5 = math.sqrt(5.0)
U1_C5 = (SQRT5 - 1.0) / 2.0
VT_C5 = SQRT5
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


C_M89B_SRC = r"""
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static void apply_u1_m(const double *p, double *Q, double *tmp, int q, int m, int Nx, int Ny, double u1, int par) {
    int N = Nx * Ny;
    if (m == 0) { memcpy(Q, p, (size_t)N * sizeof(double)); return; }
    const double *src = p;
    double *dst = (m % 2 == 1) ? Q : tmp;
    int st = Ny;
    for (int j = m - 1; j >= 0; j--) {
        int blk = st * q;
        int nblk = N / blk;
        #pragma omp parallel for schedule(static) if(par && N >= 117649 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            size_t base = (size_t)b * (size_t)blk;
            for (int c = 0; c < q; c++) {
                const double *g0 = src + base + (size_t)c * (size_t)st;
                const double *gp = src + base + (size_t)((c + 1) % q) * (size_t)st;
                const double *gm = src + base + (size_t)((c + q - 1) % q) * (size_t)st;
                double *og = dst + base + (size_t)c * (size_t)st;
                for (int r = 0; r < st; r++) og[r] = g0[r] + u1 * (gp[r] + gm[r]);
            }
        }
        src = dst; dst = (src == Q) ? tmp : Q; st *= q;
    }
}

static void apply_k1_k(const double *Q, double *QK, double *tmp, int q, int Nx, int k, int Ny, int par) {
    int N = Nx * Ny;
    const double *src = Q;
    double *dst = (k % 2 == 1) ? QK : tmp;
    int st = 1;
    for (int j = k - 1; j >= 0; j--) {
        int blk = st * q;
        int nblk = N / blk;
        #pragma omp parallel for schedule(static) if(par && N >= 117649 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            size_t base = (size_t)b * (size_t)blk;
            for (int c = 0; c < q; c++) {
                const double *g0 = src + base + (size_t)c * (size_t)st;
                const double *gp = src + base + (size_t)((c + 1) % q) * (size_t)st;
                const double *gm = src + base + (size_t)((c + q - 1) % q) * (size_t)st;
                double *og = dst + base + (size_t)c * (size_t)st;
                for (int r = 0; r < st; r++) og[r] = g0[r] + gp[r] + gm[r];
            }
        }
        src = dst; dst = (src == QK) ? tmp : QK; st *= q;
    }
}

static void apply_jk(const double *Q, double *QJ, int Nx, int Ny, int par) {
    int N = Nx * Ny;
    #pragma omp parallel for schedule(static) if(par && N >= 117649 && Nx >= 4)
    for (int x = 0; x < Nx; x++) {
        const double *row = Q + (size_t)x * (size_t)Ny;
        double *orow = QJ + (size_t)x * (size_t)Ny;
        double s = 0.0;
        for (int y = 0; y < Ny; y++) s += row[y];
        for (int y = 0; y < Ny; y++) orow[y] = s;
    }
}

void m89b_eval_rho(int q, int m, int k, double u1, int par, const double *p, double *out_val) {
    int Nx = 1; for (int j = 0; j < m; j++) Nx *= q;
    int Ny = 1; for (int j = 0; j < k; j++) Ny *= q;
    int N = Nx * Ny;
    double *Q = (double *)malloc((size_t)N * sizeof(double));
    double *QK = (double *)malloc((size_t)N * sizeof(double));
    double *QJ = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    apply_u1_m(p, Q, tmp, q, m, Nx, Ny, u1, par);
    apply_k1_k(Q, QK, tmp, q, Nx, k, Ny, par);
    apply_jk(Q, QJ, Nx, Ny, par);
    double num = 0.0, den = 0.0;
    #pragma omp parallel for reduction(+:num,den) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { num += p[i] * QJ[i]; den += p[i] * QK[i]; }
    out_val[0] = (den > 1e-300) ? (num / den) : 0.0;
    out_val[1] = num;
    out_val[2] = den;
    free(Q); free(QK); free(QJ); free(tmp);
}

void m89b_extract_gram_k1(int q, int m, double u1, int par, const double *p, double *G_out) {
    int Nx = 1; for (int j = 0; j < m; j++) Nx *= q;
    int sp = (par && Nx >= 117649) ? 1 : 0;
    double *slice = (double *)malloc((size_t)Nx * sizeof(double));
    double *qbuf = (double *)malloc((size_t)q * (size_t)Nx * sizeof(double));
    double *tmp = (double *)malloc((size_t)Nx * sizeof(double));
    for (int y = 0; y < q; y++) {
        #pragma omp parallel for schedule(static) if(sp)
        for (int x = 0; x < Nx; x++) slice[x] = p[(size_t)x * (size_t)q + (size_t)y];
        apply_u1_m(slice, qbuf + (size_t)y * (size_t)Nx, tmp, q, m, Nx, 1, u1, sp);
    }
    for (int y = 0; y < q; y++) {
        for (int yp = y; yp < q; yp++) {
            const double *qy = qbuf + (size_t)yp * (size_t)Nx;
            double s = 0.0;
            #pragma omp parallel for reduction(+:s) schedule(static) if(sp)
            for (int x = 0; x < Nx; x++) s += p[(size_t)x * (size_t)q + (size_t)y] * qy[x];
            G_out[y * q + yp] = s;
            G_out[yp * q + y] = s;
        }
    }
    free(slice); free(qbuf); free(tmp);
}

void m89b_max_rho(int q, int m, int k, double u1, int par, int max_it, double *p, double *out_val) {
    int Nx = 1; for (int j = 0; j < m; j++) Nx *= q;
    int Ny = 1; for (int j = 0; j < k; j++) Ny *= q;
    int N = Nx * Ny;
    double *Q = (double *)malloc((size_t)N * sizeof(double));
    double *QK = (double *)malloc((size_t)N * sizeof(double));
    double *QJ = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *gp = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
    double *bp = (double *)malloc((size_t)N * sizeof(double));

    double sp = 0.0;
    #pragma omp parallel for reduction(+:sp) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) sp += p[i];
    if (sp > 0.0) {
        double inv = 1.0 / sp;
        #pragma omp parallel for schedule(static) if(par && N >= 117649)
        for (int i = 0; i < N; i++) p[i] *= inv;
    }

    apply_u1_m(p, Q, tmp, q, m, Nx, Ny, u1, par);
    apply_k1_k(Q, QK, tmp, q, Nx, k, Ny, par);
    apply_jk(Q, QJ, Nx, Ny, par);
    double num = 0.0, den = 0.0;
    #pragma omp parallel for reduction(+:num,den) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { num += p[i] * QJ[i]; den += p[i] * QK[i]; }
    double best_rho = (den > 1e-300) ? (num / den) : 0.0;
    memcpy(bp, p, (size_t)N * sizeof(double));
    double best_num = num, best_den = den;

    double alpha = 0.5;
    for (int it = 0; it < max_it; it++) {
        if (num <= 1e-300 || den <= 1e-300) break;
        double inv_d = 1.0 / den, inv_n = 1.0 / num;
        #pragma omp parallel for schedule(static) if(par && N >= 117649)
        for (int i = 0; i < N; i++) g[i] = 2.0 * (QK[i] * inv_d - QJ[i] * inv_n);
        double cur_rho = num * inv_d;
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 12; bt++) {
            double s = 0.0;
            #pragma omp parallel for reduction(+:s) schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) {
                double z = p[i] - a_try * g[i];
                if (z < 0.0) z = 0.0;
                pt[i] = z; s += z;
            }
            if (s <= 1e-300) { a_try *= 0.3; continue; }
            double invs = 1.0 / s;
            #pragma omp parallel for schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) pt[i] *= invs;
            apply_u1_m(pt, Q, tmp, q, m, Nx, Ny, u1, par);
            apply_k1_k(Q, QK, tmp, q, Nx, k, Ny, par);
            apply_jk(Q, QJ, Nx, Ny, par);
            double n2 = 0.0, d2 = 0.0;
            #pragma omp parallel for reduction(+:n2,d2) schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) { n2 += pt[i] * QJ[i]; d2 += pt[i] * QK[i]; }
            if (d2 > 1e-300 && n2 / d2 > cur_rho + 1e-15) {
                memcpy(pp, p, (size_t)N * sizeof(double));
                memcpy(gp, g, (size_t)N * sizeof(double));
                memcpy(p, pt, (size_t)N * sizeof(double));
                num = n2; den = d2;
                double r2 = num / den;
                if (r2 > best_rho) { best_rho = r2; best_num = num; best_den = den; memcpy(bp, p, (size_t)N * sizeof(double)); }
                double inv_d2 = 1.0 / den, inv_n2 = 1.0 / num;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) {
                    double si = p[i] - pp[i];
                    double gi = 2.0 * (QK[i] * inv_d2 - QJ[i] * inv_n2);
                    double yi = gi - gp[i];
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) alpha = fmin(50.0, fmax(1e-7, ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy)));
                else alpha = fmin(50.0, a_try * 1.4);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }
    memcpy(p, bp, (size_t)N * sizeof(double));
    int sc = 0;
    #pragma omp parallel for reduction(+:sc) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) if (bp[i] > 1e-7) sc++;
    out_val[0] = best_rho; out_val[1] = best_num; out_val[2] = best_den; out_val[3] = (double)sc;
    free(Q); free(QK); free(QJ); free(tmp); free(g); free(gp); free(pp); free(pt); free(bp);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m89b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m89b_engine.c"
    so_path = tmp_dir / "m89b_engine.so"
    c_path.write_text(C_M89B_SRC, encoding="utf-8")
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
    lib.m89b_eval_rho.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp, dp]
    lib.m89b_extract_gram_k1.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp, dp]
    lib.m89b_max_rho.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_int, dp, dp]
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


def prod_mix_grouped(p1: np.ndarray, m1: int, k1: int, p2: np.ndarray, m2: int, k2: int, q: int = 7) -> np.ndarray:
    n1u = q ** m1; n1s = q ** k1
    n2u = q ** m2; n2s = q ** k2
    raw = prod_vec(p1, p2).reshape(n1u, n1s, n2u, n2s)
    return np.ascontiguousarray(np.transpose(raw, (0, 2, 1, 3))).ravel()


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


def norm_gram_metrics(G: np.ndarray, H_theta: np.ndarray, q: int, m: int, vt: float, rho: float) -> dict:
    sG = float(np.sum(G))
    Hn = G / sG
    tr = float(np.trace(Hn))
    L_edge = float(sum(Hn[y, (y + 1) % q] + Hn[y, (y + q - 1) % q] for y in range(q)))
    S_marg = sG * (vt ** m) - 1.0
    rc = [float(sum(Hn[y, (y + d) % q] for y in range(q)) / float(q)) for d in range(q)]
    Hc = np.array([[rc[(j - i) % q] for j in range(q)] for i in range(q)], dtype=np.float64)
    frob = float(math.sqrt(np.sum((Hc - H_theta) ** 2)))
    return {
        "tr_H": tr,
        "L_edge": L_edge,
        "S_marg": S_marg,
        "tr_plus_Ledge_err": abs((tr + L_edge) - 1.0 / rho),
        "H_circ_row": rc,
        "H_norm_full": Hn.tolist(),
        "frob_circ_to_H_theta": frob,
        "ratio_d2_over_d0": rc[2] / rc[0] if rc[0] > 0 else 0.0,
        "ratio_d3_over_d0": rc[3] / rc[0] if (q >= 7 and rc[0] > 0) else 0.0,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m89b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)

    def eval_r(q: int, m: int, k: int, u1: float, p: np.ndarray, par: int) -> tuple[float, float, float]:
        ov = np.zeros(3, dtype=np.float64)
        lib.m89b_eval_rho(q, m, k, u1, par, np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), float(ov[1]), float(ov[2])

    def opt_r(q: int, m: int, k: int, u1: float, p0: np.ndarray, par: int, max_it: int) -> tuple[float, float, float, int, np.ndarray]:
        p = np.ascontiguousarray(p0 / float(np.sum(p0)), dtype=np.float64)
        ov = np.zeros(4, dtype=np.float64)
        lib.m89b_max_rho(q, m, k, u1, par, max_it, p.ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), float(ov[1]), float(ov[2]), int(ov[3]), p

    def extract_g(q: int, m: int, u1: float, p: np.ndarray, par: int) -> np.ndarray:
        G = np.zeros((q, q), dtype=np.float64)
        lib.m89b_extract_gram_k1(q, m, u1, par, np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), G.ctypes.data_as(dp))
        return G

    try:
        H7_theta = build_H_theta(7, U1_C7)
        H5_theta = build_H_theta(5, U1_C5)
        p21 = build_p21_exact()

        # Self-test: wave13 exact + Gram identity + C_5 compass
        r21, _, _ = eval_r(7, 1, 1, U1_C7, p21, 0)
        lam_star = 2.0 + 2.0 * U1_C7
        assert abs(r21 - lam_star) < 1e-12
        G21 = extract_g(7, 1, U1_C7, p21, 0)
        g21_r = float(np.sum(G21)) / float(sum(G21[y, (y + dy) % 7] for y in range(7) for dy in (0, 1, 6)))
        assert abs(g21_r - r21) < 1e-13

        pts_i5 = [(t, (2 * t) % 5) for t in range(5)]
        p_i5 = make_ind(pts_i5, 5, 2)
        c5_compass = {}
        for m, k in [(1, 1), (2, 1), (3, 1), (2, 2)]:
            if k == 1:
                p5 = prod_vec(np.full(5 ** (m - 1), 1.0 / (5 ** (m - 1))), p_i5) if m > 1 else p_i5
            else:
                p5 = prod_mix_grouped(p_i5, 1, 1, p_i5, 1, 1, q=5)
            r5, _, _ = eval_r(5, m, k, U1_C5, p5, 0)
            rr5 = r5 ** (1.0 / k)
            assert abs(rr5 - VT_C5) < 1e-12
            c5_compass[f"{m}_{k}"] = {"m": m, "k": k, "rho": r5, "rho_root": rr5}
        print(f"[m89b] Self-test PASS: rho_1_1={r21:.12f}, gram_err={abs(g21_r-r21):.2e}, C5 compass exact", flush=True)
        if args.selftest:
            return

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

        rng = np.random.default_rng(20261289)
        u7 = np.full(7, 1.0 / 7.0, dtype=np.float64)
        e0 = np.zeros(7, dtype=np.float64); e0[0] = 1.0

        def run_pool(m: int, k: int, opt_seeds: list[tuple[str, np.ndarray]], raw_only: list[tuple[str, np.ndarray]], m_it: int, par: int, label: str):
            nonlocal first_d7, first_d8
            br = -1.0; bn = 0.0; bd = 0.0; bsc = 0; bp = opt_seeds[0][1]; bsrc = ""
            for tag, ps in raw_only:
                pn = ps / float(np.sum(ps))
                rr, nr, dr = eval_r(7, m, k, U1_C7, pn, par)
                if rr > br:
                    br = rr; bn = nr; bd = dr; bsc = -1; bp = pn; bsrc = f"raw_{tag}"
            for tag, ps in opt_seeds:
                pn = ps / float(np.sum(ps))
                rr, nr, dr = eval_r(7, m, k, U1_C7, pn, par)
                if rr > br:
                    br = rr; bn = nr; bd = dr; bsc = -1; bp = pn; bsrc = f"raw_{tag}"
                tc0 = time.perf_counter()
                rv, nv, dv, scv, pv = opt_r(7, m, k, U1_C7, pn, par, m_it)
                if m + k == 7 and not first_d7:
                    print(f"[m89b] first C7^7 call ({label}) wall={time.perf_counter()-tc0:.2f}s (rho^(1/k)={rv**(1.0/k):.5f})", flush=True)
                    first_d7 = True
                if m + k == 8 and not first_d8:
                    print(f"[m89b] first C7^8 (5.76M) call ({label}) wall={time.perf_counter()-tc0:.2f}s (rho^(1/k)={rv**(1.0/k):.5f})", flush=True)
                    first_d8 = True
                if rv > br:
                    br = rv; bn = nv; bd = dv; bsc = scv; bp = pv; bsrc = tag
            return br, bn, bd, bsc, bp, bsrc

        first_d7 = False
        first_d8 = False

        # ============ SWEEP 1: Fixed k = 1, m = 0..7 (d = 1..8) ============
        k1_rows = {}
        w_k1: dict[int, np.ndarray] = {}
        for m in range(0, 8):
            t_s = time.perf_counter()
            d = m + 1
            N = 7 ** d
            par = 1 if N >= 117649 else 0
            m_it = 500 if d <= 4 else (320 if d == 5 else (200 if d == 6 else (110 if d == 7 else 60)))
            opt_seeds: list[tuple[str, np.ndarray]] = []
            raw_only: list[tuple[str, np.ndarray]] = []
            if m == 0:
                opt_seeds.append(("I3", is_vecs[1]))
            elif m == 1:
                opt_seeds.append(("wave13", p21))
                opt_seeds.append(("e0_lift", prod_vec(e0, w_k1[0])))
                opt_seeds.append(("u7_lift", prod_vec(u7, w_k1[0])))
                opt_seeds.append(("I10", is_vecs[2]))
            else:
                e0l = prod_vec(e0, w_k1[m - 1])
                u7l = prod_vec(u7, w_k1[m - 1])
                opt_seeds.append(("e0_lift", e0l))
                opt_seeds.append(("pert_e0_03", 0.97 * e0l + 0.03 * (rng.random(N) + 0.01)))
                opt_seeds.append(("pert_e0_15", 0.85 * e0l + 0.15 * (rng.random(N) + 0.01)))
                if d <= 7:
                    opt_seeds.append(("pert_e0_35", 0.65 * e0l + 0.35 * (rng.random(N) + 0.01)))
                opt_seeds.append(("u7_lift", u7l))
                opt_seeds.append(("pert_u7_10", 0.90 * u7l + 0.10 * (rng.random(N) + 0.01)))
                if d <= 7:
                    opt_seeds.append(("pert_u7_25", 0.75 * u7l + 0.25 * (rng.random(N) + 0.01)))
                w_lift = prod_vec(np.full(7 ** (m - 1), 1.0 / (7 ** (m - 1))), p21)
                if d <= 6:
                    opt_seeds.append(("U_x_wave13", w_lift))
                else:
                    raw_only.append(("U_x_wave13", w_lift))
                opt_seeds.append((f"I{KNOWN_ALPHA_C7[m-1]}_x_wave13", prod_vec(is_vecs[m - 1], p21)))
                ax_scored = []
                for ax in range(d):
                    pa = move_axis_last(is_vecs[d], d, ax)
                    rr, _, _ = eval_r(7, m, 1, U1_C7, pa, par)
                    ax_scored.append((rr, ax, pa))
                ax_scored.sort(key=lambda t: -t[0])
                n_ax = d if d <= 6 else 3
                for _, ax, pa in ax_scored[:n_ax]:
                    opt_seeds.append((f"I{KNOWN_ALPHA_C7[d]}_ax{ax}", pa))
                for _, ax, pa in ax_scored[n_ax:]:
                    raw_only.append((f"I{KNOWN_ALPHA_C7[d]}_ax{ax}", pa))
                if d <= 7:
                    opt_seeds.append((f"pert_I{KNOWN_ALPHA_C7[d]}_15", 0.85 * ax_scored[0][2] + 0.15 * (rng.random(N) + 0.01)))

            n_rand = 150 if d == 3 else (40 if d <= 2 else (32 if d == 4 else (10 if d == 5 else (6 if d == 6 else (4 if d == 7 else 2)))))
            for ri in range(n_rand):
                u = rng.random(N)
                opt_seeds.append((f"rand_{ri}", u ** 4 + 1e-5 if ri % 2 else u + 0.01))

            br, bn, bd, bsc, bp, bsrc = run_pool(m, 1, opt_seeds, raw_only, m_it, par, f"k1_m{m}")
            w_k1[m] = bp
            G = extract_g(7, m, U1_C7, bp, par)
            g_num = float(np.sum(G))
            g_den = float(sum(G[y, (y + dy) % 7] for y in range(7) for dy in (0, 1, 6)))
            gerr = abs((g_num / g_den) - br)
            gm = norm_gram_metrics(G, H7_theta, 7, m, VT_C7, br)
            row = {
                "m": m, "k": 1, "d": d, "N": N, "rho": br, "rho_root": br,
                "num": bn, "den": bd, "supp_cnt": bsc, "best_seed": bsrc,
                "gram_id_err": gerr, "wall_s": round(time.perf_counter() - t_s, 2), **gm,
            }
            k1_rows[str(m)] = row
            print(
                f"[m89b] k=1 (m={m},d={d}): rho={br:.8f} L_edge={gm['L_edge']:.6f} "
                f"frob={gm['frob_circ_to_H_theta']:.6f} S_marg={gm['S_marg']:+.6f} "
                f"d2/d0={gm['ratio_d2_over_d0']:.5f} d3/d0={gm['ratio_d3_over_d0']:.5f} "
                f"gerr={gerr:.2e} src={bsrc} [{row['wall_s']}s]",
                flush=True,
            )

        # ============ SWEEP 2: Fixed k = 2, m = 0..6 (d = 2..8) ============
        k2_rows = {}
        w_k2: dict[int, np.ndarray] = {}
        for m in range(0, 7):
            t_s = time.perf_counter()
            d = m + 2
            N = 7 ** d
            par = 1 if N >= 117649 else 0
            m_it = 500 if d <= 4 else (300 if d == 5 else (180 if d == 6 else (100 if d == 7 else 55)))
            opt_seeds = []
            raw_only = []
            if m == 0:
                opt_seeds.append(("I10", is_vecs[2]))
                opt_seeds.append(("I3_x_I3", prod_vec(is_vecs[1], is_vecs[1])))
            else:
                e0l = prod_vec(e0, w_k2[m - 1])
                u7l = prod_vec(u7, w_k2[m - 1])
                opt_seeds.append(("e0_lift", e0l))
                opt_seeds.append(("pert_e0_10", 0.90 * e0l + 0.10 * (rng.random(N) + 0.01)))
                opt_seeds.append(("u7_lift", u7l))
                opt_seeds.append(("pert_u7_15", 0.85 * u7l + 0.15 * (rng.random(N) + 0.01)))
                for m1 in range(0, m + 1):
                    m2 = m - m1
                    if m1 <= m2:
                        sp = prod_mix_grouped(w_k1[m1], m1, 1, w_k1[m2], m2, 1)
                        tag = f"split_{m1}_{m2}"
                        if d <= 6 or m1 == m // 2:
                            opt_seeds.append((tag, sp))
                        else:
                            raw_only.append((tag, sp))
                pair_scored = []
                for ax1 in range(d):
                    for ax2 in range(ax1 + 1, d):
                        pa = move_axes_last2(is_vecs[d], d, ax1, ax2)
                        rr, _, _ = eval_r(7, m, 2, U1_C7, pa, par)
                        pair_scored.append((rr, ax1, ax2, pa))
                pair_scored.sort(key=lambda t: -t[0])
                n_pr = len(pair_scored) if d <= 5 else 4
                for _, ax1, ax2, pa in pair_scored[:n_pr]:
                    opt_seeds.append((f"I{KNOWN_ALPHA_C7[d]}_p{ax1}_{ax2}", pa))
                for _, ax1, ax2, pa in pair_scored[n_pr:]:
                    raw_only.append((f"I{KNOWN_ALPHA_C7[d]}_p{ax1}_{ax2}", pa))
                if d <= 7:
                    opt_seeds.append((f"pert_I{KNOWN_ALPHA_C7[d]}_15", 0.85 * pair_scored[0][3] + 0.15 * (rng.random(N) + 0.01)))

            n_rand = 24 if d <= 3 else (12 if d == 4 else (6 if d == 5 else (4 if d == 6 else (3 if d == 7 else 2))))
            for ri in range(n_rand):
                u = rng.random(N)
                opt_seeds.append((f"rand_{ri}", u ** 4 + 1e-5 if ri % 2 else u + 0.01))

            br, bn, bd, bsc, bp, bsrc = run_pool(m, 2, opt_seeds, raw_only, m_it, par, f"k2_m{m}")
            w_k2[m] = bp
            rr_k2 = math.sqrt(br)
            row = {
                "m": m, "k": 2, "d": d, "N": N, "rho": br, "rho_root": rr_k2,
                "num": bn, "den": bd, "supp_cnt": bsc,
                "S_marg": bn * (VT_C7 ** m) - 1.0,
                "best_seed": bsrc, "wall_s": round(time.perf_counter() - t_s, 2),
            }
            k2_rows[str(m)] = row
            print(
                f"[m89b] k=2 (m={m},d={d}): rho={br:10.6f} rho^(1/2)={rr_k2:.8f} "
                f"S_marg={row['S_marg']:+.6f} src={bsrc} [{row['wall_s']}s]",
                flush=True,
            )

        # ============ SWEEP 3: Proportional theta = 1/2: (1,1), (2,2), (3,3), (4,4) ============
        half_rows = {}
        w_half: dict[int, np.ndarray] = {1: w_k1[1], 2: w_k2[2]}
        for m in (1, 2):
            src_r = k1_rows["1"] if m == 1 else k2_rows["2"]
            r_val = src_r["rho"]
            rr = r_val ** (1.0 / m)
            half_rows[str(m)] = {
                "m": m, "k": m, "d": 2 * m, "N": 7 ** (2 * m),
                "rho": r_val, "rho_root": rr,
                "implied_theta_ub": math.sqrt(VT_C7 * rr),
                "S_marg": src_r["S_marg"], "best_seed": src_r["best_seed"], "wall_s": 0.0,
            }
            print(f"[m89b] half ({m},{m}): rho^(1/{m})={rr:.8f} implied_ub={half_rows[str(m)]['implied_theta_ub']:.8f}", flush=True)

        for m in (3, 4):
            t_s = time.perf_counter()
            d = 2 * m
            N = 7 ** d
            par = 1 if N >= 117649 else 0
            m_it = 200 if m == 3 else 60
            opt_seeds = []
            raw_only = []
            if m == 3:
                p111 = prod_mix_grouped(prod_mix_grouped(w_half[1], 1, 1, w_half[1], 1, 1), 2, 2, w_half[1], 1, 1)
                p12 = prod_mix_grouped(w_half[1], 1, 1, w_half[2], 2, 2)
                opt_seeds.append(("pow_11_3", p111))
                opt_seeds.append(("split_1_2", p12))
                opt_seeds.append(("pert_12_15", 0.85 * p12 + 0.15 * (rng.random(N) + 0.01)))
                opt_seeds.append(("I1120", is_vecs[6]))
                opt_seeds.append(("pert_I1120_15", 0.85 * is_vecs[6] + 0.15 * (rng.random(N) + 0.01)))
                opt_seeds.append(("U_x_I367", prod_vec(u7, is_vecs[5])))
                opt_seeds.append(("U3_x_I33", prod_vec(np.full(343, 1.0 / 343.0), is_vecs[3])))
                opt_seeds.append(("pert_U_I367_10", 0.90 * prod_vec(u7, is_vecs[5]) + 0.10 * (rng.random(N) + 0.01)))
                for ri in range(6):
                    opt_seeds.append((f"rand_{ri}", rng.random(N) + 0.01))
            else:
                p22 = prod_mix_grouped(w_half[2], 2, 2, w_half[2], 2, 2)
                p13 = prod_mix_grouped(w_half[1], 1, 1, w_half[3], 3, 3)
                p_14 = prod_mix_grouped(prod_mix_grouped(w_half[1], 1, 1, w_half[1], 1, 1), 2, 2, prod_mix_grouped(w_half[1], 1, 1, w_half[1], 1, 1), 2, 2)
                opt_seeds.append(("pow_22_2", p22))
                opt_seeds.append(("split_1_3", p13))
                opt_seeds.append(("pert_13_10", 0.90 * p13 + 0.10 * (rng.random(N) + 0.01)))
                raw_only.append(("pow_11_4", p_14))
                opt_seeds.append(("I12143", is_vecs[8]))
                opt_seeds.append(("U3_x_I367", prod_vec(np.full(343, 1.0 / 343.0), is_vecs[5])))
                opt_seeds.append(("pert_U3_I367_10", 0.90 * prod_vec(np.full(343, 1.0 / 343.0), is_vecs[5]) + 0.10 * (rng.random(N) + 0.01)))
                raw_only.append(("U4_x_I108", prod_vec(np.full(2401, 1.0 / 2401.0), is_vecs[4])))
                for ri in range(2):
                    opt_seeds.append((f"rand_{ri}", rng.random(N) + 0.01))

            br, bn, bd, bsc, bp, bsrc = run_pool(m, m, opt_seeds, raw_only, m_it, par, f"half_{m}")
            w_half[m] = bp
            rr = br ** (1.0 / m)
            half_rows[str(m)] = {
                "m": m, "k": m, "d": d, "N": N, "rho": br, "rho_root": rr,
                "num": bn, "den": bd, "supp_cnt": bsc,
                "implied_theta_ub": math.sqrt(VT_C7 * rr),
                "S_marg": bn * (VT_C7 ** m) - 1.0,
                "best_seed": bsrc, "wall_s": round(time.perf_counter() - t_s, 2),
            }
            print(
                f"[m89b] half ({m},{m}): rho={br:12.4f} rho^(1/{m})={rr:.8f} "
                f"implied_ub={half_rows[str(m)]['implied_theta_ub']:.8f} src={bsrc} [{half_rows[str(m)]['wall_s']}s]",
                flush=True,
            )

        # ============ AUDITS & VERDICT ============
        mono_viol_k1 = max(k1_rows[str(m - 1)]["rho"] - k1_rows[str(m)]["rho"] for m in range(1, 8))
        mono_viol_k2 = max(k2_rows[str(m - 1)]["rho"] - k2_rows[str(m)]["rho"] for m in range(1, 7))
        sup_k2 = max(
            k1_rows[str(m1)]["rho"] * k1_rows[str(m - m1)]["rho"] - k2_rows[str(m)]["rho"]
            for m in range(0, 7) for m1 in range(0, m + 1)
        )
        sup_half = max(
            half_rows[str(m1)]["rho"] * half_rows[str(m - m1)]["rho"] - half_rows[str(m)]["rho"]
            for m in (2, 3, 4) for m1 in range(1, m)
        )
        max_gerr = max(k1_rows[str(m)]["gram_id_err"] for m in range(0, 8))
        rho_k1_seq = [k1_rows[str(m)]["rho"] for m in range(0, 8)]
        rho_k2_seq = [k2_rows[str(m)]["rho_root"] for m in range(0, 7)]
        rho_half_seq = [half_rows[str(m)]["rho_root"] for m in (1, 2, 3, 4)]

        summary = {
            "rho_k1_seq_m0_7": rho_k1_seq,
            "rho_k2_root_seq_m0_6": rho_k2_seq,
            "rho_half_root_seq_m1_4": rho_half_seq,
            "implied_theta_ub_seq_m1_4": [half_rows[str(m)]["implied_theta_ub"] for m in (1, 2, 3, 4)],
            "L_edge_seq_m0_7": [k1_rows[str(m)]["L_edge"] for m in range(0, 8)],
            "frob_seq_m0_7": [k1_rows[str(m)]["frob_circ_to_H_theta"] for m in range(0, 8)],
            "S_marg_seq_m0_7": [k1_rows[str(m)]["S_marg"] for m in range(0, 8)],
            "crossed_lower_bound_k1": bool(rho_k1_seq[-1] > 3.2588407547461085),
            "crossed_lower_bound_k2": bool(rho_k2_seq[-1] > 3.2588407547461085),
            "crossed_lower_bound_half": bool(rho_half_seq[-1] > 3.2588407547461085),
            "gap_to_vt7_k1": VT_C7 - rho_k1_seq[-1],
            "gap_to_vt7_k2": VT_C7 - rho_k2_seq[-1],
            "gap_to_vt7_half": VT_C7 - rho_half_seq[-1],
            "max_mono_viol_k1": mono_viol_k1,
            "max_mono_viol_k2": mono_viol_k2,
            "max_supermult_viol_k2": sup_k2,
            "max_supermult_viol_half": sup_half,
            "max_gram_id_err": max_gerr,
        }
        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "c5_compass": c5_compass,
            "thm89_2a_k1": k1_rows,
            "thm89_2a_k2": k2_rows,
            "thm89_2a_half": half_rows,
            "thm89_2b_summary": summary,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m89b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
