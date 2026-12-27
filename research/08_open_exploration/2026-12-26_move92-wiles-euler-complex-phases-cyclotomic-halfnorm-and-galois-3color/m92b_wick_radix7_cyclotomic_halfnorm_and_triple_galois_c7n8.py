#!/usr/bin/env python3
r"""Move 92-B (wick 32c CPU): Pure Non-Relaxation C99 OpenMP Radix-7 / Radix-5
Complex DFT Engine Through C_7^8 I_{12143} (N = 5,764,801 modes).

Pure non-relaxation, zero solvers, zero product-matrix.

Computes:
  Thm 92-2a: Exact cyclotomic half-norm H_I(xi) = F_I(xi) F_I(2xi) F_I(4xi)
             in Z[(1+sqrt(-7))/2], exact integrality audit, N_{124}(I), chiral
             energy ratio, 7-adic norm valuation v_7(|H_I|^2), AND 5-shell
             Galois 3-color partition (S_0, S_B0, S_no1, S_no2, S_3col) vs
             H_theta(C_7)^{otimes d} (which lives 100% on {0, +-3}^d!).
  Thm 92-2b: Exact triple Galois-conjugate kernel identities (u1, u2, u3) with
             long-double accumulation + e^{i pi} cancellation ratios, AND
             exhaustive max_{xi != 0} |F_I(xi)|^2 / M^2 through C_7^8 (5.76M)
             plus C_5^2, C_5^4 (prod, keyed-flat, chiral-switched) compass!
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
OUT_PATH = HERE / "m92b_out.json"

SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
SEED_D5 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
SEED_D6 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"
SEED_D7 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"
SEED_D8 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d8_M12143.txt"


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
        ("cv", "xp", "y"), ("sc", "ip", "y"), ("li", "na", "lg"),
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
    assert not viols, f"AST VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M92B_SRC = r"""
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static void radixq_fft_nd(int q, int d, size_t N, double *re, double *im, double *tre, double *tim, int par) {
    double cr[7][7], ci[7][7];
    const double two_pi_q = 2.0 * 3.1415926535897932384626433832795 / (double)q;
    for (int k = 0; k < q; k++) {
        for (int x = 0; x < q; x++) {
            double ang = -two_pi_q * (double)((k * x) % q);
            cr[k][x] = cos(ang);
            ci[k][x] = sin(ang);
        }
    }
    double *sre = re, *sim = im;
    double *dre = (d & 1) ? tre : re;
    double *dim = (d & 1) ? tim : im;
    /* Wait: start with in-place re/im -> bounce cleanly between (re,im) and (tre,tim) */
    if ((d & 1) == 0) { dre = tre; dim = tim; }
    else { dre = tre; dim = tim; }

    size_t st = 1;
    for (int ax = d - 1; ax >= 0; ax--) {
        size_t blk = st * (size_t)q;
        size_t nblk = N / blk;
        #pragma omp parallel for schedule(static) if(par && N >= 2401)
        for (size_t bl = 0; bl < nblk; bl++) {
            size_t base = bl * blk;
            for (size_t r = 0; r < st; r++) {
                double vr[7], vi[7];
                for (int x = 0; x < q; x++) {
                    size_t idx = base + (size_t)x * st + r;
                    vr[x] = sre[idx];
                    vi[x] = sim[idx];
                }
                for (int k = 0; k < q; k++) {
                    double ar = 0.0, ai = 0.0;
                    for (int x = 0; x < q; x++) {
                        ar += vr[x] * cr[k][x] - vi[x] * ci[k][x];
                        ai += vr[x] * ci[k][x] + vi[x] * cr[k][x];
                    }
                    size_t idx = base + (size_t)k * st + r;
                    dre[idx] = ar;
                    dim[idx] = ai;
                }
            }
        }
        double *tr = sre, *ti = sim;
        sre = dre; sim = dim;
        dre = tr; dim = ti;
        st = blk;
    }
    if (sre != re) {
        memcpy(re, sre, N * sizeof(double));
        memcpy(im, sim, N * sizeof(double));
    }
}

int m92b_analyze_c7(int d, int M, const int *coords_flat, int par,
                    double *out_stats /* 32 doubles */,
                    double *shell_pars /* 5 doubles */,
                    double *shell_half /* 5 doubles */,
                    int64_t *v7_hist /* 12 buckets: 0..10, >=11 */) {
    size_t N = 1;
    for (int i = 0; i < d; i++) N *= 7;
    double *re = (double *)calloc(N, sizeof(double));
    double *im = (double *)calloc(N, sizeof(double));
    double *tre = (double *)malloc(N * sizeof(double));
    double *tim = (double *)malloc(N * sizeof(double));
    if (!re || !im || !tre || !tim) {
        free(re); free(im); free(tre); free(tim);
        return 0;
    }
    for (int i = 0; i < M; i++) {
        size_t ix = 0;
        for (int ax = 0; ax < d; ax++) ix = ix * 7 + (size_t)coords_flat[i * d + ax];
        re[ix] = 1.0;
    }

    radixq_fft_nd(7, d, N, re, im, tre, tim, par);

    /* Precompute 1D powers of 7, Galois eigenvalue tables for u1, u2, u3 */
    size_t p7[10]; p7[0] = 1;
    for (int i = 1; i <= d; i++) p7[i] = p7[i - 1] * 7;
    const double pi = 3.1415926535897932384626433832795;
    const double u_g[3] = {
        1.0 / (2.0 * cos(pi / 7.0)),
        1.0 / (2.0 * cos(3.0 * pi / 7.0)),
        1.0 / (2.0 * cos(5.0 * pi / 7.0)),
    };
    double eig1d[3][7];
    for (int g = 0; g < 3; g++) {
        for (int k = 0; k < 7; k++) eig1d[g][k] = 1.0 + 2.0 * u_g[g] * cos(2.0 * pi * (double)k / 7.0);
    }
    const double sq7 = sqrt(7.0);

    long double parseval = 0.0L;
    long double n124_re = 0.0L, n124_im = 0.0L;
    long double h_tot_e = 0.0L, h_im_e = 0.0L;
    long double g_sum[3] = {0.0L, 0.0L, 0.0L};
    long double g_abs[3] = {0.0L, 0.0L, 0.0L};
    long double sh_p[5] = {0.0L, 0.0L, 0.0L, 0.0L, 0.0L};
    long double sh_h[5] = {0.0L, 0.0L, 0.0L, 0.0L, 0.0L};
    double max_int_err = 0.0;
    double max_mod2_nz = 0.0;
    int64_t chiral_cnt = 0;
    int64_t nz_h_cnt = 0;
    int64_t supp_03_cnt = 0;
    long double supp_03_e = 0.0L;
    int64_t v7_loc[12];
    memset(v7_loc, 0, sizeof(v7_loc));

    #pragma omp parallel if(par && N >= 2401)
    {
        long double l_pars = 0.0L, l_nre = 0.0L, l_nim = 0.0L, l_hte = 0.0L, l_hie = 0.0L;
        long double l_gs[3] = {0.0L, 0.0L, 0.0L}, l_ga[3] = {0.0L, 0.0L, 0.0L};
        long double l_shp[5] = {0.0L, 0.0L, 0.0L, 0.0L, 0.0L};
        long double l_shh[5] = {0.0L, 0.0L, 0.0L, 0.0L, 0.0L};
        long double l_03e = 0.0L;
        double l_ierr = 0.0, l_maxnz = 0.0;
        int64_t l_chir = 0, l_nzh = 0, l_03c = 0;
        int64_t l_v7[12]; memset(l_v7, 0, sizeof(l_v7));

        #pragma omp for schedule(static)
        for (size_t idx = 0; idx < N; idx++) {
            size_t t = idx;
            size_t idx2 = 0, idx4 = 0;
            int has1 = 0, has2 = 0, has3 = 0;
            int only_03 = 1;
            double lam[3] = {1.0, 1.0, 1.0};
            for (int ax = d - 1; ax >= 0; ax--) {
                int dg = (int)(t % 7);
                t /= 7;
                idx2 += (size_t)((2 * dg) % 7) * p7[d - 1 - ax];
                idx4 += (size_t)((4 * dg) % 7) * p7[d - 1 - ax];
                if (dg == 1 || dg == 6) { has1 = 1; only_03 = 0; }
                else if (dg == 2 || dg == 5) { has2 = 1; only_03 = 0; }
                else if (dg == 3 || dg == 4) { has3 = 1; }
                lam[0] *= eig1d[0][dg];
                lam[1] *= eig1d[1][dg];
                lam[2] *= eig1d[2][dg];
            }
            double r1 = re[idx], i1 = im[idx];
            double mod2 = r1 * r1 + i1 * i1;
            l_pars += (long double)mod2;
            if (idx > 0 && mod2 > l_maxnz) l_maxnz = mod2;
            if (only_03) { l_03e += (long double)mod2; if (mod2 > 1e-10) l_03c++; }

            int sh = 0;
            if (idx == 0) sh = 0;
            else if (!has3) sh = 1;
            else if (!has1) sh = 2;
            else if (!has2) sh = 3;
            else sh = 4;
            l_shp[sh] += (long double)mod2;

            for (int g = 0; g < 3; g++) {
                long double term = (long double)lam[g] * (long double)mod2;
                l_gs[g] += term;
                l_ga[g] += (term >= 0.0L) ? term : -term;
            }

            /* H(idx) = F(idx) * F(2*idx) * F(4*idx) */
            double r2 = re[idx2], i2 = im[idx2];
            double r4 = re[idx4], i4 = im[idx4];
            double tr = r1 * r2 - i1 * i2;
            double ti = r1 * i2 + i1 * r2;
            double hr = tr * r4 - ti * i4;
            double hi = tr * i4 + ti * r4;
            double hmod2 = hr * hr + hi * hi;

            l_nre += (long double)hr;
            l_nim += (long double)hi;
            l_hte += (long double)hmod2;
            l_hie += (long double)(hi * hi);
            l_shh[sh] += (long double)hmod2;

            if (hmod2 > 1e-8) l_nzh++;
            /* Check integrality in Z[(1+sqrt(-7))/2]: q = 2*hi/sqrt(7), p = hr + 0.5*q */
            double qf = 2.0 * hi / sq7;
            double pf = hr + 0.5 * qf;
            double qint = round(qf), pint = round(pf);
            double e1 = fabs(qf - qint), e2 = fabs(pf - pint);
            if (e1 > l_ierr) l_ierr = e1;
            if (e2 > l_ierr) l_ierr = e2;
            if (fabs(qint) >= 0.5) l_chir++;

            /* 7-adic valuation of exact integer norm p^2 - p*q + 2*q^2 */
            if (fabs(pint) < 1e8 && fabs(qint) < 1e8) {
                int64_t pi_v = (int64_t)pint, qi_v = (int64_t)qint;
                int64_t nm = pi_v * pi_v - pi_v * qi_v + 2 * qi_v * qi_v;
                if (nm > 0) {
                    int v7 = 0;
                    while ((nm % 7) == 0 && v7 < 11) { nm /= 7; v7++; }
                    l_v7[v7]++;
                }
            }
        }

        #pragma omp critical
        {
            parseval += l_pars; n124_re += l_nre; n124_im += l_nim;
            h_tot_e += l_hte; h_im_e += l_hie;
            for (int g = 0; g < 3; g++) { g_sum[g] += l_gs[g]; g_abs[g] += l_ga[g]; }
            for (int s = 0; s < 5; s++) { sh_p[s] += l_shp[s]; sh_h[s] += l_shh[s]; }
            supp_03_e += l_03e; supp_03_cnt += l_03c;
            chiral_cnt += l_chir; nz_h_cnt += l_nzh;
            if (l_ierr > max_int_err) max_int_err = l_ierr;
            if (l_maxnz > max_mod2_nz) max_mod2_nz = l_maxnz;
            for (int b = 0; b < 12; b++) v7_loc[b] += l_v7[b];
        }
    }

    double invN = 1.0 / (double)N;
    double M2 = (double)M * (double)M;
    out_stats[0] = (double)(parseval / (long double)N);
    out_stats[1] = (double)(n124_re / (long double)N);
    out_stats[2] = (double)(n124_im / (long double)N);
    out_stats[3] = (double)(h_im_e / (h_tot_e + 1e-30L));
    out_stats[4] = max_int_err;
    out_stats[5] = (double)chiral_cnt;
    out_stats[6] = (double)nz_h_cnt;
    out_stats[7] = (double)(g_sum[0] / (long double)N);
    out_stats[8] = (double)(g_sum[1] / (long double)N);
    out_stats[9] = (double)(g_sum[2] / (long double)N);
    out_stats[10] = (double)(g_abs[0] / ((long double)N * (long double)M));
    out_stats[11] = (double)(g_abs[1] / ((long double)N * (long double)M));
    out_stats[12] = (double)(g_abs[2] / ((long double)N * (long double)M));
    out_stats[13] = max_mod2_nz / M2;
    out_stats[14] = (double)(supp_03_e / (parseval + 1e-30L));
    out_stats[15] = (double)supp_03_cnt;
    out_stats[16] = (double)h_tot_e;
    out_stats[17] = invN;

    for (int s = 0; s < 5; s++) {
        shell_pars[s] = (double)(sh_p[s] / (parseval + 1e-30L));
        shell_half[s] = (double)(sh_h[s] / (h_tot_e + 1e-30L));
    }
    for (int b = 0; b < 12; b++) v7_hist[b] = v7_loc[b];

    free(re); free(im); free(tre); free(tim);
    return 1;
}

int m92b_analyze_c5(int d, int M, const int *coords_flat, double *out_stats /* 4 doubles */) {
    size_t N = 1;
    for (int i = 0; i < d; i++) N *= 5;
    double *re = (double *)calloc(N, sizeof(double));
    double *im = (double *)calloc(N, sizeof(double));
    double *tre = (double *)malloc(N * sizeof(double));
    double *tim = (double *)malloc(N * sizeof(double));
    for (int i = 0; i < M; i++) {
        size_t ix = 0;
        for (int ax = 0; ax < d; ax++) ix = ix * 5 + (size_t)coords_flat[i * d + ax];
        re[ix] = 1.0;
    }
    radixq_fft_nd(5, d, N, re, im, tre, tim, 0);
    double pars = 0.0, max_nz = 0.0, s_3col = 0.0;
    int nz_cnt = 0;
    for (size_t idx = 0; idx < N; idx++) {
        size_t t = idx; int h1 = 0, h2 = 0;
        for (int ax = d - 1; ax >= 0; ax--) {
            int dg = (int)(t % 5); t /= 5;
            if (dg == 1 || dg == 4) h1 = 1;
            else if (dg == 2 || dg == 3) h2 = 1;
        }
        double m2 = re[idx] * re[idx] + im[idx] * im[idx];
        pars += m2;
        if (idx > 0 && m2 > max_nz) max_nz = m2;
        if (m2 > 1e-10) nz_cnt++;
        if (h1 && h2) s_3col += m2;
    }
    out_stats[0] = pars / (double)N;
    out_stats[1] = max_nz / ((double)M * (double)M);
    out_stats[2] = s_3col / (pars + 1e-30);
    out_stats[3] = (double)nz_cnt;
    free(re); free(im); free(tre); free(tim);
    return 1;
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m92b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m92b_engine.c"
    so_path = tmp_dir / "m92b_engine.so"
    c_path.write_text(C_M92B_SRC, encoding="utf-8")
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
    ip = ctypes.POINTER(ctypes.c_int)
    lp = ctypes.POINTER(ctypes.c_int64)
    lib.m92b_analyze_c7.argtypes = [ctypes.c_int, ctypes.c_int, ip, ctypes.c_int, dp, dp, dp, lp]
    lib.m92b_analyze_c7.restype = ctypes.c_int
    lib.m92b_analyze_c5.argtypes = [ctypes.c_int, ctypes.c_int, ip, dp]
    lib.m92b_analyze_c5.restype = ctypes.c_int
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


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m92b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    lp = ctypes.POINTER(ctypes.c_int64)

    def run_c7(pts: list[list[int]], par: int) -> dict:
        ts = time.perf_counter()
        d = len(pts[0])
        M = len(pts)
        flat = np.ascontiguousarray(np.array(pts, dtype=np.int32).ravel())
        st = np.zeros(18, dtype=np.float64)
        shp = np.zeros(5, dtype=np.float64)
        shh = np.zeros(5, dtype=np.float64)
        v7h = np.zeros(12, dtype=np.int64)
        ok = lib.m92b_analyze_c7(
            d, M, flat.ctypes.data_as(ip), par,
            st.ctypes.data_as(dp), shp.ctypes.data_as(dp), shh.ctypes.data_as(dp), v7h.ctypes.data_as(lp),
        )
        assert ok == 1
        N = 7 ** d
        return {
            "d": d, "M": M, "N": N,
            "parseval_M": float(st[0]),
            "parseval_rel_err": abs(float(st[0]) - M) / M,
            "N_124_re": float(st[1]),
            "N_124_im": float(st[2]),
            "N_124_ratio_M3_over_N": float(st[1]) / ((M ** 3) / float(N)),
            "chiral_energy_ratio": float(st[3]),
            "max_quad_int_err": float(st[4]),
            "chiral_modes": int(round(float(st[5]))),
            "nz_halfnorm_modes": int(round(float(st[6]))),
            "galois_u1_sum": float(st[7]),
            "galois_u2_sum": float(st[8]),
            "galois_u3_sum": float(st[9]),
            "galois_u1_rel_err": abs(float(st[7]) - M) / M,
            "galois_u2_rel_err": abs(float(st[8]) - M) / M,
            "galois_u3_rel_err": abs(float(st[9]) - M) / M,
            "cancel_ratio_u1": float(st[10]),
            "cancel_ratio_u2": float(st[11]),
            "cancel_ratio_u3": float(st[12]),
            "max_mod2_nz_over_M2": float(st[13]),
            "supp_03_energy_frac": float(st[14]),
            "supp_03_nz_modes": int(round(float(st[15]))),
            "shell_parseval": {k: float(shp[i]) for i, k in enumerate(("S_0", "S_B0", "S_no1", "S_no2", "S_3col"))},
            "shell_halfnorm": {k: float(shh[i]) for i, k in enumerate(("S_0", "S_B0", "S_no1", "S_no2", "S_3col"))},
            "v7_hist": [int(x) for x in v7h],
            "wall_s": round(time.perf_counter() - ts, 3),
        }

    def run_c5(pts: list[list[int]]) -> dict:
        d = len(pts[0])
        M = len(pts)
        flat = np.ascontiguousarray(np.array(pts, dtype=np.int32).ravel())
        st = np.zeros(4, dtype=np.float64)
        ok = lib.m92b_analyze_c5(d, M, flat.ctypes.data_as(ip), st.ctypes.data_as(dp))
        assert ok == 1
        return {
            "d": d, "M": M, "parseval_M": float(st[0]),
            "max_mod2_nz_over_M2": float(st[1]),
            "all2color_energy_frac": float(st[2]),
            "nz_modes": int(round(float(st[3]))),
        }

    try:
        c5_controls = {
            "C5_d2_I5": run_c5([[t, (2 * t) % 5] for t in range(5)]),
            "C5_d4_prod": run_c5([[t1, (2 * t1) % 5, t2, (2 * t2) % 5] for t1 in range(5) for t2 in range(5)]),
            "C5_d4_keyed_flat": run_c5([[t1, (2 * t1) % 5, (t2 + t1 * t1) % 5, (2 * t2 + 2 * t1 * t1) % 5] for t1 in range(5) for t2 in range(5)]),
            "C5_d4_chiral_sw": run_c5([[t1, (2 * t1) % 5, t2, ((2 if t1 % 2 == 0 else 3) * t2) % 5] for t1 in range(5) for t2 in range(5)]),
        }
        for name, r in c5_controls.items():
            print(f"[m92b] {name:16s}: max|F|^2/M^2={r['max_mod2_nz_over_M2']:.6f}  2col_frac={r['all2color_energy_frac']:.5f}  nz={r['nz_modes']}", flush=True)

        pts_map = {
            1: [[0], [2], [4]],
            2: [[0,0],[0,2],[1,4],[2,0],[2,2],[3,4],[4,1],[4,6],[5,3],[6,5]],
            3: load_seed_txt(SEED_D3),
        }
        if not args.selftest:
            pts_map[4] = load_seed_txt(SEED_D4)
            pts_map[5] = load_seed_txt(SEED_D5)
            pts_map[6] = load_seed_json(SEED_D6)
            pts_map[7] = load_seed_txt(SEED_D7)
            pts_map[8] = load_seed_txt(SEED_D8)

        c7_rows = {}
        for d in sorted(pts_map.keys()):
            r = run_c7(pts_map[d], 1 if d >= 5 else 0)
            c7_rows[f"d{d}_M{r['M']}"] = r
            print(
                f"[m92b] C7^{d} I_{r['M']:5d}: N124={r['N_124_re']:9.1f} (r={r['N_124_ratio_M3_over_N']:.4f}) "
                f"chirE={r['chiral_energy_ratio']:.4f} ierr={r['max_quad_int_err']:.1e} | "
                f"S_3col={r['shell_parseval']['S_3col']:.4f} S_03={r['supp_03_energy_frac']:.5f} | "
                f"max|F|^2/M^2={r['max_mod2_nz_over_M2']:.5f} | "
                f"u2_err={r['galois_u2_rel_err']:.1e}(c={r['cancel_ratio_u2']:.2e}) "
                f"u3_err={r['galois_u3_rel_err']:.1e}(c={r['cancel_ratio_u3']:.2e}) [{r['wall_s']}s]",
                flush=True,
            )

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "c5_controls": c5_controls,
            "c7_results": c7_rows,
        }
        if args.selftest:
            print(f"[m92b] Selftest PASS in {out['elapsed_s']}s", flush=True)
            return
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m92b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
