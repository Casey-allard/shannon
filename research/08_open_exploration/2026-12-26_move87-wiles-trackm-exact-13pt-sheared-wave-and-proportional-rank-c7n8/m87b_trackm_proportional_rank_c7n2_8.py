#!/usr/bin/env python3
r"""Move 87-B (wick CPU): Definitive Proportional-Rank Track M (Conj T2-M3,
Seam S6) Test Through C_7^8 (5.76M) at theta=1/2 ((2,1), (4,2), (6,3), (8,4))
Plus Odd-d Midpoints (Thm 87-2a), and Exact xi!=0 Fourier Cancellation Anatomy
(Thm 87-2b).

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
sys.path.insert(0, str(REPO / "scripts"))
import calibration_suite as cs  # noqa: E402

SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
SEED_D5 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
SEED_D6 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"
SEED_D7 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"
SEED_D8 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d8_M12143.txt"
OUT_PATH = HERE / "m87b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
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


C_M87B_SRC = r"""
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

void m87b_eval_mix(int q, int d, int k, double u1, double s_hi, int par, const double *p, double *out_val /* [3]: Z, l2, maxp */) {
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

void m87b_min_mix(int q, int d, int k, double u1, double s_hi, int par, int max_it,
                  double *p, double *out_val /* [4]: Z, l2, maxp, supp_frac */) {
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
        for (int i = 0; i < N; i++) {
            double di = pg - 2.0 * g[i];
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        if (((rk > rs) ? rk : rs) <= 1e-10 * (1.0 + fabs(fv))) break;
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
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m87b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m87b_engine.c"
    so_path = tmp_dir / "m87b_engine.so"
    c_path.write_text(C_M87B_SRC, encoding="utf-8")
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
    lib.m87b_eval_mix.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, dp]
    lib.m87b_min_mix.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, dp, dp]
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
    """Tensor product of two mixed-kernel vectors with coordinates reordered to (all u1 coords, all s_hi coords)."""
    n1u = q ** (d1 - k1); n1s = q ** k1
    n2u = q ** (d2 - k2); n2s = q ** k2
    raw = prod_vec(p1, p2).reshape(n1u, n1s, n2u, n2s)
    return np.ascontiguousarray(np.transpose(raw, (0, 2, 1, 3))).ravel()


def pow_mix_grouped(p: np.ndarray, d: int, k: int, m: int, q: int = 7) -> np.ndarray:
    out = p.copy(); od = d; ok = k
    for _ in range(m - 1):
        out = prod_mix_grouped(out, od, ok, p, d, k, q)
        od += d; ok += k
    return out
def build_p21_exact() -> np.ndarray:
    p = np.zeros(49, dtype=np.float64)
    v_s = 1.0 / (7.0 + VT_C7)
    for x0, x1 in ISO_7:
        p[x0 * 7 + x1] = v_s
    for j_idx, (x0, x1) in enumerate(WAVE_6, start=1):
        p[x0 * 7 + x1] = (VT_C7 * v_s) * ((1.0 - math.cos(6.0 * math.pi * j_idx / 7.0)) / 7.0)
    return p


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m87b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)

    def eval_m(q: int, d: int, k: int, u1: float, s_hi: float, p: np.ndarray, par: int) -> tuple[float, float, float]:
        ov = np.zeros(3, dtype=np.float64)
        lib.m87b_eval_mix(q, d, k, u1, s_hi, par, np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), float(ov[1]), float(ov[2])

    def opt_m(q: int, d: int, k: int, u1: float, s_hi: float, p0: np.ndarray, par: int, max_it: int) -> tuple[float, float, float, float, np.ndarray]:
        p = np.ascontiguousarray(p0 / float(np.sum(p0)), dtype=np.float64)
        ov = np.zeros(4, dtype=np.float64)
        lib.m87b_min_mix(q, d, k, u1, s_hi, par, max_it, p.ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), float(ov[1]), float(ov[2]), float(ov[3]), p

    try:
        p21 = build_p21_exact()
        z21, _, _ = eval_m(7, 2, 1, U1_C7, 1.0, p21, 0)
        assert abs(1.0 / z21 - (7.0 + VT_C7)) < 1e-12
        pts_i5 = [(t, (2 * t) % 5) for t in range(5)]
        z_c5, _, _ = eval_m(5, 2, 1, U1_C5, 1.0, make_ind(pts_i5, 5, 2), 0)
        assert abs(1.0 / z_c5 - 5.0) < 1e-13
        print(f"[m87b] Self-test PASS: Psi_2_1(C7)={1.0/z21:.12f} (7+vt7={7+VT_C7:.12f}) | C5={1.0/z_c5:.12f}", flush=True)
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

        targets = [(2, 1), (3, 1), (3, 2), (4, 2), (5, 2), (5, 3), (6, 3), (7, 3), (7, 4), (8, 4)]
        rng = np.random.default_rng(20261287)
        results = {}
        first_d7 = False
        first_d8 = False

        for s_hi in (1.0, PHI_INV):
            s_key = f"s={s_hi:.6f}"
            w_map: dict[tuple[int, int], np.ndarray] = {}
            rows = {}
            # Pre-seed base (1, 0) and (1, 1)
            w_map[(1, 0)] = np.full(7, 1.0 / 7.0, dtype=np.float64)
            w_map[(1, 1)] = is_vecs[1]

            for d, k in targets:
                t_s = time.perf_counter()
                N = 7 ** d
                par = 1 if N >= 117649 else 0
                m_it = 500 if d <= 4 else (320 if d == 5 else (200 if d == 6 else (120 if d == 7 else 70)))

                named_seeds: list[tuple[str, np.ndarray]] = []
                # 1. Exact sheared-wave tensor lift (properly grouped into (u1..., s_hi...))
                if d % 2 == 0 and k == d // 2:
                    named_seeds.append(("sheared_wave", pow_mix_grouped(p21, 2, 1, d // 2)))
                elif d % 2 == 1 and k == d // 2:
                    named_seeds.append(("sheared_wave_xU", prod_mix_grouped(np.full(7, 1.0 / 7.0), 1, 0, pow_mix_grouped(p21, 2, 1, d // 2), d - 1, k)))
                elif d % 2 == 1 and k == d // 2 + 1:
                    named_seeds.append(("sheared_wave_xI3", prod_mix_grouped(pow_mix_grouped(p21, 2, 1, d // 2), d - 1, k - 1, is_vecs[1], 1, 1)))

                # 2. All chord product baselines U^{d-m} x I_m (k <= m <= d), ALWAYS including best_chord (m=5!)
                best_chord_val = -1.0
                best_chord_p = None
                best_chord_m = k
                for m in range(k, d + 1):
                    pm = prod_vec(np.full(7 ** (d - m), 1.0 / (7 ** (d - m))), is_vecs[m]) if d > m else is_vecs[m]
                    ch_m = KNOWN_ALPHA_C7[m] * (VT_C7 ** (d - m))
                    if ch_m > best_chord_val:
                        best_chord_val = ch_m; best_chord_p = pm; best_chord_m = m
                    if m == k or m == d or d <= 6:
                        named_seeds.append((f"chord_m{m}", pm))
                assert best_chord_p is not None
                if best_chord_m not in (k, d) and d > 6:
                    named_seeds.append((f"best_chord_m{best_chord_m}", best_chord_p))
                named_seeds.append(("pert_chord_10", 0.90 * best_chord_p + 0.10 * (rng.random(N) + 0.02)))
                named_seeds.append(("pert_chord_40", 0.60 * best_chord_p + 0.40 * (rng.random(N) + 0.02)))

                # 3. Valid recursive tensor splits (d1+d2=d, k1+k2=k) properly grouped into (u1..., s_hi...)
                split_ev_only = []
                for (d1, k1), p1 in list(w_map.items()):
                    d2 = d - d1; k2 = k - k1
                    if (d2, k2) in w_map and d1 <= d2 and (d1 < d2 or k1 <= k2):
                        if d1 >= 1 and d2 >= 1 and 0 <= k1 <= d1 and 0 <= k2 <= d2:
                            pv = prod_mix_grouped(p1, d1, k1, w_map[(d2, k2)], d2, k2)
                            tag = f"split_{d1}k{k1}_{d2}k{k2}"
                            if d <= 6 or (d1 == d // 2 or d2 == d // 2):
                                named_seeds.append((tag, pv))
                            else:
                                split_ev_only.append((tag, pv))

                # 4. Pure random starts (20 on d=3 to match m87a)
                n_rand = 20 if d <= 3 else (6 if d <= 5 else (3 if d == 6 else (2 if d == 7 else 1)))
                for ri in range(n_rand):
                    named_seeds.append((f"rand_{ri}", rng.random(N) + 0.02))

                bv = 1e300; bl2 = 0.0; bmx = 0.0; bsf = 0.0; bp = best_chord_p; bsrc = "chord_init"
                for tag, ps in named_seeds:
                    # First check raw seed directly (guarantees >= baseline)
                    zr, l2r, mxr = eval_m(7, d, k, U1_C7, s_hi, ps / float(np.sum(ps)), par)
                    if zr < bv:
                        bv = zr; bl2 = l2r; bmx = mxr; bsf = -1.0; bp = ps / float(np.sum(ps)); bsrc = f"raw_{tag}"
                    tc0 = time.perf_counter()
                    zv, l2v, mxv, sfv, pv = opt_m(7, d, k, U1_C7, s_hi, ps, par, m_it)
                    if d == 7 and not first_d7:
                        print(f"[m87b] first C7^7 Mix call wall={time.perf_counter()-tc0:.2f}s (Psi={1.0/zv:.4f})", flush=True)
                        first_d7 = True
                    if d == 8 and not first_d8:
                        print(f"[m87b] first C7^8 (5.76M) Mix call wall={time.perf_counter()-tc0:.2f}s (Psi={1.0/zv:.4f})", flush=True)
                        first_d8 = True
                    if zv < bv:
                        bv = zv; bl2 = l2v; bmx = mxv; bsf = sfv; bp = pv; bsrc = tag
                for tag, ps in split_ev_only:
                    zr, l2r, mxr = eval_m(7, d, k, U1_C7, s_hi, ps / float(np.sum(ps)), par)
                    if zr < bv:
                        bv = zr; bl2 = l2r; bmx = mxr; bsf = -1.0; bp = ps / float(np.sum(ps)); bsrc = f"ev_{tag}"

                w_map[(d, k)] = bp
                # Exact xi = 0 marginal floor Z_{xi=0}
                Ny = 7 ** k
                Nx = 7 ** (d - k)
                P2 = bp.reshape(Nx, Ny)
                pY = np.sum(P2, axis=0)
                zy, _, _ = eval_m(7, k, k, U1_C7, s_hi, pY, 0)
                z_xi0 = zy / (VT_C7 ** (d - k))
                cancel = 1.0 - bv / z_xi0 if z_xi0 > 1e-300 else 0.0
                psi = 1.0 / bv
                chord = max(KNOWN_ALPHA_C7[m] * (VT_C7 ** (d - m)) for m in range(k, d + 1))
                row = {
                    "d": d, "k": k, "N": N, "s_hi": s_hi, "theta": k / float(d),
                    "min_val": bv, "psi": psi, "rate": psi ** (1.0 / float(d)),
                    "chord": chord, "ratio_vs_chord": psi / chord,
                    "z_xi0": z_xi0, "rho_cancel": cancel,
                    "l2_sq": bl2, "max_p": bmx, "supp_frac": bsf,
                    "best_seed": bsrc, "wall_s": round(time.perf_counter() - t_s, 2),
                }
                rows[f"{d}_{k}"] = row
                print(
                    f"[m87b] 87-2a {s_key} ({d},{k}): Psi={psi:10.4f} rate={row['rate']:.6f} "
                    f"R={row['ratio_vs_chord']:.5f} cancel={cancel:+.4f} src={bsrc} [{row['wall_s']}s]",
                    flush=True,
                )
            results[s_key] = rows

        # Summarize proportional theta = 1/2 trajectory
        seq_1 = [results["s=1.000000"][f"{m*2}_{m}"] for m in (1, 2, 3, 4)]
        summary_th05 = {
            "dims": [2, 4, 6, 8],
            "R_seq_s1": [r["ratio_vs_chord"] for r in seq_1],
            "rate_seq_s1": [r["rate"] for r in seq_1],
            "cancel_seq_s1": [r["rho_cancel"] for r in seq_1],
        }
        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "thm87_2a_proportional_and_midpoints": results,
            "thm87_2b_theta_half_summary": summary_th05,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m87b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
