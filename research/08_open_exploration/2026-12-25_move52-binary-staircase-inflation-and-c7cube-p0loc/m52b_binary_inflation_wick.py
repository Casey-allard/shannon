#!/usr/bin/env python3
r"""Move 52-B (wick 32c CPU): Exact Multi-Shift Binary Inflation I + T Proof Sprint.

Strictly zero-matmul (AST 0 violations across Python AND embedded C99 strings;
zero @, matmul, dot, vdot, inner, outer, einsum, tensordot, kron, svd, eig*,
dgemm, sgemm, cblas_, lapack, blas). ZERO conic solvers.

Exact Disjointness Theorem: For ANY independent set I subset C_q^{box n} and ANY
nonempty T subset {0, 1}^n, the translates {I + t : t in T} are pairwise disjoint,
so |I + T| = |I| * |T|. This script sweeps T_right = {0}^k x {0,1}^{n-k},
T_all = {0,1}^n, single-axis shifts {0, e_1} and {0, e_n}, and all (m, r) axis
counts across C_5^2, p=1 KF_chiral, p=1 I_3^{ch}(f), C_5^{3,5} defects, and
C_7^{1..8} (I_3..I_12143), plus exact zero-matmul radix-7 DFT decomposition into
B_0 damping vs negative-sign active |xi_j|=3 leakage!
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import re
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m52b_out.json"

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}
BANNED_C_TOKS = ("dge" + "mm", "sge" + "mm", "cblas_", "lap" + "ack", "bl" + "as")


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    for n in ast.walk(tree):
        if isinstance(n, ast.MatMult):
            viols.append(f"L{n.lineno}:MatMult")
        elif isinstance(n, ast.AugAssign) and isinstance(n.op, ast.MatMult):
            viols.append(f"L{n.lineno}:AugMatMult")
        elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
            viols.append(f"L{n.lineno}:Name({n.id})")
        elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
            viols.append(f"L{n.lineno}:Attr({n.attr})")
        elif isinstance(n, ast.Assign):
            for t in n.targets:
                if isinstance(t, ast.Name) and re.match(r"C_.*_SRC$", t.id):
                    if isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                        low = n.value.value.lower()
                        for tok in BANNED_C_TOKS:
                            if tok in low:
                                viols.append(f"L{n.lineno}:{t.id}:{tok}")
    assert not viols, f"AST ZERO-MATMUL VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": sum(1 for _ in ast.walk(tree)), "violations": 0}


C_M52B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

/* Build 1_{I + T} where T = prod_{j} ({0,1} if shift_flags[j] else {0}), and verify
   exact disjointness (max == 1, sum == M * 2^pop).
   Then compute exact E, Psi, gain = Psi/M, and bar_mu_k via 2-channel 1D axis stencil. */
int eval_inflation_c99(
    int q, int n, int N, const double *s_vec, int k_act,
    const uint8_t *in_I, int M, const uint8_t *shift_flags,
    int n_threads, double *out_6
) {
    double *v0 = (double *)malloc((size_t)N * sizeof(double));
    double *v1 = (double *)malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) v0[i] = in_I[i] ? 1.0 : 0.0;

    int mult = 1;
    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        int real_ax = n - 1 - ax;
        int q_inner = inner_sz * q;
        int n_outer = N / q_inner;
        if (shift_flags[real_ax]) {
            mult *= 2;
            #pragma omp parallel for if(N >= 823543 && n_outer >= 8) num_threads(n_threads) schedule(static)
            for (int o = 0; o < n_outer; o++) {
                size_t base = (size_t)o * (size_t)q_inner;
                for (int c = 0; c < q; c++) {
                    int cm = (c == 0) ? (q - 1) : (c - 1);
                    size_t bo = base + (size_t)c * (size_t)inner_sz;
                    size_t bm = base + (size_t)cm * (size_t)inner_sz;
                    for (int r = 0; r < inner_sz; r++) {
                        v1[bo + r] = v0[bo + r] + v0[bm + r];
                    }
                }
            }
            double *t = v0; v0 = v1; v1 = t;
        }
        inner_sz = q_inner;
    }

    double max_v = 0.0, sum_v = 0.0;
    for (int i = 0; i < N; i++) {
        if (v0[i] > max_v) max_v = v0[i];
        sum_v += v0[i];
    }
    if (max_v > 1.0 + 1e-9 || fabs(sum_v - (double)M * (double)mult) > 1e-6) {
        free(v0); free(v1);
        return -1; /* overlap error */
    }

    double *ind = (double *)malloc((size_t)N * sizeof(double));
    double *d0 = (double *)calloc((size_t)N, sizeof(double));
    double *d1 = (double *)malloc((size_t)N * sizeof(double));
    memcpy(ind, v0, (size_t)N * sizeof(double));

    inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        int real_ax = n - 1 - ax;
        double s = s_vec[real_ax];
        int is_act = (real_ax < k_act) ? 1 : 0;
        int q_inner = inner_sz * q;
        int n_outer = N / q_inner;
        #pragma omp parallel for if(N >= 823543 && n_outer >= 8) num_threads(n_threads) schedule(static)
        for (int o = 0; o < n_outer; o++) {
            size_t base = (size_t)o * (size_t)q_inner;
            for (int c = 0; c < q; c++) {
                int cm = (c == 0) ? (q - 1) : (c - 1);
                int cp = (c == q - 1) ? 0 : (c + 1);
                size_t bo = base + (size_t)c * (size_t)inner_sz;
                size_t bm = base + (size_t)cm * (size_t)inner_sz;
                size_t bp = base + (size_t)cp * (size_t)inner_sz;
                if (is_act) {
                    for (int r = 0; r < inner_sz; r++) {
                        double av = v0[bm + r] + v0[bp + r];
                        double ad = d0[bm + r] + d0[bp + r];
                        v1[bo + r] = v0[bo + r] + s * av;
                        d1[bo + r] = d0[bo + r] + s * (ad + av);
                    }
                } else {
                    for (int r = 0; r < inner_sz; r++) {
                        v1[bo + r] = v0[bo + r] + s * (v0[bm + r] + v0[bp + r]);
                        d1[bo + r] = d0[bo + r] + s * (d0[bm + r] + d0[bp + r]);
                    }
                }
            }
        }
        double *t;
        t = v0; v0 = v1; v1 = t;
        t = d0; d0 = d1; d1 = t;
        inner_sz = q_inner;
    }

    double E = 0.0, dsum = 0.0;
    for (int i = 0; i < N; i++) {
        if (ind[i] > 0.5) {
            E += v0[i];
            dsum += d0[i];
        }
    }
    double sz = (double)M * (double)mult;
    double psi = (sz * sz) / E;
    double gain = psi / (double)M;
    double bar_mu = (k_act > 0 && E > 0.0) ? (dsum / ((double)k_act * E)) : 0.0;
    out_6[0] = sz;
    out_6[1] = E;
    out_6[2] = psi;
    out_6[3] = gain;
    out_6[4] = log(gain) / (double)n;
    out_6[5] = bar_mu;
    free(v0); free(v1); free(ind); free(d0); free(d1);
    return 0;
}

/* Exact zero-matmul radix-7 DFT of real array x[N] (N = 7^n) into (re, im),
   returning exact energy split of (I + T_right) vs I into:
     - DC (xi = 0)
     - B_0 \ {0} (all xi_j in {0, 1, 6})
     - active-neg (any active xi_j in {3, 4} where lambda_{s0}(xi_j) < 0)
     - mixed-other (all remaining nonzero modes). */
void fourier_split_c7(
    int n, int N, const double *s_vec, int k_act,
    const uint8_t *in_I, int M, const uint8_t *shift_flags,
    int n_threads, double *out_10
) {
    double *re0 = (double *)malloc((size_t)N * sizeof(double));
    double *im0 = (double *)calloc((size_t)N, sizeof(double));
    double *re1 = (double *)malloc((size_t)N * sizeof(double));
    double *im1 = (double *)malloc((size_t)N * sizeof(double));

    for (int i = 0; i < N; i++) re0[i] = in_I[i] ? 1.0 : 0.0;

    /* Precompute 7x7 DFT cos/sin tables (pure scalar) */
    double C7[7][7], S7[7][7];
    for (int k = 0; k < 7; k++) {
        for (int j = 0; j < 7; j++) {
            double ang = -2.0 * 3.14159265358979323846 * (double)(k * j) / 7.0;
            C7[k][j] = cos(ang);
            S7[k][j] = sin(ang);
        }
    }

    int inner_sz = 1;
    for (int ax = 0; ax < n; ax++) {
        int q_inner = inner_sz * 7;
        int n_outer = N / q_inner;
        #pragma omp parallel for if(N >= 823543 && n_outer >= 8) num_threads(n_threads) schedule(static)
        for (int o = 0; o < n_outer; o++) {
            size_t base = (size_t)o * (size_t)q_inner;
            for (int r = 0; r < inner_sz; r++) {
                double vr[7], vi[7];
                for (int j = 0; j < 7; j++) {
                    size_t idx = base + (size_t)j * (size_t)inner_sz + (size_t)r;
                    vr[j] = re0[idx];
                    vi[j] = im0[idx];
                }
                for (int k = 0; k < 7; k++) {
                    double sr = 0.0, si = 0.0;
                    for (int j = 0; j < 7; j++) {
                        sr += vr[j] * C7[k][j] - vi[j] * S7[k][j];
                        si += vr[j] * S7[k][j] + vi[j] * C7[k][j];
                    }
                    size_t idx = base + (size_t)k * (size_t)inner_sz + (size_t)r;
                    re1[idx] = sr;
                    im1[idx] = si;
                }
            }
        }
        double *t;
        t = re0; re0 = re1; re1 = t;
        t = im0; im0 = im1; im1 = t;
        inner_sz = q_inner;
    }

    /* Precompute 1D eigenvalues lambda_s(k) and shift damping |1 + e^{-i 2pi k/7}|^2 / 4 */
    double lam_ax[8][7];
    double damp_ax[8][7];
    for (int ax = 0; ax < n; ax++) {
        for (int k = 0; k < 7; k++) {
            lam_ax[ax][k] = 1.0 + 2.0 * s_vec[ax] * cos(2.0 * 3.14159265358979323846 * (double)k / 7.0);
            damp_ax[ax][k] = shift_flags[ax] ? (0.5 * (1.0 + cos(2.0 * 3.14159265358979323846 * (double)k / 7.0))) : 1.0;
        }
    }

    /* Normalized Parseval: E(I)/M^2 = (1 / (N * M^2)) sum_xi (prod lam_ax) |f_hat(xi)|^2;
       E(I+T)/|I+T|^2 replaces lam_ax by lam_ax * damp_ax! */
    double e_I_dc = 0.0, e_I_b0 = 0.0, e_I_aneg = 0.0, e_I_oth = 0.0;
    double e_T_dc = 0.0, e_T_b0 = 0.0, e_T_aneg = 0.0, e_T_oth = 0.0;

    for (int idx = 0; idx < N; idx++) {
        int x = idx;
        double lw = 1.0, dw = 1.0;
        int is_zero = 1, is_b0 = 1, has_aneg = 0;
        for (int ax = n - 1; ax >= 0; ax--) {
            int xi = x % 7;
            x /= 7;
            if (xi != 0) is_zero = 0;
            if (xi != 0 && xi != 1 && xi != 6) is_b0 = 0;
            if (ax < k_act && (xi == 3 || xi == 4)) has_aneg = 1;
            lw *= lam_ax[ax][xi];
            dw *= damp_ax[ax][xi];
        }
        double p2 = re0[idx] * re0[idx] + im0[idx] * im0[idx];
        double cI = lw * p2;
        double cT = lw * dw * p2;
        if (is_zero) {
            e_I_dc += cI; e_T_dc += cT;
        } else if (is_b0) {
            e_I_b0 += cI; e_T_b0 += cT;
        } else if (has_aneg) {
            e_I_aneg += cI; e_T_aneg += cT;
        } else {
            e_I_oth += cI; e_T_oth += cT;
        }
    }
    double norm = 1.0 / ((double)N * (double)M * (double)M);
    out_10[0] = e_I_dc * norm;
    out_10[1] = e_I_b0 * norm;
    out_10[2] = e_I_aneg * norm;
    out_10[3] = e_I_oth * norm;
    out_10[4] = e_T_dc * norm;
    out_10[5] = e_T_b0 * norm;
    out_10[6] = e_T_aneg * norm;
    out_10[7] = e_T_oth * norm;
    out_10[8] = (e_I_dc + e_I_b0 + e_I_aneg + e_I_oth) * norm;
    out_10[9] = (e_T_dc + e_T_b0 + e_T_aneg + e_T_oth) * norm;
    free(re0); free(im0); free(re1); free(im1);
}
"""


def build_c_lib() -> ctypes.CDLL:
    c_path = HERE / "_m52b_tmp.c"
    so_path = HERE / "_m52b_tmp.so"
    c_path.write_text(C_M52B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-fopenmp", "-march=native", "-shared", "-fPIC",
         str(c_path), "-o", str(so_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    dp = ctypes.POINTER(ctypes.c_double)
    u8p = ctypes.POINTER(ctypes.c_uint8)
    lib.eval_inflation_c99.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int,
        u8p, ctypes.c_int, u8p, ctypes.c_int, dp,
    ]
    lib.eval_inflation_c99.restype = ctypes.c_int
    lib.fourier_split_c7.argtypes = [
        ctypes.c_int, ctypes.c_int, dp, ctypes.c_int,
        u8p, ctypes.c_int, u8p, ctypes.c_int, dp,
    ]
    lib.fourier_split_c7.restype = None
    return lib


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    return [
        tuple(int(x) for x in s.split())
        for line in path.read_text(encoding="utf-8").splitlines()
        if (s := line.strip()) and not s.startswith("#")
    ]


def verify_strong_is(q: int, d: int, pts: list[tuple[int, ...]]) -> None:
    assert len(pts) == len(set(pts))
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            if all(((pi[k] - pj[k]) % q) in (0, 1, q - 1) for k in range(d)):
                raise AssertionError(f"Edge in C_{q}^{d}: {pi} -- {pj}")


def check_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    return sum(
        1 for sh in itertools.product(range(q), repeat=d)
        if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts)
    )


def pts_to_mask(q: int, d: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    mk = np.zeros(q ** d, dtype=np.uint8)
    for pt in pts:
        idx = 0
        for x in pt:
            idx = idx * q + x
        mk[idx] = 1
    return mk


def eval_inf(lib, q, n, mk, M, s0, k, u1_val, shift_flags, n_threads) -> dict:
    N = q ** n
    sv = np.array([s0 if j < k else u1_val for j in range(n)], dtype=np.float64)
    sf = np.array(shift_flags, dtype=np.uint8)
    out6 = np.zeros(6, dtype=np.float64)
    rc = lib.eval_inflation_c99(
        q, n, N, sv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), k,
        mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M,
        sf.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        1 if N < 823543 else n_threads,
        out6.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    assert rc == 0, f"Overlap error in C_{q}^{n} shift={shift_flags}"
    return {
        "s0": s0, "k": k, "shift": "".join(str(x) for x in shift_flags),
        "sz": int(round(out6[0])), "E": float(out6[1]), "psi": float(out6[2]),
        "gain": float(out6[3]), "log_gain_per_dim": float(out6[4]), "bar_mu": float(out6[5]),
    }


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    print(f"[HW] n_threads={n_threads}", flush=True)
    lib = build_c_lib()

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))

    # C_5 exact + defect controls
    i5 = [(u, (2 * u) % 5) for u in range(5)]
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
             for u in range(5) for v in range(5)]
    i3_ch = [(u1, (2 * u1) % 5, u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
              u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5)
             for u1 in range(5) for u2 in range(5) for u3 in range(5)]
    p_kf = check_periods(5, 4, kf_ch)
    p_i3 = check_periods(5, 6, i3_ch)
    assert p_kf == 1 and p_i3 == 1
    c5_d3 = [p + (0,) for p in i5] + [p + (2,) for p in i5]
    c5_d5 = [p + (0,) for p in kf_ch] + [p + (2,) for p in kf_ch]

    print("=== 52-B0: C_5 Exact & Defect Controls ===", flush=True)
    controls = {}
    for name, d, pts, is_exact in [
        ("C5^2_I5", 2, i5, True),
        ("C5^4_KFch_p1", 4, kf_ch, True),
        ("C5^6_I3ch_p1", 6, i3_ch, True),
        ("C5^3_I10_defect", 3, c5_d3, False),
        ("C5^5_KFchx2_defect", 5, c5_d5, False),
    ]:
        mk = pts_to_mask(5, d, pts)
        M = len(pts)
        rows = []
        for s0 in (u1_5, 0.70, 1.00):
            for k in (0, 1, d // 2, d):
                # T_right, T_all, e_1, e_n
                cands = [
                    [0] * k + [1] * (d - k),
                    [1] * d,
                    [1] + [0] * (d - 1),
                    [0] * (d - 1) + [1],
                ]
                seen = set()
                for sf in cands:
                    key = tuple(sf)
                    if key in seen:
                        continue
                    seen.add(key)
                    rec = eval_inf(lib, 5, d, mk, M, s0, k, u1_5, sf, n_threads)
                    rows.append(rec)
                    if is_exact:
                        assert rec["gain"] <= 1.0 + 1e-11, f"C_5 exact control violated: {name} {rec}"
        max_g = max(r["gain"] for r in rows)
        controls[name] = {"max_gain": max_g, "rows": rows}
        print(f"  CTRL {name}: max_gain={max_g:.6f} (exact_ok={is_exact and max_g <= 1.0 + 1e-11})", flush=True)

    # Load C_7^{1..8}
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                adj2[u] |= (1 << v)
    i7_2: list[tuple[int, ...]] = []
    def dfs10(us, forb, cur):
        if len(cur) == 10:
            i7_2.extend(cur); return True
        if len(cur) + (49 - us) < 10:
            return False
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                if dfs10(u + 1, forb | adj2[u] | (1 << u), cur + [(u // 7, u % 7)]):
                    return True
        return False
    assert dfs10(0, 0, [])
    i7 = {
        1: [(0,), (2,), (4,)],
        2: i7_2,
        3: load_txt_pts(HERE / "seed_C7_d3_M33.txt"),
        4: load_txt_pts(HERE / "d4_M108.txt"),
        5: load_txt_pts(HERE / "d5_M367.txt"),
        6: [tuple(int(x) for x in p) for p in json.loads((HERE / "d6_M1120.json").read_text())["points"]],
        7: load_txt_pts(HERE / "d7_M3686.txt"),
        8: load_txt_pts(HERE / "d8_M12143.txt"),
    }
    for d in range(1, 8):
        verify_strong_is(7, d, i7[d])

    # Sweep C_7^{1..8}
    print("\n=== 52-B1: C_7^{1..8} Multi-Shift Binary Inflation I + T ===", flush=True)
    c7_results = {}
    best_per_dim = {}
    s0_grid = [u1_7, 0.560, 0.570, 0.580, 0.600, 0.650, 1.000]
    for n in range(1, 9):
        mk = pts_to_mask(7, n, i7[n])
        M = len(i7[n])
        ks = list(range(n + 1)) if n <= 6 else sorted({0, 1, n // 2, n})
        rows = []
        b_s58_half = None
        b_u1_all = None
        for s0 in s0_grid:
            for k in ks:
                # Test T_right, T_all, e_1, e_n, plus for n<=6 all (m_act, r_right) prefixes
                cands = [
                    [0] * k + [1] * (n - k),
                    [1] * n,
                    [1] + [0] * (n - 1),
                    [0] * (n - 1) + [1],
                ]
                if n <= 6 and s0 in (u1_7, 0.580, 0.600, 1.000):
                    for m_act in range(k + 1):
                        for r_right in range(n - k + 1):
                            if m_act + r_right > 0:
                                cands.append([1] * m_act + [0] * (k - m_act) + [1] * r_right + [0] * (n - k - r_right))
                seen = set()
                for sf in cands:
                    key = tuple(sf)
                    if key in seen or sum(sf) == 0:
                        continue
                    seen.add(key)
                    rec = eval_inf(lib, 7, n, mk, M, s0, k, u1_7, sf, n_threads)
                    rows.append(rec)
                    if abs(s0 - 0.580) < 1e-9 and k == n // 2:
                        if b_s58_half is None or rec["gain"] > b_s58_half["gain"]:
                            b_s58_half = rec
                    if abs(s0 - u1_7) < 1e-9 and k == 0:
                        if b_u1_all is None or rec["gain"] > b_u1_all["gain"]:
                            b_u1_all = rec
        # Keep top summary + all T_right / T_all rows so JSON stays compact
        compact_rows = [
            r for r in rows
            if r["shift"] == ("1" * n)
            or r["shift"] == ("0" * r["k"] + "1" * (n - r["k"]))
            or r["shift"] in ("1" + "0" * (n - 1), "0" * (n - 1) + "1")
        ]
        c7_results[f"C7^{n}"] = {
            "M": M,
            "best_u1_all": b_u1_all,
            "best_s058_half": b_s58_half,
            "rows": compact_rows,
        }
        best_per_dim[f"C7^{n}"] = {
            "u1_gain": b_u1_all["gain"] if b_u1_all else None,
            "u1_shift": b_u1_all["shift"] if b_u1_all else None,
            "s058_half_gain": b_s58_half["gain"] if b_s58_half else None,
            "s058_half_shift": b_s58_half["shift"] if b_s58_half else None,
            "s058_half_mu": b_s58_half["bar_mu"] if b_s58_half else None,
        }
        print(
            f"  INF C7^{n} (M={M:5d}): u1 best gain={b_u1_all['gain']:.5f} (T={b_u1_all['shift']}, ln/n={b_u1_all['log_gain_per_dim']:.5f}) | "
            f"0.58^{n//2} best gain={b_s58_half['gain']:.5f} (T={b_s58_half['shift']}, mu={b_s58_half['bar_mu']:.4f})",
            flush=True,
        )

    # Exact Fourier energy decomposition of I + T_right vs I on C_7^{2..7} at s_0=0.580, k=n//2 and s_0=u_1, k=0
    print("\n=== 52-B2: Exact Radix-7 Fourier Decomposition of I + T_right vs I ===", flush=True)
    fourier_decomp = {}
    for n in range(2, 8):
        mk = pts_to_mask(7, n, i7[n])
        M = len(i7[n])
        N = 7 ** n
        entry = {}
        for tag, s0, k, sf in [
            ("u1_all", u1_7, 0, [1] * n),
            ("s058_half_Tright", 0.580, n // 2, [0] * (n // 2) + [1] * (n - n // 2)),
            ("s058_half_Tall", 0.580, n // 2, [1] * n),
        ]:
            sv = np.array([s0 if j < k else u1_7 for j in range(n)], dtype=np.float64)
            sfa = np.array(sf, dtype=np.uint8)
            out10 = np.zeros(10, dtype=np.float64)
            lib.fourier_split_c7(
                n, N, sv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), k,
                mk.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), M,
                sfa.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                1 if N < 823543 else n_threads,
                out10.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            )
            entry[tag] = {
                "I_dc": float(out10[0]), "I_b0": float(out10[1]), "I_aneg": float(out10[2]), "I_oth": float(out10[3]),
                "T_dc": float(out10[4]), "T_b0": float(out10[5]), "T_aneg": float(out10[6]), "T_oth": float(out10[7]),
                "I_tot": float(out10[8]), "T_tot": float(out10[9]),
                "gain_from_dft": float(out10[8] / out10[9]),
                "dB0": float(out10[5] - out10[1]),
                "daneg": float(out10[6] - out10[2]),
                "doth": float(out10[7] - out10[3]),
            }
        fourier_decomp[f"C7^{n}"] = entry
        h = entry["s058_half_Tright"]
        print(
            f"  DFT C7^{n} (0.58^{n//2} T_right): gain={h['gain_from_dft']:.5f} "
            f"dB0={h['dB0']:+.5e} daneg={h['daneg']:+.5e} doth={h['doth']:+.5e}",
            flush=True,
        )

    for fn in ("_m52b_tmp.c", "_m52b_tmp.so"):
        p = HERE / fn
        if p.exists():
            p.unlink()

    out = {
        "move": "52-B",
        "ast_check": ast_info,
        "threads": n_threads,
        "total_elapsed_s": time.time() - t0,
        "periods_verified": {"KF_chiral": p_kf, "I3_chiral": p_i3},
        "controls": controls,
        "c7_inflation": c7_results,
        "best_per_dim": best_per_dim,
        "fourier_decomp": fourier_decomp,
        "status": "PASS",
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] Saved {OUT_PATH.name} in {out['total_elapsed_s']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
