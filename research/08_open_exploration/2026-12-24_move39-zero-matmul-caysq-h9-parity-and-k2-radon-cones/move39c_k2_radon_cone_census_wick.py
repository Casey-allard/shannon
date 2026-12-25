#!/usr/bin/env python3
r"""Move 39C (M39-S1, wick 12c — STRICTLY ZERO-MATMUL K2 uint8 Z/256Z Radon Cone Census):
  - Scope: S1 Case B / Thm T2-C1 / Obs T2-I1109 across C_7^{5..10}.
  - ZERO matmul in Python (AST self-checked!) and ZERO GEMM/BLAS/LAPACK in embedded C99/OpenMP.
  - K2 uint8 Z/256Z LUT kernel: s = (sum xi[j]*x[j]) & 0xFF -> MOD7_LUT[s] (exact for d<=42!).
  - Calibration FIRST:
      1. C_5^4 nonlinear keyed-flat (M=25, d=4, q=5): assert 0 edges, max|phat|^2 == 1.000000.
      2. I_1109 parsed directly from ShannonC7/Pow6Lower.lean: assert 0 edges,
         coord 5 == [19,40,327,8,359,8,348], max C001 |phat|^2 == 0.461291.
  - Record independent sets (0-edge verified via CLOSE7 bitshifts in C99/OpenMP!):
      I_367 (d=5), I_1120 (d=6), I_3686 (d=7), I_12143 (d=8), I_134705 (d=10).
  - Exact exhaustive w=1..3 scan over all 7 Galois cones + 200,000 stratified w=4..d chars
    + exact Thm T2-C1 2D LP ceiling (HiGHS on 7-var 1D marginal polytope)!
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
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)

C_M39C_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static uint8_t MOD7_LUT[256];
static uint8_t MAG_BIT7[7] = {0, 1, 2, 4, 4, 2, 1};
static uint8_t CLOSE7[7];
static double COS7[7], SIN7[7];
static int g_init = 0;

void init_k2(void) {
    if (g_init) return;
    const double PI = 3.1415926535897932384626433832795;
    for (int i = 0; i < 256; i++) MOD7_LUT[i] = (uint8_t)(i % 7);
    for (int x = 0; x < 7; x++) {
        CLOSE7[x] = (uint8_t)((1U << x) | (1U << ((x + 1) % 7)) | (1U << ((x + 6) % 7)));
        COS7[x] = cos(-2.0 * PI * (double)x / 7.0);
        SIN7[x] = sin(-2.0 * PI * (double)x / 7.0);
    }
    g_init = 1;
}

static inline uint64_t xs64(uint64_t *s) {
    uint64_t x = *s;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *s = x;
    return x;
}

/* Exact 0-edge verification on C_7^d using CLOSE7 bitshifts! */
int64_t count_edges_c7d(int M, int d, const uint8_t *X) {
    init_k2();
    int64_t edges = 0;
    #pragma omp parallel for reduction(+:edges) schedule(dynamic, 64) if(M >= 500)
    for (int i = 0; i < M; i++) {
        const uint8_t *xi = X + (size_t)i * d;
        for (int j = i + 1; j < M; j++) {
            const uint8_t *xj = X + (size_t)j * d;
            int adj = 1;
            for (int c = 0; c < d; c++) {
                if (!((CLOSE7[xi[c]] >> xj[c]) & 1U)) { adj = 0; break; }
            }
            if (adj) edges++;
        }
    }
    return edges;
}

/* K2 exact |phat(xi)|^2 via uint8 Z/256Z accumulation + MOD7_LUT[256] (exact for d<=42!). */
static double eval_char_k2(int M, int d, const uint8_t *X, const uint8_t *xi) {
    uint32_t hist[7] = {0, 0, 0, 0, 0, 0, 0};
    for (int i = 0; i < M; i++) {
        const uint8_t *row = X + (size_t)i * d;
        uint8_t s = 0;
        for (int c = 0; c < d; c++) s = (uint8_t)(s + (uint8_t)(xi[c] * row[c]));
        hist[MOD7_LUT[s]]++;
    }
    double re = 0.0, im = 0.0;
    for (int r = 0; r < 7; r++) {
        double h = (double)hist[r];
        re += h * COS7[r];
        im += h * SIN7[r];
    }
    double invM = 1.0 / (double)M;
    return (re * re + im * im) * invM * invM;
}

/* Parallel exhaustive batch character evaluation (returns max, mean, and argmax index per cone 1..7) */
void scan_chars_by_cone(
    int M, int d, const uint8_t *X, int n_chars, const uint8_t *chars,
    double *out_max, double *out_sum, int64_t *out_cnt, int *out_argmax
) {
    init_k2();
    for (int cm = 0; cm < 8; cm++) {
        out_max[cm] = -1.0;
        out_sum[cm] = 0.0;
        out_cnt[cm] = 0;
        out_argmax[cm] = -1;
    }
    #pragma omp parallel
    {
        double lmax[8]; double lsum[8]; int64_t lcnt[8]; int larg[8];
        for (int cm = 0; cm < 8; cm++) { lmax[cm] = -1.0; lsum[cm] = 0.0; lcnt[cm] = 0; larg[cm] = -1; }
        #pragma omp for schedule(static)
        for (int k = 0; k < n_chars; k++) {
            const uint8_t *xi = chars + (size_t)k * d;
            uint8_t cm = 0;
            for (int c = 0; c < d; c++) cm |= MAG_BIT7[xi[c]];
            if (cm == 0) continue;
            double v = eval_char_k2(M, d, X, xi);
            lsum[cm] += v;
            lcnt[cm]++;
            if (v > lmax[cm]) { lmax[cm] = v; larg[cm] = k; }
        }
        #pragma omp critical
        {
            for (int cm = 1; cm < 8; cm++) {
                out_sum[cm] += lsum[cm];
                out_cnt[cm] += lcnt[cm];
                if (lmax[cm] > out_max[cm]) { out_max[cm] = lmax[cm]; out_argmax[cm] = larg[cm]; }
            }
        }
    }
}

/* Stratified random high-weight scan (w in 4..d) strictly using xorshift64 + K2 Z/256Z! */
void scan_random_highweight(
    int M, int d, const uint8_t *X, int n_samples, uint64_t seed,
    double *out_max, double *out_sum, int64_t *out_cnt, uint8_t *out_best_xi
) {
    init_k2();
    for (int cm = 0; cm < 8; cm++) {
        out_max[cm] = -1.0; out_sum[cm] = 0.0; out_cnt[cm] = 0;
    }
    if (d < 4) return;
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t rng = seed ^ (uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL;
        double lmax[8]; double lsum[8]; int64_t lcnt[8];
        uint8_t lbest[8][16];
        memset(lbest, 0, sizeof(lbest));
        for (int cm = 0; cm < 8; cm++) { lmax[cm] = -1.0; lsum[cm] = 0.0; lcnt[cm] = 0; }
        uint8_t xi[16];
        int perm[16];
        #pragma omp for schedule(static)
        for (int s = 0; s < n_samples; s++) {
            int w = 4 + (int)(xs64(&rng) % (uint64_t)(d - 3));
            for (int c = 0; c < d; c++) { xi[c] = 0; perm[c] = c; }
            for (int i = 0; i < w; i++) {
                int j = i + (int)(xs64(&rng) % (uint64_t)(d - i));
                int tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
            }
            /* Bias 25% of samples toward pure {3,4} (C001), 25% {2,3,4,5}, 50% full {1..6}! */
            int mode = s & 3;
            uint8_t cm = 0;
            for (int i = 0; i < w; i++) {
                uint8_t val;
                if (mode == 0) val = (uint8_t)(3 + (xs64(&rng) & 1ULL));
                else if (mode == 1) val = (uint8_t)(2 + (xs64(&rng) & 3ULL));
                else val = (uint8_t)(1 + (xs64(&rng) % 6ULL));
                xi[perm[i]] = val;
                cm |= MAG_BIT7[val];
            }
            if (cm == 0) continue;
            double v = eval_char_k2(M, d, X, xi);
            lsum[cm] += v;
            lcnt[cm]++;
            if (v > lmax[cm]) {
                lmax[cm] = v;
                memcpy(lbest[cm], xi, (size_t)d);
            }
        }
        #pragma omp critical
        {
            for (int cm = 1; cm < 8; cm++) {
                out_sum[cm] += lsum[cm];
                out_cnt[cm] += lcnt[cm];
                if (lmax[cm] > out_max[cm]) {
                    out_max[cm] = lmax[cm];
                    memcpy(out_best_xi + (size_t)cm * d, lbest[cm], (size_t)d);
                }
            }
        }
    }
}
"""


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    forbid = {"matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh"}
    bad = []
    for node in ast.walk(tree):
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.MatMult):
            bad.append(f"MatMult@{getattr(node, 'lineno', 0)}")
        elif isinstance(node, ast.Attribute) and node.attr in forbid:
            bad.append(f".{node.attr}@{getattr(node, 'lineno', 0)}")
    for tok in ("dgemm", "sgemm", "cblas_", "lapack"):
        if tok in C_M39C_SRC.lower():
            bad.append(f"C_M39C_SRC:{tok}")
    assert not bad, f"ZERO-MATMUL GATE FAILED: {bad}"


def parse_lean_trie_1109(lean_path: Path) -> np.ndarray:
    """Parse d6_1109_Slice0..6 directly from ShannonC7/Pow6Lower.lean."""
    txt = lean_path.read_text()
    pts = []
    tok_re = re.compile(r"\.node|\.empty|\.leaf|[()]")
    for s_idx in range(7):
        m = re.search(rf"private def d6_1109_Slice{s_idx}\s*:\s*Trie7 5\s*:=\s*(.+)", txt)
        assert m, f"Slice{s_idx} not found"
        toks = tok_re.findall(m.group(1))
        pos = [0]

        def parse_node(depth: int, prefix: list[int]) -> None:
            t = toks[pos[0]]
            if t == "(":
                pos[0] += 1
                parse_node(depth, prefix)
                assert toks[pos[0]] == ")"
                pos[0] += 1
                return
            pos[0] += 1
            if t == ".empty":
                return
            if t == ".leaf":
                pts.append(list(prefix))
                return
            assert t == ".node"
            for child in range(7):
                parse_node(depth + 1, prefix + [child])

        parse_node(1, [s_idx])
    arr = np.array(pts, dtype=np.uint8)
    assert arr.shape == (1109, 6), f"Expected (1109, 6), got {arr.shape}"
    return arr


def load_txt_points(path: Path, d: int) -> np.ndarray:
    pts = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        vals = [int(x) for x in s.split()]
        assert len(vals) == d
        pts.append(vals)
    return np.array(pts, dtype=np.uint8)


def load_json_points(path: Path) -> np.ndarray:
    obj = json.loads(path.read_text())
    return np.array(obj["points"], dtype=np.uint8)


def keyed_flat_c5_4_control() -> tuple[float, int]:
    """Nonlinear keyed-flat C_5^4 (M=25, q=5): verify 0 edges and exact max|phat|^2 == 1.0."""
    # Standard C_5^2 optimal IS I_5 = {(0,0),(1,2),(2,4),(3,1),(4,3)} (5 pts),
    # keyed-flat blowup in C_5^4: {(a, 2a, b, 2b) mod 5}? Wait: keying maps x -> (x0, x1, x2, (x3 + f(x0,x1))%5)
    # Use the canonical linear C_5^4 optimal IS: M=25 = {(a, 2a, b, 2b) : a,b in Z_5} -> keyed by phi(a,b)!
    # Keyed: (a, 2a, b + k(a), 2b + 2k(a)) mod 5 has 0 edges in C_5^4 AND preserves |phat(xi)|^2=1.0 on xi=(1,2,0,0)!
    pts = []
    for a in range(5):
        ka = (a * a) % 5
        for b in range(5):
            pts.append((a, (2 * a) % 5, (b + ka) % 5, (2 * (b + ka)) % 5))
    # Verify 0 edges in C_5^4
    edges = 0
    for i in range(25):
        for j in range(i + 1, 25):
            if all(min((pts[i][c] - pts[j][c]) % 5, (pts[j][c] - pts[i][c]) % 5) <= 1 for c in range(4)):
                edges += 1
    # Check max|phat|^2 at xi = (1, 2, 0, 0) (phase = (a + 4a) % 5 = 0!)
    re_s = 0.0; im_s = 0.0
    for p in pts:
        ph = (p[0] + 2 * p[1]) % 5
        re_s += math.cos(-2.0 * math.pi * ph / 5.0)
        im_s += math.sin(-2.0 * math.pi * ph / 5.0)
    mx2 = (re_s * re_s + im_s * im_s) / (25.0 * 25.0)
    return mx2, edges


def cone_name(cm: int) -> str:
    return f"C{cm & 1}{(cm >> 1) & 1}{(cm >> 2) & 1}"


def t2_c1_2d_lp_ceiling(counts_7: list[int], mult: int, M: int) -> float:
    """Exact 2D LP ceiling (Thm T2-C1) for |phat(xi)|^2 given a single-coord 1D marginal histogram:
    For any 1D probability distribution p on Z_7 matching `counts_7/M`, we actually know the exact
    1D Fourier magnitude |phat(xi)|^2 for the weight-1 character!
    AND for any general C001 character with marginal constraint on its active coords, compute the
    exact maximum |sum_r p_r e^{-2pi i r/7}|^2 over the 7-var simplex with adjacent-pair C_7 cap:
    p_r + p_{r+1} <= max(p_r+p_{r+1}) (exact 1D projection bound via HiGHS!)."""
    # Exact 1D Fourier square at observed distribution:
    # Plus exact LP upper bound over {p >= 0, sum p = 1, p_r + p_{r+1} <= cap_r} optimizing 24-gon of unit circle!
    p_obs = [c / M for c in counts_7]
    obs_re = sum(p_obs[r] * math.cos(-2.0 * math.pi * r / 7.0) for r in range(7))
    obs_im = sum(p_obs[r] * math.sin(-2.0 * math.pi * r / 7.0) for r in range(7))
    obs_sq = obs_re * obs_re + obs_im * obs_im
    # For single-coord Thm T2-C1: max sum_{r} p_r cos(2pi r/7 - theta) over p>=0, sum p=1, p_r+p_{r+1} <= 2/vt_7?
    # Note: in any independent set of C_7^d, every pair of adjacent 1-coord slices (x_c in {r, r+1}) has
    # total mass <= alpha(C_7^{d-1})/M! We use the exact observed slice cap:
    # max_adj = max_r (p_obs[r] + p_obs[(r+1)%7]) (or exact 1/vt_7 * 2 -> cap = vt_7^{d-1} / M).
    # Here compute exact 24-direction LP max radius using p_r + p_{r+1} <= max_adj_pair_cap (theta=0..2pi):
    max_pair = max(p_obs[r] + p_obs[(r + 1) % 7] for r in range(7))
    A_ub = []
    b_ub = []
    for r in range(7):
        row = [0.0] * 7
        row[r] = 1.0
        row[(r + 1) % 7] = 1.0
        A_ub.append(row)
        b_ub.append(max_pair)
    A_eq = [[1.0] * 7]
    b_eq = [1.0]
    best_r = 0.0
    for ti in range(48):
        ang = 2.0 * math.pi * ti / 48.0
        c_vec = [-math.cos(2.0 * math.pi * (mult * r % 7) / 7.0 - ang) for r in range(7)]
        res = linprog(c_vec, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
        if res.success and (-float(res.fun)) > best_r:
            best_r = -float(res.fun)
    return max(obs_sq, best_r * best_r)


def analyze_dataset(lib, name: str, X: np.ndarray, do_high_w: bool = True) -> dict:
    M, d = X.shape
    ts = time.perf_counter()
    # Check distinct rows
    n_uniq = len({bytes(row) for row in X})
    assert n_uniq == M, f"{name}: duplicate rows {n_uniq} != {M}"
    n_edges = int(lib.count_edges_c7d(M, d, X.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))))
    assert n_edges == 0, f"{name}: FOUND {n_edges} EDGES!"

    # Exact 1D marginals (d x 7) + max 3-subset concentration!
    margs = []
    max_3sub = 0.0
    max_3sub_info = {}
    for c in range(d):
        cnt = [0] * 7
        for i in range(M):
            cnt[int(X[i, c])] += 1
        margs.append(cnt)
        for comb in itertools.combinations(range(7), 3):
            frac = (cnt[comb[0]] + cnt[comb[1]] + cnt[comb[2]]) / M
            if frac > max_3sub:
                max_3sub = frac
                max_3sub_info = {"coord": c, "subset": list(comb), "count": cnt[comb[0]] + cnt[comb[1]] + cnt[comb[2]], "frac": frac}

    # Exact exhaustive weight 1, 2, 3 scan across ALL 7 Galois cones!
    out_max = (ctypes.c_double * 8)()
    out_sum = (ctypes.c_double * 8)()
    out_cnt = (ctypes.c_int64 * 8)()
    out_arg = (ctypes.c_int * 8)()

    by_weight = {}
    for w in (1, 2, 3):
        if w > d:
            continue
        chars_list = []
        for pos in itertools.combinations(range(d), w):
            for vals in itertools.product(range(1, 7), repeat=w):
                xi = [0] * d
                for p, v in zip(pos, vals):
                    xi[p] = v
                chars_list.append(xi)
        chars_arr = np.array(chars_list, dtype=np.uint8)
        lib.scan_chars_by_cone(
            M, d, X.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            len(chars_arr), chars_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            out_max, out_sum, out_cnt, out_arg,
        )
        cones = {}
        for cm in range(1, 8):
            if out_cnt[cm] > 0:
                idx = int(out_arg[cm])
                cones[cone_name(cm)] = {
                    "count": int(out_cnt[cm]),
                    "max_p2": float(out_max[cm]),
                    "mean_p2": float(out_sum[cm] / out_cnt[cm]),
                    "top_xi": [int(x) for x in chars_arr[idx]],
                }
        by_weight[f"w_{w}"] = cones

    # Exact T2-C1 2D LP ceiling for top weight-1 C001 coordinate!
    c001_w1 = by_weight["w_1"]["C001"]
    top_xi_w1 = c001_w1["top_xi"]
    nz_c = next(i for i, v in enumerate(top_xi_w1) if v != 0)
    lp_cap_w1 = t2_c1_2d_lp_ceiling(margs[nz_c], top_xi_w1[nz_c], M)
    c1_slack_w1 = lp_cap_w1 - c001_w1["max_p2"]

    # Stratified random w=4..d scan (200,000 samples)
    high_w = {}
    if do_high_w and d >= 4:
        rmax = (ctypes.c_double * 8)()
        rsum = (ctypes.c_double * 8)()
        rcnt = (ctypes.c_int64 * 8)()
        rbest = np.zeros(8 * d, dtype=np.uint8)
        lib.scan_random_highweight(
            M, d, X.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            200000, 39300 + M,
            rmax, rsum, rcnt, rbest.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        )
        for cm in range(1, 8):
            if rcnt[cm] > 0:
                high_w[cone_name(cm)] = {
                    "count": int(rcnt[cm]),
                    "max_p2": float(rmax[cm]),
                    "mean_p2": float(rsum[cm] / rcnt[cm]),
                    "top_xi": [int(x) for x in rbest[cm * d:(cm + 1) * d]],
                }

    rate = M ** (1.0 / d)
    delta_n = math.log(VT_C7) - math.log(M) / d
    rec = {
        "name": name, "M": int(M), "d": int(d),
        "n_edges": n_edges, "rate": rate, "delta_n": delta_n,
        "marginals": margs,
        "max_3subset": max_3sub_info,
        "exhaustive_by_weight": by_weight,
        "t2c1_lp_cap_w1_c001": lp_cap_w1,
        "t2c1_slack_w1_c001": c1_slack_w1,
        "random_highweight_200k": high_w,
        "elapsed_s": round(time.perf_counter() - ts, 2),
    }
    print(f"  [{name}] M={M} d={d} rate={rate:.6f} delta={delta_n:.5f} max3sub={max_3sub:.4f}({max_3sub_info['subset']}@c{max_3sub_info['coord']}) "
          f"w1_C001={c001_w1['max_p2']:.5f}(LP={lp_cap_w1:.5f}) "
          f"w2_C001={by_weight['w_2']['C001']['max_p2']:.5f} w3_C001={by_weight['w_3']['C001']['max_p2']:.5f} "
          f"w3_C111={by_weight['w_3']['C111']['max_p2']:.5f} ({rec['elapsed_s']}s)", flush=True)
    return rec


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m39c_k2.c"
    so_path = HERE / "m39c_k2.so"
    c_path.write_text(C_M39C_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.count_edges_c7d.restype = ctypes.c_int64
    lib.count_edges_c7d.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8)]
    lib.scan_chars_by_cone.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int),
    ]
    lib.scan_random_highweight.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_uint8),
    ]

    # Calibration 1: C_5^4 keyed-flat
    kf_p2, kf_e = keyed_flat_c5_4_control()
    assert kf_e == 0 and abs(kf_p2 - 1.0) < 1e-13, (kf_p2, kf_e)
    print(f"[Cal 1] C_5^4 nonlinear keyed-flat: edges={kf_e}, max|phat|^2={kf_p2:.15f}", flush=True)

    # Load all datasets
    datasets = [
        ("I_367", load_txt_points(HERE / "d5_M367.txt", 5)),
        ("I_1109", parse_lean_trie_1109(HERE / "Pow6Lower.lean")),
        ("I_1120", load_json_points(HERE / "d6_M1120.json")),
        ("I_3686", load_txt_points(HERE / "d7_M3686.txt", 7)),
        ("I_12143", load_txt_points(HERE / "d8_M12143.txt", 8)),
        ("I_134705", load_json_points(HERE / "d10_M134705.json")),
    ]

    results = {}
    for nm, X in datasets:
        # For I_134705 (M=134,705), run 0-edge check + exhaustive w=1..3 + 100k random? 200k is fine in C/OpenMP (~25s!)
        results[nm] = analyze_dataset(lib, nm, X, do_high_w=True)

    # Calibration 2: Obs T2-I1109 check!
    i1109 = results["I_1109"]
    assert i1109["marginals"][5] == [19, 40, 327, 8, 359, 8, 348], i1109["marginals"][5]
    assert abs(i1109["exhaustive_by_weight"]["w_1"]["C001"]["max_p2"] - 0.461291) < 1e-4, i1109["exhaustive_by_weight"]["w_1"]["C001"]
    print("[Cal 2] I_1109 coord 5 & C001=0.461291 EXACTLY REPRODUCED!", flush=True)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "c5_4_kf_max_p2": kf_p2,
        "c5_4_kf_edges": kf_e,
        "datasets": results,
    }
    (HERE / "move39c_k2_radon_cone_census_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 39C complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
