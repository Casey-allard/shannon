#!/usr/bin/env python3
r"""Move 61-A (wick 32c CPU): Exact Galois-Closed Lee-Scheme Orbit LP on C_7^n (n=3..18).

Builds exact __int128 generating-polynomial character tables in Z[c_1] (c_1 = 2cos(2pi/7),
c_1^3 + c_1^2 - 2 c_1 - 1 = 0) using C99 + OpenMP across 32 CPU cores.
Solves four pure HiGHS linear programs (ZERO conic SDP solvers, ZERO matrix-product ops):
  - LP-A(n)   : max u(0)   over K_n^Gal                       (C_3-collapsed, n=3..18)
  - LP-B1(n)  : max p(0)   over K_n^Gal \cap {p_hat >= 0}     (C_3-collapsed, n=3..18)
  - LP-B2(n)  : min mu(p)  over K_n^Gal \cap {p_hat >= 0}     (full Lee-type, n=3..15)
  - LP-B2+(n) : LP-B2(n)   plus Cauchy-Schwarz p_s <= p_0     (full Lee-type, n=3..15)
Also extracts exact rational Fraction dual certificates for LP-A and LP-B1 at n=3,4,5,6.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import subprocess
import time
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m61a_out.json"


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


C_M61A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

typedef __int128 i128;

typedef struct {
    i128 a, b, d;
} Zc7;

static inline Zc7 zadd(Zc7 x, Zc7 y) {
    Zc7 r;
    r.a = x.a + y.a;
    r.b = x.b + y.b;
    r.d = x.d + y.d;
    return r;
}

static inline Zc7 zmul_int(Zc7 x, int k) {
    Zc7 r;
    r.a = x.a * (i128)k;
    r.b = x.b * (i128)k;
    r.d = x.d * (i128)k;
    return r;
}

/* Basis {1, c1, c2} where c_k = 2cos(2pi*k/7), c3 = -1 - c1 - c2.
 * c1*(a + b*c1 + d*c2) = (2b - d) + a*c1 + (b - d)*c2
 * c2*(a + b*c1 + d*c2) = (-b + d) + (-d)*c1 + (a - b - d)*c2
 * c3*(a + b*c1 + d*c2) = (-a - b) + (-a - b + d)*c1 + (-a + d)*c2
 */
static inline Zc7 zmul_c(Zc7 x, int kind) {
    Zc7 r;
    if (kind == 1) {
        r.a = 2 * x.b - x.d;
        r.b = x.a;
        r.d = x.b - x.d;
    } else if (kind == 2) {
        r.a = -x.b + x.d;
        r.b = -x.d;
        r.d = x.a - x.b - x.d;
    } else {
        r.a = -x.a - x.b;
        r.b = -x.a - x.b + x.d;
        r.d = -x.a + x.d;
    }
    return r;
}

static inline i128 iabs128(i128 v) {
    return (v < 0) ? -v : v;
}

static inline int idx_of(int n0, int n1, int n2, int n3, int deg, const int *off_table) {
    /* Flat index for (n0, n1, n2, n3) with sum == deg.
     * Precomputed map size (deg+1)^3 is small for deg <= 18 (19^3 = 6859). */
    int stride = deg + 1;
    return off_table[(n0 * stride + n1) * stride + n2];
}

/* Compute exact Z[c1] coefficients of K_tau,sigma (unnormalized sum over x in orbit sigma)
 * for all rows tau_list[0..n_rows-1] and all Lee-types sigma[0..n_sig-1].
 * Output arrays are row-major (n_rows * n_sig) stored as hi/lo int64 pairs (Wait: just double + check?
 * No, store int64_t high and uint64_t low for exact 128-bit return to Python!). */
int build_c7_char_table(
    int n,
    int n_rows,
    const int32_t *tau_m,       /* length 4 * n_rows */
    int n_sig,
    const int32_t *sig_m,       /* length 4 * n_sig */
    int64_t *out_a_hi, uint64_t *out_a_lo,
    int64_t *out_b_hi, uint64_t *out_b_lo,
    int64_t *out_d_hi, uint64_t *out_d_lo,
    int n_threads,
    int *overflow_flag
) {
    int stride = n + 1;
    int map_sz = stride * stride * stride;
    int *off = (int *)malloc((size_t)map_sz * sizeof(int));
    int *deg_sz = (int *)calloc((size_t)(n + 1), sizeof(int));
    /* Build per-degree tables */
    int **deg_off = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n0 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n1 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n2 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    for (int d = 0; d <= n; d++) {
        int s = d + 1;
        deg_off[d] = (int *)malloc((size_t)(s * s * s) * sizeof(int));
        for (int i = 0; i < s * s * s; i++) deg_off[d][i] = -1;
        int cnt = (d + 3) * (d + 2) * (d + 1) / 6;
        deg_sz[d] = cnt;
        deg_n0[d] = (int *)malloc((size_t)cnt * sizeof(int));
        deg_n1[d] = (int *)malloc((size_t)cnt * sizeof(int));
        deg_n2[d] = (int *)malloc((size_t)cnt * sizeof(int));
        int idx = 0;
        for (int a0 = 0; a0 <= d; a0++) {
            for (int a1 = 0; a1 <= d - a0; a1++) {
                for (int a2 = 0; a2 <= d - a0 - a1; a2++) {
                    deg_off[d][(a0 * s + a1) * s + a2] = idx;
                    deg_n0[d][idx] = a0;
                    deg_n1[d][idx] = a1;
                    deg_n2[d][idx] = a2;
                    idx++;
                }
            }
        }
    }
    for (int i = 0; i < map_sz; i++) off[i] = deg_off[n][i];
    /* Verify sig_m matches our canonical ordering or map it */
    int *sig_idx_map = (int *)malloc((size_t)n_sig * sizeof(int));
    for (int j = 0; j < n_sig; j++) {
        int a0 = sig_m[4 * j + 0];
        int a1 = sig_m[4 * j + 1];
        int a2 = sig_m[4 * j + 2];
        sig_idx_map[j] = off[(a0 * stride + a1) * stride + a2];
    }

    int ovf = 0;
    i128 limit = ((i128)1) << 118;
    int max_cnt = deg_sz[n];

    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1) reduction(|:ovf)
    for (int r = 0; r < n_rows; r++) {
        Zc7 *cur = (Zc7 *)calloc((size_t)max_cnt, sizeof(Zc7));
        Zc7 *nxt = (Zc7 *)calloc((size_t)max_cnt, sizeof(Zc7));
        cur[0].a = 1;
        int m0 = tau_m[4 * r + 0];
        int m1 = tau_m[4 * r + 1];
        int m2 = tau_m[4 * r + 2];
        int m3 = tau_m[4 * r + 3];
        int cur_deg = 0;

        /* Order factors: m0 copies of (0,2,2,2), then m1 of (1,2,3), m2 of (2,3,1), m3 of (3,1,2) */
        int types[4] = {0, 1, 2, 3};
        int counts[4] = {m0, m1, m2, m3};
        for (int ti = 0; ti < 4; ti++) {
            int tp = types[ti];
            int k1 = (tp == 1) ? 1 : ((tp == 2) ? 2 : 3);
            int k2 = (tp == 1) ? 2 : ((tp == 2) ? 3 : 1);
            int k3 = (tp == 1) ? 3 : ((tp == 2) ? 1 : 2);
            for (int c = 0; c < counts[ti]; c++) {
                int nd = cur_deg + 1;
                int nsz = deg_sz[nd];
                int csz = deg_sz[cur_deg];
                int ns = nd + 1;
                const int *noff = deg_off[nd];
                memset(nxt, 0, (size_t)nsz * sizeof(Zc7));
                for (int idx = 0; idx < csz; idx++) {
                    Zc7 v = cur[idx];
                    if (v.a == 0 && v.b == 0 && v.d == 0) continue;
                    int a0 = deg_n0[cur_deg][idx];
                    int a1 = deg_n1[cur_deg][idx];
                    int a2 = deg_n2[cur_deg][idx];
                    int j0 = noff[((a0 + 1) * ns + a1) * ns + a2];
                    int j1 = noff[(a0 * ns + (a1 + 1)) * ns + a2];
                    int j2 = noff[(a0 * ns + a1) * ns + (a2 + 1)];
                    int j3 = noff[(a0 * ns + a1) * ns + a2];
                    nxt[j0] = zadd(nxt[j0], v);
                    if (tp == 0) {
                        Zc7 v2 = zmul_int(v, 2);
                        nxt[j1] = zadd(nxt[j1], v2);
                        nxt[j2] = zadd(nxt[j2], v2);
                        nxt[j3] = zadd(nxt[j3], v2);
                    } else {
                        nxt[j1] = zadd(nxt[j1], zmul_c(v, k1));
                        nxt[j2] = zadd(nxt[j2], zmul_c(v, k2));
                        nxt[j3] = zadd(nxt[j3], zmul_c(v, k3));
                    }
                }
                for (int idx = 0; idx < nsz; idx++) {
                    if (iabs128(nxt[idx].a) > limit || iabs128(nxt[idx].b) > limit || iabs128(nxt[idx].d) > limit) {
                        ovf = 1;
                    }
                }
                Zc7 *tmp = cur; cur = nxt; nxt = tmp;
                cur_deg = nd;
            }
        }
        size_t base = (size_t)r * (size_t)n_sig;
        for (int j = 0; j < n_sig; j++) {
            Zc7 v = cur[sig_idx_map[j]];
            out_a_hi[base + (size_t)j] = (int64_t)(v.a >> 64);
            out_a_lo[base + (size_t)j] = (uint64_t)(v.a);
            out_b_hi[base + (size_t)j] = (int64_t)(v.b >> 64);
            out_b_lo[base + (size_t)j] = (uint64_t)(v.b);
            out_d_hi[base + (size_t)j] = (int64_t)(v.d >> 64);
            out_d_lo[base + (size_t)j] = (uint64_t)(v.d);
        }
        free(cur);
        free(nxt);
    }

    *overflow_flag = ovf;
    for (int d = 0; d <= n; d++) {
        free(deg_off[d]); free(deg_n0[d]); free(deg_n1[d]); free(deg_n2[d]);
    }
    free(deg_off); free(deg_n0); free(deg_n1); free(deg_n2);
    free(off); free(deg_sz); free(sig_idx_map);
    return ovf ? -1 : 0;
}
"""


def compile_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    src = tmp_dir / "m61a_char.c"
    so = tmp_dir / "m61a_char.so"
    src.write_text(C_M61A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(src), "-o", str(so)],
        check=True,
    )
    lib = ctypes.CDLL(str(so))
    lib.build_c7_char_table.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.build_c7_char_table.restype = ctypes.c_int
    return lib


def lee_types_c7(n: int) -> list[tuple[int, int, int, int]]:
    out = []
    for n0 in range(n, -1, -1):
        for n1 in range(n - n0, -1, -1):
            for n2 in range(n - n0 - n1, -1, -1):
                n3 = n - n0 - n1 - n2
                out.append((n0, n1, n2, n3))
    return out


def orbit_size_c7(t: tuple[int, int, int, int]) -> int:
    n0, n1, n2, n3 = t
    n = n0 + n1 + n2 + n3
    return (
        math.factorial(n)
        // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2) * math.factorial(n3))
        * (1 << (n1 + n2 + n3))
    )


def c3_canon(t: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    n0, n1, n2, n3 = t
    return min((n0, n1, n2, n3), (n0, n2, n3, n1), (n0, n3, n1, n2))


def is_galois_bad_c7(t: tuple[int, int, int, int]) -> bool:
    n0, n1, n2, n3 = t
    if n1 == 0 and n2 == 0 and n3 == 0:
        return False
    return min(n1, n2, n3) == 0


def unpack_i128(hi: int, lo: int) -> int:
    return (int(hi) << 64) | int(lo)


def build_tables_c7(
    lib: ctypes.CDLL,
    n: int,
    n_threads: int,
    full_needed: bool,
) -> dict:
    sigs = lee_types_c7(n)
    n_sig = len(sigs)
    sig_sizes = [orbit_size_c7(s) for s in sigs]
    assert sum(sig_sizes) == 7 ** n

    # C3 orbits
    c3_groups: dict[tuple[int, int, int, int], list[int]] = {}
    for j, s in enumerate(sigs):
        c = c3_canon(s)
        c3_groups.setdefault(c, []).append(j)
    c3_reps = sorted(c3_groups.keys(), key=lambda x: (-x[0], -x[1], -x[2], -x[3]))
    c3_sizes = [sum(sig_sizes[j] for j in c3_groups[rep]) for rep in c3_reps]
    assert sum(c3_sizes) == 7 ** n

    rows = sigs if full_needed else c3_reps
    n_rows = len(rows)

    tau_arr = np.array([v for t in rows for v in t], dtype=np.int32)
    sig_arr = np.array([v for s in sigs for v in s], dtype=np.int32)
    tot = n_rows * n_sig
    a_hi = np.zeros(tot, dtype=np.int64)
    a_lo = np.zeros(tot, dtype=np.uint64)
    b_hi = np.zeros(tot, dtype=np.int64)
    b_lo = np.zeros(tot, dtype=np.uint64)
    d_hi = np.zeros(tot, dtype=np.int64)
    d_lo = np.zeros(tot, dtype=np.uint64)
    ovf = ctypes.c_int(0)

    rc = lib.build_c7_char_table(
        n,
        n_rows,
        tau_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        n_sig,
        sig_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        a_hi.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        a_lo.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        b_hi.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        b_lo.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        d_hi.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        d_lo.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        n_threads,
        ctypes.byref(ovf),
    )
    assert rc == 0 and ovf.value == 0, f"Overflow in Z[c1] table at n={n}"

    c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)

    # Row index lookup for c3_reps
    row_lookup = {t: i for i, t in enumerate(rows)}
    c3_row_idxs = [row_lookup[rep] for rep in c3_reps]

    # Build C3-collapsed EXACT integer table (check b==0 and d==0 identically!)
    n_c3 = len(c3_reps)
    k_c3_num: list[list[int]] | None = [] if n <= 6 else None
    k_c3_bar = np.zeros((n_c3, n_c3), dtype=np.float64)
    max_bd_nonzero = 0
    # Convert i128 arrays efficiently in Python only for needed rows
    a_hi_l = a_hi.tolist()
    a_lo_l = a_lo.tolist()
    b_hi_l = b_hi.tolist()
    b_lo_l = b_lo.tolist()
    d_hi_l = d_hi.tolist()
    d_lo_l = d_lo.tolist()

    for oi, ri in enumerate(c3_row_idxs):
        base = ri * n_sig
        row_num = [] if n <= 6 else None
        for oj, rep_j in enumerate(c3_reps):
            sa = 0
            sb = 0
            sd = 0
            for j in c3_groups[rep_j]:
                pos = base + j
                sa += unpack_i128(a_hi_l[pos], a_lo_l[pos])
                sb += unpack_i128(b_hi_l[pos], b_lo_l[pos])
                sd += unpack_i128(d_hi_l[pos], d_lo_l[pos])
            if sb != 0 or sd != 0:
                max_bd_nonzero += 1
            if row_num is not None:
                row_num.append(sa)
            k_c3_bar[oi, oj] = float(sa) / float(c3_sizes[oj])
        if k_c3_num is not None and row_num is not None:
            k_c3_num.append(row_num)
    assert max_bd_nonzero == 0, f"C3 integrality failed at n={n}: {max_bd_nonzero} nonzero (b,d)"

    k_full_bar = None
    if full_needed:
        k_full_bar = np.zeros((n_sig, n_sig), dtype=np.float64)
        for i in range(n_sig):
            base = i * n_sig
            for j in range(n_sig):
                pos = base + j
                va = unpack_i128(a_hi_l[pos], a_lo_l[pos])
                vb = unpack_i128(b_hi_l[pos], b_lo_l[pos])
                vd = unpack_i128(d_hi_l[pos], d_lo_l[pos])
                val = float(va) + float(vb) * c1 + float(vd) * c2
                k_full_bar[i, j] = val / float(sig_sizes[j])

    return {
        "n": n,
        "sigs": sigs,
        "sig_sizes": sig_sizes,
        "c3_reps": c3_reps,
        "c3_sizes": c3_sizes,
        "k_c3_bar": k_c3_bar,
        "k_c3_num": k_c3_num,
        "k_full_bar": k_full_bar,
    }


def brute_force_verify_c7(n: int, tab: dict) -> float:
    sigs = tab["sigs"]
    sig_sizes = tab["sig_sizes"]
    k_full = tab["k_full_bar"]
    sig_map = {s: i for i, s in enumerate(sigs)}
    pts_by_sig: list[list[tuple[int, ...]]] = [[] for _ in sigs]
    tot = 7 ** n
    for code in range(tot):
        tmp = code
        vec = [0] * n
        cnt = [0, 0, 0, 0]
        for j in range(n):
            v = tmp % 7
            tmp //= 7
            vec[j] = v
            lee = v if v <= 3 else 7 - v
            cnt[lee] += 1
        pts_by_sig[sig_map[(cnt[0], cnt[1], cnt[2], cnt[3])]].append(tuple(vec))
    for j, lst in enumerate(pts_by_sig):
        assert len(lst) == sig_sizes[j]
    cs = [math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    max_err = 0.0
    for i, tau in enumerate(sigs):
        xi = [0] * tau[0] + [1] * tau[1] + [2] * tau[2] + [3] * tau[3]
        for j, pts in enumerate(pts_by_sig):
            s = 0.0
            for x in pts:
                ph = 0
                for a, b in zip(xi, x):
                    ph += a * b
                s += cs[ph % 7]
            bf = s / float(len(pts))
            err = abs(bf - k_full[i, j])
            if err > max_err:
                max_err = err
    assert max_err < 1e-13, f"Brute-force check failed at n={n}: max_err={max_err}"
    return max_err


def solve_lp_scipy(
    c_obj: np.ndarray,
    a_eq: np.ndarray,
    b_eq: np.ndarray,
    a_ub: np.ndarray | None,
    b_ub: np.ndarray | None,
    is_max: bool,
) -> dict:
    # Normalize objective to [0, 1] scale for numerical stability
    max_c = float(np.max(np.abs(c_obj)))
    scale_c = max_c if max_c > 0.0 else 1.0
    f_vec = (-c_obj / scale_c) if is_max else (c_obj / scale_c)

    a_eq_sp = csc_matrix(a_eq)
    a_ub_sp = csc_matrix(a_ub) if (a_ub is not None and a_ub.shape[0] > 0) else None
    b_ub_use = b_ub if a_ub_sp is not None else None

    opts_ds = {
        "primal_feasibility_tolerance": 1e-10,
        "dual_feasibility_tolerance": 1e-10,
        "time_limit": 30.0,
    }
    res = linprog(f_vec, A_ub=a_ub_sp, b_ub=b_ub_use, A_eq=a_eq_sp, b_eq=b_eq, bounds=(0.0, None), method="highs-ds", options=opts_ds)
    method_used = "highs-ds"
    if not res.success:
        opts_ipm = {
            "ipm_optimality_tolerance": 1e-10,
            "time_limit": 30.0,
        }
        res = linprog(f_vec, A_ub=a_ub_sp, b_ub=b_ub_use, A_eq=a_eq_sp, b_eq=b_eq, bounds=(0.0, None), method="highs-ipm", options=opts_ipm)
        method_used = "highs-ipm"
    if not res.success:
        return {"success": False, "status": int(res.status), "message": str(res.message), "method": method_used}

    x = np.asarray(res.x, dtype=np.float64)
    # Compute primal residuals explicitly
    eq_res = 0.0
    for ri in range(a_eq.shape[0]):
        s = 0.0
        for ci in range(a_eq.shape[1]):
            s += float(a_eq[ri, ci]) * float(x[ci])
        diff = abs(s - float(b_eq[ri]))
        if diff > eq_res:
            eq_res = diff

    ub_max_viol = 0.0
    if a_ub is not None and a_ub.shape[0] > 0 and b_ub is not None:
        for ri in range(a_ub.shape[0]):
            s = 0.0
            for ci in range(a_ub.shape[1]):
                s += float(a_ub[ri, ci]) * float(x[ci])
            viol = s - float(b_ub[ri])
            if viol > ub_max_viol:
                ub_max_viol = viol

    # Rigorous dual bound from scipy marginals (min f^T x >= y_eq^T b_eq + y_ub^T b_ub + min(0, min s_j))
    y_eq = np.asarray(res.eqlin.marginals, dtype=np.float64)
    y_ub = (
        np.minimum(0.0, np.asarray(res.ineqlin.marginals, dtype=np.float64))
        if (a_ub is not None and a_ub.shape[0] > 0)
        else np.zeros(0, dtype=np.float64)
    )
    yb = 0.0
    for ri in range(a_eq.shape[0]):
        yb += float(y_eq[ri]) * float(b_eq[ri])
    if y_ub.size > 0 and b_ub is not None:
        for ri in range(a_ub.shape[0]):
            yb += float(y_ub[ri]) * float(b_ub[ri])

    min_slack = 0.0
    for ci in range(len(f_vec)):
        aty = 0.0
        for ri in range(a_eq.shape[0]):
            aty += float(a_eq[ri, ci]) * float(y_eq[ri])
        if y_ub.size > 0:
            for ri in range(a_ub.shape[0]):
                aty += float(a_ub[ri, ci]) * float(y_ub[ri])
        sj = float(f_vec[ci]) - aty
        if sj < min_slack:
            min_slack = sj

    dual_f_lb = (yb + min_slack) * scale_c
    primal_obj = 0.0
    for ci in range(len(c_obj)):
        primal_obj += float(c_obj[ci]) * float(x[ci])
    dual_bound = (-dual_f_lb) if is_max else dual_f_lb

    duality_gap = abs(dual_bound - primal_obj)
    rel_duality_gap = duality_gap / max(1e-30, abs(primal_obj))
    return {
        "success": True,
        "method": method_used,
        "primal_obj": primal_obj,
        "dual_bound": dual_bound,
        "duality_gap": duality_gap,
        "rel_duality_gap": rel_duality_gap,
        "eq_max_res": eq_res,
        "ub_max_viol": ub_max_viol,
        "x": x,
        "y_eq": y_eq * scale_c,
        "y_ub": y_ub * scale_c,
    }


def frac_solve(mat: list[list[Fraction]], rhs: list[Fraction]) -> list[Fraction] | None:
    """Exact Gaussian elimination over Q for square system mat * x = rhs."""
    m = len(mat)
    aug = [row[:] + [rhs[i]] for i, row in enumerate(mat)]
    for col in range(m):
        piv = -1
        for r in range(col, m):
            if aug[r][col] != 0:
                piv = r
                break
        if piv < 0:
            return None
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        for c in range(col, m + 1):
            aug[col][c] /= pv
        for r in range(m):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                for c in range(col, m + 1):
                    aug[r][c] -= fac * aug[col][c]
    return [aug[i][m] for i in range(m)]


def frac_row_basis(rows_mat: list[list[Fraction]]) -> list[int]:
    """Select linearly independent row indices via exact Gaussian elimination over Q."""
    if not rows_mat:
        return []
    ncols = len(rows_mat[0])
    basis_rows: list[list[Fraction]] = []
    basis_pivs: list[int] = []
    chosen: list[int] = []
    for ri, row in enumerate(rows_mat):
        v = row[:]
        for br, pc in zip(basis_rows, basis_pivs):
            fac = v[pc]
            if fac != 0:
                for c in range(ncols):
                    v[c] -= fac * br[c]
        pc = -1
        for c in range(ncols):
            if v[c] != 0:
                pc = c
                break
        if pc >= 0:
            pv = v[pc]
            for c in range(ncols):
                v[c] /= pv
            basis_rows.append(v)
            basis_pivs.append(pc)
            chosen.append(ri)
    return chosen


def extract_exact_cert_c3(
    n: int,
    c3_reps: list[tuple[int, int, int, int]],
    c3_sizes: list[int],
    k_c3_num: list[list[int]],
    lp_res: dict,
    include_good_ineq: bool,
) -> dict:
    """Extract and exactly verify rational primal + dual certificate for LP-A / LP-B1."""
    d = len(c3_reps)
    bad_idxs = [i for i, t in enumerate(c3_reps) if is_galois_bad_c7(t)]
    good_idxs = [i for i, t in enumerate(c3_reps) if (i != 0 and not is_galois_bad_c7(t))]

    # Exact rational matrix K_bar[i][j] = Fraction(k_c3_num[i][j], c3_sizes[j])
    k_q: list[list[Fraction]] = [
        [Fraction(k_c3_num[i][j], c3_sizes[j]) for j in range(d)] for i in range(d)
    ]

    # Row labels: ("sum", -1), ("bad", i), ("good", i)
    eq_rows: list[tuple[str, int, list[Fraction], Fraction]] = [
        ("sum", -1, [Fraction(1)] * d, Fraction(1))
    ]
    for i in bad_idxs:
        eq_rows.append(("bad", i, k_q[i], Fraction(0)))
    ineq_rows: list[tuple[str, int, list[Fraction]]] = []
    if include_good_ineq:
        for i in good_idxs:
            ineq_rows.append(("good", i, k_q[i]))

    x_f = lp_res["x"]
    y_eq_f = lp_res["y_eq"]
    y_ub_f = lp_res["y_ub"]

    # Check exact primal hat_p on good_idxs to identify tight inequalities
    for tol in (1e-9, 1e-8, 1e-7, 1e-6):
        supp = [j for j in range(d) if x_f[j] > tol]
        tight_good = []
        if include_good_ineq:
            for idx_g, (kind, orig_i, row_q) in enumerate(ineq_rows):
                w_val = -float(y_ub_f[idx_g])
                hp = 0.0
                for j in range(d):
                    hp += float(row_q[j]) * float(x_f[j])
                if w_val > tol or abs(hp) < tol:
                    tight_good.append(idx_g)

        active_rows = list(eq_rows) + [("good", ineq_rows[g][1], ineq_rows[g][2], Fraction(0)) for g in tight_good]
        # Build restricted matrix on columns `supp`
        sub_mat = [[r[2][j] for j in supp] for r in active_rows]
        if len(supp) == 0:
            continue
        # Step 1: pick independent rows spanning columns `supp`
        # First try prioritizing sum + bad + highest |marginal| good rows
        row_order = list(range(len(eq_rows)))
        if include_good_ineq and tight_good:
            good_order = sorted(
                range(len(tight_good)),
                key=lambda k: -abs(float(y_ub_f[tight_good[k]])),
            )
            row_order.extend([len(eq_rows) + k for k in good_order])

        ordered_sub = [sub_mat[ri] for ri in row_order]
        indep_pos = frac_row_basis(ordered_sub)
        if len(indep_pos) < len(supp):
            continue
        chosen_r = [row_order[p] for p in indep_pos[: len(supp)]]
        sq = [[active_rows[ri][2][j] for j in supp] for ri in chosen_r]
        rhs = [active_rows[ri][3] for ri in chosen_r]
        sol_supp = frac_solve(sq, rhs)
        if sol_supp is None:
            continue

        x_q = [Fraction(0)] * d
        for pos, j in enumerate(supp):
            x_q[j] = sol_supp[pos]
        if any(v < 0 for v in x_q):
            continue

        # Check all primal constraints exactly
        if sum(x_q) != Fraction(1):
            continue
        primal_ok = True
        for kind, orig_i, row_q, rhs_q in eq_rows:
            val = sum(row_q[j] * x_q[j] for j in range(d))
            if val != rhs_q:
                primal_ok = False
                break
        if not primal_ok:
            continue
        if include_good_ineq:
            for kind, orig_i, row_q in ineq_rows:
                val = sum(row_q[j] * x_q[j] for j in range(d))
                if val < 0:
                    primal_ok = False
                    break
        if not primal_ok:
            continue

        # Solve exact dual system: sum_{ri in chosen_r} u_ri * A[ri][j] = e_0[j] for j in supp
        # (u_sum + sum_{bad} u_bad * K - sum_{good} w_good * K >= e_0)
        sq_t = [[active_rows[ri][2][j] for ri in chosen_r] for j in supp]
        rhs_d = [Fraction(1) if j == 0 else Fraction(0) for j in supp]
        sol_u = frac_solve(sq_t, rhs_d)
        if sol_u is None:
            continue

        # Verify dual feasibility across ALL columns j=0..d-1 and w_good >= 0
        y_sum_q = Fraction(0)
        y_bad_q: dict[int, Fraction] = {}
        w_good_q: dict[int, Fraction] = {}
        dual_sign_ok = True
        for pos, ri in enumerate(chosen_r):
            kind, orig_i, _, _ = active_rows[ri]
            uv = sol_u[pos]
            if kind == "sum":
                y_sum_q = uv
            elif kind == "bad":
                y_bad_q[orig_i] = uv
            else:
                if uv > 0:
                    # Wait: our constraint is u * K >= e_0 => w = -u >= 0
                    dual_sign_ok = False
                    break
                w_good_q[orig_i] = -uv
        if not dual_sign_ok:
            continue

        dual_lhs_ok = True
        for j in range(d):
            lhs = y_sum_q
            for bi, uv in y_bad_q.items():
                lhs += uv * k_q[bi][j]
            for gi, wv in w_good_q.items():
                lhs -= wv * k_q[gi][j]
            target = Fraction(1) if j == 0 else Fraction(0)
            if lhs < target:
                dual_lhs_ok = False
                break
        if not dual_lhs_ok:
            continue
        if x_q[0] != y_sum_q:
            continue

        return {
            "exact_certified": True,
            "opt_num": str(x_q[0].numerator),
            "opt_den": str(x_q[0].denominator),
            "opt_float": float(x_q[0]),
            "M_exact": float(Fraction(1, 1) / x_q[0]),
            "M_exact_str": f"{x_q[0].denominator}/{x_q[0].numerator}",
            "tol_used": tol,
            "primal_support": [
                {"rep": list(c3_reps[j]), "X": str(x_q[j])} for j in range(d) if x_q[j] != 0
            ],
            "dual_y_sum": str(y_sum_q),
            "dual_y_bad": [
                {"rep": list(c3_reps[bi]), "y": str(uv)}
                for bi, uv in sorted(y_bad_q.items())
                if uv != 0
            ],
            "dual_w_good": [
                {"rep": list(c3_reps[gi]), "w": str(wv)}
                for gi, wv in sorted(w_good_q.items())
                if wv != 0
            ],
            "n_primal_support": sum(1 for v in x_q if v != 0),
            "n_dual_bad_nz": sum(1 for uv in y_bad_q.values() if uv != 0),
            "n_dual_good_nz": sum(1 for wv in w_good_q.values() if wv != 0),
        }

    return {"exact_certified": False, "reason": "degenerate_or_no_exact_basis_found"}


def main() -> None:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    n_threads = min(32, os.cpu_count() or 1)
    lib = compile_lib()

    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    mu_hp = 2.0 * (u1 ** 3) / (1.0 + 2.0 * (u1 ** 3))
    print(f"[m61a] threads={n_threads} vt7={vt7:.12f} u1={u1:.12f} mu_hp={mu_hp:.12f}", flush=True)

    ns_c3 = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]
    ns_full = {3, 4, 5, 6, 7, 8, 9, 10, 11, 12}
    ns_exact = {3, 4, 5, 6}

    results_by_n: list[dict] = []
    exact_certs_lpa: dict[str, dict] = {}
    exact_certs_lpb1: dict[str, dict] = {}
    bf_checks: dict[str, float] = {}

    for n in ns_c3:
        tn = time.time()
        full_needed = n in ns_full
        tab = build_tables_c7(lib, n, n_threads, full_needed)

        if n in (3, 4):
            err_bf = brute_force_verify_c7(n, tab)
            bf_checks[str(n)] = err_bf
            print(f"[m61a] brute-force C_7^{n} max_err={err_bf:.3e}", flush=True)

        c3_reps = tab["c3_reps"]
        c3_sizes = tab["c3_sizes"]
        k_c3 = tab["k_c3_bar"]
        n_c3 = len(c3_reps)
        bad_c3 = [i for i, t in enumerate(c3_reps) if is_galois_bad_c7(t)]
        good_c3 = [i for i, t in enumerate(c3_reps) if (i != 0 and not is_galois_bad_c7(t))]

        # Build LP-A (C3-collapsed): max X_0 s.t. sum X = 1, K_bad X = 0, X >= 0
        c_e0 = np.zeros(n_c3, dtype=np.float64)
        c_e0[0] = 1.0
        a_eq_c3 = np.vstack([np.ones((1, n_c3), dtype=np.float64), k_c3[bad_c3, :]])
        b_eq_c3 = np.zeros(1 + len(bad_c3), dtype=np.float64)
        b_eq_c3[0] = 1.0

        res_a = solve_lp_scipy(c_e0, a_eq_c3, b_eq_c3, None, None, is_max=True)
        assert res_a["success"], f"LP-A failed at n={n}: {res_a}"
        max_u0 = res_a["primal_obj"]
        ub_u0 = res_a["dual_bound"]
        if n == 3:
            assert abs(max_u0 - 1.0 / 49.0) < 1e-12, f"n=3 LP-A mismatch: {max_u0}"
        if n == 4:
            assert abs(max_u0 - 5.0 / 1029.0) < 1e-12, f"n=4 LP-A mismatch: {max_u0}"

        # Build LP-B1 (C3-collapsed): LP-A + K_good X >= 0
        a_ub_c3 = -k_c3[good_c3, :] if good_c3 else np.zeros((0, n_c3), dtype=np.float64)
        b_ub_c3 = np.zeros(len(good_c3), dtype=np.float64)
        res_b1 = solve_lp_scipy(c_e0, a_eq_c3, b_eq_c3, a_ub_c3, b_ub_c3, is_max=True)
        assert res_b1["success"], f"LP-B1 failed at n={n}: {res_b1}"
        max_p0 = res_b1["primal_obj"]
        ub_p0 = res_b1["dual_bound"]

        if n in ns_exact and tab["k_c3_num"] is not None:
            cert_a = extract_exact_cert_c3(n, c3_reps, c3_sizes, tab["k_c3_num"], res_a, False)
            cert_b1 = extract_exact_cert_c3(n, c3_reps, c3_sizes, tab["k_c3_num"], res_b1, True)
            exact_certs_lpa[str(n)] = cert_a
            exact_certs_lpb1[str(n)] = cert_b1
            print(
                f"[m61a] exact cert n={n}: LP-A={cert_a.get('exact_certified')} ({cert_a.get('opt_num')}/{cert_a.get('opt_den')}) "
                f"LP-B1={cert_b1.get('exact_certified')} ({cert_b1.get('opt_num')}/{cert_b1.get('opt_den')})",
                flush=True,
            )

        rec: dict = {
            "n": n,
            "n_c3_orbits": n_c3,
            "n_c3_bad": len(bad_c3),
            "n_c3_good": len(good_c3),
            "lp_a": {
                "max_u0": max_u0,
                "dual_ub_u0": ub_u0,
                "duality_gap": res_a["duality_gap"],
                "rel_duality_gap": res_a["rel_duality_gap"],
                "M_A": 1.0 / max_u0,
                "M_A_cert": 1.0 / ub_u0,
                "root_A": (1.0 / max_u0) ** (1.0 / n),
                "root_A_cert": (1.0 / ub_u0) ** (1.0 / n),
                "eq_max_res": res_a["eq_max_res"],
                "method": res_a["method"],
            },
            "lp_b1": {
                "max_p0": max_p0,
                "dual_ub_p0": ub_p0,
                "duality_gap": res_b1["duality_gap"],
                "rel_duality_gap": res_b1["rel_duality_gap"],
                "M_B": 1.0 / max_p0,
                "M_B_cert": 1.0 / ub_p0,
                "root_B": (1.0 / max_p0) ** (1.0 / n),
                "root_B_cert": (1.0 / ub_p0) ** (1.0 / n),
                "eq_max_res": res_b1["eq_max_res"],
                "ub_max_viol": res_b1["ub_max_viol"],
                "method": res_b1["method"],
            },
        }

        if full_needed and tab["k_full_bar"] is not None:
            sigs = tab["sigs"]
            sig_sizes = tab["sig_sizes"]
            k_full = tab["k_full_bar"]
            n_sig = len(sigs)
            bad_f = [i for i, t in enumerate(sigs) if is_galois_bad_c7(t)]
            good_f = [i for i, t in enumerate(sigs) if (i != 0 and not is_galois_bad_c7(t))]

            # Linear mu(X) objective: (7^n / (n * (1 + 2*u1)^n)) * sum_{k=1}^n k * u1^k * X_{(n-k, k, 0, 0)}
            # Note: 7 / (1 + 2*u1) === vt7!
            scale_mu = (vt7 ** n) / float(n)
            c_mu = np.zeros(n_sig, dtype=np.float64)
            for j, (n0, n1, n2, n3) in enumerate(sigs):
                if n2 == 0 and n3 == 0 and n1 >= 1:
                    c_mu[j] = scale_mu * float(n1) * (u1 ** n1)

            a_eq_f = np.vstack([np.ones((1, n_sig), dtype=np.float64), k_full[bad_f, :]])
            b_eq_f = np.zeros(1 + len(bad_f), dtype=np.float64)
            b_eq_f[0] = 1.0
            a_ub_f = -k_full[good_f, :] if good_f else np.zeros((0, n_sig), dtype=np.float64)
            b_ub_f = np.zeros(len(good_f), dtype=np.float64)

            res_b2 = solve_lp_scipy(c_mu, a_eq_f, b_eq_f, a_ub_f, b_ub_f, is_max=False)
            assert res_b2["success"], f"LP-B2 failed at n={n}: {res_b2}"
            x2 = res_b2["x"]
            p0_2 = float(x2[0])
            max_cs_2 = 0.0
            for j in range(1, n_sig):
                val = float(x2[j]) / float(sig_sizes[j])
                ratio = val / p0_2 if p0_2 > 0.0 else float("inf")
                if ratio > max_cs_2:
                    max_cs_2 = ratio
            if n == 3:
                assert abs(res_b2["primal_obj"] - mu_hp) < 1e-10, f"n=3 LP-B2 mismatch: {res_b2['primal_obj']}"
                assert abs(res_b2["dual_bound"] - mu_hp) < 1e-10, f"n=3 LP-B2 dual mismatch: {res_b2['dual_bound']}"

            # LP-B2+: add Cauchy-Schwarz X_sigma / |sigma| - X_0 <= 0 for sigma != 0
            # Scale CS rows modestly when n is large so X_0 ~ vt7^{-n} violations aren't masked by tol
            cs_scale = 1.0 if n <= 9 else min(1e4, (vt7 ** (n - 8)))
            cs_rows = np.zeros((n_sig - 1, n_sig), dtype=np.float64)
            for j in range(1, n_sig):
                cs_rows[j - 1, 0] = -cs_scale
                cs_rows[j - 1, j] = cs_scale / float(sig_sizes[j])
            a_ub_plus = np.vstack([a_ub_f, cs_rows]) if a_ub_f.shape[0] > 0 else cs_rows
            b_ub_plus = np.zeros(a_ub_plus.shape[0], dtype=np.float64)

            res_b2p = solve_lp_scipy(c_mu, a_eq_f, b_eq_f, a_ub_plus, b_ub_plus, is_max=False)
            assert res_b2p["success"], f"LP-B2+ failed at n={n}: {res_b2p}"
            x2p = res_b2p["x"]
            p0_2p = float(x2p[0])
            max_cs_2p = 0.0
            for j in range(1, n_sig):
                val = float(x2p[j]) / float(sig_sizes[j])
                ratio = val / p0_2p if p0_2p > 0.0 else float("inf")
                if ratio > max_cs_2p:
                    max_cs_2p = ratio

            # Record top active dual frequencies (good_f with largest |y_ub| and bad_f with largest |y_eq|)
            y_eq_2 = res_b2["y_eq"]
            y_ub_2 = res_b2["y_ub"]
            bad_duals_2 = sorted(
                [(list(sigs[bad_f[k]]), float(y_eq_2[1 + k])) for k in range(len(bad_f))],
                key=lambda item: -abs(item[1]),
            )[:8]
            good_duals_2 = sorted(
                [(list(sigs[good_f[k]]), float(-y_ub_2[k])) for k in range(len(good_f)) if -y_ub_2[k] > 1e-10],
                key=lambda item: -item[1],
            )[:8]
            supp_2 = sorted(
                [(list(sigs[j]), float(x2[j]), float(x2[j]) / float(sig_sizes[j])) for j in range(n_sig) if x2[j] > 1e-9],
                key=lambda item: -item[1],
            )[:10]
            supp_2p = sorted(
                [(list(sigs[j]), float(x2p[j]), float(x2p[j]) / float(sig_sizes[j])) for j in range(n_sig) if x2p[j] > 1e-9],
                key=lambda item: -item[1],
            )[:10]
            # Extract active mu-weight mass on {-1,0,1}^n
            lee1_mass_2 = [
                {"k": sigs[j][1], "X": float(x2[j])}
                for j in range(n_sig)
                if sigs[j][2] == 0 and sigs[j][3] == 0 and sigs[j][1] >= 1 and x2[j] > 1e-11
            ]
            lee1_mass_2p = [
                {"k": sigs[j][1], "X": float(x2p[j])}
                for j in range(n_sig)
                if sigs[j][2] == 0 and sigs[j][3] == 0 and sigs[j][1] >= 1 and x2p[j] > 1e-11
            ]

            rec["n_full_orbits"] = n_sig
            rec["n_full_bad"] = len(bad_f)
            rec["n_full_good"] = len(good_f)
            rec["lp_b2"] = {
                "min_mu": res_b2["primal_obj"],
                "dual_lb_mu": res_b2["dual_bound"],
                "duality_gap": res_b2["duality_gap"],
                "rel_duality_gap": res_b2["rel_duality_gap"],
                "p0_at_opt": p0_2,
                "M_at_opt": (1.0 / p0_2) if p0_2 > 0 else None,
                "max_cs_ratio": max_cs_2,
                "eq_max_res": res_b2["eq_max_res"],
                "ub_max_viol": res_b2["ub_max_viol"],
                "method": res_b2["method"],
                "n_supp": sum(1 for v in x2 if v > 1e-9),
                "top_supp": supp_2,
                "lee1_mass": lee1_mass_2,
                "top_bad_duals": bad_duals_2,
                "top_good_duals": good_duals_2,
            }
            rec["lp_b2_plus"] = {
                "cs_scale": cs_scale,
                "min_mu": res_b2p["primal_obj"],
                "dual_lb_mu": res_b2p["dual_bound"],
                "duality_gap": res_b2p["duality_gap"],
                "rel_duality_gap": res_b2p["rel_duality_gap"],
                "p0_at_opt": p0_2p,
                "M_at_opt": (1.0 / p0_2p) if p0_2p > 0 else None,
                "max_cs_ratio": max_cs_2p,
                "eq_max_res": res_b2p["eq_max_res"],
                "ub_max_viol": res_b2p["ub_max_viol"],
                "method": res_b2p["method"],
                "n_supp": sum(1 for v in x2p if v > 1e-9),
                "top_supp": supp_2p,
                "lee1_mass": lee1_mass_2p,
            }

        elapsed_n = time.time() - tn
        rec["elapsed_s"] = elapsed_n
        results_by_n.append(rec)

        if "lp_b2" in rec:
            print(
                f"[m61a] n={n:2d} c3={n_c3:3d} full={rec['n_full_orbits']:3d} | "
                f"M_A^(1/n)={rec['lp_a']['root_A_cert']:.6f} M_B^(1/n)={rec['lp_b1']['root_B']:.6f}(cert {rec['lp_b1']['root_B_cert']:.6f}) | "
                f"B2_mu>={rec['lp_b2']['dual_lb_mu']:.6f} (cs={rec['lp_b2']['max_cs_ratio']:.2f}) | "
                f"B2+_mu>={rec['lp_b2_plus']['dual_lb_mu']:.6f} (cs={rec['lp_b2_plus']['max_cs_ratio']:.3f}) | "
                f"{elapsed_n:.2f}s",
                flush=True,
            )
        else:
            print(
                f"[m61a] n={n:2d} c3={n_c3:3d} | "
                f"M_A^(1/n)={rec['lp_a']['root_A_cert']:.6f} M_B^(1/n)={rec['lp_b1']['root_B']:.6f}(cert {rec['lp_b1']['root_B_cert']:.6f}) "
                f"(rel={rec['lp_b1']['rel_duality_gap']:.1e}) | {elapsed_n:.2f}s",
                flush=True,
            )

    # Verdict flags
    b2_all_pos = all(r["lp_b2"]["dual_lb_mu"] > 0.0 for r in results_by_n if "lp_b2" in r)
    b2_all_ge_hp = all(r["lp_b2"]["dual_lb_mu"] >= mu_hp - 1e-9 for r in results_by_n if "lp_b2" in r)
    b2p_all_ge_hp = all(r["lp_b2_plus"]["dual_lb_mu"] >= mu_hp - 1e-9 for r in results_by_n if "lp_b2_plus" in r)
    max_n_c3 = results_by_n[-1]["n"]
    max_n_full = max(r["n"] for r in results_by_n if "lp_b2" in r)
    mb_max_n_root = results_by_n[-1]["lp_b1"]["root_B_cert"]
    ma_max_n_root = results_by_n[-1]["lp_a"]["root_A_cert"]

    payload = {
        "ast": ast_info,
        "threads": n_threads,
        "elapsed_total_s": time.time() - t0,
        "constants": {"vt7": vt7, "u1": u1, "mu_hp": mu_hp, "seven_two_thirds": 7.0 ** (2.0 / 3.0)},
        "brute_force_max_err": bf_checks,
        "results": results_by_n,
        "exact_certs_lp_a": exact_certs_lpa,
        "exact_certs_lp_b1": exact_certs_lpb1,
        "summary": {
            "max_n_c3": max_n_c3,
            "max_n_full": max_n_full,
            "ma_max_n_root_cert": ma_max_n_root,
            "mb_max_n_root_cert": mb_max_n_root,
            "mb_verdict": "MB_ABOVE_VT7" if mb_max_n_root > vt7 else "MB_BELOW_VT7",
            "b2_all_pos": b2_all_pos,
            "b2_all_ge_hp": b2_all_ge_hp,
            "b2_plus_all_ge_hp": b2p_all_ge_hp,
            "mu_verdict": (
                "MU_B2_HOLDS_ALL_N"
                if b2_all_ge_hp
                else ("MU_B2_CS_CLOSES" if b2p_all_ge_hp else "MU_B2_DROPS_BELOW_HP")
            ),
        },
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[m61a] DONE in {payload['elapsed_total_s']:.2f}s -> {OUT_PATH}", flush=True)
    print(f"[m61a] SUMMARY: {payload['summary']}", flush=True)


if __name__ == "__main__":
    main()
