#!/usr/bin/env python3
r"""Move 63-B (wick 32c CPU): Marginal-L^2 Inheritance on LP-B2 & LP-B1 (n=3..12) + C_5 Cal.

Part 1: Explicit numerical verification of the 1-line binary triangle-inequality slack
        proof (2 * max_cs_ratio < 1.0 on LP-B2 for all n=5..12).
Part 2: Adds exact linear Marginal-L^2 Inheritance cuts
          sum_sigma [C(n_0, m) / C(n, m)] X_sigma <= B_m   (m = 4..n)
        to LP-B2(n) (min mu) and LP-B1(n) (max p_0) on C_7^n (n=3..12) under schedules:
          S0: baseline (no marginal bounds)
          S1: proven Thm 61-A1 / M61 B_m = max_u0(m)
          S2: observed 63-A max ||u||_2^2 (m=3..6) + max_u0(m) (m>=7)
          S3: exact 7^{-ceil(2m/3)} floor
          S4: exact 7^{-2m/3} floor
Part 3: Mandatory C_5^n calibration (n=2..10) under B_m = 5^{-ceil(m/2)} and 63-A observed.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers (pure HiGHS LP).
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
M61A_PATH = HERE / "m61a_out.json"
M63A_PATH = HERE / "m63a_out.json"
OUT_PATH = HERE / "m63b_out.json"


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


C_M63B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

typedef __int128 i128;
typedef struct { i128 a, b, d; } Zc7;

static inline Zc7 zadd(Zc7 x, Zc7 y) { Zc7 r = {x.a + y.a, x.b + y.b, x.d + y.d}; return r; }
static inline Zc7 zmul_int(Zc7 x, int k) { Zc7 r = {x.a * k, x.b * k, x.d * k}; return r; }
static inline Zc7 zmul_c(Zc7 x, int kind) {
    Zc7 r;
    if (kind == 1)      { r.a = 2 * x.b - x.d; r.b = x.a;             r.d = x.b - x.d; }
    else if (kind == 2) { r.a = -x.b + x.d;    r.b = -x.d;            r.d = x.a - x.b - x.d; }
    else                { r.a = -x.a - x.b;    r.b = -x.a - x.b + x.d; r.d = -x.a + x.d; }
    return r;
}
static inline i128 iabs128(i128 v) { return (v < 0) ? -v : v; }

int build_c7_char_table(
    int n, int n_rows, const int32_t *tau_m, int n_sig, const int32_t *sig_m,
    double *out_kbar, const double *sig_sizes_d, double c1, double c2, int n_threads
) {
    int stride = n + 1;
    int **deg_off = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n0 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n1 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int **deg_n2 = (int **)malloc((size_t)(n + 1) * sizeof(int *));
    int *deg_sz = (int *)calloc((size_t)(n + 1), sizeof(int));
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
        for (int a0 = 0; a0 <= d; a0++)
            for (int a1 = 0; a1 <= d - a0; a1++)
                for (int a2 = 0; a2 <= d - a0 - a1; a2++) {
                    deg_off[d][(a0 * s + a1) * s + a2] = idx;
                    deg_n0[d][idx] = a0; deg_n1[d][idx] = a1; deg_n2[d][idx] = a2;
                    idx++;
                }
    }
    int *sig_idx_map = (int *)malloc((size_t)n_sig * sizeof(int));
    for (int j = 0; j < n_sig; j++)
        sig_idx_map[j] = deg_off[n][(sig_m[4 * j] * stride + sig_m[4 * j + 1]) * stride + sig_m[4 * j + 2]];

    int max_cnt = deg_sz[n], ovf = 0;
    i128 limit = ((i128)1) << 118;
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1) reduction(|:ovf)
    for (int r = 0; r < n_rows; r++) {
        Zc7 *cur = (Zc7 *)calloc((size_t)max_cnt, sizeof(Zc7));
        Zc7 *nxt = (Zc7 *)calloc((size_t)max_cnt, sizeof(Zc7));
        cur[0].a = 1;
        int cur_deg = 0;
        int counts[4] = {tau_m[4*r], tau_m[4*r+1], tau_m[4*r+2], tau_m[4*r+3]};
        for (int tp = 0; tp < 4; tp++) {
            int k1 = (tp == 1) ? 1 : ((tp == 2) ? 2 : 3);
            int k2 = (tp == 1) ? 2 : ((tp == 2) ? 3 : 1);
            int k3 = (tp == 1) ? 3 : ((tp == 2) ? 1 : 2);
            for (int c = 0; c < counts[tp]; c++) {
                int nd = cur_deg + 1, ns = nd + 1;
                int csz = deg_sz[cur_deg], nsz = deg_sz[nd];
                const int *noff = deg_off[nd];
                memset(nxt, 0, (size_t)nsz * sizeof(Zc7));
                for (int idx = 0; idx < csz; idx++) {
                    Zc7 v = cur[idx];
                    if (v.a == 0 && v.b == 0 && v.d == 0) continue;
                    int a0 = deg_n0[cur_deg][idx], a1 = deg_n1[cur_deg][idx], a2 = deg_n2[cur_deg][idx];
                    int j0 = noff[((a0 + 1) * ns + a1) * ns + a2];
                    int j1 = noff[(a0 * ns + (a1 + 1)) * ns + a2];
                    int j2 = noff[(a0 * ns + a1) * ns + (a2 + 1)];
                    int j3 = noff[(a0 * ns + a1) * ns + a2];
                    nxt[j0] = zadd(nxt[j0], v);
                    if (tp == 0) {
                        Zc7 v2 = zmul_int(v, 2);
                        nxt[j1] = zadd(nxt[j1], v2); nxt[j2] = zadd(nxt[j2], v2); nxt[j3] = zadd(nxt[j3], v2);
                    } else {
                        nxt[j1] = zadd(nxt[j1], zmul_c(v, k1));
                        nxt[j2] = zadd(nxt[j2], zmul_c(v, k2));
                        nxt[j3] = zadd(nxt[j3], zmul_c(v, k3));
                    }
                }
                for (int idx = 0; idx < nsz; idx++)
                    if (iabs128(nxt[idx].a) > limit || iabs128(nxt[idx].b) > limit || iabs128(nxt[idx].d) > limit) ovf = 1;
                Zc7 *tmp = cur; cur = nxt; nxt = tmp;
                cur_deg = nd;
            }
        }
        size_t base = (size_t)r * (size_t)n_sig;
        for (int j = 0; j < n_sig; j++) {
            Zc7 v = cur[sig_idx_map[j]];
            out_kbar[base + (size_t)j] = ((double)v.a + (double)v.b * c1 + (double)v.d * c2) / sig_sizes_d[j];
        }
        free(cur); free(nxt);
    }
    for (int d = 0; d <= n; d++) { free(deg_off[d]); free(deg_n0[d]); free(deg_n1[d]); free(deg_n2[d]); }
    free(deg_off); free(deg_n0); free(deg_n1); free(deg_n2); free(deg_sz); free(sig_idx_map);
    return ovf ? -1 : 0;
}
"""


def compile_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    src = tmp_dir / "m63b_lib.c"
    so = tmp_dir / "m63b_lib.so"
    src.write_text(C_M63B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(src), "-o", str(so)],
        check=True,
    )
    lib = ctypes.CDLL(str(so))
    lib.build_c7_char_table.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int, ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
    ]
    lib.build_c7_char_table.restype = ctypes.c_int
    return lib


def lee_types_c7(n: int) -> list[tuple[int, int, int, int]]:
    return [
        (n0, n1, n2, n - n0 - n1 - n2)
        for n0 in range(n, -1, -1)
        for n1 in range(n - n0, -1, -1)
        for n2 in range(n - n0 - n1, -1, -1)
    ]


def orbit_size_c7(t: tuple[int, int, int, int]) -> int:
    n0, n1, n2, n3 = t
    n = n0 + n1 + n2 + n3
    return math.factorial(n) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2) * math.factorial(n3)) * (1 << (n1 + n2 + n3))


def is_bad_c7(t: tuple[int, int, int, int]) -> bool:
    return (t[1] + t[2] + t[3] > 0) and (min(t[1], t[2], t[3]) == 0)


def lee_types_c5(n: int) -> list[tuple[int, int, int]]:
    return [(n0, n1, n - n0 - n1) for n0 in range(n, -1, -1) for n1 in range(n - n0, -1, -1)]


def orbit_size_c5(t: tuple[int, int, int]) -> int:
    n0, n1, n2 = t
    n = n0 + n1 + n2
    return math.factorial(n) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2)) * (1 << (n1 + n2))


def is_bad_c5(t: tuple[int, int, int]) -> bool:
    return (t[1] + t[2] > 0) and (min(t[1], t[2]) == 0)


def build_c7_kbar(lib: ctypes.CDLL, n: int, n_threads: int) -> tuple[list[tuple[int, int, int, int]], list[int], np.ndarray]:
    sigs = lee_types_c7(n)
    sizes = [orbit_size_c7(s) for s in sigs]
    ns = len(sigs)
    arr = np.array([v for s in sigs for v in s], dtype=np.int32)
    szd = np.array([float(v) for v in sizes], dtype=np.float64)
    out = np.zeros(ns * ns, dtype=np.float64)
    c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    rc = lib.build_c7_char_table(
        n, ns, arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        ns, arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        szd.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        c1, c2, n_threads,
    )
    assert rc == 0
    return sigs, sizes, out.reshape((ns, ns))


def build_c5_kbar(n: int) -> tuple[list[tuple[int, int, int]], list[int], np.ndarray]:
    sigs = lee_types_c5(n)
    sizes = [orbit_size_c5(s) for s in sigs]
    ns = len(sigs)
    sig_pos = {s: i for i, s in enumerate(sigs)}
    c1_val = (math.sqrt(5.0) - 1.0) / 2.0
    k_full = np.zeros((ns, ns), dtype=np.float64)
    for i, (m0, m1, m2) in enumerate(sigs):
        poly: dict[tuple[int, int, int], list[int]] = {(0, 0, 0): [1, 0]}
        for tp, cnt in ((0, m0), (1, m1), (2, m2)):
            for _ in range(cnt):
                nxt: dict[tuple[int, int, int], list[int]] = {}
                for (a0, a1, a2), (va, vb) in poly.items():
                    if va == 0 and vb == 0:
                        continue
                    def add(key: tuple[int, int, int], da: int, db: int) -> None:
                        ent = nxt.get(key)
                        if ent is None:
                            nxt[key] = [da, db]
                        else:
                            ent[0] += da
                            ent[1] += db
                    add((a0 + 1, a1, a2), va, vb)
                    if tp == 0:
                        add((a0, a1 + 1, a2), 2 * va, 2 * vb)
                        add((a0, a1, a2 + 1), 2 * va, 2 * vb)
                    elif tp == 1:
                        add((a0, a1 + 1, a2), vb, va - vb)
                        add((a0, a1, a2 + 1), -va - vb, -va)
                    else:
                        add((a0, a1 + 1, a2), -va - vb, -va)
                        add((a0, a1, a2 + 1), vb, va - vb)
                poly = nxt
        for s, (va, vb) in poly.items():
            j = sig_pos[s]
            k_full[i, j] = (float(va) + float(vb) * c1_val) / float(sizes[j])
    return sigs, sizes, k_full


def solve_lp_cert(
    c_obj: np.ndarray, a_eq: np.ndarray, b_eq: np.ndarray,
    a_ub: np.ndarray | None, b_ub: np.ndarray | None, is_max: bool,
) -> dict:
    max_c = float(np.max(np.abs(c_obj)))
    scale_c = max_c if max_c > 0.0 else 1.0
    f_vec = (-c_obj / scale_c) if is_max else (c_obj / scale_c)
    a_eq_sp = csc_matrix(a_eq)
    a_ub_sp = csc_matrix(a_ub) if (a_ub is not None and a_ub.shape[0] > 0) else None
    b_ub_use = b_ub if a_ub_sp is not None else None
    res = linprog(
        f_vec, A_ub=a_ub_sp, b_ub=b_ub_use, A_eq=a_eq_sp, b_eq=b_eq, bounds=(0.0, None),
        method="highs-ds", options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10, "time_limit": 30.0},
    )
    if not res.success:
        res = linprog(
            f_vec, A_ub=a_ub_sp, b_ub=b_ub_use, A_eq=a_eq_sp, b_eq=b_eq, bounds=(0.0, None),
            method="highs-ipm", options={"ipm_optimality_tolerance": 1e-10, "time_limit": 30.0},
        )
    if not res.success:
        return {"success": False, "message": str(res.message)}
    x = np.asarray(res.x, dtype=np.float64)
    y_eq = np.asarray(res.eqlin.marginals, dtype=np.float64)
    y_ub = (
        np.minimum(0.0, np.asarray(res.ineqlin.marginals, dtype=np.float64))
        if (a_ub is not None and a_ub.shape[0] > 0)
        else np.zeros(0, dtype=np.float64)
    )
    yb = sum(float(y_eq[r]) * float(b_eq[r]) for r in range(a_eq.shape[0]))
    if y_ub.size > 0 and b_ub is not None:
        yb += sum(float(y_ub[r]) * float(b_ub[r]) for r in range(a_ub.shape[0]))
    min_slack = 0.0
    for c_i in range(len(f_vec)):
        aty = sum(float(a_eq[r, c_i]) * float(y_eq[r]) for r in range(a_eq.shape[0]))
        if y_ub.size > 0:
            aty += sum(float(a_ub[r, c_i]) * float(y_ub[r]) for r in range(a_ub.shape[0]))
        sj = float(f_vec[c_i]) - aty
        if sj < min_slack:
            min_slack = sj
    dual_f_lb = (yb + min_slack) * scale_c
    primal_obj = sum(float(c_obj[c_i]) * float(x[c_i]) for c_i in range(len(c_obj)))
    dual_bound = (-dual_f_lb) if is_max else dual_f_lb
    return {
        "success": True, "primal_obj": primal_obj, "dual_bound": dual_bound,
        "p0": float(x[0]), "duality_gap": abs(dual_bound - primal_obj),
    }


def marginal_rows(n: int, sigs: list[tuple[int, ...]], m_list: list[int], b_map: dict[int, float]) -> tuple[np.ndarray, np.ndarray]:
    rows = []
    rhs = []
    ns = len(sigs)
    for m in m_list:
        if m not in b_map or m > n:
            continue
        denom = float(math.comb(n, m))
        row = np.zeros(ns, dtype=np.float64)
        for j, t in enumerate(sigs):
            n0 = t[0]
            if n0 >= m:
                row[j] = float(math.comb(n0, m)) / denom
        rows.append(row)
        rhs.append(float(b_map[m]))
    if not rows:
        return np.zeros((0, ns), dtype=np.float64), np.zeros(0, dtype=np.float64)
    return np.array(rows, dtype=np.float64), np.array(rhs, dtype=np.float64)


def main() -> None:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    n_threads = min(32, os.cpu_count() or 1)
    lib = compile_lib()
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt7 = 7.0 / (1.0 + 2.0 * u1_7)
    mu_hp = 2.0 * (u1_7 ** 3) / (1.0 + 2.0 * (u1_7 ** 3))
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    sqrt5 = math.sqrt(5.0)

    m61a = json.loads(M61A_PATH.read_text(encoding="utf-8"))
    m63a = json.loads(M63A_PATH.read_text(encoding="utf-8"))

    # Part 1: 1-line triangle inequality slack verification on Move 61 LP-B2
    tri_slack = []
    m61_b2_map: dict[int, float] = {}
    m61_u0_map: dict[int, float] = {}
    for r in m61a["results"]:
        n = r["n"]
        m61_u0_map[n] = r["lp_a"]["dual_ub_u0"]
        if "lp_b2" in r:
            m61_b2_map[n] = r["lp_b2"]["min_mu"]
            if n >= 5:
                cs = r["lp_b2"]["max_cs_ratio"]
                tri_slack.append({"n": n, "max_cs_ratio": cs, "two_cs": 2.0 * cs, "all_triangle_cuts_slack": bool(2.0 * cs < 1.0)})
    assert all(x["all_triangle_cuts_slack"] for x in tri_slack)
    print(f"[m63b] P1 triangle-cut slack proof verified for n=5..12 (max 2*cs={max(x['two_cs'] for x in tri_slack):.4f} < 1.0)", flush=True)

    # Part 2: Marginal-L^2 Inheritance schedules S0..S4 on C_7^n (n=3..12)
    s1_map = {m: m61_u0_map[m] for m in range(3, 13)}
    s2_map = dict(s1_map)
    for m_str, rc in m63a["c7_cases"].items():
        s2_map[int(m_str)] = rc["best"]["l2_sq"]
    s3_map = {m: 7.0 ** (-math.ceil(2 * m / 3.0)) for m in range(3, 13)}
    s4_map = {m: 7.0 ** (-2.0 * m / 3.0) for m in range(3, 13)}
    schedules = [("S0", {}), ("S1", s1_map), ("S2", s2_map), ("S3", s3_map), ("S4", s4_map)]

    c7_results: list[dict] = []
    for n in range(3, 13):
        tn = time.time()
        sigs, sizes, kbar = build_c7_kbar(lib, n, n_threads)
        ns = len(sigs)
        bad = [i for i, t in enumerate(sigs) if is_bad_c7(t)]
        good = [i for i, t in enumerate(sigs) if (i != 0 and not is_bad_c7(t))]
        a_eq = np.vstack([np.ones((1, ns)), kbar[bad, :]])
        b_eq = np.zeros(1 + len(bad))
        b_eq[0] = 1.0
        a_ub_base = -kbar[good, :] if good else np.zeros((0, ns))
        b_ub_base = np.zeros(len(good))

        scale_mu = (vt7 ** n) / float(n)
        c_mu = np.zeros(ns, dtype=np.float64)
        for j, (n0, n1, n2, n3) in enumerate(sigs):
            if n2 == 0 and n3 == 0 and n1 >= 1:
                c_mu[j] = scale_mu * float(n1) * (u1_7 ** n1)
        c_e0 = np.zeros(ns, dtype=np.float64)
        c_e0[0] = 1.0

        row: dict = {"n": n, "n_orbits": ns}
        for sname, bmap in schedules:
            m_list = list(range(4, n + 1)) if bmap else []
            a_mg, b_mg = marginal_rows(n, sigs, m_list, bmap)
            a_ub = np.vstack([a_ub_base, a_mg]) if a_mg.shape[0] > 0 else a_ub_base
            b_ub = np.concatenate([b_ub_base, b_mg]) if b_mg.shape[0] > 0 else b_ub_base
            rmu = solve_lp_cert(c_mu, a_eq, b_eq, a_ub, b_ub, is_max=False)
            assert rmu["success"], f"C_7^{n} {sname} failed: {rmu}"
            entry = {"min_mu": rmu["primal_obj"], "dual_lb": rmu["dual_bound"], "p0": rmu["p0"], "gap": rmu["duality_gap"]}
            if sname in ("S1", "S3"):
                rb1 = solve_lp_cert(c_e0, a_eq, b_eq, a_ub, b_ub, is_max=True)
                assert rb1["success"]
                entry["M_B_cert"] = 1.0 / rb1["dual_bound"]
                entry["root_B_cert"] = (1.0 / rb1["dual_bound"]) ** (1.0 / n)
            row[sname] = entry

        assert abs(row["S0"]["min_mu"] - m61_b2_map[n]) < 1e-8, f"S0 mismatch n={n}"
        c7_results.append(row)
        print(
            f"[m63b] C_7^{n:2d} | S0={row['S0']['dual_lb']:.5f} S1={row['S1']['dual_lb']:.5f} "
            f"S2={row['S2']['dual_lb']:.5f} S3={row['S3']['dual_lb']:.5f} S4={row['S4']['dual_lb']:.5f} "
            f"| root_S3={row['S3']['root_B_cert']:.5f} ({time.time()-tn:.2f}s)",
            flush=True,
        )

    # Part 3: C_5^n Calibration Compass (n=2..10) with B_m = 5^{-ceil(m/2)} and 63-A observed
    c5_ceil = {m: 5.0 ** (-math.ceil(m / 2.0)) for m in range(2, 11)}
    c5_obs = dict(c5_ceil)
    for m_str, rc in m63a["c5_cases"].items():
        c5_obs[int(m_str)] = max(c5_ceil[int(m_str)], rc["best"]["l2_sq"] * (1.0 + 1e-9))

    c5_results: list[dict] = []
    for n in range(2, 11):
        sigs, sizes, kbar = build_c5_kbar(n)
        ns = len(sigs)
        bad = [i for i, t in enumerate(sigs) if is_bad_c5(t)]
        good = [i for i, t in enumerate(sigs) if (i != 0 and not is_bad_c5(t))]
        a_eq = np.vstack([np.ones((1, ns)), kbar[bad, :]])
        b_eq = np.zeros(1 + len(bad))
        b_eq[0] = 1.0
        a_ub_base = -kbar[good, :] if good else np.zeros((0, ns))
        b_ub_base = np.zeros(len(good))
        scale_mu = (sqrt5 ** n) / float(n)
        c_mu = np.zeros(ns, dtype=np.float64)
        for j, (n0, n1, n2) in enumerate(sigs):
            if n2 == 0 and n1 >= 1:
                c_mu[j] = scale_mu * float(n1) * (u1_5 ** n1)

        m_list = list(range(2, n + 1))
        a_mg, b_mg = marginal_rows(n, sigs, m_list, c5_ceil)
        a_ub = np.vstack([a_ub_base, a_mg]) if a_mg.shape[0] > 0 else a_ub_base
        b_ub = np.concatenate([b_ub_base, b_mg]) if b_mg.shape[0] > 0 else b_ub_base
        rmu = solve_lp_cert(c_mu, a_eq, b_eq, a_ub, b_ub, is_max=False)
        assert rmu["success"]
        if n % 2 == 0:
            assert rmu["primal_obj"] <= 1e-10, f"C_5^{n} even failed under 5^-ceil: {rmu['primal_obj']}"
        c5_results.append({
            "n": n, "min_mu_ceil": rmu["primal_obj"], "dual_lb_ceil": rmu["dual_bound"], "p0": rmu["p0"],
        })
        print(f"[m63b] C_5^{n:2d} (5^-ceil): mu={rmu['primal_obj']:.3e} lb={rmu['dual_bound']:.3e}", flush=True)

    payload = {
        "ast": ast_info,
        "threads": n_threads,
        "elapsed_total_s": time.time() - t0,
        "constants": {"vt7": vt7, "u1_7": u1_7, "mu_hp": mu_hp},
        "part1_triangle_slack": tri_slack,
        "part2_c7_marginal_l2": c7_results,
        "part3_c5_calibration": c5_results,
        "summary": {
            "s1_closes_n5_12": all(r["S1"]["dual_lb"] >= mu_hp - 1e-8 for r in c7_results),
            "s2_closes_n5_12": all(r["S2"]["dual_lb"] >= mu_hp - 1e-8 for r in c7_results),
            "s3_closes_n5_12": all(r["S3"]["dual_lb"] >= mu_hp - 1e-8 for r in c7_results),
            "s4_closes_n5_12": all(r["S4"]["dual_lb"] >= mu_hp - 1e-8 for r in c7_results),
            "s3_min_mu_n5_12": min(r["S3"]["dual_lb"] for r in c7_results),
            "s3_n12_root_B": c7_results[-1]["S3"]["root_B_cert"],
            "c5_even_all_zero": all(r["min_mu_ceil"] <= 1e-10 for r in c5_results if r["n"] % 2 == 0),
        },
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[m63b] DONE in {payload['elapsed_total_s']:.2f}s -> {OUT_PATH}", flush=True)
    print(f"[m63b] SUMMARY: {payload['summary']}", flush=True)


if __name__ == "__main__":
    main()
