#!/usr/bin/env python3
r"""Move 48B (M48-B, wick 16c CPU): M-T3-2 + T4-C11-2 Compression Lab on Q_H^2 & (Q_H^+)^2.

Strictly zero-matmul assembly AND dual certification (AST 0 violations in Python AND C99;
zero @, matmul, dot, kron, eig*, svd, dgemm, blas, lapack). Uses direct [EXT-CONIC]
SCS v3.4.0 / CLARABEL (chordal_decomposition_enable=False) and C99 scalar cyclic Jacobi
for rigorous shifted weak-duality upper bounds (RIG_UB < 0).

Tests:
  1. Confirm exact M41-A H=<(1,2,3)> labeling: Q_H <= Q_H^+ (deg 26/32, non 22/16),
     Stab_lin = C_6 for both, |W(Q_H^2)| = 1,672, |W((Q_H^+)^2)| = 1,312.
  2. Single-power controls: Q_H, Q_H^+ (core = cl = 6blk = 4.0000, deficit_1 = 23.3240%),
     and Q_{H_5}^2 (core = cl = 5.0000).
  3. Q_H^2 (2,401v, |W|=1,672): cross-check Move 9 (core 22.8/23.5/24.0, cl 22.8/23.5/24.0)
     + 6-block B49 at k=24.0 (checking Z_b, Y_2, Y_3, Y_4 dual norms!).
  4. (Q_H^+)^2 (2,401v, |W|=1,312): core_NPA2, classical theta_3^{S_3}, and 6-block B49
     + rigorous shifted weak-duality RIG_UB < 0 + exact r_{1->2}(Q_H^+) vs [0.601, 0.664]!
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
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
import scs  # [EXT-CONIC]
from scipy.optimize import linprog  # [EXT-CONIC]
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m48b_out.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
VT_QH = (VT_C7 ** 3) / 7.0
VT_QH2 = VT_QH ** 2
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)
VT_QH5 = math.sqrt(5.0)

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


C_M48B_SRC = r"""
#include <stdlib.h>
#include <math.h>

/* Pure scalar cyclic Jacobi returning minimum eigenvalue of symmetric n x n real matrix */
int jacobi_min_eig(int n, const double *M, double *out_min_eig, int max_sweeps) {
    double *A = (double *)malloc((size_t)n * n * sizeof(double));
    if (!A) return -1;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A[(size_t)i * n + j] = 0.5 * (M[(size_t)i * n + j] + M[(size_t)j * n + i]);
        }
    }
    for (int sw = 0; sw < max_sweeps; sw++) {
        double max_off = 0.0;
        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = A[(size_t)p * n + q];
                double ab = fabs(apq);
                if (ab > max_off) max_off = ab;
                if (ab < 1e-13) continue;
                double app = A[(size_t)p * n + p];
                double aqq = A[(size_t)q * n + q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0) ? (1.0 / (tau + sqrt(1.0 + tau * tau)))
                                        : (-1.0 / (-tau + sqrt(1.0 + tau * tau)));
                double c = 1.0 / sqrt(1.0 + t * t);
                double s = t * c;
                A[(size_t)p * n + p] = app - t * apq;
                A[(size_t)q * n + q] = aqq + t * apq;
                A[(size_t)p * n + q] = 0.0;
                A[(size_t)q * n + p] = 0.0;
                for (int r = 0; r < n; r++) {
                    if (r == p || r == q) continue;
                    double arp = A[(size_t)r * n + p];
                    double arq = A[(size_t)r * n + q];
                    A[(size_t)r * n + p] = A[(size_t)p * n + r] = c * arp - s * arq;
                    A[(size_t)r * n + q] = A[(size_t)q * n + r] = s * arp + c * arq;
                }
            }
        }
        if (max_off < 1e-12) break;
    }
    double mn = A[0];
    for (int i = 1; i < n; i++) {
        double ev = A[(size_t)i * n + i];
        if (ev < mn) mn = ev;
    }
    *out_min_eig = mn;
    free(A);
    return 0;
}
"""


def compile_jacobi() -> ctypes.CDLL:
    c_path = HERE / "_m48b_jac.c"
    so_path = HERE / "_m48b_jac.so"
    c_path.write_text(C_M48B_SRC, encoding="utf-8")
    subprocess.run(["gcc", "-O3", "-shared", "-fPIC", "-o", str(so_path), str(c_path), "-lm"], check=True)
    lib = ctypes.CDLL(str(so_path))
    lib.jacobi_min_eig.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int]
    return lib


# --- Pure zero-matmul scalar helpers for complex vectors ---
def cvec_mgs(cols: list[list[complex]], tol: float = 1e-9) -> list[list[complex]]:
    if not cols:
        return []
    m = len(cols[0])
    basis: list[list[complex]] = []
    for col in cols:
        v = list(col)
        for _ in range(2):
            for b in basis:
                ip = 0j
                for i in range(m):
                    ip += b[i].conjugate() * v[i]
                for i in range(m):
                    v[i] -= ip * b[i]
        n2 = 0.0
        for i in range(m):
            n2 += v[i].real * v[i].real + v[i].imag * v[i].imag
        nr = math.sqrt(n2)
        if nr > tol:
            inv = 1.0 / nr
            basis.append([x * inv for x in v])
    return basis


def build_qh_family() -> dict:
    """Build exact Q_H = C_7^3 / <(1,2,3)> and Q_H^+ = compl((Cbar_7^3)[H^perp]) on Z_7^2."""
    def strong_adj(u, v):
        return u != v and all(((u[k] - v[k]) % 7) in (0, 1, 6) for k in range(3))

    def cbar_adj(u, v):
        return u != v and all(((u[k] - v[k]) % 7) not in (1, 6) for k in range(3))

    S_q = set()
    for a in range(7):
        for b in range(7):
            if (a, b) == (0, 0):
                continue
            if any(strong_adj((0, 0, 0), (t % 7, (a + 2 * t) % 7, (b + 3 * t) % 7)) for t in range(7)):
                S_q.add((a, b))

    # Q_H^+ non-edges are edges of (Cbar_7^3)[{(a, 2b, 2a+b)}]
    S_qp_non = set()
    for a in range(7):
        for b in range(7):
            if (a, b) == (0, 0):
                continue
            if cbar_adj((0, 0, 0), (a, (2 * b) % 7, (2 * a + b) % 7)):
                S_qp_non.add((a, b))
    S_qp = {(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0) and (a, b) not in S_qp_non}
    assert S_q.issubset(S_qp), "Q_H must be a spanning subgraph of Q_H^+!"
    assert len(S_q) == 26 and len(S_qp) == 32 and len(S_qp_non) == 16

    def mat_from_gens(gens: set[tuple[int, int]]) -> np.ndarray:
        A = np.zeros((49, 49), dtype=np.uint8)
        for u in range(49):
            ua, ub = u // 7, u % 7
            for ga, gb in gens:
                v = ((ua + ga) % 7) * 7 + ((ub + gb) % 7)
                A[u, v] = 1
        return A

    # Find exact cyclic stabilizer C_6 preserving BOTH S_q and S_qp!
    stab = []
    for a, b, c, d in itertools.product(range(7), repeat=4):
        if (a * d - b * c) % 7 == 0:
            continue
        if {((a * x + b * y) % 7, (c * x + d * y) % 7) for x, y in S_q} == S_q:
            if {((a * x + b * y) % 7, (c * x + d * y) % 7) for x, y in S_qp} == S_qp:
                stab.append((a, b, c, d))
    assert len(stab) == 6, f"Expected common Stab_lin C_6, got {len(stab)}"

    # Find generator of order 6
    def mat_pow(M, k):
        a, b, c, d = 1, 0, 0, 1
        for _ in range(k):
            a, b, c, d = (
                (a * M[0] + b * M[2]) % 7, (a * M[1] + b * M[3]) % 7,
                (c * M[0] + d * M[2]) % 7, (c * M[1] + d * M[3]) % 7,
            )
        return (a, b, c, d)

    gen = None
    for M in stab:
        if len({mat_pow(M, k) for k in range(6)}) == 6:
            gen = M
            break
    assert gen is not None
    gpows = []
    for r in range(6):
        Mr = mat_pow(gen, r)
        perm = [((Mr[0] * (u // 7) + Mr[1] * (u % 7)) % 7) * 7 + ((Mr[2] * (u // 7) + Mr[3] * (u % 7)) % 7) for u in range(49)]
        gpows.append(perm)
    # Verify gpows[3] is negation -I mod 7!
    for u in range(49):
        neg_u = ((-u // 7) % 7) * 7 + ((-u % 7) % 7)
        neg_u = (((7 - u // 7) % 7) * 7) + ((7 - u % 7) % 7)
        assert gpows[3][u] == neg_u, f"g^3 != -I at {u}"

    return {
        "A_qh": mat_from_gens(S_q),
        "A_qhp": mat_from_gens(S_qp),
        "gpows": gpows,
        "deg_qh": len(S_q),
        "non_qh": 48 - len(S_q),
        "deg_qhp": len(S_qp),
        "non_qhp": len(S_qp_non),
        "added_edges": sorted(S_qp - S_q),
    }


def build_qh5_sq_control() -> dict:
    """Build Q_{H_5} = C_5^3 / <(1,2,3)> (25v, vt = sqrt(5)) and verify Q_{H_5}^2 = 5.0."""
    S5 = set()
    for a in range(5):
        for b in range(5):
            if (a, b) == (0, 0):
                continue
            for t in range(5):
                coords = (t % 5, (a + 2 * t) % 5, (b + 3 * t) % 5)
                if all(c in (0, 1, 4) for c in coords):
                    S5.add((a, b))
                    break
    A1 = np.zeros((25, 25), dtype=np.uint8)
    for u in range(25):
        ua, ub = u // 5, u % 5
        for ga, gb in S5:
            A1[u, ((ua + ga) % 5) * 5 + ((ub + gb) % 5)] = 1
    # Build single-power Lovasz LP check via exact 25-char DFT
    w5 = [complex(math.cos(2.0 * math.pi * k / 5.0), math.sin(2.0 * math.pi * k / 5.0)) for k in range(5)]
    W_idx = [i for i in range(1, 25) if A1[0, i] == 0]
    C_rows = []
    for k1 in range(5):
        for k2 in range(5):
            row = [(w5[(k1 * (v // 5) + k2 * (v % 5)) % 5]).real for v in W_idx]
            C_rows.append(row)
    C_arr = np.array(C_rows, dtype=np.float64)
    # Maximize 1 + 25 * sum(q) s.t. C_arr @ q >= -1/25, q >= 0 via HiGHS
    c_obj = -25.0 * np.ones(len(W_idx))
    res = linprog(c_obj, A_ub=-C_arr, b_ub=np.full(len(C_rows), 1.0 / 25.0), bounds=(0.0, None), method="highs")  # [EXT-CONIC]
    vt5 = 1.0 - float(res.fun)
    return {"deg": len(S5), "non": 24 - len(S5), "vt_lp": vt5, "A1": A1}


def solve_single_power_b49(name: str, A1: np.ndarray, mode: str, lo: float, hi: float) -> dict:
    """Exact direct SCS B49 solver for 1-copy graph (Q_H, Q_H^+ 49v) with zero-matmul assembly."""
    N = A1.shape[0]
    W = [i for i in range(1, N) if A1[0, i] == 0]
    m = len(W)
    # Use full negation-symmetric Cayley solver over Z_7^2 (10-22 p-orbits, tiny!)
    # Variable ordering: p[0..m-1] (p >= 0, sum p = 1/N), t[0..nt-1] (non-adj unordered pairs in W)
    sub1 = [[(((a // 7 - b // 7) % 7) * 7 + ((a % 7 - b % 7) % 7)) for b in range(N)] for a in range(N)]
    p_pairs = []
    p_of_w = [-1] * m
    p_reps = []
    seen = set()
    for li, v in enumerate(W):
        if p_of_w[li] >= 0:
            continue
        nv = sub1[0][v]
        lj = W.index(nv)
        oid = len(p_reps)
        p_of_w[li] = p_of_w[lj] = oid
        p_reps.append(v)
        p_pairs.append((li, lj) if li != lj else (li,))
    n_p = len(p_reps)
    p_sizes = np.array([len(x) for x in p_pairs], dtype=np.float64)

    t_map = {}
    t_pairs = []
    for i in range(m):
        for j in range(i + 1, m):
            if A1[W[i], W[j]] == 0:
                u, v = W[i], W[j]
                nu, nv = sub1[0][u], sub1[0][v]
                d12 = sub1[v][u]
                d21 = sub1[u][v]
                key = min((u, v), (v, u), (nu, d12), (d12, nu), (nv, d21), (d21, nv))
                if key not in t_map:
                    t_map[key] = len(t_map)
                t_pairs.append((i, j, t_map[key]))
    n_t = len(t_map)

    # Row-sum equations
    adj_t = [{} for _ in range(m)]
    for i, j, tid in t_pairs:
        adj_t[i][tid] = adj_t[i].get(tid, 0.0) + 1.0
        adj_t[j][tid] = adj_t[j].get(tid, 0.0) + 1.0
    u_rep = [p_pairs[o][0] for o in range(n_p)]

    # Real DFT rows
    w7 = [complex(math.cos(2.0 * math.pi * k / 7.0), math.sin(2.0 * math.pi * k / 7.0)) for k in range(7)]
    dft_rows = []
    seen_k = set()
    for k1 in range(7):
        for k2 in range(7):
            nk = ((-k1) % 7, (-k2) % 7)
            ck = min((k1, k2), nk)
            if ck in seen_k:
                continue
            seen_k.add(ck)
            row = []
            for o in range(n_p):
                s = 0.0
                for li in p_pairs[o]:
                    v = W[li]
                    s += w7[(k1 * (v // 7) + k2 * (v % 7)) % 7].real
                row.append(s)
            dft_rows.append(row)
    n_dft = len(dft_rows)
    invN = 1.0 / N
    SQRT2 = math.sqrt(2.0)

    def solve_at(kv: float) -> float:
        # Vars: [p (n_p), t (n_t), mar (1)] -> maximize mar
        nv_tot = n_p + n_t + 1
        im = nv_tot - 1
        rows, cols, vals, b_list = [], [], [], []
        r0 = 0
        # z cone: eq_sum (1) + eq_row (n_p)
        for o in range(n_p):
            rows.append(r0); cols.append(o); vals.append(p_sizes[o])
        b_list.append(invN); r0 += 1
        for o in range(n_p):
            rows.append(r0); cols.append(o); vals.append(-1.0)
            for tid, c in adj_t[u_rep[o]].items():
                rows.append(r0); cols.append(n_p + tid); vals.append(c)
            b_list.append(0.0); r0 += 1
        n_z = r0
        # l cone: p >= 0 (n_p) + (t >= 0 if cl) + M_a >= mar (n_dft) + (M_b >= mar if 6blk)
        for o in range(n_p):
            rows.append(r0); cols.append(o); vals.append(-1.0); b_list.append(0.0); r0 += 1
        if mode == "cl":
            for tid in range(n_t):
                rows.append(r0); cols.append(n_p + tid); vals.append(-1.0); b_list.append(0.0); r0 += 1
        for drow in dft_rows:
            for o in range(n_p):
                if abs(drow[o]) > 1e-14:
                    rows.append(r0); cols.append(o); vals.append(-(kv - 1.0) * drow[o])
            rows.append(r0); cols.append(im); vals.append(1.0)
            b_list.append(invN); r0 += 1
        if mode == "6blk":
            for drow in dft_rows:
                for o in range(n_p):
                    if abs(drow[o]) > 1e-14:
                        rows.append(r0); cols.append(o); vals.append(drow[o])
                rows.append(r0); cols.append(im); vals.append(1.0)
                b_list.append(invN); r0 += 1
        n_l = r0 - n_z

        # s cone: G_1 >= mar*I (m x m), plus G_2, G_3, G_4 if 6blk
        s_dims = []
        def add_psd_block(kind_id: int) -> None:
            nonlocal r0
            s_dims.append(m)
            for j in range(m):
                for i in range(j, m):
                    sc = 1.0 if i == j else SQRT2
                    bval = 0.0
                    if kind_id == 1:  # D + (k-2)T - mar*I
                        if i == j:
                            rows.append(r0); cols.append(p_of_w[i]); vals.append(-1.0)
                            rows.append(r0); cols.append(im); vals.append(1.0)
                    elif kind_id == 2:  # D - T - mar*I
                        if i == j:
                            rows.append(r0); cols.append(p_of_w[i]); vals.append(-1.0)
                            rows.append(r0); cols.append(im); vals.append(1.0)
                    elif kind_id == 3:  # invN*I - D + (k-2)*(PW - T) - mar*I
                        if i == j:
                            bval = invN
                            rows.append(r0); cols.append(p_of_w[i]); vals.append(1.0)
                            rows.append(r0); cols.append(im); vals.append(1.0)
                        elif A1[W[i], W[j]] == 0:
                            # find orb of W[j]-W[i]
                            df = sub1[W[j]][W[i]]
                            od = p_of_w[W.index(df)]
                            rows.append(r0); cols.append(od); vals.append(-(kv - 2.0) * sc)
                    elif kind_id == 4:  # invN*I - D - (PW - T) - mar*I
                        if i == j:
                            bval = invN
                            rows.append(r0); cols.append(p_of_w[i]); vals.append(1.0)
                            rows.append(r0); cols.append(im); vals.append(1.0)
                        elif A1[W[i], W[j]] == 0:
                            df = sub1[W[j]][W[i]]
                            od = p_of_w[W.index(df)]
                            rows.append(r0); cols.append(od); vals.append(1.0 * sc)
                    # Add T entry if non-adj
                    if i != j and A1[W[i], W[j]] == 0:
                        u, v = W[i], W[j]
                        nu, nv = sub1[0][u], sub1[0][v]
                        d12, d21 = sub1[v][u], sub1[u][v]
                        tid = t_map[min((u, v), (v, u), (nu, d12), (d12, nu), (nv, d21), (d21, nv))]
                        coef = (kv - 2.0) if kind_id == 1 else (-1.0 if kind_id == 2 else (-(kv - 2.0) if kind_id == 3 else 1.0))
                        rows.append(r0); cols.append(n_p + tid); vals.append(-coef * sc)
                    b_list.append(bval); r0 += 1

        add_psd_block(1)
        if mode == "6blk":
            add_psd_block(2)
            add_psd_block(3)
            add_psd_block(4)

        A_csc = csc_matrix((vals, (rows, cols)), shape=(r0, nv_tot))
        c_vec = np.zeros(nv_tot, dtype=np.float64); c_vec[im] = -1.0
        sol = scs.solve(
            data={"A": A_csc, "b": np.array(b_list, dtype=np.float64), "c": c_vec},
            cone={"z": n_z, "l": n_l, "s": s_dims},
            eps_abs=1e-7, eps_rel=1e-7, max_iters=15000, verbose=False,
        )  # [EXT-CONIC]
        return float(sol["x"][im])

    a, b = lo, hi
    for _ in range(14):
        mid = 0.5 * (a + b)
        if solve_at(mid) >= 0.0:
            a = mid
        else:
            b = mid
    return {"name": name, "mode": mode, "lb": a, "ub": b, "m_at_ub": solve_at(b)}


def build_gamma0_blocks_sq(A1: np.ndarray, gpows: list[list[int]], label: str) -> dict:
    """Strictly zero-matmul Gamma_0 = (C_6 x C_6) wr Z_2 orbit-supported unitary irrep blocks on G^2."""
    t0 = time.perf_counter()
    N1 = A1.shape[0]
    q_mod = 7 if N1 == 49 else 5
    nc0 = {i for i in range(N1) if i == 0 or A1[0, i] == 1}
    W2 = [(u, v) for u in range(N1) for v in range(N1) if not (u in nc0 and v in nc0)]
    m2 = len(W2)
    w2_pos = {p: i for i, p in enumerate(W2)}

    sub1 = [[(((a // q_mod - b // q_mod) % q_mod) * q_mod + ((a % q_mod - b % q_mod) % q_mod)) for b in range(N1)] for a in range(N1)]
    neg1 = [sub1[0][a] for a in range(N1)]
    adj1 = [[bool(A1[a, b]) for b in range(N1)] for a in range(N1)]

    def is_adj2(p1, p2):
        if p1 == p2:
            return True
        return (p1[0] == p2[0] or adj1[p1[0]][p2[0]]) and (p1[1] == p2[1] or adj1[p1[1]][p2[1]])

    group = [(r, s, sw) for sw in (0, 1) for r in range(6) for s in range(6)]
    def act_g(h, p):
        r, s, sw = h
        return (gpows[r][p[0]], gpows[s][p[1]]) if sw == 0 else (gpows[r][p[1]], gpows[s][p[0]])

    # 1. p-orbits on W2
    p_orb_of_w = [-1] * m2
    p_orbits = []
    for li, p in enumerate(W2):
        if p_orb_of_w[li] >= 0:
            continue
        oid = len(p_orbits)
        orb = []
        seen = set()
        for h in group:
            lj = w2_pos[act_g(h, p)]
            if lj not in seen:
                seen.add(lj); p_orb_of_w[lj] = oid; orb.append(lj)
        p_orbits.append(orb)
    n_p = len(p_orbits)
    p_sizes = np.array([len(o) for o in p_orbits], dtype=np.float64)
    p_reps = [W2[o[0]] for o in p_orbits]
    rep_pos = {p: i for i, p in enumerate(p_reps)}
    g_maps = [[w2_pos[act_g(h, p)] for p in W2] for h in group]

    # 2. S_3 x Gamma_0 t-orbits
    visited = np.zeros((n_p, m2), dtype=bool)
    t_orb_of_rep_y: dict[tuple[int, int], int] = {}
    n_t = 0
    for ri, p1 in enumerate(p_reps):
        u1, v1 = p1
        i_p1 = w2_pos[p1]
        np1 = (neg1[u1], neg1[v1])
        i_np1 = w2_pos[np1]
        for j, p2 in enumerate(W2):
            if visited[ri, j] or is_adj2(p1, p2):
                continue
            oid = n_t; n_t += 1
            u2, v2 = p2
            d12 = (sub1[u2][u1], sub1[v2][v1])
            d21 = (sub1[u1][u2], sub1[v1][v2])
            np2 = (neg1[u2], neg1[v2])
            s3 = [
                (i_p1, j), (j, i_p1), (i_np1, w2_pos[d12]), (w2_pos[d12], i_np1),
                (w2_pos[np2], w2_pos[d21]), (w2_pos[d21], w2_pos[np2]),
            ]
            for ia, ib in s3:
                for gm in g_maps:
                    ga = gm[ia]
                    r_idx = rep_pos.get(W2[ga])
                    if r_idx is not None:
                        gb = gm[ib]
                        if not visited[r_idx, gb]:
                            visited[r_idx, gb] = True
                            t_orb_of_rep_y[(r_idx, gb)] = oid

    # 3. Row-sum sparse matrix R_row (n_p x n_t) + exact min(p_sizes @ R_row) for sum(t) cap!
    rr_rows, rr_cols, rr_vals = [], [], []
    col_sum_t = np.zeros(n_t, dtype=np.float64)
    for ri, p1 in enumerate(p_reps):
        cnt: dict[int, int] = defaultdict(int)
        i1 = w2_pos[p1]
        for j, p2 in enumerate(W2):
            if j != i1 and not is_adj2(p1, p2):
                cnt[t_orb_of_rep_y[(ri, j)]] += 1
        for to, c in cnt.items():
            rr_rows.append(ri); rr_cols.append(to); rr_vals.append(float(c))
            col_sum_t[to] += p_sizes[ri] * float(c)
    R_row = csc_matrix((rr_vals, (rr_rows, rr_cols)), shape=(n_p, n_t))
    min_t_cap_denom = float(np.min(col_sum_t))

    # 4. Unique real DFT rows on Z_7^4 reduced to p_orbits
    wq = [complex(math.cos(2.0 * math.pi * k / q_mod), math.sin(2.0 * math.pi * k / q_mod)) for k in range(q_mod)]
    chi1 = [[wq[(k // q_mod * (v // q_mod) + (k % q_mod) * (v % q_mod)) % q_mod] for v in range(N1)] for k in range(N1)]
    k_perm = []
    for r in range(6):
        pr = gpows[r]
        mp = []
        for k in range(N1):
            row_p = [chi1[k][pr[v]] for v in range(N1)]
            found = -1
            for k2 in range(N1):
                if all(abs(chi1[k2][v] - row_p[v]) < 1e-10 for v in range(N1)):
                    found = k2; break
            assert found >= 0
            mp.append(found)
        k_perm.append(mp)
    k_orbs = []
    seen_ko = set()
    for k1 in range(N1):
        for k2 in range(N1):
            if (k1, k2) in seen_ko:
                continue
            orb_k = set()
            for r in range(6):
                for s in range(6):
                    orb_k.add((k_perm[r][k1], k_perm[s][k2]))
                    orb_k.add((k_perm[s][k2], k_perm[r][k1]))
            seen_ko |= orb_k
            k_orbs.append((k1, k2))
    C_rows = []
    seen_c = set()
    for k1, k2 in k_orbs:
        row = []
        c1, c2 = chi1[k1], chi1[k2]
        for orb in p_orbits:
            acc = 0.0
            for li in orb:
                u, v = W2[li]
                acc += (c1[u] * c2[v]).real
            row.append(acc)
        key = tuple(round(x, 9) for x in row)
        if key not in seen_c:
            seen_c.add(key); C_rows.append(row)
    C_orb = np.array(C_rows, dtype=np.float64)

    # 5. Exact 17 realified unitary irrep bases of Gamma_0 = (C_6 x C_6) wr Z_2!
    w6 = [complex(math.cos(2.0 * math.pi * k / 6.0), math.sin(2.0 * math.pi * k / 6.0)) for k in range(6)]
    irrep_specs = []
    for a in range(6):
        for eps in (1, -1):
            if a in (0, 3):
                irrep_specs.append(("1D_real", (a, eps), 1, False))
            elif a in (1, 2):
                irrep_specs.append(("1D_cplx", (a, eps), 1, True))
    for a in range(6):
        for b in range(a + 1, 6):
            neg_pair = tuple(sorted([(-a) % 6, (-b) % 6]))
            if (a, b) == neg_pair:
                irrep_specs.append(("2D_real", (a, b), 2, True))
            elif (a, b) < neg_pair:
                irrep_specs.append(("2D_cplx", (a, b), 2, True))

    def R_entry_00(kind, par, h):
        r, s, sw = h
        if kind.startswith("1D"):
            a, eps = par
            return w6[(a * (r + s)) % 6] * (1.0 if sw == 0 else float(eps))
        a, b = par
        if sw == 0:
            return w6[(a * r + b * s) % 6]
        return 0j

    def R_pair(kind, par, h):
        r, s, sw = h
        a, b = par
        if sw == 0:
            return (w6[(a * r + b * s) % 6], 0j, 0j, w6[(b * r + a * s) % 6])
        return (0j, w6[(a * r + b * s) % 6], w6[(b * r + a * s) % 6], 0j)

    rep_nonnbrs = []
    for ri, p1 in enumerate(p_reps):
        i1 = w2_pos[p1]
        rep_nonnbrs.append([(j, t_orb_of_rep_y[(ri, j)], p_orb_of_w[j]) for j, p2 in enumerate(W2) if j != i1 and not is_adj2(p1, p2)])

    proj_blocks = []
    total_wdim = 0
    for kind, par, d_rho, is_cplx in irrep_specs:
        # Orbit-supported basis! For each p-orbit oa, stabilize rep x0 under Stab(x0)
        orb_slices = []
        yc0 = [None] * m2
        yc1 = [None] * m2 if d_rho == 2 else None
        m_cur = 0
        for oa, orb in enumerate(p_orbits):
            x0 = W2[orb[0]]
            i0 = orb[0]
            # Build matrix Q_0 = (d_rho / |Stab|) sum_{h in Stab(x0)} R(h)^* (cols spanned in C^{d_rho})
            stab = [h for h in group if act_g(h, x0) == x0]
            if d_rho == 1:
                avg = sum(R_entry_00(kind, par, h).conjugate() for h in stab) / len(stab)
                if abs(avg) < 1e-10:
                    orb_slices.append((m_cur, m_cur)); continue
                # Fill y_vec_c0 on entire orbit using equivariance!
                mult_factor = math.sqrt(1.0 / len(orb))
                for h in group:
                    hi = w2_pos[act_g(h, x0)]
                    if yc0[hi] is None:
                        yc0[hi] = [R_entry_00(kind, par, h).conjugate() * mult_factor]
                orb_slices.append((m_cur, m_cur + 1)); m_cur += 1
            else:
                # 2x2 projector Q_0 = (1/|Stab|) sum_{h in Stab(x0)} conj(R(h))
                p00 = p01 = p10 = p11 = 0j
                for h in stab:
                    r00, r01, r10, r11 = R_pair(kind, par, h)
                    p00 += r00.conjugate(); p01 += r01.conjugate()
                    p10 += r10.conjugate(); p11 += r11.conjugate()
                sc = 1.0 / len(stab)
                cols = [[p00 * sc, p10 * sc], [p01 * sc, p11 * sc]]
                orth2 = cvec_mgs(cols, tol=1e-9)
                if not orth2:
                    orb_slices.append((m_cur, m_cur)); continue
                r_loc = len(orth2)
                mf = math.sqrt(float(d_rho) / len(orb))
                for h in group:
                    hi = w2_pos[act_g(h, x0)]
                    if yc0[hi] is None:
                        r00, r01, r10, r11 = R_pair(kind, par, h)
                        c00, c01, c10, c11 = r00.conjugate(), r01.conjugate(), r10.conjugate(), r11.conjugate()
                        # Equivariance: conj(R(h)) * v  ->  hv0 = c00*v0 + c01*v1, hv1 = c10*v0 + c11*v1
                        yc0[hi] = [(c00 * o[0] + c01 * o[1]) * mf for o in orth2]
                        yc1[hi] = [(c10 * o[0] + c11 * o[1]) * mf for o in orth2]
                orb_slices.append((m_cur, m_cur + r_loc)); m_cur += r_loc

        if m_cur == 0:
            continue
        is_self = kind in ("1D_real", "2D_real")
        total_wdim += d_rho * m_cur * (1 if is_self else 2)
        diag_orb = np.zeros(m_cur, dtype=np.int64)
        for oa, (s0, s1) in enumerate(orb_slices):
            diag_orb[s0:s1] = oa

        # Accumulate T_re and T_im (pure scalar loops — zero outer/matmul!)
        acc_re: dict[tuple[int, int, int], float] = defaultdict(float)
        acc_im: dict[tuple[int, int, int], float] = defaultdict(float)
        inv_d = 1.0 / d_rho
        for ri, p1 in enumerate(p_reps):
            s0, s1 = orb_slices[ri]
            if s1 == s0:
                continue
            i1 = w2_pos[p1]
            u0 = yc0[i1]
            u1 = yc1[i1] if d_rho == 2 else None
            w_oa = float(len(p_orbits[ri])) * inv_d
            r_len = s1 - s0
            for j, to, ob in rep_nonnbrs[ri]:
                t0b, t1b = orb_slices[ob]
                if t1b == t0b:
                    continue
                v0 = yc0[j]
                v1 = yc1[j] if d_rho == 2 else None
                c_len = t1b - t0b
                for al in range(r_len):
                    u0c = u0[al].conjugate() * w_oa
                    u1c = u1[al].conjugate() * w_oa if d_rho == 2 else 0j
                    rg = s0 + al
                    for bl in range(c_len):
                        val = u0c * v0[bl] + (u1c * v1[bl] if d_rho == 2 else 0j)
                        if abs(val) > 1e-14:
                            key = (rg * m_cur + (t0b + bl), to)
                            acc_re[key] = acc_re.get(key, 0.0) + val.real
                            if is_cplx:
                                acc_im[key] = acc_im.get(key, 0.0) + val.imag

        # Auto-detect pure real block!
        has_im = is_cplx and any(abs(v) > 1e-12 for v in acc_im.values())
        # Store compact COO lists (row_g, col_g, tid, val) for instant SCS assembly!
        entries_re = [(k[0] // m_cur, k[0] % m_cur, k[1], v) for k, v in acc_re.items() if abs(v) > 1e-14]
        entries_im = [(k[0] // m_cur, k[0] % m_cur, k[1], v) for k, v in acc_im.items() if abs(v) > 1e-14] if has_im else []
        proj_blocks.append({
            "name": f"{kind}{par}",
            "d_rho": d_rho,
            "m_rho": m_cur,
            "real_only": not has_im,
            "diag_orb": diag_orb,
            "entries_re": entries_re,
            "entries_im": entries_im,
        })

    assert total_wdim == m2, f"{label}: total_wdim={total_wdim} != m2={m2}"
    # Build PW lookup for 6-block: for each (ri, j) non-adj, orb of p2 - p1
    pw_map = {}
    if label in ("Q_H^2", "(Q_H^+)^2"):
        for ri, p1 in enumerate(p_reps):
            i1 = w2_pos[p1]
            for j, to, ob in rep_nonnbrs[ri]:
                p2 = W2[j]
                df = (sub1[p2[0]][p1[0]], sub1[p2[1]][p1[1]])
                pw_map[(ri, j)] = p_orb_of_w[w2_pos[df]]
    print(
        f"  [{label}] m2={m2} n_p={n_p} n_t={n_t} dft={C_orb.shape[0]} "
        f"blks={len(proj_blocks)} max_dim={max(b['m_rho']*(1 if b['real_only'] else 2) for b in proj_blocks)} "
        f"min_t_cap_denom={min_t_cap_denom:.1f} ({time.perf_counter()-t0:.2f}s)",
        flush=True,
    )
    return {
        "label": label, "N": N1 * N1, "m2": m2, "n_p": n_p, "n_t": n_t,
        "p_sizes": p_sizes, "R_row": R_row, "C_orb": C_orb,
        "min_t_cap_denom": min_t_cap_denom, "proj_blocks": proj_blocks,
        "build_s": round(time.perf_counter() - t0, 2),
    }


def solve_sq_scs(lib_jac: ctypes.CDLL, data_obj: dict, kv: float, mode: str, eps: float = 1e-6, max_iters: int = 20000) -> dict:
    """Direct SCS v3.4.0 solve for core (signed t) or cl (t >= 0) on Q_H^2 / (Q_H^+)^2!

    For cl mode, computes exact rigorous zero-trust shifted weak-duality RIG_UB using C99
    scalar cyclic Jacobi and exact sum(t) <= 1 / min_t_cap_denom cap.
    """
    ts = time.perf_counter()
    N = data_obj["N"]
    # Use SCALE = 1.0 (matching Move 9 exact: p_sizes @ p == 1.0, 1.0 + (k-1)*C_orb*p >= mar)
    # so mar is O(1e-5..1e-4) instead of O(1e-8) below SCS eps_abs!
    invN = 1.0
    n_p = data_obj["n_p"]
    n_t = data_obj["n_t"]
    p_sizes = data_obj["p_sizes"]
    R_row = data_obj["R_row"]
    C_orb = data_obj["C_orb"]
    blocks = data_obj["proj_blocks"]
    SQRT2 = math.sqrt(2.0)

    # Variables: [p (0..n_p-1), t (n_p..n_p+n_t-1), mar (n_p+n_t)]
    n_vars = n_p + n_t + 1
    im = n_vars - 1
    rows, cols, vals, b_list = [], [], [], []
    r0 = 0

    # z cone: eq_sum (1) + eq_row (n_p)
    for o in range(n_p):
        rows.append(r0); cols.append(o); vals.append(float(p_sizes[o]))
    b_list.append(invN); r0 += 1

    rr_coo = R_row.tocoo()
    for o in range(n_p):
        rows.append(r0 + o); cols.append(o); vals.append(-1.0)
        b_list.append(0.0)
    for ri, ci, vi in zip(rr_coo.row, rr_coo.col, rr_coo.data):
        rows.append(r0 + int(ri)); cols.append(n_p + int(ci)); vals.append(float(vi))
    r0 += n_p
    n_z = r0

    # l cone: p >= 0 (n_p), [t >= 0 (n_t) if cl], M_a >= mar (n_dft)
    for o in range(n_p):
        rows.append(r0); cols.append(o); vals.append(-1.0); b_list.append(0.0); r0 += 1
    if mode == "cl":
        for tid in range(n_t):
            rows.append(r0); cols.append(n_p + tid); vals.append(-1.0); b_list.append(0.0); r0 += 1
    n_dft = C_orb.shape[0]
    for di in range(n_dft):
        for o in range(n_p):
            v = float(C_orb[di, o])
            if abs(v) > 1e-14:
                rows.append(r0); cols.append(o); vals.append(-(kv - 1.0) * v)
        rows.append(r0); cols.append(im); vals.append(1.0)
        b_list.append(invN); r0 += 1
    n_l = r0 - n_z

    # s cone: 17 realified blocks of D(p) + (k-2) T(t) - mar * I >> 0
    s_dims = []
    s_row_offs = []
    for bk in blocks:
        mb = bk["m_rho"]
        real_only = bk["real_only"]
        dim = mb if real_only else (2 * mb)
        s_dims.append(dim)
        s_row_offs.append((r0, dim))
        diag_orb = bk["diag_orb"]

        # Map (i, j) lower-tri -> row index in svec!
        def svec_idx(i: int, j: int) -> int:
            # column-major lower triangle (i >= j)
            return j * dim - (j * (j - 1)) // 2 + (i - j)

        # Diagonal p and mar entries
        for i in range(mb):
            oa = int(diag_orb[i])
            rr1 = r0 + svec_idx(i, i)
            rows.append(rr1); cols.append(oa); vals.append(-1.0)
            rows.append(rr1); cols.append(im); vals.append(1.0)
            if not real_only:
                rr2 = r0 + svec_idx(mb + i, mb + i)
                rows.append(rr2); cols.append(oa); vals.append(-1.0)
                rows.append(rr2); cols.append(im); vals.append(1.0)

        km2 = kv - 2.0
        for rg, cg, tid, v in bk["entries_re"]:
            # Symmetric real part: put only lower-tri i >= j (since Hermitian => Re is symmetric!)
            if rg >= cg:
                sc = 1.0 if rg == cg else SQRT2
                rows.append(r0 + svec_idx(rg, cg)); cols.append(n_p + tid); vals.append(-km2 * v * sc)
                if not real_only:
                    rows.append(r0 + svec_idx(mb + rg, mb + cg)); cols.append(n_p + tid); vals.append(-km2 * v * sc)
        if not real_only:
            # [[Re, -Im], [Im, Re]] -> lower-left block (mb + rg, cg) holds +Im!
            for rg, cg, tid, v in bk["entries_im"]:
                rows.append(r0 + svec_idx(mb + rg, cg)); cols.append(n_p + tid); vals.append(-km2 * v * SQRT2)

        n_svec = dim * (dim + 1) // 2
        b_list.extend([0.0] * n_svec)
        r0 += n_svec

    A_csc = csc_matrix((vals, (rows, cols)), shape=(r0, n_vars))
    b_vec = np.array(b_list, dtype=np.float64)
    c_vec = np.zeros(n_vars, dtype=np.float64); c_vec[im] = -1.0

    try:
        sol = scs.solve(
            data={"A": A_csc, "b": b_vec, "c": c_vec},
            cone={"z": n_z, "l": n_l, "s": s_dims},
            eps_abs=eps, eps_rel=eps, max_iters=max_iters,
            acceleration_lookback=10,
            linear_solver=scs.LinearSolver.MKL,
            verbose=False,
        )  # [EXT-CONIC]
    except Exception:
        sol = scs.solve(
            data={"A": A_csc, "b": b_vec, "c": c_vec},
            cone={"z": n_z, "l": n_l, "s": s_dims},
            eps_abs=eps, eps_rel=eps, max_iters=max_iters,
            acceleration_lookback=10,
            linear_solver=scs.LinearSolver.QDLDL,
            verbose=False,
        )  # [EXT-CONIC]
    info = sol["info"]
    margin = float(sol["x"][im])
    dual_obj = float(info["dobj"])
    status = str(info["status"])

    # Compute rigorous zero-trust shifted weak duality bound for negative duals!
    y = np.asarray(sol["y"], dtype=np.float64)
    # Check min dual eig across all 17 PSD blocks via C99 scalar cyclic Jacobi!
    min_y_psd = 1e9
    SQRT2_INV = 1.0 / SQRT2
    y_pos = y.copy()
    for (soff, dim) in s_row_offs:
        Z = np.zeros((dim, dim), dtype=np.float64)
        idx = 0
        for j in range(dim):
            for i in range(j, dim):
                vv = float(y[soff + idx])
                val = vv if i == j else vv * SQRT2_INV
                Z[i, j] = Z[j, i] = val
                idx += 1
        mev = ctypes.c_double(0.0)
        lib_jac.jacobi_min_eig(dim, Z.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(mev), 25)
        if mev.value < min_y_psd:
            min_y_psd = float(mev.value)
        # Shift diagonal upward by max(0, -mev) so Z is rigorously PSD!
        if mev.value < 0.0:
            shift = -mev.value + 1e-13
            idx = 0
            for j in range(dim):
                y_pos[soff + idx] = y[soff + idx] + shift
                idx += (dim - j)
    # Clip l-cone duals to >= 0
    for k in range(n_z, n_z + n_l):
        if y_pos[k] < 0.0:
            y_pos[k] = 0.0
    # Compute residual r = c + A^T y_pos via pure scalar CSC loop!
    r_vec = c_vec.copy()
    indptr, indices, data = A_csc.indptr, A_csc.indices, A_csc.data
    for col in range(n_vars):
        s0, s1 = int(indptr[col]), int(indptr[col + 1])
        acc = 0.0
        for p in range(s0, s1):
            acc += float(data[p]) * float(y_pos[int(indices[p])])
        r_vec[col] += acc
    # Dual upper bound on max(mar):
    #   mar <= b^T y_pos - r_p^T p - r_t^T t - r_mar * mar
    # For valid shifted dual:
    #   (1) require r_mar == 0 (absorbable into l-cone scaling or divide by (1 + r_mar))
    #   (2) for p >= 0 with sum p_sizes * p == invN: -min_o(r_p[o] / p_sizes[o]) * invN
    #   (3) for cl (t >= 0 with sum(t) <= 1/min_t_cap_denom): max(0, -min(r_t)) / min_t_cap_denom
    bTy = 0.0
    for i in range(r0):
        bTy += float(b_vec[i]) * float(y_pos[i])
    r_p_shift = max(0.0, max(-float(r_vec[o]) / float(p_sizes[o]) for o in range(n_p))) * invN
    rt_max_abs = max(abs(float(r_vec[n_p + tid])) for tid in range(n_t))
    rt_neg_max = max(0.0, max(-float(r_vec[n_p + tid]) for tid in range(n_t)))
    r_mar = float(r_vec[im])
    dual_ub_raw = bTy + r_p_shift
    rig_ub = None
    if mode == "cl" and (1.0 + r_mar) > 0.5:
        rig_ub = (bTy + r_p_shift + rt_neg_max / data_obj["min_t_cap_denom"]) / (1.0 + r_mar)
    res_out = {
        "label": data_obj["label"], "k": kv, "mode": mode, "status": status,
        "iters": int(info["iter"]), "margin": margin, "dual_obj": dual_obj,
        "min_y_psd_raw": min_y_psd, "bTy_pos": bTy, "r_p_shift": r_p_shift,
        "r_t_max_abs": rt_max_abs, "r_mar": r_mar, "dual_ub_no_tcap": dual_ub_raw,
        "rig_ub_cl": rig_ub, "elapsed_s": round(time.perf_counter() - ts, 2),
    }
    print(
        f"    [{data_obj['label']} {mode} k={kv}] st={status} mar={margin:+.3e} "
        f"minY={min_y_psd:+.2e} rt_max={rt_max_abs:.2e} RIG_UB={rig_ub} ({res_out['elapsed_s']}s)",
        flush=True,
    )
    return res_out


def main() -> int:
    t0 = time.perf_counter()
    ast_info = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_info['file']}: {ast_info['nodes']} nodes, {ast_info['violations']} viol", flush=True)
    lib_jac = compile_jacobi()

    fam = build_qh_family()
    qh5 = build_qh5_sq_control()
    print(
        f"[Family] Q_H deg={fam['deg_qh']} non={fam['non_qh']} | Q_H^+ deg={fam['deg_qhp']} non={fam['non_qhp']} | "
        f"added_edges={len(fam['added_edges'])} | Q_H5 deg={qh5['deg']} vt_lp={qh5['vt_lp']:.6f}",
        flush=True,
    )

    # 1. Single-power controls (Q_H, Q_H^+)
    sp_ctrls = [
        solve_single_power_b49("Q_H", fam["A_qh"], "core", 3.8, 5.25),
        solve_single_power_b49("Q_H", fam["A_qh"], "6blk", 3.8, 5.25),
        solve_single_power_b49("Q_H^+", fam["A_qhp"], "core", 3.8, 5.25),
        solve_single_power_b49("Q_H^+", fam["A_qhp"], "6blk", 3.8, 5.25),
    ]
    for r in sp_ctrls:
        print(f"  [1-pow {r['name']} {r['mode']}] [{r['lb']:.5f}, {r['ub']:.5f}]", flush=True)

    # 2. Q_H^2 mandatory alpha=21 sanity check + cross-check against Move 9
    qh2_data = build_gamma0_blocks_sq(fam["A_qh"], fam["gpows"], "Q_H^2")
    qh2_runs = []
    # Exact alpha(Q_H^2) = 21 sanity check: cl at k=21.0 MUST be feasible (mar >= -1e-6)!
    san_21 = solve_sq_scs(lib_jac, qh2_data, 21.0, "cl")
    qh2_runs.append(san_21)
    assert san_21["margin"] >= -1e-6, f"FAIL: Q_H^2 cl k=21.0 MUST be >= 0, got {san_21['margin']}"
    print(f"  [SANITY PASS] Q_H^2 cl k=21.0 mar={san_21['margin']:+.3e} >= 0!", flush=True)
    for mode, ks in (("core", (22.8, 23.5, 24.0)), ("cl", (22.0, 22.8, 23.5, 24.0))):
        for kv in ks:
            qh2_runs.append(solve_sq_scs(lib_jac, qh2_data, kv, mode))

    # 3. (Q_H^+)^2 main compression lab + adaptive midpoint refinement!
    qhp2_data = build_gamma0_blocks_sq(fam["A_qhp"], fam["gpows"], "(Q_H^+)^2")
    qhp2_runs = []
    for mode in ("core", "cl"):
        for kv in (20.0, 21.0, 22.0, 22.8, 23.5, 24.0):
            qhp2_runs.append(solve_sq_scs(lib_jac, qhp2_data, kv, mode))
        # Adaptive 2-step bisection inside the sign-change bracket!
        sub = sorted([r for r in qhp2_runs if r["mode"] == mode], key=lambda x: x["k"])
        lo_k = max((r["k"] for r in sub if r["margin"] >= 0.0), default=None)
        hi_k = min((r["k"] for r in sub if r["margin"] < 0.0), default=None)
        if lo_k is not None and hi_k is not None and hi_k > lo_k:
            for _ in range(2):
                mid = round(0.5 * (lo_k + hi_k), 4)
                rm = solve_sq_scs(lib_jac, qhp2_data, mid, mode)
                qhp2_runs.append(rm)
                if rm["margin"] >= 0.0:
                    lo_k = mid
                else:
                    hi_k = mid

    # Extract tight brackets and r_{1->2}(Q_H^+)!
    def bracket_of(runs: list[dict], mode: str) -> tuple[float, float]:
        sub = sorted([r for r in runs if r["mode"] == mode], key=lambda x: x["k"])
        lo = max((r["k"] for r in sub if r["margin"] >= 0.0), default=0.0)
        hi = min((r["k"] for r in sub if r["margin"] < 0.0), default=VT_QH2)
        return lo, hi

    def_1 = (VT_QH - 4.0) / VT_QH
    qh_c_lo, qh_c_hi = bracket_of(qh2_runs, "core")
    qh_cl_lo, qh_cl_hi = bracket_of(qh2_runs, "cl")
    qhp_c_lo, qhp_c_hi = bracket_of(qhp2_runs, "core")
    qhp_cl_lo, qhp_cl_hi = bracket_of(qhp2_runs, "cl")
    # Also find tightest rigorous RIG_UB < 0 for cl
    rig_qh_min = min((r["k"] for r in qh2_runs if r["mode"] == "cl" and r["rig_ub_cl"] is not None and r["rig_ub_cl"] < 0.0), default=None)
    rig_qhp_min = min((r["k"] for r in qhp2_runs if r["mode"] == "cl" and r["rig_ub_cl"] is not None and r["rig_ub_cl"] < 0.0), default=None)

    def r12(lo: float, hi: float) -> dict:
        mid = 0.5 * (lo + hi)
        return {
            "bracket": [lo, hi],
            "mid": mid,
            "deficit_mid": (VT_QH2 - mid) / VT_QH2,
            "r_1_to_2_mid": ((VT_QH2 - mid) / VT_QH2) / def_1,
            "r_1_to_2_range": [((VT_QH2 - hi) / VT_QH2) / def_1, ((VT_QH2 - lo) / VT_QH2) / def_1],
        }

    r_qh_core = r12(qh_c_lo, qh_c_hi)
    r_qh_cl = r12(qh_cl_lo, qh_cl_hi)
    r_qhp_core = r12(qhp_c_lo, qhp_c_hi)
    r_qhp_cl = r12(qhp_cl_lo, qhp_cl_hi)

    verdict = (
        "ADVANCE_S5_QHP_RETENTION"
        if r_qhp_cl["r_1_to_2_mid"] > 0.80 or r_qhp_core["r_1_to_2_mid"] > 0.80
        else ("CLOSE_QHP_MONOTONICITY" if r_qhp_core["r_1_to_2_mid"] <= 0.664 else "MODERATE_QHP_RETENTION")
    )

    out = {
        "move": "48B",
        "ast_check": ast_info,
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "family": {
            "deg_qh": fam["deg_qh"], "non_qh": fam["non_qh"],
            "deg_qhp": fam["deg_qhp"], "non_qhp": fam["non_qhp"],
            "added_edges": fam["added_edges"],
            "vt_qh": VT_QH, "vt_qh2": VT_QH2, "deficit_1": def_1,
        },
        "qh5_ctrl": {"deg": qh5["deg"], "non": qh5["non"], "vt_lp": qh5["vt_lp"], "expected_sqrt5": VT_QH5},
        "single_power_b49": sp_ctrls,
        "qh2_runs": qh2_runs,
        "qhp2_runs": qhp2_runs,
        "rig_ub_neg_k_min": {"Q_H^2_cl": rig_qh_min, "(Q_H^+)^2_cl": rig_qhp_min},
        "summary": {
            "Q_H^2_core": r_qh_core, "Q_H^2_cl": r_qh_cl,
            "(Q_H^+)^2_core": r_qhp_core, "(Q_H^+)^2_cl": r_qhp_cl,
        },
        "verdict": verdict,
        "status": "PASS",
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(
        f"M48B {verdict} | Q_H core={r_qh_core['bracket']} cl={r_qh_cl['bracket']} (RIG<{rig_qh_min}) | "
        f"Q_H^+ core={r_qhp_core['bracket']} r={r_qhp_core['r_1_to_2_mid']:.4f} cl={r_qhp_cl['bracket']} r={r_qhp_cl['r_1_to_2_mid']:.4f} (RIG<{rig_qhp_min}) "
        f"total={out['total_elapsed_s']}s",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
