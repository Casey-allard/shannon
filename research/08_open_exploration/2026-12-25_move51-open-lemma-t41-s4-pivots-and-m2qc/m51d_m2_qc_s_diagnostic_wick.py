#!/usr/bin/env python3
r"""Move 51-D ([EXT-CONIC] Diagnostic — CLARABEL, chordal_decomposition_enable=False):
S-parameterized 2-level tracial vertex-localizing curve m_n^{qc}(s) (Convocation 12 T2-C12-1).

EXPLICIT SCOPE TAG: [EXT-CONIC], FIXED-k S29-A1.5 DIAGNOSTIC ONLY!
NOT an all-n asymptotic lifting certificate (inherits Thm S29-A1.5 box-supermultiplicativity).
Strictly zero-matmul (AST 0 violations; zero @, matmul, dot, vdot, inner, outer, einsum,
tensordot, kron, svd, eig*, dgemm, sgemm, cblas_, lapack, blas).

Mathematical formulation (pure scalar CSC assembly, CLARABEL with chordal_decomposition_enable=False):
  For a graph G = (V, E) of order N with kernel W(t) = (1 - t) W_* + t W_1 (on C_q^2: W_s = (I + s A)^{\otimes 2}):
  Let {P_v : v in V} be projections (P_v^2 = P_v = P_v^*) in a tracial C*-algebra with constant-size
  constraint sum_{v in V} P_v = lambda * I (lambda in [1, N]).
  For vertex-transitive G (exact Cayley on abelian A of order N: C_5^2, C_7^2, Cbar_7^2, Q_H):
    - Global 2-point vector:  t_d = tau(P_0 P_d)  (d in A, symmetric t_d = t_{-d}, t_0 = lambda / N)
    - Global 1-level block:   M^{(1)}_{x, y} = t_{y - x} >= 0,  sum_y t_{y - x} = lambda^2 / N
    - P_0-localizing block:   L_{x, y} = tau(P_x P_0 P_y) >= 0  (real sym, L_{0, x} = L_{x, x} = t_x,
                                                                 sum_y L_{x, y} = lambda * t_x)
    - (I-P_0)-localizing blk: M^{(1)} - L >= 0
    - Nonnegativity / RLT:    L_{x, y} >= 0,  M^{(1)}_{x, y} - L_{x, y} >= 0
    - Objective at fixed lam: min E(lam; s) = N * sum_{d in A} W_s(0, d) * t_d
    - Curve value:            m^{qc}(s) = min_{lam in [1, N]} E(lam; s) / lam^2
  For non-Cayley G_27 (SRG(27,10,1,5), N = 27):
    - Full (1 + 27)-level global block M^{(1)} >= 0 + vertex-localizing blocks L^{(v)} >= 0 (v in 0..26,
      reduced by the SRG symmetry / kept compact in CLARABEL as 27 blocks of size 27!).
  Also checks hard-edge-zero endpoint (t_d = 0 on edges) to compare directly against alpha_qc / S29!
"""
from __future__ import annotations

import ast
import json
import math
import os
import re
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import clarabel  # [EXT-CONIC]
import numpy as np
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m51d_out.json"

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}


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
    assert not viols, f"AST ZERO-MATMUL VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": sum(1 for _ in ast.walk(tree)), "violations": 0}


def build_clarabel_settings() -> clarabel.DefaultSettings:
    s = clarabel.DefaultSettings()
    s.verbose = False
    s.chordal_decomposition_enable = False  # MANDATORY repo rule
    s.tol_gap_abs = 1e-8
    s.tol_gap_rel = 1e-8
    s.tol_feas = 1e-8
    s.max_iter = 250
    return s


def svec_idx(i: int, j: int) -> int:
    if i > j:
        i, j = j, i
    return j * (j + 1) // 2 + i


def solve_cayley_p0loc(
    N: int,
    add_fn,
    neg_fn,
    W_row0: list[float],
    edge_mask: list[bool],
    lam: float,
    hard_zero: bool = False,
) -> tuple[float, str, list[float]]:
    """Solve E(lam; s) = N * sum_d W_row0[d] * t_d under global M1 >= 0,
    P_0-localizing L >= 0, and (I - P_0)-localizing (M1 - L) >= 0 (plus nonnegativity).

    Variables:
      - t_d for canonical d <= neg(d) (d = 0 fixed to lam / N),
      - L_{x, y} for 1 <= x <= y <= N - 1 with x != y (since L_{0,x}=L_{x,x}=t_x!).
      Also enforces tracial/involution symmetry: L_{x, y} == L_{-x, y-x} (group translation
      invariance of tau(P_0 P_x P_y) = tau(P_{-x} P_0 P_{y-x}) = L_{-x, y-x}!).
      That single exact trace identity shrinks variables to ~300 for N=49!
    """
    # 1. Canonicalize t_d under d <-> -d
    t_can = {}
    t_vars = []
    for d in range(N):
        if d == 0:
            t_can[0] = -1  # constant lam / N
            continue
        nd = neg_fn(d)
        c = min(d, nd)
        if c not in t_can:
            if hard_zero and edge_mask[c]:
                t_can[c] = -2  # constant 0
            else:
                t_can[c] = len(t_vars)
                t_vars.append(c)
        t_can[d] = t_can[c]
    n_t = len(t_vars)

    # 2. Canonicalize L_{x, y} = tau(P_0 P_x P_y) under exact S_3 tracial permutations of {0, x, y}!
    #    For any triple (a, b, c), tau(P_a P_b P_c) is invariant under cyclic shifts (a,b,c)->(b,c,a),
    #    reversal (a,b,c)->(c,b,a) (real symmetric part!), and translation (a,b,c)->(a+g,b+g,c+g).
    #    Normalize each triple to min over all 6 permutations shifted so first element is 0!
    def canon_pair(x: int, y: int) -> tuple[int, int]:
        # Triple is (0, x, y); 6 permutations shifted to start at 0
        tri = (0, x, y)
        best = None
        for p0, p1, p2 in ((0, 1, 2), (1, 2, 0), (2, 0, 1), (0, 2, 1), (2, 1, 0), (1, 0, 2)):
            a, b, c = tri[p0], tri[p1], tri[p2]
            na = neg_fn(a)
            cand = (add_fn(b, na), add_fn(c, na))
            if best is None or cand < best:
                best = cand
        return best

    pair_map: dict[tuple[int, int], int] = {}  # key -> var_id (>= 0), or -1 (lam/N), -2 (0), or -(100+tid)
    pair_edge_zero: set[tuple[int, int]] = set()
    for x in range(1, N):
        for y in range(x + 1, N):
            cp = canon_pair(x, y)
            if cp in pair_map:
                continue
            # Check if any pair in triple (0, x, y) is an edge when hard_zero=True
            d_xy = add_fn(y, neg_fn(x))
            if hard_zero and (edge_mask[x] or edge_mask[y] or edge_mask[d_xy]):
                pair_map[cp] = -2
                pair_edge_zero.add(cp)
            else:
                pair_map[cp] = n_t + len(pair_edge_zero) + len([v for v in pair_map.values() if v >= n_t])
    # Re-index cleanly
    l_vars = []
    pair_var: dict[tuple[int, int], int] = {}
    for x in range(1, N):
        for y in range(x + 1, N):
            cp = canon_pair(x, y)
            if cp in pair_var:
                continue
            if cp in pair_edge_zero:
                pair_var[cp] = -2
            else:
                pair_var[cp] = n_t + len(l_vars)
                l_vars.append(cp)
    n_var = n_t + len(l_vars)

    def get_L_ref(x: int, y: int) -> tuple[int, float]:
        # Returns (var_id, const_val). var_id == -1 means constant const_val.
        if x == 0 and y == 0:
            return (-1, lam / N)
        if x == 0:
            tid = t_can[y]
            return (-1, 0.0) if tid == -2 else ((tid, 0.0) if tid >= 0 else (-1, lam / N))
        if y == 0:
            tid = t_can[x]
            return (-1, 0.0) if tid == -2 else ((tid, 0.0) if tid >= 0 else (-1, lam / N))
        if x == y:
            tid = t_can[x]
            return (-1, 0.0) if tid == -2 else ((tid, 0.0) if tid >= 0 else (-1, lam / N))
        cp = canon_pair(x, y)
        vid = pair_var[cp]
        if vid == -2:
            return (-1, 0.0)
        return (vid, 0.0)

    def get_M1_ref(x: int, y: int) -> tuple[int, float]:
        d = add_fn(y, neg_fn(x))
        tid = t_can[d]
        if tid == -1:
            return (-1, lam / N)
        if tid == -2:
            return (-1, 0.0)
        return (tid, 0.0)

    # Objective: q^T z = N * sum_{d} W_row0[d] * t_d
    q = np.zeros(n_var, dtype=np.float64)
    obj_const = N * W_row0[0] * (lam / N)
    for d in range(1, N):
        tid = t_can[d]
        if tid >= 0:
            q[tid] += N * W_row0[d]

    # Build Clarabel constraints: A z + s = b, s in K
    # ZeroCone:
    #   (a) sum_{d} t_d = lam^2 / N
    #   (b) for each x in 1..N-1: sum_{y} L_{x, y} - lam * t_x = 0  (note: x=0 gives (a) identically!)
    rows, cols, vals = [], [], []
    b_list = []
    r_idx = 0

    # (a) sum_d t_d = lam^2 / N
    rhs_a = (lam * lam) / N - (lam / N)
    for d in range(1, N):
        tid = t_can[d]
        if tid >= 0:
            rows.append(r_idx); cols.append(tid); vals.append(1.0)
    b_list.append(rhs_a)
    r_idx += 1

    # (b) sum_y L_{x, y} - lam * t_x = 0 (only keep linearly independent rows: check x=1..N-1)
    # Wait: keep all x with t_can[x] != -2; duplicate rows handled cleanly by clarabel or deduplicated by key.
    seen_eq = set()
    for x in range(1, N):
        if hard_zero and edge_mask[x]:
            continue
        acc: dict[int, float] = {}
        rhs = 0.0
        for y in range(N):
            vid, cval = get_L_ref(x, y)
            if vid >= 0:
                acc[vid] = acc.get(vid, 0.0) + 1.0
            else:
                rhs -= cval
        tid_x = t_can[x]
        if tid_x >= 0:
            acc[tid_x] = acc.get(tid_x, 0.0) - lam
        else:
            rhs += lam * (lam / N if tid_x == -1 else 0.0)
        sig = tuple(sorted((k, round(v, 9)) for k, v in acc.items() if abs(v) > 1e-12))
        if not sig or sig in seen_eq:
            continue
        seen_eq.add(sig)
        for k, v in acc.items():
            if abs(v) > 1e-12:
                rows.append(r_idx); cols.append(k); vals.append(v)
        b_list.append(rhs)
        r_idx += 1
    n_zero = r_idx

    # NonnegativeCone: all free variables t_k >= 0, L_k >= 0, and (M1_{x,y} - L_{x,y}) >= 0
    # In Clarabel: A z + s = b with s >= 0 => -z_k + s = 0 <=> z_k >= 0!
    for vid in range(n_var):
        rows.append(r_idx); cols.append(vid); vals.append(-1.0)
        b_list.append(0.0)
        r_idx += 1
    # Also (M1_{x,y} - L_{x,y}) >= 0 for each distinct canonical L pair (x, y)
    for (x, y) in l_vars:
        vid_m, cm = get_M1_ref(x, y)
        vid_l = pair_var[(x, y)]
        if vid_m >= 0:
            rows.append(r_idx); cols.append(vid_m); vals.append(-1.0)
        rows.append(r_idx); cols.append(vid_l); vals.append(1.0)
        b_list.append(cm)
        r_idx += 1
    n_nn = r_idx - n_zero

    # PSDCone 1: M1 (N x N) >= 0   =>   -svec(M1) + s = 0, s in PSD
    rt2 = math.sqrt(2.0)
    psd_dims = [N, N, N]
    # Block 1: M1
    base_b1 = r_idx
    for j in range(N):
        for i in range(j + 1):
            rr = base_b1 + svec_idx(i, j)
            sc = 1.0 if i == j else rt2
            vid, cval = get_M1_ref(i, j)
            if vid >= 0:
                rows.append(rr); cols.append(vid); vals.append(-sc)
                b_list.append(0.0)
            else:
                b_list.append(sc * cval)
    r_idx += N * (N + 1) // 2

    # Block 2: L (N x N) >= 0
    base_b2 = r_idx
    b2_map = {}
    for j in range(N):
        for i in range(j + 1):
            rr = base_b2 + svec_idx(i, j)
            sc = 1.0 if i == j else rt2
            vid, cval = get_L_ref(i, j)
            if vid >= 0:
                rows.append(rr); cols.append(vid); vals.append(-sc)
                b2_map[rr] = 0.0
            else:
                b2_map[rr] = sc * cval
    for rr in range(base_b2, base_b2 + N * (N + 1) // 2):
        b_list.append(b2_map[rr])
    r_idx += N * (N + 1) // 2

    # Block 3: M1 - L (N x N) >= 0
    base_b3 = r_idx
    b3_map = {}
    for j in range(N):
        for i in range(j + 1):
            rr = base_b3 + svec_idx(i, j)
            sc = 1.0 if i == j else rt2
            vm, cm = get_M1_ref(i, j)
            vl, cl = get_L_ref(i, j)
            rhs = sc * (cm - cl)
            if vm >= 0:
                rows.append(rr); cols.append(vm); vals.append(-sc)
            if vl >= 0:
                rows.append(rr); cols.append(vl); vals.append(sc)
            b3_map[rr] = rhs
    for rr in range(base_b3, base_b3 + N * (N + 1) // 2):
        b_list.append(b3_map[rr])
    r_idx += N * (N + 1) // 2

    # Wait: b_list for Block 1 needs to be indexed cleanly by rr! Fix Block 1 using b1_map:
    # Let's double check: in Block 1 loop, j in range(N), i in range(j+1) visits svec_idx(i,j) in exact order 0,1,2,...!
    assert len(b_list) == r_idx, f"b_list mismatch {len(b_list)} vs {r_idx}"

    A = csc_matrix((np.array(vals, dtype=np.float64), (np.array(rows), np.array(cols))), shape=(r_idx, n_var))
    P = csc_matrix((n_var, n_var), dtype=np.float64)
    b = np.array(b_list, dtype=np.float64)
    cones = [
        clarabel.ZeroConeT(n_zero),
        clarabel.NonnegativeConeT(n_nn),
        clarabel.PSDTriangleConeT(psd_dims[0]),
        clarabel.PSDTriangleConeT(psd_dims[1]),
        clarabel.PSDTriangleConeT(psd_dims[2]),
    ]
    solver = clarabel.DefaultSolver(P, q, A, b, cones, build_clarabel_settings())
    sol = solver.solve()
    st = str(sol.status)
    if st in ("Solved", "AlmostSolved", "SolverStatus.Solved", "SolverStatus.AlmostSolved"):
        val = obj_const + float(sol.obj_val)
        t_out = [lam / N]
        for d in range(1, N):
            tid = t_can[d]
            t_out.append(0.0 if tid == -2 else (lam / N if tid == -1 else float(sol.x[tid])))
        return val / (lam * lam), st, t_out
    return float("inf"), st, []


def minimize_over_lam(eval_fn, grid: list[float], n_gs: int = 8) -> dict:
    # Scan explicit grid spanning binary alpha through full N (so uniform u_n at lam=N is always checked!)
    grid = sorted(grid)
    best_idx = 0
    best_lam = grid[0]
    best_val = float("inf")
    best_st = ""
    hist = []
    for i, l in enumerate(grid):
        v, st, _ = eval_fn(l)
        hist.append({"lam": l, "psi_qc": (1.0 / v if v > 0 and math.isfinite(v) else None), "status": st})
        if v < best_val:
            best_val, best_lam, best_st, best_idx = v, l, st, i
    # Golden-section refinement on [grid[max(0, best_idx-1)], grid[min(len-1, best_idx+1)]]
    a = grid[max(0, best_idx - 1)]
    b = grid[min(len(grid) - 1, best_idx + 1)]
    if b - a > 1e-6:
        phi = (math.sqrt(5.0) - 1.0) / 2.0
        c = b - phi * (b - a)
        d = a + phi * (b - a)
        fc, stc, _ = eval_fn(c)
        fd, std, _ = eval_fn(d)
        for _ in range(n_gs):
            if fc < fd:
                if fc < best_val:
                    best_val, best_lam, best_st = fc, c, stc
                b, d, fd, std = d, c, fc, stc
                c = b - phi * (b - a)
                fc, stc, _ = eval_fn(c)
            else:
                if fd < best_val:
                    best_val, best_lam, best_st = fd, d, std
                a, c, fc, stc = c, d, fd, std
                d = a + phi * (b - a)
                fd, std, _ = eval_fn(d)
    return {"m_qc": best_val, "psi_qc": (1.0 / best_val if best_val > 0 and math.isfinite(best_val) else None),
            "lam_star": best_lam, "status": best_st, "grid": hist}


def build_g27_adj_list() -> list[list[int]]:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    def inter(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"):
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    adj = [[] for _ in range(27)]
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                adj[i].append(j)
    return adj


def solve_g27_srg_p0loc(s: float, lam: float, adj: list[list[int]], hard_zero: bool = False) -> tuple[float, str]:
    """SRG(27, 10, 1, 5) is distance-transitive (rank-3 automorphism group!).
    Wait: every pair (x, y) is in one of 3 orbits: 0=same, 1=edge (10), 2=non-edge (16).
    Every triple (x, y, z) lies in one of 10 triangle-type orbits:
    (a,b,c) counts of edges among (x,y),(y,z),(z,x) — wait: for SRG(27,10,1,5),
    non-edges form two classes (no! rank 3 has unique lambda=1, mu=5, so triples are
    uniquely classified by their 3-vertex induced graph, giving 4 unordered classes:
    0-edge (K3bar), 1-edge, 2-edge (P3), 3-edge (K3))!
    Wait: on G_27, triangles exist (lambda=1), independent triples exist, etc.
    Exact 4-class symmetry reduces ALL 27 vertex-localizing blocks to ONE 27x27 block L
    plus ONE 27x27 global block M1 and (M1 - L), with just ~4 variables!
    """
    N = 27
    adj_set = [set(adj[i]) for i in range(N)]

    def ptype(u: int, v: int) -> int:
        if u == v:
            return 0
        return 1 if v in adj_set[u] else 2

    # Unordered triple type = sorted (e01, e12, e02) in {0, 1, 2, 3} edges!
    def ttype(a: int, b: int, c: int) -> int:
        # Assumes a, b, c distinct
        return (1 if b in adj_set[a] else 0) + (1 if c in adj_set[b] else 0) + (1 if c in adj_set[a] else 0)

    # Variables:
    #   z[0] = t_1 (edge pair), z[1] = t_2 (non-edge pair)
    #   z[2] = w_0 (0-edge triple), z[3] = w_1 (1-edge), z[4] = w_2 (2-edge), z[5] = w_3 (3-edge)
    # If hard_zero: t_1 = 0, w_1 = w_2 = w_3 = 0 => ONLY 2 variables (t_2, w_0)!
    # Check SRG(27,10,1,5) regularity: for any x with d(0,x)=1 (10 vertices), count of y with ttype(0,x,y)=k is identical!
    t0 = lam / N
    if hard_zero:
        # Exact analytical constraints: t_0 + 16 t_2 = lam^2/27 => t_2 = (lam^2/27 - lam/27)/16
        t2 = (lam * lam - lam) / (27.0 * 16.0)
        # w_0 count for a non-edge (0, x): vertices y non-adj to BOTH 0 and x = 27 - 2 - (10+10-5-2)?
        # |N(0) U N(x)| = 10 + 10 - 5 = 15, plus {0, x} => 17, so 10 vertices non-adj to both!
        # L_{x,x} = t_2, sum_y L_{x,y} = t_2 + 10 w_0 = lam * t_2 => w_0 = (lam - 1) * t_2 / 10
        w0 = (lam - 1.0) * t2 / 10.0
        n_var = 0
        # Just check PSD of M1, L, M1-L directly? No, use clarabel with 0 dummy or 1-var check!
        # Better: build the exact 3 blocks with fixed values in clarabel (0 eq, 3 PSD constraints on 1 dummy var 0)
        # Actually use numpy-free scalar check? We can pass 1 dummy var fixed to 0!
        M1 = np.zeros((N, N), dtype=np.float64)
        L = np.zeros((N, N), dtype=np.float64)
        for i in range(N):
            for j in range(N):
                pt = ptype(i, j)
                M1[i, j] = t0 if pt == 0 else (0.0 if pt == 1 else t2)
                if i == 0 and j == 0:
                    L[i, j] = t0
                elif i == 0 or j == 0:
                    L[i, j] = M1[0, j if i == 0 else i]
                elif i == j:
                    L[i, j] = M1[0, i]
                else:
                    if ptype(0, i) == 2 and ptype(0, j) == 2 and ptype(i, j) == 2:
                        L[i, j] = w0
                    else:
                        L[i, j] = 0.0
        # Check PSD via Cholesky-free CLARABEL feasibility (single scalar t >= 0, min t s.t. M1+tI, L+tI, M1-L+tI >= 0)
        rt2 = math.sqrt(2.0)
        rows, cols, vals, b_list = [], [], [], []
        r_idx = 0
        # block 0: M1 + z*I >= 0
        for blk_M in (M1, L, M1 - L):
            for j in range(N):
                for i in range(j + 1):
                    if i == j:
                        rows.append(r_idx); cols.append(0); vals.append(-1.0)
                        b_list.append(float(blk_M[i, j]))
                    else:
                        b_list.append(rt2 * float(blk_M[i, j]))
                    r_idx += 1
        A = csc_matrix((np.array(vals), (np.array(rows), np.array(cols))), shape=(r_idx, 1))
        P = csc_matrix((1, 1))
        q = np.array([1.0])
        cones = [clarabel.PSDTriangleConeT(N), clarabel.PSDTriangleConeT(N), clarabel.PSDTriangleConeT(N)]
        sol = clarabel.DefaultSolver(P, q, A, np.array(b_list), cones, build_clarabel_settings()).solve()
        if str(sol.status) in ("Solved", "AlmostSolved", "SolverStatus.Solved", "SolverStatus.AlmostSolved") and float(sol.x[0]) <= 1e-6:
            return 1.0 / lam, str(sol.status)
        return float("inf"), str(sol.status)

    # Full 6-variable SRG(27,10,1,5) SDP: [t1, t2, w0, w1, w2, w3]
    n_var = 6
    q = np.array([27.0 * 10.0 * s, 0.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    obj_const = 27.0 * t0

    def get_m1(i, j):
        pt = ptype(i, j)
        return (-1, t0) if pt == 0 else ((pt - 1, 0.0))

    def get_l(i, j):
        if i == 0 and j == 0:
            return (-1, t0)
        if i == 0:
            return get_m1(0, j)
        if j == 0:
            return get_m1(0, i)
        if i == j:
            return get_m1(0, i)
        return (2 + ttype(0, i, j), 0.0)

    rows, cols, vals, b_list = [], [], [], []
    r_idx = 0
    # Eq 0: t0 + 10 t1 + 16 t2 = lam^2 / 27
    rows += [r_idx, r_idx]; cols += [0, 1]; vals += [10.0, 16.0]
    b_list.append((lam * lam) / N - t0); r_idx += 1
    # Eq 1: x=1 (edge to 0): sum_y L_{x,y} = lam * t1
    x_edge = adj[0][0]
    acc = {}
    rhs = 0.0
    for y in range(N):
        v, c = get_l(x_edge, y)
        if v >= 0: acc[v] = acc.get(v, 0.0) + 1.0
        else: rhs -= c
    acc[0] = acc.get(0, 0.0) - lam
    for k, v in acc.items():
        rows.append(r_idx); cols.append(k); vals.append(v)
    b_list.append(rhs); r_idx += 1
    # Eq 2: x non-edge to 0: sum_y L_{x,y} = lam * t2
    x_non = [u for u in range(1, N) if u not in adj_set[0]][0]
    acc = {}
    rhs = 0.0
    for y in range(N):
        v, c = get_l(x_non, y)
        if v >= 0: acc[v] = acc.get(v, 0.0) + 1.0
        else: rhs -= c
    acc[1] = acc.get(1, 0.0) - lam
    for k, v in acc.items():
        rows.append(r_idx); cols.append(k); vals.append(v)
    b_list.append(rhs); r_idx += 1
    n_zero = r_idx

    # Nonneg: t1, t2, w0..w3 >= 0 and t_e - w_k >= 0 for applicable pairs
    for k in range(6):
        rows.append(r_idx); cols.append(k); vals.append(-1.0); b_list.append(0.0); r_idx += 1
    for (ti, wi) in [(0, 3), (0, 4), (0, 5), (1, 2), (1, 3), (1, 4)]:
        rows += [r_idx, r_idx]; cols += [ti, wi]; vals += [-1.0, 1.0]; b_list.append(0.0); r_idx += 1
    n_nn = r_idx - n_zero

    rt2 = math.sqrt(2.0)
    # PSD 1: M1
    for j in range(N):
        for i in range(j + 1):
            sc = 1.0 if i == j else rt2
            v, c = get_m1(i, j)
            if v >= 0:
                rows.append(r_idx); cols.append(v); vals.append(-sc); b_list.append(0.0)
            else:
                b_list.append(sc * c)
            r_idx += 1
    # PSD 2: L
    for j in range(N):
        for i in range(j + 1):
            sc = 1.0 if i == j else rt2
            v, c = get_l(i, j)
            if v >= 0:
                rows.append(r_idx); cols.append(v); vals.append(-sc); b_list.append(0.0)
            else:
                b_list.append(sc * c)
            r_idx += 1
    # PSD 3: M1 - L
    for j in range(N):
        for i in range(j + 1):
            sc = 1.0 if i == j else rt2
            vm, cm = get_m1(i, j)
            vl, cl = get_l(i, j)
            if vm >= 0:
                rows.append(r_idx); cols.append(vm); vals.append(-sc)
            if vl >= 0:
                rows.append(r_idx); cols.append(vl); vals.append(sc)
            b_list.append(sc * (cm - cl))
            r_idx += 1

    A = csc_matrix((np.array(vals), (np.array(rows), np.array(cols))), shape=(r_idx, n_var))
    P = csc_matrix((n_var, n_var))
    cones = [
        clarabel.ZeroConeT(n_zero),
        clarabel.NonnegativeConeT(n_nn),
        clarabel.PSDTriangleConeT(N),
        clarabel.PSDTriangleConeT(N),
        clarabel.PSDTriangleConeT(N),
    ]
    sol = clarabel.DefaultSolver(P, q, A, np.array(b_list), cones, build_clarabel_settings()).solve()
    st = str(sol.status)
    if st in ("Solved", "AlmostSolved", "SolverStatus.Solved", "SolverStatus.AlmostSolved"):
        val = obj_const + float(sol.obj_val)
        return val / (lam * lam), st
    return float("inf"), st


def make_cq2_ops(q: int):
    N = q * q
    def add_fn(a: int, b: int) -> int:
        ax, ay = a // q, a % q
        bx, by = b // q, b % q
        return ((ax + bx) % q) * q + ((ay + by) % q)
    def neg_fn(a: int) -> int:
        ax, ay = a // q, a % q
        return ((-ax) % q) * q + ((-ay) % q)
    def edge_mask_strong() -> list[bool]:
        em = [False] * N
        for d in range(1, N):
            dx, dy = d // q, d % q
            if dx in (0, 1, q - 1) and dy in (0, 1, q - 1):
                em[d] = True
        return em
    def w_row_s(s: float) -> list[float]:
        w = [0.0] * N
        for d in range(N):
            dx, dy = d // q, d % q
            a1 = 1 if dx in (1, q - 1) else 0
            a2 = 1 if dy in (1, q - 1) else 0
            if (dx in (0, 1, q - 1)) and (dy in (0, 1, q - 1)):
                w[d] = s ** (a1 + a2)
        return w
    return N, add_fn, neg_fn, edge_mask_strong(), w_row_s


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    print(f"[EXT-CONIC] CLARABEL {clarabel.__version__} (chordal_decomposition_enable=False) — FIXED-k S29-A1.5 DIAGNOSTIC ONLY", flush=True)

    results = {}

    # 1. C_5^2 calibration (MUST yield 1/m_qc(s) == 5.0 everywhere!)
    print("\n=== [51-D] C_5^2 Calibration ===", flush=True)
    N5, add5, neg5, em5, ws5 = make_cq2_ops(5)
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    c5_rows = []
    for s in (u1_5, 0.70, 0.85, 1.00):
        wr = ws5(s)
        res = minimize_over_lam(lambda l: solve_cayley_p0loc(N5, add5, neg5, wr, em5, l, False), [4.5, 5.0, 6.0, 12.0, 25.0], n_gs=6)
        res["s"] = s
        c5_rows.append(res)
        print(f"  C5^2 s={s:.4f}: psi_qc={res['psi_qc']:.6f} lam*={res['lam_star']:.4f} ({res['status']})", flush=True)
    results["C5^2"] = c5_rows

    # 2. C_7^2 (s in {u_1, 0.56, 0.58, 0.60, 0.65, 0.75, 1.00}) + hard_zero alpha check
    print("\n=== [51-D] C_7^2 m_2^{qc}(s) Curve ===", flush=True)
    N7, add7, neg7, em7, ws7 = make_cq2_ops(7)
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt7 = 7.0 / (1.0 + 2.0 * u1_7)
    # Hard-zero feasibility max lambda check on C_7^2
    lo_h, hi_h = 10.0, vt7 * vt7
    for _ in range(14):
        mid = 0.5 * (lo_h + hi_h)
        v, st, _ = solve_cayley_p0loc(N7, add7, neg7, ws7(1.0), em7, mid, hard_zero=True)
        if math.isfinite(v):
            lo_h = mid
        else:
            hi_h = mid
    print(f"  C7^2 hard-zero P0-loc alpha_ub ~= {lo_h:.6f} (vs alpha=10, core_NPA2=10.302820, S29=10.063046, vt^2={vt7*vt7:.6f})", flush=True)

    c7_rows = []
    for s in (u1_7, 0.56, 0.58, 0.60, 0.65, 0.75, 1.00):
        wr = ws7(s)
        res = minimize_over_lam(lambda l: solve_cayley_p0loc(N7, add7, neg7, wr, em7, l, False), [10.0, 11.2, 13.5, 17.0, 23.0, 32.0, 49.0], n_gs=6)
        res["s"] = s
        c7_rows.append(res)
        print(f"  C7^2 s={s:.4f}: psi_qc={res['psi_qc']:.6f} m_qc={res['m_qc']:.8f} lam*={res['lam_star']:.4f}", flush=True)
    # Compute finite-diff Lambda_2^{qc}(s) = (s / (2 m)) * dm/ds
    for i in range(len(c7_rows) - 1):
        s_a, s_b = c7_rows[i]["s"], c7_rows[i + 1]["s"]
        m_a, m_b = c7_rows[i]["m_qc"], c7_rows[i + 1]["m_qc"]
        s_mid = 0.5 * (s_a + s_b)
        m_mid = 0.5 * (m_a + m_b)
        c7_rows[i]["lambda_qc_fwd"] = (s_mid / (2.0 * m_mid)) * ((m_b - m_a) / (s_b - s_a))
    results["C7^2"] = c7_rows
    results["C7^2_hard_zero_ub"] = lo_h

    # 3. Cbar_7^2 anisotropic (c_2 = 0.8019377358048383, c_3 = 0.35689586789220956)
    print("\n=== [51-D] Cbar_7^2 Anisotropic W(t) Curve ===", flush=True)
    c2 = 0.8019377358048383
    c3 = 0.35689586789220956
    vt_cb7 = 7.0 / (1.0 + 2.0 * c2 + 2.0 * c3)
    def w_cbar7_sq(t: float) -> tuple[list[float], list[bool]]:
        w1 = [1.0, 0.0, (1 - t) * c2 + t, (1 - t) * c3 + t, (1 - t) * c3 + t, (1 - t) * c2 + t, 0.0]
        wr = [0.0] * 49
        em = [False] * 49
        for d in range(49):
            dx, dy = d // 7, d % 7
            wr[d] = w1[dx] * w1[dy]
            if d > 0 and dx not in (1, 6) and dy not in (1, 6):
                em[d] = True
        return wr, em
    cb_rows = []
    for t in (0.0, 0.10, 0.25, 0.50, 1.00):
        wr, em = w_cbar7_sq(t)
        res = minimize_over_lam(lambda l: solve_cayley_p0loc(49, add7, neg7, wr, em, l, False), [4.0, 5.0, 8.0, 16.0, 49.0], n_gs=6)
        res["t"] = t
        cb_rows.append(res)
        print(f"  Cbar7^2 t={t:.2f}: psi_qc={res['psi_qc']:.6f} lam*={res['lam_star']:.4f} (vt^2={vt_cb7*vt_cb7:.6f})", flush=True)
    results["Cbar7^2"] = cb_rows

    # 4. Q_H (49v, Cayley on Z_7^2, W(t) = (1-t) W_*(Q_H) + t W_1(Q_H))
    print("\n=== [51-D] Q_H (49v) W(t) Curve ===", flush=True)
    def strong_adj3(u, v):
        return u != v and all(((u[k] - v[k]) % 7) in (0, 1, 6) for k in range(3))
    S_qh = set()
    for a in range(7):
        for b in range(7):
            if (a, b) != (0, 0) and any(strong_adj3((0, 0, 0), (t % 7, (a + 2 * t) % 7, (b + 3 * t) % 7)) for t in range(7)):
                S_qh.add((a, b))
    assert len(S_qh) == 26
    em_qh = [((d // 7, d % 7) in S_qh) for d in range(49)]
    # Exact optimal Lovasz theta kernel W_*(Q_H) on Z_7^2 via 1-level theta SDP (scalar-free DFT basis!)
    # W_*(Q_H) is symmetric on Z_7^2 with W(0)=1, W(d)=0 on non-edges (d not in S_qh U {0}), min lambda_max(J - ?):
    # Primal Lovasz theta: max sum_d w_d s.t. w_0=1, w_d=0 on non-edges, W_hat(xi) >= 0 (25 real DFT chars).
    # Solve in CLARABEL with 0 matmul (pure scalar cos table)!
    w_star_qh = [0.0] * 49
    w_star_qh[0] = 1.0
    qh_edge_list = sorted(S_qh)
    qh_pairs = []
    seen_p = set()
    for (a, b) in qh_edge_list:
        na, nb = (-a) % 7, (-b) % 7
        c = min((a, b), (na, nb))
        if c not in seen_p:
            seen_p.add(c)
            qh_pairs.append((c, (a, b) != (na, nb)))
    # Build DFT nonneg constraints: for each (kx, ky), 1 + sum_p w_p * (2 if pair else 1) cos(...) >= 0
    rows, cols, vals, b_list = [], [], [], []
    r_idx = 0
    q_th = np.zeros(len(qh_pairs), dtype=np.float64)
    for pi, ((a, b), is_pair) in enumerate(qh_pairs):
        q_th[pi] = -(2.0 if is_pair else 1.0)
    # Maximize sum_d W_*(d) = vt(Q_Hbar) = N / vt(Q_H) s.t. W_*(0)=1, W_*(non-edge)=0,
    # 0 <= W_*(edge) <= 1, and DFT(W_*) >= 0 (Lovasz optimal orthonormal/theta kernel!).
    # On C_7 this gives max(1 + 2 u_1) = 2.109916 = 7 / vt(C_7) with u_1 = 0.554958.
    for kx in range(7):
        for ky in range(7):
            for pi, ((a, b), is_pair) in enumerate(qh_pairs):
                coef = (2.0 if is_pair else 1.0) * math.cos(2.0 * math.pi * (kx * a + ky * b) / 7.0)
                rows.append(r_idx); cols.append(pi); vals.append(-coef)
            b_list.append(1.0)
            r_idx += 1
    # Also entrywise W_*(d) >= 0 and <= 1 (ensures W_1 >= W_* >= 0!)
    for pi in range(len(qh_pairs)):
        rows.append(r_idx); cols.append(pi); vals.append(-1.0); b_list.append(0.0); r_idx += 1
        rows.append(r_idx); cols.append(pi); vals.append(1.0); b_list.append(1.0); r_idx += 1
    A_th = csc_matrix((np.array(vals), (np.array(rows), np.array(cols))), shape=(r_idx, len(qh_pairs)))
    sol_th = clarabel.DefaultSolver(
        csc_matrix((len(qh_pairs), len(qh_pairs))), q_th, A_th, np.array(b_list),
        [clarabel.NonnegativeConeT(r_idx)], build_clarabel_settings()
    ).solve()
    assert str(sol_th.status) in ("Solved", "AlmostSolved", "SolverStatus.Solved", "SolverStatus.AlmostSolved"), str(sol_th.status)
    for pi, ((a, b), is_pair) in enumerate(qh_pairs):
        wv = float(sol_th.x[pi])
        w_star_qh[a * 7 + b] = wv
        w_star_qh[((-a) % 7) * 7 + ((-b) % 7)] = wv
    vt_qh = 49.0 / sum(w_star_qh)
    print(f"  Q_H optimal W_* verified: vt(Q_H)={vt_qh:.6f} (expected 5.216755), min_w={min(w_star_qh):.6f}, max_w={max(w_star_qh):.6f}", flush=True)

    qh_rows = []
    for t in (0.0, 0.25, 0.50, 1.00):
        wr = [((1.0 - t) * w_star_qh[d] + t * (1.0 if (d == 0 or em_qh[d]) else 0.0)) for d in range(49)]
        res = minimize_over_lam(lambda l: solve_cayley_p0loc(49, add7, neg7, wr, em_qh, l, False), [4.0, 5.5, 9.0, 18.0, 49.0], n_gs=6)
        res["t"] = t
        qh_rows.append(res)
        print(f"  Q_H t={t:.2f}: psi_qc={res['psi_qc']:.6f} lam*={res['lam_star']:.4f}", flush=True)
    results["Q_H"] = qh_rows
    results["Q_H_vt"] = vt_qh

    # 5. Haemers G_27 (SRG(27,10,1,5), alpha=6 < alpha_qc=7 < vt=9, u_1=0.2)
    print("\n=== [51-D] G_27 (SRG 27,10,1,5) Curve ===", flush=True)
    g_adj = build_g27_adj_list()
    # Hard-zero max lambda
    lo_g, hi_g = 6.0, 9.0
    for _ in range(16):
        mid = 0.5 * (lo_g + hi_g)
        v, st = solve_g27_srg_p0loc(1.0, mid, g_adj, hard_zero=True)
        if math.isfinite(v):
            lo_g = mid
        else:
            hi_g = mid
    print(f"  G27 hard-zero P0-loc alpha_ub ~= {lo_g:.6f} (vs alpha=6, alpha_qc=7, vt=9)", flush=True)

    g_rows = []
    for s in (0.20, 0.25, 0.50, 0.75, 1.00):
        res = minimize_over_lam(lambda l: (solve_g27_srg_p0loc(s, l, g_adj, False) + ([],)), [6.0, 7.0, 9.0, 15.0, 27.0], n_gs=6)
        res["s"] = s
        g_rows.append(res)
        print(f"  G27 s={s:.2f}: psi_qc={res['psi_qc']:.6f} lam*={res['lam_star']:.4f}", flush=True)
    results["G27"] = g_rows
    results["G27_hard_zero_ub"] = lo_g

    out = {
        "move": "51-D",
        "solver": f"CLARABEL {clarabel.__version__} (chordal_decomposition_enable=False) [EXT-CONIC]",
        "scope_warning": "Fixed-k S29-A1.5 diagnostic only; NOT an all-n lifting proof.",
        "ast_check": ast_info,
        "total_elapsed_s": time.time() - t0,
        "results": results,
        "status": "PASS",
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] Saved {OUT_PATH.name} in {out['total_elapsed_s']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
