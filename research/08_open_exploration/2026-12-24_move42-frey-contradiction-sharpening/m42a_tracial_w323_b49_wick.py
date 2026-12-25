#!/usr/bin/env python3
r"""Move 42A (M42-A, wick 10c — STRICTLY ZERO-MATMUL assembly + [EXT-CONIC]):
  1. B49 synchronous 3-color tracial NPA-2 (ALWAYS chordal_decomposition_enable=False!)
     checking W32.3 window (2.109916, sqrt(5)] on:
       - Cbar_7^1 (7v), Cbar_7^2 (49v), Cbar_7^3 (343v? B_3-reduced!)
       - C_7^1 (7v ctrl), C_7^2 (49v ctrl)
       - H_9^2 (81v, Z_2^2-reduced)
  2. B46 open-interval check for 0 < p < 0.1238182:
     G_p partition-pinching floor 2^{p-1} * (5 + 2^p) on C_7 vs vartheta(C_7),
     plus C_5, Cbar_7, H_9, G_27 ratios.
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import os
import time
import warnings
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent
VT_C7 = 7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0))
VT_CBAR7 = 7.0 / VT_C7
SQRT5 = math.sqrt(5.0)
BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}


def ast_check(p: Path) -> None:
    t = ast.parse(p.read_text())
    vs = [n.lineno for n in ast.walk(t) if isinstance(n, ast.MatMult) or (isinstance(n, ast.Name) and n.id in BANNED_IDS) or (isinstance(n, ast.Attribute) and n.attr in BANNED_IDS)]
    assert not vs, f"AST violation: {vs}"


def solve_b49_cayley(name: str, q: int, d_dim: int, S_1d: set[int], lo: float, hi: float, use_scs: bool = False) -> dict:
    """Zero-matmul B49 tracial NPA-2 on Cayley strong power G^d_dim over Z_q^d_dim.
    Uses B_d = S_d rtimes Z_2^d orbit reduction (exact for all circulant strong powers!).
    """
    ts = time.perf_counter()
    pts = list(itertools.product(range(q), repeat=d_dim))
    N = len(pts)
    zero = (0,) * d_dim
    def sub_p(a, b): return tuple((a[c] - b[c]) % q for c in range(d_dim))
    def is_edge(d):
        if d == zero: return False
        for c in d:
            if c != 0 and c not in S_1d: return False
        return True
    def is_closed(d): return d == zero or is_edge(d)

    # Canonical B_d key for single diff vector d
    def cp_key(d): return tuple(sorted(min(x, q - x) for x in d))
    # Canonical B_d x {swap} key for unordered pair (a, b) in non0 x non0
    perms_d = list(itertools.permutations(range(d_dim)))
    def ct_key(a, b):
        best = None
        for p in perms_d:
            # Also try swapping a <-> b
            for u, v in ((a, b), (b, a)):
                cs = []
                for idx in p:
                    x, y = u[idx], v[idx]
                    sx, sy = (q - x) % q, (q - y) % q
                    cs.append(min((x, y), (sx, sy)))
                cand = tuple(sorted(cs))
                if best is None or cand < best:
                    best = cand
        return best

    non0 = [p for p in pts if not is_closed(p)]
    m = len(non0)
    pid = {p: i for i, p in enumerate(pts)}

    p_map = {}
    for p in non0:
        ck = cp_key(p)
        if ck not in p_map: p_map[ck] = len(p_map)
    n_p = len(p_map)
    p_cnt = np.zeros(n_p, dtype=np.float64)
    for p in non0: p_cnt[p_map[cp_key(p)]] += 1.0

    t_map = {}; t_of = {}
    for i, a in enumerate(non0):
        for j, b in enumerate(non0):
            if not is_closed(sub_p(b, a)):
                tk = ct_key(a, b)
                if tk not in t_map: t_map[tk] = len(t_map)
                t_of[(i, j)] = t_map[tk]
    n_t = len(t_map)

    p_grid = np.zeros((N, N), dtype=np.int32)
    for x in range(N):
        px = pts[x]
        for y in range(N):
            py = pts[y]
            d = sub_p(py, px)
            if x == y: p_grid[x, y] = 0
            elif is_edge(d): p_grid[x, y] = 1
            else: p_grid[x, y] = 2 + p_map[cp_key(d)]

    g_grid = np.zeros((m, m), dtype=np.int32)
    ps_grid = np.zeros((m, m), dtype=np.int32)
    for i, a in enumerate(non0):
        ia = pid[a]
        for j, b in enumerate(non0):
            ib = pid[b]
            ps_grid[i, j] = p_grid[ia, ib]
            if i == j: g_grid[i, j] = 1 + p_map[cp_key(a)]
            elif (i, j) in t_of: g_grid[i, j] = 1 + n_p + t_of[(i, j)]
            else: g_grid[i, j] = 0

    # Unique row-sum constraints (one per p-orbit rep!)
    u_reps = {}
    for i, a in enumerate(non0):
        oa = p_map[cp_key(a)]
        if oa not in u_reps: u_reps[oa] = i
    row_terms = []
    for oa in range(n_p):
        i = u_reps[oa]
        cnt = np.zeros(n_t, dtype=np.float64)
        for j in range(m):
            if (i, j) in t_of: cnt[t_of[(i, j)]] += 1.0
        nz = np.where(cnt > 0)[0]
        row_terms.append((oa, nz, cnt[nz]))

    J_N = np.ones((N, N), dtype=np.float64)

    def feas(kv: float) -> tuple[bool, str]:
        pv = cp.Variable(n_p, nonneg=True)
        tv = cp.Variable(n_t, nonneg=True)
        pe = cp.hstack([1.0, 0.0, pv])
        te = cp.hstack([0.0, pv, tv])
        Pm = pe[p_grid]; Gm = te[g_grid]; Psm = pe[ps_grid]
        cons = [
            cp.sum(cp.multiply(p_cnt, pv)) == kv - 1.0,
            Pm >> 0, N * Pm - kv * J_N >> 0, Gm >> 0, Psm - Gm >> 0,
        ]
        for oa, nz, wt in row_terms:
            if len(nz) > 0:
                cons.append(cp.sum(cp.multiply(wt, tv[nz])) == (kv - 2.0) * pv[oa])
            else:
                cons.append((kv - 2.0) * pv[oa] == 0.0)
        pr = cp.Problem(cp.Minimize(0.0), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore", UserWarning)
            if not use_scs:
                try:
                    pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
                except cp.SolverError:
                    pr.solve(solver=cp.SCS, eps=1e-6, max_iters=12000)
            else:
                pr.solve(solver=cp.SCS, eps=1e-6, max_iters=12000)
        st = str(pr.status)
        return (st in ("optimal", "optimal_inaccurate") and pr.value is not None), st

    a, b = lo, hi
    ok_a, st_a = feas(a); ok_b, st_b = feas(b)
    if ok_a and not ok_b:
        for _ in range(14):
            mid = 0.5 * (a + b)
            om, _ = feas(mid)
            if om: a = mid
            else: b = mid
    res = {
        "name": name, "N": N, "m": m, "n_p": n_p, "n_t": n_t,
        "ok_lo": ok_a, "st_lo": st_a, "ok_hi": ok_b, "st_hi": st_b,
        "lb": round(a, 6), "ub": round(b, 6),
        "root_lb": round(a ** (1.0 / d_dim), 6), "root_ub": round(b ** (1.0 / d_dim), 6),
        "elapsed_s": round(time.perf_counter() - ts, 2),
    }
    print(f"  [B49 {name}] [{res['lb']}, {res['ub']}] root=[{res['root_lb']}, {res['root_ub']}] (n_p={n_p}, n_t={n_t}, lo={st_a}, hi={st_b}, {res['elapsed_s']}s)", flush=True)
    return res


def solve_b49_general_h9_single(adj: np.ndarray, name: str, lo: float, hi: float) -> dict:
    """Zero-matmul B49 on general small graph (H_9: 9v, H_8: 8v, Cbar_7^1: 7v)."""
    ts = time.perf_counter()
    N = adj.shape[0]
    # Exact vertex-indexed 3-color synchronous moment matrix (N x N + per-vertex localizing)
    # p[u, v] = Pr[u,v in I] * (N / k) => sum_{u,v} X[u,v] = k^2 / N? Better: X[u,v] = Pr[u,v in I]!
    # Variables: p_u = X[u,u], X[u,v] (u < v, non-edge), T[u,v,w] (u<v<w, independent triple!)
    def feas(kv: float) -> tuple[bool, str]:
        p = cp.Variable(N, nonneg=True)
        # Edge mask
        ne_pairs = [(i, j) for i in range(N) for j in range(i + 1, N) if adj[i, j] == 0]
        ne_id = {pr: idx for idx, pr in enumerate(ne_pairs)}
        xv = cp.Variable(len(ne_pairs), nonneg=True)
        # Build X (N x N) with p on diag, xv on non-edges, 0 on edges
        ext_x = cp.hstack([0.0, p, xv])
        xg = np.zeros((N, N), dtype=np.int32)
        for i in range(N):
            xg[i, i] = 1 + i
            for j in range(i + 1, N):
                if (i, j) in ne_id:
                    xg[i, j] = xg[j, i] = 1 + N + ne_id[(i, j)]
        Xm = ext_x[xg]
        # Independent triples
        triples = []
        tr_id = {}
        for i in range(N):
            for j in range(i + 1, N):
                if adj[i, j]: continue
                for k in range(j + 1, N):
                    if adj[i, k] or adj[j, k]: continue
                    tr_id[(i, j, k)] = len(triples)
                    triples.append((i, j, k))
        tv = cp.Variable(len(triples), nonneg=True)
        ext_t = cp.hstack([0.0, p, xv, tv])
        # Variance-covariance Schur complement: [[1, p^T], [p, Xm]] >> 0!
        M_cov = cp.bmat([[cp.Constant(np.array([[1.0]])), cp.reshape(p, (1, N), order="C")], [cp.reshape(p, (N, 1), order="C"), Xm]])
        # Fix covariance with sum p = kv: [[1, p^T], [p, Xm]] >> 0 holds because E[(1, 1_u)(1, 1_u)^T] = [[1, p^T], [p, Xm]]!
        cons = [cp.sum(p) == kv, M_cov >> 0]
        # Fix covariance with sum p = kv: [[1, p^T], [p, Xm]] >> 0 holds because E[(1, 1_u)(1, 1_u)^T] = [[1, p^T], [p, Xm]]!
        for i in range(N):
            idxs = [ne_id[(min(i, j), max(i, j))] for j in range(N) if j != i and adj[i, j] == 0]
            cons.append(p[i] + cp.sum(xv[idxs]) == kv * p[i])
        # Per-vertex localizing matrix E_i >> 0 and Xm - E_i >> 0
        for i in range(N):
            nb = [j for j in range(N) if j != i and adj[i, j] == 0]
            m_i = len(nb)
            if m_i == 0: continue
            eg = np.zeros((m_i, m_i), dtype=np.int32)
            pg = np.zeros((m_i, m_i), dtype=np.int32)
            for a_idx, u in enumerate(nb):
                pg[a_idx, a_idx] = 1 + u
                eg[a_idx, a_idx] = 1 + N + ne_id[(min(i, u), max(i, u))]
                for b_idx in range(a_idx + 1, m_i):
                    v = nb[b_idx]
                    if adj[u, v] == 0:
                        pg[a_idx, b_idx] = pg[b_idx, a_idx] = 1 + N + ne_id[(min(u, v), max(u, v))]
                        t_key = tuple(sorted((i, u, v)))
                        eg[a_idx, b_idx] = eg[b_idx, a_idx] = 1 + N + len(ne_pairs) + tr_id[t_key]
            Em = ext_t[eg]
            Psub = ext_x[pg]
            cons.append(Em >> 0)
            cons.append(Psub - Em >> 0)
            # Triple row-sum for (i, u): sum_v T[i,u,v] == (kv - 2) * X[i,u]
            for a_idx, u in enumerate(nb):
                t_list = [tr_id[tuple(sorted((i, u, v)))] for v in nb if v != u and adj[u, v] == 0]
                if t_list:
                    cons.append(cp.sum(tv[t_list]) == (kv - 2.0) * xv[ne_id[(min(i, u), max(i, u))]])
                else:
                    cons.append((kv - 2.0) * xv[ne_id[(min(i, u), max(i, u))]] == 0.0)
        pr = cp.Problem(cp.Minimize(0.0), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore", UserWarning)
            pr.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        st = str(pr.status)
        return (st in ("optimal", "optimal_inaccurate") and pr.value is not None), st

    a, b = lo, hi
    ok_a, st_a = feas(a); ok_b, st_b = feas(b)
    if ok_a and not ok_b:
        for _ in range(14):
            mid = 0.5 * (a + b)
            om, _ = feas(mid)
            if om: a = mid
            else: b = mid
    res = {"name": name, "N": N, "lb": round(a, 6), "ub": round(b, 6), "ok_lo": ok_a, "ok_hi": ok_b, "elapsed_s": round(time.perf_counter() - ts, 2)}
    print(f"  [B49-gen {name}] [{res['lb']}, {res['ub']}] (lo={st_a}, hi={st_b}, {res['elapsed_s']}s)", flush=True)
    return res


def b46_open_interval_sweep() -> dict:
    """Bucket 46 open interval 0 < p < 0.1238182: exact partition-pinching floor 2^{p-1}*(5+2^p)."""
    # Exact analytical formula from Bucket 46 (atlas_query): G_p(C_7) >= 2^{p-1} * (5 + 2^p)
    # Wait: verify crossing point! Solve 2^{p-1} * (5 + 2^p) == vt(C_7)!
    def floor_c7(p: float) -> float: return (2.0 ** (p - 1.0)) * (5.0 + 2.0 ** p)
    def floor_c5(p: float) -> float: return (2.0 ** (p - 1.0)) * (3.0 + 2.0 ** p)
    # For Cbar_7: partition V(Cbar_7) into 3 cliques/IS -> alpha(Cbar_7)=2, clique cover=3 -> (2, 2, 3) => 2^{p-1}*(2+2*2^p)?
    # Check exact threshold where floor_c7(p) == vt_c7
    lo, hi = 0.0, 0.2
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if floor_c7(mid) < VT_C7: lo = mid
        else: hi = mid
    p_cross = 0.5 * (lo + hi)
    grid = [0.001, 0.01, 0.05, 0.08, 0.10, 0.12, p_cross, 0.1238182, 0.15, 0.25, 0.5, 1.0]
    rows = []
    for p in grid:
        fc7 = floor_c7(p)
        fc5 = floor_c5(p)
        rows.append({
            "p": round(p, 7),
            "pinch_floor_C7": round(fc7, 6),
            "vs_vt_C7": round(fc7 - VT_C7, 6),
            "pinch_floor_C5": round(fc5, 6),
            "vs_sqrt5": round(fc5 - SQRT5, 6),
        })
    print(f"  [B46] exact crossing p*={p_cross:.7f} (floor_C7(0)={floor_c7(0):.4f}, floor_C5(0)={floor_c5(0):.4f})", flush=True)
    return {"p_cross": p_cross, "vt_c7": VT_C7, "grid": rows}


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    g_path = HERE / "move26_graphs.json"
    if not g_path.exists():
        g_path = HERE.parent / "2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz" / "move26_graphs.json"
    graphs = json.loads(g_path.read_text())

    print("=== Part 1: B49 W32.3 Complement Gate (chordal_decomposition_enable=False) ===", flush=True)
    S_c7 = {1, 6}
    S_cb7 = {2, 3, 4, 5}
    p1 = {
        "Cbar_7_1": solve_b49_cayley("Cbar_7_1", 7, 1, S_cb7, 2.0, 2.35),
        "Cbar_7_2": solve_b49_cayley("Cbar_7_2", 7, 2, S_cb7, 4.0, 5.10),
        "C_7_2_ctrl": solve_b49_cayley("C_7_2_ctrl", 7, 2, S_c7, 10.0, 11.1),
        "H_9_1": solve_b49_general_h9_single(np.array(graphs["H_9"], dtype=np.int8), "H_9_1", 3.0, 3.35),
        "H_8_1": solve_b49_general_h9_single(np.array(graphs["H_8"], dtype=np.int8), "H_8_1", 3.0, 3.35),
    }
    print("\n=== Part 2: B46 Open-Interval Sweep (0 < p < 0.1238182) ===", flush=True)
    p2 = b46_open_interval_sweep()

    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "part1_b49_w323": p1, "part2_b46": p2}
    (HERE / "m42a_tracial_w323_b49_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 42A complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
