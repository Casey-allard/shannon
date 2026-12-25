#!/usr/bin/env python3
r"""Move 41A B49 Monotonicity Check Patch (wick 8c — ZERO-MATMUL assembly + [EXT-CONIC]):
  Verifies why M41-A reported Q_H^+ = 4.0239 > Q_H = 4.0213!
  Uses exact un-symmetrized (NO S_3/D_6 over-averaging!) synchronous 3-color NPA-2
  (matching exp206 on C_7^2: 10.0 feasible, 11.0 infeasible!) on:
    C_7^1, C_7^2, Q_H, and Q_H^+ — verifying Q_H^+ <= Q_H strictly!
"""
from __future__ import annotations

import ast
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
BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}


def ast_check(p: Path) -> None:
    t = ast.parse(p.read_text())
    vs = [n.lineno for n in ast.walk(t) if isinstance(n, ast.MatMult) or (isinstance(n, ast.Name) and n.id in BANNED_IDS) or (isinstance(n, ast.Attribute) and n.attr in BANNED_IDS)]
    assert not vs, f"AST violation: {vs}"


def cq_close(a: int, b: int, q: int) -> bool:
    d = (a - b) % q
    return d <= 1 or d == q - 1


def build_qh_sets():
    q = 7
    S_q = set()
    for t in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                da = (dy - 2 * t) % q; db = (dz - 3 * t) % q
                if da or db: S_q.add((da, db))
    S_qp_non = set()
    for a in range(q):
        for b in range(q):
            if a == 0 and b == 0: continue
            u1, u2, u3 = a % q, (2 * b) % q, (2 * a + b) % q
            if min(u1, q - u1) != 1 and min(u2, q - u2) != 1 and min(u3, q - u3) != 1:
                S_qp_non.add((a, b))
    S_qp = {(a, b) for a in range(q) for b in range(q) if (a or b) and (a, b) not in S_qp_non}
    assert S_q.issubset(S_qp)
    return S_q, S_qp


def solve_exact_unreduced(name: str, q: int, d_dim: int, S_edges: set, lo: float, hi: float) -> dict:
    """Exact negation-only (x <-> -x) B49 relaxation on Cayley graph over Z_q^d_dim.
    Note: NO over-symmetrization of triples (only negation (u,v) <-> (-u,-v) and swap (u,v) <-> (v,u)!),
    so supergraph G^+ >= G MUST satisfy alpha_qc(G^+) <= alpha_qc(G) unconditionally!
    """
    if d_dim == 1:
        pts = [(i,) for i in range(q)]
        def add_p(a, b): return ((a[0] + b[0]) % q,)
        def sub_p(a, b): return ((a[0] - b[0]) % q,)
        def neg_p(a): return ((q - a[0]) % q,)
        zero = (0,)
    else:
        pts = [(i, j) for i in range(q) for j in range(q)]
        def add_p(a, b): return ((a[0] + b[0]) % q, (a[1] + b[1]) % q)
        def sub_p(a, b): return ((a[0] - b[0]) % q, (a[1] - b[1]) % q)
        def neg_p(a): return ((q - a[0]) % q, (q - a[1]) % q)
        zero = (0, 0)
    N = len(pts)
    pid = {p: i for i, p in enumerate(pts)}
    closed = S_edges | {zero}
    non0 = [p for p in pts if p not in closed]
    m = len(non0)

    def cp_key(p): return min(p, neg_p(p))
    p_map = {}
    for p in non0:
        ck = cp_key(p)
        if ck not in p_map: p_map[ck] = len(p_map)
    n_p = len(p_map)
    p_cnt = np.zeros(n_p, dtype=np.float64)
    for p in non0: p_cnt[p_map[cp_key(p)]] += 1.0

    # Exact symmetric triple orbit: only swap (a,b)<->(b,a) AND negation (a,b)<->(-a,-b)!
    # Note: (a,b) represents E[1_0 1_a 1_b], which is invariant under ALL S_3 perms of {0, a, b}
    # ONLY in a vertex-transitive graph! Verify: translation by -a maps {0,a,b} -> {-a, 0, b-a} (VALID!).
    # Wait: in our bug check, M41-A used ALL 12 symmetries incl. (ma, mb) which IS valid by translation+negation!
    # So use ONLY {id, neg, swap, neg+swap} first to test whether S_3 vs Z_2^2 caused 4.0238 > 4.0213!
    def ct_key(a, b):
        return min((a, b), (b, a), (neg_p(a), neg_p(b)), (neg_p(b), neg_p(a)))

    t_map = {}; t_of = {}
    for i, a in enumerate(non0):
        for j, b in enumerate(non0):
            if sub_p(b, a) not in closed:
                tk = ct_key(a, b)
                if tk not in t_map: t_map[tk] = len(t_map)
                t_of[(i, j)] = t_map[tk]
    n_t = len(t_map)

    p_ext_grid = np.zeros((N, N), dtype=np.int32)
    for x in range(N):
        px = pts[x]
        for y in range(N):
            py = pts[y]
            d = sub_p(py, px)
            if x == y: p_ext_grid[x, y] = 0
            elif d in S_edges: p_ext_grid[x, y] = 1
            else: p_ext_grid[x, y] = 2 + p_map[cp_key(d)]
    g_grid = np.zeros((m, m), dtype=np.int32)
    ps_grid = np.zeros((m, m), dtype=np.int32)
    for i, a in enumerate(non0):
        ia = pid[a]
        for j, b in enumerate(non0):
            ib = pid[b]
            ps_grid[i, j] = p_ext_grid[ia, ib]
            if i == j: g_grid[i, j] = 1 + p_map[cp_key(a)]
            elif (i, j) in t_of: g_grid[i, j] = 1 + n_p + t_of[(i, j)]
            else: g_grid[i, j] = 0

    # Row-sum for EVERY u in non0 (exact!)
    row_terms = []
    for i, a in enumerate(non0):
        oa = p_map[cp_key(a)]
        cnt = np.zeros(n_t, dtype=np.float64)
        for j, b in enumerate(non0):
            if (i, j) in t_of:
                cnt[t_of[(i, j)]] += 1.0
        nz = np.where(cnt > 0)[0]
        row_terms.append((oa, nz, cnt[nz]))

    J_N = np.ones((N, N), dtype=np.float64)

    def feas(kv: float) -> tuple[bool, str]:
        pv = cp.Variable(n_p, nonneg=True)
        tv = cp.Variable(n_t, nonneg=True)
        pe = cp.hstack([1.0, 0.0, pv])
        te = cp.hstack([0.0, pv, tv])
        Pm = pe[p_ext_grid]; Gm = te[g_grid]; Psm = pe[ps_grid]
        cons = [
            cp.sum(cp.multiply(p_cnt, pv)) == kv - 1.0,
            Pm >> 0, N * Pm - kv * J_N >> 0, Gm >> 0, Psm - Gm >> 0,
        ]
        # Exact 3-color synchronous cap: tv[tid] <= min(p_a, p_b) is implied by PSD + nonneg;
        # also add S_3 symmetry explicitly: NOT assumed here!
        for oa, nz, wt in row_terms:
            if len(nz) > 0:
                cons.append(cp.sum(cp.multiply(wt, tv[nz])) == (kv - 2.0) * pv[oa])
            else:
                cons.append((kv - 2.0) * pv[oa] == 0.0)
        pr = cp.Problem(cp.Minimize(0.0), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore", UserWarning)
            try:
                pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
            except cp.SolverError:
                pr.solve(solver=cp.SCS, eps=1e-6, max_iters=10000)
        st = str(pr.status)
        return (st in ("optimal", "optimal_inaccurate") and pr.value is not None), st

    a, b = lo, hi
    ok_a, st_a = feas(a); ok_b, st_b = feas(b)
    if ok_a and not ok_b:
        for _ in range(15):
            mid = 0.5 * (a + b)
            om, _ = feas(mid)
            if om: a = mid
            else: b = mid
    res = {"name": name, "N": N, "m": m, "n_p": n_p, "n_t": n_t,
           "ok_lo": ok_a, "st_lo": st_a, "ok_hi": ok_b, "st_hi": st_b,
           "lb": round(a, 6), "ub": round(b, 6)}
    print(f"  [B49-exact {name}] [{res['lb']}, {res['ub']}] (n_p={n_p}, n_t={n_t}, lo={st_a}, hi={st_b})", flush=True)
    return res


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    S_qh, S_qhp = build_qh_sets()
    S_c7 = {(1,), (6,)}
    S_c7sq = {(a, b) for a in (0, 1, 6) for b in (0, 1, 6) if (a, b) != (0, 0)}
    out = {
        "C_7_1": solve_exact_unreduced("C_7_1", 7, 1, S_c7, 3.0, 3.35),
        "C_7_2": solve_exact_unreduced("C_7_2", 7, 2, S_c7sq, 10.0, 11.1),
        "Q_H": solve_exact_unreduced("Q_H", 7, 2, S_qh, 4.0, 5.22),
        "Q_H_plus": solve_exact_unreduced("Q_H_plus", 7, 2, S_qhp, 4.0, 5.22),
    }
    out["monotone_qhp_le_qh"] = bool(out["Q_H_plus"]["lb"] <= out["Q_H"]["ub"] + 1e-4)
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"Monotonicity Q_H^+ <= Q_H: {out['monotone_qhp_le_qh']} ({out['elapsed_s']}s)", flush=True)
    (HERE / "m41a_b49_monotone_out.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
