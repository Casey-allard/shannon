#!/usr/bin/env python3
"""Move 11b (T1-C4-2 surviving sliver, Seam S4 x S6):
  Part A: Weighted C_5[q] & C_5[q]^2 exact constants, Lovasz optimal type p*_Lov,
          Marton lambda(C_5, p*_Lov) vs broken q/|q|, coupled weighted
          theta_3^{S_3}(C_5[q]^2), and full weighted Lasserre-2 Las_2(C_5[q]^2).
  Part B: Complete exhaustive n = 5, 6, 7 full-support C_5^n[T_P] atlas
          (all 5 D_5-distinct full-support types up to n=7).

Strictly single-threaded, sequential, zero multiprocessing,
max dense PSD block 226x226, < 60 MB RAM.
"""

from __future__ import annotations

import itertools
import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "move11b_results.json"


# ---------------------------------------------------------------------------
# Graph builders
# ---------------------------------------------------------------------------
def build_c5() -> np.ndarray:
    A = np.zeros((5, 5), dtype=np.int8)
    for i in range(5):
        A[i, (i + 1) % 5] = 1
        A[i, (i - 1) % 5] = 1
    return A


def build_c5_sq(A5: np.ndarray) -> np.ndarray:
    I5 = np.eye(5, dtype=np.int8)
    P = np.kron(A5 + I5, A5 + I5) - np.eye(25, dtype=np.int8)
    return (P > 0).astype(np.int8)


def solve_clarabel(prob: cp.Problem, tol: float = 1e-10) -> float:
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"CLARABEL status={prob.status}"
    return float(prob.value)


# ---------------------------------------------------------------------------
# Part A: Weighted C_5[q] & C_5[q]^2 exact constants + moment hierarchy
# ---------------------------------------------------------------------------
def exact_alpha_w_c5(A5: np.ndarray, q: list[int]) -> tuple[int, list[int]]:
    best_w = -1
    best_s: list[int] = []
    for mask in range(1 << 5):
        s = [i for i in range(5) if (mask >> i) & 1]
        ok = True
        for a, b in itertools.combinations(s, 2):
            if A5[a, b] != 0:
                ok = False
                break
        if ok:
            w = sum(q[i] for i in s)
            if w > best_w:
                best_w = w
                best_s = s
    return best_w, best_s


def exact_alpha_w_c5_sq(A25: np.ndarray, q: list[int]) -> tuple[int, bool, list[int]]:
    w = np.array([q[i] * q[j] for i in range(5) for j in range(5)], dtype=np.float64)
    rows, cols = [], []
    r = 0
    for i in range(25):
        for j in range(i + 1, 25):
            if A25[i, j]:
                rows.extend([r, r])
                cols.extend([i, j])
                r += 1
    res = milp(
        c=-w,
        integrality=np.ones(25, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, 25)), -np.inf, np.ones(r)),
        options={"presolve": True, "time_limit": 10.0},
    )
    assert res.x is not None
    sel = [int(i) for i in np.flatnonzero(res.x > 0.5)]
    # Verify exact 0 conflicts
    for a, b in itertools.combinations(sel, 2):
        assert A25[a, b] == 0
    wt = int(sum(q[v // 5] * q[v % 5] for v in sel))
    return wt, bool(res.status == 0), sel


def solve_theta_w_c5(A5: np.ndarray, q: list[int]) -> tuple[float, list[float]]:
    r = np.sqrt(np.array(q, dtype=np.float64))
    X = cp.Variable((5, 5), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i, j]:
                cons.append(X[i, j] == 0.0)
    pr = cp.Problem(cp.Maximize(r @ X @ r), cons)
    val = solve_clarabel(pr, tol=1e-11)
    Xv = np.asarray(X.value, dtype=np.float64)
    p_lov = (r * (Xv @ r)) / val
    p_lov = np.maximum(p_lov, 0.0)
    p_lov /= p_lov.sum()
    return val, [float(x) for x in p_lov]


def solve_marton_lambda_c5(A5: np.ndarray, P: list[float]) -> float:
    """Exact Marton lambda(C_5, P) = H(P) + max { sum P_i log x_i : x in TH(C_5bar) }."""
    pa = np.array(P, dtype=np.float64)
    assert abs(pa.sum() - 1.0) < 1e-10 and np.all(pa >= 0)
    H = float(-np.sum(np.where(pa > 0, pa * np.log(np.where(pa > 0, pa, 1.0)), 0.0)))
    x = cp.Variable(5, pos=True)
    Y = cp.Variable((6, 6), symmetric=True)
    cons = [Y >> 0, Y[0, 0] == 1.0]
    for i in range(5):
        cons.append(Y[0, i + 1] == x[i])
        cons.append(Y[i + 1, i + 1] == x[i])
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i, j]:
                cons.append(Y[i + 1, j + 1] == 0.0)
    obj = cp.Maximize(cp.sum(cp.multiply(pa, cp.log(x))))
    pr = cp.Problem(obj, cons)
    val = solve_clarabel(pr, tol=1e-10)
    return H + val


def build_is_catalog(A: np.ndarray, max_size: int) -> tuple[list[tuple[int, ...]], dict[tuple[int, ...], int]]:
    """Enumerate all independent sets of size <= max_size."""
    n = A.shape[0]
    non_nbrs = [[j for j in range(i + 1, n) if A[i, j] == 0] for i in range(n)]
    sets: list[tuple[int, ...]] = [()]

    def dfs(cur: list[int], cands: list[int]) -> None:
        if len(cur) == max_size:
            return
        for idx, v in enumerate(cands):
            cur.append(v)
            sets.append(tuple(cur))
            if len(cur) < max_size:
                nxt = [u for u in cands[idx + 1:] if A[v, u] == 0]
                if nxt:
                    dfs(cur, nxt)
            cur.pop()

    dfs([], list(range(n)))
    idx_map = {s: i for i, s in enumerate(sets)}
    return sets, idx_map


def is_independent(A: np.ndarray, s: tuple[int, ...]) -> bool:
    for a, b in itertools.combinations(s, 2):
        if A[a, b] != 0:
            return False
    return True


def prebuild_theta3_s3_template(A25: np.ndarray) -> dict:
    """Precompute sparse linear maps for coupled weighted vartheta_3^{S_3}(C_5^2)."""
    sets, idx_map = build_is_catalog(A25, 3)
    ns = len(sets)
    n = 25

    def build_matrix_map(basis: list[tuple[int, ...]], extra_set: tuple[int, ...] = ()) -> csc_matrix:
        m = len(basis)
        rows, cols, vals = [], [], []
        for a in range(m):
            for b in range(m):
                u = tuple(sorted(set(basis[a]) | set(basis[b]) | set(extra_set)))
                if len(u) <= 3 and u in idx_map:
                    rows.append(a * m + b)
                    cols.append(idx_map[u])
                    vals.append(1.0)
        return csc_matrix((vals, (rows, cols)), shape=(m * m, ns))

    m1_basis = [()] + [(v,) for v in range(n)]
    P_M1 = build_matrix_map(m1_basis)
    P_Lv = []
    P_1mLv = []
    for v in range(n):
        uv_verts = [v] + [u for u in range(n) if u != v and A25[v, u] == 0]
        lv_basis = [(u,) for u in uv_verts]
        P_Lv.append((len(lv_basis), build_matrix_map(lv_basis, extra_set=(v,))))
        # Full 26x26 (1 - x_v) localizer: M_1(y) - L_v_full(y) >> 0
        P_full_v = build_matrix_map(m1_basis, extra_set=(v,))
        P_1mLv.append(P_M1 - P_full_v)
    v_idx = [idx_map[(v,)] for v in range(n)]
    return {"ns": ns, "P_M1": P_M1, "P_Lv": P_Lv, "P_1mLv": P_1mLv, "v_idx": v_idx}


def solve_theta3_s3_weighted(tpl: dict, q: list[int]) -> tuple[float, float]:
    t0 = time.perf_counter()
    w = np.array([q[i] * q[j] for i in range(5) for j in range(5)], dtype=np.float64)
    scale = float(w.max())
    wn = w / scale

    ns = tpl["ns"]
    y = cp.Variable(ns, nonneg=True)
    cons = [y[0] == 1.0]
    M1 = cp.reshape(tpl["P_M1"] @ y, (26, 26), order="C")
    cons.append(M1 >> 0)
    for m, P_mat in tpl["P_Lv"]:
        cons.append(cp.reshape(P_mat @ y, (m, m), order="C") >> 0)
    for P_diff in tpl["P_1mLv"]:
        cons.append(cp.reshape(P_diff @ y, (26, 26), order="C") >> 0)
    obj = cp.Maximize(wn @ y[tpl["v_idx"]])
    pr = cp.Problem(obj, cons)
    val = solve_clarabel(pr, tol=1e-9)
    return val * scale, time.perf_counter() - t0


def prebuild_las2_template(A25: np.ndarray) -> dict:
    """Precompute sparse linear map for full Lasserre-2 M_2(y) (226x226) on C_5^2."""
    sets, idx_map = build_is_catalog(A25, 4)
    ns = len(sets)
    n = 25
    basis: list[tuple[int, ...]] = [()] + [(v,) for v in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A25[i, j] == 0:
                basis.append((i, j))
    m = len(basis)
    assert m == 226
    rows, cols, vals = [], [], []
    # Exploit symmetry of (a, b) to cut construction time in half
    for a in range(m):
        ba = basis[a]
        for b in range(a, m):
            bb = basis[b]
            u = tuple(sorted(set(ba) | set(bb)))
            if len(u) <= 4:
                k = idx_map.get(u)
                if k is not None:
                    rows.append(a * m + b)
                    cols.append(k)
                    vals.append(1.0)
                    if b != a:
                        rows.append(b * m + a)
                        cols.append(k)
                        vals.append(1.0)
    P_M2 = csc_matrix((vals, (rows, cols)), shape=(m * m, ns))
    v_idx = [idx_map[(v,)] for v in range(n)]
    return {"ns": ns, "m": m, "P_M2": P_M2, "v_idx": v_idx}


def solve_las2_weighted(tpl: dict, q: list[int]) -> tuple[float, float]:
    t0 = time.perf_counter()
    w = np.array([q[i] * q[j] for i in range(5) for j in range(5)], dtype=np.float64)
    scale = float(w.max())
    wn = w / scale

    y = cp.Variable(tpl["ns"], nonneg=True)
    m = tpl["m"]
    M2 = cp.reshape(tpl["P_M2"] @ y, (m, m), order="C")
    pr = cp.Problem(cp.Maximize(wn @ y[tpl["v_idx"]]), [y[0] == 1.0, M2 >> 0])
    val = solve_clarabel(pr, tol=1e-8)
    return val * scale, time.perf_counter() - t0


# ---------------------------------------------------------------------------
# Part B: Exhaustive n = 5, 6, 7 full-support C_5^n[T_P] atlas
# ---------------------------------------------------------------------------
def generate_type_class(counts: tuple[int, ...]) -> np.ndarray:
    """Generate all distinct words in Z_5^n with exact letter multiplicities `counts`."""
    n = sum(counts)
    rem = list(counts)
    words: list[tuple[int, ...]] = []
    cur = [0] * n

    def rec(pos: int) -> None:
        if pos == n:
            words.append(tuple(cur))
            return
        for c in range(5):
            if rem[c] > 0:
                rem[c] -= 1
                cur[pos] = c
                rec(pos + 1)
                rem[c] += 1

    rec(0)
    return np.array(words, dtype=np.int8)


def build_type_edges_chunked(words: np.ndarray, chunk: int = 200) -> list[tuple[int, int]]:
    """Build exact C_5^n edge list on T_P without allocating dense N x N float matrices."""
    N, n = words.shape
    edges: list[tuple[int, int]] = []
    for i0 in range(0, N, chunk):
        i1 = min(N, i0 + chunk)
        blk = words[i0:i1]  # (b, n)
        # Compare blk against words[i0:]
        rhs = words[i0:]    # (m, n)
        diff = np.abs(blk[:, None, :] - rhs[None, :, :])
        cdist = np.minimum(diff, 5 - diff)
        adj = np.all(cdist <= 1, axis=2)
        for li in range(i1 - i0):
            gi = i0 + li
            js = np.flatnonzero(adj[li])
            for lj in js:
                gj = i0 + int(lj)
                if gj > gi:
                    edges.append((gi, gj))
    return edges


def solve_alpha_with_cliques(N: int, edges: list[tuple[int, int]], time_limit: float = 15.0) -> tuple[int, bool, float, list[int]]:
    """Exact/bounded HiGHS MILP using greedy maximal clique cover + uncovered edges."""
    adj: list[set[int]] = [set() for _ in range(N)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)

    # Greedy clique cover of edges (tightens LP relaxation dramatically!)
    uncovered = set(edges)
    cliques: list[list[int]] = []
    for u, v in edges:
        if (u, v) not in uncovered:
            continue
        cl = [u, v]
        common = adj[u] & adj[v]
        for w in sorted(common):
            if all(w in adj[x] for x in cl):
                cl.append(w)
                if len(cl) >= 12:
                    break
        cliques.append(cl)
        for a, b in itertools.combinations(sorted(cl), 2):
            uncovered.discard((a, b))

    rows, cols = [], []
    for r, cl in enumerate(cliques):
        for v in cl:
            rows.append(r)
            cols.append(v)
    mat = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(cliques), N))
    res = milp(
        c=-np.ones(N),
        integrality=np.ones(N, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(mat, -np.inf, np.ones(len(cliques))),
        options={"presolve": True, "time_limit": time_limit},
    )
    assert res.x is not None
    sel = [int(i) for i in np.flatnonzero(res.x > 0.5)]
    for a, b in itertools.combinations(sel, 2):
        assert b not in adj[a], f"Conflict in MILP IS ({a}, {b})!"
    # Best dual bound (scipy HiGHS exposes mip_dual_bound when available)
    ub = float(-res.fun) if res.status == 0 else float(getattr(res, "mip_dual_bound", -res.fun) or float("nan"))
    if ub < 0 and res.status != 0:
        ub = -ub
    return len(sel), bool(res.status == 0), ub, sel


def solve_vartheta_sparse(N: int, edges: list[tuple[int, int]]) -> float:
    X = cp.Variable((N, N), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    if edges:
        rr = [u for u, _ in edges]
        cc = [v for _, v in edges]
        cons.append(X[rr, cc] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    return solve_clarabel(pr, tol=1e-9)


def main() -> None:
    t0 = time.perf_counter()
    A5 = build_c5()
    A25 = build_c5_sq(A5)

    # ------------------------------------------------------------------
    # Part A: Weighted C_5[q] & C_5[q]^2
    # ------------------------------------------------------------------
    print("=== PART A: WEIGHTED C_5[q] & C_5[q]^2 MOMENT HIERARCHY ===", flush=True)
    tpl_t3 = prebuild_theta3_s3_template(A25)
    print(f"  Prebuilt theta_3^S3 template: {tpl_t3['ns']} IS (<=3)", flush=True)
    t_las_pre = time.perf_counter()
    tpl_las2 = prebuild_las2_template(A25)
    print(f"  Prebuilt Las_2 template: m={tpl_las2['m']}, {tpl_las2['ns']} IS (<=4) in {time.perf_counter() - t_las_pre:.2f}s", flush=True)

    weightings = [
        ("uniform", [1, 1, 1, 1, 1]),
        ("q_22223", [2, 2, 2, 2, 3]),
        ("q_34344", [3, 4, 3, 4, 4]),
        ("Pstar", [359, 19, 8, 8, 348]),
        ("PR", [327, 316, 8, 8, 19]),
    ]

    part_a = {}
    for name, q in weightings:
        a1, w1 = exact_alpha_w_c5(A5, q)
        a2, a2_opt, w2 = exact_alpha_w_c5_sq(A25, q)
        tw, p_lov = solve_theta_w_c5(A5, q)
        lam_lov = solve_marton_lambda_c5(A5, p_lov)
        q_sum = sum(q)
        q_prob = [x / q_sum for x in q]
        lam_q = solve_marton_lambda_c5(A5, q_prob)
        exp_lov = math.exp(lam_lov + sum(p_lov[i] * math.log(q[i]) for i in range(5)))
        exp_q = math.exp(lam_q + sum(q_prob[i] * math.log(q[i]) for i in range(5)))
        assert abs(exp_lov - tw) < 1e-7, f"Marton mismatch {name}: {exp_lov} vs {tw}"

        t3_val, t3_s = solve_theta3_s3_weighted(tpl_t3, q)
        las_val = None
        las_s = None
        # Use SCS on Las_2 (226x226) because single-threaded CLARABEL takes >120s on 226x226 PSD
        t_las0 = time.perf_counter()
        w_vec = np.array([q[i] * q[j] for i in range(5) for j in range(5)], dtype=np.float64)
        scale_w = float(w_vec.max())
        wn = w_vec / scale_w
        y_l = cp.Variable(tpl_las2["ns"], nonneg=True)
        m_l = tpl_las2["m"]
        M2_l = cp.reshape(tpl_las2["P_M2"] @ y_l, (m_l, m_l), order="C")
        pr_l = cp.Problem(cp.Maximize(wn @ y_l[tpl_las2["v_idx"]]), [y_l[0] == 1.0, M2_l >> 0])
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            pr_l.solve(solver=cp.SCS, eps=1e-7, max_iters=15000)
        assert pr_l.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SCS Las_2 status={pr_l.status}"
        las_val = float(pr_l.value) * scale_w
        las_s = time.perf_counter() - t_las0

        if name == "uniform":
            assert abs(tw - math.sqrt(5.0)) < 1e-8
            assert abs(t3_val - 5.0) < 1e-6
            assert abs(las_val - 5.0) < 1e-4

        tw2 = tw * tw
        part_a[name] = {
            "q": q,
            "q_sum": q_sum,
            "alpha_w1": a1,
            "alpha_w1_witness": w1,
            "alpha_w2": a2,
            "alpha_w2_opt": a2_opt,
            "alpha_w2_witness": w2,
            "theta_w1": tw,
            "theta_w2": tw2,
            "p_lov": p_lov,
            "lambda_p_lov": lam_lov,
            "exp_check_p_lov": exp_lov,
            "q_over_sum": q_prob,
            "lambda_q_over_sum": lam_q,
            "exp_check_q_over_sum": exp_q,
            "theta3_s3_w2": t3_val,
            "theta3_s3_time_s": round(t3_s, 3),
            "las2_w2": las_val,
            "las2_solver": "SCS(eps=1e-7,max_iters=15000)",
            "las2_time_s": round(las_s, 3) if las_s is not None else None,
        }
        las_str = f"{las_val:.6f} ({las_s:.2f}s)" if las_val is not None else "skipped"
        print(
            f"  {name:8s}: a1={a1:3d} tw={tw:10.6f} | a2={a2:6d} Las2={las_str} "
            f"t3_S3={t3_val:12.6f} tw^2={tw2:12.6f} | lam_lov={lam_lov:.6f} exp_q={exp_q:.4f}",
            flush=True,
        )

    # ------------------------------------------------------------------
    # Part B: Exhaustive n = 5, 6, 7 full-support C_5^n[T_P] atlas
    # ------------------------------------------------------------------
    print("\n=== PART B: COMPLETE n=5..7 FULL-SUPPORT C_5^n[T_P] ATLAS ===", flush=True)
    types_spec = [
        ("U5_11111", (1, 1, 1, 1, 1)),
        ("P6_21111", (2, 1, 1, 1, 1)),
        ("P7a_31111", (3, 1, 1, 1, 1)),
        ("P7b_21112", (2, 1, 1, 1, 2)),
        ("P7c_21211", (2, 1, 2, 1, 1)),
    ]
    part_b = {}
    for name, counts in types_spec:
        tb = time.perf_counter()
        n = sum(counts)
        P = [c / n for c in counts]
        H_P = float(-sum(p * math.log(p) for p in P if p > 0))
        lam = solve_marton_lambda_c5(A5, P)
        e_nlam = math.exp(n * lam)
        words = generate_type_class(counts)
        N = len(words)
        edges = build_type_edges_chunked(words)
        alpha, opt, ub, sel = solve_alpha_with_cliques(N, edges, time_limit=15.0)
        wit_words = [[int(x) for x in words[i]] for i in sel]
        vt = None
        if N <= 150:
            vt = solve_vartheta_sparse(N, edges)
        dt = time.perf_counter() - tb
        part_b[name] = {
            "counts": list(counts),
            "n": n,
            "N": N,
            "n_edges": len(edges),
            "P": P,
            "H_P": H_P,
            "lambda_c5_P": lam,
            "exp_n_lambda": e_nlam,
            "alpha": alpha,
            "alpha_opt": opt,
            "alpha_ub": ub,
            "alpha_ratio_to_exp_nlam": alpha / e_nlam,
            "alpha_root_n": alpha ** (1.0 / n),
            "exp_lambda": math.exp(lam),
            "vartheta": vt,
            "elapsed_s": round(dt, 3),
            "witness_words": wit_words,
        }
        vt_str = f" vt={vt:.6f}" if vt is not None else ""
        print(
            f"  {name:10s}: N={N:4d} E={len(edges):5d} alpha={alpha:3d} (opt={opt}, ub={ub:.1f}){vt_str} "
            f"e^(n*lam)={e_nlam:8.4f} ratio={alpha/e_nlam:.4f} t={dt:.2f}s",
            flush=True,
        )

    elapsed = time.perf_counter() - t0
    payload = {
        "meta": {
            "move": "Move 11b (T1-C4-2 surviving sliver)",
            "seam": "S4 x S6",
            "elapsed_s": round(elapsed, 3),
        },
        "part_a_weighted_c5": part_a,
        "part_b_full_support_types": part_b,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {elapsed:.2f}s | saved {OUT_PATH.name} ({OUT_PATH.stat().st_size / 1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
