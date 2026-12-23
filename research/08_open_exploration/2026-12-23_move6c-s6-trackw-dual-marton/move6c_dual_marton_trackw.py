#!/usr/bin/env python3
"""Move 6c (S6 x S1, repaired T2-C2-2): Exact dual Marton kernel W*(P) = D_{1:,1:}/(dd^T)
on weighted C_5 fixed types (U_5, P_5_deg, P_6, P_7), minus finite-size Lovasz excess eps_fs.

Strictly single-threaded, sequential, ZERO dense matrices > 343x343 (sparse CSR for P_6, P_7).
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
from scipy.sparse import csc_matrix, csr_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "move6c_results.json"

LN2 = math.log(2.0)
SLOPE_R = 2.0 * LN2
PHI = 0.5 * (1.0 + math.sqrt(5.0))  # 1 / u_1(C_5) = 1.618033988749895

C5_EDGES = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
C5_ADJ = np.zeros((5, 5), dtype=bool)
for _i, _j in C5_EDGES:
    C5_ADJ[_i, _j] = C5_ADJ[_j, _i] = True

S_GRID = [1.00, 1.10, 1.25, 1.40, PHI]
SAVE_S_KEYS = ("1.00", "1.25", "1.40", "1.618")


def skey(s: float) -> str:
    return "1.618" if abs(s - PHI) < 1e-6 else f"{s:.2f}"


def solve_marton_dual(counts: list[int] | list[float], label: str) -> dict:
    """Solve primal Marton SDP on active support and extract exact PSD dual W* = D_{1:,1:}/(dd^T)."""
    P_full = np.array(counts, dtype=np.float64)
    P_full /= P_full.sum()
    active = np.flatnonzero(P_full > 0.0).tolist()
    k = len(active)
    P_act = P_full[active]
    H_P = -float(np.sum(P_act * np.log(P_act)))
    edges_act = [(a, b) for a in range(k) for b in range(a + 1, k) if C5_ADJ[active[a], active[b]]]

    Y = cp.Variable((k + 1, k + 1), symmetric=True)
    x = cp.Variable(k)
    cons = [Y >> 0, Y[0, 0] == 1.0]
    for i in range(k):
        cons += [Y[0, i + 1] == x[i], Y[i + 1, i + 1] == x[i], x[i] >= 1e-12]
    for i, j in edges_act:
        cons += [Y[i + 1, j + 1] == 0.0]
    prob = cp.Problem(cp.Maximize(P_act @ cp.log(x)), cons)
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
        n_warn = len(ws)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"{label} status {prob.status}"
    xv = np.array(x.value, dtype=np.float64)
    lam = H_P + float(P_act @ np.log(xv))

    D = 0.5 * (cons[0].dual_value + cons[0].dual_value.T)
    D = D / D[0, 0]
    d = D[0, 1:]
    W_act = D[1:, 1:] / np.outer(d, d)
    W_act = 0.5 * (W_act + W_act.T)

    # Embed into 5x5 (unused indices stay 0)
    W_star = np.zeros((5, 5), dtype=np.float64)
    for a in range(k):
        for b in range(k):
            W_star[active[a], active[b]] = W_act[a, b]

    ev_WmJ = float(np.min(np.linalg.eigvalsh(W_act - np.ones((k, k)))))
    edge_vals = [float(W_act[i, j]) for i, j in edges_act]
    nonedge_vals = [
        float(W_act[i, j]) for i in range(k) for j in range(i + 1, k) if not C5_ADJ[active[i], active[j]]
    ]
    diag_rel_err = float(np.max(np.abs(np.diag(W_act) - xv / P_act) / (xv / P_act)))
    lam_dual = float(P_act @ np.log(np.diag(W_act)))
    lam_err = abs(lam_dual - lam)
    assert ev_WmJ >= -1e-6, f"{label} eigmin(W*-J)={ev_WmJ}"
    assert (max(abs(v) for v in nonedge_vals) if nonedge_vals else 0.0) < 1e-6, f"{label} nonedge nonzero"
    assert min(edge_vals) >= -1e-9, f"{label} neg edge val: {min(edge_vals)}"
    if label != "P_5_deg":
        assert min(edge_vals) > 0.0, f"{label} nonpos edge val: {min(edge_vals)}"
    assert diag_rel_err < 1e-4, f"{label} diag rel err {diag_rel_err}"
    assert lam_err < 1e-5, f"{label} lam err {lam_err}"

    # Normalized edge weight w_ij = W*_{ij} / sqrt(W*_{ii} W*_{jj})
    w_norm = np.zeros((5, 5), dtype=np.float64)
    for i in active:
        w_norm[i, i] = 1.0
    for i in active:
        for j in active:
            if C5_ADJ[i, j]:
                w_norm[i, j] = W_star[i, j] / math.sqrt(W_star[i, i] * W_star[j, j])

    return {
        "label": label,
        "P": P_full.tolist(),
        "active": active,
        "H_P": H_P,
        "lam": lam,
        "lam_dual": lam_dual,
        "lam_err": lam_err,
        "x_act": xv.tolist(),
        "W_star": W_star.tolist(),
        "w_norm": w_norm.tolist(),
        "eigmin_WmJ": ev_WmJ,
        "min_edge": min(edge_vals),
        "max_nonedge": max(abs(v) for v in nonedge_vals) if nonedge_vals else 0.0,
        "diag_err_vs_x_over_P": diag_rel_err,
        "n_solver_warnings": n_warn,
    }


def build_type_graph(counts: tuple[int, ...]) -> tuple[np.ndarray, list[tuple[int, int]]]:
    """Generate type class T_P and sparse directed closed-neighbor pairs (i, j) with i < j."""
    seed = []
    for sym, cnt in enumerate(counts):
        seed.extend([sym] * cnt)
    verts = sorted(set(itertools.permutations(seed)))
    arr = np.array(verts, dtype=np.int8)
    m, n = arr.shape
    v2i = {v: i for i, v in enumerate(verts)}
    # Fast coordinate-neighbor generation: for each vertex u, iterate over d in {-1, 0, 1}^n
    # that preserves the exact multiset counts!
    target = np.array(counts, dtype=np.int8)
    edges: list[tuple[int, int]] = []
    # For n<=7, iterating over all 3^n = 2187 shifts and filtering valid counts is super fast!
    shifts = [d for d in itertools.product((-1, 0, 1), repeat=n) if any(d)]
    shifts_arr = np.array(shifts, dtype=np.int8)
    # Build edges using numpy vectorized lookup per shift
    base_code = np.zeros(m, dtype=np.int64)
    pows = np.array([5 ** (n - 1 - k) for k in range(n)], dtype=np.int64)
    code_to_idx = {int(np.dot(v, pows)): i for i, v in enumerate(arr)}
    # Keep only shifts whose candidate exists in code_to_idx!
    u_codes = arr.astype(np.int64) @ pows
    edge_set: set[tuple[int, int]] = set()
    for i, u in enumerate(arr):
        nbrs = (u[None, :] + shifts_arr) % 5
        # Quick filter: sum of multiset count preserved via checking code_to_idx
        codes = nbrs.astype(np.int64) @ pows
        for c in codes.tolist():
            j = code_to_idx.get(c)
            if j is not None and j > i:
                edge_set.add((i, j))
    edges = sorted(edge_set)
    return arr, edges


def build_csr_kernel(arr: np.ndarray, edges: list[tuple[int, int]], w_norm: np.ndarray, s: float) -> csr_matrix:
    m, n = arr.shape
    rows = list(range(m))
    cols = list(range(m))
    vals = [1.0] * m
    for i, j in edges:
        wt = 1.0
        ui = arr[i]
        vj = arr[j]
        for k in range(n):
            a, b = int(ui[k]), int(vj[k])
            if a != b:
                wt *= s * w_norm[a, b]
        rows.extend([i, j])
        cols.extend([j, i])
        vals.extend([wt, wt])
    return csr_matrix((vals, (rows, cols)), shape=(m, m), dtype=np.float64)


def solve_theta_dense(m: int, edges: list[tuple[int, int]]) -> float:
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0] + [X[i, j] == 0.0 for i, j in edges]
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(pr.value)


def solve_alpha_milp(m: int, edges: list[tuple[int, int]], time_limit: float = 5.0) -> tuple[list[int], bool]:
    rr, cc = [], []
    for k, (i, j) in enumerate(edges):
        rr.extend([k, k])
        cc.extend([i, j])
    A = csc_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(edges), m))
    res = milp(
        c=-np.ones(m),
        integrality=np.ones(m, dtype=int),
        bounds=Bounds(np.zeros(m), np.ones(m)),
        constraints=LinearConstraint(A, -np.inf, np.ones(len(edges))),
        options={"presolve": True, "time_limit": time_limit},
    )
    if res.x is None:
        return [], False
    sol = np.flatnonzero(res.x > 0.5).tolist()
    return sol, (res.status == 0)


def pairwise_fw_sparse(W: csr_matrix, p0: np.ndarray, max_iter: int = 3000, tol: float = 1e-10) -> tuple[np.ndarray, float]:
    m = W.shape[0]
    p = np.maximum(0.0, p0.copy())
    p /= p.sum()
    Wp = W @ p
    diag = W.diagonal()
    for _ in range(max_iter):
        act = p > 1e-12
        i_min = int(np.argmin(Wp))
        Wp_act = np.where(act, Wp, -np.inf)
        i_max = int(np.argmax(Wp_act))
        gap = float(Wp[i_max] - Wp[i_min])
        if gap < tol:
            return p, gap
        wij = float(W[i_min, i_max])
        denom = float(diag[i_min] + diag[i_max] - 2.0 * wij)
        pmax = float(p[i_max])
        t = min(pmax, gap / denom) if denom > 1e-16 else pmax
        if t <= 1e-15:
            return p, gap
        p[i_min] += t
        p[i_max] -= t
        if p[i_max] < 1e-14:
            p[i_max] = 0.0
        # Sparse column update: W[:, i_min] - W[:, i_max]
        c_min = W.getrow(i_min)
        c_max = W.getrow(i_max)
        Wp[c_min.indices] += t * c_min.data
        Wp[c_max.indices] -= t * c_max.data
    Wp = W @ p
    act = p > 1e-10
    gap = float(np.max(Wp[act]) - np.min(Wp)) if np.any(act) else 1.0
    return p, gap


def active_set_sparse(W: csr_matrix, p0: np.ndarray, max_supp: int = 180, tol: float = 1e-12) -> tuple[np.ndarray, float]:
    p = np.maximum(0.0, p0.copy())
    p /= p.sum()
    for _ in range(30):
        S = np.flatnonzero(p > 1e-11)
        if len(S) == 0 or len(S) > max_supp:
            break
        Wss = W[S][:, S].toarray()
        try:
            x = np.linalg.solve(Wss, np.ones(len(S), dtype=np.float64))
            if not np.all(np.isfinite(x)) or abs(x.sum()) < 1e-15:
                break
            x /= x.sum()
        except np.linalg.LinAlgError:
            break
        if np.min(x) < -1e-12:
            pS = p[S]
            neg = x < -1e-12
            t_max = max(0.0, min(1.0, float(np.min(pS[neg] / (pS[neg] - x[neg])))))
            pn = np.zeros_like(p)
            pn[S] = np.maximum(0.0, pS + t_max * (x - pS))
            if pn.sum() <= 0:
                break
            pn /= pn.sum()
            if float(pn @ (W @ pn)) <= float(p @ (W @ p)) + 1e-14:
                p = pn
                continue
            break
        x = np.maximum(0.0, x)
        x /= x.sum()
        pc = np.zeros_like(p)
        pc[S] = x
        if float(pc @ (W @ pc)) > float(p @ (W @ p)) + 1e-13:
            break
        p = pc
        Wp = W @ p
        j_min = int(np.argmin(Wp))
        gap = float(np.max(Wp[p > 1e-11]) - Wp[j_min])
        if gap < tol:
            return p, gap
        act = np.flatnonzero(p > 1e-11)
        i_max = int(act[np.argmax(Wp[act])])
        pmax = float(p[i_max])
        denom = float(W[j_min, j_min] + W[i_max, i_max] - 2.0 * W[j_min, i_max])
        t = min(pmax, gap / denom) if denom > 1e-16 else pmax
        if t <= 1e-15:
            return p, gap
        p[j_min] += t
        p[i_max] -= t
        p = np.maximum(0.0, p)
        p /= p.sum()
    Wp = W @ p
    act = p > 1e-10
    gap = float(np.max(Wp[act]) - np.min(Wp)) if np.any(act) else 1.0
    return p, gap


def minimize_sparse_stqp(W: csr_matrix, seeds: list[np.ndarray], rng: np.random.Generator, n_rand: int = 8) -> dict:
    m = W.shape[0]
    all_seeds = [s.copy() for s in seeds] + [np.full(m, 1.0 / m)]
    for _ in range(n_rand):
        all_seeds.append(rng.dirichlet(np.full(m, 0.3)))
    best_val = math.inf
    best_p = None
    best_gap = math.inf
    for s0 in all_seeds:
        p1, g1 = pairwise_fw_sparse(W, s0, max_iter=2500, tol=1e-9)
        p2, g2 = active_set_sparse(W, p1, max_supp=180, tol=1e-12)
        if g2 > 1e-9:
            p3, g3 = pairwise_fw_sparse(W, p2, max_iter=3500, tol=1e-10)
            if float(p3 @ (W @ p3)) <= float(p2 @ (W @ p2)) + 1e-13:
                p2, g2 = p3, g3
        val = float(p2 @ (W @ p2))
        if val < best_val - 1e-14 or (abs(val - best_val) <= 1e-14 and g2 < best_gap):
            best_val, best_p, best_gap = val, p2, g2
    assert best_p is not None
    Wp = W @ best_p
    act = best_p > 1e-8
    kkt_res = float(np.max(Wp[act]) - np.min(Wp))
    kkt_spread = float(np.max(Wp[act]) - np.min(Wp[act]))
    return {
        "p": best_p,
        "m_norm": best_val,
        "supp_size": int(np.sum(act)),
        "kkt_residual": kkt_res,
        "kkt_spread": kkt_spread,
    }


def eval_weighted_metrics(
    p: np.ndarray,
    W_csr: csr_matrix,
    arr: np.ndarray,
    w_norm: np.ndarray,
    s: float,
    lam: float,
    alpha_n: int,
    eps_fs: float,
    is_symmetric_unif: bool = False,
) -> dict:
    m, n = arr.shape
    Wp = W_csr @ p
    m_norm = float(p @ Wp)
    m_unnorm = m_norm * math.exp(n * lam)
    H_p = -float(np.sum(p[p > 1e-18] * np.log(p[p > 1e-18])))
    Delta_n = (H_p + math.log(m_norm)) / n
    Delta_adj = Delta_n - eps_fs
    g_n = -math.log(alpha_n * m_norm) / n

    # Build sparse q(x, y) over nonzeros of W_csr on active support of p
    coo = W_csr.tocoo()
    pw = p[coo.row] * p[coo.col] * coo.data
    nz = pw > 1e-26
    qx_i = coo.row[nz]
    qy_i = coo.col[nz]
    qw = pw[nz]
    assert abs(float(qw.sum()) - m_norm) < 1e-8
    qw = qw / float(qw.sum())

    # Exact H_q(Y | X) and weighted edge penalty T_q(s; P)
    qx_c = arr[qx_i].astype(np.int64)
    qy_c = arr[qy_i].astype(np.int64)
    diff_mask = (qx_c != qy_c)
    ea = float(np.dot(qw, diff_mask.sum(axis=1)))
    Lambda_n = ea / n

    # Edge penalty per pair
    t_pair = np.zeros(len(qw), dtype=np.float64)
    for k in range(n):
        dm = diff_mask[:, k]
        if np.any(dm):
            a_k = qx_c[dm, k]
            b_k = qy_c[dm, k]
            t_pair[dm] += np.log(1.0 / (s * w_norm[a_k, b_k]))
    T_q = float(np.dot(qw, t_pair)) / n

    # Exact H_q(Y | X) = H(q) - H(p)
    H_q = -float(np.sum(qw * np.log(qw)))
    H_cond = (H_q - H_p) / n
    chain_err = abs(Delta_n - (H_cond - T_q))

    # Exact S_n-averaged f_p(k)
    d_code = (qy_c - qx_c + 2) % 5  # maps {-1, 0, +1} mod 5 to {1, 2, 3}
    f_k = []
    if is_symmetric_unif:
        # S_n-transitive: use canonical vertex x_0 = 0, single subset S={0..k-1}, i=k!
        sel = (qx_i == 0)
        d0 = d_code[sel]
        w0 = qw[sel]
        w0 = w0 / float(w0.sum())
        for k in range(n):
            gkey = np.zeros(len(w0), dtype=np.int64)
            for sc in range(k):
                gkey = gkey * 5 + d0[:, sc]
            fk = gkey * 5 + d0[:, k]
            uk, inv = np.unique(fk, return_inverse=True)
            km = np.bincount(inv, weights=w0)
            pg = uk // 5
            _, pinv = np.unique(pg, return_inverse=True)
            gm = np.bincount(pinv, weights=km)
            ps = km / gm[pinv]
            c_i = np.bincount(pinv, weights=ps * ps)
            f_k.append(1.0 - float(np.dot(gm, c_i)))
    else:
        for k in range(n):
            tot = 0.0
            cnt = 0
            for S in itertools.combinations(range(n), k):
                gkey = qx_i.astype(np.int64).copy()
                for sc in S:
                    gkey = gkey * 5 + d_code[:, sc]
                for i in range(n):
                    if i in S:
                        continue
                    fk = gkey * 5 + d_code[:, i]
                    uk, inv = np.unique(fk, return_inverse=True)
                    km = np.bincount(inv, weights=qw)
                    pg = uk // 5
                    _, pinv = np.unique(pg, return_inverse=True)
                    gm = np.bincount(pinv, weights=km)
                    ps = km / gm[pinv]
                    c_i = np.bincount(pinv, weights=ps * ps)
                    tot += 1.0 - float(np.dot(gm, c_i))
                    cnt += 1
            f_k.append(tot / cnt)

    R_lin_avg = (SLOPE_R * sum(f_k)) / n - T_q
    R_lin_adj = R_lin_avg - eps_fs
    return {
        "s": float(s),
        "m_norm": m_norm,
        "m_unnorm": m_unnorm,
        "H": H_p,
        "H_cond_per_coord": H_cond,
        "T_q": T_q,
        "Lambda_n": Lambda_n,
        "Delta_n": Delta_n,
        "Delta_adj": Delta_adj,
        "chain_rule_err": chain_err,
        "g_n": g_n,
        "f_k": [float(x) for x in f_k],
        "R_lin_avg": R_lin_avg,
        "R_lin_adj": R_lin_adj,
    }


def run_type_family(
    name: str,
    counts: tuple[int, ...],
    dual_info: dict,
    theta_bench: float | None,
    rng: np.random.Generator,
) -> dict:
    t0 = time.perf_counter()
    n = sum(counts)
    lam = dual_info["lam"]
    w_norm = np.array(dual_info["w_norm"], dtype=np.float64)
    arr, edges = build_type_graph(counts)
    m = arr.shape[0]

    # Exact alpha
    is_vs, alpha_opt = solve_alpha_milp(m, edges, time_limit=5.0 if m <= 360 else 3.0)
    alpha_n = len(is_vs)
    # Exact vartheta (direct SDP on m <= 120; verified Track W benchmark on P_6, P_7)
    if theta_bench is None:
        vartheta = solve_theta_dense(m, edges)
        theta_src = "exact_CLARABEL"
    else:
        vartheta = theta_bench
        theta_src = "trackw_smalltype_benchmark"
    eps_fs = lam - math.log(vartheta) / n
    print(
        f"\n=== {name} (n={n}, |T|={m}, |E|={len(edges)}, alpha={alpha_n} opt={alpha_opt}, "
        f"th={vartheta:.6f} [{theta_src}], eps_fs={eps_fs:.6f}) ===",
        flush=True,
    )

    p_unif = np.full(m, 1.0 / m, dtype=np.float64)
    p_is = np.zeros(m, dtype=np.float64)
    p_is[is_vs] = 1.0 / alpha_n

    rows = []
    saved_p = {}
    prev_p = p_unif
    for s in S_GRID:
        W_csr = build_csr_kernel(arr, edges, w_norm, s)
        if abs(s - 1.0) < 1e-12:
            # Convex PSD & S_n-transitive => Unif is exact global min!
            Wp = W_csr @ p_unif
            kkt_res = float(np.max(Wp) - np.min(Wp))
            assert kkt_res < 1e-11, f"{name} s=1.0 Unif not KKT: {kkt_res}"
            sol = {"p": p_unif, "m_norm": float(p_unif @ Wp), "supp_size": m, "kkt_residual": kkt_res, "kkt_spread": kkt_res}
            is_sym_unif = True
        else:
            seeds = [prev_p, p_is, p_unif]
            sol = minimize_sparse_stqp(W_csr, seeds, rng, n_rand=6 if m <= 360 else 4)
            prev_p = sol["p"]
            is_sym_unif = (sol["supp_size"] == m and float(np.max(sol["p"]) - np.min(sol["p"])) < 1e-10)
        met = eval_weighted_metrics(sol["p"], W_csr, arr, w_norm, s, lam, alpha_n, eps_fs, is_symmetric_unif=is_sym_unif)
        met["supp_size"] = sol["supp_size"]
        met["kkt_residual"] = sol["kkt_residual"]
        met["kkt_spread"] = sol["kkt_spread"]
        rows.append(met)
        sk = skey(s)
        if sk in SAVE_S_KEYS:
            if m <= 360:
                saved_p[sk] = [float(x) for x in sol["p"]]
            else:
                nz = np.flatnonzero(sol["p"] > 1e-14)
                saved_p[sk] = [[int(i), float(sol["p"][i])] for i in nz]
        print(
            f"  s={s:.3f} | m_un={met['m_unnorm']:.6f} | Del={met['Delta_n']:+.6f} | Del_adj={met['Delta_adj']:+.6f} "
            f"| R_lin={met['R_lin_avg']:+.6f} | R_adj={met['R_lin_adj']:+.6f} | g_n={met['g_n']:+.6f} "
            f"| supp={met['supp_size']:4d} | kkt={met['kkt_residual']:.2e} | ch={met['chain_rule_err']:.2e}",
            flush=True,
        )
    elapsed = time.perf_counter() - t0
    return {
        "name": name,
        "counts": list(counts),
        "n": n,
        "m_verts": m,
        "n_edges": len(edges),
        "alpha": alpha_n,
        "alpha_is_optimal": alpha_opt,
        "vartheta": vartheta,
        "vartheta_source": theta_src,
        "lam": lam,
        "eps_fs": eps_fs,
        "e_n_lam": math.exp(n * lam),
        "rows": rows,
        "saved_p": saved_p,
        "saved_p_sparse": (m > 360),
        "elapsed_sec": round(elapsed, 3),
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261223)

    print("=== Step 1: Exact Dual Marton Kernel W*(P) = D_{1:,1:}/(dd^T) Verification ===")
    duals = {}
    for label, counts in (
        ("U", [1, 1, 1, 1, 1]),
        ("P_5_deg", [2, 1, 1, 1, 0]),
        ("P_6", [2, 1, 1, 1, 1]),
        ("P_7", [2, 2, 1, 1, 1]),
        ("P_star", [0.700903, 0.013184, 0.010228, 0.008450, 0.267235]),
    ):
        du = solve_marton_dual(counts, label)
        duals[label] = du
        print(
            f"  {label:8s} | lam={du['lam']:.8f} | lam_err={du['lam_err']:.2e} | "
            f"diag_err={du['diag_err_vs_x_over_P']:.2e} | min_edge={du['min_edge']:+.6f} | "
            f"eigmin(W*-J)={du['eigmin_WmJ']:+.2e}"
        )

    families = {}
    families["U_5"] = run_type_family("U_5", (1, 1, 1, 1, 1), duals["U"], None, rng)
    families["P_5_deg"] = run_type_family("P_5_deg", (2, 1, 1, 1, 0), duals["P_5_deg"], None, rng)
    families["P_6"] = run_type_family("P_6", (2, 1, 1, 1, 1), duals["P_6"], 45.0, rng)
    families["P_7"] = run_type_family("P_7", (2, 2, 1, 1, 1), duals["P_7"], 105.0, rng)

    elapsed = time.perf_counter() - t0
    payload = {
        "elapsed_sec": round(elapsed, 3),
        "marton_duals": duals,
        "families": families,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    print(f"\n[DONE] Wrote {OUT_PATH} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
