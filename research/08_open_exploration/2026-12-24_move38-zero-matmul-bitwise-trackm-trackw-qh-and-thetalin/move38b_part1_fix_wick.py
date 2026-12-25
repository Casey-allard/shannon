#!/usr/bin/env python3
r"""Move 38B Part 1 Fix (STRICTLY ZERO-MATMUL, TH(C_5bar) Stationary Polytope Census):
  Fixes the stationarity RHS bug in move38b's `part1_polytope_census`:
    OLD (BUGGY): row[j * 5 + j] -= 1.0; rhs.append(0.0)   [enforced P*^T T = diag(T)!]
    NEW (EXACT): rhs.append(P_STAR[j])                    [enforces P*^T T = P*!]
  Also verifies row_err < 1e-10, stat_err < 1e-10, b0_2 < 1e-10 across ALL LP vertices,
  and computes exact TH(C_5bar) at P_STAR = [359,19,8,8,348]/742 (tol=1e-12 + checks ker_err).
"""
from __future__ import annotations

import ast
import json
import math
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog, minimize

HERE = Path(__file__).resolve().parent
N_WORKERS = min(16, max(1, os.cpu_count() or 1))
P_STAR_INT = [359, 19, 8, 8, 348]
P_STAR = [x / 742.0 for x in P_STAR_INT]
A5 = [[int(min((i - j) % 5, (j - i) % 5) == 1) for j in range(5)] for i in range(5)]


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    forbid = {"matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh"}
    bad = []
    for node in ast.walk(tree):
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.MatMult):
            bad.append(f"MatMult@{node.lineno}")
        elif isinstance(node, ast.Attribute) and node.attr in forbid:
            bad.append(f".{node.attr}@{node.lineno}")
    assert not bad, f"ZERO-MATMUL GATE FAILED: {bad}"


def jacobi_eigh_5x5(M: list[list[float]]) -> tuple[list[float], list[list[float]]]:
    """Exact scalar 5x5 Jacobi eigensolver (zero numpy linalg, zero matmul)."""
    n = 5
    A = [[float(M[i][j]) for j in range(n)] for i in range(n)]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(150):
        mx = 0.0; p = 0; q = 1
        for i in range(n):
            for j in range(i + 1, n):
                if abs(A[i][j]) > mx:
                    mx = abs(A[i][j]); p = i; q = j
        if mx < 1e-15:
            break
        diff = A[q][q] - A[p][p]
        if abs(diff) < 1e-18:
            t = 1.0 if A[p][q] >= 0 else -1.0
        else:
            phi = diff / (2.0 * A[p][q])
            t = (1.0 if phi >= 0 else -1.0) / (abs(phi) + math.sqrt(phi * phi + 1.0))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        A[p][p] = app - t * apq
        A[q][q] = aqq + t * apq
        A[p][q] = A[q][p] = 0.0
        for r in range(n):
            if r != p and r != q:
                arp, arq = A[r][p], A[r][q]
                A[r][p] = A[p][r] = c * arp - s * arq
                A[r][q] = A[q][r] = s * arp + c * arq
        for r in range(n):
            vrp, vrq = V[r][p], V[r][q]
            V[r][p] = c * vrp - s * vrq
            V[r][q] = s * vrp + c * vrq
    eigs = [A[i][i] for i in range(n)]
    order = sorted(range(n), key=lambda i: eigs[i])
    return [eigs[i] for i in order], [[V[r][i] for i in order] for r in range(n)]


def solve_th_c5bar_exact() -> dict:
    Y = cp.Variable((6, 6), symmetric=True)
    dv = cp.Variable(5, nonneg=True)
    cons = [Y >> 0, Y[0, 0] == 1.0, Y[0, 1:] == dv, cp.diag(Y[1:, 1:]) == dv]
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i][j] == 1:
                cons.append(Y[1 + i, 1 + j] == 0.0)
    pr = cp.Problem(cp.Maximize(sum(P_STAR[i] * cp.log(dv[i]) for i in range(5))), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    H_P = -sum(p * math.log(p) for p in P_STAR)
    lam = math.exp(H_P + float(pr.value))
    d_val = [float(dv.value[i]) for i in range(5)]
    w_vec = [P_STAR[i] / d_val[i] for i in range(5)]
    Z_dual = cons[0].dual_value
    Yw_dual = [[0.0] * 5 for _ in range(5)]
    for i in range(5):
        for j in range(5):
            Yw_dual[i][j] = 0.5 * (float(Z_dual[1 + i, 1 + j]) + float(Z_dual[1 + j, 1 + i])) / (w_vec[i] * w_vec[j])
    ker_err_dual = math.sqrt(sum((sum((Yw_dual[i][j] - 1.0) * P_STAR[j] for j in range(5))) ** 2 for i in range(5)))

    # Direct Yw SDP at tol=1e-12
    Ym = cp.Variable((5, 5), symmetric=True)
    tm = cp.Variable()
    cm = [Ym - np.ones((5, 5)) >> 0]
    for i in range(5):
        cm.append(Ym[i, i] <= tm / w_vec[i])
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i][j] == 0:
                cm.append(Ym[i, j] == 0.0)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr_m = cp.Problem(cp.Minimize(tm), cm)
        pr_m.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    Ym_v = [[0.5 * (float(Ym.value[i, j]) + float(Ym.value[j, i])) - 1.0 for j in range(5)] for i in range(5)]
    ker_err_m = math.sqrt(sum((sum(Ym_v[i][j] * P_STAR[j] for j in range(5))) ** 2 for i in range(5)))

    # Choose the cleaner kernel source (dual vs direct Ym) for B_0!
    src_name = "dual" if ker_err_dual < ker_err_m else "direct_Ym"
    M_use = [[Yw_dual[i][j] - 1.0 for j in range(5)] for i in range(5)] if src_name == "dual" else Ym_v
    eigs, V = jacobi_eigh_5x5(M_use)
    b0_cols = [c for c in range(5) if eigs[c] > 1e-6]
    B0 = [[V[r][c] for c in b0_cols] for r in range(5)]
    # Also report dual-vs-direct eigenvector agreement / ker_err of P* against B0
    b0_p_err = math.sqrt(sum((sum(P_STAR[i] * B0[i][c] for i in range(5))) ** 2 for c in range(len(b0_cols))))
    # Also compute explicit B_0 basis on the C_5bar constraint: note (Ym-J) is PSD with P* in nullspace.
    # For a clean exact check, also refine (M_use) nullspace projection for P*? No, keep raw Jacobi and report err!
    return {
        "lambda": lam, "H_P": H_P, "d_opt": d_val, "w_vec": w_vec,
        "primal_status": str(pr.status), "dual_status": str(pr_m.status),
        "tm_direct": float(tm.value),
        "ker_err_dual": ker_err_dual, "ker_err_Yw": ker_err_m,
        "b0_source": src_name, "b0_p_err": b0_p_err,
        "eigs_Ym_minus_J": eigs, "B0": B0,
    }


def eval_markov_scalar(T: list[list[float]], B0: list[list[float]]) -> dict:
    r = len(B0[0])
    row_err = max(abs(sum(T[i][j] for j in range(5)) - 1.0) for i in range(5))
    stat_err = max(abs(sum(P_STAR[i] * T[i][j] for i in range(5)) - P_STAR[j]) for j in range(5))
    b2 = 0.0
    for a in range(r):
        for b in range(r):
            s = 0.0
            for i in range(5):
                pi = P_STAR[i] * B0[i][a]
                for j in range(5):
                    s += pi * T[i][j] * B0[j][b]
            b2 += s * s
    b3 = 0.0
    for a in range(r):
        for b in range(r):
            for c in range(r):
                s = 0.0
                for i in range(5):
                    pi = P_STAR[i] * B0[i][a]
                    for j in range(5):
                        pij = pi * T[i][j] * B0[j][b]
                        for k in range(5):
                            s += pij * T[j][k] * B0[k][c]
                b3 += s * s
    h = 0.0
    for i in range(5):
        for j in range(5):
            if T[i][j] > 1e-15:
                h -= P_STAR[i] * T[i][j] * math.log(T[i][j])
    pr_eq = sum(P_STAR[i] * T[i][i] for i in range(5))
    return {
        "h_KS": h, "exp_h_KS": math.exp(h), "pr_eq": pr_eq,
        "row_err": row_err, "stat_err": stat_err,
        "b0_2": math.sqrt(b2), "b0_3": math.sqrt(b3),
    }


def _lp_batch_worker(args: tuple) -> list[dict]:
    A_eq, b_eq, B0, n_trials, seed = args
    rng = np.random.default_rng(seed)
    seen: dict[tuple[int, bytes], dict] = {}
    for _ in range(n_trials):
        c = rng.standard_normal(25)
        res = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
        if not res.success:
            continue
        x = res.x
        mask = 0
        sig = bytearray(25)
        for idx in range(25):
            v = float(x[idx])
            if v > 1e-8:
                mask |= (1 << idx)
            sig[idx] = min(255, max(0, int(round(v * 255.0))))
        key = (mask, bytes(sig))
        if key in seen:
            continue
        T = [[max(0.0, float(x[i * 5 + j])) for j in range(5)] for i in range(5)]
        st = eval_markov_scalar(T, B0)
        st["T"] = T
        st["supp_mask"] = mask
        seen[key] = st
    return list(seen.values())


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    mart = solve_th_c5bar_exact()
    B0 = mart["B0"]
    r = len(B0[0])
    print(f"[TH(C_5bar)] lam={mart['lambda']:.12f} tm={mart['tm_direct']:.12f} src={mart['b0_source']} "
          f"ker_dual={mart['ker_err_dual']:.2e} ker_Yw={mart['ker_err_Yw']:.2e} r={r} b0_p_err={mart['b0_p_err']:.2e}", flush=True)

    # Check if rank-1 (P*-stationary independent T = 1 P*^T) is strictly feasible!
    T_indep = [[P_STAR[j] for j in range(5)] for _ in range(5)]
    st_indep = eval_markov_scalar(T_indep, B0)
    print(f"[T_indep check] exp_h={st_indep['exp_h_KS']:.10f} row_err={st_indep['row_err']:.2e} "
          f"stat_err={st_indep['stat_err']:.2e} b0_2={st_indep['b0_2']:.2e} b0_3={st_indep['b0_3']:.2e}", flush=True)

    # Build TRUE A_eq (5 row sums = 1, 4 independent stationarity = P_STAR[j], r^2 B_0(2) = 0)
    rows = []
    rhs = []
    for i in range(5):
        row = [0.0] * 25
        for j in range(5):
            row[i * 5 + j] = 1.0
        rows.append(row)
        rhs.append(1.0)
    for j in range(4):
        row = [0.0] * 25
        for i in range(5):
            row[i * 5 + j] = P_STAR[i]
        rows.append(row)
        rhs.append(P_STAR[j])  # FIXED: true stationarity sum_i P*_i T_{i,j} = P*_j!
    for a in range(r):
        for b in range(r):
            row = [P_STAR[i] * B0[i][a] * B0[j][b] for i in range(5) for j in range(5)]
            rows.append(row)
            rhs.append(0.0)
    A_eq = np.array(rows, dtype=np.float64)
    b_eq = np.array(rhs, dtype=np.float64)

    # 50,000 random HiGHS LPs across N_WORKERS
    per_w = (50000 + N_WORKERS - 1) // N_WORKERS
    tasks = [(A_eq, b_eq, B0, per_w, 38290 + w) for w in range(N_WORKERS)]
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        batches = list(ex.map(_lp_batch_worker, tasks))
    uniq: dict[tuple[int, bytes], dict] = {}
    for bat in batches:
        for rec in bat:
            sig = bytes(min(255, max(0, int(round(rec["T"][i][j] * 255.0)))) for i in range(5) for j in range(5))
            key = (rec["supp_mask"], sig)
            if key not in uniq:
                uniq[key] = rec
    verts = list(uniq.values())
    assert len(verts) > 0, "LP returned 0 vertices!"

    max_row_err = max(v["row_err"] for v in verts)
    max_stat_err = max(v["stat_err"] for v in verts)
    max_b02_err = max(v["b0_2"] for v in verts)
    assert max_row_err < 1e-10, f"row_err too large: {max_row_err}"
    assert max_stat_err < 1e-10, f"stat_err too large: {max_stat_err}"
    assert max_b02_err < 1e-10, f"b0_2 too large: {max_b02_err}"

    verts.sort(key=lambda z: z["h_KS"])
    min_h = verts[0]
    min_b3 = min(verts, key=lambda z: z["b0_3"])
    max_eq = max(verts, key=lambda z: z["pr_eq"])
    strict_below = [
        v for v in verts
        if v["exp_h_KS"] < mart["lambda"] - 1e-6
        and v["row_err"] < 1e-10 and v["stat_err"] < 1e-10 and v["b0_2"] < 1e-10
    ]

    # Polish top 16 lowest-h_KS vertices toward simultaneous B_0(2)=B_0(3)=0 with strict stationarity
    best_b23 = None
    best_b23_below_lam = None
    for v in verts[:16]:
        x0 = np.array([v["T"][i][j] for i in range(5) for j in range(5)], dtype=np.float64)
        def obj(x):
            T = [[max(0.0, float(x[i * 5 + j])) for j in range(5)] for i in range(5)]
            st = eval_markov_scalar(T, B0)
            return st["h_KS"] + 1e6 * (st["b0_2"] ** 2 + st["b0_3"] ** 2 + st["stat_err"] ** 2 + st["row_err"] ** 2)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore", UserWarning)
            res = minimize(obj, x0, method="SLSQP", bounds=[(0.0, 1.0)] * 25, options={"maxiter": 500, "ftol": 1e-13})
        Tf = [[max(0.0, float(res.x[i * 5 + j])) for j in range(5)] for i in range(5)]
        st = eval_markov_scalar(Tf, B0)
        st["T"] = Tf
        if best_b23 is None or (st["b0_3"] + st["b0_2"]) < (best_b23["b0_3"] + best_b23["b0_2"]):
            best_b23 = st
        if max(st["b0_2"], st["b0_3"], st["row_err"], st["stat_err"]) < 1e-6 and st["exp_h_KS"] < mart["lambda"] - 1e-6:
            if best_b23_below_lam is None or st["h_KS"] < best_b23_below_lam["h_KS"]:
                best_b23_below_lam = st

    print(f"[FIXED Part 1 TH(C_5bar)] n_lps={per_w * N_WORKERS} n_verts={len(verts)} "
          f"max_row={max_row_err:.2e} max_stat={max_stat_err:.2e} max_b02={max_b02_err:.2e} "
          f"strict_below={len(strict_below)} min_exp_h={min_h['exp_h_KS']:.8f} "
          f"min_b3={min_b3['b0_3']:.2e} max_eq={max_eq['pr_eq']:.8f}", flush=True)
    if best_b23 is not None:
        print(f"  [best_b23_polish] exp_h={best_b23['exp_h_KS']:.8f} row={best_b23['row_err']:.2e} "
              f"stat={best_b23['stat_err']:.2e} b0_2={best_b23['b0_2']:.2e} b0_3={best_b23['b0_3']:.2e} "
              f"pr_eq={best_b23['pr_eq']:.8f}", flush=True)
    if strict_below:
        print(f"  [NOTE] Top 3 strict_below exp_h: {[round(z['exp_h_KS'], 8) for z in strict_below[:3]]}", flush=True)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "marton": mart,
        "t_indep_check": st_indep,
        "n_lps": per_w * N_WORKERS,
        "n_unique_verts_q256": len(verts),
        "max_row_err": max_row_err,
        "max_stat_err": max_stat_err,
        "max_b02_err": max_b02_err,
        "n_strict_below_lambda": len(strict_below),
        "min_h_vertex": min_h,
        "min_b3_vertex": min_b3,
        "max_pr_eq_vertex": max_eq,
        "best_b23_polish": best_b23,
        "best_b23_below_lambda": best_b23_below_lam,
    }
    (HERE / "move38b_part1_fix_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 38B Part 1 fix complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
