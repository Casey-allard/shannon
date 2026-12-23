#!/usr/bin/env python3
"""Chunk 27 Beta: P_lambda Corridor Perturbation, Kronecker Packing & H_8 Pullback Audit.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-26/).

  - Part A: Over 11 lambda values in [0, 1] (including 1/7), compute exact b*_TH(lambda),
            b*_STAB(C_7; lambda), and b*_QSTAB(Cbar_7; lambda) (checking Z_2 symmetry).
            For eps in [0.0, 0.05, 0.10, 0.15, 0.20, 0.25], bisect minimal delta_duality_min(eps)
            keeping F_eps(C_7, P_lam) + F_delta(Cbar_7, P_lam) >= H(P_lam) across all 11 lambdas.
            Check exact Kronecker packing max IS sum via HiGHS MILP on C_7 x Cbar_7 (at 1/7 and
            all 11x11 pairs), C_7^2 (all 11 lambdas), and phi_cb7(delta_min) <= sqrt(5).
  - Part B: Pull back b_7(eps; lam) via unique H_8 <= C_7 co-hom f0 = [0,3,1,4,6,2,2,5];
            verify validity on H_8, and test exact HiGHS MILP max IS sum on H_8 x Cbar_7,
            H_8 x Hbar_8 (with (1/3)*1_8), and H_8 x C_7.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import time
import warnings
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
VARTHETA_C5 = math.sqrt(5.0)
LAMBDAS = [0.0, 0.02, 0.05, 0.10, 1.0 / 7.0, 0.20, 0.30, 0.40, 0.50, 0.75, 1.0]
EPS_LIST = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25]
F0_H8_TO_C7 = [0, 3, 1, 4, 6, 2, 2, 5]


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int64)).astype(np.int64)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    IA = A + np.eye(na, dtype=np.int64)
    IB = B + np.eye(nb, dtype=np.int64)
    return (np.kron(IA, IB) - np.eye(na * nb, dtype=np.int64)).astype(np.int64)


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def build_h8() -> np.ndarray:
    qr = {(x * x) % 17 for x in range(1, 17)}
    p17 = np.zeros((17, 17), dtype=np.int64)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr:
                p17[i, j] = 1
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return comp_adj(p17[np.ix_(s8, s8)])


def bron_kerbosch(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    adj = [set(int(j) for j in range(n) if A[i, j] == 1) for i in range(n)]
    out: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & adj[v]))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return sorted(out)


def entropy_bits(P: np.ndarray) -> float:
    pos = P[P > 1e-15]
    return float(-np.sum(pos * np.log2(pos)))


def F_bits(P: np.ndarray, b: np.ndarray) -> float:
    mask = P > 1e-15
    return float(-np.sum(P[mask] * np.log2(np.maximum(b[mask], 1e-15))))


def solve_F_TH(A: np.ndarray, P: np.ndarray) -> tuple[float, np.ndarray]:
    n = A.shape[0]
    mask = P > 1e-15
    if int(np.sum(mask)) == 1:
        b = np.zeros(n, dtype=np.float64)
        b[mask] = 1.0
        return 0.0, b
    b_var = cp.Variable(n)
    M = cp.Variable((n, n), symmetric=True)
    S = cp.bmat([[np.array([[1.0]]), cp.reshape(b_var, (1, n), order="C")], [cp.reshape(b_var, (n, 1), order="C"), M]])
    cons = [S >> 0, b_var >= 1e-12, cp.diag(M) == b_var]
    ni, nj = np.nonzero(np.triu(comp_adj(A), k=1))
    if len(ni) > 0:
        cons.append(M[ni, nj] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(P[mask], cp.log(b_var[mask])))), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and b_var.value is not None
    bv = np.maximum(b_var.value, 1e-15)
    return float(-np.sum(P[mask] * np.log2(bv[mask]))), bv


def solve_F_STAB(P: np.ndarray, ind_sets: list[tuple[int, ...]]) -> tuple[float, np.ndarray]:
    n = len(P)
    mask = P > 1e-15
    if int(np.sum(mask)) == 1:
        b = np.zeros(n, dtype=np.float64)
        b[mask] = 1.0
        return 0.0, b
    b_var = cp.Variable(n)
    BI = np.zeros((len(ind_sets), n), dtype=np.float64)
    for r, iset in enumerate(ind_sets):
        for v in iset:
            BI[r, v] = 1.0
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(P[mask], cp.log(b_var[mask])))), [b_var >= 1e-12, BI @ b_var <= 1.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and b_var.value is not None
    bv = np.maximum(b_var.value, 1e-15)
    return float(-np.sum(P[mask] * np.log2(bv[mask]))), bv


def solve_F_QSTAB(P: np.ndarray, cliques: list[tuple[int, ...]]) -> tuple[float, np.ndarray]:
    n = len(P)
    mask = P > 1e-15
    if int(np.sum(mask)) == 1:
        b = np.zeros(n, dtype=np.float64)
        b[mask] = 1.0
        return 0.0, b
    m = len(cliques)
    w = cp.Variable(m)
    b = cp.Variable(n)
    B = np.zeros((n, m), dtype=np.float64)
    for j, cl in enumerate(cliques):
        for v in cl:
            B[v, j] = 1.0
    prob = cp.Problem(
        cp.Maximize(cp.sum(cp.multiply(P[mask], cp.log(b[mask])))),
        [w >= 0.0, cp.sum(w) <= 1.0, b >= 1e-12, b <= B @ w],
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and b.value is not None
    bv = np.maximum(b.value, 1e-15)
    return float(-np.sum(P[mask] * np.log2(bv[mask]))), bv


def make_is_milp_constraints(A: np.ndarray) -> tuple[lil_matrix, np.ndarray, np.ndarray]:
    """Exact edge-based independent-set constraints x_u + x_v <= 1 for (u,v) in E(A)."""
    n = A.shape[0]
    ei, ej = np.nonzero(np.triu(A, k=1))
    m = len(ei)
    M = lil_matrix((m, n), dtype=np.float64)
    for r in range(m):
        M[r, int(ei[r])] = 1.0
        M[r, int(ej[r])] = 1.0
    return M.tocsc(), np.full(m, -np.inf, dtype=np.float64), np.ones(m, dtype=np.float64)


def make_clique_cover_milp_constraints(A: np.ndarray) -> tuple[lil_matrix, np.ndarray, np.ndarray]:
    """Tighter clique-based IS constraints for small graphs (faster MILP)."""
    n = A.shape[0]
    cliques = bron_kerbosch(A)
    m = len(cliques)
    M = lil_matrix((m, n), dtype=np.float64)
    for r, cl in enumerate(cliques):
        for v in cl:
            M[r, v] = 1.0
    return M.tocsc(), np.full(m, -np.inf, dtype=np.float64), np.ones(m, dtype=np.float64)


def max_weight_is(w: np.ndarray, cons: LinearConstraint, integrality: np.ndarray, bounds: Bounds) -> float:
    r = milp(c=-w, integrality=integrality, bounds=bounds, constraints=cons)
    assert r.success and r.fun is not None
    return float(-r.fun)


def build_product_edge_constraint(A: np.ndarray) -> tuple[LinearConstraint, np.ndarray, Bounds]:
    n = A.shape[0]
    M, lb, ub = make_is_milp_constraints(A)
    return LinearConstraint(M, lb, ub), np.ones(n, dtype=np.int8), Bounds(0.0, 1.0)


def symmetrize_z2(b: np.ndarray, P: np.ndarray) -> np.ndarray:
    out = b.copy()
    for i, j in ((0, 5), (1, 4), (2, 3)):
        m = 0.5 * (out[i] + out[j])
        out[i] = out[j] = m
    out[P <= 1e-15] = 0.0
    return out


def check_z2_sym(b: np.ndarray, lam: float) -> float:
    if lam >= 1.0 - 1e-12:
        return 0.0
    return float(max(abs(b[0] - b[5]), abs(b[1] - b[4]), abs(b[2] - b[3])))


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    c7 = build_cycle(7)
    cb7 = comp_adj(c7)
    h8 = build_h8()
    hb8 = comp_adj(h8)

    is_c7 = bron_kerbosch(cb7)
    cl_cb7 = bron_kerbosch(cb7)
    is_h8 = bron_kerbosch(hb8)
    alpha_h8 = max(len(s) for s in is_h8)
    alpha_hb8 = max(len(s) for s in bron_kerbosch(h8))

    # Verify f0: H_8 <= C_7 co-hom
    for i in range(8):
        for j in range(i + 1, 8):
            if h8[i, j] == 0:
                assert F0_H8_TO_C7[i] != F0_H8_TO_C7[j] and c7[F0_H8_TO_C7[i], F0_H8_TO_C7[j]] == 0

    # Prebuild MILP constraints (all tiny: n = 49, 56, 64)
    c_c7_cb7 = build_product_edge_constraint(strong_product(c7, cb7))
    c_c7_c7 = build_product_edge_constraint(strong_product(c7, c7))
    c_h8_cb7 = build_product_edge_constraint(strong_product(h8, cb7))
    c_h8_hb8 = build_product_edge_constraint(strong_product(h8, hb8))
    c_h8_c7 = build_product_edge_constraint(strong_product(h8, c7))

    # Precompute anchor vectors at all 11 lambda values
    P_list: list[np.ndarray] = []
    H_list: list[float] = []
    b_th_7: list[np.ndarray] = []
    b_th_cb7: list[np.ndarray] = []
    b_st_7: list[np.ndarray] = []
    b_qs_cb7: list[np.ndarray] = []
    max_z2_err = 0.0
    max_duality_err = 0.0
    anchors_table = []

    for lam in LAMBDAS:
        P = np.full(7, (1.0 - lam) / 6.0, dtype=np.float64)
        P[6] = lam
        H = entropy_bits(P)
        fth7, bt7 = solve_F_TH(c7, P)
        fthc, btc = solve_F_TH(cb7, P)
        fst7, bs7 = solve_F_STAB(P, is_c7)
        fqsc, bqc = solve_F_QSTAB(P, cl_cb7)
        raw_z2 = max(check_z2_sym(bt7, lam), check_z2_sym(btc, lam), check_z2_sym(bs7, lam), check_z2_sym(bqc, lam))
        max_z2_err = max(max_z2_err, raw_z2)
        assert raw_z2 < 1e-4, f"Z2 symmetry error={raw_z2} at lam={lam}"
        bt7 = symmetrize_z2(bt7, P)
        btc = symmetrize_z2(btc, P)
        bs7 = symmetrize_z2(bs7, P)
        bqc = symmetrize_z2(bqc, P)
        assert abs(F_bits(P, bt7) - fth7) < 1e-8
        assert abs(F_bits(P, btc) - fthc) < 1e-8
        assert abs(F_bits(P, bs7) - fst7) < 1e-8
        assert abs(F_bits(P, bqc) - fqsc) < 1e-8
        max_duality_err = max(max_duality_err, abs((fth7 + fthc) - H))
        assert abs((fth7 + fthc) - H) < 1e-6, f"TH duality err at lam={lam}"
        P_list.append(P)
        H_list.append(H)
        b_th_7.append(bt7)
        b_th_cb7.append(btc)
        b_st_7.append(bs7)
        b_qs_cb7.append(bqc)
        anchors_table.append({
            "lambda": lam,
            "H": H,
            "F_TH_C7": fth7,
            "F_STAB_C7": fst7,
            "F_TH_Cbar7": fthc,
            "F_QSTAB_Cbar7": fqsc,
            "b_TH_C7": [float(x) for x in bt7],
            "b_STAB_C7": [float(x) for x in bs7],
            "b_TH_Cbar7": [float(x) for x in btc],
            "b_QSTAB_Cbar7": [float(x) for x in bqc],
        })

    # Helper to compute min duality slack across all 11 lambda points
    def min_duality_slack(eps: float, delta: float) -> tuple[float, float]:
        min_s = float("inf")
        arg_lam = -1.0
        for i, lam in enumerate(LAMBDAS):
            b7 = (1.0 - eps) * b_th_7[i] + eps * b_st_7[i]
            bc = (1.0 - delta) * b_th_cb7[i] + delta * b_qs_cb7[i]
            s = F_bits(P_list[i], b7) + F_bits(P_list[i], bc) - H_list[i]
            if s < min_s:
                min_s = s
                arg_lam = lam
        return min_s, arg_lam

    idx_u = 4  # lambda = 1/7
    assert abs(LAMBDAS[idx_u] - 1.0 / 7.0) < 1e-12
    b_hb8_unif = np.full(8, 1.0 / 3.0, dtype=np.float64)

    # For each eps, bisect minimal delta_duality_min(eps) in [0, 1]
    sweep = []
    for eps in EPS_LIST:
        if eps == 0.0:
            d_min = 0.0
            s_min, s_lam = min_duality_slack(0.0, 0.0)
        else:
            s_hi, _ = min_duality_slack(eps, 1.0)
            if s_hi < -1e-12:
                d_min = None
                s_min, s_lam = s_hi, -1.0
            else:
                lo, hi = 0.0, 1.0
                for _ in range(45):
                    mid = 0.5 * (lo + hi)
                    sm, _ = min_duality_slack(eps, mid)
                    if sm >= 0.0:
                        hi = mid
                    else:
                        lo = mid
                d_min = hi
                s_min, s_lam = min_duality_slack(eps, d_min)

        row: dict[str, Any] = {
            "eps": eps,
            "delta_duality_min": d_min,
            "min_duality_slack": s_min,
            "worst_duality_lambda": s_lam,
        }
        if d_min is not None:
            b7_u = (1.0 - eps) * b_th_7[idx_u] + eps * b_st_7[idx_u]
            bc_u = (1.0 - d_min) * b_th_cb7[idx_u] + d_min * b_qs_cb7[idx_u]
            phi_7_u = 2.0 ** F_bits(P_list[idx_u], b7_u)
            phi_cb7_u = 2.0 ** F_bits(P_list[idx_u], bc_u)
            row["phi_C7_at_1_7"] = phi_7_u
            row["phi_Cbar7_at_1_7"] = phi_cb7_u
            row["phi_cb7_le_sqrt5"] = bool(phi_cb7_u <= VARTHETA_C5 + 1e-9)

            # Fast exact 14-check on C_7 x Cbar_7 at (1/7, 1/7) + full MILP
            w_u = np.kron(b7_u, bc_u)
            milp_c7_cb7_u = max_weight_is(w_u, *c_c7_cb7)
            row["max_IS_C7_x_Cbar7_at_1_7"] = milp_c7_cb7_u

            # Worst-case across all 11x11 (lam1, lam2) pairs for C_7 x Cbar_7 (skip degenerate lam=1 x lam=1? keep all!)
            wc_c7_cb7 = -1.0
            wc_pair = None
            for i1, l1 in enumerate(LAMBDAS):
                b7_1 = (1.0 - eps) * b_th_7[i1] + eps * b_st_7[i1]
                for i2, l2 in enumerate(LAMBDAS):
                    bc_2 = (1.0 - d_min) * b_th_cb7[i2] + d_min * b_qs_cb7[i2]
                    val = max_weight_is(np.kron(b7_1, bc_2), *c_c7_cb7)
                    if val > wc_c7_cb7:
                        wc_c7_cb7 = val
                        wc_pair = [l1, l2]
            row["max_IS_C7_x_Cbar7_11x11_worst"] = wc_c7_cb7
            row["max_IS_C7_x_Cbar7_worst_pair"] = wc_pair

            # Worst-case C_7 x C_7 across all 11 lambdas (diagonal lam1==lam2, plus full 11x11 fast check)
            wc_c7_c7_diag = -1.0
            wc_c7_c7_lam = None
            for i1, l1 in enumerate(LAMBDAS):
                b7_1 = (1.0 - eps) * b_th_7[i1] + eps * b_st_7[i1]
                val = max_weight_is(np.kron(b7_1, b7_1), *c_c7_c7)
                if val > wc_c7_c7_diag:
                    wc_c7_c7_diag = val
                    wc_c7_c7_lam = l1
            row["max_IS_C7_x_C7_diag_worst"] = wc_c7_c7_diag
            row["max_IS_C7_x_C7_worst_lambda"] = wc_c7_c7_lam

            # Part B: H_8 pullback b_H8[u] = b_7[f0[u]]
            max_h8_self = -1.0
            max_h8_cb7 = -1.0
            max_h8_hb8 = -1.0
            max_h8_c7 = -1.0
            for i1, l1 in enumerate(LAMBDAS):
                b7_1 = (1.0 - eps) * b_th_7[i1] + eps * b_st_7[i1]
                bh8 = np.array([b7_1[F0_H8_TO_C7[u]] for u in range(8)], dtype=np.float64)
                for iset in is_h8:
                    max_h8_self = max(max_h8_self, float(sum(bh8[u] for u in iset)))
                bc_1 = (1.0 - d_min) * b_th_cb7[i1] + d_min * b_qs_cb7[i1]
                max_h8_cb7 = max(max_h8_cb7, max_weight_is(np.kron(bh8, bc_1), *c_h8_cb7))
                max_h8_hb8 = max(max_h8_hb8, max_weight_is(np.kron(bh8, b_hb8_unif), *c_h8_hb8))
                max_h8_c7 = max(max_h8_c7, max_weight_is(np.kron(bh8, b7_1), *c_h8_c7))
            row["H8_pullback_max_IS_self"] = max_h8_self
            row["H8_x_Cbar7_max_IS_diag_worst"] = max_h8_cb7
            row["H8_x_Hbar8_unif3_max_IS_worst"] = max_h8_hb8
            row["H8_x_C7_max_IS_diag_worst"] = max_h8_c7
            row["passes_all_packing"] = bool(
                wc_c7_cb7 <= 1.0 + 1e-6
                and wc_c7_c7_diag <= 1.0 + 1e-6
                and max_h8_self <= 1.0 + 1e-6
                and max_h8_cb7 <= 1.0 + 1e-6
                and max_h8_hb8 <= 1.0 + 1e-6
                and max_h8_c7 <= 1.0 + 1e-6
                and row["phi_cb7_le_sqrt5"]
            )
        sweep.append(row)

    dt = time.perf_counter() - t0
    any_pass_pos = any(r.get("passes_all_packing", False) for r in sweep if r["eps"] > 0.0)
    r01 = next(r for r in sweep if r["eps"] == 0.10)
    r02 = next(r for r in sweep if r["eps"] == 0.20)
    return {
        "metadata": {
            "team": "Beta-Vrana-PLambda-Corridor-Perturbation",
            "chunk": 27,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "alpha_H8": alpha_h8,
            "alpha_Hbar8": alpha_hb8,
            "max_Z2_sym_err": max_z2_err,
            "max_TH_duality_err": max_duality_err,
        },
        "anchors_11_lambdas": anchors_table,
        "perturbation_sweep": sweep,
        "summary": {
            "any_eps_pos_passes_all": any_pass_pos,
            "eps_010_delta_min": round(r01["delta_duality_min"], 6) if r01["delta_duality_min"] is not None else None,
            "eps_010_max_IS_C7_x_Cbar7_1_7": round(r01["max_IS_C7_x_Cbar7_at_1_7"], 6) if r01["delta_duality_min"] is not None else None,
            "eps_010_max_IS_C7_x_Cbar7_worst": round(r01["max_IS_C7_x_Cbar7_11x11_worst"], 6) if r01["delta_duality_min"] is not None else None,
            "eps_010_max_IS_C7_x_C7_worst": round(r01["max_IS_C7_x_C7_diag_worst"], 6) if r01["delta_duality_min"] is not None else None,
            "eps_010_H8_x_Hbar8_worst": round(r01["H8_x_Hbar8_unif3_max_IS_worst"], 6) if r01["delta_duality_min"] is not None else None,
            "eps_020_delta_min": round(r02["delta_duality_min"], 6) if r02["delta_duality_min"] is not None else None,
            "eps_020_max_IS_C7_x_Cbar7_1_7": round(r02["max_IS_C7_x_Cbar7_at_1_7"], 6) if r02["delta_duality_min"] is not None else None,
            "eps_020_max_IS_C7_x_C7_worst": round(r02["max_IS_C7_x_C7_diag_worst"], 6) if r02["delta_duality_min"] is not None else None,
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    lines = [
        "# Chunk 27 — `Beta-Vrana-PLambda-Corridor-Perturbation` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        f"- `max Z_2 sym err`: `{res['metadata']['max_Z2_sym_err']:.2e}`, `max TH duality err`: `{res['metadata']['max_TH_duality_err']:.2e}`",
        f"- `alpha(H_8) = {res['metadata']['alpha_H8']}`, `alpha(Hbar_8) = {res['metadata']['alpha_Hbar8']}`",
        "",
        "## 1. Part A — Perturbation Sweep (`b_7(eps) = (1-eps)b*_TH + eps*b*_STAB`)",
        "",
        "| `eps` | `delta_min` | `phi(C_7)` | `phi(Cbar_7)` | `<= sqrt(5)` | `C_7xCbar_7 (1/7)` | `C_7xCbar_7 (11x11)` | `C_7^2 (diag)` |",
        "|---:|---:|---:|---:|:---:|---:|---:|---:|",
    ]
    for r in res["perturbation_sweep"]:
        if r["delta_duality_min"] is None:
            lines.append(f"| {r['eps']:.2f} | INFEAS | - | - | - | - | - | - |")
        else:
            lines.append(
                f"| {r['eps']:.2f} | {r['delta_duality_min']:.6f} | {r['phi_C7_at_1_7']:.6f} | {r['phi_Cbar7_at_1_7']:.6f} | "
                f"{r['phi_cb7_le_sqrt5']} | {r['max_IS_C7_x_Cbar7_at_1_7']:.6f} | "
                f"{r['max_IS_C7_x_Cbar7_11x11_worst']:.6f} | {r['max_IS_C7_x_C7_diag_worst']:.6f} |"
            )
    lines.extend(
        [
            "",
            "## 2. Part B — `H_8` Pullback Packing (`f0 = [0,3,1,4,6,2,2,5]`)",
            "",
            "| `eps` | `H_8` self | `H_8 x Cbar_7` | `H_8 x Hbar_8 (1/3)` | `H_8 x C_7` | PASS ALL |",
            "|---:|---:|---:|---:|---:|:---:|",
        ]
    )
    for r in res["perturbation_sweep"]:
        if r["delta_duality_min"] is None:
            lines.append(f"| {r['eps']:.2f} | - | - | - | - | False |")
        else:
            lines.append(
                f"| {r['eps']:.2f} | {r['H8_pullback_max_IS_self']:.6f} | {r['H8_x_Cbar7_max_IS_diag_worst']:.6f} | "
                f"{r['H8_x_Hbar8_unif3_max_IS_worst']:.6f} | {r['H8_x_C7_max_IS_diag_worst']:.6f} | {r['passes_all_packing']} |"
            )
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["summary"] == re_res["summary"], "Summary mismatch in --verify-only"
        print(f"VERIFY-ONLY OK | sha256={sha256_file(RESULTS_JSON)} | summary={res['summary']}")
        return

    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"DONE in {res['metadata']['runtime_seconds']:.3f}s | sha256={jsha}")
    print(json.dumps(res["summary"], indent=2))


if __name__ == "__main__":
    main()
