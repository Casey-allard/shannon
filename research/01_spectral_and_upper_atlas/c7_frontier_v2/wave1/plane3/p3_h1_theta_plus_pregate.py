#!/home/callard/shannon/.venv/bin/python -B
"""
P3-H1.v1: Exact Level-1 Shor/Lasserre theta_+ Pre-Gate on Gamma_15 and Gamma_fine (41-state).

Computes and cross-checks:
  1. Exact weighted independence number alpha(G, w) via exact integer MILP + 0-conflict check.
  2. Exact weighted Lovasz theta(G, w) (both X-form and Moment-form, asserting agreement < 1e-5).
  3. Exact weighted Schrijver theta'(G, w) (both X-form and Moment-form, asserting agreement < 1e-5).
  4. Exact Moment-RLT SDP (0 <= P_ij <= p_i, 1 - p_i - p_j + P_ij >= 0) via exact cutting-plane separation.
  5. Exact Level-1 Shor/Lasserre theta_+(G, w) with ALL RLT + ALL O(m^3) triangle inequalities:
       P_ij + P_ik - P_jk <= p_i
       p_i + p_j + p_k - P_ij - P_ik - P_jk <= 1
     via exact vectorized cutting-plane separation (and verified against direct full-constraint solve on Gamma_15),
     with exhaustive post-solve verification over ALL O(m^2) RLT and ALL O(m^3) triangle inequalities to <= 1e-6.
  6. Comparison against Wave 25 certified baseline (3.258839180620259), H_7 ceiling (3.258842722868),
     and target headroom (3.258844).

Strictly read-only on legacy paths; writes JSON only inside wave1/plane3/.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import itertools
import json
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3")
CERT_AB_PATH = Path(
    "/mnt/nvme2tb/shannon_external/c7_proof_bundle/c7_proof_bundle/certificates/frontier_theorems_A_B_cert.json"
)
GAMMA_FINE_PATH = Path("/mnt/nvme2tb/shannon_wave2/w2_b_gamma15/logs/gamma_fine_data.txt")
WAVE25_BASELINE = 3.258839180620259
H7_CEILING = 3.258842722868
HEADROOM_TARGET = 3.258844


def build_gamma15() -> Tuple[List[str], np.ndarray, np.ndarray]:
    """Reconstruct exact 15-state Gamma_15 (names, weights, SEP matrix) from frontier_theorems_A_B_cert.json."""
    cert_ab = json.loads(CERT_AB_PATH.read_text(encoding="utf-8"))
    n5 = 16807
    pow7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    idx5 = np.arange(n5, dtype=np.int32)
    w5 = np.column_stack([(idx5 // p) % 7 for p in pow7]).astype(np.int32)
    shifts3 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)
    nbr_idx = ((w5[:, None, :] + shifts3[None, :, :]) % 7) @ pow7
    adj5 = np.zeros((n5, n5), dtype=bool)
    adj5[np.arange(n5)[:, None], nbr_idx] = True

    g5 = cert_ab["G5_explicit_sets"]
    B5 = np.array(g5["B5_359"], dtype=np.int32)
    R5 = np.array(g5["R5_8"], dtype=np.int32)
    PH5 = np.array(g5["PH5_8"], dtype=np.int32)
    PV5 = np.array(g5["PV5_8"], dtype=np.int32)
    X5 = np.array(g5["X5_367"], dtype=np.int32)

    ph_set = set(PH5.tolist())
    ph_list: List[int] = []
    pv_list: List[int] = []
    for i in range(8):
        r = int(R5[i])
        if r in ph_set:
            q = [int(PV5[j]) for j in range(8) if adj5[r, PV5[j]]][0]
            ph_list.append(r)
            pv_list.append(q)
        else:
            q = [int(PH5[j]) for j in range(8) if adj5[r, PH5[j]]][0]
            ph_list.append(q)
            pv_list.append(r)

    A_idx, B_idx, C_idx = [0, 1, 6], [2, 3, 4], [5, 7]
    HA = np.array([ph_list[i] for i in A_idx], dtype=np.int32)
    VA = np.array([pv_list[i] for i in A_idx], dtype=np.int32)
    HB = np.array([ph_list[i] for i in B_idx], dtype=np.int32)
    VB = np.array([pv_list[i] for i in B_idx], dtype=np.int32)
    HC = np.array([ph_list[i] for i in C_idx], dtype=np.int32)
    VC = np.array([pv_list[i] for i in C_idx], dtype=np.int32)

    inHA = np.any(adj5[:, HA], axis=1)
    inVA = np.any(adj5[:, VA], axis=1)
    inHB = np.any(adj5[:, HB], axis=1)
    inVB = np.any(adj5[:, VB], axis=1)
    inHC = np.any(adj5[:, HC], axis=1)
    inVC = np.any(adj5[:, VC], axis=1)

    xbuck: Dict[str, List[int]] = {}
    for x in X5.tolist():
        sA = (1 if inHA[x] else 0) + (2 if inVA[x] else 0)
        sB = (1 if inHB[x] else 0) + (2 if inVB[x] else 0)
        sC = (1 if inHC[x] else 0) + (2 if inVC[x] else 0)
        xbuck.setdefault(f"X{sA}{sB}{sC}", []).append(x)

    names = ["B5", "HA", "VA", "HB", "VB", "HC", "VC"] + sorted(xbuck.keys())
    sets = [B5, HA, VA, HB, VB, HC, VC] + [np.array(xbuck[k], dtype=np.int32) for k in sorted(xbuck.keys())]
    m = len(sets)
    W = np.array([len(s) for s in sets], dtype=np.float64)
    SEP = np.zeros((m, m), dtype=np.int32)
    for i in range(m):
        for j in range(m):
            if i != j and not np.any(adj5[np.ix_(sets[i], sets[j])]):
                SEP[i, j] = 1
    assert np.array_equal(SEP, SEP.T)
    assert np.all(np.diag(SEP) == 0)
    return names, W, SEP


def load_gamma_fine() -> Tuple[List[str], np.ndarray, np.ndarray]:
    """Load exact 41-state Gamma_fine from gamma_fine_data.txt."""
    lines = [ln.strip() for ln in GAMMA_FINE_PATH.read_text(encoding="utf-8").splitlines() if ln.strip()]
    nf = int(lines[0])
    W = np.array([float(lines[1 + i]) for i in range(nf)], dtype=np.float64)
    SEP = np.array([[int(x) for x in lines[1 + nf + i].split()] for i in range(nf)], dtype=np.int32)
    assert SEP.shape == (nf, nf)
    assert np.array_equal(SEP, SEP.T)
    assert np.all(np.diag(SEP) == 0)
    names = [f"F{i:02d}_w{int(W[i])}" for i in range(nf)]
    return names, W, SEP


def solve_exact_weighted_alpha(W: np.ndarray, SEP: np.ndarray) -> Dict[str, Any]:
    """Exact weighted independence number via binary MILP + independent 0-conflict assertion."""
    m = len(W)
    conf = 1 - SEP
    np.fill_diagonal(conf, 0)
    edges = [(i, j) for i in range(m) for j in range(i + 1, m) if conf[i, j] == 1]
    A = np.zeros((len(edges), m), dtype=np.float64)
    for r, (i, j) in enumerate(edges):
        A[r, i] = 1.0
        A[r, j] = 1.0
    res_lp = linprog(
        c=-W,
        A_ub=A,
        b_ub=np.ones(len(edges), dtype=np.float64),
        bounds=(0.0, 1.0),
        method="highs",
    )
    assert res_lp.success, f"Edge LP failed: {res_lp.message}"
    edge_lp_val = float(-res_lp.fun)

    res = milp(
        c=-W,
        integrality=np.ones(m, dtype=np.int32),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A, -np.inf, np.ones(len(edges), dtype=np.float64)),
    )
    assert res.success, f"MILP failed: {res.message}"
    x = np.rint(res.x).astype(np.int32)
    supp = np.flatnonzero(x == 1).tolist()
    for a in supp:
        for b in supp:
            if a != b:
                assert SEP[a, b] == 1, f"Conflict edge ({a}, {b}) in MILP witness!"
    val = int(round(float(np.dot(W, x))))
    return {
        "alpha": val,
        "rate": val ** 0.2,
        "edge_lp": edge_lp_val,
        "edge_lp_rate": edge_lp_val ** 0.2,
        "support_indices": supp,
        "support_weights": [int(W[i]) for i in supp],
        "num_conflict_edges": len(edges),
    }


def solve_x_form_theta(W: np.ndarray, SEP: np.ndarray, nonneg: bool = False) -> Tuple[float, np.ndarray]:
    """GLS X-form SDP for weighted Lovasz theta (nonneg=False) and Schrijver theta' (nonneg=True)."""
    m = len(W)
    w_scale = float(np.max(W))
    sw = np.sqrt(W / w_scale)
    W_mat = np.outer(sw, sw)
    X = cp.Variable((m, m), PSD=True)
    cons = [cp.trace(X) == 1]
    conf_mask = SEP == 0
    np.fill_diagonal(conf_mask, False)
    ci, cj = np.where(np.triu(conf_mask, 1))
    if len(ci) > 0:
        cons.append(X[ci, cj] == 0)
    if nonneg:
        cons.append(X >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_mat, X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=500)
    assert prob.status == cp.OPTIMAL, f"X-form status={prob.status}"
    return float(prob.value) * w_scale, np.array(X.value, dtype=np.float64)


def find_violated_rlt(
    p: np.ndarray, P: np.ndarray, ni: np.ndarray, nj: np.ndarray, tol: float = 1e-7, max_cuts: int = 300
) -> Tuple[List[Tuple[int, int, int]], float]:
    """
    Exact vectorized scan over ALL non-conflict pairs (i, j) for RLT inequalities:
      code 1: P[i, j] - p[i] <= 0
      code 2: P[i, j] - p[j] <= 0
      code 3: p[i] + p[j] - P[i, j] - 1 <= 0
    """
    if len(ni) == 0:
        return [], 0.0
    v1 = P[ni, nj] - p[ni]
    v2 = P[ni, nj] - p[nj]
    v3 = p[ni] + p[nj] - P[ni, nj] - 1.0
    gmax = float(max(0.0, np.max(v1), np.max(v2), np.max(v3)))
    cuts: List[Tuple[float, int, int, int]] = []
    for code, arr in ((1, v1), (2, v2), (3, v3)):
        pos = np.where(arr > tol)[0]
        if len(pos) > 0:
            vals = arr[pos]
            ord_idx = np.argsort(vals)[::-1][:max_cuts]
            for idx in ord_idx:
                k = int(pos[idx])
                cuts.append((float(vals[idx]), code, int(ni[k]), int(nj[k])))
    cuts.sort(key=lambda t: t[0], reverse=True)
    return [(c[1], c[2], c[3]) for c in cuts[:max_cuts]], gmax


def find_violated_triangles(
    p: np.ndarray, P: np.ndarray, tol: float = 1e-7, max_cuts: int = 400
) -> Tuple[List[Tuple[int, int, int, int]], float]:
    """
    Exact vectorized scan over ALL O(m^3) triples for:
      type 1: P[i,j] + P[i,k] - P[j,k] - p[i] <= 0  (distinct i, j < k)
      type 2: p[i] + p[j] + p[k] - P[i,j] - P[i,k] - P[j,k] - 1 <= 0  (i < j < k)
    """
    m = len(p)
    idx = np.arange(m)
    V1 = P[:, :, None] + P[:, None, :] - P[None, :, :] - p[:, None, None]
    mask1 = (
        (idx[None, :, None] < idx[None, None, :])
        & (idx[:, None, None] != idx[None, :, None])
        & (idx[:, None, None] != idx[None, None, :])
    )
    V1_masked = np.where(mask1, V1, -1e9)
    max_v1 = float(np.max(V1_masked))

    V2 = p[:, None, None] + p[None, :, None] + p[None, None, :] - P[:, :, None] - P[:, None, :] - P[None, :, :] - 1.0
    mask2 = (idx[:, None, None] < idx[None, :, None]) & (idx[None, :, None] < idx[None, None, :])
    V2_masked = np.where(mask2, V2, -1e9)
    max_v2 = float(np.max(V2_masked))

    global_max = max(0.0, max_v1, max_v2)
    cuts: List[Tuple[float, int, int, int, int]] = []
    if max_v1 > tol:
        ii, jj, kk = np.where(V1_masked > tol)
        vals = V1_masked[ii, jj, kk]
        order = np.argsort(vals)[::-1][:max_cuts]
        for pos in order:
            cuts.append((float(vals[pos]), 1, int(ii[pos]), int(jj[pos]), int(kk[pos])))
    if max_v2 > tol:
        ii, jj, kk = np.where(V2_masked > tol)
        vals = V2_masked[ii, jj, kk]
        order = np.argsort(vals)[::-1][:max_cuts]
        for pos in order:
            cuts.append((float(vals[pos]), 2, int(ii[pos]), int(jj[pos]), int(kk[pos])))
    cuts.sort(key=lambda t: t[0], reverse=True)
    return [(c[1], c[2], c[3], c[4]) for c in cuts[:max_cuts]], global_max


def solve_moment_hierarchy(
    W: np.ndarray,
    SEP: np.ndarray,
    level: str = "theta_plus",
    direct_all_triangles: bool = False,
    tol_cut: float = 5e-7,
    max_rounds: int = 25,
) -> Dict[str, Any]:
    """
    Solve Moment-SDP hierarchy on (G, w):
      - 'theta':       M >> 0, M[0,0]=1, diag(P)=p, P_E=0
      - 'theta_prime': + P >= 0
      - 'rlt':         + exact cutting-plane RLT (0 <= P_ij <= p_i, 1 - p_i - p_j + P_ij >= 0)
      - 'theta_plus':  + exact cutting-plane RLT + ALL O(m^3) triangle inequalities
    """
    t0 = time.perf_counter()
    m = len(W)
    conf = 1 - SEP
    np.fill_diagonal(conf, 0)
    ci, cj = np.where(np.triu(conf == 1, 1))
    ni, nj = np.where(np.triu(conf == 0, 1))

    active_rlt: List[Tuple[int, int, int]] = []
    seen_rlt = set()
    active_tri: List[Tuple[int, int, int, int]] = []
    seen_tri = set()

    if level in ("rlt", "theta_plus") and direct_all_triangles:
        for k in range(len(ni)):
            i_k, j_k = int(ni[k]), int(nj[k])
            for code in (1, 2, 3):
                active_rlt.append((code, i_k, j_k))
                seen_rlt.add((code, i_k, j_k))
    if level == "theta_plus" and direct_all_triangles:
        for i in range(m):
            for j in range(m):
                if j == i:
                    continue
                for k in range(j + 1, m):
                    if k == i:
                        continue
                    active_tri.append((1, i, j, k))
                    seen_tri.add((1, i, j, k))
        for i in range(m):
            for j in range(i + 1, m):
                for k in range(j + 1, m):
                    active_tri.append((2, i, j, k))
                    seen_tri.add((2, i, j, k))

    rounds = 0
    val = float("nan")
    p_opt = np.zeros(m)
    P_opt = np.zeros((m, m))
    max_rlt_viol = 0.0
    max_tri_viol = 0.0
    status = "unknown"
    solver_used = "unknown"
    w_scale = float(np.max(W))
    w_norm = W / w_scale

    while True:
        rounds += 1
        M = cp.Variable((m + 1, m + 1), symmetric=True)
        p = M[0, 1:]
        P = M[1:, 1:]
        cons = [M >> 0, M[0, 0] == 1, cp.diag(P) == p]
        if len(ci) > 0:
            cons.append(P[ci, cj] == 0)
        if level in ("theta_prime", "rlt", "theta_plus"):
            if len(ni) > 0:
                cons.append(P[ni, nj] >= 0)
        if active_rlt:
            r1 = [c for c in active_rlt if c[0] == 1]
            r2 = [c for c in active_rlt if c[0] == 2]
            r3 = [c for c in active_rlt if c[0] == 3]
            if r1:
                a = np.array([c[1] for c in r1], dtype=np.int32)
                b = np.array([c[2] for c in r1], dtype=np.int32)
                cons.append(P[a, b] <= p[a])
            if r2:
                a = np.array([c[1] for c in r2], dtype=np.int32)
                b = np.array([c[2] for c in r2], dtype=np.int32)
                cons.append(P[a, b] <= p[b])
            if r3:
                a = np.array([c[1] for c in r3], dtype=np.int32)
                b = np.array([c[2] for c in r3], dtype=np.int32)
                cons.append(p[a] + p[b] - P[a, b] <= 1)
        if active_tri:
            t1 = [c for c in active_tri if c[0] == 1]
            t2 = [c for c in active_tri if c[0] == 2]
            if t1:
                i1 = np.array([c[1] for c in t1], dtype=np.int32)
                j1 = np.array([c[2] for c in t1], dtype=np.int32)
                k1 = np.array([c[3] for c in t1], dtype=np.int32)
                cons.append(P[i1, j1] + P[i1, k1] - P[j1, k1] <= p[i1])
            if t2:
                i2 = np.array([c[1] for c in t2], dtype=np.int32)
                j2 = np.array([c[2] for c in t2], dtype=np.int32)
                k2 = np.array([c[3] for c in t2], dtype=np.int32)
                cons.append(p[i2] + p[j2] + p[k2] - P[i2, j2] - P[i2, k2] - P[j2, k2] <= 1)

        prob = cp.Problem(cp.Maximize(w_norm @ p), cons)
        if level in ("theta", "theta_prime"):
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=500)
            solver_used = "CLARABEL"
        else:
            prob.solve(solver=cp.SCS, eps=1e-7, max_iters=150000)
            solver_used = "SCS"
        status = str(prob.status)
        assert prob.status == cp.OPTIMAL, f"Moment SDP ({level}, rd={rounds}) not strictly OPTIMAL: {prob.status}"
        val = float(prob.value) * w_scale
        p_opt = np.array(p.value, dtype=np.float64)
        P_opt = np.array(P.value, dtype=np.float64)

        new_rlt, max_rlt_viol = find_violated_rlt(p_opt, P_opt, ni, nj, tol=tol_cut, max_cuts=250)
        new_tri, max_tri_viol = find_violated_triangles(p_opt, P_opt, tol=tol_cut, max_cuts=400)

        if level in ("theta", "theta_prime"):
            break

        added = 0
        if level in ("rlt", "theta_plus"):
            for c in new_rlt:
                if c not in seen_rlt:
                    seen_rlt.add(c)
                    active_rlt.append(c)
                    added += 1
        if level == "theta_plus":
            for c in new_tri:
                if c not in seen_tri:
                    seen_tri.add(c)
                    active_tri.append(c)
                    added += 1

        target_viol = max_rlt_viol if level == "rlt" else max(max_rlt_viol, max_tri_viol)
        if direct_all_triangles or target_viol <= tol_cut or added == 0 or rounds >= max_rounds:
            break

    M_val = np.block([[np.array([[1.0]]), p_opt[None, :]], [p_opt[:, None], P_opt]])
    min_eig = float(np.min(np.linalg.eigvalsh(M_val)))
    max_edge_leak = float(np.max(np.abs(P_opt[ci, cj]))) if len(ci) > 0 else 0.0
    max_diag_err = float(np.max(np.abs(np.diag(P_opt) - p_opt)))
    max_neg_P = float(max(0.0, -np.min(P_opt[ni, nj]))) if (level != "theta" and len(ni) > 0) else 0.0

    assert min_eig >= -1e-6, f"M not PSD: {min_eig}"
    assert max_edge_leak <= 1e-6, f"Edge leak: {max_edge_leak}"
    assert max_diag_err <= 1e-6, f"Diag err: {max_diag_err}"
    if level in ("rlt", "theta_plus"):
        assert max_rlt_viol <= 1e-6, f"RLT not converged: {max_rlt_viol}"
        assert max_neg_P <= 1e-6, f"Negative P_ij: {max_neg_P}"
    if level == "theta_plus":
        assert max_tri_viol <= 1e-6, f"Triangle cuts not converged: {max_tri_viol}"

    rate = val ** 0.2
    return {
        "level": level,
        "solver": solver_used,
        "status": status,
        "value": val,
        "rate_5th_root": rate,
        "delta_vs_wave25": rate - WAVE25_BASELINE,
        "delta_vs_h7_ceiling": rate - H7_CEILING,
        "delta_vs_target_3258844": rate - HEADROOM_TARGET,
        "rounds": rounds,
        "active_rlt_cuts": len(active_rlt),
        "active_triangle_cuts": len(active_tri),
        "max_rlt_violation": max_rlt_viol,
        "max_triangle_violation": max_tri_viol,
        "min_eig_M": min_eig,
        "max_edge_leak": max_edge_leak,
        "max_diag_err": max_diag_err,
        "elapsed_s": time.perf_counter() - t0,
        "p_opt": p_opt.tolist(),
    }


def analyze_graph(label: str, names: List[str], W: np.ndarray, SEP: np.ndarray, check_direct: bool) -> Dict[str, Any]:
    print(f"\n==================== {label} (m={len(W)}, sumW={int(np.sum(W))}) ====================")
    alpha_info = solve_exact_weighted_alpha(W, SEP)
    print(
        f"  [alpha_exact] alpha={alpha_info['alpha']} | rate={alpha_info['rate']:.12f} | "
        f"edge_lp={alpha_info['edge_lp']:.4f} ({alpha_info['edge_lp_rate']:.12f}) | "
        f"edges={alpha_info['num_conflict_edges']} | supp_len={len(alpha_info['support_indices'])}"
    )

    th_x, _ = solve_x_form_theta(W, SEP, nonneg=False)
    thp_x, _ = solve_x_form_theta(W, SEP, nonneg=True)

    res_theta = solve_moment_hierarchy(W, SEP, level="theta")
    res_theta_p = solve_moment_hierarchy(W, SEP, level="theta_prime")
    res_rlt = solve_moment_hierarchy(W, SEP, level="rlt")
    res_tplus = solve_moment_hierarchy(W, SEP, level="theta_plus", direct_all_triangles=False)

    assert abs(th_x - res_theta["value"]) < 1e-5, f"X-form vs Moment theta mismatch: {th_x} vs {res_theta['value']}"
    assert abs(thp_x - res_theta_p["value"]) < 1e-5, f"X-form vs Moment theta' mismatch: {thp_x} vs {res_theta_p['value']}"

    direct_tplus = None
    if check_direct:
        direct_tplus = solve_moment_hierarchy(W, SEP, level="theta_plus", direct_all_triangles=True)
        assert abs(direct_tplus["value"] - res_tplus["value"]) < 1e-4, (
            f"Direct vs cutting-plane theta_+ mismatch: {direct_tplus['value']} vs {res_tplus['value']}"
        )

    for r in (res_theta, res_theta_p, res_rlt, res_tplus):
        print(
            f"  [{r['level']:11s}] val={r['value']:11.7f} | rate={r['rate_5th_root']:.12f} | "
            f"vs_W25={r['delta_vs_wave25']:+.9e} | rlt_v={r['max_rlt_violation']:.1e} | "
            f"tri_v={r['max_triangle_violation']:.1e} | cuts=({r['active_rlt_cuts']},{r['active_triangle_cuts']}) | "
            f"rds={r['rounds']:2d} | {r['elapsed_s']:.2f}s"
        )
    if direct_tplus is not None:
        print(
            f"  [direct_t+  ] val={direct_tplus['value']:11.7f} | rate={direct_tplus['rate_5th_root']:.12f} | "
            f"diff_vs_cp={abs(direct_tplus['value'] - res_tplus['value']):.2e} | "
            f"cuts=({direct_tplus['active_rlt_cuts']},{direct_tplus['active_triangle_cuts']})"
        )

    p_tp = np.array(res_tplus["p_opt"])
    top_idx = np.argsort(W * p_tp)[::-1][:10]
    top_terms = [
        {"idx": int(i), "name": names[i], "W": int(W[i]), "p_tplus": float(p_tp[i]), "contrib": float(W[i] * p_tp[i])}
        for i in top_idx
        if p_tp[i] > 1e-4
    ]
    print("  Top theta_+ support terms:")
    for t in top_terms[:8]:
        print(f"    {t['name']:<10s} W={t['W']:3d} p={t['p_tplus']:.6f} contrib={t['contrib']:.4f}")

    headroom_survives = bool(res_tplus["rate_5th_root"] > HEADROOM_TARGET)
    collapses_to_alpha = bool(abs(res_tplus["value"] - alpha_info["alpha"]) < 1e-4)

    return {
        "label": label,
        "num_states": int(len(W)),
        "sum_weights": int(np.sum(W)),
        "alpha_exact": alpha_info,
        "x_form_check": {
            "theta": th_x,
            "theta_rate": th_x ** 0.2,
            "theta_prime": thp_x,
            "theta_prime_rate": thp_x ** 0.2,
            "max_diff_vs_moment": float(max(abs(th_x - res_theta["value"]), abs(thp_x - res_theta_p["value"]))),
        },
        "theta": res_theta,
        "theta_prime": res_theta_p,
        "rlt": res_rlt,
        "theta_plus": res_tplus,
        "theta_plus_direct_crosscheck": direct_tplus,
        "top_tplus_terms": top_terms,
        "headroom_above_3258844": headroom_survives,
        "collapses_to_single_copy_alpha": collapses_to_alpha,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== P3-H1.v1: Exact Level-1 Shor/Lasserre theta_+ Pre-Gate on Gamma_15 & Gamma_fine ===")
    names15, W15, SEP15 = build_gamma15()
    names41, W41, SEP41 = load_gamma_fine()

    g15_res = analyze_graph("Gamma_15", names15, W15, SEP15, check_direct=True)
    gf_res = analyze_graph("Gamma_fine_41", names41, W41, SEP41, check_direct=False)

    comparison = {
        "theta_rate_gain_fine_minus_15": gf_res["theta"]["rate_5th_root"] - g15_res["theta"]["rate_5th_root"],
        "theta_prime_rate_gain_fine_minus_15": gf_res["theta_prime"]["rate_5th_root"] - g15_res["theta_prime"]["rate_5th_root"],
        "rlt_rate_gain_fine_minus_15": gf_res["rlt"]["rate_5th_root"] - g15_res["rlt"]["rate_5th_root"],
        "theta_plus_rate_gain_fine_minus_15": gf_res["theta_plus"]["rate_5th_root"] - g15_res["theta_plus"]["rate_5th_root"],
        "verdict_gamma15_headroom": "SURVIVES" if g15_res["headroom_above_3258844"] else "COLLAPSES",
        "verdict_gamma_fine_headroom": "SURVIVES" if gf_res["headroom_above_3258844"] else "COLLAPSES",
    }
    print("\n=== Summary Pre-Gate Verdict ===")
    print(f"  Wave 25 certified baseline: {WAVE25_BASELINE:.12f}")
    print(f"  H_7 ceiling:                {H7_CEILING:.12f}")
    print(f"  Headroom target:            {HEADROOM_TARGET:.12f}")
    print(f"  Gamma_15      theta_+^{{1/5}} = {g15_res['theta_plus']['rate_5th_root']:.12f} -> {comparison['verdict_gamma15_headroom']}")
    print(f"  Gamma_fine_41 theta_+^{{1/5}} = {gf_res['theta_plus']['rate_5th_root']:.12f} -> {comparison['verdict_gamma_fine_headroom']}")
    print(f"  Gamma_fine vs Gamma_15 theta'  gain = {comparison['theta_prime_rate_gain_fine_minus_15']:+.9e}")
    print(f"  Gamma_fine vs Gamma_15 theta_+ gain = {comparison['theta_plus_rate_gain_fine_minus_15']:+.9e}")

    payload = {
        "hypothesis": "P3-H1.v1",
        "wave25_baseline": WAVE25_BASELINE,
        "h7_ceiling": H7_CEILING,
        "headroom_target": HEADROOM_TARGET,
        "Gamma_15": g15_res,
        "Gamma_fine_41": gf_res,
        "comparison": comparison,
        "elapsed_s": time.perf_counter() - t0,
    }
    out_path = OUT_DIR / "p3_h1_theta_plus_pregate_results.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} in {payload['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
