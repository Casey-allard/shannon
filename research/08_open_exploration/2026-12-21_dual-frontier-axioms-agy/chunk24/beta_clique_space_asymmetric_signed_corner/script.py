#!/usr/bin/env python3
"""Chunk 24 Beta: Clique-Space Lovasz SDP vartheta_K(G) & Signed-W Nuclear-Norm Duals (W32.3).

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-23/).

  - Part A: On G_27 (27x45, rank(B)=21), find exact max IS I (|I|=6) and check ||B B^+ 1_I - 1_I||_2.
            Solve clique-space Lovasz SDP vartheta_K(G) = max{<J, BWB^T> : W>=0, Tr=1, (BWB^T)_edge=0}
            via CLARABEL + SCS cross-check on {C_5, C_7, Cbar_7, H_8, Hbar_8, G_27} vs vartheta(G).
  - Part B: Exact normalized clique-projection functor B_tilde = D_k^{-1/2} B: verify Kronecker closure
            and exact orthogonal projection P_I^2 = P_I, Tr(P_I) = |I|. Solve exact signed-W nuclear-norm
            duals F1 (diag=1) and F2 (diag=1, nonedge=0) across 12 graphs (incl. C_5^2, C_7^2, C_7xCbar_7,
            G_27) with CLARABEL + SCS checks, evaluate 3-gate W32.3, and audit F3 clique-size tilt.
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
THETA_LB_C23 = 3.2588407547461085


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


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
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


def build_g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def intersect(u: tuple, v: tuple) -> bool:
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

    A = np.zeros((27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int64)
    IB = np.eye(B.shape[0], dtype=np.int64)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int64)
    return (P > 0).astype(np.int64)


def exact_alpha_milp(A: np.ndarray) -> tuple[int, list[int]]:
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    Ml = lil_matrix((len(edges), n), dtype=np.float64)
    for r, (i, j) in enumerate(edges):
        Ml[r, i] = 1.0
        Ml[r, j] = 1.0
    res = milp(
        c=-np.ones(n, dtype=np.float64),
        integrality=np.ones(n, dtype=np.int8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(Ml.tocsc(), -np.inf, np.ones(len(edges), dtype=np.float64)),
    )
    assert res.success
    verts = [i for i in range(n) if res.x[i] > 0.5]
    sub = A[np.ix_(verts, verts)]
    assert int(np.sum(np.triu(sub, k=1))) == 0
    return len(verts), verts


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
    out.sort()
    return out


def build_B_and_Btilde(A: np.ndarray, cliques: list[tuple[int, ...]]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n = A.shape[0]
    B = np.zeros((n, len(cliques)), dtype=np.float64)
    for j, cl in enumerate(cliques):
        for i in cl:
            B[i, j] = 1.0
    dk = np.sum(B, axis=1)
    assert np.all(dk >= 1.0)
    B_tilde = (1.0 / np.sqrt(dk))[:, None] * B
    return B, B_tilde, dk


def solve_vartheta(A: np.ndarray) -> tuple[float, float]:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    vc = float(prob.value)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.SCS, eps=1e-6)
    vs = float(prob.value)
    return vc, abs(vc - vs)


def solve_vartheta_K(A: np.ndarray, B: np.ndarray) -> dict[str, Any]:
    # Exact full-rank column-space reduction: B W B^T (W >= 0) iff Ur Z Ur^T (Z >= 0, r x r)
    U, sv, _ = np.linalg.svd(B, full_matrices=False)
    r = int(np.sum(sv > 1e-10))
    Ur = U[:, :r]
    Z = cp.Variable((r, r), symmetric=True)
    X = Ur @ Z @ Ur.T
    cons = [Z >> 0, cp.trace(Z) == 1.0]
    ei, ej = np.nonzero(np.triu(A, k=1))
    if len(ei) > 0:
        cons.append(X[ei, ej] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    clarabel_err = None
    st_c = "error"
    vc = None
    Xv = None
    eig_z = None
    edge_res = None
    tr_res = None
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        st_c = str(prob.status)
        if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and Z.value is not None:
            vc = float(prob.value)
            Xv = Ur @ Z.value @ Ur.T
            eig_z = float(np.min(np.linalg.eigvalsh(Z.value)))
            edge_res = float(np.max(np.abs(Xv[ei, ej]))) if len(ei) > 0 else 0.0
            tr_res = abs(float(np.trace(Xv)) - 1.0)
    except Exception as exc:
        clarabel_err = str(exc)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=10000)
    st_s = str(prob.status)
    vs = float(prob.value) if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) else None
    if vc is None and vs is not None and Z.value is not None:
        vc = vs
        Xv = Ur @ Z.value @ Ur.T
        eig_z = float(np.min(np.linalg.eigvalsh(Z.value)))
        edge_res = float(np.max(np.abs(Xv[ei, ej]))) if len(ei) > 0 else 0.0
        tr_res = abs(float(np.trace(Xv)) - 1.0)

    if vc is not None:
        assert eig_z is not None and edge_res is not None and tr_res is not None
        assert eig_z >= -1e-6 and edge_res <= 1e-6 and tr_res <= 1e-6, (
            f"Bad residuals: eig={eig_z} edge={edge_res} tr={tr_res}"
        )
    diff = abs(vc - vs) if (vc is not None and vs is not None) else None
    return {
        "reduced_rank_r": r,
        "status_clarabel": st_c,
        "status_scs": st_s,
        "clarabel_error": clarabel_err,
        "vartheta_K_clarabel": vc,
        "vartheta_K_scs": vs,
        "clarabel_scs_diff": diff,
        "min_eig_Z": eig_z,
        "tr_resid": tr_res,
        "edge_resid": edge_res,
    }


def solve_phi_nuclear_sym(
    A: np.ndarray,
    B_tilde: np.ndarray,
    fit_nonedges: bool,
    cross_check_scs: bool = False,
) -> dict[str, Any]:
    """Exact signed-W symmetric nuclear-norm dual:
        min Tr(Wp + Wm) s.t. Wp >= 0, Wm >= 0, W = Wp - Wm,
                             diag(B_tilde W B_tilde^T) == 1,
                             and (if fit_nonedges) (B_tilde W B_tilde^T)_{nonedge} == 0.
    """
    n, k = B_tilde.shape
    Wp = cp.Variable((k, k), symmetric=True)
    Wm = cp.Variable((k, k), symmetric=True)
    M = B_tilde @ (Wp - Wm) @ B_tilde.T
    cons = [Wp >> 0, Wm >> 0, cp.diag(M) == 1.0]
    if fit_nonedges:
        Ac = comp_adj(A)
        ni, nj = np.nonzero(np.triu(Ac, k=1))
        if len(ni) > 0:
            cons.append(M[ni, nj] == 0.0)
    prob = cp.Problem(cp.Minimize(cp.trace(Wp + Wm)), cons)
    clarabel_err = None
    st_c = "error"
    vc = None
    W_val = None
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        st_c = str(prob.status)
        if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and Wp.value is not None and Wm.value is not None:
            vc = float(prob.value)
            W_val = Wp.value - Wm.value
    except Exception as exc:
        clarabel_err = str(exc)

    scs_diff = None
    if vc is None or cross_check_scs:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"phi SCS status={prob.status}"
        vs = float(prob.value)
        if vc is None:
            vc = vs
            W_val = Wp.value - Wm.value
        else:
            scs_diff = abs(vc - vs)

    assert vc is not None and W_val is not None
    Mv = B_tilde @ W_val @ B_tilde.T
    diag_res = float(np.max(np.abs(np.diag(Mv) - 1.0)))
    if fit_nonedges:
        Ac = comp_adj(A)
        ni, nj = np.nonzero(np.triu(Ac, k=1))
        ne_res = float(np.max(np.abs(Mv[ni, nj]))) if len(ni) > 0 else 0.0
    else:
        ne_res = 0.0
    nuc_svd = float(np.sum(np.linalg.svd(W_val, compute_uv=False)))
    assert diag_res <= 1e-5 and ne_res <= 1e-5 and abs(vc - nuc_svd) <= 1e-4, (
        f"phi residual failure: diag={diag_res} ne={ne_res} diff={abs(vc - nuc_svd)}"
    )
    return {
        "status_clarabel": st_c,
        "clarabel_error": clarabel_err,
        "phi_clarabel": vc,
        "nuc_svd_check": nuc_svd,
        "diag_resid": diag_res,
        "nonedge_resid": ne_res,
        "clarabel_scs_diff": scs_diff,
        "W_min_entry": float(np.min(W_val)),
        "W_frac_neg": float(np.mean(W_val < -1e-9)),
    }


def eval_gates(vals: dict[str, float]) -> dict[str, Any]:
    g1 = (
        vals["C_5^2"] <= vals["C_5"] ** 2 + 1e-5
        and vals["C_7^2"] <= vals["C_7"] ** 2 + 1e-5
        and vals["C_7 x Cbar_7"] <= vals["C_7"] * vals["Cbar_7"] + 1e-5
    )
    g2 = vals["C_5"] >= VARTHETA_C5 - 1e-5
    g3 = (vals["C_7"] < VARTHETA_C7 - 1e-5) and (vals["Cbar_7"] > VARTHETA_CBAR7 + 1e-5)
    return {
        "gate1_submult": bool(g1),
        "gate2_C5": bool(g2),
        "gate3_W32_3": bool(g3),
        "all_pass": bool(g1 and g2 and g3),
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    graphs = {
        "K_2": build_cycle(2),
        "P_3": build_path(3),
        "P_6": build_path(6),
        "C_5": build_cycle(5),
        "C_7": build_cycle(7),
        "Cbar_7": comp_adj(build_cycle(7)),
        "H_8": build_h8(),
        "Hbar_8": comp_adj(build_h8()),
        "G_27": build_g27(),
    }
    graphs["C_5^2"] = strong_product(graphs["C_5"], graphs["C_5"])
    graphs["C_7^2"] = strong_product(graphs["C_7"], graphs["C_7"])
    graphs["C_7 x Cbar_7"] = strong_product(graphs["C_7"], graphs["Cbar_7"])

    cliques = {gn: bron_kerbosch(A) for gn, A in graphs.items()}
    BBt_map = {gn: build_B_and_Btilde(graphs[gn], cliques[gn]) for gn in graphs}

    # --- Part A: G_27 IS range test + vartheta_K(G) ---
    g27 = graphs["G_27"]
    al_g27, is_g27 = exact_alpha_milp(g27)
    ind_g27 = np.zeros(27, dtype=np.float64)
    ind_g27[is_g27] = 1.0
    B_g27 = BBt_map["G_27"][0]
    proj_g27 = B_g27 @ (np.linalg.pinv(B_g27) @ ind_g27)
    g27_is_proj_err = float(np.linalg.norm(proj_g27 - ind_g27))

    vt_K_rows: dict[str, Any] = {}
    for gn in ("C_5", "C_7", "Cbar_7", "H_8", "Hbar_8", "G_27"):
        vt, vt_scs_d = solve_vartheta(graphs[gn])
        vk = solve_vartheta_K(graphs[gn], BBt_map[gn][0])
        al, _ = exact_alpha_milp(graphs[gn])
        vt_K_rows[gn] = {
            "alpha": al,
            "vartheta": vt,
            "vartheta_scs_diff": vt_scs_d,
            **vk,
            "gap_vartheta_minus_vartheta_K": (
                vt - vk["vartheta_K_clarabel"] if vk["vartheta_K_clarabel"] is not None else None
            ),
        }

    # --- Part B: Normalized B_tilde Kronecker + P_I projection + F1/F2 nuclear norm SDPs ---
    proj_checks: dict[str, Any] = {}
    for gn in ("C_5", "C_7", "Cbar_7", "H_8", "Hbar_8", "G_27"):
        _, Bt, _ = BBt_map[gn]
        al, iv = exact_alpha_milp(graphs[gn])
        P_I = Bt[iv, :].T @ Bt[iv, :]
        idem_err = float(np.linalg.norm(P_I @ P_I - P_I, ord="fro"))
        tr_err = abs(float(np.trace(P_I)) - float(al))
        assert idem_err < 1e-11 and tr_err < 1e-11
        proj_checks[gn] = {"alpha": al, "idem_fro_err": idem_err, "trace_err": tr_err}

    # Kronecker check for B_tilde on C_7 x Cbar_7, C_5^2, C_7^2
    kron_bt_ok = {}
    for pname, ga, gb in [("C_5^2", "C_5", "C_5"), ("C_7^2", "C_7", "C_7"), ("C_7 x Cbar_7", "C_7", "Cbar_7")]:
        _, bta, _ = BBt_map[ga]
        _, btb, _ = BBt_map[gb]
        _, btp, _ = BBt_map[pname]
        nb = graphs[gb].shape[0]
        cla, clb, clp = cliques[ga], cliques[gb], cliques[pname]
        col_map = {tuple(sorted(a * nb + b for a in ca for b in cb)): i * len(clb) + j for i, ca in enumerate(cla) for j, cb in enumerate(clb)}
        perm = [col_map[cl] for cl in clp]
        err = float(np.max(np.abs(btp - np.kron(bta, btb)[:, perm])))
        assert err < 1e-12
        kron_bt_ok[pname] = err

    f1_res: dict[str, Any] = {}
    f2_res: dict[str, Any] = {}
    scs_set = {"C_5", "C_7", "Cbar_7", "G_27"}
    for gn in graphs:
        _, Bt, _ = BBt_map[gn]
        f1_res[gn] = solve_phi_nuclear_sym(graphs[gn], Bt, fit_nonedges=False, cross_check_scs=(gn in scs_set))
        f2_res[gn] = solve_phi_nuclear_sym(graphs[gn], Bt, fit_nonedges=True, cross_check_scs=(gn in scs_set))

    f1_vals = {gn: f1_res[gn]["phi_clarabel"] for gn in graphs}
    f2_vals = {gn: f2_res[gn]["phi_clarabel"] for gn in graphs}
    f1_gates = eval_gates(f1_vals)
    f2_gates = eval_gates(f2_vals)

    # F3: Clique-size tilt B_alpha = D_k^{-1/2} B diag(|Q|^alpha) -> exact ||P_I||_op
    f3_tilt: dict[str, Any] = {}
    for alpha in (-0.5, 0.0, 0.5):
        row = {}
        for gn in ("P_6", "C_7", "Cbar_7", "G_27"):
            B, _, dk = BBt_map[gn]
            cl_sizes = np.array([len(c) for c in cliques[gn]], dtype=np.float64)
            Ba = (1.0 / np.sqrt(dk))[:, None] * B * (cl_sizes ** alpha)[None, :]
            _, iv = exact_alpha_milp(graphs[gn])
            P_a = Ba[iv, :].T @ Ba[iv, :]
            op_n = float(np.max(np.linalg.eigvalsh(P_a)))
            # Exact analytic formula for uniform-size or general maximal cliques
            analytic = max(float(np.sum(cl_sizes[B[v] > 0] ** (2.0 * alpha)) / dk[v]) for v in iv)
            assert abs(op_n - analytic) < 1e-11
            row[gn] = {"op_norm_P_I": op_n, "analytic_match": True}
        f3_tilt[str(alpha)] = row

    dt = time.perf_counter() - t0
    g27_vk = vt_K_rows["G_27"]["vartheta_K_clarabel"]
    return {
        "metadata": {
            "team": "Beta-Clique-Space-Signed-W-SDPs",
            "chunk": 24,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_vartheta_K": {
            "G27_alpha": al_g27,
            "G27_max_IS": is_g27,
            "G27_1I_proj_error": g27_is_proj_err,
            "G27_1I_in_im_B": bool(g27_is_proj_err < 1e-10),
            "graphs": vt_K_rows,
        },
        "part_b_signed_W_nuclear": {
            "P_I_projection_checks": proj_checks,
            "B_tilde_kronecker_max_err": kron_bt_ok,
            "F1_unconstrained_offdiag": f1_res,
            "F1_gates": f1_gates,
            "F2_fitting_nonedges": f2_res,
            "F2_gates": f2_gates,
            "F3_clique_size_tilt": f3_tilt,
        },
        "summary": {
            "G27_alpha": al_g27,
            "G27_1I_proj_err": round(g27_is_proj_err, 6),
            "G27_vartheta_K": round(g27_vk, 6) if g27_vk is not None else None,
            "G27_vartheta_K_beats_9": bool(g27_vk is not None and g27_vk < 9.0 - 1e-5),
            "G27_vartheta_K_ge_alpha": bool(g27_vk is not None and g27_vk >= al_g27 - 1e-5),
            "F1_C5_C7_Cbar7_G27": [
                round(f1_vals["C_5"], 6), round(f1_vals["C_7"], 6), round(f1_vals["Cbar_7"], 6), round(f1_vals["G_27"], 6)
            ],
            "F1_passes_all_gates": f1_gates["all_pass"],
            "F2_C5_C7_Cbar7_G27": [
                round(f2_vals["C_5"], 6), round(f2_vals["C_7"], 6), round(f2_vals["Cbar_7"], 6), round(f2_vals["G_27"], 6)
            ],
            "F2_passes_all_gates": f2_gates["all_pass"],
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    pa = res["part_a_vartheta_K"]
    pb = res["part_b_signed_W_nuclear"]
    s = res["summary"]
    lines = [
        "# Chunk 24 — `Beta-Clique-Space-Signed-W-SDPs` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Clique-Space Lovász SDP `vartheta_K(G)` & `G_27` IS Range Test",
        "",
        f"- `G_27` exact `alpha = {pa['G27_alpha']}`, `||B B^+ 1_I - 1_I||_2 = {pa['G27_1I_proj_error']:.6f}` (`1_I in im(B)`: `{pa['G27_1I_in_im_B']}`)",
        "",
        "| Graph | `alpha` | `vartheta` | `vartheta_K` | `vt - vt_K` | `CLARABEL-SCS` |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for gn, r in pa["graphs"].items():
        vk_s = f"{r['vartheta_K_clarabel']:.6f}" if r["vartheta_K_clarabel"] is not None else r["status_clarabel"]
        gp_s = f"{r['gap_vartheta_minus_vartheta_K']:.6f}" if r["gap_vartheta_minus_vartheta_K"] is not None else "n/a"
        df_s = f"{r['clarabel_scs_diff']:.2e}" if r["clarabel_scs_diff"] is not None else "n/a"
        lines.append(
            f"| `{gn}` | {r['alpha']} | {r['vartheta']:.6f} | {vk_s} | {gp_s} | {df_s} |"
        )
    lines.extend(
        [
            "",
            "## 2. Part B — Signed-`W` Clique Nuclear-Norm Duals (`F1`, `F2`, `F3`)",
            "",
            "| Graph | `F1` (`diag=1`) | `F2` (`diag=1, ne=0`) | `F1` neg% | `F2` neg% |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    for gn in pb["F1_unconstrained_offdiag"]:
        f1 = pb["F1_unconstrained_offdiag"][gn]
        f2 = pb["F2_fitting_nonedges"][gn]
        lines.append(
            f"| `{gn}` | {f1['phi_clarabel']:.6f} | {f2['phi_clarabel']:.6f} | "
            f"{100*f1['W_frac_neg']:.1f}% | {100*f2['W_frac_neg']:.1f}% |"
        )
    lines.extend(
        [
            "",
            f"- `F1` Gates: `{pb['F1_gates']}`",
            f"- `F2` Gates: `{pb['F2_gates']}`",
            f"- `G_27` `vartheta_K = {s['G27_vartheta_K']}` (`< 9`: `{s['G27_vartheta_K_beats_9']}`, `>= alpha`: `{s['G27_vartheta_K_ge_alpha']}`)",
        ]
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
