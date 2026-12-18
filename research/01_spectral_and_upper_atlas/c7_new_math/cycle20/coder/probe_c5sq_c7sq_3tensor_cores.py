#!/usr/bin/env python3
"""
probe_c5sq_c7sq_3tensor_cores.py — Cycle 20 `@lab-coder` Probe 2 (Targets B & D)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Exact closed-clique masks on C5_sq (25 vtx, 15,625 tuples) and C7_sq (49 vtx, 117,649 tuples).
2. Non-circulant d-mode closed-clique 3-tensors (T_{xxx}=1, T_{xyz}=0 outside closed cliques):
   - C5_sq (d=6, 7, 8, 9, 10) vs minrk_D=7 & Theta=5,
   - C7_sq (d=10, 11, 12, 13, 14) vs minrk_D>=12 & theta_7^2=11.0069:
   Tests clique-cover bases, Lovasz-adapted eigenbases, non-circulant I_alpha-adapted bases,
   and joint continuous Tucker (U,V,W,C) L-BFGS-B + IRLS core pruning (using fast O(N^3 d)
   mode contractions, < 5 MB RAM) with exact Clarabel Sawin-Tao rho_supp(Phi).
3. 2x2 off-diagonal edge block-rank profiles on exact C5_sq[Kbar_2] (R=13) & C7_sq[Kbar_2] (R=25)
   2-fold clique-cover solutions (both over R and over F_2).
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE19_ALG = ROOT / "cycle19" / "algebra"
CYCLE19_CODER = ROOT / "cycle19" / "coder"
CYCLE20_CODER = ROOT / "cycle20" / "coder"
OUT_JSON = CYCLE20_CODER / "probe_c5sq_c7sq_3tensor_cores_results.json"

for _p in (ROOT, CYCLE19_ALG, CYCLE19_CODER, CYCLE20_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_blowup_m2_and_kneser_catalysts import gf2_rank  # noqa: E402
from probe_slicetensor_and_blowup_m2 import solve_rho_supp  # noqa: E402
from verify_cycle19_algebra import build_2fold_grid_cover  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Closed-Clique 3-Tensor Masks & O(N^3 d) Mode Contraction Solver
# ---------------------------------------------------------------------------

def build_3tensor_cons_mask(A: np.ndarray) -> Dict[str, Any]:
    """
    Build exact (N, N, N) closed-clique boolean masks:
      cons_mask[x, y, z] = True iff (x==y==z) or {x,y,z} is NOT a closed clique of A.
      target[x, y, z] = 1.0 on diagonal x==y==z, 0.0 elsewhere.
    """
    N = A.shape[0]
    B = (A + np.eye(N, dtype=int)) > 0
    clq_3 = B[:, :, None] & B[:, None, :] & B[None, :, :]
    diag_3 = np.zeros((N, N, N), dtype=bool)
    idx = np.arange(N)
    diag_3[idx, idx, idx] = True
    cons_mask = diag_3 | (~clq_3)
    target = diag_3.astype(np.float64)
    return {
        "N": N,
        "n_diag": int(N),
        "n_valid_off": int(np.sum(clq_3 & ~diag_3)),
        "n_non_clq": int(np.sum(~clq_3)),
        "cons_mask": cons_mask,
        "target": target,
    }


def exact_1fold_grid_cover_basis(A: np.ndarray, side: int) -> np.ndarray:
    """Exact 1-fold 2x2-box clique cover indicator matrix (N x chi_bar) for C_side^2."""
    N = side * side
    cliques = [
        tuple(sorted([((x + dx) % side) * side + ((y + dy) % side) for dx in (0, 1) for dy in (0, 1)]))
        for x in range(side)
        for y in range(side)
    ]
    mc = cp_model.CpModel()
    yc = [mc.NewBoolVar(f"c_{i}") for i in range(N)]
    mc.Add(sum(yc) >= (N + 3) // 4)
    for v in range(N):
        mc.Add(sum(yc[i] for i, cl in enumerate(cliques) if v in cl) >= 1)
    mc.Minimize(sum(yc))
    sc = cp_model.CpSolver()
    sc.parameters.num_search_workers = 1
    sc.parameters.max_time_in_seconds = 3.0
    st = sc.solve(mc)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    chosen = [cl for i, cl in enumerate(cliques) if sc.Value(yc[i]) == 1]
    used = np.zeros(N, dtype=bool)
    cols = []
    for cl in chosen:
        col = np.zeros(N, dtype=np.float64)
        for v in cl:
            if not used[v]:
                col[v] = 1.0
                used[v] = True
        if np.any(col > 0):
            cols.append(col)
    U = np.column_stack(cols)
    assert np.allclose(np.sum(U, axis=1), 1.0)
    return U


def build_candidate_bases(A: np.ndarray, I_alpha: Sequence[int], side: int) -> Dict[str, np.ndarray]:
    """Construct clique-cover, Lovasz-umbrella, and non-circulant I_alpha-adapted bases (N x N)."""
    N = A.shape[0]
    # 1. Exact clique cover padded/extended to N
    U_cov = exact_1fold_grid_cover_basis(A, side)

    # 2. Lovasz / spectral eigenbasis (largest |lambda| first, pairing + and - modes!)
    A_f = A.astype(np.float64)
    eigvals, V_sym = np.linalg.eigh(A_f)
    order_abs = np.argsort(-np.abs(eigvals))
    V_lov = V_sym[:, order_abs]

    # 3. Non-circulant I_alpha-adapted basis: I_alpha columns first, then exterior eigmodes
    I_set = set(I_alpha)
    k = len(I_alpha)
    P_I = np.zeros((N, k), dtype=np.float64)
    for ci, v in enumerate(I_alpha):
        P_I[v, ci] = 1.0
    ext = [v for v in range(N) if v not in I_set]
    A_ext = np.zeros((N, N), dtype=np.float64)
    A_ext[np.ix_(ext, ext)] = A_f[np.ix_(ext, ext)]
    # Add adjacency coupling to I so exterior modes capture neighbor geometry
    gram_ext = A_ext + 0.1 * np.diag([1.0 if v in ext else 0.0 for v in range(N)])
    _, V_ext = np.linalg.eigh(gram_ext)
    # Orthogonalize V_ext columns against P_I (they already vanish on I_alpha except zero modes)
    V_ext_rem = V_ext[:, ::-1]
    V_ext_rem[list(I_alpha), :] = 0.0
    # SVD of V_ext_rem to pick clean orthonormal basis on exterior
    U_ex, _, _ = np.linalg.svd(V_ext_rem, full_matrices=False)
    U_ialpha = np.hstack([P_I, U_ex[:, : N - k]])

    return {
        "clique_cover": U_cov,
        "lovasz_eig": V_lov,
        "I_alpha_adapted": U_ialpha,
    }


def solve_rho_supp_fast(phi_coords: np.ndarray, k: int, d: int) -> Dict[str, Any]:
    """Use exact Clarabel for M <= 450, else fast entropy-mirror ascent + exact Gibbs dual UB."""
    M = len(phi_coords)
    if M <= 450:
        return solve_rho_supp(phi_coords, k, d)
    P = np.full(M, 1.0 / float(M), dtype=np.float64)
    theta = np.full(k, 1.0 / float(k), dtype=np.float64)
    A_mats = []
    for j in range(k):
        Aj = np.zeros((d, M), dtype=np.float64)
        Aj[phi_coords[:, j], np.arange(M)] = 1.0
        A_mats.append(Aj)
    best_lb = 1.0
    best_ub = float(d)
    for it in range(100):
        margs = [Aj @ P for Aj in A_mats]
        entrs = []
        for mj in margs:
            mp = mj[mj > 1e-15]
            entrs.append(float(-np.sum(mp * np.log(mp))))
        lb = math.exp(min(entrs))
        scores = np.zeros(M, dtype=np.float64)
        for j in range(k):
            scores += theta[j] * (-np.log(np.maximum(margs[j], 1e-15)[phi_coords[:, j]]))
        ub = math.exp(float(np.max(scores)))
        if lb > best_lb:
            best_lb = lb
        if ub < best_ub:
            best_ub = ub
        # Mirror update on P (max) & theta (min)
        g_P = scores - float(np.max(scores))
        P = P * np.exp(0.25 * g_P)
        P /= np.sum(P)
        theta = theta * np.exp(-0.4 * np.array(entrs))
        theta /= np.sum(theta)
    return {"M": int(M), "rho_supp": best_lb, "dual_ub": best_ub, "gap": abs(best_ub - best_lb)}


def optimize_core_fixed_basis(
    U: np.ndarray,
    V: np.ndarray,
    W: np.ndarray,
    cons_info: Dict[str, Any],
    l1_wt: float = 2e-3,
    maxiter: int = 45,
) -> Dict[str, Any]:
    """
    Solve min_C ||(C x_1 U x_2 V x_3 W - target)[cons_mask]||_F^2 + l1_wt * sum |C|
    using O(N^3 d) tensor contractions (zero Kronecker matrix allocation).
    """
    d1, d2, d3 = U.shape[1], V.shape[1], W.shape[1]
    assert d1 == d2 == d3
    d = d1
    cons_mask = cons_info["cons_mask"]
    target = cons_info["target"]

    C0 = np.zeros((d, d, d), dtype=np.float64)
    for i in range(d):
        C0[i, i, i] = 1.0

    eps_h = 1e-4

    def fg(c_vec: np.ndarray) -> Tuple[float, np.ndarray]:
        C = c_vec.reshape(d, d, d)
        T1 = np.tensordot(U, C, axes=([1], [0]))       # (N, d, d)
        T2 = np.einsum("xbc,yb->xyc", T1, V)          # (N, N, d)
        T_xyz = T2 @ W.T                               # (N, N, N)
        R = np.where(cons_mask, T_xyz - target, 0.0)
        sq_loss = 0.5 * float(np.sum(R * R))
        huber = l1_wt * float(np.sum(np.sqrt(C * C + eps_h * eps_h) - eps_h))

        G2 = R @ W                                     # (N, N, d)
        G1 = np.einsum("xyc,yb->xbc", G2, V)           # (N, d, d)
        gC = np.tensordot(U, G1, axes=([0], [0]))      # (d, d, d)
        gC += l1_wt * (C / np.sqrt(C * C + eps_h * eps_h))
        return sq_loss + huber, gC.ravel()

    res = minimize(fg, C0.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
    C_opt = res.x.reshape(d, d, d)
    # Active-set unbiased refit (l1_wt = 0) on support |C_opt| > 1e-4 to eliminate shrinkage bias!
    supp_mask = np.abs(C_opt) > 1e-4
    if not np.any(supp_mask):
        supp_mask = np.ones((d, d, d), dtype=bool)

    def fg_refit(c_vec: np.ndarray) -> Tuple[float, np.ndarray]:
        C = np.where(supp_mask, c_vec.reshape(d, d, d), 0.0)
        T1 = np.tensordot(U, C, axes=([1], [0]))
        T2 = np.einsum("xbc,yb->xyc", T1, V)
        T_xyz = T2 @ W.T
        R = np.where(cons_mask, T_xyz - target, 0.0)
        sq_loss = 0.5 * float(np.sum(R * R))
        G2 = R @ W
        G1 = np.einsum("xyc,yb->xbc", G2, V)
        gC = np.where(supp_mask, np.tensordot(U, G1, axes=([0], [0])), 0.0)
        return sq_loss, gC.ravel()

    res_refit = minimize(fg_refit, np.where(supp_mask, C_opt, 0.0).ravel(), jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
    C_pruned = np.where(supp_mask, res_refit.x.reshape(d, d, d), 0.0)
    C_pruned = np.where(np.abs(C_pruned) > 1e-6, C_pruned, 0.0)
    T1 = np.tensordot(U, C_pruned, axes=([1], [0]))
    T_rec = np.einsum("xbc,yb->xyc", T1, V) @ W.T
    max_err = float(np.max(np.abs(np.where(cons_mask, T_rec - target, 0.0))))
    nnz = int(np.count_nonzero(C_pruned))
    out: Dict[str, Any] = {
        "d": int(d),
        "max_cons_err": round(max_err, 8),
        "feasible": bool(max_err < 1e-5),
        "nnz": nnz,
    }
    if max_err < 1e-5 and nnz > 0:
        phi = np.argwhere(np.abs(C_pruned) > 1e-6)
        st = solve_rho_supp_fast(phi, 3, d)
        out["rho_supp"] = round(st["rho_supp"], 6)
        out["dual_ub"] = round(st["dual_ub"], 6)
    return out


def optimize_joint_tucker_3tensor(
    A: np.ndarray,
    d: int,
    U_init: np.ndarray,
    cons_info: Dict[str, Any],
    maxiter: int = 50,
    seed: int = 20,
) -> Dict[str, Any]:
    """
    Jointly optimize (U, V, W in R^{N x d}, C in R^{d^3}) with strict closed-clique vanishing
    and smooth Huber-l1 penalty on C, then refit C on fixed (U,V,W) & verify exact max_cons_err.
    """
    N = A.shape[0]
    cons_mask = cons_info["cons_mask"]
    target = cons_info["target"]
    rng = np.random.default_rng(seed + N + d)
    U0 = rng.normal(0.0, 0.35, size=(N, d)) if U_init.shape[1] < d else (0.7 * U_init[:, :d] + 0.2 * rng.normal(size=(N, d)))
    V0 = rng.normal(0.0, 0.35, size=(N, d)) if U_init.shape[1] < d else (0.7 * U_init[:, :d] + 0.2 * rng.normal(size=(N, d)))
    W0 = rng.normal(0.0, 0.35, size=(N, d)) if U_init.shape[1] < d else (0.7 * U_init[:, :d] + 0.2 * rng.normal(size=(N, d)))
    C0 = np.zeros((d, d, d), dtype=np.float64)
    for i in range(d):
        C0[i, i, i] = 1.0

    n_u = N * d
    x0 = np.concatenate([U0.ravel(), V0.ravel(), W0.ravel(), C0.ravel()])
    eps_h = 1e-3
    l1_wt = 5e-4

    def fg(vec: np.ndarray) -> Tuple[float, np.ndarray]:
        U = vec[:n_u].reshape(N, d)
        V = vec[n_u : 2 * n_u].reshape(N, d)
        W = vec[2 * n_u : 3 * n_u].reshape(N, d)
        C = vec[3 * n_u :].reshape(d, d, d)

        T1 = np.tensordot(U, C, axes=([1], [0]))        # (N, d, d)
        T2 = np.einsum("xbc,yb->xyc", T1, V)           # (N, N, d)
        T_xyz = T2 @ W.T                                # (N, N, N)
        R = np.where(cons_mask, T_xyz - target, 0.0)
        sq = 0.5 * float(np.sum(R * R))
        reg_u = 1e-6 * float(np.sum(U * U) + np.sum(V * V) + np.sum(W * W))
        huber = l1_wt * float(np.sum(np.sqrt(C * C + eps_h * eps_h) - eps_h))

        gW = np.einsum("xyz,xyc->zc", R, T2) + 2e-6 * W
        G2 = R @ W                                      # (N, N, d)
        gV = np.einsum("xyc,xbc->yb", G2, T1) + 2e-6 * V
        G1 = np.einsum("xyc,yb->xbc", G2, V)            # (N, d, d)
        M1 = np.einsum("xbc,abc->xa", G1, C)
        gU = M1 + 2e-6 * U
        gC = np.tensordot(U, G1, axes=([0], [0])) + l1_wt * (C / np.sqrt(C * C + eps_h * eps_h))
        return sq + reg_u + huber, np.concatenate([gU.ravel(), gV.ravel(), gW.ravel(), gC.ravel()])

    res = minimize(fg, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
    vec = res.x
    U_f = vec[:n_u].reshape(N, d)
    V_f = vec[n_u : 2 * n_u].reshape(N, d)
    W_f = vec[2 * n_u : 3 * n_u].reshape(N, d)
    pol = optimize_core_fixed_basis(U_f, V_f, W_f, cons_info, l1_wt=5e-4, maxiter=45)
    pol["mode"] = f"joint_Tucker_d{d}"
    return pol


# ---------------------------------------------------------------------------
# 2. 2x2 Block-Rank Profiles on C5_sq[Kbar_2] (R=13) & C7_sq[Kbar_2] (R=25)
# ---------------------------------------------------------------------------

def block_rank_profile_2x2(A_base: np.ndarray, M_full: np.ndarray, name: str) -> Dict[str, Any]:
    """
    Analyze all 2x2 off-diagonal edge blocks of fitting matrix M_full for G[Kbar_2]
    over both R (SVD tol 1e-8) and F_2 (mod 2).
    """
    n_b = A_base.shape[0]
    rk_real_edge = {0: 0, 1: 0, 2: 0}
    rk_f2_edge = {0: 0, 1: 0, 2: 0}
    M_int = np.round(M_full).astype(np.int64)
    assert np.allclose(M_full, M_int)
    for u in range(n_b):
        for v in range(u + 1, n_b):
            if int(A_base[u, v]) == 1:
                for blk in (M_full[2 * u : 2 * u + 2, 2 * v : 2 * v + 2], M_full[2 * v : 2 * v + 2, 2 * u : 2 * u + 2]):
                    sv = np.linalg.svd(blk, compute_uv=False)
                    rk_real_edge[int(np.sum(sv > 1e-8))] += 1
                    rk_f2_edge[gf2_rank(np.round(blk).astype(np.uint8) % 2)] += 1
    # Check F_2 fitting validity of M_int % 2 on G[Kbar_2]
    A2 = np.kron(A_base, np.ones((2, 2), dtype=int))
    N2 = 2 * n_b
    M2 = M_int % 2
    diag_f2_ok = bool(np.array_equal(np.diag(M2), np.ones(N2, dtype=np.int64)))
    ne_f2_ok = bool(np.all(M2[(A2 == 0) & (np.eye(N2, dtype=int) == 0)] == 0))
    return {
        "name": name,
        "n_edges_directed": int(np.sum(A_base)),
        "diag_f2_ok": diag_f2_ok,
        "ne_f2_ok": ne_f2_ok,
        "edge_2x2_ranks_R": rk_real_edge,
        "edge_2x2_ranks_F2": rk_f2_edge,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_c5sq_c7sq_3tensor_cores.py — Cycle 20 Probe 2 (Targets B & D)")
    print("=" * 108)

    std = bk.build_standard_graphs()
    A5_sq = std["C5_sq"]
    A7_sq = std["C7_sq"]
    I_c5sq = bk.encode_base_words(bk.get_witness("C5_sq"), base=5)
    I_c7sq = bk.encode_base_words(bk.get_witness("C7_sq"), base=7)

    # ------------------------------------------------------------------
    # 1. Exact Closed-Clique Masks & Non-Circulant 3-Tensor Cores
    # ------------------------------------------------------------------
    print("\n--- 1. Closed-Clique 3-Tensor Masks & Non-Circulant d-Mode Cores ---")
    mask_c5sq = build_3tensor_cons_mask(A5_sq)
    mask_c7sq = build_3tensor_cons_mask(A7_sq)
    print(f"  C5_sq (N=25): diag={mask_c5sq['n_diag']}, valid_off={mask_c5sq['n_valid_off']}, non_clq={mask_c5sq['n_non_clq']}")
    print(f"  C7_sq (N=49): diag={mask_c7sq['n_diag']}, valid_off={mask_c7sq['n_valid_off']}, non_clq={mask_c7sq['n_non_clq']}")

    bases_c5sq = build_candidate_bases(A5_sq, I_c5sq, side=5)
    bases_c7sq = build_candidate_bases(A7_sq, I_c7sq, side=7)

    c5sq_rows: List[Dict[str, Any]] = []
    # Clique cover diagonal + core optimization
    U_cov5 = bases_c5sq["clique_cover"]
    r_cov5 = optimize_core_fixed_basis(U_cov5, U_cov5, U_cov5, mask_c5sq, l1_wt=1e-3, maxiter=80)
    r_cov5["mode"] = f"clique_cover_d{U_cov5.shape[1]}"
    c5sq_rows.append(r_cov5)
    for bname in ("lovasz_eig", "I_alpha_adapted"):
        Ub = bases_c5sq[bname]
        for d in (6, 7, 8):
            Ud = Ub[:, :d]
            rr = optimize_core_fixed_basis(Ud, Ud, Ud, mask_c5sq, l1_wt=2e-3, maxiter=45)
            rr["mode"] = f"{bname}_d{d}"
            c5sq_rows.append(rr)
    for d in (6, 7, 8):
        rr = optimize_joint_tucker_3tensor(A5_sq, d, bases_c5sq["lovasz_eig"], mask_c5sq, maxiter=140, seed=20)
        c5sq_rows.append(rr)

    print("  [C5_sq (minrk=7, Theta=5)]")
    for r in c5sq_rows:
        rho_s = f"rho={r['rho_supp']} (ub={r['dual_ub']})" if "rho_supp" in r else "INFEAS"
        print(f"    {r['mode']:24s} | d={r['d']:2d} feas={str(r['feasible']):5s} err={r['max_cons_err']:.6f} nnz={r['nnz']:4d} | {rho_s}")

    c7sq_rows: List[Dict[str, Any]] = []
    U_cov7 = bases_c7sq["clique_cover"]
    r_cov7 = optimize_core_fixed_basis(U_cov7, U_cov7, U_cov7, mask_c7sq, l1_wt=2e-3, maxiter=40)
    r_cov7["mode"] = f"clique_cover_d{U_cov7.shape[1]}"
    c7sq_rows.append(r_cov7)
    for bname in ("lovasz_eig", "I_alpha_adapted"):
        Ub = bases_c7sq[bname]
        for d in (11, 12, 13, 14):
            Ud = Ub[:, :d]
            rr = optimize_core_fixed_basis(Ud, Ud, Ud, mask_c7sq, l1_wt=2e-3, maxiter=40)
            rr["mode"] = f"{bname}_d{d}"
            c7sq_rows.append(rr)
    for d in (10, 11, 12, 13, 14):
        rr = optimize_joint_tucker_3tensor(A7_sq, d, bases_c7sq["lovasz_eig"], mask_c7sq, maxiter=100, seed=20)
        c7sq_rows.append(rr)

    print("  [C7_sq (minrk>=12, vartheta^2=11.0069)]")
    for r in c7sq_rows:
        rho_s = f"rho={r['rho_supp']} (ub={r['dual_ub']})" if "rho_supp" in r else "INFEAS"
        print(f"    {r['mode']:24s} | d={r['d']:2d} feas={str(r['feasible']):5s} err={r['max_cons_err']:.6f} nnz={r['nnz']:4d} | {rho_s}")

    # ------------------------------------------------------------------
    # 2. 2x2 Block-Rank Profiles on C5_sq[Kbar_2] (R=13) & C7_sq[Kbar_2] (R=25)
    # ------------------------------------------------------------------
    print("\n--- 2. 2x2 Off-Diagonal Edge Block-Rank Profiles (2-Fold Cover R=13 & R=25) ---")
    chi2_5, M13 = build_2fold_grid_cover(A5_sq, 5)
    chi2_7, M25 = build_2fold_grid_cover(A7_sq, 7)
    assert chi2_5 == 13 and chi2_7 == 25
    prof_13 = block_rank_profile_2x2(A5_sq, M13, "C5_sq[Kbar_2]_2fold_R13")
    prof_25 = block_rank_profile_2x2(A7_sq, M25, "C7_sq[Kbar_2]_2fold_R25")
    for p in (prof_13, prof_25):
        print(f"  {p['name']:26s} | F2_ok={p['diag_f2_ok'] and p['ne_f2_ok']} | R_edge={p['edge_2x2_ranks_R']} | F2_edge={p['edge_2x2_ranks_F2']}")

    out = {
        "masks": {
            "C5_sq": {k: v for k, v in mask_c5sq.items() if k not in ("cons_mask", "target")},
            "C7_sq": {k: v for k, v in mask_c7sq.items() if k not in ("cons_mask", "target")},
        },
        "C5_sq_cores": c5sq_rows,
        "C7_sq_cores": c7sq_rows,
        "block_rank_profiles": [prof_13, prof_25],
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {OUT_JSON} cleanly in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
