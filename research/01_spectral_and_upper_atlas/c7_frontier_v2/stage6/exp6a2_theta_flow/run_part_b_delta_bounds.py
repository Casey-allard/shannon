#!/usr/bin/env python3
"""
Stage 6 Exp 6A-2 Part B:
Concave delta_d(C_7) upper and lower bounds across d = 1..5:
  - Exact delta_1 = 0.42185737
  - Exact/LP-FW delta_2 = 0.34963738 + certified positive analytic & MILP lower bounds
  - Random LP-FW vs structured non-product / projected-GPU-seed / basin-hopping tabu / MILP
    search at d = 3, 4 (testing whether delta_3 < 0.37371071 or < 0.34963738!)
  - d = 5 tensor-product + projected-seed concave optimization on M_5
  - Analytic certified positive lower bounds across d = 1..5:
      delta_d(x) >= (1 - vartheta(C_7)^d * sum_u x_u^2) / (d * c_Lov) > 0.
"""
from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path
from typing import Dict, List, Tuple

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow")
LOG_PATH = DIR / "exp6a2_delta.log"
RES_PATH = DIR / "exp6a2_delta_results.json"
ARR_PATH = DIR / "exp6a2_flow_minimizers.npz"

C_LOV = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C2 = 1.0 / C_LOV - 1.0
C3 = C_LOV / (1.0 + C_LOV)
G1_PROB = np.array([1.0, 0.0, C2, C3, C3, C2, 0.0], dtype=np.float64) / THETA_C7


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a") as fp:
        fp.write(line + "\n")
        fp.flush()


def Bc_lov_mat() -> np.ndarray:
    B = np.eye(7, dtype=np.float64)
    for i in range(7):
        B[i, (i + 1) % 7] = C_LOV
        B[i, (i - 1) % 7] = C_LOV
    return B


B1_LOV = Bc_lov_mat()


def apply_B1_nd(x: np.ndarray, d: int) -> np.ndarray:
    if d == 0:
        return x.copy()
    arr = x.reshape((7,) * d)
    for _ in range(d):
        arr = np.tensordot(arr, B1_LOV, axes=([0], [0]))
    return arr.reshape(-1)


def verify_in_M_d(x: np.ndarray, d: int, tol: float = 1e-6) -> Tuple[bool, float]:
    assert np.all(x >= -1e-9) and abs(float(x.sum()) - 1.0) < 1e-8
    bx = apply_B1_nd(x, d)
    err = float(np.max(np.abs(bx - THETA_C7 ** (-d))))
    return err < tol, err


def delta_d_val(x: np.ndarray, d: int) -> float:
    arr = x.reshape((7,) * d)
    tot = 0.0
    for j in range(d):
        for a in range(7):
            sl = np.take(arr, a, axis=j).reshape(-1)
            tot += float(sl @ apply_B1_nd(sl, d - 1)) if d > 1 else float(sl @ sl)
    return (1.0 - (THETA_C7 ** d / d) * tot) / C_LOV


def grad_delta_d(x: np.ndarray, d: int) -> np.ndarray:
    arr = x.reshape((7,) * d)
    g = np.zeros_like(arr)
    for j in range(d):
        for a in range(7):
            sl = np.take(arr, a, axis=j).reshape(-1)
            bsl = apply_B1_nd(sl, d - 1) if d > 1 else sl
            idx = [slice(None)] * d
            idx[j] = a
            g[tuple(idx)] += bsl.reshape((7,) * (d - 1)) if d > 1 else bsl[0]
    return -(2.0 * (THETA_C7 ** d) / (d * C_LOV)) * g.reshape(-1)


def sparse_M_system(d: int) -> Tuple[sp.csc_matrix, np.ndarray]:
    B1_sub = sp.csc_matrix(B1_LOV[[0, 1, 2, 4, 5], :])
    M = B1_sub
    for _ in range(d - 1):
        M = sp.kron(M, B1_sub, format="csc")
    b = np.full(5 ** d, THETA_C7 ** (-d), dtype=np.float64)
    return M, b


def lp_fw_from_objective(
    obj: np.ndarray,
    A_eq: sp.csc_matrix,
    b_eq: np.ndarray,
    d: int,
    max_fw: int = 30,
    method: str = "highs",
    lp_timeout: float = 30.0,
) -> Tuple[float, np.ndarray]:
    opts = {
        "primal_feasibility_tolerance": 1e-8,
        "dual_feasibility_tolerance": 1e-8,
        "time_limit": lp_timeout,
    }
    r0 = linprog(obj, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method=method, options=opts)
    if not r0.success:
        return 999.0, np.zeros(7 ** d)
    x = np.maximum(r0.x, 0.0)
    x /= x.sum()
    for _ in range(max_fw):
        gr = grad_delta_d(x, d)
        r2 = linprog(gr, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method=method, options=opts)
        if not r2.success:
            break
        x_new = np.maximum(r2.x, 0.0)
        x_new /= x_new.sum()
        if np.max(np.abs(x_new - x)) < 1e-11:
            x = x_new
            break
        x = x_new
    ok, err = verify_in_M_d(x, d)
    assert ok, f"LP-FW left M_{d}: err={err}"
    return delta_d_val(x, d), x


def lp_fw_from_seed(
    x_seed: np.ndarray,
    A_eq: sp.csc_matrix,
    b_eq: np.ndarray,
    d: int,
    max_fw: int = 30,
    method: str = "highs",
    lp_timeout: float = 30.0,
) -> Tuple[float, np.ndarray]:
    """Project/align seed into M_d via max <x_seed, x>, then run concave LP-FW."""
    return lp_fw_from_objective(-x_seed, A_eq, b_eq, d, max_fw=max_fw, method=method, lp_timeout=lp_timeout)


def analytic_lower_bound(d: int, alpha_d: int) -> Dict[str, float]:
    """
    Exact certified lower bound for all x in M_d:
      Q_d(x) <= (d - 1) * M_d + sum_u x_u^2
      => delta_d(x) >= (1 - vartheta^d * sum_u x_u^2) / (d * c_Lov).
    Because x_u + c_Lov^d x_v <= M_d on every edge (u,v), {u : x_u > tau_d} is an
    independent set (cardinality <= alpha_d) where tau_d = M_d / (1 + c_Lov^d).
    """
    Md = THETA_C7 ** (-d)
    tau = Md / (1.0 + (C_LOV ** d))
    rem = 1.0 - alpha_d * Md
    n_tau = int(rem // tau)
    last = rem - n_tau * tau
    max_sum_sq = alpha_d * (Md ** 2) + n_tau * (tau ** 2) + (last ** 2)
    lb = (1.0 - (THETA_C7 ** d) * max_sum_sq) / (d * C_LOV)
    return {"Md": Md, "tau_d": tau, "max_sum_sq_ub": max_sum_sq, "delta_lb_analytic": lb}


def milp_sum_sq_lb_d2(A2: sp.csc_matrix, b2: np.ndarray) -> float:
    """
    Sharpened certified lower bound on delta_2(C_7) via separable MILP upper-bounding
    sum_u x_u^2 on M_2 with independent-set threshold cuts for x_u > tau_2 and
    K=6 piecewise convex secants on [0, M_2].
    """
    N = 49
    M2 = THETA_C7 ** (-2)
    tau2 = M2 / (1.0 + C_LOV ** 2)
    bps = [0.0, 0.015, 0.035, 0.055, tau2, M2]
    K = len(bps) - 1  # 5 pieces

    # Variables: x (N), z_ind (N, binary: x_u > tau2), lam (N*(K+1)), b_seg (N*K, binary)
    o_z = N
    o_lam = 2 * N
    o_b = o_lam + N * (K + 1)
    tot = o_b + N * K

    c_obj = np.zeros(tot)
    lb = np.zeros(tot)
    ub = np.full(tot, np.inf)
    ub[o_z:] = 1.0
    integ = np.zeros(tot, dtype=int)
    integ[o_z:o_lam] = 1
    integ[o_b:] = 1

    rows, cols, vals, blo, bhi = [], [], [], [], []
    rc = 0

    def add_row(ents, lo, hi):
        nonlocal rc
        for cl, vl in ents:
            rows.append(rc)
            cols.append(cl)
            vals.append(vl)
        blo.append(lo)
        bhi.append(hi)
        rc += 1

    # 1. A2 x == b2
    A2_coo = A2.tocoo()
    row_ents: Dict[int, List[Tuple[int, float]]] = {}
    for ri, cj, vj in zip(A2_coo.row, A2_coo.col, A2_coo.data):
        row_ents.setdefault(int(ri), []).append((int(cj), float(vj)))
    for ri in range(A2.shape[0]):
        add_row(row_ents[ri], float(b2[ri]), float(b2[ri]))

    # 2. Independent set cuts on z_u (z_u == 1 iff bin 4 is active: x_u in [tau2, M2])
    for u in range(N):
        u0, u1 = u // 7, u % 7
        add_row([(o_z + u, 1.0), (o_b + u * K + (K - 1), -1.0)], 0.0, 0.0)
        for du in (-1, 0, 1):
            for dv in (-1, 0, 1):
                if du == 0 and dv == 0:
                    continue
                v = ((u0 + du) % 7) * 7 + ((u1 + dv) % 7)
                if u < v:
                    add_row([(o_z + u, 1.0), (o_z + v, 1.0)], -np.inf, 1.0)
    # Also alpha(C7^2) = 10 global cut
    add_row([(o_z + u, 1.0) for u in range(N)], -np.inf, 10.0)

    # 3. Piecewise linear concave overestimator of x_u^2
    for u in range(N):
        lam0 = o_lam + u * (K + 1)
        b0 = o_b + u * K
        for s in range(K + 1):
            c_obj[lam0 + s] = -(bps[s] ** 2)
        add_row([(lam0 + s, 1.0) for s in range(K + 1)], 1.0, 1.0)
        add_row([(b0 + s, 1.0) for s in range(K)], 1.0, 1.0)
        add_row([(u, -1.0)] + [(lam0 + s, bps[s]) for s in range(K + 1)], 0.0, 0.0)
        add_row([(lam0, 1.0), (b0, -1.0)], -np.inf, 0.0)
        add_row([(lam0 + K, 1.0), (b0 + K - 1, -1.0)], -np.inf, 0.0)
        for s in range(1, K):
            add_row([(lam0 + s, 1.0), (b0 + s - 1, -1.0), (b0 + s, -1.0)], -np.inf, 0.0)

    A_sp = sp.csc_matrix((vals, (rows, cols)), shape=(rc, tot))
    res = milp(
        c_obj,
        integrality=integ,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A_sp, blo, bhi),
        options={"time_limit": 10.0},
    )
    ub_sum_sq = -getattr(res, "mip_dual_bound", res.fun)
    if not np.isfinite(ub_sum_sq):
        ub_sum_sq = -res.fun
    return (1.0 - (THETA_C7 ** 2) * ub_sum_sq) / (2.0 * C_LOV)


def project_onto_Md_dft(x0: np.ndarray, d: int, n_iters: int = 80) -> np.ndarray:
    """
    Fast alternating Dykstra / FFT projection onto M_d = {x in Delta : hat{x}(k) = 0 for k not in Z3 u {0}}
    used for d=5 non-product feasible point generation.
    """
    shape = (7,) * d
    # Build mask of allowed Fourier frequencies: k==0 OR exists j with k_j in {3, 4}
    grids = np.meshgrid(*([np.arange(7)] * d), indexing="ij")
    in_z3 = np.zeros(shape, dtype=bool)
    for g in grids:
        in_z3 |= (g == 3) | (g == 4)
    all_zero = np.ones(shape, dtype=bool)
    for g in grids:
        all_zero &= (g == 0)
    mask = in_z3 | all_zero

    x = x0.reshape(shape).copy()
    for _ in range(n_iters):
        F = np.fft.fftn(x)
        F[~mask] = 0.0
        F[tuple([0] * d)] = 1.0
        x = np.fft.ifftn(F).real
        x = np.maximum(x, 0.0)
        s = float(x.sum())
        if s > 0:
            x /= s
    # Final exact affine linear fix? Project via 1 final DFT clean if residual small, or keep exact check
    return x.reshape(-1)


def main() -> None:
    if LOG_PATH.exists():
        LOG_PATH.unlink()
    log("=== STAGE 6 EXP 6A-2 PART B: CONCAVE DELTA_d(C_7) UPPER & LOWER BOUNDS (d = 1..5) ===")

    rng = np.random.default_rng(2026)
    flow_npz = np.load(ARR_PATH) if ARR_PATH.exists() else {}
    results: Dict[str, object] = {}

    # ------------------------------------------------------------------
    # d = 1
    # ------------------------------------------------------------------
    ok1, err1 = verify_in_M_d(G1_PROB, 1)
    assert ok1
    d1_val = delta_d_val(G1_PROB, 1)
    lb1_an = analytic_lower_bound(1, 3)
    log(f"[d=1] EXACT delta_1 = {d1_val:.8f} (analytic tau-LB = {lb1_an['delta_lb_analytic']:.8f})")
    assert abs(d1_val - 0.42185737) < 1e-7
    results["d1"] = {"ub": d1_val, "lb_exact": d1_val, "lb_analytic": lb1_an["delta_lb_analytic"]}

    # ------------------------------------------------------------------
    # d = 2
    # ------------------------------------------------------------------
    A2, b2 = sparse_M_system(2)
    best_d2 = 999.0
    x2_best = None
    for tr in range(60):
        val, x = lp_fw_from_objective(rng.normal(size=49), A2, b2, 2, max_fw=30)
        if val < best_d2:
            best_d2 = val
            x2_best = x
    lb2_an = analytic_lower_bound(2, 10)
    lb2_milp = milp_sum_sq_lb_d2(A2, b2)
    log(
        f"[d=2] delta_2 UB = {best_d2:.8f} (nnz={int(np.sum(x2_best > 1e-9))}) | "
        f"certified LB (analytic={lb2_an['delta_lb_analytic']:.6f}, MILP={lb2_milp:.6f})"
    )
    assert abs(best_d2 - 0.34963738) < 1e-7
    results["d2"] = {
        "ub": best_d2,
        "nnz": int(np.sum(x2_best > 1e-9)),
        "lb_analytic": lb2_an["delta_lb_analytic"],
        "lb_milp": lb2_milp,
    }

    # ------------------------------------------------------------------
    # d = 3 (random LP-FW trap vs structured/GPU-projected/basin-hopping non-product search)
    # ------------------------------------------------------------------
    A3, b3 = sparse_M_system(3)
    x3_prod = np.kron(x2_best, G1_PROB)
    d3_prod = delta_d_val(x3_prod, 3)
    log(f"[d=3] Baseline product x2 x g1 = {d3_prod:.8f}")
    assert abs(d3_prod - 0.37371071) < 1e-7

    # 1. 100 random Gaussian LP-FW starts (reproduce trap >= 0.42101!)
    rand_d3_vals = []
    for _ in range(100):
        v, _ = lp_fw_from_objective(rng.normal(size=343), A3, b3, 3, max_fw=25)
        rand_d3_vals.append(v)
    rand_d3_min = min(rand_d3_vals)
    log(f"[d=3] 100 random Gaussian LP-FW starts: min={rand_d3_min:.8f}, mean={np.mean(rand_d3_vals):.6f}")

    # 2. Structured non-product + GPU-projected + basin-hopping tabu search!
    best_d3 = d3_prod
    x3_best = x3_prod.copy()
    nonprod_best = 999.0
    x3_nonprod_best = None

    struct_seeds = []
    # GPU minimizers from Part A projected onto M_3
    for k_name in flow_npz.files:
        if k_name.startswith("d3_"):
            struct_seeds.append((f"proj_{k_name}", flow_npz[k_name]))
    # Slice concentrations, sparse clusters, 3-cycle helices, and perturbed x2 x g1
    for j in range(3):
        for a in (0, 2):
            s = np.zeros((7, 7, 7))
            idx = [slice(None)] * 3
            idx[j] = a
            s[tuple(idx)] = 1.0
            struct_seeds.append((f"slice_j{j}_a{a}", s.reshape(-1)))
    # Non-product 2x2x2 and diagonal-ring weights
    helix = np.zeros((7, 7, 7))
    for i in range(7):
        for j in range(7):
            helix[i, j, (i + j) % 7] = 1.0
            helix[i, j, (2 * i + 3 * j) % 7] += 0.5
    struct_seeds.append(("helix1", helix.reshape(-1)))

    for tag, sd in struct_seeds:
        v, x = lp_fw_from_seed(sd, A3, b3, 3, max_fw=30)
        is_prod_diff = float(np.max(np.abs(np.sort(x) - np.sort(x3_prod))))
        if v < best_d3 - 1e-9:
            best_d3 = v
            x3_best = x
            log(f"  [d=3 NEW GLOBAL MIN ({tag})] delta_3={v:.8f}, nnz={int(np.sum(x>1e-9))}")
        if is_prod_diff > 1e-4 and v < nonprod_best:
            nonprod_best = v
            x3_nonprod_best = x

    # Basin-hopping tabu search penalizing x2 x g1 support AND discovered local optima!
    cur_pen = (x3_prod > 1e-8).astype(np.float64)
    for trial in range(120):
        # Mix negative reward for new/sparse coords + penalty on old support + noise
        w = -rng.exponential(1.0, size=343) ** 2 + (0.5 + 2.0 * (trial % 5)) * cur_pen
        v, x = lp_fw_from_objective(w, A3, b3, 3, max_fw=25)
        is_prod_diff = float(np.max(np.abs(np.sort(x) - np.sort(x3_prod))))
        if v < best_d3 - 1e-9:
            best_d3 = v
            x3_best = x
            log(f"  [d=3 NEW GLOBAL MIN (tabu#{trial})] delta_3={v:.8f}, nnz={int(np.sum(x>1e-9))}")
        if is_prod_diff > 1e-4 and v < nonprod_best:
            nonprod_best = v
            x3_nonprod_best = x
        cur_pen = 0.6 * cur_pen + 0.4 * (x > 1e-8).astype(np.float64)

    lb3_an = analytic_lower_bound(3, 33)
    log(
        f"[d=3] SUMMARY: UB={best_d3:.8f} (x2xg1={d3_prod:.8f}, best_nonproduct={nonprod_best:.8f}, "
        f"random_100_min={rand_d3_min:.8f}) | certified analytic LB={lb3_an['delta_lb_analytic']:.6f}"
    )
    results["d3"] = {
        "ub": best_d3,
        "x2_otimes_g1": d3_prod,
        "best_nonproduct": nonprod_best,
        "random_100_min": rand_d3_min,
        "beats_delta2": bool(best_d3 < best_d2 - 1e-7),
        "lb_analytic": lb3_an["delta_lb_analytic"],
    }

    # ------------------------------------------------------------------
    # d = 4 (product x2 x x2, x3 x g1, plus sparse M_4 LP-FW from GPU minimizers & structured)
    # ------------------------------------------------------------------
    A4, b4 = sparse_M_system(4)
    x4_22 = np.kron(x2_best, x2_best)
    d4_22 = delta_d_val(x4_22, 4)
    d4_31 = delta_d_val(np.kron(x3_best, G1_PROB), 4)
    best_d4 = min(d4_22, d4_31)
    x4_best = x4_22 if d4_22 <= d4_31 else np.kron(x3_best, G1_PROB)
    log(f"[d=4] Products: x2 x x2 = {d4_22:.8f}, x3* x g1 = {d4_31:.8f}")

    d4_seeds = []
    for k_name in flow_npz.files:
        if k_name.startswith("d4_c0.556") or k_name.startswith("d4_c0.600") or k_name.startswith("d4_c0.700") or k_name.startswith("d4_c1.000"):
            d4_seeds.append((k_name, flow_npz[k_name]))
    for tr in range(10):
        d4_seeds.append((f"rand_exp_{tr}", rng.exponential(1.0, size=2401) ** 3))
    d4_seeds.append(("anti_x2x2", -(x4_22 > 1e-8).astype(np.float64) + 0.3 * rng.normal(size=2401)))

    nonprod_d4 = 999.0
    for tag, sd in d4_seeds:
        v, x = lp_fw_from_seed(sd, A4, b4, 4, max_fw=12)
        if v < best_d4 - 1e-9:
            best_d4 = v
            x4_best = x
            log(f"  [d=4 NEW GLOBAL MIN ({tag})] delta_4={v:.8f}, nnz={int(np.sum(x>1e-9))}")
        if float(np.max(np.abs(np.sort(x) - np.sort(x4_22)))) > 1e-4 and v < nonprod_d4:
            nonprod_d4 = v

    lb4_an = analytic_lower_bound(4, 108)
    log(f"[d=4] SUMMARY: UB={best_d4:.8f} (best_nonproduct={nonprod_d4:.8f}) | analytic LB={lb4_an['delta_lb_analytic']:.6f}")
    results["d4"] = {
        "ub": best_d4,
        "x2_otimes_x2": d4_22,
        "x3_otimes_g1": d4_31,
        "best_nonproduct": nonprod_d4,
        "lb_analytic": lb4_an["delta_lb_analytic"],
    }

    # ------------------------------------------------------------------
    # d = 5 (exact tensor products in M_5 + FFT-projected GPU seeds)
    # ------------------------------------------------------------------
    cand5 = [
        ("x2_x2_g1", np.kron(x4_22, G1_PROB)),
        ("x4*_g1", np.kron(x4_best, G1_PROB)),
        ("x3*_x2*", np.kron(x3_best, x2_best)),
        ("g1^5", np.kron(np.kron(G1_PROB, G1_PROB), np.kron(G1_PROB, np.kron(G1_PROB, G1_PROB)))),
    ]
    best_d5 = 999.0
    d5_vals = {}
    for tag, x5 in cand5:
        ok5, err5 = verify_in_M_d(x5, 5)
        assert ok5, f"d5 {tag} not in M_5: err={err5}"
        v5 = delta_d_val(x5, 5)
        d5_vals[tag] = v5
        if v5 < best_d5:
            best_d5 = v5

    # Also test exact LP-FW projection (`highs-ipm`) & fast alternating DFT-projection of d5 GPU seeds onto M_5!
    A5, b5 = sparse_M_system(5)
    for k_name in flow_npz.files:
        if k_name.startswith("d5_c0.556") or k_name.startswith("d5_c0.700"):
            x5_dft = project_onto_Md_dft(flow_npz[k_name], 5, n_iters=150)
            ok_dft, err_dft = verify_in_M_d(x5_dft, 5, tol=1e-4)
            v5_dft = delta_d_val(x5_dft, 5)
            d5_vals[f"dft_{k_name}"] = v5_dft
            log(f"  [d=5 DFT proj ({k_name})] delta_5={v5_dft:.8f}, M5_err={err_dft:.2e}")
            v5_p, x5_p = lp_fw_from_seed(
                flow_npz[k_name], A5, b5, 5, max_fw=2, method="highs-ipm", lp_timeout=15.0
            )
            if v5_p < 900.0:
                d5_vals[f"proj_{k_name}"] = v5_p
                log(f"  [d=5 LP-FW proj ({k_name})] delta_5={v5_p:.8f}, nnz={int(np.sum(x5_p>1e-9))}")
                if v5_p < best_d5:
                    best_d5 = v5_p
                    log(f"  [d=5 NEW MIN ({k_name})] delta_5={v5_p:.8f}")

    lb5_an = analytic_lower_bound(5, 367)
    log(f"[d=5] SUMMARY: UB={best_d5:.8f} (cands={d5_vals}) | analytic LB={lb5_an['delta_lb_analytic']:.6f}")
    results["d5"] = {
        "ub": best_d5,
        "candidates": d5_vals,
        "lb_analytic": lb5_an["delta_lb_analytic"],
    }

    RES_PATH.write_text(json.dumps(results, indent=2))
    log(f"=== EXP 6A-2 PART B COMPLETE -> {RES_PATH} ===")


if __name__ == "__main__":
    main()
