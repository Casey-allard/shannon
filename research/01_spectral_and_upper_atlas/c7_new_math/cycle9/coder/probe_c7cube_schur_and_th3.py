#!/usr/bin/env python3
"""
probe_c7cube_schur_and_th3.py — Cycle 9 Targets A & C Probe (`@lab-coder`)

Target A: Fast I_33-Schur Filter & Clique Cover on C_7^{ox 3} (343 vertices, r <=? 36; 36^{1/3} = 3.3019 < th7)
  - Field-universal 0-propagation at d=0 (r=33) across all 310 non-I_33 vertices
  - Compact Schur conflict subgraphs S_3 (bounded CP-SAT timeout 1.5s, 1 worker) at r in {33, 34, 35, 36}
    over F_2, F_3, F_5, F_7 (on standard Lean C7_cube #0 and Orbit #91)
  - Continuous R Schur-complement L-BFGS-B check on full 310 non-I_33 vertices (r = 33..36)
  - Exact chi_bar(C7_cube) lower bound ceil(343/8) = 43 and greedy/CP-SAT upper bound

Target C: Psi_exp(I; beta) (beta < 1 and > 1) + Exact k=1,2,3 CKLMS Marginal exp(H_{TH_k^o}(P_{[k]}))^{1/k}
  - Psi_exp(I; beta) = (1/n) ln E_{p_I}[beta^w] for beta in {0.1, 0.25, 0.5, 0.75, 1.5, 2.0, theta_7}
    and comparison with (1/n) ln(|I| / th7^n) for beta < 1
  - Exact k=1, 2, 3 CKLMS polar marginal exp(H_{TH_k^o}(P_{[k]}))^{1/k} on:
    C5_sq, C5_p4, C7_sq, C7_cube (#0,#91,#419,#928), C7_p4, C7_p5, and product controls!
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

import gc
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE8_ALG = C7_NEW_MATH / "cycle8" / "algebra"
for _p in (C7_NEW_MATH, CYCLE8_PACK, CYCLE8_ALG):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle8_packing import analyze_smearing_and_cumulant, prod_pts  # noqa: E402
from verify_cycle8_algebra import rank_zero_propagation_kills_biclique, solve_schur_cpsat  # noqa: E402


# ---------------------------------------------------------------------------
# Target A: I_33-Schur Filter & Clique Cover on C_7^{ox 3}
# ---------------------------------------------------------------------------

def build_c7_cube_conflict_sub(A: np.ndarray, I_idx: Sequence[int], target_size: int = 28) -> Tuple[List[int], Dict[str, Any]]:
    """
    Build a tight conflict core S subset V \\ I_33 by starting with vertices of smallest |N(v) cap I_33|
    and greedily expanding with non-neighbors having tiny |N(v) cap I_33| or disjoint I_33 neighborhoods.
    """
    N = len(A)
    I_set = set(I_idx)
    R = [v for v in range(N) if v not in I_set]
    NI = {v: set(i for i in I_idx if int(A[v, i]) == 1) for v in R}

    deg_hist: Dict[int, int] = {}
    for v in R:
        k = len(NI[v])
        deg_hist[k] = deg_hist.get(k, 0) + 1

    # Seed with smallest |NI[v]| vertices
    R_sorted = sorted(R, key=lambda v: (len(NI[v]), v))
    S: List[int] = list(R_sorted[: min(6, len(R_sorted))])
    S_set = set(S)
    while len(S) < target_size:
        best_v = None
        best_score = (-1e9, 0)
        for v in R:
            if v in S_set:
                continue
            # Prefer vertices with small |NI[v]| that are non-adjacent to S and share no I_33 neighbors with S!
            non_adj = sum(1 for u in S if int(A[u, v]) == 0)
            disj = sum(1 for u in S if int(A[u, v]) == 0 and len(NI[u] & NI[v]) == 0)
            score = (3.0 * disj + 0.5 * non_adj - 4.0 * len(NI[v]), -v)
            if score > best_score:
                best_score = score
                best_v = v
        if best_v is None:
            break
        S.append(best_v)
        S_set.add(best_v)

    return sorted(S), {"deg_hist_in_I33": dict(sorted(deg_hist.items())), "min_NI": min(deg_hist)}


def continuous_schur_fit_3d(
    A: np.ndarray,
    I_idx: Sequence[int],
    d: int,
    n_restarts: int = 4,
    maxiter: int = 180,
    seed: int = 909,
) -> Dict[str, Any]:
    """
    Test whether S_xy = delta_xy - sum_{i in NI(x) cap NI(y)} tu_{x,i} tv_{y,i} on R = V \\ I_33
    can be matched by sum_{k=0}^{d-1} u_{x,k} z_{y,k} on all diagonal + non-edge pairs of R.
    """
    N = len(A)
    I_list = sorted(I_idx)
    I_pos = {i: idx for idx, i in enumerate(I_list)}
    R = [v for v in range(N) if v not in I_pos]
    mR = len(R)
    r_pos = {v: k for k, v in enumerate(R)}

    # Build sparse edge/neighbor map on R:
    # A_R non-edge + diagonal mask:
    A_R = A[np.ix_(R, R)]
    fixed_mask = (A_R == 0)  # includes diagonal!
    target_mat = np.eye(mR, dtype=float)

    # Sparse active mask for tu, tv of shape (mR, len(I_list))
    ni_mask = (A[np.ix_(R, I_list)] == 1)
    active_edges = np.argwhere(ni_mask)  # pairs (rx, i_idx)
    n_t = len(active_edges)
    rows_e = active_edges[:, 0]
    cols_e = active_edges[:, 1]

    rng = np.random.default_rng(seed + d)
    best_max = 1e9
    best_rms = 1e9

    for _ in range(n_restarts):
        tu0 = 0.3 * rng.normal(size=n_t)
        tv0 = 0.3 * rng.normal(size=n_t)
        u0 = 0.2 * rng.normal(size=mR * d) if d > 0 else np.zeros(0)
        z0 = 0.2 * rng.normal(size=mR * d) if d > 0 else np.zeros(0)
        x0 = np.concatenate([tu0, tv0, u0, z0])

        def loss_grad(vec: np.ndarray) -> Tuple[float, np.ndarray]:
            tu_v = vec[:n_t]
            tv_v = vec[n_t : 2 * n_t]
            Tu = np.zeros((mR, len(I_list)), dtype=float)
            Tv = np.zeros((mR, len(I_list)), dtype=float)
            Tu[rows_e, cols_e] = tu_v
            Tv[rows_e, cols_e] = tv_v

            M_est = Tu @ Tv.T
            if d > 0:
                off = 2 * n_t
                U_m = vec[off : off + mR * d].reshape(mR, d)
                Z_m = vec[off + mR * d :].reshape(mR, d)
                M_est = M_est + U_m @ Z_m.T

            Res = (M_est - target_mat) * fixed_mask
            val = 0.5 * float(np.sum(Res * Res))

            gTu = Res @ Tv
            gTv = Res.T @ Tu
            grads = [gTu[rows_e, cols_e], gTv[rows_e, cols_e]]
            if d > 0:
                grads.append((Res @ Z_m).ravel())
                grads.append((Res.T @ U_m).ravel())
            return val, np.concatenate(grads)

        res = minimize(loss_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-10})
        vec = res.x
        Tu = np.zeros((mR, len(I_list)), dtype=float)
        Tv = np.zeros((mR, len(I_list)), dtype=float)
        Tu[rows_e, cols_e] = vec[:n_t]
        Tv[rows_e, cols_e] = vec[n_t : 2 * n_t]
        M_est = Tu @ Tv.T
        if d > 0:
            off = 2 * n_t
            M_est += vec[off : off + mR * d].reshape(mR, d) @ vec[off + mR * d :].reshape(mR, d).T
        err = np.abs((M_est - target_mat)[fixed_mask])
        mx = float(np.max(err))
        rms = float(np.sqrt(np.mean(err * err)))
        if mx < best_max:
            best_max = mx
            best_rms = rms
        if best_max < 1e-6:
            break

    return {
        "r": len(I_list) + d,
        "d": d,
        "mR": mR,
        "n_t_vars": n_t,
        "best_max_err": best_max,
        "best_rms_err": best_rms,
        "exact_fit": bool(best_max < 1e-6),
    }


def chi_bar_c7_cube_bounds(A: np.ndarray) -> Dict[str, Any]:
    """
    Note omega(C_7^3) = 8 => chi_bar(C_7^3) >= ceil(343 / 8) = 43.
    Find an explicit valid clique cover via greedy K_8/clique cover + product chi_bar(C7_sq)*chi_bar(C7)=56.
    Also build an explicit 4-cycle-shifted K_8 tiling to measure exact greedy clique cover size.
    """
    N = len(A)
    # Enumerate all K_8 maximal cliques of C7^3: 2x2x2 cubes {a,a+1} x {b,b+1} x {c,c+1}, total 343!
    cliques_k8: List[List[int]] = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                verts = [
                    ((a + da) % 7) * 49 + ((b + db) % 7) * 7 + ((c + dc) % 7)
                    for da in (0, 1)
                    for db in (0, 1)
                    for dc in (0, 1)
                ]
                cliques_k8.append(verts)

    # Greedy set cover using K_8 cliques + randomized tie-breaking
    best_cover = N
    rng = np.random.default_rng(77)
    for trial in range(40):
        unc = set(range(N))
        cnt = 0
        while unc:
            # Find K_8 with max intersection with unc (randomized tie-break)
            best_gain = -1
            cands: List[List[int]] = []
            for cl in cliques_k8:
                g = sum(1 for v in cl if v in unc)
                if g > best_gain:
                    best_gain = g
                    cands = [cl]
                elif g == best_gain:
                    cands.append(cl)
            chosen = cands[int(rng.integers(0, len(cands)))]
            unc -= set(chosen)
            cnt += 1
        if cnt < best_cover:
            best_cover = cnt

    # Also CP-SAT exact minimum K_8-cover (bounded 2.0s; note all maximal cliques of C7^3 ARE K_8!)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"c_{i}") for i in range(len(cliques_k8))]
    vert_to_cliques: List[List[int]] = [[] for _ in range(N)]
    for ci, cl in enumerate(cliques_k8):
        for v in cl:
            vert_to_cliques[v].append(ci)
    for v in range(N):
        m.Add(sum(x[ci] for ci in vert_to_cliques[v]) >= 1)
    m.Minimize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 2.0
    s.parameters.num_search_workers = 1
    st = s.Solve(m)
    cpsat_obj = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else best_cover
    cpsat_lb = int(math.ceil(s.BestObjectiveBound())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 43
    return {
        "omega_C7_cube": 8,
        "trivial_lb": 43,
        "product_ub_14x4": 56,
        "greedy_best_cover": best_cover,
        "cpsat_status": s.StatusName(st),
        "cpsat_best_cover": cpsat_obj,
        "cpsat_best_lb": cpsat_lb,
    }


# ---------------------------------------------------------------------------
# Target C: Psi_exp(I; beta) + Exact k=1,2,3 CKLMS Marginals
# ---------------------------------------------------------------------------

def solve_HA_TH_supp_safe(P: np.ndarray, A: np.ndarray, eps: float = 1e-6, max_iters: int = 25000) -> float:
    supp = np.flatnonzero(P > 1e-12)
    P_sub = P[supp] / np.sum(P[supp])
    A_sub = A[np.ix_(supp, supp)]
    N = len(supp)
    edges = np.argwhere(np.triu(A_sub, 1))
    X = cp.Variable((N + 1, N + 1), symmetric=True)
    a = cp.diag(X)[1:]
    cons = [X >> 0, X[0, 0] == 1.0, X[0, 1:] == a, a >= 1e-9]
    if len(edges) > 0:
        cons.append(X[edges[:, 0] + 1, edges[:, 1] + 1] == 0.0)
    prob = cp.Problem(cp.Maximize(P_sub @ cp.log(a)), cons)
    prob.solve(solver=cp.SCS, eps=eps, max_iters=max_iters)
    val = float(-prob.value)
    del prob, X, cons
    gc.collect()
    return val


def cklms_marginal_k(pts_seq: Sequence[Sequence[int]], m: int, k: int, A_k: np.ndarray) -> Tuple[float, int]:
    """
    Compute exact CKLMS polar marginal exp(H_{TH_k^o}(P_{[k]}))^{1/k}
    where H_{TH_k^o}(P_{[k]}) = H(P_{[k]}) - H_{TH_k}(P_{[k]}).
    """
    pts = np.asarray(pts_seq, dtype=np.int64)
    N = len(pts)
    # Encode first k coordinates in base m
    powers = (m ** np.arange(k - 1, -1, -1, dtype=np.int64))
    codes = pts[:, :k] @ powers
    counts = np.bincount(codes, minlength=m ** k).astype(float)
    P_k = counts / float(N)
    pnz = P_k[P_k > 0]
    H_ent = float(-np.sum(pnz * np.log(pnz)))
    h_th = solve_HA_TH_supp_safe(P_k, A_k, eps=1e-6, max_iters=25000)
    h_polar = H_ent - h_th
    return math.exp(h_polar / float(k)), int(len(pnz))


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("probe_c7cube_schur_and_th3.py — Cycle 9 Targets A & C")
    print("=" * 94)

    # -----------------------------------------------------------------------
    # Target A: Fast I_33-Schur Filter & chi_bar on C7_cube
    # -----------------------------------------------------------------------
    print("\n--- Target A.1: I_33-Schur Filter on C7_cube (r = 33..36, 36^{1/3} = 3.3019 < th7) ---")
    A_c7 = bk.adj_cycle(7)
    A_c7_cube = bk.adj_strong_pow(A_c7, 3)
    orbits = bk.load_c7_cube_all_33_orbits()

    c7_cube_pts = bk.get_witness("C7_cube", False)
    I33_std = sorted(x * 49 + y * 7 + z for x, y, z in c7_cube_pts)
    I33_orb91 = sorted(x * 49 + y * 7 + z for x, y, z in orbits[91])

    alert_le_36 = False
    target_a_res: Dict[str, Any] = {"schur_checks": {}, "continuous_schur": []}

    for iname, I_idx in (("std_I33", I33_std), ("orb91_I33", I33_orb91)):
        I_set = set(I_idx)
        R_all = [v for v in range(343) if v not in I_set]
        NI_all = {v: [i for i in I_idx if int(A_c7_cube[v, i]) == 1] for v in R_all}
        # Field-universal 0-propagation at d=0 (r=33) across ALL 310 vertices!
        killed_d0, reason_d0 = rank_zero_propagation_kills_biclique(A_c7_cube, R_all, NI_all, set(), set())
        sub_core, info = build_c7_cube_conflict_sub(A_c7_cube, I_idx, target_size=26)
        print(
            f"  [{iname}] deg_in_I33_hist={info['deg_hist_in_I33']} | "
            f"universal_d0(r=33)_killed={killed_d0} ({reason_d0})"
        )

        # Bounded CP-SAT over F_2, F_3, F_5, F_7 on sub_core (|S|=26) at d=0,1,2,3 (r=33,34,35,36)
        cp_rows: List[Dict[str, Any]] = []
        for p in (2, 3, 5, 7):
            for d in (0, 1, 2, 3):
                r = 33 + d
                st, dt = solve_schur_cpsat(A_c7_cube, I_idx, sub_core, p=p, d=d, limit_s=1.2)
                cp_rows.append({"p": p, "r": r, "d": d, "sub_size": len(sub_core), "status": st, "dt": round(dt, 3)})
                print(f"    [{iname}] F_{p} r={r} (d={d}) on |S|={len(sub_core)}: {st} ({dt:.2f}s)")
        target_a_res["schur_checks"][iname] = {
            "info": info,
            "universal_d0_killed": killed_d0,
            "reason_d0": reason_d0,
            "sub_core": sub_core,
            "cpsat": cp_rows,
        }

    print("\n--- Target A.2: Continuous R Full-310 Schur-Complement Check (r = 33..36) ---")
    for d in (0, 1, 2, 3):
        cr = continuous_schur_fit_3d(A_c7_cube, I33_std, d=d, n_restarts=3, maxiter=160)
        target_a_res["continuous_schur"].append(cr)
        if cr["exact_fit"]:
            alert_le_36 = True
        print(
            f"  C7_cube full-310 Schur r={cr['r']} (d={d}): best_max_err={cr['best_max_err']:.4e}, "
            f"rms={cr['best_rms_err']:.4e}, exact_fit={cr['exact_fit']}"
        )

    print("\n--- Target A.3: Clique Cover chi_bar(C7_cube) Bounds ---")
    chi_res = chi_bar_c7_cube_bounds(A_c7_cube)
    target_a_res["chi_bar"] = chi_res
    print(
        f"  chi_bar(C7_cube): trivial_lb={chi_res['trivial_lb']} (343/8), "
        f"greedy={chi_res['greedy_best_cover']}, cpsat={chi_res['cpsat_best_cover']} "
        f"({chi_res['cpsat_status']}, lb={chi_res['cpsat_best_lb']}), prod_14x4=56"
    )

    # -----------------------------------------------------------------------
    # Target C: Psi_exp(I; beta) & Exact k=1,2,3 CKLMS Marginal
    # -----------------------------------------------------------------------
    print("\n--- Target C.1: Psi_exp(I; beta) Across beta < 1 and > 1 ---")
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c7_sq = bk.get_witness("C7_sq", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)
    c7_1 = bk.get_witness("C7", False)

    targets_c = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("C7_cube(33)", c7_cube_pts, 7),
        ("C7_cube_orb91(33)", orbits[91], 7),
        ("C7_cube_orb419(33)", orbits[419], 7),
        ("C7_cube_orb928(33)", orbits[928], 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("PROD_C7_cube*C7(99)", prod_pts(c7_cube_pts, c7_1), 7),
        ("PROD_C7_sq*C7_cube(330)", prod_pts(c7_sq, c7_cube_pts), 7),
    ]
    betas = (0.1, 0.25, 0.5, 0.75, 1.5, 2.0, bk.THETA_C7_EXACT)
    psi_res: Dict[str, Any] = {}
    for gname, wpts, m in targets_c:
        sm = analyze_smearing_and_cumulant(gname, wpts, m)
        wh = np.array(sm["wh"], dtype=float)
        n = len(wh) - 1
        N = len(wpts)
        th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
        ws = np.arange(n + 1, dtype=float)
        psi_b = {f"{b:.4f}": float(math.log(float(np.sum(wh * (b ** ws)))) / float(n)) for b in betas}
        ln_ratio = math.log(float(N) / (th ** n)) / float(n)
        psi_res[gname] = {
            "n": n, "N": N,
            "ln_N_over_th_n_per_coord": ln_ratio,
            "ew_n": float(sm["ew_n"]),
            "psi_beta": psi_b,
        }
        print(
            f"  {gname:24s} | ln(|I|/th^n)/n={ln_ratio:+.5f} | "
            f"b=0.1:{psi_b['0.1000']:+.5f} b=0.25:{psi_b['0.2500']:+.5f} b=0.5:{psi_b['0.5000']:+.5f} "
            f"b=0.75:{psi_b['0.7500']:+.5f} | b=2.0:{psi_b['2.0000']:+.5f} b=th7:{psi_b[f'{bk.THETA_C7_EXACT:.4f}']:+.5f}"
        )

    print("\n--- Target C.2: Exact k=1, 2, 3 CKLMS Polar Marginal exp(H_{TH_k^o}(P_{[k]}))^{1/k} ---")
    A_c5 = bk.adj_cycle(5).astype(float)
    A_c5_sq = bk.adj_strong_pow(A_c5, 2).astype(float)
    A_c5_cube = bk.adj_strong_pow(A_c5, 3).astype(float)
    A_c7_f = A_c7.astype(float)
    A_c7_sq = bk.adj_strong_pow(A_c7_f, 2).astype(float)
    A_c7_cube_f = A_c7_cube.astype(float)

    cklms_res: Dict[str, Any] = {}
    for gname, wpts, m in targets_c:
        n = len(wpts[0])
        A1, A2, A3 = (A_c5, A_c5_sq, A_c5_cube) if m == 5 else (A_c7_f, A_c7_sq, A_c7_cube_f)
        vals: Dict[str, Any] = {}
        for k, Ak in ((1, A1), (2, A2), (3, A3)):
            if k > n:
                continue
            rate_k, supp_sz = cklms_marginal_k(wpts, m, k, Ak)
            vals[f"k{k}"] = {"rate": rate_k, "supp": supp_sz}
        cklms_res[gname] = vals
        k_str = ", ".join(f"k={k}: {vals[f'k{k}']['rate']:.5f}(|supp|={vals[f'k{k}']['supp']})" for k in (1, 2, 3) if f"k{k}" in vals)
        print(f"  {gname:24s}: {k_str}")

    if alert_le_36:
        print("\n!!! BREAKTHROUGH ALERT: Found rank <= 36 fitting on C7_cube !!!")

    out_path = C7_NEW_MATH / "cycle9" / "coder" / "probe_c7cube_schur_and_th3_results.json"
    out_path.write_text(
        json.dumps(
            {
                "target_a_c7_cube_schur": target_a_res,
                "target_c_psi_exp_beta": psi_res,
                "target_c_cklms_k123": cklms_res,
                "alert_le_36": alert_le_36,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
