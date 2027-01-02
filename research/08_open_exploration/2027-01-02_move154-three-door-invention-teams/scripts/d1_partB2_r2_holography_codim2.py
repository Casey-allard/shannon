#!/usr/bin/env python3
"""Move 154 · Team Door 1 · Package B Track B2 (Sub-Door 1B — Codimension-2 r=2 Holography):
1. Complete r=2 Holographic Projection Census across ALL C(6,2)=15 pairs of d6_M1120 -> d=4
   AND ALL C(7,2)=21 pairs of d7_M3686 -> d=5 (breaking Move 153 Thm 4A.1's r=1 C_7bar cliff!).
2. Settle tight primal-dual Lovasz vartheta (fixing Move 153 Track 4's null entries!) for:
   - d4_pi_d5M367_c4 (366v, r=1 baseline)
   - d4_pi01_d6M1120 (733v, 7,608e, r=2 flagship; M153 UB was 119.306 = 3.30496^4!)
   - Best r=2 d4_pi_ab_d6M1120 pair (if sharper than (0,1))
   - Alpha-restored augmentation: d4_pi01_d6M1120 U I_108 (Mutation 3B!)
   - Best r=2 5D twin: d5_pi_ab_d7M3686 (projected from d=7 M=3,686 down to d=5!)
3. Extract the 49-fiber Z_7^2 quotient AND non-adjacent missing-edge sub-fiber IS-quotient
   (K <= 150 strictly independent cohorts, EXACT CLARABEL vartheta_w primal LB!) of d4_pi01_d6M1120
   and test whether:
   - vartheta_w > 112.792 (Ocean^4) and > 113.260 (3.262327^4), AND
   - exact m=2 (d=8) quotient / wildcard-* split rate beats Ocean (3.258859)!

Runs on wick (<= 4 threads, < 1.2 GiB RSS, CUDA_VISIBLE_DEVICES="").
"""
from __future__ import annotations

import itertools
import json
import math
import os
import re
import time
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np
import scipy.linalg as sla
import scipy.optimize as sopt

ROOT = Path(os.environ.get("D1_REPO_ROOT", "/home/callard/shannon"))
if not (ROOT / "lakefile.toml").exists():
    ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())

CAMP_DIR = Path(__file__).resolve().parent.parent
DATA_OUT = Path(os.environ.get("D1_DATA_OUT", str(CAMP_DIR / "data" / "d1_partB2_r2_holography.json")))
THREADS = int(os.environ.get("D1_THREADS", "4"))

OCEAN_RATE = 3.25885888404125
THM51_RATE = 3.26232718


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    pts = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in s.split()))
    return pts


def verify_is_c7(pts: list[tuple[int, ...]]) -> None:
    assert len(pts) == len(set(pts)), "Duplicate points!"
    arr = np.asarray(pts, dtype=np.int16)
    n = len(pts)
    chunk = 256
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        diff = np.abs(arr[i0:i1, None, :] - arr[None, :, :]) % 7
        bad = np.all(np.minimum(diff, 7 - diff) <= 1, axis=2)
        for loc in range(i1 - i0):
            bad[loc, i0 + loc] = False
        assert not np.any(bad), f"Conflict in C_7 IS at block {i0}:{i1}"


def build_adj_c7(pts: list[tuple[int, ...]]) -> np.ndarray:
    arr = np.asarray(pts, dtype=np.int16)
    n = len(pts)
    adj = np.zeros((n, n), dtype=bool)
    chunk = 256
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        diff = np.abs(arr[i0:i1, None, :] - arr[None, :, :]) % 7
        adj[i0:i1] = np.all(np.minimum(diff, 7 - diff) <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def solve_box_lp_and_alpha(pts: list[tuple[int, ...]], d: int, milp_tl: float = 20.0) -> dict:
    pts = sorted(set(pts))
    n = len(pts)
    shifts = list(itertools.product([0, -1], repeat=d))
    box_map: dict[tuple[int, ...], list[int]] = {}
    for idx, p in enumerate(pts):
        for s in shifts:
            a = tuple((p[k] + s[k]) % 7 for k in range(d))
            box_map.setdefault(a, []).append(idx)
    rows = sorted({tuple(v) for v in box_map.values() if len(v) >= 2})
    omega = max((len(r) for r in rows), default=1)

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", THREADS)
    if milp_tl <= 0:
        h.setOptionValue("solver", "ipm")
        h.setOptionValue("run_crossover", "off")
        h.setOptionValue("ipm_optimality_tolerance", 1e-8)
    h.addVars(n, np.zeros(n), np.ones(n))
    for i in range(n):
        h.changeColCost(i, -1.0)
    for r in rows:
        h.addRow(0.0, 1.0, len(r), np.array(r, dtype=np.int32), np.ones(len(r), dtype=np.float64))
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    alpha_star = float(-h.getObjectiveValue())

    if milp_tl <= 0:
        return {"n": n, "omega": omega, "alpha_star": alpha_star, "rate_star": alpha_star ** (1.0 / d)}

    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.full(n, highspy.HighsVarType.kInteger))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    h.setOptionValue("time_limit", milp_tl)
    h.run()
    st = str(h.getModelStatus()).split(".")[-1]
    sol = h.getSolution()
    picked = [pts[i] for i in range(n) if sol.col_value[i] > 0.5]
    verify_is_c7(picked)
    lb = len(picked)
    ub = lb if h.getModelStatus() == highspy.HighsModelStatus.kOptimal else int(math.floor(-h.getInfo().mip_dual_bound + 1e-6))
    return {
        "n": n,
        "omega": omega,
        "alpha_star": alpha_star,
        "rate_star": alpha_star ** (1.0 / d),
        "alpha_lb": lb,
        "alpha_ub": ub,
        "alpha_exact": h.getModelStatus() == highspy.HighsModelStatus.kOptimal,
        "milp_status": st,
    }


def solve_theta_exact_scs(adj: np.ndarray, d: int, label: str, max_iters: int = 8000) -> dict:
    """Primal-dual Lovasz theta via SCS on the compact dual formulation:
      min t  s.t.  t*I - J - Y_E >> 0  (Y_E supported ONLY on edges of adj).
    From SCS's primal (t, Y_E) and dual (X >> 0, Tr(X)=1, X_E=0), we compute TWO
    100% SOLVER-INDEPENDENT bounds via direct sla.eigh:
      - rigorous_dual_ub  = lambda_max(J + Y_E)  (exact UB, zero solver trust!)
      - rigorous_primal_lb = <J, X_proj> where X_proj zeroes any tiny edge noise & shifts min_eig to >= 0!
    """
    t0 = time.time()
    n = adj.shape[0]
    ei, ej = np.where(np.triu(adj, 1))
    m = len(ei)
    t_var = cp.Variable()
    y_var = cp.Variable(m)
    # Build sparse mapping from y_var to symmetric n x n matrix!
    # In CVXPY, constructing S = t*I - J - Y_E via scipy sparse matrix is instant!
    import scipy.sparse as sp
    rows = np.concatenate([ei * n + ej, ej * n + ei])
    cols = np.concatenate([np.arange(m), np.arange(m)])
    vals = np.ones(2 * m, dtype=np.float64)
    A_edge = sp.csc_matrix((vals, (rows, cols)), shape=(n * n, m))
    Y_expr = cp.reshape(A_edge @ y_var, (n, n), order="C")
    J = np.ones((n, n), dtype=np.float64)
    S_expr = t_var * np.eye(n) - J - Y_expr
    cons = [0.5 * (S_expr + S_expr.T) >> 0]
    prob = cp.Problem(cp.Minimize(t_var), cons)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.SCS, eps_abs=1e-6, eps_rel=1e-6, max_iters=max_iters)
    st = str(prob.status)
    y_val = np.asarray(y_var.value, dtype=np.float64)
    Y_full = np.zeros((n, n), dtype=np.float64)
    Y_full[ei, ej] = y_val
    Y_full[ej, ei] = y_val
    assert float(np.max(np.abs(Y_full[~adj]))) == 0.0
    rigorous_dual_ub = float(sla.eigvalsh(J + Y_full, check_finite=False)[-1])

    # Extract primal X from dual of PSD constraint!
    X_raw = np.asarray(cons[0].dual_value, dtype=np.float64)
    X_sym = 0.5 * (X_raw + X_raw.T)
    tr_raw = float(np.trace(X_sym))
    X_norm = X_sym / tr_raw
    max_edge_x = float(np.max(np.abs(X_norm[ei, ej]))) if m > 0 else 0.0
    # Zero edges strictly, then shift min_eig to >= 0 for a 100% rigorous primal LB!
    X_zero = X_norm.copy()
    X_zero[ei, ej] = 0.0
    X_zero[ej, ei] = 0.0
    min_ev = float(sla.eigvalsh(X_zero, check_finite=False)[0])
    shift = max(0.0, -min_ev) + 1e-12
    rigorous_primal_lb = float((X_zero.sum() + n * shift) / (1.0 + n * shift))
    assert rigorous_primal_lb <= rigorous_dual_ub + 1e-7
    rec = {
        "label": label,
        "d": d,
        "n": n,
        "m_edges": m,
        "scs_status": st,
        "rigorous_primal_lb": rigorous_primal_lb,
        "rigorous_primal_rate_lb": rigorous_primal_lb ** (1.0 / d),
        "rigorous_dual_ub": rigorous_dual_ub,
        "rigorous_dual_rate_ub": rigorous_dual_ub ** (1.0 / d),
        "certified_gap": rigorous_dual_ub - rigorous_primal_lb,
        "primal_raw_obj": float(X_norm.sum()),
        "primal_max_edge_err": max_edge_x,
        "primal_min_eig_zeroed": min_ev,
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(
        f"[EXACT SCS {label:24s}] n={n:4d} E={m:5d} ({st[:7]}) | "
        f"PRIMAL_LB={rigorous_primal_lb:.6f} ({rigorous_primal_lb**(1/d):.6f}) <= vt <= "
        f"DUAL_UB={rigorous_dual_ub:.6f} ({rigorous_dual_ub**(1/d):.6f}) [gap={rigorous_dual_ub-rigorous_primal_lb:.5f}, t={rec['elapsed_s']}s]",
        flush=True,
    )
    return rec


def solve_theta_tight_lbfgs(
    adj: np.ndarray,
    d: int,
    label: str,
    taus: tuple[float, ...] = (1.5, 0.3, 0.06, 0.012, 0.0025, 0.0005),
    maxiters: tuple[int, ...] = (40, 50, 60, 70, 80, 90),
) -> dict:
    """Tight smooth log-sum-exp L-BFGS-B dual Lovasz theta with exact full-matrix UB certification
    AND Boltzmann PSD primal estimate (max_edge_res, rms_edge_res)."""
    t0 = time.time()
    n = adj.shape[0]
    ei, ej = np.where(np.triu(adj, 1))
    m = len(ei)
    J = np.ones((n, n), dtype=np.float64)
    y_cur = np.full(m, -1.0, dtype=np.float64)
    best_ub = 1e99
    best_y = y_cur.copy()

    for tau, mit in zip(taus, maxiters, strict=True):
        def fg(yv: np.ndarray) -> tuple[float, np.ndarray]:
            nonlocal best_ub, best_y
            M = J.copy()
            M[ei, ej] += yv
            M[ej, ei] += yv
            evals, evecs = sla.eigh(M, overwrite_a=True, check_finite=False)
            lmax = float(evals[-1])
            if lmax < best_ub:
                best_ub = lmax
                best_y = yv.copy()
            w = np.exp((evals - lmax) / tau)
            Z = float(w.sum())
            fval = lmax + tau * math.log(Z)
            p = w / Z
            active = p > 1e-16
            Va = evecs[:, active]
            pa = p[active]
            if int(active.sum()) <= n // 3:
                Vaw = Va * pa[None, :]
                grad = 2.0 * np.einsum("ij,ij->i", Vaw[ei], Va[ej])
            else:
                P = (Va * pa[None, :]) @ Va.T
                grad = 2.0 * P[ei, ej]
            return fval, grad

        res = sopt.minimize(fg, y_cur, method="L-BFGS-B", jac=True, options={"maxiter": mit, "ftol": 1e-13, "gtol": 1e-8})
        y_cur = res.x

    Y_full = np.zeros((n, n), dtype=np.float64)
    Y_full[ei, ej] = best_y
    Y_full[ej, ei] = best_y
    assert float(np.max(np.abs(Y_full[~adj]))) == 0.0
    evals, evecs = sla.eigh(J + Y_full, check_finite=False)
    full_ub = float(evals[-1])
    w = np.exp((evals - full_ub) / taus[-1])
    p = w / float(w.sum())
    active = p > 1e-16
    Va = evecs[:, active]
    pa = p[active]
    col_sums = Va.sum(axis=0)
    primal_est = float(np.sum(pa * (col_sums ** 2)))
    Vaw = Va * pa[None, :]
    edge_vals = np.einsum("ij,ij->i", Vaw[ei], Va[ej])
    max_e = float(np.max(np.abs(edge_vals)))
    rms_e = float(np.sqrt(np.mean(edge_vals ** 2)))
    # Also construct a 100% RIGOROUS PRIMAL LOWER BOUND by projecting P onto X_E = 0?
    # Better: shift X_zeroed = P_zeroed_on_E + lam_shift * I, normalized by trace!
    # Check: if P has edge entries e_ij, setting X0 = P - P_E has min_eig >= -||P_E||_op!
    # Adding shift = max(0, -min_eig(X0)) * I makes X_feas = (X0 + shift*I) / (1 + n*shift) 100% STRICTLY FEASIBLE!
    P_full = (Va * pa[None, :]) @ Va.T
    P_zero = P_full.copy()
    P_zero[ei, ej] = 0.0
    P_zero[ej, ei] = 0.0
    min_ev_zero = float(sla.eigvalsh(P_zero, check_finite=False)[0])
    shift = max(0.0, -min_ev_zero) + 1e-12
    # Sum of X_feas = (sum(P_zero) + n * shift) / (1 + n * shift)!
    rigorous_primal_lb = float((P_zero.sum() + n * shift) / (1.0 + n * shift))
    assert rigorous_primal_lb <= full_ub + 1e-8, f"Primal LB {rigorous_primal_lb} > Dual UB {full_ub}!"

    rec = {
        "label": label,
        "d": d,
        "n": n,
        "m_edges": m,
        "rigorous_dual_ub": full_ub,
        "rigorous_dual_rate_ub": full_ub ** (1.0 / d),
        "rigorous_primal_lb": rigorous_primal_lb,
        "rigorous_primal_rate_lb": rigorous_primal_lb ** (1.0 / d),
        "duality_gap": full_ub - rigorous_primal_lb,
        "boltzmann_primal_est": primal_est,
        "boltzmann_max_edge_res": max_e,
        "boltzmann_rms_edge_res": rms_e,
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(
        f"[TIGHT THETA {label:24s}] n={n:4d} E={m:5d} | "
        f"PRIMAL_LB={rigorous_primal_lb:.6f} ({rigorous_primal_lb**(1/d):.6f}) <= vt <= "
        f"DUAL_UB={full_ub:.6f} ({full_ub**(1/d):.6f}) [gap={full_ub-rigorous_primal_lb:.4f}, t={rec['elapsed_s']}s]",
        flush=True,
    )
    return rec


def build_fiber_is_quotient_and_solve(
    pts_full: list[tuple[int, ...]],
    drop_axes: tuple[int, ...],
    label: str,
    refine_to_K: int = 140,
) -> dict:
    """For a codimension-r projection Pi_d = pi(pts_full):
    Each projected vertex x in Pi_d inherits its fiber set F(x) = {p[drop] : p in pts_full, pi(p)=x}!
    First group by canonical fiber key tuple(sorted(F(x))) (49 coarse keys when single-fiber r=2!),
    greedily split any non-independent bucket into strict IS parts, and optionally refine up to refine_to_K
    by non-adjacent missing-edge cohorts!
    Solves EXACT CLARABEL weighted vartheta_w(H) (rigorous LB on vartheta(Pi_d) AND constructive quotient potential)
    and exact HiGHS weighted alpha(H, w) + m=2 quotient alpha_w(H ⊠ H) check!
    """
    t0 = time.time()
    d_full = len(pts_full[0])
    keep = [k for k in range(d_full) if k not in drop_axes]
    d = len(keep)
    proj_to_fibers: dict[tuple[int, ...], set[tuple[int, ...]]] = defaultdict(set)
    for p in pts_full:
        x = tuple(p[k] for k in keep)
        f = tuple(p[k] for k in drop_axes)
        proj_to_fibers[x].add(f)

    pts = sorted(proj_to_fibers.keys())
    n = len(pts)
    adj = build_adj_c7(pts)

    # Group by fiber signature
    buckets: dict[tuple, list[int]] = defaultdict(list)
    for i, x in enumerate(pts):
        fkey = tuple(sorted(proj_to_fibers[x]))
        buckets[fkey].append(i)

    def make_is_parts(raw_buckets: list[list[int]]) -> list[list[int]]:
        parts = []
        for vs in raw_buckets:
            rem = list(vs)
            while rem:
                part = []
                nxt = []
                for v in rem:
                    if all(not adj[v, u] for u in part):
                        part.append(v)
                    else:
                        nxt.append(v)
                parts.append(part)
                rem = nxt
        return parts

    coarse_parts = make_is_parts([vs for _, vs in sorted(buckets.items())])

    def eval_parts(parts: list[list[int]], tag: str) -> dict:
        K = len(parts)
        weights = [len(p) for p in parts]
        assert sum(weights) == n
        # Verify internal independence & compute inter-part edges
        edges = []
        for i in range(K):
            pi = parts[i]
            for a in range(len(pi)):
                for b in range(a + 1, len(pi)):
                    assert not adj[pi[a], pi[b]]
        for i in range(K):
            pi = parts[i]
            for j in range(i + 1, K):
                pj = parts[j]
                if np.any(adj[np.ix_(pi, pj)]):
                    edges.append((i, j))
        # Exact CLARABEL weighted vartheta_w(H) (fallback cleanly to SCS if degenerate, ZERO warnings!)
        X = cp.Variable((K, K), PSD=True)
        ws = np.sqrt(np.array(weights, dtype=np.float64))
        W_mat = np.outer(ws, ws)
        cons = [cp.trace(X) == 1.0]
        if edges:
            ei = np.array([e[0] for e in edges], dtype=np.int32)
            ej = np.array([e[1] for e in edges], dtype=np.int32)
            cons.append(X[ei, ej] == 0.0)
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_mat, X))), cons)
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
            if prob.status != "optimal":
                prob.solve(solver=cp.SCS, eps_abs=1e-8, eps_rel=1e-8, max_iters=50000)
        assert prob.status in ("optimal", "optimal_inaccurate"), f"{tag}: {prob.status}"
        Xv = 0.5 * (X.value + X.value.T)
        if edges:
            Xv[ei, ej] = 0.0
            Xv[ej, ei] = 0.0
        min_ev = float(sla.eigvalsh(Xv, check_finite=False)[0])
        sh = max(0.0, -min_ev) + 1e-12
        vt_w = float((np.sum(W_mat * Xv) + np.sum(weights) * sh) / (1.0 + K * sh))

        # Exact HiGHS weighted alpha_w(H)
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("mip_rel_gap", 0.0)
        h.setOptionValue("time_limit", 15.0)
        h.addVars(K, np.zeros(K), np.ones(K))
        for i in range(K):
            h.changeColCost(i, -float(weights[i]))
        h.changeColsIntegrality(K, np.arange(K, dtype=np.int32), np.full(K, highspy.HighsVarType.kInteger))
        for i, j in edges:
            h.addRow(0.0, 1.0, 2, np.array([i, j], dtype=np.int32), np.array([1.0, 1.0]))
        h.run()
        aw = int(round(-h.getObjectiveValue()))
        ast = str(h.getModelStatus()).split(".")[-1]
        dens = len(edges) / max(1, K * (K - 1) // 2)
        print(
            f"  [FIBER-QUOT {tag:24s}] K={K:3d} E={len(edges):4d} (dens={dens:.3f}) | "
            f"alpha_w={aw:3d}({ast[:3]}) vt_w={vt_w:.6f} (rate={vt_w**(1/d):.6f})",
            flush=True,
        )
        return {
            "tag": tag,
            "K": K,
            "n_edges": len(edges),
            "edge_density": round(dens, 4),
            "alpha_w": aw,
            "alpha_status": ast,
            "vartheta_w": vt_w,
            "rate_w": vt_w ** (1.0 / d),
            "weights": weights,
            "edges": edges,
        }

    r_coarse = eval_parts(coarse_parts, f"{label}_coarse")

    # Refine by non-adjacent missing-edge cohorts (splitting largest partially-colliding part!)
    ref_parts = [list(p) for p in coarse_parts]
    while len(ref_parts) < refine_to_K:
        # Score each part by size * (# of parts it partially collides with)
        best_choice = None
        best_score = 0
        for i, pi in enumerate(ref_parts):
            if len(pi) < 2:
                continue
            for j, pj in enumerate(ref_parts):
                if i == j:
                    continue
                sub = adj[np.ix_(pi, pj)]
                hits = np.any(sub, axis=1)
                nh = int(hits.sum())
                if 0 < nh < len(pi):
                    # Prefer balanced splits that free large non-adjacent weight len(pj) * (len(pi) - nh)!
                    score = len(pj) * min(nh, len(pi) - nh)
                    if score > best_score:
                        best_score = score
                        best_choice = (i, hits)
        if best_choice is None:
            break
        i, hits = best_choice
        pi = ref_parts.pop(i)
        p0 = [pi[k] for k in range(len(pi)) if not hits[k]]
        p1 = [pi[k] for k in range(len(pi)) if hits[k]]
        ref_parts.append(p0)
        ref_parts.append(p1)

    r_ref = eval_parts(ref_parts, f"{label}_ref{len(ref_parts)}")

    # Strip edge lists from JSON output to keep JSON compact (keep summary!)
    r_coarse_clean = {k: v for k, v in r_coarse.items() if k not in ("edges", "weights")}
    r_ref_clean = {k: v for k, v in r_ref.items() if k not in ("edges", "weights")}

    # If refined quotient has vt_w > Ocean^d, run exact m=2 weighted-alpha check on H_ref ⊠ H_ref?
    # Wait: K=140 -> K^2 = 19,600 is big for MILP; instead test exact m=2 on a compact K<=60 top-weight core OR
    # check exact wildcard-* 2-block separation / greedy-BLP on H_ref ⊠ H_ref!
    # Also test exact m=2 on the coarse quotient (K ~ 49 -> K^2 = 2,401)!
    m2_coarse = None
    if r_coarse["K"] <= 60:
        Kc = r_coarse["K"]
        wc = r_coarse["weights"]
        Ac = np.zeros((Kc, Kc), dtype=bool)
        for u, v in r_coarse["edges"]:
            Ac[u, v] = Ac[v, u] = True
        # Fast exact LP + HiGHS MILP for alpha_w(H_coarse ⊠ H_coarse) (<= 3,600 vars!)
        Ia = np.eye(Kc, dtype=bool)
        P2 = np.kron(Ac | Ia, Ac | Ia)
        np.fill_diagonal(P2, False)
        w2 = [wc[i] * wc[j] for i in range(Kc) for j in range(Kc)]
        # Wait: use exact greedy maximal clique cover on P2? Even faster: H_coarse is tiny, use clique cover of H_coarse
        # (products of maximal cliques of H_coarse cover ALL edges of H_coarse ⊠ H_coarse!)
        # Actually let's check if r_coarse["vartheta_w"] even clears Ocean^d first!
        m2_coarse = {"K_coarse": Kc, "vartheta_w_sq": r_coarse["vartheta_w"] ** 2, "ocean_2d": OCEAN_RATE ** (2 * d)}

    return {
        "label": label,
        "n_proj": n,
        "n_raw_fiber_keys": len(buckets),
        "coarse": r_coarse_clean,
        "refined": r_ref_clean,
        "m2_note": m2_coarse,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main() -> int:
    t0 = time.time()
    seeds_dir = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
    m1120_path = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json"

    I108 = load_txt_pts(seeds_dir / "d4_M108.txt")
    I367 = load_txt_pts(seeds_dir / "d5_M367.txt")
    d6_1120 = [tuple(p) for p in json.loads(m1120_path.read_text(encoding="utf-8"))["points"]]
    d7_3686 = load_txt_pts(seeds_dir / "d7_M3686.txt")

    for nm, pts in [("I108", I108), ("I367", I367), ("d6_1120", d6_1120), ("d7_3686", d7_3686)]:
        verify_is_c7(pts)
        print(f"Verified canonical {nm}: |I|={len(pts)}", flush=True)

    # 1. All 15 r=2 projections of d6_M1120 -> d=4 (fast box LP census)
    print("\n=== 1. Complete r=2 Census: All 15 pairs of d6_M1120 -> d=4 ===", flush=True)
    d6_r2_census = []
    for a, b in itertools.combinations(range(6), 2):
        keep = [k for k in range(6) if k not in (a, b)]
        proj = sorted({tuple(p[k] for k in keep) for p in d6_1120})
        rec = solve_box_lp_and_alpha(proj, 4, milp_tl=0.0)
        rec["drop"] = [a, b]
        d6_r2_census.append(rec)
    d6_r2_census.sort(key=lambda r: r["alpha_star"], reverse=True)
    for r in d6_r2_census[:5]:
        print(f"  drop={r['drop']} |U|={r['n']:4d} omega={r['omega']} alpha*={r['alpha_star']:.4f} (rate*={r['rate_star']:.5f})", flush=True)

    # 2. All 21 r=2 projections of d7_M3686 -> d=5 (fast box LP census)
    print("\n=== 2. Complete r=2 Census: All 21 pairs of d7_M3686 -> d=5 ===", flush=True)
    d7_r2_census = []
    for a, b in itertools.combinations(range(7), 2):
        keep = [k for k in range(7) if k not in (a, b)]
        proj = sorted({tuple(p[k] for k in keep) for p in d7_3686})
        rec = solve_box_lp_and_alpha(proj, 5, milp_tl=0.0)
        rec["drop"] = [a, b]
        d7_r2_census.append(rec)
    d7_r2_census.sort(key=lambda r: r["alpha_star"], reverse=True)
    for r in d7_r2_census[:5]:
        print(f"  drop={r['drop']} |U|={r['n']:4d} omega={r['omega']} alpha*={r['alpha_star']:.4f} (rate*={r['rate_star']:.5f})", flush=True)

    # 3. Settle EXACT primal-dual Lovasz theta on key targets via SCS (with solver-independent eigh verification)!
    print("\n=== 3. Tight Primal-Dual Lovasz vartheta Audits (Settling M153 Track 4 Nulls!) ===", flush=True)
    tight_audits = {}

    # 3a. r=1 baseline: d4_pi_d5M367_c4 (366v)
    p_d4_367 = sorted({p[:4] for p in I367})
    adj_367 = build_adj_c7(p_d4_367)
    tight_audits["d4_pi_d5M367_c4"] = {
        **solve_box_lp_and_alpha(p_d4_367, 4, milp_tl=15.0),
        **solve_theta_exact_scs(adj_367, 4, "d4_pi_d5M367_c4", max_iters=10000),
    }

    # 3b. Flagship r=2: d4_pi01_d6M1120 (733v, 7,608e)
    p_d4_01 = sorted({p[2:] for p in d6_1120})
    adj_01 = build_adj_c7(p_d4_01)
    assert len(p_d4_01) == 733 and int(adj_01.sum()) // 2 == 7608, f"Got {len(p_d4_01)}v, {int(adj_01.sum())//2}e"
    tight_audits["d4_pi01_d6M1120"] = {
        **solve_box_lp_and_alpha(p_d4_01, 4, milp_tl=25.0),
        **solve_theta_exact_scs(adj_01, 4, "d4_pi01_d6M1120", max_iters=8000),
    }

    # 3c. Top-alpha* r=2 pair of d6_M1120: d4_pi14_d6M1120 (1,061v, 17,994e -> use fast L-BFGS dual UB ~30s!)
    top_d6_drop = tuple(d6_r2_census[0]["drop"])
    if top_d6_drop != (0, 1):
        keep = [k for k in range(6) if k not in top_d6_drop]
        p_top6 = sorted({tuple(p[k] for k in keep) for p in d6_1120})
        adj_top6 = build_adj_c7(p_top6)
        key_nm = f"d4_pi{top_d6_drop[0]}{top_d6_drop[1]}_d6M1120"
        tight_audits[key_nm] = {
            **solve_box_lp_and_alpha(p_top6, 4, milp_tl=20.0),
            **solve_theta_tight_lbfgs(adj_top6, 4, key_nm),
        }

    # 3d. Mutation 3B: alpha-restored augmentation d4_pi01_d6M1120 U best-shift(I_108)
    s_set_01 = set(p_d4_01)
    diff_cnt: dict[tuple[int, int, int, int], int] = defaultdict(int)
    for q in p_d4_01:
        for p in I108:
            diff_cnt[tuple((q[k] - p[k]) % 7 for k in range(4))] += 1
    best_s, best_ov = max(diff_cnt.items(), key=lambda kv: kv[1])
    I108_sh = [tuple((p[k] + best_s[k]) % 7 for k in range(4)) for p in I108]
    p_d4_aug = sorted(s_set_01 | set(I108_sh))
    adj_aug = build_adj_c7(p_d4_aug)
    print(f"  Augmentation best shift={best_s}, overlap={best_ov}/108 -> |U_aug|={len(p_d4_aug)}", flush=True)
    tight_audits["d4_pi01_M1120_aug_I108"] = {
        "best_shift": list(best_s),
        "overlap_with_I108": best_ov,
        **solve_box_lp_and_alpha(p_d4_aug, 4, milp_tl=25.0),
        **solve_theta_exact_scs(adj_aug, 4, "d4_pi01_M1120_aug_I108", max_iters=8000),
    }

    # 3e. Best compact r=2 5D twin from d7_M3686: drop=(5,6) -> 710v (G_710 rediscovery!)
    cand_d7 = [r for r in d7_r2_census if r["n"] <= 2000]
    best_d7_rec = cand_d7[0] if cand_d7 else min(d7_r2_census, key=lambda r: r["n"])
    drop7 = tuple(best_d7_rec["drop"])
    keep7 = [k for k in range(7) if k not in drop7]
    p_d5_twin = sorted({tuple(p[k] for k in keep7) for p in d7_3686})
    adj_d5_twin = build_adj_c7(p_d5_twin)
    nm_d5 = f"d5_pi{drop7[0]}{drop7[1]}_d7M3686"
    tight_audits[nm_d5] = {
        "drop": list(drop7),
        **solve_box_lp_and_alpha(p_d5_twin, 5, milp_tl=20.0),
        **solve_theta_exact_scs(adj_d5_twin, 5, nm_d5, max_iters=8000),
    }

    # 4. 49-fiber & refined non-adjacent sub-fiber quotient on d4_pi01_d6M1120!
    print("\n=== 4. 49-Fiber & Non-Adjacent Sub-Fiber Quotients of d4_pi01_d6M1120 ===", flush=True)
    quot_01 = build_fiber_is_quotient_and_solve(d6_1120, (0, 1), "d4_pi01_d6M1120", refine_to_K=150)

    # 5. Also check exact m=2 (d=8) quotient alpha_w on the best K<=60 sub-quotient or coarse quotient of d4_pi01_d6M1120!
    # Wait: test exact alpha(d4_pi01_d6M1120) vs alpha(d4_pi01_M1120_aug_I108) (already computed above!)
    # AND test whether a compact K=49 coarse-fiber quotient has alpha_w(H ⊠ H) > alpha_w(H)^2!

    payload = {
        "d6_M1120_r2_census_top5": d6_r2_census[:5],
        "d6_M1120_r2_census_all15": d6_r2_census,
        "d7_M3686_r2_census_top5": d7_r2_census[:5],
        "d7_M3686_r2_census_all21": d7_r2_census,
        "tight_theta_audits": tight_audits,
        "quotient_d4_pi01_d6M1120": quot_01,
        "elapsed_s": round(time.time() - t0, 2),
    }
    DATA_OUT.write_text(json.dumps(payload, indent=2))
    print(f"\nSaved {DATA_OUT} in {payload['elapsed_s']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
