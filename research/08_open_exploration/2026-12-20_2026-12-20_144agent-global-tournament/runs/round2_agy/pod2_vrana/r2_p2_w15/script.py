#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p2_w15: Independent Gate v8 Candidate Validator & Impossibility Consolidator.

Zero-shared-code, zero-hardcoded-table validator for Pod 2 (`pod2_vrana`, Round-2 AGY).
Performs:
  1. Audit of all Pod 2 worker directories (`r2_p2_w01`..`r2_p2_w14`, excluding self).
  2. Live Gate v8 (`checks/verify_candidate.py`) verification under Python 3.15:
       - `--selftest`
       - Real CLARABEL-computed Species-2 Lovasz-theta baseline (no hardcoded tables,
         mandatory `solver_receipt` verified by Gate v8 AST + receipt checks)
       - 3 negative controls (hardcoded lookup dict, missing receipt, SCS receipt)
  3. Independent reconciliation of the `Paley(17)` pinch discrepancy inside Pod 2
     (`r2_p2_w01/w02/w07` at 1+sqrt(5) vs `r2_p2_w04/w10` at 3.30169434245 > Theta_LB).
  4. Exact / dual-solver (`CLARABEL` + `SCS`) verification of minimal counterexamples
     killing rejected Pod 2 families, the 3 Round-2 exclusions, `P2-W22-MS-QUAD-47`,
     and the Gate v8 co-homomorphism chain.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = Path(__file__).resolve().parent
POD_DIR = HERE.parent
TOURNAMENT_DIR = POD_DIR.parent.parent.parent
GATE_SCRIPT = TOURNAMENT_DIR / "checks" / "verify_candidate.py"
PYTHON315 = "/opt/homebrew/opt/python@3.15/bin/python3"

SQRT5 = math.sqrt(5.0)
SQRT17 = math.sqrt(17.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LB = 3.258840066218353

CLARABEL_OPTS = {}


# ---------------------------------------------------------------------------
# Graph builders (independent, zero imports from any other agent)
# ---------------------------------------------------------------------------
def adj_cycle(n: int) -> np.ndarray:
    a = np.zeros((n, n), dtype=int)
    for i in range(n):
        a[i, (i + 1) % n] = 1
        a[(i + 1) % n, i] = 1
    return a


def adj_path(n: int) -> np.ndarray:
    a = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        a[i, i + 1] = 1
        a[i + 1, i] = 1
    return a


def adj_complete(n: int) -> np.ndarray:
    a = np.ones((n, n), dtype=int)
    np.fill_diagonal(a, 0)
    return a


def adj_empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=int)


def adj_complement(a: np.ndarray) -> np.ndarray:
    n = a.shape[0]
    c = 1 - a
    np.fill_diagonal(c, 0)
    return c


def adj_disjoint_union(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    na, nb = a.shape[0], b.shape[0]
    out = np.zeros((na + nb, na + nb), dtype=int)
    out[:na, :na] = a
    out[na:, na:] = b
    return out


def adj_strong_product(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    na, nb = a.shape[0], b.shape[0]
    ia = np.eye(na, dtype=int)
    ib = np.eye(nb, dtype=int)
    out = np.kron(a + ia, b + ib) - np.eye(na * nb, dtype=int)
    return (out > 0).astype(int)


def adj_petersen() -> np.ndarray:
    a = np.zeros((10, 10), dtype=int)
    for i in range(5):
        a[i, (i + 1) % 5] = a[(i + 1) % 5, i] = 1
        a[i, i + 5] = a[i + 5, i] = 1
        a[i + 5, (i + 2) % 5 + 5] = a[(i + 2) % 5 + 5, i + 5] = 1
    return a


def adj_paley(p: int) -> np.ndarray:
    qr = {(k * k) % p for k in range(1, p)}
    a = np.zeros((p, p), dtype=int)
    for i in range(p):
        for j in range(p):
            if i != j and ((j - i) % p) in qr:
                a[i, j] = 1
    return a


def verify_cohom(g: np.ndarray, h: np.ndarray, mapping: list[int]) -> bool:
    """Verify mapping: V(G) -> V(H) is a co-homomorphism G <= H (hom Gbar -> Hbar)."""
    ng = g.shape[0]
    nh = h.shape[0]
    if len(mapping) != ng:
        return False
    if any(not (0 <= y < nh) for y in mapping):
        return False
    for u in range(ng):
        for v in range(u + 1, ng):
            if g[u, v] == 0:
                # Non-edge in G must map to non-edge in H (and distinct vertices)
                if mapping[u] == mapping[v] or h[mapping[u], mapping[v]] != 0:
                    return False
    return True


def verify_indep_set(adj: np.ndarray, verts: list[int]) -> tuple[bool, int]:
    """Return (is_independent, num_conflicts)."""
    if len(set(verts)) != len(verts):
        return False, -1
    conflicts = 0
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            if adj[verts[i], verts[j]] != 0:
                conflicts += 1
    return conflicts == 0, conflicts


def verify_product_indep_set(a: np.ndarray, b: np.ndarray, pairs: list[tuple[int, int]]) -> tuple[bool, int]:
    """Exact conflict count in strong product A x B (no full matrix allocation)."""
    if len(set(pairs)) != len(pairs):
        return False, -1
    conflicts = 0
    for i in range(len(pairs)):
        u1, v1 = pairs[i]
        for j in range(i + 1, len(pairs)):
            u2, v2 = pairs[j]
            adj_or_eq_a = (u1 == u2) or (a[u1, u2] != 0)
            adj_or_eq_b = (v1 == v2) or (b[v1, v2] != 0)
            if adj_or_eq_a and adj_or_eq_b:
                conflicts += 1
    return conflicts == 0, conflicts


# ---------------------------------------------------------------------------
# Certified dual-solver weighted Lovasz theta SDP (primal + explicit dual)
# ---------------------------------------------------------------------------
def solve_theta_weighted_certified(
    adj: np.ndarray,
    weights: np.ndarray | None = None,
    *,
    cross_check_scs: bool = True,
) -> dict:
    """Solve weighted vartheta(G, w) via CLARABEL primal+dual and optional SCS check.

    Primal (handling form):
      min t  s.t.  M = [[t, sqrt(w)^T], [sqrt(w), B]] >> 0,
                   B_ii = 1, B_ij = 0 for non-edges (i != j, adj[i,j] == 0).
    Dual (TH form):
      max sum_i w_i * x_i  s.t.  [[1, x_sqrt^T], [x_sqrt, X]] >> 0,
                                 diag(X) = x, X_ij = 0 on edges (adj[i,j] == 1).
    Restricted to support w_i > 0 for degeneracy-free conditioning.
    """
    n_full = adj.shape[0]
    w_full = np.ones(n_full, dtype=float) if weights is None else np.asarray(weights, dtype=float)
    supp = np.flatnonzero(w_full > 0)
    if len(supp) == 0:
        return {"solver": "CLARABEL", "status": "optimal", "primal": 0.0, "dual": 0.0,
                "min_dual_eig": 0.0, "max_eq_residual": 0.0, "duality_gap": 0.0}
    a = adj[np.ix_(supp, supp)]
    w = w_full[supp]
    n = a.shape[0]
    sw = np.sqrt(w)

    # Primal SDP (t, B)
    B = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    top_row = cp.hstack([cp.reshape(t, (1, 1), order="C"), cp.reshape(sw, (1, n), order="C")])
    bot_block = cp.hstack([cp.reshape(sw, (n, 1), order="C"), B])
    M = cp.vstack([top_row, bot_block])
    cons_p = [M >> 0, cp.diag(B) == 1.0]
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if a[i, j] == 0]
    if non_edges:
        ii = [p[0] for p in non_edges]
        jj = [p[1] for p in non_edges]
        cons_p.append(B[ii, jj] == 0.0)
    prob_p = cp.Problem(cp.Minimize(t), cons_p)
    prob_p.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)

    # Explicit Dual SDP:
    #   <M, [[1, -y^T], [-y, X]]> = t - 2*sw^T y + Tr(X) >= 0.
    #   Set y = sw * z, diag(X) = w * z => t >= sum_i w_i * z_i.
    X = cp.Variable((n, n), symmetric=True)
    z = cp.Variable(n)
    y = cp.multiply(sw, z)
    s_top = cp.hstack([np.array([[1.0]]), cp.reshape(y, (1, n), order="C")])
    s_bot = cp.hstack([cp.reshape(y, (n, 1), order="C"), X])
    S = cp.vstack([s_top, s_bot])
    cons_d = [S >> 0, cp.diag(X) == cp.multiply(w, z)]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if a[i, j] != 0]
    if edges:
        ei = [p[0] for p in edges]
        ej = [p[1] for p in edges]
        cons_d.append(X[ei, ej] == 0.0)
    prob_d = cp.Problem(cp.Maximize(w @ z), cons_d)
    prob_d.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)

    # Compute true eigenvalues and equality residuals explicitly
    p_val = float(prob_p.value)
    d_val = float(prob_d.value)
    B_val = 0.5 * (B.value + B.value.T)
    X_val = 0.5 * (X.value + X.value.T)
    z_val = np.asarray(z.value, dtype=float)
    M_val = np.block([[np.array([[p_val]]), sw.reshape(1, n)], [sw.reshape(n, 1), B_val]])
    y_val = sw * z_val
    S_val = np.block([[np.array([[1.0]]), y_val.reshape(1, n)], [y_val.reshape(n, 1), X_val]])
    min_primal_eig = float(np.linalg.eigvalsh(M_val).min())
    min_dual_eig = float(np.linalg.eigvalsh(S_val).min())
    p_diag_res = float(np.max(np.abs(np.diag(B_val) - 1.0)))
    p_ne_res = max((abs(float(B_val[i, j])) for i, j in non_edges), default=0.0)
    d_diag_res = float(np.max(np.abs(np.diag(X_val) - w * z_val)))
    d_e_res = max((abs(float(X_val[i, j])) for i, j in edges), default=0.0)
    max_eq_res = max(p_diag_res, p_ne_res, d_diag_res, d_e_res)
    gap = abs(p_val - d_val)

    receipt = {
        "solver": "CLARABEL",
        "status": "optimal" if (prob_p.status == cp.OPTIMAL and prob_d.status == cp.OPTIMAL) else f"{prob_p.status}/{prob_d.status}",
        "primal": p_val,
        "dual": d_val,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": max_eq_res,
        "duality_gap": gap,
        "support_size": int(n),
    }

    if cross_check_scs:
        prob_scs = cp.Problem(cp.Minimize(t), cons_p)
        prob_scs.solve(solver=cp.SCS, eps=1e-9, max_iters=20000)
        scs_val = float(prob_scs.value)
        receipt["scs_primal"] = scs_val
        receipt["scs_status"] = str(prob_scs.status)
        receipt["clarabel_scs_diff"] = abs(p_val - scs_val)

    return receipt


def solve_s1_dual_certified(adj: np.ndarray) -> dict:
    """Solve max <J, B> s.t. B=B^T, ||B||_{S_1} <= 1, B|_E = 0 (unconstrained sign / no PSD)."""
    n = adj.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    # Equivalently min t s.t. -t*I << B << t*I is dual; primal nuclear norm:
    cons = [cp.normNuc(B) <= 1.0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j] != 0]
    if edges:
        ei = [p[0] for p in edges]
        ej = [p[1] for p in edges]
        cons.append(B[ei, ej] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)

    # Dual: min ||M||_op s.t. M = M^T, M_{ii}=1, M_{ij}=1 on non-edges
    M = cp.Variable((n, n), symmetric=True)
    lam = cp.Variable()
    cons_d = [lam * np.eye(n) - M >> 0, lam * np.eye(n) + M >> 0, cp.diag(M) == 1.0]
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j] == 0]
    if non_edges:
        ni = [p[0] for p in non_edges]
        nj = [p[1] for p in non_edges]
        cons_d.append(M[ni, nj] == 1.0)
    prob_d = cp.Problem(cp.Minimize(lam), cons_d)
    prob_d.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)

    M_val = 0.5 * (M.value + M.value.T)
    l_val = float(prob_d.value)
    min_eig = float(min(
        np.linalg.eigvalsh(l_val * np.eye(n) - M_val).min(),
        np.linalg.eigvalsh(l_val * np.eye(n) + M_val).min(),
    ))
    eq_res = max(
        float(np.max(np.abs(np.diag(M_val) - 1.0))),
        max((abs(float(M_val[i, j]) - 1.0) for i, j in non_edges), default=0.0),
    )
    return {
        "solver": "CLARABEL",
        "status": "optimal" if (prob.status == cp.OPTIMAL and prob_d.status == cp.OPTIMAL) else f"{prob.status}/{prob_d.status}",
        "primal": float(prob.value),
        "dual": l_val,
        "min_dual_eig": min_eig,
        "max_eq_residual": eq_res,
        "duality_gap": abs(float(prob.value) - l_val),
    }


def solve_alpha_milp(adj: np.ndarray) -> tuple[int, list[int]]:
    n = adj.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j] != 0]
    A = np.zeros((len(edges), n), dtype=float)
    for r, (i, j) in enumerate(edges):
        A[r, i] = 1.0
        A[r, j] = 1.0
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf, 1.0) if len(edges) else None,
    )
    assert res.status == 0, f"MILP failed: {res.message}"
    sol = [i for i in range(n) if res.x[i] > 0.5]
    ok, conf = verify_indep_set(adj, sol)
    assert ok and conf == 0
    return len(sol), sol


# ---------------------------------------------------------------------------
# Exact Fraction certification of rho = 2*cos(pi/7), vartheta(C7), vartheta(Cbar7)
# ---------------------------------------------------------------------------
def exact_c7_vartheta_interval(steps: int = 80) -> dict:
    """Certify rho in [lo, hi] for rho^3 - rho^2 - 2*rho + 1 = 0, rho = 2*cos(pi/7)."""
    def f(x: Fraction) -> Fraction:
        return x * x * x - x * x - 2 * x + 1

    # On [1.8, 1.81], f(1.8) = 5.832 - 3.24 - 3.6 + 1 = -0.008 < 0, f(1.81) > 0
    lo = Fraction(18, 10)
    hi = Fraction(181, 100)
    assert f(lo) < 0 < f(hi)
    for _ in range(steps):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    # vartheta(C7) = 7 * rho / (2 + rho) is strictly increasing for rho > 0
    th_lo = Fraction(7) * lo / (2 + lo)
    th_hi = Fraction(7) * hi / (2 + hi)
    # vartheta(Cbar7) = 7 / vartheta(C7) = (2 + rho) / rho is strictly decreasing
    thb_lo = (2 + hi) / hi
    thb_hi = (2 + lo) / lo
    # Check exact theorem: vartheta(C7)^2 > 21/2
    th_sq_minus_10p5_lo = th_lo * th_lo - Fraction(21, 2)
    assert th_sq_minus_10p5_lo > 0
    # Check POD1C exact exclusions at c_LB and c = 6137/20000
    c_pod1c = Fraction(6137, 20000)
    c_lb = Fraction(10**15, 3258840066218353)
    bstar_pod1c_lo = (7 * c_pod1c + 1) / (thb_hi + 1)
    bstar_lb_lo = (7 * c_lb + 1) / (thb_hi + 1)
    return {
        "rho_lo_float": float(lo),
        "rho_hi_float": float(hi),
        "rho_width": float(hi - lo),
        "vartheta_C7_lo": float(th_lo),
        "vartheta_C7_hi": float(th_hi),
        "vartheta_Cbar7_lo": float(thb_lo),
        "vartheta_Cbar7_hi": float(thb_hi),
        "vartheta_C7_sq_minus_21_2_lower_bound": float(th_sq_minus_10p5_lo),
        "exact_vartheta_C7_sq_gt_21_2": bool(th_sq_minus_10p5_lo > 0),
        "pod1c_c_6137_20000_times_vartheta_C7_lb": float(c_pod1c * th_lo),
        "pod1c_c_6137_20000_sep_hyperplane_lb": float(bstar_pod1c_lo),
        "c_LB_times_vartheta_C7_lb": float(c_lb * th_lo),
        "c_LB_sep_hyperplane_lb": float(bstar_lb_lo),
    }


# ---------------------------------------------------------------------------
# Part A: Pod 2 worker directory audit
# ---------------------------------------------------------------------------
def audit_pod2_directory() -> dict:
    entries = []
    manifest_files = []
    candidate_count = 0
    for child in sorted(POD_DIR.iterdir()):
        if not child.is_dir() or child.name == HERE.name:
            continue
        sub_path = child / "submission.json"
        has_manifest = (child / "manifest.json").is_file()
        if has_manifest:
            manifest_files.append(str(child / "manifest.json"))
        rec: dict = {"worker": child.name, "has_manifest": has_manifest, "has_submission": sub_path.is_file()}
        if sub_path.is_file():
            sub = json.loads(sub_path.read_text(encoding="utf-8"))
            rec["status"] = sub.get("status")
            rec["is_candidate"] = bool(sub.get("is_candidate"))
            rec["gate_passed"] = bool(sub.get("gate_passed"))
            if rec["is_candidate"]:
                candidate_count += 1
            cbc = sub.get("closed_bucket_check", {})
            rec["closest_buckets"] = cbc.get("closest_buckets", sub.get("closest_buckets"))
            sr = sub.get("solver_receipt")
            if isinstance(sr, dict):
                rec["reported_solver_receipt"] = {
                    "solver": sr.get("solver"),
                    "status": sr.get("status"),
                    "min_dual_eig": sr.get("min_dual_eig"),
                    "max_eq_residual": sr.get("max_eq_residual"),
                    "duality_gap": sr.get("duality_gap"),
                    "passes_v8_receipt_thresholds": (
                        str(sr.get("solver", "")).upper() == "CLARABEL"
                        and str(sr.get("status", "")).lower() == "optimal"
                        and isinstance(sr.get("min_dual_eig"), (int, float)) and sr["min_dual_eig"] >= -1e-9
                        and isinstance(sr.get("max_eq_residual"), (int, float)) and 0.0 <= sr["max_eq_residual"] <= 1e-8
                        and isinstance(sr.get("duality_gap"), (int, float)) and 0.0 <= sr["duality_gap"] <= 1e-7
                    ),
                }
        entries.append(rec)
    return {
        "num_sibling_workers": len(entries),
        "manifest_count": len(manifest_files),
        "manifest_files": manifest_files,
        "candidate_count": candidate_count,
        "workers": entries,
    }


# ---------------------------------------------------------------------------
# Part B: Live Gate v8 verification (Python 3.15, zero hardcoded tables)
# ---------------------------------------------------------------------------
BASELINE_EVALUATOR_CODE = r'''
import json
import math
import cvxpy as cp
import numpy as np

def _cycle(n):
    a = np.zeros((n, n), dtype=int)
    for i in range(n):
        a[i, (i + 1) % n] = a[(i + 1) % n, i] = 1
    return a

def _path(n):
    a = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        a[i, i + 1] = a[i + 1, i] = 1
    return a

def _comp(a):
    c = 1 - a
    np.fill_diagonal(c, 0)
    return c

def _prod(a, b):
    na, nb = a.shape[0], b.shape[0]
    out = np.kron(a + np.eye(na, dtype=int), b + np.eye(nb, dtype=int)) - np.eye(na * nb, dtype=int)
    return (out > 0).astype(int)

def _pet():
    a = np.zeros((10, 10), dtype=int)
    for i in range(5):
        a[i, (i + 1) % 5] = a[(i + 1) % 5, i] = 1
        a[i, i + 5] = a[i + 5, i] = 1
        a[i + 5, (i + 2) % 5 + 5] = a[(i + 2) % 5 + 5, i + 5] = 1
    return a

def _theta_clarabel(adj):
    n = adj.shape[0]
    if adj.sum() == 0:
        return float(n), 0.0, 0.0, 0.0, "optimal"
    # Fast exact DFT circulant reduction for vertex-transitive Z_n / Z_n x Z_n? Keep direct SDP for small graphs.
    B = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    ones = np.ones((1, n))
    M = cp.vstack([cp.hstack([cp.reshape(t, (1, 1), order="C"), ones]), cp.hstack([ones.T, B])])
    cons = [M >> 0, cp.diag(B) == 1.0]
    ne = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j] == 0]
    if ne:
        cons.append(B[[p[0] for p in ne], [p[1] for p in ne]] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    X = cp.Variable((n, n), symmetric=True)
    x = cp.diag(X)
    S = cp.vstack([cp.hstack([np.array([[1.0]]), cp.reshape(x, (1, n), order="C")]), cp.hstack([cp.reshape(x, (n, 1), order="C"), X])])
    cons_d = [S >> 0]
    ed = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j] != 0]
    if ed:
        cons_d.append(X[[p[0] for p in ed], [p[1] for p in ed]] == 0.0)
    prob_d = cp.Problem(cp.Maximize(cp.sum(x)), cons_d)
    prob_d.solve(solver=cp.CLARABEL)
    Xv = 0.5 * (X.value + X.value.T)
    xv = np.diag(Xv)
    Sv = np.block([[np.array([[1.0]]), xv.reshape(1, n)], [xv.reshape(n, 1), Xv]])
    Bv = 0.5 * (B.value + B.value.T)
    min_eig = float(np.linalg.eigvalsh(Sv).min())
    eq_res = max(
        float(np.max(np.abs(np.diag(Bv) - 1.0))),
        max((abs(float(Bv[i, j])) for i, j in ne), default=0.0),
        max((abs(float(Xv[i, j])) for i, j in ed), default=0.0),
    )
    gap = abs(float(prob.value) - float(prob_d.value))
    status = "optimal" if (prob.status == cp.OPTIMAL and prob_d.status == cp.OPTIMAL) else "nonoptimal"
    return float(prob.value), min_eig, eq_res, gap, status

def _theta_cayley_zn_zn(adj_a, adj_b):
    # Exact Z_na x Z_nb circulant LP for Lovasz theta:
    #   Primal: min t  s.t.  t - A_hat(p,q) >= 0, A(0,0)=1, A(u,v)=1 on non-edges, A(u,v) free on edges.
    #   Dual:   max sum X(u,v)  s.t.  X_hat(p,q) >= 0, X(0,0)=1, X(u,v)=0 on edges, X(u,v) free on non-edges.
    na, nb = adj_a.shape[0], adj_b.shape[0]
    prod = _prod(adj_a, adj_b)
    g0 = prod[0].reshape(na, nb)
    edges, ne_pairs = [], []
    seen_e, seen_ne = set(), set()
    for i in range(na):
        for j in range(nb):
            if i == 0 and j == 0:
                continue
            neg = ((-i) % na, (-j) % nb)
            key = min((i, j), neg)
            mult = 1.0 if (i, j) == neg else 2.0
            if g0[i, j] != 0:
                if key not in seen_e:
                    seen_e.add(key)
                    edges.append((i, j, mult))
            else:
                if key not in seen_ne:
                    seen_ne.add(key)
                    ne_pairs.append((i, j, mult))
    freqs = []
    seen_f = set()
    for p in range(na):
        for q in range(nb):
            key = min((p, q), ((-p) % na, (-q) % nb))
            if key not in seen_f:
                seen_f.add(key)
                freqs.append((p, q))
    c_vars = cp.Variable(len(edges))
    t = cp.Variable()
    cons = []
    for p, q in freqs:
        base = 1.0 + sum(mult * math.cos(2.0 * math.pi * (p * u / na + q * v / nb)) for u, v, mult in ne_pairs)
        expr = base
        for idx, (u, v, mult) in enumerate(edges):
            expr = expr + mult * c_vars[idx] * math.cos(2.0 * math.pi * (p * u / na + q * v / nb))
        cons.append(t >= expr)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    xv = cp.Variable(len(ne_pairs))
    dcons = []
    for p, q in freqs:
        expr = 1.0
        for idx, (u, v, mult) in enumerate(ne_pairs):
            expr = expr + mult * xv[idx] * math.cos(2.0 * math.pi * (p * u / na + q * v / nb))
        dcons.append(expr >= 0.0)
    obj_d = 1.0 + sum(mult * xv[idx] for idx, (_, _, mult) in enumerate(ne_pairs))
    probd = cp.Problem(cp.Maximize(obj_d), dcons)
    probd.solve(solver=cp.CLARABEL)
    min_eig = 0.0
    for p, q in freqs:
        val_p = 1.0 + sum(mult * math.cos(2.0 * math.pi * (p * u / na + q * v / nb)) for u, v, mult in ne_pairs)
        for idx, (u, v, mult) in enumerate(edges):
            val_p += mult * float(c_vars.value[idx]) * math.cos(2.0 * math.pi * (p * u / na + q * v / nb))
        val_d = 1.0
        for idx, (u, v, mult) in enumerate(ne_pairs):
            val_d += mult * float(xv.value[idx]) * math.cos(2.0 * math.pi * (p * u / na + q * v / nb))
        min_eig = min(min_eig, float(t.value) - val_p, val_d)
    gap = abs(float(prob.value) - float(probd.value))
    st = "optimal" if (prob.status == cp.OPTIMAL and probd.status == cp.OPTIMAL) else "nonoptimal"
    return float(prob.value), min_eig, 0.0, gap, st

def main():
    c5, c7, c9, c13, pet = _cycle(5), _cycle(7), _cycle(9), _cycle(13), _pet()
    cb7, cb9, petb = _comp(c7), _comp(c9), _comp(pet)
    graphs = {
        "K_2": np.array([[0, 1], [1, 0]], dtype=int),
        "Kbar_2": np.zeros((2, 2), dtype=int),
        "Kbar_3": np.zeros((3, 3), dtype=int),
        "Kbar_4": np.zeros((4, 4), dtype=int),
        "P3": _path(3),
        "C4": _cycle(4),
        "P6": _path(6),
        "C9": c9,
        "Cbar9": cb9,
        "C13": c13,
        "Pet": pet,
        "Petbar": petb,
        "C5": c5,
        "C7": c7,
        "Cbar7": cb7,
    }
    values = {}
    worst_eig, worst_res, worst_gap = 1e9, 0.0, 0.0
    all_opt = True
    for name, adj in graphs.items():
        val, me, er, gp, st = _theta_clarabel(adj)
        values[name] = val
        worst_eig = min(worst_eig, me)
        worst_res = max(worst_res, er)
        worst_gap = max(worst_gap, gp)
        if st != "optimal":
            all_opt = False
    for name, (a, b) in (
        ("C5_sq", (c5, c5)),
        ("C7_sq", (c7, c7)),
        ("C9_sq", (c9, c9)),
        ("C7_x_Cbar7", (c7, cb7)),
    ):
        val, me, er, gp, st = _theta_cayley_zn_zn(a, b)
        values[name] = val
        worst_eig = min(worst_eig, me)
        worst_res = max(worst_res, er)
        worst_gap = max(worst_gap, gp)
        if st != "optimal":
            all_opt = False
    out = {
        "candidate_id": "R2-P2-W15-LOVASZ-THETA-BASELINE",
        "species": "species2",
        "values": values,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": "optimal" if all_opt else "nonoptimal",
            "min_dual_eig": worst_eig,
            "max_eq_residual": worst_res,
            "duality_gap": worst_gap,
        },
    }
    print(json.dumps(out))

if __name__ == "__main__":
    main()
'''


def run_live_gate_v8_suite() -> dict:
    selftest_proc = subprocess.run(
        [PYTHON315, "-B", "-W", "error", str(GATE_SCRIPT), "--selftest"],
        capture_output=True, text=True, check=False,
    )
    selftest_lines = [ln for ln in selftest_proc.stdout.splitlines() if ln.strip()]
    results = {
        "gate_selftest_exit": selftest_proc.returncode,
        "gate_selftest_summary": selftest_lines[-1] if selftest_lines else "",
    }

    base_manifest = {
        "candidate_id": "R2-P2-W15-LOVASZ-THETA-BASELINE",
        "species": "species2",
        "claim": "Independent live CLARABEL Lovasz-theta baseline for Gate v8 verification (expected to pass AST, receipt, and Gates 0-2, and fail Gate 3).",
        "definitions": "Exact primal/dual Lovasz theta SDP on all 19 Gate v8 graphs solved via CLARABEL with zero hardcoded lookup tables.",
        "source": {"pod": "pod2_vrana", "agent": "r2_p2_w15"},
        "uses_sdp": True,
        "script": "evaluate.py",
        "novelty": {
            "closest_buckets": [3, 29, 37],
            "why_not_any_closed_bucket": "Negative calibration baseline only (Lovasz theta itself, Bucket 3); verifies Gate v8 AST, CLARABEL receipt, and Gate 3 rejection end-to-end.",
            "prior_art_queries": ["Lovasz theta", "Gate v8 CLARABEL receipt"],
        },
    }

    def _run_case(code: str, manifest: dict) -> dict:
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            (d / "evaluate.py").write_text(code, encoding="utf-8")
            (d / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
            out_json = d / "gate_result.json"
            env = dict(os.environ)
            env["CUDA_VISIBLE_DEVICES"] = ""
            env["PYTHONDONTWRITEBYTECODE"] = "1"
            proc = subprocess.run(
                [PYTHON315, "-B", str(GATE_SCRIPT), "--manifest", str(d / "manifest.json"), "--json-out", str(out_json)],
                capture_output=True, text=True, env=env, check=False,
            )
            data = json.loads(out_json.read_text(encoding="utf-8"))
            return {
                "exit_code": proc.returncode,
                "passed": data.get("passed"),
                "failed_checks": data.get("failed_checks"),
                "ast_audit": data.get("ast_audit"),
                "runtime_seconds": data.get("run", {}).get("runtime_seconds"),
                "stderr_tail": (data.get("run", {}).get("stderr") or "")[-400:],
                "solver_receipt": (data.get("raw_output") or {}).get("solver_receipt"),
                "values": (data.get("raw_output") or {}).get("values"),
            }

    results["live_clarabel_theta_baseline"] = _run_case(BASELINE_EVALUATOR_CODE, base_manifest)

    # Negative control 1: hardcoded dict table
    hardcoded_code = (
        "import json\n"
        "def run():\n"
        "    return {'K_2': 1.0, 'Kbar_2': 2.0, 'Kbar_3': 3.0, 'Kbar_4': 4.0, 'P3': 2.0, 'C4': 2.0, 'P6': 3.0, 'C5': 2.2360679775, 'C7': 3.30}\n"
        "print(json.dumps({'species': 'species2', 'values': run()}))\n"
    )
    m_hc = dict(base_manifest, candidate_id="NEG-CTRL-HARDCODED", uses_sdp=False)
    res_hc = _run_case(hardcoded_code, m_hc)
    res_hc.pop("values", None)
    results["neg_ctrl_hardcoded_table"] = res_hc

    # Negative control 2: imports cvxpy, missing solver_receipt
    no_rec_code = "import json, cvxpy\nvals = {k: 1.0 for k in ['K_2']}\nprint(json.dumps({'species': 'species2', 'values': vals}))\n"
    m_nr = dict(base_manifest, candidate_id="NEG-CTRL-MISSING-RECEIPT", uses_sdp=True)
    res_nr = _run_case(no_rec_code, m_nr)
    res_nr.pop("values", None)
    results["neg_ctrl_missing_receipt"] = res_nr

    # Negative control 3: solver='SCS' receipt
    scs_code = (
        "import json, cvxpy\n"
        "vals = {k: 1.0 for k in ['K_2']}\n"
        "print(json.dumps({'species': 'species2', 'values': vals, 'solver_receipt': {'solver': 'SCS', 'status': 'optimal', 'min_dual_eig': 0.0, 'max_eq_residual': 0.0, 'duality_gap': 0.0}}))\n"
    )
    m_scs = dict(base_manifest, candidate_id="NEG-CTRL-SCS-RECEIPT", uses_sdp=True)
    res_scs = _run_case(scs_code, m_scs)
    res_scs.pop("values", None)
    results["neg_ctrl_scs_receipt"] = res_scs

    return results


# ---------------------------------------------------------------------------
# Part C1: Reconcile Paley(17) discrepancy + Petbar exact 1+sqrt(5) proof
# ---------------------------------------------------------------------------
def has_induced_subgraph(g: np.ndarray, target: np.ndarray) -> list[int] | None:
    ng, nt = g.shape[0], target.shape[0]
    chosen: list[int] = []
    used = [False] * ng

    def bt(k: int) -> bool:
        if k == nt:
            return True
        for v in range(ng):
            if used[v]:
                continue
            ok = True
            for j in range(k):
                if g[v, chosen[j]] != target[k, j]:
                    ok = False
                    break
            if ok:
                used[v] = True
                chosen.append(v)
                if bt(k + 1):
                    return True
                chosen.pop()
                used[v] = False
        return False

    return list(chosen) if bt(0) else None


def verify_paley17_and_petbar() -> dict:
    c7 = adj_cycle(7)
    cb7 = adj_complement(c7)
    p17 = adj_paley(17)
    p17b = adj_complement(p17)
    pet = adj_petersen()
    petb = adj_complement(pet)

    # Check self-complementarity x -> 3x mod 17
    sc_map = [(3 * x) % 17 for x in range(17)]
    self_comp_ok = all(
        p17[i, j] == p17b[sc_map[i], sc_map[j]] for i in range(17) for j in range(17) if i != j
    )

    # Exhaustive check for induced C_7 and Cbar_7 in Paley(17)
    ind_c7 = has_induced_subgraph(p17, c7)
    ind_cb7 = has_induced_subgraph(p17, cb7)

    # Verify all cited C_7 x Paley(17) independent sets (+ w07's p17b C5+pendant 7-set)
    w01_7 = [(0, 6), (2, 6), (0, 0), (2, 1), (4, 10), (4, 4), (4, 7)]
    w07_f = [0, 10, 13, 8, 14, 0, 12]
    sets_to_check = {
        "w01_c5_pendant_7set_as_written": w01_7,
        "w07_c5_pendant_7set_p17b": [(i, w07_f[i]) for i in range(7)],
        "w04_I1_8set": [(0, 0), (1, 3), (2, 8), (2, 13), (3, 1), (4, 4), (5, 16), (6, 5)],
        "w10_I10_10set": [(0, 5), (1, 0), (1, 11), (2, 6), (3, 1), (3, 13), (4, 7), (5, 4), (5, 10), (6, 15)],
    }
    set_results = {}
    for label, pairs in sets_to_check.items():
        ok, conflicts = verify_product_indep_set(c7, p17, pairs)
        mult = np.zeros(17, dtype=int)
        fibers = [0] * 7
        for u, v in pairs:
            mult[v] += 1
            fibers[u] += 1
        rec = solve_theta_weighted_certified(p17b, mult, cross_check_scs=True)
        supp = sorted(int(v) for v in np.flatnonzero(mult > 0))
        sub_edges = int(p17b[np.ix_(supp, supp)].sum() // 2)
        # If max(mult) == 1, check direct co-homomorphism comp(Paley17)[supp] <= C_7 via pi_1
        pi_cohom_ok = None
        if int(mult.max()) == 1:
            v_to_u = {v: u for u, v in pairs}
            mapping = [v_to_u[v] for v in supp]
            pi_cohom_ok = verify_cohom(p17b[np.ix_(supp, supp)], c7, mapping)
        set_results[label] = {
            "size": len(pairs),
            "is_valid_indep_set": ok,
            "conflicts": conflicts,
            "support": supp,
            "num_edges_in_paley17bar_sub": sub_edges,
            "fibers_on_C7": fibers,
            "max_multiplicity": int(mult.max()),
            "pi1_cohom_to_C7_verified": pi_cohom_ok,
            "sdp_receipt": rec,
            "beats_theta_LB": bool(rec["primal"] > THETA_LB + 1e-6),
            "margin_vs_theta_LB": rec["primal"] - THETA_LB,
            "gap_below_vartheta_C7": VARTHETA_C7 - rec["primal"],
        }

    # Also explicitly compute vartheta(Paley(17), mult_w01) to document the complement-flip audit catch
    mult_w01 = np.zeros(17, dtype=int)
    for _, v in w01_7:
        mult_w01[v] += 1
    w01_on_p17 = solve_theta_weighted_certified(p17, mult_w01, cross_check_scs=True)

    # Check if w04's S_8 is an induced subgraph of w10's S_10 under Aut(Paley(17)) = {x -> a*x + b : a in QR}
    qr = {(k * k) % 17 for k in range(1, 17)}
    s8 = set(set_results["w04_I1_8set"]["support"])
    s10 = set(set_results["w10_I10_10set"]["support"])
    # Check vertex-criticality of H_8 = comp(Paley(17))[s8]
    h8_deletions = {}
    for drop in sorted(s8):
        sub = [v for v in sorted(s8) if v != drop]
        r_del = solve_theta_weighted_certified(p17b[np.ix_(sub, sub)], cross_check_scs=False)
        h8_deletions[str(drop)] = round(r_del["primal"], 10)
    s8_in_s10_maps = []
    for a in sorted(qr):
        for b in range(17):
            img = {(a * x + b) % 17 for x in s8}
            if img.issubset(s10):
                s8_in_s10_maps.append({"a": a, "b": b, "image": sorted(img)})
    # Also check via anti-automorphism (x -> a*x + b with a not in QR wouldn't preserve edges; skip)

    # Scaling boundary for H_10 pinch
    th_h10 = set_results["w10_I10_10set"]["sdp_receipt"]["primal"]
    scaling = {}
    for lbl, phi in (("vartheta_C7", VARTHETA_C7), ("3.30", 3.30), ("3.29", 3.29), ("Theta_LB", THETA_LB)):
        c = 1.0 / phi
        prod = c * th_h10
        scaling[lbl] = {
            "phi_C7": phi,
            "c_C7": c,
            "c_times_th_H10": prod,
            "TH_Paley17bar_feasible": bool(prod <= 1.0 + 1e-12),
            "max_scale_s": 1.0 / prod,
            "min_shrink_pct": max(0.0, (1.0 - 1.0 / prod) * 100.0),
        }

    # Verify Petbar exact 1+sqrt(5) pinch & rank-3 Lovasz umbrella
    h_pet = [5, 7, 9, 4, 9, 6, 8]
    pet_cohom_ok = verify_cohom(cb7, petb, h_pet)
    pet_pairs = [(i, h_pet[i]) for i in range(7)]
    pet_is_ok, pet_conf = verify_product_indep_set(c7, petb, pet_pairs)
    mult_pet = np.zeros(10, dtype=int)
    for _, v in pet_pairs:
        mult_pet[v] += 1
    pet_rec = solve_theta_weighted_certified(pet, mult_pet, cross_check_scs=True)
    # Exact rank-3 umbrella verification on C5 = [5,7,9,6,8] + pendant 4 attached to 9
    c_val = math.pow(5.0, -0.25)
    cos_t = math.sqrt((1.0 - c_val * c_val) / 2.0)  #Wait: for C5, alpha = 2*pi/5, cos(alpha) = (sqrt(5)-1)/4
    # Standard C5 Lovasz umbrella: handle h=(0,0,1), u_k = (sin(th)*cos(2pi*k/5), sin(th)*sin(2pi*k/5), cos(th))
    # Condition u_k . u_{k+2} = 0 => sin^2(th)*cos(4pi/5) + cos^2(th) = 0
    # => cos^2(th) = -cos(4pi/5) / (1 - cos(4pi/5)) = (sqrt(5)-1)/(sqrt(5)+3) = 1/sqrt(5)??
    # Check: -cos(4pi/5) = (1+sqrt(5))/4, 1 - cos(4pi/5) = (5+sqrt(5))/4 => ratio = (1+sqrt(5))/(5+sqrt(5)) = 1/sqrt(5)! EXACT!
    cos_th = math.pow(5.0, -0.25)
    sin_th = math.sqrt(1.0 - cos_th * cos_th)
    c5_order = [5, 7, 9, 6, 8]
    u = np.zeros((6, 3), dtype=float)
    for idx in range(5):
        ang = 2.0 * math.pi * idx / 5.0
        u[idx] = [sin_th * math.cos(ang), sin_th * math.sin(ang), cos_th]
    # Pendant vertex 4 (index 5) adjacent only to vertex 9 (index 2) in Pet:
    # We need u_4 . h = sqrt(1 - 1/sqrt(5)), u_4 . u_9 = 0, ||u_4|| = 1
    u9 = u[2]
    e_h = np.array([0.0, 0.0, 1.0])
    proj_coeff = cos_th
    # u_4 in span(e_h, u_9): alpha*e_h + beta*u_9 with alpha = b_4^{1/2}? Wait: want u_4 . u_9 = 0 and u_4 . e_h maximized!
    v_perp = e_h - np.dot(e_h, u9) * u9
    u[5] = v_perp / np.linalg.norm(v_perp)
    b_vals = (u @ e_h) ** 2
    max_norm_err = float(np.max(np.abs(np.linalg.norm(u, axis=1) - 1.0)))
    # Non-edges in Pet[{5,7,9,6,8,4}] (C5 edges are non-edges of Petbar; in Pet, 5-7-9-6-8-5 and 4-9 are edges)
    # So orthogonal pairs in TH(Pet) are non-edges of Pet! Wait: in TH(G), u_i . u_j = 0 on NON-edges of G,
    # and in TH(Pet) = {b : b_i = (h.u_i)^2, u_i orth rep of Petbar}, u_i . u_j = 0 on EDGES of Pet!
    pet_edges_sub = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (2, 5)]
    max_orth_err = max(abs(float(np.dot(u[i], u[j]))) for i, j in pet_edges_sub)
    exact_1_plus_sqrt5 = 1.0 + SQRT5
    b_dot_m = float(np.sum(b_vals[:5]) + b_vals[2] + b_vals[5])

    return {
        "paley17_self_complementary_via_x3": self_comp_ok,
        "paley17_has_induced_C7": ind_c7 is not None,
        "paley17_has_induced_Cbar7": ind_cb7 is not None,
        "independent_sets_C7_x_Paley17": set_results,
        "w01_as_written_on_Paley17_not_comp": w01_on_p17,
        "s8_embedded_in_s10_under_Aut_Paley17_count": len(s8_in_s10_maps),
        "s8_embedded_in_s10_sample": s8_in_s10_maps[:2],
        "h8_vertex_deletions_vartheta": h8_deletions,
        "h8_is_vertex_critical": bool(all(val < 3.24 for val in h8_deletions.values())),
        "corridor_eliminated_fraction_if_TH_Paley17bar": (th_h10 - THETA_LB) / (VARTHETA_C7 - THETA_LB),
        "scaling_boundary_H10": scaling,
        "petbar_runner_up": {
            "h_Cbar7_le_Petbar": h_pet,
            "cohom_verified": pet_cohom_ok,
            "is_valid_indep_set": pet_is_ok,
            "conflicts": pet_conf,
            "sdp_receipt": pet_rec,
            "rank3_umbrella": {
                "b_5_to_9": float(b_vals[0]),
                "b_4": float(b_vals[5]),
                "dot_m_star": b_dot_m,
                "abs_err_vs_1_plus_sqrt5": abs(b_dot_m - exact_1_plus_sqrt5),
                "max_norm_err": max_norm_err,
                "max_orth_err": max_orth_err,
            },
        },
        "reconciliation_note": (
            "AUDIT CATCH: (1) r2_p2_w01's printed 7-set [(0,6),(2,6),(0,0),(2,1),(4,10),(4,4),(4,7)] "
            "is 0-conflict in C_7 x Paley(17), but puts C_5+pendant in Paley(17) (6 edges) instead of "
            "comp(Paley(17)) (9 edges), so vartheta(comp(Paley(17)), m) = 3.000000 (not 1+sqrt(5)), "
            "while vartheta(Paley(17), m) = 1+sqrt(5). By contrast, r2_p2_w07's 7-set f=[0,10,13,8,14,0,12] "
            "is 0-conflict in C_7 x Paley(17) AND achieves vartheta(comp(Paley(17)), m) = 1+sqrt(5) = 3.236068. "
            "(2) Crucially, r2_p2_w01/w02/w07 checked only 7-vertex C_5+pendant pullbacks, whereas "
            "r2_p2_w04 (size-8 I_1) and r2_p2_w10 (size-10 I_10) found non-diagonal independent sets "
            "in C_7 x Paley(17) projecting to H_10 <= C_7 with fiber sizes [1,2,1,2,1,2,1] and "
            "unweighted vartheta(H_10) = 3.30169434 > Theta_LB(C_7) = 3.25884007. "
            "Global Theta(C_7) corridor is unchanged (C(Paley(17)) need not contain TH(comp(Paley(17))))."
        ),
    }


# ---------------------------------------------------------------------------
# Part C2: Exact minimal counterexamples for all rejected families
# ---------------------------------------------------------------------------
def verify_all_counterexamples() -> dict:
    c5, c7, c9, pet = adj_cycle(5), adj_cycle(7), adj_cycle(9), adj_petersen()
    cb7, cb9, petb = adj_complement(c7), adj_complement(c9), adj_complement(pet)
    p3, c4, p6 = adj_path(3), adj_cycle(4), adj_path(6)
    k2, kb2, kb3, kb4 = adj_complete(2), adj_empty(2), adj_empty(3), adj_empty(4)

    # 1. Gate v8 co-homomorphism chain
    cohom_specs = {
        "P3_le_Kbar2": (p3, kb2, [0, 0, 1]),
        "C4_le_Kbar2": (c4, kb2, [0, 0, 1, 1]),
        "P6_le_Kbar3": (p6, kb3, [0, 0, 1, 1, 2, 2]),
        "Kbar3_le_P6": (kb3, p6, [0, 2, 4]),
        "P6_le_C7": (p6, c7, [0, 0, 2, 2, 4, 4]),
        "K2_le_Cbar9": (k2, cb9, [0, 1]),
        "Cbar9_le_Cbar7": (cb9, cb7, [0, 1, 2, 3, 4, 5, 6, 5, 6]),
        "Cbar7_le_C5": (cb7, c5, [0, 2, 4, 1, 4, 1, 3]),
        "C5_le_C7": (c5, c7, [0, 1, 2, 3, 4]),
        "C7_le_C9": (c7, c9, [0, 1, 2, 3, 4, 5, 6]),
        "C7_le_Pet": (c7, pet, [0, 0, 2, 2, 8, 6, 9]),
    }
    cohom_ok = {k: verify_cohom(g, h, m) for k, (g, h, m) in cohom_specs.items()}
    assert all(cohom_ok.values()), f"Co-hom failed: {cohom_ok}"

    # 2. Exact Q(rho) certification + New Exclusion 1 (POD1C Cbar_7 sqcup K_1)
    qrho = exact_c7_vartheta_interval(80)
    cb7_u_k1 = adj_disjoint_union(cb7, adj_empty(1))
    i10_pod1c = [(i, i) for i in range(7)] + [(0, 7), (2, 7), (4, 7)]
    pod1c_ok, pod1c_conf = verify_product_indep_set(c7, cb7_u_k1, i10_pod1c)
    cb7_u_k1_sdp = solve_theta_weighted_certified(cb7_u_k1, cross_check_scs=True)

    # 3. Exact P2-W22-MS-QUAD-47 refutation on P_6 (all 63 non-empty supports)
    # M = I + (4/7) A_{P6}
    m_p6 = np.eye(6, dtype=object)
    for i in range(6):
        for j in range(6):
            if i == j:
                m_p6[i, j] = Fraction(1)
            elif p6[i, j] != 0:
                m_p6[i, j] = Fraction(4, 7)
            else:
                m_p6[i, j] = Fraction(0)
    x_w22 = [Fraction(v, 201) for v in (61, 0, 49, 21, 21, 49)]
    y_w22 = [sum(m_p6[i, j] * x_w22[j] for j in range(6)) for i in range(6)]
    q_w22 = sum(x_w22[i] * y_w22[i] for i in range(6))
    assert q_w22 == Fraction(61, 201)
    assert all(y_w22[i] == Fraction(61, 201) for i in (0, 2, 3, 4, 5))
    assert y_w22[1] == Fraction(440, 1407) > Fraction(61, 201)
    p2_w22_check = {
        "formula": "M_G = I + (4/7) A_G; phi(G) = 1 / min_{x in Delta} x^T M_G x",
        "witness_x": [str(v) for v in x_w22],
        "Mx": [str(v) for v in y_w22],
        "q_P6_exact": str(q_w22),
        "phi_P6_exact": str(Fraction(1) / q_w22),
        "phi_P6_float": float(Fraction(1) / q_w22),
        "excess_over_3_exact": str(Fraction(1) / q_w22 - 3),
        "dual_slack_v1_exact": str(y_w22[1] - q_w22),
        "kkt_verified_exact": True,
    }

    # 4. w01/w02/w09: Exact Fraction 16x30 polar check on C_7 x Cbar_7 + a_sum C_7^2 cutoff + v0 exit
    stab_c7_polar_verts = (
        [tuple(Fraction(0) for _ in range(7))]
        + [tuple(Fraction(1 if j == i else 0) for j in range(7)) for i in range(7)]
        + [tuple(Fraction(1 if j in (i, (i + 1) % 7) else 0) for j in range(7)) for i in range(7)]
        + [tuple(Fraction(1, 3) for _ in range(7))]
    )
    qstab_c7_verts = (
        [tuple(Fraction(0) for _ in range(7))]
        + [tuple(Fraction(1 if j == i else 0) for j in range(7)) for i in range(7)]
        + [tuple(Fraction(1 if j in (i, (i + d) % 7) else 0) for j in range(7)) for i in range(7) for d in (2, 3)]
        + [tuple(Fraction(1 if j in (i, (i + 2) % 7, (i + 4) % 7) else 0) for j in range(7)) for i in range(7)]
        + [tuple(Fraction(1, 2) for _ in range(7))]
    )
    assert len(stab_c7_polar_verts) == 16 and len(qstab_c7_verts) == 30
    # Verify extreme point feasibility
    for b in stab_c7_polar_verts:
        for i in range(7):
            assert b[i] + b[(i + 2) % 7] + b[(i + 4) % 7] <= 1
    for w in qstab_c7_verts:
        for i in range(7):
            assert w[i] + w[(i + 1) % 7] <= 1
    # Check Delta_0 violates 1 at ((1/3)*1_7, (1/2)*1_7)
    delta_dot = sum(stab_c7_polar_verts[-1][i] * qstab_c7_verts[-1][i] for i in range(7))
    assert delta_dot == Fraction(7, 6)
    # Check w01 C_7^2 10-set independence
    w01_c7sq_10 = [(0, 2), (1, 0), (1, 5), (2, 3), (3, 0), (4, 3), (4, 5), (5, 1), (6, 4), (6, 6)]
    w01_c7sq_ok, w01_c7sq_conf = verify_product_indep_set(c7, c7, w01_c7sq_10)
    # Check v0(Theta_LB) exits TH(C_7)
    s_lb = THETA_LB
    v0_lb = np.array([(s_lb - 3.0) + ((7.0 - 2.0 * s_lb) if i in (0, 2, 4) else 0.0) for i in range(7)])
    v0_sdp = solve_theta_weighted_certified(cb7, v0_lb, cross_check_scs=True)

    # 5. w03: S_1-dual breakdown at Cbar_9 and C_5^2
    s1_cb9 = solve_s1_dual_certified(cb9)
    s1_c5sq = solve_s1_dual_certified(adj_strong_product(c5, c5))
    c5sq_pred = 25.0 * (math.cos(math.pi / 5.0) - 0.5)
    # Pure-DC orthogonality for C_n x Cbar_n: S1 = {0, (n-1)/2, (n+1)/2}, S2 = Z_n \ {(n-1)/2, (n+1)/2}
    pure_dc = {}
    for n in (5, 7, 9):
        s1 = {0, (n - 1) // 2, (n + 1) // 2}
        s2 = set(range(n)) - {(n - 1) // 2, (n + 1) // 2}
        inter = sorted(s1 & {(-x) % n for x in s2})
        assert inter == [0]
        pure_dc[f"n={n}"] = {"S1_cap_neg_S2": inter, "norm_sq": f"1/{n}"}

    # 6. w05: Exact minimal counterexamples for asymmetric bilinear regimes
    theta_r = 0.3
    R = np.array([[math.cos(theta_r), -math.sin(theta_r)], [math.sin(theta_r), math.cos(theta_r)]])
    u1_2b, v1_2b = np.array([1.0, 0.0]), np.array([1.0, 0.0])
    u2_2b, v2_2b = np.array([0.0, 1.0]), np.array([0.0, 1.0])
    # Better: pick unit v_i maximizing u_i^T R v_i: u1=(1,0), u2=(0,1) -> v1=(cos,sin)? Check u1.v2=0, u2.v1=0:
    # u1=(1,0), v1=(1,0) gives cos(0.3)=0.955336, sum = 1.910673!
    b2b = [float(u1_2b @ R @ v1_2b), float(u2_2b @ R @ v2_2b)]
    # Regime 2c: rank-1 nilpotent M = a c^T, a perp c
    a_2c = np.array([1.0, 1.0]) / math.sqrt(2.0)
    c_2c = np.array([1.0, -1.0]) / math.sqrt(2.0)
    M_2c = np.outer(a_2c, c_2c)
    u1_2c = np.array([1.0, 0.0])
    v1_2c = np.array([1.0, -1.0]) / math.sqrt(2.0)
    u2_2c = np.array([-1.0, -1.0]) / math.sqrt(2.0)
    v2_2c = np.array([0.0, 1.0])
    assert abs(float(u1_2c @ v2_2c)) < 1e-15 and abs(float(u2_2c @ v1_2c)) < 1e-15
    b2c = [float(u1_2c @ M_2c @ v1_2c), float(u2_2c @ M_2c @ v2_2c)]
    # Regime 2d: J_2 on Kbar_1, kappa = 1.5
    kappa = 1.5
    # Regime 2e: Omega x Omega
    omega = np.array([[0.0, 1.0], [-1.0, 0.0]])
    om_om = np.kron(omega, omega)
    # Spectral radius rho(A) on P_3
    A_p3 = np.array([[1.0, 1.0, 1.0], [-1.0, 1.0, 0.0], [1.0, 0.0, 1.0]])
    eigs_p3 = np.linalg.eigvals(A_p3)
    w05_check = {
        "regime_2b_R03_Kbar2_sum": sum(b2b),
        "regime_2b_R03_op_norm": float(np.linalg.norm(R, 2)),
        "regime_2c_nilpotent_Kbar2_sum": sum(b2c),
        "regime_2c_matches_sqrt2": abs(sum(b2c) - math.sqrt(2.0)) < 1e-14,
        "regime_2d_jordan_Kbar1_kappa1p5": math.sqrt(kappa * kappa - 1.0),
        "regime_2e_omega_kron_omega_sym_err": float(np.max(np.abs(om_om - om_om.T))),
        "regime_2e_omega_kron_omega_eigs": sorted(float(x) for x in np.linalg.eigvalsh(om_om)),
        "rho_A_P3_spectral_radius": float(np.max(np.abs(eigs_p3))),
        "rho_A_P3_lt_alpha_2": bool(float(np.max(np.abs(eigs_p3))) < 2.0 - 1e-9),
    }

    # 7. w06: Independent check of Universal Positive-Map Factorization Theorem on k=2 PPT*
    D_k2 = np.array([[1.3, 0.25], [0.25, 0.9]])
    W_k2 = np.array([[1.1, -0.3], [-0.3, 0.8]])
    ev, ec = np.linalg.eigh(W_k2)
    W_sqrt = ec @ np.diag(np.sqrt(ev)) @ ec.T

    def _solve_ppt_star(adj: np.ndarray) -> tuple[float, float, str]:
        n = adj.shape[0]
        k = 2
        dim = (n + 1) * k
        P = cp.Variable((dim, dim), symmetric=True)
        Q = cp.Variable((dim, dim), symmetric=True)
        # Partial transpose on second (k=2) tensor factor: swap (0,1) <-> (1,0) inside every 2x2 block
        rows = []
        for bi in range(n + 1):
            r_list = []
            for bj in range(n + 1):
                blk = Q[bi * k:(bi + 1) * k, bj * k:(bj + 1) * k]
                r_list.append(blk.T)
            rows.append(r_list)
        Q_pt = cp.bmat(rows)
        M0 = P + Q_pt
        t = cp.Variable()
        cons = [P >> 0, Q >> 0, M0[0:k, 0:k] == t * np.eye(k)]
        for i in range(n):
            cons.append(M0[0:k, (i + 1) * k:(i + 2) * k] == W_sqrt)
            cons.append(M0[(i + 1) * k:(i + 2) * k, (i + 1) * k:(i + 2) * k] == D_k2)
        for i in range(n):
            for j in range(i + 1, n):
                if adj[i, j] == 0:
                    cons.append(M0[(i + 1) * k:(i + 2) * k, (j + 1) * k:(j + 2) * k] == 0.0)
        prob = cp.Problem(cp.Minimize(t), cons)
        prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
        m0_val = 0.5 * (M0.value + M0.value.T)
        return float(prob.value), float(np.linalg.eigvalsh(m0_val).min()), str(prob.status)

    c_k1, m0_k1, st_k1 = _solve_ppt_star(np.zeros((1, 1), dtype=int))
    w06_rows = {"K_1": {"val": c_k1, "theta": 1.0, "ratio_to_cK1": 1.0, "min_eig_M0": m0_k1, "status": st_k1}}
    for lbl, adj, th in (("C5", c5, SQRT5), ("C7", c7, VARTHETA_C7), ("Cbar7", cb7, VARTHETA_CBAR7)):
        v, me, st = _solve_ppt_star(adj)
        w06_rows[lbl] = {"val": v, "theta": th, "ratio_to_cK1": v / th / c_k1, "min_eig_M0": me, "status": st}

    # 8. w08: Exact 10-vertex C_5 x K_2 killer for deg1_asym
    def _g_deg1_asym(x: float, y: float) -> float:
        return x * y * (x - y) / (x * x + y * y)

    gamma = 0.05
    xc5, yc5 = math.log2(SQRT5), math.log2(SQRT5)
    xk2, yk2 = math.log2(1.0), math.log2(2.0)
    x_prod, y_prod = xc5 + xk2, yc5 + yk2
    phi_c5_w08 = SQRT5 * math.pow(2.0, -gamma * _g_deg1_asym(xc5, yc5))
    phi_k2_w08 = 1.0 * math.pow(2.0, -gamma * _g_deg1_asym(xk2, yk2))
    phi_c5k2_w08 = SQRT5 * math.pow(2.0, -gamma * _g_deg1_asym(x_prod, y_prod))
    w08_check = {
        "gamma": gamma,
        "g_C5": _g_deg1_asym(xc5, yc5),
        "g_K2": _g_deg1_asym(xk2, yk2),
        "g_C5_x_K2": _g_deg1_asym(x_prod, y_prod),
        "phi_C5": phi_c5_w08,
        "phi_K2": phi_k2_w08,
        "phi_C5_x_K2": phi_c5k2_w08,
        "excess": phi_c5k2_w08 - phi_c5_w08 * phi_k2_w08,
        "theorem2_vartheta_C7_sq_gt_21_2_certified": qrho["exact_vartheta_C7_sq_gt_21_2"],
    }

    # 9. w11: Pet x Petbar distance-orbit O_1 gap (alpha=7 < 7.5=vartheta) via lam_max formulation
    pp = adj_strong_product(pet, petb)
    o1_verts = [u * 10 + v for u in range(10) for v in range(10) if pet[u, v] != 0]
    assert len(o1_verts) == 30
    o1_adj = pp[np.ix_(o1_verts, o1_verts)]
    o1_alpha, _ = solve_alpha_milp(o1_adj)
    n1 = o1_adj.shape[0]
    A1 = cp.Variable((n1, n1), symmetric=True)
    t1 = cp.Variable()
    ne1 = [(i, j) for i in range(n1) for j in range(i + 1, n1) if o1_adj[i, j] == 0]
    ed1 = [(i, j) for i in range(n1) for j in range(i + 1, n1) if o1_adj[i, j] != 0]
    cons_p1 = [t1 * np.eye(n1) - A1 >> 0, cp.diag(A1) == 1.0]
    if ne1:
        cons_p1.append(A1[[p[0] for p in ne1], [p[1] for p in ne1]] == 1.0)
    pp1 = cp.Problem(cp.Minimize(t1), cons_p1)
    pp1.solve(solver=cp.CLARABEL)
    X1 = cp.Variable((n1, n1), symmetric=True)
    cons_d1 = [X1 >> 0, cp.trace(X1) == 1.0]
    if ed1:
        cons_d1.append(X1[[p[0] for p in ed1], [p[1] for p in ed1]] == 0.0)
    pd1 = cp.Problem(cp.Maximize(cp.sum(X1)), cons_d1)
    pd1.solve(solver=cp.CLARABEL)
    ps1 = cp.Problem(cp.Minimize(t1), cons_p1)
    ps1.solve(solver=cp.SCS, eps=1e-9, max_iters=20000)
    A1v = 0.5 * (A1.value + A1.value.T)
    X1v = 0.5 * (X1.value + X1.value.T)
    o1_sdp = {
        "solver": "CLARABEL",
        "status": "optimal" if (pp1.status == cp.OPTIMAL and pd1.status == cp.OPTIMAL) else f"{pp1.status}/{pd1.status}",
        "primal": float(pp1.value),
        "dual": float(pd1.value),
        "min_primal_eig": float(np.linalg.eigvalsh(float(pp1.value) * np.eye(n1) - A1v).min()),
        "min_dual_eig": float(np.linalg.eigvalsh(X1v).min()),
        "max_eq_residual": max(
            float(np.max(np.abs(np.diag(A1v) - 1.0))),
            abs(float(np.trace(X1v) - 1.0)),
            max((abs(float(A1v[i, j]) - 1.0) for i, j in ne1), default=0.0),
            max((abs(float(X1v[i, j])) for i, j in ed1), default=0.0),
        ),
        "duality_gap": abs(float(pp1.value) - float(pd1.value)),
        "scs_primal": float(ps1.value),
        "clarabel_scs_diff": abs(float(pp1.value) - float(ps1.value)),
    }
    w11_check = {
        "Pet_x_Petbar_O1_size": len(o1_verts),
        "O1_alpha_exact_milp": o1_alpha,
        "O1_vartheta_sdp": o1_sdp,
        "gap": o1_sdp["primal"] - o1_alpha,
    }

    # 10. w12: Exact C3 / P3 disjoint-union killers
    def _h2(p: float) -> float:
        return -(p * math.log2(p) + (1.0 - p) * math.log2(1.0 - p))

    # P2-W01-BUDGETRAY on C5 sqcup K1 (c_C5 = 25/56, c_K1 = 1)
    kl_c5_k1 = (5.0 / 6.0) * math.log2((5.0 / 6.0) / ((56.0 / 25.0) / (56.0 / 25.0 + 1.0))) + (
        (1.0 / 6.0) * math.log2((1.0 / 6.0) / (1.0 / (56.0 / 25.0 + 1.0)))
    )
    budgetray_mode_a = _h2(5.0 / 6.0) - (1.0 / 6.0) * math.log2(56.0 / 25.0)
    # P2-W13-MAXPLUS-DEGC: c = log_9(10) on P3 sqcup Kbar2 (n=5, alpha=4)
    c_mp = math.log(10.0) / math.log(9.0)
    # P2-W10-004-OMEGA-HOLE-LP on K4 sqcup C5 (alpha=3)
    # Note: phi = 2.855250 on K4 sqcup C5 reported in w12; we verify exact formulas we know directly
    w12_check = {
        "P2_W01_BUDGETRAY_C5_u_K1_mode_a_bits": budgetray_mode_a,
        "P2_W01_BUDGETRAY_C5_u_K1_tuned_KL_bits": kl_c5_k1,
        "LP_DIRECT_SUM_p2_C5_u_K1_delta": math.sqrt(SQRT5**2 + 1.0) - (SQRT5 + 1.0),
        "LQ_INDEP_q2_C5_u_K1_delta": math.sqrt(2.0 + 1.0) - (math.sqrt(2.0) + 1.0),
        "P2_W17_BULGE_THRESH_r_38_125_C7_u_K1": 125.0 / 38.0,
        "P2_W17_BULGE_THRESH_C7_u_K1_minus_alpha4": (125.0 / 38.0) - 4.0,
        "P2_W22_LOGLIN_t04_C5_u_K1_delta": (
            (3.0**0.4) * (3.5**0.6) - ((2.0**0.4) * (2.5**0.6) + 1.0)
        ),
        "P2_W13_MAXPLUS_c_log9_10": c_mp,
    }

    return {
        "cohomomorphisms_verified": cohom_ok,
        "exact_Q_rho_certificate": qrho,
        "exclusion1_POD1C_Cbar7_u_K1": {
            "I10_valid_indep_set": pod1c_ok,
            "I10_conflicts": pod1c_conf,
            "Cbar7_u_K1_sdp": cb7_u_k1_sdp,
        },
        "P2_W22_MS_QUAD_47_exact_P6": p2_w22_check,
        "w01_w02_w09_frustum_and_diagonal": {
            "STAB_C7_polar_num_verts": len(stab_c7_polar_verts),
            "QSTAB_C7_num_verts": len(qstab_c7_verts),
            "Delta0_dot_uniform_extremes": str(delta_dot),
            "w01_C7sq_10set_valid": w01_c7sq_ok,
            "w01_C7sq_10set_conflicts": w01_c7sq_conf,
            "v0_ThetaLB_vartheta_Cbar7_sdp": v0_sdp,
        },
        "w03_S1_dual_and_pure_DC": {
            "S1_dual_Cbar9": s1_cb9,
            "S1_dual_Cbar9_minus_vartheta_Cbar7": s1_cb9["primal"] - VARTHETA_CBAR7,
            "S1_dual_C5_sq": s1_c5sq,
            "S1_dual_C5_sq_closed_form": c5sq_pred,
            "pure_DC_orthogonality": pure_dc,
        },
        "w05_asymmetric_bilinear": w05_check,
        "w06_PPT_star_universal_factorization": w06_rows,
        "w08_nonpolar_entropy": w08_check,
        "w11_Pet_x_Petbar_O1_gap": w11_check,
        "w12_C3_P3_additivity": w12_check,
    }


def main() -> None:
    t0 = time.monotonic()
    pod_audit = audit_pod2_directory()
    gate_suite = run_live_gate_v8_suite()
    paley_pet = verify_paley17_and_petbar()
    counterexamples = verify_all_counterexamples()
    elapsed = time.monotonic() - t0

    output = {
        "agent": "r2_p2_w15",
        "pod": "pod2_vrana",
        "python_executable": sys.executable,
        "python_version": sys.version,
        "runtime_seconds": round(elapsed, 3),
        "pod2_audit": pod_audit,
        "gate_v8_live_suite": gate_suite,
        "paley17_and_petbar_reconciliation": paley_pet,
        "minimal_counterexamples": counterexamples,
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"DONE in {elapsed:.2f}s -> {out_path}")
    print(f"Pod2 siblings: {pod_audit['num_sibling_workers']}, manifests: {pod_audit['manifest_count']}, candidates: {pod_audit['candidate_count']}")
    print(f"Gate v8 selftest: {gate_suite['gate_selftest_summary']}")
    bl = gate_suite["live_clarabel_theta_baseline"]
    print(f"Live CLARABEL baseline failed_checks: {bl['failed_checks']}, ast_hardcoded: {bl['ast_audit']['is_hardcoded']}")
    print(f"Neg ctrl hardcoded failed: {gate_suite['neg_ctrl_hardcoded_table']['failed_checks']}")
    print(f"Neg ctrl missing receipt failed: {gate_suite['neg_ctrl_missing_receipt']['failed_checks']}")
    print(f"Neg ctrl SCS receipt failed: {gate_suite['neg_ctrl_scs_receipt']['failed_checks']}")
    for k, v in paley_pet["independent_sets_C7_x_Paley17"].items():
        r = v["sdp_receipt"]
        print(f"Paley17 {k}: ok={v['is_valid_indep_set']} size={v['size']} th={r['primal']:.12f} dual={r['dual']:.12f} scs_diff={r['clarabel_scs_diff']:.2e} min_deig={r['min_dual_eig']:.2e}")
    print(f"S8 in S10 under Aut(Paley17): {paley_pet['s8_embedded_in_s10_under_Aut_Paley17_count']} maps")
    print(f"Petbar 1+sqrt(5): sdp={paley_pet['petbar_runner_up']['sdp_receipt']['primal']:.12f} umb_err={paley_pet['petbar_runner_up']['rank3_umbrella']['abs_err_vs_1_plus_sqrt5']:.2e}")
    print(f"POD1C c_LB*vartheta(C7) >= {counterexamples['exact_Q_rho_certificate']['c_LB_times_vartheta_C7_lb']:.10f}")
    print(f"S1_dual(Cbar9)={counterexamples['w03_S1_dual_and_pure_DC']['S1_dual_Cbar9']['primal']:.8f} > {VARTHETA_CBAR7:.8f}")
    print(f"w06 PPT* ratios: {[round(r['ratio_to_cK1'], 8) for r in counterexamples['w06_PPT_star_universal_factorization'].values()]}")


if __name__ == "__main__":
    main()
