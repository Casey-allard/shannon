#!/opt/homebrew/opt/python@3.15/bin/python3
"""Independent Pod 2 Round-2 Lead audit and zero-shared-code verification script.

Audits all 15 Pod 2 worker directories (r2_p2_w01..w15) for evidence contract,
Gate v8 compliance, Buckets 1-37 attestation, manifests, and CLARABEL dual-eig
receipts; independently verifies key Pod 2 findings with tight CLARABEL + SCS
and exact Fraction arithmetic:
  - All 11 Gate v8 co-homomorphisms + w01 Cbar_7 <= Paley(17) check
  - Paley(17) reconciliation across w01, w04, w07, w10, w15 (H_8 / H_10 @ 3.30169434)
  - w02 Petbar 1+sqrt(5) theorem (rank-3 umbrella + h=[5,7,9,4,9,6,8])
  - w09 C_7 x Cbar_7 edge-face tangent threshold S_edge
  - Exact 100-step Fraction Q(rho) proof for vartheta(C_7), POD1C, and w08 Thm 2
  - w13 H3(0.005, 0.70) Gate v8 blind-spot kill checks (C_25, C_7 <= C_9, 55 vs 59)
  - w14 G_27 positive-control calibration (SRG(27,10,1,5), rank_Q=rank_GF2=7)
"""
from __future__ import annotations

import ast
import json
import math
import time
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import cvxpy as cp
import numpy as np

LEAD_DIR = Path(__file__).resolve().parent
POD_DIR = LEAD_DIR.parent
GATE_RERUN_PATH = LEAD_DIR / "w13_blindspot_gate_rerun.json"

THETA_LB = 3.258840066218353
DUAL_EIG_MIN = -1e-9
EQ_RES_MAX = 1e-8
GAP_MAX = 1e-7

CLARABEL_TIGHT = {
    "tol_gap_abs": 1e-10,
    "tol_gap_rel": 1e-10,
    "tol_feas": 1e-10,
    "max_iter": 500,
}


def find_receipts(obj: object, path: str = "") -> list[tuple[str, dict]]:
    found: list[tuple[str, dict]] = []
    if isinstance(obj, dict):
        keys = set(obj.keys())
        if keys & {
            "min_dual_eig",
            "duality_gap",
            "max_eq_residual",
            "min_solver_dual_eig",
            "eq_residual",
            "min_eig_S",
        }:
            found.append((path, obj))
        for k, v in obj.items():
            sub = f"{path}.{k}" if path else str(k)
            found.extend(find_receipts(v, sub))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            found.extend(find_receipts(v, f"{path}[{i}]"))
    return found


def audit_workers() -> dict:
    workers = {}
    totals = {
        "worker_count": 0,
        "complete_rso_sub": 0,
        "valid_closest_buckets": 0,
        "candidates": 0,
        "manifests": 0,
        "gate_passes": 0,
        "pycache_dirs": 0,
        "cvxpy_workers": 0,
        "total_receipt_dicts": 0,
        "receipt_dicts_with_v8_violation": 0,
        "status_counts": {},
    }
    for i in range(1, 16):
        wid = f"r2_p2_w{i:02d}"
        wdir = POD_DIR / wid
        totals["worker_count"] += 1
        has_readme = (wdir / "README.md").is_file()
        has_script = (wdir / "script.py").is_file()
        has_output = (wdir / "output.json").is_file()
        has_sub = (wdir / "submission.json").is_file()
        if has_readme and has_script and has_output and has_sub:
            totals["complete_rso_sub"] += 1
        sub = json.loads((wdir / "submission.json").read_text(encoding="utf-8"))
        status = str(sub.get("status", "MISSING"))
        totals["status_counts"][status] = totals["status_counts"].get(status, 0) + 1
        is_cand = bool(sub.get("is_candidate"))
        gate_passed = bool(sub.get("gate_passed"))
        if is_cand:
            totals["candidates"] += 1
        if gate_passed:
            totals["gate_passes"] += 1
        cb = sub.get("closed_bucket_check", {}).get("closest_buckets", sub.get("closest_buckets"))
        cb_ok = (
            isinstance(cb, list)
            and len(cb) > 0
            and all(isinstance(x, int) and not isinstance(x, bool) and 1 <= x <= 37 for x in cb)
        )
        if cb_ok:
            totals["valid_closest_buckets"] += 1
        manifests = sorted(p.name for p in wdir.glob("*manifest*.json"))
        totals["manifests"] += len(manifests)
        pycache = len(list(wdir.rglob("__pycache__")))
        totals["pycache_dirs"] += pycache

        cvxpy_files = []
        for pf in sorted(wdir.glob("*.py")):
            tree = ast.parse(pf.read_text(encoding="utf-8"), filename=str(pf))
            for node in ast.walk(tree):
                if isinstance(node, ast.Import) and any(a.name == "cvxpy" or a.name.startswith("cvxpy.") for a in node.names):
                    cvxpy_files.append(pf.name)
                    break
                if isinstance(node, ast.ImportFrom) and ((node.module or "") == "cvxpy" or (node.module or "").startswith("cvxpy.")):
                    cvxpy_files.append(pf.name)
                    break
        if cvxpy_files:
            totals["cvxpy_workers"] += 1

        receipts = []
        for jf in sorted(wdir.glob("*.json")):
            if jf.name == "submission.json":
                continue
            data = json.loads(jf.read_text(encoding="utf-8"))
            receipts.extend(find_receipts(data, jf.name))

        worst_eig = None
        worst_eq = None
        worst_gap = None
        non_clarabel = 0
        non_optimal = 0
        viol_count = 0
        for _, r in receipts:
            bad = False
            s = str(r.get("solver", "")).upper()
            st = str(r.get("status", "")).lower()
            if s and s != "CLARABEL":
                non_clarabel += 1
            if st and st != "optimal":
                non_optimal += 1
            me = r.get("min_dual_eig", r.get("min_solver_dual_eig", r.get("min_eig_S")))
            eq = r.get("max_eq_residual", r.get("eq_residual"))
            gp = r.get("duality_gap", r.get("K1_duality_gap"))
            if isinstance(me, (int, float)) and not isinstance(me, bool):
                worst_eig = float(me) if worst_eig is None else min(worst_eig, float(me))
                if float(me) < DUAL_EIG_MIN:
                    bad = True
            if isinstance(eq, (int, float)) and not isinstance(eq, bool):
                worst_eq = float(eq) if worst_eq is None else max(worst_eq, float(eq))
                if float(eq) < 0.0 or float(eq) > EQ_RES_MAX:
                    bad = True
            if isinstance(gp, (int, float)) and not isinstance(gp, bool):
                worst_gap = float(gp) if worst_gap is None else max(worst_gap, float(gp))
                if float(gp) < 0.0 or float(gp) > GAP_MAX:
                    bad = True
            if bad:
                viol_count += 1
        totals["total_receipt_dicts"] += len(receipts)
        totals["receipt_dicts_with_v8_violation"] += viol_count
        sub_receipt = sub.get("solver_receipt")
        workers[wid] = {
            "files_rso_sub": [has_readme, has_script, has_output, has_sub],
            "status": status,
            "is_candidate": is_cand,
            "gate_passed": gate_passed,
            "closest_buckets": cb,
            "closest_buckets_valid": cb_ok,
            "manifests": manifests,
            "pycache_dirs": pycache,
            "cvxpy_files": cvxpy_files,
            "has_top_level_solver_receipt": isinstance(sub_receipt, dict),
            "top_level_solver_receipt": sub_receipt,
            "embedded_receipt_count": len(receipts),
            "non_clarabel_entries": non_clarabel,
            "non_optimal_entries": non_optimal,
            "worst_min_dual_eig": worst_eig,
            "worst_max_eq_residual": worst_eq,
            "worst_duality_gap": worst_gap,
            "v8_threshold_violating_dicts": viol_count,
        }
    return {"totals": totals, "workers": workers}


def cycle_adj(n: int) -> np.ndarray:
    a = np.zeros((n, n), dtype=int)
    for i in range(n):
        a[i, (i + 1) % n] = 1
        a[i, (i - 1) % n] = 1
    return a


def path_adj(n: int) -> np.ndarray:
    a = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        a[i, i + 1] = 1
        a[i + 1, i] = 1
    return a


def comp_adj(a: np.ndarray) -> np.ndarray:
    n = a.shape[0]
    return 1 - np.eye(n, dtype=int) - a


def petersen_adj() -> np.ndarray:
    # Standard pentagon 0-1-2-3-4-0, pentagram 5-7-9-6-8-5, spokes i-(i+5).
    a = np.zeros((10, 10), dtype=int)
    edges = [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
        (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),
        (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
    ]
    for u, v in edges:
        a[u, v] = a[v, u] = 1
    return a


def paley17_adj() -> np.ndarray:
    qr = {pow(x, 2, 17) for x in range(1, 17)}
    a = np.zeros((17, 17), dtype=int)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr:
                a[i, j] = 1
    return a


def g27_adj() -> np.ndarray:
    # Complement of Schlafli = intersection graph of 27 lines on a cubic surface:
    # vertices: a_0..a_5 (0..5), b_0..b_5 (6..11), c_{ij} for 0<=i<j<6 (12..26).
    # Edges = skew lines: a_i~b_j (i!=j), a_i~c_{kl} (i not in {k,l})?
    # Check: each line meets 10 others (SRG(27,10,1,5) is meeting graph G_27, Schlafli is skew!).
    # Meeting rules: a_i meets b_j iff i!=j (5), c_{ij} (5) -> 10.
    # b_i meets a_j (i!=j, 5), c_{ij} (5) -> 10.
    # c_{ij} meets a_i,a_j,b_i,b_j (4), c_{kl} disjoint from {i,j} (C(4,2)=6) -> 10.
    verts: list[tuple] = [("a", i) for i in range(6)] + [("b", i) for i in range(6)]
    verts += [("c", i, j) for i, j in combinations(range(6), 2)]
    a = np.zeros((27, 27), dtype=int)
    for u in range(27):
        vu = verts[u]
        for v in range(u + 1, 27):
            vv = verts[v]
            meet = False
            if vu[0] == "a" and vv[0] == "b":
                meet = vu[1] != vv[1]
            elif vu[0] == "b" and vv[0] == "a":
                meet = vu[1] != vv[1]
            elif vu[0] == "a" and vv[0] == "c":
                meet = vu[1] in (vv[1], vv[2])
            elif vu[0] == "b" and vv[0] == "c":
                meet = vu[1] in (vv[1], vv[2])
            elif vu[0] == "c" and vv[0] == "c":
                meet = len({vu[1], vu[2]} & {vv[1], vv[2]}) == 0
            if meet:
                a[u, v] = a[v, u] = 1
    return a


def verify_cohom(a_g: np.ndarray, a_h: np.ndarray, f: list[int]) -> bool:
    """Verify G <= H via f: homomorphism Gbar -> Hbar (non-edges of G stay non-edges or equal in H)."""
    n = a_g.shape[0]
    m = a_h.shape[0]
    if len(f) != n or any(not (0 <= x < m) for x in f):
        return False
    for u in range(n):
        for v in range(u + 1, n):
            if a_g[u, v] == 0:
                fu, fv = f[u], f[v]
                if fu != fv and a_h[fu, fv] == 1:
                    return False
    return True


def is_independent_in_strong_product(a_g: np.ndarray, a_h: np.ndarray, pts: list[tuple[int, int]]) -> bool:
    for idx in range(len(pts)):
        u1, u2 = pts[idx]
        for jdx in range(idx + 1, len(pts)):
            v1, v2 = pts[jdx]
            if (u1, u2) == (v1, v2):
                return False
            c1 = (u1 == v1) or (a_g[u1, v1] == 1)
            c2 = (u2 == v2) or (a_h[u2, v2] == 1)
            if c1 and c2:
                return False
    return True


def solve_weighted_theta_certified(adj: np.ndarray, weights: np.ndarray | None = None, label: str = "") -> dict:
    """Primal and dual Lovasz theta(adj, weights) with tight CLARABEL + SCS cross-check.

    For sparse nonnegative weights, solves on the exact active support supp(w)
    (mathematically identical to the full graph since zero rows/cols of W vanish
    in <W, X> and pad the dual matrix Z with diagonal t >= 0), and reports
    explicit full-graph Z eigenvalues (min(min_eig(Z_supp), t)).
    """
    n_full = adj.shape[0]
    w_full = np.ones(n_full, dtype=float) if weights is None else np.asarray(weights, dtype=float)
    supp = np.flatnonzero(w_full > 0.0)
    adj_s = adj[np.ix_(supp, supp)]
    w = w_full[supp]
    n = len(supp)
    sqrt_w = np.sqrt(w)
    W = np.outer(sqrt_w, sqrt_w)

    # Primal: max <W, X> s.t. X >> 0, Tr(X)=1, X_ij=0 for edges of adj_s
    X = cp.Variable((n, n), symmetric=True)
    cons_p = [X >> 0, cp.trace(X) == 1.0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj_s[i, j] == 1]
    for i, j in edges:
        cons_p.append(X[i, j] == 0.0)
    prob_p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons_p)
    prob_p.solve(solver=cp.CLARABEL, **CLARABEL_TIGHT)
    p_val = float(prob_p.value)
    X_val = np.asarray(X.value, dtype=float)
    X_val = 0.5 * (X_val + X_val.T)
    eq_res_p = abs(float(np.trace(X_val)) - 1.0)
    if edges:
        eq_res_p = max(eq_res_p, max(abs(float(X_val[i, j])) for i, j in edges))

    # Explicit Dual reconstructed from primal multipliers: Z = t*I + S - W >> 0
    # Dual of (max <W, X> s.t. X>=0, Tr(X)=1, X_ij=0 on edges):
    #   L = <W, X> + <Z_sol, X> + t*(1 - Tr(X)) - sum y_ij X_ij
    # Stationarity wrt X_ii gives W_ii + Z_ii - t = 0; wrt X_ij (edge) gives 2*W_ij + 2*Z_ij - y_ij = 0
    # (or using symmetric S: Z = t*I + S - W, S_ii=0, S_ij=0 on non-edges).
    Z_sol = np.asarray(cons_p[0].dual_value, dtype=float)
    Z_sol = 0.5 * (Z_sol + Z_sol.T)
    min_solver_dual_eig = float(np.linalg.eigvalsh(Z_sol).min())
    d_val = float(np.asarray(cons_p[1].dual_value).item())
    S_val = np.zeros((n, n), dtype=float)
    for k, (i, j) in enumerate(edges):
        y_ij = float(np.asarray(cons_p[2 + k].dual_value).item())
        S_val[i, j] = S_val[j, i] = 0.5 * y_ij
    Z_explicit = d_val * np.eye(n) + S_val - W
    Z_explicit = 0.5 * (Z_explicit + Z_explicit.T)
    min_dual_eig = float(np.linalg.eigvalsh(Z_explicit).min())
    # Note: off-support rows/cols have Z_kk = t = d_val >= 0 and zero off-diagonals
    if n < n_full:
        min_dual_eig = min(min_dual_eig, d_val)
    min_primal_eig = float(np.linalg.eigvalsh(X_val).min())
    max_eq_res = eq_res_p
    gap = abs(d_val - p_val)
    dual_recon_err = float(np.max(np.abs(Z_explicit - Z_sol)))

    # SCS cross-check on primal
    prob_scs = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons_p)
    prob_scs.solve(solver=cp.SCS, eps=1e-10, max_iters=50000)
    scs_val = float(prob_scs.value)

    passed = (
        str(prob_p.status).lower() == "optimal"
        and min_dual_eig >= DUAL_EIG_MIN
        and max_eq_res <= EQ_RES_MAX
        and gap <= GAP_MAX
    )
    return {
        "label": label,
        "solver": "CLARABEL",
        "status": str(prob_p.status),
        "full_n": n_full,
        "active_n": n,
        "primal_val": p_val,
        "dual_val": d_val,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "min_solver_dual_eig": min_solver_dual_eig,
        "dual_recon_max_diff": dual_recon_err,
        "max_eq_residual": max_eq_res,
        "duality_gap": gap,
        "passes_v8_receipt": passed,
        "scs_val": scs_val,
        "scs_status": str(prob_scs.status),
        "clarabel_scs_diff": abs(p_val - scs_val),
    }


def has_induced_cycle(adj: np.ndarray, k: int) -> bool:
    """Check whether graph has an induced k-cycle (backtracking)."""
    n = adj.shape[0]
    for start in range(n):
        def dfs(path: list[int]) -> bool:
            if len(path) == k:
                return bool(adj[path[-1], start] == 1)
            last = path[-1]
            for nxt in range(start + 1, n):
                if nxt in path or adj[last, nxt] == 0:
                    continue
                if len(path) < k - 1:
                    if any(adj[nxt, prev] == 1 for prev in path[:-1]):
                        continue
                else:
                    if any(adj[nxt, prev] == 1 for prev in path[1:-1]):
                        continue
                path.append(nxt)
                if dfs(path):
                    return True
                path.pop()
            return False
        if dfs([start]):
            return True
    return False


def q_rho_interval_cert() -> dict:
    """100-step Fraction bisection on rho^3 - rho^2 - 2*rho + 1 = 0 for rho = 2*cos(pi/7)."""
    def p(r: Fraction) -> Fraction:
        return r * r * r - r * r - 2 * r + 1

    # Root in (1.8, 1.81) since 2*cos(pi/7) ~ 1.8019377358
    lo = Fraction(9, 5)
    hi = Fraction(181, 100)
    assert p(lo) < 0 and p(hi) > 0
    for _ in range(100):
        mid = (lo + hi) / 2
        if p(mid) > 0:
            hi = mid
        else:
            lo = mid
    # vartheta(C_7) = 7 * rho / (2 + rho) is strictly increasing for rho > 0
    vt_lo = Fraction(7) * lo / (Fraction(2) + lo)
    vt_hi = Fraction(7) * hi / (Fraction(2) + hi)
    cb_lo = Fraction(7) / vt_hi
    cb_hi = Fraction(7) / vt_lo
    theta_lb_frac = Fraction("3.258840066218353")
    c_lb_exact = Fraction(1) / theta_lb_frac
    c_w12 = Fraction(6137, 20000)  # 0.30685
    diff_sq_lo = vt_lo * vt_lo - Fraction(21, 2)
    diff_sq_hi = vt_hi * vt_hi - Fraction(21, 2)
    return {
        "rho_width_float": float(hi - lo),
        "vartheta_C7_lo": float(vt_lo),
        "vartheta_C7_hi": float(vt_hi),
        "vartheta_Cbar7_lo": float(cb_lo),
        "vartheta_Cbar7_hi": float(cb_hi),
        "pod1c_c_LB_times_vt_lo": float(c_lb_exact * vt_lo),
        "pod1c_c_LB_times_vt_hi": float(c_lb_exact * vt_hi),
        "pod1c_c_6137_20000_times_vt_lo": float(c_w12 * vt_lo),
        "pod1c_c_6137_20000_times_vt_hi": float(c_w12 * vt_hi),
        "w08_thm2_vt_sq_minus_10p5_lo": float(diff_sq_lo),
        "w08_thm2_vt_sq_minus_10p5_hi": float(diff_sq_hi),
        "w08_thm2_strictly_positive": bool(diff_sq_lo > 0),
    }


def matrix_rank_fraction(mat: list[list[int]]) -> int:
    m = [[Fraction(x) for x in row] for row in mat]
    nrows, ncols = len(m), len(m[0])
    rank = 0
    for col in range(ncols):
        piv = None
        for r in range(rank, nrows):
            if m[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        pv = m[rank][col]
        m[rank] = [v / pv for v in m[rank]]
        for r in range(nrows):
            if r != rank and m[r][col] != 0:
                f = m[r][col]
                m[r] = [m[r][c] - f * m[rank][c] for c in range(ncols)]
        rank += 1
    return rank


def matrix_rank_gf2(mat: list[list[int]]) -> int:
    rows = [0] * len(mat)
    for i, row in enumerate(mat):
        bits = 0
        for j, v in enumerate(row):
            if v & 1:
                bits |= 1 << j
        rows[i] = bits
    rank = 0
    ncols = len(mat[0])
    for col in range(ncols):
        mask = 1 << col
        piv = None
        for r in range(rank, len(rows)):
            if rows[r] & mask:
                piv = r
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        for r in range(len(rows)):
            if r != rank and (rows[r] & mask):
                rows[r] ^= rows[rank]
        rank += 1
    return rank


def main() -> None:
    t0 = time.monotonic()

    # 1. Worker + receipt audit
    worker_audit = audit_workers()

    # 2. Graphs & 11 Gate v8 co-homomorphisms
    c4 = cycle_adj(4)
    c5 = cycle_adj(5)
    c7 = cycle_adj(7)
    c9 = cycle_adj(9)
    p3 = path_adj(3)
    p6 = path_adj(6)
    k2 = np.array([[0, 1], [1, 0]], dtype=int)
    kbar2 = np.zeros((2, 2), dtype=int)
    kbar3 = np.zeros((3, 3), dtype=int)
    cbar7 = comp_adj(c7)
    cbar9 = comp_adj(c9)
    pet = petersen_adj()
    petbar = comp_adj(pet)
    p17 = paley17_adj()
    p17bar = comp_adj(p17)

    cohom_checks = {
        "P3_le_Kbar2": verify_cohom(p3, kbar2, [0, 0, 1]),
        "C4_le_Kbar2": verify_cohom(c4, kbar2, [0, 0, 1, 1]),
        "P6_le_Kbar3": verify_cohom(p6, kbar3, [0, 0, 1, 1, 2, 2]),
        "Kbar3_le_P6": verify_cohom(kbar3, p6, [0, 2, 4]),
        "P6_le_C7": verify_cohom(p6, c7, [0, 0, 2, 2, 4, 4]),
        "K2_le_Cbar9": verify_cohom(k2, cbar9, [0, 1]),
        "Cbar9_le_Cbar7": verify_cohom(cbar9, cbar7, [0, 1, 2, 3, 4, 5, 6, 5, 6]),
        "Cbar7_le_C5": verify_cohom(cbar7, c5, [0, 2, 4, 1, 4, 1, 3]),
        "C5_le_C7": verify_cohom(c5, c7, [0, 1, 2, 3, 4]),
        "C7_le_C9": verify_cohom(c7, c9, [0, 1, 2, 3, 4, 5, 6]),
        "C7_le_Pet": verify_cohom(c7, pet, [0, 0, 2, 2, 8, 6, 9]),
        "w01_Cbar7_le_P17_claimed": verify_cohom(cbar7, p17, [0, 1, 0, 1, 0, 1, 2]),
        "w01_Cbar7_le_P17bar_flipped": verify_cohom(cbar7, p17bar, [0, 1, 0, 1, 0, 1, 2]),
        "w02_Cbar7_le_Petbar_h": verify_cohom(cbar7, petbar, [5, 7, 9, 4, 9, 6, 8]),
        "w13_C7_le_C9_pullback": verify_cohom(c7, c9, [0, 1, 2, 3, 4, 5, 7]),
    }

    # 3. Paley(17) reconciliation across w01, w04, w07, w10, w15
    p17_self_comp = all(
        p17[i, j] == p17bar[(3 * i) % 17, (3 * j) % 17]
        for i in range(17) for j in range(17)
    )
    p17_has_c7 = has_induced_cycle(p17, 7)
    p17_has_cbar7 = has_induced_cycle(p17bar, 7)

    w01_pts = [(0, 6), (2, 6), (0, 0), (2, 1), (4, 10), (4, 4), (4, 7)]
    w01_m = np.zeros(17, dtype=float)
    for _, v in w01_pts:
        w01_m[v] += 1.0
    w07_f = [0, 10, 13, 8, 14, 0, 12]
    w07_pts = [(i, w07_f[i]) for i in range(7)]
    w07_m = np.zeros(17, dtype=float)
    for _, v in w07_pts:
        w07_m[v] += 1.0
    w04_pts = [(0, 0), (1, 3), (2, 8), (2, 13), (3, 1), (4, 4), (5, 16), (6, 5)]
    s8 = sorted(v for _, v in w04_pts)
    w04_m = np.zeros(17, dtype=float)
    for _, v in w04_pts:
        w04_m[v] += 1.0
    w10_pts = [(0, 5), (1, 0), (1, 11), (2, 6), (3, 1), (3, 13), (4, 7), (5, 4), (5, 10), (6, 15)]
    s10 = sorted(v for _, v in w10_pts)
    w10_m = np.zeros(17, dtype=float)
    for _, v in w10_pts:
        w10_m[v] += 1.0

    # Check H_8 <= C_7 and H_10 <= C_7 via pi_1 (x -> i)
    h8 = p17bar[np.ix_(s8, s8)]
    h10 = p17bar[np.ix_(s10, s10)]
    map8 = {v: i for i, v in w04_pts}
    map10 = {v: i for i, v in w10_pts}
    h8_le_c7 = verify_cohom(h8, c7, [map8[v] for v in s8])
    h10_le_c7 = verify_cohom(h10, c7, [map10[v] for v in s10])

    # Check Aut(Paley(17)) affine maps x -> a*x + b (a in QR) sending S8 into S10
    qr = {pow(x, 2, 17) for x in range(1, 17)}
    s10_set = set(s10)
    aut_embeddings = []
    for a_coef in sorted(qr):
        for b_coef in range(17):
            img = {(a_coef * x + b_coef) % 17 for x in s8}
            if img.issubset(s10_set):
                aut_embeddings.append({"a": a_coef, "b": b_coef, "image": sorted(img)})

    # Vertex-criticality of H_8 = comp(Paley(17))[S_8] (all 8 single-vertex deletions)
    # Note: max_{b in TH(P17bar)} <b, m> = vartheta(P17bar, m), i.e., adj = p17bar (edges of H_8)!
    h8_deletions = {}
    for drop_v in s8:
        sub_v = [v for v in s8 if v != drop_v]
        rec = solve_weighted_theta_certified(p17bar[np.ix_(sub_v, sub_v)], None, label=f"H8_minus_{drop_v}")
        h8_deletions[str(drop_v)] = {
            "primal_val": rec["primal_val"],
            "dual_val": rec["dual_val"],
            "min_dual_eig": rec["min_dual_eig"],
            "max_eq_residual": rec["max_eq_residual"],
            "duality_gap": rec["duality_gap"],
            "passes_v8_receipt": rec["passes_v8_receipt"],
        }

    # Check weighted vartheta on full 17-vertex comp(Paley(17)) (= p17bar) vs Paley(17) (= p17)
    paley17_receipts = {
        "w01_on_p17bar_weighted": solve_weighted_theta_certified(p17bar, w01_m, "w01_on_p17bar"),
        "w01_on_p17_weighted": solve_weighted_theta_certified(p17, w01_m, "w01_on_p17"),
        "w07_on_p17bar_weighted": solve_weighted_theta_certified(p17bar, w07_m, "w07_on_p17bar"),
        "w04_I1_on_p17bar_weighted": solve_weighted_theta_certified(p17bar, w04_m, "w04_I1_on_p17bar"),
        "w04_H8_sub_unweighted": solve_weighted_theta_certified(p17bar[np.ix_(s8, s8)], None, "H8_unweighted"),
        "w10_I10_on_p17bar_weighted": solve_weighted_theta_certified(p17bar, w10_m, "w10_I10_on_p17bar"),
        "w10_H10_sub_unweighted": solve_weighted_theta_certified(p17bar[np.ix_(s10, s10)], None, "H10_unweighted"),
    }

    # 4. w02 Petbar 1+sqrt(5) rank-3 umbrella & tight CLARABEL receipt
    c5_val = 5.0
    sqrt5 = math.sqrt(5.0)
    theta_ang = math.acos(-1.0 / (1.0 + sqrt5))  # cos(theta) = -1/phi_5? Wait: standard C_5 Lovasz umbrella!
    # Standard C_5 Lovasz umbrella: adjacent u_i.u_{i+1} = 0 -> non-adjacent? No, u_i.u_j = 0 on NON-edges of C_5!
    # In C_5 order 5-7-9-6-8-5: vertices at distance 1 (edges of C_5) have nonzero dot; distance 2 have dot 0.
    cos_a = math.sqrt(1.0 / sqrt5)  # <u_k, e_z> = sqrt(1/sqrt(5)) for C_5 umbrella
    sin_a = math.sqrt(1.0 - cos_a * cos_a)
    cyc_pet = [5, 7, 9, 6, 8]
    u = np.zeros((10, 3), dtype=float)
    for idx, v in enumerate(cyc_pet):
        # Step by 4*pi/5 so dist-2 pairs are orthogonal (cos(4pi/5) = -(1+sqrt5)/4, wait: cos(2*4pi/5)=cos(2pi/5))
        ang = 2.0 * math.pi * idx / 5.0
        u[v] = [sin_a * math.cos(2.0 * ang), sin_a * math.sin(2.0 * ang), cos_a]
    # Check orthogonality on non-edges of C_5 (edges of Cbar_5 = Petbar[cyc_pet]):
    c5_orth_err = 0.0
    for idx in range(5):
        a_v, b_v = cyc_pet[idx], cyc_pet[(idx + 2) % 5]
        c5_orth_err = max(c5_orth_err, abs(float(u[a_v] @ u[b_v])))
    # Handle c = e_z; u_4 orthogonal to {5,7,6,8} (all non-edges of 4 in C_5): only 9 is adjacent to 4!
    # Wait: 5,6,7,8 all lie at angle 0, 2, 1, 3? Solve u_4 = (c - cos_a * u_9) / sin_a so u_4.u_9 = 0?
    # Check: u_9 is adjacent to 4 in Pet, so u_4 must be orthogonal to 5,7,6,8 (non-edges of 4 in Pet)!
    # In Petbar (complement), 4~{5,7,6,8}, so in Pet ortho rep of Petbar, u_4 . u_k = 0 for k in {5,7,6,8}.
    # Wait: u_9 satisfies u_9 . u_k = 0 for k in {6,8}? No, 9~{6,7} in Pet, 9 not~{5,8}!
    # So b_pet* in TH(Pet): orthonormal rep of Pet! Adjacent in Petbar -> orthogonal!
    # For k in {5,7,6,8}, 4 is NOT adjacent to k in Pet, so u_4 . u_k = 0!
    # Let's check exact b_v = (c^T u_v)^2: c = e_z, and for u_4 = e_z? Wait if u_4 = (e_z - cos_a*u_9)/sin_a:
    # check u_4 . u_5 = (cos_a - cos_a*(u_9.u_5))/sin_a = 0 since u_9.u_5 = 0? Wait: check angle of 5 and 9!
    # 5-7-9-6-8-5: distance(9,5)=2, distance(9,8)=2, distance(9,7)=1, distance(9,6)=1.
    # For Pet (TH(Pet) = TH(Petbar^bar)), non-edges of Pet (5,9),(8,9) are orthogonal in Petbar?
    # No: b in TH(Pet) iff b_v = (c^T u_v)^2 for ortho rep of Petbar (so u_i.u_j=0 when {i,j} in E(Pet))!
    # Edges of Pet among {5,6,7,8,9}: 9~6, 9~7, 4~9! So u_4 must be orthogonal to u_9!
    # And in the C_5 cycle 5-7-9-6-8-5, u_9 is orthogonal to u_6 and u_7!
    u[4] = (np.array([0.0, 0.0, 1.0]) - cos_a * u[9]) / sin_a
    u4_norm_err = abs(float(np.linalg.norm(u[4]) - 1.0))
    pet_edge_orth_err = 0.0
    sub_pet_verts = [4, 5, 6, 7, 8, 9]
    for a_v in sub_pet_verts:
        for b_v in sub_pet_verts:
            if a_v < b_v and pet[a_v, b_v] == 1:
                pet_edge_orth_err = max(pet_edge_orth_err, abs(float(u[a_v] @ u[b_v])))
    b_pet = np.zeros(10, dtype=float)
    for v in sub_pet_verts:
        b_pet[v] = float(u[v, 2] ** 2)
    m_pet = np.array([0, 0, 0, 0, 1, 1, 1, 1, 1, 2], dtype=float)
    # max_{b in TH(Pet)} <b, m_star> = vartheta(Pet, m_star), i.e., adj = pet!
    petbar_receipt = solve_weighted_theta_certified(pet, m_pet, "Pet_m_star_pinch_on_Petbar")

    # Verify h = [5,7,9,4,9,6,8] gives independent set in C_7 x Petbar
    h_pet = [5, 7, 9, 4, 9, 6, 8]
    h_pet_is_ok = is_independent_in_strong_product(c7, petbar, [(i, h_pet[i]) for i in range(7)])

    # 5. w09 C_7 x Cbar_7 edge-face tangent threshold S_edge: max sum(w) s.t. w in TH(C_7), w_0+w_1=1
    # Exact boundary-face reduction: w_0+w_1=1 with M_01=0 forces row_0 = row_1 + row_2 in [1, w^T; w, M] >= 0;
    # by C_7 reflection symmetry (0<->1, 2<->6, 3<->5), w_0=w_1=0.5 achieves the maximum.
    M_e = cp.Variable((7, 7), symmetric=True)
    cons_e = [M_e >> 0, M_e[0, 0] == 0.5, M_e[1, 1] == 0.5]
    for i in range(7):
        j = (i + 1) % 7
        cons_e.append(M_e[i, j] == 0.0)
    for i in range(7):
        cons_e.append(M_e[i, i] == M_e[0, i] + M_e[1, i])
    prob_e = cp.Problem(cp.Maximize(cp.trace(M_e)), cons_e)
    prob_e.solve(solver=cp.CLARABEL, **CLARABEL_TIGHT)
    s_edge_val = float(prob_e.value)
    M_ev = 0.5 * (np.asarray(M_e.value, dtype=float) + np.asarray(M_e.value, dtype=float).T)
    w_edge = np.diag(M_ev)
    Z_e = np.asarray(cons_e[0].dual_value, dtype=float)
    Z_e = 0.5 * (Z_e + Z_e.T)
    s_edge_min_dual_eig = float(np.linalg.eigvalsh(Z_e).min())
    s_edge_eq_res = max(
        abs(float(M_ev[0, 0] - 0.5)),
        abs(float(M_ev[1, 1] - 0.5)),
        max(abs(float(M_ev[i, (i + 1) % 7])) for i in range(7)),
        max(abs(float(M_ev[i, i] - M_ev[0, i] - M_ev[1, i])) for i in range(7)),
    )
    # Cross-check with SCS
    prob_es = cp.Problem(cp.Maximize(cp.trace(M_e)), cons_e)
    prob_es.solve(solver=cp.SCS, eps=1e-10, max_iters=50000)
    s_edge_scs = float(prob_es.value)
    # Verify 8x8 lift [1, w^T; w, M] >= 0
    lift = np.zeros((8, 8), dtype=float)
    lift[0, 0] = 1.0
    lift[0, 1:] = lift[1:, 0] = w_edge
    lift[1:, 1:] = M_ev
    s_edge_lift_min_eig = float(np.linalg.eigvalsh(lift).min())
    s_edge_dual = float("nan")
    s_edge_gap = abs(s_edge_val - s_edge_scs)

    # 6. Exact 100-step Fraction Q(rho) certificate (POD1C + w08 Thm 2)
    q_rho = q_rho_interval_cert()

    # 7. w13 H3(0.005, 0.70) Gate v8 blind-spot check
    e3 = 0.005
    c25_eigs = [1.0 + e3 * (25.0 - 5.0)] + [
        1.0 + e3 * (-1.0 - 2.0 * math.cos(2.0 * math.pi * k / 25.0) - 2.0 * math.cos(4.0 * math.pi * k / 25.0))
        for k in range(1, 25)
    ]
    c25_raw_upper = 25.0 / c25_eigs[0]
    gate_rerun = json.loads(GATE_RERUN_PATH.read_text(encoding="utf-8")) if GATE_RERUN_PATH.is_file() else {}
    w13_checks = {
        "rerun_gate_version": gate_rerun.get("gate_version"),
        "rerun_passed": gate_rerun.get("passed"),
        "rerun_check_count": len(gate_rerun.get("checks", [])),
        "rerun_failed_checks": gate_rerun.get("failed_checks"),
        "rerun_imports_cvxpy_shallow_ast": gate_rerun.get("ast_audit", {}).get("imports_cvxpy"),
        "c25_min_non_dc_eig": min(c25_eigs[1:]),
        "c25_dc_eig": c25_eigs[0],
        "c25_raw_t_upper_bound": c25_raw_upper,
        "c25_alpha": 12,
        "c25_violates_alpha": bool(c25_raw_upper < 12.0),
        "c7_le_c9_map_valid": cohom_checks["w13_C7_le_C9_pullback"],
        "c7_pair_6_1_dist": min((6 - 1) % 7, (1 - 6) % 7),
        "c9_pair_7_1_dist": min((7 - 1) % 9, (1 - 7) % 9),
    }

    # 8. w14 G_27 positive-control calibration
    g27 = g27_adj()
    g27bar = comp_adj(g27)
    g27_degs = sorted(set(int(x) for x in g27.sum(axis=1)))
    # Check SRG(27,10,1,5)
    a2 = g27 @ g27
    srg_adj = sorted(set(int(a2[i, j]) for i in range(27) for j in range(27) if i != j and g27[i, j] == 1))
    srg_nonadj = sorted(set(int(a2[i, j]) for i in range(27) for j in range(27) if i != j and g27[i, j] == 0))
    mat_i_minus_a = (np.eye(27, dtype=int) - g27).tolist()
    rank_q = matrix_rank_fraction(mat_i_minus_a)
    rank_gf2 = matrix_rank_gf2(mat_i_minus_a)
    g27_receipts = {
        "G27_theta": solve_weighted_theta_certified(g27, None, "G27_theta"),
        "G27bar_theta": solve_weighted_theta_certified(g27bar, None, "G27bar_theta"),
    }

    # Check w01 C7^2 10-set? Quick sanity already in w15; omit duplicate work, focus on core facts.
    out = {
        "agent_id": "r2_p2_lead",
        "pod": "pod2_vrana",
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "worker_audit": worker_audit,
        "cohomomorphism_checks": cohom_checks,
        "paley17_reconciliation": {
            "self_complementary_mul3_mod17": p17_self_comp,
            "has_induced_C7": p17_has_c7,
            "has_induced_Cbar7": p17_has_cbar7,
            "w01_7set_conflicts_in_C7xP17": not is_independent_in_strong_product(c7, p17, w01_pts),
            "w07_7set_conflicts_in_C7xP17": not is_independent_in_strong_product(c7, p17, w07_pts),
            "w04_I1_conflicts_in_C7xP17": not is_independent_in_strong_product(c7, p17, w04_pts),
            "w10_I10_conflicts_in_C7xP17": not is_independent_in_strong_product(c7, p17, w10_pts),
            "H8_vertices": s8,
            "H8_edges_in_P17bar": int(h8.sum() // 2),
            "H8_le_C7_via_pi1": h8_le_c7,
            "H10_vertices": s10,
            "H10_edges_in_P17bar": int(h10.sum() // 2),
            "H10_le_C7_via_pi1": h10_le_c7,
            "aut_p17_embeddings_S8_into_S10": aut_embeddings,
            "H8_single_vertex_deletions": h8_deletions,
            "receipts": paley17_receipts,
            "gap_vs_theta_LB": paley17_receipts["w04_H8_sub_unweighted"]["primal_val"] - THETA_LB,
            "gap_vs_vartheta_C7": q_rho["vartheta_C7_lo"] - paley17_receipts["w04_H8_sub_unweighted"]["primal_val"],
        },
        "w02_petbar_check": {
            "h_pet_is_indep_in_C7xPetbar": h_pet_is_ok,
            "b_pet": b_pet.tolist(),
            "b_pet_dot_m_star": float(b_pet @ m_pet),
            "exact_1_plus_sqrt5": 1.0 + sqrt5,
            "u4_norm_err": u4_norm_err,
            "c5_nonedge_orth_err": c5_orth_err,
            "pet_edge_orth_err": pet_edge_orth_err,
            "petbar_receipt": petbar_receipt,
        },
        "w09_edge_face_tangent": {
            "solver": "CLARABEL",
            "status": str(prob_e.status),
            "primal_val": s_edge_val,
            "scs_val": s_edge_scs,
            "clarabel_scs_diff": s_edge_gap,
            "r_edge": 1.0 / s_edge_val,
            "w_edge": w_edge.tolist(),
            "lift_8x8_min_eig": s_edge_lift_min_eig,
            "max_eq_residual": s_edge_eq_res,
            "min_solver_dual_eig": s_edge_min_dual_eig,
        },
        "q_rho_exact_fraction_cert": q_rho,
        "w13_blindspot_audit": w13_checks,
        "w14_g27_calibration": {
            "degrees": g27_degs,
            "srg_lambda": srg_adj,
            "srg_mu": srg_nonadj,
            "is_srg_27_10_1_5": bool(g27_degs == [10] and srg_adj == [1] and srg_nonadj == [5]),
            "rank_Q_I_minus_A": rank_q,
            "rank_GF2_I_minus_A": rank_gf2,
            "duality_floor_27_over_7": 27.0 / 7.0,
            "receipts": g27_receipts,
        },
    }
    (LEAD_DIR / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "runtime_seconds": out["runtime_seconds"],
        "totals": worker_audit["totals"],
        "cohom_checks": cohom_checks,
        "paley17_H8": paley17_receipts["w04_H8_sub_unweighted"],
        "paley17_H10": paley17_receipts["w10_H10_sub_unweighted"],
        "paley17_H8_deletions": {k: round(v["primal_val"], 9) for k, v in h8_deletions.items()},
        "paley17_w01_on_p17bar": paley17_receipts["w01_on_p17bar_weighted"]["primal_val"],
        "paley17_w01_on_p17": paley17_receipts["w01_on_p17_weighted"]["primal_val"],
        "paley17_w07_on_p17bar": paley17_receipts["w07_on_p17bar_weighted"]["primal_val"],
        "paley17_gap_vs_theta_LB": out["paley17_reconciliation"]["gap_vs_theta_LB"],
        "paley17_gap_vs_vartheta_C7": out["paley17_reconciliation"]["gap_vs_vartheta_C7"],
        "w02_petbar_receipt": petbar_receipt,
        "w02_pet_edge_orth_err": pet_edge_orth_err,
        "w09_edge_face_tangent": out["w09_edge_face_tangent"],
        "q_rho": q_rho,
        "w13": w13_checks,
        "w14": {
            "is_srg": out["w14_g27_calibration"]["is_srg_27_10_1_5"],
            "rank_Q": rank_q,
            "rank_GF2": rank_gf2,
            "G27_theta": g27_receipts["G27_theta"]["primal_val"],
            "G27bar_theta": g27_receipts["G27bar_theta"]["primal_val"],
        },
    }, indent=2))


if __name__ == "__main__":
    main()
