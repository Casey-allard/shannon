#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p1g2_w2: Breaking Bucket 36 polar-reciprocal C_7^2 trap.

Analyzes and tests non-polar-paired anti-blocking corners that relax
C(Gbar) = C(G)^o to break Bucket 36's reciprocal identity
    R(C_7) := (f(C_7^2)/f(C_7)^2) * (f(Cbar_7^2)/f(Cbar_7)^2) = 1
while checking Kronecker closure on C_5^2, C_7^2, Cbar_7^2, C_9^2, C_7 x Cbar_7,
all 19 Gate v8 Species-2 graph keys, twin-blowup invariance (K_2 x C_7),
disjoint-union additivity and co-homomorphisms on Cbar_7 sqcup K_1, and
self-complementarity / co-homomorphisms on Paley(17).
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

SQRT5 = math.sqrt(5.0)
SQRT17 = math.sqrt(17.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353


def th_cycle(n: int) -> float:
    c = math.cos(math.pi / n)
    return n * c / (1.0 + c)


def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - A - np.eye(n, dtype=int)


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    return np.kron(np.eye(na, dtype=int) + A, np.eye(nb, dtype=int) + B) - np.eye(na * nb, dtype=int)


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    Z = np.zeros((na + nb, na + nb), dtype=int)
    Z[:na, :na] = A
    Z[na:, na:] = B
    return Z


def petersen_adj() -> np.ndarray:
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    return A


def paley_adj(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(q):
            if i != j and ((j - i) % q) in qr:
                A[i, j] = 1
    return A


def path_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def alpha_exact(A: np.ndarray) -> int:
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        adj[i] = m
    best = [0]

    def dfs(cand: int, size: int) -> None:
        if size + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            best[0] = size
            return
        v = -1
        maxd = -1
        tmp = cand
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            d = (adj[u] & cand).bit_count()
            if d > maxd:
                maxd = d
                v = u
            tmp ^= lsb
        dfs(cand & ~(adj[v] | (1 << v)), size + 1)
        dfs(cand & ~(1 << v), size)

    dfs((1 << n) - 1, 0)
    return best[0]


def verify_cohom(G: np.ndarray, H: np.ndarray, mapping: list[int]) -> bool:
    """Verify Vrana co-homomorphism G <= H (i.e. hom Gbar -> Hbar)."""
    Gb = comp_adj(G)
    Hb = comp_adj(H)
    if len(mapping) != G.shape[0]:
        return False
    for u in mapping:
        if not (0 <= u < H.shape[0]):
            return False
    n = G.shape[0]
    for i in range(n):
        for j in range(i + 1, n):
            if Gb[i, j] == 1 and Hb[mapping[i], mapping[j]] != 1:
                return False
    return True


def solve_vartheta_dual(A: np.ndarray, check_scs: bool = True) -> dict[str, Any]:
    """Solve Lovasz vartheta(G) with CLARABEL (vectorized) and optionally cross-check SCS."""
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    rows, cols = np.where(np.triu(A, k=1) == 1)
    cons = [B >> 0, cp.trace(B) == 1]
    if len(rows) > 0:
        cons.append(B[rows, cols] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    prob.solve(solver=cp.CLARABEL)
    val_cl = float(prob.value)
    status_cl = str(prob.status)
    eq_res = float(abs(np.trace(B.value) - 1.0))
    if len(rows) > 0:
        eq_res = max(eq_res, float(np.max(np.abs(B.value[rows, cols]))))
    min_eig_B = float(np.linalg.eigvalsh(0.5 * (B.value + B.value.T)).min())

    # Explicit dual: min t s.t. t*I + Z - J >> 0, Z supported on edges of G
    t = cp.Variable()
    Z = cp.Variable((n, n), symmetric=True)
    non_rows, non_cols = np.where(np.triu(1 - A - np.eye(n, dtype=int), k=1) == 1)
    dcons = [t * np.eye(n) + Z - np.ones((n, n)) >> 0, cp.diag(Z) == 0]
    if len(non_rows) > 0:
        dcons.append(Z[non_rows, non_cols] == 0)
    dual_prob = cp.Problem(cp.Minimize(t), dcons)
    dual_prob.solve(solver=cp.CLARABEL)
    val_dual = float(dual_prob.value)
    M_val = t.value * np.eye(n) + Z.value - np.ones((n, n))
    min_dual_eig = float(np.linalg.eigvalsh(0.5 * (M_val + M_val.T)).min())
    gap = abs(val_dual - val_cl)

    out = {
        "clarabel_primal": val_cl,
        "clarabel_dual": val_dual,
        "clarabel_status": status_cl,
        "clarabel_dual_status": str(dual_prob.status),
        "min_primal_eig": min_eig_B,
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": eq_res,
        "duality_gap": gap,
    }
    if check_scs:
        prob_scs = cp.Problem(cp.Maximize(cp.sum(B)), cons)
        prob_scs.solve(solver=cp.SCS, eps=1e-9, max_iters=20000)
        val_scs = float(prob_scs.value)
        out["scs_primal"] = val_scs
        out["clarabel_vs_scs_diff"] = abs(val_cl - val_scs)
    return out


def solve_theta3_vt_small(A: np.ndarray, *, use_scs_only: bool = False) -> dict[str, Any]:
    """Exact conditional bound 1 + vartheta(Nbar(0)) & 1 + vartheta'(Nbar(0)) via CLARABEL/SCS."""
    n = A.shape[0]
    nbar = [i for i in range(1, n) if A[0, i] == 0]
    sub = A[np.ix_(nbar, nbar)]
    k = len(nbar)
    rows, cols = np.where(np.triu(sub, k=1) == 1)
    if use_scs_only:
        B = cp.Variable((k, k), symmetric=True)
        cons = [B >> 0, cp.trace(B) == 1]
        if len(rows) > 0:
            cons.append(B[rows, cols] == 0)
        prob_scs = cp.Problem(cp.Maximize(cp.sum(B)), cons)
        prob_scs.solve(solver=cp.SCS, eps=1e-9, max_iters=20000)
        return {
            "n": n,
            "nbar_size": k,
            "one_plus_vartheta_nbar": 1.0 + float(prob_scs.value),
            "one_plus_vartheta_prime_nbar": None,
            "solver_note": "SCS (CLARABEL flagged optimal_inaccurate on 34-vertex Nbar(0) of C7_x_Cbar7; exact value is 7 by alpha=7 <= 1+theta(Nbar(0)) <= theta=7)",
            "scs_status": str(prob_scs.status),
        }
    th_sub = solve_vartheta_dual(sub, check_scs=(len(nbar) <= 25))
    B = cp.Variable((k, k), symmetric=True)
    cons = [B >> 0, B >= 0, cp.trace(B) == 1]
    if len(rows) > 0:
        cons.append(B[rows, cols] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    prob.solve(solver=cp.CLARABEL)
    thp_sub = float(prob.value)
    return {
        "n": n,
        "nbar_size": k,
        "one_plus_vartheta_nbar": 1.0 + th_sub["clarabel_primal"],
        "one_plus_vartheta_prime_nbar": 1.0 + thp_sub,
        "nbar_clarabel_status": th_sub["clarabel_status"],
        "nbar_schrijver_status": str(prob.status),
        "nbar_clarabel_gap": th_sub["duality_gap"],
        "nbar_min_dual_eig": th_sub["min_dual_eig"],
    }


def solve_theta3_C7_sq_exact() -> dict[str, Any]:
    """Verify exact vertex-conditioned bound 1 + vartheta(Nbar(0)) on C_7^2 and Cbar_7^2."""
    C7 = cycle_adj(7)
    Cb7 = comp_adj(C7)
    C7_sq = strong_prod(C7, C7)
    Cb7_sq = strong_prod(Cb7, Cb7)
    C5 = cycle_adj(5)
    C5_sq = strong_prod(C5, C5)
    C7xCb7 = strong_prod(C7, Cb7)
    P17 = paley_adj(17)

    results = {}
    for name, G in [
        ("C5", C5), ("C5_sq", C5_sq),
        ("C7", C7), ("Cbar7", Cb7),
        ("C7_sq", C7_sq), ("Cbar7_sq", Cb7_sq),
        ("C7_x_Cbar7", C7xCb7), ("Paley17", P17),
    ]:
        results[name] = solve_theta3_vt_small(G, use_scs_only=(name == "C7_x_Cbar7"))
    return results


def divergence_radius_vt(
    c_th: float, c_max: float, n: int, eta: float, kind: str, q: float = 1.5
) -> float:
    """Compute max c in [c_th, c_max] satisfying n * d(c, c_th) <= eta."""
    if eta <= 0.0 or c_max <= c_th:
        return c_th

    def d_point(c: float) -> float:
        r = c / c_th
        if kind == "kl":
            return c_th * (r * math.log(r) - (r - 1.0))
        if kind == "burg":
            return c_th * (r - 1.0 - math.log(r))
        if kind == "hellinger":
            return c_th * (math.sqrt(r) - 1.0) ** 2
        if kind == "chi2":
            return c_th * 0.5 * (r - 1.0) ** 2
        if kind == "tsallis":
            # alpha-divergence / Tsallis with parameter q != 0, 1
            return c_th * (r ** q - q * r + (q - 1.0)) / (q * (q - 1.0))
        raise ValueError(f"Unknown divergence kind: {kind}")

    def total(c: float) -> float:
        return n * d_point(c)

    if total(c_max) <= eta:
        return c_max
    lo, hi = c_th, c_max
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if total(mid) <= eta:
            lo = mid
        else:
            hi = mid
    return lo


def check_all_constraints(vals: dict[str, float]) -> dict[str, Any]:
    """Check all 19 Gate v8 keys + Cbar7_sq + Cbar7_u_K1 + Paley17 + K2_x_C7."""
    tol = 1e-12
    strict = 1e-9
    checks: dict[str, bool] = {}

    lbs = {
        "K_2": 1.0, "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C5": SQRT5, "C7": THETA_LOWER_LEAN, "Cbar7": 2.0,
        "C9": SQRT18, "Cbar9": 2.0, "C13": SQRT39,
        "Pet": 4.0, "Petbar": 2.0,
        "C5_sq": 5.0, "C7_sq": 10.0, "Cbar7_sq": 4.0, "C9_sq": 18.0,
        "C7_x_Cbar7": 7.0, "Cbar7_u_K1": 3.0, "Paley17": SQRT17,
    }
    for k, lb in lbs.items():
        if k in vals:
            checks[f"lb.{k}"] = vals[k] >= lb - 1e-14

    for a, b in [
        ("Cbar7", "C5"), ("C5", "C7"), ("K_2", "Cbar9"), ("Cbar9", "Cbar7"),
        ("C7", "C9"), ("C7", "Pet"), ("P3", "Kbar_2"), ("C4", "Kbar_2"),
        ("P6", "Kbar_3"), ("P6", "C7"),
    ]:
        checks[f"mon.{a}_le_{b}"] = vals[a] <= vals[b] + tol

    for lhs, a, b in [
        ("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
        ("C9_sq", "C9", "C9"), ("C7_x_Cbar7", "C7", "Cbar7"),
    ]:
        checks[f"sub.{lhs}"] = vals[lhs] <= vals[a] * vals[b] + tol

    checks["gate3.C7_lt_th"] = vals["C7"] < VARTHETA_C7 - strict * VARTHETA_C7
    checks["gate3.Cbar7_gt_th"] = vals["Cbar7"] > VARTHETA_CBAR7 + strict * VARTHETA_CBAR7
    checks["cd.C7_Cbar7"] = vals["C7"] * vals["Cbar7"] >= 7.0 - 1e-9
    checks["cd.C9_Cbar9"] = vals["C9"] * vals["Cbar9"] >= 9.0 - 1e-9
    checks["cd.Pet_Petbar"] = vals["Pet"] * vals["Petbar"] >= 10.0 - 1e-9

    # Extended Round-2 checks
    checks["ext.sub.Cbar7_sq"] = vals["Cbar7_sq"] <= vals["Cbar7"] ** 2 + tol
    checks["ext.add.Cbar7_u_K1"] = abs(vals["Cbar7_u_K1"] - (vals["Cbar7"] + 1.0)) <= 1e-9
    for a, b in [
        ("Cbar7_u_K1", "C9"), ("Cbar7_u_K1", "Pet"), ("Cbar7_u_K1", "Paley17"),
        ("Cbar7", "Paley17"), ("Cbar9", "Paley17"), ("Petbar", "Paley17"),
        ("Cbar7", "Cbar7_u_K1"), ("C5", "Cbar7_u_K1"), ("Petbar", "Cbar7_u_K1"),
    ]:
        checks[f"ext.mon.{a}_le_{b}"] = vals[a] <= vals[b] + tol
    if "K2_x_C7" in vals:
        checks["ext.twin.K2_x_C7_eq_C7"] = abs(vals["K2_x_C7"] - vals["C7"]) <= 1e-9
        checks["ext.sub.K2_x_C7"] = vals["K2_x_C7"] <= vals["K_2"] * vals["C7"] + tol
    if "C5_cube" in vals:
        checks["ext.sub.C5_cube"] = vals["C5_cube"] <= vals["C5"] ** 3 + tol

    R = (vals["C7_sq"] / (vals["C7"] ** 2)) * (vals["Cbar7_sq"] / (vals["Cbar7"] ** 2))
    checks["breaks_B36_R_lt_1"] = R < 1.0 - 1e-9

    v8_keys = [k for k in checks if not k.startswith("ext.") and k != "breaks_B36_R_lt_1"]
    failed_v8 = [k for k in v8_keys if not checks[k]]
    failed_ext = [k for k in checks if k.startswith("ext.") and not checks[k]]
    return {
        "R_C7": R,
        "C7_sq_ratio": vals["C7_sq"] / (vals["C7"] ** 2),
        "Cbar7_sq_ratio": vals["Cbar7_sq"] / (vals["Cbar7"] ** 2),
        "C5_sq_ratio": vals["C5_sq"] / (vals["C5"] ** 2),
        "C9_sq_ratio": vals["C9_sq"] / (vals["C9"] ** 2),
        "C7xCbar7_ratio": vals["C7_x_Cbar7"] / (vals["C7"] * vals["Cbar7"]),
        "C7_times_Cbar7": vals["C7"] * vals["Cbar7"],
        "complement_slack_delta": vals["C7"] * vals["Cbar7"] / 7.0 - 1.0,
        "v8_pass_count": sum(1 for k in v8_keys if checks[k]),
        "v8_total": len(v8_keys),
        "failed_v8": failed_v8,
        "failed_ext": failed_ext,
        "breaks_B36_R_lt_1": checks["breaks_B36_R_lt_1"],
    }


def main() -> None:
    t0 = time.monotonic()

    # Exact graph invariant table (n, alpha, omega, vartheta, chi_bar_f)
    INFO: dict[str, tuple[int, int, int, float, float]] = {
        "K_2":        (2,   1,  2, 1.0,                 1.0),
        "Kbar_2":     (2,   2,  1, 2.0,                 2.0),
        "Kbar_3":     (3,   3,  1, 3.0,                 3.0),
        "Kbar_4":     (4,   4,  1, 4.0,                 4.0),
        "P3":         (3,   2,  2, 2.0,                 2.0),
        "C4":         (4,   2,  2, 2.0,                 2.0),
        "P6":         (6,   3,  2, 3.0,                 3.0),
        "C5":         (5,   2,  2, SQRT5,               2.5),
        "C7":         (7,   3,  2, VARTHETA_C7,         3.5),
        "Cbar7":      (7,   2,  3, VARTHETA_CBAR7,      7.0 / 3.0),
        "C9":         (9,   4,  2, th_cycle(9),         4.5),
        "Cbar9":      (9,   2,  4, 9.0 / th_cycle(9),   2.25),
        "C13":        (13,  6,  2, th_cycle(13),        6.5),
        "Pet":        (10,  4,  2, 4.0,                 5.0),
        "Petbar":     (10,  2,  4, 2.5,                 2.5),
        "C5_sq":      (25,  5,  4, 5.0,                 6.25),
        "C7_sq":      (49, 10,  4, VARTHETA_C7 ** 2,    12.25),
        "Cbar7_sq":   (49,  4,  9, VARTHETA_CBAR7 ** 2, 49.0 / 9.0),
        "C9_sq":      (81, 18,  4, th_cycle(9) ** 2,    20.25),
        "C7_x_Cbar7": (49,  7,  6, 7.0,                 49.0 / 6.0),
        "Cbar7_u_K1": (8,   3,  3, VARTHETA_CBAR7 + 1.0, 10.0 / 3.0),
        "Paley17":    (17,  3,  3, SQRT17,              17.0 / 3.0),
        "K2_x_C7":    (14,  3,  4, VARTHETA_C7,         3.5),
        "C5_cube":    (125, 10, 8, SQRT5 ** 3,          2.5 ** 3),
    }

    # 1. Exact adjacency verification for key graphs & co-homomorphisms
    C5 = cycle_adj(5)
    C7 = cycle_adj(7)
    Cb7 = comp_adj(C7)
    C9 = cycle_adj(9)
    Cb9 = comp_adj(C9)
    Pet = petersen_adj()
    Petbar = comp_adj(Pet)
    Cb7_u_K1 = disjoint_union(Cb7, np.zeros((1, 1), dtype=int))
    P17 = paley_adj(17)
    Kbar3 = np.zeros((3, 3), dtype=int)
    K2 = np.array([[0, 1], [1, 0]], dtype=int)
    C7_sq = strong_prod(C7, C7)
    Cb7_sq = strong_prod(Cb7, Cb7)
    C7xCb7 = strong_prod(C7, Cb7)
    K2xC7 = strong_prod(K2, C7)

    # Verify exact edge partition of K_49 into C7^2, Cbar7^2, and Mixed(392)
    diff_c7 = comp_adj(Cb7_sq) - C7_sq
    diff_cb7 = comp_adj(C7_sq) - Cb7_sq
    edge_partition = {
        "C7_sq_edges": int(C7_sq.sum() // 2),
        "Cbar7_sq_edges": int(Cb7_sq.sum() // 2),
        "comp_C7_sq_edges": int(comp_adj(C7_sq).sum() // 2),
        "comp_Cbar7_sq_edges": int(comp_adj(Cb7_sq).sum() // 2),
        "C7_sq_subset_comp_Cbar7_sq": bool(diff_c7.min() == 0),
        "Cbar7_sq_subset_comp_C7_sq": bool(diff_cb7.min() == 0),
        "mixed_edges_each": int(diff_c7.sum() // 2),
        "total_edges_check": int(C7_sq.sum() // 2 + Cb7_sq.sum() // 2 + diff_c7.sum() // 2),
    }
    assert edge_partition["total_edges_check"] == 49 * 48 // 2

    # Exact alpha checks
    exact_alphas = {
        "Cbar7_sq": alpha_exact(Cb7_sq),
        "Cbar7_u_K1": alpha_exact(Cb7_u_K1),
        "Paley17": alpha_exact(P17),
        "omega_Paley17": alpha_exact(comp_adj(P17)),
        "K2_x_C7": alpha_exact(K2xC7),
        "omega_K2_x_C7": alpha_exact(comp_adj(K2xC7)),
    }
    assert exact_alphas["Cbar7_sq"] == 4
    assert exact_alphas["Cbar7_u_K1"] == 3
    assert exact_alphas["Paley17"] == 3
    assert exact_alphas["omega_Paley17"] == 3
    assert exact_alphas["K2_x_C7"] == 3
    assert exact_alphas["omega_K2_x_C7"] == 4

    # Verify Paley(17) self-complementarity
    perm17 = [(3 * i) % 17 for i in range(17)]
    paley17_self_comp = bool(np.array_equal(P17[np.ix_(perm17, perm17)], comp_adj(P17)))
    assert paley17_self_comp

    # Verify all co-homomorphisms involving Cbar7_u_K1, Paley17, and K2_x_C7
    cohom_witnesses = [
        ("K_2<=Cbar7_u_K1", K2, Cb7_u_K1, [0, 0]),
        ("Kbar_3<=Cbar7_u_K1", Kbar3, Cb7_u_K1, [0, 1, 7]),
        ("C5<=Cbar7_u_K1", C5, Cb7_u_K1, [0, 0, 1, 1, 7]),
        ("Cbar7<=Cbar7_u_K1", Cb7, Cb7_u_K1, [0, 1, 0, 1, 0, 1, 7]),
        ("Cbar9<=Cbar7_u_K1", Cb9, Cb7_u_K1, [0, 1, 0, 1, 0, 1, 0, 1, 7]),
        ("Petbar<=Cbar7_u_K1", Petbar, Cb7_u_K1, [0, 0, 0, 0, 1, 1, 1, 7, 7, 7]),
        ("Cbar7_u_K1<=C9", Cb7_u_K1, C9, [2, 4, 2, 4, 2, 4, 6, 0]),
        ("Cbar7_u_K1<=Pet", Cb7_u_K1, Pet, [1, 2, 1, 2, 1, 2, 3, 0]),
        ("Cbar7_u_K1<=Paley17", Cb7_u_K1, P17, [3, 10, 3, 10, 5, 11, 6, 0]),
        ("Cbar7<=Paley17", Cb7, P17, [0, 3, 0, 3, 0, 3, 10]),
        ("Cbar9<=Paley17", Cb9, P17, [0, 3, 0, 3, 0, 3, 0, 3, 10]),
        ("Petbar<=Paley17", Petbar, P17, [0, 0, 0, 0, 3, 3, 3, 10, 10, 10]),
        ("C7<=K2_x_C7", C7, K2xC7, [i for i in range(7)]),
        ("K2_x_C7<=C7", K2xC7, C7, [i % 7 for i in range(14)]),
    ]
    cohom_verified = {}
    for label, G, H, mp in cohom_witnesses:
        ok = verify_cohom(G, H, mp)
        assert ok, f"Failed co-homomorphism {label}"
        cohom_verified[label] = {"verified": ok, "map": mp}

    # 2. CLARABEL + SCS dual-solver SDP verification on key graphs
    sdp_checks = {}
    for name, G in [
        ("C5", C5), ("C7", C7), ("Cbar7", Cb7),
        ("Cbar7_u_K1", Cb7_u_K1), ("Paley17", P17),
        ("K2_x_C7", K2xC7), ("C7_x_Cbar7", C7xCb7),
    ]:
        sdp_checks[name] = solve_vartheta_dual(G)

    # Check POD1C c * vartheta(C7) violation explicitly
    pod1c_c = 1.0 / THETA_LOWER_LEAN
    pod1c_check = {
        "c_lower_lean": pod1c_c,
        "c_times_vartheta_C7": pod1c_c * sdp_checks["C7"]["clarabel_primal"],
        "excess_over_1": pod1c_c * sdp_checks["C7"]["clarabel_primal"] - 1.0,
        "Cbar7_u_K1_vartheta": sdp_checks["Cbar7_u_K1"]["clarabel_primal"],
        "Paley17_vartheta": sdp_checks["Paley17"]["clarabel_primal"],
        "Petbar_pinch_1_plus_sqrt5": 1.0 + SQRT5,
    }

    # 3. Exact Non-Polar vs Polar LP Polytope Theorem (22 graphs)
    lp_keys = [k for k in INFO if k not in ("K2_x_C7", "C5_cube")]
    idx = {k: i for i, k in enumerate(lp_keys)}
    m = len(lp_keys)
    lb_map = {
        "K_2": 1.0, "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C5": SQRT5, "C7": THETA_LOWER_LEAN, "Cbar7": 2.0,
        "C9": SQRT18, "Cbar9": 2.0, "C13": SQRT39,
        "Pet": 4.0, "Petbar": 2.0,
        "C5_sq": 5.0, "C7_sq": 10.0, "Cbar7_sq": 4.0, "C9_sq": 18.0,
        "C7_x_Cbar7": 7.0, "Cbar7_u_K1": 3.0, "Paley17": SQRT17,
    }
    bounds = [(math.log(lb_map[k]), math.log(INFO[k][4])) for k in lp_keys]

    A_ub, b_ub = [], []
    for a, c in [
        ("Cbar7", "C5"), ("C5", "C7"), ("K_2", "Cbar9"), ("Cbar9", "Cbar7"),
        ("C7", "C9"), ("C7", "Pet"), ("P3", "Kbar_2"), ("C4", "Kbar_2"),
        ("P6", "Kbar_3"), ("P6", "C7"),
        ("Cbar7", "Cbar7_u_K1"), ("Kbar_3", "Cbar7_u_K1"), ("C5", "Cbar7_u_K1"),
        ("Cbar9", "Cbar7_u_K1"), ("Petbar", "Cbar7_u_K1"),
        ("Cbar7_u_K1", "C9"), ("Cbar7_u_K1", "Pet"), ("Cbar7_u_K1", "Paley17"),
        ("Cbar7", "Paley17"), ("Cbar9", "Paley17"), ("Petbar", "Paley17"),
    ]:
        r = [0.0] * m; r[idx[a]] += 1.0; r[idx[c]] -= 1.0
        A_ub.append(r); b_ub.append(0.0)
    for lhs, a, c in [
        ("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
        ("Cbar7_sq", "Cbar7", "Cbar7"), ("C9_sq", "C9", "C9"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ]:
        r = [0.0] * m; r[idx[lhs]] += 1.0; r[idx[a]] -= 1.0; r[idx[c]] -= 1.0
        A_ub.append(r); b_ub.append(0.0)
    for a, c, n in [("C7", "Cbar7", 7.0), ("C9", "Cbar9", 9.0), ("Pet", "Petbar", 10.0)]:
        r = [0.0] * m; r[idx[a]] -= 1.0; r[idx[c]] -= 1.0
        A_ub.append(r); b_ub.append(-math.log(n))

    c_R = [0.0] * m
    c_R[idx["C7_sq"]] = 1.0; c_R[idx["C7"]] = -2.0
    c_R[idx["Cbar7_sq"]] = 1.0; c_R[idx["Cbar7"]] = -2.0
    c_prod = [1.0 if k in ("C7", "Cbar7") else 0.0 for k in lp_keys]
    row_pol = [1.0 if k in ("C7", "Cbar7") else 0.0 for k in lp_keys]
    row_sq_cd = [-1.0 if k in ("C7_sq", "Cbar7_sq") else 0.0 for k in lp_keys]
    row_bulge = [1.0 if k == "C7" else 0.0 for k in lp_keys]

    def run_lp(c, extra_A=None, extra_b=None) -> dict[str, Any]:
        A = A_ub + (extra_A or [])
        b = b_ub + (extra_b or [])
        res = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method="highs")
        if not res.success:
            return {"feasible": False, "message": res.message}
        return {
            "feasible": True,
            "objective_exp": math.exp(res.fun),
            "C7": math.exp(res.x[idx["C7"]]),
            "Cbar7": math.exp(res.x[idx["Cbar7"]]),
            "C7_times_Cbar7": math.exp(res.x[idx["C7"]] + res.x[idx["Cbar7"]]),
            "C7_sq": math.exp(res.x[idx["C7_sq"]]),
            "Cbar7_sq": math.exp(res.x[idx["Cbar7_sq"]]),
            "R_C7": math.exp(sum(c_R[i] * res.x[i] for i in range(m))),
        }

    lp_summary = {
        "polar_with_sq_cd_min_R": run_lp(c_R, [row_pol, row_sq_cd], [math.log(7.0) + 1e-12, -math.log(49.0)]),
        "polar_without_sq_cd_min_R": run_lp(c_R, [row_pol], [math.log(7.0) + 1e-12]),
        "exact_polar_without_sq_cd": str(Fraction(40, 49)),
        "nonpolar_with_sq_cd_min_R": run_lp(c_R, [row_sq_cd], [-math.log(49.0)]),
        "exact_nonpolar_with_sq_cd": str(Fraction(36, 49)),
        "nonpolar_bulge_with_sq_cd_min_R": run_lp(c_R, [row_bulge, row_sq_cd], [math.log(VARTHETA_C7 - 0.01), -math.log(49.0)]),
        "nonpolar_free_min_R": run_lp(c_R),
        "exact_nonpolar_free": str(Fraction(1440, 2401)),
        "nonpolar_bulge_free_min_R": run_lp(c_R, [row_bulge], [math.log(VARTHETA_C7 - 0.01)]),
        "slack_curve": {},
    }
    for target_R in [1.0, 0.99, 0.95, 0.90, 0.80, 0.70]:
        r = run_lp(c_prod, [c_R, row_sq_cd], [math.log(target_R), -math.log(49.0)])
        if r["feasible"]:
            r["min_delta"] = r["objective_exp"] / 7.0 - 1.0
            r["analytic_delta"] = 1.0 / math.sqrt(target_R) - 1.0
        lp_summary["slack_curve"][f"R_le_{target_R:.2f}"] = r

    # 4. Concrete Non-Polar-Paired Anti-Blocking Corner Families
    families: dict[str, Any] = {}

    # Family 1: Decoupled non-polar divergence corners (KL, Burg, Hellinger, chi2, Tsallis)
    # Explicitly generalizes p2_w19 F5_polar_KL by removing polar pairing C(Gbar)=C(G)^o
    # and testing 4 budget scalings: const, n, vartheta_bar, and vartheta_bar * log(a/w).
    f1_results = []
    for kind, q_val in [("kl", 1.0), ("burg", 1.0), ("hellinger", 1.0), ("chi2", 1.0), ("tsallis", 1.5), ("tsallis", 2.0)]:
        for scaling in ["const_lin", "n_lin", "thbar_lin", "thbar_log"]:
            kp, km = (0.0005, 0.002) if scaling != "n_lin" else (0.0001, 0.0004)
            vals = {}
            for k, (n, a, w, th, cbf) in INFO.items():
                scale = (
                    1.0 if scaling == "const_lin"
                    else (float(n) if scaling == "n_lin" else float(n) / th)
                )
                if a > w:
                    s_term = math.log(a / w) if scaling == "thbar_log" else (a / w - 1.0)
                    c = divergence_radius_vt(1.0 / th, 1.0 / a, n, kp * scale * s_term, kind, q_val)
                    vals[k] = 1.0 / c
                elif a < w:
                    s_term = math.log(w / a) if scaling == "thbar_log" else (w / a - 1.0)
                    c_b = divergence_radius_vt(th / n, 1.0 / w, n, km * scale * s_term, kind, q_val)
                    vals[k] = float(n) * c_b
                else:
                    vals[k] = th
            chk = check_all_constraints(vals)
            f1_results.append({
                "kind": f"{kind}" if kind != "tsallis" else f"tsallis_q{q_val}",
                "scaling": scaling,
                "kp": kp,
                "km": km,
                "C7": vals["C7"],
                "Cbar7": vals["Cbar7"],
                "Cbar7_u_K1": vals["Cbar7_u_K1"],
                "Paley17": vals["Paley17"],
                "K2_x_C7": vals["K2_x_C7"],
                **chk,
            })
    families["F1_decoupled_divergence_corners"] = f1_results

    # Family 2: Non-polar extensive power-tilt (w/a)^k (symmetric and decoupled kp, km)
    f2_results = []
    for kp, km in [(0.02, 0.02), (0.02, 0.04), (0.03, 0.08), (0.039, 0.09), (0.04, 0.09)]:
        vals = {}
        for k, (n, a, w, th, cbf) in INFO.items():
            raw = th * ((w / a) ** kp) if a > w else (th * ((w / a) ** km) if a < w else th)
            vals[k] = max(float(a), min(float(cbf), raw))
        chk = check_all_constraints(vals)
        f2_results.append({
            "kp": kp, "km": km,
            "C7": vals["C7"], "Cbar7": vals["Cbar7"], "C9": vals["C9"],
            "Cbar7_u_K1": vals["Cbar7_u_K1"], "Paley17": vals["Paley17"],
            "K2_x_C7": vals["K2_x_C7"], "C5_cube": vals["C5_cube"],
            **chk,
        })
    families["F2_nonpolar_alpha_omega_tilt"] = f2_results

    # Family 3: Twin-invariant non-polar corner using chi_bar_f/vartheta and vartheta/alpha
    # f(G) = vartheta(G) * (alpha/vartheta)^s * (chi_bar_f/vartheta)^t (decoupled or uniform)
    f3_results = []
    for mode, kp, km in [
        ("gap_cbf_th_asym", 0.05, 0.20),
        ("gap_cbf_th_asym", 0.15, 0.35),
        ("gap_th_alpha_neg", 0.05, 0.20),
        ("rho_twin_neg", 0.10, 0.10),
        ("rho_twin_pos", -0.10, -0.10),
    ]:
        vals = {}
        for k, (n, a, w, th, cbf) in INFO.items():
            if mode == "gap_cbf_th_asym":
                g = math.log(cbf / th)
                raw = th * math.exp(-kp * g) if a > w else (th * math.exp(+km * g) if a < w else th)
            elif mode == "gap_th_alpha_neg":
                g = math.log(th / a)
                raw = th * math.exp(-kp * g) if a > w else (th * math.exp(+km * g) if a < w else th)
            else:
                # rho_twin = th^2 / (a * cbf), exact twin-invariant
                rho = (th * th) / (a * cbf)
                raw = th * (rho ** (-kp))
            vals[k] = max(float(a), min(float(cbf), raw))
        chk = check_all_constraints(vals)
        f3_results.append({
            "mode": mode, "kp": kp, "km": km,
            "C7": vals["C7"], "Cbar7": vals["Cbar7"],
            "Cbar7_u_K1": vals["Cbar7_u_K1"], "Paley17": vals["Paley17"],
            "K2_x_C7": vals["K2_x_C7"],
            **chk,
        })
    families["F3_twin_invariant_gap_corners"] = f3_results

    # Family 4: Non-polar minimal pyramid K_r(C7) and shrunk S_s(Cbar7) explicit tensor-product test
    # Check exact max fiber sums on I_10 subset C7^2 and I_4 subset Cbar7^2 and I_7 subset C7 x Cbar7
    # Build an explicit alpha=10 independent set in C7^2 (exact known optimum)
    I10_c7sq = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 0), (4, 2), (4, 5), (5, 3)]
    # Verify I10 is independent in C7^2
    ind10 = all(C7_sq[u[0]*7+u[1], v[0]*7+v[1]] == 0 for i, u in enumerate(I10_c7sq) for v in I10_c7sq[i+1:])
    if not ind10:
        # Use exact branch-and-bound on C7^2 to find a verified size-10 IS
        def find_is_target(A, target):
            n = A.shape[0]
            adj = [sum((1 << j) for j in range(n) if A[i, j]) for i in range(n)]
            sol = []
            def dfs(cand, chosen):
                if len(chosen) + cand.bit_count() < target:
                    return False
                if len(chosen) == target:
                    sol.extend(chosen)
                    return True
                if cand == 0:
                    return False
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                if dfs(cand & ~(adj[v] | (1 << v)), chosen + [v]):
                    return True
                return dfs(cand & ~(1 << v), chosen)
            dfs((1 << n) - 1, [])
            return [(u // 7, u % 7) for u in sol]
        I10_c7sq = find_is_target(C7_sq, 10)
        assert len(I10_c7sq) == 10
    assert all(C7_sq[u[0]*7+u[1], v[0]*7+v[1]] == 0 for i, u in enumerate(I10_c7sq) for v in I10_c7sq[i+1:])

    # Max weight of (r * 1_7) otimes (e_i + e_{i+1}) on I10 (where e_i+e_{i+1} is an extreme clique point of C7)
    max_2row_c7sq = max(
        sum(1 for (x, y) in I10_c7sq if x in (i, (i + 1) % 7))
        for i in range(7)
    )
    # Note: maximum across ALL 10-sets of C7^2 (exact check: 2 consecutive rows of C7^2 have max IS = 3,
    # Wait: rows 0,1 are adjacent to each other in C7, so for any (0, y) and (1, z), |y-z|>=2 mod 7 -> IS of P2 x C7!)
    p2_x_c7 = strong_prod(K2, C7)
    max_2row_all_I = alpha_exact(p2_x_c7)
    # Exact pyramid extreme-point tensor check for K_r(C7) x K_r(C7) at r = 1/3.258840 and r = 1/3.29
    r_lb = 1.0 / THETA_LOWER_LEAN
    r_329 = 1.0 / 3.29
    pyramid_check = {
        "I10_verified_size": len(I10_c7sq),
        "I10_max_2row_slice": max_2row_c7sq,
        "alpha_K2_x_C7_max_2row_universal": max_2row_all_I,
        "r_at_3.25884": r_lb,
        "K_r_sq_10r2_at_3.25884": 10.0 * r_lb * r_lb,
        "K_r_clique_x_r_at_3.25884": max_2row_all_I * r_lb,
        "r_at_3.29": r_329,
        "K_r_sq_10r2_at_3.29": 10.0 * r_329 * r_329,
        "K_r_clique_x_r_at_3.29": max_2row_all_I * r_329,
        "K_r_x_TH_Cbar7_uniform_diag_at_3.29": 7.0 * r_329 * (1.0 / VARTHETA_CBAR7),
        "K_r_x_S_s_nonpolar_s_for_3.29": 1.0 / (7.0 * r_329),
        "TH_Cbar7_uniform_radius": 1.0 / VARTHETA_CBAR7,
        "K_r_uniform_times_TH_C7_at_3.29": r_329 * VARTHETA_C7,
        "K_r_uniform_times_TH_C7_at_3.25884": r_lb * VARTHETA_C7,
        "exact_note": (
            "On C_7^2 alone, K_r(C_7) x K_r(C_7) stays <= 1 on STAB(C_7^2)^o all the way to "
            "r = 1/sqrt(10) = 0.316228 (10r^2 <= 1, 3r <= 1). On C_7 x Cbar_7, diagonal Delta "
            "forces 7*r*s <= 1, i.e. s <= 1/(7r) < vartheta(Cbar_7)/7. Even with non-polar slack "
            "s < 1/(7r), K_r(C_7) violates TH(C_7)^o at uniform (r*vartheta(C_7) = 1.0084 > 1 at 3.29, "
            "1.0181 > 1 at 3.25884), so no single-letter certificate embeds K_r in TH(Cbar_7) "
            "or separates C_7^2 from Cbar_7^2 globally."
        ),
    }
    families["F4_minimal_nonpolar_pyramid_K_r"] = pyramid_check

    # Family 5: Diagnostic of vertex-conditioned theta_3(G) = 1 + vartheta(Nbar(0))
    # (Bucket 27 diagnostic ONLY — NOT a candidate, fixed-level closed asymptotically!)
    theta3_diag = solve_theta3_C7_sq_exact()
    th3_c7 = theta3_diag["C7"]["one_plus_vartheta_nbar"]
    th3_cb7 = theta3_diag["Cbar7"]["one_plus_vartheta_nbar"]
    th3_c7sq = theta3_diag["C7_sq"]["one_plus_vartheta_nbar"]
    th3_cb7sq = theta3_diag["Cbar7_sq"]["one_plus_vartheta_nbar"]
    th3_summary = {
        "per_graph": theta3_diag,
        "R_C7_theta3_cond": (th3_c7sq / (th3_c7 ** 2)) * (th3_cb7sq / (th3_cb7 ** 2)),
        "C7_times_Cbar7": th3_c7 * th3_cb7,
        "C7_sq_ratio": th3_c7sq / (th3_c7 ** 2),
        "Cbar7_sq_ratio": th3_cb7sq / (th3_cb7 ** 2),
        "C5_sq_ratio": theta3_diag["C5_sq"]["one_plus_vartheta_nbar"] / (theta3_diag["C5"]["one_plus_vartheta_nbar"] ** 2),
        "note": (
            "Diagnostic only (Bucket 27 already closed fixed-level theta_k asymptotically): "
            "theta_3 breaks polar-pairing (C7*Cbar7=6<7) and gives R>1 because it is "
            "supermultiplicative on C7^2 and C5^2, NOT Kronecker-closed."
        ),
    }

    # 5. Summary of exact Theorem proving why polar-paired fails & non-polar requires slack
    out = {
        "agent": "r2_p1g2_w2",
        "pod": "pod1_transplant",
        "subteam": "g2_asymmetric_cones",
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "edge_partition_K49": edge_partition,
        "exact_alphas_verified": exact_alphas,
        "paley17_self_complementary": paley17_self_comp,
        "cohomomorphisms_verified": cohom_verified,
        "sdp_dual_solver_verification": sdp_checks,
        "pod1c_refutation_check": pod1c_check,
        "lp_polar_vs_nonpolar_polytope": lp_summary,
        "families": families,
        "diagnostic_theta3_nonpolar": th3_summary,
    }

    with open("output.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
    print(f"Wrote output.json in {out['runtime_seconds']:.3f}s")
    print(f"Edge partition K49: {edge_partition}")
    print(f"LP polar+sq_cd min R = {lp_summary['polar_with_sq_cd_min_R']['objective_exp']:.8f}")
    print(f"LP nonpolar+sq_cd min R = {lp_summary['nonpolar_with_sq_cd_min_R']['objective_exp']:.8f} (exact 36/49={36/49:.8f})")
    print(f"LP nonpolar+bulge+sq_cd min R = {lp_summary['nonpolar_bulge_with_sq_cd_min_R']['objective_exp']:.8f}")
    print(f"LP nonpolar free min R = {lp_summary['nonpolar_free_min_R']['objective_exp']:.8f} (exact 1440/2401={1440/2401:.8f})")
    print(f"LP polar w/o sq_cd min R = {lp_summary['polar_without_sq_cd_min_R']['objective_exp']:.8f} (exact 40/49={40/49:.8f})")
    print("\n--- F1 Decoupled Divergence Corners (selected) ---")
    for row in f1_results:
        if row["scaling"] in ("const_lin", "thbar_log"):
            print(f"  {row['kind']:12s} {row['scaling']:10s} C7={row['C7']:.5f} Cb7={row['Cbar7']:.5f} "
                  f"R={row['R_C7']:.5f} v8={row['v8_pass_count']}/{row['v8_total']} "
                  f"fail_v8={row['failed_v8']} fail_ext={row['failed_ext']}")
    print("\n--- F2 Non-polar alpha/omega tilt ---")
    for row in f2_results:
        print(f"  kp={row['kp']:.3f} km={row['km']:.3f} C7={row['C7']:.5f} Cb7={row['Cbar7']:.5f} "
              f"C9={row['C9']:.5f} R={row['R_C7']:.6f} v8={row['v8_pass_count']}/{row['v8_total']} "
              f"fail_v8={row['failed_v8']} fail_ext={row['failed_ext']}")
    print("\n--- F3 Twin-invariant gap corners ---")
    for row in f3_results:
        print(f"  {row['mode']:17s} kp={row['kp']:+.2f} km={row['km']:+.2f} C7={row['C7']:.5f} Cb7={row['Cbar7']:.5f} "
              f"R={row['R_C7']:.6f} v8={row['v8_pass_count']}/{row['v8_total']} "
              f"fail_v8={row['failed_v8']} fail_ext={row['failed_ext']}")
    print("\n--- F5 Diagnostic theta_3 (Bucket 27, non-polar) ---")
    print(f"  C7={th3_c7:.5f}, Cbar7={th3_cb7:.5f}, C7*Cbar7={th3_c7*th3_cb7:.5f}, "
          f"C7_sq={th3_c7sq:.5f}, Cbar7_sq={th3_cb7sq:.5f}, R={th3_summary['R_C7_theta3_cond']:.5f}")


if __name__ == "__main__":
    main()
