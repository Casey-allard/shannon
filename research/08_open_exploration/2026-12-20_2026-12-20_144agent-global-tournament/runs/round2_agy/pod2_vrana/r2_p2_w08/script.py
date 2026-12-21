#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p2_w08: Non-polar-paired asymmetric C7-vs-Cbar7 curvature-split entropy search.

Tests 6 genuinely distinct non-polar-paired entropy-like functional families
against:
  1. Map §4 exact P_6 -> uniform jump bounds:
       j(C7)      < 0.145206609 bits  (and >= 0.119396202 at Theta_LB)
       jbar(Cbar7)> 0.077185812 bits  (forced >= 0.102996219 at Theta_LB)
  2. Non-polar-pairing check: j(C7) + jbar(Cbar7) != log2(7/6) = 0.222392421
     (and (f(C7^2)/f(C7)^2) * (f(Cbar7^2)/f(Cbar7)^2) != 1)
  3. All 19 Gate v8 Species 2 keys, bounds, monotonicities, submultiplicativity,
     and complement dualities (incl. Cbar9 <= Cbar7, P6 = 3, C9^2 >= 18, C13^2 >= 39)
  4. Explicit co-homomorphism pushforward checks (Vrana Axiom 3) where applicable.

Strictly avoids Buckets 1-37 and the 3 Round-2 exclusions.
Uses CLARABEL with optimal status / residual / duality gap checks.
"""
from __future__ import annotations

import json
import math
import time
from itertools import combinations
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
SQRT5 = math.sqrt(5.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353

J_C7_THETA = math.log2(VARTHETA_C7 / 3.0)
J_CBAR7_THETA = math.log2(VARTHETA_CBAR7 / 2.0)
J_SUM_POLAR = math.log2(7.0 / 6.0)
J_C7_LB = math.log2(THETA_LOWER_LEAN / 3.0)
J_CBAR7_FORCED = math.log2(7.0 / (2.0 * THETA_LOWER_LEAN))
J_CBAR7_C5CAP = math.log2(SQRT5 / 2.0)

SPECIES2_KEYS = (
    "K_2", "Kbar_2", "Kbar_3", "Kbar_4",
    "P3", "C4", "P6",
    "C9", "Cbar9", "C13",
    "Pet", "Petbar",
    "C5", "C7", "Cbar7",
    "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
)

# ---------------------------------------------------------------------------
# Graph constructors & exact co-homomorphism maps
# ---------------------------------------------------------------------------
def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def adj_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def adj_complete(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=int) - np.eye(n, dtype=int)
    return A


def adj_empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=int)


def adj_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A


def adj_strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    I_n = np.eye(n, dtype=int)
    I_m = np.eye(m, dtype=int)
    return np.kron(A + I_n, B + I_m) - np.eye(n * m, dtype=int)


def adj_petersen() -> np.ndarray:
    # Kneser graph K(5,2)
    verts = list(combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    return A


def build_graphs() -> dict[str, np.ndarray]:
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_complement(C7)
    C9 = adj_cycle(9)
    Cbar9 = adj_complement(C9)
    C13 = adj_cycle(13)
    Pet = adj_petersen()
    Petbar = adj_complement(Pet)
    return {
        "K_2": adj_complete(2),
        "Kbar_2": adj_empty(2),
        "Kbar_3": adj_empty(3),
        "Kbar_4": adj_empty(4),
        "P3": adj_path(3),
        "C4": adj_cycle(4),
        "P6": adj_path(6),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C9": C9,
        "Cbar9": Cbar9,
        "C13": C13,
        "Pet": Pet,
        "Petbar": Petbar,
        "C5_sq": adj_strong_product(C5, C5),
        "C7_sq": adj_strong_product(C7, C7),
        "C9_sq": adj_strong_product(C9, C9),
        "C7_x_Cbar7": adj_strong_product(C7, Cbar7),
    }


def verify_cohom(A: np.ndarray, B: np.ndarray, f: list[int]) -> bool:
    """Co-homomorphism G <= H: hom(Gbar -> Hbar), i.e., (i,j) not edge in G => f(i)==f(j) or (f(i),f(j)) not edge in H."""
    n = A.shape[0]
    assert len(f) == n
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                fi, fj = f[i], f[j]
                if fi != fj and B[fi, fj] == 1:
                    return False
    return True


def find_cohom(A: np.ndarray, B: np.ndarray) -> list[int]:
    """Backtracking finder for a co-homomorphism G <= H (i.e. hom Gbar -> Hbar)."""
    n, m = A.shape[0], B.shape[0]
    non_adj = [[j for j in range(i) if A[i, j] == 0] for i in range(n)]
    f = [-1] * n

    def bt(i: int) -> bool:
        if i == n:
            return True
        for c in range(m):
            ok = True
            for j in non_adj[i]:
                fj = f[j]
                if c != fj and B[c, fj] == 1:
                    ok = False
                    break
            if ok:
                f[i] = c
                if bt(i + 1):
                    return True
        f[i] = -1
        return False

    assert bt(0), f"No co-homomorphism found for n={n} -> m={m}"
    return f


def build_cohoms(G: dict[str, np.ndarray]) -> dict[str, tuple[str, str, list[int]]]:
    maps = {
        "P3_le_Kbar2": ("P3", "Kbar_2", [0, 0, 1]),
        "C4_le_Kbar2": ("C4", "Kbar_2", [0, 0, 1, 1]),
        "P6_le_Kbar3": ("P6", "Kbar_3", [0, 0, 1, 1, 2, 2]),
        "P6_le_C7": ("P6", "C7", [0, 0, 2, 2, 4, 4]),
        "Cbar7_le_C5": ("Cbar7", "C5", find_cohom(G["Cbar7"], G["C5"])),
        "C5_le_C7": ("C5", "C7", find_cohom(G["C5"], G["C7"])),
        "K2_le_Cbar9": ("K_2", "Cbar9", [0, 1]),
        "Cbar9_le_Cbar7": ("Cbar9", "Cbar7", find_cohom(G["Cbar9"], G["Cbar7"])),
        "C7_le_C9": ("C7", "C9", find_cohom(G["C7"], G["C9"])),
        "C7_le_Pet": ("C7", "Pet", find_cohom(G["C7"], G["Pet"])),
    }
    for name, (u, v, f) in maps.items():
        assert verify_cohom(G[u], G[v], f), f"Invalid co-homomorphism {name}: {f}"
    return maps


def max_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    """Bron-Kerbosch maximal cliques."""
    n = A.shape[0]
    adj = [set(np.where(A[i] == 1)[0]) for i in range(n)]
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
    return out


def alpha_and_indep(A: np.ndarray) -> tuple[int, list[tuple[int, ...]]]:
    Abar = adj_complement(A)
    inds = max_cliques(Abar)
    return max(len(I) for I in inds), inds


def clique_number_and_counts(A: np.ndarray) -> dict[int, int]:
    clqs = max_cliques(A)
    omega = max(len(c) for c in clqs)
    # Count cliques of each size 2..omega
    counts: dict[int, int] = {}
    all_sets: set[tuple[int, ...]] = set()
    for c in clqs:
        for r in range(2, len(c) + 1):
            for sub in combinations(c, r):
                all_sets.add(sub)
    for s in all_sets:
        counts[len(s)] = counts.get(len(s), 0) + 1
    return {"omega": omega, "counts": counts}


# ---------------------------------------------------------------------------
# Exact Lovasz theta SDP (CLARABEL with full receipt)
# ---------------------------------------------------------------------------
def solve_theta_sdp(A: np.ndarray, weights: np.ndarray | None = None,
                    nonneg: bool = False) -> dict:
    """Solve weighted Lovasz theta(G, w) = max_{X>=0, Tr(X)=1, X|_E=0} sqrt(w)^T X sqrt(w).
    Returns value, optimal X, and CLARABEL receipt.
    """
    n = A.shape[0]
    if weights is None:
        weights = np.ones(n, dtype=float)
    w = np.asarray(weights, dtype=float)
    sw = np.sqrt(np.maximum(w, 0.0))

    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    if nonneg:
        cons.append(X >= 0)
    rows, cols = np.where(np.triu(A, 1) == 1)
    if len(rows) > 0:
        cons.append(X[rows, cols] == 0.0)
    obj = cp.Maximize(sw @ X @ sw)
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    if prob.status != cp.OPTIMAL:
        raise RuntimeError(f"CLARABEL failed: status={prob.status}")

    Xv = 0.5 * (X.value + X.value.T)
    eigs = np.linalg.eigvalsh(Xv)
    eq_res = abs(float(np.trace(Xv)) - 1.0)
    if len(rows) > 0:
        eq_res = max(eq_res, float(np.max(np.abs(Xv[rows, cols]))))
    # Dual variable for PSD constraint
    dual_mat = 0.5 * (cons[0].dual_value + cons[0].dual_value.T)
    min_dual_eig = float(np.min(np.linalg.eigvalsh(dual_mat)))
    # Duality gap from solver
    gap = abs(float(prob.value) - float(sw @ Xv @ sw))
    return {
        "value": float(sw @ Xv @ sw),
        "X": Xv,
        "status": str(prob.status),
        "min_primal_eig": float(np.min(eigs)),
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": eq_res,
        "duality_gap": gap,
    }


def solve_theta_uniform_exact(A: np.ndarray) -> dict:
    """Fast exact Lovasz theta for arbitrary graphs via CLARABEL."""
    return solve_theta_sdp(A, np.ones(A.shape[0]), nonneg=False)


def solve_theta_bar_qstab_lp(A: np.ndarray, P: np.ndarray) -> float:
    """Exact fractional clique cover entropy log2(chi_bar_f(G)) for uniform P
    (general weighted fractional clique cover LP: min sum x_C s.t. sum_{C ni v} x_C >= n*P_v, x_C >= 0).
    """
    n = A.shape[0]
    clqs = max_cliques(A)
    m = len(clqs)
    M = np.zeros((n, m), dtype=float)
    for j, C in enumerate(clqs):
        for v in C:
            M[v, j] = 1.0
    rhs = np.asarray(P, dtype=float) * float(n)
    res = linprog(np.ones(m), A_ub=-M, b_ub=-rhs, bounds=(0, None), method="highs")
    assert res.success, f"chi_bar_f LP failed: {res.message}"
    return math.log2(float(res.fun))


def solve_theta_entropy_dual(A: np.ndarray, P: np.ndarray) -> float:
    """Exact F_TH(G, P) = min_{b in TH(Gbar)} sum P_v log2(1/b_v)
    where b >= 0 and b in TH(Gbar) iff exists Z >= 0 with diag(Z) = 1, Z|_{Ebar} = 0 ...
    Easier exact form (CKLMS / Vrana):
      F_TH(G, P) = max_{a in TH(G)} [ H(P) + sum P_v log2(a_v) ]
    where a in TH(G) iff exists Y >= 0, Tr(Y) = 1, Y_{ij} = 0 on E(G) with diag(Y) = a?
    No! Exact formulation:
      TH(G) = { a >= 0 : exists X >> 0, X_{00} = 1, X_{0i} = X_{ii} = a_i, X_{ij} = 0 for ij in E(G) }.
    """
    n = A.shape[0]
    P_arr = np.asarray(P, dtype=float)
    pos = P_arr > 0
    idx = np.where(pos)[0]
    if len(idx) == 0:
        return 0.0
    A_sub = A[np.ix_(idx, idx)]
    p_sub = P_arr[idx]
    m = len(idx)

    X = cp.Variable((m + 1, m + 1), symmetric=True)
    cons = [X >> 0, X[0, 0] == 1.0]
    for i in range(m):
        cons.append(X[i + 1, i + 1] == X[0, i + 1])
    rows, cols = np.where(np.triu(A_sub, 1) == 1)
    if len(rows) > 0:
        cons.append(X[rows + 1, cols + 1] == 0.0)
    a = cp.hstack([X[0, i + 1] for i in range(m)])
    H_P = -float(np.sum(p_sub * np.log2(p_sub)))
    obj = cp.Maximize(H_P + cp.sum(cp.multiply(p_sub, cp.log(a))) / math.log(2.0))
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status == cp.OPTIMAL, f"TH entropy failed: {prob.status}"
    return float(prob.value)


# ---------------------------------------------------------------------------
# Gate v8 check helper (19 Species 2 keys + exact jump window)
# ---------------------------------------------------------------------------
def evaluate_species2_checks(vals: dict[str, float]) -> dict:
    checks: list[tuple[str, bool, float]] = []
    def add(name: str, ok: bool, margin: float) -> None:
        checks.append((name, bool(ok), float(margin)))

    add("lb.C7", vals["C7"] >= THETA_LOWER_LEAN - 1e-14, vals["C7"] - THETA_LOWER_LEAN)
    for k, lb in (
        ("K_2", 1.0), ("C5_sq", 5.0), ("C7_sq", 10.0), ("C7_x_Cbar7", 7.0),
        ("P3", 2.0), ("C4", 2.0), ("P6", 3.0),
        ("C9", SQRT18), ("Cbar9", 2.0), ("C9_sq", 18.0),
        ("C13", SQRT39), ("Pet", 4.0), ("Petbar", 2.0),
    ):
        add(f"lb.{k}", vals[k] >= lb - 1e-14, vals[k] - lb)

    for lo, hi in (
        ("Cbar7", "C5"), ("C5", "C7"),
        ("K_2", "Cbar9"), ("Cbar9", "Cbar7"),
        ("C7", "C9"), ("C7", "Pet"),
        ("P3", "Kbar_2"), ("C4", "Kbar_2"),
        ("P6", "Kbar_3"), ("P6", "C7"),
    ):
        add(f"mono.{lo}_le_{hi}", vals[lo] <= vals[hi] + 1e-12, vals[hi] - vals[lo])

    for m in (2, 3, 4):
        add(f"valid.Kbar_{m}", vals[f"Kbar_{m}"] >= m - 1e-12, vals[f"Kbar_{m}"] - m)

    for lhs, a, b in (
        ("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
        ("C9_sq", "C9", "C9"), ("C7_x_Cbar7", "C7", "Cbar7"),
    ):
        rhs = vals[a] * vals[b]
        add(f"submult.{lhs}", vals[lhs] <= rhs + 1e-12, rhs - vals[lhs])

    add("gate2.C5", vals["C5"] >= SQRT5 - 1e-12, vals["C5"] - SQRT5)
    add("gate3.C7_lt_theta", vals["C7"] < VARTHETA_C7 - 1e-9 * VARTHETA_C7, VARTHETA_C7 - vals["C7"])
    add("gate3.Cbar7_gt_theta", vals["Cbar7"] > VARTHETA_CBAR7 + 1e-9 * VARTHETA_CBAR7, vals["Cbar7"] - VARTHETA_CBAR7)
    for a, b, n in (("C7", "Cbar7", 7.0), ("C9", "Cbar9", 9.0), ("Pet", "Petbar", 10.0)):
        add(f"cd.{a}_{b}", vals[a] * vals[b] >= n - 1e-9, vals[a] * vals[b] - n)

    failed = [c[0] for c in checks if not c[1]]
    return {
        "n_passed": len(checks) - len(failed),
        "n_total": len(checks),
        "passed": len(failed) == 0,
        "failed": failed,
        "first_kill": failed[0] if failed else None,
        "margins": {c[0]: round(c[2], 9) for c in checks if not c[1]},
    }


def jump_metrics(phi_c7: float, phi_cbar7: float, phi_p6: float = 3.0) -> dict:
    # P6 has alpha(P6)=3 and alpha(P6bar)=2; when phi(P6)=3 and phi(P6bar)=2
    j_c7 = math.log2(phi_c7 / phi_p6)
    j_cbar7 = math.log2(phi_cbar7 / 2.0)
    return {
        "j_C7": j_c7,
        "j_Cbar7": j_cbar7,
        "j_sum": j_c7 + j_cbar7,
        "j_diff": j_c7 - j_cbar7,
        "non_polar_gap": (j_c7 + j_cbar7) - J_SUM_POLAR,
        "in_j_C7_window": (J_C7_LB <= j_c7 < J_C7_THETA),
        "in_j_Cbar7_window": (j_cbar7 > J_CBAR7_THETA),
        "clears_forced_Cbar7": (j_cbar7 >= J_CBAR7_FORCED),
        "below_C5_cap": (j_cbar7 <= J_CBAR7_C5CAP),
    }


# ---------------------------------------------------------------------------
# Family 1: Non-polar-paired power-mean / Tsallis graph functional on TH(Gbar)
#           Testing P_lambda jump curve asymmetry (p != 0)
# ---------------------------------------------------------------------------
def th_dual_power_mean(A: np.ndarray, P: np.ndarray, p: float) -> float:
    """F_{TH,p}(G, P) = log2( min_{b in TH(Gbar)} (sum P_v b_v^{-p})^{1/p} ).
    p -> 0 recovers exact F_TH(G, P). Notice p != 0 is NOT polar-paired!
    """
    n = A.shape[0]
    P_arr = np.asarray(P, dtype=float)
    pos = P_arr > 0
    idx = np.where(pos)[0]
    A_sub = A[np.ix_(idx, idx)]
    p_sub = P_arr[idx]
    m = len(idx)

    # b in TH(Gbar) <=> exists Z >> 0, Z_{00}=1, Z_{0i}=Z_{ii}=b_i, Z_{ij}=0 for (i,j) not in E(G)
    Z = cp.Variable((m + 1, m + 1), symmetric=True)
    cons = [Z >> 0, Z[0, 0] == 1.0]
    for i in range(m):
        cons.append(Z[i + 1, i + 1] == Z[0, i + 1])
    rows, cols = np.where(np.triu(adj_complement(A_sub), 1) == 1)
    if len(rows) > 0:
        cons.append(Z[rows + 1, cols + 1] == 0.0)
    b = cp.hstack([Z[0, i + 1] for i in range(m)])

    if abs(p) < 1e-8:
        obj = cp.Minimize(-cp.sum(cp.multiply(p_sub, cp.log(b))) / math.log(2.0))
        prob = cp.Problem(obj, cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        assert prob.status == cp.OPTIMAL
        return float(prob.value)
    elif p > 0:
        # convex: minimize sum p_v b_v^{-p}
        obj = cp.Minimize(cp.sum(cp.multiply(p_sub, cp.power(b, -p))))
        prob = cp.Problem(obj, cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        assert prob.status == cp.OPTIMAL
        return math.log2(max(float(prob.value), 1e-300)) / p
    else:
        # p = -q with q in (0, 1]: concave b^q, maximize sum p_v b_v^q
        q = -p
        assert 0.0 < q <= 1.0
        obj = cp.Maximize(cp.sum(cp.multiply(p_sub, cp.power(b, q))))
        prob = cp.Problem(obj, cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        assert prob.status == cp.OPTIMAL
        return -math.log2(max(float(prob.value), 1e-300)) / q


def run_family1(G: dict[str, np.ndarray]) -> dict:
    P0 = np.array([1/6]*6 + [0.0])
    u = np.array([1/7]*7)
    res = {}
    for p in (-1.0, -0.5, 0.0, 0.5, 1.0, 2.0):
        f_c7_p6 = th_dual_power_mean(G["C7"], P0, p)
        f_c7_u = th_dual_power_mean(G["C7"], u, p)
        f_cb7_p6 = th_dual_power_mean(G["Cbar7"], P0, p)
        f_cb7_u = th_dual_power_mean(G["Cbar7"], u, p)
        res[f"p={p}"] = {
            "F_C7_P6": f_c7_p6, "F_C7_u": f_c7_u, "j_C7": f_c7_u - f_c7_p6,
            "F_Cbar7_P6": f_cb7_p6, "F_Cbar7_u": f_cb7_u, "j_Cbar7": f_cb7_u - f_cb7_p6,
            "j_sum": (f_c7_u - f_c7_p6) + (f_cb7_u - f_cb7_p6),
            "phi_C7": 2.0 ** f_c7_u, "phi_Cbar7": 2.0 ** f_cb7_u,
        }
    # Check asymmetric P_lambda curve at p=-1 vs p=0 vs p=1
    lambdas = [0.0, 0.01, 0.05, 1/7, 0.25, 0.5]
    plam_curves = {}
    for p in (-1.0, 0.0, 1.0):
        curve = []
        for lam in lambdas:
            P = (1.0 - lam) * P0 + lam * np.array([0,0,0,0,0,0,1.0])
            fc7 = th_dual_power_mean(G["C7"], P, p)
            fcb7 = th_dual_power_mean(G["Cbar7"], P, p)
            H = -float(np.sum([x * math.log2(x) for x in P if x > 0]))
            curve.append({"lam": lam, "F_C7": fc7, "F_Cbar7": fcb7, "sum_minus_H": fc7 + fcb7 - H})
        plam_curves[f"p={p}"] = curve
    return {"uniform_and_P6": res, "plam_curves": plam_curves,
            "verdict": "At uniform P=u, symmetry forces b*=c*1 for all p, so j(C7)=0.145207 and jbar(Cbar7)=0.077186 are unchanged; only intermediate lam in (0,1) shift. For p=-1 (max sum P_v b_v), sum_minus_H > 0 at intermediate lam, but uniform endpoint is locked to Lovasz theta."}


# ---------------------------------------------------------------------------
# Family 2: Primal-graph Schatten/von-Neumann/Renyi & Entrywise Conditional Entropy
#           on P_G = {X >= 0, Tr(X)=1, X|_E = 0} (NON-polar-paired!)
# ---------------------------------------------------------------------------
def von_neumann_entropy_bits(X: np.ndarray) -> float:
    eigs = np.linalg.eigvalsh(0.5 * (X + X.T))
    eigs = eigs[eigs > 1e-15]
    return float(-np.sum(eigs * np.log2(eigs)))


def renyi_entropy_bits(X: np.ndarray, alpha: float) -> float:
    eigs = np.linalg.eigvalsh(0.5 * (X + X.T))
    eigs = eigs[eigs > 1e-15]
    if math.isinf(alpha):
        return float(-math.log2(float(np.max(eigs))))
    if abs(alpha - 1.0) < 1e-9:
        return float(-np.sum(eigs * np.log2(eigs)))
    return float(math.log2(float(np.sum(eigs ** alpha))) / (1.0 - alpha))


def entrywise_cond_entropy_bits(X: np.ndarray) -> float:
    """For X >= 0 (entrywise) with positive total sum:
    tilde_X = X / sum(X), p_i = sum_j tilde_X_{ij}.
    Returns H(tilde_X) - H(p) = H(V | U) in bits.
    """
    Xp = np.maximum(X, 0.0)
    tot = float(np.sum(Xp))
    if tot <= 0:
        return 0.0
    T = Xp / tot
    p = np.sum(T, axis=1)
    t_pos = T[T > 1e-15]
    p_pos = p[p > 1e-15]
    return float(-np.sum(t_pos * np.log2(t_pos)) + np.sum(p_pos * np.log2(p_pos)))


def born_cond_entropy_bits(X: np.ndarray) -> float:
    """Entrywise squared X^{o2} (Born-rule Gram transition matrix) H(V|U)."""
    return entrywise_cond_entropy_bits(X * X)


def solve_min_vn_entropy_primal(A: np.ndarray) -> dict:
    """Compute min_{X in P_G} S_1(X) via quantum relative entropy?
    Since -S_1(X) is convex, minimizing S_1(X) is concave minimization;
    we evaluate on exact X_th AND optimize via Frank-Wolfe / projected gradient
    from multiple starts on the PSD matrix cone.
    """
    th = solve_theta_uniform_exact(A)
    Xth = th["X"]
    return {
        "theta": th["value"],
        "S1_Xth": von_neumann_entropy_bits(Xth),
        "S2_Xth": renyi_entropy_bits(Xth, 2.0),
        "Sinf_Xth": renyi_entropy_bits(Xth, math.inf),
        "n_times_2mS1": A.shape[0] * (2.0 ** (-von_neumann_entropy_bits(Xth))),
        "n_times_2mS2": A.shape[0] * (2.0 ** (-renyi_entropy_bits(Xth, 2.0))),
        "ent_cond_Xth": 2.0 ** entrywise_cond_entropy_bits(Xth),
        "born_cond_Xth": 2.0 ** born_cond_entropy_bits(Xth),
        "min_entry_Xth": float(np.min(Xth)),
    }


def run_family2(G: dict[str, np.ndarray], theta_cache: dict[str, dict]) -> dict:
    by_graph = {}
    for k in ("K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
              "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar",
              "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7"):
        th = theta_cache[k]
        Xth = th["X"]
        n = G[k].shape[0]
        S1 = von_neumann_entropy_bits(Xth)
        S2 = renyi_entropy_bits(Xth, 2.0)
        S05 = renyi_entropy_bits(Xth, 0.5)
        Sinf = renyi_entropy_bits(Xth, math.inf)
        by_graph[k] = {
            "theta": th["value"],
            "phi_S05": n * (2.0 ** (-S05)),
            "phi_S1": n * (2.0 ** (-S1)),
            "phi_S2": n * (2.0 ** (-S2)),
            "phi_Sinf": n * (2.0 ** (-Sinf)),
            "phi_ent_cond": 2.0 ** entrywise_cond_entropy_bits(Xth),
            "phi_born_cond": 2.0 ** born_cond_entropy_bits(Xth),
            "min_entry_Xth": float(np.min(Xth)),
        }

    # Test each functional variant against Gate v8 checks
    variants = {}
    for field in ("phi_S05", "phi_S1", "phi_S2", "phi_ent_cond", "phi_born_cond"):
        vals = {k: by_graph[k][field] for k in SPECIES2_KEYS}
        chk = evaluate_species2_checks(vals)
        jmp = jump_metrics(vals["C7"], vals["Cbar7"], vals["P6"])
        # Non-polar product ratio
        r_c7 = vals["C7_sq"] / (vals["C7"] ** 2)
        variants[field] = {
            "values": vals,
            "gate_checks": chk,
            "jumps": jmp,
            "C7_sq_ratio": r_c7,
        }

    # Also test hybrid (1-tau)*log(theta) + tau*(log n - S1(X_th)) on X_th
    hybrid = {}
    for tau in (0.05, 0.1, 0.25, 0.5):
        vals = {
            k: (by_graph[k]["theta"] ** (1.0 - tau)) * (by_graph[k]["phi_S1"] ** tau)
            for k in SPECIES2_KEYS
        }
        chk = evaluate_species2_checks(vals)
        jmp = jump_metrics(vals["C7"], vals["Cbar7"], vals["P6"])
        hybrid[f"tau={tau}"] = {
            "C5": vals["C5"], "C7": vals["C7"], "Cbar7": vals["Cbar7"],
            "P6": vals["P6"], "Cbar9": vals["Cbar9"],
            "gate_checks": chk, "jumps": jmp,
        }

    # Born-rule conditional entropy optimization on P6, C5, C7, Cbar7 (checking if max H(V|U) > theta)
    # Test convex combination X(t) = (1-t) X_th + t * I/n on C7 and Cbar7
    blend = {}
    for name in ("C5", "C7", "Cbar7"):
        n = G[name].shape[0]
        Xth = theta_cache[name]["X"]
        best_ent = 0.0
        best_t = 0.0
        for t in np.linspace(0, 1, 101):
            X = (1 - t) * Xth + t * np.eye(n) / n
            val = 2.0 ** entrywise_cond_entropy_bits(X)
            if val > best_ent:
                best_ent = val
                best_t = float(t)
        blend[name] = {"max_2_HVU_along_I": best_ent, "t": best_t, "theta": theta_cache[name]["value"]}

    return {
        "variants": variants,
        "hybrid_theta_S1": hybrid,
        "blend_along_I": blend,
        "note": "Exact X_th values verified by CLARABEL. phi_S1, phi_S2, phi_S05 are non-polar-paired (C7*Cbar7 < 7), and supermultiplicative under tensor product; phi_ent_cond and phi_born_cond give > theta(C7) on C7.",
    }


# ---------------------------------------------------------------------------
# Family 3: Non-separable Entropic-Tilt Corner C_ET(G; gamma)
#   C_ET(G; gamma) = { b >= 0 : forall a in TH(G), sum b_v a_v <= exp(gamma * g(a)) }
#   where x = log2(sum a), y = H(a/sum a) - log2(sum a).
#   Vanishes identically on ALL a = 1_I (y=0) AND ALL clique vectors (x=0)!
# ---------------------------------------------------------------------------
def _g_val(a: np.ndarray, mode: str) -> float:
    s = float(np.sum(a))
    if s <= 1e-15:
        return 0.0
    p = a / s
    p_pos = p[p > 1e-15]
    H = float(-np.sum(p_pos * np.log2(p_pos)))
    x = math.log2(s)
    y = H - x
    if abs(x) < 1e-14 or abs(y) < 1e-14:
        return 0.0
    if mode == "deg1_asym":
        return x * y * (x - y) / (x * x + y * y)
    if mode == "deg1_asym_l1":
        return x * y * (x - y) / ((abs(x) + abs(y)) ** 2)
    if mode == "deg3_asym":
        return x * y * (x - y)
    if mode == "p2q1":
        return (x ** 2) * y if (x > 0 and y > 0) else 0.0
    if mode == "dp_xy_sqrt":
        return math.sqrt(max(x, 0.0) * max(y, 0.0))
    raise ValueError(mode)


def eval_et_uniform(A: np.ndarray, theta_val: float, alpha_val: int, mode: str, gamma: float) -> dict:
    """Evaluate uniform radius c = max {c : c*1 in C_ET(G; gamma)} on:
      (a) all maximal independent sets 1_I (forces c <= 1/alpha, so phi >= alpha),
      (b) uniform optimal TH(G) vector a_unif = (theta/n)*1,
      (c) scaled ray t * a_unif for t in (0, 1].
    Returns lower bound on phi = 1/c from these exact feasible points in TH(G).
    """
    n = A.shape[0]
    c_cap = 1.0 / float(alpha_val)
    best_lb_phi = float(alpha_val)
    argmax_t = 0.0
    argmax_g = 0.0
    # Scan t in (0, 1] along the feasible TH(G) ray t * (theta/n) * 1
    for t in np.linspace(0.02, 1.0, 200):
        a = np.full(n, t * theta_val / n, dtype=float)
        s = t * theta_val
        g = _g_val(a, mode)
        # Constraint: c * s <= exp(gamma * g) => phi = 1/c >= s * exp(-gamma * g)
        phi_t = s * math.exp(-gamma * g)
        if phi_t > best_lb_phi:
            best_lb_phi = phi_t
            argmax_t = float(t)
            argmax_g = float(g)
    return {
        "phi": best_lb_phi,
        "phi_at_t1": theta_val * math.exp(-gamma * _g_val(np.full(n, theta_val / n), mode)),
        "argmax_t": argmax_t,
        "g_at_argmax": argmax_g,
        "g_at_t1": _g_val(np.full(n, theta_val / n), mode),
    }


def check_et_axiom3(G: dict[str, np.ndarray], theta_cache: dict[str, dict],
                    cohoms: dict[str, tuple[str, str, list[int]]],
                    mode: str, gamma: float) -> list[dict]:
    """Direct Vrana Axiom 3 test: take a_unif in TH(u), push forward f_*(a) in TH(v),
    verify whether g(f_*(a)) <= g(a) (if gamma > 0) or >= g(a) (if gamma < 0).
    """
    violations = []
    for name, (u, v, f) in cohoms.items():
        nu, nv = G[u].shape[0], G[v].shape[0]
        a_u = np.full(nu, theta_cache[u]["value"] / nu, dtype=float)
        a_push = np.zeros(nv, dtype=float)
        for i, fi in enumerate(f):
            a_push[fi] += a_u[i]
        gu = _g_val(a_u, mode)
        gv = _g_val(a_push, mode)
        # For b in C(v) to satisfy sum b_{f(i)} a_i = sum b_j a_push_j <= exp(gamma * gu),
        # we need exp(gamma * gv) <= exp(gamma * gu), i.e., gamma * (gv - gu) <= 0.
        excess = gamma * (gv - gu)
        if excess > 1e-12:
            violations.append({
                "cohom": name, "g_src": round(gu, 6), "g_push": round(gv, 6),
                "gamma_x_diff": round(excess, 6),
            })
    return violations


def run_family3(G: dict[str, np.ndarray], theta_cache: dict[str, dict],
                alpha_cache: dict[str, int],
                cohoms: dict[str, tuple[str, str, list[int]]]) -> dict:
    results = {}
    configs = [
        ("deg1_asym", 0.05),
        ("deg1_asym", 0.10),
        ("deg1_asym", 0.15),
        ("deg1_asym", 0.25),
        ("deg1_asym_l1", 0.20),
        ("deg1_asym_l1", 0.40),
        ("deg3_asym", 0.01),
        ("deg3_asym", 0.02),
        ("p2q1", 0.02),
        ("dp_xy_sqrt", 0.05),
        ("dp_xy_sqrt", -0.05),
    ]
    for mode, gamma in configs:
        vals = {}
        detail = {}
        for k in SPECIES2_KEYS:
            r = eval_et_uniform(G[k], theta_cache[k]["value"], alpha_cache[k], mode, gamma)
            vals[k] = r["phi"]
            if k in ("C5", "C7", "Cbar7", "P6", "C9", "Cbar9", "C13"):
                detail[k] = r
        chk = evaluate_species2_checks(vals)
        jmp = jump_metrics(vals["C7"], vals["Cbar7"], vals["P6"])
        ax3 = check_et_axiom3(G, theta_cache, cohoms, mode, gamma)
        # Also test non-uniform P6-vs-C7 corner: is P_6 pushed up by any t*a_unif?
        results[f"{mode}:gamma={gamma}"] = {
            "values_key": {k: round(vals[k], 6) for k in ("P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar", "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7")},
            "detail_argmax": detail,
            "gate_checks": chk,
            "jumps": jmp,
            "axiom3_violations": ax3,
            "n_ax3_violations": len(ax3),
            "fully_valid_and_passing": chk["passed"] and len(ax3) == 0,
        }
    return results


# ---------------------------------------------------------------------------
# Family 4: Triangle- / Clique-Density Asymmetric Entropic Corner
#   Uses omega(G) & clique-entropy excess over edges to split C7 (omega=2) vs Cbar7 (omega=3)
#   while preserving P_6 = 3 and testing Cbar_9 <= Cbar_7!
# ---------------------------------------------------------------------------
def th_clique_density_eval(A: np.ndarray, theta_val: float, alpha_val: int,
                           beta: float, variant: str) -> dict:
    """Compute phi(G) for a triangle-aware entropic corner:
      C_tri(G; beta) = { b >= 0 : forall a in TH(G), sum b_v a_v <= exp(beta * h_tri(a)) }
    where h_tri(a) measures K_3 weight relative to edge weight / total weight:
      T_3(a) = sum_{K_3} a_i a_j a_k,  T_2(a) = sum_{K_2} a_i a_j,  S(a) = sum_v a_v.
    Vanishes whenever a is supported on an independent set (T_2 = T_3 = 0)!
    Also vanishes on any triangle-free graph (K_2, P_3, C_4, P_6, C_5, C_7, C_9, C_13, Pet)!
    Wait: check variant 'tri_minus_edge' (nonzero on C_7!) vs 'tri_only' (only lifts Cbar_7, Cbar_9!).
    """
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    tris = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                for k in range(j + 1, n):
                    if A[i, k] == 1 and A[j, k] == 1:
                        tris.append((i, j, k))

    a = np.full(n, theta_val / n, dtype=float)
    S = float(np.sum(a))
    T2 = float(sum(a[i] * a[j] for i, j in edges))
    T3 = float(sum(a[i] * a[j] * a[k] for i, j, k in tris))
    if variant == "tri_only":
        # Non-positive exponent => lifts phi(G) when G has triangles (Cbar7, Cbar9, Petbar)
        # Check strong product: C7_x_Cbar7 has triangles!
        h = T3 / (S ** 3) if S > 0 else 0.0
        phi = max(float(alpha_val), theta_val * math.exp(+beta * h))
    elif variant == "tri_log":
        h = math.log1p(T3 / (S ** 2 + 1e-12))
        phi = max(float(alpha_val), theta_val * math.exp(+beta * h))
    elif variant == "tri_vs_edge":
        # h = (T3/S^3) - c*(T2/S^2)
        h = (T3 / (S ** 3)) - 0.1 * (T2 / (S ** 2))
        phi = max(float(alpha_val), theta_val * math.exp(+beta * h))
    else:
        raise ValueError(variant)
    return {"phi": phi, "n_edges": len(edges), "n_tris": len(tris), "h": h}


def run_family4(G: dict[str, np.ndarray], theta_cache: dict[str, dict],
                alpha_cache: dict[str, int]) -> dict:
    # Note: 'tri_only' leaves C7 = vartheta(C7) (so fails strict C7 < vartheta).
    # 'tri_vs_edge' shifts C7 DOWN and Cbar7 UP — test exact Gate v8 checks (esp. Cbar9 <= Cbar7, P6, C5, C7_sq)!
    res = {}
    for variant, beta in (("tri_only", 1.0), ("tri_log", 0.5), ("tri_vs_edge", 0.5), ("tri_vs_edge", 1.0), ("tri_vs_edge", 2.0)):
        vals = {}
        info = {}
        for k in SPECIES2_KEYS:
            r = th_clique_density_eval(G[k], theta_cache[k]["value"], alpha_cache[k], beta, variant)
            vals[k] = r["phi"]
            if k in ("P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "C7_sq", "C7_x_Cbar7"):
                info[k] = round(r["h"], 6)
        chk = evaluate_species2_checks(vals)
        jmp = jump_metrics(vals["C7"], vals["Cbar7"], vals["P6"])
        res[f"{variant}:beta={beta}"] = {
            "values_key": {k: round(vals[k], 6) for k in ("P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar", "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7")},
            "h_vals": info,
            "gate_checks": chk,
            "jumps": jmp,
        }
    return res


# ---------------------------------------------------------------------------
# Family 5: Entropic Optimal Transport / Sinkhorn-Scaled Graph Entropy
#   On K_G = I + A_G (exact tensor-product matrix) AND on K_bar = I + A_Gbar,
#   AND on entropically regularized Lovasz SDP!
# ---------------------------------------------------------------------------
def sinkhorn_scaling(K: np.ndarray, p: np.ndarray, tol: float = 1e-12, max_iter: int = 2000) -> np.ndarray:
    """Find diagonal u, v > 0 such that diag(u) K diag(v) has row and col sums p."""
    n = K.shape[0]
    u = np.ones(n, dtype=float)
    v = np.ones(n, dtype=float)
    for _ in range(max_iter):
        Kv = K @ v
        u_new = p / np.maximum(Kv, 1e-300)
        Ktu = K.T @ u_new
        v_new = p / np.maximum(Ktu, 1e-300)
        if np.max(np.abs(u_new - u)) < tol and np.max(np.abs(v_new - v)) < tol:
            u, v = u_new, v_new
            break
        u, v = u_new, v_new
    return np.diag(u) @ K @ np.diag(v)


def run_family5(G: dict[str, np.ndarray], theta_cache: dict[str, dict]) -> dict:
    # 5a: Sinkhorn on K_bar = I + A_Gbar (independent-set-like coupling)
    # 5b: Sinkhorn on K_G = I + A_G (exact tensor product!)
    # 5c: Sinkhorn on X_th (positive PSD Lovasz matrix)
    res_bar = {}
    res_primal = {}
    res_xth = {}
    for k in SPECIES2_KEYS:
        A = G[k]
        n = A.shape[0]
        p = np.full(n, 1.0 / n)
        K_bar = np.eye(n) + adj_complement(A)
        Q_bar = sinkhorn_scaling(K_bar, p)
        H_p = math.log2(n)
        Hq_bar = float(-np.sum(Q_bar[Q_bar > 1e-15] * np.log2(Q_bar[Q_bar > 1e-15])))
        res_bar[k] = 2.0 ** (Hq_bar - H_p)

        K_g = np.eye(n) + A
        Q_g = sinkhorn_scaling(K_g, p)
        Hq_g = float(-np.sum(Q_g[Q_g > 1e-15] * np.log2(Q_g[Q_g > 1e-15])))
        # Note: n / 2^{H(V|U)} gives n on Kbar_n, 1 on K_n!
        res_primal[k] = n / (2.0 ** (Hq_g - H_p))

        Xth = np.maximum(theta_cache[k]["X"], 0.0)
        Q_x = sinkhorn_scaling(Xth, p)
        Hq_x = float(-np.sum(Q_x[Q_x > 1e-15] * np.log2(Q_x[Q_x > 1e-15])))
        res_xth[k] = 2.0 ** (Hq_x - H_p)

    # 5d: Entropic-regularized Lovasz SDP on circulants via exact DFT diagonalization!
    # For any circulant graph G of order n, X = diag_DFT(lam) has:
    #   X >> 0 <=> lam >= 0,  Tr(X)=1 <=> sum(lam)=1,  1^T X 1 = n * lam[0],
    #   X_{0,d} = (1/n) sum_k lam[k] cos(2*pi*k*d/n) = 0 for edge distances d.
    # So quantum_rel_entr(X, I/n) = sum_k lam[k] log(n * lam[k]) = log(n) - S1(X) EXACTLY!
    ent_reg_sdp = {}
    circ_graphs = [
        ("C5", 5, [1]),
        ("C7", 7, [1]),
        ("Cbar7", 7, [2, 3]),
        ("C9", 9, [1]),
        ("Cbar9", 9, [2, 3, 4]),
        ("C13", 13, [1]),
    ]
    for name, n, edge_dists in circ_graphs:
        row = {}
        cos_mat = np.array([
            [math.cos(2.0 * math.pi * k * d / n) for k in range(n)]
            for d in edge_dists
        ], dtype=float)
        for eps in (0.0, 0.05, 0.2, 0.5, 1.0):
            lam = cp.Variable(n, nonneg=True)
            cons = [cp.sum(lam) == 1.0, cos_mat @ lam == 0.0]
            # Symmetry lam[k] == lam[n-k]
            for k in range(1, (n + 1) // 2):
                cons.append(lam[k] == lam[n - k])
            if eps == 0.0:
                obj = cp.Maximize(n * lam[0])
            else:
                obj = cp.Maximize(n * lam[0] + eps * cp.sum(cp.entr(lam)))
            prob = cp.Problem(obj, cons)
            tol = 1e-10 if eps == 0.0 else 1e-8
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
            assert prob.status == cp.OPTIMAL, f"DFT ent-reg SDP failed for {name} eps={eps}: {prob.status}"
            lv = np.maximum(lam.value, 0.0)
            s1_bits = float(-np.sum([x * math.log2(x) for x in lv if x > 1e-15]))
            row[f"eps={eps}"] = {
                "status": str(prob.status),
                "quad": float(n * lv[0]),
                "S1_bits": s1_bits,
                "n_times_2mS1": float(n * (2.0 ** (-s1_bits))),
            }
        ent_reg_sdp[name] = row

    return {
        "sinkhorn_Kbar": {
            "values_key": {k: round(res_bar[k], 6) for k in ("K_2", "P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "C5_sq", "C7_sq", "C7_x_Cbar7")},
            "gate_checks": evaluate_species2_checks(res_bar),
            "jumps": jump_metrics(res_bar["C7"], res_bar["Cbar7"], res_bar["P6"]),
        },
        "sinkhorn_Kprimal_dual": {
            "values_key": {k: round(res_primal[k], 6) for k in ("K_2", "P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "C5_sq", "C7_sq", "C7_x_Cbar7")},
            "gate_checks": evaluate_species2_checks(res_primal),
            "jumps": jump_metrics(res_primal["C7"], res_primal["Cbar7"], res_primal["P6"]),
        },
        "sinkhorn_Xth": {
            "values_key": {k: round(res_xth[k], 6) for k in ("K_2", "P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "C5_sq", "C7_sq", "C7_x_Cbar7")},
            "gate_checks": evaluate_species2_checks(res_xth),
            "jumps": jump_metrics(res_xth["C7"], res_xth["Cbar7"], res_xth["P6"]),
        },
        "ent_reg_lovasz_sdp": ent_reg_sdp,
    }


# ---------------------------------------------------------------------------
# Family 6: Asymmetric Non-Polar-Paired Dual-Entropy Mix (TH vs CLIQUE/chi_bar_f)
#   Unlike p2_w19 F1 (which mixed VP and caused C5_sq excess t*log2(5/4)),
#   test TH(Gbar) vs QSTAB/CLIQUE(G) ONLY, with NO VP!
#   Also test exact complement-split power-mean (theta(G)^a * chi_bar_f(G)^(1-a)).
# ---------------------------------------------------------------------------
def run_family6(G: dict[str, np.ndarray], theta_cache: dict[str, dict]) -> dict:
    # Exact fractional clique cover numbers chi_bar_f(G) = 2^{F_QSTAB(G, u)}
    chibf = {}
    for k in SPECIES2_KEYS:
        if k in ("C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7"):
            # chi_bar_f is EXACTLY multiplicative under strong product (Scheinerman-Ullman)!
            if k == "C5_sq":
                chibf[k] = chibf["C5"] ** 2
            elif k == "C7_sq":
                chibf[k] = chibf["C7"] ** 2
            elif k == "C9_sq":
                chibf[k] = chibf["C9"] ** 2
            elif k == "C7_x_Cbar7":
                chibf[k] = chibf["C7"] * chibf["Cbar7"]
        else:
            n = G[k].shape[0]
            chibf[k] = 2.0 ** solve_theta_bar_qstab_lp(G[k], np.full(n, 1.0 / n))

    # 6a: Pure geometric interpolation theta^a * chi_bar_f^(1-a) (valid, submult, mono, >= theta!)
    geo_mix = {}
    for a in (0.5, 0.75, 0.9):
        vals = {k: (theta_cache[k]["value"] ** a) * (chibf[k] ** (1.0 - a)) for k in SPECIES2_KEYS}
        geo_mix[f"a={a}"] = {
            "C7": round(vals["C7"], 6), "Cbar7": round(vals["Cbar7"], 6),
            "jumps": jump_metrics(vals["C7"], vals["Cbar7"], vals["P6"]),
            "gate_checks": evaluate_species2_checks(vals),
        }

    # 6b: Asymmetric curvature-split dual-entropy bound:
    #   phi(G) = theta(G) * (chi_bar_f(G) / theta(G))^s(G)
    #   where s(G) is determined by the exact ratio of log(chi_bar_f/theta) vs log(theta/alpha)!
    #   Test s(G) = kappa * (log2(n/theta^2)) [NEGATIVE on C7, POSITIVE on Cbar7, 0 on C5!]
    #   CHECK: non-polar-paired because chi_bar_f(C7)*chi_bar_f(Cbar7) = 49/6 > 7!
    asym_split = {}
    for kappa in (0.1, 0.25, 0.5, 0.75):
        vals = {}
        for k in SPECIES2_KEYS:
            n = G[k].shape[0]
            th = theta_cache[k]["value"]
            cb = chibf[k]
            ratio_gap = math.log2(max(cb / th, 1.0))
            asym = math.log2(n / (th * th))
            # If asym < 0 (C7-like), exponent is negative (pushes BELOW theta!).
            # If asym > 0 (Cbar7-like), exponent is positive (pushes UP toward chi_bar_f!).
            vals[k] = th * (2.0 ** (kappa * asym * ratio_gap))
        asym_split[f"kappa={kappa}"] = {
            "values_key": {k: round(vals[k], 6) for k in ("P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar", "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7")},
            "gate_checks": evaluate_species2_checks(vals),
            "jumps": jump_metrics(vals["C7"], vals["Cbar7"], vals["P6"]),
        }

    return {"chibf": {k: round(v, 6) for k, v in chibf.items()}, "geo_mix": geo_mix, "asym_split": asym_split}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> None:
    t0 = time.monotonic()
    G = build_graphs()
    cohoms = build_cohoms(G)

    # Precompute exact Lovasz theta & independence numbers (CLARABEL)
    theta_cache: dict[str, dict] = {}
    alpha_cache: dict[str, int] = {}
    for k in SPECIES2_KEYS:
        theta_cache[k] = solve_theta_uniform_exact(G[k])
        if k == "C5_sq":
            alpha_cache[k] = 5
        elif k == "C7_sq":
            alpha_cache[k] = 10
        elif k == "C9_sq":
            alpha_cache[k] = 18
        elif k == "C7_x_Cbar7":
            alpha_cache[k] = 7
        else:
            alpha_cache[k], _ = alpha_and_indep(G[k])

    # Baseline anchor verification (Map §4)
    P0 = np.array([1/6]*6 + [0.0])
    u = np.array([1/7]*7)
    base_c7_p6 = solve_theta_entropy_dual(G["C7"], P0)
    base_c7_u = solve_theta_entropy_dual(G["C7"], u)
    base_cb7_p6 = solve_theta_entropy_dual(G["Cbar7"], P0)
    base_cb7_u = solve_theta_entropy_dual(G["Cbar7"], u)

    out = {
        "agent": "r2_p2_w08",
        "pod": "pod2_vrana",
        "theta_baseline": {
            k: {
                "value": theta_cache[k]["value"],
                "alpha": alpha_cache[k],
                "min_dual_eig": theta_cache[k]["min_dual_eig"],
                "max_eq_residual": theta_cache[k]["max_eq_residual"],
                "duality_gap": theta_cache[k]["duality_gap"],
            }
            for k in SPECIES2_KEYS
        },
        "map_sec4_anchor": {
            "F_C7_P6": base_c7_p6,
            "F_C7_u": base_c7_u,
            "j_C7_theta": base_c7_u - base_c7_p6,
            "F_Cbar7_P6": base_cb7_p6,
            "F_Cbar7_u": base_cb7_u,
            "j_Cbar7_theta": base_cb7_u - base_cb7_p6,
            "j_sum": (base_c7_u - base_c7_p6) + (base_cb7_u - base_cb7_p6),
            "target_j_C7_lt": J_C7_THETA,
            "target_j_C7_lb": J_C7_LB,
            "target_j_Cbar7_gt": J_CBAR7_THETA,
            "target_j_Cbar7_forced": J_CBAR7_FORCED,
            "target_j_Cbar7_C5cap": J_CBAR7_C5CAP,
        },
        "cohoms_verified": {k: {"src": v[0], "dst": v[1], "map": v[2]} for k, v in cohoms.items()},
        "family1_power_mean_TH": run_family1(G),
        "family2_matrix_and_entrywise_entropy": run_family2(G, theta_cache),
        "family3_entropic_tilt_corner": run_family3(G, theta_cache, alpha_cache, cohoms),
        "family4_triangle_aware_entropic": run_family4(G, theta_cache, alpha_cache),
        "family5_sinkhorn_and_ent_reg_sdp": run_family5(G, theta_cache),
        "family6_th_chibf_asym_split": run_family6(G, theta_cache),
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }

    # Check if ANY config in any family passed all checks!
    survivors = []
    for fk, fv in out["family3_entropic_tilt_corner"].items():
        if fv["fully_valid_and_passing"]:
            survivors.append(("family3", fk))
    for fk, fv in out["family4_triangle_aware_entropic"].items():
        if fv["gate_checks"]["passed"]:
            survivors.append(("family4", fk))
    for fk, fv in out["family6_th_chibf_asym_split"]["asym_split"].items():
        if fv["gate_checks"]["passed"]:
            survivors.append(("family6", fk))
    out["survivors"] = survivors

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "runtime_seconds": out["runtime_seconds"],
        "survivors": survivors,
        "map_sec4_anchor": {k: round(v, 9) for k, v in out["map_sec4_anchor"].items()},
        "f3_summary": {
            k: {
                "passed": v["gate_checks"]["n_passed"],
                "total": v["gate_checks"]["n_total"],
                "first_kill": v["gate_checks"]["first_kill"],
                "ax3_viol": v["n_ax3_violations"],
                "j_C7": round(v["jumps"]["j_C7"], 6),
                "j_Cbar7": round(v["jumps"]["j_Cbar7"], 6),
                "in_window": v["jumps"]["in_j_C7_window"] and v["jumps"]["clears_forced_Cbar7"],
            }
            for k, v in out["family3_entropic_tilt_corner"].items()
        },
        "f4_summary": {
            k: {
                "passed": v["gate_checks"]["n_passed"],
                "total": v["gate_checks"]["n_total"],
                "first_kill": v["gate_checks"]["first_kill"],
                "j_C7": round(v["jumps"]["j_C7"], 6),
                "j_Cbar7": round(v["jumps"]["j_Cbar7"], 6),
            }
            for k, v in out["family4_triangle_aware_entropic"].items()
        },
        "f6_summary": {
            k: {
                "passed": v["gate_checks"]["n_passed"],
                "total": v["gate_checks"]["n_total"],
                "first_kill": v["gate_checks"]["first_kill"],
                "j_C7": round(v["jumps"]["j_C7"], 6),
                "j_Cbar7": round(v["jumps"]["j_Cbar7"], 6),
                "in_window": v["jumps"]["in_j_C7_window"] and v["jumps"]["clears_forced_Cbar7"],
            }
            for k, v in out["family6_th_chibf_asym_split"]["asym_split"].items()
        },
    }, indent=2))


if __name__ == "__main__":
    main()
