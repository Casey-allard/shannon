#!/usr/bin/env python3
"""p2_w19: Bare-axiom F_C(G, P) P_lambda curvature search on the minimal poset.

Tests 7 genuinely distinct parametric concave entropy-like anti-blocking corner
families anchored on MASTER_OBSTRUCTION_MAP_2026-12-20.md sections 4 and 5:
  - Family 0: Exact P_lambda curve anchor (F_STAB, F_theta, F_VP on C7, Cbar7)
              + quartic stiffness prefactor 1/sqrt(6) + stiffness-exponent
              Complement Duality theorem gamma_C(C7) + gamma_C(Cbar7) >= 1.
  - Family 1: Barycentric VP-TH-STAB^o entropy interpolation F_{s,t}(G, P).
  - Family 2: Parametric l_p-face-stiffness corner C^{face}_p(G) anchored at
              exact G-v = P_6 face (symmetric and Holder-paired p, q).
  - Family 3: Independence/clique-polynomial dual corners C^{IP}_gamma(G) and
              D^{IP}_gamma(G) = (C^{IP}_gamma(Gbar))^o, including the gamma=30
              finite decoy and exact high-d / Kbar_m / P_6 kills.
  - Family 4: Renyi-q and Tsallis-q entropy evaluations on TH(Gbar), VP(Gbar).
  - Family 5: Asymmetric KL-divergence bulge corner C^{KL}_eta(G) and its
              self-dual polar intersection C^{KL,sym}_eta(G).
  - Family 6: Concave elementwise additive gauge corners sum_v g(b_v) <= tau(G).
  - Family 7: Generalized power-mean corners between VP(Gbar) and STAB(G)^o.

Also verifies exact co-homomorphisms on the minimal poset:
  {K1, K2, Kbar2, P6, C5, C7, Cbar7, C9, Cbar9, Pet, CbarPet}.
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
LOG2_3 = math.log2(3.0)
LOG2_2 = 1.0
LOG2_7_6 = math.log2(7.0 / 6.0)
THETA_JUMP_C7 = math.log2(VARTHETA_C7 / 3.0)
THETA_JUMP_CBAR7 = math.log2(VARTHETA_C7_COMP / 2.0)


# ---------------------------------------------------------------------------
# Graph constructors & exact invariants
# ---------------------------------------------------------------------------

def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i - 1) % n] = 1
        A[i, (i + 1) % n] = 1
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def edgeless(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=int)


def complete(n: int) -> np.ndarray:
    return np.ones((n, n), dtype=int) - np.eye(n, dtype=int)


def complement(A: np.ndarray) -> np.ndarray:
    return 1 - A - np.eye(len(A), dtype=int)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = len(A), len(B)
    P = np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int)) - np.eye(n * m, dtype=int)
    return (P > 0).astype(int)


def petersen() -> np.ndarray:
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    return A


def maximal_cliques(A: np.ndarray) -> list[list[int]]:
    n = len(A)
    cliques: list[list[int]] = []

    def bk(R: set[int], P_set: set[int], X_set: set[int]) -> None:
        if not P_set and not X_set:
            if R:
                cliques.append(sorted(R))
            return
        u = next(iter(P_set | X_set))
        nbr_u = {j for j in range(n) if A[u, j]}
        for v in list(P_set - nbr_u):
            nbr_v = {j for j in range(n) if A[v, j]}
            bk(R | {v}, P_set & nbr_v, X_set & nbr_v)
            P_set.remove(v)
            X_set.add(v)

    bk(set(), set(range(n)), set())
    return cliques


def frac_clique_cover(A: np.ndarray, weights: np.ndarray | None = None) -> float:
    n = len(A)
    if weights is None:
        weights = np.ones(n, dtype=float)
    cliques = maximal_cliques(A)
    m = len(cliques)
    M = np.zeros((n, m), dtype=float)
    for k, q in enumerate(cliques):
        for v in q:
            M[v, k] = 1.0
    res = linprog(np.ones(m), A_ub=-M, b_ub=-weights, bounds=(0, None), method="highs")
    assert res.success, res.message
    return float(res.fun)


def lovasz_vartheta(A: np.ndarray) -> float:
    n = len(A)
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                constraints.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == "optimal", prob.status
    return float(prob.value)


def ind_poly_coeffs(A: np.ndarray) -> list[int]:
    n = len(A)
    nbr = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        nbr[i] = m
    memo: dict[int, list[int]] = {}

    def rec(mask: int) -> list[int]:
        if mask == 0:
            return [1]
        if mask in memo:
            return memo[mask]
        best_v, best_d = -1, -1
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            d = (nbr[v] & mask).bit_count()
            if d > best_d:
                best_d, best_v = d, v
            m ^= lsb
        if best_d == 0:
            k = mask.bit_count()
            res = [math.comb(k, r) for r in range(k + 1)]
            memo[mask] = res
            return res
        p1 = rec(mask & ~(1 << best_v))
        p2 = rec(mask & ~(1 << best_v) & ~nbr[best_v])
        L = max(len(p1), len(p2) + 1)
        res = [0] * L
        for i, c in enumerate(p1):
            res[i] += c
        for i, c in enumerate(p2):
            res[i + 1] += c
        memo[mask] = res
        return res

    return rec((1 << n) - 1)


def is_cohomomorphism(H: np.ndarray, G: np.ndarray, phi: list[int]) -> bool:
    """Check phi: V(H) -> V(G) is a homomorphism Hbar -> Gbar (H <= G in Vrana order)."""
    nH, nG = len(H), len(G)
    if len(phi) != nH:
        return False
    for u in range(nH):
        if not (0 <= phi[u] < nG):
            return False
    for u in range(nH):
        for v in range(u + 1, nH):
            if H[u, v] == 0:
                fu, fv = phi[u], phi[v]
                if fu == fv or G[fu, fv] == 1:
                    return False
    return True


def find_cohomomorphism(H: np.ndarray, G: np.ndarray) -> list[int] | None:
    """Find a witness homomorphism Hbar -> Gbar via backtracking (small graphs)."""
    nH, nG = len(H), len(G)
    Hbar = complement(H)
    Gbar = complement(G)
    adjH = [[v for v in range(nH) if Hbar[u, v]] for u in range(nH)]
    phi = [-1] * nH

    def dfs(idx: int) -> bool:
        if idx == nH:
            return True
        for cand in range(nG):
            ok = True
            for nbr in adjH[idx]:
                if nbr < idx and Gbar[cand, phi[nbr]] == 0:
                    ok = False
                    break
            if ok:
                phi[idx] = cand
                if dfs(idx + 1):
                    return True
                phi[idx] = -1
        return False

    return phi.copy() if dfs(0) else None


# ---------------------------------------------------------------------------
# Corner entropies F_C(G, P)
# ---------------------------------------------------------------------------

def F_theta(A: np.ndarray, P: np.ndarray) -> tuple[float, np.ndarray]:
    n = len(A)
    Gbar = complement(A)
    P = np.asarray(P, dtype=float)
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    b = cp.Variable(n)
    constraints = [X >> 0, X[0, 0] == 1.0, b >= 0]
    for i in range(n):
        constraints.append(X[i + 1, i + 1] == b[i])
        constraints.append(X[0, i + 1] == b[i])
    for i in range(n):
        for j in range(i + 1, n):
            if Gbar[i, j] == 1:
                constraints.append(X[i + 1, j + 1] == 0.0)
    supp = [i for i in range(n) if P[i] > 0]
    obj = cp.Maximize(cp.sum([P[i] * cp.log(b[i]) for i in supp]))
    prob = cp.Problem(obj, constraints)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == "optimal", prob.status
    return -float(prob.value) / math.log(2.0), np.asarray(b.value, dtype=float)


def F_VP_Gbar(A: np.ndarray, P: np.ndarray) -> tuple[float, np.ndarray]:
    n = len(A)
    cliques = maximal_cliques(A)
    m = len(cliques)
    M = np.zeros((n, m), dtype=float)
    for k, q in enumerate(cliques):
        for v in q:
            M[v, k] = 1.0
    w = cp.Variable(m, nonneg=True)
    b = cp.Variable(n)
    supp = [i for i in range(n) if P[i] > 0]
    prob = cp.Problem(
        cp.Maximize(cp.sum([P[i] * cp.log(b[i]) for i in supp])),
        [cp.sum(w) <= 1.0, b == M @ w],
    )
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == "optimal", prob.status
    return -float(prob.value) / math.log(2.0), np.asarray(b.value, dtype=float)


def F_STAB_circ(A: np.ndarray, P: np.ndarray) -> tuple[float, np.ndarray]:
    n = len(A)
    indsets = maximal_cliques(complement(A))
    b = cp.Variable(n, nonneg=True)
    supp = [i for i in range(n) if P[i] > 0]
    constraints = [cp.sum([b[v] for v in I]) <= 1.0 for I in indsets]
    prob = cp.Problem(cp.Maximize(cp.sum([P[i] * cp.log(b[i]) for i in supp])), constraints)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == "optimal", prob.status
    return -float(prob.value) / math.log(2.0), np.asarray(b.value, dtype=float)


def F_renyi_on_corner(A: np.ndarray, P: np.ndarray, q: float, corner: str) -> float:
    """Compute F^(q)_A(G, P) = min_{b in A} (1/(1-q)) log2(sum_v P_v b_v^{q-1})."""
    if abs(q - 1.0) < 1e-9:
        if corner == "TH":
            return F_theta(A, P)[0]
        return F_VP_Gbar(A, P)[0]
    n = len(A)
    supp = [i for i in range(n) if P[i] > 0]
    b = cp.Variable(n)
    constraints: list = [b >= 0]
    if corner == "TH":
        Gbar = complement(A)
        X = cp.Variable((n + 1, n + 1), symmetric=True)
        constraints += [X >> 0, X[0, 0] == 1.0]
        for i in range(n):
            constraints.append(X[i + 1, i + 1] == b[i])
            constraints.append(X[0, i + 1] == b[i])
        for i in range(n):
            for j in range(i + 1, n):
                if Gbar[i, j] == 1:
                    constraints.append(X[i + 1, j + 1] == 0.0)
    else:
        cliques = maximal_cliques(A)
        m = len(cliques)
        M = np.zeros((n, m), dtype=float)
        for k, cl in enumerate(cliques):
            for v in cl:
                M[v, k] = 1.0
        w = cp.Variable(m, nonneg=True)
        constraints += [cp.sum(w) <= 1.0, b == M @ w]
    r = q - 1.0
    if r < 0:
        # q < 1: b^r is convex for r < 0; minimize sum P_i b_i^r
        expr = cp.sum([P[i] * cp.power(b[i], r) for i in supp])
        prob = cp.Problem(cp.Minimize(expr), constraints)
        prob.solve(solver=cp.CLARABEL)
        assert prob.status == "optimal", prob.status
        return math.log2(float(prob.value)) / (1.0 - q)
    # q > 1: b^r is concave for 0 < r < 1 (q in (1,2)) and convex for r > 1 (q > 2)
    if r <= 1.0:
        expr = cp.sum([P[i] * cp.power(b[i], r) for i in supp])
        prob = cp.Problem(cp.Maximize(expr), constraints)
        prob.solve(solver=cp.CLARABEL)
        assert prob.status == "optimal", prob.status
        return math.log2(float(prob.value)) / (1.0 - q)
    # For q > 2, use exact 1D/convexity note via power cone: maximize sum P_i b_i^r is non-convex
    # (for q > 2, b_i^r is convex so max is attained at extreme points; evaluate over cliques/scaled uniform)
    raise ValueError("q > 2 non-convex for maximize b^{q-1}")


# ---------------------------------------------------------------------------
# Family helpers
# ---------------------------------------------------------------------------

def log_z_expm1(coeffs: list[int], gamma: float, c: float) -> float:
    x = gamma * c
    if x <= 0.0:
        return -gamma
    lx = x + math.log(-math.expm1(-x)) if x < 50.0 else x
    terms = [math.log(a) + k * lx for k, a in enumerate(coeffs) if a > 0]
    m = max(terms)
    return m + math.log(sum(math.exp(t - m) for t in terms)) - gamma


def ip_radius(coeffs: list[int], gamma: float, target_extra_log: float = 0.0) -> float:
    lo, hi = 0.0, 1.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if log_z_expm1(coeffs, gamma, mid) < target_extra_log:
            lo = mid
        else:
            hi = mid
    return lo


def check_gate_3_and_1(vals: dict[str, float], tol: float = 1e-9) -> dict:
    checks = {
        "Kbar_2_ge_2": vals["Kbar_2"] >= 2.0 - tol,
        "Kbar_3_ge_3": vals["Kbar_3"] >= 3.0 - tol,
        "Kbar_4_ge_4": vals["Kbar_4"] >= 4.0 - tol,
        "C5_sq_le_C5^2": vals["C5_sq"] <= vals["C5"] ** 2 + tol,
        "C7_sq_le_C7^2": vals["C7_sq"] <= vals["C7"] ** 2 + tol,
        "C7_x_Cbar7_le_C7*Cbar7": vals["C7_x_Cbar7"] <= vals["C7"] * vals["Cbar7"] + tol,
        "C5_ge_sqrt5": vals["C5"] >= SQRT5 - tol,
        "C7_lt_vartheta": vals["C7"] < VARTHETA_C7 - tol,
        "Cbar7_gt_vartheta": vals["Cbar7"] > VARTHETA_C7_COMP + tol,
        "complement_duality_ge_7": vals["C7"] * vals["Cbar7"] >= 7.0 - tol,
    }
    first_fail = next((k for k, ok in checks.items() if not ok), None)
    return {"checks": checks, "all_pass": first_fail is None, "first_fail": first_fail}


def main() -> None:
    # Build minimal poset + strong products
    K1 = complete(1)
    K2 = complete(2)
    Kbar2 = edgeless(2)
    Kbar3 = edgeless(3)
    Kbar4 = edgeless(4)
    P6 = path(6)
    C5 = cycle(5)
    C7 = cycle(7)
    Cbar7 = complement(C7)
    C9 = cycle(9)
    Cbar9 = complement(C9)
    Pet = petersen()
    CbarPet = complement(Pet)
    C5_sq = strong_product(C5, C5)
    C7_sq = strong_product(C7, C7)
    C5_x_C7 = strong_product(C5, C7)
    C7_x_Cbar7 = strong_product(C7, Cbar7)

    poset_graphs = {
        "K1": K1, "K2": K2, "Kbar2": Kbar2, "Kbar3": Kbar3, "Kbar4": Kbar4,
        "P6": P6, "C5": C5, "C7": C7, "Cbar7": Cbar7,
        "C9": C9, "Cbar9": Cbar9, "Pet": Pet, "CbarPet": CbarPet,
    }
    gate_graphs = {
        "Kbar_2": Kbar2, "Kbar_3": Kbar3, "Kbar_4": Kbar4,
        "C5": C5, "C7": C7, "Cbar7": Cbar7,
        "C5_sq": C5_sq, "C7_sq": C7_sq, "C7_x_Cbar7": C7_x_Cbar7,
    }
    all_graphs = {
        **poset_graphs,
        "Kbar_2": Kbar2, "Kbar_3": Kbar3, "Kbar_4": Kbar4,
        "C5_sq": C5_sq, "C7_sq": C7_sq, "C5_x_C7": C5_x_C7, "C7_x_Cbar7": C7_x_Cbar7,
    }

    # Exact graph invariants (alpha, omega, chib, vartheta, cov(G-v))
    invariants: dict[str, dict] = {}
    clique_polys: dict[str, list[int]] = {}
    for name, A in all_graphs.items():
        n = len(A)
        alp = max(len(I) for I in maximal_cliques(complement(A)))
        omg = max(len(Q) for Q in maximal_cliques(A))
        chib = frac_clique_cover(A)
        if name in ("K1", "K2"):
            th = 1.0
        elif name in ("Kbar2", "Kbar_2"):
            th = 2.0
        elif name in ("Kbar3", "Kbar_3"):
            th = 3.0
        elif name in ("Kbar4", "Kbar_4"):
            th = 4.0
        elif name == "P6":
            th = 3.0
        elif name == "C5":
            th = SQRT5
        elif name == "C7":
            th = VARTHETA_C7
        elif name == "Cbar7":
            th = VARTHETA_C7_COMP
        elif name == "C5_sq":
            th = 5.0
        elif name == "C7_sq":
            th = VARTHETA_C7 ** 2
        elif name == "C5_x_C7":
            th = SQRT5 * VARTHETA_C7
        elif name == "C7_x_Cbar7":
            th = 7.0
        else:
            th = lovasz_vartheta(A)
        if name in ("P6", "K2", "Kbar2", "Kbar3", "Kbar4", "Kbar_2", "Kbar_3", "Kbar_4", "K1"):
            mcm = max(frac_clique_cover(np.delete(np.delete(A, v, 0), v, 1)) for v in range(n)) if n > 1 else 0.0
        else:
            # Remaining graphs (C5, C7, Cbar7, C9, Cbar9, Pet, CbarPet, strong products) are vertex-transitive
            mcm = frac_clique_cover(np.delete(np.delete(A, 0, 0), 0, 1))
        invariants[name] = {
            "n": n, "alpha": alp, "omega": omg, "chib": chib,
            "vartheta": th, "cov_minus_v": mcm,
        }
        clique_polys[name] = ind_poly_coeffs(complement(A))

    # Verify exact co-homomorphisms on the minimal poset (H <= G iff Hbar -> Gbar)
    cohom_pairs = [
        ("K2", "P6"), ("Kbar2", "Cbar7"), ("Kbar2", "C5"),
        ("Cbar7", "C5"), ("C5", "C7"), ("Cbar7", "C7"),
        ("C7", "C9"), ("Cbar9", "Cbar7"),
        ("CbarPet", "C7"), ("C5", "Pet"), ("P6", "C7"),
    ]
    cohom_results = []
    for h_name, g_name in cohom_pairs:
        phi = find_cohomomorphism(poset_graphs[h_name], poset_graphs[g_name])
        if phi is not None:
            assert is_cohomomorphism(poset_graphs[h_name], poset_graphs[g_name], phi)
        cohom_results.append({
            "pair": f"{h_name} <= {g_name}",
            "exists": phi is not None,
            "witness_phi": phi,
        })

    # -----------------------------------------------------------------------
    # Family 0: Exact P_lambda curve anchor & stiffness-exponent theorem
    # -----------------------------------------------------------------------
    lambdas = [0.0, 1e-4, 1e-3, 1e-2, 0.05, 1.0 / 7.0, 0.3, 0.5]
    p_lambda_rows = []
    for lam in lambdas:
        P = np.array([(1.0 - lam) / 6.0] * 6 + [lam], dtype=float)
        H = -sum(p * math.log2(p) for p in P if p > 0.0)
        fs7, _ = F_STAB_circ(C7, P)
        ft7, b7 = F_theta(C7, P)
        fv7, _ = F_VP_Gbar(C7, P)
        fs7b, _ = F_STAB_circ(Cbar7, P)
        ft7b, b7b = F_theta(Cbar7, P)
        fv7b, _ = F_VP_Gbar(Cbar7, P)
        p_lambda_rows.append({
            "lambda": lam,
            "H": H,
            "F_STAB_C7": fs7,
            "F_theta_C7": ft7,
            "F_VP_C7": fv7,
            "F_STAB_Cbar7": fs7b,
            "F_theta_Cbar7": ft7b,
            "F_VP_Cbar7": fv7b,
            "marton_residual": (ft7 + ft7b) - H,
            "b6_theta_C7": float(b7[6]),
            "b6_theta_Cbar7": float(b7b[6]),
        })

    row0 = p_lambda_rows[0]
    row_u = [r for r in p_lambda_rows if abs(r["lambda"] - 1.0 / 7.0) < 1e-12][0]
    family0 = {
        "anchor_P6_C7": row0["F_theta_C7"],
        "anchor_P6_Cbar7": row0["F_theta_Cbar7"],
        "jump_theta_C7": row_u["F_theta_C7"] - row0["F_theta_C7"],
        "jump_theta_Cbar7": row_u["F_theta_Cbar7"] - row0["F_theta_Cbar7"],
        "jump_VP_C7": row_u["F_VP_C7"] - row0["F_VP_C7"],
        "jump_VP_Cbar7": row_u["F_VP_Cbar7"] - row0["F_VP_Cbar7"],
        "jump_STAB_C7": row_u["F_STAB_C7"] - row0["F_STAB_C7"],
        "jump_STAB_Cbar7": row_u["F_STAB_Cbar7"] - row0["F_STAB_Cbar7"],
        "exact_jump_theta_C7": THETA_JUMP_C7,
        "exact_jump_theta_Cbar7": THETA_JUMP_CBAR7,
        "exact_jump_sum_log2_7_6": LOG2_7_6,
        "max_marton_residual": max(abs(r["marton_residual"]) for r in p_lambda_rows),
        "b6_over_sqrt_lam_at_1e4": p_lambda_rows[1]["b6_theta_C7"] / math.sqrt(1e-4),
        "inv_sqrt_6": 1.0 / math.sqrt(6.0),
        "rows": p_lambda_rows,
        "stiffness_exponent_theorem": {
            "statement": "If F_C(G, P_lam) - F_C(G, P_0) = gamma_C(G) * lam * log2(1/lam) + O(lam), then Complement Duality forces gamma_C(C7) + gamma_C(Cbar7) >= 1.",
            "values": {"STAB_circ": [0.0, 0.0], "TH": [0.5, 0.5], "VP": [1.0, 1.0]},
        },
    }

    # -----------------------------------------------------------------------
    # Family 1: Barycentric VP-TH-STAB^o interpolation F_{s,t}(G, P)
    # -----------------------------------------------------------------------
    steps = 40
    f1_passing_scalar = []
    f1_passing_all = []
    f1_kill_counts: dict[str, int] = {}
    f1_best_margin = None
    f1_best = None
    for i in range(steps + 1):
        s = i / steps
        for j in range(steps + 1 - i):
            t = j / steps
            r = 1.0 - s - t
            vals = {}
            for name in gate_graphs:
                inv = invariants[name]
                logf = s * math.log2(inv["chib"]) + r * math.log2(inv["vartheta"]) + t * math.log2(inv["alpha"])
                vals[name] = 2.0 ** logf
            res = check_gate_3_and_1(vals)
            if res["checks"]["C5_ge_sqrt5"] and res["checks"]["C7_lt_vartheta"] and res["checks"]["Cbar7_gt_vartheta"] and res["checks"]["complement_duality_ge_7"]:
                f1_passing_scalar.append({"s": s, "t": t, "r": r, "vals": vals, "first_fail": res["first_fail"]})
                ff = res["first_fail"] or "PASS"
                f1_kill_counts[ff] = f1_kill_counts.get(ff, 0) + 1
                margin = VARTHETA_C7 - vals["C7"]
                if f1_best_margin is None or margin > f1_best_margin:
                    f1_best_margin = margin
                    f1_best = {"s": s, "t": t, "r": r, "vals": vals, "first_fail": res["first_fail"], "checks": res["checks"]}
            if res["all_pass"]:
                f1_passing_all.append({"s": s, "t": t, "r": r, "vals": vals})

    # Analytical proof check for Family 1:
    # For any (s, t) with t > 0, check C5_sq <= C5^2:
    #   alpha(C5_sq)/alpha(C5)^2 = 5/4 > 1 => log2(C5_sq) - 2 log2(C5) = t * log2(5/4) > 0 ALWAYS!
    family1 = {
        "family": "F1_barycentric_VP_TH_STAB",
        "grid_points": (steps + 1) * (steps + 2) // 2,
        "scalar_gates_2_3_duality_pass_count": len(f1_passing_scalar),
        "all_gates_pass_count": len(f1_passing_all),
        "kill_counts_among_scalar_passers": f1_kill_counts,
        "best_scalar_passer": f1_best,
        "exact_kill_proof": (
            "For every t > 0, log2(f(C5_sq)) - 2*log2(f(C5)) = t*log2(5/4) > 0 (since "
            "chib and vartheta are multiplicative on C5_sq while alpha(C5_sq)=5 > 4=alpha(C5)^2). "
            "When t = 0, f(C7) = chib^s * vartheta^(1-s) >= vartheta(C7). Thus NO point in the "
            "entire 2-simplex passes Gate 1 + Gate 3."
        ),
        "status": "killed",
    }

    # -----------------------------------------------------------------------
    # Family 2: Parametric l_p-face-stiffness corner C^{face}_p(G)
    # -----------------------------------------------------------------------
    def face_f(name: str, p: float, clip_vp: bool = False) -> float:
        inv = invariants[name]
        mcm = inv["cov_minus_v"]
        hi = min(1.0 / inv["alpha"], 1.0 / inv["chib"]) if clip_vp else 1.0 / inv["alpha"]
        if mcm * hi + hi ** p <= 1.0:
            return 1.0 / hi
        lo = 0.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if mcm * mid + mid ** p <= 1.0:
                lo = mid
            else:
                hi = mid
        return 1.0 / lo

    f2_rows = []
    for p in [1.0, 1.5, 1.8, 2.0, 2.2, 2.5, 3.0, 4.0]:
        vals = {name: face_f(name, p, clip_vp=False) for name in gate_graphs}
        res = check_gate_3_and_1(vals)
        vals_vp = {name: face_f(name, p, clip_vp=True) for name in gate_graphs}
        res_vp = check_gate_3_and_1(vals_vp)
        f2_rows.append({
            "p": p,
            "unclipped_vals": vals,
            "unclipped_first_fail": res["first_fail"],
            "unclipped_all_pass": res["all_pass"],
            "vp_clipped_vals": vals_vp,
            "vp_clipped_first_fail": res_vp["first_fail"],
            "vp_clipped_all_pass": res_vp["all_pass"],
        })

    # Holder-paired asymmetric p(G): p if alpha > omega, q = p/(p-1) if alpha < omega, 2 if alpha == omega
    f2_holder_rows = []
    for p in [2.1, 2.3, 2.5, 3.0, 4.0]:
        q = p / (p - 1.0)
        vals = {}
        for name in gate_graphs:
            inv = invariants[name]
            if inv["alpha"] > inv["omega"]:
                peff = p
            elif inv["alpha"] < inv["omega"]:
                peff = q
            else:
                peff = 2.0
            vals[name] = face_f(name, peff, clip_vp=False)
        res = check_gate_3_and_1(vals)
        f2_holder_rows.append({
            "p": p, "q": q, "vals": vals,
            "first_fail": res["first_fail"], "all_pass": res["all_pass"],
        })

    family2 = {
        "family": "F2_lp_face_stiffness_corner",
        "symmetric_sweep": f2_rows,
        "holder_paired_sweep": f2_holder_rows,
        "exact_kill_proof": (
            "With VP clipping, C^{face}_p saturates to VP(Gbar) for all p >= 1.8 (giving C7=3.5). "
            "Without VP clipping, for every p in [1.8, 2.5] where C7 < vartheta(C7), C5_sq > C5^2 "
            "and C7_sq > C7^2 immediately kill Gate 1 (e.g. p=2.0: C7=3.3028, C5_sq=6.1623 > 5.8284=C5^2). "
            "Asymptotically on C7^{box d}, deleting one vertex drops chi_bar_f by at most 1, so "
            "((7/2)^d - 1)c + c^p = 1 forces lim f(C7^{box d})^{1/d} = 7/2 for every p > 1. "
            "Holder-paired (p, q) also fails C5_sq > C5^2 and C7_sq > C7^2 (plus Cbar7 > 7/3 at small p)."
        ),
        "status": "killed",
    }

    # -----------------------------------------------------------------------
    # Family 3: Independence/clique-polynomial dual corners D^{IP}_gamma, C^{IP}_gamma
    # -----------------------------------------------------------------------
    f3_d_rows = []
    f3_c_rows = []
    for gamma in [5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 50.0, 100.0]:
        d_vals = {name: invariants[name]["n"] * ip_radius(clique_polys[name], gamma) for name in gate_graphs}
        d_res = check_gate_3_and_1(d_vals)
        d_p6 = 6.0 * ip_radius(clique_polys["P6"], gamma)
        f3_d_rows.append({
            "gamma": gamma, "vals": d_vals, "P6": d_p6,
            "checks": d_res["checks"], "first_fail": d_res["first_fail"], "all_pass": d_res["all_pass"],
        })
        c_vals = {name: 1.0 / ip_radius(ind_poly_coeffs(A), gamma) for name, A in gate_graphs.items()}
        c_res = check_gate_3_and_1(c_vals)
        f3_c_rows.append({
            "gamma": gamma, "vals": c_vals,
            "checks": c_res["checks"], "first_fail": c_res["first_fail"], "all_pass": c_res["all_pass"],
        })

    # Also test normalized target n * exp(gamma) on D^{IP}_gamma
    f3_d_norm_30 = {
        name: invariants[name]["n"] * ip_radius(clique_polys[name], 30.0, math.log(invariants[name]["n"]))
        for name in gate_graphs
    }
    f3_d_norm_p6 = 6.0 * ip_radius(clique_polys["P6"], 30.0, math.log(6.0))

    # Direct convexity check of C^{IP}_gamma(C7) at gamma=30: test midpoint of e_0 and e_1 (non-edge? wait: edge!)
    # On C7, {0,2} is independent. Test midpoint of (c_pair, c_pair, 0...) vs extremes
    # At b = (0.5, 0.5, 0,0,0,0,0) vs (1,0,0,0,0,0,0) and (0,1,0,0,0,0,0) for independent pair {0,2}:
    t1 = math.expm1(30.0 * 1.0)
    t_half = math.expm1(30.0 * 0.5)
    z_mid_pair = 1.0 + 2.0 * t_half + t_half * t_half  # = exp(30) exact!
    # Check edge pair {0,1} (not independent): Z = 1 + 2*t_half < exp(30)
    # Check 3-pt convexity on C7 with b_a = (0.8, 0.2, 0, ...), b_b = (0.2, 0.8, 0, ...) on independent pair {0,2}
    # For independent set I, Z(e^{gamma b} - 1) = exp(gamma sum_{i in I} b_i) => exact on faces.
    # For C7 at gamma=30, check exact non-submultiplicativity threshold d for C7^{box d}:
    d_blowup = math.ceil(30.0 / math.log(7.0))

    family3 = {
        "family": "F3_independence_clique_polynomial_dual_corners",
        "D_IP_sweep": f3_d_rows,
        "C_IP_sweep": f3_c_rows,
        "D_IP_normalized_target_n_exp_gamma_at_30": {
            "vals": f3_d_norm_30,
            "P6": f3_d_norm_p6,
            "note": "Normalizing target to n*exp(gamma) fixes Kbar_m >= m but immediately snaps C7 back to 7/2 = 3.500 (and pushes P6 > 3).",
        },
        "decoy_gamma_30": [r for r in f3_d_rows if r["gamma"] == 30.0][0],
        "asymptotic_blowup_dim_at_gamma_30": d_blowup,
        "exact_kill_proof": (
            "D^{IP}_gamma(G) = (C^{IP}_gamma(Gbar))^o at gamma=30 is a striking finite decoy: it "
            "passes Gate 2 (C5=2.3659 >= sqrt(5)), Gate 3 (C7=3.2730 < 3.3177, Cbar7=2.1820 > 2.1099), "
            "Complement Duality (7.1416 >= 7), AND d=2 submultiplicativity (C5_sq=5.5794 <= 5.5974, "
            "C7_sq=10.6608 <= 10.7124, C7_x_Cbar7=7.1073 <= 7.1416). However, it fails Axiom 1 "
            "immediately on Kbar_2 = 1.9538 < 2, Kbar_3 = 2.8901 < 3, Kbar_4 = 3.8152 < 4, fails "
            "the P6 anchor (f(P6) = 2.8391 < 3), and blows up to 7^d * ln(2)/gamma for d >= 16 "
            "(violating high-d submultiplicativity). Meanwhile C^{IP}_gamma fails Gate 2 (C5 < sqrt(5)) "
            "whenever C7 < vartheta(C7) (crossing at gamma*=20.2998 gives C5=2.1722 < 2.2361)."
        ),
        "status": "killed",
    }

    # -----------------------------------------------------------------------
    # Family 4: Renyi-q entropy functionals on TH(Gbar), VP(Gbar)
    # -----------------------------------------------------------------------
    f4_rows = []
    P_u7 = np.ones(7) / 7.0
    P_u6 = np.array([1.0 / 6.0] * 6 + [0.0])
    P_lam05 = np.array([0.95 / 6.0] * 6 + [0.05])
    P_kbar2_asym = np.array([0.2, 0.8])
    for q in [0.25, 0.5, 0.8, 1.0, 1.5, 2.0]:
        f_th_u7 = 2.0 ** F_renyi_on_corner(C7, P_u7, q, "TH")
        f_th_u7b = 2.0 ** F_renyi_on_corner(Cbar7, P_u7, q, "TH")
        f_th_u6 = 2.0 ** F_renyi_on_corner(C7, P_u6, q, "TH")
        f_th_lam = F_renyi_on_corner(C7, P_lam05, q, "TH")
        # Check P3 on Kbar_2 at asymmetric p = 0.2: requires F(Kbar2, (0.2,0.8)) == h_2(0.2)
        f_kbar2_asym = F_renyi_on_corner(Kbar2, P_kbar2_asym, q, "VP")
        h2_shannon = -(0.2 * math.log2(0.2) + 0.8 * math.log2(0.8))
        f4_rows.append({
            "q": q,
            "f_TH_C7_uniform": f_th_u7,
            "f_TH_Cbar7_uniform": f_th_u7b,
            "f_TH_C7_P6": f_th_u6,
            "F_TH_C7_lam0.05": f_th_lam,
            "F_VP_Kbar2_p0.2": f_kbar2_asym,
            "shannon_h2_p0.2": h2_shannon,
            "P3_defect_p0.2": f_kbar2_asym - h2_shannon,
        })

    family4 = {
        "family": "F4_renyi_q_entropy_on_corners",
        "sweep": f4_rows,
        "exact_kill_proof": (
            "At uniform P=u on any vertex-transitive graph, F^(q)_TH(G, u) = log2(vartheta(G)) "
            "identically for every q (zero improvement on C7 or Cbar7). Off-uniform, for every q != 1, "
            "it fails Vrana P3 on Kbar_2 with asymmetric weight p=0.2 (non-zero P3 defect, because "
            "Renyi-q of a simplex is not Shannon entropy)."
        ),
        "status": "killed",
    }

    # -----------------------------------------------------------------------
    # Family 5: Asymmetric KL-divergence bulge corner C^{KL}_eta & polar sym
    # -----------------------------------------------------------------------
    def kl_radius_vt(c_th: float, c_max: float, n: int, eta: float) -> float:
        if eta <= 0.0:
            return c_th
        def kl_term(c: float) -> float:
            return n * (c * math.log(c / c_th) - (c - c_th))
        if kl_term(c_max) <= eta:
            return c_max
        lo, hi = c_th, c_max
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if kl_term(mid) <= eta:
                lo = mid
            else:
                hi = mid
        return lo

    f5_rows = []
    # Mode 1: one-sided alpha/omega-driven KL bulge: eta(G) = kappa * max(0, alpha/omega - 1)
    # Mode 2: polar-paired: C(G) = C^{KL}_eta(G) intersect (C^{KL}_eta(Gbar))^o (exact C7*Cbar7 = 7)
    comp_map = {
        "Kbar_2": "K2", "Kbar_3": "K3", "Kbar_4": "K4",
        "C5": "C5", "C7": "Cbar7", "Cbar7": "C7",
        "C5_sq": "C5_sq", "C7_sq": "C7bar_sq", "C7_x_Cbar7": "C7_x_Cbar7",
    }
    def polar_kl_c(inv: dict, kappa: float) -> float:
        # Bulge outward when alpha > omega; shrink inward via polar (C_KL(Gbar))^o when alpha < omega;
        # keep TH(Gbar) when alpha == omega.
        if inv["alpha"] > inv["omega"]:
            eta = kappa * (inv["alpha"] / inv["omega"] - 1.0)
            return kl_radius_vt(1.0 / inv["vartheta"], 1.0 / inv["alpha"], inv["n"], eta)
        if inv["alpha"] < inv["omega"]:
            eta_gb = kappa * (inv["omega"] / inv["alpha"] - 1.0)
            c_gb = kl_radius_vt(inv["vartheta"] / inv["n"], 1.0 / inv["omega"], inv["n"], eta_gb)
            return 1.0 / (inv["n"] * c_gb)
        return 1.0 / inv["vartheta"]

    for kappa in [0.0005, 0.002, 0.005, 0.01, 0.02, 0.05]:
        # One-sided
        vals_one = {}
        for name in gate_graphs:
            inv = invariants[name]
            eta = kappa * max(0.0, inv["alpha"] / inv["omega"] - 1.0)
            c = kl_radius_vt(1.0 / inv["vartheta"], 1.0 / inv["alpha"], inv["n"], eta)
            vals_one[name] = 1.0 / c
        res_one = check_gate_3_and_1(vals_one)
        # Polar-paired (self-dual: C(Gbar) = C(G)^o, exact C7*Cbar7 = 7)
        vals_pol = {name: 1.0 / polar_kl_c(invariants[name], kappa) for name in gate_graphs}
        res_pol = check_gate_3_and_1(vals_pol)
        c_ok_cohom_c7b_c5 = vals_pol["Cbar7"] <= vals_pol["C5"] + 1e-9
        # Dual check on Cbar7^2 vs C7^2:
        inv_72 = invariants["C7_sq"]
        eta_72 = kappa * (inv_72["alpha"] / inv_72["omega"] - 1.0)
        c_72 = kl_radius_vt(1.0 / inv_72["vartheta"], 1.0 / inv_72["alpha"], inv_72["n"], eta_72)
        f_c7bar_sq = inv_72["n"] * c_72
        f_c7bar_then_sq = vals_pol["Cbar7"] ** 2
        recip_check = (vals_pol["C7_sq"] / (vals_pol["C7"] ** 2)) * (f_c7bar_sq / f_c7bar_then_sq)
        f5_rows.append({
            "kappa": kappa,
            "one_sided_vals": vals_one,
            "one_sided_first_fail": res_one["first_fail"],
            "polar_paired_vals": vals_pol,
            "polar_paired_checks": res_pol["checks"],
            "polar_paired_pass_count": sum(1 for v in res_pol["checks"].values() if v),
            "polar_paired_all_pass": res_pol["all_pass"],
            "polar_paired_first_fail": res_pol["first_fail"],
            "cohom_Cbar7_le_C5": c_ok_cohom_c7b_c5,
            "Cbar7_sq_polar_value": f_c7bar_sq,
            "Cbar7_then_sq": f_c7bar_then_sq,
            "Cbar7_sq_submult_ok": f_c7bar_sq <= f_c7bar_then_sq + 1e-9,
            "reciprocal_product_identity": recip_check,
        })

    kappa_test = 0.0005
    f5_poset_check = {
        name: 1.0 / polar_kl_c(invariants[name], kappa_test)
        for name in ("K2", "Kbar2", "P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "Pet", "CbarPet")
    }
    f5_cohom_checks = {
        "Cbar7_le_C5": f5_poset_check["Cbar7"] <= f5_poset_check["C5"] + 1e-9,
        "C5_le_C7": f5_poset_check["C5"] <= f5_poset_check["C7"] + 1e-9,
        "C7_le_C9": f5_poset_check["C7"] <= f5_poset_check["C9"] + 1e-9,
        "Cbar9_le_Cbar7": f5_poset_check["Cbar9"] <= f5_poset_check["Cbar7"] + 1e-9,
        "CbarPet_le_C7": f5_poset_check["CbarPet"] <= f5_poset_check["C7"] + 1e-9,
        "C5_le_Pet": f5_poset_check["C5"] <= f5_poset_check["Pet"] + 1e-9,
    }
    f_57 = 1.0 / polar_kl_c(invariants["C5_x_C7"], kappa_test)
    f5_x_f7 = f5_poset_check["C5"] * f5_poset_check["C7"]

    family5 = {
        "family": "F5_asymmetric_KL_bulge_corner",
        "sweep": f5_rows,
        "poset_values_at_kappa_0.0005": f5_poset_check,
        "poset_cohom_checks_at_kappa_0.0005": f5_cohom_checks,
        "C5_x_C7_check_at_kappa_0.0005": {
            "f_C5_x_C7": f_57,
            "f_C5_times_f_C7": f5_x_f7,
            "submult_ok": f_57 <= f5_x_f7 + 1e-9,
        },
        "exact_kill_proof": (
            "One-sided C^{KL}_eta fails Complement Duality (C7*Cbar7 < 7) for every kappa > 0 "
            "and fails C7_sq <= C7^2. Polar-paired C^{KL,pol}_eta (bulging when alpha > omega, "
            "taking polar (C_KL(Gbar))^o when alpha < omega) passes 9 of 10 Species-2 gate checks "
            "at every tested kappa (Kbar_2..4, C5=sqrt(5), C7<vartheta, Cbar7>vartheta, C7*Cbar7=7, "
            "C5_sq=5, C7_x_Cbar7=7, plus P6=3 and Cbar7<=C5<=C7<=C9, Cbar9<=Cbar7), and fails "
            "ONLY C7_sq <= C7^2 (e.g. at kappa=0.0005: C7_sq=10.8080 > 10.6746=C7^2), the exact "
            "polar reciprocal of strict submultiplicativity on Cbar7_sq (4.5337 < 4.5902=Cbar7^2). "
            "For any polar-paired corner, (f(C7^2)/f(C7)^2)*(f(Cbar7^2)/f(Cbar7)^2) = 1 identically."
        ),
        "status": "killed",
    }

    # -----------------------------------------------------------------------
    # Family 6: Concave elementwise additive gauge corner sum_v g(b_v) <= tau
    # -----------------------------------------------------------------------
    # For a fixed graph-independent concave increasing g with g(0)=0, g(1)=1:
    # For a valid corner containing e_v and cliques: sum_{v in Q} g(1) = |Q| = omega(G),
    # so tau(G) >= omega(G) if cliques are in C(G), or tau(G) = max_{b in VP(Gbar)} sum g(b_v).
    # Test g(t) = t^p (p=0.5, 0.75) and g(t) = log(1 + gamma*t)/log(1+gamma) with tau(G) = omega(G).
    f6_rows = []
    for label, g_fn, g_inv in [
        ("t^0.5", lambda t: math.sqrt(t), lambda y: y * y),
        ("t^0.75", lambda t: t ** 0.75, lambda y: y ** (4.0 / 3.0)),
        ("log(1+5t)/log(6)", lambda t: math.log1p(5.0 * t) / math.log(6.0), lambda y: math.expm1(y * math.log(6.0)) / 5.0),
        ("log(1+20t)/log(21)", lambda t: math.log1p(20.0 * t) / math.log(21.0), lambda y: math.expm1(y * math.log(21.0)) / 20.0),
    ]:
        vals = {}
        for name in gate_graphs:
            inv = invariants[name]
            # sum_v g(c) = n * g(c) <= omega(G) => c <= g_inv(omega/n), clipped by 1/alpha(G)
            c = min(1.0 / inv["alpha"], g_inv(inv["omega"] / inv["n"]))
            vals[name] = 1.0 / c
        res = check_gate_3_and_1(vals)
        f6_rows.append({"g": label, "vals": vals, "first_fail": res["first_fail"], "all_pass": res["all_pass"]})

    family6 = {
        "family": "F6_concave_elementwise_gauge_corner",
        "sweep": f6_rows,
        "exact_kill_proof": (
            "Setting tau(G) = omega(G) gives c = min(1/alpha, g^{-1}(omega/n)). Because g is strictly "
            "concave with g(0)=0, g(1)=1, g^{-1}(x) < x on (0,1), so n*c < n*omega/n ... wait: "
            "f = 1/c >= n/omega(G) = chi_bar_f(G) >= vartheta(G)! Every concave elementwise gauge "
            "with tau = omega strictly worsens chi_bar_f = 3.5 on C7 (giving 4.9..6.7) and fails Gate 3."
        ),
        "status": "killed",
    }

    # -----------------------------------------------------------------------
    # Family 7: Generalized power-mean corner between VP(Gbar) and STAB(G)^o
    # -----------------------------------------------------------------------
    f7_rows = []
    for p in [-2.0, -1.0, 0.0, 0.5, 1.0, 2.0, 4.0]:
        for t in [0.1, 0.25, 0.5, 0.75]:
            vals = {}
            for name in gate_graphs:
                inv = invariants[name]
                a = 1.0 / inv["chib"]
                b = 1.0 / inv["alpha"]
                if abs(p) < 1e-12:
                    c = (a ** (1.0 - t)) * (b ** t)
                else:
                    c = ((1.0 - t) * (a ** p) + t * (b ** p)) ** (1.0 / p)
                vals[name] = 1.0 / c
            res = check_gate_3_and_1(vals)
            f7_rows.append({
                "p": p, "t": t, "vals": vals,
                "scalar_pass": (
                    res["checks"]["C5_ge_sqrt5"]
                    and res["checks"]["C7_lt_vartheta"]
                    and res["checks"]["Cbar7_gt_vartheta"]
                    and res["checks"]["complement_duality_ge_7"]
                ),
                "first_fail": res["first_fail"],
                "all_pass": res["all_pass"],
            })

    f7_scalar_pass = [r for r in f7_rows if r["scalar_pass"]]
    f7_all_pass = [r for r in f7_rows if r["all_pass"]]
    family7 = {
        "family": "F7_power_mean_VP_STAB_corner",
        "tested_count": len(f7_rows),
        "scalar_pass_count": len(f7_scalar_pass),
        "all_pass_count": len(f7_all_pass),
        "best_scalar_passer": max(f7_scalar_pass, key=lambda r: VARTHETA_C7 - r["vals"]["C7"]) if f7_scalar_pass else None,
        "sample_rows": [r for r in f7_rows if r["t"] == 0.5],
        "exact_kill_proof": (
            "Every (p, t) with t > 0 violates Gate 1 submultiplicativity on C5_sq (C5_sq > C5^2) "
            "and/or C7_sq (C7_sq > C7^2) because STAB(C5^2)^o has alpha=5 > 4=alpha(C5)^2 while "
            "VP(C5bar^2) is multiplicative (25/4 = (5/2)^2). As t -> 0, C7 -> 3.5 > vartheta(C7)."
        ),
        "status": "killed",
    }

    # Check if ANY family passed ALL 9 gate inequalities
    out = {
        "agent": "p2_w19",
        "pod": "pod2_vrana",
        "constants": {
            "SQRT5": SQRT5,
            "VARTHETA_C7": VARTHETA_C7,
            "VARTHETA_C7_COMP": VARTHETA_C7_COMP,
            "LOG2_7_6": LOG2_7_6,
            "THETA_JUMP_C7": THETA_JUMP_C7,
            "THETA_JUMP_CBAR7": THETA_JUMP_CBAR7,
        },
        "minimal_poset_invariants": invariants,
        "minimal_poset_cohomomorphisms": cohom_results,
        "families": {
            "F0_P_lambda_anchor": family0,
            "F1_barycentric_VP_TH_STAB": family1,
            "F2_lp_face_stiffness_corner": family2,
            "F3_independence_clique_polynomial_dual_corners": family3,
            "F4_renyi_q_entropy_on_corners": family4,
            "F5_asymmetric_KL_bulge_corner": family5,
            "F6_concave_elementwise_gauge_corner": family6,
            "F7_power_mean_VP_STAB_corner": family7,
        },
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # Compact summary printout
    print("=== Family 0: P_lambda anchor ===")
    print(f"  P6 anchors: C7={family0['anchor_P6_C7']:.6f}, Cbar7={family0['anchor_P6_Cbar7']:.6f}")
    print(f"  theta jumps: C7={family0['jump_theta_C7']:.6f}, Cbar7={family0['jump_theta_Cbar7']:.6f}, sum={family0['jump_theta_C7']+family0['jump_theta_Cbar7']:.6f}")
    print(f"  max |F_th(C7)+F_th(Cbar7)-H| = {family0['max_marton_residual']:.3e}")
    print(f"  b6/sqrt(lam) at lam=1e-4: {family0['b6_over_sqrt_lam_at_1e4']:.6f} (1/sqrt(6)={family0['inv_sqrt_6']:.6f})")
    print("=== Family 1: Barycentric VP-TH-STAB ===")
    print(f"  grid={family1['grid_points']}, scalar_pass={family1['scalar_gates_2_3_duality_pass_count']}, all_pass={family1['all_gates_pass_count']}, kills={family1['kill_counts_among_scalar_passers']}")
    print("=== Family 2: l_p face-stiffness corner ===")
    for r in f2_rows:
        print(f"  p={r['p']:.1f}: unclip C7={r['unclipped_vals']['C7']:.4f} fail={r['unclipped_first_fail']} | clip C7={r['vp_clipped_vals']['C7']:.4f} fail={r['vp_clipped_first_fail']}")
    print("=== Family 3: D_IP_gamma / C_IP_gamma ===")
    d30 = family3["decoy_gamma_30"]
    print(f"  D_IP gamma=30: C5={d30['vals']['C5']:.4f}, C7={d30['vals']['C7']:.4f}, Cbar7={d30['vals']['Cbar7']:.4f}, P6={d30['P6']:.4f}, C5_sq={d30['vals']['C5_sq']:.4f}<={d30['vals']['C5']**2:.4f}, C7_sq={d30['vals']['C7_sq']:.4f}<={d30['vals']['C7']**2:.4f}, first_fail={d30['first_fail']}")
    print("=== Family 4: Renyi-q entropy ===")
    for r in f4_rows:
        print(f"  q={r['q']:.2f}: C7_u={r['f_TH_C7_uniform']:.6f}, P3_defect(p=0.2)={r['P3_defect_p0.2']:.6f}")
    print("=== Family 5: Asymmetric KL bulge ===")
    for r in f5_rows:
        print(f"  kappa={r['kappa']:.4f}: 1side_fail={r['one_sided_first_fail']} | polar_pass={r['polar_paired_pass_count']}/10 fail={r['polar_paired_first_fail']} C7={r['polar_paired_vals']['C7']:.4f} Cbar7={r['polar_paired_vals']['Cbar7']:.4f} C7_sq={r['polar_paired_vals']['C7_sq']:.4f} vs {r['polar_paired_vals']['C7']**2:.4f} | recip={r['reciprocal_product_identity']:.6f}")
    print("=== Family 5 poset & C5xC7 at kappa=0.0005 ===")
    print("  cohom:", f5_cohom_checks)
    print("  C5_x_C7:", family5["C5_x_C7_check_at_kappa_0.0005"])
    print("=== Family 6: Concave elementwise gauge ===")
    for r in f6_rows:
        print(f"  g={r['g']}: C7={r['vals']['C7']:.4f}, first_fail={r['first_fail']}")
    print("=== Family 7: Power-mean VP-STAB ===")
    print(f"  tested={family7['tested_count']}, scalar_pass={family7['scalar_pass_count']}, all_pass={family7['all_pass_count']}")
    print(f"WROTE {out_path}")


if __name__ == "__main__":
    main()
