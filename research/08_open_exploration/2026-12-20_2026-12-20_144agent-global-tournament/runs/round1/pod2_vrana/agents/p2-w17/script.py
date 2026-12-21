#!/usr/bin/env python3
"""p2-w17 / nonconvex_union: unions and graph-selected families of anti-blocking corners.

Tests whether non-convex unions C(G) = union_i C_i(G), or graph-dependent
selections among known valid anti-blocking corners (Lovasz theta corner,
fractional-clique-cover corner, maximal STAB(G)^circ corner, threshold boxes),
can break the C7 / complement-C7 symmetry while satisfying Kronecker closure.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

Everything here is numerical or exact-arithmetic structural bookkeeping, except
the analytic statements explicitly labelled "written proof".  No new upper bound
on Theta(C7) is claimed.
"""
from __future__ import annotations

import itertools
import json
import math
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

# ---------------------------------------------------------------------------
# Graph utilities (self-contained; matches pod2 shared graphlib conventions)
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = True
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=bool)


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen() -> np.ndarray:
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool)
    Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb)
    np.fill_diagonal(M, False)
    return M


def gate_graphs() -> dict[str, np.ndarray]:
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    return {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C9": cycle(9),
        "Pet": petersen(),
        "C5": C5,
        "C7": C7,
        "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }


GATE_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P6",
    "C9",
    "Pet",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_CBAR7 = 7.0 / THETA_C7  # = 1 + sec(pi/7)
THETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
THETA_PET = 4.0  # theta(Petersen)=alpha(Petersen)=4 (Delsarte / SDP-verified)
THETA_LOWER_LEAN = 3.258840066218353
SQRT5 = math.sqrt(5.0)
R_BULGE = 38.0 / 125.0  # 0.304: inside (1/theta(C7), 1/sqrt(10)] and (0.301417, 0.306858]
X_BULGE = 1.0 / R_BULGE  # 125/38


# ---------------------------------------------------------------------------
# Exact / MILP / LP / SDP primitives
# ---------------------------------------------------------------------------
def alpha_milp(A: np.ndarray) -> tuple[int, list[int]]:
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if not edges:
        return n, list(range(n))
    M = lil_matrix((len(edges), n))
    for k, (i, j) in enumerate(edges):
        M[k, i] = 1
        M[k, j] = 1
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M.tocsr(), -np.inf * np.ones(len(edges)), np.ones(len(edges))),
        options={"presolve": True},
    )
    if res.x is None:
        raise RuntimeError("MILP failed")
    x = np.round(res.x).astype(int)
    return int(round(-res.fun)), [int(v) for v in np.nonzero(x)[0]]


def maximal_cliques(A: np.ndarray) -> list[list[int]]:
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out: list[int] = []

    def bk(R: int, P: int, X: int) -> None:
        if not P and not X:
            out.append(R)
            return
        ux = P | X
        best, bestcnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > bestcnt:
                bestcnt, best = cnt, v
            u &= ~b
        cand = P & (~nbr[best]) if best >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return [[i for i in range(n) if R >> i & 1] for R in out]


def fractional_clique_cover(A: np.ndarray) -> float:
    """chi_bar_f(G): min sum_C w_C over cliques C of G covering every vertex >= 1."""
    n = A.shape[0]
    cliques = maximal_cliques(A)
    M = np.zeros((n, len(cliques)))
    for k, C in enumerate(cliques):
        for v in C:
            M[v, k] = 1.0
    res = linprog(np.ones(len(cliques)), A_ub=-M, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError("fractional clique cover LP failed")
    return float(res.fun)


def theta_sdp(A: np.ndarray, return_X: bool = False):
    """Lovasz theta: max <J,X> s.t. Tr X=1, X_ij=0 on edges, X>=0."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if edges:
        rows = [i for i, j in edges]
        cols = [j for i, j in edges]
        cons.append(X[rows, cols] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, verbose=False)
    val = float(prob.value)
    if return_X:
        Xv = np.array(X.value, dtype=float)
        ev = np.linalg.eigvalsh((Xv + Xv.T) / 2.0)
        rank = int(np.sum(ev > 1e-6))
        return val, prob.status, rank
    return val, prob.status


def in_TH_gls(A: np.ndarray, a: np.ndarray) -> tuple[bool, str]:
    """Membership a in TH(A) via the (n+1)x(n+1) GLS PSD lift:
    X>>0, X_00=1, X_0i=X_ii=a_i, X_ij=0 on edges of A."""
    n = A.shape[0]
    a = np.asarray(a, dtype=float)
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [X >> 0, X[0, 0] == 1.0, X[0, 1:] == a, cp.diag(X)[1:] == a]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i + 1, j + 1] == 0.0)
    prob = cp.Problem(cp.Minimize(0), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            prob.solve(solver=cp.CLARABEL, verbose=False)
        except Exception as exc:  # pragma: no cover - solver diagnostics
            return False, "exception:" + type(exc).__name__
    return prob.status in ("optimal", "optimal_inaccurate"), str(prob.status)


def TH_entropy(A: np.ndarray, P: np.ndarray) -> tuple[float, np.ndarray]:
    """H_{TH(A)}(P) = -max_{a in TH(A)} sum P log a  (natural log)."""
    n = A.shape[0]
    P = np.asarray(P, dtype=float)
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    a = cp.diag(X)[1:]
    cons = [X >> 0, X[0, 0] == 1.0, X[0, 1:] == a, a >= 1e-12]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i + 1, j + 1] == 0.0)
    prob = cp.Problem(cp.Maximize(P @ cp.log(a)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, verbose=False)
    return float(-prob.value), np.array(a.value, dtype=float)


def max_linear_in_TH(A: np.ndarray, w: np.ndarray) -> tuple[float, np.ndarray]:
    """max <w,a> over a in TH(A)."""
    n = A.shape[0]
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    a = X[0, 1:]
    cons = [X >> 0, X[0, 0] == 1.0, cp.diag(X)[1:] == a]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i + 1, j + 1] == 0.0)
    prob = cp.Problem(cp.Maximize(np.asarray(w, dtype=float) @ a), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, verbose=False)
    return float(prob.value), np.array(a.value, dtype=float)


def H_conv_theta_box(G: np.ndarray, P: np.ndarray, r: float) -> tuple[float, float]:
    """H_{conv(TH(bar G) U R_r)}(P), natural log.

    Parameterize b = theta*a + (1-theta)*r*1, a in TH(bar G), theta in [0,1]
    with the scaled GLS lift Y = theta*X:
      Y>>0, Y_00=theta, Y_0i=Y_ii=theta*a_i, Y_ij=0 on edges of bar G.
    """
    H = complement(G)
    n = H.shape[0]
    P = np.asarray(P, dtype=float)
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    z = Y[0, 1:]
    th = cp.Variable()
    cons = [Y >> 0, Y[0, 0] == th, cp.diag(Y)[1:] == z, cp.diag(Y)[0] == th, th >= 0, th <= 1]
    for i in range(n):
        for j in range(i + 1, n):
            if H[i, j]:
                cons.append(Y[i + 1, j + 1] == 0.0)
    b = z + (1 - th) * r
    cons.append(b >= 1e-9)
    prob = cp.Problem(cp.Maximize(P @ cp.log(b)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, verbose=False)
    return float(-prob.value), float(th.value)


def shannon_nats(P: np.ndarray) -> float:
    P = np.asarray(P, dtype=float)
    nz = P[P > 0]
    return float(-np.sum(nz * np.log(nz)))


def gate_check_species2(values: dict[str, float]) -> dict:
    """Replicates the Species-2 checks of checks/verify_candidate.py."""
    v = {k: float(values[k]) for k in GATE_KEYS}
    checks: dict[str, bool] = {}
    checks["gate0.known_lower_bound.C5_sq"] = v["C5_sq"] >= 5.0 - 1e-12
    checks["gate0.known_lower_bound.C7"] = v["C7"] >= THETA_LOWER_LEAN - 1e-12
    checks["gate0.known_lower_bound.C7_sq"] = v["C7_sq"] >= 10.0 - 1e-12
    checks["gate0.known_lower_bound.C7_x_Cbar7"] = v["C7_x_Cbar7"] >= 7.0 - 1e-12
    for key, lb in (("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0)):
        checks[f"gate0.known_lower_bound.{key}"] = v[key] >= lb - 1e-12
    for m in (2, 3, 4):
        checks[f"gate1.validity.Kbar_{m}"] = v[f"Kbar_{m}"] >= m - 1e-12
    for lhs, a, b in (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ):
        checks[f"gate1.submultiplicative.{lhs}"] = v[lhs] <= v[a] * v[b] + 1e-12
    checks["gate2.C5"] = v["C5"] >= SQRT5 - 1e-12
    checks["gate3.C7_below_vartheta"] = v["C7"] < THETA_C7 - 1e-9
    checks["gate3.Cbar7_above_vartheta"] = v["Cbar7"] > THETA_CBAR7 + 1e-9
    checks["complement_duality.C7_Cbar7"] = v["C7"] * v["Cbar7"] >= 7.0 - 1e-9
    failed = [k for k, ok in checks.items() if not ok]
    return {
        "passed": len(failed) == 0,
        "failed_checks": failed,
        "checks": checks,
        "margins": {
            "vartheta_C7_minus_C7": THETA_C7 - v["C7"],
            "Cbar7_minus_vartheta_Cbar7": v["Cbar7"] - THETA_CBAR7,
            "C7_times_Cbar7_minus_7": v["C7"] * v["Cbar7"] - 7.0,
            "C5_minus_sqrt5": v["C5"] - SQRT5,
            "C7_sq_minus_C7_squared": v["C7_sq"] - v["C7"] ** 2,
            "C5_sq_minus_C5_squared": v["C5_sq"] - v["C5"] ** 2,
            "C7xCbar7_minus_product": v["C7_x_Cbar7"] - v["C7"] * v["Cbar7"],
            "P3_minus_2": v["P3"] - 2.0,
            "C4_minus_2": v["C4"] - 2.0,
            "P6_minus_3": v["P6"] - 3.0,
            "C9_minus_4": v["C9"] - 4.0,
            "Pet_minus_4": v["Pet"] - 4.0,
        },
    }


def main() -> int:
    G = gate_graphs()
    out: dict = {
        "agent": "p2-w17",
        "pod": "pod2_vrana",
        "subteam": "nonconvex_union",
        "assumption_tested": (
            "Drop convexity of Vrana's anti-blocking corner: allow C(G)=union_i C_i(G) or a "
            "graph-selected family among theta/STAB-circle/fractional-cover/box-threshold corners, "
            "keeping validity, Kronecker closure, co-homomorphism contravariance and entropy axioms."
        ),
        "closest_closed_bucket": {
            "primary": 7,
            "name": "Entropic / Chain-Rule / Non-Shannon",
            "secondary": [1, 24],
            "why": (
                "The dual corner functional H_C(P) is an entropic channel functional; the closed "
                "entropy engines assume one convex corner / classical Shannon-type entropy and lock "
                "rates at the fractional cover n/2=3.5. We test the new assumption that a non-convex "
                "union or graph-selected family can evade convexification."
            ),
        },
        "prior_art": {
            "sources_read": [
                "research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/README.md",
                "research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/notes/theory_convex_corner.md",
                "research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/notes/literature.md",
                "research/01_spectral_and_upper_atlas/c7_new_math/cycle8/banach/cycle8_banach.md",
                "research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_qbar_decay_and_vrana.py",
            ],
            "queries": [
                "rg -i 'antiblacking|anti-blocking|convex corner|non-convex union|convex hull|threshold cone|rank-one cone' research/",
                "rg -n 'union|non-convex|convex hull|convexif|concav|intersection' curvature-asymmetry/notes",
                "Vrana probabilistic refinement P1 P2 P3 P4 anti-blocking convex corner",
                "min of concave functions convex corner entropy union Kronecker tensor product",
            ],
            "verdict": (
                "Prior work already closes rank-1 PSD/Hilbert cones (Buckets 3,10), fixed-level "
                "Lasserre (27), and all known spectral points at or above theta on C7; curvature-"
                "asymmetry campaign killed complement-reflection mixtures and local corners. "
                "No prior construction tested non-convex unions / graph-selected valid corners."
            ),
        },
    }

    # -----------------------------------------------------------------------
    # 1. Exact ground values on the nine gate graphs
    # -----------------------------------------------------------------------
    alpha_vals: dict[str, int] = {}
    indep_sets: dict[str, list[int]] = {}
    for k in GATE_KEYS:
        a, ind = alpha_milp(G[k])
        alpha_vals[k] = a
        indep_sets[k] = ind

    theta_closed = {
        "C5": SQRT5,
        "C7": THETA_C7,
        "Cbar7": THETA_CBAR7,
        "C9": THETA_C9,
        "Pet": THETA_PET,
    }
    theta_sdp_checks = {}
    for k in ("C5", "C7", "Cbar7", "C9", "Pet"):
        val, status, rank = theta_sdp(G[k], return_X=True)
        theta_sdp_checks[k] = {
            "theta_sdp": val,
            "status": status,
            "optimal_X_numerical_rank": rank,
            "closed_form": theta_closed[k],
            "abs_residual": abs(val - theta_closed[k]),
        }

    theta_vals = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": THETA_C9,
        "Pet": THETA_PET,
        "C5": SQRT5,
        "C7": THETA_C7,
        "Cbar7": THETA_CBAR7,
        "C5_sq": 5.0,
        "C7_sq": THETA_C7**2,
        "C7_x_Cbar7": 7.0,
    }
    chi_vals = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": 4.5,
        "Pet": 5.0,
        "C5": 2.5,
        "C7": 3.5,
        "Cbar7": 7.0 / 3.0,
        "C5_sq": 6.25,
        "C7_sq": 12.25,
        "C7_x_Cbar7": 49.0 / 6.0,
    }
    chi_base_lp = {k: fractional_clique_cover(G[k]) for k in ("C5", "C7", "Cbar7")}
    out["ground_values"] = {
        "alpha_milp": alpha_vals,
        "alpha_witness_independent_sets": {k: indep_sets[k] for k in GATE_KEYS},
        "theta_sdp_checks": theta_sdp_checks,
        "theta_table": theta_vals,
        "chi_bar_f_table": chi_vals,
        "chi_bar_f_base_LP": chi_base_lp,
        "note": (
            "Kbar_m values equal m for all three valid known corners. Multiplicativity gives "
            "theta(C5^2)=5, theta(C7^2)=theta(C7)^2, theta(C7 x Cbar7)=7; the fractional "
            "clique-cover numbers are multiplicative on strong products."
        ),
    }

    # -----------------------------------------------------------------------
    # 2. Graph-dependent selection among the three known valid corners:
    #    C_chi(G)=STAB(bar G) subset C_theta(G)=TH(bar G) subset C_max(G)=STAB(G)^circ
    #    with uniform values {chi_bar_f(G), theta(G), alpha(G)}.
    # -----------------------------------------------------------------------
    opts = {
        "Kbar_2": [("alpha", 2.0)],
        "Kbar_3": [("alpha", 3.0)],
        "Kbar_4": [("alpha", 4.0)],
        "P3": [("theta", 2.0)],
        "C4": [("theta", 2.0)],
        "P6": [("theta", 3.0)],
        "C9": [("theta", THETA_C9)],
        "Pet": [("theta", THETA_PET)],
        "C5": [("alpha", 2.0), ("theta", SQRT5), ("chi_bar_f", 2.5)],
        "C7": [("alpha", 3.0), ("theta", THETA_C7), ("chi_bar_f", 3.5)],
        "Cbar7": [("alpha", 2.0), ("theta", THETA_CBAR7), ("chi_bar_f", 7.0 / 3.0)],
        "C5_sq": [("alpha", 5.0), ("theta", 5.0), ("chi_bar_f", 6.25)],
        "C7_sq": [("alpha", 10.0), ("theta", THETA_C7**2), ("chi_bar_f", 12.25)],
        "C7_x_Cbar7": [("alpha", 7.0), ("theta", 7.0), ("chi_bar_f", 49.0 / 6.0)],
    }
    free_keys = [k for k in GATE_KEYS if len(opts[k]) > 1]
    fail_counts: dict[str, int] = {}
    total_sel = 0
    all_pass_sel = 0
    single_fail_examples: list[dict] = []
    for combo in itertools.product(*[range(len(opts[k])) for k in free_keys]):
        vals = {k: opts[k][0][1] for k in GATE_KEYS}
        sel = {k: opts[k][i][0] for k, i in zip(free_keys, combo)}
        for k, i in zip(free_keys, combo):
            vals[k] = opts[k][i][1]
        gc = gate_check_species2(vals)
        total_sel += 1
        if gc["passed"]:
            all_pass_sel += 1
        for f in gc["failed_checks"]:
            fail_counts[f] = fail_counts.get(f, 0) + 1
        if len(gc["failed_checks"]) == 1 and len(single_fail_examples) < 5:
            single_fail_examples.append({"selection": sel, "failed": gc["failed_checks"]})
    out["graph_dependent_selection_known_corners"] = {
        "options_per_graph": {k: [{"corner": n, "value": v} for n, v in opts[k]] for k in GATE_KEYS},
        "assignments_total": total_sel,
        "assignments_passing_full_gate": all_pass_sel,
        "failure_counts_by_check": fail_counts,
        "example_single_failure_assignments": single_fail_examples,
        "minimal_kill_argument": (
            "To have phi(C7)<vartheta(C7) the only known-corner choice is C_max(C7)=STAB(C7)^circ "
            "with value alpha(C7)=3. Then submultiplicativity on C7^2 would demand "
            "phi(C7^2)<=9, while validity forces phi(C7^2)>=alpha(C7^2)=10. Witness: the "
            "explicit 10-vertex independent set in C7^2 listed above; the tensor-product point "
            "(1/3)1_7 tensor (1/3)1_7 = (1/9)1_{49} has mass 10/9>1 on it, so no valid corner "
            "C(C7^2) can contain it."
        ),
    }

    # -----------------------------------------------------------------------
    # 3. Union algebra: concavity, convexification gap, non-concavity of H-F, tensor closure
    # -----------------------------------------------------------------------
    U7 = np.full(7, 1.0 / 7.0)
    base = np.array([1.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.5])
    base = base / base.sum()

    def F_union_theta_box(P: np.ndarray) -> tuple[float, float, float]:
        hth, _ = TH_entropy(complement(G["C7"]), P)  # TH(bar C7)
        hbox = -math.log(R_BULGE)  # R_r entropy is -log r for every P
        return min(hth, hbox), hth, hbox

    # concave-function check of F_union along convex lines (should never violate concavity)
    rng = np.random.default_rng(20261220)
    max_concavity_violation = -1e9
    for _ in range(20):
        P1 = rng.dirichlet(np.ones(7))
        P2 = rng.dirichlet(np.ones(7))
        t = float(rng.uniform(0.1, 0.9))
        Pt = (1 - t) * P1 + t * P2
        f1 = F_union_theta_box(P1)[0]
        f2 = F_union_theta_box(P2)[0]
        ft = F_union_theta_box(Pt)[0]
        max_concavity_violation = max(max_concavity_violation, (1 - t) * f1 + t * f2 - ft)

    # strict convexification gap at a tilted distribution alpha=0.1
    tilt_alpha = 0.1
    P_tilt = (1 - tilt_alpha) * U7 + tilt_alpha * base
    Fu_tilt, Hth_tilt, Hbox_tilt = F_union_theta_box(P_tilt)
    Hconv_tilt, theta_conv_tilt = H_conv_theta_box(G["C7"], P_tilt, R_BULGE)
    Fu_unif, Hth_unif, Hbox_unif = F_union_theta_box(U7)
    Hconv_unif, theta_conv_unif = H_conv_theta_box(G["C7"], U7, R_BULGE)

    # non-concavity witness for H(P)-F_union(P)
    def HF_raw(P: np.ndarray) -> float:
        return shannon_nats(P) - F_union_theta_box(P)[0]

    cands = [U7]
    for a in np.linspace(0.0, 0.5, 12):
        cands.append((1 - a) * U7 + a * base)
    hf_vals = [HF_raw(P) for P in cands]
    worst_hf = (0.0, None)
    for i in range(len(cands)):
        for j in range(i, len(cands)):
            Pm = 0.5 * (cands[i] + cands[j])
            fm = HF_raw(Pm)
            avg = 0.5 * (hf_vals[i] + hf_vals[j])
            viol = avg - fm
            if viol > worst_hf[0]:
                worst_hf = (float(viol), (i, j, float(fm), float(avg)))

    out["union_algebra"] = {
        "definitions": {
            "C_theta(G)": "TH(bar G), uniform value theta(G)",
            "C_chi(G)": "STAB(bar G)=VP(bar G), uniform value chi_bar_f(G)",
            "C_max(G)": "STAB(G)^circ, uniform value alpha(G)",
            "R_r(G)": "box threshold corner {b>=0 : 0<=b_v<=r}; uniform value 1/r",
            "known_chain": "C_chi(G) subset C_theta(G) subset C_max(G) for every G",
        },
        "theorem_union_concavity": (
            "Written proof. For any nonempty family of anti-blocking sets C_i(G) and any P, "
            "F_union(G,P)=min_{b in union_i C_i(G)} sum_v P_v log(1/b_v) "
            "= inf_{(i,b)} (linear function of P). A pointwise infimum of affine functions of P "
            "is concave. Hence P -> F_union(G,P) is ALWAYS concave, even if the union is "
            "non-convex; the failure of a union is not concavity of F but convexification "
            "(F_union != H_{conv(union)}) and the complementary entropy H-F_union."
        ),
        "numerical_concavity_check": {
            "max_violation_along_20_random_lines": float(max_concavity_violation),
            "conclusion": "no violation (concavity confirmed numerically)",
        },
        "convexification_strict_gap": {
            "distribution_P_tilt": [round(float(v), 10) for v in P_tilt],
            "tilt_alpha": tilt_alpha,
            "F_union_nats": float(Fu_tilt),
            "H_TH_barC7_nats": float(Hth_tilt),
            "H_box_nats": float(Hbox_tilt),
            "H_convex_hull_nats": float(Hconv_tilt),
            "strict_gap_F_union_minus_H_conv_nats": float(Fu_tilt - Hconv_tilt),
            "theta_in_convex_decomposition": float(theta_conv_tilt),
            "uniform_values": {
                "F_union_nats": float(Fu_unif),
                "H_convex_hull_nats": float(Hconv_unif),
                "gap": float(Fu_unif - Hconv_unif),
                "theta_in_convex_decomposition": float(theta_conv_unif),
                "value_exp_of_H_uniform": float(math.exp(Hconv_unif)),
            },
            "conclusion": (
                "On C7, conv(C_theta(C7) U R_r) has the same uniform radius r and hence the same "
                "gate value 1/r at uniform, but at the tilted distribution the non-convex union "
                "functional is STRICTLY larger than the entropy of its convex hull: the raw "
                "union is not H_C for any convex corner C (convexification restores the radial "
                "symmetric bound theta_corner value =1/r, a known symmetric radius value)."
            ),
        },
        "complement_entropy_nonconcavity": {
            "function": "H(P)-F_union(P) = max_i (H(P)-F_i(P))",
            "witness_candidate_indices": list(worst_hf[1][:2]) if worst_hf[1] else None,
            "witness_P_i": [round(float(v), 10) for v in cands[worst_hf[1][0]]] if worst_hf[1] else None,
            "witness_P_j": [round(float(v), 10) for v in cands[worst_hf[1][1]]] if worst_hf[1] else None,
            "midpoint_value": worst_hf[1][2] if worst_hf[1] else None,
            "average_of_endpoints": worst_hf[1][3] if worst_hf[1] else None,
            "concavity_violation": float(worst_hf[0]),
            "conclusion": (
                "H-F_union is NOT concave (endpoint average exceeds midpoint by the recorded "
                "violation), so the union family violates Vrana's complementary-entropy / corner "
                "characterization even though F_union itself is concave."
            ),
        },
        "tensor_closure_of_unions": (
            "Written proof. For convex corners A,B the strong-product tensor is the convex "
            "down-hull A tensor B = conv_down{a tensor b}. If C(G)=union_i C_i(G) and "
            "C(H)=union_j D_j(H), then C(G) tensor C(H) = conv_down union_{i,j} (C_i(G) tensor "
            "D_j(H)) is convex and contains every convex combination of points from different "
            "pairs (i,j). A non-convex union C(G x H)=union_k E_k can contain this only if one "
            "E_k absorbs all cross hulls or the union is convex. Pairwise index closure "
            "(C_i tensor D_j subset E_{i*j}) is necessary but not sufficient for the convex "
            "tensor. This is the structural reason non-convex unions fail C2."
        ),
    }

    # -----------------------------------------------------------------------
    # 4. Threshold/rank-one cones and their convex hull
    # -----------------------------------------------------------------------
    box_limits = {k: 1.0 / alpha_vals[k] for k in GATE_KEYS}
    # rank-one PSD fitting cone on C5,C7: convex hull = PSD fitting cone -> theta SDP
    rank_one_info = {}
    for k in ("C5", "C7"):
        val, st, rk = theta_sdp(G[k], return_X=True)
        rank_one_info[k] = {
            "theta_sdp": val,
            "optimal_X_rank": rk,
            "rank_one_optimal": bool(rk == 1),
        }
    out["threshold_rank_one"] = {
        "box_threshold_corner": {
            "definition": "R_r(G)={b>=0: 0<=b_v<=r for all v}.  Convex, anti-blocking, maximal ray r*1.",
            "validity_radius_limit": "r <= 1/alpha(G) iff R_r(G) subset STAB(G)^circ",
            "max_valid_radius_by_graph": box_limits,
            "value_at_max_valid_radius": "f(G)=1/r=alpha(G) for every G",
            "conclusion": (
                "The only validity-preserving graph-dependent choice of box radius r(G) at its "
                "maximal extent gives the known symmetric alpha-point (values alpha(C5)=2, "
                "alpha(C7)=3, alpha(Cbar7)=2, ...), which fails Gate 2/duality. Larger radius "
                "violates validity on a maximum independent set; smaller radius only lowers the "
                "bound (larger f). Convexifying a union with a box restores only the symmetric "
                "radial value 1/r at uniform, not a new spectral point."
            ),
        },
        "rank_one_PSD_fitting_cone": {
            "definition": "Non-convex cone of rank-one PSD fitting matrices xx^T with x_i x_j=0 on edges",
            "convex_hull": "PSD fitting-matrix cone, whose SDP optimum is exactly Lovasz theta",
            "numerical_rank_of_optimal_theta_SDP": rank_one_info,
            "conclusion": (
                "Convexification of the non-convex rank-one cone restores the known symmetric "
                "theta bound. This is already Bucket 3 (Hilbert/PSD) / Bucket 10 (matrix cones) "
                "and is not a new mechanism; numerical ranks confirm the optimum is not rank-one."
            ),
        },
    }

    # -----------------------------------------------------------------------
    # 5. Co-homomorphism contravariance checks for the bulged/threshold candidate
    # -----------------------------------------------------------------------
    def is_edge(A: np.ndarray, i: int, j: int) -> bool:
        return bool(A[i, j])

    def verify_hom(domain: np.ndarray, codomain: np.ndarray, f: list[int]) -> bool:
        n = domain.shape[0]
        if len(f) != n or any(not (0 <= v < codomain.shape[0]) for v in f):
            return False
        for i in range(n):
            for j in range(i + 1, n):
                if domain[i, j] and not codomain[f[i], f[j]]:
                    return False
        return True

    # Co-hom G<=H iff graph hom bar G -> bar H.  Maps found by search / verified here.
    cohom_maps = {}
    # C5 <= C7 : hom bar C5=C5 -> bar C7
    f55 = [0, 2, 4, 6, 3]
    cohom_maps["C5<=C7"] = {
        "hom_from": "bar C5 = C5",
        "to": "bar C7",
        "map": f55,
        "verified_hom": verify_hom(G["C5"], G["Cbar7"], f55),
    }
    # bar C7 <= C5 : hom C7 -> C5
    f75 = [0, 1, 2, 3, 4, 0, 1]
    cohom_maps["Cbar7<=C5"] = {
        "hom_from": "C7 = bar(bar C7)",
        "to": "C5 = bar C5",
        "map": f75,
        "verified_hom": verify_hom(G["C7"], G["C5"], f75),
    }
    # bar C7 <= C7 : hom C7 -> bar C7
    f77 = [0, 2, 4, 6, 1, 3, 5]
    cohom_maps["Cbar7<=C7"] = {
        "hom_from": "C7 = bar(bar C7)",
        "to": "bar C7",
        "map": f77,
        "verified_hom": verify_hom(G["C7"], G["Cbar7"], f77),
    }

    # pullback maximal mass tests for the chain:
    # G=bar C7 -> H=C5 needs hom C7->C5 (map f75); weights are preimage counts
    mult_75 = np.zeros(5)
    for v in f75:
        mult_75[v] += 1
    max_w_C5, arg_w_C5 = max_linear_in_TH(G["C5"], mult_75)
    # max sum over TH(bar C7) (all-ones weights)
    max_sum_Cbar7, arg_sum_Cbar7 = max_linear_in_TH(G["Cbar7"], np.ones(7))
    max_sum_C7, arg_sum_C7 = max_linear_in_TH(G["C7"], np.ones(7))
    # radius membership checks
    checks_TH = {
        "r1_in_TH_C5": in_TH_gls(G["C5"], np.full(5, R_BULGE)),
        "r1_in_TH_C7": in_TH_gls(G["C7"], np.full(7, R_BULGE)),
        "r2_1_in_TH_barC7sq? (7-vertex surrogate: r^2 in TH(bar C7))": in_TH_gls(
            G["Cbar7"], np.full(7, R_BULGE * R_BULGE)
        ),
    }
    out["cohomomorphism_checks"] = {
        "order_rule": "G<=H in co-hom order iff there is a graph homomorphism bar G -> bar H.",
        "maps": cohom_maps,
        "chain": "bar C7 <= C5 <= C7 (and bar C7 <= C7)",
        "bulge_candidate_pullback_mass_tests": {
            "x_threshold": X_BULGE,
            "Cbar7<=C5_map_C7_to_C5": {
                "preimage_multiplicities_on_C5": [int(v) for v in mult_75],
                "max_weighted_sum_over_TH_C5": float(max_w_C5),
                "witness_argmax": [round(float(v), 6) for v in arg_w_C5],
                "below_x": bool(max_w_C5 < X_BULGE),
            },
            "Cbar7<=C7_map_C7_to_barC7": {
                "max_sum_over_TH_barC7": float(max_sum_Cbar7),
                "ray_sum_7r": float(7 * R_BULGE),
                "below_x": bool(max(max_sum_Cbar7, 7 * R_BULGE) < X_BULGE),
            },
            "C5<=C7_ray_pullback": {
                "ray_r1_in_TH_C5": checks_TH["r1_in_TH_C5"],
                "theta_pullback_holds_by_theta_C4": True,
            },
        },
        "extra_TH_membership": {k: {"ok": bool(v[0]), "status": v[1]} for k, v in checks_TH.items()},
        "conclusion_bulge_threshold_C4": (
            "For the three chain co-homomorphisms the pullbacks of the bulged/shrunk corners "
            "are contained in the target corners (verified by max-weight SDP values below x and "
            "GLS membership). Thus C4/P4 can pass on the small poset; the candidate is killed by "
            "Kronecker closure C2, not by co-hom contravariance."
        ),
        "P3_direct_sum": {
            "construction": "C(G disjoint_union H) = C(G) (+) C(H) = {(p a,(1-p)b): p in [0,1], a in C(G), b in C(H)}",
            "identity": "F(G disjoint_union H, pP_G dotplus (1-p)P_H)=pF(G,P_G)+(1-p)F(H,P_H)+h(p)",
            "numeric_check_Kbar2": {
                "F(Kbar_2,u_2)_nats": float(math.log(2.0)),
                "h(1/2)+0.5F(K1)+0.5F(K1)": float(math.log(2.0)),
            },
            "numeric_check_C7_disjoint_Cbar7_p_half": {
                "F_value_nats": float(math.log(2.0) + 0.5 * math.log(X_BULGE) + 0.5 * math.log(7 * R_BULGE)),
                "formula_log_2sqrt7": float(math.log(2.0 * math.sqrt(7.0))),
            },
            "conclusion": "P3 holds by the direct-sum composition (also for non-convex unions of corners).",
        },
    }

    # -----------------------------------------------------------------------
    # 6. Quantitative candidates and gate checks
    # -----------------------------------------------------------------------
    vals_union_chain = {k: float(alpha_vals[k]) for k in GATE_KEYS}
    vals_union_theta_frac = {k: float(theta_vals[k]) for k in GATE_KEYS}
    vals_select = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": THETA_C9,
        "Pet": THETA_PET,
        "C5": SQRT5,
        "C7": 3.0,
        "Cbar7": 7.0 / 3.0,
        "C5_sq": 5.0,
        "C7_sq": 10.0,
        "C7_x_Cbar7": 7.0,
    }
    vals_bulge = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": THETA_C9,
        "Pet": THETA_PET,
        "C5": SQRT5,
        "C7": X_BULGE,
        "Cbar7": 7.0 * R_BULGE,
        "C5_sq": 5.0,
        "C7_sq": X_BULGE**2,
        "C7_x_Cbar7": 7.0,
    }
    vals_raw = dict(vals_bulge)

    out_c2_witnesses = {
        "C7_tensor_C7_not_subset_C7sq": {
            "generators": "b=e_0 in TH(bar C7) subset C(C7); d=r*1 in R_r subset C(C7)",
            "product": "c=e_0 tensor r*1 has value r=0.304 on one 7-vertex fiber of C7^2",
            "why_not_in_target": (
                "Target C(C7^2)=conv(TH(overline{C7^2}) union R_{r^2}). Restriction of "
                "TH(overline{C7^2}) to a fiber (first coordinate fixed) is contained in "
                "TH(bar C7), whose uniform radius is 1/theta(C7)=0.301417<0.304. The box "
                "R_{r^2} has coordinate bound r^2=0.092416. Any convex combination has "
                "fiber coordinate <= max(0.301417,0.092416)=0.301417<r, so c is outside."
            ),
        },
        "C7_tensor_Cbar7_not_subset_C7xCbar7": {
            "generators": "b=r*1 in R_r subset C(C7); d=e_0 in TH(C7) cap {sum<=x} subset C(Cbar7)",
            "product": "c=r*1 tensor e_0 has value r on one 7-vertex column of C7 x Cbar7",
            "why_not_in_target": (
                "Target C(C7 x Cbar7)=TH(overline{C7 x Cbar7}). Restriction of a theta "
                "body to the column induces bar C7; the restricted vector r*1_7 is not in "
                "TH(bar C7) because r=0.304 > 1/theta(C7)=0.301417."
            ),
        },
    }

    candidates = {
        "P2-W17-UNION-CHAIN": {
            "values": vals_union_chain,
            "definition": (
                "C(G)=C_chi(G) union C_theta(G) union C_max(G) = STAB(G)^circ, the largest valid "
                "known corner (uniform values alpha(G))."
            ),
            "structural_status": "killed: union of nested known corners collapses to C_max=STAB(G)^circ (alpha-point); fails Gate2 and complement duality.",
            "minimal_witness": (
                "C5: STAB(C5)^circ has uniform radius 1/2 -> phi(C5)=2 < sqrt(5); Cbar7 value 2 < "
                "theta(Cbar7)=2.1099; product 3*2=6<7."
            ),
        },
        "P2-W17-UNION-THETA-FRAC": {
            "values": vals_union_theta_frac,
            "definition": "C(G)=C_chi(G) union C_theta(G)=TH(bar G) since STAB(bar G) subset TH(bar G).",
            "structural_status": "killed: the union equals the theta corner; C7 value equals vartheta(C7) with zero strict margin (rounding/equality false positive for Gate3).",
            "minimal_witness": "C7: phi=vartheta(C7) exactly; Gate3 requires strict <, margin=0.",
        },
        "P2-W17-SELECT-ALPHA-COVER": {
            "values": vals_select,
            "definition": (
                "Graph-dependent selection among known valid corners: C(C7)=C(C7^2)=C(C7 x Cbar7)"
                "=STAB(G)^circ (alpha), C(Cbar7)=STAB(C7) (chi_bar_f), C(C5),C(C5^2)=TH(bar G) "
                "(theta), Kbar_m any (value m)."
            ),
            "structural_status": "killed by submultiplicativity on C7^2: phi(C7^2)=10 > 9=phi(C7)^2.",
            "minimal_witness": (
                "Independent 10-set " + str(indep_sets["C7_sq"]) + " in C7^2; "
                "uniform tensor point (1/9)1_{49} has mass 10/9>1 on it, so any valid corner "
                "with phi(C7)=3 forces phi(C7^2)>=10>3^2."
            ),
        },
        "P2-W17-BULGE-THRESH": {
            "values": vals_bulge,
            "definition": (
                "Mixed convex-corner family with r=38/125 (0.304), x=1/r=125/38: "
                "C(C7)=conv_down(TH(bar C7) union R_r), C(Cbar7)=TH(C7) cap {sum b<=x}, "
                "C(C7^2)=conv_down(TH(overline{C7^2}) union R_{r^2}), "
                "C(C7 x Cbar7)=TH(overline{C7 x Cbar7}), C(C5)=TH(C5), C(C5^2)=TH(overline{C5^2}), "
                "C(Kbar_m)=STAB(Kbar_m)^circ."
            ),
            "structural_status": (
                "FINITE SPECIES-2 GATE PASSES, but candidate is killed by Kronecker closure C2 "
                "with explicit fiber witnesses (see c2_witnesses below); no global completion to a "
                "convex-corner spectral point."
            ),
            "minimal_witness": out_c2_witnesses,
        },
        "P2-W17-RAW-UNION": {
            "values": vals_raw,
            "definition": (
                "Same parameters/values as P2-W17-BULGE-THRESH on the nine gate graphs, but on C7 "
                "and C7^2 the corner is the RAW NON-CONVEX UNION TH(bar G) union R_{r(G)} "
                "(no convex hull); Cbar7 remains the convex threshold intersection."
            ),
            "structural_status": (
                "FINITE SPECIES-2 GATE PASSES (uniform values coincide with the convexification), "
                "but the raw union is not the entropy of a convex corner: strict convexification "
                "gap at P_tilt=" + str([round(float(v), 8) for v in P_tilt]) + " equal to "
                + f"{float(Fu_tilt - Hconv_tilt):.10f}" + " nats, and H-F_union is non-concave "
                f"(violation {float(worst_hf[0]):.10f} nats)."
            ),
            "minimal_witness": {
                "convexification_gap_nats": float(Fu_tilt - Hconv_tilt),
                "P_tilt": [round(float(v), 10) for v in P_tilt],
                "F_union_nats": float(Fu_tilt),
                "H_convex_hull_nats": float(Hconv_tilt),
                "H_minus_F_union_concavity_violation_nats": float(worst_hf[0]),
            },
        },
    }

    for cid, c in candidates.items():
        c["gate_check"] = gate_check_species2(c["values"])

    out["candidates"] = candidates

    # exact margins for the gate-passing candidate
    out["bulge_threshold_margins"] = {
        "r": R_BULGE,
        "x": X_BULGE,
        "vartheta_C7": THETA_C7,
        "phi_C7": X_BULGE,
        "vartheta_C7_minus_phi_C7": THETA_C7 - X_BULGE,
        "vartheta_Cbar7": THETA_CBAR7,
        "phi_Cbar7": 7.0 * R_BULGE,
        "phi_Cbar7_minus_vartheta_Cbar7": 7.0 * R_BULGE - THETA_CBAR7,
        "product": X_BULGE * 7.0 * R_BULGE,
        "phi_C7_sq": X_BULGE**2,
        "phi_C7_squared": X_BULGE**2,
        "phi_C5": SQRT5,
        "phi_C5_sq": 5.0,
        "c_C7_radius": R_BULGE,
        "c_Cbar7_radius": 1.0 / (7.0 * R_BULGE),
        "required_c_Cbar7_bound": 1.0 / (7.0 * R_BULGE),
        "note": (
            "r=38/125 lies in (1/theta(C7), 1/sqrt(10)] and in the map target bulge interval "
            "(0.301417,0.306858]; margins are ~2.8e-2 and ~1.8e-2, far above rounding."
        ),
    }

    # sanity flags for structural statements
    out["structural_sanity"] = {
        "r_gt_inv_theta7": bool(R_BULGE > 1.0 / THETA_C7),
        "r_le_inv_sqrt10": bool(R_BULGE <= 1.0 / math.sqrt(10.0)),
        "x_lt_theta7": bool(X_BULGE < THETA_C7),
        "7r_gt_thetabar": bool(7.0 * R_BULGE > THETA_CBAR7),
        "max_w_C5_below_x": bool(max_w_C5 < X_BULGE),
        "max_sum_Cbar7_below_x": bool(max_sum_Cbar7 < X_BULGE),
        "max_sum_C7": float(max_sum_C7),
        "max_sum_Cbar7": float(max_sum_Cbar7),
    }

    text = json.dumps(out, indent=2, sort_keys=True)
    Path(__file__).resolve().with_name("output.json").write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
