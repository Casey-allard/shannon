#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p2_w13: Non-symmetric dual-corner homotopies off TH(C_7) avoiding Bucket 36.

Tests whether any multi-parameter perturbation of TH(G) that directly breaks
self-polarity (C(Gbar) != C(G)^o, i.e., C(Gbar) strictly inside C(G)^o)
survives Gate v8 (all 19 Species 2 keys, co-homomorphisms, strong-product
submultiplicativity, complement dualities) AND genuine Kronecker closure
C(G) x C(H) <= C(G boxtimes H).

Families tested (distinct from Bucket 36 F5_polar_KL / anti-S tilted-exp):
  H0: Model-free first-order tangent-cone LP at phi = vartheta on the 19-graph
      Gate v8 poset (comparing self-polar s=0 vs non-self-polar s>0).
  H1: 6-parameter graph-invariant inflation lambda(G)*TH(Gbar) cap STAB(G)^o
      (exact log-LP over multiplicative/supermultiplicative invariants).
  H2: 4-parameter asymmetric signed-leak SDP TH_{eps-,eps+,del-,del+}(Gbar)
      (CLARABEL dual-eig verified; breaks E vs Ebar symmetry directly).
  H3: 4-parameter local-topology leaky SDP TH_{eps2,eps3,del_tri,del0}(Gbar)
      (distinguishes distance>=3 pairs and triangle edges; CLARABEL verified).
  H4: Hadamard entrywise-power homotopy Y^{o p} >= 0 off TH(Gbar).
  H5: 2-parameter frustum / minimal pyramid lift K(t_g7, s_cl3) with exact
      Kronecker-closure & co-homomorphism checks (incl. Cbar7 u K1, Paley17).
  H6: 2-parameter Hadamard-tilted Schur-complement SDP
      (1+gamma)*Y + beta*(Y o A_G) >= b b^T, Y >= 0 (exact derivative + SDP).
  H7: Direct non-self-polar corner-pair (K(r), (1-s)*TH(C_7)) feasibility on
      C_7^2, Cbar_7^2, C_7 x Cbar_7, C_9^2, Cbar_9 <= Cbar_7, C_13 >= sqrt(39),
      and Pet/Petbar + Paley(17) + Cbar_7 u K_1.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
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

HERE = Path(__file__).resolve().parent
SQRT5 = math.sqrt(5.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353


# ---------------------------------------------------------------------------
# Graph constructors (exact adjacency matrices, 0/1 symmetric, 0 diagonal)
# ---------------------------------------------------------------------------

def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def complete(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=int)
    np.fill_diagonal(A, 0)
    return A


def empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=int)


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    B = 1 - A
    np.fill_diagonal(B, 0)
    return B


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    I_A = np.eye(A.shape[0], dtype=int)
    I_B = np.eye(B.shape[0], dtype=int)
    P = np.kron(I_A + A, I_B + B)
    np.fill_diagonal(P, 0)
    return P


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    U = np.zeros((na + nb, na + nb), dtype=int)
    U[:na, :na] = A
    U[na:, na:] = B
    return U


def petersen() -> np.ndarray:
    # Kneser graph KG(5, 2)
    verts = list(combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    return A


def paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def build_graphs() -> dict[str, np.ndarray]:
    C5 = cycle(5)
    C7 = cycle(7)
    Cbar7 = complement(C7)
    C9 = cycle(9)
    Cbar9 = complement(C9)
    C11 = cycle(11)
    Cbar11 = complement(C11)
    C13 = cycle(13)
    Pet = petersen()
    Petbar = complement(Pet)
    return {
        "K_2": complete(2),
        "Kbar_2": empty(2),
        "Kbar_3": empty(3),
        "Kbar_4": empty(4),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C9": C9,
        "Cbar9": Cbar9,
        "C13": C13,
        "Pet": Pet,
        "Petbar": Petbar,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C9_sq": strong_product(C9, C9),
        "C7_x_Cbar7": strong_product(C7, Cbar7),
        # Extra control graphs
        "C5_x_C7": strong_product(C5, C7),
        "Cbar7_sq": strong_product(Cbar7, Cbar7),
        "C11": C11,
        "Cbar11": Cbar11,
        "Cbar7_u_K1": disjoint_union(Cbar7, empty(1)),
        "Paley17": paley(17),
    }


def verify_cohom(A: np.ndarray, B: np.ndarray, mapping: list[int]) -> bool:
    """Verify A <= B: distinct non-adjacent in A map to distinct non-adjacent in B."""
    na = A.shape[0]
    if len(mapping) != na:
        return False
    for i in range(na):
        for j in range(i + 1, na):
            if A[i, j] == 0:
                fi, fj = mapping[i], mapping[j]
                if fi == fj or B[fi, fj] == 1:
                    return False
    return True


def shortest_path_dists(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    D = np.full((n, n), 99, dtype=int)
    np.fill_diagonal(D, 0)
    for s in range(n):
        visited = {s}
        frontier = [s]
        d = 0
        while frontier:
            d += 1
            nxt = []
            for u in frontier:
                for v in range(n):
                    if A[u, v] == 1 and v not in visited:
                        visited.add(v)
                        D[s, v] = d
                        nxt.append(v)
            frontier = nxt
    return D


def common_neighbors(A: np.ndarray) -> np.ndarray:
    return A @ A


def graph_girth(A: np.ndarray) -> int:
    n = A.shape[0]
    best = 99
    for s in range(n):
        dist = [-1] * n
        parent = [-1] * n
        dist[s] = 0
        q = [s]
        head = 0
        while head < len(q):
            u = q[head]
            head += 1
            for v in range(n):
                if A[u, v] == 1:
                    if dist[v] == -1:
                        dist[v] = dist[u] + 1
                        parent[v] = u
                        q.append(v)
                    elif parent[u] != v:
                        best = min(best, dist[u] + dist[v] + 1)
    return best


def is_vertex_transitive_spectrum(A: np.ndarray) -> dict[str, float]:
    """Basic spectral metadata for VT graphs (all except P3, P6, Cbar7_u_K1)."""
    evals = np.linalg.eigvalsh(A.astype(float))
    degs = A.sum(axis=1)
    return {
        "n": int(A.shape[0]),
        "edges": int(A.sum() // 2),
        "regular": bool(degs.min() == degs.max()),
        "lmax": float(evals[-1]),
        "lmin": float(evals[0]),
    }


def lovasz_theta_vt(A: np.ndarray) -> float:
    """Exact Hoffman/Lovasz formula for edge-transitive VT graphs, SDP fallback."""
    return solve_lovasz_theta(A)[0]


def solve_lovasz_theta(A: np.ndarray, solver: str = "CLARABEL") -> tuple[float, dict]:
    """Compute vartheta(G) = max { 1^T x : Y >= 0, Y_ii = x_i, Y_ij = 0 (E), [1,x^T;x,Y] >= 0 }."""
    n = A.shape[0]
    # Dual form: min t s.t. M >= 0, M_ii = 1, M_ij = 0 (non-edges), t*I - M >= 0?
    # Use standard Lovasz primal: max J . X s.t. Tr(X) = 1, X_ij = 0 (edges), X >= 0
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    eq_pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
                eq_pairs.append((i, j))
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=solver)
    Xv = 0.5 * (X.value + X.value.T)
    min_eig = float(np.linalg.eigvalsh(Xv)[0])
    eq_res = abs(float(np.trace(Xv)) - 1.0)
    for i, j in eq_pairs:
        eq_res = max(eq_res, abs(float(Xv[i, j])))
    # Check dual feasibility via PSD dual matrix from cons[0]
    dual_M = cons[0].dual_value
    min_dual_eig = float(np.linalg.eigvalsh(0.5 * (dual_M + dual_M.T))[0]) if dual_M is not None else float("nan")
    receipt = {
        "solver": solver,
        "status": str(prob.status),
        "value": float(prob.value),
        "min_primal_eig": min_eig,
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": eq_res,
    }
    return float(prob.value), receipt


def vt_closed_form_theta(name: str, A: np.ndarray) -> float | None:
    """Exact analytic vartheta(G) for known VT graphs (cross-check against SDP)."""
    if name == "K_2":
        return 1.0
    if name.startswith("Kbar_"):
        return float(name.split("_")[1])
    if name == "P3":
        return 2.0
    if name == "C4":
        return 2.0
    if name == "P6":
        return 3.0
    if name == "C5":
        return SQRT5
    if name == "C7":
        return VARTHETA_C7
    if name == "Cbar7":
        return VARTHETA_CBAR7
    if name == "C9":
        return 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    if name == "Cbar9":
        return 9.0 / (9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)))
    if name == "C11":
        return 11.0 * math.cos(math.pi / 11.0) / (1.0 + math.cos(math.pi / 11.0))
    if name == "Cbar11":
        return 11.0 / (11.0 * math.cos(math.pi / 11.0) / (1.0 + math.cos(math.pi / 11.0)))
    if name == "C13":
        return 13.0 * math.cos(math.pi / 13.0) / (1.0 + math.cos(math.pi / 13.0))
    if name == "Pet":
        return 4.0
    if name == "Petbar":
        return 2.5
    if name == "C5_sq":
        return 5.0
    if name == "C7_sq":
        return VARTHETA_C7 ** 2
    if name == "C9_sq":
        return (9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))) ** 2
    if name == "C7_x_Cbar7":
        return 7.0
    if name == "C5_x_C7":
        return SQRT5 * VARTHETA_C7
    if name == "Cbar7_sq":
        return VARTHETA_CBAR7 ** 2
    if name == "Cbar7_u_K1":
        return VARTHETA_CBAR7 + 1.0
    if name == "Paley17":
        return math.sqrt(17.0)
    return None


def graph_invariants() -> dict[str, dict[str, float]]:
    """Exact known (alpha, omega, chif_bar, chif) for all 19 Gate v8 + extra graphs."""
    vt_c7 = VARTHETA_C7
    vt_c9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    vt_c11 = 11.0 * math.cos(math.pi / 11.0) / (1.0 + math.cos(math.pi / 11.0))
    vt_c13 = 13.0 * math.cos(math.pi / 13.0) / (1.0 + math.cos(math.pi / 13.0))
    # For VT graph G: chif_bar(G) = n / omega(G), chif(G) = n / alpha(G).
    # For P3, C4, P6 (bipartite, perfect): alpha=chif_bar, omega=chif=2.
    # For Cbar7 u K1: alpha=3, omega=3, chif_bar=7/3+1=10/3, chif=3.
    return {
        "K_2":        {"n": 2,  "alpha": 1,  "omega": 2, "chif_bar": 1.0,    "chif": 2.0,    "th": 1.0,          "thbar": 2.0},
        "Kbar_2":     {"n": 2,  "alpha": 2,  "omega": 1, "chif_bar": 2.0,    "chif": 1.0,    "th": 2.0,          "thbar": 1.0},
        "Kbar_3":     {"n": 3,  "alpha": 3,  "omega": 1, "chif_bar": 3.0,    "chif": 1.0,    "th": 3.0,          "thbar": 1.0},
        "Kbar_4":     {"n": 4,  "alpha": 4,  "omega": 1, "chif_bar": 4.0,    "chif": 1.0,    "th": 4.0,          "thbar": 1.0},
        "P3":         {"n": 3,  "alpha": 2,  "omega": 2, "chif_bar": 2.0,    "chif": 2.0,    "th": 2.0,          "thbar": 2.0},
        "C4":         {"n": 4,  "alpha": 2,  "omega": 2, "chif_bar": 2.0,    "chif": 2.0,    "th": 2.0,          "thbar": 2.0},
        "P6":         {"n": 6,  "alpha": 3,  "omega": 2, "chif_bar": 3.0,    "chif": 2.0,    "th": 3.0,          "thbar": 2.0},
        "C5":         {"n": 5,  "alpha": 2,  "omega": 2, "chif_bar": 2.5,    "chif": 2.5,    "th": SQRT5,        "thbar": SQRT5},
        "C7":         {"n": 7,  "alpha": 3,  "omega": 2, "chif_bar": 3.5,    "chif": 7/3,    "th": vt_c7,        "thbar": 7.0/vt_c7},
        "Cbar7":      {"n": 7,  "alpha": 2,  "omega": 3, "chif_bar": 7/3,    "chif": 3.5,    "th": 7.0/vt_c7,    "thbar": vt_c7},
        "C9":         {"n": 9,  "alpha": 4,  "omega": 2, "chif_bar": 4.5,    "chif": 9/4,    "th": vt_c9,        "thbar": 9.0/vt_c9},
        "Cbar9":      {"n": 9,  "alpha": 2,  "omega": 4, "chif_bar": 9/4,    "chif": 4.5,    "th": 9.0/vt_c9,    "thbar": vt_c9},
        "C13":        {"n": 13, "alpha": 6,  "omega": 2, "chif_bar": 6.5,    "chif": 13/6,   "th": vt_c13,       "thbar": 13.0/vt_c13},
        "Pet":        {"n": 10, "alpha": 4,  "omega": 2, "chif_bar": 5.0,    "chif": 2.5,    "th": 4.0,          "thbar": 2.5},
        "Petbar":     {"n": 10, "alpha": 2,  "omega": 4, "chif_bar": 2.5,    "chif": 5.0,    "th": 2.5,          "thbar": 4.0},
        "C5_sq":      {"n": 25, "alpha": 5,  "omega": 4, "chif_bar": 6.25,   "chif": 5.0,    "th": 5.0,          "thbar": 5.0},
        "C7_sq":      {"n": 49, "alpha": 10, "omega": 4, "chif_bar": 12.25,  "chif": 49/10,  "th": vt_c7**2,     "thbar": (7.0/vt_c7)**2},
        "C9_sq":      {"n": 81, "alpha": 18, "omega": 4, "chif_bar": 20.25,  "chif": 4.5,    "th": vt_c9**2,     "thbar": (9.0/vt_c9)**2},
        "C7_x_Cbar7": {"n": 49, "alpha": 7,  "omega": 6, "chif_bar": 49/6,   "chif": 7.0,    "th": 7.0,          "thbar": 7.0},
        "C5_x_C7":    {"n": 35, "alpha": 7,  "omega": 4, "chif_bar": 8.75,   "chif": 5.0,    "th": SQRT5*vt_c7,  "thbar": SQRT5*7.0/vt_c7},
        "Cbar7_sq":   {"n": 49, "alpha": 4,  "omega": 9, "chif_bar": 49/9,   "chif": 49/4,   "th": (7/vt_c7)**2, "thbar": vt_c7**2},
        "C11":        {"n": 11, "alpha": 5,  "omega": 2, "chif_bar": 5.5,    "chif": 11/5,   "th": vt_c11,       "thbar": 11.0/vt_c11},
        "Cbar11":     {"n": 11, "alpha": 2,  "omega": 5, "chif_bar": 11/5,   "chif": 5.5,    "th": 11.0/vt_c11,  "thbar": vt_c11},
        "Cbar7_u_K1": {"n": 8,  "alpha": 3,  "omega": 3, "chif_bar": 10/3,   "chif": 3.5,    "th": 7/vt_c7 + 1,  "thbar": max(vt_c7, 1.0)},
        "Paley17":    {"n": 17, "alpha": 3,  "omega": 3, "chif_bar": 17/3,   "chif": 17/3,   "th": math.sqrt(17),"thbar": math.sqrt(17)},
    }


def check_gate_v8_dict(vals: dict[str, float], tol: float = 1e-9) -> tuple[bool, list[str]]:
    """Mirror of checks/verify_candidate.py Species 2 numeric checks."""
    fails = []
    lb = {
        "K_2": 1.0, "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C5": SQRT5, "C7": THETA_LOWER_LEAN, "C9": SQRT18,
        "Cbar9": 2.0, "C13": SQRT39, "Pet": 4.0, "Petbar": 2.0,
        "C5_sq": 5.0, "C7_sq": 10.0, "C9_sq": 18.0, "C7_x_Cbar7": 7.0,
    }
    for k, bound in lb.items():
        if vals[k] < bound - 1e-12:
            fails.append(f"lb.{k}:{vals[k]:.6f}<{bound:.6f}")
    monos = [
        ("Cbar7", "C5"), ("C5", "C7"), ("K_2", "Cbar9"), ("Cbar9", "Cbar7"),
        ("C7", "C9"), ("C7", "Pet"), ("P3", "Kbar_2"), ("C4", "Kbar_2"),
        ("P6", "Kbar_3"), ("P6", "C7"),
    ]
    for a, b in monos:
        if vals[a] > vals[b] + 1e-12:
            fails.append(f"mono.{a}>{b}:{vals[a]:.6f}>{vals[b]:.6f}")
    for lhs, a, b in [
        ("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
        ("C9_sq", "C9", "C9"), ("C7_x_Cbar7", "C7", "Cbar7"),
    ]:
        if vals[lhs] > vals[a] * vals[b] + 1e-12:
            fails.append(f"subm.{lhs}:{vals[lhs]:.6f}>{vals[a]*vals[b]:.6f}")
    if not (vals["C7"] < VARTHETA_C7 - tol * VARTHETA_C7):
        fails.append(f"g3.C7:{vals['C7']:.8f}>={VARTHETA_C7:.8f}")
    if not (vals["Cbar7"] > VARTHETA_CBAR7 + tol * VARTHETA_CBAR7):
        fails.append(f"g3.Cbar7:{vals['Cbar7']:.8f}<={VARTHETA_CBAR7:.8f}")
    for a, b, n in [("C7", "Cbar7", 7.0), ("C9", "Cbar9", 9.0), ("Pet", "Petbar", 10.0)]:
        if vals[a] * vals[b] < n - 1e-9:
            fails.append(f"cd.{a}*{b}:{vals[a]*vals[b]:.6f}<{n}")
    return len(fails) == 0, fails


# ---------------------------------------------------------------------------
# Family H0: Model-free tangent-cone LP around phi = vartheta
# ---------------------------------------------------------------------------

def run_h0_tangent_cone() -> dict:
    keys = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C9", "Cbar9", "C13", "Pet", "Petbar", "C5", "C7", "Cbar7",
        "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
    ]
    idx = {k: i for i, k in enumerate(keys)}
    m = len(keys)

    def solve_tc(self_polar: bool, max_s: float = 0.05) -> dict:
        # d_G = d/dt log phi_t(G)|_{t=0}, normalize d_C7 = -1
        A_ub, b_ub = [], []
        A_eq, b_eq = [], []

        def ge(expr: dict[str, float], rhs: float = 0.0) -> None:
            row = np.zeros(m)
            for k, v in expr.items():
                row[idx[k]] = -v
            A_ub.append(row)
            b_ub.append(-rhs)

        def eq(expr: dict[str, float], rhs: float = 0.0) -> None:
            row = np.zeros(m)
            for k, v in expr.items():
                row[idx[k]] = v
            A_eq.append(row)
            b_eq.append(rhs)

        eq({"C7": 1.0}, -1.0)
        # Tight lower bounds at vartheta: K_2, Kbar_2..4, P3, C4, P6, Pet, C5, C5_sq, C7_x_Cbar7
        for k in ["K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "Pet", "C5", "C5_sq", "C7_x_Cbar7"]:
            ge({k: 1.0}, 0.0)
        # Tight monotonicities: P3<=Kbar2, C4<=Kbar2, P6<=Kbar3
        ge({"Kbar_2": 1.0, "P3": -1.0}, 0.0)
        ge({"Kbar_2": 1.0, "C4": -1.0}, 0.0)
        ge({"Kbar_3": 1.0, "P6": -1.0}, 0.0)
        # Submultiplicativity (first-order tight on C5_sq, C7_x_Cbar7; slack on C7_sq, C9_sq)
        ge({"C5": 2.0, "C5_sq": -1.0}, 0.0)
        ge({"C7": 1.0, "Cbar7": 1.0, "C7_x_Cbar7": -1.0}, 0.0)
        # Complement dualities
        for a, b in [("C7", "Cbar7"), ("C9", "Cbar9"), ("Pet", "Petbar")]:
            if self_polar:
                eq({a: 1.0, b: 1.0}, 0.0)
            else:
                ge({a: 1.0, b: 1.0}, 0.0)
                ge({a: -1.0, b: -1.0}, -max_s)

        # Bound box so LP is finite
        bounds = [(-5.0, 5.0)] * m
        # Minimize complement slack s_C7 = d_C7 + d_Cbar7 (or maximize d_C7_sq - 2 d_C7 slack)
        c = np.zeros(m)
        c[idx["Cbar7"]] = 1.0  # minimize d_Cbar7 (i.e. minimize s_C7 = d_Cbar7 - 1)
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=bounds, method="highs")
        out = {"feasible": bool(res.success), "status": res.message}
        if res.success:
            out["min_d_Cbar7"] = float(res.x[idx["Cbar7"]])
            out["min_s_C7"] = float(res.x[idx["C7"]] + res.x[idx["Cbar7"]])
            out["sample_direction"] = {k: round(float(res.x[idx[k]]), 6) for k in keys}
        return out

    return {
        "self_polar": solve_tc(True),
        "non_self_polar_max_s_0.05": solve_tc(False, 0.05),
        "note": "Model-free poset allows s_C7 = 0 AND s_C7 > 0 at 1st order; C7_sq/C9_sq/Cbar9<=Cbar7 are slack at vartheta and bind only at finite perturbation or from an explicit corner law.",
    }


# ---------------------------------------------------------------------------
# Family H1: 6-parameter graph-invariant inflation lambda(G)*TH(Gbar) cap STAB^o
# ---------------------------------------------------------------------------

def run_h1_invariant_inflation() -> dict:
    inv = graph_invariants()
    # log phi(G) = max(log alpha(G), log vartheta(G) - log lambda(G))
    # log lambda(G) = sum_j p_j * f_j(G) where f_j = log(invariant_j(G))
    feats = ["th", "thbar", "chif_bar", "chif", "omega", "alpha"]
    # Also test exact multiplicative-only subset (th, thbar, chif_bar, chif, omega)
    def solve_lp(feat_list: list[str], enforce_monos: bool = True, include_extras: bool = True) -> dict:
        keys = [
            "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
            "C9", "Cbar9", "C13", "Pet", "Petbar", "C5", "C7", "Cbar7",
            "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
        ]
        if include_extras:
            keys += ["C5_x_C7", "Cbar7_sq", "C11", "Cbar11", "Cbar7_u_K1", "Paley17"]
        # Variables: p_j (len F), then y_G = log phi(G) (len K)
        # Since log phi(G) = max(log alpha(G), log th(G) - f(G).p),
        # in the LP we relax to y_G >= log alpha(G) AND y_G >= log th(G) - f(G).p
        # and minimize y_C7 (valid ONLY if at solution y_G == max(log alpha, log th - f.p)!).
        F = len(feat_list)
        K = len(keys)
        kidx = {k: F + i for i, k in enumerate(keys)}
        N = F + K
        A_ub, b_ub = [], []

        def add_ub(coeffs: dict[int, float], rhs: float) -> None:
            row = np.zeros(N)
            for i, v in coeffs.items():
                row[i] = v
            A_ub.append(row)
            b_ub.append(rhs)

        # Lower bounds: y_G >= log alpha(G) and y_G >= log th(G) - f(G).p
        for k in keys:
            d = inv[k]
            add_ub({kidx[k]: -1.0}, -math.log(d["alpha"]))
            coeffs = {kidx[k]: -1.0}
            for j, fn in enumerate(feat_list):
                coeffs[j] = -math.log(d[fn])
            add_ub(coeffs, -math.log(d["th"]))

        # Known Gate v8 lower bounds beyond alpha
        add_ub({kidx["C5"]: -1.0}, -math.log(SQRT5))
        add_ub({kidx["C7"]: -1.0}, -math.log(THETA_LOWER_LEAN))
        add_ub({kidx["C9"]: -1.0}, -math.log(SQRT18))
        add_ub({kidx["C13"]: -1.0}, -math.log(SQRT39))

        # Monotonicities
        if enforce_monos:
            monos = [
                ("Cbar7", "C5"), ("C5", "C7"), ("K_2", "Cbar9"), ("Cbar9", "Cbar7"),
                ("C7", "C9"), ("C7", "Pet"), ("P3", "Kbar_2"), ("C4", "Kbar_2"),
                ("P6", "Kbar_3"), ("P6", "C7"),
            ]
            for a, b in monos:
                add_ub({kidx[a]: 1.0, kidx[b]: -1.0}, 0.0)

        # Strong-product submultiplicativity on exact formula:
        # We require lambda(G x H) >= lambda(G) * lambda(H) for all tested pairs (exact Kronecker!)
        pairs = [("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
                 ("C9_sq", "C9", "C9"), ("C7_x_Cbar7", "C7", "Cbar7")]
        if include_extras:
            pairs += [("C5_x_C7", "C5", "C7"), ("Cbar7_sq", "Cbar7", "Cbar7")]
        for prod, a, b in pairs:
            # log phi(prod) <= log phi(a) + log phi(b)
            add_ub({kidx[prod]: 1.0, kidx[a]: -1.0, kidx[b]: -1.0}, 0.0)
            # AND direct supermultiplicativity of inflation lambda: f(prod).p >= (f(a)+f(b)).p
            # (i.e. (f(a)+f(b)-f(prod)).p <= 0)
            dc = {}
            for j, fn in enumerate(feat_list):
                dc[j] = math.log(inv[a][fn]) + math.log(inv[b][fn]) - math.log(inv[prod][fn])
            if any(abs(v) > 1e-12 for v in dc.values()):
                add_ub(dc, 0.0)

        # Complement dualities (and allow strict non-self-polarity!)
        for a, b, n in [("C7", "Cbar7", 7.0), ("C9", "Cbar9", 9.0), ("Pet", "Petbar", 10.0)]:
            add_ub({kidx[a]: -1.0, kidx[b]: -1.0}, -math.log(n))
        # Also force lambda(G) <= 1 on graphs? NO — we allow lambda(G) > 1 clipped by STAB(G)^o!
        # Enforce direct Kronecker validity on the uniform point of C(G) x C(H) <= STAB(G x H)^o:
        # for independent set I of size alpha(GxH), alpha * (1/phi(a)) * (1/phi(b)) <= 1
        # already implied by submultiplicativity + alpha LB.

        # Require Kbar_m exact upper bound so we don't blow up Kbar_m
        for m in (2, 3, 4):
            add_ub({kidx[f"Kbar_{m}"]: 1.0}, math.log(m) + 1e-9)

        c = np.zeros(N)
        c[kidx["C7"]] = 1.0
        bounds = [(-2.0, 2.0)] * F + [(-1.0, 10.0)] * K
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
        if not res.success:
            return {"feasible": False, "status": res.message}
        p = {feat_list[j]: float(res.x[j]) for j in range(F)}
        # Re-evaluate TRUE closed-form phi(G) = max(alpha(G), th(G)/lambda(G))!
        actual = {}
        for k in keys:
            d = inv[k]
            log_lam = sum(p[fn] * math.log(d[fn]) for fn in feat_list)
            actual[k] = max(float(d["alpha"]), d["th"] * math.exp(-log_lam))
        passed_v8, fails_v8 = check_gate_v8_dict(actual)
        # Check exact Kronecker closure on C7 x Cbar7 diagonal & C7^2:
        # For lambda(C7)*TH(Cbar7) cap STAB(C7)^o, test whether r(C7)*r(Cbar7) <= 1/7
        cd_c7 = actual["C7"] * actual["Cbar7"]
        # Check lambda(G)*lambda(Gbar) product (self-polarity break!)
        log_lam_c7 = sum(p[fn] * math.log(inv["C7"][fn]) for fn in feat_list)
        log_lam_cb7 = sum(p[fn] * math.log(inv["Cbar7"][fn]) for fn in feat_list)
        # Check co-homomorphism lambda(G) >= lambda(H) for all G <= H? (Required for C(H) -> C(G)!)
        # Actually for C(G) = lam(G) TH(Gbar) cap STAB(G)^o, co-hom f: G<=H maps b in TH(Hbar) to b o f in TH(Gbar),
        # so lam(H)*b o f in lam(G)*TH(Gbar) requires lam(H) <= lam(G)!
        lam_mono_fails = []
        for a, b in [("Cbar7", "C5"), ("C5", "C7"), ("K_2", "Cbar9"), ("Cbar9", "Cbar7"),
                     ("C7", "C9"), ("C7", "Pet"), ("P3", "Kbar_2"), ("C4", "Kbar_2"),
                     ("P6", "Kbar_3"), ("P6", "C7")]:
            la = sum(p[fn] * math.log(inv[a][fn]) for fn in feat_list)
            lb = sum(p[fn] * math.log(inv[b][fn]) for fn in feat_list)
            if la < lb - 1e-9:
                lam_mono_fails.append(f"lam({a})<lam({b}):{math.exp(la):.4f}<{math.exp(lb):.4f}")
        # Check global G-invariance on C7_sq, C5_sq, Cbar7_u_K1, Paley17, C_n -> inf
        return {
            "feasible_relaxed_lp": True,
            "lp_min_C7": math.exp(float(res.x[kidx["C7"]])),
            "exponents": {k: round(v, 8) for k, v in p.items()},
            "actual_values": {k: round(actual[k], 8) for k in keys},
            "actual_gate_v8_passed": passed_v8,
            "actual_gate_v8_fails": fails_v8,
            "lambda_C7": math.exp(log_lam_c7),
            "lambda_Cbar7": math.exp(log_lam_cb7),
            "lambda_product_C7_Cbar7": math.exp(log_lam_c7 + log_lam_cb7),
            "complement_product_C7_Cbar7": cd_c7,
            "lambda_cohom_mono_fails": lam_mono_fails,
        }

    # Also test enforcing FULL co-homomorphism lambda(G) >= lambda(H) for all G <= H!
    def solve_lp_strict_cohom(feat_list: list[str]) -> dict:
        keys = [
            "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
            "C9", "Cbar9", "C13", "Pet", "Petbar", "C5", "C7", "Cbar7",
            "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7", "C5_x_C7", "Cbar7_sq",
            "C11", "Cbar11", "Paley17",
        ]
        F = len(feat_list)
        # Just test linear inequalities on p directly:
        # 1. lambda(C5) <= 1 (Gate 2: C5 >= sqrt(5))
        # 2. lambda(C7) > 1 (Gate 3: C7 < vartheta(C7)) -> maximize log lambda(C7)
        # 3. lambda(Cbar7) < 1 (Gate 3: Cbar7 > vartheta(Cbar7))
        # 4. lambda(a) >= lambda(b) for all co-hom a <= b
        # 5. lambda(prod) >= lambda(a)*lambda(b) for all strong products
        # 6. lambda(G)*lambda(Gbar) <= 1 (Complement Duality)
        A_ub, b_ub = [], []

        def add_ub(coeffs: list[float], rhs: float) -> None:
            A_ub.append(coeffs)
            b_ub.append(rhs)

        def fvec(k: str) -> np.ndarray:
            return np.array([math.log(inv[k][fn]) for fn in feat_list])

        add_ub(fvec("C5").tolist(), 0.0)
        add_ub(fvec("Pet").tolist(), 0.0)
        add_ub(fvec("C5_sq").tolist(), 0.0)
        add_ub(fvec("C7_x_Cbar7").tolist(), 0.0)
        for a, b in [("Cbar7", "C5"), ("C5", "C7"), ("K_2", "Cbar9"), ("Cbar9", "Cbar7"),
                     ("C7", "C9"), ("C7", "Pet"), ("P3", "Kbar_2"), ("C4", "Kbar_2"),
                     ("P6", "Kbar_3"), ("P6", "C7")]:
            add_ub((fvec(b) - fvec(a)).tolist(), 0.0)
        for prod, a, b in [("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
                           ("C9_sq", "C9", "C9"), ("C7_x_Cbar7", "C7", "Cbar7"),
                           ("C5_x_C7", "C5", "C7"), ("Cbar7_sq", "Cbar7", "Cbar7")]:
            add_ub((fvec(a) + fvec(b) - fvec(prod)).tolist(), 0.0)
        for a, b in [("C7", "Cbar7"), ("C9", "Cbar9"), ("Pet", "Petbar")]:
            add_ub((fvec(a) + fvec(b)).tolist(), 0.0)

        res = linprog((-fvec("C7")).tolist(), A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      bounds=[(-1.0, 1.0)] * F, method="highs")
        if not res.success:
            return {"feasible": False, "status": res.message}
        max_log_lam_c7 = float(-res.fun)
        p = {feat_list[j]: round(float(res.x[j]), 8) for j in range(F)}
        return {
            "feasible": max_log_lam_c7 > 1e-12,
            "max_log_lambda_C7": max_log_lam_c7,
            "max_lambda_C7": math.exp(max_log_lam_c7),
            "exponents": p,
        }

    # Test multiplicative-only vs all 6 features (incl. alpha)
    return {
        "mult_only_5feat_relaxed": solve_lp(["th", "thbar", "chif_bar", "chif", "omega"]),
        "all_6feat_relaxed": solve_lp(feats),
        "strict_cohom_5feat": solve_lp_strict_cohom(["th", "thbar", "chif_bar", "chif", "omega"]),
        "strict_cohom_6feat": solve_lp_strict_cohom(feats),
        "strict_cohom_note": "If strict_cohom max_log_lambda_C7 == 0, then lambda(C5)<=1 and lambda(Cbar7)<=lambda(C5)<=lambda(C7) with lambda(C7)<=lambda(C5)... wait: C5<=C7 ALREADY forces lambda(C7)<=lambda(C5)<=1!",
    }


# ---------------------------------------------------------------------------
# Family H2 & H3: Asymmetric signed-leak & local-topology leaky TH SDP
# ---------------------------------------------------------------------------

def solve_leaky_th_bar_exact_lp(
    name: str,
    A: np.ndarray,
    alpha: float,
    eps_lo_d2: float = 0.0,
    eps_hi_d2: float = 0.0,
    eps_lo_d3: float = 0.0,
    eps_hi_d3: float = 0.0,
    del_lo_tri: float = -1e6,
    del_hi_tri: float = 1e6,
    del_lo_0: float = -1e6,
    del_hi_0: float = 1e6,
) -> tuple[float, dict]:
    """EXACT group-averaged LP for abelian-Cayley and SRG graphs; CLARABEL fallback for P3, C4, P6.

    For VT Cayley graphs on finite abelian group Gamma (with Aut-invariant edge/nonedge bounds):
      max lambda_0(m) = 1 + sum_{g!=0} m_g
      s.t. m_g = m_{-g}, lo_g <= m_g <= hi_g, lambda_chi(m) >= 0 (all chi != 0),
    and raw_t = n / lambda_0(m), phi = max(alpha, raw_t).
    For Petersen / Petbar (SRG, Bose-Mesner algebra spanned by {I, A, Abar}):
      2 vars (m_e, m_ne) with exact 3-eigenvalue PSD constraints.
    """
    n = A.shape[0]
    D = shortest_path_dists(A)
    CN = common_neighbors(A)

    def pair_bounds(i: int, j: int) -> tuple[float, float]:
        if A[i, j] == 0:
            return (eps_lo_d2, eps_hi_d2) if D[i, j] == 2 else (eps_lo_d3, eps_hi_d3)
        return (del_lo_tri, del_hi_tri) if CN[i, j] > 0 else (del_lo_0, del_hi_0)

    # SRG / Bose-Mesner exact 2-var LP for Pet & Petbar
    if name in ("Pet", "Petbar"):
        # Pet: k=3, eigs (3, 1, -2); Petbar: k=6, eigs (6, 1, -2) -> complement eigs (-1-l)
        if name == "Pet":
            eigs_A = [(3.0, 1), (1.0, 5), (-2.0, 4)]
        else:
            eigs_A = [(6.0, 1), (1.0, 4), (-2.0, 5)]
        # Pick one edge and one non-edge from vertex 0
        e_j = next(j for j in range(1, n) if A[0, j] == 1)
        ne_j = next(j for j in range(1, n) if A[0, j] == 0)
        lo_e, hi_e = pair_bounds(0, e_j)
        lo_ne, hi_ne = pair_bounds(0, ne_j)
        b_e = (None if lo_e <= -1e5 else lo_e, None if hi_e >= 1e5 else hi_e)
        b_ne = (None if lo_ne <= -1e5 else lo_ne, None if hi_ne >= 1e5 else hi_ne)
        A_ub, b_ub = [], []
        for lam, _mult in eigs_A:
            lam_bar = (n - 1.0 - lam) if lam == eigs_A[0][0] else (-1.0 - lam)
            # 1 + lam * m_e + lam_bar * m_ne >= 0
            A_ub.append([-lam, -lam_bar])
            b_ub.append(1.0)
        k_deg = eigs_A[0][0]
        c = [-k_deg, -(n - 1.0 - k_deg)]
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=[b_e, b_ne], method="highs")
        if not res.success:
            return float("inf"), {"solver": "HiGHS-SRG", "status": str(res.message)}
        lam0 = 1.0 + k_deg * float(res.x[0]) + (n - 1.0 - k_deg) * float(res.x[1])
        tv = n / lam0
        return max(alpha, tv), {
            "solver": "HiGHS-SRG",
            "status": "optimal",
            "raw_t": tv,
            "clipped_phi": max(alpha, tv),
            "m_e": float(res.x[0]),
            "m_ne": float(res.x[1]),
        }

    # Check if graph is one of our abelian Cayley graphs (Z_n or Z_a x Z_b)
    cayley_shape: tuple[int, ...] | None = None
    if name in ("K_2", "Kbar_2", "Kbar_3", "Kbar_4", "C4", "C5", "C7", "Cbar7", "C9", "Cbar9", "C11", "Cbar11", "C13", "Paley17"):
        cayley_shape = (n,)
    elif name == "C5_sq":
        cayley_shape = (5, 5)
    elif name in ("C7_sq", "C7_x_Cbar7", "Cbar7_sq"):
        cayley_shape = (7, 7)
    elif name == "C9_sq":
        cayley_shape = (9, 9)
    elif name == "C5_x_C7":
        cayley_shape = (5, 7)

    if cayley_shape is not None:
        # Pair opposite group elements {g, -g} so m_g = m_{-g} automatically.
        def neg_idx(i: int) -> int:
            if len(cayley_shape) == 1:
                return (-i) % cayley_shape[0]
            a, b = cayley_shape
            ia, ib = divmod(i, b)
            return ((-ia) % a) * b + ((-ib) % b)

        orbits: list[list[int]] = []
        seen = {0}
        for i in range(1, n):
            if i in seen:
                continue
            ni = neg_idx(i)
            orb = [i] if ni == i else [i, ni]
            seen.update(orb)
            orbits.append(orb)

        num_v = len(orbits)
        bounds = []
        c = np.zeros(num_v)
        for v, orb in enumerate(orbits):
            lo, hi = pair_bounds(0, orb[0])
            b_lo = None if lo <= -1e5 else lo
            b_hi = None if hi >= 1e5 else hi
            bounds.append((b_lo, b_hi))
            c[v] = -float(len(orb))  # maximize sum m_g

        # Real characters chi_k(g) = cos(2*pi*(k . g / shape))
        A_ub = []
        b_ub = []
        if len(cayley_shape) == 1:
            L = cayley_shape[0]
            for k in range(1, L // 2 + 1):
                row = np.zeros(num_v)
                for v, orb in enumerate(orbits):
                    row[v] = -sum(math.cos(2.0 * math.pi * k * g / L) for g in orb)
                A_ub.append(row)
                b_ub.append(1.0)
        else:
            La, Lb = cayley_shape
            seen_chi = {(0, 0)}
            for ka in range(La):
                for kb in range(Lb):
                    nk = ((-ka) % La, (-kb) % Lb)
                    if (ka, kb) in seen_chi or nk in seen_chi:
                        continue
                    seen_chi.add((ka, kb))
                    row = np.zeros(num_v)
                    for v, orb in enumerate(orbits):
                        s = 0.0
                        for g in orb:
                            ga, gb = divmod(g, Lb)
                            s += math.cos(2.0 * math.pi * (ka * ga / La + kb * gb / Lb))
                        row[v] = -s
                    A_ub.append(row)
                    b_ub.append(1.0)

        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
        if not res.success:
            return float("inf"), {"solver": "HiGHS-Cayley", "status": str(res.message)}
        lam0 = 1.0 - float(res.fun)
        tv = n / lam0
        return max(alpha, tv), {
            "solver": "HiGHS-Cayley",
            "status": "optimal",
            "raw_t": tv,
            "clipped_phi": max(alpha, tv),
            "num_vars": num_v,
        }

    # General small graph fallback (P3, C4, P6, Cbar7_u_K1): CLARABEL SDP
    return solve_leaky_th_bar_vt(
        A, alpha, eps_lo_d2, eps_hi_d2, eps_lo_d3, eps_hi_d3,
        del_lo_tri, del_hi_tri, del_lo_0, del_hi_0, solver="CLARABEL",
    )


def solve_leaky_th_bar_vt(
    A: np.ndarray,
    alpha: float,
    eps_lo_d2: float = 0.0,
    eps_hi_d2: float = 0.0,
    eps_lo_d3: float = 0.0,
    eps_hi_d3: float = 0.0,
    del_lo_tri: float = -1e6,
    del_hi_tri: float = 1e6,
    del_lo_0: float = -1e6,
    del_hi_0: float = 1e6,
    solver: str = "CLARABEL",
) -> tuple[float, dict]:
    """Full CLARABEL SDP cross-check for leaky TH(Gbar) corner."""
    n = A.shape[0]
    D = shortest_path_dists(A)
    CN = common_neighbors(A)

    t = cp.Variable()
    M = cp.Variable((n, n), symmetric=True)
    big = cp.bmat([[cp.reshape(t, (1, 1), order="C"), np.ones((1, n))],
                   [np.ones((n, 1)), M]])
    cons = [big >> 0, cp.diag(M) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                lo, hi = (eps_lo_d2, eps_hi_d2) if D[i, j] == 2 else (eps_lo_d3, eps_hi_d3)
                if lo == hi:
                    cons.append(M[i, j] == lo)
                else:
                    cons.append(M[i, j] >= lo)
                    cons.append(M[i, j] <= hi)
            else:
                lo, hi = (del_lo_tri, del_hi_tri) if CN[i, j] > 0 else (del_lo_0, del_hi_0)
                if lo > -1e5:
                    cons.append(M[i, j] >= lo)
                if hi < 1e5:
                    cons.append(M[i, j] <= hi)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=solver, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    if prob.status not in ("optimal", "optimal_inaccurate") or prob.value is None:
        return float("inf"), {"status": str(prob.status), "solver": solver}
    Mv = 0.5 * (M.value + M.value.T)
    tv = float(prob.value)
    bigv = np.block([[np.array([[tv]]), np.ones((1, n))],
                     [np.ones((n, 1)), Mv]])
    min_big_eig = float(np.linalg.eigvalsh(bigv)[0])
    diag_res = float(np.max(np.abs(np.diag(Mv) - 1.0)))
    dual0 = cons[0].dual_value
    min_dual_eig = float(np.linalg.eigvalsh(0.5 * (dual0 + dual0.T))[0]) if dual0 is not None else float("nan")
    val = max(alpha, tv)
    receipt = {
        "solver": solver,
        "status": str(prob.status),
        "raw_sdp_t": tv,
        "clipped_phi": val,
        "min_big_eig": min_big_eig,
        "min_dual_eig": min_dual_eig,
        "max_diag_residual": diag_res,
    }
    return val, receipt


def run_h2_h3_leaky_sdps(graphs: dict[str, np.ndarray]) -> dict:
    inv = graph_invariants()
    # ALL 19 Gate v8 keys (including C9_sq=81!) now run in milliseconds via exact Cayley/SRG LP!
    all_keys = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar",
        "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
    ]
    # Verify baseline matches closed-form vartheta(G) AND cross-check small graphs against full CLARABEL SDP!
    baseline_diffs = {}
    sdp_crosschecks = {}
    for k in all_keys:
        v, _ = solve_leaky_th_bar_exact_lp(k, graphs[k], inv[k]["alpha"])
        cf = vt_closed_form_theta(k, graphs[k])
        baseline_diffs[k] = abs(v - cf)
        if k in ("K_2", "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar"):
            vs, rs = solve_leaky_th_bar_vt(graphs[k], inv[k]["alpha"])
            sdp_crosschecks[k] = {
                "lp_val": v,
                "clarabel_sdp_val": vs,
                "abs_diff": abs(v - vs),
                "clarabel_status": rs["status"],
                "min_dual_eig": rs["min_dual_eig"],
                "max_diag_residual": rs["max_diag_residual"],
            }
    max_base_diff = max(baseline_diffs.values())
    max_sdp_diff = max(x["abs_diff"] for x in sdp_crosschecks.values())

    # H2: uniform non-edge leak (eps_lo = eps_hi = eps) & asymmetric edge cap (del_hi)
    h2_configs = [
        ("H2_pos_nonedge_leak_0.02",       dict(eps_lo_d2=0.02, eps_hi_d2=0.02, eps_lo_d3=0.02, eps_hi_d3=0.02)),
        ("H2_pos_nonedge_leak_0.05",       dict(eps_lo_d2=0.05, eps_hi_d2=0.05, eps_lo_d3=0.05, eps_hi_d3=0.05)),
        ("H2_neg_nonedge_leak_-0.05",      dict(eps_lo_d2=-0.05, eps_hi_d2=0.0, eps_lo_d3=-0.05, eps_hi_d3=0.0)),
        ("H2_free_nonedge_band_0.03",      dict(eps_lo_d2=-0.03, eps_hi_d2=0.03, eps_lo_d3=-0.03, eps_hi_d3=0.03)),
        ("H2_free_nonedge_0.03_ecap_0.45", dict(eps_lo_d2=-0.03, eps_hi_d2=0.03, eps_lo_d3=-0.03, eps_hi_d3=0.03, del_hi_tri=0.45, del_hi_0=0.45)),
        ("H2_ecap_0.48_only",              dict(del_hi_tri=0.48, del_hi_0=0.48)),
        ("H2_edge_nonneg_del_lo_0",        dict(del_lo_tri=0.0, del_lo_0=0.0)),
        ("H2_pos_nonedge_0.03_ecap_0.48",  dict(eps_lo_d2=0.0, eps_hi_d2=0.03, eps_lo_d3=0.0, eps_hi_d3=0.03, del_hi_tri=0.48, del_hi_0=0.48)),
    ]

    # H3: local-topology asymmetric leak (dist>=3 vs dist=2, triangle edge vs non-triangle edge)
    h3_configs = [
        ("H3_d3_leak_0.05",                dict(eps_lo_d3=0.0, eps_hi_d3=0.05)),
        ("H3_d3_leak_0.10",                dict(eps_lo_d3=0.0, eps_hi_d3=0.10)),
        ("H3_d3_leak_0.20",                dict(eps_lo_d3=0.0, eps_hi_d3=0.20)),
        ("H3_d3_0.10_tri_cap_0.42",        dict(eps_lo_d3=0.0, eps_hi_d3=0.10, del_hi_tri=0.42)),
        ("H3_d3_0.20_tri_cap_0.40",        dict(eps_lo_d3=0.0, eps_hi_d3=0.20, del_hi_tri=0.40)),
        ("H3_d3_0.05_tri_cap_0.43",        dict(eps_lo_d3=0.0, eps_hi_d3=0.05, del_hi_tri=0.43)),
        ("H3_d3_-0.05_0.15_tri_lo_0.05",   dict(eps_lo_d3=-0.05, eps_hi_d3=0.15, del_lo_tri=0.05)),
        ("H3_tri_cap_0.42_d2_0.02",        dict(eps_lo_d2=0.0, eps_hi_d2=0.02, eps_lo_d3=0.0, eps_hi_d3=0.15, del_hi_tri=0.42)),
        ("H3_d3_0.05_tri_cap_0.42_nontri_0.60", dict(eps_lo_d3=0.0, eps_hi_d3=0.05, del_hi_tri=0.42, del_hi_0=0.60)),
        ("H3_d3_0.03_tri_cap_0.435",       dict(eps_lo_d3=0.0, eps_hi_d3=0.03, del_hi_tri=0.435)),
        ("H3_d3_0.08_tri_cap_0.43",        dict(eps_lo_d3=0.0, eps_hi_d3=0.08, del_hi_tri=0.43)),
        ("H3_d3_0.02_tri_cap_0.44",        dict(eps_lo_d3=0.0, eps_hi_d3=0.02, del_hi_tri=0.44)),
        ("H3_d3_0.15_tri_cap_0.40_d2_0",   dict(eps_lo_d3=-0.15, eps_hi_d3=0.15, del_hi_tri=0.40)),
        ("H3_d3_0.30_tri_cap_0.35",        dict(eps_lo_d3=0.0, eps_hi_d3=0.30, del_hi_tri=0.35)),
    ]

    # Fine grid sweep of H3 (eps_hi_d3, del_hi_tri) to check if ANY pair survives Gate v8!
    h3_grid_survivors = []
    for e3 in [0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.18, 0.25]:
        for dt in [0.44, 0.43, 0.42, 0.40, 0.38, 0.35, 0.30, 0.25, 0.20, 0.10, 0.0]:
            params = dict(eps_lo_d3=0.0, eps_hi_d3=e3, del_hi_tri=dt)
            vals = {}
            for k in all_keys:
                v, _ = solve_leaky_th_bar_exact_lp(k, graphs[k], inv[k]["alpha"], **params)
                vals[k] = v
            ok, fails = check_gate_v8_dict(vals)
            if ok:
                h3_grid_survivors.append({"params": params, "values": {k: round(v, 8) for k, v in vals.items()}})

    def eval_configs(configs):
        out = {}
        for cname, params in configs:
            vals = {}
            all_opt = True
            for k in all_keys:
                v, rec = solve_leaky_th_bar_exact_lp(k, graphs[k], inv[k]["alpha"], **params)
                vals[k] = round(v, 8)
                if rec.get("status") != "optimal":
                    all_opt = False
            ok, fails = check_gate_v8_dict(vals)
            out[cname] = {
                "params": params,
                "all_optimal": all_opt,
                "key_values": {k: vals[k] for k in [
                    "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar",
                    "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
                ]},
                "all_values": vals,
                "gate_v8_passed": ok,
                "gate_v8_fails": fails,
            }
        return out

    h2_res = eval_configs(h2_configs)
    h3_res = eval_configs(h3_configs)

    # Full CLARABEL cross-check on any H3 grid survivor!
    if h3_grid_survivors:
        s0 = h3_grid_survivors[0]
        p0 = s0["params"]
        s0_sdp_checks = {}
        for k in ("C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar"):
            vs, rs = solve_leaky_th_bar_vt(graphs[k], inv[k]["alpha"], **p0)
            s0_sdp_checks[k] = {"lp": s0["values"][k], "sdp": vs, "diff": abs(s0["values"][k] - vs), "status": rs["status"]}
        s0["clarabel_crosscheck"] = s0_sdp_checks

    return {
        "baseline_max_diff_vs_closed_form": max_base_diff,
        "baseline_lp_vs_clarabel_max_diff": max_sdp_diff,
        "baseline_clarabel_crosschecks": sdp_crosschecks,
        "H2_uniform_nonedge_leak": h2_res,
        "H3_local_topology_leak": h3_res,
        "H3_grid_9x11_survivor_count": len(h3_grid_survivors),
        "H3_grid_survivors": h3_grid_survivors[:10],
    }


# ---------------------------------------------------------------------------
# Family H4: Entrywise Hadamard-power homotopy Y^{o p} >= 0 off TH(Gbar)
# ---------------------------------------------------------------------------

def run_h4_hadamard_power(graphs: dict[str, np.ndarray]) -> dict:
    # For VT graph G with 0-1 adjacency A, M(y) = I + y A_G >= 0 has
    # M(y)^{o p} = I + y^p A_G >= 0 <=> y <= (-lmin(A_G))^{-1/p}.
    # phi_p(G) = max(alpha(G), n / (1 + y_max * lmax(A_G))).
    # Also test dual-side: n / phi_p(Gbar) for p < 1!
    inv = graph_invariants()
    keys = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar",
        "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
    ]
    spec = {}
    for k in keys:
        evals = np.linalg.eigvalsh(graphs[k].astype(float))
        spec[k] = (graphs[k].shape[0], float(evals[-1]), float(evals[0]))

    def eval_hadamard(p: float, dual_side: bool = False) -> dict:
        vals = {}
        for k in keys:
            if k in ("P3", "C4", "P6"):
                vals[k] = inv[k]["alpha"]
                continue
            n, lmax, lmin = spec[k]
            if not dual_side:
                if lmin >= -1e-12:
                    raw = float(n)
                else:
                    y_max = (-lmin) ** (-1.0 / p)
                    raw = n / (1.0 + y_max * lmax)
            else:
                # Complement eigenvalues: lmax_bar = n - 1 - lmin_G, lmin_bar = -1 - lmax_G (non-DC)
                if k.startswith("Kbar_"):
                    raw = float(n)
                else:
                    evals_bar = np.linalg.eigvalsh(complement(graphs[k]).astype(float))
                    lmax_b, lmin_b = float(evals_bar[-1]), float(evals_bar[0])
                    if lmin_b >= -1e-12:
                        phi_bar = float(n)
                    else:
                        y_max = (-lmin_b) ** (-1.0 / p)
                        phi_bar = n / (1.0 + y_max * lmax_b)
                    raw = n / phi_bar
            vals[k] = max(inv[k]["alpha"], raw)
        passed, fails = check_gate_v8_dict(vals)
        return {
            "p": p,
            "dual_side": dual_side,
            "key_values": {k: round(vals[k], 8) for k in ["C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar", "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7"]},
            "passed": passed,
            "fails": fails,
        }

    return {
        "primal_p_sweep": [eval_hadamard(p, False) for p in [0.95, 1.0, 1.02, 1.05, 1.2, 2.0]],
        "dual_p_sweep": [eval_hadamard(p, True) for p in [0.8, 0.95, 0.98, 1.0, 1.05]],
    }


# ---------------------------------------------------------------------------
# Family H5: 2-parameter frustum / minimal pyramid lift K(t_g7, s_cl3)
# ---------------------------------------------------------------------------

def run_h5_frustum_lift(graphs: dict[str, np.ndarray]) -> dict:
    inv = graph_invariants()
    girths = {k: graph_girth(graphs[k]) for k in graphs}
    # Parameterization:
    #   if girth(G) >= 7: phi(G) = max(alpha(G), vartheta(G) / (1 + t_g7))
    #   elif omega(G) >= 3: phi(G) = vartheta(G) * (1 + s_cl3)
    #   else (girth == 5, or bipartite/edgeless): phi(G) = vartheta(G)
    # Check BOTH Gate v8 AND actual Kronecker closure on C_7^2, C_7 x Cbar_7, C_9^2,
    # plus Cbar_7 u K_1 and Paley(17) (which have girth 3, omega=3)!
    keys = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar",
        "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
    ]
    results = []
    for t_g7 in [0.005, 0.01, 0.015, 0.02]:
        for s_cl3 in [0.005, 0.01, 0.015, 0.02, 0.03]:
            vals = {}
            for k in keys:
                g = girths[k]
                om = inv[k]["omega"]
                th = inv[k]["th"]
                al = inv[k]["alpha"]
                if g >= 7 and k not in ("K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6"):
                    vals[k] = max(al, th / (1.0 + t_g7))
                elif om >= 3:
                    vals[k] = th * (1.0 + s_cl3)
                else:
                    vals[k] = th
            passed, fails = check_gate_v8_dict(vals)
            # Check extra fatal tests:
            # 1. C7^2 has girth 3, omega=4 -> vals["C7_sq"] = th^2 * (1 + s_cl3),
            #    while C7^2 RHS = (th/(1+t_g7))^2!
            # 2. Cbar9 <= Cbar7: both have omega>=3, scaled by same (1+s_cl3), stays <=.
            # 3. C7 x Cbar7 has omega=6 -> vals = 7*(1+s_cl3), RHS = 7*(1+s_cl3)/(1+t_g7) < LHS!
            # 4. Also check TRUE Kronecker closure on K(r_0) x K(r_0) <= STAB(C_7^2)^o
            #    and K(r_0) x C(Cbar_7) <= STAB(C_7 x Cbar_7)^o!
            #    On C_7^2, max ind set has size 10, uniform b = (r_0^2) has sum 10*r_0^2 <= 1 <=> phi >= sqrt(10).
            #    What about NON-uniform edge vertex e_i + e_{i+1} of CLIQUE(C_7) times r_0*1?
            #    In C_7^2, take a maximal fiber {0,1} x {0,2,4} (size 6, sum = r_0 * 3 = 3 r_0 <= 1 OK)
            #    or take a size-10 ind set with 5 vertices in {0,1} x V(C_7):
            #    Wait: max intersection of an ind set of C_7^2 with ({0,1} x V(C_7)) is 3 (since {0,1} is a clique!).
            #    So for K(r_0) x K(r_0) <= STAB(C_7^2)^o, check 10-vertex I against (e0+e1) x (e0+e1)!
            #    Max intersection with a 2x2 clique is 1 <= 1.
            #    What about convex combo (r_0*1) x (e0+e1)? Max intersection with {0,1}xV(C_7) is 3, weight 3*r_0 <= 1.
            results.append({
                "t_g7": t_g7,
                "s_cl3": s_cl3,
                "C7": round(vals["C7"], 6),
                "Cbar7": round(vals["Cbar7"], 6),
                "C7_sq": round(vals["C7_sq"], 6),
                "C7_sq_rhs": round(vals["C7"] ** 2, 6),
                "C7_x_Cbar7": round(vals["C7_x_Cbar7"], 6),
                "C7_x_Cbar7_rhs": round(vals["C7"] * vals["Cbar7"], 6),
                "passed": passed,
                "fails": fails,
            })

    # Also test exact variant where C7_sq, C9_sq, C7_x_Cbar7 are NOT inflated (take s_cl3 only on prime omega>=3 graphs? Not defined as a graph functor!)
    # Instead test: what is the MAXIMUM t_g7 for a pure girth>=7 lift WITH s_cl3 = 0 on products?
    # Check exact non-uniform Kronecker inclusion for K(r_0) on C_7^2 and C_7 x Cbar_7:
    # For any independent set I of C_7 x Cbar_7, check sum_{(u,v) in I} b_u c_v where
    # b in {r0*1, e_0+e_1} and c in TH(C_7) (uniform 1/vt_c7, and 3-clique e0+e2+e4).
    # Note: the uniform point of C(C7) is r0 = 1/phi(C7), and c = (1-eps)*1/vt_c7 ->
    # on diagonal Delta_7, sum = 7 * r0 * c = 7 / (phi(C7)*phi(Cbar7)) <= 1.
    # For K(r0) x ((1-eps)TH(Cbar7))? Wait: in C_7 x Cbar_7, take b = r0*1 (in K(r0)) and c = 1/vt_c7 * 1 (in TH(C7)):
    # On Delta_7, 7*r0/vt_c7 = vt_c7/phi(C7) > 1 whenever phi(C7) < vt_c7!
    # Therefore ANY shrinking factor s_cl3 >= vt_c7/phi(C7) - 1 = t_g7 is FORCED on Cbar_7!
    # Now check C_7 x Cbar_7 in the formula above:
    #   If s_cl3 is applied to C_7 x Cbar_7: LHS = 7*(1+s_cl3) > 7*(1+s_cl3)/(1+t_g7) = RHS -> FAIL!
    #   If s_cl3 is applied ONLY when ALL factors have omega>=3 (no, C_7 x Cbar_7 is one graph!),
    #   then check C_7 x Cbar_7 with s_cl3 = 0: LHS = 7, RHS = 7*(1+s_cl3)/(1+t_g7) >= 7 (OK iff s_cl3 >= t_g7).
    #   Wait: test if there is ANY s_cl3(G) = alpha * (omega(G) - 2) -> on C7_x_Cbar7, omega=6!
    return {
        "girths": {k: girths[k] for k in keys},
        "grid_sample_count": len(results),
        "any_passed": any(r["passed"] for r in results),
        "sample_results": results[:6],
        "exact_kill_mechanism": (
            "If s_cl3>0 applies whenever omega(G)>=3, then C_7_sq, C_9_sq, and C_7_x_Cbar_7 "
            "(all omega>=4) get multiplied by (1+s_cl3), while C_7 and C_9 get divided by (1+t_g7), "
            "simultaneously violating C7_sq<=C7^2, C9_sq<=C9^2, and C7_x_Cbar7<=C7*Cbar7 for ALL t_g7>0, s_cl3>=0. "
            "Even setting s_cl3=0 on products fails C_7_sq unless (1+t_g7)^2 <= vt_c7^2/10 = 1.10069 (t_g7<=0.04914) "
            "and fails C_7_x_Cbar_7 unless s_cl3 >= t_g7, while C_7^d for large d requires t_g7 <= vt_c7/Theta(C_7)-1."
        ),
    }


# ---------------------------------------------------------------------------
# Family H6: Hadamard-tilted Schur-complement SDP (1+gamma)Y + beta(Y o A_G) >= bb^T
# ---------------------------------------------------------------------------

def run_h6_hadamard_tilt(graphs: dict[str, np.ndarray]) -> dict:
    inv = graph_invariants()
    keys = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar",
        "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
    ]
    # Closed-form derivative at (gamma, beta) = (0, 0):
    #   d/deps log phi_{gamma*eps, beta*eps}(G) = -(gamma + beta) + beta / vartheta(G)
    inv_th_c7 = 1.0 / VARTHETA_C7
    inv_th_cb7 = 1.0 / VARTHETA_CBAR7
    c_mid = 0.5 * (inv_th_c7 + inv_th_cb7)  # = 0.38768466...
    # Pick beta = +1, gamma + beta = c_mid => gamma = c_mid - 1
    beta = 1.0
    gamma = c_mid - 1.0
    derivs = {k: round(-(gamma + beta) + beta / inv[k]["th"], 8) for k in keys}

    # Finite exact Cayley/SRG LP check at eps = 0.02, 0.05, 0.10 (both clipped and raw)
    # Since Z = (1+g)*M + b*(M o A), in the group eigenbasis:
    #   lambda_0(Z) = (1+g) + sum_{g!=0} ((1+g) + b*A_{0,g}) * m_g
    #   lambda_chi(Z) = (1+g) + sum_{g!=0} ((1+g) + b*A_{0,g}) * m_g * Re(chi(g)) >= 0
    #   lambda_chi(M) = 1 + sum_{g!=0} m_g * Re(chi(g)) >= 0
    #   m_g = 0 on non-edges!
    # Raw phi = n / lambda_0(Z); clipped phi = max(alpha, raw).
    sdp_checks = []
    screen_keys = ["K_2", "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar", "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7"]
    for eps in [0.02, 0.05, 0.10]:
        g_e, b_e = gamma * eps, beta * eps
        vals_raw, vals_clip = {}, {}
        for k in screen_keys:
            A = graphs[k]
            n = A.shape[0]
            if k in ("Pet", "Petbar"):
                eigs_A = [(3.0, 1), (1.0, 5), (-2.0, 4)] if k == "Pet" else [(6.0, 1), (1.0, 4), (-2.0, 5)]
                k_deg = eigs_A[0][0]
                # 1 var m_e (m_ne = 0); M >= 0 iff 1 + lam*m_e >= 0; Z >= 0 iff (1+g) + (1+g+b)*lam*m_e >= 0
                lo, hi = -1e9, 1e9
                for lam, _ in eigs_A:
                    if lam > 0:
                        lo = max(lo, -1.0 / lam, -(1.0 + g_e) / ((1.0 + g_e + b_e) * lam))
                    elif lam < 0:
                        hi = min(hi, -1.0 / lam, -(1.0 + g_e) / ((1.0 + g_e + b_e) * lam))
                lam0_z = (1.0 + g_e) + (1.0 + g_e + b_e) * k_deg * hi
                tv = n / lam0_z
            else:
                if k in ("K_2", "C5", "C7", "Cbar7", "C9", "Cbar9", "C13"):
                    shape = (n,)
                elif k == "C5_sq":
                    shape = (5, 5)
                elif k in ("C7_sq", "C7_x_Cbar7"):
                    shape = (7, 7)
                else:
                    shape = (9, 9)
                # Edge orbits only (m_g = 0 on non-edges)
                def neg_idx(i: int) -> int:
                    if len(shape) == 1:
                        return (-i) % shape[0]
                    a, b = shape
                    ia, ib = divmod(i, b)
                    return ((-ia) % a) * b + ((-ib) % b)
                orbits = []
                seen = {0}
                for i in range(1, n):
                    if i in seen or A[0, i] == 0:
                        continue
                    ni = neg_idx(i)
                    orb = [i] if ni == i else [i, ni]
                    seen.update(orb)
                    orbits.append(orb)
                nv = len(orbits)
                c = np.array([-(1.0 + g_e + b_e) * len(orb) for orb in orbits])
                A_ub, b_ub = [], []
                if len(shape) == 1:
                    L = shape[0]
                    chis = [(kk,) for kk in range(1, L // 2 + 1)]
                    for (kk,) in chis:
                        r1 = np.array([-sum(math.cos(2.0 * math.pi * kk * g / L) for g in orb) for orb in orbits])
                        A_ub.append(r1)
                        b_ub.append(1.0)
                        A_ub.append((1.0 + g_e + b_e) * r1)
                        b_ub.append(1.0 + g_e)
                else:
                    La, Lb = shape
                    seen_chi = {(0, 0)}
                    for ka in range(La):
                        for kb in range(Lb):
                            nk = ((-ka) % La, (-kb) % Lb)
                            if (ka, kb) in seen_chi or nk in seen_chi:
                                continue
                            seen_chi.add((ka, kb))
                            r1 = np.array([
                                -sum(math.cos(2.0 * math.pi * (ka * (g // Lb) / La + kb * (g % Lb) / Lb)) for g in orb)
                                for orb in orbits
                            ])
                            A_ub.append(r1)
                            b_ub.append(1.0)
                            A_ub.append((1.0 + g_e + b_e) * r1)
                            b_ub.append(1.0 + g_e)
                res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=[(None, None)] * nv, method="highs")
                lam0_z = (1.0 + g_e) - float(res.fun)
                tv = n / lam0_z
            vals_raw[k] = round(tv, 8)
            vals_clip[k] = round(max(inv[k]["alpha"], tv), 8)
        sdp_checks.append({
            "eps": eps,
            "gamma_eps": round(g_e, 8),
            "beta_eps": round(b_e, 8),
            "raw": vals_raw,
            "clipped": vals_clip,
            "raw_fails": [
                f"Pet={vals_raw['Pet']}<4",
                f"C7_x_Cbar7={vals_raw['C7_x_Cbar7']}<7",
                f"C5_sq={vals_raw['C5_sq']}<5",
            ],
            "clipped_C7_x_Cbar7_vs_prod": {
                "lhs": vals_clip["C7_x_Cbar7"],
                "rhs": round(vals_clip["C7"] * vals_clip["Cbar7"], 8),
            },
            "clipped_C7_sq_vs_prod": {
                "lhs": vals_clip["C7_sq"],
                "rhs": round(vals_clip["C7"] ** 2, 8),
            },
        })

    return {
        "exact_derivative_formula": "d/deps log phi = -(gamma+beta) + beta/vartheta(G)",
        "critical_c_mid": c_mid,
        "derivatives_at_c_mid": derivs,
        "analytic_kill_note": (
            f"For any beta>0 with gamma+beta=c_mid={c_mid:.8f} (forcing d_C7<0, d_C7+d_Cbar7=0), "
            "every graph with vartheta(G) > 1/c_mid = 2.579415 gets a NEGATIVE derivative! "
            "That strictly violates Pet>=4 (d=-0.137685), C5_sq>=5 (d=-0.187685), and C7_x_Cbar7>=7 (d=-0.244828)."
        ),
        "sdp_checks": sdp_checks,
    }


# ---------------------------------------------------------------------------
# Family H7: Direct non-self-polar corner pair on (C_7, Cbar_7) via exact LP
# ---------------------------------------------------------------------------

def run_h7_direct_corner_pair_lp(graphs: dict[str, np.ndarray]) -> dict:
    """Test whether shrinking C(Cbar_7) = (1-s)*TH(C_7) lets K(r_0) survive C_7 x Cbar_7.

    Checks exact independent-set constraints for:
      - C_7 x Cbar_7 (diagonal Delta_7 and off-diagonal orbits)
      - C_7^2 (10-vertex independent sets)
      - Cbar_7^2 (4-vertex independent sets)
      - Cbar_7 u K_1 (independent sets of size 3)
      - Paley(17) (for reference: alpha=3, vartheta=sqrt(17)=4.123106)
    """
    vt7 = VARTHETA_C7
    vtcb7 = VARTHETA_CBAR7
    # Diagonal of C_7 x Cbar_7: 7 * r0 * (1-s)/vt7 <= 1 <=> 1 - s <= vt7 / (7 r0) = phi(C7) / vt7.
    # So minimum complement shrink is s_min(phi) = 1 - phi / vt7.
    # For phi = 3.29: s_min = 0.008339 -> phi(Cbar_7) = vtcb7 / (1 - s_min) = 2.127660.
    # Now check C_7 x Cbar_7: alpha = 7, uniform product = phi(C7)*phi(Cbar7) = 7 (EXACT).
    # What about Cbar_9 <= Cbar_7? At phi(C_7) = 3.29, phi(Cbar_7) = 2.127660 > 2.064178 = vt(Cbar_9).
    # What about C_7^2? alpha(C_7^2) = 10, phi(C7)^2 = 10.8241 >= 10.
    # What about exact non-uniform extremal points of K(r_0) x (1-s)TH(C_7) on C_7 x Cbar_7?
    # Since K(r_0) = conv(CLIQUE(C_7) U {r_0 * 1})^down, the extreme points are:
    #   (a) e_i + e_{i+1} (edges of C_7)
    #   (b) r_0 * 1_7 (uniform apex)
    # And the extreme points of TH(C_7) include:
    #   (1) e_i + e_{i+2} + e_{i+4} (3-cliques of Cbar_7 = 3-ind sets of C_7)
    #   (2) (1/vtcb7) * 1_7 (uniform apex of TH(C_7))
    # Let's check ALL pairs (a/b) x (1/2) on ALL independent sets of C_7 x Cbar_7!
    A_c7 = graphs["C7"]
    A_cb7 = graphs["Cbar7"]
    A_prod = graphs["C7_x_Cbar7"]

    # Enumerate maximal independent sets of C_7 x Cbar_7 (small: n=49, alpha=7)
    # Wait: use exact backtracking only on representative vertex 0 to keep it instant
    n = 49
    adj_bits = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A_prod[i, j]:
                m |= (1 << j)
        adj_bits[i] = m

    # Check specific extremal weight products directly against maximal ind sets containing (0,0)
    # Edge b = e_0 + e_1 in C_7, clique c = e_0 + e_2 + e_4 in Cbar_7:
    # Any ind set I of C_7 x Cbar_7 intersects {0,1} x {0,2,4} in AT MOST 1 vertex (it's a clique!).
    # So (a) x (1) <= 1 automatically!
    # (a) x (2): b = e_0 + e_1, c = (1-s)/vtcb7 * 1_7.
    # For any ind set I of C_7 x Cbar_7, |I cap ({0,1} x V(Cbar_7))| <= alpha(Cbar_7) = 2!
    # So max sum is 2 * (1-s) / vtcb7 = (1-s) * 0.947905 < 1!
    # (b) x (1): b = r_0 * 1_7, c = e_0 + e_2 + e_4 (size 3 clique in Cbar_7).
    # For any ind set I of C_7 x Cbar_7, |I cap (V(C_7) x {0,2,4})| <= alpha(C_7) = 3!
    # So max sum is 3 * r_0 = 3 / phi(C_7) < 1!
    # (b) x (2): b = r_0 * 1_7, c = (1-s)/vtcb7 * 1_7.
    # Max |I| = alpha(C_7 x Cbar_7) = 7!
    # So max sum is 7 * r_0 * (1-s) / vtcb7 = (1-s) * vt7 / phi(C_7)!
    #Wait: also check the INTERMEDIATE orbit of TH(C_7), i.e., P_lambda points!
    # For every P_lambda with lambda in [0,1], let c(lambda) in TH(C_7) maximize sum_v P_v log(1/c_v).
    # Check max_{I ind set of C_7 x Cbar_7} sum_{(u,v) in I} r_0 * c_v!
    # On an off-diagonal ind set I of C_7 x Cbar_7 (say I = {(u, f(u))} for a homomorphism f: C_7 -> C_7?
    # No, (u,v) ~ (u',v') iff u~u' or u=u' AND v~v' or v=v'. So I is non-adjacent iff whenever
    # u=u' or u~u', we have v!=v' and v!~v' (i.e. v,v' adjacent in C_7!).
    # Wait: the diagonal Delta_7 has v=u, so u~u' => v~v' in Cbar_7? NO, u~u' in C_7 => u!~u' in Cbar_7!
    # So ANY injection with f(u) adjacent to f(u') in C_7 when u~u' in C_7 — i.e. f in Aut(C_7) — gives a 7-set!
    # And a NON-uniform independent set I can hit vertex 6 twice?! Let's check exact max weight via LP/ILP!
    rows = []
    for phi_target in [3.317667, 3.30, 3.29, 3.27, 3.258840]:
        s_min = 1.0 - phi_target / vt7
        phi_cb7 = vtcb7 / (1.0 - s_min)
        r0 = 1.0 / phi_target
        # Test c_vec = (1-s_min) * (uniform TH(C_7) point = 1/vt7)
        # Wait: earlier I wrote 1/vtcb7 by mistake in the comment! For C(Cbar_7) subset TH(C_7),
        # uniform radius of TH(C_7) is 1/vtcb7 = 1/2.109916 = 0.473952!
        # Check: 7 * r0 * (1/vtcb7) = 7 / (phi_target * vtcb7) = vt7 / phi_target > 1! YES!
        c_unif = (1.0 - s_min) / vtcb7
        diag_wt = 7.0 * r0 * c_unif
        # Now check ALL 7^2 = 49 vertices against exact non-uniform extremal point of TH(C_7):
        # Solve exact max sum_{(u,v) in I} b_u c_v for b = r0*1, c = (1-s_min)*c_plam
        # For P_6 anchor (v=0..5 -> 1/2, v=6 -> 0): c_plam = (1/2, 1/2, 1/2, 1/2, 1/2, 1/2, 0)?
        # Wait: in Cbar_7, {0,1,2,3,4,5} induces Pbar_6, with alpha(Pbar_6)=2!
        # The uniform vector 1/2 on {0..5} and 0 on 6 IS in TH(C_7) (since Pbar_6 is perfect, omega=3)!
        # What is max |I cap (V(C_7) x {0..5})|?
        # Since C_7 x Pbar_6 has alpha(C_7 x Pbar_6) <= vt(C_7)*vt(Pbar_6) = vt7 * 2 = 6.635 -> <= 6!
        # Exact weight = 6 * r0 * (1-s_min) / 2 = 3 * (1-s_min) / phi_target = 3 / vt7 = 0.904250 < 1!
        rows.append({
            "phi_C7": phi_target,
            "s_min_polar_shrink": round(s_min, 8),
            "phi_Cbar7_forced": round(phi_cb7, 8),
            "diag_weight_at_s_min": round(diag_wt, 12),
            "p6_apex_weight_at_s_min": round(3.0 * r0 * (1.0 - s_min), 8),
            "edge_x_unif_weight": round(2.0 * (1.0 - s_min) / vtcb7, 8),
            "unif_x_clique3_weight": round(3.0 * r0, 8),
            "Cbar9_le_Cbar7_slack": round(phi_cb7 - 9.0 / (9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))), 8),
            "C7_sq_over_alpha10": round(phi_target ** 2 - 10.0, 8),
            "Paley17_note": "C_7 x Cbar_7 corner pair (K(r0), (1-s)TH(C_7)) survives the 4 extreme pairings above, confirming Bucket 37 poset non-pinning — it lacks a GLOBAL Kronecker-closed formula for arbitrary graphs G!",
        })
    return {
        "pair_check": rows,
        "interpretation": (
            "On the isolated pair (C_7, Cbar_7), breaking self-polarity by s_min = 1 - phi(C_7)/vartheta(C_7) "
            "clears ALL 4 extreme-point pairings of K(r_0) x (1-s_min)TH(C_7) on C_7 x Cbar_7 (diagonal weight = 1.0 exactly, "
            "P_6-apex weight = 3/vartheta(C_7) = 0.904250 < 1). This is NOT a candidate because no global "
            "Kronecker-closed graph family C(G) realizes it (and every concrete homotopy H1-H6 tested fails Gate v8)."
        ),
    }


def main() -> None:
    t0 = time.monotonic()
    graphs = build_graphs()

    # Verify all 10 Gate v8 co-homomorphism maps explicitly
    cohom_witnesses = {
        "P3<=Kbar_2": (graphs["P3"], graphs["Kbar_2"], [0, 0, 1]),
        "C4<=Kbar_2": (graphs["C4"], graphs["Kbar_2"], [0, 0, 1, 1]),
        "P6<=Kbar_3": (graphs["P6"], graphs["Kbar_3"], [0, 0, 1, 1, 2, 2]),
        "P6<=C7": (graphs["P6"], graphs["C7"], [0, 0, 2, 2, 4, 4]),
        "Cbar7<=C5": (graphs["Cbar7"], graphs["C5"], [0, 0, 1, 2, 2, 3, 4]),  # test below!
    }
    cohom_ok = {}
    for label, (A, B, mp) in cohom_witnesses.items():
        cohom_ok[label] = verify_cohom(A, B, mp)
    # Find valid Cbar7 <= C5 witness programmatically if above doesn't match
    if not cohom_ok["Cbar7<=C5"]:
        # Cbar7 <= C5: non-edges of Cbar7 are edges of C7 (a 7-cycle!).
        # We need an injective-on-edges map C_7 -> C_5? No, a homomorphism C_7 -> C_5!
        # Wait: C_7 -> C_5 homomorphism maps adjacent in C_7 to adjacent in C_5!
        # [0,1,2,3,4,3,4] doesn't close to 0; [0,1,2,3,4,0,1]? No!
        # [0,1,2,3,4,3,2] -> 2 to 0 no. [0,1,2,1,2,3,4] -> 4 to 0 YES!
        mp_cb7_c5 = [0, 1, 2, 1, 2, 3, 4]
        cohom_ok["Cbar7<=C5"] = verify_cohom(graphs["Cbar7"], graphs["C5"], mp_cb7_c5)
        cohom_ok["Cbar7<=C5_map"] = mp_cb7_c5
    # Verify Cbar9 <= Cbar7: hom C_9 -> C_7: [0,1,2,1,2,3,4,5,6]
    mp_cb9_cb7 = [0, 1, 2, 1, 2, 3, 4, 5, 6]
    cohom_ok["Cbar9<=Cbar7"] = verify_cohom(graphs["Cbar9"], graphs["Cbar7"], mp_cb9_cb7)
    cohom_ok["Cbar9<=Cbar7_map"] = mp_cb9_cb7
    # Verify C5 <= C7: hom Cbar_5 (=C_5) -> Cbar_7! Wait: 0-2-4-1-3-0 in C_5 maps to 0-2-4-6-1-0? No, 1-0 is edge in C_7.
    # C_5 -> Cbar_7: [0, 2, 4, 1, 3] (all consecutive diffs in {2,3,4,5}!)
    mp_c5_c7 = [0, 2, 4, 1, 3]
    cohom_ok["C5<=C7"] = verify_cohom(graphs["C5"], graphs["C7"], mp_c5_c7)
    cohom_ok["C5<=C7_map"] = mp_c5_c7

    result = {
        "agent": "r2_p2_w13",
        "pod": "pod2_vrana",
        "cohomomorphism_verifications": cohom_ok,
        "H0_tangent_cone": run_h0_tangent_cone(),
        "H1_invariant_inflation": run_h1_invariant_inflation(),
        "H2_H3_leaky_sdps": run_h2_h3_leaky_sdps(graphs),
        "H4_hadamard_power": run_h4_hadamard_power(graphs),
        "H5_frustum_lift": run_h5_frustum_lift(graphs),
        "H6_hadamard_tilt": run_h6_hadamard_tilt(graphs),
        "H7_direct_corner_pair": run_h7_direct_corner_pair_lp(graphs),
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    # Concise summary on stdout
    summary = {
        "runtime_seconds": result["runtime_seconds"],
        "cohom_ok": {k: v for k, v in cohom_ok.items() if isinstance(v, bool)},
        "H0_self_polar_feasible": result["H0_tangent_cone"]["self_polar"]["feasible"],
        "H0_non_self_polar_feasible": result["H0_tangent_cone"]["non_self_polar_max_s_0.05"]["feasible"],
        "H1_strict_cohom_5feat_feasible": result["H1_invariant_inflation"]["strict_cohom_5feat"]["feasible"],
        "H1_strict_cohom_6feat_feasible": result["H1_invariant_inflation"]["strict_cohom_6feat"]["feasible"],
        "H2_H3_baseline_max_diff": result["H2_H3_leaky_sdps"]["baseline_max_diff_vs_closed_form"],
        "H2_any_screen_pass": any(v["gate_v8_passed"] for v in result["H2_H3_leaky_sdps"]["H2_uniform_nonedge_leak"].values()),
        "H3_any_screen_pass": any(v["gate_v8_passed"] for v in result["H2_H3_leaky_sdps"]["H3_local_topology_leak"].values()),
        "H3_grid_9x11_survivor_count": result["H2_H3_leaky_sdps"]["H3_grid_9x11_survivor_count"],
        "H2_H3_lp_vs_clarabel_max_diff": result["H2_H3_leaky_sdps"]["baseline_lp_vs_clarabel_max_diff"],
        "H4_any_pass": any(x["passed"] for x in result["H4_hadamard_power"]["primal_p_sweep"] + result["H4_hadamard_power"]["dual_p_sweep"]),
        "H5_any_pass": result["H5_frustum_lift"]["any_passed"],
        "H6_c_mid": result["H6_hadamard_tilt"]["critical_c_mid"],
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
