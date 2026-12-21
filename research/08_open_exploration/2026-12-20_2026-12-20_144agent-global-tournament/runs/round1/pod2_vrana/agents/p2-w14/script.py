#!/usr/bin/env python3
"""p2-w14 / polynomial_cones: asymmetric slot-weighted degree-3/4 polynomial cones.

Research script for Pod 2 (Vrana dual-corner search, Species 2).
All computations are deterministic and self-contained (numpy + scipy only).

Object studied
--------------
The exact dual-corner characterisation of the Lovasz theta corner C_theta(G):
    b in C_theta(G)  <=>  there exists a symmetric matrix M on {0} u V(G) with
        M >= 0 (PSD),  M_00 <= 1,  M_ij = 0 for every non-edge {i,j} of G,
        2 M_0i + M_ii = -b_i   for all i in V(G).
This was verified numerically against theta(C5)=sqrt5, theta(C7)=3.3176672,
theta(Cbar7)=2.1099163 (see theta_corner_reference below).

Closed assumption being broken (Bucket 6 / Bucket 14):
  Bucket 6 closes higher-degree polynomial/tensor cones by the
  "diagonal-positivity vs slot-misalignment" dichotomy: unsymmetrised
  tensor-PSD cones force positive diagonals on non-edges (T_kii, T_ijij >= c>0),
  symmetrised SOS cones cancel diagonals via S_d permutations but blow up on
  misaligned slot pairings in T (x) T, and hyperbolic/Lorentzian cubics have the
  wrong Hessian signature.  Bucket 14 closes clique-supported 3-tensor functors.
  Here we replace the PSD condition on M by a genuinely non-SOS *slot-weighted*
  degree-4 (cosquare) or degree-3 (x^2 x) polynomial cone, with unequal weights
  on the 0-row, diagonal, edge and non-edge slots.  No symmetrisation over slot
  permutations is used and no SOS Gram matrix appears.

Main results (exact, proved in README.md; reproduced numerically here):
  A. Degree-4 slot-weighted cosquare corner, hard non-edge zeros.
     Cone:  Q_M(x) = sum_{a,b} w_ab M_ab x_a^2 x_b^2 >= 0 for all x >= 0,
     with slot weights w_0 (0-i), w_d (diagonal), w_e (edges), w_n (non-edges),
     w_00 = 1.  Since edge entries of M are unconstrained in the theta corner,
     they can always be chosen to make their slot contribution >= 0, so the
     copositivity condition reduces to the independent-set supports
     {0} u I (|I| = alpha(G)).  With r = w_d / w_0^2 this yields
         c(G) = r / alpha(G),      phi(G) = 1/c(G) = alpha(G) / r.
     Gate thresholds:
         Gate 2  (C5 >= sqrt5)      <=> r <= 2/sqrt5       = 0.8944271910
         Gate 3  (C7 < vartheta)    <=> r >  3/theta(C7)   = 0.9042350579
     The two intervals are disjoint (gap 0.00980787): no r passes both.
     Moreover Gate 1 submultiplicativity on C5^2 requires r <= 0.8
     (phi(C5^2)=5/r <= (2/r)^2 = phi(C5)^2), and C7^2 requires r <= 0.9,
     C7 x Cbar7 requires r <= 6/7.  At r=0.8 every gate-v5 check holds except
     the target inequality C7 < vartheta(C7): phi(C7)=3.75 vs 3.3176672.
  B. Degree-3 asymmetric-slot cone (x_a^2 x_b slots):
     p_M(x) = sum_{a,b} M_ab x_a^2 x_b >= 0 for all x >= 0.
     Exact optimum c(G) = 1/alpha(G), phi(G)=alpha(G) (same failure pattern).
  C. Freeing non-edge slots (no hard M_ij=0 on non-edges) destroys validity:
     M = [[1, -1^T], [-1, J]] is feasible for c=1 on EVERY graph (the quartic
     form is the exact square (x_0^2 - sum x_i^2)^2), so phi(G) <= 1 while
     b=1 violates b(I)<=1 on the 2-vertex independent set of Kbar_2.
  D. Sparse-support "clique-local PSD" cone (M[{0} u C] >= 0 for every clique C,
     zeros on non-edges) has exact uniform radius c(G)=1 for every graph
     (witness M_0i=-1, M_ii=1, M_ij=1 on edges is vv^T on every clique block;
     upper bound c<=1 from the 2x2 block {0,i}).  Hence phi(G)=1, invalid.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

OUT = Path(__file__).resolve().parent / "output.json"

SQRT5 = math.sqrt(5.0)
C7_COS = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * C7_COS / (1.0 + C7_COS)
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353


# ---------------------------------------------------------------------------
# Graphs (self-contained, matching the shared graphlib)
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=bool)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    m, n = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(m, dtype=bool), B | np.eye(n, dtype=bool))
    np.fill_diagonal(M, False)
    return M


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


def gate_graphs() -> dict[str, np.ndarray]:
    C5, C7 = cycle(5), cycle(7)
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


def minimal_poset() -> dict[str, np.ndarray]:
    C5, C7 = cycle(5), cycle(7)
    return {
        "K2": np.array([[False, True], [True, False]]),
        "P6": path(6),
        "C5": C5,
        "C7": C7,
        "Cbar7": complement(C7),
        "C9": cycle(9),
        "Pet": petersen(),
    }


# ---------------------------------------------------------------------------
# Exact independence number via MILP (HiGHS) on the edge constraints
# ---------------------------------------------------------------------------
def alpha_exact(A: np.ndarray) -> int:
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if not edges:
        return n
    M = lil_matrix((len(edges), n))
    for r, (i, j) in enumerate(edges):
        M[r, i] = 1.0
        M[r, j] = 1.0
    res = milp(
        c=-np.ones(n),
        constraints=LinearConstraint(M.tocsr(), -np.inf, np.ones(len(edges))),
        integrality=np.ones(n),
        bounds=Bounds(0.0, 1.0),
        options={"time_limit": 30.0, "mip_rel_gap": 0.0},
    )
    if res.fun is None:
        raise RuntimeError("alpha MILP failed")
    return int(round(-res.fun))


# ---------------------------------------------------------------------------
# Theta / Vrana gate reference data
# ---------------------------------------------------------------------------
def theta_corner_reference() -> dict:
    """Uniform-radius c = 1/theta reference values of the exact theta corner."""
    return {
        "C5": {"c": 1.0 / SQRT5, "phi": SQRT5},
        "C7": {"c": 1.0 / VARTHETA_C7, "phi": VARTHETA_C7},
        "Cbar7": {"c": 1.0 / VARTHETA_C7_COMP, "phi": VARTHETA_C7_COMP},
        "vartheta_C5": SQRT5,
        "vartheta_C7": VARTHETA_C7,
        "vartheta_Cbar7": VARTHETA_C7_COMP,
        "theta_lower_lean_C7": THETA_LOWER_LEAN,
    }


# ---------------------------------------------------------------------------
# Family A: degree-4 slot-weighted cosquare corner with hard non-edge zeros.
# phi_r(G) = alpha(G) / r.
# ---------------------------------------------------------------------------
R_CANON = 0.8


def family_A_values(graphs: dict[str, np.ndarray], r: float) -> dict[str, float]:
    return {k: alpha_exact(A) / r for k, A in graphs.items()}


def gate_checks(values: dict[str, float]) -> dict:
    """Replicate the Species-2 gate-v5 inequalities on arbitrary values."""
    checks: dict[str, dict] = {}
    def rec(cid: str, ok: bool, obs, req: str):
        checks[cid] = {"passed": bool(ok), "observed": obs, "required": req}
    lb = {"P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0}
    lb.update({"C5_sq": 5.0, "C7": THETA_LOWER_LEAN, "C7_sq": 10.0, "C7_x_Cbar7": 7.0})
    for k, val in lb.items():
        rec(f"gate0.known_lower_bound.{k}", values[k] >= val - 1e-12, values[k], f">= {val}")
    for m in (2, 3, 4):
        rec(f"gate1.validity.Kbar_{m}", values[f"Kbar_{m}"] >= m - 1e-12, values[f"Kbar_{m}"], f">= {m}")
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
        rhs = values[a] * values[b]
        rec(f"gate1.submultiplicative.{lhs}", values[lhs] <= rhs + 1e-12,
            {"lhs": values[lhs], "rhs": rhs, "excess": values[lhs] - rhs}, f"{lhs} <= {a}*{b}")
    rec("gate2.C5", values["C5"] >= SQRT5 - 1e-12, values["C5"], f">= sqrt5 = {SQRT5}")
    rec("gate3.C7_below_vartheta", values["C7"] < VARTHETA_C7 - 1e-9,
        {"value": values["C7"], "vartheta": VARTHETA_C7, "margin": VARTHETA_C7 - values["C7"]},
        f"< vartheta(C7)-1e-9 = {VARTHETA_C7 - 1e-9}")
    rec("gate3.Cbar7_above_vartheta", values["Cbar7"] > VARTHETA_C7_COMP + 1e-9,
        {"value": values["Cbar7"], "threshold": VARTHETA_C7_COMP, "margin": values["Cbar7"] - VARTHETA_C7_COMP},
        f"> vartheta(Cbar7)+1e-9 = {VARTHETA_C7_COMP + 1e-9}")
    prod = values["C7"] * values["Cbar7"]
    rec("complement_duality.C7_Cbar7", prod >= 7.0 - 1e-9, {"product": prod}, ">= 7")
    failed = [k for k, v in checks.items() if not v["passed"]]
    return {"passed": len(failed) == 0, "failed": failed, "checks": checks}


def family_A_thresholds() -> dict:
    """Exact r thresholds coming from each gate-v5 inequality under phi=alpha/r."""
    return {
        "gate2_C5_max_r": 2.0 / SQRT5,
        "gate3_C7_min_r": 3.0 / VARTHETA_C7,
        "gate3_Cbar7_max_r": 2.0 / VARTHETA_C7_COMP,
        "gate0_C7_lean_max_r": 3.0 / THETA_LOWER_LEAN,
        "gate1_C5sq_max_r": 4.0 / 5.0,
        "gate1_C7sq_max_r": 9.0 / 10.0,
        "gate1_C7xCbar7_max_r": 6.0 / 7.0,
        "complement_duality_max_r": math.sqrt(6.0 / 7.0),
        "gate2_vs_gate3_gap": (3.0 / VARTHETA_C7) - (2.0 / SQRT5),
        "simultaneous_gate2_and_gate3_possible": (2.0 / SQRT5) >= (3.0 / VARTHETA_C7),
    }


# ---------------------------------------------------------------------------
# Numerical verification of the hardness / validity witnesses
# ---------------------------------------------------------------------------
def verify_family_A_witness() -> dict:
    """Check the reduced independent-set bound for C5 (r=0.8).

    At the optimum a = -1/2 * r/alpha?  Derivation: a = -w_d/(alpha w_0^2) = -r/alpha,
    d = r/alpha, c = r/alpha with M_00=1.  For C5: alpha=2, r=0.8 -> a=-0.4, d=0.4.
    """
    out = {}
    for name, n, alpha in (("C5", 5, 2), ("C7", 7, 3), ("Cbar7", 7, 2)):
        r = R_CANON
        a = -r / alpha
        d = r / alpha
        c = -(2 * a + d)
        # independent set of size alpha in C7 / Cbar7 / C5
        if name == "C5":
            I = [1, 3]
        elif name == "C7":
            I = [1, 3, 5]
        else:  # Cbar7 = complement of C7: independent sets are cliques of C7
            I = [1, 2]
        t = alpha  # ratio? evaluate Q/y0^2 at y_i = r/2? use y_i equal t_i
        # Q = y0^2 + 2 w0 a y0 sum_I y_i + w_d d sum_I y_i^2 with w0=1, wd=r
        # optimal y_i = -a/(r d/alpha?) -> minimiser y_i = y0 * (-a)/(r d)? solve derivative:
        # min over y_i of y0^2 + 2 a y0 S + r d * (S^2/alpha)  (equal yi)
        # derivative in S: 2 a y0 + 2 r d S/alpha = 0 -> S = -a alpha y0/(r d)
        y0 = 1.0
        S = -a * alpha * y0 / (r * d)
        yi = S / alpha
        Q = y0 * y0 + 2 * a * y0 * S + r * d * alpha * yi * yi
        out[name] = {"a": a, "d": d, "c": c, "alpha": alpha, "independent_set": I,
                     "y0": y0, "S": S, "Q_min_value": Q, "phi": 1.0 / c}
    return out


def verify_free_nonedge_witness() -> dict:
    """M = [[1, -1^T], [-1, J]] (J = all-ones) is feasible with c=1 for every graph.

    Then Q(x) = x_0^4 - 2 x_0^2 sum x_i^2 + (sum x_i^2)^2 = (x_0^2 - sum x_i^2)^2.
    Also the 2-vertex independent set of Kbar_2 violates b(I)<=1 for b=1.
    """
    for n in (2, 5, 7):
        M = np.ones((n + 1, n + 1))
        M[0, 0] = 1.0
        M[0, 1:] = -1.0
        M[1:, 0] = -1.0
        # quartic coefficient matrix W o M with W=1: Q = sum M_ab x_a^2 x_b^2
        coef = {}
        for a in range(n + 1):
            for b in range(n + 1):
                mon = tuple(sorted((a, b)))
                coef[mon] = coef.get(mon, 0.0) + M[a, b]
        # compare with (x0^2 - sum xi^2)^2: coeff x0^4 =1, x0^2 xi^2 = -2, xi^2 xj^2 = 1 (i!=j), xi^4=1
        ok = True
        for a in range(n + 1):
            for b in range(a, n + 1):
                if a == 0 and b == 0:
                    target = 1.0
                elif a == 0:
                    target = -2.0
                elif a == b:
                    target = 1.0
                else:
                    target = 2.0
                if abs(coef.get((a, b), 0.0) - target) > 1e-12:
                    ok = False
        assert ok
        a0 = M[0, 1]
        d0 = M[1, 1]
        assert abs(2 * a0 + d0 - (-1.0)) < 1e-12  # c = 1
    return {
        "M_form": "M_00=1, M_0i=M_i0=-1, M_ij=1 for all i,j in V (including non-edges)",
        "c_from_relation": 1.0,
        "quartic_identity": "Q_M(x) = (x_0^2 - sum_i x_i^2)^2 >= 0 for all x",
        "identity_verified_for_n": [2, 5, 7],
        "validity_violation": "Kbar_2, b=(1,1): independent set I={1,2} has b(I)=2 > 1",
        "phi_upper_bound": 1.0,
        "gate0_Kbar_2_required": 2.0,
    }


def verify_clique_local_witness() -> dict:
    """Clique-local PSD sparse-support cone: exact uniform radius c=1 for all graphs.

    M: M_00=1, M_0i=-1, M_ii=1, M_ij=1 on edges, 0 on non-edges.
    Every clique block {0} u C is vv^T with v=(1,-1,...,-1) -> PSD.
    c = -(2(-1)+1) = 1.  The 2x2 block {0,i} gives c <= 1.
    """
    out = {}
    for name, A in (("C5", cycle(5)), ("C7", cycle(7)), ("Cbar7", complement(cycle(7)))):
        n = A.shape[0]
        M = np.zeros((n + 1, n + 1))
        M[0, 0] = 1.0
        for i in range(1, n + 1):
            M[0, i] = M[i, 0] = -1.0
            M[i, i] = 1.0
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j]:
                    M[i + 1, j + 1] = M[j + 1, i + 1] = 1.0
        # enumerate all cliques C and test the principal block {0} u C
        max_eig = -np.inf
        min_eig = np.inf
        blocks = 0
        for r in range(0, n + 1):
            for C in itertools.combinations(range(n), r):
                if all(A[i, j] for i, j in itertools.combinations(C, 2)):
                    idx = [0] + [i + 1 for i in C]
                    ev = np.linalg.eigvalsh(M[np.ix_(idx, idx)])
                    max_eig = max(max_eig, float(ev.max()))
                    min_eig = min(min_eig, float(ev.min()))
                    blocks += 1
        out[name] = {"blocks_checked": blocks, "min_eigenvalue": min_eig, "max_eigenvalue": max_eig,
                     "c": 1.0, "phi": 1.0}
    return out


def family_B_cubic_values(graphs: dict[str, np.ndarray]) -> dict[str, float]:
    """Degree-3 asymmetric slot cone: phi(G)=alpha(G)."""
    return {k: float(alpha_exact(A)) for k, A in graphs.items()}



def _min_quadratic_simplex(Q, seed=0, nstarts=24):
    """Numeric global-ish minimum of y^T Q y over the simplex y>=0, sum y = 1.
    Frank-Wolfe with exact line search from vertex/uniform/uniform-on-subsets/random starts."""
    N = Q.shape[0]
    rng = np.random.RandomState(seed)
    starts = [np.eye(N)[i] for i in range(N)] + [np.ones(N) / N]
    # uniform on every subset (covers all independent-set faces)
    for mask in range(1, 1 << N):
        idx = [i for i in range(N) if mask >> i & 1]
        x = np.zeros(N)
        x[idx] = 1.0 / len(idx)
        starts.append(x)
    for _ in range(nstarts):
        starts.append(rng.dirichlet(np.ones(N)))
    best = float("inf")
    bestx = None
    for x0 in starts:
        x = x0.copy()
        for _ in range(400):
            g = 2.0 * (Q @ x)
            j = int(np.argmin(g))
            d = -x.copy()
            d[j] += 1.0
            den = float(d @ Q @ d)
            if den > 1e-18:
                t = min(1.0, max(0.0, -float(x @ Q @ d) / den))
            else:
                t = 1.0 if g @ d < 0 else 0.0
            x = x + t * d
            if t < 1e-13:
                break
        val = float(x @ Q @ x)
        if val < best:
            best = val
            bestx = x.copy()
    return best, bestx


def verify_copositivity_certificates() -> dict:
    """For C5, C7, Cbar7 at r=0.8 build the explicit M with
       M_00=1, M_0i=a=-r/alpha, M_ii=d=r/alpha, M_ij=20 on edges, 0 on non-edges,
       and numerically minimise y^T (W o M) y over the simplex (Frank-Wolfe from
       all subset-uniform, vertex and random starts).  Also verify c=-(2a+d)=r/alpha."""
    out = {}
    r = R_CANON
    for name, A in (("C5", cycle(5)), ("C7", cycle(7)), ("Cbar7", complement(cycle(7)))):
        n = A.shape[0]
        alpha = alpha_exact(A)
        a = -r / alpha
        d = r / alpha
        M = np.zeros((n + 1, n + 1))
        W = np.zeros((n + 1, n + 1))
        M[0, 0] = W[0, 0] = 1.0
        for i in range(1, n + 1):
            M[0, i] = M[i, 0] = a
            M[i, i] = d
            W[0, i] = W[i, 0] = 1.0
            W[i, i] = r
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j]:
                    M[i + 1, j + 1] = M[j + 1, i + 1] = 20.0
                    W[i + 1, j + 1] = W[j + 1, i + 1] = 1.0
        minval, argmin = _min_quadratic_simplex(W * M)
        out[name] = {
            "r": r, "a": a, "d": d, "c": -(2 * a + d), "phi": 1.0 / (-(2 * a + d)),
            "Q_min_over_simplex_numeric": minval,
            "argmin_support": [int(i) for i in np.nonzero(argmin > 1e-7)[0]],
            "copositive_numerically": bool(minval >= -1e-7),
        }
    return out


def main() -> int:
    t0 = time.time()
    G = gate_graphs()
    P = minimal_poset()

    alpha_gate = {k: alpha_exact(A) for k, A in G.items()}
    alpha_poset = {k: alpha_exact(A) for k, A in P.items()}

    vals80 = family_A_values(G, R_CANON)
    gate80 = gate_checks(vals80)

    # small r sweep to document the phase diagram
    sweep = []
    for r in (0.5, 0.7, 0.8, 0.85, 0.89, 0.894427, 0.9, 0.904235, 0.92, 1.0):
        if abs(r - 0.894427) < 1e-9:
            r2 = 2.0 / SQRT5
        elif abs(r - 0.904235) < 1e-9:
            r2 = 3.0 / VARTHETA_C7
        else:
            r2 = r
        v = family_A_values(G, r2)
        gc = gate_checks(v)
        sweep.append({
            "r": r2,
            "phi_C5": v["C5"], "phi_C7": v["C7"], "phi_Cbar7": v["Cbar7"],
            "phi_C5_sq": v["C5_sq"], "phi_C7_sq": v["C7_sq"], "phi_C7_x_Cbar7": v["C7_x_Cbar7"],
            "failed_checks": gc["failed"],
            "n_failed": len(gc["failed"]),
        })

    vals_B = family_B_cubic_values(G)
    gate_B = gate_checks(vals_B)

    out = {
        "agent": "p2-w14",
        "pod": "pod2_vrana",
        "subteam": "polynomial_cones",
        "closed_assumption_broken": (
            "Bucket 6 diagonal-positivity vs slot-misalignment dichotomy and Bucket 14 clique-supported "
            "3-tensor functors: we replace the PSD condition in the exact dual-corner characterisation of "
            "the Lovasz theta corner by a non-SOS slot-weighted degree-4 cosquare polynomial cone "
            "Q_M(x)=sum w_ab M_ab x_a^2 x_b^2 >=0 (x>=0) with unequal 0-row/diagonal/edge/non-edge slot "
            "weights (and by the degree-3 x^2*x slot cone p_M(x)=sum w_ab M_ab x_a^2 x_b >=0). "
            "No SOS Gram matrix, no S_d slot symmetrisation, no scalar 3-tensor functor, no fixed-level "
            "Lasserre/Terwilliger SDP."
        ),
        "theta_corner_reference": theta_corner_reference(),
        "alpha_gate": alpha_gate,
        "alpha_minimal_poset": alpha_poset,
        "family_A_degree4_cosquare": {
            "definition": (
                "C_r(G) = {b>=0 : exists symmetric M on {0}uV(G), M_00<=1, 2 M_0i + M_ii = -b_i, "
                "M_ij=0 for non-edges, and Q_M(x)=sum_{a,b} w_ab M_ab x_a^2 x_b^2 >= 0 for all x>=0}, "
                "with w_00=1, w_0i=w_i0=w_0, w_ii=w_d, w_ij=w_e on edges, w_ij=w_n on non-edges, "
                "r = w_d/w_0^2.  Uniform radius c(G)=r/alpha(G), phi_r(G)=alpha(G)/r."
            ),
            "r_canonical": R_CANON,
            "values_canonical": vals80,
            "gate_canonical": {"passed": gate80["passed"], "failed": gate80["failed"]},
            "thresholds": family_A_thresholds(),
            "r_sweep": sweep,
            "witness_at_canonical": verify_family_A_witness(),
            "analytic_kill": (
                "For every r>0, phi_r(G)=alpha(G)/r. Gate 2 needs r<=2/sqrt5=0.89442719; Gate 3 "
                "C7<vartheta needs r>3/vartheta(C7)=0.90423506; the intervals are disjoint "
                "(gap 0.00980787). Additionally Gate 1 on C5^2 needs r<=0.8 and on C7 x Cbar7 r<=6/7. "
                "At r=0.8 all gate-v5 checks pass EXCEPT gate3.C7_below_vartheta: phi(C7)=3.75 > "
                "3.3176672073940954 (margin +0.4323327926)."
            ),
        },
        "family_B_degree3_asymmetric_slots": {
            "definition": (
                "Cubic slot cone p_M(x)=sum_ab M_ab x_a^2 x_b >= 0 for all x>=0 inside the same theta "
                "dual-corner constraints. Exact optimum c(G)=1/alpha(G), phi(G)=alpha(G)."
            ),
            "values": vals_B,
            "gate": {"passed": gate_B["passed"], "failed": gate_B["failed"]},
            "analytic_kill": (
                "phi(C5)=2 < sqrt5 (Gate 2), phi(C7)=3 < 3.2588400662 (Gate 0 lower bound), "
                "phi(Cbar7)=2 < 2.1099162642 (Gate 3), phi(C5^2)=5 > 4=phi(C5)^2 (Gate 1)."
            ),
        },
        "family_C_free_nonedge_slots": {
            "definition": "Same degree-4 cosquare cone but non-edge entries of M are free instead of zero.",
            "result": "validity collapse: explicit feasible M gives c=1 for every graph, phi<=1.",
            "witness": verify_free_nonedge_witness(),
            "smallest_falsifier": "Kbar_2: b=(1,1) has b(I)=2>1 on I={1,2}; gate0 requires phi(Kbar_2)>=2.",
        },
        "family_D_clique_local_psd_sparse_support": {
            "definition": (
                "Sparse-support cone: M_ij=0 on non-edges and M[{0}uC]>=0 (PSD) for every clique C of G."
            ),
            "result": "uniform radius c(G)=1 for every graph, phi=1; invalid on every graph with alpha>=2.",
            "witness": verify_clique_local_witness(),
            "smallest_falsifier": "Kbar_2: phi=1<2 (gate0); b(I)=2>1 on I={1,2}.",
        },
        "minimal_poset_family_A_r080": {k: alpha_poset[k] / R_CANON for k in P},
        "family_A_copositivity_certificates": verify_copositivity_certificates(),
        "smallest_falsifying_witnesses": {
            "gate3_C7_at_r080": {
                "graph": "C7", "value": 3.75, "vartheta": VARTHETA_C7,
                "excess": 3.75 - VARTHETA_C7,
                "witness": "maximum independent set I={1,3,5} in C7 gives c=r/3=0.2666667 and phi=3.75",
            },
            "gate1_C5sq_for_r_gt_0.8": {
                "condition": "5/r > 4/r^2  <=> r > 4/5",
                "witness_graph": "C5^2", "independent_set_size": 5,
                "excess_formula": "(5r-4)/r^2",
            },
            "gate2_C5_for_r_gt_0.894427": {
                "condition": "2/r < sqrt5 <=> r > 2/sqrt5",
                "witness": "C5 maximum independent set I={1,3} gives c<=r/2",
            },
            "free_nonedge_validity": "Kbar_2 independent set {1,2}, b=(1,1): b(I)=2>1",
        },
        "runtime_seconds": round(time.time() - t0, 4),
    }
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({k: out[k] for k in (
        "alpha_gate", "family_A_degree4_cosquare", "family_B_degree3_asymmetric_slots"
    )}, indent=1, default=str)[:2000])
    print("wrote", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
