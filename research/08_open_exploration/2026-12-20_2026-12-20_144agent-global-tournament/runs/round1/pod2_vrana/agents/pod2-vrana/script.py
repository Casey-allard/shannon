#!/usr/bin/env python3
"""Pod 2 lead: exact gate-feasibility polytope for the nine Species-2 keys.

This is NOT a claim of a new spectral point.  It answers two structural questions
for the 144-agent tournament's Pod 2:

  1. What are the exact known invariants of the nine Species-2 gate graphs?
  2. What does the numeric gate (plus the exact Vrana consequences available on
     these graphs: monotonicity under induced subgraphs / co-homomorphisms, and
     strong-product submultiplicativity) actually constrain?

The LP variables are u_G = ln phi(G).  Every constraint is linear in u.  We report
the feasible intervals of phi(C7), phi(Cbar7) and an explicit rational-ish
feasible tuple that passes every gate inequality while being obviously not a
genuine spectral point (e.g. it is a free LP point with no graph functional
defining the intermediate product values).  This calibrates how weak the numeric
gate is and why Pod 6 must audit definitions.
"""
from __future__ import annotations

import json
import math
import sys

import numpy as np
from scipy.optimize import linprog

SQRT5 = math.sqrt(5.0)
COS = math.cos(math.pi / 7.0)
THETA7 = 7.0 * COS / (1.0 + COS)
THETA7_COMP = 7.0 / THETA7  # = 1 + sec(pi/7)
KEYS = ["Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"]
IDX = {k: i for i, k in enumerate(KEYS)}


def lp_bounds(extra_rows=None, kbar_equality=False, gate3_margin=1e-9):
    """Return (min C7, max C7, min Cbar7, max Cbar7) in phi-units, or None."""
    n = len(KEYS)
    A_ub, b_ub = [], []
    A_eq, b_eq = [], []

    def le(terms, rhs):
        row = np.zeros(n)
        for k, c in terms:
            row[IDX[k]] += c
        A_ub.append(row)
        b_ub.append(rhs)

    # Gate 1 validity on Kbar_m (log phi >= log m)
    for m in (2, 3, 4):
        le([(f"Kbar_{m}", -1.0)], -math.log(m))
        if kbar_equality:
            row = np.zeros(n)
            row[IDX[f"Kbar_{m}"]] = 1.0
            A_eq.append(row)
            b_eq.append(math.log(m))

    # Validity against certified independence numbers (Gate 1 "valid" reading).
    known_alpha = {
        "C5": 2,
        "C7": 3,
        "Cbar7": 2,
        "C5_sq": 5,
        "C7_sq": 10,
        "C7_x_Cbar7": 7,
    }
    for k, a in known_alpha.items():
        le([(k, -1.0)], -math.log(a))

    # Co-homomorphism monotonicity: Cbar7 <= C5 <= C7 (standard exact relations).
    le([("Cbar7", 1.0), ("C5", -1.0)], 0.0)
    le([("C5", 1.0), ("C7", -1.0)], 0.0)

    # Strong-product submultiplicativity (Gate 1).
    le([("C5_sq", 1.0), ("C5", -2.0)], 0.0)
    le([("C7_sq", 1.0), ("C7", -2.0)], 0.0)
    le([("C7_x_Cbar7", 1.0), ("C7", -1.0), ("Cbar7", -1.0)], 0.0)

    # Gate 2: phi(C5) >= sqrt5.
    le([("C5", -1.0)], -0.5 * math.log(5.0))

    # Gate 3: phi(C7) <= theta7 * exp(-margin); phi(Cbar7) >= thetabar * exp(margin).
    le([("C7", 1.0)], math.log(THETA7) - gate3_margin)
    le([("Cbar7", -1.0)], -(math.log(THETA7_COMP) + gate3_margin))

    # Complement duality: phi(C7) phi(Cbar7) >= 7.
    le([("C7", -1.0), ("Cbar7", -1.0)], -math.log(7.0))

    # Known universal upper bounds from chi_bar_f (maximum spectral point):
    # f(G) <= chi_bar_f(G) = n/omega(G) for vertex-transitive G.
    chi_bar_f = {"C5": 2.5, "C7": 3.5, "Cbar7": 7.0 / 3.0}
    for k, v in chi_bar_f.items():
        le([(k, 1.0)], math.log(v))

    if extra_rows:
        for terms, rhs in extra_rows:
            le(terms, rhs)

    A_ub = np.array(A_ub)
    b_ub = np.array(b_ub)
    A_eq = np.array(A_eq) if A_eq else None
    b_eq = np.array(b_eq) if b_eq else None

    out = {}
    for k in ["C7", "Cbar7", "C5", "C7_sq", "C7_x_Cbar7"]:
        for sign, name in [(1.0, "min"), (-1.0, "max")]:
            c = np.zeros(n)
            c[IDX[k]] = sign
            res = linprog(
                c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                bounds=[(None, None)] * n, method="highs",
            )
            if not res.success:
                out[k + "_" + name] = None
            else:
                # linprog minimizes c.u.  For min u we use c=+1 and read exp(res.fun);
                # for max u we use c=-1 and read exp(-res.fun).
                out[k + "_" + name] = float(math.exp(res.fun if sign > 0 else -res.fun))
    return out


def main() -> int:
    import cvxpy as cp  # local import: only for the independent theta cross-check

    # ---- exact graph invariants -------------------------------------------
    n = {"Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4, "C5": 5, "C7": 7, "Cbar7": 7,
         "C5_sq": 25, "C7_sq": 49, "C7_x_Cbar7": 49}
    edges = {"Kbar_2": 0, "Kbar_3": 0, "Kbar_4": 0, "C5": 5, "C7": 7, "Cbar7": 14,
             "C5_sq": 100, "C7_sq": 196, "C7_x_Cbar7": 343}
    alpha = {"Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4, "C5": 2, "C7": 3, "Cbar7": 2,
             "C5_sq": 5, "C7_sq": 10, "C7_x_Cbar7": 7}
    omega = {"Kbar_2": 1, "Kbar_3": 1, "Kbar_4": 1, "C5": 2, "C7": 2, "Cbar7": 3,
             "C5_sq": 4, "C7_sq": 4, "C7_x_Cbar7": 6}
    theta_exact = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": SQRT5,
        "C7": THETA7,
        "Cbar7": THETA7_COMP,
        "C5_sq": 5.0,
        "C7_sq": THETA7 ** 2,
        "C7_x_Cbar7": 7.0,
    }
    chi_bar_f = {k: n[k] / omega[k] for k in KEYS}

    # Independent theta SDP cross-check on the four small nontrivial graphs and
    # the three products if fast enough (gate requires <60s total for evaluators;
    # this lead script is not an evaluator so it may take a few seconds).
    def cycle(m):
        A = np.zeros((m, m), dtype=bool)
        for i in range(m):
            A[i, (i + 1) % m] = True
            A[i, (i - 1) % m] = True
        return A

    def complement(A):
        C = ~A.copy()
        np.fill_diagonal(C, False)
        return C

    def strong_product(A, B):
        nn, mm = A.shape[0], B.shape[0]
        M = np.kron(A | np.eye(nn, dtype=bool), B | np.eye(mm, dtype=bool))
        np.fill_diagonal(M, False)
        return M

    C5, C7 = cycle(5), cycle(7)
    Cb7 = complement(C7)
    graphs = {
        "C5": C5, "C7": C7, "Cbar7": Cb7,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, Cb7),
    }
    sdp_theta = {}
    for k, A in graphs.items():
        nn = A.shape[0]
        X = cp.Variable((nn, nn), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1]
        ei = np.where(np.triu(A, 1))
        if len(ei[0]):
            cons.append(X[ei] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL, verbose=False)
        sdp_theta[k] = float(prob.value)

    # ---- feasible windows under the numeric gate + poset consequences ------
    base = lp_bounds(kbar_equality=False, gate3_margin=1e-9)
    kbar_eq = lp_bounds(kbar_equality=True, gate3_margin=1e-9)

    # Explicit gate-feasible LP point (no functional behind C7_sq=10.5 etc.).
    x = 3.29
    y = 7.0 / x + 0.001
    witness = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": SQRT5, "C7": x, "Cbar7": y,
        "C5_sq": 5.0, "C7_sq": 10.5, "C7_x_Cbar7": 7.0,
    }
    witness_checks = {
        "Kbar_valid": all(witness[f"Kbar_{m}"] >= m - 1e-12 for m in (2, 3, 4)),
        "C5_ge_sqrt5": witness["C5"] >= SQRT5 - 1e-12,
        "C7_lt_vartheta": witness["C7"] < THETA7,
        "Cbar7_gt_1psec": witness["Cbar7"] > THETA7_COMP,
        "duality_ge_7": witness["C7"] * witness["Cbar7"] >= 7.0 - 1e-9,
        "submult_C5": witness["C5_sq"] <= witness["C5"] ** 2 + 1e-12,
        "submult_C7": witness["C7_sq"] <= witness["C7"] ** 2 + 1e-12,
        "submult_cross": witness["C7_x_Cbar7"] <= witness["C7"] * witness["Cbar7"] + 1e-12,
    }

    # Maximum gate-3 slack in x: at x -> theta7, y must be in (thetabar, x].
    # Compute, for each x on a grid, feasibility of y by simple interval logic.
    grid = []
    for x in [math.sqrt(10.0), 3.2, 3.25, 3.29, 3.30, 3.31, THETA7 - 1e-6]:
        lo = max(THETA7_COMP + 1e-9, 7.0 / x)
        hi = x  # Cbar7 <= C5 <= C7, plus chi_bar_f(Cbar7)=7/3
        hi = min(hi, 7.0 / 3.0)
        grid.append({
            "phi_C7": x,
            "y_lower": lo,
            "y_upper": hi,
            "feasible": bool(lo <= hi),
        })

    result = {
        "role": "pod2-vrana lead: gate-feasibility polytope + invariants of the nine keys",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": THETA7,
            "vartheta_Cbar7": THETA7_COMP,
            "product_vartheta": THETA7 * THETA7_COMP,
        },
        "graph_table": {
            k: {
                "n": n[k],
                "edges": edges[k],
                "alpha": alpha[k],
                "omega": omega[k],
                "chi_bar_f": chi_bar_f[k],
                "theta_closed_form": theta_exact[k],
                "theta_sdp": sdp_theta.get(k),
                "sdp_minus_closed": (sdp_theta[k] - theta_exact[k]) if k in sdp_theta else None,
            }
            for k in KEYS
        },
        "lp_feasible_windows_phi": {
            "gate_plus_poset_kbar_ge": base,
            "gate_plus_poset_kbar_eq": kbar_eq,
        },
        "explicit_gate_feasible_LP_point": {
            "values": witness,
            "checks": witness_checks,
            "all_pass": all(witness_checks.values()),
            "warning": "No graph functional realizes these product values; this only shows the numeric gate is not a spectrality proof.",
        },
        "y_feasibility_grid_at_various_x": grid,
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
