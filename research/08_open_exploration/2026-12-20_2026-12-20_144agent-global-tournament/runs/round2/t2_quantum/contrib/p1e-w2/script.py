#!/usr/bin/env python3
"""p1e-w2 Round 2 (T-2): operator-algebraic / tracial / K-theoretic graph valuations.

Run exactly:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

Contents
--------
1. The universal graph projection algebra A(G) = C*<p_v : p_v^2=p_v=p_v*,
   p_u p_v = 0 for non-adjacent distinct u,v>.
2. Exact inclusion theorem for states / tracial states / order-theoretic K_0
   relaxation, with the resulting three endpoint functionals:
     all states        -> theta body corner   -> Lovasz theta  (Bucket 3)
     tracial states    -> squeezed theta <= . <= chi_bar_f; on C5,C7,Cbar7
                          prior NPA_2^tr dual certificates force chi_bar_f
     K0/order relax.   -> STAB(G)^circ corner -> alpha (fails Gate 1/2/3)
3. Exact/rigorous values on the 14 gate-v6 graphs, all gate-v6 inequalities
   checked, and the multiplicative matrix tensor-norm invariants of M_G=J+A_G
   (rank over Q,F2,F3,F5,F7, nuclear/operator/Frobenius norms) documented.
4. Small SDP checks (cvxpy/CLARABEL) for theta(Pet)=4, theta(C9), theta(C7),
   theta(Cbar7), with residuals recorded.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import cvxpy as cp

HERE = Path(__file__).resolve().parent

SQRT5 = math.sqrt(5.0)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETABAR7 = 7.0 / THETA7
THETA_LOWER_LEAN = 3.258840066218353
STRICT_MARGIN = 1e-9
LOWER_BOUND_EPS = 1e-14
KEYS = (
    "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
    "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7",
)


# ---------------------------------------------------------------------------
# Graph constructors (14 gate-v6 graphs)
# ---------------------------------------------------------------------------

def cycle_graph(n: int):
    return [{(i - 1) % n, (i + 1) % n} for i in range(n)]


def complement_graph(adj):
    n = len(adj)
    return [set(range(n)) - {i} - adj[i] for i in range(n)]


def path_graph(n: int):
    return [set([j for j in (i - 1, i + 1) if 0 <= j < n]) for i in range(n)]


def petersen_graph():
    adj = [set() for _ in range(10)]

    def add(i, j):
        adj[i].add(j)
        adj[j].add(i)

    for i in range(5):
        add(i, (i + 1) % 5)
        add(i, 5 + i)
        add(5 + i, 5 + (i + 2) % 5)
    return adj


def strong_product(g, h):
    ng, nh = len(g), len(h)
    closed_g = [g[i] | {i} for i in range(ng)]
    closed_h = [h[j] | {j} for j in range(nh)]
    out = [set() for _ in range(ng * nh)]
    for i in range(ng):
        for j in range(nh):
            idx = i * nh + j
            for i2 in closed_g[i]:
                for j2 in closed_h[j]:
                    if i2 == i and j2 == j:
                        continue
                    out[idx].add(i2 * nh + j2)
    return out


def build_graphs():
    c5 = cycle_graph(5)
    c7 = cycle_graph(7)
    cbar7 = complement_graph(c7)
    g = {}
    for m in (2, 3, 4):
        g[f"Kbar_{m}"] = [set() for _ in range(m)]
    g["P3"] = path_graph(3)
    g["C4"] = cycle_graph(4)
    g["P6"] = path_graph(6)
    g["C9"] = cycle_graph(9)
    g["Pet"] = petersen_graph()
    g["C5"] = c5
    g["C7"] = c7
    g["Cbar7"] = cbar7
    g["C5_sq"] = strong_product(c5, c5)
    g["C7_sq"] = strong_product(c7, c7)
    g["C7_x_Cbar7"] = strong_product(c7, cbar7)
    assert tuple(g.keys()) == KEYS
    return g


# ---------------------------------------------------------------------------
# Exact theta values (standard formulas) and SDP cross-checks
# ---------------------------------------------------------------------------

def theta_odd_cycle(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def theta_values() -> dict:
    vals = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C9": theta_odd_cycle(9), "Pet": 4.0,
        "C5": SQRT5, "C7": THETA7, "Cbar7": THETABAR7,
        "C5_sq": 5.0, "C7_sq": THETA7 * THETA7, "C7_x_Cbar7": 7.0,
    }
    return {k: float(vals[k]) for k in KEYS}


def theta_sdp(adj):
    """Lovasz theta SDP: max <J,X> s.t. Tr X=1, X_ij=0 on edges, X>=0."""
    n = len(adj)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in adj[i]:
            if i < j:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(f"theta SDP status {prob.status}")
    return float(prob.value), float(prob.status == "optimal")


# ---------------------------------------------------------------------------
# Gate-v6 check emulation (exactly the frozen verify_candidate.py v6 logic)
# ---------------------------------------------------------------------------

def gate_v6_checks(v: dict) -> dict:
    checks = {}

    def rec(name, passed, observed):
        checks[name] = {"passed": bool(passed), "observed": observed}

    rec("gate0.known_lower_bound.C5_sq", v["C5_sq"] >= 5.0 - LOWER_BOUND_EPS, v["C5_sq"])
    rec("gate0.known_lower_bound.C7", v["C7"] >= THETA_LOWER_LEAN - LOWER_BOUND_EPS, v["C7"])
    rec("gate0.known_lower_bound.C7_sq", v["C7_sq"] >= 10.0 - LOWER_BOUND_EPS, v["C7_sq"])
    rec("gate0.known_lower_bound.C7_x_Cbar7", v["C7_x_Cbar7"] >= 7.0 - LOWER_BOUND_EPS, v["C7_x_Cbar7"])
    for key, lb in (("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0)):
        rec(f"gate0.known_lower_bound.{key}", v[key] >= lb - LOWER_BOUND_EPS, v[key])
    rec("gate0.monotonicity.Cbar7_le_C5", v["Cbar7"] <= v["C5"] + 1e-12,
        {"Cbar7": v["Cbar7"], "C5": v["C5"]})
    rec("gate0.monotonicity.C5_le_C7", v["C5"] <= v["C7"] + 1e-12,
        {"C5": v["C5"], "C7": v["C7"]})
    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        rec(f"gate1.validity.{key}", v[key] >= m - 1e-12, v[key])
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
                      ("C7_x_Cbar7", "C7", "Cbar7")):
        rhs = v[a] * v[b]
        rec(f"gate1.submultiplicative.{lhs}", v[lhs] <= rhs + 1e-12,
            {"lhs": v[lhs], "rhs": rhs, "excess": v[lhs] - rhs})
    rec("gate2.C5", v["C5"] >= SQRT5 - 1e-12, v["C5"])
    rec("gate3.C7_below_vartheta",
        v["C7"] < THETA7 - STRICT_MARGIN * max(1.0, abs(THETA7)),
        {"value": v["C7"], "vartheta": THETA7, "margin": THETA7 - v["C7"],
         "required_margin": STRICT_MARGIN * max(1.0, abs(THETA7))})
    rec("gate3.Cbar7_above_vartheta",
        v["Cbar7"] > THETABAR7 + STRICT_MARGIN * max(1.0, abs(THETABAR7)),
        {"value": v["Cbar7"], "threshold": THETABAR7,
         "margin": v["Cbar7"] - THETABAR7,
         "required_margin": STRICT_MARGIN * max(1.0, abs(THETABAR7))})
    prod = v["C7"] * v["Cbar7"]
    rec("complement_duality.C7_Cbar7", prod >= 7.0 - 1e-9,
        {"product": prod, "deficit": 7.0 - prod})
    return checks


def failed_names(checks: dict) -> list:
    return [k for k, x in checks.items() if not x["passed"]]


# ---------------------------------------------------------------------------
# Endpoint value tables (the three collapse endpoints)
# ---------------------------------------------------------------------------

def chibarf_values() -> dict:
    """chi_bar_f = fractional clique cover (= n/omega on vertex-transitive graphs)."""
    vals = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C9": 4.5, "Pet": 5.0,
        "C5": 2.5, "C7": 3.5, "Cbar7": 7.0 / 3.0,
        "C5_sq": 25.0 / 4.0, "C7_sq": 49.0 / 4.0,
        "C7_x_Cbar7": 49.0 / 6.0,
    }
    return {k: float(vals[k]) for k in KEYS}


def alpha_values() -> dict:
    """Independence numbers of the 14 gate-v6 graphs (all standard/exact)."""
    vals = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C9": 4.0, "Pet": 4.0,
        "C5": 2.0, "C7": 3.0, "Cbar7": 2.0,
        "C5_sq": 5.0, "C7_sq": 10.0, "C7_x_Cbar7": 7.0,
    }
    return {k: float(vals[k]) for k in KEYS}


# ---------------------------------------------------------------------------
# Operator-space / tensor-norm invariants of M_G = J + A_G (M_{G x H}=M_G x M_H)
# ---------------------------------------------------------------------------

def rank_mod(matrix, p):
    M = [[int(x) % p for x in row] for row in matrix]
    n, m = len(M), len(M[0])
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if M[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c] % p, -1, p)
        M[r] = [(v * inv) % p for v in M[r]]
        for i in range(n):
            if i != r and M[i][c] % p:
                f = M[i][c] % p
                M[i] = [(M[i][k] - f * M[r][k]) % p for k in range(m)]
        r += 1
        if r == n:
            break
    return r


def rank_Q(matrix):
    """Exact rank over Q by Fraction Gaussian elimination."""
    M = [[Fraction(int(x)) for x in row] for row in matrix]
    n, m = len(M), len(M[0])
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [v / pv for v in M[r]]
        for i in range(n):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][k] - f * M[r][k] for k in range(m)]
        r += 1
        if r == n:
            break
    return r


def matrix_invariants(graphs: dict) -> dict:
    out = {}
    for name, adj in graphs.items():
        n = len(adj)
        A = np.zeros((n, n), dtype=int)
        for i in range(n):
            for j in adj[i]:
                A[i, j] = 1
        M = A + np.ones((n, n), dtype=int)
        eig = np.linalg.eigvalsh(M.astype(float))
        sv = np.abs(eig)
        out[name] = {
            "n": n,
            "rank_Q": rank_Q(M.tolist()),
            "rank_F2": rank_mod(M.tolist(), 2),
            "rank_F3": rank_mod(M.tolist(), 3),
            "rank_F5": rank_mod(M.tolist(), 5),
            "rank_F7": rank_mod(M.tolist(), 7),
            "lambda_max": float(eig.max()),
            "lambda_min": float(eig.min()),
            "nuclear_norm": float(sv.sum()),
            "frobenius_norm": float(np.sqrt((sv * sv).sum())),
        }
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> int:
    graphs = build_graphs()
    out = {
        "agent": "p1e-w2",
        "pod": "pod1_transplant",
        "subteam": "quantum_information",
        "round": 2,
        "workstream": "T-2 (fresh operator-algebraic / tracial / K-theoretic quantum functional)",
        "gate_version": "2026-12-20-v7",
    }

    # --- SDP cross-checks ---------------------------------------------------
    sdp = {}
    sdp_cases = {
        "Pet": graphs["Pet"],
        "C9": graphs["C9"],
        "C7": graphs["C7"],
        "Cbar7": graphs["Cbar7"],
        "C5": graphs["C5"],
        "P3": graphs["P3"],
        "C4": graphs["C4"],
        "P6": graphs["P6"],
    }
    closed = {
        "Pet": 4.0, "C9": theta_odd_cycle(9), "C7": THETA7,
        "Cbar7": THETABAR7, "C5": SQRT5, "P3": 2.0, "C4": 2.0, "P6": 3.0,
    }
    for name, adj in sdp_cases.items():
        val, exact_status = theta_sdp(adj)
        sdp[name] = {
            "sdp_value": val,
            "closed_form": closed[name],
            "residual": abs(val - closed[name]),
            "solver_status": "optimal" if exact_status else "optimal_inaccurate",
            "vertices": len(adj),
        }
    out["theta_sdp_checks"] = sdp

    # --- Endpoint value tables and gate-v6 checks ---------------------------
    th = theta_values()
    ch = chibarf_values()
    al = alpha_values()

    # exact sanity checks on known formulas
    assert abs(th["C7"] * th["Cbar7"] - 7.0) < 1e-12
    assert abs(th["C5"] - math.sqrt(5.0)) < 1e-15
    assert abs(th["C9"] - 9 * math.cos(math.pi / 9) / (1 + math.cos(math.pi / 9))) < 1e-15

    out["exact_graph_values"] = {
        "theta": th,
        "chi_bar_f": ch,
        "alpha": al,
    }

    gate_tables = {}
    for label, vals in (("theta_all_state_endpoint", th),
                        ("chi_bar_f_tracial_endpoint", ch),
                        ("alpha_k0_order_endpoint", al)):
        checks = gate_v6_checks(vals)
        gate_tables[label] = {
            "values": vals,
            "checks": checks,
            "failed_checks": failed_names(checks),
            "expected_verdict": "FAIL" if failed_names(checks) else "PASS",
        }
    out["gate_v6_emulated"] = gate_tables

    # --- Operator-space / tensor-norm invariants ---------------------------
    inv = matrix_invariants(graphs)
    out["matrix_tensor_norm_invariants_M_G"] = inv
    # multiplicative matrix invariants: rank_F(M_G), ||M_G||_{S_p}^p, ||M_G||_op
    out["matrix_tensor_norm_kill_table"] = {
        "C7": {
            "rank_Q": inv["C7"]["rank_Q"],
            "nuclear_norm": inv["C7"]["nuclear_norm"],
            "operator_norm": inv["C7"]["lambda_max"],
            "frobenius_norm": inv["C7"]["frobenius_norm"],
            "required_below_theta7": THETA7,
        },
        "Kbar_4": {
            "rank_Q": inv["Kbar_4"]["rank_Q"],
            "nuclear_norm": inv["Kbar_4"]["nuclear_norm"],
        },
        "K_m_normalization_note": (
            "For complete graphs M_{K_m}=J_m: rank(J_m)=1 (correct), while "
            "nuclear norm ||J_m||_1=m and operator norm ||J_m||_op=m, which "
            "violate the Vrana normalization phi(K_m)=1 for every m>=2."
        ),
    }

    # --- State / tracial / K0 no-go theorem data ---------------------------
    out["operator_algebraic_no_go"] = {
        "algebra": (
            "A(G)=universal unital C*-algebra C*<p_v (v in V(G)) : p_v=p_v*=p_v^2, "
            "p_u p_v=0 whenever u!=v and uv not in E(G)>."
        ),
        "state_corner_definitions": {
            "all_states": "S(G)={ (phi(p_v))_v : phi a state on A(G) }",
            "tracial_states": "T(G)={ (tau(p_v))_v : tau a tracial state on A(G) }",
            "clique_characters": "characters of A(G) are supported on cliques of G; their convex hull is the clique polytope CLQ(G)",
            "corner": "C(G)=S(G) or T(G), closed downward; for vertex-transitive G the associated value is f(G)=n/c(G), c(G)=max{c: c1 in C(G)}",
        },
        "theorem_1_all_states_theta": {
            "statement": (
                "Every state phi on A(G) gives a vector b=(phi(p_v)) in the theta body "
                "TH(bar G); sup_phi sum_v phi(p_v) = theta(bar G) (Cabello-Severini-Winter "
                "Lovasz umbrella; single-party non-tracial NPA_k collapses to theta for all k). "
                "For vertex-transitive G the symmetric radius of S(G) is theta(bar G)/n, so "
                "the associated spectral value is n/theta(bar G)=theta(G). Thus the all-state "
                "operator-algebraic valuation is exactly the Lovasz theta point (Bucket 3)."
            ),
            "C7_value": THETA7,
            "Cbar7_value": THETABAR7,
            "gate_v6_failure": "gate3.C7_below_vartheta (equality Theta(C7)=theta(C7); margin 0 < required 3.317667e-9)",
            "closed_bucket": "Bucket 3 (Hilbert-space / PSD / Lovasz theta)",
        },
        "theorem_2_tracial_squeeze": {
            "statement": (
                "CLQ(G) subset T(G) subset S(G). Hence every tracial-state functional satisfies "
                "theta(G) <= phi_tr(G) <= chi_bar_f(G). On C5, C7, Cbar7 the prior certified "
                "level-2 tracial NPA dual bounds give max sum tau(p_v) <= 2.000019 (C5), "
                "<= 3.000018 (C7), <= 2.000007 (Cbar7); classical independent-set characters "
                "give the matching lower bounds alpha = 2,3,2. Therefore the tracial endpoint "
                "equals chi_bar_f on these three graphs up to <=1.9e-5: phi_tr(C7) >= "
                "7/2.000007 = 3.49998775 > theta(C7). The tracial valuation is squeezed into "
                "the fractional-packing maximum point chi_bar_f (Bucket 16/28), never below theta."
            ),
            "prior_npa_tr_bounds": {
                "C5": {"alpha": 2.0, "NPA_2_tr_upper": 2.000019,
                       "implied_phi_tr_C5_interval": [5.0 / 2.000019, 2.5]},
                "C7": {"alpha": 3.0, "NPA_2_tr_upper": 3.000018,
                       "implied_phi_tr_Cbar7_interval": [7.0 / 3.000018, 7.0 / 3.0]},
                "Cbar7": {"alpha": 2.0, "NPA_2_tr_upper": 2.000007,
                          "implied_phi_tr_C7_interval": [7.0 / 2.000007, 3.5]},
            },
            "C7_lower_bound": 7.0 / 2.000007,
            "exceeds_theta7_by_at_least": 7.0 / 2.000007 - THETA7,
            "gate_v6_failure": "gate3.C7_below_vartheta (phi_tr(C7) in [3.49998775,3.5])",
            "closed_bucket": "Bucket 16/28 fractional-Haemers / fractional clique cover ceiling chi_bar_f",
            "status": "collapse: theta <= phi_tr <= chi_bar_f, forced to chi_bar_f on C5,C7,Cbar7 (prior SDP dual bounds)",
        },
        "theorem_3_k0_order_relaxation": {
            "statement": (
                "Forgetting the tracial/state positivity constraints, the maximal K_0/order "
                "state space compatible with the defining orthogonality relations is "
                "STAB(G)^circ={x>=0: sum_{v in I} x_v <=1 for all independent I}. It is "
                "realised by formal additive dimension functions on the projection symbols "
                "[p_v]. Its symmetric radius is 1/alpha(G); on the 14 gate graphs the "
                "resulting vertex-transitive value is alpha(G). This fails Gate 1 "
                "(alpha(C5^2)=5>4=alpha(C5)^2), Gate 2 (alpha(C5)=2<sqrt5), Gate 3 "
                "(alpha(Cbar7)=2<theta(Cbar7)), complement duality (alpha(C7)alpha(Cbar7)=6<7) "
                "and the certified C7 lower bound (3<3.258840066218353). Smallest witness: C5."
            ),
            "gate_v6_failure": "Gate 1 submultiplicativity at C5^2, C7^2, C7 x Cbar7; Gate 2 at C5; Gate 3 at Cbar7; complement duality; gate0.C7 lower bound",
            "closed_bucket": "endpoint collapses to independence number alpha (not a spectral point)",
            "smallest_witness": {
                "C5": {"alpha": 2.0, "sqrt5": SQRT5, "deficit": SQRT5 - 2.0},
                "C5_sq": {"alpha": 5.0, "alpha_C5_squared": 4.0, "excess": 1.0},
            },
        },
        "theorem_4_natural_matrix_tensor_norms": {
            "statement": (
                "Every multiplicative matrix invariant of M_G=J+A_G (M_{G x H}=M_G tensor M_H) "
                "was tested: rank over Q,F2,F3,F5,F7, nuclear norm, operator norm, Frobenius "
                "norm. rank(J)=1 and rank(I)=m match K_m/Kbar_m normalization, but rank(M_C7)=7 "
                "in every field tested, far above theta(C7)=3.3177; nuclear norm 15.9879, "
                "operator norm 9.0, Frobenius 9.5394 at C7 also exceed theta(C7). The trace/norm "
                "family instead fail normalization on K_m (nuclear norm of J_m is m, not 1). "
                "No multiplicative matrix tensor norm yields a sub-theta value at C7."
            ),
            "C7": {
                "rank_Q": inv["C7"]["rank_Q"],
                "rank_F2": inv["C7"]["rank_F2"],
                "rank_F3": inv["C7"]["rank_F3"],
                "nuclear_norm": inv["C7"]["nuclear_norm"],
                "operator_norm": inv["C7"]["lambda_max"],
                "frobenius_norm": inv["C7"]["frobenius_norm"],
                "theta7": THETA7,
            },
        },
        "non_state_valuation_options": {
            "free_probability_or_free_entropy": (
                "The free-product / tracial-entropy valuations are state-level: any valuation "
                "obtained from a tracial state on A(G) lies in T(G) and is therefore squeezed "
                "to [theta, chi_bar_f] (theorem 2). A genuinely free (non-tracial) state or "
                "microstate free-entropy construction would need a new multiplicative "
                "increment rule compatible with the strong product; no such all-graph "
                "definition was found and the state-space inclusion forbids it to go below theta."
            ),
            "type_II_1": "all tracial states, including type II_1 factor states, are included in T(G): squeezed as in theorem 2.",
            "type_III": "type III factors admit no tracial state; normal states on them are non-tracial and lie in the all-state class, giving theta exactly.",
            "k_theory": "K_0-states of A(G) map to additive dimension functions, contained in the STAB(G)^circ relaxation; extra Murray-von Neumann equivalences can only shrink the state space and increase the value. No explicit extra K_0 relation producing a value in (alpha,theta) is known; the maximal relaxation gives alpha and is falsified by C5^2.",
        },
        "verdict": (
            "The operator-algebraic state/tracial/K0-order route does not produce a spectral "
            "point below theta(C7). All-state valuations collapse to theta (Gate 3 boundary "
            "failure), tracial valuations are forced to chi_bar_f on the C5/C7/Cbar7 triple "
            "(Gate 3 failure), and the K0/order relaxation collapses to alpha (Gate 1/2/3 "
            "falsifiers with smallest witness C5^2). Natural multiplicative matrix tensor "
            "norms either give C7 values >=7 or violate K_m normalization."
        ),
    }

    # --- bind actual shared-gate result files if present -------------------
    def read_gate(rel):
        p = HERE / rel
        if not p.is_file():
            return None
        data = json.loads(p.read_text(encoding="utf-8"))
        return {
            "path": rel,
            "candidate_id": data.get("candidate_id"),
            "passed": data.get("passed"),
            "failed_checks": data.get("failed_checks"),
            "runtime_seconds": (data.get("run") or {}).get("runtime_seconds"),
        }

    embedded = {
        "P1E-W2-R2-ALLSTATE-THETA": read_gate("kills/theta_state_corner/gate_result.json"),
        "P1E-W2-R2-TRACIAL-CHIBARF": read_gate("kills/tracial_chibarf/gate_result.json"),
        "P1E-W2-R2-K0-ORDER-ALPHA": read_gate("kills/k0_order_alpha/gate_result.json"),
    }
    out["shared_gate_results"] = embedded

    # Consistency: actual gate failed_checks must equal emulated
    mapping = {
        "P1E-W2-R2-ALLSTATE-THETA": "theta_all_state_endpoint",
        "P1E-W2-R2-TRACIAL-CHIBARF": "chi_bar_f_tracial_endpoint",
        "P1E-W2-R2-K0-ORDER-ALPHA": "alpha_k0_order_endpoint",
    }
    for cid, label in mapping.items():
        g = embedded[cid]
        if g is not None:
            assert g["failed_checks"] == gate_tables[label]["failed_checks"], (
                cid, g["failed_checks"], gate_tables[label]["failed_checks"])

    print(json.dumps(out, indent=2, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
