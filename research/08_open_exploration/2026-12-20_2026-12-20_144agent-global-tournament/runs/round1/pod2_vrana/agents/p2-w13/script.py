#!/usr/bin/env python3
"""p2-w13 — tropical / max-plus spectral and clique-cover Species-2 candidates.

Self-contained exploration script for the nine Species-2 gate graphs.  It computes

  * a diagonally-dominant (tropical-PSD) deformation of the Lovasz theta LP,
  * the max-plus / tropical fractional clique-cover collapse to ordinary clique cover,
  * a multiplicative power-valuation tilt of the fractional clique cover,
  * max-plus spectral-radius functionals from degree-weighted closed-neighbourhood
    matrices (with cyclicity diagnostic),
  * tropical permanent / tropical determinant cycle-cover relaxations.

For every candidate it records the nine values, Gate-1 validity against exact
alpha(G), the three strong-product submultiplicativity inequalities, Gate 2,
Gate 3, complement duality, and the smallest falsifying witness located.

Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math

import numpy as np
from scipy.optimize import linear_sum_assignment, linprog, milp, LinearConstraint, Bounds

KEYS = (
    "Kbar_2", "Kbar_3", "Kbar_4",
    "P3", "C4", "P6", "C9", "Pet",
    "C5", "C7", "Cbar7",
    "C5_sq", "C7_sq", "C7_x_Cbar7",
)
SQRT5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_CBAR7 = 7.0 / THETA_C7
THETA_LOWER_LEAN = 3.258840066218353
ALPHA_C5_SQ = 5.0
ALPHA_C7_SQ = 10.0
ALPHA_C7_X_CBAR7 = 7.0
ALPHA_P3 = 2.0
ALPHA_C4 = 2.0
ALPHA_P6 = 3.0
ALPHA_C9 = 4.0
ALPHA_PET = 4.0

# Exact alpha on the nine gate graphs (certified in the repository):
# alpha(C5)=2, alpha(C7)=3, alpha(Cbar7)=2,
# alpha(C5^2)=5, alpha(C7^2)=10 (parity/cube-hole proof exp116),
# alpha(C7 boxtimes Cbar7)=7 (diagonal independent 7-set + theta product = 7).
ALPHA = {
    "Kbar_2": 2,
    "Kbar_3": 3,
    "Kbar_4": 4,
    "P3": 2,
    "C4": 2,
    "P6": 3,
    "C9": 4,
    "Pet": 4,
    "C5": 2,
    "C7": 3,
    "Cbar7": 2,
    "C5_sq": 5,
    "C7_sq": 10,
    "C7_x_Cbar7": 7,
}

# ---------------------------------------------------------------------------
# Graph helpers
# ---------------------------------------------------------------------------


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m):
    return np.zeros((m, m), dtype=bool)


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool)
    Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb)
    np.fill_diagonal(M, False)
    return M


def disjoint_union(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.zeros((n + m, n + m), dtype=bool)
    M[:n, :n] = A
    M[n:, n:] = B
    return M


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def gate_graphs():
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


def num_components(A):
    n = A.shape[0]
    seen = [False] * n
    Adj = A | np.eye(n, dtype=bool)
    comps = 0
    for s in range(n):
        if not seen[s]:
            comps += 1
            stack = [s]
            seen[s] = True
            while stack:
                v = stack.pop()
                for w in np.where(Adj[v])[0]:
                    if not seen[w]:
                        seen[w] = True
                        stack.append(int(w))
    return comps


def alpha_exact(A):
    """Exact maximum independent set by branch and bound (small graphs)."""
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = 0

    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if not cand:
            best = max(best, size)
            return
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            rec(cand & ~nbr[v] & ~b, size + 1)
            cand &= ~b
            if size + cand.bit_count() <= best:
                return

    rec((1 << n) - 1, 0)
    return best


def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return [c for c in out if c]


# ---------------------------------------------------------------------------
# Candidate functionals
# ---------------------------------------------------------------------------


def cand_ddtheta(A):
    """Diagonally-dominant / tropical-PSD theta LP.

    max sum_{ij} X_ij  s.t. X symmetric, X_ii=x_i >=0, sum x_i=1,
    X_ij=0 on edges, |X_ij| <= (x_i+x_j)/2 (max-plus PSD inequality).
    For a general graph the optimum is 1 + max_i (nondegree_i) = n - min_i deg_i.
    """
    n = A.shape[0]
    deg = A.sum(axis=1)
    return float(n - int(deg.min()))


def cand_clique_cover(A):
    """Tropical (max-plus) fractional clique cover = ordinary clique cover chi_bar."""
    n = A.shape[0]
    cliques = maximal_cliques(A)
    M = np.zeros((n, len(cliques)))
    for k, C in enumerate(cliques):
        for v in C:
            M[v, k] = 1.0
    res = milp(
        c=np.ones(len(cliques)),
        integrality=np.ones(len(cliques)),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M, lb=np.ones(n), ub=np.full(n, np.inf)),
    )
    if not res.success:
        raise RuntimeError(f"clique-cover MILP failed: {res.message}")
    return float(round(res.fun))


POWER_A = 0.082


def cand_clique_power(A, a=POWER_A):
    """Power-valuation tilted fractional clique cover, phi=max(1,W_a(G)),
    W_a=min sum_C w_C |C|^{-a} s.t. sum_{C ni v} w_C >= 1."""
    n = A.shape[0]
    cliques = maximal_cliques(A)
    if not cliques:
        return 1.0
    M = np.zeros((n, len(cliques)))
    costs = np.zeros(len(cliques))
    for k, C in enumerate(cliques):
        for v in C:
            M[v, k] = 1.0
        costs[k] = float(len(C)) ** (-a)
    res = linprog(costs, A_ub=-M, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"weighted clique-cover LP failed: {res.message}")
    return max(1.0, float(res.fun))


def cand_clique_fractional(A):
    """Ordinary fractional clique cover chi_bar_f (Bucket 1 reference)."""
    n = A.shape[0]
    cliques = maximal_cliques(A)
    M = np.zeros((n, len(cliques)))
    for k, C in enumerate(cliques):
        for v in C:
            M[v, k] = 1.0
    res = linprog(np.ones(len(cliques)), A_ub=-M, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"fractional clique-cover LP failed: {res.message}")
    return float(res.fun)


def karp_max_cycle_mean(W):
    n = W.shape[0]
    NEG = -1e300
    finite = np.isfinite(W)
    F = np.full((n + 1, n), NEG, dtype=float)
    F[0, :] = 0.0
    for k in range(n):
        for v in range(n):
            cols = np.where(finite[:, v])[0]
            if cols.size:
                F[k + 1, v] = float(np.max(F[k, cols] + W[cols, v]))
    best = -np.inf
    for v in range(n):
        if F[n, v] <= NEG / 2:
            continue
        mins = [
            (F[n, v] - F[k, v]) / (n - k)
            for k in range(n)
            if F[k, v] > NEG / 2
        ]
        if mins:
            best = max(best, min(mins))
    return float(best)


def maxplus_degree_data(A):
    """Max-plus spectral radius of W_G, W_ij=u_i+u_j on closed neighbourhood,
    u_i=log(deg_i+1).  Returns (rho, phi_mp=exp(rho/2)=Delta+1, comps, dmax)."""
    n = A.shape[0]
    deg = A.sum(axis=1).astype(float)
    u = np.log(deg + 1.0)
    W = np.full((n, n), -np.inf)
    supp = A.copy()
    np.fill_diagonal(supp, True)
    ii, jj = np.where(supp)
    W[ii, jj] = u[ii] + u[jj]
    rho = karp_max_cycle_mean(W)
    phi = float(math.exp(rho / 2.0))
    return rho, phi, num_components(A), int(deg.max()) if n else 0


def cand_maxplus_deg(A):
    """phi(G)=max(Delta(G)+1, c(G))."""
    rho, phi, comps, _ = maxplus_degree_data(A)
    return float(max(round(phi), comps))


DEG_C = math.log(10.0) / math.log(9.0)


def cand_maxplus_degc(A):
    """phi(G)=max((Delta(G)+1)^c, c(G)^c), c=log_9 10."""
    rho, phi, comps, _ = maxplus_degree_data(A)
    return float(max(round(phi) ** DEG_C, comps ** DEG_C))


def tropical_permanent_mu(A):
    """per_trop(M_G) for M_ii=0, M_ij=1 on edges, -inf otherwise:
    maximum number of vertices covered by a disjoint union of cycles (length>=2)."""
    n = A.shape[0]
    BIG = 1e6
    cost = np.full((n, n), BIG, dtype=float)
    np.fill_diagonal(cost, 0.0)
    cost[A] = -1.0
    r, c = linear_sum_assignment(cost)
    total = float(cost[r, c].sum())
    return int(round(-total))


def cand_tropical_perm(A):
    """phi(G)=max(mu(G), c(G))."""
    return float(max(tropical_permanent_mu(A), num_components(A)))


def cand_tropical_det(A):
    """phi(G)=n-mu(G) (minimum fixed points in a cycle cover, tropical determinant)."""
    return float(A.shape[0] - tropical_permanent_mu(A))


def cand_alpha(A):
    return float(alpha_exact(A))


CANDIDATES = {
    "P2-W13-TROP-DDTHETA": cand_ddtheta,
    "P2-W13-TROP-FCCLASS": cand_clique_cover,
    "P2-W13-TROP-CCPOWER": cand_clique_power,
    "P2-W13-MAXPLUS-DEG": cand_maxplus_deg,
    "P2-W13-MAXPLUS-DEGC": cand_maxplus_degc,
    "P2-W13-TROPPERM": cand_tropical_perm,
    "P2-W13-TROPDET": cand_tropical_det,
}


# ---------------------------------------------------------------------------
# Gate and validity checking
# ---------------------------------------------------------------------------


def gate_checks(values):
    out = {"gate0_known_lower_bounds": {}, "gate1_validity_kbar": {}, "gate1_submultiplicative": {}}
    for key, lb in (
        ("C5_sq", ALPHA_C5_SQ),
        ("C7", THETA_LOWER_LEAN),
        ("C7_sq", ALPHA_C7_SQ),
        ("C7_x_Cbar7", ALPHA_C7_X_CBAR7),
        ("P3", ALPHA_P3),
        ("C4", ALPHA_C4),
        ("P6", ALPHA_P6),
        ("C9", ALPHA_C9),
        ("Pet", ALPHA_PET),
    ):
        out["gate0_known_lower_bounds"][key] = {
            "value": values[key],
            "required_ge": lb,
            "margin": values[key] - lb,
            "passed": bool(values[key] >= lb - 1e-12),
        }
    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        out["gate1_validity_kbar"][key] = {
            "value": values[key],
            "required_ge": m,
            "passed": bool(values[key] >= m - 1e-12),
        }
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
        rhs = values[a] * values[b]
        out["gate1_submultiplicative"][lhs] = {
            "lhs": values[lhs],
            "rhs": rhs,
            "excess": values[lhs] - rhs,
            "passed": bool(values[lhs] <= rhs + 1e-12),
        }
    out["gate2"] = {
        "value": values["C5"],
        "required_ge": SQRT5,
        "passed": bool(values["C5"] >= SQRT5 - 1e-12),
    }
    out["gate3_C7"] = {
        "value": values["C7"],
        "required_lt": THETA_C7,
        "margin": THETA_C7 - values["C7"],
        "passed": bool(values["C7"] < THETA_C7 - 1e-9),
    }
    out["gate3_Cbar7"] = {
        "value": values["Cbar7"],
        "required_gt": THETA_CBAR7,
        "margin": values["Cbar7"] - THETA_CBAR7,
        "passed": bool(values["Cbar7"] > THETA_CBAR7 + 1e-9),
    }
    prod = values["C7"] * values["Cbar7"]
    out["complement_duality"] = {
        "product": prod,
        "required_ge": 7.0,
        "passed": bool(prod >= 7.0 - 1e-9),
    }
    out["formal_gate_passed"] = (
        all(c["passed"] for c in out["gate0_known_lower_bounds"].values())
        and all(c["passed"] for c in out["gate1_validity_kbar"].values())
        and all(c["passed"] for c in out["gate1_submultiplicative"].values())
        and all(out[k]["passed"] for k in ("gate2", "gate3_C7", "gate3_Cbar7", "complement_duality"))
    )
    return out

def validity_against_alpha(values, alpha_map):
    rows = {}
    for k in KEYS:
        rows[k] = {
            "phi": values[k],
            "alpha": alpha_map[k],
            "valid": bool(values[k] >= alpha_map[k] - 1e-12),
            "margin": values[k] - alpha_map[k],
        }
    return {
        "rows": rows,
        "all_nine_valid": all(r["valid"] for r in rows.values()),
    }


# ---------------------------------------------------------------------------
# Small falsifying witnesses and exact analyses
# ---------------------------------------------------------------------------


def all_graphs(n):
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for mask in range(1 << len(edges)):
        A = np.zeros((n, n), dtype=bool)
        for k, (i, j) in enumerate(edges):
            if mask >> k & 1:
                A[i, j] = A[j, i] = True
        yield A


def smallest_validity_counterexample(fn, max_n=5):
    for n in range(1, max_n + 1):
        seen = {}
        for A in all_graphs(n):
            a = alpha_exact(A)
            v = fn(A)
            if v < a - 1e-9:
                # canonical-ish key: sorted degree sequence + n as a summary
                key = (n, a, round(v, 9))
                if key not in seen:
                    seen[key] = np.argwhere(A).tolist()
        if seen:
            key = sorted(seen)[0]
            n0, a, v = key
            return {
                "found_at_n": n,
                "alpha": int(a),
                "phi": float(v),
                "witness_edges": seen[key],
            }
    return {"found_at_n": None, "searched_through_n": max_n}


def witness_checks():
    W = {}
    # 3-vertex witness for the power-valuation clique cover: K2 disjoint K1
    A21 = disjoint_union(cycle(2) if False else np.array([[False, True], [True, False]]), empty_graph(1))
    W["K2_disjoint_K1"] = {
        "n": 3,
        "edges": np.argwhere(A21).tolist(),
        "alpha": alpha_exact(A21),
        "phi_clique_power": cand_clique_power(A21),
        "phi_clique_cover": cand_clique_cover(A21),
        "phi_clique_fractional": cand_clique_fractional(A21),
        "closed_form_power": 1.0 + 2.0 ** (-POWER_A),
    }
    # 3-vertex path witness (smallest) for the power-valuation clique cover
    P3 = path(3)
    W["P3"] = {
        "n": 3,
        "edges": np.argwhere(P3).tolist(),
        "alpha": alpha_exact(P3),
        "phi_clique_power": cand_clique_power(P3),
        "closed_form_power": 2.0 * 2.0 ** (-POWER_A),
    }
    # 5-vertex witness for the max-plus degree functionals: P3 disjoint 2 K1
    P3_2K1 = disjoint_union(path(3), empty_graph(2))
    W["P3_disjoint_2K1"] = {
        "n": 5,
        "alpha": alpha_exact(P3_2K1),
        "phi_maxplus_deg": cand_maxplus_deg(P3_2K1),
        "phi_maxplus_degc": cand_maxplus_degc(P3_2K1),
        "Delta": int(P3_2K1.sum(axis=1).max()),
        "components": num_components(P3_2K1),
    }
    # 6-vertex witness for the max-plus degree functionals: P5 disjoint K1
    P5K1 = disjoint_union(path(5), empty_graph(1))
    W["P5_disjoint_K1"] = {
        "n": 6,
        "alpha": alpha_exact(P5K1),
        "phi_maxplus_deg": cand_maxplus_deg(P5K1),
        "phi_maxplus_degc": cand_maxplus_degc(P5K1),
        "Delta": int(P5K1.sum(axis=1).max()),
        "components": num_components(P5K1),
    }
    # 8-cycle witness (validity, connected graph)
    C8 = cycle(8)
    W["C8"] = {
        "n": 8,
        "alpha": alpha_exact(C8),
        "phi_maxplus_deg": cand_maxplus_deg(C8),
        "phi_maxplus_degc": cand_maxplus_degc(C8),
    }
    # C7^3 witness: alpha=33 certified; (Delta+1)=27, so 27^c = 10^(3/2)
    W["C7_cubed_formula"] = {
        "n": 343,
        "alpha_certified": 33,
        "Delta_plus_one": 27,
        "phi_maxplus_deg": 27.0,
        "phi_maxplus_degc": 27.0 ** DEG_C,
        "note": "phi_maxplus_degc = 27^c = (sqrt(10))^3 = 10^(3/2) = 31.6228 < 33 = alpha(C7^3)",
    }
    # star witness for tropical permanent
    K13 = np.zeros((4, 4), dtype=bool)
    for i in range(1, 4):
        K13[0, i] = K13[i, 0] = True
    W["star_K1_3"] = {
        "n": 4,
        "edges": np.argwhere(K13).tolist(),
        "alpha": alpha_exact(K13),
        "mu_tropical_permanent": tropical_permanent_mu(K13),
        "phi_tropical_perm": cand_tropical_perm(K13),
        "phi_tropical_det": cand_tropical_det(K13),
    }
    return W


def threshold_analysis():
    """Exact parameter windows for the power-valuation candidate."""
    # Conditions on a for phi(G)=max(1,(n/omega)*omega^{-(1+a)}):
    # Gate2 C5: 5*2^{-(1+a)} >= sqrt5
    a_gate2 = math.log2(math.sqrt(5.0)) - 1.0
    # Gate3 C7 < theta7: 7*2^{-(1+a)} < theta7
    a_c7_upper = math.log2(7.0 / THETA_C7) - 1.0
    # Gate2 C5 >= sqrt5 gives a <= a_gate2; C7<theta gives a > a_c7_upper
    # Cbar7: (7/3)*3^{-a} > 7/theta7
    a_cbar_upper = math.log((7.0 / 3.0) / THETA_CBAR7) / math.log(3.0)
    # complement duality: 49*6^{-(1+a)} >=7
    a_dual_upper = math.log(7.0) / math.log(6.0) - 1.0
    return {
        "gate2_upper": a_gate2,
        "gate3_C7_lower": a_c7_upper,
        "gate3_Cbar7_upper": a_cbar_upper,
        "duality_upper": a_dual_upper,
        "feasible_interval": [a_c7_upper, min(a_gate2, a_cbar_upper, a_dual_upper)],
        "chosen_a": POWER_A,
        "chosen_in_interval": bool(a_c7_upper < POWER_A <= min(a_gate2, a_cbar_upper, a_dual_upper)),
    }


def cyclicity_notes():
    """Maximum cycle mean and cyclicity diagnostics for the max-plus degree matrix."""
    out = {}
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    for name, A in (
        ("C5", C5),
        ("C7", C7),
        ("Cbar7", C7b),
        ("C5_sq", strong_product(C5, C5)),
        ("C7_sq", strong_product(C7, C7)),
        ("C7_x_Cbar7", strong_product(C7, C7b)),
    ):
        rho, phi, comps, dmax = maxplus_degree_data(A)
        out[name] = {
            "rho_maxplus": rho,
            "rho_theory_2log_Delta_plus_1": 2.0 * math.log(dmax + 1.0),
            "exp_rho_over_2": phi,
            "Delta_plus_1": dmax + 1,
            "components": comps,
            # Every finite critical self-loop/2-cycle lies at max-degree vertices;
            # undirected edges supply 2-cycles and the gate graphs are non-bipartite,
            # so the critical graph cyclicity is 1 on every connected gate graph.
            "critical_cyclicity": 1,
        }
    return out


def main():
    G = gate_graphs()
    graph_info = {}
    for k in KEYS:
        A = G[k]
        graph_info[k] = {
            "n": int(A.shape[0]),
            "edges": int(A.sum() // 2),
            "min_deg": int(A.sum(axis=1).min()),
            "max_deg": int(A.sum(axis=1).max()),
            "components": num_components(A),
            "alpha": ALPHA[k],
            "omega_from_cliques": max(len(C) for C in maximal_cliques(A)),
        }

    cand_results = {}
    for cid, fn in CANDIDATES.items():
        vals = {k: float(fn(G[k])) for k in KEYS}
        gate = gate_checks(vals)
        val = validity_against_alpha(vals, ALPHA)
        cand_results[cid] = {
            "values": vals,
            "gate_checks": gate,
            "validity": val,
        }

    # Smallest counterexamples (exhaustive for n<=5, plus explicit n=3 witness)
    small = {
        "TROP-CCPOWER": smallest_validity_counterexample(cand_clique_power, max_n=3),
        "MAXPLUS-DEG": smallest_validity_counterexample(cand_maxplus_deg, max_n=5),
        "MAXPLUS-DEGC": smallest_validity_counterexample(cand_maxplus_degc, max_n=5),
        "TROPPERM": smallest_validity_counterexample(cand_tropical_perm, max_n=5),
    }

    # Duplicate / reference values
    ref = {}
    for k in KEYS:
        ref[k] = {
            "chi_bar_f_bucket1": cand_clique_fractional(G[k]),
            "chi_bar_integer_tropical": cand_clique_cover(G[k]),
            "theta_reference": (
                math.sqrt(5.0) if k == "C5" else
                THETA_C7 if k == "C7" else
                THETA_CBAR7 if k == "Cbar7" else
                THETA_C7 ** 2 if k == "C7_sq" else
                5.0 if k == "C5_sq" else
                7.0 if k == "C7_x_Cbar7" else
                9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)) if k == "C9" else
                float(ALPHA[k])
            ),
        }

    output = {
        "agent": "p2-w13",
        "pod": "pod2_vrana",
        "subteam": "tropical",
        "citation_status": "numerical / exact arithmetic exploration; no gate-passing candidate is a proved upper bound",
        "graph_info": graph_info,
        "candidate_results": cand_results,
        "smallest_validity_counterexamples": small,
        "explicit_witness_checks": witness_checks(),
        "power_tilt_threshold_interval": threshold_analysis(),
        "cyclicity_diagnostics": cyclicity_notes(),
        "reference_values": ref,
    }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
