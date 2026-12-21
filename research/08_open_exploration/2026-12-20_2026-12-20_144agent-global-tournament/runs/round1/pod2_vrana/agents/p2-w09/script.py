#!/usr/bin/env python3
"""p2-w09 — coboundary_twist: asymmetric skew-splitting / coboundary perturbations
of the Lovasz point F_theta on Vrana's axioms P1-P4.

Self-contained deterministic computation.  Output is a single JSON object on stdout.
Run with:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import itertools

import numpy as np
from scipy.optimize import linprog


# ---------------------------------------------------------------------------
# Basic graph utilities
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.zeros((n + m, n + m), dtype=bool)
    M[:n, :n] = A
    M[n:, n:] = B
    return M


def petersen() -> np.ndarray:
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[(i + 2) % 5 + 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def alpha_exact(A: np.ndarray) -> int:
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = 0

    def rec(cand: int, size: int) -> None:
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if not cand:
            best = max(best, size)
            return
        c = cand
        while c:
            b = c & -c
            v = b.bit_length() - 1
            rec(cand & ~nbr[v] & ~b, size + 1)
            cand &= ~b
            c &= ~b
            if size + cand.bit_count() <= best:
                return

    rec((1 << n) - 1, 0)
    return best


def omega_exact(A: np.ndarray) -> int:
    return alpha_exact(complement(A))


def H2(P) -> float:
    """Shannon entropy in bits."""
    s = 0.0
    for p in P:
        if p > 0.0:
            s -= p * math.log2(p)
    return s


def h2(p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


# ---------------------------------------------------------------------------
# Exact / known Lovasz theta values on the needed graphs
# ---------------------------------------------------------------------------
def theta_cycle(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


SQRT5 = math.sqrt(5.0)
THETA5 = SQRT5
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_B7 = 7.0 / THETA7
THETA9 = theta_cycle(9)
THETA_B9 = 9.0 / THETA9
LOG2_THETA5 = math.log2(THETA5)
LOG2_THETA7 = math.log2(THETA7)
LOG2_THETA_B7 = math.log2(THETA_B7)
LOG2_THETA9 = math.log2(THETA9)
LOG2_3 = math.log2(3.0)
LOG2_2 = 1.0

GATE_NAMES = [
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
]

STRICT_MARGIN = 1e-9
THETA_LOWER_LEAN = 3.258840066218353
GATE0_ALPHA = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "P3": 2.0,
    "C4": 2.0,
    "P6": 3.0,
    "C9": 4.0,
    "Pet": 4.0,
}


def minimal_poset() -> dict[str, np.ndarray]:
    C7 = cycle(7)
    return {
        "K2": np.array([[False, True], [True, False]]),
        "Kbar2": np.zeros((2, 2), dtype=bool),
        "P6": path(6),
        "Pbar6": complement(path(6)),
        "C5": cycle(5),
        "C7": C7,
        "Cbar7": complement(C7),
        "C9": cycle(9),
        "Cbar9": complement(cycle(9)),
        "Pet": petersen(),
        "Petbar": complement(petersen()),
    }


def gate_graphs() -> dict[str, np.ndarray]:
    C5 = cycle(5)
    C7 = cycle(7)
    Cb7 = complement(C7)
    return {
        "Kbar_2": np.zeros((2, 2), dtype=bool),
        "Kbar_3": np.zeros((3, 3), dtype=bool),
        "Kbar_4": np.zeros((4, 4), dtype=bool),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C9": cycle(9),
        "Pet": petersen(),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cb7,
        "C5_sq": strong(C5, C5),
        "C7_sq": strong(C7, C7),
        "C7_x_Cbar7": strong(C7, Cb7),
    }


def theta_table() -> dict[str, float]:
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": THETA9,
        "Pet": 4.0,
        "C5": THETA5,
        "C7": THETA7,
        "Cbar7": THETA_B7,
        "C5_sq": 5.0,
        "C7_sq": THETA7 * THETA7,
        "C7_x_Cbar7": 7.0,
    }


def log2_theta_table() -> dict[str, float]:
    return {k: math.log2(v) for k, v in theta_table().items()}


# ---------------------------------------------------------------------------
# Co-homomorphism witnesses (explicit maps, verified below).  A pair H <= G
# in Vrana's co-order means a graph homomorphism phi: bar(H) -> bar(G).
# ---------------------------------------------------------------------------
COHOM_MAPS = {
    "C5<=P6": [2, 5, 5, 0, 0],
    "Cbar7<=P6": [4, 2, 0, 5, 0, 5, 1],
    "C7<=C5sq": [17, 14, 15, 20, 0, 6, 3],
    "C9<=C5sq": [10, 10, 18, 17, 21, 0, 4, 3, 7],
    "Pet<=C5sq": [20, 0, 11, 11, 19, 2, 9, 22, 8, 18],
    "C5<=C7": [2, 5, 5, 0, 0],
    "Cbar7<=C5": [4, 1, 4, 2, 0, 3, 1],
}


# ---------------------------------------------------------------------------
# Perturbation families
# ---------------------------------------------------------------------------
def family_graph_only_c_values() -> dict[str, float]:
    """c(G) = log2(omega(G)/alpha(G)) * 1_{theta(G) > alpha(G)} on the gate graphs.

    The indicator theta(G)>alpha(G) vanishes on every perfect graph (where
    theta=alpha), so all perfect graphs (Kbar_m, P3, C4, P6, K_m, ...) get c=0.
    It is nonzero only on C7, Cbar7, C7_sq, C9 here (C5 has omega=alpha=2,
    C5_sq, C7_x_Cbar7 and Pet have theta=alpha).
    """
    G = gate_graphs()
    th = theta_table()
    vals = {}
    for k, A in G.items():
        a = alpha_exact(A)
        w = omega_exact(A)
        vals[k] = math.log2(w / a) if th[k] > a + 1e-12 else 0.0
    return vals


def family_graph_only_values(t: float, cvals: dict[str, float]) -> dict[str, float]:
    th = theta_table()
    return {k: th[k] * (2.0 ** (t * cvals[k])) for k in GATE_NAMES}


def family_reflection_Ft_values(t: float) -> dict[str, float]:
    """F_t = (1-t) F_theta(G) + t F_theta(bar G): graph values theta(G)^(1-t) theta(bar G)^t."""
    th = theta_table()
    thbar = {
        "Kbar_2": 1.0,
        "Kbar_3": 1.0,
        "Kbar_4": 1.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 2.0,
        "C9": THETA_B9,
        "Pet": 2.5,
        "C5": theta_table()["C5"],
        "C7": THETA_B7,
        "Cbar7": THETA7,
        "C5_sq": 5.0,
        "C7_sq": THETA_B7 * THETA_B7,
        "C7_x_Cbar7": 7.0,
    }
    vals = {k: (th[k] ** (1.0 - t)) * (thbar[k] ** t) for k in GATE_NAMES}
    # P3 is not vertex-transitive: the weighted maximum is attained as p_middle -> 0,
    # where F_theta(P3,P)->1 and F_theta(bar P3,P)->0, so f_t(P3)=2^(1-t).
    vals["P3"] = 2.0 ** (1.0 - t)
    return vals


def max_perfect_theta_plus_linear(A: np.ndarray, b: list[float], t: float) -> float:
    """max_P 2^(F_theta(G,P)+t<P,b>) for a perfect graph G.

    F_theta(G,P)=H_{STAB(bar G)}(P) (perfect graphs strongly split), so by
    duality max_P [H_C(P)+t<P,b>] = min_{a in C} max_i[-log2 a_i + t b_i].
    For fixed s the condition a_i >= 2^(t b_i - s), a in C is an LP; bisect s.
    C = STAB(bar G) is described by the maximal independent sets of G.
    """
    n = A.shape[0]
    # maximal independent sets of G
    max_inds = []
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            if any(A[i, j] for i, j in itertools.combinations(S, 2)):
                continue
            if any(
                not any(A[v, u] for u in S)
                for v in range(n)
                if v not in S
            ):
                continue
            max_inds.append(S)
    M = np.zeros((len(max_inds), n))
    for r, S in enumerate(max_inds):
        for i in S:
            M[r, i] = 1.0

    def feasible(s: float) -> bool:
        lower = [2.0 ** (t * b[i] - s) for i in range(n)]
        res = linprog(
            np.zeros(n),
            A_ub=M,
            b_ub=np.ones(len(max_inds)),
            bounds=[(lower[i], None) for i in range(n)],
            method="highs",
        )
        return bool(res.success)

    lo = t * min(b) - 1.0
    hi = math.log2(n) + t * max(b) + 1.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if feasible(mid):
            hi = mid
        else:
            lo = mid
    return 2.0 ** hi


def family_degree_potential_values(t: float) -> dict[str, float]:
    """F = F_theta + t <P, a_G>, a_G(v) = log2(deg_G(v)+1); on vertex-transitive
    graphs a_G is constant and f(G) = theta(G) * (deg(G)+1)^t."""
    deg = {
        "Kbar_2": 0,
        "Kbar_3": 0,
        "Kbar_4": 0,
        "C9": 2,
        "Pet": 3,
        "C5": 2,
        "C7": 2,
        "Cbar7": 4,
        "C5_sq": 8,
        "C7_sq": 8,
        "C7_x_Cbar7": 14,
    }
    th = theta_table()
    vals = {
        k: th[k] * ((deg[k] + 1.0) ** t)
        for k in GATE_NAMES
        if k not in ("P3", "C4", "P6")
    }
    # P3: a=(1, log2 3, 1); analytic max at P=(1/2,0,1/2): value 1+t.
    vals["P3"] = 2.0 ** (1.0 + t)
    # C4 (vertex-transitive, degree 2): 2*3^t.
    vals["C4"] = 2.0 * (3.0 ** t)
    # P6 (perfect, non-vertex-transitive): computed by LP bisection.
    vals["P6"] = max_perfect_theta_plus_linear(
        path(6), [1.0, math.log2(3.0), math.log2(3.0), math.log2(3.0), math.log2(3.0), 1.0], t
    )
    return vals


def gate_checks(vals: dict[str, float]) -> dict:
    """Exactly the Species-2 inequalities of checks/verify_candidate.py (gate v5, 14 keys)."""
    checks = {}

    def chk(cid, ok, obs, req):
        checks[cid] = {"passed": bool(ok), "observed": obs, "required": req}

    gate0 = {
        "C5_sq": 5.0,
        "C7": THETA_LOWER_LEAN,
        "C7_sq": 10.0,
        "C7_x_Cbar7": 7.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": 4.0,
        "Pet": 4.0,
    }
    for k, lb in gate0.items():
        chk(
            f"gate0.known_lower_bound.{k}",
            vals[k] >= lb - 1e-12,
            vals[k],
            f">= {lb}",
        )
    for m in (2, 3, 4):
        k = f"Kbar_{m}"
        chk(f"gate1.validity.{k}", vals[k] >= m - 1e-12, vals[k], f">= {m}")
    for lhs, a, b in (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ):
        rhs = vals[a] * vals[b]
        chk(
            f"gate1.submultiplicative.{lhs}",
            vals[lhs] <= rhs + 1e-12,
            {"lhs": vals[lhs], "rhs": rhs, "excess": vals[lhs] - rhs},
            f"{lhs} <= {a}*{b}",
        )
    chk("gate2.C5", vals["C5"] >= SQRT5 - 1e-12, vals["C5"], f">= sqrt(5) = {SQRT5!r}")
    chk(
        "gate3.C7_below_vartheta",
        vals["C7"] < THETA7 - STRICT_MARGIN,
        {
            "value": vals["C7"],
            "vartheta": THETA7,
            "margin": THETA7 - vals["C7"],
            "required_margin": STRICT_MARGIN,
        },
        f"< vartheta(C7) - {STRICT_MARGIN:g}",
    )
    chk(
        "gate3.Cbar7_above_vartheta",
        vals["Cbar7"] > THETA_B7 + STRICT_MARGIN,
        {
            "value": vals["Cbar7"],
            "threshold": THETA_B7,
            "margin": vals["Cbar7"] - THETA_B7,
            "required_margin": STRICT_MARGIN,
        },
        f"> vartheta(Cbar7) + {STRICT_MARGIN:g}",
    )
    prod = vals["C7"] * vals["Cbar7"]
    chk(
        "complement_duality.C7_Cbar7",
        prod >= 7.0 - 1e-9,
        {"product": prod, "deficit": 7.0 - prod},
        ">= 7",
    )
    return {"passed": all(c["passed"] for c in checks.values()), "checks": checks}


def verify_cohom_maps() -> dict:
    G = {
        "C5": cycle(5),
        "C7": cycle(7),
        "Cbar7": complement(cycle(7)),
        "C9": cycle(9),
        "Pet": petersen(),
        "P6": path(6),
        "C5sq": strong(cycle(5), cycle(5)),
    }
    out = {}
    for key, mp in COHOM_MAPS.items():
        H, Gn = key.split("<=")
        S = complement(G[H])
        T = complement(G[Gn])
        ok = S.shape[0] == len(mp) and all(
            (not S[u, v]) or T[mp[u], mp[v]]
            for u in range(S.shape[0])
            for v in range(S.shape[0])
        )
        out[key] = {
            "map": mp,
            "domain": f"bar({H})",
            "codomain": f"bar({Gn})",
            "is_homomorphism": bool(ok),
        }
    return out


def main() -> int:
    result: dict = {
        "agent": "p2-w09",
        "pod": "pod2_vrana",
        "subteam": "coboundary_twist",
        "assignment": "asymmetric skew-splitting / coboundary perturbations of F_theta on Vrana P1-P4",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": THETA7,
            "vartheta_Cbar7": THETA_B7,
            "vartheta_C9": THETA9,
            "vartheta_Cbar9": THETA_B9,
            "log2_sqrt5": LOG2_THETA5,
            "log2_vartheta_C7": LOG2_THETA7,
            "log2_vartheta_Cbar7": LOG2_THETA_B7,
            "log2_vartheta_C9": LOG2_THETA9,
            "log2_3": LOG2_3,
            "log2_7_over_6": math.log2(7.0 / 6.0),
        },
    }

    # ------------------------------------------------------------------
    # 0. Minimal poset values
    # ------------------------------------------------------------------
    poset = {}
    for name, A in minimal_poset().items():
        a = alpha_exact(A)
        w = omega_exact(A)
        ex = {
            "K2": 1.0,
            "Kbar2": 2.0,
            "P6": 3.0,
            "Pbar6": 2.0,
            "C5": THETA5,
            "C7": THETA7,
            "Cbar7": THETA_B7,
            "C9": THETA9,
            "Cbar9": THETA_B9,
            "Pet": 4.0,
            "Petbar": 2.5,
        }[name]
        poset[name] = {
            "n": int(A.shape[0]),
            "edges": int(A.sum() // 2),
            "regular": bool(np.all(A.sum(axis=1) == A.sum(axis=1)[0])),
            "degree": int(A.sum(axis=1)[0]),
            "alpha": int(a),
            "omega": int(w),
            "theta": ex,
            "log2_theta": math.log2(ex),
            "F_theta_uniform": math.log2(ex),
        }
    result["minimal_poset"] = poset

    # Marton splitting check at uniform distributions:
    # F_theta(G,u) + F_theta(bar G,u) = log2 |V(G)|.
    marton = {}
    for H, Hb in [("K2", "Kbar2"), ("P6", "Pbar6"), ("C5", "C5"), ("C7", "Cbar7"),
                  ("C9", "Cbar9"), ("Pet", "Petbar")]:
        lhs = poset[H]["log2_theta"] + poset[Hb]["log2_theta"]
        rhs = math.log2(poset[H]["n"])
        marton[f"{H}/{Hb}"] = {"lhs": lhs, "rhs": rhs, "residual": lhs - rhs}
    result["marton_splitting_uniform"] = marton

    # P6-border boundary values:
    result["p6_border_values"] = {
        "F_theta(C7, u_S)": LOG2_3,
        "F_theta(Cbar7, u_S)": LOG2_2,
        "H(u_6)": math.log2(6.0),
        "sum_minus_H": LOG2_3 + LOG2_2 - math.log2(6.0),
    }

    # ------------------------------------------------------------------
    # Gate graph invariants and exact values
    # ------------------------------------------------------------------
    G = gate_graphs()
    th = theta_table()
    gate_inv = {}
    for k in GATE_NAMES:
        A = G[k]
        a = alpha_exact(A)
        w = omega_exact(A)
        gate_inv[k] = {
            "n": int(A.shape[0]),
            "edges": int(A.sum() // 2),
            "alpha": int(a),
            "omega": int(w),
            "theta": th[k],
            "log2_theta": math.log2(th[k]),
            "degree": sorted(set(int(d) for d in A.sum(axis=1))),
        }
    result["gate_graph_invariants"] = gate_inv

    # Perfectness / strict-Lovasz-gap certificate for the graph-only mirage:
    # c(G)=log2(omega/alpha)*1_{theta(G)>alpha(G)} vanishes whenever theta=alpha
    # (all perfect graphs).  We record explicit induced odd cycles where useful.
    C5 = cycle(5)
    C7 = cycle(7)
    Cb7 = complement(C7)
    diag5 = [i * 5 + i for i in range(5)]
    diag7 = [i * 7 + i for i in range(7)]
    row7 = [i * 7 + 0 for i in range(7)]
    perfectness_cert = {
        "Kbar_2": "perfect: edgeless",
        "Kbar_3": "perfect: edgeless",
        "Kbar_4": "perfect: edgeless",
        "P3": "perfect: forest/path, theta=alpha=2",
        "C4": "perfect: bipartite cycle, theta=alpha=2",
        "P6": "perfect: bipartite path, theta=alpha=3",
        "C9": "imperfect: theta=4.36009>alpha=4, c=log2(2/4)=-1",
        "Pet": "imperfect: theta=alpha=4 (lowest eigenvalue equals alpha), so indicator is 0",
        "C5": "imperfect: induced C5 is the whole graph",
        "C7": "imperfect: induced C7 is the whole graph",
        "Cbar7": "imperfect: odd antihole of C7",
        "C5_sq": "imperfect: diagonal induces C5",
        "C7_sq": "imperfect: diagonal induces C7",
        "C7_x_Cbar7": "imperfect: any row (fixed second factor) induces C7",
        "induced_diag_C5_check": bool(
            np.array_equal(G["C5_sq"][np.ix_(diag5, diag5)], C5)
        ),
        "induced_diag_C7_check": bool(
            np.array_equal(G["C7_sq"][np.ix_(diag7, diag7)], C7)
        ),
        "induced_row_C7_check": bool(
            np.array_equal(G["C7_x_Cbar7"][np.ix_(row7, row7)], C7)
        ),
    }
    result["perfectness_certificate"] = perfectness_cert

    # ------------------------------------------------------------------
    # T1: graph-only coboundaries are killed by P3
    # ------------------------------------------------------------------
    cvals = family_graph_only_c_values()
    result["family_graph_only"] = {
        "definition": "F(G,P) = F_theta(G,P) + t*c(G), c(G)=log2(omega(G)/alpha(G))*1_{theta(G)>alpha(G)}",
        "c_values_on_gate_graphs": cvals,
        "theorem": (
            "Let h(G,P)=c(G) be independent of P and let F=F_theta+t h satisfy P3 and "
            "normalisation F(K_1,delta)=0.  P3 applied to G disjoint-union K_1 with "
            "mixture (p,1-p) gives t*c(G+K1)=t*p*c(G) for all p in [0,1]; hence c(G)=0 "
            "for every G.  The normalisation assumption is not even needed."
        ),
        "proof_status": "proved (written proof)",
        "p3_witness": {
            "G": "C7", "H": "K1", "p": 0.5,
            "c(C7)": cvals["C7"],
            "c(C7+K1)": math.log2(2.0 / 4.0),
            "note_theta_C7_plus_K1": "theta(C7 disjoint-union K1)=theta(C7)+1=4.317667>4=alpha, so the indicator is 1 and c=-1",
            "formula_residual_per_t": math.log2(2.0 / 4.0) - 0.5 * cvals["C7"],
            "definition": "residual = F(G+K1,(1/2)u_G+(1/2)delta) - [(1/2)F(G,u_G)+(1/2)F(K1,delta)+h(1/2)]; LHS-RHS = t*(c(C7+K1)-(1/2)c(C7))",
        },
        "p2_witness": {
            "G": "C7", "H": "C7", "distribution": "u7 tensor u7 (mutual information I=0)",
            "c(C7)": cvals["C7"], "c(C7_sq)": cvals["C7_sq"],
            "formula_violation_per_t": 2.0 * cvals["C7"] - cvals["C7_sq"],
            "note": "P2 second inequality h(G,P_G)+h(H,P_H) <= h(GxH,P)+I requires 2c(C7) <= c(C7_sq)+0; LHS-RHS = t*(2c(C7)-c(C7_sq)) = +0.152003*t > 0 (2c(C7)=-1.169925, c(C7_sq)=-1.321928).",
        },
        "p4_witness": {
            "H": "C5", "G": "C7", "cohomomorphism": "C5<=C7 (map in cohom_maps_verified)",
            "distribution": "point mass delta_v",
            "c(C5)": cvals["C5"], "c(C7)": cvals["C7"],
            "violation_per_t": cvals["C5"] - cvals["C7"],
            "note": "P4 needs h(C5,delta)<=h(C7,phi_*delta), i.e. c(C5)<=c(C7); 0 <= -log2(3/2) fails.",
        },
    }

    # ------------------------------------------------------------------
    # Gate-only mirage candidate (passes the 60 s scalar gate, violates P2/P3/P4)
    # ------------------------------------------------------------------
    t_mirage = 0.02
    mirage_vals = family_graph_only_values(t_mirage, cvals)
    mirage_checks = gate_checks(mirage_vals)
    result["gate_mirage"] = {
        "candidate_id": "P2-W09-GATE-MIRAGE-ALPHAOMEGA",
        "t": t_mirage,
        "functional": "F(G,P)=F_theta(G,P)+t*log2(omega(G)/alpha(G))*1_{theta(G)>alpha(G)}",
        "values": mirage_vals,
        "gate_checks": mirage_checks,
        "axiom_status": {
            "P1_concavity": "preserved (h independent of P; F_theta concave and H-F_theta concave)",
            "P2_strong_product": "VIOLATED (witness G=H=C7, product distribution)",
            "P3_disjoint_union": "VIOLATED (witness G=C7, H=K1, p=1/2)",
            "P4_co_homomorphism": "VIOLATED (witness C5<=C7, point mass)",
            "normalisation": "preserved on all perfect graphs (K_m, Kbar_m, P3, C4, P6, P6-border): c=0 there; also c=0 on Pet and C5_sq, C7_x_Cbar7 where theta=alpha",
        },
        "p2_residual_at_t": t_mirage * (2.0 * cvals["C7"] - cvals["C7_sq"]),
        "p3_residual_at_t": t_mirage * (math.log2(2.0 / 4.0) - 0.5 * cvals["C7"]),
        "p4_residual_at_t": t_mirage * (cvals["C5"] - cvals["C7"]),
    }

    # ------------------------------------------------------------------
    # T2: complement-reflection directions (prior F_t duplicate and h1)
    # ------------------------------------------------------------------
    t_ft = 0.01
    ft_vals = family_reflection_Ft_values(t_ft)
    ft_checks = gate_checks(ft_vals)
    # scalar window for F_t: C7 < vartheta7 and Cbar7 > vartheta_cbar7 for every t>0;
    # Cbar7 > threshold automatic; C7<theta automatic; Kbar_m fails for t>0.
    t_window = math.log(THETA7 / 3.2588407547461085) / math.log(THETA7 / THETA_B7)
    result["family_complement_reflection"] = {
        "prior_killed_F_t": {
            "definition": "F_t(G,P) = (1-t)F_theta(G,P) + t F_theta(bar G,P) = F_theta(G,P) + t*s(G,P), s=F_theta(bar G)-F_theta(G)=H-2F_theta(G)",
            "duplicate_of": "curvature-asymmetry README section 3.4 item 6 (prior killed complement-reflection mixture F_t)",
            "is_duplicate": True,
            "t_used": t_ft,
            "gate_values": ft_vals,
            "gate_checks": ft_checks,
            "gate_passed": ft_checks["passed"],
            "failed_gate_checks": [k for k, v in ft_checks["checks"].items() if not v["passed"]],
            "p3_witness": {
                "graph": "Kbar_2 = K1 disjoint-union K1", "p": 0.5,
                "F_t(Kbar2,u2)": 1.0 - t_ft,
                "P3_required": 1.0,
                "residual": -t_ft,
                "explanation": "F_t(Kbar2,u2)=(1-t)*1+t*0=1-t, while P3 gives 0+0+h(1/2)=1.",
            },
            "normalisation_witness": {
                "f_t(K2)": 2.0 ** t_ft,
                "f_t(Kbar2)": 2.0 ** (1.0 - t_ft),
                "required": "f(K2)=1, f(Kbar2)=2",
            },
            "p6_pin_residual": -t_ft * math.log2(1.5),
            "p6_pin_explanation": "F_t(P6,u6)=log2(3)-t*log2(3/2) != log2(3)",
            "t_window_prior_note": t_window,
        },
        "h1_direction": {
            "definition": "h1(G,P)=F_theta(bar G,P)=H(P)-F_theta(G,P); F=F_theta+t*h1=(1-t)F_theta+t*H",
            "p3_homogeneous": True,
            "normalisation_witness": {
                "graph": "K2", "P": "u2",
                "F(K2,u2)": t_mirage * 1.0,
                "required": 0.0,
                "residual": t_mirage,
            },
            "p6_pin_residual": t_mirage * 1.0,
            "p4_witness": {
                "H": "Cbar7", "G": "C5", "cohomomorphism": "Cbar7<=C5 (map in cohom_maps_verified)",
                "distribution_on_H": "u7",
                "h1(H,u7)": LOG2_THETA7,
                "upper_bound_h1(G,phi_*u7)": LOG2_THETA5,
                "violation_lower_bound": LOG2_THETA7 - LOG2_THETA5,
                "explanation": "h1(H,u7)=F_theta(C7,u7)=log2(theta(C7)); h1(C5,phi_*u7)=F_theta(C5,phi_*u7)<=log2(theta(C5)).",
            },
        },
        "p3_compatible_span_theorem": {
            "statement": (
                "For F=F_theta+t*(c_H*H(P)+c_G*F_theta(G,P)+c_B*F_theta(bar G,P)), the P3 entropy "
                "term has coefficient 1+t*(c_H+c_G); P3 forces c_H+c_G=0 and reduces the perturbation "
                "to t*(c_B-c_G)*F_theta(bar G,P), i.e. the one-dimensional h1 direction. F_t uses "
                "s=2F_theta(bar G)-H (c_H=-1,c_G=0,c_B=2), which is not P3-compatible."
            ),
            "status": "proved (written proof)",
        },
    }

    # ------------------------------------------------------------------
    # T3: affine-in-P (vertex-potential) perturbations
    # ------------------------------------------------------------------
    cohom_ver = verify_cohom_maps()
    T_DEG = 0.01
    deg_vals = family_degree_potential_values(T_DEG)
    deg_checks = gate_checks(deg_vals)
    result["cohom_maps_verified"] = cohom_ver
    result["family_linear_potential"] = {
        "definition": "h(G,P) = sum_v P_v a_G(v); F=F_theta+t*h (multiplicative log-coboundary exp(t*a))",
        "axiom_characterisation": {
            "P1": "automatic: h is affine in P, so h and -h are both concave; F and H-F remain concave for every t.",
            "P3": "holds iff a_(G disjoint-union H) = a_G (+) a_H (componentwise vertex potentials).",
            "P2": "t>0: equivalent to pointwise strong-product additivity a_(GxH)(x,y)=a_G(x)+a_H(y). (Product distributions give the reverse inequality; correlated distributions then add I>=0.)",
            "P4": "equivalent to co-homomorphism monotonicity: a_H(w)<=a_G(phi(w)) for every hom phi: bar H -> bar G and every w.",
            "normalisation": "requires a_G=0 on every perfect graph (in particular a_{K_m}=a_{bar K_m}=0); pointwise a_H>=0 follows from K1<=H.",
        },
        "scalar_window_no_go": {
            "statement": (
                "For any admissible potential a (t>0) the co-order Cbar7<=C5<=C7 gives a_Cbar7<=a_C5<=a_C7 "
                "(constants on these vertex-transitive graphs). Gate 2 requires f(C5)=sqrt(5)*2^{t*a_C5}>=sqrt(5), "
                "hence a_C5>=0, hence a_C7>=0 and f(C7)=vartheta(C7)*2^{t*a_C7}>=vartheta(C7). "
                "So no affine-in-P perturbation can lower C7 below vartheta without violating Gate 2/P4."
            ),
            "status": "proved (written proof)",
        },
        "finite_zero_certificate_on_minimal_poset": {
            "derivation": [
                "All minimal-poset graphs are vertex-transitive except P6 (perfect, a=0); let c=a_C5, d=a_C7, e=a_Cbar7, f=a_C9, g=a_Pet (constants).",
                "K1<=G for every G gives c,d,e,f,g >= 0.",
                "C5<=P6 (phi: bar C5 -> bar P6) with a_P6=0 gives c<=0, hence c=0.",
                "Cbar7<=P6 gives e<=0, hence e=0.",
                "C7<=C5sq and product additivity give d<=a_C5+a_C5=2c=0, with d>=0 hence d=0.",
                "C9<=C5sq gives f<=2c=0, with f>=0 hence f=0.",
                "Pet<=C5sq gives g<=2c=0, with g>=0 hence g=0.",
                "Strong-product additivity then gives a_C5sq=2c=0, a_C7sq=2d=0, a_C7xCbar7=d+e=0; K2 and all Kbar_m are perfect (a=0).",
            ],
            "conclusion": "a vanishes on all seven minimal-poset graphs and on all nine Species-2 gate graphs.",
            "status": "computer-assisted (exact finite certificate; homomorphism maps verified)",
        },
        "degree_potential": {
            "definition": "a_G(v)=log2(deg_G(v)+1); a_(GxH)=a_G+a_H because deg+1 multiplies under strong product",
            "t": T_DEG,
            "gate_values": deg_vals,
            "gate_checks": deg_checks,
            "gate_passed": deg_checks["passed"],
            "failed_gate_checks": [k for k, v in deg_checks["checks"].items() if not v["passed"]],
            "p1_p3_p2": "preserved exactly",
            "p4_witness": {
                "H": "Cbar7", "G": "C5", "cohomomorphism": "Cbar7<=C5",
                "a_H(w)=log2(5)": math.log2(5.0),
                "a_G(phi(w))=log2(3)": math.log2(3.0),
                "violation": math.log2(5.0 / 3.0),
            },
            "normalisation_witness": {"graph": "K2", "a_K2": 1.0, "F(K2,delta)-0": T_DEG},
        },
    }

    # ------------------------------------------------------------------
    # Entropy / graph-only multiplicative ansatz checks (killed by P3)
    # ------------------------------------------------------------------
    # h(G,P)=c*H(P): P3 residual on K1 disjoint-union K1 at p=1/2 is t*c*h(1/2).
    # h(G,P)=c(G)*H(P) or c(G)*(H-F_theta) need c constant; P4/normalisation then c=0.
    result["family_entropy_multiplicative"] = {
        "h_equals_c_times_H": {
            "p3_witness": {"graph": "Kbar2", "p": 0.5, "residual_per_t_c": 1.0},
            "status": "killed by P3 unless c=0",
        },
        "h_equals_cG_times_H_minus_Ftheta": {
            "explanation": "H-F_theta=F_theta(bar G) is homogeneous for P3; P3 then forces c(G disjoint-union H)=c(G)=c(H), hence c constant; P4/normalisation force c=0.",
            "status": "killed by P3 + normalisation",
        },
        "homomorphism_count_invariants": {
            "explanation": "Any graph-only invariant (alpha, omega, P6-border values, homomorphism counts) is a special case of T1 and is killed by P3.",
            "status": "killed by T1",
        },
    }

    # ------------------------------------------------------------------
    # Skew-splitting defect delta(G,P)
    # ------------------------------------------------------------------
    result["skew_splitting"] = {
        "definition": "For F=F_theta+t h, F(G,P)+F(bar G,P)-H(P) = t*(h(G,P)+h(bar G,P)).",
        "F_t": "delta identically 0 (Marton splitting preserved) yet P3 and normalisation fail on Kbar2, P6.",
        "h1": "delta(G,P)=t*H(P), depends on P (not a graph invariant).",
        "graph_only": "delta(G)=t*(c(G)+c(bar G)), a P-independent graph invariant, but P3 still kills h.",
        "linear_potential": "delta(G,P)=t*sum_v P_v (a_G(v)+a_barG(v)); P-independent iff a_G+a_barG is constant on V(G).",
        "degree_potential_non_invariant_example": {
            "graph": "C5 disjoint-union K1",
            "values_on_cycle_vertices": math.log2(2 + 1) + math.log2(3 + 1),
            "values_on_isolated_vertex": math.log2(0 + 1) + math.log2(5 + 1),
            "note": "a_G+a_barG is not constant, so delta depends on P.",
        },
    }

    # ------------------------------------------------------------------
    # Kill ledger
    # ------------------------------------------------------------------
    result["kill_ledger"] = [
        {
            "id": "P2-W09-GRAPH-COBOUNDARY",
            "family": "h(G,P)=c(G)",
            "axiom_violated": "P3 (also P2/P4 for non-additive/non-monotone c)",
            "minimal_witness": "C7 disjoint-union K1 at p=1/2; residual = t*(c(C7+K1)-(1/2)c(C7)) != 0",
            "status": "killed",
        },
        {
            "id": "P2-W09-FT-REFLECTION",
            "family": "F_t=(1-t)F_theta(G)+tF_theta(bar G)",
            "axiom_violated": "P3 at Kbar2 (p=1/2), normalisation on K2/Kbar2, P6 pin; duplicate of prior killed F_t",
            "minimal_witness": "F_t(Kbar2,u2)=1-t vs P3-required 1; f_t(K2)=2^t != 1",
            "status": "killed (duplicate)",
        },
        {
            "id": "P2-W09-H1-COMPLEMENT-LOVASZ",
            "family": "h1(G,P)=F_theta(bar G,P)",
            "axiom_violated": "normalisation on K2 (F(K2,u2)=t), P6 pin, P4 on Cbar7<=C5 with uniform measure",
            "minimal_witness": "K2,u2 residual t; P4 residual >= t*(log2 theta7 - log2 sqrt5) = 0.569205*t",
            "status": "killed",
        },
        {
            "id": "P2-W09-LINEAR-POTENTIAL",
            "family": "h=<P,a_G>",
            "axiom_violated": "admissible potentials vanish on the minimal poset (finite co-hom certificate); non-monotone potentials violate P4; scalar window impossible",
            "minimal_witness": "degree potential fails P4 at Cbar7<=C5 (log2(5/3)=0.736966) and normalisation at K2; gate fails Gate 3",
            "status": "killed",
        },
        {
            "id": "P2-W09-GATE-MIRAGE-ALPHAOMEGA",
            "family": "F=F_theta+t*log2(omega/alpha)*1_{theta>alpha}",
            "axiom_violated": "P2 (C7xC7 product distribution), P3 (C7+K1), P4 (C5<=C7 point mass); passes the gate v5 scalar inequalities",
            "minimal_witness": "see gate_mirage residuals at t=0.02",
            "status": "gate-passing scalar mirage; killed as Vrana spectral-point candidate",
        },
    ]

    result["gate_gate_mirage_status"] = {
        "passed": mirage_checks["passed"],
        "note": "only scalar Species-2 inequalities checked by verify_candidate.py; P2/P3/P4 witnesses above show it is not a spectral point.",
    }

    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
