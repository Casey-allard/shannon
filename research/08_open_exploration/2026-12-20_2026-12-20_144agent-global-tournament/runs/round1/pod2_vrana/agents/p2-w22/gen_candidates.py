#!/usr/bin/env python3
"""Generate self-contained Species-2 candidate directories for p2-w22 (lagrangian subteam)."""
from __future__ import annotations
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent / "candidates"

COMMON = r'''#!/usr/bin/env python3
"""Self-contained evaluator for __CID__ (p2-w22, lagrangian subteam)."""
from __future__ import annotations

import json
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog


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
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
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


def alpha_ilp(A: np.ndarray) -> int:
    n = A.shape[0]
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                r = np.zeros(n)
                r[i] = r[j] = 1.0
                rows.append(r)
    if not rows:
        return n
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows))),
               options={"time_limit": 25.0})
    if not res.success:
        raise RuntimeError("alpha ILP failed")
    return int(round(-res.fun))


def maximal_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out: list[tuple[int, ...]] = []

    def bk(R: int, P: int, X: int) -> None:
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
        if best_u >= 0:
            cand = P & ~nbr[best_u]
        else:
            cand = P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return [c for c in out if c]


def fractional_clique_cover(A: np.ndarray) -> float:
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


def graph_data() -> dict[str, dict]:
    out = {}
    for key, A in gate_graphs().items():
        alpha = alpha_ilp(A)
        omega = alpha_ilp(complement(A))
        chibar_f = fractional_clique_cover(A)
        chi_f = fractional_clique_cover(complement(A))
        out[key] = {"n": int(A.shape[0]), "A": A, "alpha": alpha, "omega": omega,
                    "chi_f": chi_f, "chibar_f": chibar_f}
    return out


__FUNC__


def main() -> int:
    values = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "__CID__", "values": values}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

FUNCS = {
    "P2-W22-MS-PURE-OMEGA": r'''
def compute_values() -> dict[str, float]:
    """Motzkin-Straus Lagrangian phi(G)=1/(1-L_G^*)=omega(G), L_G^*=max_Delta x^T A_G x."""
    d = graph_data()
    return {k: float(d[k]["omega"]) for k in d}
''',
    "P2-W22-MS-PURE-ALPHA": r'''
def compute_values() -> dict[str, float]:
    """Complement Motzkin-Straus Lagrangian phi(G)=1/(1-L_barG^*)=alpha(G)."""
    d = graph_data()
    return {k: float(d[k]["alpha"]) for k in d}
''',
    "P2-W22-LOGLIN-ALPHA-CHIBAR-04": r'''
def compute_values() -> dict[str, float]:
    """Log-convex envelope phi_t=alpha^t * chibar_f^(1-t) at t=2/5."""
    t = 2.0 / 5.0
    d = graph_data()
    return {k: float(d[k]["alpha"] ** t * d[k]["chibar_f"] ** (1.0 - t)) for k in d}
''',
    "P2-W22-LOGLIN-ALPHA-CHI-04": r'''
def compute_values() -> dict[str, float]:
    """Log-convex envelope phi_t=alpha^t * chi_f^(1-t) at t=2/5."""
    t = 2.0 / 5.0
    d = graph_data()
    return {k: float(d[k]["alpha"] ** t * d[k]["chi_f"] ** (1.0 - t)) for k in d}
''',
    "P2-W22-LOGLIN-N-CHIBAR-05": r'''
def compute_values() -> dict[str, float]:
    """Log-convex envelope phi_t=n^t * chibar_f^(1-t) at t=1/2."""
    t = 0.5
    d = graph_data()
    return {k: float(d[k]["n"] ** t * d[k]["chibar_f"] ** (1.0 - t)) for k in d}
''',
    "P2-W22-FRAC-COVER-CHIBAR": r'''
def compute_values() -> dict[str, float]:
    """Fractional binomial/Motzkin-Straus LP closure: phi(G)=chibar_f(G)."""
    d = graph_data()
    return {k: float(d[k]["chibar_f"]) for k in d}
''',
}

MANIFESTS = {
    "P2-W22-MS-PURE-OMEGA": {
        "claim": "Pure graph-Lagrangian Motzkin-Straus functional phi(G)=omega(G)=1/(1-max_{x in Delta} x^T A_G x). Killed: it is not a valid upper bound on alpha (phi(C7)=2<3=alpha(C7), omega(Kbar_2)=1<2=alpha(Kbar_2)), fails Gate0 P6 (2<3), Gate1 Kbar_2 validity (1<2), Gate2 C5 (2<sqrt5) and complement duality (phi(C7)phi(Cbar7)=6<7). Smallest falsifying witness: Kbar_2 with phi=1<2=alpha(Kbar_2).",
        "definitions": "For every graph G, L_G^*=max_{x in Delta} x^T A_G x; Motzkin-Straus gives L_G^*=1-1/omega(G), so phi(G)=1/(1-L_G^*)=omega(G). Computed exactly on the 14 shared gate graphs via exact maximum-clique ILP; the Lagrangian identity is exact and the actual quadratic maximum is attained on a maximum clique.",
        "closest": [9, 2],
        "why": "Pure Motzkin-Straus clique Lagrangian is the classical Bucket-9 primitive; it is not a new mechanism. It is retained as the baseline kill record because omega is not a valid upper bound on alpha and fails Kbar_2 validity, Gate2, Gate0, and complement duality."
    },
    "P2-W22-MS-PURE-ALPHA": {
        "claim": "Pure complement Lagrangian Motzkin-Straus functional phi(G)=alpha(G)=1/(1-max_{x in Delta} x^T A_{\\bar G} x). Killed: valid pointwise upper bound but fails Gate1 submultiplicativity at C5^2 (phi(C5^2)=5>4=phi(C5)^2, excess 1) and at C7^2 (10>9) and C7 x Cbar7 (7>6), fails Gate2 (C5=2<sqrt5), Gate0 C7 (3<3.258840066...), and complement duality (3*2=6<7). Smallest falsifying witness: C5^2 submultiplicativity excess exactly 1 (with the 5-vertex Gate2 witness C5=2<sqrt5).",
        "definitions": "For every graph G, L^*_{\\bar G}=max_{x in Delta} x^T A_{\\bar G}x=1-1/alpha(G); phi(G)=1/(1-L^*_{\\bar G})=alpha(G). Computed exactly on the 14 shared gate graphs via exact maximum-independent-set ILP.",
        "closest": [9, 1],
        "why": "This is the exact complement Motzkin-Straus identity (Bucket 9) and the exact stability-number functional; it is not a new mechanism. It is kept as the baseline kill record demonstrating that the exact Lagrangian upper bound alpha is supermultiplicative (C5^2) and fails the C5 calibration."
    },
    "P2-W22-LOGLIN-ALPHA-CHIBAR-04": {
        "claim": "Log-convex envelope phi_t=alpha^t * chibar_f^(1-t) at t=2/5. Passes Gate0/2/3 and complement duality at the single-graph level (C5=2.2866>=sqrt5, C7=3.2909<vartheta(C7), Cbar7=2.1959>vartheta(Cbar7), product=7.22>=7, Kbar_m=m) but is KILLED by Gate1 submultiplicativity for every t>0: phi(C5^2)=5.716 > phi(C5)^2=5.228 (excess 0.487) and phi(C7 x Cbar7)=7.681 > phi(C7)phi(Cbar7)=7.219 (excess 0.461). Smallest falsifying witness (smallest graph): C5^2 with exact excess 5^{2/5}(25/4)^{3/5} - (2^{2/5}(5/2)^{3/5})^2 > 0.487.",
        "definitions": "phi_t(G)=alpha(G)^t chibar_f(G)^{1-t} for t=2/5, where chibar_f is the fractional clique cover number LP max{sum x_v : x>=0, sum_{v in C}x_v<=1 for every clique C}. Both factors are evaluated by exact ILP/LP on the 14 gate graphs.",
        "closest": [1, 7, 9],
        "why": "Log-convex mixtures of alpha with fractional clique cover are a candidate asymmetric interpolation; the interpolation direction has zero weight on alpha edge terms but still inherits the strict supermultiplicativity of alpha on C5^2 and C7 x Cbar7, so it cannot be multiplicative. It resembles Bucket 1/7 fractional-cover functionals and is killed by the exact C5^2 product inequality."
    },
    "P2-W22-LOGLIN-ALPHA-CHI-04": {
        "claim": "Log-convex envelope phi_t=alpha^t * chi_f^(1-t) at t=2/5. KILLED on the smallest graph Kbar_2: phi(Kbar_2)=2^{2/5}=1.3195<2=alpha(Kbar_2), violating validity/normalization (and phi(Kbar_m)=m^{2/5}<m for all m>=2).",
        "definitions": "phi_t(G)=alpha(G)^t chi_f(G)^{1-t} with t=2/5, where chi_f(G) is the fractional chromatic number LP min sum w_I over independent sets covering every vertex, evaluated by fractional_clique_cover(complement(G)).",
        "closest": [1, 7, 9],
        "why": "Log-convex interpolation with chi_f fails at the empty graph because chi_f(Kbar_m)=1 while alpha(Kbar_m)=m; this is a normalization/validity obstruction, not a new multiplicative mechanism."
    },
    "P2-W22-LOGLIN-N-CHIBAR-05": {
        "claim": "Log-convex envelope phi_t=n^t * chibar_f^(1-t) at t=1/2 (geometric mean of n and fractional clique cover). Passes Gate1 validity/normalization and finite product equalities but is KILLED by Gate3: phi(C7)=sqrt(7*7/2)=sqrt(49/2)=4.94975>vartheta(C7)=3.31767 (excess 1.63208).",
        "definitions": "phi(G)=n(G)^{1/2} chibar_f(G)^{1/2} on every graph, with n the number of vertices and chibar_f the fractional clique cover number.",
        "closest": [1, 7],
        "why": "This is a log-convex envelope of n and fractional clique cover, both submultiplicative; it is valid and multiplicative on the gate graphs but its C7 value 4.95 is far above vartheta, so it is killed by Gate3."
    },
    "P2-W22-FRAC-COVER-CHIBAR": {
        "claim": "Fractional Motzkin-Straus / QSTAB LP relaxation phi(G)=chibar_f(G) (fractional clique cover = max{sum x_v: x in QSTAB(G)}). Valid submultiplicative upper bound; passes Gate0, Gate1 (all product inequalities exact equality), Gate2 (C5=2.5) and complement duality, but KILLED by Gate3: phi(C7)=7/2=3.5>vartheta(C7)=3.31767 (excess 0.18233).",
        "definitions": "chibar_f(G)=min{sum_C w_C : every vertex covered at least once by cliques C} = max{sum_v x_v: x>=0, sum_{v in C} x_v<=1 for all cliques C}. Evaluated by exact LP over all maximal cliques on the 14 gate graphs.",
        "closest": [1, 7, 9],
        "why": "Fractional clique cover is the LP/fractional Motzkin-Straus closure of the clique cover LP, closed in Bucket 1 (volume/nonnegative packing; chi_bar_f(C7)=3.5); we retain it as the baseline fractional-LP kill record with Gate3 excess 0.18233."
    },
}


def build():
    for cid, func in FUNCS.items():
        d = BASE / cid
        d.mkdir(parents=True, exist_ok=True)
        code = COMMON.replace("__CID__", cid).replace("__FUNC__", func.strip("\n"))
        (d / "evaluate.py").write_text(code)
        m = MANIFESTS[cid]
        manifest = {
            "candidate_id": cid,
            "species": "species2",
            "claim": m["claim"],
            "definitions": m["definitions"],
            "script": "evaluate.py",
            "source": {"pod": "pod2_vrana", "agent": "p2-w22"},
            "novelty": {
                "closest_buckets": m["closest"],
                "why_not_any_closed_bucket": m["why"],
                "prior_art_queries": [
                    "Motzkin-Straus theorem fractional clique cover Lagrangian strong product",
                    "fractional clique cover chi_bar_f C7 log-convex envelope",
                    "convex quadratic stability number upsilon_G(tau) alpha upper bound regular graph Hoffman",
                    "strong product submultiplicativity graph Lagrangian quadratic simplex",
                    "fractional Motzkin-Straus graph polynomial edge triangle clique monomials"
                ],
            },
        }
        (d / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    build()
