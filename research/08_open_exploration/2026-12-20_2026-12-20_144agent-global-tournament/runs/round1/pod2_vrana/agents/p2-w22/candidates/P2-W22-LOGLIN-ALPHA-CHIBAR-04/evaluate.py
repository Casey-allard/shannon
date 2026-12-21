#!/usr/bin/env python3
"""Self-contained evaluator for P2-W22-LOGLIN-ALPHA-CHIBAR-04 (p2-w22, lagrangian subteam)."""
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


def compute_values() -> dict[str, float]:
    """Log-convex envelope phi_t=alpha^t * chibar_f^(1-t) at t=2/5."""
    t = 2.0 / 5.0
    d = graph_data()
    return {k: float(d[k]["alpha"] ** t * d[k]["chibar_f"] ** (1.0 - t)) for k in d}


def main() -> int:
    values = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W22-LOGLIN-ALPHA-CHIBAR-04", "values": values}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
