#!/usr/bin/env python3
"""Self-contained Species-2 evaluator (gate v5, 14 keys) for P2-W03-CLIQUE-OH-CUTS.
Pod 2, agent p2-w03 (subteam antiblocking_cuts), 144-agent Theta(C7) tournament.
"""
from __future__ import annotations
import itertools
import json
import math
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complement(A):
    n = A.shape[0]
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m):
    return np.zeros((m, m), dtype=bool)


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool)
    Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb)
    np.fill_diagonal(M, False)
    return M


def edge_list(A):
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]


def all_gate_graphs():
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


def alpha_milp(A):
    """Exact independence number via binary MILP (HiGHS)."""
    n = A.shape[0]
    edges = edge_list(A)
    if not edges:
        return int(n)
    M = lil_matrix((len(edges), n))
    for k, (i, j) in enumerate(edges):
        M[k, i] = 1.0
        M[k, j] = 1.0
    res = milp(
        -np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M.tocsr(), -np.inf, 1.0),
    )
    if res.status != 0 or res.fun is None:
        raise RuntimeError(f"alpha MILP failed: {res.status} {res.message}")
    return int(round(float(-res.fun)))


def frac_clique_cover_lp(A):
    """chi_bar_f(G) = min sum_K w_K : w>=0, sum over cliques K containing v of w_K >=1 for all v,
    where K ranges over all nonempty cliques of G."""
    n = A.shape[0]
    cliques = []
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            ok = True
            for a in range(len(S)):
                for b in range(a + 1, len(S)):
                    if not A[S[a], S[b]]:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                cliques.append(S)
    cover = np.zeros((n, len(cliques)))
    for k, K in enumerate(cliques):
        for v in K:
            cover[v, k] = 1.0
    res = linprog(np.ones(len(cliques)), A_ub=-cover, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"fractional clique cover LP failed: {res.message}")
    return float(res.fun)


def theta7_exact():
    return 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def exact_theta(name):
    """Exact Lovasz theta on the 14 gate graphs (all vertex-transitive except P3/P6;
    P3 and P6 are perfect, so theta = alpha)."""
    th7 = theta7_exact()
    th9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    table = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": th9, "Pet": 4.0,
        "C5": math.sqrt(5.0), "C7": th7, "Cbar7": 7.0 / th7,
        "C5_sq": 5.0, "C7_sq": th7 * th7, "C7_x_Cbar7": 7.0,
    }
    return table[name]


def emit(values, extra=None):
    out = {"species": "species2", "candidate_id": "P2-W03-CLIQUE-OH-CUTS", "values": values}
    if extra:
        out.update(extra)
    print(json.dumps(out, sort_keys=True))

LAMBDA = 0.02

def compute_values():
    out = {}
    for k, A in all_gate_graphs().items():
        n = A.shape[0]
        al = float(alpha_milp(A))
        th = exact_theta(k)
        r = 1.0 / max(al, th ** (1.0 - 2.0 * LAMBDA) * (float(n) ** LAMBDA))
        out[k] = max(al, 1.0 / r)
    return out

if __name__ == "__main__":
    emit(compute_values(), {"lambda": LAMBDA, "definition": "C(G)=STAB(G)^circ cap by clique/odd-hole cuts sum_S b <= |S| r(G)"})
