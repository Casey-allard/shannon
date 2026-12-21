#!/usr/bin/env python3
"""Self-contained Species-2 evaluator for candidate P2-W10-004 (P2-W10, weighted clique/odd-hole LP)."""
from __future__ import annotations

import json, math
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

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
    return out

def enumerate_induced_cycles(A, L):
    """All induced cycles of length L (5 or 7), canonical tuple (min vertex first, one orientation)."""
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    cycles = []
    seen = set()
    allmask = (1 << n) - 1
    for start in range(n):
        higher = allmask & ~((1 << (start + 1)) - 1)
        nonnbr = higher & ~nbr[start]
        first = nbr[start] & higher
        while first:
            b = first & -first
            v = b.bit_length() - 1
            first ^= b
            path = [start, v]

            def dfs(avail):
                last = path[-1]
                if len(path) == L - 1:
                    pmask = 0
                    for u in path:
                        pmask |= 1 << u
                    cand = nbr[last] & nbr[start] & higher & ~pmask
                    for u in path[1:-1]:
                        cand &= ~nbr[u]
                    while cand:
                        bb = cand & -cand
                        w = bb.bit_length() - 1
                        cand ^= bb
                        t = tuple(path + [w])
                        rt = tuple([start] + list(reversed(path[1:] + [w])))
                        key = min(t, rt)
                        if key not in seen:
                            seen.add(key)
                            cycles.append(key)
                    return
                cand = nbr[last] & avail
                for u in path[:-1]:
                    cand &= ~nbr[u]
                while cand:
                    bb = cand & -cand
                    w = bb.bit_length() - 1
                    cand ^= bb
                    path.append(w)
                    dfs(avail & ~bb)
                    path.pop()

            dfs(nonnbr & ~b)
    return cycles

def alpha_exact(A):
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, 1))
    m = len(edges)
    if m == 0:
        return n
    M = coo_matrix((np.ones(2 * m), (np.repeat(np.arange(m), 2), edges.ravel())), shape=(m, n)).tocsr()
    res = milp(-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M, -np.inf * np.ones(m), np.ones(m)))
    if not res.success:
        raise RuntimeError("alpha MILP failed: " + str(res.message))
    return int(round(-res.fun))

def solve_lp(A, clique_weight, hole_weight, need_alpha=False):
    """max sum_v x_v s.t. clique sums <= clique_weight, hole sums <= hole_weight, x>=0."""
    n = A.shape[0]
    cliques = maximal_cliques(A)
    omega = max(len(C) for C in cliques)
    alpha = alpha_exact(A) if need_alpha else None
    stats = {"n": n, "omega": omega, "alpha": alpha}
    cons = []
    rhs = []
    for C in cliques:
        cons.append(C)
        rhs.append(float(clique_weight(len(C), stats)))
    for L in (5, 7):
        if n >= L:
            hs = enumerate_induced_cycles(A, L)
            if hs:
                w = float(hole_weight(L, stats))
                cons.extend(hs)
                rhs.extend([w] * len(hs))
    rows = []
    cols = []
    for r, C in enumerate(cons):
        rows.extend([r] * len(C))
        cols.extend(C)
    M = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(cons), n)).tocsr()
    res = linprog(-np.ones(n), A_ub=M, b_ub=np.asarray(rhs, dtype=float),
                  bounds=[(0, None)] * n, method="highs")
    if not res.success:
        raise RuntimeError("clique/hole LP failed: " + str(res.message))
    return float(-res.fun)

P_EXP = 11.0 / 10.0
NU5 = 13.0 / 10.0
NU7 = 109.0 / 100.0
C0 = (3.0 / 7.0) * NU7
def _q(stats):
    return max((2.0 / stats["omega"]) ** P_EXP, (stats["alpha"] / stats["n"]) / C0)
def clique_weight(k, stats):
    return 1.0
def hole_weight(L, stats):
    q = _q(stats)
    return ((L - 1) / 2.0) * (NU5 if L == 5 else NU7) * q
def compute_values():
    G = gate_graphs()
    return {name: solve_lp(A, clique_weight, hole_weight, need_alpha=True) for name, A in G.items()}


def main():
    values = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W10-004", "values": values}, sort_keys=True))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
