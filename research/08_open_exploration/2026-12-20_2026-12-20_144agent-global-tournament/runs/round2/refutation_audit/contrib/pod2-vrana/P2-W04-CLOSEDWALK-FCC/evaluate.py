#!/usr/bin/env python3
"""P2-W04-CLOSEDWALK-FCC evaluator (self-contained, gate v5 / 14 keys).

Vertex-weighted fractional-clique-cover anti-blocking corner:
    c_j(v,G) = ((I + A_G)^j)_{vv}   (closed walks of length j at v)
    w_v(G)   = c4(v,G)^3 * c5(v,G)^(-2.23)
    C(G)     = D_{w(G)} QSTAB(G)^circ  cap  STAB(G)^circ
    phi(G)   = 1 / max_{b in C(G)} min_v b_v.

Under strong product N(G⊠H)=N(G)⊗N(H), hence c_j((u,v))=c_j(u)c_j(v) and w is
tensor-multiplicative.  QSTAB(G)^circ = down-closure of conv{1_C : C clique}
is tensor-closed (products of cliques are cliques).  The intersection with
STAB(G)^circ makes the corner globally valid.

For every regular vertex-transitive graph G (all gate graphs except P3, P6),
the scalar value is chi_bar_f(G)/w_const provided it is >= alpha(G):
    phi(G) = chi_bar_f(G) / (c4^3 * c5^-2.23).
P3 and P6 (non-regular) are evaluated by the exact corner LP over cliques,
maximal independent sets and the uniform-radius variable.
"""
from __future__ import annotations

import os

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import json
import sys
from fractions import Fraction

sys.dont_write_bytecode = True

import numpy as np
from scipy.optimize import linprog

KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")
A4, A5 = 3.0, -2.23
CHI_EXACT = {
    "Kbar_2": Fraction(2), "Kbar_3": Fraction(3), "Kbar_4": Fraction(4),
    "P3": Fraction(2), "C4": Fraction(2), "P6": Fraction(3),
    "C9": Fraction(9, 2), "Pet": Fraction(5),
    "C5": Fraction(5, 2), "C7": Fraction(7, 2), "Cbar7": Fraction(7, 3),
    "C5_sq": Fraction(25, 4), "C7_sq": Fraction(49, 4),
    "C7_x_Cbar7": Fraction(49, 6),
}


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


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def empty_graph(m):
    return np.zeros((m, m), dtype=bool)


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


def fcc_uniform(A):
    n = A.shape[0]
    cliques = [c for c in maximal_cliques(A) if c]
    M = np.zeros((n, len(cliques)))
    for j, C in enumerate(cliques):
        for v in C:
            M[v, j] = 1.0
    res = linprog(np.ones(len(cliques)), A_ub=-M, b_ub=-np.ones(n),
                  bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(res.fun)


def closed_walk_weights(A):
    n = A.shape[0]
    N = A.astype(float) + np.eye(n)
    c4 = np.round(np.diag(np.linalg.matrix_power(N, 4)), 9)
    c5 = np.round(np.diag(np.linalg.matrix_power(N, 5)), 9)
    return (c4 ** A4) * (c5 ** A5)


def corner_value(A, w):
    n = A.shape[0]
    cliques = [c for c in maximal_cliques(A) if c]
    mis = [c for c in maximal_cliques(complement(A)) if c]
    m = len(cliques)
    Nvar = m + n + 1
    c = np.zeros(Nvar)
    c[-1] = -1.0
    A_ub = []
    b_ub = []
    row = np.zeros(Nvar)
    row[:m] = 1.0
    A_ub.append(row)
    b_ub.append(1.0)
    for v in range(n):
        row = np.zeros(Nvar)
        row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= 1.0
        A_ub.append(row)
        b_ub.append(0.0)
    for v in range(n):
        row = np.zeros(Nvar)
        row[m + v] = -float(w[v])
        row[-1] = 1.0
        A_ub.append(row)
        b_ub.append(0.0)
    for I in mis:
        row = np.zeros(Nvar)
        for v in I:
            row[m + v] = float(w[v])
        A_ub.append(row)
        b_ub.append(1.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(1.0 / res.x[-1])


def compute_values():
    C5, C7 = cycle(5), cycle(7)
    C7b = complement(C7)
    graphs = {
        "Kbar_2": empty_graph(2), "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4), "P3": path(3), "C4": cycle(4),
        "P6": path(6), "C9": cycle(9), "Pet": petersen(),
        "C5": C5, "C7": C7, "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }
    values = {}
    for k in KEYS:
        A = graphs[k]
        n = A.shape[0]
        deg = A.sum(axis=1)
        w = closed_walk_weights(A)
        if np.all(deg == deg[0]):
            chi_lp = fcc_uniform(A)
            chi_exact = float(CHI_EXACT[k])
            if abs(chi_lp - chi_exact) > 1e-8:
                raise RuntimeError(f"chi mismatch on {k}: {chi_lp} vs {chi_exact}")
            if not np.allclose(w, w[0], rtol=1e-9):
                raise RuntimeError(f"nonuniform weights on regular {k}")
            values[k] = chi_exact / float(w[0])
        else:
            values[k] = corner_value(A, w)
    return values


def main():
    print(json.dumps({
        "species": "species2",
        "candidate_id": "P2-W04-CLOSEDWALK-FCC",
        "values": compute_values(),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
