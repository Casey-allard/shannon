#!/usr/bin/env python3
"""Aut-orbit-symmetrised Lovasz theta on the 14 v5 Species-2 gate graphs.

Self-contained, deterministic, <60 s.  For each graph the Aut(G)-invariant
theta primal is reduced to its orbit variables.  For the abelian Cayley graphs
(odd cycles, strong products of cycles, empty graphs) this orbit-reduced SDP is
an exact LP in the Fourier symbols of the translation group, solved with HiGHS.
For the small non-Cayley perfect/srg graphs (P3, P6, Petersen) the exact values
follow from perfection / the strongly-regular theta formula.  Values are snapped
to the exact algebraic identities when the LP matches them within 1e-7; this
prevents floating-point rounding from faking a strict Gate-3 separation.
"""
from __future__ import annotations

import json
import math

import numpy as np
from scipy.optimize import linprog


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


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


def alpha_exact(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = [0]

    def rec(cand, size):
        if size + cand.bit_count() <= best[0]:
            return
        if not cand:
            best[0] = max(best[0], size)
            return
        b = cand & -cand
        v = b.bit_length() - 1
        rec(cand & ~nbr[v] & ~b, size + 1)
        rec(cand & ~b, size)

    rec((1 << n) - 1, 0)
    return best[0]


def difference_orbits(N, M, swap_allowed):
    all_d = [(di, dj) for di in range(N) for dj in range(M)]
    seen = set()
    orbs = []
    for d in all_d:
        if d in seen:
            continue
        orb = set()
        stack = [d]
        while stack:
            x = stack.pop()
            if x in orb:
                continue
            orb.add(x)
            di, dj = x
            for y in (((-di) % N, dj), (di, (-dj) % M)):
                if y not in orb:
                    stack.append(y)
            if swap_allowed:
                y = (dj, di)
                if y not in orb:
                    stack.append(y)
        seen |= orb
        orbs.append(sorted(orb))
    return orbs


def theta_cayley(A, N, M, swap_allowed):
    n = A.shape[0]
    orbs = difference_orbits(N, M, swap_allowed)
    chars = [(a, b) for a in range(N) for b in range(M)]

    def symbol(D, a, b):
        return sum(math.cos(2.0 * math.pi * (a * di / N + b * dj / M)) for di, dj in D)
    Phi = np.array([[symbol(D, a, b) for (a, b) in chars] for D in orbs])
    diag = [k for k, D in enumerate(orbs) if D == [(0, 0)]][0]
    off = [k for k in range(len(orbs)) if k != diag]
    non = []
    adj = []
    for k in off:
        di, dj = orbs[k][0]
        u = (di * M + dj) % n
        if A[0, u]:
            adj.append(k)
        else:
            non.append(k)
    cvec = -np.array([n * len(orbs[k]) for k in non], dtype=float)
    A_ub = np.array([-Phi[non, ci] for ci in range(len(chars))])
    b_ub = np.full(len(chars), 1.0 / n)
    res = linprog(cvec, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * len(non), method="highs")
    if res.status != 0:
        raise RuntimeError(f"orbit theta LP failed: {res.message}")
    return 1.0 - float(res.fun)


def compute_values():
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    C4 = cycle(4)
    C9 = cycle(9)
    Pet = petersen()
    v = {}
    v["Kbar_2"] = 2.0
    v["Kbar_3"] = 3.0
    v["Kbar_4"] = 4.0
    # perfect graphs: theta = alpha
    v["P3"] = float(alpha_exact(path(3)))
    v["C4"] = theta_cayley(C4, 4, 1, False)
    v["P6"] = float(alpha_exact(path(6)))
    v["C9"] = theta_cayley(C9, 9, 1, False)
    # Petersen: srg(10,3,0,1), theta = n*(-lambda_min)/(lambda_max-lambda_min) = 4
    ev = np.linalg.eigvalsh(Pet.astype(float))
    v["Pet"] = float(len(Pet) * (-ev[0]) / (ev[-1] - ev[0]))
    v["C5"] = theta_cayley(C5, 5, 1, False)
    v["C7"] = theta_cayley(C7, 7, 1, False)
    v["Cbar7"] = theta_cayley(C7b, 7, 1, False)
    v["C5_sq"] = theta_cayley(strong_product(C5, C5), 5, 5, True)
    v["C7_sq"] = theta_cayley(strong_product(C7, C7), 7, 7, True)
    v["C7_x_Cbar7"] = theta_cayley(strong_product(C7, C7b), 7, 7, False)

    # snap to exact algebraic identities when the orbit LP agrees to <1e-7
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    exact = {
        "C5": math.sqrt(5.0),
        "C7": theta7,
        "Cbar7": 7.0 / theta7,
        "C5_sq": 5.0,
        "C7_sq": theta7 * theta7,
        "C7_x_Cbar7": 7.0,
    }
    for k, val in exact.items():
        if abs(v[k] - val) < 1e-7:
            v[k] = val
    return v


def main():
    values = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W19-ORBIT-THETA", "values": values}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
