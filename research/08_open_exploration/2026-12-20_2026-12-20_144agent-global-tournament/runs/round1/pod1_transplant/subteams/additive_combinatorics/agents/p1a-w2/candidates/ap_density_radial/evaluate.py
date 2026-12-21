#!/usr/bin/env python3
"""Evaluator for P1A-W2-AP-RADIAL-01 (species 2).

Additive 3-AP-density radial theta-corner deformation.

For the vertex-transitive Cayley gate graphs:
  R(G)  = fraction of ordered 3-APs (y-d, y, y+d), d != 0, in the Cayley group
          of G whose three vertices are independent in G.
  lam(G)= kappa * (R(G) - 1/4),  kappa = 2, theta0 = 1/4.
  C(G)  = s(G) * TH(Gbar),  s(G) = vartheta(G) * c(G),
  c(G)  = 1/vartheta(G) + lam(G) * (1/alpha(G) - 1/vartheta(G)),
  phi(G)= 1/c(G).
For Kbar_m (edgeless) phi(Kbar_m)=m is the forced additive normalisation.

The evaluator is self-contained: it builds the graphs, computes alpha by exact
integer MILP, vartheta from the odd-cycle closed forms, and R by enumerating
ordered 3-APs in the Cayley group.
"""
from __future__ import annotations

import warnings

warnings.filterwarnings("ignore")

import itertools
import json
import math

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

KAPPA = 2.0
THETA0 = 0.25
SQRT5 = math.sqrt(5.0)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETAB7 = 7.0 / THETA7


def cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A


def comp(A):
    n = A.shape[0]
    return np.array([[0 if i == j else 1 - int(A[i, j]) for j in range(n)] for i in range(n)], dtype=int)


def strong(A, B):
    na, nb = A.shape[0], B.shape[0]
    C = np.zeros((na * nb, na * nb), dtype=int)
    for i in range(na):
        for j in range(nb):
            u = i * nb + j
            for k in range(na):
                for l in range(nb):
                    if i == k and j == l:
                        continue
                    if (i == k or A[i, k]) and (j == l or B[j, l]):
                        C[u, k * nb + l] = 1
    return C


def alpha(A):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if not edges:
        return n
    M = np.zeros((len(edges), n))
    for r, (i, j) in enumerate(edges):
        M[r, i] = 1
        M[r, j] = 1
    cons = LinearConstraint(M, -np.inf * np.ones(len(edges)), np.ones(len(edges)))
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1), constraints=cons)
    if not res.success:
        raise RuntimeError(res.message)
    x = np.rint(res.x).astype(int)
    return int(x.sum())


def ap_fraction(A, p, d):
    verts = list(itertools.product(range(p), repeat=d))
    idx = {v: i for i, v in enumerate(verts)}
    total = 0
    indep = 0
    for y in verts:
        for delta in verts:
            if all(x == 0 for x in delta):
                continue
            total += 1
            a = tuple((y[k] - delta[k]) % p for k in range(d))
            c = tuple((y[k] + delta[k]) % p for k in range(d))
            ia, ib, ic = idx[a], idx[y], idx[c]
            if A[ia, ib] or A[ib, ic] or A[ia, ic]:
                continue
            indep += 1
    return indep / total


def path_graph(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def pet_graph():
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10), dtype=int)
    for a in range(10):
        for b in range(a + 1, 10):
            if len(set(verts[a]) & set(verts[b])) == 0:
                A[a, b] = A[b, a] = 1
    return A


def main() -> int:
    C5 = cycle(5)
    C7 = cycle(7)
    CB7 = comp(C7)
    # Cayley graphs on which the additive radial formula acts.
    graphs = {
        "C5": (C5, 5, 1),
        "C7": (C7, 7, 1),
        "Cbar7": (CB7, 7, 1),
        "C5_sq": (strong(C5, C5), 5, 2),
        "C7_sq": (strong(C7, C7), 7, 2),
        "C7_x_Cbar7": (strong(C7, CB7), 7, 2),
        "C9": (cycle(9), 9, 1),
    }
    theta = {
        "C5": SQRT5,
        "C7": THETA7,
        "Cbar7": THETAB7,
        "C5_sq": 5.0,
        "C7_sq": THETA7 * THETA7,
        "C7_x_Cbar7": 7.0,
        "C9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
    }
    values = {"Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0}
    for key, (A, p, d) in graphs.items():
        a = alpha(A)
        R = ap_fraction(A, p, d)
        lam = KAPPA * (R - THETA0)
        c = 1.0 / theta[key] + lam * (1.0 / a - 1.0 / theta[key])
        values[key] = 1.0 / c
    # v5 schema extension: perfect graphs P3, C4, P6 take the forced value
    # alpha; Pet has alpha=theta=4 so the radial deformation has zero room.
    for key, A in (("P3", path_graph(3)), ("C4", cycle(4)), ("P6", path_graph(6))):
        values[key] = float(alpha(A))
    values["Pet"] = 4.0  # alpha(Pet)=theta(Pet)=4; the radial term vanishes
    print(json.dumps({"species": "species2", "candidate_id": "P1A-W2-AP-RADIAL-01", "values": values}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
