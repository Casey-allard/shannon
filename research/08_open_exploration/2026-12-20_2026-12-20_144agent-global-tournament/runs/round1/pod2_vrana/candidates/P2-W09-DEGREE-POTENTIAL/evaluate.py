#!/usr/bin/env python3
"""P2-W09-DEGREE-POTENTIAL evaluator (self-contained, deterministic).

Affine-in-P vertex-potential perturbation F(G,P)=F_theta(G,P)+t*sum_v P_v log2(deg_G(v)+1),
t=0.01.  Emits all 14 gate-v5 Species-2 keys.  P1/P2/P3 hold exactly; P4 fails at
Cbar7<=C5 and normalisation at K2; the scalar gate fails Gate 3 (C7>vartheta(C7)).
"""
from __future__ import annotations

import itertools
import json
import math

import numpy as np
from scipy.optimize import linprog

T = 0.01


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def max_perfect_theta_plus_linear(A, b, t):
    """max_P 2^(F_theta(G,P)+t<P,b>) for a perfect graph G (LP bisection)."""
    n = A.shape[0]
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

    def feasible(s):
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


def compute_values():
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    theta_b7 = 7.0 / theta7
    theta9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    th = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C9": theta9,
        "Pet": 4.0,
        "C5": math.sqrt(5.0),
        "C7": theta7,
        "Cbar7": theta_b7,
        "C5_sq": 5.0,
        "C7_sq": theta7 * theta7,
        "C7_x_Cbar7": 7.0,
    }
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
    vals = {k: th[k] * ((deg[k] + 1.0) ** T) for k in th}
    vals["P3"] = 2.0 ** (1.0 + T)
    vals["C4"] = 2.0 * (3.0 ** T)
    vals["P6"] = max_perfect_theta_plus_linear(
        path(6), [1.0, math.log2(3.0), math.log2(3.0), math.log2(3.0), math.log2(3.0), 1.0], T
    )
    return vals


def main():
    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "P2-W09-DEGREE-POTENTIAL",
                "values": compute_values(),
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
