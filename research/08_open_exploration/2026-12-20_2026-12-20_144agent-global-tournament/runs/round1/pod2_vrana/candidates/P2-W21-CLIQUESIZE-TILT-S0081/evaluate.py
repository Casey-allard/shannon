#!/usr/bin/env python3
"""P2-W21 clique-size Gibbs tilt C_s with s=0.081 (self-contained).

Corner C_s(G)=downward convex hull of { |K|^s 1_K : K a clique of G }.
For every vertex-transitive G the uniform-density optimum gives
    phi_s(G) = |V(G)| / omega(G)^{1+s}.
All nine Species-2 gate graphs are vertex-transitive and
omega(G boxtimes H) = omega(G) omega(H).
"""
from __future__ import annotations

import json
import math


def cycle(n: int) -> list[list[bool]]:
    A = [[False] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = A[(i + 1) % n][i] = True
    return A


def complement(A):
    n = len(A)
    return [[False if i == j else not A[i][j] for j in range(n)] for i in range(n)]


def strong_product(A, B):
    n, m = len(A), len(B)
    out = [[False] * (n * m) for _ in range(n * m)]
    for i in range(n):
        for j in range(m):
            u = i * m + j
            for k in range(n):
                for l in range(m):
                    v = k * m + l
                    if u == v:
                        continue
                    out[u][v] = ((i == k) or A[i][k]) and ((j == l) or B[j][l])
    return out


def empty_graph(m: int):
    return [[False] * m for _ in range(m)]


def omega_small(A) -> int:
    """Exact clique number by bitmask branch and bound (n <= 8)."""
    n = len(A)
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i][j]:
                nbr[i] |= 1 << j
    best = 1

    def rec(cand: int, size: int) -> None:
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if not cand:
            best = max(best, size)
            return
        while cand:
            if size + cand.bit_count() <= best:
                return
            b = cand & -cand
            v = b.bit_length() - 1
            rec(cand & nbr[v], size + 1)
            cand &= ~b

    rec((1 << n) - 1, 0)
    return best


S = 0.081


def compute_values() -> dict[str, float]:
    c5 = cycle(5)
    c7 = cycle(7)
    cb7 = complement(c7)
    w_c5 = omega_small(c5)
    w_c7 = omega_small(c7)
    w_cb7 = omega_small(cb7)
    assert (w_c5, w_c7, w_cb7) == (2, 2, 3)
    graphs = {
        "Kbar_2": (2, 1),
        "Kbar_3": (3, 1),
        "Kbar_4": (4, 1),
        "C5": (5, w_c5),
        "C7": (7, w_c7),
        "Cbar7": (7, w_cb7),
        "C5_sq": (25, w_c5 * w_c5),
        "C7_sq": (49, w_c7 * w_c7),
        "C7_x_Cbar7": (49, w_c7 * w_cb7),
    }
    # sanity-build the three product graphs and check vertex counts
    assert len(strong_product(c5, c5)) == 25
    assert len(strong_product(c7, c7)) == 49
    assert len(strong_product(c7, cb7)) == 49
    out = {k: n / (w ** (1.0 + S)) for k, (n, w) in graphs.items()}
    # Extra gate-v5 graphs. P3, C4, P6 are solved by the exact LP
    # max sum(a) s.t. |K|^s * sum_{v in K} a_v <= 1 for every clique K:
    # P3 and C4 give 2*2^{-s}; P6 (3 disjoint matching edges) gives 3*2^{-s}.
    # C9 and Petersen are 2-regular/3-regular vertex-transitive with omega=2,
    # so phi = n / 2^{1+s}.
    c = 2.0 ** (-S)
    out["P3"] = 2.0 * c
    out["C4"] = 2.0 * c
    out["P6"] = 3.0 * c
    out["C9"] = 9.0 / (2.0 ** (1.0 + S))
    out["Pet"] = 10.0 / (2.0 ** (1.0 + S))
    return out


def main() -> int:
    print(json.dumps({
        "species": "species2",
        "candidate_id": "P2-W21-CLIQUESIZE-TILT-S0081",
        "values": compute_values(),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
