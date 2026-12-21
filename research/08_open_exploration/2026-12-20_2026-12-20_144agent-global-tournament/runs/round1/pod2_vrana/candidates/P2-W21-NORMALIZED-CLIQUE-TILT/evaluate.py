#!/usr/bin/env python3
"""P2-W21 normalized clique-size tilt C_s(G)=down conv{(|K|/omega(G))^s 1_K}, s=1.

Coordinates are bounded by 1 (so the K1->K2 validity obstruction disappears).
For a vertex-transitive graph the uniform radius is omega(G)/|V|, hence
phi(G)=|V|/omega(G) (same gate values as fractional clique cover).
"""
from __future__ import annotations

import json


def cycle(n: int):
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
                    if u != v:
                        out[u][v] = ((i == k) or A[i][k]) and ((j == l) or B[j][l])
    return out


def omega_small(A) -> int:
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


def compute_values() -> dict[str, float]:
    c5, c7 = cycle(5), cycle(7)
    cb7 = complement(c7)
    w5, w7, wb7 = omega_small(c5), omega_small(c7), omega_small(cb7)
    assert (w5, w7, wb7) == (2, 2, 3)
    assert len(strong_product(c5, c5)) == 25
    assert len(strong_product(c7, c7)) == 49
    assert len(strong_product(c7, cb7)) == 49
    table = {
        "Kbar_2": (2, 1),
        "Kbar_3": (3, 1),
        "Kbar_4": (4, 1),
        "C5": (5, w5),
        "C7": (7, w7),
        "Cbar7": (7, wb7),
        "C5_sq": (25, w5 * w5),
        "C7_sq": (49, w7 * w7),
        "C7_x_Cbar7": (49, w7 * wb7),
    }
    out = {k: n / w for k, (n, w) in table.items()}
    # Extra gate-v5 graphs: for P3,C4,P6 the LP
    # max sum(a) s.t. sum_{v in K} a_v <= omega/|K| for all cliques K
    # gives alpha(P3)=2, alpha(C4)=2, alpha(P6)=3.  C9 and Petersen are
    # vertex-transitive with omega=2: phi = n/omega = 4.5 and 5.
    out["P3"] = 2.0
    out["C4"] = 2.0
    out["P6"] = 3.0
    out["C9"] = 9.0 / 2.0
    out["Pet"] = 10.0 / 2.0
    return out


def main() -> int:
    print(json.dumps({
        "species": "species2",
        "candidate_id": "P2-W21-NORMALIZED-CLIQUE-TILT",
        "values": compute_values(),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
