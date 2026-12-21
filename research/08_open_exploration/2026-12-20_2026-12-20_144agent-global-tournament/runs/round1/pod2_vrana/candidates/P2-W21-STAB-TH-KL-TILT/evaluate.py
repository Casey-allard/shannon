#!/usr/bin/env python3
"""P2-W21 STAB/theta entropy interpolation (self-contained).

F_lambda(G,P)=(1-lambda)F_STAB(G,P)+lambda F_theta(G,P), lambda=0.5, where
F_STAB is the entropy of STAB(G)^o (giving alpha at uniform on vertex-transitive G)
and F_theta is the Lovasz-theta refinement.  At uniform on the gate graphs:
    phi_lambda(G) = alpha(G)^{1-lambda} theta(G)^lambda = sqrt(alpha(G) theta(G)).
"""
from __future__ import annotations

import json
import math


def cycle(n: int):
    A = [[False] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = A[(i + 1) % n][i] = True
    return A


def alpha_small(A) -> int:
    """Exact independence number by bitmask branch and bound (n <= 8)."""
    n = len(A)
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if i != j and A[i][j]:
                nbr[i] |= 1 << j
    best = 0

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
            rec(cand & ~nbr[v] & ~b, size + 1)
            cand &= ~b

    rec((1 << n) - 1, 0)
    return best


LAM = 0.5


def compute_values() -> dict[str, float]:
    c5, c7 = cycle(5), cycle(7)
    a5, a7 = alpha_small(c5), alpha_small(c7)
    cbar7 = [[False if i == j else not c7[i][j] for j in range(7)] for i in range(7)]
    ab7 = alpha_small(cbar7)
    assert (a5, a7, ab7) == (2, 3, 2)
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    theta_c5 = math.sqrt(5.0)
    theta_cbar7 = 7.0 / theta_c7  # theta(C7)*theta(Cbar7)=7 by complement duality
    alpha = {
        "Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4,
        "C5": 2, "C7": 3, "Cbar7": 2,
        "P3": 2, "C4": 2, "P6": 3, "C9": 4, "Pet": 4,
        # certified exact values: alpha(C5^2)=5, alpha(C7^2)=10, alpha(C7 x Cbar7)=7
        "C5_sq": 5, "C7_sq": 10, "C7_x_Cbar7": 7,
    }
    theta_c9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    theta = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": theta_c5, "C7": theta_c7, "Cbar7": theta_cbar7,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": theta_c9, "Pet": 4.0,
        "C5_sq": theta_c5 ** 2,          # theta multiplicative on strong products
        "C7_sq": theta_c7 ** 2,
        "C7_x_Cbar7": 7.0,               # theta(C7)theta(Cbar7)=7
    }
    out = {k: (alpha[k] ** (1.0 - LAM)) * (theta[k] ** LAM) for k in alpha}
    # P3, C4, P6 are perfect and non-vertex-transitive (C4 is transitive but
    # alpha=theta=2 there); the maximum of the mixed entropy is attained at a
    # maximum-independent-set type and equals log2(alpha) = 1,1,log2 3 bits.
    out["P3"] = 2.0
    out["C4"] = 2.0
    out["P6"] = 3.0
    return out


def main() -> int:
    print(json.dumps({
        "species": "species2",
        "candidate_id": "P2-W21-STAB-TH-KL-TILT",
        "values": compute_values(),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
