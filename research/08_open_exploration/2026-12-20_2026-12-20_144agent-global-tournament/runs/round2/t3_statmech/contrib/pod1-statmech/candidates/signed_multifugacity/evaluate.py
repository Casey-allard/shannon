#!/usr/bin/env python3
"""Species-2 evaluator: signed multi-fugacity hard-core free-energy combination.

For every finite graph G with independence polynomial I_G(x) = sum_k i_k x^k,

    phi(G) = [ sum_{j=1}^6 a_j log I_G(lambda_j) ]
             / [ sum_{j=1}^6 a_j log(1 + lambda_j) ],

with lambda = (0.1, 1, 10, 100, 500, 1000) and signed rational coefficients
a = (-85645, 41825, -44308, 203198, -499933, 329951)/100000.

For an edgeless graph Kbar_m, I_{Kbar_m}(x) = (1+x)^m, so phi(Kbar_m) = m exactly.

This is a signed linear combination ("finite-difference / virial combination")
of hard-core free energies at six positive fugacities, i.e. a signed-cancellation
statistical-mechanics functional beyond the single positive free energy
F_HC = log I_G(lambda)/log(1+lambda).  It is defined for all finite graphs with
positive integer coefficients (all I_G(lambda_j)>0), but it is a finite-gate
candidate only: see README.md; it is REFUTED off-gate by the star K_{1,3} where
phi(K_{1,3}) = 2.9337607... < 3 = alpha(K_{1,3}).  It is retained as a gate-v6
passing kill record.

Deterministic, stdlib only.  Outputs one JSON object with the 14 v6 keys.
"""
from __future__ import annotations

import json
import math

# Signed rational coefficients and positive fugacities.
NUM = (-85645, 41825, -44308, 203198, -499933, 329951)
DEN = 100000
LAMBDAS = (0.1, 1.0, 10.0, 100.0, 500.0, 1000.0)
A = tuple(n / DEN for n in NUM)
NORM = sum(a * math.log(1.0 + lam) for a, lam in zip(A, LAMBDAS))


# ---------------------------------------------------------------------------
# Small graph helpers and exact independence polynomials
# ---------------------------------------------------------------------------
def cycle_edges(n: int):
    return [(i, (i + 1) % n) for i in range(n)]


def complement_edges(n: int, edges):
    edge_set = {tuple(sorted(e)) for e in edges}
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            if (i, j) not in edge_set:
                out.append((i, j))
    return out


def direct_indep_poly(n: int, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    coeff = [0] * (n + 1)
    for mask in range(1 << n):
        ok = True
        mm = mask
        while mm:
            b = mm & -mm
            u = b.bit_length() - 1
            mm ^= b
            if adj[u] & mm:
                ok = False
                break
        if ok:
            coeff[mask.bit_count()] += 1
    while len(coeff) > 1 and coeff[-1] == 0:
        coeff.pop()
    return coeff


def adjacency(n: int, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    return adj


def independent_sets_states(n: int, edges):
    adj = adjacency(n, edges)
    states = []
    for mask in range(1 << n):
        ok = True
        for i in range(n):
            if (mask >> i) & 1 and any((mask >> j) & 1 for j in adj[i]):
                ok = False
                break
        if ok:
            states.append(mask)
    return states, adj


class Poly(dict):
    """Sparse integer polynomial (exponent -> coefficient)."""

    def __add__(self, other):
        out = Poly(self)
        for k, v in other.items():
            out[k] = out.get(k, 0) + v
            if out[k] == 0:
                del out[k]
        return out

    def __mul__(self, other):
        if not self or not other:
            return Poly()
        out = Poly()
        for i, a in self.items():
            for j, b in other.items():
                out[i + j] = out.get(i + j, 0) + a * b
        return out


def mat_mul(A, B, n):
    C = [[Poly() for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if not A[i][k]:
                continue
            for j in range(n):
                if B[k][j]:
                    C[i][j] = C[i][j] + A[i][k] * B[k][j]
    return C


def mat_pow(M, e, n):
    R = [[Poly({0: 1}) if i == j else Poly() for j in range(n)] for i in range(n)]
    while e:
        if e & 1:
            R = mat_mul(R, M, n)
        e >>= 1
        if e:
            M = mat_mul(M, M, n)
    return R


def transfer_indep_poly_cycle_boxtimes(nA: int, nB: int, edgesB):
    """Z_{C_nA boxtimes B}(x) = trace(T_A^nA) over independent sets of B.

    Rows indexed by vertices of the cycle C_nA.  A transition S -> S' is allowed
    iff S' avoids the closed neighbourhood in B of every vertex of S.
    """
    states, adjB = independent_sets_states(nB, edgesB)
    nb = len(states)
    T = [[Poly() for _ in range(nb)] for _ in range(nb)]
    closed = []
    for mask in states:
        cl = mask
        for i in range(nB):
            if (mask >> i) & 1:
                for j in adjB[i]:
                    cl |= 1 << j
        closed.append(cl)
    for i, si in enumerate(states):
        for j, sj in enumerate(states):
            if sj & closed[i] == 0:
                T[i][j] = Poly({sj.bit_count(): 1})
    P = mat_pow(T, nA, nb)
    z = Poly()
    for i in range(nb):
        z = z + P[i][i]
    deg = max(z)
    return [z.get(k, 0) for k in range(deg + 1)]


def build_polynomials():
    """Exact independence polynomials for all 14 gate graphs."""
    c5 = cycle_edges(5)
    c7 = cycle_edges(7)
    polys = {}
    # Kbar_m = edgeless graph on m vertices: (1+x)^m
    for m in (2, 3, 4):
        polys[f"Kbar_{m}"] = [math.comb(m, k) for k in range(m + 1)]
    # Direct enumeration for small graphs.
    polys["P3"] = direct_indep_poly(3, [(0, 1), (1, 2)])
    polys["C4"] = direct_indep_poly(4, cycle_edges(4))
    polys["C5"] = direct_indep_poly(5, c5)
    polys["P6"] = direct_indep_poly(6, [(i, i + 1) for i in range(5)])
    polys["C7"] = direct_indep_poly(7, c7)
    polys["Cbar7"] = direct_indep_poly(7, complement_edges(7, c7))
    polys["C9"] = direct_indep_poly(9, cycle_edges(9))
    # Petersen graph: outer 5-cycle, inner 5-star, spokes.
    pet_edges = cycle_edges(5) + [(i, i + 5) for i in range(5)]
    pet_edges += [(5 + i, 5 + ((i + 2) % 5)) for i in range(5)]
    polys["Pet"] = direct_indep_poly(10, pet_edges)
    # Strong-product graphs via exact transfer matrix.
    polys["C5_sq"] = transfer_indep_poly_cycle_boxtimes(5, 5, c5)
    polys["C7_sq"] = transfer_indep_poly_cycle_boxtimes(7, 7, c7)
    polys["C7_x_Cbar7"] = transfer_indep_poly_cycle_boxtimes(
        7, 7, complement_edges(7, c7)
    )
    return polys


def phi_from_poly(poly):
    num = 0.0
    for a, lam in zip(A, LAMBDAS):
        val = 0.0
        for c in reversed(poly):
            val = val * lam + c
        num += a * math.log(val)
    return num / NORM


def main() -> int:
    polys = build_polynomials()
    vals = {key: phi_from_poly(poly) for key, poly in polys.items()}
    out = {
        "species": "species2",
        "candidate_id": "P1D-R2-SIGNED-MULTIFUGACITY-6A",
        "values": {key: vals[key] for key in sorted(vals)},
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
