#!/usr/bin/env python3
"""p1a-w2 independent refutation audit of PO-2 candidate P2-W22-MS-QUAD-47.

Object: q_t(G)=min_{x in Delta} x^T (I + t A_G) x, t=4/7; phi(G)=1/q_t(G).
Vrana S3 (co-homomorphism monotonicity): if hom(Hbar -> Gbar) then phi(H) <= phi(G).

Refutation:
  (1) hom(P6bar -> K3) exists via the 3-colour classes {0,1},{2,3},{4,5}.
      Since Kbar_3bar = K_3, this is a co-homomorphism P6 <= Kbar_3.
  (2) phi(Kbar_3)=3 exactly (q(Kbar_3)=1/3 at uniform).
  (3) On P6 the explicit rational distribution x=(49,21,21,49,0,61)/201
      gives x^T (I+(4/7)A)x = 61/201 < 1/3, hence q(P6) <= 61/201 and
      phi(P6) >= 201/61 = 3.2950819672... > 3 = phi(Kbar_3).
  Therefore phi(P6) > phi(Kbar_3), violating S3.  Exact rational support
  enumeration also confirms q(P6)=61/201 exactly (phi(P6)=201/61).

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
from fractions import Fraction

T = Fraction(4, 7)


def mat_mul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][r] * B[r][j] for r in range(k)) for j in range(m)] for i in range(n)]


def mat_vec(A, x):
    return [sum(A[i][j] * x[j] for j in range(len(x))) for i in range(len(A))]


def inverse(M):
    n = len(M)
    A = [row[:] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            return None
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [v / pv for v in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[col][c] for c in range(2 * n)]
    return [row[n:] for row in A]


def psd_on_sum_zero_basis(M):
    """Exact check that P M P is PSD on 1^perp, P=I-11^T/r, via Sylvester on a basis b_k=e_k-e_{r-1}."""
    r = len(M)
    if r <= 1:
        return True
    # Gram matrix of the quadratic form on basis b_k = e_k - e_{r-1}, k=0..r-2: G_kl=b_k^T M b_l
    G = [[M[k][l] - M[k][r - 1] - M[r - 1][l] + M[r - 1][r - 1] for l in range(r - 1)] for k in range(r - 1)]
    # Sylvester's criterion for positive semidefinite: all leading principal minors >= 0
    # (sufficient here since the quadratic form on the subspace is symmetric; we use exact LDL-style
    # principal minor test on all leading principal submatrices).
    def det(A):
        n = len(A)
        if n == 0:
            return Fraction(1)
        if n == 1:
            return A[0][0]
        return sum(((-1) ** j) * A[0][j] * det([row[:j] + row[j + 1:] for row in A[1:]]) for j in range(n))

    for k in range(1, r):
        if det([row[:k] for row in G[:k]]) < 0:
            return False
    return True


def q_exact_support_enum(A, t):
    """Exact q_t(G) for small G by KKT support enumeration over all nonempty S subset V.

    For each S: solve M_S x = mu 1, x>0, tangent PSD; candidate value mu=1/(1^T M_S^{-1}1).
    Returns (min value, all valid candidates).
    """
    n = len(A)
    candidates = []
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            Ms = [[Fraction(int(i == j)) + t * Fraction(A[i][j]) for j in S] for i in S]
            Minv = inverse(Ms)
            if Minv is None:
                continue
            ones = [Fraction(1)] * r
            v = mat_vec(Minv, ones)
            den = sum(v)
            if den <= 0:
                continue
            mu = Fraction(1) / den
            x = [mu * vi for vi in v]
            if any(vi <= 0 for vi in x):
                continue
            if not psd_on_sum_zero_basis(Ms):
                continue
            candidates.append({"support": list(S), "mu": mu, "x": x})
    if not candidates:
        return None, []
    best = min(candidates, key=lambda c: c["mu"])
    return best["mu"], candidates


def build_P6():
    A = [[0] * 6 for _ in range(6)]
    for i in range(5):
        A[i][i + 1] = A[i + 1][i] = 1
    return A


def complement(A):
    n = len(A)
    return [[0 if i == j else 1 - A[i][j] for j in range(n)] for i in range(n)]


def frac(x):
    return {"num": x.numerator, "den": x.denominator, "float": float(x)}


def main() -> int:
    P6 = build_P6()
    P6bar = complement(P6)
    K3 = complement([[0] * 3 for _ in range(3)])  # Kbar_3 complement = K_3
    Kbar3 = [[0] * 3 for _ in range(3)]
    cmap = [0, 0, 1, 1, 2, 2]
    # verify homomorphism P6bar -> K3: every edge of P6bar maps to an edge of K3
    hom_edges_ok = True
    edge_count = 0
    for i in range(6):
        for j in range(6):
            if P6bar[i][j]:
                edge_count += 1
                if K3[cmap[i]][cmap[j]] != 1:
                    hom_edges_ok = False
    # colour classes are independent in P6bar (i.e. cliques/edges in P6)
    classes = [(0, 1), (2, 3), (4, 5)]
    classes_ok = all(P6bar[u][v] == 0 for cls in classes for u in cls for v in cls if u != v)
    hom_ok = hom_edges_ok and classes_ok

    # exact q(Kbar3) = 1/3 (uniform; ||x||^2 >= 1/3 by Cauchy-Schwarz)
    q_Kbar3 = Fraction(1, 3)
    phi_Kbar3 = 1 / q_Kbar3

    # explicit rational witness on P6
    xw = [Fraction(v, 201) for v in (49, 21, 21, 49, 0, 61)]
    M = [[Fraction(int(i == j)) + T * Fraction(P6[i][j]) for j in range(6)] for i in range(6)]
    val = sum(xw[i] * M[i][j] * xw[j] for i in range(6) for j in range(6))
    assert sum(xw) == 1 and all(v >= 0 for v in xw)
    assert val == Fraction(61, 201)
    phi_P6_lower = 1 / val  # since q(P6) <= val, phi(P6) >= 1/val
    assert phi_P6_lower > phi_Kbar3
    assert phi_P6_lower == Fraction(201, 61)

    # exact support enumeration for P6 (confirms q(P6)=61/201 exactly, phi(P6)=201/61)
    q_P6_exact, cands = q_exact_support_enum(P6, T)
    phi_P6_exact = 1 / q_P6_exact
    assert q_P6_exact == Fraction(61, 201) and phi_P6_exact == Fraction(201, 61)
    # exact q for Kbar3 by same enumeration (sanity)
    q_Kbar3_exact, _ = q_exact_support_enum(Kbar3, T)
    assert q_Kbar3_exact == Fraction(1, 3)

    out = {
        "agent": "p1a-w2",
        "task": "independent refutation audit of PO-2 P2-W22-MS-QUAD-47",
        "object": "phi(G)=1/q_t(G), q_t(G)=min_{x in Delta} x^T (I + t A_G) x, t=4/7",
        "vrana_S3": "if there is a homomorphism Hbar -> Gbar then phi(H) <= phi(G)",
        "cohomomorphism_witness": {
            "claim": "P6 <= Kbar_3 with the co-homomorphism order of Vrana S3",
            "hom": "hom(P6bar -> K3) with colour classes {0,1},{2,3},{4,5}",
            "map": cmap,
            "colour_classes": [list(c) for c in classes],
            "classes_are_independent_in_P6bar": classes_ok,
            "all_complement_edges_map_to_K3_edges": hom_edges_ok,
            "directed_pairs_of_edges_checked": edge_count,
            "hom_exists": hom_ok,
            "target": "K3 = complement(Kbar_3)",
        },
        "exact_values": {
            "q_Kbar_3": frac(q_Kbar3),
            "phi_Kbar_3": frac(phi_Kbar3),
            "P6_phi_lower_bound": frac(phi_P6_lower),
            "P6_phi_exact_by_support_enumeration": frac(phi_P6_exact),
            "P6_q_exact_by_support_enumeration": frac(q_P6_exact),
            "P6_gap_phi_minus_phi_Kbar3": frac(phi_P6_exact - phi_Kbar3),
            "P6_exceeds_Kbar_3": bool(phi_P6_exact > phi_Kbar3),
        },
        "explicit_P6_witness_distribution": {
            "vertices_order": [0, 1, 2, 3, 4, 5],
            "x": [frac(v) for v in xw],
            "x_numerator_over_201": [49, 21, 21, 49, 0, 61],
            "x_support": [0, 1, 2, 3, 5],
            "x_support_induced_subgraph": "P4 on {0,1,2,3} plus isolated vertex 5 = P4 disjoint-union K1",
            "xTx_M_x": frac(val),
            "comparison_to_1_over_3": "61/201 < 1/3 because 3*61=183 < 201",
            "implies": "q(P6) <= 61/201, so phi(P6) >= 201/61 > 3 = phi(Kbar_3)",
        },
        "verdict": {
            "monotonicity_violation": "phi(P6)=201/61=3.295081967213115 > 3 = phi(Kbar_3) while P6 <= Kbar_3 by the verified co-homomorphism; Vrana S3 is violated exactly.",
            "consequence": "P2-W22-MS-QUAD-47 is not a Vrana spectral point. Under gate v7 it fails check gate0.monotonicity.P6_le_Kbar_3. The candidate is refuted/withdrawn; PO-2 search cancelled by lead.",
            "status": "refuted (exact rational proof)",
            "gate_v7_failing_check": "gate0.monotonicity.P6_le_Kbar_3",
        },
        "support_enumeration_candidate_count_P6": len(cands),
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
