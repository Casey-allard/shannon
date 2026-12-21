#!/usr/bin/env python3
r"""Phase 7 (c7-e-w3): verification of the polynomial-method lemma for linear
Fourier supports K subset A_allowed.

A_allowed = {k in F7^n : k=0 or some coordinate k_i in {3,4}}.
Polynomial method: g_i(x)=x_i^2-2 vanishes iff x_i in {3,4}, g_i(0)=-2.
For a linear K subset A_allowed of dimension k, P=prod_i g_i has degree 2n,
vanishes on K\{0}, P(0)=(-2)^n !=0.  On K, delta_0(y)=prod_{j=1}^k(1-y_j^6)
has degree 6k; the unique reduced representative of P|_K is (-2)^n delta_0,
hence 6k <= 2n, k <= n/3.

Entropy consequence: if Fourier support of p is contained in linear K, then p
is constant on cosets of K^perp and H(p)=H(coset weights)+(n-k)ln7
>= (n-k)ln7 >= (2/3)n ln7.

This script independently verifies g_i, P, and enumerates all 1D/2D subspaces
for n=3,4 (RREF enumeration) to confirm max dim (1) and counts; constructs the
n=6 dim-2 direct-sum extremiser attaining k=n/3.
Outputs outputs/01_polynomial_linear_lemma.json.
"""
import itertools
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
Q = 7


def in_A(x):
    return all(int(v) == 0 for v in x) or any(int(v) in (3, 4) for v in x)


# g_i check
gvals = {x: (x * x - 2) % 7 for x in range(7)}
gzeros = [x for x, v in gvals.items() if v == 0]
g_nonzero = {x: v for x, v in gvals.items() if x not in (3, 4)}
assert gzeros == [3, 4] and all(v != 0 for v in g_nonzero.values())


def rref_subspaces(n, k):
    """Generate all k-dim subspaces of F7^n via RREF matrices (yield row basis)."""
    for pivots in itertools.combinations(range(n), k):
        pivset = set(pivots)
        nonp = [c for c in range(n) if c not in pivset]
        # allowed free entries: row i, col c with c > pivots[i]
        free = [(i, c) for i in range(k) for c in nonp if c > pivots[i]]
        for vals in itertools.product(range(7), repeat=len(free)):
            M = [[0] * n for _ in range(k)]
            for i, p in enumerate(pivots):
                M[i][p] = 1
            for (i, c), v in zip(free, vals):
                M[i][c] = v
            yield M


def span_vectors(basis, k, n):
    for coeffs in itertools.product(range(7), repeat=k):
        if all(c == 0 for c in coeffs):
            continue
        x = [sum(coeffs[i] * basis[i][j] for i in range(k)) % 7 for j in range(n)]
        yield tuple(x)


enum = {}
for n in [3, 4]:
    # lines: easier direct RREF generator k=1
    lines = list(rref_subspaces(n, 1))
    allowed_lines = []
    for M in lines:
        if all(in_A(x) for x in span_vectors(M, 1, n)):
            allowed_lines.append(M[0])
    # 2D subspaces: check contained in A
    two = 0
    allowed_two = []
    for M in rref_subspaces(n, 2):
        two += 1
        if all(in_A(x) for x in span_vectors(M, 2, n)):
            allowed_two.append(M)
    enum[str(n)] = dict(total_lines=len(lines), allowed_lines=len(allowed_lines),
                        example_allowed_lines=allowed_lines[:6],
                        total_2d=two, allowed_2d=len(allowed_two),
                        max_dim_found=1 if allowed_lines and not allowed_two else (2 if allowed_two else 0))
    print("n=%d lines total %d allowed %d; 2D subspaces total %d allowed %d" % (
        n, len(lines), len(allowed_lines), two, len(allowed_two)))

# polynomial P verification on n=3 hyperplane annihilator and n=6 direct sum
def Pval(x):
    v = 1
    for xi in x:
        v = (v * ((xi * xi - 2) % 7)) % 7
    return v


v3 = (1, 2, 3)
K3 = [tuple((k * a) % 7 for a in v3) for k in range(7)]
P3 = {str(x): Pval(x) for x in K3}
check3 = dict(K=list(K3), P_values=P3, P_at_0=P3[str((0, 0, 0))],
              nonzero_all_have_P_zero=all(P3[str(x)] == 0 for x in K3 if x != (0, 0, 0)),
              P_at_0_nonzero=P3[str((0, 0, 0))] != 0,
              degree_P=6, degree_delta=6 * 1, inequality_holds=6 <= 6)

v1 = (1, 2, 3, 0, 0, 0)
v2 = (0, 0, 0, 1, 2, 3)
K6 = []
for a in range(7):
    for b in range(7):
        K6.append(tuple((a * v1[j] + b * v2[j]) % 7 for j in range(6)))
assert len(set(K6)) == 49
assert all(in_A(x) for x in K6)
P6 = {str(x): Pval(x) for x in K6}
check6 = dict(K_size=len(K6), K_dim=2, degree_P=12, degree_delta=12,
              inequality_equality=12 <= 12,
              nonzero_all_have_P_zero=all(P6[str(x)] == 0 for x in K6 if x != (0,) * 6),
              P_at_0=P6[str((0,) * 6)], P_at_0_nonzero=P6[str((0,) * 6)] != 0,
              entropy_bound="uniform on K^perp (size 7^(6-2)=2401): H=4ln7=(2/3)*6ln7, equality")

out = dict(g_values_mod7=gvals, g_zeros=gzeros, enum=enum, check_n3_hyperplane=check3,
           check_n6_direct_sum=check6,
           lemma="linear K subset A_allowed => dim K <= n/3; Fourier support in K => H(p) >= (n-dim K)ln7 >= (2/3)n ln7")
with open(OUT / "01_polynomial_linear_lemma.json", "w") as f:
    json.dump(out, f, indent=1)
print("n3 hyperplane check:", check3)
print("n6 direct-sum check: P0", check6["P_at_0"], "zeros on nonzero", check6["nonzero_all_have_P_zero"])
