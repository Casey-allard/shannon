"""Seat alpha verification 5 (zero shared code): a non-integral 2-adic fitting matrix of C_5
whose one-copy count is 2 = alpha(C_5), below the fractional Haemers value 2.5.
A fits C_5 (zeros on the five non-adjacent pairs), every diagonal entry has 2-adic valuation 2,
and the 2-adic valuations of its Smith invariant factors are (0,0,3,3,4): two are <= 2.
M = A/4 has unit-size diagonal and non-integral edge entries.
Smith form computed by sympy over Z; determinantal divisors cross-checked by brute-force minors.
"""
import itertools
from math import gcd
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
A = [[12, -112, 0, 0, -2], [-2, 20, -1, 0, 0], [0, -80, 4, -80, 0], [0, 0, 1, 4, -5], [-48, 0, 0, 0, 4]]
def v2(a):
    a = abs(int(a)); assert a
    v = 0
    while a % 2 == 0: a //= 2; v += 1
    return v
for i in range(5):
    assert v2(A[i][i]) == 2
    for j in range(5):
        if i != j and (i - j) % 5 not in (1, 4): assert A[i][j] == 0
S = smith_normal_form(sp.Matrix(A), domain=sp.ZZ)
e_sympy = sorted(v2(S[i, i]) for i in range(5))
# determinantal divisors by brute force
D = [0]
M = sp.Matrix(A)
for r in range(1, 6):
    g = 0
    for rows in itertools.combinations(range(5), r):
        for cols in itertools.combinations(range(5), r):
            g = gcd(g, int(M.extract(list(rows), list(cols)).det()))
    D.append(v2(g))
e_minor = [D[r] - D[r - 1] for r in range(1, 6)]
print("2-adic Smith valuations: sympy", e_sympy, " minors", e_minor)
assert e_sympy == e_minor == [0, 0, 3, 3, 4]
count = sum(1 for e in e_sympy if e <= 2)
hinge = {j: sum(max(j - e, 0) for e in e_sympy) for j in range(3, 9)}
print("one-copy count #{e<=2} =", count, "(alpha(C5)=2, fractional Haemers 2.5, minrank 3)")
print("wall check sum (j-e)_+ >= 2.5 (j-2):", {j: (h, 2.5 * (j - 2)) for j, h in hinge.items()})
assert count == 2 and all(h >= 2.5 * (j - 2) for j, h in hinge.items())
print("ALL CHECKS PASS")
