"""Check the finite mask gadgets and scalar comparisons using rational bounds."""
from fractions import Fraction as F
from itertools import product

lo, hi = F(55, 100), F(56, 100)
assert lo**3-2*lo**2-lo+1 > 0 > hi**3-2*hi**2-hi+1
assert 4*(1+3*hi) < F(330, 100)**2
assert lo > F(7, 10)**2 and 2*(1+F(7, 10)) > F(334, 100)
assert (4*(1+3*F(619, 1000)))**13 < 5**20
assert (2*(1+F(78, 100)))**13 > 5**10
assert F(78, 100)**2 < F(618, 1000)
assert 2236**2 < 5*1000**2 < 2238**2


def counts(axes):
    words = [(2*i,)+tuple(b*int(j == ax) for j in range(3))
             for i, ax in enumerate(axes) for b in (0, 1)]
    result = {}
    for mask in product(range(2), repeat=4):
        n = sum(all((x-y) % 7 in ((0, 1, 6) if z else (0,))
                    for x, y, z in zip(X, Y, mask)) for X in words for Y in words)
        assert n == 6+2*sum(mask[1+j] for j in axes)
        result[mask] = F(n, 6)
    return result


A, B = counts([0, 0, 1]), counts([0, 1, 2])
for j in range(5):
    assert sum(A[k] for k in A if sum(k) == j) == sum(B[k] for k in B if sum(k) == j)
for u in (lo, hi, F(1, 2)):
    for R, c in ((A, F(5, 9)), (B, F(1, 3))):
        actual = sum(z*z*u**sum(k)*(1-u)**(4-sum(k)) for k, z in R.items())
        assert actual == (1+u)**2+c*u*(1-u)
assert 6*7**3 < F(33, 10)**7
assert 6*2*17 < F(33, 10)**5
# exp(0.14) <= 1/(1-0.14)
assert 6*F(3, 2)*16**3 > (F(334, 100)/F(86, 100))**7
print("Both gadgets, 16 masks each, layer sums, moments and clique bounds OK")
