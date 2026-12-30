"""Rational lower certificate for sums of eleven seventh roots."""
from fractions import Fraction as F
from math import comb


def cubic(x):
    # Minimal polynomial of 2 cos(2 pi j / 7) for j = 1,2,3.
    return x**3 + x**2 - 2*x - 1


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for j in range(n + 1):
            for tail in compositions(n - j, k - 1):
                yield (j,) + tail


scale = 10**9
lower = [1246979603, -445041868, -1801937736]
for a in lower:
    assert cubic(F(a, scale)) * cubic(F(a+1, scale)) < 0


def squared_lower(v):
    diagonal = scale * sum(k*k for k in v)
    return diagonal + sum(
        lower[d-1] * sum(k*v[(j+d) % 7] for j, k in enumerate(v))
        for d in (1, 2, 3)
    )


values = [(squared_lower(v), v) for v in compositions(11, 7)]
assert len(values) == comb(17, 6)
minimum, witness = min(values)
r = F(1878, 100000)
assert F(minimum, scale) > r
b_hi = -F(lower[2], scale)
theta_hi = 7*b_hi/(b_hi+2)
price = (121-r)/(11-r)
assert price > F("11.0171") > F("11.00692") > theta_hi**2
assert price**4 < 7**5
# For k eleven-way choices and 2k physical outputs, the combined tag cost
# t + 9r_checks must exceed k/2200.
assert (price / theta_hi**2)**2200 > 7
print(len(values), "histograms, least lower numerator", minimum, "over", scale, witness)
print("price > 11.0171, theta squared < 11.00692")

# Lower witness from the user's ten-square torus diagram, in label order.
from itertools import combinations

square = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1),
          (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
for x, y in combinations(square, 2):
    assert any((a-b) % 7 in (2, 3, 4, 5) for a, b in zip(x, y))
print("ten-square torus witness: 45 pairs separated")
