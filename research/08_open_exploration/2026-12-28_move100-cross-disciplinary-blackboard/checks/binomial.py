"""First binomial growth certificate. Run catalyst.py separately for the upper bound."""
from fractions import Fraction
from itertools import combinations

if not __debug__:
    raise RuntimeError("Assertions required")


def close(x, y):
    return all((a-b) % 7 in (0, 1, 6) for a, b in zip(x, y, strict=True))


def verify(pairs):
    for (z, x), (w, y) in combinations(pairs, 2):
        if close(z, w):
            assert x is not None and y is not None and (x-y) % 7 in (1, 6)
    return [sum(x == i for _, x in pairs) for i in [None, *range(7)]]


empty = [(0, 3), (1, 1), (2, 4), (3, 2)]
layers = [[(4, 0), (6, 0)], [(3, 0), (5, 1)], [(2, 6), (5, 2)],
          [(1, 6), (5, 3)], [(0, 5), (4, 4)], [(4, 5), (6, 5)], [(5, 6)]]
mixed = [(z, None) for z in empty] + [(z, i) for i, group in enumerate(layers)
                                      for z in group]
pure = [((i, j), i) for i in range(7) for j in (0, 2, 4)]
small = verify([((i,), i) for i in range(7)])
counts = [0]*8
for pairs, weight in [(mixed, 7), (pure, 2)]:
    for shift in range(7):
        values = verify([(z, None if i is None else (i+shift) % 7)
                         for z, i in pairs])
        for j in range(8):
            counts[j] += weight*(small[j]+values[j])
assert all(Fraction(value, 63) == Fraction(28, 9) for value in counts)
print("All 8 input labels have mean multiplicity 28/9.")
