"""Exact checks for REVERSE_PATH.md. No floating-point transcendental calls."""
from fractions import Fraction as F
from itertools import combinations, product


def log_bounds(x):
    """Log via 2 atanh((x-1)/(x+1)), enclosing the omitted positive tail."""
    if x < 1:
        lo, hi = log_bounds(1/x)
        return -hi, -lo
    t = (x-1)/(x+1)
    n = 80
    s = 2*sum(t**j/j for j in range(1, 2*n, 2))
    return s, s + 2*t**(2*n+1)/((2*n+1)*(1-t*t))


# 2 cos(pi/7) is the largest root, isolated on the increasing branch.
lo, hi = F("1.8019377"), F("1.8019378")
def poly(x):
    return x**3 - x**2 - 2*x + 1


assert lo**2 > 3 and poly(lo) < 0 < poly(hi)
for j in range(1, 7):
    assert any(j*i % 7 in (3, 4) for i in (1, 2, 3))

h0 = [2*x/3 for x in log_bounds(F(7))]
h1 = [sum(p*log_bounds(1/p)[i] for p in (F(7,8), F(1,16), F(1,16)))
      for i in (0, 1)]
ell_hi = log_bounds(7*hi/(hi+2))[1] - log_bounds(lo-1)[0]/8
rate_lo = log_bounds(F("3.2588588840205"))[0]
assert h1[1] < rate_lo < ell_hi < h0[0]
cost_hi = (h0[1]-rate_lo)*(ell_hi-h1[0])/(h0[0]-h1[1])
assert cost_hi < F("0.10611") < -log_bounds(F("0.8993"))[1]
assert F("0.10611") < (log_bounds(F(5))[0]-ell_hi)/2
print("b < 0.10611, capture > 0.8993, strict peak saving")

# Check all 3-letter paths for the example with a nonseparated reverse set.
words = set()
for digits in product((0, 2, 4), repeat=3):
    state = 0
    emitted = []
    for d in digits:
        x = (state+d) % 7
        emitted.append(x)
        state = (x-d//2) % 7
    words.add(tuple(emitted))
    for d, x in reversed(list(zip(digits, emitted))):
        s = (x-state) % 7
        assert 2*s == d
        state = (x-2*s) % 7
    assert state == 0
assert len(words) == 27
for left, right in combinations(words, 2):
    assert any((a-b) % 7 in (2, 3, 4, 5) for a, b in zip(left, right))
print("27 paths, all reverse transitions and 351 word pairs checked")

# A working terminal-state control with repeated forward and reverse labels.
def potential(x, y):
    return 0 if x % 7 else (2 if y % 7 else 1)


for (a, b), (c, d) in combinations(product((0, 2, 4), repeat=2), 2):
    for x, y in product((-1, 0, 1), repeat=2):
        old = potential(x-a+c, y)
        new = potential(x, y-b+d)
        assert old <= new and not (old == new == 1)
print("nine-label subgroup control passes")
