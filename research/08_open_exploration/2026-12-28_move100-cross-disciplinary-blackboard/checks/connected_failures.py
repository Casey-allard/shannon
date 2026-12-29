"""Integer inequalities used for connected sets of depth-16 failures."""
from fractions import Fraction as F
from math import comb
from itertools import product
from flexible import port

if not __debug__:
    raise RuntimeError("assertions required")

# T < 4, four child rows. A triple needs two small messages.
assert max(4*t + comb(4-t, 2)*4**2 for t in range(5)) <= 100
small = F(1, 50000)
for depth in range(6, 14):
    small = 100*small**2
assert small == F(1, 100 * 500**256)
# Candidate roots within distance three, l >= v/264. e < 3.
base = 3 * 1331 * 264 * 4 * small
assert base * 300**264 < 1
assert F(32, 34) + F(1, 22) < 1
print("Connected-set tail <= 3^(-v), closure slack", 1-F(32, 34)-F(1, 22))

for x in product((-1, 0, 1), repeat=3):
    if any(x):
        assert sum(abs(y) >= 2 for y in port(x)) >= 2
for x, y in product((-1, 0, 1), repeat=2):
    if x or y:
        assert abs(x+y) == 2 or (2*x+4*y) % 7 not in (0, 1, 6)
