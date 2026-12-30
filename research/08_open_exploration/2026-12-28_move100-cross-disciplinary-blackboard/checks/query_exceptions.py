"""Endpoint checks for the cubic estimate and exponent ratio."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("enable assertions")

for q in (5, 7):
    for s in (Q(0), Q(2, 99*(q-2))):
        b = (2+(q-2)*s)/q
        for j in range(1, q+1):
            for support in combinations(range(q), j):
                hits = min(len(set(pair).intersection(support))
                           for pair in combinations(range(q), 2))
                assert hits == max(0, j-q+2)
                assert (s*j+(1-s)*hits)/j**3 <= b/q**2
print("Cubic bound verified at all ordered simplex vertices and endpoints")
r = run_path(str(Path(__file__).with_name("field_squares.py")))
log = r["log"]
G, C = log(Q(7))[0], log(r["hi"])[1]
assert C/(2*G-C) < Q("0.446")
assert Q("0.011664")/(2*G-C) < Q("0.01")
assert r["hi"]**100 < 6**98
print("Adaptive tree exception exponent ratio below 0.446")
