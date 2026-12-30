"""Reproduce the path comparison and the all-orientation counterexample."""
from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path


def cubic(x):
    return x**3 - x**2 - 2*x + 1


# Largest root 2 cos(pi/7). The other two are in (-2,0) and (0,1).
lo, hi = F("1.801937735"), F("1.801937736")
assert cubic(-2) < 0 < cubic(0) and cubic(1) < 0
assert cubic(lo) < 0 < cubic(hi)
g2, g3 = lo-1, lo*(2-hi)
g3_hi = hi*(2-lo)
assert g3_hi/(1+g3_hi) < F("0.3")
r = g3**2
assert 7*r/(3+7*r) > F("0.22")
cut = 2*r*g2/(7*(1+r*g2))
assert F("0.02647") < cut < F("0.22")/7
t_hi = 7*hi/(hi+2)
s_lo = F("2.23606797")
assert s_lo**2 < 5
gap = 1-(1+s_lo)/t_hi
assert gap < F("0.02460") < cut
print("cut above", float(cut), "threshold below", float(gap))

# Kernel of rows (1,0,1,1,3) and (0,1,2,4,1).
C = {((-a-b-3*c) % 7, (-2*a-4*b-c) % 7, a, b, c)
     for a,b,c in product(range(7), repeat=3)}
assert len(C) == 343
far = {2,3,4,5}
for v in C:
    assert not any(v) or far.intersection(v)
for i in range(5):
    for d in far:
        v = next(v for v in C if v[i] == d and not far.intersection(v[:i]+v[i+1:]))
        assert {tuple((a+b) % 7 for a,b in zip(x,v)) for x in C} == C
print("343 words, 20 contact translations")

root = Path(__file__).resolve().parents[4]
witness = root / "external/c7_proof_bundle/certificates/witness_k4_108.json"
words = json.loads(witness.read_text())["words"]
assert len(words) == 108 and all(len(w)==4 and all(x in range(7) for x in w) for w in words)
for x,y in combinations(words,2):
    assert any((a-b) % 7 in far for a,b in zip(x,y))
assert 3*108**6 > 343**5
print("five copies", 343**5, "rearranged", 3*108**6)
