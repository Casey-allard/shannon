"""Verify the all-cuts obstruction with integer arithmetic."""
import json
from fractions import Fraction as F
from pathlib import Path

root = Path(__file__).resolve().parents[4]
words = json.loads((root/"external/c7_proof_bundle/certificates/witness_k5_367.json").read_text())["words"]
assert len(words) == 367
assert all(len(x) == 5 and set(x) <= set(range(7)) for x in words)


def profiles(code):
    n = len(code[0])
    masks = range(1 << n)
    hist = [0]*len(masks)
    for x in code:
        for y in code:
            hist[sum(1 << j for j, (a, b) in enumerate(zip(x, y))
                     if (a-b) % 7 in (2, 3, 4, 5))] += 1
    assert hist[0] == len(code)
    return [sum(hist[d] for d in masks if not d & ~s) for s in masks]


counts = profiles(words)
mins = [min(c for i, c in enumerate(counts) if i.bit_count() == j) for j in range(6)]
assert mins == [367, 3703, 10331, 24689, 57721, 134689]
# u is the unique root in (1/2, 3/5), where the polynomial decreases.
v = F(5549, 10000)
assert v**3-2*v*v-v+1 > 0 and 7/(1+2*v) < F(3318, 1000)
for j, c in enumerate(mins):
    assert F(c, 367) >= F(3318, 1000)**j * F(1001, 1000)**(80*j*(5-j)-19*j)
ten = [(0,0),(0,3),(1,5),(2,1),(2,3),(3,6),(4,4),(5,0),(5,2),(6,5)]
assert profiles(ten)[2] == 42
print("Verified ten-word split, 367 words, all 32 masks and six bounds", mins)
