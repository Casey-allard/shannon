"""Exact translation overlap and cycle bounds."""
from fractions import Fraction as F
from pathlib import Path
header, *rows = (Path(__file__).resolve().parents[1]/"data/cover372.txt").read_text().splitlines()
if not __debug__:
    raise RuntimeError("Assertions required")
D = int(header)
def digits(n):
    return tuple((n // 7**j) % 7 for j in range(5))
w = {digits(int(a)): int(b) for a, b in map(str.split, rows)}
assert len(w) == len(rows) == 933 and max(w.values()) == D
assert sum(w.values()) == 372*D
overlap = [0]*7**5
for x, a in w.items():
    for y, b in w.items():
        d = sum((u-v)%7 * 7**j for j, (u,v) in enumerate(zip(x,y)))
        overlap[d] += min(a,b)
assert min(overlap) == 15874126795045222498085
assert F(min(overlap),372*D) > F(17,1250)
for length, k in [(44,44),(466,1)]:
    assert 1 + F(16807,372)*F(1233,1250)**(length-1) < F(401,372)**k
assert 401*1000**5 < 3317**5
print("PASS overlap and cycle thresholds")
