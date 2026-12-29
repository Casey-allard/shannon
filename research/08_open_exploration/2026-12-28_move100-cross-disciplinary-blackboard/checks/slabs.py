"""Arithmetic in SLABS.md. Run phase_rows.py separately for the square bound."""

from collections import Counter
from itertools import combinations_with_replacement, product

if not __debug__:
    raise RuntimeError("Assertions required")

rows = set()
seen = 0
for comp in combinations_with_replacement(range(7), 9):
    seen += 1
    d = [comp.count(i) for i in range(7)]
    r = tuple(4 + d[(i+1) % 7] + d[(i+2) % 7] for i in range(7))
    assert sum(r) == 46
    assert all(
        sum(r[(i+j) % 7] for j in (0, 2, 4)) == 21 - d[i] for i in range(7)
    )
    if sum((3*x+6)//7 for x in r) <= 21:
        rows.add(r)
hist = Counter(max(r[i-1]+r[i] for i in range(7)) for r in rows)
assert seen == 5005 and hist == {14: 84, 15: 42, 16: 70, 17: 21}
print("PASS", seen, "compositions,", len(rows), "row profiles", hist)

for total in range(7):
    for comp in combinations_with_replacement(range(7), total):
        sizes = [14 - comp.count(i) for i in range(7)]
        heavy = {i for i, x in enumerate(sizes) if x >= 13}
        uncovered = set(range(7)) - heavy - {(i+1) % 7 for i in heavy}
        assert len(heavy) >= 4 and min(sizes) >= 8
        for x in uncovered:
            assert any(
                {(x+i) % 7 for i in pair} <= heavy
                for pair in ((1, 2), (-2, -3))
            )
            if len(uncovered) > 1 or min(sizes) <= 10:
                assert all(sizes[i] == 14 for i in heavy)
maps = [tuple((s*i+b) % 7 for i in range(7)) for s,b in product((-1,1),range(7))]
for a in maps:
    for b in maps:
        if a != b:
            assert sum({a[i-1],a[i]} == {b[i-1],b[i]} for i in range(7)) <= 1
assert 2 * 158 > 7 * 45 and 157 * 100000 < 49 * 325855
print("PASS coverage, dihedral agreement, thresholds")
