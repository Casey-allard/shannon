"""Reject 22 labels in the square by forced cyclic strip orientations."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

n = 7
rows = [
    r
    for r in product(range(3), repeat=n)
    if all(r[i] + r[i - 1] <= 2 for i in range(n))
]


@lru_cache(None)
def after(r):
    return [
        s for s in rows if all(r[i] + r[i - 1] + s[i] + s[i - 1] <= 2 for i in range(n))
    ]


def norm(r):
    return min(t[j:] + t[:j] for j in range(n) for t in [r, r[::-1]])


def boards(p, cost):
    if len(p) == n:
        if cost == 22 and p[0] in after(p[-1]):
            yield p
        return
    for s in after(p[-1]):
        total = cost + sum(s)
        if 2 * total + (7 - len(p)) * 7 - sum(s) - sum(p[0]) >= 44:
            yield from boards(p + [s], total)


def reject(p):
    # Any fully occupied two-row or two-column strip is a 7-cycle.
    strips = []
    for transpose in (False, True):
        for i in range(7):
            r = [
                (j, k) if transpose else (k, j)
                for j in range(7)
                for k in (i, (i + 1) % 7)
            ]
            cells = [(x, y) for x, y in r if p[x][y]]
            if len(cells) == 7:
                assert all(p[x][y] == 1 for x, y in cells)
                strips.append(cells)

    def explore(d, k):
        if k == len(strips):
            return False
        for a in [1, -1] if k else [1]:
            for b in range(7) if k else [0]:
                e = d.copy()
                for x, cell in enumerate(strips[k]):
                    z = (a * x + b) % 7
                    if e.setdefault(cell, z) != z:
                        break
                    if any((z - e[t]) % 7 not in (1, 6) for t in near[cell] if t in e):
                        break
                else:
                    if not explore(e, k + 1):
                        return False
        return True

    return explore({}, 0)


near = {
    (i, j): [
        ((i + x) % 7, (j + y) % 7) for x, y in product(range(-1, 2), repeat=2) if x or y
    ]
    for i, j in product(range(7), repeat=2)
}
count = Counter()
for a in rows:
    if max(a) > 1 or norm(a) != a or sum(a) < 4:
        continue
    for p in boards([a, tuple(1 - x for x in a)], 7):
        count[reject(p)] += 1
print(count)
assert count == Counter({True: 19539})
# A witness at 21: three separated rows with the column as label.
witness = [(r, j, j) for r in (0, 2, 4) for j in range(7)]
assert all(
    (a - b) % 7 in (1, 6)
    for r, i, a in witness
    for s, j, b in witness
    if (r, i) in near[s, j]
)


for k, total, ind, bound in [(2, 21, 10, F(3193, 1000)), (3, 73, 33, F(3267, 1000))]:
    values = [
        (F(c, 7) * bound + b, c, b)
        for c in range(total + 1)
        for b in range(ind + 1)
        if c + 2 * b <= total and 3 * c + 7 * b <= 7 * ind
    ]
    m, c, b = max(values)
    print(k, c, b, m, bound**k)
    assert m < bound**k
