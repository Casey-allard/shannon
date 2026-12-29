"""Check the paired-slice obstruction and the remaining finite price inequalities."""

from fractions import Fraction as F
from itertools import product


def vectors(k, total):
    if not k:
        if not total:
            yield ()
        return
    for i in range(max(0, total - 10 * (k - 1)), min(total, 10) + 1):
        for tail in vectors(k - 1, total - i):
            yield (i,) + tail


# Rotate the potentially unsaturated adjacent pairs to the first indices.
for budget, exceptions, minimum in [(21, 1, 39), (21, 2, 29), (22, 0, 29)]:
    survivors = 0
    best = 49
    for q in vectors(7, budget):
        u = [
            4 * k if j >= exceptions and k <= 5 else 49 * k // 10
            for j, k in enumerate(q)
        ]
        if sum(u) < 98:
            continue
        low = [max(0, 49 - sum(u[(i + k) % 7] for k in (1, 3, 5))) for i in range(7)]
        if any(low[i] + low[i - 1] > u[i - 1] for i in range(7)):
            continue
        best = min(
            best, max(98 - sum(u) + max(u), max(low[i] + low[i - 1] for i in range(7)))
        )
        survivors += 1
    print(budget, exceptions, survivors, best)
    assert best >= minimum
assert 39 + 29 - 49 > 49 * 3 // 10

t = F(13, 4)
bad = set()
for a, l, m in product(range(34), range(4), range(12)):
    if 10 * l + 3 * m > a or 9 * l + 7 * m > 9 * (70 - 2 * a):
        continue
    if a + l * (t * t - 10) + m * (t - 3) > t**3:
        bad.add((a, l, m))
assert bad == {(33, 3, 0), (33, 3, 1), (33, 2, 1), (33, 2, 2)}
print("Only exceptions before concentration", sorted(bad))
