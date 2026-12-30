"""Exact small controls for the first-split conditional mean, not the limit."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("enable assertions")


def check(q):
    letters = range(q)
    base = list(range(0, q-1, 2))
    # Three one-letter blocks. The second physical site depends on the first label.
    def word(labels, shifts):
        i, j, k = labels
        x, y, z = ((a+t) % q for a, t in zip(labels, shifts))
        return (x, z, y) if i else (x, y, z)

    paths = list(product(base, repeat=3))
    code = [word(p, (1, p[0], p[1])) for p in paths]
    boxes = {tuple((a+t) % q for a, t in zip(x, bits))
             for x in code for bits in product(range(2), repeat=3)}
    assert len(boxes) == 8*len(paths)
    # Unnormalized likelihood for a particular observation of positive binary channels.
    rows = [[1 + (a+i)**2 for a in letters] for i in range(3)]
    means = [F(sum(row), q) for row in rows]

    def likelihood(x):
        return rows[0][x[0]]*rows[1][x[1]]*rows[2][x[2]]

    for path in paths:
        shifts = (1, 2, 3)
        true = word(path, shifts)
        order = (0, 2, 1) if path[0] else (0, 1, 2)
        for other in paths:
            if path == other:
                continue
            k = next(i for i in range(3) if path[i] != other[i])
            outputs = [word(other, shifts[:k+1]+s)
                       for s in product(letters, repeat=2-k)]
            actual = F(sum(map(likelihood, outputs)), len(outputs))
            expected = F(1)
            bound = F(q)
            for j, i in enumerate(order):
                expected *= rows[i][outputs[0][i]] if j <= k else means[i]
                bound *= rows[i][true[i]] if j < k else means[i]
            assert actual == expected <= bound
    print(q, len(paths), "paths, all ordered splits checked")


for alphabet in (5, 7):
    check(alphabet)

# At root 10/3 the list threshold K=40 and rival base are exact.
assert 7*20**40 < 21**40 and 7*20**39 > 21**39
assert F(10, 3)*F(3, 7) == F(10, 7)
