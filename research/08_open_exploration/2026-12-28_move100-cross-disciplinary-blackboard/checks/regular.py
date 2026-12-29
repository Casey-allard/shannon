"""Local tests for the connected high-girth control. Run on Wick with --all."""

from pathlib import Path
import sys
import overlaps
from overlaps import unit, cosines
import numpy as np
from itertools import permutations, product


def d(x):
    return min(x % 7, -x % 7)


Q = list(product(range(7), repeat=2))
D = [x for x in Q if d(x[0]) <= 2 and d(x[0]) + d(x[1]) <= 3]
A = [(r, s) for r, s in Q if max(d(s), d(r + s), d(r - s)) <= 2]


def attached(h, n):
    idx = 7 ** np.arange(2 * n - 1, -1, -1)

    def power(X):
        return np.array([sum(t, ()) for t in product(X, repeat=n)])

    def orbit(x):
        return [
            x.reshape(-1, n, 2)[:, p, :].reshape(-1, 2 * n)
            for p in permutations(range(n))
        ]

    def canon(x):
        return x[
            np.logical_and.reduce(
                [(x @ idx <= (s * z % 7) @ idx) for z in orbit(x) for s in (1, -1)]
            )
        ]

    E = canon(power(D))
    E = E[np.abs((E @ (h * n) + 3) % 7 - 3) <= 1]
    W = np.zeros(7 ** (2 * n), int)
    C = power(A)
    for i in range(-2, 3):
        W[((C + i * np.array(h * n)) % 7) @ idx] += 1
    assert W[0] == 1
    W[0] = 0
    X = power(Q)
    L = canon(X[W == 0])
    return E, L, orbit


def attached_proof():
    lines = Path(__file__).with_name("regular_basis.txt").read_text().splitlines()
    assert len(lines) == 3
    for (h, n, size), line in zip(
        [((2, 2), 2, 65), ((3, 1), 2, 65), ((2, 2), 3, 499)], lines
    ):
        I = list(map(int, line.split()))
        E, L, orbit = attached(h, n)
        assert (
            len(E) == len(I) == len(set(I)) == size and min(I) == 0 and max(I) < len(L)
        )
        R = [E @ z.T % 7 for z in orbit(L[I])]
        M = sum(np.cos(2 * np.pi * np.arange(7) / 7)[r] for r in R) / len(R)
        scale = 10**11
        Y = np.array(
            [[int(x) for x in row] for row in np.rint(np.linalg.inv(M) * scale)],
            dtype=object,
        )
        N = sum(np.array(cosines, dtype=object)[r] for r in R)
        den = scale * len(R) * unit
        e = max(
            abs(Y @ N - den * np.eye(size, dtype=object)).sum(axis=1)
            + 2 * len(R) * size * abs(Y).sum(axis=1)
        )
        col = Y[:, 0]
        assert e < den and min(col) * (den - e) > e * max(abs(col))
        print(h, n, size, "positive orbit masses", flush=True)


Q0 = np.array([(2, 2), (2, 5), (3, 1), (3, 6)])
assert all(sum(d(int(y)) > 1 for y in Q0 @ x) >= 2 for x in D[1:])
assert (1, 6) in D and (6, 1) in D and (Q0 @ np.array([1, 6]))[0] == 14
for h in Q0:
    for j in (1, 2):
        a, b = j * h
        assert max(d(int(v)) for v in (b, a + b, a - b)) > 2
print("No private incidence. Alternating deviations cancel.")
if "--all" in sys.argv:
    attached_proof()
    for i in (0, 2):
        overlaps.validate(*overlaps.positive(i, i, Q0), Yscale=500000)
    print("All local control certificates verified")
