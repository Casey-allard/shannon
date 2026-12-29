"""Verify all punctures for the degree-five forest example."""

from overlaps import proposal, validate
import numpy as np
from itertools import product, combinations


def small(x, t):
    return np.abs((x + 3) % 7 - 3) <= t


O = np.array(list(product(range(7), repeat=4)))
V = O[small(O, 2).all(1)][1:]
D = np.array(
    [
        (a, b)
        for a, b in product(range(-3, 4), repeat=2)
        if abs(a) <= 2 and abs(a) + abs(b) <= 3 and (a, b) != (0, 0)
    ]
)


def masks4(H):
    a, b = (V @ H).T
    B = np.zeros((7,) * 4, bool)
    B[tuple(V[small(np.stack([b, a + b, a - b]), 2).all(0)].T)] = 1
    W = np.zeros_like(B)
    W[
        tuple(
            (((np.vstack([D @ H.T, [0] * 4]))[:, None, :] + O[small(O, 1).all(1)]) % 7)
            .reshape(-1, 4)
            .T
        )
    ] = 1
    return W, B


H = np.array([(2, 2), (2, 5), (3, 1), (3, 6), (1, 3)])
for h in H:
    for c in [1, 2]:
        a, b = h * c
        assert not small(np.array([b, a + b, a - b]), 2).all()
for J in combinations(H, 4):
    P = np.array(J)
    assert not small(D @ P.T, 1).all(1).any()
    W, B = masks4(P)
    Z = np.argwhere(B)
    idx = 7 ** np.arange(3, -1, -1)
    reps = Z[Z @ idx < (-Z % 7) @ idx]
    validate(*proposal(W, B, reps, False))
