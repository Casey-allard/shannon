"""Six-letter rank-three quotients with no nonzero ternary kernel vector."""

from pathlib import Path
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions required")
import numpy as np
from itertools import product

F = range(7)
Q = np.array(list(product(F, repeat=3)))
idx = np.array([49, 7, 1])
P = Q[Q @ idx < (-Q % 7) @ idx]


def mask(z):
    return int.from_bytes(np.packbits(z, bitorder="little").tobytes(), "little")


J = np.abs((P @ Q.T + 3) % 7 - 3) <= 1
slabs = list(map(mask, J))


def gen():
    A = Q[(np.abs((Q + 3) % 7 - 3) <= 1).all(axis=1)]
    V = P[~(np.abs((P + 3) % 7 - 3) <= 1).all(axis=1)]
    for u in V:
        if not u[0] <= u[1] <= u[2] <= 3:
            continue
        B = np.unique(
            ((A[:, None, :] + np.arange(-1, 2)[None, :, None] * u) % 7).reshape(-1, 3),
            axis=0,
        )
        T = np.zeros(343, bool)
        T[B @ idx] = True
        for j, v in enumerate(V):
            if T[v @ idx] or tuple(sorted(abs((v + 3) % 7 - 3))) < tuple(u):
                continue
            C = np.unique(
                ((B[:, None, :] + np.arange(-1, 2)[None, :, None] * v) % 7).reshape(
                    -1, 3
                ),
                axis=0,
            )
            W = np.zeros(343, bool)
            W[C @ idx] = True
            for w in V[j + 1 :]:
                if W[w @ idx] or tuple(sorted(abs((w + 3) % 7 - 3))) < tuple(u):
                    continue
                Z = W.copy()
                for t in (-1, 1):
                    Z[((C + t * w) % 7) @ idx] = True
                mask0 = mask(~Z)
                yield u, v, w, Z, all(s & mask0 for s in slabs)


from itertools import permutations

I = np.eye(3, dtype=int)


def orbit(cols):
    C = np.vstack([I, *cols])

    def key(U):
        return tuple(sorted(min(tuple(a), tuple(-a % 7)) for a in U))

    orbit = set()
    for a, b, c in permutations(C, 3):
        R = np.stack((np.cross(b, c), np.cross(c, a), np.cross(a, b)), axis=1)
        det = int(a @ R[:, 0]) % 7
        if not det:
            continue
        U = C @ R * pow(det, -1, 7) % 7
        for s in product((1, -1), repeat=3):
            orbit.add(key(U * s % 7))
    return orbit


from fractions import Fraction

unit = 10**9
vcos = [unit, 623489802, -222520934, -900968868, -900968868, -222520934, 623489802]


def poly(x):
    return 8 * x**3 + 4 * unit * x**2 - 4 * unit**2 * x - unit**3


assert all(poly(x - 2) * poly(x + 2) < 0 for x in vcos[1:4])
c = -vcos[3] - 2
T = Fraction(7 * c, unit + c)
assert T**6 / 343 > Fraction(3887, 1000)


def certify(Z, coeff):
    offsets = P[Z[P @ idx]]
    assert len(coeff) == len(offsets)
    diagonal = 10**6 + 100
    phases = (Q @ offsets.T % 7).tolist()
    assert (
        min(
            diagonal * unit + sum(w * vcos[j] - 2 * abs(w) for w, j in zip(coeff, row))
            for row in phases
        )
        > 0
    )
    assert 0 < Fraction(343 * diagonal, diagonal + sum(coeff)) < Fraction(3389, 1000)
    return Fraction(343 * diagonal, diagonal + sum(coeff))


models = [[(0, 1, 2), (2, 1, 0), (3, 4, 3)], [(0, 1, 2), (2, 1, 3), (3, 4, 5)]]
table = Path(__file__).with_suffix(".txt").read_text().splitlines()
assert len(table) == len(models)
proofs = []
for model, line in zip(models, table):
    C = np.vstack([I, *model])
    sums = np.array(list(product((-1, 0, 1), repeat=6))) @ C % 7
    assert (sums @ idx == 0).sum() == 1
    Z = np.zeros(343, bool)
    Z[sums @ idx] = True
    price = certify(Z, list(map(int, line.split())))
    print(int(sum(Z)), price)
    proofs.append((orbit(model), Z.sum()))
counts = Counter()
for u, v, w, Z, needs in gen():
    if not needs:
        counts[0] += 1
        continue
    B = tuple(sorted(map(tuple, np.vstack((I, u, v, w)))))
    assert any(B in S and z == Z.sum() for S, z in proofs)
    counts[int(Z.sum())] += 1
print(counts)
assert counts[299] == 24 and counts[307] == 14
