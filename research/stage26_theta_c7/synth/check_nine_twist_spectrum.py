"""Independent exact transform of the 18-coefficient nine-layer certificate."""

from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import isqrt

import numpy as np


def main():
    weights = [83, 60, 33, 20, 15, 18, 29, 11, 17, 12, 11, 5, 12, 5, 1, 8, 8, 10]
    pairs = list(combinations_with_replacement(range(4), 2))
    # Build each class from physical ternary differences and their nine images.
    blocks = {}
    for v in product((0, 1, 6), repeat=6):
        if not any(v):
            continue
        orbit = []
        keys = set()
        p = v
        for _ in range(9):
            orbit.append(p)
            mag = [min(t, 7-t) for t in p]
            keys.add(tuple(pairs.index(tuple(sorted(pair))) for pair in zip(mag[:3], mag[3:])))
            u, w = p[:3], p[3:]
            p = (2*u[2] % 7, *u[:2], 2*w[2] % 7, *w[:2])
        assert p == v
        blocks.setdefault(tuple(sorted(keys)), set()).update(orbit)
    f = np.zeros((7,)*6, dtype=np.int64)
    f[(0,)*6] = 398
    for group, w in zip(sorted(blocks), weights, strict=True):
        for v in blocks[group]:
            assert f[v] == 0
            f[v] = w
    assert f.sum() == 62426 and np.count_nonzero(f) == 5833
    # Invariance under scaling makes each ordinary Fourier value an integer.
    coordinates = np.indices(f.shape)
    assert np.array_equal(f, f[tuple((3*coordinates) % 7)])
    prime = 998244353
    assert all(prime % t for t in range(2, isqrt(prime) + 1))
    omega = pow(3, (prime-1)//7, prime)
    assert omega != 1 and pow(omega, 7, prime) == 1
    matrix = np.array([[pow(omega, j*k, prime) for k in range(7)] for j in range(7)], dtype=np.int64)
    # Every length-seven dot product fits a signed 64-bit integer before reduction.
    assert 7*(prime-1)**2 < 2**63 and 2*f.sum() < prime
    transformed = f
    for axis in range(6):
        rows = np.moveaxis(transformed, axis, -1)
        transformed = np.moveaxis((rows @ matrix) % prime, -1, axis)
    # A negative integer in [−mass,−1] would reduce to a residue above mass.
    assert transformed.size == 117649 and transformed.min() == 0 and transformed.max() == f.sum()
    theta_upper = Fraction(7**6*398, int(f.sum()))
    assert theta_upper == Fraction(9751, 13) and theta_upper / Fraction(135, 31) < 173
    print(f'{transformed.size} Fourier coefficients checked, theta <= {theta_upper}, layer size <= 172')


if __name__ == '__main__':
    main()
