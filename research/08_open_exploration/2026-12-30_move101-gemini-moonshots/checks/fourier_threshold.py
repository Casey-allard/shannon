"""Small exact type and numerical Fourier controls. No asymptotic inference."""
from cmath import exp
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import cos, isclose, pi, prod


def verify_masks(q, code):
    n = len(code[0])
    m = len(code)
    u = 1/(2*cos(pi/q))
    t = q/(1+2*u)
    eig = [(1+2*u*cos(2*pi*j/q))/(1+2*u) for j in range(q)]
    assert min(eig) > -1e-14 and isclose(sum(eig), t)
    values = {}
    for k in product(range(q), repeat=n):
        values[k] = abs(sum(exp(2j*pi*sum(a*b for a, b in zip(k, x))/q)
                            for x in code)/m)**2
    for z in (0, 0.25, 0.81, 1):
        series = sum(v*prod(z*eig[j] if j else 1 for j in k)
                     for k, v in values.items())
        masked = 0
        tilted = 0
        for mask in product(range(2), repeat=n):
            probability = prod(z if b else 1-z for b in mask)
            def entry(a, b):
                d = (a-b) % q
                return t if not d else t*u if d in (1, q-1) else 0
            pair = sum(prod(entry(a, b) for a, b, bit in zip(x, y, mask) if bit)
                       for x in code for y in code)/m**2
            masked += probability*pair
            tilted += probability*t**sum(mask)
        assert isclose(tilted, (1+z*(t-1))**n, rel_tol=1e-11)
        assert isclose(series, masked, rel_tol=1e-11)
        if z == 1:
            assert isclose(series, t**n/m, rel_tol=1e-11)
        if q == 5:
            assert isclose(series, 1, rel_tol=1e-11)


def verify_types():
    # All second-level shift choices after two separated first letters.
    for a, b in combinations_with_replacement(range(7), 2):
        noise = {(a, b), (b, a)}
        size = len(noise)
        expected = Counter()
        square = F(0)
        for shifts in product(range(7), repeat=2):
            paths = [(x, (s+y) % 7) for x, s in zip((0, 2), shifts)
                     for y in (0, 2, 4)]
            counts = Counter(((x+i) % 7, (y+j) % 7)
                             for x, y in paths for i, j in noise)
            expected.update(counts)
            square += sum(F(c, len(paths)*size)**2 for c in counts.values())
        mean = {z: F(c, 49*6*size) for z, c in expected.items()}
        for x, y in product(range(7), repeat=2):
            assert mean.get((x, y), 0) == F(sum((v+i) % 7 == x
                    for v in (0, 2) for i, j in noise), 14*size)
        variance = square - 49*sum(v*v for v in mean.values())
        assert 0 <= variance <= F(49, 2*size)


if __name__ == "__main__":
    verify_types()
    verify_masks(5, [(i, 2*i % 5, (j+i*i) % 5, 2*j % 5)
                     for i, j in product(range(5), repeat=2)])
    verify_masks(7, [(i, 2*i % 7, 3*i % 7) for i in range(7)])
    print("PASS: 28 exact type variances, mask tilt and Fourier sums on C5 and C7")
