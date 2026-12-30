"""Small controls for the Clifford representation and the simultaneous demand."""

from itertools import product
from math import cos, pi, sin, sqrt

if not __debug__:
    raise ValueError("Assertions required")

u = 1 / (2 * cos(pi / 7))
theta = 7 / (1 + 2 * u)


def letter(i):
    v = [1 / sqrt(theta)]
    for j in (1, 2):
        a = 2 * pi * j / 7
        r = sqrt(2 * (1 + 2 * u * cos(a)) / 7)
        v.extend([r * cos(i * a), r * sin(i * a)])
    return v


def left(v, mask, b):
    out = [v[0] * x for x in b]
    for j in range(4):
        bit = 1 << j
        for k, x in enumerate(b):
            # Cross the lower generators, then square if already present.
            parity = (k & (2 * bit - 1)).bit_count() + bool(mask & bit)
            out[k ^ bit] += (-1)**parity * v[j + 1] * x
    return out


def value(word, masks):
    b = [1.] + [0.] * 15
    for i, m in reversed(list(zip(word, masks))):
        b = left(letter(i), m, b)
    assert abs(sum(z*z for z in b) - 1) < 1e-12
    assert abs(sum(b)) <= 4 + 1e-12
    return sum(b)


def kernel(x, y):
    h = 1.
    for i, j in zip(x, y):
        if i != j:
            if (i - j) % 7 not in (1, 6):
                return 0.
            h *= u
    return h


for n in (1, 2):
    words = list(product(range(7), repeat=n))
    f = {x: [value(x, s) for s in product(range(16), repeat=n)] for x in words}
    q = {x: 1 + i % 11 for i, x in enumerate(words)}
    r = {x: q[x] / sum(q[y] for y in words if kernel(x, y)) for x in words}
    for x in words:
        assert abs(sum(f[x]) / 16**n - theta**(-n/2)) < 1e-12
        demand = 0.
        response = 0.
        for y in words:
            # Round f_y/4 using a common uniform threshold at all outcomes.
            # Integrate the squared correlation exactly between breakpoints.
            corr = sum(a*b for a, b in zip(f[x], f[y])) / 16**n
            assert abs(corr - kernel(x, y)) < 1e-12
            demand += r[y] * kernel(x, y)**2
            v = sum(f[x])
            t = 0.
            for b, a in sorted(zip(f[y], f[x])):
                end = .5 + b / 8
                response += r[y] * (end - t) * (v / 16**n)**2
                v -= 2 * a
                t = end
            response += r[y] * (1 - t) * (v / 16**n)**2
        assert 0 < demand <= 1 + 1e-12
        assert 16 * response >= demand - 1e-12
    print(n, len(words)**2, "Gram entries and rounded demands OK")
