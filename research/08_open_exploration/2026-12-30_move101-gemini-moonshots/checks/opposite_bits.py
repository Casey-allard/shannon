"""Exact probability enumeration with rational parameters and Q(sqrt(3))."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def mul(x, y):
    a, b = x
    c, d = y
    return a*c + 3*b*d, a*d + b*c


def law(x, r, correlation):
    out = defaultdict(lambda: (0, 0))
    for u, flip, noise in product(range(2), repeat=3):
        v = u ^ flip
        z = ((x+u-v) % 7, v ^ noise)
        f = r if flip else (1-r[0], -r[1])
        p = (1 + (1-2*noise)*correlation) * F(1, 4)
        out[z] = tuple(a + p*b for a, b in zip(out[z], f))
    assert tuple(map(sum, zip(*out.values()))) == (1, 0)
    return out


def check(r, correlation):
    d, extra = mul(r, (1-r[0], -r[1]))
    assert extra == 0
    t = correlation**2
    expected = (d*(3+t)/4, (1-2*d)/4, d*(1-t)/8, 0)
    for x, y in product(range(7), repeat=2):
        first = law(x, r, correlation)
        second = law(y, (1-r[0], -r[1]), correlation)
        matched = [mul(first[z], second[z]) for z in first]
        assert tuple(map(sum, zip(*matched))) == (expected[min(abs(x-y), 7-abs(x-y))], 0)
    return expected


def corners():
    words = set(product(range(7), repeat=3))
    for v in product((-1, 0, 1), repeat=3):
        if not any(v):
            continue
        line = {tuple(a*x % 7 for x in v) for a in range(7)}
        for u in product(range(2), repeat=3):
            box = {tuple((x-y) % 7 for x, y in zip(u, b)) for b in product(range(2), repeat=3)}
            if tuple(x % 7 for x in v) in box:
                assert box <= words and len(box & line) == 2


if __name__ == "__main__":
    assert check((F(1, 2), F(-1, 6)), F(1)) == (F(1, 6),)*2 + (0, 0)
    for bias in (F(1, 3), F(1, 5)):
        for c in (F(0), F(2, 3), F(1)):
            check((bias, 0), c)
    corners()
    print("7 channel checks x 49 input pairs and three-letter corner lines passed")
