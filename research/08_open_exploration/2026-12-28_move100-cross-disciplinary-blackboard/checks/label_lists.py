"""Exact constants, list constraints, and tiling."""
from fractions import Fraction
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("enable assertions")

Z = range(7)


def constants():
    # R=7^(4/7), d=floor(3n/200), t=floor(4n/7).
    b = Fraction(1071, 1000)
    z = Fraction(35, 1000)
    P = sum(z**j for j in Z)
    assert 7*z**6 < 1
    assert P**600 < b**1400*z**21
    assert 7**4*b**7 < Fraction(3257, 1000)**7
    assert 3**7 < 7**4
    assert 3**(84*7) < 7**(83*4)
    print("Rate constants and affine list bound OK")


def example():
    # H(x,y) = y-2x. K is parameterized by x, section (0,label).
    J = set(product((-1, 0, 1), repeat=2))
    shifts = {h: {a % 7 for a, b in J if (b-2*a) % 7 == h} for h in Z}
    assert shifts[0] == {0}
    assert sum(map(len, shifts.values())) == 9
    assert (1, 2) not in J

    def physical(u, a):
        return a, (u+2*a) % 7

    def separated(x, y):
        return any((i-j) % 7 in (2, 3, 4, 5) for i, j in zip(x, y))

    for u, v, a, b in product(Z, repeat=4):
        if (u, a) != (v, b):
            assert (separated(physical(u, a), physical(v, b))
                    == ((b-a) % 7 not in shifts[(v-u) % 7]))
    # Count normalized sections, fixing the kernel translation at label 0.
    def extend(A):
        u = len(A)
        if u == 7:
            yield A
            return
        for a in Z:
            if all((a-b) % 7 not in shifts[u-v] for v, b in enumerate(A)):
                yield from extend(A+(a,))

    count = nonlinear = 0
    for A in extend((0,)):
        tiling = set()
        for c in Z:
            words = [physical(u, (a+c) % 7) for u, a in enumerate(A)]
            assert all(separated(x, y) for x, y in combinations(words, 2))
            assert tiling.isdisjoint(words)
            tiling.update(words)
        assert len(tiling) == 49
        count += 1
        nonlinear += any(a != A[1]*u % 7 for u, a in enumerate(A))
    assert count and nonlinear
    print("Shift lists", shifts)
    print("Sections up to kernel translation, nonlinear", count, nonlinear)


if __name__ == "__main__":
    constants()
    example()
