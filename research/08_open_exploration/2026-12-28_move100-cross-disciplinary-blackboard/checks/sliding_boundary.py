"""Exact cut and shift controls for the triple and the ten-square code."""
from itertools import product
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


# cos(2pi j/7) are the three roots of 8x^3+4x^2-4x-1.
def cubic(x):
    return 8*x**3 + 4*x**2 - 4*x - 1


for left, bound in [(6234, 670), (-2226, 75), (-9010, 670)]:
    ends = [Fraction(i, 10000) for i in (left, left+1)]
    assert cubic(ends[0])*cubic(ends[1]) < 0
    assert all(abs(122+878*x) < bound for x in ends)
assert Fraction(5, 4)**9 * Fraction(67, 100)**8 * Fraction(283, 100) < 1


def audit(code):
    m, n = len(code), len(code[0])
    space = 7**n
    shifts = list(product((-1, 0, 1), repeat=n))

    def move(x, z):
        return tuple((a+b) % 7 for a, b in zip(x, z))

    def translate(S, z):
        return {move(x, z) for x in S}

    assert len(set(code)) == m
    boxes = {x: {move(x, z) for z in shifts} for x in code}
    assert all(boxes[x].intersection(code) == {x} for x in code)
    cuts = 0
    worst = None
    # No optimality assumption needed for these finite tests.
    for mask in range(1, 2**m-1):
        A = {x for j, x in enumerate(code) if mask >> j & 1}
        V = set().union(*(boxes[x] for x in A))
        B = {x for x in code if boxes[x].isdisjoint(V)}
        U = set().union(*(boxes[x] for x in B))
        r = m-len(A)-len(B)
        assert len(A)*space <= m*len(V) <= (m-len(B))*space
        assert (m*len(V)-r*space)**9 * space <= m**9 * len(V)**10
        assert 100*r*space**2 >= 33*m*len(V)*(space-len(V))
        for z in shifts:
            holes = space-len(translate(V, z) | U)
            assert m*holes <= r*space
        if B:
            ratio = Fraction(r*m, len(A)*len(B))
            worst = min(worst, ratio) if worst else ratio
        cuts += 1
    print(m, "words,", cuts, "cuts,", cuts*len(shifts), "shift checks, min r/(ab)", worst)


audit([(0,), (2,), (4,)])
audit([tuple(map(int, word)) for word in "00 02 14 26 21 33 45 40 52 64".split()])
