"""Three-note substitution. See PHASE_ROWS.md for the projection arguments."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product

from phase_rows import edges

if not __debug__:
    raise RuntimeError("Assertions required")


@lru_cache(None)
def comps(n, k=7):
    if k == 1:
        return [(n,)]
    return [(i,) + j for i in range(n + 1) for j in comps(n - i, k - 1)]


@lru_cache(None)
def info(x):
    # Adjacent-pair cover cost, largest pair load and support size.
    r = x + x
    if min(x) > 0:
        a = Fraction(7, 2)
    else:
        j = x.index(0)
        a = 0
        while j < len(x) + x.index(0):
            if r[j]:
                a += 1
                j += 2
            else:
                j += 1
    return a, max(edges(x)), sum(t > 0 for t in x)


@lru_cache(None)
def choices(A, m, p, q):
    D = 147 - 2 * A - m
    ans = set()
    for d in comps(D):
        t = [21 - m - i for i in d]
        r = [sum((-1) ** j * t[i - j] for j in range(7)) // 2 for i in range(7)]
        assert edges(r) == tuple(t)
        if min(r) < 0 or tuple(r) != min(tuple(r[i:] + r[:i]) for i in range(7)):
            continue
        caps = tuple(i // 3 for i in r)

        def pairs(p, q, caps):
            if p + q > sum(caps):
                return
            if not caps:
                yield (), ()
                return
            for a in range(min(p, caps[0]) + 1):
                for b in range(min(q, caps[0] - a) + 1):
                    for u, v in pairs(p - a, q - b, caps[1:]):
                        yield (a,) + u, (b,) + v

        for x, y in pairs(p, q, caps):
            xs = edges(x)
            ys = edges(y)
            if any(a * b and not c for a, b, c in zip(xs, ys, d)):
                continue
            if any(a * b and max(a, b) > 3 for a, b in zip(xs, ys)):
                continue
            ans.add(
                tuple(
                    info(v)
                    + (
                        max((t for t, z in zip(edges(v), d) if t > 2 * z), default=0),
                        max((t for t, w in zip(edges(v), edges(o)) if w), default=0),
                    )
                    for v, o in [(x, y), (y, x)]
                )
            )
    return ans


def compatible(n, x, y):
    c, pair, s, distinct, independent = x
    C, other_pair, S, other_distinct, other_independent = y
    return (
        n <= 2 * c * C
        and pair <= 2 * C
        and other_pair <= 2 * c
        and distinct <= S
        and other_distinct <= s
        and independent <= C
        and other_independent <= c
    )


def possible(A, a, b, c):
    # Class a is free on axis 0 and has two marginals on axes 1 and 2.
    z = choices(A, c, a, b)
    if not z:
        return False
    y = choices(A, b, c, a)
    if not y:
        return False
    x = choices(A, a, b, c)
    return any(
        compatible(a, ay, az) and compatible(b, bx, bz) and compatible(c, cx, cy)
        for az, bz in z
        for cy, ay in y
        for bx, cx in x
    )


def main():
    t = Fraction(325855, 100000)
    assert t**3 + Fraction(332, 100) ** 3 < 7 * t * t
    cases = 0
    for A in range(64, 74):
        for h in range(8):
            for a in combinations_with_replacement(range(h + 1), 3):
                if sum(a) != h or a[0] != 0:
                    continue
                cap = [
                    min(147 - 2 * A - 3 * h - int(i == 1), (A - 9 * h) // 3) for i in a
                ]
                if min(cap) < 0:
                    continue
                for b in product(*(range(i + 1) for i in cap)):
                    B = sum(b)
                    if (
                        3 * B + 9 * h > A
                        or A + (t * t - 9) * h + (t - 3) * B <= 7 * t * t
                    ):
                        continue
                    if h:
                        assert any(
                            3 * (147 - 2 * A - 3 * h - b[i]) < 2 * b[j]
                            for i in range(3)
                            if not a[i]
                            for j in range(3)
                            if a[j]
                        )
                    elif tuple(sorted(b)) == b:
                        cases += 1
                        assert not possible(A, *b)
    assert cases == 31
    print("PASS no improving substitution, marginal tests:", cases)


if __name__ == "__main__":
    main()
