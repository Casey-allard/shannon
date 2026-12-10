"""Enumerate all maximum C7-square codes and certify their centered cubic signs."""

from collections import Counter
from functools import cache
from itertools import product
from math import cos, floor, pi
from pathlib import Path
import json

from verify_cycle2_mixed_cubic import (
    add, certified_negative, field_power, local_profiles, scale, verify_code
)


def maximum_square_codes():
    masks = [i for i in range(128) if not (i & (i >> 1) or i & 1 and i & 64)]
    assert len(masks) == 29
    compatible = {}
    for mask in masks:
        neighborhood = mask | (mask << 1) | (mask >> 1) | ((mask & 1) << 6) | (mask >> 6)
        compatible[mask] = [m for m in masks if not (neighborhood & m)]

    @cache
    def best(first, last, remaining):
        if not remaining:
            return 0 if first in compatible[last] else -100
        return max(m.bit_count() + best(first, m, remaining-1) for m in compatible[last])

    optimum = max(m.bit_count() + best(m, m, 6) for m in masks)
    assert optimum == 10

    def visit(rows, size):
        if len(rows) == 7:
            yield frozenset((i, j) for i, mask in enumerate(rows)
                            for j in range(7) if mask & (1 << j))
            return
        for m in compatible[rows[-1]]:
            total = size + m.bit_count()
            if total + best(rows[0], m, 6-len(rows)) == optimum:
                yield from visit((*rows, m), total)

    for m in masks:
        if m.bit_count() + best(m, m, 6) == optimum:
            yield from visit((m,), m.bit_count())


def orbit(code):
    result = set()
    for swap, a, b in product((False, True), (-1, 1), (-1, 1)):
        rotated = [(a*y, b*x) if swap else (a*x, b*y) for x, y in code]
        for i, j in product(range(7), repeat=2):
            result.add(frozenset(((x+i) % 7, (y+j) % 7) for x, y in rotated))
    return result


def enclose_skew(words):
    n, m = len(words[0]), len(words)
    total = 7**n
    one = (1, 0, 0)
    a2 = (1, 1, 0)
    z2 = add(one, scale(2, a2))
    local = local_profiles(words, 7)
    profiles = Counter(tuple(v) for v in local.values())
    profiles[(0,)*(n+1)] += total-len(local)
    normalizer = scale(m, field_power(z2, n))
    numerator = (0,0,0)
    for profile, count in profiles.items():
        field = (0,0,0)
        for weight, hits in enumerate(profile):
            field = add(field, scale(hits, field_power(a2, weight)))
        centered = add(scale(total, field), scale(-1, normalizer))
        numerator = add(numerator, scale(count, field_power(centered, 3)))
    denominator = scale(total, field_power(normalizer, 3))
    h = 2*cos(2*pi/7)
    def evaluate(poly):
        return sum(v*h**i for i, v in enumerate(poly))
    unit = 100000
    lo = floor(unit * evaluate(numerator) / evaluate(denominator))
    certified_negative(add(scale(-unit, numerator), scale(lo, denominator)))
    certified_negative(add(scale(unit, numerator), scale(-lo-1, denominator)))
    return lo, lo+1


def main():
    codes = set(maximum_square_codes())
    assert len(codes) == 980
    classes = Counter()
    while codes:
        code = next(iter(codes))
        verify_code(list(code))
        members = orbit(code)
        assert members <= codes
        codes.difference_update(members)
        classes[(enclose_skew(list(code)), len(members))] += 1
    for (bounds, size), count in sorted(classes.items()):
        print("square class", "interval endpoints / 100000", bounds, "orbit size", size, "classes", count)
    base = [(0,), (2,), (4,)]
    print("one-dimensional maximum", enclose_skew(base))
    path = Path(__file__).resolve().parents[3] / "external/c7_proof_bundle/certificates/witness_k3_33.json"
    words = list(map(tuple, json.loads(path.read_text())["words"]))
    assert len(words) == 33
    verify_code(words)
    print("bundled three-dimensional 33-word code", enclose_skew(words))


if __name__ == "__main__":
    main()
