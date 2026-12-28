"""Projection check for G09. Each integer mask marks the fixed coordinates."""
from collections import Counter
from itertools import combinations


def valid(items):
    return all((x ^ y) & (g | h) for (x, g), (y, h) in combinations(items, 2))


def extensions(gs=()):
    x = len(gs)
    if x == 16:
        yield gs
        return
    for g, bound in ((3, 2), (5, 3), (6, 3), (9, 3), (10, 3), (12, 2)):
        if gs.count(g) >= bound:
            continue
        if any((x & i) and not ((g ^ gs[x ^ i]) & i) for i in (1, 2, 4, 8)):
            continue
        if all((x ^ y) & (g | h) for y, h in enumerate(gs)):
            yield from extensions(gs+(g,))


def project(gs, bit):
    def remove(v):
        return (v & 3) | (4 if v & bit else 0)
    return tuple(sorted((remove(x), remove(g)) for x, g in enumerate(gs)
                        if not (g & (12 ^ bit))))



if not __debug__:
    raise RuntimeError("Run without -O")


# Independently check Gemini's five cyclic seeds with two fixed coordinates.
witness = []
for signs, mask in (("++-++", 3), ("+-++-", 3), ("-++--", 3),
                    ("+--++", 5), ("----+", 5)):
    word = sum((c == "+") << i for i, c in enumerate(signs))
    for _ in range(5):
        witness.append((word, mask))
        word = ((word << 1) & 31) | (word >> 4)
        mask = ((mask << 1) & 31) | (mask >> 4)
assert len(witness) == 25 and valid(witness)
assert all(g.bit_count() == 2 for x, g in witness)

pairs = Counter()
for gs in extensions():
    assert valid(list(enumerate(gs)))
    assert Counter(gs) == {3: 2, 5: 3, 6: 3, 9: 3, 10: 3, 12: 2}
    a, b = project(gs, 4), project(gs, 8)
    assert len(a) == len(b) == 8
    pairs[a, b] += 1
assert sum(pairs.values()) == len(pairs) == 352
assert all((b, a) in pairs for a, b in pairs)
assert len(set(a for a, _ in pairs)) == 112
assert not any(b == c and (a, d) in pairs for a, b in pairs for c, d in pairs)
print("PASS: G09 cyclic 25, 352 four-axis arrays, 112 triple states, no compatible triangle")
