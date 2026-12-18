"""Exact five-book layout certificates for a cyclic seven-row construction."""
from itertools import combinations, combinations_with_replacement, product


def rotate(bits):
    return ((bits << 1) & 127) | (bits >> 6)


# A row consumes two neighboring book positions. Distinct rows used by the
# same suffix require disjoint positions. This enumerates all domino tilings.
DOMINOES = [(start | rotate(start), start.bit_count()) for start in range(128)
            if not start & rotate(start)]
NU = [max(number for covered, number in DOMINOES if not covered & ~allowed)
      for allowed in range(128)]


def multiplicity(pattern, mask):
    positions = sum(1 << i for i, book in enumerate(pattern) if mask & (1 << book))
    return NU[positions]


def normalized(pattern):
    relabel = {}
    return tuple(relabel.setdefault(v, len(relabel)) for v in pattern)


def canonical(pattern):
    return min(normalized(seq[i:] + seq[:i]) for seq in (pattern, pattern[::-1])
               for i in range(7))


def layouts():
    # Enumerate the 140 partitions of 7 positions into exactly five blocks,
    # before dihedral identification.
    partitions = set()
    for tail in product(range(5), repeat=6):
        seq = (0,) + tail
        if len(set(seq)) == 5:
            partitions.add(normalized(seq))
    assert len(partitions) == 140
    return sorted({canonical(p) for p in partitions})


def intersecting_families():
    # A maximal intersecting family contains exactly one of each complementary
    # pair, including the full set: if no member is contained in the complement
    # of S, adjoining S is valid. Otherwise, upward closure includes S^c.
    families = []
    for choice in range(1 << 15):
        masks = [31] + [31 ^ k if choice & (1 << (k - 1)) else k for k in range(1, 16)]
        if all(x & y for x, y in combinations(masks, 2)):
            families.append(sum(1 << mask for mask in masks))
    assert len(families) == 81
    return sorted(families)


def three_family_cover(layout, families):
    levels = [sum(1 << s for s in range(1, 32) if multiplicity(layout, s) >= j)
              for j in (1, 2, 3)]
    first, second, third = levels
    eligible = [family for family in families if not third & ~family]
    for a, b, c in combinations_with_replacement(eligible, 3):
        if first & ~(a | b | c) or second & ~((a & b) | (b & c) | (c & a)):
            continue
        assert all(sum((family >> s) & 1 for family in (a, b, c)) >=
                   multiplicity(layout, s) for s in range(1, 32))
        return a, b, c
    return None


def check_repeat_distance_three():
    layout = (0, 1, 2, 0, 3, 4, 5)
    for s in range(64):
        first = bool(s & 1)
        early_majority = (s & 7).bit_count() >= 2
        late_majority = (s >> 3).bit_count() >= 2
        assert multiplicity(layout, s) <= first + early_majority + late_majority


def confusable(x, y):
    return all((a - b) % 7 in (0, 1, 6) for a, b in zip(x, y))


def check_pentagon_reduction():
    # Remove two consecutive copies from the triple A. In the one surviving
    # run its maximum domino count decreases by one exactly when A is active.
    starts = [(t | (((t << 1) & 31) | (t >> 4)), t.bit_count()) for t in range(32)
              if not t & (((t << 1) & 31) | (t >> 4))]
    for mask in range(32):
        five = max(count for covered, count in starts if not covered & ~mask)
        seven = multiplicity((0, 0, 0, 1, 2, 3, 4), mask)
        assert seven == five + (mask & 1)


def physical_exception():
    def vertex(j):
        return tuple(0 if i == j else 2 if (j - i) % 5 in (2, 3) else 1
                     for i in range(3))
    assert all(confusable(vertex(a), vertex(b)) == ((a - b) % 5 in (1, 4))
               for a, b in combinations(range(5), 2))
    suffixes = [vertex((2 * r) % 5) for r in range(7)]
    words = [(r,) + suffix for r, suffix in enumerate(suffixes)]
    assert all(not confusable(x, y) for x, y in combinations(words, 2))
    books = [frozenset((suffixes[r], suffixes[(r + 1) % 7])) for r in range(7)]
    assert canonical(tuple(books)) == (0, 0, 0, 1, 2, 3, 4)
    return words


def main():
    families = intersecting_families()
    patterns = layouts()
    assert len(patterns) == 16
    missing = []
    for pattern in patterns:
        cover = three_family_cover(pattern, families)
        label = ''.join(map(str, pattern))
        if cover is None:
            missing.append(label)
        print(label, ' '.join(hex(c) for c in cover) if cover else 'no integral cover')
    assert missing == ['0001234']
    check_repeat_distance_three()
    check_pentagon_reduction()
    print("Physical exceptional example:", physical_exception())


if __name__ == "__main__":
    main()
