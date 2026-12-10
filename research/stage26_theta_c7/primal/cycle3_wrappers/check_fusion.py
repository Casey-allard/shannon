"""Replay the fused codes using only the physical coordinate differences."""
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path


def independent(words):
    return all(any((a - b) % 7 in (2, 3, 4, 5) for a, b in zip(x, y, strict=True))
               for x, y in combinations(words, 2))


def fuse(rows, m):
    fibers = defaultdict(list)
    for *free, check in rows:
        fibers[tuple(free)].append(check)
    words = []
    signs = list(product((-1, 1), repeat=m))
    for free, checks in fibers.items():
        assert len(checks) <= m + 1
        words.extend(trits + free + (checks[0],) for trits in signs)
        for axis, check in enumerate(checks[1:]):
            for trits in signs:
                if trits[axis] == -1:
                    edge = trits[:axis] + (0,) + trits[axis+1:]
                    words.append(edge + free + (check,))
    assert len(set(word[:-1] for word in words)) == len(words)
    assert independent(words)
    assert len(words) == 2**(m-1) * (len(rows) + len(fibers))
    return len(words)


def cube_projections():
    path = Path(__file__).resolve().parents[4] / "search/upper/c7_cube_33_orbits.txt"
    frequencies = Counter()
    witness = None
    for row in path.read_text().splitlines():
        if not row or row.startswith("#"):
            continue
        index, _, _, *masks = row.split()
        words = [(i, j, k) for i, mask in enumerate(masks)
                 for j, k in product(range(7), repeat=2)
                 if int(mask, 16) & (1 << (7*j+k))]
        assert len(words) == 33
        for axis in range(3):
            labeled = [w[:axis]+w[axis+1:]+(w[axis],) for w in words]
            projection = len({w[:-1] for w in labeled})
            frequencies[projection] += 1
            if index == "214" and axis == 1:
                assert projection == 33
                assert independent(labeled)
                witness = labeled
    assert sum(frequencies.values()) == 3048 and frequencies[33] == 10
    assert witness is not None
    return witness


def centered_with_checks(labels, m):
    zero_sets = [positions for k in range(m+1)
                 for positions in combinations(range(m), k)]
    words = []
    for zeros, check in zip(zero_sets, labels):
        options = [(0,) if j in zeros else (-1, 1) for j in range(m)]
        words.extend(trits + check for trits in product(*options))
    assert len({w[:m] for w in words}) == len(words)
    assert independent(words)
    return len(words)


def main():
    symbol = [(0,), (2,), (4,)]
    square = [((7*i//10) % 7, (21*i//10) % 7) for i in range(10)]
    cube = cube_projections()
    assert [fuse(rows, 2) for rows in (symbol, square, cube)] == [8, 34, 132]
    square_product = [x + y for x, y in product(square, repeat=2)]
    checks = [symbol, square, cube, square_product]
    assert [centered_with_checks(labels, 6) for labels in checks] == [128, 304, 584, 729]
    print("Two centered trits with zero, one, or two free heptagons carry 8, 34, or 132 messages.")
    print("Orbit 214 with wrapper axis 1 has 33 distinct payloads. The census has 10 such choices.")
    print("Six centered trits admit exactly 128, 304, 584, 729 payloads with one to four heptagon checks.")


if __name__ == "__main__":
    main()
