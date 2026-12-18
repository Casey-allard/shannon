"""Integer negative-plane witnesses on every mixed square-code support."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify_record_square_skew import maximum_square_codes, orbit


def close(a, b):
    return all((x - y) % 7 in (0, 1, 6) for x, y in zip(a, b, strict=True))


def phases(codes):
    owners = defaultdict(list)
    for code in codes:
        for word in code:
            owners[code - {word}].append(code)
    unseen = set(codes)
    parts = []
    while unseen:
        first = unseen.pop()
        part = {first}
        queue = [first]
        while queue:
            code = queue.pop()
            for word in code:
                for neighbor in owners[code - {word}]:
                    if neighbor in unseen:
                        unseen.remove(neighbor)
                        part.add(neighbor)
                        queue.append(neighbor)
        parts.append(part)
    assert sorted(map(len, parts)) == [490, 490]
    return parts


def negative_plane(code):
    """Use two induced three-vertex paths. A path carries weights 1,-2,1."""
    words = sorted(code)
    q = [[int(close(a, b)) for b in words] for a in words]
    previous = []
    for center in range(len(q)):
        neighbors = [i for i in range(len(q)) if i != center and q[center][i]]
        for left, right in combinations(neighbors, 2):
            if q[left][right]:
                continue
            image = [row[left] - 2 * row[center] + row[right] for row in q]
            assert image[left] - 2 * image[center] + image[right] == -2
            for a, b, c in previous:
                cross = image[a] - 2 * image[b] + image[c]
                if abs(cross) <= 1:
                    return cross
            previous.append((left, center, right))
    raise AssertionError(("no negative plane", words))


def main():
    codes = set(maximum_square_codes())
    assert len(codes) == 980
    first, second = phases(codes)
    remaining = set(first)
    totals = Counter()
    checked = 0
    covered = 0
    while remaining:
        fixed = min(remaining, key=lambda c: sorted(c))
        same_orbit = orbit(fixed) & first
        assert same_orbit <= remaining
        remaining -= same_orbit
        # Every isometry carrying this code into the same connected
        # component preserves that phase and carries the other phase to itself.
        for opposite in second:
            cross = negative_plane(fixed | opposite)
            totals[cross] += 1
        checked += len(second)
        covered += len(same_orbit) * len(second)
    assert checked == 1470 and covered == 490**2
    print("opposite pairs checked up to symmetry:", checked)
    print("opposite pairs covered:", covered)
    print("cross Gram entry counts:", sorted(totals.items()))


if __name__ == "__main__":
    main()
