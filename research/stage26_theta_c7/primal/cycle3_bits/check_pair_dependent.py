"""Physical replay of the five-bit rank-four encoder and rank-three rate bound."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import prod
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]


def shifted_gram(weights, edge):
    return [v + edge * (weights[(i - 1) % 7] + weights[(i + 1) % 7])
            for i, v in enumerate(weights)]


def check_handle():
    edge = Fraction(5549581, 10**7)
    # C7 and the six-vertex path have equal smallest adjacency eigenvalues.
    # The leading principal minors of I+edge*A(P6) certify positivity.
    previous, current = Fraction(1), Fraction(1)
    for _ in range(2, 7):
        previous, current = current, current - edge * edge * previous
        assert current > 0
    q = (394, 218, 248, 243, 243, 248, 218)
    overlaps = shifted_gram(q, edge)
    norm_squared = sum(a * b for a, b in zip(q, overlaps, strict=True))
    rate_to_fourth = norm_squared**4 / (overlaps[0] * prod(overlaps))
    cap = Fraction(32514, 10000)
    assert rate_to_fourth < cap**4
    uniform_cap = 7 / (1 + 2 * edge)
    assert uniform_cap**6 < 1536
    assert cap**89 * uniform_cap**11 < Fraction(325884, 100000)**100
    print("rank-three all-length cap strictly below 3.2514")
    print("at or below 11% higher-rank coordinates, rate strictly below 3.25884")


def labels_with_table(spec):
    masks = [[2, 4, 8, 16], [1, 4, 8, 16], [3, 4, 8, 16]]
    assert spec["bits"] == 5 and [c["masks"] for c in spec["coordinates"]] == masks
    tables = [c["table"] for c in spec["coordinates"]]
    words = []
    for label in range(32):
        a, b, t = label & 1, (label >> 1) & 1, label >> 2
        words.append(tuple(table[2 * t + bit]
                           for table, bit in zip(tables, (b, a, a ^ b), strict=True)))
    return words


def separates(word, other):
    return {j for j, (a, b) in enumerate(zip(word, other, strict=True))
            if (a - b) % 7 in (2, 3, 4, 5)}


def archive_checks(words):
    path = REPO / "search/upper/c7_cube_33_orbits.txt"
    even_candidates = []
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        code = {(i, j // 7, j % 7) for i, mask in enumerate(fields[3:])
                for j in range(49) if (int(mask, 16) >> j) & 1}
        assert len(code) == 33
        odd = [[x for x, n in Counter(p[i] for p in code).items() if n % 2]
               for i in range(3)]
        if all(len(values) == 1 for values in odd):
            removed = tuple(values[0] for values in odd)
            if removed in code:
                even_candidates.append(int(fields[0]))
            if fields[0] == "467":
                assert removed == (2, 0, 3) and code == set(words) | {removed}
    assert even_candidates == [467, 528, 535, 577, 658, 659, 784]


def main():
    check_handle()
    words = labels_with_table(json.loads((HERE / "rank4_32.json").read_text()))
    assert len(set(words)) == 32
    pairs = list(combinations(words, 2))
    assert len(pairs) == 496 and all(separates(a, b) for a, b in pairs)
    assert separates(words[0], words[12]) == {1}
    assert separates(words[4], words[8]) == {2}
    archive_checks(words)
    print("all 496 physical pairs separated; XOR difference 12 requires different sites")
    print("32-word image equals archived cube orbit 467 with (2,0,3) removed")


if __name__ == "__main__":
    main()
