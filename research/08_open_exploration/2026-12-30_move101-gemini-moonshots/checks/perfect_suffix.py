"""Check summed periodic correlations by exact integer path counts."""
from collections import Counter
from itertools import product


def check(words, length):
    m = len(words)
    assert m & (m - 1) == 0
    paths = {}
    for labels in product(range(m), repeat=length):
        word = sum((words[j] for j in labels), ())
        parity = sum(bin(i & j).count("1") for i, j in zip(labels, labels[1:]))
        paths[word] = labels[-1], (-1) ** parity
    assert len(paths) == m**length
    correlations = Counter()
    collisions = 0
    for x, (i, a) in paths.items():
        for y, (j, b) in paths.items():
            shift = tuple((u - v) % 7 for u, v in zip(x, y))
            collisions += all(t in (0, 1, 6) for t in shift)
            if i == j:
                correlations[shift] += a * b
    assert collisions == m**length
    assert {s: c for s, c in correlations.items() if c} == {(0,) * len(x): m**length}
    print(m, length, collisions, "exact")


if __name__ == "__main__":
    check([(0,), (2,)], 6)
    check([(0, 0), (1, 3), (3, 1), (5, 5)], 3)
