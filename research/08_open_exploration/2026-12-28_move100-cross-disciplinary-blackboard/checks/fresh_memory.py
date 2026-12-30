"""Exact comparisons and attaining order for FRESH_PRODUCT."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import log, prod
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Assertions required")

root = Path(__file__).resolve().parents[4]
path = root / "external/c7_proof_bundle/certificates/witness_k5_367.json"
words = json.loads(path.read_text())["words"]
M = 367
coordinates = frozenset(range(5))
assert len(words) == M
assert all(len(w) == 5 and all(type(x) is int and x in range(7) for x in w)
           for w in words)
assert all(any((a - b) % 7 in (2, 3, 4, 5) for a, b in zip(u, v))
           for u, v in combinations(words, 2))


def entropy_factor(indices):
    counts = Counter(tuple(w[i] for i in indices) for w in words)
    return Fraction(M**M, prod(c**c for c in counts.values()))


singles = [entropy_factor([i]) for i in range(5)]


def correlation_factor(indices):
    return prod(singles[i] for i in indices) / entropy_factor(indices)


total = correlation_factor(coordinates)
full = max(correlation_factor(coordinates - {i}) * correlation_factor([i, j])
           for i, j in permutations(coordinates, 2))
pairs = list(combinations(coordinates, 2))
zero = max(correlation_factor(p) * correlation_factor(q)
           for p, q in combinations(pairs, 2) if set(p).isdisjoint(q))
unit_squared = max(max(correlation_factor(p)**2 for p in pairs),
                   max(correlation_factor(t) for t in combinations(coordinates, 3)))
assert full == correlation_factor([0, 1, 3, 4]) * correlation_factor([0, 2])
assert zero == correlation_factor([1, 3]) * correlation_factor([0, 2])
assert full * zero > unit_squared**4
assert full > zero

frames = [
    ("A1", "A3", "A4"), ("A0", "A2", "B2"),
    ("B0", "B3", "B4"), ("B1", "F1", "F3"),
    ("C1", "C3", "C4"), ("C0", "C2", "D2"),
    ("D0", "D3", "D4"), ("D1", "F0", "F2"),
    ("E1", "E3", "E4"), ("E0", "E2", "F4"),
]
copies = "ABCDEF"
assert sorted(x for f in frames for x in f) == [
    f"{c}{i}" for c in copies for i in sorted(coordinates)
]
windows = [f + (g[0],) for f, g in zip(frames, frames[1:])] + [frames[-1]]
savings = prod(correlation_factor([int(x[1]) for x in window if x[0] == c])
               for window in windows for c in copies)
assert savings == full**5 * zero
charge = total**6 / savings
assert charge > 1
assert charge > Fraction(367**2, 1)**M


def nats(factor):
    return (log(factor.numerator) - log(factor.denominator)) / M


print("T, L, L0, b", nats(total), nats(full), nats(zero), nats(unit_squared) / 2)
print("D per triple", nats(charge) / len(frames))


def check_connected(prefix):
    """Confusability of the projected words, including repeated projections."""
    parent = list(range(M))

    def find(a):
        while a != parent[a]:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for a, b in combinations(range(M), 2):
        if all((words[a][j] - words[b][j]) % 7 in (0, 1, 6) for j in prefix):
            parent[find(a)] = find(b)
    assert len({find(a) for a in range(M)}) == 1


for i in range(5):
    check_connected(coordinates - {i})
print("All proper projections connected, decoded cost per letter", nats(total) / 5)
