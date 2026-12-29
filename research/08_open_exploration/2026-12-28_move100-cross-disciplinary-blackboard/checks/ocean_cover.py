"""Check two covers independently by summing exact integer output weights."""

import json
import sys
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")


def read(path, digest):
    data = Path(path).read_bytes()
    assert sha256(data).hexdigest() == digest
    return json.loads(data)


def box(x):
    assert 0 <= x < 7**5
    out = [x]
    for p in (1, 7, 49, 343, 2401):
        out += [j + (p if j // p % 7 != 6 else -6 * p) for j in out]
    return set(out)


def rotate(x):
    a, b, c, d, e = [x // 7**j % 7 for j in range(5)]
    return sum(t % 7 * 7**j for j, t in enumerate((4 - a, 5 + c, 4 - e, -b, 2 + d)))


seed = read(
    "pairpass3/strongest.json",
    "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e",
)["seed"]
lists = read(
    sys.argv[1], "d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7"
)[2]
library = set().union(*seed.values(), *lists.values())
for _ in range(3):
    library.update(map(rotate, list(library)))
assert len(library) == 1352 and set(map(rotate, library)) == library
data = Path(__file__).resolve().parents[1] / "data"
for name, misses in [("cover372.txt", 210), ("ocean372.txt", 0)]:
    head, *lines = (data / name).read_text().splitlines()
    weights = dict(tuple(map(int, line.split())) for line in lines)
    assert len(weights) == len(lines) and min(weights.values()) > 0
    assert all(0 <= i < 7**5 for i in weights)
    assert sum(weights.values()) == 372 * int(head) > 0
    assert (
        sum(sum(weights.get(j, 0) for j in box(i)) < int(head) for i in library)
        == misses
    )
    print(name, misses, "misses")

core = set(seed["N"])
occupied = set().union(*map(box, core))
assert len(core) == 322 and len(occupied) == 322 * 32
residual = {i for i in range(7**5) if occupied.isdisjoint(box(i))}
assert len(residual) == 104
independent = set(seed["A"] + seed["D"])
assert independent <= residual and len(independent) == 45
assert len(set().union(*map(box, independent))) == 45 * 32
centers = {
    1362,
    375,
    16155,
    3948,
    15868,
    14370,
    13116,
    6167,
    15468,
    1692,
    13464,
    4304,
    12614,
    13747,
    10708,
    33,
    1307,
    13377,
    6467,
    1841,
    10758,
    13457,
    14680,
    16387,
    16004,
    15075,
    16044,
    2042,
    1591,
    15515,
    4053,
    1700,
    14035,
    16471,
    13071,
    8505,
    16001,
    12279,
    11107,
    1641,
    13207,
    1645,
    3710,
    3961,
    14722,
}
assert len(centers) == 45 and all(centers & box(i) for i in residual)
print("PASS 322 core, 104 residual words, independence and clique cover both 45")

# Three ways to delete a class. A common output certifies a clique.
W = set().union(*(seed[k] for k in ("N", "A", "D")))
X = [W]
for _ in range(3):
    X.append(set(map(rotate, X[-1])))
assert len(W) == 367
for s in X:
    assert len(set().union(*map(box, s))) == 367 * 32
owners = {j: x for x in W for j in box(x)}
J = {
    x
    for x in range(7**5)
    if x not in W and len({owners[j] for j in box(x) if j in owners}) == 1
}
assert len(J) == 10 and set(map(rotate, J)) == J and J <= library
even, odd = X[0] | X[2], X[1] | X[3]
assert not J & (even | odd)
classes = [J, odd - even, even - odd]
assert list(map(len, classes)) == [10, 580, 580]
assert set(map(rotate, classes[1])) == classes[2]
for name, omitted in zip(("noJ367.txt", "par367.txt"), classes):
    denom, *lines = (data / name).read_text().splitlines()
    D = int(denom)
    weights = dict(tuple(map(int, line.split())) for line in lines)
    assert len(weights) == len(lines) and min(weights.values()) > 0
    assert all(0 <= j < 7**5 for j in weights)
    assert sum(weights.values()) == 367 * D > 0
    assert all(sum(weights.get(j, 0) for j in box(x)) >= D for x in library - omitted)
    print(name, len(library - omitted), "covered")

# A matching lower bound on the fractional price, counting overlaps twice.
loads = [0] * 7**5
for s in (X[0], X[1], J):
    for x in s:
        for j in box(x):
            loads[j] += 1
assert max(loads) == 2 and sum(loads) == 2 * 372 * 32
assert 40 * (2937 * 10**45) ** 3120 < (8 * 3258858884**5) ** 3120
print("PASS fractional price 372, three deletions 367, frequency 1/3120")


# Select one end of each conflict edge. Verify the five rectangles directly.
def outputs(words):
    result = set().union(*map(box, words))
    assert len(result) == 32 * len(words)
    return result


K = {x for x in J if all(x <= y or box(x).isdisjoint(box(y)) for y in J)}
common = X[0] & X[1]
left, right = [{x for x in s if not box(x).isdisjoint(outputs(K))} for s in X[:2]]
groups = [K, left, X[1] - common - right, X[0] - common - left, right]
assert len(common) == 32 and list(map(len, groups)) == [5, 5, 330, 330, 5]
cells = list(map(outputs, groups))
assert all(outputs(common).isdisjoint(c) for c in cells)
rectangles = [(i, (2 * i + 3) % 5) for i in range(5)]
for i, j in rectangles:
    for k, l in rectangles:
        if i != k:
            assert cells[i].isdisjoint(cells[k]) or cells[j].isdisjoint(cells[l])
pairs = sum(len(groups[i]) * len(groups[j]) for i, j in rectangles)
assert pairs == 335**2 + 25 == 112250
assert 2 * 32 * 335 + 32**2 + pairs == 134714
print("PASS two adjacent seeds and", sorted(K), "give", pairs, "noncore pairs")

# Keep both endpoints. Test every group pair against the actual channel.
other = J - K
a, b = [{x for x in s if box(x) & outputs(other)} for s in X[:2]]
eight = [K, left, groups[2] - b, a, other, b, groups[3] - a, right]
assert list(map(len, eight)) == [5, 5, 325, 5, 5, 5, 325, 5]
assert len(set.union(common, *eight)) == 712
eight_cells = list(map(outputs, eight))
assert all(outputs(common).isdisjoint(t) for t in eight_cells)
edges = {
    (i, j)
    for i in range(8)
    for j in range(i + 1, 8)
    if eight_cells[i] & eight_cells[j]
}
assert edges == {(i, i + 1) for i in range(7)} | {(0, 7), (0, 4), (2, 6)}
print("PASS eight groups on 712 words, cycle plus two chords")

# Search all possible neutral letters, including those touching multiple words.
outputs_by_word = {x: box(x) for x in X[0] | X[1]}
lookup = [{j: x for x in s for j in outputs_by_word[x]} for s in X[:2]]
possible = set()
for x in range(7**5):
    z = box(x)
    a, b = [{table[j] for j in z if j in table} for table in lookup]
    if all(outputs_by_word[p].isdisjoint(outputs_by_word[q]) for p in a for q in b):
        possible.add(x)
assert possible == J

# Labels 1 and 4 are markers. Their own backgrounds are 3 and 2.
signs = [1, 4]
background = [3, 2]
for i in range(2):
    assert cells[signs[i]].isdisjoint(cells[background[i]])
    assert cells[0].isdisjoint(cells[background[i]])
    for j in range(2):
        assert cells[signs[i]].isdisjoint(cells[background[1 - j]]) or cells[
            background[i]
        ].isdisjoint(cells[signs[j]])


def mass(k, n, r):
    h = Fraction(335 - k) / r
    z = Fraction(k) / r
    return 2 * n * z * h ** (n - 1) + sum(
        (j - 1) * z * z * h ** (j - 2) for j in range(2, n + 1)
    )


r = Fraction(335452343, 10**6)
assert mass(5, 112, r) > 1
for k, n in [(5, 108), (6, 93), (7, 81)]:
    t = Fraction(3258858884, 10**9) ** 5 - 32
    assert (mass(k, n, t) > 1) == (k == 7)
    assert mass(k, n - 1, t) < mass(k, n, t) > mass(k, n + 1, t)
print("PASS exact variable-length rate above", 32 + r, "and full neutral set")
