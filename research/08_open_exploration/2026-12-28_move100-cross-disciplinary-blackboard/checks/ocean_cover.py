"""Check two covers independently by summing exact integer output weights."""

import json
import sys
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
