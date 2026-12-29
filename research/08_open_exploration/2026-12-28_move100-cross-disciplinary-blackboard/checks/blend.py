"""Check mixed clique and harmonic witnesses on C7, with integer bounds."""

import json
import lzma
import sys
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np

if not __debug__:
    raise ValueError("Assertions required")
root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "checks"))
import band

band.check_filter()
band.pentagon_controls()


def read(path, digest):
    data = Path(path).read_bytes()
    assert sha256(data).hexdigest() == digest
    return json.loads(data)


seed = read(
    "pairpass3/strongest.json",
    "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e",
)["seed"]
lists = read(
    sys.argv[1], "d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7"
)[2]
n = 7**5


def add(v, offsets):
    a = v.reshape((7,) * 5)
    for i in range(5):
        a = sum(np.roll(a, r, i) for r in offsets)
    return a.ravel()


def indicator(S):
    x = np.zeros(n, dtype=np.int64)
    x[list(S)] = 1
    return x


small = add(indicator(seed["N"]), [-1, 0, 1]) <= 2


def paid(file):
    head, *lines = (root / "data" / file).read_text().splitlines()
    d = int(head)
    w = [0] * n
    assert d > 0
    for row in lines:
        i, m = map(int, row.split())
        assert 0 <= i < n and not w[i] and m > 0
        w[i] = m
    assert sum(w) == 367 * d
    return add(np.array(w, dtype=object), [0, -1])


base = paid("neutral367.txt")
P = base >= 2
rep = paid("free367.txt") >= int(
    (root / "data/free367.txt").read_text().splitlines()[0]
)
assert np.all(rep[small]) and rep.sum() == 6361
assert all(
    rep[x] for x in range(n) if all(x // 7**j % 7 in (0, 2, 4) for j in range(1, 5))
)
assert max(add(P.astype(np.int64), [0, -2, -4])) == 150
assert max(add(base, [0, -2, -4])) == 413
assert 243 * 734 > 413 * 402


def rotate(x):
    a, b, c, d, e = [x // 7**j % 7 for j in range(5)]
    return sum(t % 7 * 7**j for j, t in enumerate([4 - a, 5 + c, 4 - e, -b, 2 + d]))


U = set().union(*seed.values(), *lists.values())
for _ in range(3):
    U |= set(map(rotate, U))
rot = U.copy()
for _ in range(4):
    rot |= {x // 7 + x % 7 * 2401 for x in rot}
targets = [P, small, indicator(U), indicator(rot)]
assert [int(t.sum()) for t in targets] == [8612, 1743, 1352, 5495]
# q=cos(pi/7) is the largest root in [0.9,1] of 8q^3-4q^2-4q+1.
q = Fraction(90096886, 10**8)
assert 8 * q**3 - 4 * q * q - 4 * q + 1 < 0
A = Fraction(4019, 10)
assert (7 * q / (1 + q)) ** 5 > A
scale = 10**6
with lzma.open(root / "artifacts/blend.json.xz", "rt") as data:
    witnesses = json.load(data)


# A rational circulant upper bound on the one-pitch spectral pseudoinverse.
def cubic(x):
    return x**3 + x**2 - 2 * x - 1


intervals = []
for lo in [12469796, -4450419, -18019378]:
    l, r = Fraction(lo, 10**7), Fraction(lo + 1, 10**7)
    assert cubic(l) * cubic(r) < 0
    intervals.append((l, r))
l3, r3 = intervals[2]
for lo, hi in [(Fraction(2), Fraction(2)), *intervals]:
    p_min = (107060 - 52743 * hi + 11456 * min(lo * lo, hi * hi)) / 100000
    assert p_min > 0
    if lo != l3:
        assert p_min * min(1 - lo / l3, 1 - lo / r3) > 1


def quadratic(raw, gap):
    v = np.array([32 * x + gap for x in raw], dtype=object)
    y = v.reshape((7,) * 5)
    for j in range(5):
        y = (
            129972 * y
            - 52743 * (np.roll(y, 1, j) + np.roll(y, -1, j))
            + 11456 * (np.roll(y, 2, j) + np.roll(y, -2, j))
        )
    return Fraction(v @ y.ravel(), (32 * scale) ** 2 * 100000**5) / A


for target, (weights, raw), limit, bound in zip(
    targets,
    witnesses,
    [8702, 6013, 5558, 9597],
    [1.16, 6.28, 14.63, 10.33],
    strict=True,
):
    assert len(weights) == len(raw) == n and all(
        type(x) is int and 0 <= x <= 37 * scale for x in weights
    )
    assert all(type(x) is int and abs(x) <= 6 * scale for x in raw)
    c = add(np.array(weights, dtype=np.int64), [0, -1])
    f, err = band.project(np.array(raw, dtype=np.int64))
    gap = int((32 * (scale * target.astype(np.int64) - f + err) - c).max())
    cost = (
        Fraction(sum(raw), n * scale)
        + Fraction(gap, 32 * scale)
        + Fraction(sum(weights), 32 * scale) / A
    )
    print(int(target.sum()), gap, err, float(cost), flush=True)
    assert 10000 * cost < limit
    upper = quadratic(raw, gap)
    print("quadratic", float(upper))
    assert upper < Fraction(str(bound))

# For rate >=3.317 force >31.5 percent high contacts.
t_hi = -7 * l3 / (2 - l3)
r = Fraction(3317, 1000)
e = Fraction(245, 10000)
z = 1 + Fraction(6013, 10000) * e + Fraction(628, 100) * e**2 / 4
assert (t_hi**5 * z / r**5) ** 200 < (1 + e) ** 137
print("PASS finite 31.5 percent")
