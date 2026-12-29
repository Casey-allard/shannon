"""Independent verification for two count profiles and their failed decoding."""

import json
import sys
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")

data = Path(__file__).resolve().parents[1] / "data"


def rows(name):
    return [
        list(map(int, l.split()))
        for l in (data / f"phase_{name}.txt").read_text().splitlines()
    ]


def weights(name):
    r = rows(name)
    w = dict(r)
    assert len(w) == len(r) and min(w.values()) > 0 and 0 <= min(w) <= max(w) < 16807
    return w


def box(x):
    return {
        sum(t)
        for t in product(
            *[[(x // p + i) % 7 * p for i in (0, 1)] for p in (1, 7, 49, 343, 2401)]
        )
    }


raw = Path(sys.argv[1]).read_bytes()
assert (
    sha256(raw).hexdigest()
    == "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e"
)
seed = json.loads(raw)["seed"]
W = set().union(*(seed[a] for a in "NAD"))
assert len(W) == 367
owner = {c: x for x in W for c in box(x)}
assert len(owner) == 32 * 367
contacts = {x: len({owner[c] for c in box(x) if c in owner}) for x in range(16807)}
assert min(contacts.values()) == 1
S2 = {x for x, n in contacts.items() if n <= 2}
S3 = {x for x, n in contacts.items() if n <= 3}
assert (len(S2), len(S3)) == (637, 2152)
centers = {c for [c] in rows("cells")}
assert len(centers) == 367 and all(centers & box(x) for x in S2)
p = weights("prices")
assert p.keys() <= owner.keys()


def price(x):
    return sum(p.get(j, 0) for j in box(x))


lo = min(map(price, S3 - W))
hi = max(map(price, W))
assert (lo, hi) == (93879, 100001)
assert 61 * (hi - lo) < 4 * lo
assert 734 * hi // lo == 781
assert 789 * 10**36 < 7 * 3258858884**4 < 790 * 10**36
assert 7 * 3259359485**4 < 790 * 10**36
print("PASS two-contact cover and three-contact deletion cost")


o = (2, 0, 2, 0, 2)


def rotate(x):
    y = [x // 7**i % 7 - o[i] for i in range(5)]
    return sum(
        ((a + b) % 7) * 7**i
        for i, (a, b) in enumerate(
            zip(o, [-y[1], -y[2], -y[3], -y[4], y[0]], strict=True)
        )
    )


def verify(tag, size, width, rank, covered, nrows, ncuts):
    v = weights(tag + "counts")
    assert v.keys() <= S3 and sum(v.values()) == size and len(v) == width

    assert set(map(rotate, W)) == W and all(v[rotate(x)] == n for x, n in v.items())
    cells = defaultdict(set)
    for x in v:
        for j in box(x):
            cells[j].add(x)
    load = Counter({j: sum(v[x] for x in xs) for j, xs in cells.items()})
    assert max(load.values()) == 7
    tight = {frozenset(cells[j]) for j, n in load.items() if n == 7}
    order = {x: i for i, x in enumerate(sorted(v))}
    basis = {}
    for xs in tight:
        mask = sum(1 << order[x] for x in xs)
        while mask:
            i = mask.bit_length() - 1
            if i not in basis:
                basis[i] = mask
                break
            mask ^= basis[i]
    assert len(basis) == rank and len(set().union(*tight)) == covered
    assert len(tight) == nrows
    print("PASS count relaxation, GF(2) rank", len(basis))

    used = set()
    cuts = rows(tag + "parity")
    assert len(cuts) == ncuts
    for centers in cuts:
        support = set()
        odd = set()
        for j in centers:
            assert load[j] == 7
            support.update(cells[j])
            odd.symmetric_difference_update(cells[j])
        assert len(odd) == 1 and 0 < v[next(iter(odd))] < 7
        assert v[next(iter(odd))] != 7 * (len(centers) % 2)
        assert used.isdisjoint(support)
        used.update(support)
    print("PASS", len(cuts), "disjoint parity contradictions")


verify("", 2574, 967, 962, 962, 1282, 11)
verify("exact_", 2573, 932, 927, 932, 1246, 9)
