"""Check both signed Ocean block prices on the pinned G267 seed."""
import json
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")

raw = sys.stdin.buffer.read() if sys.argv[1] == "-" else Path(sys.argv[1]).read_bytes()
assert (
    sha256(raw).hexdigest()
    == "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e"
)
seed = json.loads(raw)["seed"]
W = set().union(*(seed[a] for a in "NAD"))


def rotate(x):
    a, b, c, d, e = [x // 7**j % 7 for j in range(5)]
    return sum(t % 7 * 7**j for j, t in enumerate((4 - a, 5 + c, 4 - e, -b, 2 + d)))


def hood(x):
    values = [0]
    for p in (1, 7, 49, 343, 2401):
        values = [v + p * ((x // p + i) % 7) for v in values for i in (-1, 0, 1)]
    return set(values)


Y = set(map(rotate, W))
J = {x for x in range(7**5) if x not in W and len(hood(x) & W) == 1}
H = {x: hood(x) for x in W | Y | J}
K = {x for x in J if x == min(H[x] & J)}
common = W & Y
A, B = ({x for x in side if H[x] & K} for side in (W, Y))
U, V = Y-common-B, W-common-A
all_words = K | W | Y
assert len(all_words) == 707 and len(common) == 32
assert list(map(len, (K, A, U, V, B))) == [5, 5, 330, 330, 5]
for side in W, Y, K:
    assert all(H[x] & side == {x} for x in side)
assert all(H[x] & all_words == {x} for x in common)


def matching(left, right):
    assert len(left) == len(right) and not left & right
    mates = {}
    N = {x: sorted(H[x] & right) for x in left}

    def add(x, seen):
        for y in N[x]:
            if y not in seen:
                seen.add(y)
                if y not in mates or add(mates[y], seen):
                    mates[y] = x
                    return True
        return False

    for x in sorted(left):
        assert add(x, set())
    assert set(mates) == right and set(mates.values()) == left
    assert all(y in H[x] for y, x in mates.items())
    return mates


cycles = {
    6110: [8505, 10913, 13320, 15664, 1609, 3660, 6013, 6406],
    6494: [4092, 1356, 15363, 13011, 10665, 8601, 6241, 5848],
    12277: [10219, 7525, 9576, 11628, 14028, 14328, 9856, 7511],
    13158: [12864, 10512, 10904, 13696, 10652, 13108, 10412, 10077],
    13358: [13364, 13666, 15683, 12981, 10917, 13016, 12385, 15136],
    13677: [13425, 13761, 14048, 11248, 11632, 11283, 8924, 11373],
    14733: [2385, 2722, 5424, 3079, 972, 15083, 340, 2685],
    15685: [15643, 16043, 16000, 16349, 16013, 1321, 3288, 839],
    15910: [16204, 2182, 2232, 4333, 1589, 15953, 1842, 2177],
    16046: [16040, 15738, 13672, 16423, 1680, 16388, 16676, 13925],
}
L, R = W - common, Y - common
assert len(W) == len(Y) == 367 and J == cycles.keys() and len(J) == 10
assert not (J & (W | Y))
assert all(len(H[x] & J) == 2 for x in J)
Z = set()
for j, c in cycles.items():
    assert len(set(c)) == len(c) == 8 and not Z.intersection(c)
    Z.update(c)
    assert set(c[::2]) <= L and set(c[1::2]) <= R
    assert H[j] & (W | Y) == {c[0], c[5]}
    assert all(c[i-1] in H[c[i]] for i in range(8))
    # Signed edge currents in eighths, starting with edge 0-1.
    a = [3, -3, 3, -3, 3, 5, -5, 5]
    assert [a[i-1]+a[i] for i in range(8)] == [8, 0, 0, 0, 0, 8, 0, 0]
    assert sum(a) == 8 and sum(v*v for v in a) == 120
assert len(matching(L-Z, R-Z)) == 295
print("10 cycles, 295 pairs, 32 common")


def box(x):
    out = [x]
    for p in (1, 7, 49, 343, 2401):
        out += [v + (p if v // p % 7 != 6 else -6*p) for v in out]
    return set(out)


I = set.intersection(*(set().union(*map(box, s)) for s in (W, Y)))
counts = Counter(len(box(x) & I) for x in set(range(7**5))-W-Y-J)
assert min(counts) == 1 and sum(counts.values()) == 16095
assert all(box(x) <= I for x in common)
assert all(not box(x) & I for x in J)
print(len(I), "shared outputs,", sum(counts.values()), "other letters")

need = {x: 32 - len(box(x) & I) - 4*(x in Z) for x in L | R}
assert min(need.values()) >= 0
edges = {x: sorted(H[x] & R) for x in L}
assigned = {y: [] for y in R}


def augment(x, seen):
    for y in edges[x]:
        if y in seen:
            continue
        seen.add(y)
        if len(assigned[y]) < need[y]:
            assigned[y].append(x)
            return True
        for i, old in enumerate(assigned[y]):
            if augment(old, seen):
                assigned[y][i] = x
                return True
    return False


for x in sorted(L):
    for _ in range(need[x]):
        assert augment(x, set())
used = Counter()
for y, xs in assigned.items():
    assert len(xs) == need[y] and set(xs) <= H[y] & L
    used.update(xs)
assert all(used[x] == need[x] for x in L)
assert len(I) + sum(used.values()) + 80*2 == 367*32
print(sum(used.values()), "residual units")

# Split at k/m = 1/51. The two bounds must each have strict slack.
from fractions import Fraction as F

target = F("367.5596")
assert F("3.2588588840205")**5 > target
assert (F("367.969334")+2)**51 < target**51 * F(7, 5)
assert F(358)**51 * F(15, 4) < target**51
print("358 threshold verified")
