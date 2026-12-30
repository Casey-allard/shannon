"""Verify the Ocean 707 restriction given the pinned strongest.json or - for stdin."""
import json
import sys
from hashlib import sha256
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")

sys_stdin = sys.argv[1] == "-"
raw = sys.stdin.buffer.read() if sys_stdin else Path(sys.argv[1]).read_bytes()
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


def expansion(left, right):
    mates = matching(left, right)
    D = {x: {mates[y] for y in H[x] & right} for x in left}
    rev = {x: set() for x in left}
    for x in D:
        for y in D[x]:
            rev[y].add(x)
    for removed in left:
        root = min(left - {removed})
        for graph in (D, rev):
            stack = [root]
            seen = {removed, root}
            while stack:
                new = graph[stack.pop()] - seen
                stack.extend(new)
                seen.update(new)
            assert seen == left
    assert min(map(len, D.values())) == 3
    print("strong after each deletion, minimum left degree 3", len(left))


def positive(matrix):
    # Subtract n on the diagonal to dominate symmetric rounding errors.
    n = len(matrix)
    a = [[v*10**9 for v in row] for row in matrix]
    for i in range(n):
        p = a[i][i]
        assert p > 0
        for j in range(i+1, n):
            for k in range(j, n):
                val = a[j][k] - a[i][j]*a[i][k]//p
                a[j][k] = val - (n if j == k else 0)
    print("positive pivots", n)


expansion(U, V)
expansion(A | V, B | U)
data = Path(__file__).resolve().parents[1] / "data" / "interface_bound.txt"
X, weights = [list(map(int, part.split())) for part in data.read_text().strip().split("\n\n")]
panel = set(X)
assert len(panel) == len(X) == 201 and panel <= all_words - common
assert K | A | B <= panel
assert len(matching(U-panel, V-panel)) == 237
edges = [(i, j) for i, x in enumerate(X) for j, y in enumerate(X)
         if i < j and y in H[x]]
assert len(edges) == len(weights) == 442
den = 10**6
price = 98969334
matrix = [[price*(x == y)-den for x in X] for y in X]
for (i, j), w in zip(edges, weights, strict=True):
    matrix[i][j] = matrix[j][i] = w-den
positive(matrix)
print("upper numerator, denominator", (237+32)*den+price, den)

for side in W, Y:
    # Test all 16807 letters, including words outside the restricted alphabet.
    counts = [0]*(7**5)
    for x in side:
        for y in H[x]:
            counts[y] += 1
    assert min(counts) == 1
    assert {y for y, c in enumerate(counts) if c == 1} == side | J
    endpoints = [next(iter(H[y] & side)) for y in J]
    assert len(set(endpoints)) == len(J) == 10
    assert not set(endpoints) & common
print("both seeds maximal, same ten single-contact outsiders, injective endpoints")

# Independent binary decisions in the five two-block rectangles.
layers = [K, A, U, V, B]
rectangles = [(g, layers[(2*i+3) % 5]) for i, g in enumerate(layers)]
assert sum(len(g)*len(h) for g, h in rectangles) == 112250
for i, (g, h) in enumerate(rectangles):
    for f, j in rectangles[:i]:
        assert all(not H[x] & f for x in g) or all(not H[y] & j for y in h)
quiet = {v for v in V if not H[v] & B}
assert len(quiet) == 310
trades = {}
for k in K:
    b, = H[k] & B
    for v in quiet:
        for old, new in [((k, v), (b, v)), ((v, b), (v, k))]:
            assert any(old[0] in g and old[1] in h for g, h in rectangles)
            assert not any(new[0] in g and new[1] in h for g, h in rectangles)
            conflicts = {(i, j) for g, h in rectangles
                         for i in H[new[0]] & g for j in H[new[1]] & h}
            assert conflicts == {old}
            trades[new] = old
assert len(trades) == len(set(trades.values())) == 3100
# New pairs lie in two separated rectangles, B x quiet and quiet x K.
assert all(not H[v] & B for v in quiet)
print("independent two-block substitutions", len(trades))

# If the contacts with a seed lie in a pair, double-contact words
# form a clique adjacent to both single-contact classes.
both = {}
for side in W, Y:
    contacts = [set() for _ in range(7**5)]
    for x in side:
        for z in H[x]:
            contacts[z].add(x)
    doubles = {}
    for z, c in enumerate(contacts):
        if len(c) == 2:
            doubles.setdefault(frozenset(c), set()).add(z)
    assert len(doubles) == 250
    for pair, candidates in doubles.items():
        if pair <= common:
            both.setdefault(pair, set()).update(candidates)
        singles = {x for x in side | J if contacts[x] <= pair}
        for z in candidates:
            assert singles | candidates <= hood(z)
    print("robust double-contact pairs", len(doubles))
assert not both
print("common pairs with double contacts", len(both))
