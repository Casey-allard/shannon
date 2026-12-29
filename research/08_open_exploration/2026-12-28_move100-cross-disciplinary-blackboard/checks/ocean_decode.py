"""Verify public separation on the physical plans. No imports from Ocean."""

import itertools
import json
import sys
from collections import Counter
from functools import cache
from hashlib import sha256
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")


def load(path, digest):
    data = Path(path).read_bytes()
    assert sha256(data).hexdigest() == digest, path
    return json.loads(data)


doc = load(
    "pairpass3/strongest.json",
    "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e",
)
book = load(
    "witness/schedule.json",
    "feb969b9bf8540c4a6d17f65634e8b71fff1c324b749b50c1218ee42edd7a73c",
)
wild, nodes, leaves, plans = load(
    sys.argv[1], "d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7"
)


leaves = {int(i): w for i, w in leaves.items()}
print(wild, len(nodes), len(leaves), len(plans))


@cache
def bounds(i):
    op, t = nodes[i]
    assert 0 <= i < len(nodes)
    if i == wild:
        return 1, len(book["tables"])
    if i in leaves:
        return 1, 1
    if op in ("call", "unturned"):
        k, j, q = t
        assert 1 <= k <= len(sizes) and 0 <= j < sizes[k - 1] and q in (0, 1)
        return k, k
    if op == "filter":
        assert t[1] in range(4)
        return bounds(t[0])
    if op == "sum":
        l, h = zip(*(bounds(j) for j in t))
        assert max(l) <= min(h), (i, t, l, h)
        return max(l), min(h)
    if op == "product":
        return tuple(map(sum, zip(*(bounds(j) for j in t))))
    raise ValueError(i, op, str(t)[:90])


multi = Counter()


@cache
def form(i, w):
    op, t = nodes[i]
    a, b = bounds(i)
    assert a <= w <= b, (i, w, a, b)
    if op == "product":
        x, y = t
        l, r = bounds(x)
        u, v = bounds(y)
        lo = max(l, w - v)
        hi = min(r, w - u)
        if lo < hi:
            multi[i, w, lo, hi] += 1
        return (x, lo), (y, w - lo)
    if op == "sum":
        return tuple((j, w) for j in t)
    if op == "filter":
        return ((t[0], w),)
    return ()


@cache
def descend(i, w):
    for e in form(i, w):
        descend(*e)


sizes = list(map(len, book["routes"][0]))
assert len(plans) == 4240 and wild not in leaves
assert nodes[wild][0] == "constant"
assert [(k, j) for k, j, p in plans] == [
    (k, j) for k, row in enumerate(book["tables"], 1) for j in range(len(row))
]
for k, j, p in plans:
    for s, i in p:
        descend(i, k)
        tag, trees = book["tables"][k - 1][j]
        base = tag.split(".")[0] in ("small", "base")
        assert len(s) == len(trees) and set(s) <= set("BHVTIGXLJRKYZW*")
        assert base or tag == "p" or s[0] == "*"
print("multi", len(multi), multi.most_common(5), descend.cache_info())
assert not multi
C = doc


def iso(x):
    a, b, c, d, e = [x // 7**j % 7 for j in range(5)]
    return sum(t % 7 * 7**j for j, t in enumerate((4 - a, 5 + c, 4 - e, -b, 2 + d)))


@cache
def box(x):
    assert type(x) == int and 0 <= x < 7**5
    cells = [0]
    for j in range(5):
        p = 7**j
        cells = [i + ((x // p + z) % 7) * p for i in cells for z in (0, 1)]
    return sum(1 << i for i in cells)


def union(L):
    u = 0
    for x in L:
        assert not u & box(x)
        u |= box(x)
    return u


ex = {700, 11554}
reserved = union(ex)
E = set(C["seed"]["N"]) - ex
O = set(C["seed"]["A"] + C["seed"]["D"])
EV = union(E)
OD = union(O)
assert not EV & OD and set(map(iso, ex)) == ex


@cache
def signs(x):
    a = []
    y = x
    for _ in range(4):
        b = box(y)
        assert b & (EV | OD)
        a.append(int(bool(b & EV)) - int(bool(b & OD)))
        y = iso(y)
    assert y == x
    return tuple(a)


covers = {}
frozen = {}
for i, L in leaves.items():
    covers[i] = union(L)
    assert not covers[i] & reserved
    op, t = nodes[i]
    assert op == "constant" and all(d == 1 for d, x, n in t)
    assert Counter(map(signs, L)) == {tuple(x): n for d, x, n in t}
    frozen[i] = {
        1 if x in E else -1 if x in O else 0 for x in (iso(iso(iso(w))) for w in L)
    }


@cache
def parity(i, w):
    if i in leaves:
        return frozen[i]
    op, t = nodes[i]
    if op == "sum":
        return set().union(*(parity(*j) for j in form(i, w)))
    if op == "product":
        l, r = form(i, w)
        return {x * y for x in parity(*l) for y in parity(*r)}
    if op == "filter":
        return parity(t[0], w)
    return {0}


@cache
def unpack(e):
    if nodes[e[0]][0] == "product":
        l, r = form(*e)
        return unpack(l) + unpack(r)
    return (e,)


@cache
def span(A, B):
    # Cut misaligned expressions at the first shared boundary.
    if len(A) == len(B) == 1:
        return apart(A[0], B[0])
    i = j = 1
    u, v = A[0][1], B[0][1]
    while u != v:
        if u < v:
            u += A[i][1]
            i += 1
        else:
            v += B[j][1]
            j += 1
    if i < len(A):
        return span(A[:i], B[:j]) or span(A[i:], B[j:])
    for X, Y in [(A, B), (B, A)]:
        if len(X) == 1:
            op, t = nodes[X[0][0]]
            if op in ("call", "unturned") and t[2]:
                result = {1}
                for a in Y:
                    result = {x * y for x in result for y in parity(*a)}
                if result <= {1}:
                    return True
        for k, (i, w) in enumerate(X):
            op, t = nodes[i]
            if op == "sum":
                return all(span(X[:k] + unpack(z) + X[k + 1 :], Y) for z in form(i, w))
            if op == "filter":
                return span(X[:k] + unpack((t[0], w)) + X[k + 1 :], Y)
    return False


@cache
def apart(a, b):
    if a > b:
        return apart(b, a)
    i, w = a
    j, width = b
    assert w == width
    op, t = nodes[i]
    oq, s = nodes[j]
    # Physical blocks collide exactly when their output boxes intersect.
    if i in covers and j in covers:
        return not (covers[i] & covers[j])
    if a == b:
        return False
    if op == oq and op in ("call", "unturned"):
        return t[:2] == s[:2] and t[2] != s[2]
    # Side one avoids the image of the ordinary even reference.
    if op in ("call", "unturned") and t[2] and parity(*b) <= {1}:
        return True
    if oq in ("call", "unturned") and s[2] and parity(*a) <= {1}:
        return True
    if op == oq == "filter" and t[0] == s[0] and t[1] ^ s[1] == 1:
        return True
    if op == oq == "product":
        (x, y), (u, v) = form(*a), form(*b)
        if x[1] == u[1]:
            return apart(x, u) or apart(y, v)
        return span(unpack(a), unpack(b))
    if op == "sum":
        return all(apart(x, b) for x in form(*a))
    if oq == "sum":
        return all(apart(a, x) for x in form(*b))
    if op == "filter":
        return apart((t[0], w), b)
    if oq == "filter":
        return apart(a, (s[0], w))
    return False


@cache
def valid(i, w):
    op, _ = nodes[i]
    c = form(i, w)
    if not all(valid(*x) for x in c):
        return False
    if op == "sum":
        for x, y in itertools.combinations(c, 2):
            if not apart(x, y):
                print("sum fail", i, w, x, y)
                return False
    return True


edges = [
    "BH",
    "BV",
    "TH",
    "TV",
    "TI",
    "TG",
    "IG",
    "IH",
    "GV",
    "IX",
    "XV",
    "JH",
    "KV",
    "JG",
    "KI",
    "JK",
    "LH",
    "LR",
    "LI",
    "LV",
    "RI",
    "RV",
    "GL",
    "JR",
    "KL",
    "YH",
    "YK",
    "YR",
    "YZ",
    "YW",
    "ZH",
    "ZV",
    "ZK",
    "ZR",
    "WV",
]
full = set(edges) | {s[::-1] for s in edges}


def check(k, j, p):
    for s, i in p:
        if not valid(i, k):
            return False
    for (x, i), (y, h) in itertools.combinations(p, 2):
        if not any(a + b in full for a, b in zip(x, y, strict=True)) and not apart(
            (i, k), (h, k)
        ):
            print("row fail", k, j, x, i, y, h)
            return False
    return True


for k, j, p in plans:
    assert check(k, j, p), (k, j)
print("All 4240 plans passed", apart.cache_info())
