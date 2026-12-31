"""Independent partial-code mass in units of 2^-192. Use after ocean_decode.py."""

import json
import lzma
import sys
import time
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, product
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


hull_mode = sys.argv[4:] == ["--hull"]
adaptive = hull_mode or sys.argv[4:] == ["--adaptive"]
active = None
if adaptive or sys.argv[4:] == ["--retuned"]:
    # Only existing active slots may change. Dimension checks occur in tree().
    def changes(a, b):
        if isinstance(a, list):
            assert isinstance(b, list)
            return sum(changes(x, y) for x, y in zip(a, b, strict=True))
        if type(a) is int and a >= 0:
            assert type(b) is int and b >= 0
            return int(a != b)
        assert type(a) is type(b) and a == b
        return 0

    root = Path(__file__).resolve().parents[1]
    updated = load(
        root / "data/ocean_terminal.json",
        "4495eb8646f8589523f5556720493d0fe2332af278e6339b3f96d5293cc81630",
    )
    assert changes(book["terminal"], updated) == 94
    book["terminal"] = updated
elif sys.argv[4:]:
    raise ValueError("Unknown option")

rate = Fraction(sys.argv[2])
depth = int(sys.argv[3])
assert 3 < rate < 4 and depth > 0
P = {(k, j): p for k, j, p in plans}
bits = 192
one = 1 << bits
unit = (one * rate.denominator**5) // rate.numerator**5


def prefix(price, n, cap):
    v = price
    for _ in range(cap):
        v = price + ((price * n * v) >> bits)
    return v


z = prefix(unit, 2, 12)
extra = prefix(z, 30, 20)
exit_words = {700, 11554}
base = {a: set(b) - exit_words for a, b in doc["seed"].items()}


@cache
def box(i):
    cells = [0]
    for p in (1, 7, 49, 343, 2401):
        cells = [a + (i // p + b) % 7 * p for b in range(2) for a in cells]
    return sum(1 << x for x in cells)


def cover(S):
    v = 0
    for i in S:
        assert not v & box(i)
        v |= box(i)
    return v


alphabet = set.union(*base.values())
hits = Counter()
for i in alphabet:
    for p in product(
        *[[(i // u + e) % 7 * u for e in range(2)] for u in (1, 7, 49, 343, 2401)]
    ):
        hits[sum(p)] += 1
overlap = sum(1 << p for p, x in hits.items() if x > 1)
escape = {i for i in alphabet if not overlap & box(i)}
assert len(escape) == 30 and escape <= base["B"] & base["N"]
assert not cover(exit_words) & sum(1 << p for p in hits)
reference = base["N"] | base["A"] | base["D"]
assert len(reference) == sum(len(base[a]) for a in "NAD") == 365
E, O = cover(base["N"]), cover(base["A"] | base["D"])
assert not E & O


@cache
def profile(i):
    x = i
    r = []
    for _ in range(4):
        assert box(i) & (E | O)
        r.append(int(bool(box(i) & E)) - int(bool(box(i) & O)))
        a, b, c, d, e = [i // p % 7 for p in (1, 7, 49, 343, 2401)]
        i = sum(
            p * (s % 7)
            for p, s in zip((1, 7, 49, 343, 2401), (4 - a, c + 5, 4 - e, -b, d + 2))
        )
    assert i == x
    return tuple(r)


def relation(words):
    return {v for w in words.split() for v in (w, w[::-1])}


full = relation(
    "BH BV TH TV TI TG IG IH GV IX XV JH KV JG KI JK LH LR LI LV RI RV GL JR KL YH YK YR YZ YW ZH ZV ZK ZR WV"
)
plain = relation("NH NV NA ND AD AH DV")
pairs = ("pq", "rs", "uv")


def atom(turn, encoded):
    x = {k: v - escape if encoded else v for k, v in base.items()}
    if turn:
        x.update(A=x["D"], D=x["A"], H=x["V"], V=x["H"])
    x.update(
        L=x["N"],
        T=x["N"],
        Z=x["N"],
        R=x["D"],
        G=x["D"],
        K=x["D"],
        I=x["A"],
        Y=x["A"],
        W=x["N"] | x["D"],
        X=x["N"] | x["D"],
        J=x["N"] | x["A"],
    )
    assert all(x.values())
    sets = {k: cover(v) for k, v in x.items()}
    assert all(not sets[i] & sets[j] for i, j in full | plain)
    return {k: len(v) * (extra if encoded else z) for k, v in x.items()} | {"*": one}


atoms = {(a, b): atom(a == "b", b) for a in "ab" for b in (False, True)}


@cache
def join(modes, spine):
    def side(j, second):
        if not modes:
            return ["IG", "GG"] if second else ["TG"]
        if modes[j]:
            return [pairs[j][second] + ("I" if j == 1 else "G")]
        return [
            letter + ("I" if j == 1 else "G") for letter in ("AD" if second else "N")
        ]

    g, h = side(0, False), side(0, True)
    if modes:
        p, q = side(1, False), side(1, True)
        y, l = side(2, False), side(2, True)
    else:
        p, q, y, l = ["TI"], ["II", "GI"], g, h
    terms = {
        "B": ["BB", "HG", "VI", "DV", "AH"],
        "H": ["HT", "NV"],
        "V": ["VT", "NH"],
        "T": ["TT"] + h + q,
        "I": ["IT"] + g,
        "G": ["GT"] + p,
        "X": ["XT", "*I"] + h,
        "L": ["LT"] + h,
        "R": ["RT", "*I"],
        "J": ["JT", "*G"],
        "K": ["KT", "*I"],
        "Y": ["YT"] + y,
        "Z": ["ZT"] + l,
    }
    terms["W"] = terms["Z"] + terms["K"]
    if not modes:
        assert not spine
        terms = {
            a: [b.translate(str.maketrans("NAD", "TIG")) for b in lst]
            for a, lst in terms.items()
        }
    if spine:
        terms.update(N=["NN", "AA", "AD", "DA", "DD"], A=["AN", "ND"], D=["DN", "NA"])
    left = full | (plain | relation("pq qN rs sN uv vN") if modes else set())

    def sep(t, u):
        return (
            t[0] + u[0] in left
            or t[1] + u[1] in full
            or (spine and t[1] + u[1] in plain)
        )

    assert all(sep(t, u) for lst in terms.values() for t, u in combinations(lst, 2))
    assert all(sep(t, u) for i, j in full for t in terms[i] for u in terms[j])
    if spine:
        # Right child plain. Substitute the three promoted ordinary roles.
        tr = str.maketrans("TIG", "NAD")
        ordinary = {
            a: sorted(x + y.translate(tr) for x, y in terms[a]) for a in "BHVNAD"
        }
        wanted = {
            "B": "BB HD VA DV AH",
            "H": "HN NV",
            "V": "VN NH",
            "N": "NN AA AD DA DD",
            "A": "AN ND",
            "D": "DN NA",
        }
        assert ordinary == {a: sorted(r.split()) for a, r in wanted.items()}
        assert all(
            sep(t, u) for i, j in plain for t in ordinary[i] for u in ordinary[j]
        )
        if not any(modes):
            assert all(
                sorted(w.translate(tr) for w in terms[x]) == ordinary[y]
                for x, y in zip("TIG", "NAD")
            )
    assert all(y != "*" for row in terms.values() for _, y in row)
    return terms


def freeze(t):
    return tuple(map(freeze, t)) if type(t) == list else t


@cache
def width(t):
    return 1 if type(t) == str else width(t[0]) + width(t[1])


@cache
def tree(t, mode="main", encoded=True):
    assert mode == "main" or not encoded
    if type(t) == str:
        return atoms[t, encoded]
    a, b, *slots = t
    if slots:
        assert len(slots) == 3
        left = tree(a, "plain" if mode == "plain" else "spine", False).copy()
        right = tree(b, "main" if mode == "main" else "plain", encoded)
        for (p, q), j in zip(pairs, slots):
            if j != -1:
                if active is not None:
                    j = series[t, mode, encoded, p][active]
                assert (
                    mode != "plain"
                    and type(j) is int
                    and 0 <= j < len(current[width(a)])
                )
                left[p], left[q] = split(width(a), j)
    else:
        assert mode == "main"
        left, right = tree(a), tree(b)
    terms = join(tuple(j != -1 for j in slots), mode != "main")
    return {
        a: sum(left[i] * right[j] for i, j in L) >> bits for a, L in terms.items()
    } | {"*": one}


signs = list(product((-1, 0, 1), repeat=4))
mul = {x: {y: tuple(i * j for i, j in zip(x, y)) for y in signs} for x in signs}
idx = {x: i for i, x in enumerate(signs)}
zero = (0,) * 4


def combine(A, B):
    out = {}
    for x, a in A.items():
        row = mul[x]
        for y, b in B.items():
            t = row[y]
            out[t] = out.get(t, 0) + a * b
    return {t: v >> bits for t, v in out.items()}


def leaf(L):
    return {x: n * z for x, n in Counter(map(profile, L)).items()}


const = {int(i): {1: leaf(L)} for i, L in leaves.items()}
const[wild] = {0: {(1,) * 4: one}}
initial = {0: {(1,) * 4: one}}
for k in range(1, 12):
    initial[k] = combine(initial[k - 1], leaf(reference))
current = {k: [initial[k]] * len(r) for k, r in enumerate(book["routes"][0], 1)}


@cache
def frontier(k):
    # Upper concave envelope of (largest rotated negative mass, total).
    points = {}
    for row in current[k]:
        x = max(sum(v for t, v in row.items() if t[i] < 0) for i in range(4))
        points[x] = max(points.get(x, 0), sum(row.values()))
    hull = []
    for x, y in sorted(points.items()):
        while len(hull) >= 2:
            (c, d), (a, b) = hull[-2:]
            if (b - d) * (x - a) > (y - b) * (a - c):
                break
            hull.pop()
        hull.append((x, y))
    return hull


@cache
def split(k, j):
    h = current[k][j]
    v = sum(n for t, n in h.items() if t[0] < 0)
    total = sum(h.values())
    if hull_mode and active is not None:
        # Keep the scheduled negative lower estimate. Maximize total
        # at abscissa >= v, rounding only the final interpolation down.
        hull = frontier(k)
        best = max(y for x, y in hull if x >= v)
        for (a, b), (x, y) in zip(hull, hull[1:]):
            if a < v < x:
                best = max(best, (b * (x - v) + y * (v - a)) // (x - a))
        assert best >= total
        total = best
    return total - v, v


def add(target, src):
    for x, y in src.items():
        target[x] = target.get(x, 0) + y


def rotate(H, q):
    if q == 0:
        return H
    return {t[q:] + t[:q]: a for t, a in H.items()}


@cache
def node(i):
    if i in const:
        return const[i]
    op, t = nodes[i]
    out = {}
    # Outer keys record occupied width. The inner keys are four signs.
    if op == "sum":
        for j in t:
            for d, h in node(j).items():
                add(out.setdefault(d, {}), h)
    elif op == "product":
        for d, A in node(t[0]).items():
            for e, B in node(t[1]).items():
                add(out.setdefault(d + e, {}), combine(A, B))
    elif op == "filter":
        j, v = t
        assert v in range(4)
        for d, h in node(j).items():
            out[d] = {
                x: m
                for x, m in h.items()
                if (x[0] == 1 if v < 2 else x[0] != 0) == v % 2
            }
    else:
        assert op in ("call", "unturned")
        k, j, q = t
        assert 0 <= j < len(current[k]) and q in (0, 1)
        h = rotate(current[k][j], int(op == "call"))
        out[k] = {x: v for x, v in h.items() if (x[-1] < 0) == q}
    return out


def cost(cols, w):
    r = one
    for col, x in zip(cols, w, strict=True):
        r = r * col[x] >> bits
    return r


@cache
def specs(k, j):
    tag, t = book["tables"][k - 1][j]
    if tag.split(".")[0] in ("base", "small"):
        return freeze(t)
    return (freeze(t[0][1]) if tag == "p" else None, freeze(t[1]), freeze(t[2]))


@cache
def slot(k, j):
    cols = [tree(t) if t is not None else {"*": one} for t in specs(k, j)]
    policy = book["continuations"][k - 1][j]
    raw = {}
    for w, i in P[k, j]:
        a = cost(cols, w)
        for d, h in node(i).items():
            r = raw.setdefault(k - d, {})
            for x, m in h.items():
                r[x] = r.get(x, 0) + a * m
    out = {}
    # Complete only the free sites left by the raw public plan.
    for n, R in raw.items():
        assert 0 <= n <= k
        if n == 0:
            add(out, {x: m >> bits for x, m in R.items()})
            continue
        groups = {}
        opts = policy.get(str(n), {})
        for x, m in R.items():
            j0 = book["fill"][n - 1] if x[0] == 1 else -1 if x[0] == -1 else -2
            a, q = opts.get(str(idx[x]), (j0, 0))
            assert -2 <= a < len(current[n]) and q in range(4)
            groups.setdefault((a, q), {})[x] = m >> bits
        for (a, q), part in groups.items():
            if a == -2:
                out[zero] = out.get(zero, 0) + sum(part.values())
            else:
                add(
                    out,
                    combine(part, rotate(initial[n] if a == -1 else current[n][a], q)),
                )
    return out


def terminal():
    C = list(map(tree, freeze(book["terminal"])))
    return sum(cost(C, w) for w in doc["inner"][0])


if adaptive:
    data = (root / "artifacts/ocean_slots.json.xz").read_bytes()
    assert sha256(data).hexdigest() == (
        "c0269ce1a4adae48defe8ea8d44ed089bc065b587fac7aac1dc5e20489c9bb2b"
    )
    keys, streams = json.loads(lzma.decompress(data))
    series = {freeze(k): bytes(v) for k, v in zip(keys, streams, strict=True)}
    assert len(series) == len(keys) == 10073
    assert depth <= 1282 and all(len(v) == 1182 for v in series.values())

    @cache
    def check_keys(t, mode="main", encoded=True):
        if isinstance(t, str):
            return
        a, b, *slots = t
        if not slots:
            check_keys(a)
            check_keys(b)
            return
        check_keys(a, "plain" if mode == "plain" else "spine", False)
        check_keys(b, "main" if mode == "main" else "plain", encoded)
        for pair, j in zip(pairs, slots, strict=True):
            if j != -1:
                key = (t, mode, encoded, pair[0])
                assert mode != "plain" and max(series[key]) < len(current[width(a)])
                used.add(key)

    used = set()
    for k, js in enumerate(book["routes"][-1], 1):
        for j in set(js):
            for template in specs(k, j):
                if template is not None:
                    check_keys(template)
    assert len(used) == 9983
    for template in freeze(book["terminal"]):
        check_keys(template)
    assert set(series) == used and sum(len(set(v)) > 1 for v in series.values()) == 9333
    del keys, streams

terminal_words = doc["inner"][0]
assert len(book["terminal"]) == 3 and all(
    len(w) == 3 and "*" not in w for w in terminal_words
)
assert all(
    any(a + b in full for a, b in zip(u, v)) for u, v in combinations(terminal_words, 2)
)
sizes = list(map(len, book["routes"][0]))
for route in book["routes"]:
    assert list(map(len, route)) == sizes
    assert all(
        0 <= j < len(book["tables"][k]) for k, row in enumerate(route) for j in row
    )
# Check every private template and row even if the schedule skips it.
for (k, j), rows in P.items():
    columns = [tree(t) if t is not None else {"*": one} for t in specs(k, j)]
    for labels, _ in rows:
        cost(columns, labels)
# Rows read only the previous round. Reset all state-dependent caches.
start = time.monotonic()
for i in range(depth):
    for f in (tree, split, frontier, node, slot):
        f.cache_clear()
    if adaptive and i >= 100:
        active = i - 100
        routes = book["routes"][-1]
    else:
        routes = book["routes"][min(i, len(book["routes"]) - 1)]
    current = {k: [slot(k, j) for j in js] for k, js in enumerate(routes, 1)}
    if i < 3 or (i + 1) % 50 == 0 or i + 1 == depth:
        tree.cache_clear()
        split.cache_clear()
        frontier.cache_clear()
        margin = terminal() - one
        print(
            i + 1, margin, margin / one, round(time.monotonic() - start, 2), flush=True
        )

print("PASS" if margin > 0 else "No lower certificate", rate, depth, margin, one)

if adaptive and not hull_mode and depth == 1282 and rate == Fraction("3.25885888402"):
    assert margin == 7019538841865057492246229672235492056870263251201833318

if adaptive and not hull_mode and depth == 1282 and rate == Fraction("3.2588588840205"):
    assert margin == 2577773127029483179241532990229864981826396221153486689

if hull_mode and depth == 1250 and rate == Fraction("3.258858884021"):
    assert margin == 130061176880465106110507416743467654339325342714067597
