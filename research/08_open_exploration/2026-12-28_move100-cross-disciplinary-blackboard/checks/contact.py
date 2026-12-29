"""Private Ocean trees. Exact domination test before active slot substitution."""

import json
import sys
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")
data = Path(sys.argv[1]).read_bytes()
assert (
    sha256(data).hexdigest()
    == "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e"
)
doc = json.loads(data)
S = {k: set(v) for k, v in doc["seed"].items()}
core = S["B"] & S["N"]
assert len(core) == 32 and {700, 11554} <= core


def hood(x):
    a = [0]
    for p in (1, 7, 49, 343, 2401):
        a = [v + p * ((x // p + j) % 7) for v in a for j in (-1, 0, 1)]
    return set(a)


P = set(map(frozenset, ["BN", "ABV", "BDH", "DHV", "AHV", "ABD"]))


def minimal(sets):
    return {v for v in sets if not any(w < v for w in sets)}


seen = set()
for x in range(7**5):
    h = hood(x)
    contacts = frozenset(i for i in S if S[i] & h)
    if x in core:
        assert contacts == set("BN") and h & set.union(*S.values()) == {x}
    if not h & core:
        seen.add(contacts)
assert minimal(seen) == P
assert {frozenset("".join(p).translate(str.maketrans("ADHV", "DAVH"))) for p in P} == P

alias = {
    "L": "N",
    "T": "N",
    "Z": "N",
    "R": "D",
    "G": "D",
    "K": "D",
    "I": "A",
    "Y": "A",
    "W": "ND",
    "X": "ND",
    "J": "NA",
}
rules = {
    "B": "BB HG VI GV IH",
    "H": "HT TV",
    "V": "VT TH",
    "T": "TT IG GG II GI",
    "I": "IT TG",
    "G": "GT TI",
    "X": "XT *I IG GG",
    "L": "LT IG GG",
    "R": "RT *I",
    "J": "JT *G",
    "K": "KT *I",
    "Y": "YT TG",
    "Z": "ZT IG GG",
    "W": "ZT IG GG KT *I",
}
rules = {k: v.split() for k, v in rules.items()}
terms = doc["inner"][0]
assert len(terms) == 18
sep = {
    u
    for w in [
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
    for u in (w, w[::-1])
}


def separated(x, y):
    return any(a + b in sep for a, b in zip(x, y, strict=True))


for flip in (False, True):
    base = dict(S)
    if flip:
        base.update(A=S["D"], D=S["A"], H=S["V"], V=S["H"])
    leaf = base | {k: set.union(*(base[x] for x in v)) for k, v in alias.items()}
    for s in leaf.values():
        assert all(hood(x) & s == {x} for x in s)
    for a, b in sep:
        assert all(not hood(x) & leaf[b] for x in leaf[a])
for v in rules.values():
    assert all(separated(x, y) for x, y in combinations(v, 2))
assert all(separated(x, y) for a, b in sep for x, y in product(rules[a], rules[b]))
assert all(separated(x, y) for x, y in combinations(terms, 2))

Q = {frozenset({"*"} | {i for i in rules if set(alias.get(i, i)) & p}) for p in P}


def join(a, b):
    return frozenset(
        {"*"} | {i for i, v in rules.items() if any(x in a and y in b for x, y in v)}
    )


while True:
    U = minimal(Q | {join(a, b) for a, b in product(Q, repeat=2)})
    if U == Q:
        break
    Q = U
assert len(Q) == 7
for triple in product(Q, repeat=3):
    assert any(all(x in s for x, s in zip(t, triple, strict=True)) for t in terms)
print(
    "PASS", len(seen), "leaf profiles, 6 minimal, 7 closed profiles, 343 terminal tests"
)
