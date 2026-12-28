"""Component checks for the line theorem, covers and G06."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from math import prod
import json

if not __debug__:
    raise RuntimeError("Run without -O")
root = next(p for p in Path(__file__).resolve().parents if (p/'lakefile.toml').exists())


def add(x, b, q=7):
    return tuple((i+j) % q for i, j in zip(x, b, strict=True))


def near(x, y, q=7):
    return all((i-j) % q in (0, 1, q-1) for i, j in zip(x, y, strict=True))


def code(B, q=7):
    return all(not near(x, y, q) for x, y in combinations(B, 2))


def square(B):
    bits = list(product(range(2), repeat=2))
    box = [[add(x, a) for a in bits] for x in B]

    def gen(prefix):
        i = len(prefix)
        if i == len(B):
            yield prefix
            return
        for a in range(4):
            if not any(near(box[i][a], box[j][b]) for j, b in enumerate(prefix)):
                yield from gen(prefix+(a,))

    patterns = set(gen(()))
    assert len(patterns) == 121
    for bit in (0, 1):
        cols = {tuple(bits[a][bit] for a in row) for row in patterns}
        chain = sorted(cols, key=sum)
        assert list(map(sum, chain)) == list(range(11))
        assert all(all(a <= b for a, b in zip(x, y, strict=True))
                   for x, y in zip(chain[:-1], chain[1:], strict=True))
        unit = tuple(int(i == bit) for i in range(2))
        edges = {(i, j) for i, x in enumerate(B) for j, y in enumerate(B)
                 if i != j and near(add(x, unit), y)}
        order = sorted(range(10), key=lambda i: sum(col[i] for col in cols))
        assert all(order.index(i) < order.index(j) for i, j in edges)
        assert all((i, j) in edges for i, j in zip(order, order[1:]))
    best = 0
    for t in patterns:
        extras = [(i, a) for i in range(10) for a in range(4)
                  if a != t[i] and t[:i]+(a,)+t[i+1:] in patterns]
        for flags in product(range(2), repeat=len(extras)):
            opts = [{a} for a in t]
            for flag, (i, a) in zip(flags, extras, strict=True):
                if flag:
                    opts[i].add(a)
            if all(v in patterns for v in product(*opts)):
                best = max(best, prod(map(len, opts)))
    assert best == 4
    for mask in range(1, 16):
        L = [a for i, a in enumerate(bits) if mask >> i & 1]
        area = len({add(a, b) for a in L for b in bits})
        u, v = (int(len({a[i] for a in L}) > 1) for i in range(2))
        diagonal = int(u and v and len(L) == 2)
        assert area >= 4+2*(u+v)-diagonal
    print("PASS: square, 121 patterns, two threshold chains, largest product 4")


def switches(B, digits, changes):
    assert code(B) and len(digits) == len(B)
    bits = list(product(range(2), repeat=len(B[0])))
    for flags in product(range(2), repeat=2):
        a = list(map(int, digits))
        for flag, (i, b) in zip(flags, changes, strict=True):
            if flag:
                assert a[i] != b
                a[i] = b
        C = [add(x, bits[j]) for x, j in zip(B, a, strict=True)]
        assert code(C) == (not all(flags))
        if all(flags):
            assert near(C[changes[0][0]], C[changes[1][0]])


def pentagon(B):
    assert code(B, 5)
    for i in range(len(B[0])):
        e = tuple(int(j == i) for j in range(len(B[0])))
        adj = [{k for k, y in enumerate(B) if near(add(x, e, 5), y, 5)} for x in B]
        for k in range(len(B)):
            reached = set(adj[k])-{k}
            while True:
                nxt = reached.union(*(adj[j] for j in reached))
                if nxt == reached:
                    break
                reached = nxt
            assert k in reached


def orientations(k):
    X = list(product(range(2), repeat=k))
    edges = [(x, i) for x in X for i in range(k) if not x[i] and sum(x[:i]) % 2 == 0]
    assert 4*len(edges) == (k+1)*2**k
    for x, y in combinations(X, 2):
        diff = [i for i in range(k) if x[i] != y[i]]
        if len(diff) >= 2:
            j = diff[1]
            assert sum(x[:j]) % 2 != sum(y[:j]) % 2
    if k <= 3:
        for signs in product(range(2), repeat=len(edges)):
            marked = {x: set() for x in X}
            for (x, i), side in zip(edges, signs, strict=True):
                marked[x[:i]+(side,)+x[i+1:]].add(i)
            assert all(any(x[i] != y[i] and i not in marked[x].intersection(marked[y])
                           for i in range(k)) for x, y in combinations(X, 2))


B = json.loads((root/'external/c7_proof_bundle/certificates/witness_k2_10.json').read_text())['words']
square(B)
switches(B, '0000010000', [(5, 0), (6, 1)])
catalog = (root/'search/upper/c7_cube_33_orbits.txt').read_text().splitlines()
for oid, digits, changes in [(467, '000400000000600006265111016000000', [(4, 4), (12, 3)]),
                             (928, '000404050060031235160131210460400', [(14, 3), (15, 0)])]:
    row = next(row for row in catalog if row.split()[:1] == [str(oid)])
    words = [(i, j//7, j % 7) for i, s in enumerate(row.split()[3:])
             for j in range(49) if int(s, 16) >> j & 1]
    assert len(words) == 33
    switches(words, digits, changes)
print("PASS: interfering switches on the square and on 467 and 928")
pentagon([(i, 2*i % 5) for i in range(5)])
pentagon([(i, 2*i % 5, (j+i*i) % 5, 2*j % 5) for i, j in product(range(5), repeat=2)])
print("PASS: pentagon diagonal and nonlinear keyed fourth power, all vertices on cycles")
for k in range(1, 9):
    orientations(k)
print("PASS: parity certificates through dimension eight")
bits = set(product(range(2), repeat=3))-{(1, 1, 1)}
assert {(x+2*y+4*z) % 7 for x, y, z in bits} == set(range(7))
print("PASS: G06 checksum bijection")
assert 108**25 < 2**169  # log2(108)/20 < 0.338


def fair_bits(B, q):
    masks = list(product(range(2), repeat=len(B[0])))
    for x, y in product(B, repeat=2):
        direct = sum(near(add(x, a, q), add(y, b, q), q) for a, b in product(masks, repeat=2))
        assert direct == prod((4, 3, 1, 0)[min((i-j) % q, (j-i) % q)]
                              for i, j in zip(x, y, strict=True))


lo, hi = F(554958131, 10**9), F(554958133, 10**9)
assert 1-lo-2*lo**2+lo**3 > 0 > 1-hi-2*hi**2+hi**3
T_up = 7/(1+2*lo)
assert 2/(1+2*hi**2)*(F(325884, 100000)/T_up)**2 > F(119, 100)
assert (T_up**2-10)*(1+hi)/(1-hi) < F(88, 25)
assert (6**12*9**13)**4 < 2**289
fair_bits(B, 7)
fair_bits([(i, 2*i % 5) for i in range(5)], 5)
print("PASS: fair mask contacts, growth above 1.19, square upper below 0.289 bits")
