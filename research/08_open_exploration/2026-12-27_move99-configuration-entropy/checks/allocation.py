"""Exact finite controls for M99.63–69. No optimization software required."""
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path


if not __debug__:
    raise RuntimeError("Run without -O")


def gap(a, b, q):
    return min((a-b)%q, (b-a)%q)


def matching(edges):
    mates = {}

    def augment(x, seen):
        for y in edges[x]:
            if y in seen:
                continue
            seen.add(y)
            if y not in mates or augment(mates[y], seen):
                mates[y] = x
                return True
        return False

    for x in edges:
        augment(x, set())
    return len(mates)


def test(words, q):
    n = len(words[0])
    graphs = [[{} for _ in range(2, q//2+1)] for _ in range(n)]
    for x, y in combinations(map(tuple,words), 2):
        diff = [i for i in range(n) if gap(x[i], y[i], q) >= 2]
        assert diff
        if len(diff) != 1:
            continue
        i, = diff
        s = gap(x[i], y[i], q)
        a,b = (x, y) if (y[i]-x[i])%q == s else (y, x)
        graphs[i][s-2].setdefault(a, []).append(b)
    return [[matching(g) for g in row] for row in graphs]


def cubic(q):
    return 8*q**3-4*q**2-4*q+1


ql, qh = F(".9009688679"), F(".9009688680")
assert cubic(ql) < 0 < cubic(qh)
ul, uh = 1/(2*qh), 1/(2*ql)
wl = 1+2*ul
assert F(3, 4) > 2*uh**2
assert 7*(2/wl)**37 < 1 and 2*(2/wl)**13 < 1
assert F(5, 4)**5*8 < wl**5
assert F("1.619")**2 > F("1.619")+1 and uh*F("1.619") < 1


def kappa(u):
    # Both entries increase throughout the enclosing interval.
    return sum(2*r/(1+r) for r in (2*u-u*u, 3*u-u*u-1))


assert F("1.416131") < kappa(ul) < kappa(uh) < F("1.416132")
print("PASS: midpoint, suffix, path and matching margins")

# The one-letter reciprocal graph reduces to separated differences ±3.
choices = [(2, 3), (3, 4), (4, 5)]
for a in range(7):
    for b in range(7):
        for s in choices:
            for t in choices:
                approved = (b-a) % 7 in s and (a-b) % 7 in t
                if approved:
                    assert gap(a+(s == choices[2]), b+(t == choices[2]), 7) == 3
                if s == t == choices[1]:
                    assert approved == (gap(a, b, 7) == 3)
print("PASS: reciprocal graph maps in both directions")

pentagon = [(i, 2*i % 5) for i in range(5)]
keyed = [x+((j+x[0]**2) % 5, 2*j % 5) for x in pentagon for j in range(5)]
for words in (pentagon, keyed):
    assert test(words, 5) == [[len(words)]]*len(words[0])
print("PASS: pentagon square and nonlinear keyed fourth power")

root = next(p for p in Path(__file__).resolve().parents if (p/'lakefile.toml').is_file())
expected = {
    10: [[9, 6], [9, 5]],
    33: [[30, 19], [31, 19], [31, 19]],
    108: [[107, 96], [102, 78], [107, 71], [107, 88]],
    367: [[357, 335], [361, 334], [357, 335], [359, 334], [359, 333]],
}
for size, rows in expected.items():
    name = f"witness_k{len(rows)}_{size}.json"
    words = json.loads((root/'external/c7_proof_bundle/certificates'/name).read_text())['words']
    assert len(words) == size and all(len(x) == len(rows) and set(x) <= set(range(7)) for x in words)
    assert test(words, 7) == rows
    print(f"PASS: {size} words, singleton matching counts {rows}")
assert min(map(sum, expected[367])) == 692 and F(692, 367) > kappa(uh)


def triangles(words):
    n = len(words[0])
    edges = [[set() for _ in words] for _ in range(n)]
    for a, b in combinations(range(len(words)), 2):
        x, y = words[a], words[b]
        diff = [i for i in range(n) if gap(x[i], y[i], 7) >= 2]
        if len(diff) == 1:
            edges[diff[0]][a].add(b)
            edges[diff[0]][b].add(a)
    result = []
    for i, adj in enumerate(edges):
        row = []
        for a in range(7):
            used = set()
            for j, x in enumerate(words):
                if x[i] != a:
                    continue
                for b in sorted(adj[j]-used):
                    if words[b][i] != (a+2) % 7:
                        continue
                    third = [c for c in adj[j] & adj[b] - used if words[c][i] == (a+4) % 7]
                    if third:
                        used.update((j, b, min(third)))
                        break
            row.append(len(used)//3)
        result.append(row)
    return result


counts = triangles(words)  # Last verified witness above, 367 words
assert len(words) == 367 and [min(row) for row in counts] == [41, 39, 41, 43, 42]
assert F(39, 367) > F(".106") > F(1, 21)
# r=2q-1 and s=1-r^2 using u=1/(2q) at the cubic root.
for q in (F(1, 2), F(2, 3), F(3, 4), F(4, 5), F(1)):
    u = 1/(2*q)
    assert 4*q*q*(2*u-u*u-(2*q-1)) == -cubic(q)
    assert 4*q*q*(3*u-u*u-1-(1-(2*q-1)**2)) == (2*q-1)*cubic(q)
assert 9*(2*ql-1)**2 > 4
print("PASS: weighted odd cycle bound and 35 disjoint triple packings")
