"""Exact mask controls. Completeness of upper counts uses the cube catalog."""
from collections import Counter
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Run without -O")

root = next(p for p in Path(__file__).resolve().parents if (p/'lakefile.toml').exists())
catalog = root/'search/upper/c7_cube_33_orbits.txt'


def add(x, y):
    return tuple((i+j) % 7 for i, j in zip(x, y))


def near(x, y):
    return all((i-j) % 7 in (0, 1, 6) for i, j in zip(x, y))


def code(C):
    return all(not near(x, y) for x, y in combinations(C, 2))


def read_catalog():
    for row in catalog.read_text().splitlines():
        if not row or row.startswith('#'):
            continue
        name, _, _, *slices = row.split()
        B = [(x, i//7, i % 7) for x, s in enumerate(slices)
             for i in range(49) if (int(s, 16) >> i) & 1]
        assert len(B) == 33 and code(B)
        yield int(name), B


def connected(G):
    seen, queue = {0}, [0]
    while queue:
        for y in G[queue.pop()]:
            if y not in seen:
                queue.append(y)
                seen.add(y)
    return len(seen) == len(G)


def shift_test(B):
    directions = list(product((-1, 0, 1), repeat=len(B[0])))
    obs = {}
    for j, y in enumerate(B):
        for v in directions:
            obs.setdefault(add(y, v), []).append(j)
    failures = []
    for v in directions:
        if next((i for i in v if i), 0) != 1:
            continue
        G = [obs[add(x, v)] for x in B]
        R = [[] for x in B]
        for i, nbrs in enumerate(G):
            assert i in nbrs
            for j in nbrs:
                R[j].append(i)
        if not (connected(G) and connected(R)):
            failures.append(v)
    return Counter(sum(map(abs, v)) for v in failures)


bits = list(product((0, 1), repeat=3))
points = list(product(range(7), repeat=3))
orbits = dict(read_catalog())
assert len(orbits) == 1016


def scan(B):
    # One bit per translation. Intersect the allowable translations of
    # every word under each signed coordinate permutation.
    box = [[add(x, e) for e in bits] for x in B]
    owner = {v: (i, j) for i, row in enumerate(box) for j, v in enumerate(row)}
    assert len(owner) == 33*8
    allowed = {x: sum(1 << j for j, y in enumerate(points) if add(x, y) in owner)
               for x in points}
    sols = set()
    for perm in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            rot = {x: tuple((x[i]*s) % 7 for i, s in zip(perm, signs)) for x in points}
            masks = {x: allowed[y] for x, y in rot.items()}
            for C in orbits.values():
                opts = (1 << 343)-1
                for x in C:
                    opts &= masks[x]
                    if not opts:
                        break
                while opts:
                    flag = opts & -opts
                    opts -= flag
                    shift = points[flag.bit_length()-1]
                    sol = [-1]*33
                    for x in C:
                        i, j = owner[add(rot[x], shift)]
                        assert sol[i] < 0
                        sol[i] = j
                    sols.add(bytes(sol))
    # Direct test of every positive witness, independent of catalog completeness.
    assert all(code([box[i][b] for i, b in enumerate(t)]) for t in sols)
    return box, sorted(sols)


def controls(box, sols):
    counts = [sum(all((b & j) == b for b in t) for t in sols)
              for j in (1, 2, 4, 3, 5, 6, 7)]
    choices = [{} for _ in box]
    for t in sols:
        for i, table in enumerate(choices):
            table.setdefault(t[:i]+t[i+1:], []).append(t[i])
    components = []
    for table in choices:
        parent = list(range(8))
        for values in table.values():
            group = {parent[v] for v in values}
            parent = [min(group) if j in group else j for j in parent]
        components.append(len(set(parent)))
    # For each transversal all possible extra letters are single-word
    # replacements. Enumerate the mutually compatible subsets.
    best = 1
    for t in sols:
        parts = [c[t[:i]+t[i+1:]] for i, c in enumerate(choices)]
        if prod(map(len, parts)) <= best:
            continue
        size = [1]*33

        def augment(V, score):
            nonlocal best
            best = max(best, score)
            while V:
                if score * 2**len(V) <= best:
                    break
                i, a = V.pop()
                new_score = score//size[i]*(size[i]+1)
                size[i] += 1
                augment([(j, b) for j, b in V
                         if i == j or not near(box[i][a], box[j][b])], new_score)
                size[i] -= 1

        augment([(i, a) for i, row in enumerate(parts) for a in row if a != t[i]], 1)
    return counts, components, best


for oid, expected in [(467, [2, 2, 2, 4, 4, 4, 5638]), (928, [3, 8, 3, 24, 9, 24, 845])]:
    B = orbits[oid]
    assert shift_test(B) == ({} if oid == 467 else {1: 3})
    box, sols = scan(B)
    counts, components, best = controls(box, sols)
    assert counts == expected and best == 8
    assert max(components) < 8
    assert components.count(1) == (33 if oid == 467 else 1)
    if oid == 467:
        assert all(c == 1 for c in components)
        t = list(map(int, '000400000000600006265111016000000'))
        for values in product((0, 1), repeat=3):
            v = t.copy()
            for i, a, use in zip((4, 8, 12), (4, 4, 7), values):
                if use:
                    v[i] = a
            assert code([box[i][j] for i, j in enumerate(v)])
    print("PASS:", oid, counts, "best list product", best, "connected boxes", components.count(1))

bundle = json.loads((root/'external/c7_proof_bundle/certificates/witness_k5_367.json').read_text())
B = list(map(tuple, bundle['words']))
assert code(B) and shift_test(B) == {2: 5}
assert B[289] == (5, 3, 1, 3, 4)
B[289] = add(B[289], (0, 0, 1, 0, 1))
assert code(B)
print("PASS: 367 bundle has five failing direction pairs, including the two-bit move at #289")
