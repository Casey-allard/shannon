"""Run from the Ocean checkout with the same atoms.json as ocean_cover.py."""

import runpy
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")

G = runpy.run_path(str(Path(__file__).with_name("ocean_cover.py")))
K, A, U, V, B = groups = G["groups"]
boxes = {i: G["box"](i) for part in groups for i in part}


def adj(i, Y):
    return {j for j in Y if boxes[i] & boxes[j]}


counts = [
    sum(len(adj(i, Y)) for i in X)
    for X, Y in zip(groups, groups[1:] + groups[:1], strict=True)
]
assert counts == [5, 27, 1943, 25, 5]
print("cross counts", counts)
cycles = []
for k in sorted(K):
    (a,) = adj(k, A)
    (b,) = adj(k, B)
    ((u, v),) = [(i, j) for i in adj(a, U) for j in adj(i, adj(b, V))]
    cycles.append((k, a, u, v, b))
assert len(set().union(*map(set, cycles))) == 25
print("forced cycles", cycles)


def matching(left, right, *, perfect=True):
    neighbors = {i: adj(i, right) for i in left}
    mates = {}

    def augment(i, seen):
        for j in sorted(neighbors[i]):
            if j in seen:
                continue
            seen.add(j)
            if j not in mates or augment(mates[j], seen):
                mates[j] = i
                return True
        return False

    for i in sorted(left):
        assert augment(i, set())
    assert set(mates) <= right and set(mates.values()) == left
    assert not perfect or set(mates) == right
    assert all(boxes[i] & boxes[j] for j, i in mates.items())
    return len(mates)


assert matching(U - {row[2] for row in cycles}, V - {row[3] for row in cycles}) == 325
print("PASS 5 transversal pentagons and 325 disjoint heavy pairs")

# Immediate exits in FLIP and the residual after removing all touched words.
for markers, background in [(A, U), (B, V)]:
    assert min(len(adj(x, background)) for x in markers) >= 5
    assert max(len(adj(x, markers)) for x in background) <= 2
quiet_u = {x for x in U if not adj(x, A)}
quiet_v = {x for x in V if not adj(x, B)}
assert (len(quiet_u), len(quiet_v)) == (307, 310)
print("PASS incidence bounds and quiet sizes", len(quiet_u), len(quiet_v))
assert matching(quiet_u, quiet_v, perfect=False) == 307
