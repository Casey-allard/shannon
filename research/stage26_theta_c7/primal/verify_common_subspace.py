"""Check the centered five-subspace obstruction for eight specified common planes."""
from collections import Counter
from itertools import combinations, product
from math import comb


# Row reduction puts each common plane's first two columns in the identity matrix.
PLANES = [
    ((6, 4, 2, 3), (3, 1, 5, 1)),
    ((2, 6, 5, 6), (4, 1, 0, 0)),
    ((1, 1, 3, 3), (1, 5, 2, 0)),
    ((5, 4, 4, 1), (1, 1, 5, 2)),
    ((5, 2, 1, 1), (5, 6, 2, 3)),
    ((2, 0, 5, 3), (3, 4, 4, 0)),
    ((1, 1, 3, 3), (3, 2, 2, 2)),
    ((1, 5, 5, 2), (1, 2, 0, 2)),
]


def difference(a, b):
    return tuple((x - y) % 7 for x, y in zip(a, b))


def quotient_errors(tails):
    first, second = tails
    errors = [tuple((v - word[0]*r - word[1]*s) % 7
                    for v, r, s in zip(word[2:], first, second))
              for word in product((-1, 0, 1), repeat=6)]
    assert errors.count((0,)*4) == 1  # C0 has no nonzero ternary difference.
    return set(errors)


def pair_matching_size(petal, other, errors):
    edges = [[j for j, b in enumerate(other) if difference(a, b) in errors]
             for a in petal]
    matched = {}

    def augment(i, seen):
        for j in edges[i]:
            if j in seen:
                continue
            seen.add(j)
            if j not in matched or augment(matched[j], seen):
                matched[j] = i
                return True
        return False

    for i in range(6):
        augment(i, set())
    assert len(set(matched.values())) == len(matched)
    assert all(j in edges[i] for j, i in matched.items())
    return len(matched)


def matching_gate(points, errors):
    edges = [(a, b) for a, b in combinations(points, 2) if difference(a, b) in errors]
    pairs = []
    while edges and len(pairs) < 7:
        degrees = Counter(v for edge in edges for v in edge)
        a, b = min(edges, key=lambda edge: (sum(degrees[v] for v in edge), edge))
        pairs.append((a, b))
        edges = [edge for edge in edges if a not in edge and b not in edge]
    assert len({v for pair in pairs for v in pair}) == 2*len(pairs)
    assert all(difference(a, b) in errors for a, b in pairs)
    return len(pairs) == 7


def remaining_families(allowed, sizes, candidates, picked=()):
    if len(picked) == 5:
        yield picked
        return
    while len(candidates) + len(picked) >= 5:
        v = min(candidates)
        candidates = candidates - {v}
        # Disjoint pairs of petals provide disjoint quotient matchings.
        if any(sizes[i, j] + sizes[u, v] >= 7 for i, j in combinations(picked, 2)
               for u in picked if u not in (i, j)):
            continue
        yield from remaining_families(allowed, sizes, candidates & allowed[v], picked + (v,))


def check_plane(tails):
    errors = quotient_errors(tails)
    directions = [v for v in product(range(7), repeat=4)
                  if any(v) and next(x for x in v if x) == 1]
    assert len(directions) == 400
    petals = [[tuple(t*x % 7 for x in v) for t in range(1, 7)] for v in directions]
    petals = [p for p in petals if not errors.intersection(p)]
    count = len(petals)
    allowed = {i: set() for i in range(count)}
    sizes = {}
    for i, j in combinations(range(count), 2):
        sizes[i, j] = pair_matching_size(petals[i], petals[j], errors)
        assert sizes[i, j] >= 2
        # In any five-petal family a disjoint pair supplies another two.
        if sizes[i, j] <= 4:
            allowed[i].add(j)
            allowed[j].add(i)
    remaining = 0
    for family in remaining_families(allowed, sizes, set(range(count))):
        remaining += 1
        assert matching_gate([q for i in family for q in petals[i]], errors), family
    return count, comb(count, 5), remaining


if __name__ == '__main__':
    for number, plane in enumerate(PLANES, 1):
        print(number, *check_plane(plane), flush=True)
