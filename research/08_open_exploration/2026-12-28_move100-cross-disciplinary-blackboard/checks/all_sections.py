"""Small deterministic controls for sections and binary avoidance."""
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("enable assertions")

Z = range(7)


def cycle(order):
    return frozenset(frozenset((x, order[i-1])) for i, x in enumerate(order))


def triples(edges):
    return [frozenset(t) for t in combinations(Z, 3)
            if not any(e.issubset(t) for e in edges)]


def favorable(first, second):
    for t in triples(first):
        B = set(Z)-t
        if sum(e <= B for e in second) < 3:
            # At least four choices of second pair, hence four distinct
            # complementary pairs. No third cycle forbids all four.
            assert len({frozenset(B-e) for e in map(frozenset, combinations(B, 2))
                        if e not in second}) >= 4
            return True
    return False


def seven():
    first = cycle(Z)
    orders = {cycle((0,)+p) for p in permutations(range(1, 7))}
    assert len(orders) == 360
    exceptional = [C for C in orders if not favorable(first, C)]
    assert exceptional == [cycle(tuple(2*i % 7 for i in Z))]
    assert favorable(exceptional[0], first)
    assert all(favorable(first, C) or favorable(C, first) for C in orders)
    print("Second cycles, exceptional orientations", len(orders), len(exceptional))

    columns = (1, 2, 4, 3, 6, 7, 5)
    family = [tuple((a & b).bit_count() % 2 for b in columns) for a in range(8)]
    for t in triples(first):
        assert len({tuple(row[j] for j in sorted(t)) for row in family}) == 8
    assert all(any(set(pair) <= t for t in triples(first))
               for pair in combinations(Z, 2) if frozenset(pair) not in first)
    print("Binary shattering rows, separated triples", len(family), len(triples(first)))


def det(A):
    (a, b, c), (d, e, f), (g, h, i) = A
    return (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)) % 7


def signs():
    # Last three positions generate the pinned parity-kernel 343 code.
    G = ((-1, -1, -3), (-2, -4, -1), (1, 0, 0), (0, 1, 0), (0, 0, 1))
    for x in product(Z, repeat=3):
        if any(x):
            assert any(sum(a*b for a, b in zip(row, x)) % 7 in (2, 3, 4, 5) for row in G)
    # H = [D I]. Fix nonpivot signs and range over every D.
    low = 8
    contributions = [tuple(a*x+b*y for x, y in zip(*G[:2])) for a, b in product(Z, repeat=2)]
    for H in product(contributions, repeat=3):
        count = 0
        for x, y, z in product((-1, 1), repeat=3):
            (a, b, c), (d, e, f), (g, h, i) = H
            count += det(((a+x, b, c), (d, e+y, f), (g, h, i+z))) != 0
        low = min(low, count)
    assert low >= 1
    print("Pivot maps, minimum successful pivot signs", len(contributions)**3, low)


def avoidance():
    import json
    from fractions import Fraction
    from math import prod
    from pathlib import Path
    # Every pivot mask allowed in a row of a separated code.
    edges = cycle(Z)
    masks = [set(s) for k in range(1, 8) for s in combinations(Z, k)
             if not any(e <= set(s) for e in edges)]
    assert len(masks) == 28 and max(map(len, masks)) == 3

    def select(S, e):
        if len(S) == 1:
            return S <= e
        return not any(S.isdisjoint({i}) and S | {i} in masks for i in e)

    for S in masks:
        k = sum(select(S, e) for e in edges)
        if len(S) == 1:
            assert k == 2
        elif len(S) == 2:
            assert k in (4, 5)
        else:
            assert k == 7
        if S == {0, 2}:
            assert k == 4 and Fraction(5, 7)**7 < Fraction(4, 7)**4
        for B in masks:
            if S.isdisjoint(B) and S | B in masks:
                assert not any(select(S, e) and select(B, e) for e in edges)
    # For one exterior site, neighboring row sizes sum to at most 3.
    # Enumerate even the relaxed count profiles.
    profiles = [c for c in product(range(4), repeat=7)
                if all(c[i]+c[i-1] <= 3 for i in Z)]
    best = min(prod(7-k for k in c) for c in profiles)
    print("One-site relaxed minimum", Fraction(best, 7**7))
    assert Fraction(best, 7**7) == Fraction(4, 7)**3
    # Arbitrary exterior graph with 3 copies of each singleton and
    # 2 of each distance-two double. At most two singleton types fit.
    doubles = [{i, (i+2) % 7} for i in Z]
    def size(P):
        return 3*len(P)+2*sum(not any(i not in B and B | {i} in masks for i in P)
                               for B in doubles)

    assert max(size(P) for P in [set(), *[{i} for i in Z], *edges]) == 14
    assert Fraction(7, 5)**2*Fraction(7, 6)**3 > Fraction(7, 4)**2
    assert Fraction(7, 5) > Fraction(7, 6)**2
    assert Fraction(7, 6)**3 < Fraction(7, 4)
    bundle = Path(__file__).resolve().parents[4]/"external/c7_proof_bundle/certificates"
    for t, size in [(2, 10), (3, 33)]:
        C = json.loads((bundle/f"witness_k{t}_{size}.json").read_bytes())["words"]
        assert len(C) == size and all(len(x) == t and set(x) <= set(Z) for x in C)
        assert all(any((a-b) % 7 in (2, 3, 4, 5) for a, b in zip(x, y))
                   for x, y in combinations(C, 2))
    counts = [sum(x[0] == i for x in C) for i in Z]
    miss = prod(Fraction(49-k, 49) for k in counts)
    target = Fraction(39, 49)**3
    assert miss < target
    print("One-pivot masks", len(masks), "two-pivot counts", counts)
    print("Uniform miss, adaptive value", miss, target)


if __name__ == "__main__":
    seven()
    signs()
    avoidance()
