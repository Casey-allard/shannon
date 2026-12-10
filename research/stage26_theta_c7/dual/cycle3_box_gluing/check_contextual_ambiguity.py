"""Integer checks of optimal-bag pair ambiguity and a six-layer parity trade."""

from collections import Counter
from itertools import combinations, product


def bag(mask):
    return tuple(divmod(i, 7) for i in range(49) if mask >> i & 1)


def near(x, y):
    return all((a-b) % 7 in (0,1,6) for a,b in zip(x,y))


def domino_values():
    values = [0]*128
    for centers in range(128):
        shifted = (2*centers & 127) | (centers >> 6)
        if centers & shifted:
            continue
        covered = centers | shifted
        for mask in range(128):
            if (mask & covered) == covered:
                values[mask] = max(values[mask], centers.bit_count())
    for mask in range(128):
        total = -4*int(mask==127)
        for length in range(2,7):
            for start in range(7):
                window = sum(1 << ((start+j)%7) for j in range(length))
                total += (-1)**length * int((mask & window) == window)
        assert total == values[mask]
    return values


def matchings(U,V):
    rows = [[j for j,v in enumerate(V) if near(u,v)] for u in U]
    def visit(seq, used):
        if len(seq) == len(U):
            yield seq
            return
        for j in rows[len(seq)]:
            if not (used >> j & 1):
                yield from visit((*seq,j), used|(1<<j))
    yield from visit((),0)


def odd_cycles(permutation):
    unseen = set(range(len(permutation)))
    count = 0
    while unseen:
        j = next(iter(unseen))
        size = 0
        while j in unseen:
            unseen.remove(j)
            size += 1
            j = permutation[j]
        count += size % 2
    return count


def small_atlases(values):
    A = 282026141978634
    cases = [(90160574256129, 20341653013537, 30, {10:2, 4:2}),
             (90162705027073, 72638703669380, 26, {10:1, 8:1, 4:2})]
    for B,C,expected,cycle_counts in cases:
        a,b,c = list(map(bag, (A,B,C)))
        for Y in (a,b,c):
            assert len(Y)==10 and all(not near(x,y) for x,y in combinations(Y,2))
        assert [(A&B).bit_count(), (A&C).bit_count(), (B&C).bit_count()] == [2,2,6]
        layers = (A,A,A,A,A,B,C)
        size = sum(values[sum(((y>>p)&1)<<i for i,y in enumerate(layers))]
                   for p in range(49))
        choices = [list(matchings(u,v)) for u,v in ((a,b),(b,c),(c,a))]
        assert list(map(len,choices)) == [2,1,2]
        counts = Counter(odd_cycles(tuple(r[q[p[i]]] for i in range(10)))
                         for p,q,r in product(*choices))
        assert size == expected and counts == cycle_counts
        print("Square suffix, lifted size", size, "odd-cycle histogram", dict(sorted(counts.items())))


def parity_trade(values):
    A,B,D = {0,2,4}, {1,3,5}, {2,4,6}
    hits = [[0]*128 for _ in range(2)]
    objective = [0,0]
    for bits in product(range(2),repeat=7):
        parity = sum(bits) % 2
        layers = [A if bit==0 else (B if i<6 else D) for i,bit in enumerate(bits)]
        for x in range(7):
            signature = sum((x in y)<<i for i,y in enumerate(layers))
            objective[parity] += values[signature]
            for mask in range(128):
                hits[parity][mask] += (mask & signature)==mask
    assert hits[0][:-1] == hits[1][:-1]
    assert [h[-1] for h in hits] == [3,2] and objective == [430,434]
    print("All proper moments match; full intersections 3 and 2, glued sizes 430 and 434.")


if __name__ == "__main__":
    nu = domino_values()
    small_atlases(nu)
    parity_trade(nu)
