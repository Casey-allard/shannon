"""Finite component checks for GRIDS, TAGS and the G05 pentagon argument."""
from collections import Counter
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run without -O")


def near(x, y, q=7):
    return all((a-b) % q in (0, 1, q-1) for a, b in zip(x, y, strict=True))


def cycle_runs(q):
    # -1 denotes a deletion. Count positions at which the bit can toggle.
    def legal(bits):
        return all((bits[i-1], bits[i]) != (1, 0) for i in range(q))

    cases = 0
    for state in product((-1, 0, 1), repeat=q):
        if not legal(state):
            continue
        flips = sum(legal(state[:i]+(1-b,)+state[i+1:])
                    for i, b in enumerate(state) if b >= 0)
        assert flips <= 2*state.count(-1)
        cases += 1
    print("PASS:", q, "cycle with deletions,", cases, "legal states")


def pentagon():
    B = [(t, 2*t % 5) for t in range(5)]
    masks = list(product(range(2), repeat=2))

    def point(i, a):
        return tuple((x+y) % 5 for x, y in zip(B[i], a, strict=True))

    def code(A):
        return all(not near(point(i, A[i]), point(j, A[j]), 5)
                   for i, j in combinations(range(5), 2))

    assert [A for A in product(masks, repeat=5) if code(A)] == [(a,)*5 for a in masks]
    # Permutations give the label sharing a unit Gram vector with mask 00.
    identity = tuple(range(5))
    options = [[identity]]
    for a in masks[1:]:
        options.append([p for p in permutations(identity)
                        if all(near(point(i, a), B[p[i]], 5) for i in identity)])
    valid = []
    for frame in product(*options):
        if all(near(point(frame[i].index(t), masks[i]),
                    point(frame[j].index(t), masks[j]), 5)
               for i, j in combinations(range(4), 2) for t in identity):
            valid.append(frame)
    assert valid == [(identity,)*4]
    print("PASS: pentagon has four transversals and only the box 0-1 kernel")


def guards():
    signed = (-1, 0, 1)
    for a, b, offset in product(range(1, 7), range(1, 7), range(7)):
        assert sum((offset+a*i+b*j) % 7 not in (0, 1, 6)
                   for i, j in product(signed, repeat=2)) >= 2
    for offset in range(7):
        assert sum((offset+i-j+k-l) % 7 not in (0, 1, 6)
                   for i, j, k, l in product(range(2), repeat=4)) >= 2
    # One complete two-by-two grid over F7, then two copies of a one-cell grid.
    for p, h in [(2, 1), (1, 2)]:
        local = [(u, v) for u, v in product(product(range(7), repeat=p), repeat=2)
                 if (sum(u)-sum(v)) % 7 == 0]
        tests = list(product(product(range(2), product(signed, repeat=p)), repeat=h))
        accepted = 0
        for diff in product(local, repeat=h):
            count = sum(sum(x*y for pair, (side, coeff) in zip(diff, test, strict=True)
                            for x, y in zip(pair[side], coeff, strict=True)) % 7
                        not in (0, 1, 6) for test in tests)
            changed = [(u, v) for u, v in diff if any(u+v)]
            valid = not changed or (len(changed) == 1 and
                    any(all(sorted(v) == [0]*(p-1)+[a] for v in changed[0]) for a in (1, 6)))
            assert count == 0 if valid else count*18 >= len(tests)
            accepted += valid
        assert accepted == 1+2*h*p*p
    print("PASS: local guard detection, cross-layer hashes and exact accepted differences")


def collisions():
    # Selected cells (0,0) in different 2x2 grids. The last two sites have
    # repeated color and do not contribute to the map. Fix one common image
    # at zero by translation. Enumerate all masks and copy choices.
    good, bad, copies = 3, 2, 2
    masks = list(product(range(2), repeat=good+bad))
    choices = list(product(range(copies), repeat=good))

    def preimage(bits, choice):
        return tuple(-bits[i]*int(j == choice[i])
                     for i in range(good) for j in range(copies))

    def physical(s, bits):
        values = []
        for i in range(good):
            total = sum(s[i*copies:(i+1)*copies])
            values.extend([2*total+bits[i], total, total, 0])
        return values+list(bits[good:])

    counts = Counter()
    for choice in choices:
        for a, b in combinations(masks, 2):
            sa, sb = preimage(a, choice), preimage(b, choice)
            assert near(physical(sa, a), physical(sb, b))
            counts[a, b, tuple(x-y for x, y in zip(sa, sb, strict=True))] += 1
    for (a, b, diff), count in counts.items():
        k = sum(a[i] != b[i] for i in range(good))
        assert count*copies**k == len(choices)
    print("PASS:", len(counts), "collision differences, including repeated colors")


def gaps():
    rules = {0: lambda a, b: True, 1: lambda a, b: b <= a, 2: lambda a, b: a > b,
             3: lambda a, b: False}
    for d, a, b in product(range(-3, 4), range(2), range(2)):
        assert near([a], [d+b]) == (rules[d](a, b) if d >= 0 else rules[-d](b, a))
    for r in range(1, 8):
        for k in range(r+1):
            assert r*(2**k-1) <= k*(2**r-1)
    assert 2*(2**3-1)*60 < 10**6
    print("PASS: all signed heptagon gap rules and triple threshold")


for modulus in (5, 7):
    cycle_runs(modulus)
pentagon()
guards()
collisions()
gaps()


def list_expansion():
    for r in (1, 2, 3):
        bits = list(product(range(2), repeat=r))
        sets = [{tuple(x+y for x, y in zip(a, b, strict=True)) for b in bits}
                for a in bits]
        for mask in range(1, 1 << len(bits)):
            volume = len(set().union(*(s for i, s in enumerate(sets) if (mask >> i) & 1)))
            # beta < 10/17 by (3/2)^17 < 2^10. Use the exact power at k=2^j.
            k = mask.bit_count()
            if k & (k-1):
                assert (3**17 < 2**27) and volume**17 >= (2**r)**17 * k**10
            else:
                j = k.bit_length()-1
                assert volume >= 3**j * 2**(r-j)
    print("PASS: binary list expansion through dimension three")


def local_rows():
    for q, B in [(5, [(t, 2*t % 5) for t in range(5)]),
                 (7, [(t, 2*t % 7, 3*t % 7) for t in range(7)])]:
        n = len(B[0])
        assert all(not near(a, b, q) for a, b in combinations(B, 2))
        for block in product(range(2), repeat=n):
            options = [tuple((x+y) % q for x, y in zip(a, mask, strict=True))
                       for a in B for mask in product(*(range(v+1) for v in block))]
            assert len(set(options)) == len(options)
            for y in product(range(q), repeat=n):
                row = sum(2**sum(a == b for a, b in zip(x, y, strict=True))
                          for x in options if near(x, y, q))
                assert row <= 2**(n+sum(block))
    print("PASS: every local half-weight row on the pentagon diagonal and seven-word line")


list_expansion()
local_rows()
