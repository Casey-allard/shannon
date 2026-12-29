"""Check every short odd hole relevant to the six-deletion component test.

Run with the same seed argument as phase_lift.py. No solver or symmetry.
"""

from collections import Counter, defaultdict
from itertools import combinations

from phase_lift import W, box, contacts


def bits(mask):
    while mask:
        yield mask & -mask
        mask &= mask - 1


seeds = sorted(W)
owner = {z: 1 << i for i, w in enumerate(seeds) for z in box(w)}
words = sorted((x for x, n in contacts.items() if n <= 6), key=contacts.get)
masks = []
cells = defaultdict(int)
domains = defaultdict(list)
for i, x in enumerate(words):
    m = 0
    for z in box(x):
        m |= owner.get(z, 0)
        cells[z] |= 1 << i
    assert m.bit_count() == contacts[x]
    masks.append(m)
    if x not in W:
        domains[m].append(i)

adj = []
for i, x in enumerate(words):
    a = 0
    for z in box(x):
        a |= cells[z]
    adj.append(a ^ (1 << i))

# Every two vertices on a feasible cycle already touch at most six
# seed words together. Delete infeasible edges from the walk graph.
walk = [
    sum(b for b in bits(a) if (masks[i] | masks[b.bit_length() - 1]).bit_count() <= 6)
    for i, a in enumerate(adj)
]

# Each root is the largest vertex of a chordless cycle. Add a second
# vertex then forbid all other neighbors of the root except at closure.
found = set()


def extend(last, allowed, closing, used, size):
    reach = walk[last] & allowed
    if size >= 6 and size % 2 == 0:
        for bit in bits(reach & closing):
            total = used | masks[bit.bit_length() - 1]
            if total.bit_count() <= 6:
                found.add(total)
    if size == 12:
        return
    for bit in bits(reach & ~closing):
        j = bit.bit_length() - 1
        total = used | masks[j]
        if total.bit_count() <= 6:
            extend(j, allowed & ~adj[last] & ~bit, closing, total, size + 1)


for i, m in enumerate(masks):
    smaller = (1 << i) - 1
    for bit in bits(walk[i] & smaller):
        j = bit.bit_length() - 1
        total = m | masks[j]
        if total.bit_count() <= 6:
            extend(j, smaller ^ bit, adj[i], total, 2)

sizes = Counter(m.bit_count() for m in found)
print("Distinct contact sets", sizes, flush=True)
assert sizes == {5: 25, 6: 1715}


def cover(mask):
    # Assign every new prefix to a touched seed. Its assigned group
    # must stay pairwise confusable, including the seed itself.
    places = list(bits(mask))
    todo = [
        (sum(q), i)
        for r in range(1, len(places) + 1)
        for q in combinations(places, r)
        for i in domains.get(sum(q), ())
    ]
    groups = dict.fromkeys(places, 0)

    def fill(k):
        if k == len(todo):
            return True
        choices, i = todo[k]
        for b in bits(choices):
            if groups[b] & ~adj[i]:
                continue
            groups[b] |= 1 << i
            if fill(k + 1):
                return True
            groups[b] ^= 1 << i
        return False

    return fill(0)


tests = set()
for m in found:
    if m.bit_count() == 5:
        tests.update(m | (1 << j) for j in range(len(W)))
    else:
        tests.add(m)
for m in sorted(tests):
    assert cover(m), m
print("PASS", len(tests), "neighborhood covers")
