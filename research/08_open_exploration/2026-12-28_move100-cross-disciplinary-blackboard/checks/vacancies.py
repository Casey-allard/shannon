"""Compare layer elimination with direct weighted walks on all small anchor pairs."""
from itertools import product
from functools import lru_cache


def check(n, layers):
    full = (1 << n) - 1
    closed = [sum(1 << ((i + j) % n) for j in (-1, 0, 1)) for i in range(n)]
    free = [full]
    for s in range(1, full + 1):
        bit = s & -s
        free.append(free[s ^ bit] & ~closed[bit.bit_length()-1])
    sets = [s for s in range(full+1) if all(
        not (s & (1 << i) and s & (1 << ((i+1) % n))) for i in range(n))]
    size = int.bit_count

    @lru_cache(None)
    def rank(mask):
        return max(size(s) for s in sets if not s & ~mask)

    def common(a, b):
        return rank(free[a] & free[b])

    def five(a, b):
        return size(a)+size(b)+rank(free[a] | free[b])+common(a, b)

    def defect(a, b, t):
        return size(t)+common(a, t)+common(b, t)-common(a, b)-rank(full)

    # Independent direct layer walk, weighted by the number of occupied positions.
    neighbors = {s: [v for v in sets if v & ~free[s] == 0] for s in sets}
    answers = {5: 0, 7: 0}
    for start in sets:
        scores = {start: size(start)}
        for j in range(2, 8):
            scores = {v: max([scores[s] + size(v) for s in neighbors[v] if s in scores],
                             default=-1000) for v in sets}
            if j in answers:
                answers[j] = max(answers[j], max(scores[s] for s in neighbors[start]))
    assert (answers[5], answers[7]) == layers
    assert max(five(*p) for p in product(sets, repeat=2)) == answers[5]
    net, raw = max((defect(a,b,t) + five(a,b) - answers[5], defect(a,b,t))
                   for a,b,t in product(sets, repeat=3))
    assert net == answers[7]-answers[5]-rank(full)
    largest = max(defect(*p) for p in product(sets, repeat=3))
    print(n, rank(full), answers, 'net', net, 'raw at optimum', raw, 'max raw', largest)


check(5, (5, 7))
check(7, (7, 10))


def blocked(layers):
    a, x, _, y, b, _, _ = layers
    def touch(s):
        return {(i+j) % 7 for i in s for j in (-1, 0, 1)}
    reached = y & touch(a)
    while True:
        seen = x & touch(reached)
        if seen & touch(b):
            return True
        more = reached | (y & touch(seen))
        if more == reached:
            return False
        reached = more


square = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1),
          (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
for axis in (0, 1):
    rows = [{p[1-axis] for p in square if p[axis] == i} for i in range(7)]
    print('blocked rotations', axis, [k for k in range(7) if blocked(rows[k:]+rows[:k])])
    assert [k for k in range(7) if blocked(rows[k:]+rows[:k])] == list(range(3+axis))
