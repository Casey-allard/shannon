"""Exclude 23 independent vertices in C7 square times the complement of C7."""
from functools import lru_cache
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Assertions required")

cells = range(49)
full = (1 << 49) - 1


def separated(i, j):
    return any((a-b) % 7 in (2, 3, 4, 5) for a, b in zip(divmod(i, 7), divmod(j, 7)))


far = [sum(1 << j for j in cells if separated(i, j)) for i in cells]


def choices(mask, size):
    if not size:
        yield 0
        return
    while mask.bit_count() >= size:
        bit = mask & -mask
        mask -= bit
        for tail in choices(mask & far[bit.bit_length()-1], size-1):
            yield bit | tail


def members(mask):
    return [i for i in cells if mask >> i & 1]


@lru_cache(None)
def extensions(mask, size):
    available = full
    for i in members(mask):
        available &= far[i]
    return tuple(choices(available, size))


def orbit(mask):
    for swap, u, v, dx, dy in product(range(2), (1, -1), (1, -1), range(7), range(7)):
        result = 0
        for i in members(mask):
            x, y = divmod(i, 7)
            if swap:
                x, y = y, x
            result |= 1 << (7*((u*x+dx) % 7) + (v*y+dy) % 7)
        yield result


assert not any(choices(full, 11))
# Every cyclic triple i,i+2,i+4 has size <=10. At 23 the seven
# deficits sum to one. Rotate so the deficient triple starts at 2.
# Compute the solutions via (n_i - n_{i-1}) = total_i - total_{i+2}.
totals = [10, 10, 9, 10, 10, 10, 10]
counts = []
for first in range(11):
    n = [first]
    for i in range(1, 7):
        n.append(n[-1] + totals[i] - totals[(i+2) % 7])
    if sum(n) == 23:
        counts.append(n)
assert counts == [[4, 4, 3, 3, 3, 3, 3]]

squares = set(choices(full, 10))
assert len(squares) == 980
reps = []
while squares:
    s = min(squares)
    reps.append(s)
    squares.difference_update(orbit(s))
assert len(reps) == 3

# A,C,E are the layers 0,2,4. Each remaining layer is tested
# against every earlier layer whose index differs by 2 or 3 up to sign.
for s in reps:
    for group in combinations(members(s), 4):
        a = sum(1 << i for i in group)
        for triple in combinations(members(s ^ a), 3):
            c = sum(1 << i for i in triple)
            e = s ^ a ^ c
            for f in extensions(a | c, 3):
                for d in extensions(a | f, 3):
                    for b in extensions(d | e | f, 4):
                        assert not extensions(b | c | d | e, 3)
print("980 squares, 3 orbits, no 23-word configuration.")
