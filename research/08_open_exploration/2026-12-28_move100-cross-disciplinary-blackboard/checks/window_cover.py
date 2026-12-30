"""Prove a tensor-stable cover bound on interval restrictions of the 367 seed."""
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions required")
root = next(p for p in Path(__file__).resolve().parents if (p/"lakefile.toml").exists())
C = json.loads((root/"external/c7_proof_bundle/certificates/witness_k5_367.json").read_text())["words"]
assert len(C) == 367 and all(len(x) == 5 and all(0 <= a < 7 for a in x) for x in C)
assert all(any(2 <= (a-b) % 7 <= 5 for a, b in zip(x, y)) for x, y in combinations(C, 2))
full = (1 << len(C))-1
near = [sum(1 << i for i, y in enumerate(C)
            if all((a-b) % 7 not in (3, 4) for a, b in zip(x, y))) for x in C]
# Index 7*(width-1)+start; index 28 imposes no restriction.
interval = [[sum(1 << i for i, y in enumerate(C) if (y[j]-x) % 7 < w)
             for w in range(1, 5) for x in range(7)] + [full] for j in range(5)]
# A box at a meets edge {x,x+1} exactly when a is in {x-1,x,x+1,x+2}.
hits = [[interval[j][21+(x-1) % 7] for x in range(7)] for j in range(5)]


def blockers(mask):
    d = 0
    while mask:
        bit = mask & -mask
        d |= near[bit.bit_length()-1]
        mask -= bit
    return d.bit_count()


@lru_cache(maxsize=150000)
def cover(mask, coords):
    if not mask:
        return 0
    if not coords:
        return 1
    single = 1 << coords.bit_count()
    best = single * mask.bit_count()
    if best == single:
        return best
    for j in range(5):
        if coords >> j & 1:
            cost = [cover(mask & row, coords ^ (1 << j)) for row in hits[j]]
            # The four edges starting at t,t+2,t+4,t+6 cover the cycle.
            cost *= 2
            best = min(best, min(cost[t]+cost[t+2]+cost[t+4]+cost[t+6] for t in range(7)))
            if best <= single:
                break
    return best


stats = [0]*4


def certify(w, pending, bound):
    mask = full
    for j in range(5):
        mask &= interval[j][w[j]]
    if mask:
        d = blockers(mask)
        if d >= bound:
            # All unexamined extensions enlarge D and have the same box price.
            stats[0] += 1 << len(pending)
            return
    if pending:
        j = pending[-1]
        certify(w, pending[:-1], bound)
        w[j] += 7
        certify(w, pending[:-1], bound)
        w[j] -= 7
    elif not mask:
        stats[1] += 1
    elif d >= 32 * mask.bit_count():
        stats[2] += 1
    else:
        stats[3] += 1
        assert cover(mask, 31) <= d, (w, d)


for pattern in product([*range(7), *range(14, 21), 28], repeat=5):
    free = pattern.count(28)
    if free == 5:
        continue
    short = sum(x < 7 for x in pattern)
    numerator = 2**short * 3**(5-free-short) * 3318**free
    denominator = 1000**free
    ceiling = (numerator + denominator - 1) // denominator
    certify(list(pattern), [i for i in range(5) if pattern[i] != 28], ceiling)
print("Box bound, empty, individual cubes, recursive cover:", stats)
assert sum(stats) == 29**5-1
