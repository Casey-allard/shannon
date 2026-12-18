#!/usr/bin/env python3
"""Independent verification of the n=2 G2 code census.

This script does not import the Round-2 calculator scripts.  It enumerates all
cyclic 7-tuples of independent row states of C7 with cross-compatibility, and
computes proximity counts and critical-edge counts directly.
"""
from __future__ import annotations

import itertools
import time
from collections import Counter

# ---- states: independent subsets of C7 ------------------------------------
def adj(a: int, b: int) -> bool:
    d = (a - b) % 7
    return min(d, 7 - d) <= 1


states = []
for mask in range(1 << 7):
    S = [i for i in range(7) if mask >> i & 1]
    if all(not adj(a, b) for a, b in itertools.combinations(S, 2)):
        states.append(mask)

states.sort(key=lambda m: (m.bit_count(), m))
assert len(states) == 29
by_size = Counter(m.bit_count() for m in states)
assert by_size == {0: 1, 1: 7, 2: 14, 3: 7}, by_size

size = {m: m.bit_count() for m in states}


def comp(a: int, b: int) -> bool:
    """Every column in a is nonadjacent (cyclic distance >=2) to every in b."""
    for i in range(7):
        if a >> i & 1:
            for j in range(7):
                if b >> j & 1 and adj(i, j):
                    return False
    return True


compat = {a: [b for b in states if comp(a, b)] for a in states}
assert all(b in compat[a] for a in states for b in compat[a])

# close-col count between two row states: pairs (i in a, j in b) with |i-j|<=1.
close = {}
for a in states:
    for b in states:
        n = 0
        for i in range(7):
            if a >> i & 1:
                for j in range(7):
                    if b >> j & 1 and adj(i, j):
                        n += 1
        close[(a, b)] = n


def q_counts(rows: tuple[int, ...]):
    """(q1,q2) direct from the cyclic row representation."""
    M = sum(size[s] for s in rows)
    q2 = 0  # row close, column escape
    for r in range(7):
        v = size[rows[r]]
        q2 += v * (v - 1) // 2
        q2 += v * size[rows[(r + 1) % 7]]
    q1 = 0  # row escape, column close
    for r in range(7):
        for s in range(r + 1, 7):
            if (s - r) % 7 in (2, 3, 4, 5):
                q1 += close[(rows[r], rows[s])]
    return q1, q2


def main() -> None:
    t0 = time.time()
    counts_by_M = Counter()
    neg_by_M = Counter()
    q_counter = Counter()
    max_codes = []
    total = 0
    # DFS cyclic row states.  Accumulate within/adjacent r=1 counts and q1.
    def rec(rows, cand, n1, q1):
        nonlocal total
        r = len(rows)
        if r == 7:
            if rows[0] not in compat[rows[6]]:
                return
            M = sum(size[s] for s in rows)
            # n0 = C(M,2) - n1, since every pair is either r=0 or r=1 for a code
            n0 = M * (M - 1) // 2 - n1
            total += 1
            counts_by_M[M] += 1
            # discriminant sign: Delta=(4/M^4)(n1^2 - 2 n0 M)
            if n1 * n1 < 2 * n0 * M:
                neg_by_M[M] += 1
            if M == 10:
                max_codes.append(tuple(rows))
                q_counter[q_counts(tuple(rows))] += 1
            return
        for b in cand:
            rb = size[b]
            addn1 = rb * (rb - 1) // 2
            addq1 = 0
            for s, a in enumerate(rows):
                delta = (r - s) % 7
                if delta in (1, 6):
                    addn1 += rb * size[a]
                else:  # nonadjacent rows: column close => r=1, contributes q1
                    c = close[(a, b)]
                    addn1 += c
                    addq1 += c
            nxt = [b2 for b2 in compat[b]]
            rec(rows + [b], nxt, n1 + addn1, q1 + addq1)

    for a in states:
        v = size[a]
        rec([a], compat[a], v * (v - 1) // 2, 0)
    dt = time.time() - t0
    print("total codes:", total, "time %.2fs" % dt)
    print("total by size:", dict(sorted(counts_by_M.items())))
    print("negative-Delta by size:", dict(sorted(neg_by_M.items())))
    print("sum negative:", sum(neg_by_M.values()))
    assert total == 1796859, total
    assert counts_by_M == {0: 1, 1: 49, 2: 980, 3: 10388, 4: 63553,
                           5: 229908, 6: 486668, 7: 576856, 8: 346381,
                           9: 81095, 10: 980}, counts_by_M
    assert all(neg_by_M[m] == 0 for m in (0, 1, 9, 10))
    assert all(neg_by_M[m] > 0 for m in range(2, 9))
    print("q distribution on size-10 codes:", q_counter)
    assert q_counter == Counter({(16, 16): 980}), q_counter
    # row-size profiles of size-10 codes
    prof = Counter(tuple(size[s] for s in rows) for rows in max_codes)
    print("number of distinct row profiles:", len(prof), "multiplicities:",
          sorted(set(prof.values())))
    print("profiles:", prof)
    # origin count, translation orbits and full-symmetry orbit sizes
    code_sets = []
    for rows in max_codes:
        pts = frozenset((r, c) for r, sm in enumerate(rows)
                        for c in range(7) if sm >> c & 1)
        assert len(pts) == 10
        code_sets.append(pts)
    code_sets = set(code_sets)
    assert len(code_sets) == 980
    origin_count = sum((0, 0) in C for C in code_sets)
    print("maximum codes containing (0,0):", origin_count)
    assert origin_count == 200

    def canon_translate(C):
        return min(tuple(sorted(((x + sx) % 7, (y + sy) % 7) for x, y in C))
                   for sx in range(7) for sy in range(7))
    treps = {canon_translate(C) for C in code_sets}
    print("translation orbits:", len(treps))
    assert len(treps) == 20

    D = [(s, sign) for s in range(7) for sign in (1, -1)]

    def g(x, par):
        s, sign = par
        return (sign * x + s) % 7

    def transform(C, p1, p2, sw):
        if sw:
            return tuple(sorted((g(y, p1), g(x, p2)) for x, y in C))
        return tuple(sorted((g(x, p1), g(y, p2)) for x, y in C))

    group = [(p1, p2, sw) for p1 in D for p2 in D for sw in (False, True)]
    assert len(group) == 392
    code_tuples = {tuple(sorted(C)) for C in code_sets}
    seen = set()
    orbits = []
    for C in code_tuples:
        if C in seen:
            continue
        orb = {transform(C, *t) for t in group}
        seen.update(orb)
        orbits.append(len(orb))
    print("full-symmetry orbit sizes:", sorted(orbits, reverse=True))
    assert sorted(orbits, reverse=True) == [392, 392, 196]
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
