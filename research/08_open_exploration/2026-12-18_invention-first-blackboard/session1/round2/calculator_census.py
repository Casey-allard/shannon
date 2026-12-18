#!/usr/bin/env python3
"""Round-2 calculator: exact enumeration of maximum n=2 codes.

Run:
    python3 calculator_census.py

Vertices are (a,b) in (Z/7Z)^2.  A pair is forbidden when both toroidal
coordinate distances are <= 1 (the closed radius-one box).  A code is a
10-subset with no forbidden pair.

The DFS fixes (0,0) in the code.  It enumerates every 9-subset of its 40
allowed companions by a bitset recursion; no heuristic pruning is used, only
the cardinality bound.  Translation closure then gives all maximum codes.
"""

import time
from collections import Counter

N = 49
verts = [(a, b) for a in range(7) for b in range(7)]
assert len(verts) == N


def d7(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


# allowed[i] = bitset of vertices which can coexist with i in a code
allowed = [0] * N
for i, (a, b) in enumerate(verts):
    mask = 0
    for j, (c, d) in enumerate(verts):
        if i != j and not (d7(a, c) <= 1 and d7(b, d) <= 1):
            mask |= 1 << j
    allowed[i] = mask

CAND = allowed[0]
assert CAND.bit_count() == 40
codes_with_origin = []
chosen = [0]


def rec(cand, need):
    if need == 0:
        codes_with_origin.append(tuple(verts[i] for i in chosen))
        return
    if cand.bit_count() < need:
        return
    while cand:
        lb = cand & -cand
        v = lb.bit_length() - 1
        cand ^= lb
        if cand.bit_count() < need - 1:
            break
        chosen.append(v)
        rec(cand & allowed[v], need - 1)
        chosen.pop()


t0 = time.time()
rec(CAND, 9)
print("maximum 10-codes containing origin:", len(codes_with_origin), "time %.4fs" % (time.time() - t0))
assert len(codes_with_origin) == len(set(codes_with_origin)) == 200

# Independent maximality check: no 11-code contains the origin.
saved10 = list(codes_with_origin)
codes_with_origin.clear()
chosen.clear()
chosen.append(0)
rec(CAND, 10)
print("11-codes containing origin:", len(codes_with_origin))
assert len(codes_with_origin) == 0
codes_with_origin[:] = saved10


def is_code(C):
    if len(C) != 10 or len(set(C)) != 10:
        return False
    return all(not (d7(a, c) <= 1 and d7(b, d) <= 1)
               for i, (a, b) in enumerate(C) for c, d in C[i + 1:])


def qvals(C):
    """Critical-edge census: (# pairs with E={1}, # pairs with E={2})."""
    q1 = q2 = 0
    for i in range(len(C)):
        a, b = C[i]
        for c, d in C[i + 1:]:
            e1 = d7(a, c) >= 2
            e2 = d7(b, d) >= 2
            if e1 and not e2:
                q1 += 1
            elif e2 and not e1:
                q2 += 1
    return (q1, q2)


assert all(is_code(C) for C in codes_with_origin)
print("q=(q1,q2) on 200 origin-containing codes:", Counter(qvals(C) for C in codes_with_origin))

# Translation closure
all_codes = set()
for C in codes_with_origin:
    for s0 in range(7):
        for s1 in range(7):
            T = tuple(sorted(((a + s0) % 7, (b + s1) % 7) for a, b in C))
            all_codes.add(T)
print("all translated codes:", len(all_codes))
assert len(all_codes) == 980
assert all(is_code(C) for C in all_codes)
print("q distribution over all 980 maximum codes:", Counter(qvals(C) for C in all_codes))

# Translation orbits
orbits = set()
for C in codes_with_origin:
    orbit_rep = min(tuple(sorted(((a + s0) % 7, (b + s1) % 7) for a, b in C))
                    for s0 in range(7) for s1 in range(7))
    orbits.add(orbit_rep)
print("translation orbits:", len(orbits))
assert len(orbits) == 20

# Print a few representatives, including the inventor-b list.
print("first 5 origin-containing codes:")
for C in codes_with_origin[:5]:
    print(" ", C, "q=", qvals(C))
inventor_b = ((0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4),
              (4, 1), (4, 6), (5, 3), (6, 5))
print("inventor-b list in enumeration:", inventor_b in set(codes_with_origin))
