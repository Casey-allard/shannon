"""Finite controls and rational margins for G38 and FOCUS."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import math

import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")


def distance(a, b, n=7):
    return min((a-b) % n, (b-a) % n)


def independent_sets(n):
    for r in range(1, n+1):
        for h in combinations(range(n), r):
            if all(distance(a, b, n) >= 2 for a, b in combinations(h, 2)):
                yield h


heavy = list(independent_sets(7))
assert len(heavy) == 28
for h in heavy:
    if len(h) <= 2:
        for a in h:
            assert any(all((a+j) % 7 not in h for j in (-d, d)) for d in (2, 3))
    else:
        assert len(h) == 3
        f, = [a for a in h if {(a+2) % 7, (a-2) % 7} <= set(h)]
        assert all((f+j) % 7 not in h for j in (-3, 3))
        for a in set(h)-{f}:
            assert {(a+2) % 7, (a-2) % 7} & set(h) == {f}
assert Q(1, 7) > Q(".001")
assert Q(".000001") < Q(".001")*Q(".01")
assert Q(".001") < (1-Q(".001")-4*Q(".000001"))/2*Q(".01")
assert all(any(distance(i, j, 5) == 2 for j in h)
           for h in independent_sets(5) if len(h) == 2 for i in h)
print("PASS 28 independent heavy sets and pentagon obstruction")


def cubic(x):
    return 8*x**3 - 4*x*x - 4*x + 1


lo, hi = Q(".90096886"), Q(".90096888")
assert cubic(lo) < 0 < cubic(hi)
assert (6/(2*hi))**2 > 10
assert 2*(2*lo-1) - 2*(2*hi**2-1) > Q(".35")
assert 3*lo - 4*lo**3 < 0
assert 8*lo*(1-hi) > Q(".35") and 4*hi*(1-lo) < 1
assert (Q(".35")-Q(".02")*7)*Q(".001")/2 > Q(".0001")
# 2 l_0 r_3/sqrt(T) = 8 sin(pi/7) sin(3pi/7)/(7 sqrt(T)).
assert 64*(1-hi**2)*(1-(4*hi**3-3*hi)**2) > Q(".26")**2*49*7*hi/(1+hi)
assert Q(".26") > 10*Q(".0009")
print("PASS G38 and FOCUS rational margins")

q = math.cos(math.pi/7)
u, T = 1/(2*q), 7*q/(1+q)
P = np.array([[1 if i == j else u if distance(i, j) == 1 else 0
               for j in range(7)] for i in range(7)])
w, V = np.linalg.eigh(P)
V = V[:, -5:]*np.sqrt(w[-5:])
h = V.sum(axis=0)
h /= np.linalg.norm(h)
dual = {}
for a in range(7):
    ids = [b for b in range(7) if distance(a, b) >= 2]
    F = V[ids]
    for b, row in zip(ids, np.linalg.solve(F@F.T, F)):
        dual[a, b] = row
        assert row@row < 10
for a, d, step in product(range(7), (2, 3), (-1, 1)):
    expected = math.cos(6*math.pi*d/7)/q
    calc = sum(dual[a, (a+j) % 7]@V[(a+step) % 7] for j in (-d, d))
    assert abs(expected-calc) < 1e-12
for a, b in dual:
    for x, y in product((False, True), repeat=2):
        # Active at the two words independently, same directed chord.
        U = np.kron(V[a], h) + x*.001*np.kron(dual[a, b], V[a])
        W = np.kron(V[b], h) - y*.001*np.kron(dual[b, a], V[b])
        assert abs(U@W-(x-y)*.001/np.sqrt(T)) < 1e-13
print("PASS directed cancellations and averaged adjacent slopes (numerical)")

A, B = [0, 2, 4], [1, 3, 5]
tau = .0009
W = np.kron(V, h)
for a, b in [(0, 3), (3, 0)]:
    W[a] -= tau*np.kron(dual[a, b], V[a])
    W[a] /= np.linalg.norm(W[a])
K = W[A]@W[B].T
assert np.linalg.norm(K, 2) < 1+1e-12
K[0, 1] = 0
assert np.linalg.norm(K, 2) > (1+.26*tau)/(1+10*tau*tau)
assert abs(np.linalg.norm(P[np.ix_(A, B)], 2)-1) < 1e-12

m = 3
tags = iter(list(product((0, 2), repeat=m))[1:])
primary = [z+(s,)+(0,)*(2*m) for letters, s in [(A, 0), (B, 3)]
           for z in product(letters, repeat=m)]
code = primary.copy()
for i in range(1, m):
    for _ in range(2**(m-i)):
        tag = next(tags)
        for x in primary:
            if x[i] == x[m]:
                code.append(x[:i]+(3-x[i],)+x[i+1:m+1]+tag+(0,)*m)
assert all(any(distance(a, b) >= 2 for a, b in zip(x, y))
           for x, y in combinations(code, 2))
for x in primary:
    for i in range(1, m+1):
        freq = Counter(y[i] for y in code if y[:i] == x[:i])
        if i == m:
            assert freq[x[m]] > 0 and freq[3-x[m]] == 0
        else:
            assert freq[3-x[m]] == 2**(m-i)*3**(m-i-1)
            assert 3*freq[x[m]] == (2**(m-i)+1)*3**(m-i-1)
            assert freq[3-x[m]] > freq[x[m]]
print("PASS six-vertex crossing (numerical) and actual prediction counts (exact)")

# Shared random thresholds still admit a focus at every good site.
assert Q(".000001") < Q(".005")*Q(".002")
assert Q(".002") < Q(".005")*Q(".49")
assert (1-Q(".002")-4*Q(".000001"))/2 > Q(".49")
assert 14*(1000 + 2*200*(1000 + 10**6)) < 10**10
print("PASS continuous threshold and variation constants")

exterior = [tuple(0 if j == i else 2 if j == (i+1) % 7 else 1 for i in range(7))
            for j in range(7)]
for i, j in combinations(range(7), 2):
    ds = [distance(a, b) for a, b in zip(exterior[i], exterior[j])]
    assert (max(ds) >= 2) == (distance(i, j) == 1)
    if distance(i, j) == 2:
        assert ds.count(1) == 4
print("PASS complement-prefix switches on all seven labels")
