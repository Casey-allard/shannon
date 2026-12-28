"""Finite replay of OBSERVER and RECYCLE. Pure Python, no solver."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import cos, isclose, log, pi, sin, sqrt

if not __debug__:
    raise RuntimeError("Run with assertions")


def dist(x, y):
    return min((x-y) % 7, (y-x) % 7)


def subsets(S):
    for n in range(1, len(S)+1):
        for part in combinations(sorted(S), n):
            yield set(part)


def paths(S):
    if len(S) == 7:
        yield [(2*j) % 7 for j in range(7)]
    for v in S:
        if (v-2) % 7 not in S:
            run = []
            while v in S:
                run.append(v)
                v = (v+2) % 7
            yield run


def losses(h, mode):
    if h == 7:
        return [2.0]*7
    theta = pi/(h+2)
    q = [sin(j*theta)*sin((j+1)*theta) for j in range(1, h+1)]
    left = [u/(u+v) for u, v in zip(q, q[1:])]
    if mode == 1 and h >= 4:
        left = {4: [1/4, 1/2, 3/4], 5: [1/4, 1/3, 2/3, 3/4],
                6: [1/2]*5}[h]
    if mode == 2 and h >= 5:
        left = {5: [1/4, 1-1/g2, 1/g2, 3/4],
                6: [1/4, 1/3, 1/2, 2/3, 3/4]}[h]
    return [1/sqrt(u*v) for u, v in zip([1]+[1-t for t in left], left+[1])]


g1, g2 = sqrt(8/3), (1+sqrt(19/3))/2
lam = 2*cos(pi/7)
T = 7/(1+2/lam)
assert .479521 < log(3.5/T)/log(sqrt(5)/2) < .479522
assert log(lam/sqrt(3))/log(2/sqrt(3)) > .275001
for g, tail, mass in [(g1, .485605, .4546), (g2, .190315, .1416)]:
    delta = .0007
    assert log(lam/g)/log(2/g) > tail
    assert (log(lam/g)+log(1-delta)-delta*log(2/delta))/log(2/g) > mass

for S in subsets(range(7)):
    parts = list(paths(S))
    assert sorted(sum(parts, [])) == sorted(S)
    independent = all(dist(u, v) != 1 for u, v in combinations(S, 2))
    for run in parts:
        h = len(run)
        for L in losses(h, 0):
            assert isclose(L, 2 if h == 7 else 2*cos(pi/(h+2)))
            if independent:
                assert L <= (1+sqrt(5))/2 + 1e-12
        for mode, g in enumerate((g1, g2), 1):
            for v, L in zip(run, losses(h, mode)):
                count = sum(dist(v, u) == 1 for u in S)
                assert L <= (2 if count >= mode else g) + 1e-12
    if len(S) >= 4:
        for A, B in combinations(parts, 2):
            assert len(S) <= 5
            assert any(dist(a, b) == 3 for a in A for b in B)
print("127 observer sets, sine and both tilted decoders, run boundaries OK")

r, R = Q(331, 100), Q(10, 3)
assert r < T < R
assert (4-r)/(r-3) < r
assert 2/r < 2*(r-3) and (6-r)/(r-1) < 1+(r-3)
assert (5-r)/(r-2) < 1+1/R and 2/r**2 < r-3
assert 1/r+2/r**2 < 2*(r-3)
assert 2+1/R > (6+3/r)/r
assert 2+3/r < r and 5+3/r < 2*r and r+1 > 3+3/r
assert 1/r < r-3

F = range(29)
H = {pow(7, i, 29): i for i in range(7)}
assert len(H) == 7 and pow(7, 7, 29) == 1
sq = {i*i % 29 for i in range(1, 29)}
assert set(H) | {-i % 29 for i in H} == sq
assert [((7**i-1) % 29 in sq) for i in (1, 2, 3)] == [True, False, True]
X = [{j: H[(x-j) % 29] for j in F if (x-j) % 29 in H} for x in F]
assert all(len(row) == 7 for row in X)
graphs = [{x: {x} for x in F if i in X[x]} for i in F]
counts, sep = Counter(), {}
for x, y in combinations(F, 2):
    D = {j: dist(X[x][j], X[y][j]) for j in X[x].keys() & X[y].keys()}
    counts[tuple(sorted(D.values()))] += 1
    sep[x, y] = {i for i in D if D[i] >= 2}
    i, = sep[x, y]
    graphs[i][x].add(y)
    graphs[i][y].add(x)
assert counts == {(1, 3): 203, (2,): 203}
for graph in graphs:
    assert len(graph) == 7
    sizes = Counter()
    for S in subsets(graph):
        if all(y not in graph[x] for x, y in combinations(S, 2)):
            cost = len(set.union(*(graph[x] for x in S)))
            assert cost > R*len(S)
            sizes[len(S), cost] += 1
    assert sizes == {(1, 5): 7, (2, 7): 7}
erase = {1: 0, 7: 0, 2: 1, 8: 1}
for x, y in combinations(sorted(erase), 2):
    assert sep[x, y] - {erase[x], erase[y]}
A, B = [set.union(*(graphs[i][x] for x in erase if erase[x] == i))
        for i in (0, 1)]
assert A & B == {24, 25} and len(A | B) == 12 < 4*r
print("Small component margins and all 29 sites OK, shared cost 12 < 4r")


def entropy(t):
    return -t*log(t)-(1-t)*log(1-t)


ell = log(3*T/7)
phi = (1+sqrt(5))/2
assert ell-.001 > 2/3*log(phi/.995)+.005*(1+log(400)/(2*log(2)))
rho = sqrt(1e-8/2)
assert entropy(rho)+rho*log(6)+.003+rho*log(2) < .005
assert entropy(.0002) < .003
assert .36*log(2)+entropy(.01)+.01 < ell
tau = .003
delta = 7*tau
assert 1.18*log(2)/3 + 2/3*(-log(1-delta)+delta*log(2/delta)) < ell
assert 2*(tau*.18/3)**2 > 6e-8
print("Redraw mask, list, two-pattern and changed-observation margins OK")
