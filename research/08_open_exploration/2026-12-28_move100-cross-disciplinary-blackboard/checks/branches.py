"""Finite constraints for BRANCHES, ALIGN and SHIFT. Standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import cos, exp, log, pi

if not __debug__:
    raise RuntimeError("Run with assertions")


def dist(i, j):
    return min((i-j) % 7, (j-i) % 7)


def ties(S):
    return sum({s-1, s+1} <= S for s in (-1, 0, 1))


def rectangular(A, B, j):
    x, y = min(A), min(B)
    return all(not ((dist(a, b) == j) ^ (dist(x, b) == j) ^
                    (dist(a, y) == j) ^ (dist(x, y) == j))
               for a, b in product(A, B))


S = set(range(-2, 3))
sets = [{i for i in S if mask >> (i+2) & 1} for mask in range(1, 32)]
matches = {0: [(-2, -2), (-1, -1), (2, 2)],
           2: [(-2, 0), (-1, 1), (0, 2)],
           3: [(-2, 1), (-1, 2), (2, -2)]}
for r, pairs in matches.items():
    assert all((y-x) % 7 == r for x, y in pairs)
    for side in zip(*pairs):
        assert len(set(side)) == 3
        assert any(all(abs(s-y) == 1 for s, y in zip(sites, side))
                   for sites in product((-1, 0, 1), repeat=3) if len(set(sites)) == 3)
for d, j, bit in product(range(7), (2, 3), (0, 1)):
    assert any((dist(0, d+r) == j) != bit for r in (0, 2, -2, 3, -3))
sharp = {2: [{-2, 0, 2}, {-1, 1}], 3: [S, {0}]}
for A, B in product(sets, repeat=2):
    e = ties(A)+ties(B)
    for j in (0, 3):
        if rectangular(A, B, j):
            assert e <= 3
    for j in (2, 3):
        hits = {dist(x, y) == j for x, y in product(A, B)}
        if hits == {True}:
            assert e == 0
        if hits == {False}:
            assert e <= 3
            if e == 3:
                assert [A, B] in [sharp[j], sharp[j][::-1]]
even = {-2, 0, 2}
assert all(rectangular(even, even, j) for j in (1, 2))
print("All 961 support pairs, two center charges, XOR and endpoint tables OK")


def entropy(x):
    return -x*log(x)-(1-x)*log(1-x)


T = 7/(1+1/cos(pi/7))
assert 2*entropy(.1) < log(2)
assert entropy(.25)+log(1+exp(-2)) < log(2)
assert log(1+exp(-6.5)) < .0016
assert 2*log(3*T/7) > log(2)+.0016+78*.0001
assert log(3.5/T)/log(3.5/(7*2**(4/9)/3)) < .549295
print("Matching entropy and exterior threshold OK")


# Enclose u=1/(2 cos(pi/7)) by rationals using the unique positive root
# of u^3 - 2u^2 - u + 1 in (1/2, 3/5).
def poly(x):
    return x**3-2*x**2-x+1


lo, hi = Q(".5549581320"), Q(".5549581322")
assert poly(lo) > 0 > poly(hi)
assert 1+1/hi-1/lo**2 > Q(-1, 2)  # 2cos(4pi/7) = 1+1/u-1/u^2
v, a = Q(2, 5), Q(1, 5)
b, c, t = a+2*lo*v, a*lo+v, lo*v
upper_t = hi*v
sqrt_lo, sqrt_hi = Q("1.41421356"), Q("1.41421357")
assert sqrt_lo**2 < 2 < sqrt_hi**2
assert b > 2*(Q(".09")+upper_t)
assert b+sqrt_lo*t > 2*(Q(".09")+sqrt_hi*upper_t)
ratio = (a*hi+v)/Q(".09")
assert ratio > 2*hi
assert (a+2*hi*v+sqrt_hi*upper_t)**250*ratio**3 < Q(".979")**250


def lower_vertex(s, q, r):
    """Componentwise lower bounds using (lower, upper) point coordinates."""
    return (v*max(0, 1-hi*s[1]-r[1]), c*r[0], b*s[0],
            c*q[0], v*max(0, 1-hi*s[1]-q[1]))


z, one = (0, 0), (1, 1)
m = (1/(1+hi), 1/(1+lo))
l = (1/hi-1, 1/lo-1)
laws = [lower_vertex(one, z, z), lower_vertex(z, one, l), lower_vertex(m, m, z)]
laws += [p[::-1] for p in laws[1:]]
assert all(1-Q("1e-8") < sum(p) <= 1 for p in laws)
for p in laws:
    assert p[0]+p[4] > Q(".079")
    for i in (0, 4):
        assert sum(p[j] for j in range(5) if dist(i, j) == 3) > Q(".178")
        assert sum(p[j] for j in range(5) if dist(i, j) != 3) > Q(".488")
assert Q(".079")*Q(".178") > Q(".014")
for j, pair, triple in [(2, ".051", ".036"), (3, ".063", ".098")]:
    edge = [(x, y) for x, y in product(range(5), repeat=2) if dist(x, y) == j]
    change = [(x, y, w) for x, y, w in product(range(5), repeat=3)
              if (dist(x, y) == j) != (dist(x, w) == j)]
    assert min(sum(p[x]*q[y] for x, y in edge)
               for p, q in product(laws, repeat=2)) > Q(pair)
    assert min(sum(p[x]*q[y]*r[w] for x, y, w in change)
               for p, q, r in product(laws, repeat=3)) > Q(triple)
print("Rational lower bounds on 5 vertices, 25 pairs, 125 triples and adaptive hits OK")

# For 0 < v <= 2/5, v/(1-2v) <= 2. Bound exp(x) by 1/(1-x).
assert 2+2/lo**2 < Q("9.4") and 1+2*hi**2 < Q("1.7")
assert 2/lo < Q("4.1") and 2*hi < Q("1.26")
for rate, mean, cutoff, peak, moment, gain in [
        (Q(".005"), 2-1/lo, Q(".1"), Q("4.1"), Q("9.4"), Q(".00024")),
        (Q(".05"), 1-hi, Q(".25"), Q("1.26"), Q("1.7"), Q(".004"))]:
    assert rate*(mean-cutoff)-rate**2*moment/(1-2*rate*peak) > gain
print("Vanishing-shift exponential bounds OK")


# Cycle bridge and complete graphs. Outward bounds using positive coefficients.
Rmin = Q(13, 4)
Rmax = 7/(1+2*lo)


def entries(x):
    return [a+2*v*x, a*x+v, x*v, Q(0)]


def partitions(total, first=1):
    if not total:
        yield ()
    for j in range(first, total+1):
        for rest in partitions(total-j, j):
            yield (j,)+rest


def clique(sizes, rate, x, reward=1):
    row = entries(x)
    q = len(sizes)
    total = Q(0)
    for z in product(range(-2, 3), repeat=q-1):
        points = (0,)+z
        term = row[0]**sum(s*(s-1)//2 for s in sizes)
        for i in range(q):
            for j in range(i):
                term *= row[dist(points[i], points[j])]**(sizes[i]*sizes[j])
        if q >= 2 and dist(0, points[1]) == 2:
            term *= reward
        total += term
    return total*(rate/7)**(q-1)


def k3(x):
    diag, edge, delta, _ = entries(x)
    return diag**3+6*diag*(edge**2+delta**2)+6*edge**2*delta


d0, d1, d2, _ = entries(hi)
p1 = d0/(1+2*lo)
p2 = (d0**2+2*d1**2+2*d2**2)/(1+2*lo)**2
p3lo, p3hi = k3(lo)/(1+2*hi)**3, k3(hi)/(1+2*lo)**3
assert 7/Rmin*p1*p2 < p3lo
assert 49/Rmin*max(p1*p3hi, p2**2) < 1
assert 7*p1/Rmin < 1 and 7*p1*(7*p1/Rmin)**2 < 1
assert Rmax/7*(1+2*(d1/b)**5+2*(d2/b)**5) < 1
for n, winner, value in [(3, (1,)*3, ".407504"), (4, (1,)*4, ".082402"),
                         (5, (5,), ".012264"), (5, (1,)*5, ".008942")]:
    low = clique(winner, 7/(1+2*hi), lo)
    high = clique(winner, Rmax, hi)
    assert Q(value) < low <= high < Q(value)+Q(".000001")
    if n == 5 and len(winner) == 5:
        continue
    rate = Rmin if n <= 4 else Rmax
    assert all(clique(winner, rate, lo) > clique(p, rate, hi)
               for p in partitions(n) if p != winner)
print("Return bounds for all cycles, clique transition at five and induction OK")

reward = Q("7.18")
assert clique((1,)*5, Rmax, hi, reward) < b**10
assert d0**1000 < Q(".012025")**100*reward
p, q = Q(".4"), Q(".3")
assert entropy(float(p))+.6*log(2)+log(T/7)-entropy(.01)-.4*log(2) > .0089
# Use twentieth powers to remove roots, tenth powers for the final bound.
B0 = b**20/(p**5+2*q**5)**2
B1 = c**20/(4*(p*q)**5)
B2 = t**20/q**10
assert B0 > d1**20/(4*(p*q)**5)
assert B1 > d2**20/q**10
assert B1**4 > (d0**20/(p**5+2*q**5)**2)**3*(d2**20/q**10)
assert (1/(1+2*hi))**80*B0**7*B2**3 > Q(".0029")**20
print("Separated five-clique lower and delayed split upper margins OK")
