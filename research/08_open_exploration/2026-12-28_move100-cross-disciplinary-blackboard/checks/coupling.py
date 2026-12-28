"""Exact checks for one additional input per site."""
from fractions import Fraction
from functools import lru_cache
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from math import gcd
from melody import add, scale, mul, one, zero, cos2, positive, a, cube

if not __debug__:
    raise RuntimeError("Assertions required")



def d(x):
    return min(x % 7, -x % 7)


def neg(v):
    return tuple((-x % 7 for x in v))


def edge(p, q):
    a, b = map(d, (p[0] - q[0], p[1] - q[1]))
    return a <= 2 and a + b <= 3


def verify_pd(M):
    """Bareiss elimination. Each pivot is a leading principal minor."""
    n = len(M)
    assert M == [list(col) for col in zip(*M)]
    prev = 1
    for k in range(n):
        pivot = M[k][k]
        assert pivot > 0
        for i in range(k+1, n):
            for j in range(k+1, n):
                M[i][j], rem = divmod(M[i][j]*pivot-M[i][k]*M[k][j], prev)
                assert rem == 0
        prev = pivot


def check_deletions():
    with Path(__file__).with_name('deletion_dual.txt').open() as inp:
        lines = inp.readlines()
    assert len(lines) == 15
    for p, line in zip(list(product(range(4), repeat=2))[1:], lines):
        u, v, *vals = map(int, line.split())
        assert (u, v) == p
        A = [q for q in product(range(7), repeat=2) if q < neg(q) and q != p]
        V = [(0, 0)] + A + list(map(neg, A))
        assert set(V) == set(Q) - {p, neg(p)}
        E = [(i, j) for i in range(24) for j in range(i + 1, 47) if edge(V[i], V[j]) and (j < 24 or 0 < i <= j - 23)]
        assert len(E) == len(vals)
        M = [[5216750 * (i == j) - 1000000 for j in range(47)] for i in range(47)]
        for (i, j), x in zip(E, vals):
            for a, b in ((i, j), (V.index(neg(V[i])), V.index(neg(V[j])))):
                assert edge(V[a], V[b])
                M[a][b] = M[b][a] = x - 1000000
        verify_pd(M)
    print('15 pair deletions verified at 5.216750')


def check_weight():
    V = list(product(range(7), repeat=2))[1:]
    assert V[1] == (0, 2)
    E = [(i, j) for i in range(48) for j in range(i + 1, 48) if edge(V[i], V[j])]
    with Path(__file__).with_name('weight_dual.txt').open() as inp:
        vals = list(map(int, inp.read().split()))
    assert len(E) == len(vals)
    M = [[5216718700 * (i == j) + 1000000 * (i == j == 1) - 1000000000 for j in range(48)] for i in range(48)]
    for (i, j), x in zip(E, vals):
        M[i][j] = M[j][i] = x - 1000000000
    verify_pd(M)
    print('verified weighted diagonal lower')

F = range(7)
Q = list(product(F, repeat=2))
O = (0, 0)


def diff(p, q):
    return tuple((x-y) % 7 for x,y in zip(p,q))


D = {p for p in Q if edge(p,O)}
A = {(r,s) for r,s in Q if max(d(s), d(r-s), d(r+s)) <= 2}
Z = (set(Q)-A) | {O}
assert len(A) == 17 and len(D) == 23
assert positive(add(scale(cube(a), 490000000),
                    scale(cube(add(a, scale(one,2))), -52167547)))
assert positive(add(scale(a,5),scale(one,-9)))


def rank(rows):
    pivots = {}
    for v in rows:
        for j in range(len(v)):
            x = v[j]
            if x == zero:
                continue
            if j not in pivots:
                pivots[j] = v
                break
            u = pivots[j]
            v = [add(mul(y,u[j]),scale(mul(x,z),-1)) for y,z in zip(v,u)]
            g = gcd(*(i for y in v for i in y))
            if g:
                v = [tuple(i//g for i in y) for y in v]
    return len(pivots)


def check_modes():
    surviving = set()
    for h in Q[1:]:
        ks = [k for k in Z if diff(h,k) in Z and k <= diff(h,k)]
        rows = [[cos2[d((r-4*h[0])*x+(s-4*h[1])*y)] for r,s in ks]
                for x,y in D if (x,y) < diff(O,(x,y))]
        if rank(rows+[[one]*len(ks)]) > rank(rows):
            surviving.add(h)
    assert surviving == {(x,y) for x,y in Q if d(x) in (1,2) and d(y) == 2}
    for x,y in (set(Q)-D) | {O}:
        H2 = add(scale(cos2[d(y)],2), scale(cos2[d(2*y)],16),
                 scale(cos2[d(x)],-16), scale(mul(cos2[d(x)],cos2[d(y)]),11),
                 scale(cos2[d(2*x)],5), scale(mul(cos2[d(3*x)],cos2[d(2*y)]),-14))
        assert positive(H2)
    assert {(0,1),(0,2),(1,0),(1,1),(2,0),(3,2)} <= A-{O}
    print("48 exact diagonal slices and positive separator verified")


edges = [(i,j) for i,j in combinations(F,2) if d(i-j) <= 2]


@lru_cache(None)
def row_cost(E):
    @lru_cache(None)
    def cover(S):
        if not S:
            return 0
        i = S[0]
        adj = [j for j in S[1:] if (i,j) in E]
        return 1+min(cover(tuple(j for j in S[1:] if j not in U))
                     for n in range(len(adj)+1) for U in combinations(adj,n)
                     if all(e in E for e in combinations(U,2)))
    cost = cover(tuple(F))
    if cost > 4:
        assert sorted(sum(i in e for e in E) for i in F) == [0,0,2,2,2,2,2]
    return cost


def check_rows():
    counts = Counter()
    for v in product(F,repeat=6):
        f = (0,)+v
        counts[row_cost(tuple((i,j) for i,j in edges
                              if d(i-j)+d(f[i]-f[j]) <= 3))] += 1
    print(counts)
    assert counts == {3:68601,4:48796,5:252}


check_deletions()
check_weight()
check_modes()
check_rows()

# Bounds for the missing-symbol calculation. The arguments are multiples
# of 2 pi/7. 2 cos(6 pi/7) = -a.
assert positive(add(scale(one,901),scale(a,-500)))
assert positive(add(scale(one,1248),scale(cos2[1],-1000)))
assert positive(add(scale(cos2[1],1000),scale(one,-1246)))
assert positive(add(scale(cos2[2],-1)))
assert 52167547**2 * 1000 > 555*49*10**14
assert 49*(52167547-52167187) > 17600
assert 901**2+433**2 < 1000**2 and 623**2+783**2 > 1000**2
assert 326*433 > 141000
assert 555*(1000000-624000-326*783) > 60000000
assert 555*1900 > 1050000 and 555*1760 > 970000

# Rational overestimates for the two triple shapes and the packing split.
t_min = Fraction(52167547, 10**7)
root = Fraction(2237, 1000)
r_max = 2+root
assert root**2 > 5
assert 7*max(r_max**2, r_max+3*t_min, 2*r_max+root*t_min) < t_min**3
assert 49*r_max**7 < t_min**9
