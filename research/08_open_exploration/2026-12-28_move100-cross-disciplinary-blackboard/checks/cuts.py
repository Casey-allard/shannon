"""Finite checks for RANDOM_CUT, OUTSIDE and the observation controls."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Run with assertions")


def lee(x, y, n=7):
    return min((x-y) % n, (y-x) % n)


def cubic(x):
    return 8*x**3+4*x*x-4*x-1


lo = list(map(Q, ["1", ".623489801858", "-.222520933957", "-.900968867903"]))
hi = [Q(1)]+[x+Q(1, 10**12) for x in lo[1:]]
for i in range(1, 4):
    assert cubic(lo[i])*cubic(hi[i]) < 0
umin, umax = -1/(2*lo[3]), -1/(2*hi[3])
assert 1+2*umin > 14*Q(".145") > 2
assert Q(".96")**25 > 7*Q(".88")**25
for i in (1, 2):
    a = 1-hi[i]
    assert 1-Q(".8")*(1-lo[i]) > 0
    lam = (1+2*(umin if i == 1 else umax)*lo[i])/(1+2*umax)
    assert Q(".88")*lam*sum(a**j/factorial(j) for j in range(10)) > 1
print("Prefix margin, smoothing multipliers and p=49/25 contraction OK")


def check_measurement():
    # Congruence by diag(1/a_i). Use a rational diagonal lower bound,
    # paying twice the cosine rounding error on each off-diagonal.
    modes = list(range(-2, 3))
    costs = list(map(Q, ["2.244", "1.686", ".630"]))
    assert (costs[0]+2*sum(costs[1:]))/7 == Q(6876, 7000)
    matrix = []
    for i in modes:
        r = abs(i)
        eig_hi = (1+2*(umax if hi[r] > 0 else umin)*hi[r])/7
        diag = costs[r]/eig_hi-3-Q(8, 10**12)
        matrix.append([diag if i == j else -1-2*lo[lee(i, j)] for j in modes])
    for k in range(1, 6):
        det = Q(0)
        for p in permutations(range(k)):
            inversions = sum(a > b for a, b in combinations(p, 2))
            det += (-1)**inversions*prod(matrix[i][j] for i, j in enumerate(p))
        assert det > 0
    print("All five leading minors positive for the collective observation bound")


def finite(q, words, u):
    # Shared edge trace identity and conditional collisions on actual squares.
    v = Q(2, 5)
    P = [1, u]+[0]*(q//2-1)
    K = [(1-2*v)*P[j]+v*(P[lee(j, 1, q)]+P[lee(j, -1, q)]) for j in range(len(P))]
    assert all(max(lee(a, b, q) for a, b in zip(x, y)) >= 2
               for x, y in combinations(words, 2))
    for j in [0, 1]:
        e = 1-j
        def w(x, y):
            return K[lee(x[j], y[j], q)]*P[lee(x[e], y[e], q)]

        def h(x, y):
            return 1 if x[e] == y[e] else 1/(2*u)

        trace = sum(w(x, y)*h(x, y) for x, y in product(words, repeat=2))
        second = sum(w(x, z)*w(z, y)*h(x, y) for x, z, y in product(words, repeat=3))
        fiber = Q(0)
        for z in range(q):
            labels = [x[j] for x in words if x[e] in (z, (z+1) % q)]
            assert len(set(labels)) == len(labels)
            fiber += sum(K[lee(a, b, q)] for a, b in product(labels, repeat=2))*Q(1, 2)
        assert fiber == trace and 0 < second <= trace
    print(f"C{q} shared edge and two-partner finite control OK")


check_measurement()
finite(7, [(i, int(j)) for i, s in enumerate(["02", "4", "02", "4", "16", "3", "5"])
           for j in s], umin)
finite(5, [(i, 2*i % 5) for i in range(5)], Q(".618033988749"))
for d in range(1, 15):
    for k, h in product(range(d+1), repeat=2):
        assert Q(comb(d-k, h), comb(d, h)) <= (1-Q(k, d))**h
print("Sampling without replacement control OK")
