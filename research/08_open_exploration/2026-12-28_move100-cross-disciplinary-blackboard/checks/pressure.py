"""Rational bounds for PRESSURE and COMMON, plus the G39 shear control."""
from fractions import Fraction as Q
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Assertions required")


def log_lo(x):
    # Scale to [1,2) to keep the exact rational tail small.
    assert x > 0
    k = 0
    x = Q(x)
    while x < 1:
        x *= 2
        k -= 1
    while x >= 2:
        x /= 2
        k += 1

    def series(y, upper):
        z = (y-1)/(y+1)
        tail = 2*z**25/(25*(1-z*z)) if upper else 0
        return 2*sum(z**j/j for j in range(1, 25, 2)) + tail
    return series(x, False) + k*series(Q(2), k < 0)


def log_hi(x):
    return -log_lo(1/Q(x))


def cubic(x):
    return 8*x**3-4*x*x-4*x+1


lo, hi = Q(".9009688679"), Q(".9009688680")
assert cubic(lo) < 0 < cubic(hi)  # increasing above .9, largest root
T, U = (7*x/(1+x) for x in (lo, hi))
g, G = 2*lo-1, 2*hi-1
c, C = 2*lo**2-1, 2*hi**2-1
b = (lo+2*c*c-1)/(1+hi)
u = 1/(2*lo)
rho, R = (lo+c)/(2+hi-c), (hi+C)/(2+lo-C)
e = Q(".59")**12
v0, v1, v3 = 1-e*(1-g), (1-e)*g+e*(1+b)/2, e*b/2


def root_upper(x):
    a, z = 0, 10**9
    assert 0 < x < 1
    while z-a > 1:
        m = (a+z)//2
        if Q(m, 10**9)**11 > x:
            z = m
        else:
            a = m
    return Q(z, 10**9)


Z = 2*root_upper(((1+R)/4)**12/v1)+2*root_upper(((1-rho)/4)**12/v3)
for p, gain, margin in [(10, 1+2*g*c**10, ".003"),
                        (6, 1+2*g**7+2*b**7, ".24"),
                        (12, v0+rho**12/Z**11, ".0004")]:
    gap = log_lo(gain)-2*log_hi(1+2*u**p)
    assert gap > Q(margin)
    print("p", p, "log margin >", margin)

a = [1/U, 0, g/U, 2*lo*(1-G)/U]
A = [1/T, 0, G/T, 2*hi*(1-g)/T]
a += a[:0:-1]
A += A[:0:-1]
critical = log_lo(7)/log_hi(U)-1
assert Q(".6225898") < critical < log_hi(7)/log_lo(T)-1 < Q(".6225899")
assert log_lo(T)-Q(3, 2)*log_hi(2) > Q(".159")
for tilt in (True, False):
    d = [Q(j, 100) for j in (0, 0, 8, 6, -6, -8, 0)] if tilt else [0]*7
    assert sum(d) == 0 and all(x >= abs(y) for x, y in zip(a, d))

    def corr(t):
        return [sum(t[i]*t[i-j]+d[i]*d[i-j] for i in range(7)) for j in range(7)]
    r, s = corr(a), corr(A)
    assert 0 < min(r) and max(s) < 1
    if tilt:
        H = -sum(x*log_hi(y) for x, y in zip(r, s))
        assert H-log_hi(U)-Q(".6227")*Q(3, 2)*log_hi(2) > Q(".00145")
        assert log_hi(max(s)/min(r)) < Q("1.3")
        lam = Q(".003")
        assert (1+1/lam)*Q(".000002")+lam*Q("1.3")**2/8 < Q(".001303")
    else:
        H = -sum(y*log_lo(x) for x, y in zip(r, s))
        assert H-log_lo(T)-critical*Q(3, 2)*log_lo(2) < 0
print("Common-center entropy, shared tilt and untilted miss verified")

labels = list(product(range(7), repeat=2))
shear = {x: (x[0], (x[1]+x[0]**2) % 7) for x in labels}
assert len(set(shear.values())) == 49


def adjacent(x, y):
    return (x-y) % 7 in (1, 6)


def clash(x, y):
    return any(adjacent(i, j) for i, j in zip(x, y))


for x, y in product(labels, repeat=2):
    if x != y and all(i == j or adjacent(i, j) for i, j in zip(x, y)):
        assert clash(shear[x], shear[y])
assert any(not clash(x, y) and clash(shear[x], shear[y])
           for x, y in product(labels, repeat=2))
print("49-label shear is bijective, separates and changes support")


# Polynomials in u modulo u^3-2u^2-u+1, using integer coefficients.
def reduce_poly(terms):
    coeff = list(terms) + [0]*3
    while len(coeff) > 3:
        t = coeff.pop()
        coeff[-1] += 2*t
        coeff[-2] += t
        coeff[-3] -= t
    return tuple(coeff)


def times(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return reduce_poly(c)


def plus(*polys):
    return tuple(map(sum, zip(*map(reduce_poly, polys))))


one, zero = (1, 0, 0), (0, 0, 0)
twocos = [(2,), (1, 1, -1), (-1, 1), (-1, -2, 1)]
w2 = (1, 4, 4)


def dot(x, y):
    return sum(i*j for i, j in zip(x, y)) % 7


def signed(x):
    z = one
    for v, mu in [((3, 2), (1, 0, -1)), ((1, -3), (1, 0, -1)),
                  ((3, 0), (0, 0, 0, 1)), ((3, -1), (0, 0, 0, 1))]:
        t = dot(x, v)
        z = plus(z, times(twocos[min(t, 7-t)], mu))
    return z


for x in product((-1, 0, 1), repeat=2):
    assert signed(x) == (w2 if x == (0, 0) else zero)
assert times(signed((2, 2)), (1, 1)) == times(w2, (0, -1))
assert Q(".62") < 1-u*u < 1-(1/(2*hi))**2 < g
print("Signed G39 example verified in the cubic field")

for v, x, count in [((1, 2, 3), (-1, 1, 0), 10),
                    ((3, 3, 2), (-1, -1, 0), 12),
                    ((2, 2, 3), (1, 1, 1), 12)]:
    assert dot(v, x) in (0, 1)
    kept = 0
    for a, b in labels[1:]:
        beta = (0, a, b)
        forced = {t for t in range(7) if all(
            (i+t*j) % 7 not in (3, 4) for i, j in zip(beta, v))}
        for r in range(7):
            if forced <= {r, (r+1) % 7}:
                kept += 1
                if dot(v, x):
                    assert (dot(beta, x)+r) % 7 in (0, 6)
                else:
                    assert dot(beta, x) in (3, 4)
                    assert all((3*j) % 7 not in (3, 4) for j in v)
    assert kept == count
    print(v, kept, "allowed rays, common displacement verified")

square = [(i, int(j)) for i, row in enumerate(("02", "4", "02", "4", "16", "3", "5"))
          for j in row]
assert len(square) == 10
for x, y in product(square, repeat=2):
    assert x == y or any(i != j and not adjacent(i, j) for i, j in zip(x, y))
assert all(set(axis) == set(range(7)) for axis in zip(*square))
assert Q(3, 10) < 1/U
print("Ten-word puncture control verified")


# Minimum closed neighborhoods of independent sets after one erasure.
def check_neighborhoods(code, length, modulus, expected):
    for i in range(length):
        def confusable(x, y):
            return all(j == i or (x[j]-y[j]) % modulus in (0, 1, modulus-1)
                       for j in range(length))

        for size, target in enumerate(expected, 1):
            values = [sum(any(confusable(x, y) for y in subset) for x in code)
                      for subset in combinations(code, size)
                      if not any(confusable(x, y) for x, y in combinations(subset, 2))]
            assert min(values, default=None) == target


check_neighborhoods(square, 2, 7, [4, 7, 10, None])
assert 3*U < 10 and 2*U < 7 and U < 4 and T*T > 11
check_neighborhoods([(i, 2*i % 5) for i in range(5)], 2, 5, [3, 5, None])
print("Single erasure neighborhoods for the square and pentagon verified")
