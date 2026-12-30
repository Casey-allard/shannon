"""Exact rational interval checks for CUT_TRANSPORT.md. No floating-point tests."""
from fractions import Fraction as F


class I:
    def __init__(self, low, high=None):
        self.a = F(low)
        self.b = self.a if high is None else F(high)
        assert self.a <= self.b

    def __add__(self, y):
        y = as_i(y)
        return I(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.b, -self.a)

    def __sub__(self, y):
        return self+(-as_i(y))

    def __rsub__(self, y):
        return (-self)+y

    def __mul__(self, y):
        y = as_i(y)
        p = [s*t for s in (self.a, self.b) for t in (y.a, y.b)]
        return I(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = as_i(y)
        assert y.a > 0
        return self*I(1/y.b, 1/y.a)

    def __rtruediv__(self, y):
        return as_i(y)/self

    def __pow__(self, k):
        assert self.a >= 0 and type(k) is int and k >= 0
        return I(self.a**k, self.b**k)


def as_i(y):
    return y if isinstance(y, I) else I(y)


s = I('1.80193773580', '1.80193773581')
for x, sign in [(s.a, -1), (s.b, 1)]:
    assert sign*(x**3-x*x-2*x+1) > 0
# s = 2 cos(pi/7), the root to the right of 1.8.
u = 1/s
B = 1+2*u
T = 7/B
h = B/T
r = 1-h
w = h*(s+s**2-2)/(s+2)
g = h*(s+3*s-s**3)/(s+2)
assert T.a**1000 > 2**1730 and T.b**1000 < 2**1731
assert (T/B**2).b < 1
assert (r-u+w).a > 0 and (u-w).a > 0 and w.b < h.a
assert 8*r.b/g.a*F('1.30')**(-50)/(1-1/F('1.30')) < F('.1')
v = 2*g*T/7
assert v.b < r.a and (1/T).b < h.a
assert (((1-v)/h)**2+(v/r)**2).b < (1/h**2).a
star = (1/B)**2
for q in (2, 4):
    a = v/q
    t = (a*(u+(q-1)/T)-(u-w))/(r-(u-w)-a*(1-u))
    assert 0 < t.a <= t.b < 1
    C = 1+(q-1)/T
    assert (r/C).a > a.b and C.a > F('1.30')
    for p in (t, I(1)):
        A = u+(q-1)/T+(1-u)*p
        assert A.a > F('.93' if q == 2 else '1.50')
        d2 = (p*2+(1-p)*((w/h)**2+((u-w)/r)**2)+(q-1)*star)/(q*A)
        x = (q-1)/B
        d3num = p*((1+x)**2+1)+(1-p)*((w/h+x)**2+((u-w)/r)**2)
        assert d2.b < F('.86' if q == 2 else '.36')
        assert (d3num**2/(q*q*A**3)).b < F('1.08' if q == 2 else '.71')**2

    for truncate in (0, 1):
        m = (2+2*((w/h)**2+((u-w)/r)**2)+2*(1-truncate)*((g/h)**2+(g/r)**2))/7
        v0 = v*truncate
        var = m-(((1-v0)/h)**2+(v0/r)**2)/T**2
        assert var.a > 0
        f = (m+(q-1)*star)/q
        k = (((1-v0/q)/h)**2+(v0/q/r)**2)/T**2+var/(q**3)
        assert f.b < F('.43') and (f/C).b < F('.60')
        assert ((q*f)**2/C**3).b < F('.60')**2
        assert (q*q*k/C**2).b < F('.65' if q == 2 else '1.02')
    print('q =', q, 'both transfer stages and both truncations verified')

assert F('.93')**27*F('1.50')**73 > 1
assert F('1.08')**27*F('.71')**73 < 1
assert F('.65')**269*F('1.02')**731 < 1
print('Geometric budget, header, concentration and mixed products verified')

# AVERAGE_PHASE.md and WEAK_MATRIX.md
assert (2/s).b < F('1.5') and (T*u).a > 1
assert F('2.72')*(T.b-1) < 8
assert T.b**85*2**15 < F('3.08')**100
z = F('.36')
assert (1+z)**27*(3+z)**73 < F('3.08')**100*z**15
print('Matrix thresholds and both schedule neighborhood bounds verified')


def audit_graphs():
    """All triangle-free labeled graphs through six vertices, arbitrary match choices."""
    from itertools import combinations
    size = 6
    pairs = list(combinations(range(size), 2))
    full = (1 << size)-1
    cases = 0
    for bits in range(1 << len(pairs)):
        adj = [0]*size
        for j, (x, y) in enumerate(pairs):
            if (bits >> j) & 1:
                adj[x] |= 1 << y
                adj[y] |= 1 << x
        if any(adj[x] & adj[y] for x, y in pairs if adj[x] & (1 << y)):
            continue

        def independent(group):
            return all(not (group & a) for x, a in enumerate(adj) if group & (1 << x))

        def visit(rem, used):
            nonlocal cases
            choices = [(x, y) for x, y in pairs if rem & (1 << x) and
                       rem & (1 << y) and adj[x] & (1 << y)]
            if not choices:
                assert independent(rem)
                assert all(independent(adj[x]) for x in used)
                cover = rem
                for x in used:
                    cover |= adj[x]
                assert cover == full
                cases += 1
            for x, y in choices:
                visit(rem & ~(adj[x] | adj[y]), used+[x, y])

        visit(full, [])
    return cases


print('Triangle-free extraction, terminal greedy histories:', audit_graphs())
# Raise the entropy comparison to the 20th power.
assert F(20)*F(20, 19)**19*2**19*5 < 3**20
print('Separation by two heavy slices verified')
from itertools import combinations, permutations


def shifted_minor(vertices):
    entries = [2/s+I('0.5'), I(-1), (3*s-s**3)/s, I(-1)]
    result = I(0)
    for perm in permutations(vertices):
        term = I(1)
        for x, y in zip(vertices, perm):
            term *= entries[min((x-y) % 7, (y-x) % 7)]
        count = sum(x > y for x, y in combinations(perm, 2))
        result += (-1)**count*term
    return result


for group in combinations(range(7), 4):
    assert any(shifted_minor(v).b < 0 for k in (3, 4) for v in combinations(group, k))
for k in (1, 2, 3):
    assert shifted_minor((0, 1, 3)[:k]).a > 0
cos1 = s**2/2-1
assert (s*cos1).a > 1 and cos1.b < 1
assert (1+2*((3*s-s**3)/2)).a > 0
assert ((4/s-1)/(2*(1+4*cos1/s))).b < F('.256')
print('Every four-letter restriction rejected, noisy triple admitted, frame threshold verified')
