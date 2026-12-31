from fractions import Fraction as F

class I:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        lo = F(lo)
        hi = lo if hi is None else F(hi)
        assert lo <= hi
        self.lo, self.hi = lo, hi
    def __add__(self, o):
        o = o if isinstance(o, I) else I(o)
        return I(self.lo + o.lo, self.hi + o.hi)
    def __radd__(self, o): return I(o) + self
    def __sub__(self, o):
        o = o if isinstance(o, I) else I(o)
        return I(self.lo - o.hi, self.hi - o.lo)
    def __rsub__(self, o): return I(o) - self
    def __neg__(self): return I(-self.hi, -self.lo)
    def __mul__(self, o):
        o = o if isinstance(o, I) else I(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return I(min(p), max(p))
    def __rmul__(self, o): return I(o) * self
    def __truediv__(self, o):
        o = o if isinstance(o, I) else I(o)
        assert o.lo > 0 or o.hi < 0
        return self * I(1 / o.hi, 1 / o.lo)
    def __rtruediv__(self, o): return I(o) / self

def log_pt(x, n=25):
    x = F(x)
    assert x > 0
    y = (x - 1) / (x + 1)
    y2 = y * y
    s, t = F(0), y
    for k in range(n):
        s += t / (2 * k + 1)
        t *= y2
    s *= 2
    err = 2 * abs(t) / ((2 * n + 1) * (1 - y2))
    return I(s - err, s + err)

def log_iv(x):
    x = x if isinstance(x, I) else I(x)
    return I(log_pt(x.lo).lo, log_pt(x.hi).hi)

def h_iv(p):
    p = F(p)
    return -(p * log_iv(p) + (1 - p) * log_iv(1 - p))

# Unique root u = 1/(2 cos(pi/7)) of u^3 - 2u^2 - u + 1 = 0 in (1/2, 3/5)
f = lambda x: x**3 - 2 * x**2 - x + 1
lo, hi = F(1, 2), F(3, 5)
assert f(lo) > 0 > f(hi)
for _ in range(60):
    mid = (lo + hi) / 2
    if f(mid) > 0: lo = mid
    else: hi = mid
u = I(lo, hi)

# 2 cos(j * 2pi/7) via 2 cos(theta) = 1/u^2 - 2, double-angle, and 2 cos(3theta) = -1/u
c2 = {0: I(2)}
c2[1] = 1 / (u * u) - 2
c2[2] = c2[1] * c2[1] - 2
c2[3] = -1 / u
for j in (1, 2, 3):
    c2[-j] = c2[j]
C2 = lambda j: c2[(j + 3) % 7 - 3]

# Fourier weights w_j, T, c, d, r_j
w = {j: (1 + u * C2(j)) / 7 for j in range(-2, 3)}
w[3] = w[-3] = I(0)
W = lambda j: w[(j + 3) % 7 - 3]

T = 1 / w[0]
c = T / 7
d = (1 - c) / 2
assert F("0.47") < c.lo and c.hi < F("0.48")
assert F("0.26") < d.lo and d.hi < F("0.27")
assert T.lo > F("3.31")

for j in (-2, -1, 1, 2):
    r_j = w[j] / w[0]
    assert r_j.hi <= F("0.803")

# WALK_GAIN.md. Each normalizer decreases within its own regime.
assert 7 * (F("1.1") * F("0.802"))**21 < 1
x, y = F("0.802"), F("0.357")
r1, r2 = w[1] / w[0], w[2] / w[0]
assert F("0.801") < r1.lo < r1.hi < x
assert F("0.356") < r2.lo < r2.hi < y
assert (x**2 / F("0.356"))**3 < 4 + 4 * F("0.801")**3
assert (2 + x)*x**5 + 2*(1 + y)*y**5 < F("0.96")
assert sum(2 * (1 + r**4) * r**5 for r in (x, y)) < F("0.96")

# Filter diagonal D_j = d_j with c_filt = 1/40
c_filt = F(1, 40)
for j in (-2, -1, 1, 2):
    p2 = (2 - C2(j)) * (2 - C2(j + 1))
    pt2 = (2 - C2(j)) * (2 - C2(j - 1))
    D_j = 1 + c_filt * p2 * (W(j) - W(j - 1)) / (W(j) + W(j - 1)) \
            + c_filt * pt2 * (W(j) - W(j + 1)) / (W(j) + W(j + 1))
    assert F("0.956") < D_j.lo and D_j.hi < 1

# Off-diagonal |H_{j,k}| < 0.75 via |H_{j,k}|^2 = ((1 + 2 cos(m theta))/3)^2
for j in range(-2, 3):
    for k in range(-2, 3):
        if j != k:
            h2 = ((1 + C2(j - k)) / 3) * ((1 + C2(j - k)) / 3)
            assert h2.hi < F(3, 4) ** 2

# Asymptotic exponent margins
assert (log_iv(T) + F("0.001") * log_iv(c)).lo > F("1.12") > log_iv(3).hi
assert (h_iv("0.30") + F("0.30") * log_iv(4)).hi < F("1.12")
assert (F("0.30") * log_iv(F("0.803") / F("0.956"))).hi < F("-0.05")
assert (F("0.30") * log_iv("0.803")).hi < (F("0.001") * log_iv(F("0.26") / F("0.48"))).lo
assert (h_iv("0.20") + F("0.20") * log_iv(4)).hi < F("0.79")
assert (F("0.2") * log_iv("0.75") + F("0.001") * log_iv(2) - log_iv("0.956")).hi < F("-0.005")
assert (F("0.001") * log_iv(2) - F("0.045") / 2).hi < F("-0.005")
assert (F("0.001") * log_iv(c) / 800).lo > F("-0.0001")

# Difference set check: {0, 1, 2} - {-2, 0, 2} = Z_7
assert {(a - b) % 7 for a in (0, 1, 2) for b in (-2, 0, 2)} == set(range(7))

# Balanced difference cover. C2 stores twice the cosine.
q1 = -C2(2) / (2 * (C2(1) - C2(2)))
q2 = C2(1) / (2 * (C2(1) - C2(2)))
assert min(q1.lo, q2.lo) > 0
assert 7 * max(q1.hi, q2.hi, w[0].hi)**2 < 1
assert log_iv(7).hi < 2
print("ALL CHECKS PASSED")
