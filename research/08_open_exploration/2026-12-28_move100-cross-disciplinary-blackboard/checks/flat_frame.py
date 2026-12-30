"""Rational enclosures for the two flat phases, plus numerical Gram controls."""
from fractions import Fraction as F
from cmath import exp
from math import pi, sqrt

if not __debug__:
    raise ValueError("Assertions required")


class Interval:
    def __init__(self, lo, hi=None):
        self.l = F(lo)
        self.h = self.l if hi is None else F(hi)
        assert self.l <= self.h

    def __add__(self, other):
        b = interval(other)
        return Interval(self.l + b.l, self.h + b.h)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.h, -self.l)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        b = interval(other)
        p = [x*y for x in (self.l, self.h) for y in (b.l, b.h)]
        return Interval(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = interval(other)
        assert b.l > 0
        return self * Interval(1/b.h, 1/b.l)


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def bracket(i, p, sign):
    assert sign*p(i.l) < 0 < sign*p(i.h)
    return i


def root(i, a, b):
    j = Interval(a, b)
    assert 0 < j.l and j.l**2 <= i.l <= i.h <= j.h**2
    return j


u = bracket(Interval(".55495813", ".55495814"), lambda x: x**3-2*x*x-x+1, -1)
s = root((1+2*u)/7, ".54901421", ".54901422")
c = bracket(Interval(".62348980", ".62348981"), lambda x: 8*x**3+4*x*x-4*x-1, 1)
target = (1+2*u*c)/7
assert F(".24") < target.l < target.h < F(".25")


def terms(x, t):
    y = 1-t-x
    a = x*x+4*t*y
    b = y*y+4*x*(1-x)
    return y, a, b, a*b-x*x*(2*t+y)*(2*t+y)


roots = [Interval("-.060", "-.059"), Interval(".427", ".428")]
weights = []
for j, x in enumerate(roots):
    y, a, b, _ = terms(x, s)
    assert a.l > 0 and b.l > 0
    for k, end in enumerate([x.l, x.h]):
        z = terms(interval(end), s)[3]
        assert (z.h < 0 if j == k else z.l > 0)
    weights.append((x*x+2*s*y)/2)
assert weights[0].l > F(".28") and weights[1].h < F(".11")
mix = (target-weights[1])/(weights[0]-weights[1])
assert F(".70") < mix.l < mix.h < F(".80")

c2 = 2*c*c-1
c3 = 2*c2*c-c
ss=root(1-c*c,".7818",".7819")
sn=[0,ss,2*c*ss,(4*c*c-1)*ss]
sn += [-sn[i] for i in (3,2,1)]
cs=[interval(1),c,c2,c3,c3,c2,c]
for i in roots:
    y,a,_,_=terms(i,s)
    da=root(a,"1.059","1.062") if i.l<0 else root(a,".48",".49")
    db=-i*(2*s+y)/da
    re=[s+i*cs[k]+y*cs[(2*k)%7] for k in range(7)]
    im=[da*sn[k]+db*sn[(2*k)%7] for k in range(7)]
    jj=[(im[k-1]+im[k+1])*re[k]-(re[k-1]+re[k+1])*im[k] for k in (1,2,3)]
    assert re[1].l > 0
    assert all(j.l > 0 or j.h < 0 for j in jj)
    lower = sum(max(j.l, -j.h) for j in jj)
    assert lower > (F("1.93") if i.l < 0 else F("2.83"))
assert 2*(F(".8")*F("1.93")+F(".2")*F("2.83")) > 7*u.h
print("Exact intervals: roots, masses, and joint tilt OK")

# Independent floating control only. The proof uses the preceding enclosures.
from math import cos

t = sqrt((1+1/cos(pi/7))/7)
spectra = []
for j, i in enumerate(roots):
    lo, hi = float(i.l), float(i.h)
    for _ in range(55):
        mid = (lo+hi)/2
        if (terms(mid, t)[3] < 0) == (j == 0):
            lo = mid
        else:
            hi = mid
    y, a, b, _ = terms(mid, t)
    delta = -mid*(2*t+y)/sqrt(a)
    spectra.append([t, (mid+sqrt(a))/2, (y+delta)/2, 0, 0,
                    (y-delta)/2, (mid-sqrt(a))/2])
p, q = [(a[1]**2+a[-1]**2)/2 for a in spectra]
m = ((1+cos(2*pi/7)/cos(pi/7))/7-q)/(p-q)
rows = []
for a, mass in zip(spectra, [m, 1-m]):
    f = [sum(v*exp(2j*pi*k*l/7) for k, v in enumerate(a)) for l in range(7)]
    assert max(abs(abs(z)-1) for z in f) < 1e-12
    for shift in range(7):
        for sign in (-1, 1):
            rows.append((mass/14, [f[(shift+sign*i)%7] for i in range(7)]))
for i in range(7):
    assert abs(sum(p*r[i] for p, r in rows)-t) < 1e-12
    for j in range(7):
        k = {0: 1, 1: .5/cos(pi/7), 6: .5/cos(pi/7)}.get((j-i)%7, 0)
        assert abs(sum(p*r[i].conjugate()*r[j] for p, r in rows)-k) < 1e-12
print("Numerical control: 28 outcomes, 7 means, 49 Gram entries OK")
