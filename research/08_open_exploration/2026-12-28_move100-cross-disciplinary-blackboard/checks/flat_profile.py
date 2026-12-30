"""Rational enclosures for FLAT_PROFILE.md. Natural logs."""
from fractions import Fraction as Q


def series(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    s = 2*sum(z**k/k for k in range(1, 61, 2))
    return s, s+2*z**61/(61*(1-z*z))


def log(x):
    x = Q(x)
    assert x > 0
    k = x.numerator.bit_length()-x.denominator.bit_length()
    if x < Q(2)**k:
        k -= 1
    a, b = series(x/Q(2)**k)
    u, v = sorted(k*t for t in series(Q(2)))
    scale = 10**22
    return Q((a+u)*scale//1, scale), Q((b+v)*scale//1+1, scale)


x = [31, 31, 4, 56, 1, 56, 4]
m = [t*(x[i-1]+t+x[(i+1)%7]) for i, t in enumerate(x)]
Z = sum(m)
assert Z == 11765
H = [sum(t*log(Q(Z, t))[i] for t in m)/Z for i in range(2)]
J = [2*H[i]+2*sum(t*log(s)[i] for t, s in zip(m, x))/Z
     - log(Z)[1-i] for i in range(2)]
# cos(pi/7) is the root above 0.9, where the cubic increases.
lo, hi = Q('0.9009688679'), Q('0.9009688680')
cubic = lambda t: 8*t**3-4*t**2-4*t+1
assert cubic(lo) < 0 < cubic(hi)
L = [log(7*t/(1+t))[i] for i, t in enumerate((lo, hi))]
B = log('3.2588588840205')
assert J[1] < log(3)[0] < log('3.215')[1] < B[0] < L[0]
assert 0 < H[0]-J[1] < H[1]-J[0] < log(2)[0] < H[0]


def floor_at(r, p):
    return (H[0]-J[1])*(p[0]-log(r)[1])/(p[1]-J[0])


for r in (3, '3.215'):
    old = log(7)[1]*(1-log(r)[0]/L[1])
    assert floor_at(r, B) > old
    print(r, 'old upper', float(old), 'new lower', float(floor_at(r, B)))
assert floor_at(3, B) > Q('.31166')
assert floor_at(3, L) > Q('.337748')
print('at equality, necessary lower', float(floor_at(3, L)))
