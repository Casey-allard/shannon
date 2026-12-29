"""Rational outward bounds for the five-step reflection test."""
from fractions import Fraction as F


def hi(x):
    assert x > 0
    z = (x - 1) / (x + 1)
    y = sum(2*z**i/i for i in range(1, 64, 2))
    return y + 2*abs(z)**65/(65*(1-z*z))


def lo(x):
    return -hi(1/x)


p = F(213, 500)
q0, q1 = F(9009688, 10**7), F(900969, 10**6)
# cos(pi/7) is the largest root, with the cubic increasing above .9.
cubic = lambda x: 8*x**3 - 4*x*x - 4*x + 1
assert cubic(q0) < 0 < cubic(q1)
t0, t1 = 1/(1+q1), 1/(1+q0)
ratio = (1-p)/p


def weights(d, t):
    law = {0: F(1)}
    for step in range(5):
        tilt = d if step == 0 else 0
        row = {-1: t*(p-tilt)/2, 0: 1-t*p, 1: t*(p+tilt)/2}
        new = {}
        for x, m in law.items():
            for a, r in row.items():
                new[x+a] = new.get(x+a, 0) + m*r
        law = new
    return [sum(m*ratio**(x*x) for x, m in law.items() if x % 7 == y)
            for y in range(7)]


# Monomials have nonnegative coefficients in t and 1-tp.
inflate = (t1/t0)**5
deflate = ((1-t1*p)/(1-t0*p))**5
for d in (F(-1, 4), F(1, 4)):
    w = weights(d, t0)
    assert deflate*w[0] >= inflate*(w[3]+w[4])
    assert deflate*w[1] >= inflate*w[5]
    assert deflate*w[6] >= inflate*w[2]
    assert inflate*(w[0]+w[1]+w[6]) < F('1.01831')

gain = (2*lo(1-1/(16*p*p)) + 1/(2*p*(1-p))) / t1
base = -t1*lo(1-p)+hi(F('1.01831'))/5
slope = 4*hi(ratio)-gain/5
assert gain > F('2.281') and base < F('.295652') and slope < F('.737')
assert t1*hi(F(2)) < F('.36463') and 2/t1 > F('3.801')
cross = (F('.36463')-F('.295652'))/(F('3.801')+F('.737'))
assert F('.295652') + F('.737')*cross < F('.30686')
assert t0*lo(2*q0) > F('.30976')
x = F(28, 100000)
assert x*(1+13*hi(F(2))) < F('.00281')
print('PASS: five-step bound < .30686, target > .30976, sparse cost < .00281')
