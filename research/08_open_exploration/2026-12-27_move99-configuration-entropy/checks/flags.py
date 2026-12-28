"""G19 gaps, clique kernels, and rational one-site exponent bounds."""
from itertools import combinations
from math import cos, pi, log, sqrt
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError('Run without -O')

u = 1/(2*cos(pi/7))
p = (1+2*u)/7
T, s = 1/p, 1/p-1
r = 1/u-1
activation = [1, 1-r, r*r, r*r, 1-r, 1]


def close(x, y):
    assert abs(x-y) < 1.e-11, (x, y)


def gap(masses):
    code = [tuple(map(int, x)) for x in '10 60 31 46 52 23 54 25'.split()]
    for x, y in combinations(code, 2):
        assert any(2 <= (a-b) % 7 <= 5 for a, b in zip(x, y))
    def report(a):
        return 1 if a == 0 else u if a in (1, 6) else 0
    out = [0.]*4
    for m, (a, b) in zip(masses, code):
        for i in range(4):
            out[i] += m*(report(a) if i & 2 else 1-report(a))*(
                report(b) if i & 1 else 1-report(b))
    close(sum(out), 1)
    ref = [(1-p)**2, p*(1-p), p*(1-p), p*p]
    d = sum(x*log(x/y) for x, y in zip(out, ref) if x)
    return 2*log(T)+sum(x*log(x) for x in masses)-d, out


def labels():
    v = [[0.]*5 for _ in range(6)]
    for i in range(5):
        v[i][i] = sqrt(1-sum(x*x for x in v[i]))
        v[i+1][i] = u/v[i][i]
    close(v[5][4], 1)
    prob = [[1-a for a in activation], activation]
    for j in range(5):
        h = [sum(row[j]*w for row, w in zip(v, q))*sqrt(t)/sum(q)
             for q, t in zip(prob, [s, T])]
        assert min(h) > 0
        for i in range(6):
            close(sum(q[i]*v[i][j]*a*sqrt(t)
                      for q, a, t in zip(prob, h, [s, T])), v[i][j]**2)
        for q, a, t in zip(prob, h, [s, T]):
            close(sum(q[i]*v[i][j]*a*sqrt(t) for i in range(6))/sum(q), a*a)
    close((1-u)**2, 1-r)
    close((1-(1-u)**2)**2, r*r)
    close(2/sum(activation), p/u)


def one_site():
    # Upper cube roots on a rational grid.
    def root(x):
        lo, hi = 0, 100000000
        while lo+1 < hi:
            a = (lo+hi)//2
            if F(a, 10**6)**3 >= x:
                hi = a
            else:
                lo = a
        y = F(hi, 10**6)
        assert y**3 >= x
        return y
    a, b = F('.554958132'), F('.554958133')
    poly = lambda x: x**3-2*x*x-x+1
    assert poly(a) > 0 > poly(b)
    for n in (1, 2):
        q = 7/(1+2*b)-4+n
        assert q > 0
        assert n**4*(root((1-a)**7/q**4)+root(b**7))**3 < 1


if __name__ == '__main__':
    alpha, beta = p*p/u, p*(u-p)/u**2
    g, out = gap([1/8]*8)
    assert .07979034 < g < .07979035
    g, out = gap([alpha/2]*2+[beta/2]*2+[(1-alpha-beta)/4]*4)
    assert .09283837 < g < .09283838
    close(out[3], p*p)
    close(out[0], 1-p)
    labels()
    one_site()
    print('PASS: G19, clique and parity laws, one-site exponent 7/4')
