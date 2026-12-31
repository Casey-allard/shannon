"""Rational lower bound for the heptagon and independent pentagon check."""
from fractions import Fraction as F
from math import log, sqrt


def bounds(x):
    # atanh series for log x
    z = (x-1)/(x+1)
    v = 2 * sum(z**i/i for i in range(1, 41, 2))
    err = 2 * abs(z)**41/(41*(1-z*z))
    return v-err, v+err


def check7():
    # cos(pi/7) is the largest root of 8x^3-4x^2-4x+1.
    lo, hi = F(9009688679, 10**10), F(9009688680, 10**10)
    def poly(x):
        return 8*x**3-4*x*x-4*x+1
    assert poly(lo) < 0 < poly(hi)
    # Larger a weakens both the conditional and size constraints.
    a = 1/(1+7/(2*(1+hi)))
    s = (F(1, 2)-a)/(1-a)
    b = (F(1, 2)-a*s)/(1-s)
    def upper_entropy(p):
        return -p*bounds(p)[0]-(1-p)*bounds(1-p)[0]
    lower = bounds(F(2))[0]-s*upper_entropy(a)-(1-s)*upper_entropy(b)
    assert lower > F(13130, 10**6)
    print("C7 lower", float(lower))


def check5():
    t = sqrt(5)
    u = (t-1)/2
    words = [(x, 2*x % 5) for x in range(5)]
    def row(x, mask):
        result = []
        for y in words:
            w = 1
            for i in range(2):
                w *= ((1, u, 0, 0, u)[(x[i]-y[i]) % 5]
                      if mask & (1 << i) else 1/t)
            result.append(w)
        assert abs(sum(result)-1) < 1e-12
        return result
    info = 0
    for mask in range(4):
        for j in range(5):
            for k in range(5):
                mass = sum(row(x, mask)[j]*row(x, 3-mask)[k] for x in words)/5
                assert abs(mass-1/25) < 1e-12
    for x in words:
        joint = [[sum(row(x, m)[j]*row(x, 3-m)[k] for m in range(4))/4
                  for k in range(5)] for j in range(5)]
        p = list(map(sum, joint))
        info += sum(v*log(v/(p[j]*p[k])) for j, r in enumerate(joint)
                    for k, v in enumerate(r) if v)/10
    a = 1/(1+t*u)
    s = (0.5-a)/(1-a)
    b = (0.5-s*a)/(1-s)
    def h(x):
        return -x*log(x)-(1-x)*log(1-x)
    lower = log(2)-s*h(a)-(1-s)*h(b)
    assert info > lower > 0
    print("C5 lower and actual per site", lower, info)


if __name__ == "__main__":
    check7()
    check5()
