"""Rational upper certificates for the sparse-set counting bound."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without -O")


def cubic(u):
    return 1-u-2*u**2+u**3


# u = (2 cos(pi/7))^-1 is the unique root in [1/2,1].
lo, hi = F(554958131, 10**9), F(554958133, 10**9)
assert cubic(lo) > 0 > cubic(hi)
theta_up = 7/(1+2*lo)
cos2_up = 1/(2*lo**2)-1


def logs(x):
    """Rational lower and upper bounds via twice the atanh series."""
    assert x >= 1
    t = (x-1)/(x+1)
    total, power, j = F(0), t, 1
    while True:
        total += 2*power/j
        j += 2
        power *= t*t
        error = 2*power/(j*(1-t*t))
        if error < F(1, 10**10):
            return total, total+error


def root_bound(power, degree, upward):
    # Enclose u^(power/degree) by decimal bisection, checking by powering.
    den = 10**10
    a, b = 0, den
    target = (hi if upward else lo)**power
    while b-a > 1:
        mid = (a+b)//2
        if F(mid, den)**degree <= target:
            a = mid
        else:
            b = mid
    return F(b if upward else a, den)


def bound(d, log_rate_lower, power, degree):
    low = root_bound(power, degree, False)
    high = root_bound(power, degree, True)
    C_up = F(7, 5)*logs(F(6))[1]
    gam = 2*low*(1-cos2_up)/(1+2*low)/C_up
    p = F(power, degree)
    # First reduce the rate to a lower bound (slope -(p-gamma)/(1-gamma)).
    # Then gamma can be rounded down when the intercept is below log 7-a.
    raw = p*(logs(theta_up)[1]-log_rate_lower)+logs(1+2*high)[1]
    gap = logs(F(7))[0]-log_rate_lower
    assert 0 < gam < 1 <= p and raw < gap
    return d*(raw-gam*gap)/(1-gam)


base = bound(1, logs(F(325884, 100000))[0], 55, 8)
assert base < F(15422, 100000)
log2 = logs(F(2))[0]
assert 1-2*F(15422, 100000)/log2 > F(555, 1000)
assert 1-4*F(15422, 100000)/log2 > F(11, 100)
# log(q) = m log(2) + log(q/2^m) for rapid convergence.
for d, q, p, limit in [(3, 33, 6, 77), (5, 367, 7, 79)]:
    m = q.bit_length()-1
    value = bound(d, (m*log2+logs(F(q, 2**m))[0])/d, p, 1)
    assert value < F(limit, 100)
    print("PASS: %d-word mask alphabet endpoint below %d/100" % (q, limit))
print("PASS: 0.15422 entropy bound and 55.5%, 11% contact thresholds")

# Private cells for tau=10^-4 and deletion fraction <=10^-6.
assert logs(1/hi)[0] > F(588, 1000)
assert logs(F(10))[1] < F(231, 100)
assert F(69, 100) < log2 and logs(F(2))[1] < F(694, 1000)
assert 1+(8*F(231, 100)+F(694, 1000))/F(588, 1000) < 34
assert 1+6*F(231, 100) < 15  # h(x) <= x(1+log(1/x))
assert 8*(34*F(15, 10**6)+F(9, 10**4))*60 < F(69, 100)
print("PASS: private cell surplus below m/60 on three untouched axes")
