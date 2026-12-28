"""Exact rational checks for HEAT, BALANCE, PATH and PARTNERS."""
from fractions import Fraction as F
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Run without -O")


def cubic(q):
    return 8*q**3 - 4*q*q - 4*q + 1


ql, qh = F("0.9009688679"), F("0.9009688680")
assert cubic(ql) < 0 < cubic(qh)
ul, uh = 1/(2*qh), 1/(2*ql)
dl, dh = 4*ql-2, 4*qh-2
el, eh = 2*(1-qh), 2*(1-ql)
rl, rh = F("1.4142"), F("1.4143")
assert rl**2 < 2 < rh**2


def exp_upper(z):
    assert 0 <= z < 3
    return 1+z+z*z/(2*(1-z/3))


def log_lower(z):
    """Positive atanh series for log(z), z >= 1."""
    assert z >= 1
    w = (z-1)/(z+1)
    return 2*sum(w**j/j for j in range(1, 62, 2))


def log_upper(z):
    w = (z-1)/(z+1)
    return log_lower(z) + 2*w**63/(63*(1-w*w))


for subset in range(128):
    vertices = [i for i in range(7) if subset >> i & 1]
    gaps = [min(i-j, 7-i+j) for j, i in combinations(vertices, 2)]
    if 1 not in gaps:
        assert len(vertices) <= 3 and gaps.count(2) <= 2
for gap in range(4):
    distances = [min((gap+i-j) % 7, (j-gap-i) % 7)
                 for i, j in product(range(2), repeat=2)]
    assert (distances.count(0), distances.count(1)) == (
        (2, 2), (1, 2), (0, 1), (0, 0))[gap]

t, b, V = F(".02"), F(".003"), F(".4")
z = 2*(b+rh*t)
assert (dl-rh)*t-(exp_upper(z)-1-z) > F(7, 4000)
assert 1-(dh+2)*t-2*V > 0
assert 1/(4*(F(".5")+ql)) < F(".18")
assert 1-(dh+2)*F(".18")-F(".0016") > 0
assert t < ul/4 < uh/4 < F(".555")/4
assert eh*(F(".555")/4-t) < F(".024")
assert F(".024")**7 < b**4*V**3
assert (eh*(uh/4-t)+F(".0008"))**7 < b**4*V**3
assert eh*(F(".18")-t) < F(".032") and F(".032")**2 < b*V
assert F(".5")+qh*F(".555") < F("1.000055")
assert (1+uh)/2+rh*uh/4 < F(".974")
assert log_upper((1+2*uh)/2048/F(".0008"))+9*log_upper(F(2)) < F("6.5")
assert 2*uh < (1+2*ul)/4/F(".0008")
assert el/4 > F(".049") and dh*uh/4 < F(".223")
print("PASS: seven-point supports, HEAT transfers, exact path and fair-mask bounds")

t, v = F(".2269"), F(".106")
assert t*(1+4*qh**2-2*qh) < ul
a, A = 1-dh*t, 1-dl*t
c, C = ul-eh*t, uh-el*t
av, Av = 1-dh*v, 1-dl*v
cv, Cv = ul-eh*v, uh-el*v
x = F(".09")
assert a > 2*(x+t) and a+rl*t > 2*(x+rh*t)
assert c/x > 2*uh
assert log_lower(1/(A+rh*t))-F(".012")*log_upper(C/x) > F(".023")
assert A/av < c/Cv and C/cv < 1
assert F(".97")*log_lower(cv/C)-F(".03")*log_upper(t/v) > F(".021")
assert max(A*A/av, C*C/cv, t*t/v) < F(".4875")
assert F("1.975")*F(".4875")*exp_upper(F(".036")) < 1
assert log_upper(7/(1+2*ul)/F("3.25884")) < F(".018")
assert F(".080") < el*t/uh < eh*t/ul < dl*t < dh*t < F(".365")
target = log_upper(F("2.093"))
assert a*log_lower(1/A)+dl*t*log_lower(1/t) > target
assert (c*log_lower(1/C)+el*t*log_lower(1/t))/uh > target
print("PASS: PSD interval, tail exponents and 1.975 / 2.093 partner thresholds")

# G11's cardinality counterexample with rational lower coefficients.
def log_bounds(z):
    scale = 0
    while z < 1:
        z *= 2
        scale -= 1
    while z >= 2:
        z /= 2
        scale += 1
    offsets = [scale*f(F(2)) for f in (log_lower, log_upper)]
    return log_lower(z)+min(offsets), log_upper(z)+max(offsets)


s = F(".554958")
assert s < ul and 1+2*ul > 2*exp_upper(F(".05"))
weights = [1000, 595, 180, 22, 22, 180, 595]
image = [(1+s)*x/2+s*(weights[i-1]+weights[(i+1) % 7])/4
         for i, x in enumerate(weights)]
mass = [x*y for x, y in zip(weights, image, strict=True)]
prob = [m/sum(mass) for m in mass]
assert sum(p*log_bounds(1/p)[1] for p in prob) < log_lower(F("3.233"))
assert sum(p*log_bounds(y/x)[0] for p, y, x in zip(
    prob, image, weights, strict=True)) > log_upper(F("1.0012"))
print("PASS: G11 type cardinality and energy counterexample, B68 growth")
