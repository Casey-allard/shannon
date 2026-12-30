"""Rational checks for field comparisons and the adaptive counterexample."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("enable assertions")

r = run_path(str(Path(__file__).with_name("deepest_hole.py")))
lo, hi, log = (r[k] for k in ("lo", "hi", "log_bounds"))
a = F(1, 20)
assert (a*log(a*7/5)[1]+(1-a)*log((1-a)*7/2)[1] < log(F(3))[0])
assert hi**100 < 6**67
c = lo/(7-lo)
assert F(9, 10) < c < 1
assert 7*4*c*(1-c) < lo
u, v = F(2236, 1000), F(2237, 1000)
assert u*u < 5 < v*v
assert (v-1)/2 < 2*u/5
print("Opposite-shift comparisons and 5% versus 33% separation verified")
assert hi**4 < 6**3
a = F(1, 100)
rho_hi = F(79262060, 10**10)
assert log(lo)[0]*(a-rho_hi)/(1-rho_hi) > F("0.0025")
D_upper = a*log(a*7/5)[1]+(1-a)*log((1-a)*7/2)[1]
assert log(lo)[0]-D_upper > F("0.011")
print("One-percent exception exponent thresholds verified")
v = F("0.016")
t = (a-v*rho_hi)/(1-v)
assert a < t < F(5, 7)
threshold = F("0.011659")
assert v*log(7/hi)[0] > threshold
D_t_upper = t*log(t*7/5)[1]+(1-t)*log((1-t)*7/2)[1]
assert (1-v)*(log(lo)[0]-D_t_upper) > threshold
D_lower = a*log(a*7/5)[0]+(1-a)*log((1-a)*7/2)[0]
assert log(hi)[1]-D_lower < F("0.011664")
print("Untouched prefix lower estimate and unrestricted upper estimate verified")
