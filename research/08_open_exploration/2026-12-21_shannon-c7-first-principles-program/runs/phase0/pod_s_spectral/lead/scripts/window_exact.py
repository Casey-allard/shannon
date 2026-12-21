"""Exact/high-precision W32.3 window arithmetic for Pod S.

theta(C7) is the largest root of p(t)=t^3+7t^2-49t+49 (verified by sign +
derivative bracketing on rationals). theta(C7bar)=7/theta(C7).
Writes outputs/window_exact.json.
"""
from decimal import Decimal, getcontext
from fractions import Fraction
import json, math

getcontext().prec = 80

def p(t):
    return t*t*t + 7*t*t - 49*t + 49

def dp(t):
    return 3*t*t + 14*t - 49

def newton(t0, iters=40):
    t = t0
    for _ in range(iters):
        t = t - p(t)/dp(t)
    return t

# high precision root from double seed
theta = newton(Decimal('3.3176672073940954'))
pbar = Decimal(7)/theta

# exact rational brackets verified by polynomial signs (p increasing near root)
def bracket(lo, hi):
    lo = Decimal(lo); hi = Decimal(hi)
    assert p(lo) < 0 < p(hi), (float(p(lo)), float(p(hi)))
    assert dp(lo) > 0 and dp(hi) > 0
    return [str(lo), str(hi)]

brackets = {
    'theta_lo': bracket('3.3176672073940953', '3.3176672073940955'),
    'theta_hi': bracket('3.31766720739409530', '3.31766720739409540'),
}

# window at sample x values: y in (7/x, min(c, 7/3)]; G1-tight c=sqrt5
sqrt5 = Decimal(5).sqrt()
samples = []
for xs in ['3.2588407547461085', '3.260', '3.265544', '3.27', '3.28', '3.30', '3.31']:
    x = Decimal(xs)
    ymin = Decimal(7)/x
    ymax = sqrt5
    samples.append({'x': xs, 'y_min_7overx': str(+ymin), 'y_max_sqrt5': str(+ymax),
                    'nonempty': ymin < ymax})

# cubic checks at theta and product identity
out = {
    'theta_C7_root_cubic': str(+theta),
    'theta_C7_cubic_residual': str(+p(theta)),
    'theta_C7_matches_closed_form': str(+theta - Decimal(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))),
    'theta_C7bar_7_over_theta': str(+pbar),
    'product_theta_theta_bar': str(+(theta*pbar)),
    'sqrt5': str(+sqrt5),
    'window_upper_equals_sqrt5_note': 'for a G1-tight spectral point c=sqrt5; general upper end min(c,7/3)',
    'window_min_lower_end_theta_complement': str(+pbar),
    'sqrt5_gt_theta_complement': bool(sqrt5 > pbar),
    'brackets': {k: [str(Decimal(v[0])), str(Decimal(v[1]))] for k, v in brackets.items()},
    'samples': samples,
}
json.dump(out, open('window_exact.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
