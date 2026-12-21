#!/usr/bin/env python3
"""Independent recomputation of the CONDITIONAL Theta bounds from TRMI(1/8) and
EOH(9/20,1/2), using only the definitions and scipy/brentq+quad. No pod code."""
import json, math
from scipy.optimize import brentq
from scipy.integrate import quad

THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
U1 = 1.0 / (2 * math.cos(math.pi / 7))

def h2(x):
    if x <= 0 or x >= 1:
        return 0.0
    return -x * math.log(x) - (1 - x) * math.log(1 - x)

def F(s, x):
    return h2(x) + x * math.log(2 * s)

out = {"theta": THETA, "u1": U1}
# ---- TRMI(1/8): I_q/n >= L0:=ln(theta*u1) (phase0 w1 proved lower bound), so Delta>=c:=beta*L0
L0 = math.log(THETA * U1)
beta = 0.125
c = beta * L0
s1, s2 = U1, 0.6
def Finv(s, c):
    hi = 2 * s / (1 + 2 * s)
    return brentq(lambda x: F(s, x) - c, 1e-15, hi, xtol=1e-15, rtol=1e-15)
xs = Finv(s2, c)
integral, err = quad(lambda s: Finv(s, c) / s, s1, s2, epsabs=1e-13, epsrel=1e-13)
out["TRMI"] = {
    "L0_ln_theta_u1": L0, "beta": beta, "c": c,
    "Finv_at_s2": xs,
    "integral": integral, "quad_err": err,
    "conditional_Theta_bound": THETA * math.exp(-integral),
    "constant_floor_bound": THETA * math.exp(-xs * math.log(s2 / s1)),
    "note": "CONDITIONAL on all-n TRMI(1/8) on [u1,3/5]; NOT a proof.",
}
# ---- EOH(9/20,1/2): Delta>=c*sqrt(Lambda), Delta<=F_s(Lambda) => F_s(x)>=c*sqrt(x); smallest x0
cE = 0.45
a, b = 14 / 25, 3 / 5
def x0(s):
    # largest root below physical max where F(s,x)=c*sqrt(x); F(s,x)/sqrt(x) -> 0 at 0+,
    # increases then...; the inequality F>=c sqrt(x) holds for x>=x0 (above the smaller crossing).
    hi = 2 * s / (1 + 2 * s)
    # find roots on (0,hi]
    grid = [hi * i / 2000 for i in range(1, 2001)]
    vals = [F(s, x) - cE * math.sqrt(x) for x in grid]
    roots = []
    for i in range(len(grid) - 1):
        if vals[i] == 0:
            roots.append(grid[i])
        elif vals[i] * vals[i + 1] < 0:
            roots.append(brentq(lambda x: F(s, x) - cE * math.sqrt(x), grid[i], grid[i + 1],
                                xtol=1e-15, rtol=1e-15))
    above = [r for r in roots if F(s, min(hi, r * 1.0001 + 1e-12)) >= cE * math.sqrt(min(hi, r * 1.0001 + 1e-12))]
    # choose the largest root where it becomes positive
    if not roots:
        return 0.0
    r = max(roots)
    # verify positive just above r
    xx = min(hi, r + 1e-9)
    assert F(s, xx) - cE * math.sqrt(xx) >= -1e-12, (s, r)
    return r
xs_eoh = [x0(0.56 + k * (0.6 - 0.56) / 20) for k in range(21)]
x0_min = min(xs_eoh)
integral_e, err_e = quad(lambda s: x0(s) / s, a, b, epsabs=1e-12, epsrel=1e-12, limit=200)
out["EOH"] = {
    "c": cE, "interval": [a, b], "x0_min_sampled": x0_min,
    "integral": integral_e, "quad_err": err_e,
    "conditional_Theta_bound": THETA * math.exp(-integral_e),
    "constant_floor": x0_min * math.log(b / a),
    "note": "CONDITIONAL on all-n EOH(9/20,1/2) on [14/25,3/5]; NOT a proof.",
}
print(json.dumps(out, indent=2))
