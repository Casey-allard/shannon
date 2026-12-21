#!/usr/bin/env python3
"""Conditional corollary: IF TRMI(beta=1/8) holds on [u1,3/5] for all n, THEN Theta(C7) < vartheta.
This is a conditional statement, not a Theta(C7) bound."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import U1, THETA, OUT
from scipy.optimize import brentq
from scipy.integrate import quad

def h2(x):
    if x <= 0 or x >= 1: return 0.0
    return -x * math.log(x) - (1 - x) * math.log(1 - x)

def F(s, x):
    return h2(x) + x * math.log(2 * s)

beta = 0.125
L0 = math.log(THETA * U1)
c = beta * L0
s1, s2 = U1, 0.6
def Finv(s, c):
    # F(s,x) increasing on [0, 2s/(1+2s)] (the physical range of Lambda)
    hi = 2 * s / (1 + 2 * s)
    return brentq(lambda x: F(s, x) - c, 1e-15, hi, xtol=1e-15, rtol=1e-15)
xs = Finv(s2, c)
integral, err = quad(lambda s: Finv(s, c) / s, s1, s2, epsabs=1e-13, epsrel=1e-13)
bound_integral = THETA * math.exp(-integral)
bound_const = THETA * math.exp(-xs * math.log(s2 / s1))
out = dict(beta=beta, L0_ln_theta_u1=L0, c=beta * L0,
           F_inv_at_s2=xs, F_s2=xs, integral_F_inv_ds_over_s=integral, quad_error=err,
           log_s2_over_s1=math.log(s2 / s1),
           conditional_Theta_bound_integral=bound_integral,
           conditional_Theta_bound_constant_floor=bound_const,
           vartheta=THETA, note=('CONDITIONAL on TRMI(1/8) for all n and all s in [u1,3/5]: '
               'Delta_n(s)>=c => Lambda_n(s)>=F_s^{-1}(c) => R30-1 gives Theta<=bound. '
               'This is NOT a proved bound.'))
OUT.mkdir(parents=True, exist_ok=True)
(OUT / 'conditional_bound.json').write_text(json.dumps(out, indent=1) + '\n')
print(json.dumps(out, indent=2))
