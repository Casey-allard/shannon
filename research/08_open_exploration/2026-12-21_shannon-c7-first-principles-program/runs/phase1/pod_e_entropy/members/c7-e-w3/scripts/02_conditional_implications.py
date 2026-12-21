#!/usr/bin/env python3
"""Phase 1 (c7-e-w3): finite-n / conditional implications of TRMI and EOH.

All conditional numbers below are implications of unproved all-n hypotheses
(TRMI(beta) or EOH(9/20,1/2)); they are NOT Theta(C7) bounds.

New elements relative to phase 0:
  * s-dependent all-n I_q lower bound I_q/n >= c_I(s) = -ln m_1(s) - ln(1/s)
    (from m_n <= m_1^n, Lambda<=1), stronger than the constant L0 for s>u1.
  * direct TRMI -> Lambda floor: F_s(x)+beta x ln(1/s) >= beta L1(s) with
    L1(s)=-ln m_1(s); smallest root x_beta(s) is a pointwise floor on Lambda_n.
  * s-dependent EOH integral (exact restatement of the conditional theorem).
"""
import json
import math
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH_LO = 3.2588407547461085
L0 = math.log(TH * U1)
S_MAX = 0.6
S_MIN_EOH = 14.0 / 25.0
S_A = (math.sqrt(5.0) - 1.0) / 2.0


def m1(s):
    if s <= S_A:
        return (1.0 + s - s * s) / (5.0 - s * s - s)
    return (1.0 + s) / (4.0 + 2.0 * s)


def L1(s):
    return -math.log(m1(s))


def cI(s):
    return L1(s) - math.log(1.0 / s)


def F(s, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return math.log(2.0 * s)
    return -x * math.log(x) - (1.0 - x) * math.log(1.0 - x) + x * math.log(2.0 * s)


def Fprime(s, x):
    # derivative of F_s w.r.t. x
    return math.log((1.0 - x) / x) + math.log(2.0 * s)


def x_ent(s, beta):
    """Smallest x with F_s(x) = beta*cI(s)."""
    val = beta * cI(s)
    xmax = 2.0 * s / (1.0 + 2.0 * s)
    return brentq(lambda x: F(s, x) - val, 1e-14, xmax, xtol=1e-15, rtol=1e-15)


def G_trmi(s, x, beta):
    return F(s, x) + beta * x * math.log(1.0 / s)


def x_dir(s, beta, Lval=None):
    """Smallest x with F_s(x)+beta*x*ln(1/s) = beta*Lval; Lval defaults L1(s)."""
    Lv = L1(s) if Lval is None else Lval
    xmax = 2.0 * s / (1.0 + 2.0 * s)
    return brentq(lambda x: G_trmi(s, x, beta) - beta * Lv, 1e-14, xmax, xtol=1e-15, rtol=1e-15)


def x_eoh(s, c=0.45):
    xmax = 2.0 * s / (1.0 + 2.0 * s)
    return brentq(lambda x: F(s, x) - c * math.sqrt(x), 1e-15, xmax * 0.999999, xtol=1e-15, rtol=1e-15)


grid = [U1, 0.56, 0.58, 0.59, 0.6]
pointwise = {}
for s in grid:
    row = dict(
        s=s, m1=m1(s), L1=L1(s), cI=cI(s),
        F_at_1=F(s, 1.0),
        Fprime_at_xmax_plus=Fprime(s, 2.0 * s / (1.0 + 2.0 * s)),
    )
    for beta in [1.0 / 8.0, 1.0 / 7.0]:
        xb = x_dir(s, beta)
        row[f"TRMI_beta_{beta:.6f}_x_ent_floor"] = x_ent(s, beta)
        row[f"TRMI_beta_{beta:.6f}_x_dir_floor"] = xb
        row[f"TRMI_beta_{beta:.6f}_Delta_floor_ent"] = beta * cI(s)
        # verify G_s(x) >= beta L1(s) for all x in [xb,1] on a dense grid (necessary to read xb as a floor)
        vals = [G_trmi(s, xb + (1.0 - xb) * t / 200.0, beta) - beta * L1(s) for t in range(0, 201)]
        row[f"TRMI_beta_{beta:.6f}_G_minus_rhs_min_on_[xb,1]"] = min(vals)
        row[f"TRMI_beta_{beta:.6f}_G_minus_rhs_at_1"] = G_trmi(s, 1.0, beta) - beta * L1(s)
    row["EOH_x0_floor"] = x_eoh(s)
    row["EOH_Delta_floor"] = 0.45 * math.sqrt(row["EOH_x0_floor"])
    pointwise[f"{s:.12f}"] = row

# integrate over the declared windows
def integrate(fun, a, b):
    val, err = quad(fun, a, b, epsabs=1e-13, epsrel=1e-13, limit=200)
    return val, err


cond = {}
for beta, name in [(1.0 / 8.0, "1/8"), (1.0 / 7.0, "1/7")]:
    I_ent, e1 = integrate(lambda s: x_ent(s, beta) / s, U1, S_MAX)
    I_dir, e2 = integrate(lambda s: x_dir(s, beta) / s, U1, S_MAX)
    cond[f"TRMI({name})"] = dict(
        beta=beta,
        entropy_floor_route=dict(
            integral_floor=I_ent, quad_err=e1,
            Theta_conditional=TH * math.exp(-I_ent),
        ),
        direct_Lambda_route=dict(
            integral_floor=I_dir, quad_err=e2,
            Theta_conditional=TH * math.exp(-I_dir),
        ),
    )

# reproduce phase-0 w1 constant-c floor route: c = beta*L0 independent of s
beta = 1.0 / 8.0
c0 = beta * L0
def x_const(s):
    xmax = 2.0 * s / (1.0 + 2.0 * s)
    return brentq(lambda x: F(s, x) - c0, 1e-14, xmax, xtol=1e-15, rtol=1e-15)
I_const, _ = integrate(lambda s: x_const(s) / s, U1, S_MAX)
cond["w1_constant_floor_check"] = dict(c=c0, integral=I_const, Theta=TH * math.exp(-I_const))

# EOH: exact s-dependent integral and the cruder constant floor used in phase 0
I_eoh, ee = integrate(lambda s: x_eoh(s) / s, S_MIN_EOH, S_MAX)
x0_min = x_eoh(S_MAX)
I_eoh_floor = x0_min * math.log(S_MAX / S_MIN_EOH)
cond["EOH(9/20,1/2)"] = dict(
    interval=[S_MIN_EOH, S_MAX],
    x0_min=x0_min,
    x0_at_14over25=x_eoh(S_MIN_EOH),
    integral_exact=I_eoh, quad_err=ee,
    Theta_exact=TH * math.exp(-I_eoh),
    integral_constant_floor=I_eoh_floor,
    Theta_constant_floor=TH * math.exp(-I_eoh_floor),
    note="conditional on EOH + non-crystallinity on the whole interval; exact s-dependent integral is stronger than phase0 constant floor",
)

# NOTE: the earlier idea that non-crystallinity is automatic on a top subinterval
# was retracted (inequality direction reversed; see 01_global_minimizer_lemmas.py).
# EOH therefore keeps its separate non-crystallinity clause on the whole interval.

# L_* at s=3/5 from feasible energies (upper bounds on m_k => lower bounds on L_k/k)
E_m1 = 31.0 / 101.0
E_m2 = 143104.0 / 1534511.0
E_m3 = 2218112.0 / 77998197.0
Lvals = {
    "k=1": -math.log(E_m1),
    "k=2_over_2": -math.log(E_m2) / 2.0,
    "k=3_over_3": -math.log(E_m3) / 3.0,
}
Lbest = max(Lvals.values())
beta = 1.0 / 8.0
cond["pointwise_s=3over5"] = dict(
    L1=-math.log(E_m1), L2_over_2=-math.log(E_m2) / 2.0, L3_over_3=-math.log(E_m3) / 3.0,
    Lbest_feasible_rate=Lbest,
    x_dir_floor_using_Lbest=x_dir(S_MAX, beta, Lbest),
    x_dir_floor_using_L1=x_dir(S_MAX, beta),
    note="asymptotic (n->infinity) rate L_* from feasible candidate energies at s=3/5; using k=3 raises the TRMI Lambda floor slightly. Only k=1 is used in the integrated all-n bound.",
)

out = dict(constants=dict(u1=U1, vartheta=TH, theta_lo=TH_LO, L0=L0), pointwise=pointwise, conditional=cond)
with open(OUT / "02_conditional_implications.json", "w") as f:
    json.dump(out, f, indent=1)

print("pointwise s=3/5 (beta=1/8): cI=%.6f Beta*cI=%.6f x_ent=%.6f x_dir=%.6f EOH_x0=%.7f" % (
    cI(S_MAX), cI(S_MAX) / 8.0, x_ent(S_MAX, 1.0 / 8.0), x_dir(S_MAX, 1.0 / 8.0), x_eoh(S_MAX)))
print("TRMI(1/8): integral ent=%.12f Theta=%.10f ; integral dir=%.12f Theta=%.10f" % (
    cond["TRMI(1/8)"]["entropy_floor_route"]["integral_floor"], cond["TRMI(1/8)"]["entropy_floor_route"]["Theta_conditional"],
    cond["TRMI(1/8)"]["direct_Lambda_route"]["integral_floor"], cond["TRMI(1/8)"]["direct_Lambda_route"]["Theta_conditional"]))
print("TRMI(1/7) direct Theta=%.10f" % cond["TRMI(1/7)"]["direct_Lambda_route"]["Theta_conditional"])
print("w1 constant-floor check Theta=%.10f" % cond["w1_constant_floor_check"]["Theta"])
print("EOH exact-integral Theta=%.10f (constant floor %.10f)" % (cond["EOH(9/20,1/2)"]["Theta_exact"], cond["EOH(9/20,1/2)"]["Theta_constant_floor"]))
print("pointwise extra:", cond["pointwise_s=3over5"])
