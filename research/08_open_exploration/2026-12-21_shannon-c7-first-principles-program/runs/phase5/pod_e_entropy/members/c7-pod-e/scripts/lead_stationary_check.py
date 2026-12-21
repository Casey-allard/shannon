"""Lead check: stationary class W_s^{otimes n} p = m 1 classification and TRMI.

For s in (u1,1], W_s is invertible, so the unique stationary point is
p = uniform, m = (1+2s)^n / 7^n.  At s=u1, W=theta^{-1}J+R gives stationary
points = ker R_n cap Delta = Argmin_n(u1).
Computes uniform-stationary TRMI/RENYI ratios and eigenvalue checks (lab/exact
arithmetic as marked).  Pinned python -B -W error; writes only this member dir.
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs", "lead_stationary_check.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)

u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta = 7.0 / (1.0 + 2.0 * u1)
log7 = math.log(7.0)


def eigs(s):
    return [1.0 + 2.0 * s * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]


out = {
    "u1": u1,
    "theta": theta,
    "eigenvalues_at_u1": eigs(u1),
    "eigenvalues_at_0.6": eigs(0.6),
    "uniform_stationary": {},
}

# n=1 distribution q_1(x,y)=W_1(x,y)/(7(1+2s)); Delta=log(1+2s);
# I_q/n = I_1 = log7 - log(1+2s) + (2s/(1+2s)) log s  (derived in brief)
for s in (u1, 0.56, 0.57, 0.58, 0.59, 0.6, 0.7, 0.8, 0.9, 1.0):
    Delta = math.log(1.0 + 2.0 * s)
    I1 = log7 - math.log(1.0 + 2.0 * s) + (2.0 * s / (1.0 + 2.0 * s)) * math.log(s)
    row = {
        "s": s,
        "Delta": Delta,
        "I_over_n": I1,
        "I_over_n_upper_log7": log7,
        "TRMI_ratio_Delta_over_Iover_n": Delta / I1 if I1 > 0 else None,
        "TRMI_margin_8Delta_minus_Iover_n": 8.0 * Delta - I1,
        "RENYI32_D_over_n": None,
    }
    # D_3/2 at uniform: q is product q_1; compute D_3/2(q_1||uniform^2)
    # p_x=1/7; q_1(x,y)=W_1(x,y)/(7(1+2s)).
    # D_alpha(q_1||p tensor p) = 1/(alpha-1) log sum q_1^alpha/(p_xp_y)^{alpha-1}
    alpha = 1.5
    # sum over 7 diagonal and 14 adjacent ordered pairs
    sum_term = 0.0
    for x in range(7):
        for y in range(7):
            if x == y:
                w = 1.0
            elif min((x - y) % 7, (y - x) % 7) == 1:
                w = s
            else:
                continue
            q = w / (7.0 * (1.0 + 2.0 * s))
            sum_term += (q ** alpha) / ((1.0 / 49.0) ** (alpha - 1.0))
    D32 = math.log(sum_term) / (alpha - 1.0)
    row["RENYI32_D_over_n"] = D32
    row["RENYI32_margin_8Delta_minus_D"] = 8.0 * Delta - D32
    row["RENYI32_ratio_8Delta_over_D"] = 8.0 * Delta / D32 if D32 > 0 else None
    out["uniform_stationary"][f"s={s:.6f}"] = row

# n dependence: uniform stationary Delta_n=log(1+2s) independent of n; I_q/n=I1;
# D_{3/2}/n=D32; so ratios independent of n. List n=1..4 at s=.6 to show.
out["uniform_n_independence_s0.6"] = {}
for n in (1, 2, 3, 4):
    out["uniform_n_independence_s0.6"][str(n)] = {
        "Delta_n": math.log(2.2),
        "I_q_over_n": log7 - math.log(2.2) + (1.2 / 2.2) * math.log(0.6),
    }

# s=u1 face: known exact/global candidates from phase0/1 data (read-only)
phase1 = os.path.join(HERE, "..", "..", "..", "..", "phase1", "pod_e_entropy", "members", "c7-e-w5", "outputs", "ptc_report.json")
out["u1_face_note"] = (
    "At s=u1 stationary points = Argmin_n(u1) = ker(R_n) cap Delta. "
    "Known exact/global candidates: n=1 all cyclic shifts of p1 (H=1.527637785); "
    "n=2 p2 (H=2.846534263) and products; n=3 p1 tensor p2 (H=4.374172048); "
    "TRMI ratios at u1 are ~0.3093796 (n=1, n=2 product) and ~0.26 at n=3; "
    "n=1 Branch-A interval TRMI min .30937956 at u1; proof all-n at u1 remains open."
)

with open(OUT, "w") as h:
    json.dump(out, h, indent=2)
print(json.dumps({k: out[k] for k in ("eigenvalues_at_u1", "eigenvalues_at_0.6")}, indent=2))
for s_key in ("s=0.554958", "s=0.600000", "s=1.000000"):
    r = out["uniform_stationary"][s_key]
    print(s_key, "Delta", r["Delta"], "I/n", r["I_over_n"], "TRMI ratio", r["TRMI_ratio_Delta_over_Iover_n"],
          "8Delta-I", r["TRMI_margin_8Delta_minus_Iover_n"], "RENYI ratio", r["RENYI32_ratio_8Delta_over_D"])
