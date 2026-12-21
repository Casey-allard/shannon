#!/usr/bin/env python3
"""Phase 11 (c7-e-w3): Gibbs-coupling binary-entropy target margins.

Target: M(p)=sum_x p_x h_bin(p_x/m_n) - n Lambda_n ln(1/s) >= c n (c>0),
h_bin(t)=-t ln t-(1-t)ln(1-t).  Since H(Y|X)>=sum p h_bin(r_x) and
H-L_n=H(Y|X)-n Lambda ln(1/s), this implies H-L_n>=c n.

Also test lower bound h_bin(t)>=4 ln2 t(1-t), giving
M_quad=4ln2*(q_x - sum_x p_x^3/m^2) - n Lambda ln(1/s).
And h_1(t)=-t ln t (which fails at H as expected).
Outputs outputs/01_gibbs_entropy_margins.json.
"""
import ast
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
sys.path.insert(0, str(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/scripts"))
from entropy_lib import tensor_W

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
LOW = CAMPAIGN.parents[0] / "2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"
FOUR_LN2 = 4.0 * math.log(2.0)


def hbin(t):
    t = float(t)
    if t <= 0.0 or t >= 1.0:
        return 0.0
    return -t * math.log(t) - (1.0 - t) * math.log(1.0 - t)


def h1(t):
    t = float(t)
    return -t * math.log(t) if t > 0 else 0.0


# build points
su = 0.6
den = 5.0 - su - su * su
a = 1.0 / den; b = (1.0 - su) / den; c = (1.0 + su - su * su) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]

su1 = U1
den1 = 5.0 - su1 - su1 * su1
a1 = 1.0 / den1; b1 = (1.0 - su1) / den1; c1 = (1.0 + su1 - su1 * su1) / den1
p1u = np.zeros(7); p1u[[0, 1, 2, 3, 5]] = [a1, b1, b1, a1, c1]
with open(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
p2 = np.array([r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]["p"], dtype=float); p2 /= p2.sum()
p2_6 = np.array([r for r in n2rows if abs(r["s"] - 0.6) < 1e-12][0]["p"], dtype=float); p2_6 /= p2_6.sum()
Hidx = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
                 if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
pH = np.zeros(343); pH[Hidx] = 1.0 / 49.0
tree = ast.parse(LOW.read_text())
vals = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id in ("S62", "S65", "S87", "N87"):
            vals[node.targets[0].id] = ast.literal_eval(node.value)
pstar = np.zeros(343)
for i, ni in zip(vals["S87"], vals["N87"]):
    pstar[i] = ni / 623985576.0
W3 = tensor_W(0.6, 3)


def support_point(supp):
    k = len(supp)
    WS = W3[np.ix_(supp, supp)]
    sol = np.linalg.solve(np.block([[WS, -np.ones((k, 1))], [np.ones((1, k)), np.zeros((1, 1))]]),
                          np.r_[np.zeros(k), 1.0])
    p = np.zeros(343); p[supp] = sol[:k]
    return p


pS62 = support_point(vals["S62"])
pS65 = support_point(vals["S65"])
p3 = np.kron(p1u, p2); p3 /= p3.sum()
pH4 = np.kron(p1u, pH); pH4 /= pH4.sum()
p22 = np.kron(p2, p2); p22 /= p22.sum()

cases = [
    ("p1_n1_u1", p1u, U1, 1), ("p1_n1_s.6", p1, 0.6, 1),
    ("p2_n2_u1", p2, U1, 2), ("p2_n2_s.6", p2_6, 0.6, 2),
    ("p3_p1xp2_u1", p3, U1, 3), ("H_n3_u1", pH, U1, 3), ("H_n3_s.6", pH, 0.6, 3),
    ("S62_n3_s.6", pS62, 0.6, 3), ("S65_n3_s.6", pS65, 0.6, 3),
    ("pstar_n3_s.6", pstar, 0.6, 3),
    ("n4_p2xp2_u1", p22, U1, 4), ("n4_p1xH_u1", pH4, U1, 4),
]

rows = []
for nm, p, s, n in cases:
    W = tensor_W(s, n)
    m = float(p @ (W @ p))
    r = p / m
    Hb = float(np.sum(p * np.array([hbin(x) for x in r])))
    H1 = float(np.sum(p * np.array([h1(x) for x in r])))
    target = n * 0.0  # placeholder
    # Lambda from E_q[a]
    # use phase0 helper features for Lambda,Iq,H,m
    from entropy_lib import features
    f = features(p, s, n)
    Lam = f["Lambda"]
    target = n * Lam * math.log(1.0 / s)
    qx = float(np.sum(p * p) / m)
    C3 = float(np.sum(p * r * r))  # equals sum p_x^3/m^2
    Qub = FOUR_LN2 * (qx - C3)
    M = Hb - target
    rows.append(dict(name=nm, n=n, s=s, m=m, Lambda=Lam, qx=qx,
                     Hb=Hb, H1=H1, target=n * Lam * math.log(1.0 / s),
                     M=Hb - target, c=M / n,
                     H=float(f["H"]), L=-math.log(m), Delta=f["Delta"],
                     slack_HYX_minus_Hb=(n * f["Delta"] + target - Hb),
                     h1_minus_target=H1 - target,
                     quad_bound=Qub, M_quad=Qub - target, c_quad=(Qub - target) / n,
                     quad_ok=bool(Qub <= Hb + 1e-12)))

# uniform stationary points
for s in [U1, 0.56, 0.58, 0.6]:
    for n in [1, 2, 3, 4]:
        w = 1.0 + 2.0 * s
        m = w ** n / 7.0 ** n
        rval = (1.0 / 7.0 ** n) / m
        Lam = 2.0 * s / w
        target = n * Lam * math.log(1.0 / s)
        Hb = hbin(rval)
        H1 = h1(rval)
        qx = (1.0 / w) ** n
        C3 = rval ** 2
        Qub = FOUR_LN2 * (qx - C3)
        M = Hb - target
        rows.append(dict(name=f"uniform_n{n}_s{s:.4f}", n=n, s=s, m=m, Lambda=Lam, qx=qx,
                         Hb=Hb, H1=H1, target=target, M=M, c=M / n,
                         H=n * math.log(7.0), L=-math.log(m), Delta=math.log(w),
                         slack_HYX_minus_Hb=n * math.log(w) + target - Hb,
                         h1_minus_target=H1 - target,
                         quad_bound=Qub, M_quad=Qub - target, c_quad=(Qub - target) / n,
                         quad_ok=bool(Qub <= Hb + 1e-12)))

# H x H n=6 analytic: p uniform on 2401, r=rH^2 constant
rH = (1.0 / 49.0) / (TH ** -3)
rHH = rH * rH
n = 6; s = U1
m = TH ** -6
Lam = (1.0 / 49.0)  # placeholder replaced: Lambda_H
LamH = 0.25474932103706677
target = n * LamH * math.log(1.0 / s)
Hb = hbin(rHH); H1 = h1(rHH); qx = rHH; C3 = rHH ** 2
Qub = FOUR_LN2 * (qx - C3); M = Hb - target
rows.append(dict(name="n6_HxH_u1", n=n, s=s, m=m, Lambda=LamH, qx=qx, Hb=Hb, H1=H1,
                 target=target, M=M, c=M / n, H=math.log(2401.0), L=-math.log(m),
                 Delta=(math.log(2401.0) + math.log(m)) / n,
                 slack_HYX_minus_Hb=((math.log(2401.0) + math.log(m))) + target - Hb,
                 h1_minus_target=H1 - target,
                 quad_bound=Qub, M_quad=Qub - target, c_quad=(Qub - target) / n,
                 quad_ok=bool(Qub <= Hb + 1e-12)))

window = [r for r in rows if "outside" not in r["name"]]
summary = dict(
    min_M=min(r["M"] for r in window),
    min_c=min(r["c"] for r in window),
    pt_min_M=min(window, key=lambda r: r["M"])["name"],
    min_M_quad=min(r["M_quad"] for r in window),
    min_c_quad=min(r["c_quad"] for r in window),
    pt_min_quad=min(window, key=lambda r: r["M_quad"])["name"],
    min_h1_minus_target=min(r["h1_minus_target"] for r in window),
    pt_min_h1=min(window, key=lambda r: r["h1_minus_target"])["name"],
    all_quad_lower=all(r["quad_ok"] for r in window),
    all_target_positive=all(r["M"] > 0 for r in window),
    rows=rows,
)
with open(OUT / "01_gibbs_entropy_margins.json", "w") as f:
    json.dump(summary, f, indent=1)

print("min M", summary["min_M"], "at", summary["pt_min_M"], "min c", summary["min_c"])
print("min M_quad", summary["min_M_quad"], "at", summary["pt_min_quad"], "min c_quad", summary["min_c_quad"], "all h>=quad", summary["all_quad_lower"])
print("min h1-target", summary["min_h1_minus_target"], "at", summary["pt_min_h1"])
print("name                    n s      Hb        target    M         c        M_quad     c_quad    quadOK h1-target")
for r in rows:
    print("%-23s %d %.3f %.7f %.7f %+.7f %+.7f %+.7f %+.7f %-5s %+.7f" % (
        r["name"], r["n"], r["s"], r["Hb"], r["target"], r["M"], r["c"],
        r["M_quad"], r["c_quad"], r["quad_ok"], r["h1_minus_target"]))
