#!/usr/bin/env python3
"""Phase 6 (c7-e-w3): exact hyperplane counterexample H (found by lead/w2/w5).

H = {x in F7^3 : x0 + 2x1 + 3x2 = 0 mod 7}, |H| = 49,
p = uniform 1/49 on H.

Facts verified here:
  * At s=u1, p in ker R_3 cap Delta, so p is a GLOBAL minimiser with m=vartheta^-3.
    H(p)=ln49=3.891820298, Delta=.0980115451, Lambda=.2547493210, q_x=.7452506790,
    I_q=3.1477486157, TRMI ratio nDelta/Iq=.09341109195 < 1/8,
    D_{3/2}=3.2740858587, RENYI(3/2) ratio .718453084 < 1, RENYI-LP margin -0.921809.
    Face floors Delta>=.1499077359, H>=(9/8)*3 ln vartheta=4.04750887,
    q_x<=vartheta^{-3/8}=.63780467 all fail.
  * For s in (u1,3/5], p is a first-order KKT point (on-support W_s^{ox3}p=m,
    off-support >=m) but NOT a global minimiser there (p1 x p2 face point has
    lower derivative slope).  At s=3/5 this is an EXACT RATIONAL KKT point:
    p=1/49 on H, m=179/6125; on-support Wp=179/6125 exactly, off-support
    Wp=192/6125>m.  TRMI ratio .11694495<1/8, RENYI(3/2) ratio .90317281<1,
    RENYI-LP margin -0.307963.  Thus boundary-KKT TRMI/RENYI/LP are refuted
    for s>u1 too; only the global-minimiser class on (u1,3/5] remains open.
Outputs outputs/03_h_counterexample.json.
"""
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
sys.path.insert(0, str(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/scripts"))
Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)


def mat(s):
    M = np.zeros((Q, Q))
    for i in range(Q):
        M[i, i] = 1.0
        M[i, (i + 1) % Q] = s
        M[i, (i - 1) % Q] = s
    return M


def Wt(s, n=3):
    W = np.array([[1.0]])
    for _ in range(n):
        W = np.kron(W, mat(s))
    return W


def a_matrix(n=3):
    A1 = mat(1.0) - np.eye(Q)
    A = np.zeros((Q ** n, Q ** n))
    for ax in range(n):
        term = np.array([[1.0]])
        for j in range(n):
            term = np.kron(term, A1 if j == ax else np.ones((Q, Q)))
        A += term
    return A


H = np.array([x0 * 49 + x1 * 7 + x2
              for x0 in range(7) for x1 in range(7) for x2 in range(7)
              if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
assert len(H) == 49
p = np.zeros(343)
p[H] = 1.0 / 49.0
A = a_matrix(3)

rows = []
for s in [U1, 0.56, 0.58, 0.6]:
    W = Wt(s)
    m = float(p @ (W @ p))
    Hent = math.log(49.0)
    L = -math.log(m)
    nd = Hent - L
    Delta = nd / 3.0
    Qq = (p[:, None] * p[None, :] * W) / m
    Lam = float(np.sum(Qq * A)) / 3.0
    qx = float((p @ p) / m)
    Iq = 3.0 * Lam * math.log(s) - math.log(m)
    W15 = Wt(s ** 1.5)
    E15 = float(p @ (W15 @ p))
    D15 = 2.0 * math.log(E15 / m ** 1.5)
    eta = 1.0 - qx
    mu = 3.0 * Lam / eta
    theta = min(1.0, max(0.0, (mu - 1.0) / 2.0))
    F = qx + eta * ((1.0 - theta) * math.sqrt(s) + theta * s ** 1.5)
    B = L + 2.0 * math.log(F)
    g = W @ p
    on = g[H]
    off = np.delete(g, H)
    rows.append(dict(s=s, m=m, H=Hent, L=L, nDelta=nd, Delta=Delta, Lambda=Lam, qx=qx,
                     Iq=Iq, TRMI_ratio=nd / Iq, D15=D15, RENYI15_ratio=8 * nd / D15,
                     F_n=F, B_LP=B, LP_margin=8 * nd - B,
                     on_support_range=float(on.max() - on.min()),
                     off_over_m_min=float(off.min() / m),
                     off_over_m_max=float(off.max() / m),
                     is_KKT=bool(on.max() - on.min() < 1e-12 and off.min() >= m - 1e-12)))

# exact rational at s=3/5
sF = Fraction(3, 5)
WF = [[Fraction(0)] * 7 for _ in range(7)]
for i in range(7):
    WF[i][i] = Fraction(1)
    WF[i][(i + 1) % 7] = sF
    WF[i][(i - 1) % 7] = sF
coords = np.array([(i // 49, (i // 7) % 7, i % 7) for i in H])
vals = []
for idx in range(343):
    x = (idx // 49, (idx // 7) % 7, idx % 7)
    sm = Fraction(0)
    for yc in coords:
        pr = Fraction(1)
        for d in range(3):
            pr *= WF[x[d]][int(yc[d])]
            if pr == 0:
                break
        sm += pr
    vals.append(sm / Fraction(49))
m0 = vals[int(H[0])]
on_set = set(int(i) for i in H)
exact = dict(s="3/5", m=str(m0), m_float=float(m0),
             on_support_all_equal=bool(all(vals[int(i)] == m0 for i in H)),
             off_support_all_ge_m=bool(all(vals[i] >= m0 for i in range(343) if i not in on_set)),
             distinct_off_values=[str(v) for v in sorted(set(vals[i] for i in range(343) if i not in on_set))],
             n_support=49)

# derivative at u1: H vs p1 x p2 face point (p1 x p2 has smaller slope)
su = U1
den = 5.0 - su - su * su
a = 1.0 / den; b = (1.0 - su) / den; c = (1.0 + su - su * su) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
with open(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
row = [r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]
p2 = np.array(row["p"], dtype=float); p2 /= p2.sum()
p3 = np.kron(p1, p2); p3 /= p3.sum()
eps = 1e-6


def slope(pp):
    return (float(pp @ (Wt(U1 + eps) @ pp)) - float(pp @ (Wt(U1) @ pp))) / eps


slopes = dict(H=slope(p), p1xp2=slope(p3))

out = dict(H_definition="H={x in F7^3: x0+2x1+3x2=0 mod7}, |H|=49, p=1/49 on H",
           H_indices=[int(x) for x in H], rows=rows, exact_rational_s3over5=exact,
           derivative_at_u1=slopes,
           thresholds=dict(Delta=math.log(TH) / 8.0, H_9over8_3lnTheta=9.0 * math.log(TH) / 8.0 * 3.0,
                           qx=TH ** (-3 / 8.0)))
with open(OUT / "03_h_counterexample.json", "w") as f:
    json.dump(out, f, indent=1)

for r in rows:
    print("H s=%.4f m=%.10f Delta=%.8f Lambda=%.8f qx=%.6f Iq=%.8f TRMI=%.8f D15=%.8f RENYI=%.8f LPmargin=%.6f KKT=%s off/m=%.6f" % (
        r["s"], r["m"], r["Delta"], r["Lambda"], r["qx"], r["Iq"], r["TRMI_ratio"],
        r["D15"], r["RENYI15_ratio"], r["LP_margin"], r["is_KKT"], r["off_over_m_min"]))
print("EXACT s=3/5:", exact)
print("slopes at u1:", slopes)
print("thresholds:", out["thresholds"])
