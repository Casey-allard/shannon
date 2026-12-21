#!/usr/bin/env python3
"""Phase 5 (c7-e-w3): stationary class W_s^{ox n} p = m 1 in the window.

(1) Eigenvalues of W_s: 1+2s cos(2pi k/7), k=0..3.  For s in (u1,1] the only
    possible zero is 1-2s cos(pi/7) at k=3; it is zero only at s=u1 and negative
    for s>u1, all other eigenvalues positive.  Hence W_s invertible for s>u1 and
    the unique stationary point is uniform p=7^{-n}, m=(1+2s)^n/7^n.
(2) Uniform stationary point all n: Delta_n=ln(1+2s), q=q_1^{ox n},
    I_q/n=I_1(s)=(1/(1+2s))ln(7/(1+2s))+(2s/(1+2s))ln(7s/(1+2s)).
    Since I_q<=H(p)=n ln 7 and 8 Delta>=8 ln(1+2u1)=5.973>ln7, TRMI(1/8) holds
    for the uniform stationary point all n, s in [u1,1].  RENYI(3/2) follows
    from D_{3/2}<=D_infinity=ln(7/(1+2s))<=ln vartheta<8 ln(1+2u1).
    RENYI-LP: F_n<=1 => B_LP<=L_n=n ln(7/(1+2s)); 8nDelta-B_LP>=n(9ln(1+2s)-ln7)>0.
(3) s=u1 face: W_{u1}=vartheta^{-1}J+R, R>=0, R1=0; R_n=W_{u1}^{ox n}-
    vartheta^{-n}J^{ox n}>=0, R_n1=0. Stationary W_{u1}^{ox n}p=m1 <=> R_n p=(m-vartheta^{-n})1
    <=> m=vartheta^{-n} and p in ker R_n cap Delta = Argmin_n(u1).  Tested on
    n=1 face vertex, n=2 u1 minimiser (phase-0 w1 weights), n=3 product p1 x p2.
    Sufficient route to TRMI on the face: I_q/n<=ln vartheta, so Delta_n>=ln vartheta/8
    (0.14993) would give TRMI; known face entropies are .328,.224,.259 >> .15; open all-n.
Outputs outputs/01_stationary_class.json.
"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
W0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1"
W4 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4/outputs"

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def mat(off):
    M = np.zeros((Q, Q))
    for i in range(Q):
        M[i, i] = 1.0
        M[i, (i + 1) % Q] = off
        M[i, (i - 1) % Q] = off
    return M


def Wt(n, s):
    W = np.array([[1.0]])
    W1 = mat(s)
    for _ in range(n):
        W = np.kron(W, W1)
    return W


# ---------------- 1. eigenvalues/invertibility ----------------
cos_vals = {k: 2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)}
eig_records = {}
for s in [U1, 0.56, 0.58, 0.6, 0.7, 1.0]:
    e = {k: 1.0 + s * cos_vals[k] for k in range(4)}
    eig_records[f"{s:.12f}"] = dict(s=s, eig_k0=e[0], eig_k1=e[1], eig_k2=e[2], eig_k3=e[3],
                                    min_nonconstant=e[3] if s != U1 else 0.0)
assert abs(1.0 + U1 * cos_vals[3]) < 1e-15
for s in [0.56, 0.58, 0.6, 0.7, 1.0]:
    assert 1.0 + s * cos_vals[3] < 0
    assert all(1.0 + s * cos_vals[k] > 0 for k in [0, 1, 2])

# ---------------- 2. uniform stationary point, all n ----------------
def I1(s):
    w = 1.0 + 2.0 * s
    return (1.0 / w) * math.log(7.0 / w) + (2.0 * s / w) * math.log(7.0 * s / w)


def uniform_stats(s, n, t_check=True):
    w = 1.0 + 2.0 * s
    m = w ** n / 7.0 ** n
    Delta = math.log(w)
    Iq_over_n = I1(s)
    ratio_TRMI = Delta / Iq_over_n          # = nDelta/Iq
    # D15 per coordinate (product law): E1_15=(1+2 s^{3/2})/7, m1=w/7
    t = s ** 1.5
    E1_15 = (1.0 + 2.0 * t) / 7.0
    m1 = w / 7.0
    D15_per = 2.0 * math.log(E1_15 / (m1 ** 1.5))
    ratio_renyi = 8.0 * Delta / D15_per
    # LP factor for uniform product: q_x=(1/w)^n, Lambda=2s/w, eta=1-q_x
    qx = (1.0 / w) ** n
    eta = 1.0 - qx
    Lam = 2.0 * s / w
    if n == 1:
        F = qx + eta * math.sqrt(s)
    else:
        mu = n * Lam / eta
        theta = min(1.0, max(0.0, (mu - 1.0) / (n - 1.0)))
        F = qx + eta * ((1.0 - theta) * math.sqrt(s) + theta * s ** (n / 2.0))
    B_LP = -math.log(m) + 2.0 * math.log(F)
    LP_margin = 8.0 * n * Delta - B_LP
    return dict(s=s, n=n, m=m, Delta=Delta, I_q_over_n=Iq_over_n,
                TRMI_ratio=ratio_TRMI, D15_per_coord=D15_per,
                RENYI15_ratio=ratio_renyi, qx=qx, Lambda=Lam, F_n=F,
                B_LP=B_LP, LP_margin=LP_margin)


uniform = []
for s in [U1, 0.56, 0.58, 0.6, 0.7, 1.0]:
    for n in [1, 2, 3, 4, 10]:
        uniform.append(uniform_stats(s, n))

# exact uniform proof constants
consts_uniform = dict(
    ln_w_min=math.log(1 + 2 * U1),
    eight_Delta_min=8 * math.log(1 + 2 * U1),
    ln7=math.log(7),
    ln_vartheta=math.log(TH),
    TRMI_holds_by_Iq_le_H=True,
    RENYI15_holds_by_Dinf=True,
    LP_holds_by_9lnw_ge_ln7=True,
)
assert consts_uniform["eight_Delta_min"] > consts_uniform["ln7"] + 4.0
assert consts_uniform["eight_Delta_min"] > consts_uniform["ln_vartheta"] + 4.0
# 9 ln(1+2s)-ln7 minimum at s=u1
assert 9 * math.log(1 + 2 * U1) - math.log(7) > 4.7

# ---------------- 3. s=u1 face ----------------
# exact face facts
R1 = mat(U1) - np.ones((Q, Q)) / TH
evR = np.linalg.eigvalsh(R1)
face_facts = dict(
    R1_min_eig=float(evR.min()),
    R1_eigs=[float(x) for x in evR],
    W_u1=mat(U1).tolist(),
    R1_rowsum=[float(x) for x in (R1 @ np.ones(Q))],
    theta=TH, inv_theta=1.0 / TH,
    argmin_face_identity="p in ker R_n cap Delta <=> W_{u1}^{ox n}p = vartheta^{-n}1 <=> p in Argmin_n(u1)",
)

# n=1 face vertex: Branch A formula at s=u1, support {0,1,2,3,5}
su = U1
den = 5.0 - su - su * su
a = 1.0 / den
b = (1.0 - su) / den
c = (1.0 + su - su * su) / den
p1 = np.array([a, b, b, a, 0.0, c, 0.0])
assert abs(p1.sum() - 1.0) < 1e-14
# n=2 u1 minimiser from phase-0 w1 n2_minimizers.json (row s=u1, has p)
with open(W0 / "outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
row_u1 = [r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]
p2 = np.array(row_u1["p"], dtype=float)
p2 = p2 / p2.sum()
assert len(p2) == 49
p3 = np.kron(p1, p2)
p3 = p3 / p3.sum()
assert len(p3) == 343


def face_stats(name, p, n):
    s = U1
    W = Wt(n, s)
    m = float(p @ (W @ p))
    Wp = W @ p
    resid = float(np.max(np.abs(Wp - m)))
    H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
    L = -math.log(m)
    nd = H - L
    Delta = nd / n
    # Lambda via a-weight matrix (only for n small; build a matrix)
    a_mat = np.zeros((Q ** n, Q ** n))
    # efficient: tensor of adjacency count 1-coordinate
    A1 = mat(1.0) - np.eye(Q)
    # a(x,y)=sum_i adj(x_i,y_i) if all coordinate pairs equal/adjacent else W=0; on W support a=sum
    # compute E_q[a] via derivative: sum p_xp_y W a / m
    # use a-weight matrix as sum over axes of kron factors
    for ax in range(n):
        term = np.array([[1.0]])
        for j in range(n):
            term = np.kron(term, A1 if j == ax else mat(1.0))
        a_mat += term
    Ea = float(p @ (a_mat * W @ p)) / m   # wrong precedence? do explicit
    Ea = float(p @ ((a_mat * W) @ p)) / m
    Lam = Ea / n
    qx = float(np.sum(p * p) / m)
    Iq = n * Lam * math.log(s) - math.log(m)
    # RENYI 3/2
    W15 = Wt(n, s ** 1.5)
    E15 = float(p @ (W15 @ p))
    D15 = 2.0 * math.log(E15 / (m ** 1.5))
    # LP factor
    eta = 1.0 - qx
    if n == 1:
        F = qx + eta * math.sqrt(s)
    elif eta > 1e-300:
        mu = n * Lam / eta
        theta = min(1.0, max(0.0, (mu - 1.0) / (n - 1.0)))
        F = qx + eta * ((1.0 - theta) * math.sqrt(s) + theta * s ** (n / 2.0))
    else:
        F = 1.0
    B = L + 2.0 * math.log(F)
    return dict(name=name, n=n, m=m, max_abs_Wp_minus_m1=resid,
                H=H, L=L, nDelta=nd, Delta=Delta, Lambda=Lam, qx=qx, Iq=Iq,
                TRMI_ratio=nd / Iq, D15=D15, RENYI15_ratio=(8 * nd / D15) if D15 > 0 else None,
                F_n=F, B_LP=B, LP_margin=8 * nd - B)


face_points = [face_stats("n1_vertex", p1, 1),
               face_stats("n2_phase0_w1_u1", p2, 2),
               face_stats("n3_kron_p1_p2", p3, 3)]
# also uniform at u1 (in face)
for n in [1, 2, 3]:
    face_points.append(face_stats(f"n{n}_uniform", np.ones(Q ** n) / Q ** n, n))

# sufficient trmi-u1 threshold
trmi_u1_threshold = math.log(TH) / 8.0

out = dict(constants=dict(u1=U1, vartheta=TH), eigenvalues=eig_records,
           uniform_stationary=dict(constants=consts_uniform, rows=uniform),
           u1_face=dict(facts=face_facts, points=face_points,
                        trmi_u1_sufficient_Delta_ge_ln_theta_over_8=trmi_u1_threshold,
                        note="TRMI at u1 follows if Delta_n>=ln(vartheta)/8 for all face points since I_q/n<=ln vartheta; known face values .328,.224,.259 >> .14993; all-n entropy floor open."))
with open(OUT / "01_stationary_class.json", "w") as f:
    json.dump(out, f, indent=1)

print("uniform stationary: 8 ln(1+2u1)=", consts_uniform["eight_Delta_min"], "ln7=", consts_uniform["ln7"], "ln theta=", consts_uniform["ln_vartheta"])
for r in uniform[:6]:
    print("uniform", r["s"], r["n"], "TRMI ratio", round(r["TRMI_ratio"], 4), "RENYI ratio", round(r["RENYI15_ratio"], 4), "LP margin", round(r["LP_margin"], 4))
print("u1 face:")
for r in face_points:
    print(r["name"], "resid", "%.1e" % r["max_abs_Wp_minus_m1"], "Delta", round(r["Delta"], 6),
          "Iq/n", round(r["Iq"] / r["n"], 6), "TRMI", round(r["TRMI_ratio"], 6),
          "RENYI", round(r["RENYI15_ratio"], 6) if r["RENYI15_ratio"] else None, "LPmargin", round(r["LP_margin"], 6))
print("TRMI-u1 sufficient Delta >= ln(theta)/8 =", trmi_u1_threshold)
