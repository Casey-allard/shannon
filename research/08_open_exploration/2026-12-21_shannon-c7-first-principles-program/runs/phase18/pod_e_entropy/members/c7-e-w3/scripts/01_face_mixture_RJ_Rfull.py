#!/usr/bin/env python3
"""Phase 18 (c7-e-w3): R_J and R_full on u1 face and convex mixture rays from H.

R_J=sum_i -ln(E C_i)-target (valid Jensen); R_full=-ln E_q[C_full]-target
(valid full-row conditional Renyi-2 + Jensen; C_full=sum_x p_x sum_y K_x(y)^2
= m^{-2} sum p_x p_y^2 W_xy^2). Here target=E_q[a] ln(1/u1).
Evaluates face points H, uniform, p1^3, p1⊗p2 and mixtures (1-t)H+tV.
Outputs outputs/01_face_mixture_RJ_Rfull.json.
"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)


def mat(s):
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0
        M[i, (i + 1) % 7] = s
        M[i, (i - 1) % 7] = s
    return M


def tensor_W(n, s=U1):
    W = np.array([[1.0]])
    M = mat(s)
    for _ in range(n):
        W = np.kron(W, M)
    return W


W3 = tensor_W(3)


def a_matrix():
    A1 = mat(1.0) - np.eye(7)
    A = np.zeros((343, 343))
    for ax in range(3):
        term = np.array([[1.0]])
        for j in range(3):
            term = np.kron(term, A1 if j == ax else np.ones((7, 7)))
        A += term
    return A


A3 = a_matrix()


def evaluate(p):
    p = np.asarray(p, dtype=float)
    m = float(p @ (W3 @ p))
    Ea = float(p @ ((A3 * W3) @ p)) / m
    target = Ea * math.log(1.0 / U1)
    ECs = np.zeros(3)
    Cbar = 0.0
    for xi in range(343):
        px = p[xi]
        if px <= 1e-16:
            continue
        K = (p * W3[xi, :]) / m
        K3 = K.reshape(7, 7, 7)
        Cbar += px * float(np.sum(K * K))
        mass0 = float(K.sum())
        if mass0 <= 0:
            continue
        # level 0: marginal y0 masses
        marg0 = K3.sum(axis=(1, 2))
        c0 = np.sum((marg0 / mass0) ** 2)
        ECs[0] += px * mass0 * c0
        # level 1: prefixes y0, children y0,y1 masses
        mass1 = K3.sum(axis=2)          # shape (y0,y1)
        pref1 = marg0                   # prefix mass for each y0
        c1 = np.zeros(7)
        for y0 in range(7):
            if pref1[y0] > 1e-300:
                qv = mass1[y0, :] / pref1[y0]
                c1[y0] = float(np.sum(qv * qv))
        ECs[1] += px * float(np.sum(pref1 * c1))
        # level 2: prefixes (y0,y1), masses sum over y2
        mass2 = K3.sum(axis=2)          # prefix mass for each (y0,y1)
        c2 = np.zeros((7, 7))
        for y0 in range(7):
            for y1 in range(7):
                pm = mass2[y0, y1]
                if pm > 1e-300:
                    qv = K3[y0, y1, :] / pm
                    c2[y0, y1] = float(np.sum(qv * qv))
        ECs[2] += px * float(np.sum(mass2 * c2))
    R_J = float(np.sum(-np.log(ECs)) - target)
    R_full = -math.log(Cbar) - target
    return dict(R_J=R_J, R_full=R_full, c_J=R_J / 3, c_full=R_full / 3,
                EC=ECs.tolist(), Cbar=Cbar, target=target, m=m, Ea=Ea)


# test single square root: H support
Hidx = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
                 if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
pH = np.zeros(343); pH[Hidx] = 1.0 / 49.0
U = np.ones(343) / 343.0
# p1 n1
su = U1; den = 5.0 - su - su * su
a = 1.0 / den; b = (1.0 - su) / den; c = (1.0 + su - su * su) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
# p2 n2 from phase0
with open(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
p2 = np.array([r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]["p"], dtype=float); p2 /= p2.sum()
p1_3 = np.kron(np.kron(p1, p1), p1)
p1p2 = np.kron(p1, p2)

base = {"H_n3": pH, "uniform_n3": U, "p1^3_n3": p1_3, "p1xp2_n3": p1p2}
base_res = {}
print("base points:")
for nm, p in base.items():
    r = evaluate(p)
    base_res[nm] = r
    print(nm, "R_J %.8f R_full %.8f EC %s Cbar %.8f target %.8f" % (
        r["R_J"], r["R_full"], r["EC"], r["Cbar"], r["target"]))

rays = {}
for vname in ["uniform_n3", "p1^3_n3", "p1xp2_n3"]:
    V = base[vname]
    arr = []
    for t in [0.0, 0.001, 0.01, 0.05, 0.1, 0.25, 0.5, 1.0]:
        pt = (1 - t) * pH + t * V
        r = evaluate(pt)
        r["t"] = t
        arr.append(r)
        print("ray H -> %s t=%.3f R_J %.8f R_full %.8f" % (vname, t, r["R_J"], r["R_full"]))
    rays[vname] = arr

# tensor additivity checks (value-level): p1^3 = 3 p1; p1xp2 = p1+p2; HxH=2H; uniform n3=3 uniform n1
with open(CAMPAIGN / "runs/phase17/pod_e_entropy/members/c7-e-w3/outputs/01_RJ_analysis.json") as f:
    p17 = json.load(f)
p17map = {r["name"]: r for r in p17["rows"]}
with open(CAMPAIGN / "runs/phase17/pod_e_entropy/members/c7-e-w3/outputs/02_Rfull_check.json") as f:
    rf = {r["name"]: r for r in json.load(f)["rows"]}
checks = dict(p1_3_RJ=base_res["p1^3_n3"]["R_J"] - 3 * p17map["p1_n1"]["R_J"],
              p1_3_Rfull=base_res["p1^3_n3"]["R_full"] - 3 * rf["p1_n1"]["R_full"],
              p1p2_RJ=base_res["p1xp2_n3"]["R_J"] - (p17map["p1_n1"]["R_J"] + p17map["p2_n2"]["R_J"]),
              p1p2_Rfull=base_res["p1xp2_n3"]["R_full"] - (rf["p1_n1"]["R_full"] + rf["p2_n2"]["R_full"]),
              uniform_n3_RJ=base_res["uniform_n3"]["R_J"] - 3 * p17map["uniform_n1"]["R_J"],
              HxH_RJ_expected=2 * base_res["H_n3"]["R_J"])
print("tensor checks", checks)

out = dict(base=base_res, rays=rays, tensor_checks=checks,
           note="R_J and R_full evaluated on face points and convex mixtures from H; H is boundary (C=[.5878,1,1]), ordinary Hessian unavailable.")
with open(OUT / "01_face_mixture_RJ_Rfull.json", "w") as f:
    json.dump(out, f, indent=1)
