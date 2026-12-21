#!/usr/bin/env python3
"""Phase 14 (c7-e-w3): sequential conditional rows, collisions C_i, phi(C_i).

For joint q(x,y)=p_x p_y W_xy/m, condition on X=x and Y_{<i}=prefix:
q_i(y_i)=Pr_q[Y_i=y_i | X=x, Y_{<i}=prefix].  Record per-coordinate
E[H(q_i)], E[C_i], E[phi(C_i)], where C_i=sum q_i^2 and phi(C) is the minimum
Shannon entropy of a 7-symbol distribution with collision C (two-valued
Lagrange minimizers enumerated over m=1..7 positive atoms and k high atoms).
Also record conditional diag probability d_i=q_i(x_i) and p_adj=1-d_i.
Outputs outputs/01_sequential_phi.json.
"""
import ast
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


def entropy(d):
    d = np.asarray(d, dtype=float)
    nz = d[d > 1e-300]
    return float(-np.sum(nz * np.log(nz)))


def phi7(C):
    """Minimum Shannon entropy of 7-symbol distribution with collision C."""
    C = min(1.0, max(1.0 / 7.0, float(C)))
    best = float("inf")
    for m in range(1, 8):
        if abs(C - 1.0 / m) < 1e-12:
            best = min(best, math.log(m))
        if m == 1:
            continue
        for k in range(1, m):
            p = k / m
            var = C / m - 1.0 / (m * m)
            if var < -1e-14:
                continue
            var = max(0.0, var)
            d = math.sqrt(var / (p * (1.0 - p)))
            b = 1.0 / m + (1.0 - p) * d
            a = 1.0 / m - p * d
            if a < -1e-12 or b < -1e-12:
                continue
            a = max(a, 0.0)
            b = max(b, 0.0)
            H = -(k * b * math.log(b) if b > 0 else 0.0)
            if a > 0:
                H += -((m - k) * a * math.log(a))
            best = min(best, H)
    return best


def Wt(n, s):
    W = np.array([[1.0]])
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0
        M[i, (i + 1) % 7] = s
        M[i, (i - 1) % 7] = s
    for _ in range(n):
        W = np.kron(W, M)
    return W


def sequential(p, s, n, W=None, m=None, compute_phi=True):
    p = np.asarray(p, dtype=float)
    if W is None:
        W = Wt(n, s)
    if m is None:
        m = float(p @ (W @ p))
    # joint Q[x,y] = p_x p_y W_xy / m
    Qmat = (p[:, None] * p[None, :] * W) / m
    rows = []
    for i in range(n):
        pref_count = 7 ** i
        seg_len = 7 ** (n - i)       # y_i...y_{n-1}
        future_len = 7 ** (n - i - 1)
        eH = 0.0
        eC = 0.0
        ephi = 0.0
        enegln = 0.0
        ediag = 0.0
        eadj = 0.0
        Cmin = 9.0
        Cmax = 0.0
        for xi in range(7 ** n):
            px = p[xi]
            if px <= 1e-15:
                continue
            row = Qmat[xi, :]
            x_digits = []
            tmp = xi
            for _ in range(n):
                x_digits.append(tmp % 7)
                tmp //= 7
            x_digits = x_digits[::-1]  # coordinate 0..n-1
            for pref in range(pref_count):
                sl = row[pref * seg_len:(pref + 1) * seg_len]
                Ppref = float(np.sum(sl))
                if Ppref <= 1e-15:
                    continue
                mass = sl.reshape(7, future_len).sum(axis=1)
                dist = mass / Ppref
                Hq = entropy(dist)
                C = float(np.sum(dist * dist))
                ph = phi7(C) if compute_phi else None
                w = Ppref
                eH += w * Hq
                eC += w * C
                if ph is not None:
                    ephi += w * ph
                enegln += w * (-math.log(C))
                diag = float(dist[x_digits[i]])
                ediag += w * diag
                eadj += w * (1.0 - diag)
                Cmin = min(Cmin, C)
                Cmax = max(Cmax, C)
        rows.append(dict(i=i, E_H=eH, E_C=eC, E_phi=ephi if compute_phi else None,
                         E_neglnC=enegln, E_diag=ediag, E_adj=eadj, C_min=Cmin, C_max=Cmax))
    return dict(rows=rows, m=float(m))


def summarize(name, p, s, n, **kw):
    target = kw.pop("target", None)
    res = sequential(p, s, n, **kw)
    rows = res["rows"]
    EH = sum(r["E_H"] for r in rows)
    Ephi = sum(r["E_phi"] for r in rows)
    Eneg = sum(r["E_neglnC"] for r in rows)
    # Lambda and target via empirical input m,p: compute E_q[a]
    m = res["m"]
    # compute E_q[a] via derivative-free weight matrix not needed: passed in optional target
    if target is None:
        raise ValueError("target required")
    out = dict(name=name, n=n, s=s, m=m, rows=rows, EH=EH, Ephi=Ephi,
               target=target, Rphi=Ephi - target, c=(Ephi - target) / n,
               EneglnC=Eneg, R2=Eneg-target, c2=(Eneg-target)/n,
               gap=EH - target, loss=EH - Ephi)
    print("%-16s n%d EH %.8f Ephi %.8f target %.8f Rphi %+.8f c %+.8f Eneg %.8f R2 %+.8f c2 %+.8f loss %.8f" % (
        name, n, EH, Ephi, target, out["Rphi"], out["c"], Eneg, out["R2"], out["c2"], out["loss"]))
    for r in rows:
        print("   i=%d EH=%.6f Ephi=%.6f EC=%.5f Ediag=%.5f Eadj=%.5f C in [%.4f,%.4f]" % (
            r["i"], r["E_H"], r["E_phi"], r["E_C"], r["E_diag"], r["E_adj"], r["C_min"], r["C_max"]))
    return out


# target = n Lambda ln(1/s); compute Lambda from q and a coordinate adjacency? use features from phase0
import sys
sys.path.insert(0, str(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/scripts"))
from entropy_lib import features

# points
su = U1
den = 5.0 - su - su * su
a = 1.0 / den; b = (1.0 - su) / den; c = (1.0 + su - su * su) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
with open(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
p2 = np.array([r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]["p"], dtype=float); p2 /= p2.sum()
Hidx = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)])
# correct H support: x0+2x1+3x2=0
Hidx = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
                 if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
pH = np.zeros(343); pH[Hidx] = 1.0 / 49.0

# additional candidates: pstar, S62, S65, S20
LOW = CAMPAIGN.parents[0] / "2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"
tree = ast.parse(LOW.read_text())
vals = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id in ("S62", "S65", "S87", "N87"):
            vals[node.targets[0].id] = ast.literal_eval(node.value)
pstar = np.zeros(343)
for i, ni in zip(vals["S87"], vals["N87"]):
    pstar[i] = ni / 623985576.0
W3 = Wt(3, 0.6)
pS = {}
for nm in ["S62", "S65"]:
    supp = vals[nm]; k = len(supp); WS = W3[np.ix_(supp, supp)]
    sol = np.linalg.solve(np.block([[WS, -np.ones((k, 1))], [np.ones((1, k)), np.zeros((1, 1))]]),
                          np.r_[np.zeros(k), 1.0])
    pp = np.zeros(343); pp[supp] = sol[:k]; pS[nm] = pp
p2_6 = np.array([r for r in n2rows if abs(r["s"] - 0.6) < 1e-12][0]["p"], dtype=float); p2_6 /= p2_6.sum()

cases = [
    ("p1_n1", p1, U1, 1, None),
    ("p2_n2", p2, U1, 2, None),
    ("p1^2_n2", np.kron(p1, p1), U1, 2, None),
    ("p1^3_n3", np.kron(np.kron(p1, p1), p1), U1, 3, None),
    ("p1xp2_n3", np.kron(p1, p2), U1, 3, None),
    ("H_n3", pH, U1, 3, None),
    ("H_s.6", pH, 0.6, 3, None),
    ("uniform_n1", np.ones(7) / 7, U1, 1, None),
    ("uniform_n2", np.ones(49) / 49, U1, 2, None),
    ("uniform_n3", np.ones(343) / 343, U1, 3, None),
    ("S62_n3_s.6", pS["S62"], 0.6, 3, None),
    ("S65_n3_s.6", pS["S65"], 0.6, 3, None),
    ("pstar_n3_s.6", pstar, 0.6, 3, None),
    ("S20_n2_s.6", p2_6, 0.6, 2, None),
]
results = []
for nm, p, s, n, _ in cases:
    f = features(p, s, n)
    target = n * f["Lambda"] * math.log(1.0 / s)
    # for n=3 p1^3 etc features builds W 343x343; okay
    results.append(summarize(nm, p, s, n, target=target, m=f["m"]))

# Tensor scaling: H x H n6 analytic via product of sequential statistics.
# For product p x r, C_i sequences concatenate; Ephi, EH, Eadj additive; target additive.
resH = [r for r in results if r["name"] == "H_n3"][0]
# verify EH_H = .74407168 matches lead; Rphi_H=.15249066; Then HxH =2Rphi_H
out = dict(phi_bounds=dict(phi_le_H2="phi(C)>= -ln C (H>=H2)", phi_le_1mC="phi(C)>=1-C",
                           sample_phi=[(C, phi7(C), -math.log(C), 1 - C) for C in [1/7, .25, .36, .5, .65, .8, 1.0]]),
           cases=results,
           tensor_scaling=dict(H_Rphi=resH["Rphi"], HxH_expected=2 * resH["Rphi"],
                               HxH_target=2 * resH["target"],
                               note="q factorizes; sequential C_i sequence concatenates for tensor product; phi(C_i) values same blockwise, so R_phi is additive under tensor products exactly, even though phi(C) itself is nonlinear. HxH Rphi=2*.15249066=.30498132>0."))
with open(OUT / "01_sequential_phi.json", "w") as f:
    json.dump(out, f, indent=1)
