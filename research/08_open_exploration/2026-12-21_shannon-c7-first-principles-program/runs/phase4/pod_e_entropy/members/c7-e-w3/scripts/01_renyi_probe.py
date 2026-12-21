#!/usr/bin/env python3
"""Phase 4 (c7-e-w3): test RENYI(3/2) and PSD-related candidates on exact points.

RENYI(alpha): 8 n Delta_n >= D_alpha(q||p x p),
  D_alpha = 1/(alpha-1) ln(p^T W_{s^alpha}^{ox n} p / m_n(s)^alpha).
At alpha=3/2: D_{3/2}=2 ln(E_t/m^{3/2}), t=s^{3/2}; for s in [u1,3/5],
t in [u1^{3/2}, 3/5^{3/2}] = [0.4135,0.4648] < u1 so W_t is PSD.
Outputs outputs/01_renyi_probe.json.
"""
import ast
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
W4 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4/outputs"
LOW = CAMPAIGN.parents[0] / "2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def mat(q, off):
    M = np.zeros((q, q))
    for i in range(q):
        M[i, i] = 1.0
        M[i, (i + 1) % q] = off
        M[i, (i - 1) % q] = off
    return M


def Wt(d, sv):
    W = np.array([[1.0]])
    for _ in range(d):
        W = np.kron(W, mat(Q, sv))
    return W


def analyze(name, p, s, d, alphas=(1.5, 2.0)):
    Ws = Wt(d, s)
    m = float(p @ (Ws @ p))
    H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
    L = -math.log(m)
    nd = H - L
    rec = dict(name=name, d=d, s=s, m=m, H=H, L=L, nDelta=nd)
    # alpha=2: chi^2
    W2 = Wt(d, s * s)
    E2 = float(p @ (W2 @ p))
    chi2 = E2 / (m * m) - 1.0
    rec["chi2"] = chi2
    rec["D2"] = math.log(1.0 + chi2) if chi2 > -1 else None
    rec["D2_direct"] = 2.0 * math.log(E2 / (m * m)) / 1.0  # = ln(E2/m^2), equals ln(1+chi2)
    # alpha=3/2
    t = s ** 1.5
    Wt15 = Wt(d, t)
    E15 = float(p @ (Wt15 @ p))
    D15 = 2.0 * math.log(E15 / (m ** 1.5))
    evWt = np.linalg.eigvalsh(Wt15)
    rec.update(t=t, Wt_PSD=bool(evWt.min() > -1e-12), Wt_min_eig=float(evWt.min()),
               E15=E15, E15_over_m=E15 / m, D15=D15,
               ratio_RENYI15=(8.0 * nd / D15) if D15 > 0 else None,
               S8_ratio=(nd / rec["D2"]) if rec["D2"] and rec["D2"] > 0 else None,
               H_ge_9over8_L=bool(H >= 1.125 * L - 1e-14),
               entrywise_bound_E15_le_m=bool(E15 <= m + 1e-14),
               D15_le_L=bool(D15 <= L + 1e-14))
    # alpha threshold alpha*: solve D_alpha = 8 nDelta for alpha in (1.001, 4)
    target = 8.0 * nd

    def f(al):
        Wa = Wt(d, s ** al)
        Ea = float(p @ (Wa @ p))
        return math.log(Ea) - al * math.log(m) - (al - 1.0) * target

    # f(alpha) = (alpha-1)(D_alpha - target). At alpha->1, f ->0 (I_q - target<0).
    if target > 0:
        try:
            alstar = brentq(f, 1.0 + 1e-8, 4.0, xtol=1e-12)
        except Exception:
            alstar = None
    else:
        alstar = None
    rec["alpha_star_needed"] = alstar
    rec["RENYI15_holds"] = bool(rec["ratio_RENYI15"] is not None and rec["ratio_RENYI15"] >= 1.0)
    return rec


records = []

with open(W4 / "n1_exact.json") as f:
    n1 = json.load(f)
for v in n1["results"]:
    mm = v["minimizers"][0]
    p = np.zeros(7)
    for i, w in zip(mm["support"], mm["weights_float"]):
        p[i] = w
    records.append(analyze(f"n1_s{v['s_float']:.3f}", p, v["s_float"], 1))

with open(W4 / "n2_exact.json") as f:
    n2 = json.load(f)
for v in n2["results"]:
    p = np.zeros(49)
    for i, w in zip(v["support"], v["weights_float"]):
        p[i] = w
    records.append(analyze(f"n2_{v['name']}", p, v["s_float"], 2))

tree = ast.parse(LOW.read_text())
vals = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id in ("S62", "S65", "S87", "N87"):
            vals[node.targets[0].id] = ast.literal_eval(node.value)
D = 623985576
pstar = np.zeros(343)
for i, ni in zip(vals["S87"], vals["N87"]):
    pstar[i] = ni / D
records.append(analyze("n3_pstar", pstar, 0.6, 3))
for nm in ["S62", "S65"]:
    supp = vals[nm]
    k = len(supp)
    W3 = Wt(3, 0.6)
    WS = W3[np.ix_(supp, supp)]
    sol = np.linalg.solve(np.block([[WS, -np.ones((k, 1))], [np.ones((1, k)), np.zeros((1, 1))]]),
                          np.r_[np.zeros(k), 1.0])
    p = np.zeros(343)
    p[supp] = sol[:k]
    records.append(analyze(f"n3_{nm}_localKKT", p, 0.6, 3))

with open(W4 / "alpha_n2.json") as f:
    al = json.load(f)
pc = np.zeros(49)
pc[al["one_code_indices"]] = 0.1
for sc in [0.7, 0.8, 0.9, 1.0]:
    records.append(analyze(f"n2_crystal_s{sc:.2f}", pc, sc, 2))

out = dict(records=records)
with open(OUT / "01_renyi_probe.json", "w") as f:
    json.dump(out, f, indent=1)

print("name                      d  s     nDelta   D15      RENYI15  D2       S8ratio  H>=9/8L  E15<=m  alpha*")
for r in records:
    print("%-25s %d  %.2f  %.6f  %.6f  %s  %.5f  %s  %s  %s  %s" % (
        r["name"], r["d"], r["s"], r["nDelta"], r["D15"],
        ("%.6f" % r["ratio_RENYI15"]) if r["ratio_RENYI15"] is not None else "  None",
        r["D2"] if r["D2"] is not None else float("nan"),
        ("%.5f" % r["S8_ratio"]) if r["S8_ratio"] is not None else " None",
        r["H_ge_9over8_L"], r["entrywise_bound_E15_le_m"],
        ("%.6f" % r["alpha_star_needed"]) if r["alpha_star_needed"] is not None else "None"))
print("min RENYI15 ratio among non-crystal:", min(r["ratio_RENYI15"] for r in records if "crystal" not in r["name"] and r["ratio_RENYI15"] is not None))
print("RENYI15 holding non-crystals:", [r["name"] for r in records if "crystal" not in r["name"] and r["RENYI15_holds"]])
print("RENYI15 failing:", [r["name"] for r in records if not r["RENYI15_holds"]])
