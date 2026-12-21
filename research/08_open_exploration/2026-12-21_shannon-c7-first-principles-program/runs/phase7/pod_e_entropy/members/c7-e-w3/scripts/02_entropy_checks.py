#!/usr/bin/env python3
"""Phase 7 (c7-e-w3): check weak-TRMI sufficient lemmas on all known points.

Constants:
  delta0 = (2/3)ln7 - ln theta = .098011545123484
  beta0  = delta0 / ln theta = .0817265570919272 > 1/16.
Sufficient route (conjectural on global minimizers in [u1,3/5]):
  H(p) >= (2/3)n ln7  =>  Delta >= delta0  =>  Delta >= beta0*(I_q/n) (since I_q/n<=ln theta).
Stronger quadratic form:
  H_2(p) = -ln||p||^2 >= (2/3)n ln7  <=>  ||p||^2 <= 7^{-2n/3}
  <=>  q_x <= (theta/7^{2/3})^n  on the u1 face (m=theta^{-n}).
Checks: p1,p2,p3,H,uniform on the u1 face; n=6 direct sum of two H-blocks;
global candidates S20,p*,S62,S65 (S62/S65 are local KKT not global, included
for screening); n=2 crystal s=.7 outside window.
Outputs outputs/02_entropy_checks.json.
"""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
LN7 = math.log(7.0)
LNTH = math.log(TH)
DELTA0 = (2.0 / 3.0) * LN7 - LNTH
BETA0 = DELTA0 / LNTH
FLOOR_H = (2.0 / 3.0) * LN7
QX_BASE = TH / 7.0 ** (2.0 / 3.0)

# load known face points from phase5 (read-only)
with open(CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w3/outputs/01_stationary_class.json") as f:
    p5 = json.load(f)
face = {r["name"]: r for r in p5["u1_face"]["points"]}

# H rows from phase6
with open(CAMPAIGN / "runs/phase6/pod_e_entropy/members/c7-e-w3/outputs/03_h_counterexample.json") as f:
    h6 = json.load(f)
hrow = [r for r in h6["rows"] if abs(r["s"] - U1) < 1e-9][0]

# phase6 selected global/KKT points
with open(CAMPAIGN / "runs/phase6/pod_e_entropy/members/c7-e-w3/outputs/01_kkt_coverage.json") as f:
    cov = json.load(f)
sel = {r["name"]: r for r in cov["selected_points"]}

rows = []


def add(name, n, s, H, H2, m=None, Lambda=None, qx=None, Iq=None, note=""):
    L = -math.log(m) if m is not None else None
    if L is not None:
        Delta = (H - L) / n
    else:
        Delta = None
    if Iq is None and Lambda is not None and m is not None:
        Iq = n * Lambda * math.log(s) - math.log(m)
    ratio = (n * Delta / Iq) if (Iq and Delta is not None and Iq > 0) else None
    qx_thr = QX_BASE ** n
    norm2 = math.exp(-H2)
    rows.append(dict(name=name, n=n, s=s, H=H, H2=H2, norm2=norm2,
                     L=L, Delta=Delta, Lambda=Lambda, qx=qx, Iq=Iq,
                     TRMI_ratio=ratio,
                     H_floor=FLOOR_H * n, H_floor_margin=H - FLOOR_H * n,
                     H_floor_holds=bool(H >= FLOOR_H * n - 1e-12),
                     H2_floor_margin=H2 - FLOOR_H * n,
                     H2_plus_floor_holds=bool(H2 >= FLOOR_H * n - 1e-12),
                     norm2_bound=7.0 ** (-2.0 * n / 3.0),
                     norm2_holds=bool(norm2 <= 7.0 ** (-2.0 * n / 3.0) + 1e-15),
                     qx_threshold=qx_thr,
                     qx_bound_holds=bool(qx is not None and qx <= qx_thr + 1e-12),
                     Delta0=DELTA0,
                     Delta_ge_delta0=bool(Delta is not None and Delta >= DELTA0 - 1e-12),
                     note=note))


# face points p1,p2,p3, uniform
for nm in ["n1_vertex", "n2_phase0_w1_u1", "n3_kron_p1_p2"]:
    r = face[nm]
    n = r["n"]
    # p1,p2,p3 are uniform on supports? p2 not uniform; H2 from norm2=m*qx
    H2 = -math.log(r["m"] * r["qx"])
    add(nm, n, U1, r["H"], H2, m=r["m"], Lambda=r["Lambda"], qx=r["qx"], Iq=r["Iq"],
        note="u1 face; m=theta^-n")
for n in [1, 2, 3]:
    r = face[f"n{n}_uniform"]
    H = n * LN7
    H2 = n * LN7
    add(f"n{n}_uniform", n, U1, H, H2, m=r["m"], Lambda=r["Lambda"], qx=r["qx"], Iq=r["Iq"],
        note="uniform stationary in u1 face")
# H counterexample at u1
add("n3_H_hyperplane", 3, U1, math.log(49.0), math.log(49.0), m=hrow["m"],
    Lambda=hrow["Lambda"], qx=hrow["qx"], Iq=hrow["Iq"],
    note="GLOBAL counterexample at u1; L2/collision/H2/H floors all equality")
# n=6 direct sum of two H blocks: uniform on H x H (size 2401)
# H=H2=ln2401=4ln7; m=theta^-6; Lambda same .2547493210 (per-coordinate average)
H6 = math.log(2401.0)
Lambda6 = hrow["Lambda"]
m6 = TH ** (-6)
qx6 = QX_BASE ** 6
Iq6 = 6 * Lambda6 * math.log(U1) - math.log(m6)
add("n6_HxH_directsum", 6, U1, H6, H6, m=m6, Lambda=Lambda6, qx=qx6, Iq=Iq6,
    note="sharp equality H=(2/3)nln7, Delta=delta0, qx=(theta/7^(2/3))^6, ratio .093411")
# selected phase0/6 points at s=.6
for nm, label in [("n2_S20_phase0", "S20"), ("n3_pstar", "p*"), ("n3_S62", "S62"), ("n3_S65", "S65")]:
    r = sel[nm]
    n = 3 if nm.startswith("n3") else 2
    H = n * r["Delta"] - math.log(r["m"])  # nDelta=H-L, L=-lnm => H=nDelta+L
    L = -math.log(r["m"])
    H = n * r["Delta"] + L
    H2 = -math.log(r["m"] * r["qx"])
    add(label, n, 0.6, H, H2, m=r["m"], Lambda=r["Lambda"], qx=r["qx"], Iq=r["Iq"],
        note="global candidate" if label != "S62" and label != "S65" else "exact local KKT (S62/S65), not global")
# n=1 branch A at s=.6
r1 = sel["n1_branch_A"]
H1 = 1 * r1["Delta"] - math.log(r1["m"])
H21 = -math.log(r1["m"] * r1["qx"])
add("n1_branchA_s.6", 1, 0.6, H1, H21, m=r1["m"], Lambda=r1["Lambda"],
    qx=r1["qx"], Iq=r1["Iq"], note="global n=1 s=.6")
# n=2 crystal s=.7 (outside window): uniform on size-10 code, m=1/10, Delta=0, H=H2=ln10
add("n2_crystal_s.7_outside", 2, 0.7, math.log(10.0), math.log(10.0), m=0.1,
    Lambda=0.0, qx=1.0, Iq=math.log(10.0), note="outside-window crystal; fails floors")

summary = dict(
    constants=dict(u1=U1, vartheta=TH, ln7=LN7, ln_theta=LNTH,
                   delta0=DELTA0, beta0=BETA0,
                   H_floor_per_n=FLOOR_H, qx_base=QX_BASE,
                   beta0_over_1_16=BETA0 - 1 / 16.0),
    rows=rows)
with open(OUT / "02_entropy_checks.json", "w") as f:
    json.dump(summary, f, indent=1)

print("delta0=%.12f beta0=%.12f > 1/16 by %.6f; H_floor/n=%.9f QXbase=%.9f" % (
    DELTA0, BETA0, BETA0 - 1 / 16.0, FLOOR_H, QX_BASE))
print("name                  n s      H        H2       H_floor  Hmargin   H2margin  norm2_hold qx_hold Delta_ge_d0 ratio")
for r in rows:
    print("%-20s %d %.3f %.6f %.6f %.6f %+9.6f %+9.6f %-5s %-5s %-5s %s" % (
        r["name"], r["n"], r["s"], r["H"], r["H2"], r["H_floor"], r["H_floor_margin"],
        r["H2_floor_margin"], r["norm2_holds"], r["qx_bound_holds"], r["Delta_ge_delta0"],
        ("%.6f" % r["TRMI_ratio"]) if r["TRMI_ratio"] is not None else "None"))
