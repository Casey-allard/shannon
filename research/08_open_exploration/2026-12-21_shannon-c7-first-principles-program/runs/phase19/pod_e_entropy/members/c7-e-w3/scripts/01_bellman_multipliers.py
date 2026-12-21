#!/usr/bin/env python3
"""Phase 19 (c7-e-w3): three-step Bellman multipliers, A (C_j) vs B (q_j(Y_j)),
V=1 test, and positive-probability intermediate-prefix failures at p1^4/p1^6.

Conventions:
  A-multiplier M_i(pi)=E[prod_{j=i+1}^{i+3} C_j | pi], C_j=sum q_j^2.
    iterating A bounds E_q[prod C_j]=E[Z] (R_rep route).
  B-multiplier N_i(pi)=E[prod_{j=i+1}^{i+3} q_j(Y_j) | pi], path conditional
    probabilities; iterating B bounds C_full=E_q[prod q_j(Y_j)] (R_full route).
  target block rho^3=exp(-3 Lambda ln(1/s)-3c), c=.02708373702955269.
At root n=3, M0=E[Z] and N0=C_full (verified from phase16).
Outputs outputs/01_bellman_multipliers.json.
"""
import json
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
C_MIN = 0.02708373702955269  # R_full(H)/3 = c at H n3
LN1S = math.log(1.0 / U1)

with open(CAMPAIGN / "runs/phase16/pod_e_entropy/members/c7-e-w3/outputs/01_replica_collision.json") as f:
    p16 = json.load(f)

rows = []
for r in p16["rows"]:
    n = r["n"]
    target = r["target"]
    # for n=3 blocks, block target = 3 Lambda ln(1/s) = (3/n)*target for Lambda constant per coord
    # use Lambda from target/(n ln1/s)
    Lam = target / (n * LN1S)
    rho3 = math.exp(-3.0 * Lam * LN1S - 3.0 * C_MIN)
    EZ = r["EZ"]
    Cfull = r["candidate"]
    rows.append(dict(name=r["name"], n=n, Lambda=Lam, target=target,
                     rho3=rho3, root_M_A=EZ, root_M_B=Cfull,
                     ratio_A=EZ / rho3, ratio_B=Cfull / rho3,
                     V1_root_A_ok=bool(EZ <= rho3 + 1e-12),
                     V1_root_B_ok=bool(Cfull <= rho3 + 1e-12)))
    print("%-16s n%d rho3 %.8f M_A(EZ)=%.8f ratioA %.6f  M_B(Cfull)=%.8f ratioB %.6f" % (
        r["name"], n, rho3, EZ, EZ / rho3, Cfull, Cfull / rho3))

# p1 per-x C distribution and V=1 intermediate failures for product p1^m
def mat(s):
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0; M[i, (i + 1) % 7] = s; M[i, (i - 1) % 7] = s
    return M

W1 = mat(U1)
den = 5.0 - U1 - U1 * U1
a = 1.0 / den; b = (1.0 - U1) / den; c = (1.0 + U1 - U1 * U1) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
m1 = float(p1 @ (W1 @ p1))
Cvals = []
for x in range(7):
    if p1[x] > 1e-15:
        K = p1 * W1[x, :] / m1
        Cvals.append((x, float(p1[x]), float(np.sum(K * K))))
    else:
        Cvals.append((x, 0.0, 0.0))
EC1 = sum(px * cv for x, px, cv in Cvals)
# p1 target = Eadj*ln(1/u1) = .13786050 (phase14); Lambda=mu/n
Lam1 = 0.2341128404981216
rho3_p1 = math.exp(-3.0 * Lam1 * LN1S - 3.0 * C_MIN)
vals_sorted = sorted(Cvals, key=lambda z: z[2])
print("p1 C values:", [(x, round(px, 6), round(cv, 8)) for x, px, cv in Cvals])
print("EC1", EC1, "Lambda1", Lam1, "rho3_p1", rho3_p1)

# p1^4: at prefix i=1 (x known, y1 known), three-step A/B multiplier = C(x2)C(x3)C(x4)
# p1^6: at prefix i=3, multiplier = C(x4)C(x5)C(x6). Maximum 1 when x2=x3=x4=5 (or 4..6).
maxprod = max(cv for x, px, cv in Cvals) ** 3
prob = max(px for x, px, cv in Cvals) ** 3
# probability of triple with max product (x=5 all): (p1[5])^3
triple_example = [(x, px, cv) for x, px, cv in Cvals if x == 5] * 3
p1_product = dict(C_values=Cvals, EC1=EC1, Lambda1=Lam1, rho3=rho3_p1,
                  max_C=1.0, max_three_step_multiplier=maxprod,
                  example_triple="x2=x3=x4=5 (C=1 each)",
                  example_probability=(float(p1[5]) ** 3),
                  ratio_to_rho3=maxprod / rho3_p1,
                  V1_fails_at_positive_prob_prefix=bool(maxprod > rho3_p1),
                  root_p1_3=None)
# root p1^3: E[C]^3
root_p1_3 = EC1 ** 3
p1_product["root_M_A_p1_3"] = root_p1_3
p1_product["root_M_A_p1_6"] = EC1 ** 3  # first block at root conditional expectation over x4..? root first 3 coords
p1_product["rho3_p1"] = rho3_p1
p1_product["root_ratio_p1_3"] = root_p1_3 / rho3_p1

# HxH analytic C sequence and multipliers (every 3-window product .587847...)
rH = 1.0 / 49.0 / (TH ** -3)  # not C; use phase14 H EC1
# from phase16 H row M_A=root EZ=.58784718
Hrow = [r for r in rows if r["name"] == "H_n3_u1"][0]
for _r in rows:
    if _r["name"] == "HxH_n6_u1":
        _r["block_root_M_A"] = Hrow["root_M_A"]
        _r["block_root_M_B"] = Hrow["root_M_B"]
        _r["block_ratio_A"] = Hrow["root_M_A"] / Hrow["rho3"]
        _r["block_ratio_B"] = Hrow["root_M_B"] / Hrow["rho3"]
        _r["note_n6"] = "root whole-product EZ/rho3 is not the three-step root multiplier; block root multiplier=.587847, block ratio=1"
HxH = dict(A_multiplier_all_windows=Hrow["root_M_A"], B_multiplier_all_windows=Hrow["root_M_B"],
           rho3=Hrow["rho3"], ratio=Hrow["root_M_A"] / Hrow["rho3"],
           note="H C-sequence [.587847,1,1] per block; HxH concatenation [.587847,1,1,.587847,1,1]; any three consecutive C product .587847; B likewise; V=1 saturates ratio 1 at all prefixes i=0,1,2,3.")

out = dict(c_min=C_MIN, ln_inv_u1=LN1S,
           root_table=rows,
           p1_product_failure=p1_product,
           HxH=HxH,
           theory=dict(
               A_operator="T_A V(pi)=E[C_{i+1}C_{i+2}C_{i+3}V(pi_{i+3})|pi]; iterating bounds E_q[prod C_j]=E[Z] (R_rep), not C_full.",
               B_operator="T_B V(pi)=E[q_{i+1}(Y)...q_{i+3}(Y) V(pi_{i+3})|pi]; q_j(Y_j) are conditional path probabilities, product over all steps =K_x(Y); iterating B at root gives C_full=E_q[prod q_j(Y_j)], hence R_full.",
               root_coincide="n=3 root: M_A=E[Z] and M_B=C_full (phase16 values); differ at p2/p1xp2/S62/S65/p*/S20.",
               canonical_potential="W_A(pi)=E[prod_{j>i}C_j|pi] satisfies T_A W_A=W_A (eigenvalue 1); scaled V=W_A/rho^{n-i} gives T_A V=rho^3 V exactly. Similarly W_B(pi)=E[prod_{j>i}q_j(Y_j)|pi] satisfies T_B W_B=W_B and scaled V=W_B/rho^{n-i}. Root W_A=E[Z], W_B=C_full; root/rho^n<=1 is equivalent to target. Thus Bellman LP with arbitrary V is not an independent shortcut: a super-solution with terminal>=1 and root<=1 is equivalent to the desired bound.",
               V1_failure="At p1^4 prefix i=1 and p1^6 prefix i=3 (x future all 5 => C=1 each) M_A=M_B=1>rho3_p1=.6097... positive probability; V=1 fails pointwise at intermediate prefixes while root passes. A state-dependent potential (e.g. canonical remaining-product scaled) is needed; existence of a normalized super-solution with root<=1 is equivalent to the target."))
with open(OUT / "01_bellman_multipliers.json", "w") as f:
    json.dump(out, f, indent=1)
print("p1 rho3", rho3_p1, "max triple", maxprod, "ratio", maxprod / rho3_p1,
      "example prob", p1[5] ** 3, "root p1^3", root_p1_3, "rho3", rho3_p1)
print("HxH", HxH)
