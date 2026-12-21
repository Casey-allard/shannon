#!/usr/bin/env python3
"""Phase 11 (c7-e-w3): refutation of the binary-entropy bound on global minimizers.

Target M(p)=sum p_x h_bin(p_x/m_n)-n Lambda_n ln(1/s)>=c n is FALSE for all
window global minimizers:
  * uniform stationary p=7^{-n} at s=u1 is a global minimizer in the u1 face
    (ker R_n cap Delta); M_unif=h((1+2u1)^{-n})-n*(2u1/(1+2u1))*ln(1/u1) is
    negative for every n>=2 (n=2: -0.0868325; n=3: -0.5902504; n=4: -1.039214).
  * H^{ox m} at u1 (uniform on the direct product of m hyperplanes H, n=3m) is
    a face vertex for every m (box-character rank product) and a global
    minimizer; r_x=(theta^3/49)^m constant, M=h(r)-3m*Lambda_H*ln(1/u1),
    negative for all m>=2 (m=2 n=6: -0.2130775; m=3 n=9: ...).
So even restricting to vertices cannot save the binary bound. h_1=-t ln t also
fails already at H n=3. Actual row entropy H(Y|X) (not binary lower bound)
remains the correct object; nDelta>0 at these points.
Outputs outputs/02_binary_bound_refutation.json.
"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
LN = math.log(1.0 / U1)


def hbin(t):
    if t <= 0 or t >= 1:
        return 0.0
    return -t * math.log(t) - (1 - t) * math.log(1 - t)


def h1(t):
    return -t * math.log(t)


# uniform stationary at u1
w = 1.0 + 2.0 * U1
Lam_u = 2.0 * U1 / w
uniform = []
for n in range(1, 9):
    r = w ** (-n)
    target = n * Lam_u * LN
    Hb = hbin(r)
    H1 = h1(r)
    uniform.append(dict(n=n, r=r, Hb=Hb, H1=H1, target=target,
                        M=Hb - target, c=(Hb - target) / n,
                        M_h1=H1 - target,
                        uniform_is_global_at_u1=True))
    print("uniform n", n, "r", round(r, 6), "M", round(Hb - target, 6), "c", round((Hb - target) / n, 6))

# H^{ox m} at u1: H vertex; r constant = rH^m, n=3m
rH = (1.0 / 49.0) / (TH ** -3)
LamH = 0.25474932103706677
direct = []
for m in range(1, 6):
    n = 3 * m
    r = rH ** m
    target = n * LamH * LN
    Hb = hbin(r)
    H1 = h1(r)
    direct.append(dict(m=m, n=n, r=r, Hb=Hb, H1=H1, target=target,
                       M=Hb - target, c=(Hb - target) / n,
                       actual_nDelta=0.0 + n * ((2.0 / 3.0) * math.log(7.0) - math.log(TH)) / n * 1.0,
                       M_h1=H1 - target,
                       note="H^{ox m} uniform direct sum vertex at u1; actual nDelta=m*3*delta0=m*0.2940346354>0 but binary lower bound M fails for m>=2"))
    print("H^m m", m, "n", n, "r", round(r, 6), "M", round(Hb - target, 6), "c", round((Hb - target) / n, 6))

# verify H n=3 box-character rank on support H: 125x49 matrix
B = [0, 1, 2, 5, 6]  # {0,+-1,+-2} mod7: +-1=1,6; +-2=2,5
Hidx = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
                 if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
coordsH = np.array([(i // 49, (i // 7) % 7, i % 7) for i in Hidx])
rows = np.array([(k0, k1, k2) for k0 in B for k1 in B for k2 in B])
omega = np.exp(2j * np.pi / 7.0)
Mmat = np.zeros((125, 49), dtype=complex)
for a, k in enumerate(rows):
    for b, x in enumerate(coordsH):
        Mmat[a, b] = omega ** (int(k[0]) * int(x[0]) + int(k[1]) * int(x[1]) + int(k[2]) * int(x[2]))
rank = int(np.linalg.matrix_rank(Mmat, tol=1e-8))
print("rank of box-character matrix on H:", rank, "of 49")

out = dict(constants=dict(u1=U1, theta=TH, Lambda_uniform=Lam_u, Lambda_H=LamH, rH=rH),
           uniform_stationary=uniform, H_direct_sum_vertices=direct,
           H_box_rank=rank, H_vertex=(rank == 49),
           refutation="M_uniform(u1,n)<0 for all n>=2; M(H^{ox m},u1)<0 for all m>=2; both are global minimizers (uniform in face; H^{ox m} face vertex by tensor rank).")
with open(OUT / "02_binary_bound_refutation.json", "w") as f:
    json.dump(out, f, indent=1)
print("H vertex rank full:", rank == 49)
