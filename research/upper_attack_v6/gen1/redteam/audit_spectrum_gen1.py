#!/usr/bin/env python3
"""Red-team audit script for theorist-spectrum Gen 1 Phase A proposal."""
import math
import numpy as np

THETA_C7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)

def rho_bcw3_eq(r0, r1, r2):
    # inf_{x > 0} (r0 + r1 x + r2 x^2) / x^{2/3}
    # derivative = 0 => 4 r2 x^2 + r1 x - 2 r0 = 0
    if r2 == 0:
        if r1 == 0:
            return float("inf")
        x = 2.0 * r0 / r1
    else:
        x = (-r1 + math.sqrt(r1 * r1 + 32.0 * r0 * r2)) / (8.0 * r2)
    val = (r0 + r1 * x + r2 * x * x) / (x ** (2.0 / 3.0))
    return val, x

def rho_bcw3_le(r0, r1, r2):
    val_eq, x_eq = rho_bcw3_eq(r0, r1, r2)
    if x_eq <= 1.0:
        return val_eq, x_eq
    return float(r0 + r1 + r2), 1.0

def rho_bcws_eq(s, r0, r1):
    q1 = 2.0 / s
    q0 = 1.0 - q1
    h2 = -(q0 * math.log(q0) + q1 * math.log(q1))
    return math.exp(h2 + q0 * math.log(r0) + q1 * math.log(r1))

def rho_bcws_le(s, r0, r1):
    # If r1/(r0+r1) <= 2/s, uniform achieves mean weight <= 2 => rho = r0 + r1
    if r1 * s <= 2 * (r0 + r1):
        return float(r0 + r1)
    return rho_bcws_eq(s, r0, r1)

print("=== 1. Audit of ALL Table Rows in gen1/spectrum/gen1_proposal.md ===")
rows = [
    ("C5[K2b]", 2, 5, 3, (2, 2, 1)),
    ("C5[K2b]", 2, 5, 3, (2, 1, 2)),
    ("C5[K2b]", 2, 5, 4, (3, 2)),
    ("C5[K2b]", 2, 5, 3, (1, 3, 1)),
    ("C7",      1, 4, 4, (3, 1)),
    ("C7[K2b]", 2, 7, 3, (4, 2, 1)),
    ("C7[K2b]", 2, 7, 3, (3, 2, 2)),
    ("C7[K2b]", 2, 7, 3, (2, 4, 1)),
    ("C7[K2b]", 2, 7, 4, (4, 3)),
    ("C7[K2b]", 2, 7, 5, (3, 4)),
    ("C7[K2b]", 2, 7, 3, (2, 3, 2)),
    ("C7[K3b]", 3, 11, 3, (3, 5, 3)),
    ("C7[K3b]", 3, 11, 3, (4, 2, 5)),
]

for g, b, mr, s, tup in rows:
    if s == 3:
        r0, r1, r2 = tup
        veq, xeq = rho_bcw3_eq(r0, r1, r2)
        vle, xle = rho_bcw3_le(r0, r1, r2)
        r1_ok = (3 * r0 >= mr)
        r2_ok = (2 * r0 + r1 >= mr)
        r3_ok = (2 * r1 + r2 + min(2 * r0, 2 * r2) >= mr)
        status = []
        if not r1_ok: status.append(f"KILL_R1(3r0={3*r0}<{mr})")
        if not r2_ok: status.append(f"KILL_R2(2r0+r1={2*r0+r1}<{mr})")
        if not r3_ok: status.append(f"KILL_R3({2*r1+r2+min(2*r0,2*r2)}<{mr})")
        st = ", ".join(status) if status else "SURVIVES_R1-R3"
        print(f"{g:8s} BCW3{tup} | eq/b={veq/b:.6f} (x*={xeq:.3f}) | le/b={vle/b:.6f} | {st}")
    else:
        r0, r1 = tup
        veq = rho_bcws_eq(s, r0, r1)
        vle = rho_bcws_le(s, r0, r1)
        r1_ok = (3 * r0 >= mr)
        r3_ok = ((s - 1) * r1 >= mr)
        status = []
        if not r1_ok: status.append(f"KILL_R1(3r0={3*r0}<{mr})")
        if not r3_ok: status.append(f"KILL_R3({(s-1)*r1}<{mr})")
        st = ", ".join(status) if status else "SURVIVES_R1-R3"
        print(f"{g:8s} BCW{s}{tup} | eq/b={veq/b:.6f} | le/b={vle/b:.6f} | {st}")

print("\n=== 2. Asymptotic minimum of rho/b on C7[K_b] subject ONLY to R1+R2+R3 ===")
# Continuous scaling: alpha0 = r0/m, alpha1 = r1/m, alpha2 = r2/m where m = 3.5*b
# Constraints: 3*a0 >= 1, 2*a0 + a1 >= 1, 2*a1 + a2 + min(2*a0, 2*a2) >= 1, a0+a1+a2 >= 1
best_bcw3 = (1e9, None)
for a0 in np.linspace(1/3, 1.5, 140):
    for a1 in np.linspace(max(0.0, 1.0 - 2*a0), 1.5, 150):
        for a2 in np.linspace(0.01, 1.5, 150):
            if a0 + a1 + a2 < 1.0 - 1e-12:
                continue
            if 2*a1 + a2 + min(2*a0, 2*a2) < 1.0 - 1e-12:
                continue
            val, x = rho_bcw3_eq(a0, a1, a2)
            rate = 3.5 * val
            if rate < best_bcw3[0]:
                best_bcw3 = (rate, (a0, a1, a2, x))
print(f"Best continuous BCW3 rate (with R1+R2+R3): {best_bcw3[0]:.6f} at a=(a0,a1,a2,x)={tuple(round(v,4) for v in best_bcw3[1])}")

# Check BCW_s continuous scaling: a0 >= 1/3, a1 >= 1/(s-1), a0+a1 >= 1
for s in [3, 4, 5, 6, 8, 10]:
    a0 = 1.0 / 3.0
    a1 = max(1.0 / (s - 1), 1.0 - a0)
    # Wait: could a0 > 1/3 or a1 > 1/(s-1) reduce rho? rho is strictly increasing in a0, a1!
    # Wait: we need a0 >= 1/3, a1 >= 1/(s-1), a0+a1 >= 1.
    best_s = (1e9, None)
    for a0 in np.linspace(1/3, 1.0, 500):
        a1 = max(1.0 / (s - 1), 1.0 - a0)
        rate = 3.5 * rho_bcws_eq(s, a0, a1)
        if rate < best_s[0]:
            best_s = (rate, (a0, a1))
    print(f"Best continuous BCW_{s} rate (with R1+R3): {best_s[0]:.6f} at (a0,a1)=({best_s[1][0]:.4f}, {best_s[1][1]:.4f})")
