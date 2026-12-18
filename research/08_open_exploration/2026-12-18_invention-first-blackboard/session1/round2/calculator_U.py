#!/usr/bin/env python3
"""Round-2 calculator: exact umbrella certificates for U(C7).

Run:
    python3 calculator_U.py

The checks use only the A-D8 definition:
  a in U(C7) if a_i = |<u_i,c>|^2 for unit vectors u_0,...,u_6,c
  and <u_i,u_j>=0 whenever i-j in {+-2,+-3} mod 7.

Unit vectors are written as rows of numpy arrays in the standard bases.
All reported residual magnitudes are float64; the construction itself is exact.
"""

import math
from fractions import Fraction

import numpy as np
from scipy.optimize import minimize

C10 = [(0, 2), (0, 4), (1, 0), (2, 3), (2, 5), (3, 1), (4, 3), (4, 5), (5, 1), (6, 6)]
theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
print("theta = %.16f" % theta)
print("uniform a_i=1/theta = %.16f" % (1.0 / theta))


def L_of_a(a, code):
    return sum(a[x] * a[y] for x, y in code)


def forbidden_pair(i, j):
    return (j - i) % 7 in (2, 3, 4, 5)


def check_umbrella(name, u, c, expected_a=None):
    u = np.asarray(u, dtype=float)
    c = np.asarray(c, dtype=float)
    assert u.shape == (7, u.shape[1]) and c.shape == (u.shape[1],)
    norm_res = max(abs(np.linalg.norm(c) - 1.0), max(abs(np.linalg.norm(x) - 1.0) for x in u))
    orth_res = 0.0
    for i in range(7):
        for j in range(i + 1, 7):
            if forbidden_pair(i, j):
                orth_res = max(orth_res, abs(float(u[i] @ u[j])))
    a = np.array([float((u[i] @ c) ** 2) for i in range(7)])
    print("[%s] max ||unit|| residual = %.3g" % (name, norm_res))
    print("[%s] max forbidden-orthogonality residual = %.3g" % (name, orth_res))
    print("[%s] a = %s" % (name, np.array2string(a, precision=16)))
    if expected_a is not None:
        print("[%s] max |a-expected| = %.3g" % (name, float(np.max(np.abs(a - np.asarray(expected_a, dtype=float))))))
    return a


# ---------------------------------------------------------------------------
# 1. C10: a^{(p)} = (0,0,p,p,1-p,1-p,0), p in [0,1], gives L_C = 1.
#    Explicit umbrella (p=1/2) in R^5:
#      c=(e1+e2)/sqrt(2), (u0,...,u6)=(e3,e4,e1,e1,e2,e2,e5).
# ---------------------------------------------------------------------------
print("\n=== C10 umbrella (p=1/2) ===")
e5 = np.eye(5)
c10 = (e5[0] + e5[1]) / math.sqrt(2.0)
u10 = np.array([e5[2], e5[3], e5[0], e5[0], e5[1], e5[1], e5[4]])
a10 = check_umbrella("C10 p=1/2", u10, c10, [0, 0, 0.5, 0.5, 0.5, 0.5, 0])
print("L_C10(p=1/2) = %.16f" % L_of_a(a10, C10))
# exact rational value
a10_exact = [Fraction(0), Fraction(0), Fraction(1, 2), Fraction(1, 2),
             Fraction(1, 2), Fraction(1, 2), Fraction(0)]
print("L_C10 exact (Fractions) =", sum(a10_exact[x] * a10_exact[y] for x, y in C10))
# General p: same c with (sqrt(p),sqrt(1-p),0,0,0) and same u's.
for p in (0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0):
    cc = math.sqrt(p) * e5[0] + math.sqrt(1.0 - p) * e5[1]
    ap = np.array([float((u10[i] @ cc) ** 2) for i in range(7)])
    assert abs(L_of_a(ap, C10) - 1.0) < 1e-14
print("general p family: L_C10(p)=1 for p=0,0.1,0.25,0.5,0.75,0.9,1")

# Uniform point value
a_uniform = np.full(7, 1.0 / theta)
print("L_C10(uniform) = %.16f" % L_of_a(a_uniform, C10))
print("10/theta^2      = %.16f" % (10.0 / theta ** 2))
print("1 - 10/theta^2  = %.16f" % (1.0 - 10.0 / theta ** 2))

# ---------------------------------------------------------------------------
# 2. n=1 triple {0,2,4}: u_i=e_i in R^7 (all mutually orthogonal!),
#    c=(e0+e2+e4)/sqrt(3). Then a0=a2=a4=1/3 and L=a0+a2+a4=1.
# ---------------------------------------------------------------------------
print("\n=== n=1 triple {0,2,4} ===")
e7 = np.eye(7)
c3 = (e7[0] + e7[2] + e7[4]) / math.sqrt(3.0)
a3 = check_umbrella("triple", e7, c3, [1 / 3, 0, 1 / 3, 0, 1 / 3, 0, 0])
print("L_triple = %.16f" % (a3[0] + a3[2] + a3[4]))
print("uniform value 3/theta = %.16f; premium = %.16f" %
      (3.0 / theta, 1.0 - 3.0 / theta))

# ---------------------------------------------------------------------------
# 3. One-word code {0}: u_i=e_i, c=e0 gives a=(1,0,...,0), L=a0=1.
# ---------------------------------------------------------------------------
print("\n=== one-word code {0} ===")
a1 = check_umbrella("oneword", e7, e7[0], [1, 0, 0, 0, 0, 0, 0])
print("L_oneword = %.16f" % a1[0])
print("uniform value 1/theta = %.16f; premium = %.16f" %
      (1.0 / theta, 1.0 - 1.0 / theta))

# ---------------------------------------------------------------------------
# 4. Optional numerical handle optimization inside the fixed C10 representation.
#    Here c is unconstrained z in R^5 normalized; all such points are feasible
#    umbrellas automatically. This is corroboration only; the proof is above.
# ---------------------------------------------------------------------------
print("\n=== numerical handle search in the fixed C10 5D representation ===")


def value_handle(z):
    z = np.asarray(z, dtype=float)
    c = z / np.linalg.norm(z)
    y = u10 @ c
    a = y * y
    return L_of_a(a, C10)


rng = np.random.default_rng(7)
best_random = (-1.0, None)
for _ in range(200000):
    z = rng.normal(size=5)
    v = value_handle(z)
    if v > best_random[0]:
        best_random = (v, z.copy())
print("200000 random handles: best L = %.16f" % best_random[0])

best_local = (-1.0, None)
for _ in range(50):
    z0 = rng.normal(size=5)
    res = minimize(lambda z: -value_handle(z), z0, method="L-BFGS-B",
                   options={"maxiter": 2000, "ftol": 1e-15, "gtol": 1e-12})
    v = value_handle(res.x)
    if v > best_local[0]:
        best_local = (v, res.x.copy())
c_best = best_local[1] / np.linalg.norm(best_local[1])
y_best = u10 @ c_best
print("50 L-BFGS-B starts: best L = %.16f" % best_local[0])
print("  best a =", np.array2string(y_best * y_best, precision=16))
print("  ||c|| = %.16f" % np.linalg.norm(c_best))
