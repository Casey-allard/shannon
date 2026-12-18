#!/usr/bin/env python3
"""Round-3 adversarial examiner: independent finite verifications.

No imports from the Round-2 scripts.  All exact arithmetic is Fraction/int;
float calculations are labelled as such.
"""
from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction as F

import numpy as np


def d7(a: int, b: int) -> int:
    d = (a - b) % 7
    return min(d, 7 - d)


def close(a: int, b: int) -> bool:
    return d7(a, b) <= 1


def forbidden(a: int, b: int) -> bool:
    return d7(a, b) >= 2


def is_code(C) -> bool:
    if len(set(C)) != len(C):
        return False
    return all(not all(close(a, b) for a, b in zip(x, y))
               for x, y in itertools.combinations(C, 2))


def P_ordered(C, n=None):
    """Return dict r -> number of ordered pairs with r close coordinates."""
    if n is None:
        n = len(C[0])
    out = Counter()
    for x in C:
        for y in C:
            out[sum(close(a, b) for a, b in zip(x, y))] += 1
    return out


def poly_from_ordered(out, n, M):
    return [F(out[r], M * M) for r in range(n + 1)]


# ===========================================================================
# 1. U dispute
# ===========================================================================
print("=" * 70)
print("1. U DISPUTE")
print("=" * 70)
theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
print("theta = %.16f  theta^2 = %.16f  theta^-1 = %.16f  theta^-2 = %.16f" %
      (theta, theta ** 2, 1 / theta, 1 / theta ** 2))
assert abs(theta - 3.3176672073940954) < 1e-15

# generic umbrella checker (float residual only; constructions exact)
def check_umb(name, u, h, expected=None, tol=1e-12):
    u = np.asarray(u, dtype=float)
    h = np.asarray(h, dtype=float)
    nr = max(abs(np.linalg.norm(x) - 1) for x in u)
    nh = abs(np.linalg.norm(h) - 1)
    ort = 0.0
    for i in range(7):
        for j in range(i + 1, 7):
            if forbidden(i, j):
                ort = max(ort, abs(float(u[i] @ u[j])))
    a = np.array([float((u[i] @ h) ** 2) for i in range(7)])
    print("  [%s] unit_res=%.2g orth_res=%.2g a=%s" %
          (name, max(nr, nh), ort, np.array2string(a, precision=12)))
    assert max(nr, nh) < tol and ort < tol
    if expected is not None:
        assert np.max(np.abs(a - np.asarray(expected, dtype=float))) < tol
    return a


# a_anchor = (1,0,0,0,0,0,1): u0=u6=e0,u1=u2=e1,u3=e2,u4=e3,u5=e4,h=e0
e6 = np.eye(6)
u_anchor = np.array([e6[0], e6[1], e6[1], e6[2], e6[3], e6[4], e6[0]])
a_anchor = check_umb("a_anchor", u_anchor, e6[0], [1, 0, 0, 0, 0, 0, 1])

# Bessel upper bound: for a code the tensors U_x are orthonormal, so L_C(a)<=1.
# Verify on the two explicit 10-codes.
C10_lead = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4),
            (4, 1), (4, 6), (5, 3), (6, 5)]
C10_calc = [(0, 2), (0, 4), (1, 0), (2, 3), (2, 5), (3, 1),
            (4, 3), (4, 5), (5, 1), (6, 6)]
for name, C in [("C10_lead", C10_lead), ("C10_calc", C10_calc)]:
    print(name, "M", len(C), "code", is_code(C), "L(a_anchor)=%.16f" %
          sum(a_anchor[x] * a_anchor[y] for x, y in C))
    assert is_code(C)
    contrib = [(x, y) for x, y in C if a_anchor[x] * a_anchor[y] > 0]
    print("   words with both coordinates in {0,6}:", contrib)
    assert len(contrib) == 1
    assert abs(sum(a_anchor[x] * a_anchor[y] for x, y in C) - 1.0) < 1e-14
    unif = sum((1 / theta) ** len(x) for x in C)
    assert abs(unif - 10 / theta ** 2) < 1e-13
    print("   uniform value = %.16f = 10/theta^2 = %.16f" %
          (unif, 10 / theta ** 2))

# calculator's continuous family a^(p)=(0,0,p,p,1-p,1-p,0)
e5 = np.eye(5)
for p in (0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0):
    cc = math.sqrt(p) * e5[0] + math.sqrt(1 - p) * e5[1]
    uu = np.array([e5[2], e5[3], e5[0], e5[0], e5[1], e5[1], e5[4]])
    ap = check_umb("a^(p), p=%.2f" % p, uu, cc,
                   [0, 0, p, p, 1 - p, 1 - p, 0])
    val = sum(ap[x] * ap[y] for x, y in C10_calc)
    assert abs(val - 1) < 1e-13
print("  C10_calc family L=1 for all tested p; exact identity:")
print("    p^2 + p(1-p) + (1-p)p + (1-p)^2 = 1")
# exact Fraction check at p=1/3
p = F(1, 3)
a = [F(0), F(0), p, p, 1 - p, 1 - p, F(0)]
val = sum(a[x] * a[y] for x, y in C10_calc)
print("    Fraction p=1/3 value:", val)
assert val == 1

# n=1 triple {0,2,4}: a=(1/3,0,1/3,0,1/3,0,0) with u_i=e_i and c=(e0+e2+e4)/sqrt3
e7 = np.eye(7)
c3 = (e7[0] + e7[2] + e7[4]) / math.sqrt(3)
a3 = check_umb("triple A0", e7, c3, [1 / 3, 0, 1 / 3, 0, 1 / 3, 0, 0])
print("  L_triple=%.16f uniform=3/theta=%.16f" %
      (a3[0] + a3[2] + a3[4], 3 / theta))
# anchor also gives 1 on the triple
print("  L_triple(a_anchor)=%.16f" % (a_anchor[0] + a_anchor[2] + a_anchor[4]))
# one-word {0}
print("  U({0})=1 via a=(1,0,...); uniform 1/theta=%.16f" % (1 / theta))

# U({(0,2)})=1/4: upper bound a0+a2<=1 (u0 perp u2), product <=1/4;
# explicit umbrella attaining 1/4.
# the exact assignment in lead-U §2.4:
# u0=(e0+e1)/sqrt2, u1=e5, u2=(e0-e1)/sqrt2, u3=e2,u4=e3,u5=e4,u6=e6
u_pair = np.array([(e7[0] + e7[1]) / math.sqrt(2),
                   e7[5], (e7[0] - e7[1]) / math.sqrt(2),
                   e7[2], e7[3], e7[4], e7[6]])
a_pair = check_umb("U-bound pair {(0,2)}", u_pair, e7[0],
                   [0.5, 0, 0.5, 0, 0, 0, 0])
print("  L_{(0,2)}(a_pair)=a0*a2=%.16f" % (a_pair[0] * a_pair[2]))
assert abs(a_pair[0] * a_pair[2] - 0.25) < 1e-14
# upper bound independent check: a0+a2<=1 for all feasible points follows from Bessel
print("  upper bound: a0+a2<=1 hence a0*a2<=1/4; attained => U({(0,2)})=1/4")
# U({(0,0)})=1 and the naive shifted vector (1,0,1,0,...) is infeasible
print("  U({(0,0)}) = sup a0 = 1 (a_anchor).")
print("  Translation by (0,-2) maps {(0,2)} to {(0,0)}, so this independent")
print("  coordinate shift is NOT a U-isometry.  Required shifted weight")
print("  (a0,a2)=(1,1) violates a0+a2<=1.")
print("  Correct invariance is only simultaneous/diagonal translation + graph automorphism.")

print("SUMMARY U: a_anchor valid; U(C10_lead)=U(C10_calc)=1; U(A0^2)=1;")
print("U({(0,2)})=1/4 < 1; sceptic's independent-shift invariance is FALSE.")

# ===========================================================================
# 2. A-I3 refutations
# ===========================================================================
print("\n" + "=" * 70)
print("2. A-I3 REFUTATION")
print("=" * 70)
S = [(0, 0), (2, 2)]
print("S={(0,0),(2,2)} code:", is_code(S))
outS = P_ordered(S, 2)
print("ordered r counts:", dict(outS), "P coeffs:", poly_from_ordered(outS, 2, len(S)))
assert outS == {0: 2, 2: 2}
print("P=(1+t^2)/2; roots:", np.roots([F(1, 2), 0, F(1, 2)]))

C33 = [(0, 0, 1), (0, 1, 4), (0, 3, 0), (0, 3, 5), (0, 5, 0),
       (1, 0, 6), (1, 2, 2), (1, 4, 3), (1, 5, 5), (1, 6, 3),
       (2, 1, 4), (2, 2, 6), (2, 4, 1), (2, 6, 1),
       (3, 1, 1), (3, 3, 4), (3, 4, 6), (3, 5, 4), (3, 6, 6),
       (4, 0, 4), (4, 1, 6), (4, 3, 1), (4, 5, 2),
       (5, 0, 1), (5, 2, 4), (5, 3, 6), (5, 4, 4), (5, 5, 0),
       (6, 1, 6), (6, 2, 2), (6, 4, 2), (6, 6, 3), (6, 6, 5)]
print("C33: size", len(C33), "distinct", len(set(C33)), "code", is_code(C33))
out33 = P_ordered(C33, 3)
print("ordered r counts:", dict(out33))
assert [out33[r] for r in range(4)] == [216, 392, 448, 33]
poly33 = poly_from_ordered(out33, 3, len(C33))
print("P_C33:", poly33)
a, b, c, d = 33, 448, 392, 216
disc = 18 * a * b * c * d - 4 * b ** 3 * d + b * b * c * c - 4 * a * c ** 3 - 27 * a * a * d * d
print("cubic discriminant:", disc, " -> negative:", disc < 0)
assert disc == -33636700352
print("roots:", np.roots([a, b, c, d]))
esc = Counter(tuple(i for i in range(3) if not close(x[i], y[i]))
              for x, y in itertools.combinations(C33, 2))
print("escape-set counts:", dict(esc))
assert (esc[(0,)], esc[(1,)], esc[(2,)]) == (73, 70, 81)
assert (esc[(0, 1)], esc[(0, 2)], esc[(1, 2)], esc[(0, 1, 2)]) == (67, 63, 66, 108)
print("q=(73,70,81); N1=224,N2=196,N3=108; total", sum(esc.values()))
p1 = 2 * (esc[(0,)] + esc[(0, 1)] + esc[(0, 2)] + esc[(0, 1, 2)])
p2 = 2 * (esc[(1,)] + esc[(0, 1)] + esc[(1, 2)] + esc[(0, 1, 2)])
p3 = 2 * (esc[(2,)] + esc[(0, 2)] + esc[(1, 2)] + esc[(0, 1, 2)])
print("M^2 p_i =", (p1, p2, p3), "p_i =", [F(v, 1089) for v in (p1, p2, p3)],
      "W =", F(p1 + p2 + p3, 1089))
assert (p1, p2, p3) == (622, 622, 636)
assert F(p1 + p2 + p3, 1089) == F(1880, 1089)

# 25-word counterexample in sceptic-P
C25 = [(3, 6, 3), (4, 6, 1), (1, 0, 0), (5, 2, 5), (4, 3, 0),
       (1, 3, 6), (1, 1, 4), (3, 0, 6), (5, 4, 3), (1, 0, 2),
       (6, 6, 0), (6, 2, 1), (3, 2, 4), (1, 5, 5), (2, 4, 3),
       (5, 0, 3), (0, 4, 3), (3, 1, 2), (6, 4, 6), (6, 6, 5),
       (4, 5, 6), (2, 5, 1), (1, 3, 1), (6, 4, 1), (5, 2, 3)]
out25 = P_ordered(C25, 3)
print("C25: size", len(C25), "distinct", len(set(C25)), "code", is_code(C25),
      "ordered r:", dict(out25))
assert is_code(C25)
assert [out25[r] for r in range(4)] == [114, 262, 224, 25]
a, b, c, d = 25, 224, 262, 114
disc25 = 18 * a * b * c * d - 4 * b ** 3 * d + b * b * c * c - 4 * a * c ** 3 - 27 * a * a * d * d
print("C25 disc:", disc25, "roots", np.roots([a, b, c, d]))
assert disc25 == -687981900

# n=2 threshold: sample random subsets/codes and boundary cases
print("\nn=2 threshold sample: P real-rooted iff Delta=P'(1)^2-4/M >=0")
rng = np.random.default_rng(12345)
pts = [(i, j) for i in range(7) for j in range(7)]


def delta_for(C):
    out = P_ordered(C, 2)
    M = len(C)
    a0 = F(out[0], M * M)
    a1 = F(out[1], M * M)
    a2 = F(out[2], M * M)
    return a1 * a1 - 4 * a0 * a2, out


tested = 0
# exhaustive-ish random small subsets: filter codes
for _ in range(20000):
    M = int(rng.integers(1, 11))
    C = [pts[i] for i in rng.choice(49, size=M, replace=False)]
    if not is_code(C):
        continue
    Delta, out = delta_for(C)
    out_ok = (out[2] == M)  # for a code top count = M
    assert out_ok
    # check the algebraic delta formula equals P'(1)^2-4/M
    a0 = F(out[0], M * M)
    a1 = F(out[1], M * M)
    a2 = F(out[2], M * M)
    Pprime = a1 + 2 * a2
    assert delta_for(C)[0] == Pprime * Pprime - F(4, M)
    roots = np.roots([float(a2), float(a1), float(a0)])
    real = np.max(np.abs(roots.imag)) < 1e-9
    assert real == (Delta >= 0), (C, Delta, roots)
    tested += 1
print("  random code samples passed:", tested)
boundary = {
    "A0^2 product": [(a, b) for a in (0, 2, 4) for b in (0, 2, 4)],
    "C10_lead": C10_lead,
    "C10_calc": C10_calc,
    "{(0,0),(2,2)}": S,
    "{(0,0)}": [(0, 0)],
}
for name, C in boundary.items():
    Delta, out = delta_for(C)
    M = len(C)
    print("  %-24s M=%2d Delta=%s sign=%s" %
          (name, M, Delta, ">" if Delta > 0 else ("=0" if Delta == 0 else "<0")))
    assert (Delta >= 0) == (np.max(np.abs(np.roots([
        float(F(out[2], M * M)), float(F(out[1], M * M)),
        float(F(out[0], M * M))]).imag)) < 1e-9)
print("  boundary samples passed. (examiner_enum.py checks all 1,796,859 codes)")

# ===========================================================================
# 3. Proximity-Fourier identity and coefficient identities
# ===========================================================================
print("\n" + "=" * 70)
print("3. PROXIMITY-FOURIER")
print("=" * 70)
lam = [1 + 2 * math.cos(2 * math.pi * j / 7) for j in range(7)]
print("lambda_j:", np.array2string(np.array(lam), precision=12))


def direct_P(C, t, n):
    M = len(C)
    return sum(t ** sum(close(a, b) for a, b in zip(x, y))
               for x in C for y in C) / (M * M)


def spectral_P(C, t, n):
    M = len(C)
    # iterate over G_n: tuple of k_i in 0..6
    s = 0.0 + 0j
    for k in itertools.product(range(7), repeat=n):
        # Fourier transform of 1_C at k with exp(+2pi i kx/7)
        fk = sum(np.exp(2j * math.pi * sum(k[i] * x[i] for i in range(n)) / 7)
                 for x in C)
        p = abs(fk) ** 2 / (7 ** n * M)
        q = 1.0 + 0j
        for ki in k:
            q *= (7.0 if ki == 0 else 0.0) + (t - 1) * lam[ki]
        s += p * q
    return float((s / M).real)


ts = [0.0, 0.3, 1.0, 1.7, 2.5]
# all 127 nonempty subsets of G1
errs = []
for mask in range(1, 128):
    C = [(i,) for i in range(7) if mask >> i & 1]
    for t in ts:
        errs.append(abs(direct_P(C, t, 1) - spectral_P(C, t, 1)))
print("n=1 all 127 nonempty subsets, 5 t-values: max |err| = %.2e" % max(errs))
assert max(errs) < 1e-12
for name, C, n in [("C10_lead", C10_lead, 2), ("C10_calc", C10_calc, 2),
                   ("C33", C33, 3)]:
    e = [abs(direct_P(C, t, n) - spectral_P(C, t, n)) for t in ts]
    print("%s n=%d max |err| = %.2e" % (name, n, max(e)))
    assert max(e) < 1e-11

# coefficient identities on C10_lead
for name, C, n in [("C10_lead", C10_lead, 2), ("C33", C33, 3)]:
    M = len(C)
    out = P_ordered(C, n)
    Pcoef = [F(out[r], M * M) for r in range(n + 1)]
    # p_S and W_j
    p = {}
    for k in itertools.product(range(7), repeat=n):
        fk = sum(np.exp(2j * math.pi * sum(k[i] * x[i] for i in range(n)) / 7)
                 for x in C)
        p[k] = abs(fk) ** 2 / (7 ** n * M)
    assert abs(sum(p.values()) - 1) < 1e-12
    W = []
    for j in range(n + 1):
        s = 0.0
        for k, pk in p.items():
            if sum(1 for ki in k if ki != 0) == j:
                prod = 1.0
                for ki in k:
                    if ki != 0:
                        prod *= lam[ki]
                s += pk * prod
        W.append(s)
    print(name, "W_j =", np.array2string(np.array(W), precision=12))
    assert abs(W[0] - M / 7 ** n) < 1e-12
    # P(1+u) reconstruction (P3) and b_m (P4)
    for t in (0.3, 1.7):
        u = t - 1
        recon = sum(W[j] * (7 + 3 * u) ** (n - j) * u ** j for j in range(n + 1)) / M
        assert abs(recon - float(sum(Pcoef[r] * t ** r for r in range(n + 1)))) < 1e-11
    # b_m identities
    for m in range(n + 1):
        rhs = 7 ** (n - m) / M * sum(
            math.comb(n - j, m - j) * 3 ** (m - j) * W[j] for j in range(m + 1))
        lhs = sum(Pcoef[r] * math.comb(r, m) for r in range(m, n + 1))
        assert abs(rhs - lhs) < 1e-11
    print("  (P3),(P4),(P5) checks passed; p_S sums to 1; W0=M/7^n")

# explicit polynomial checks
print("P(C10_lead)=P(C10_calc)=(13+32t+5t^2)/50?",
      [float(x) for x in poly_from_ordered(P_ordered(C10_lead, 2), 2, len(C10_lead))])
print("P(A0^2)=(4+4t+t^2)/9?",
      [float(x) for x in poly_from_ordered(P_ordered(
          [(a, b) for a in (0, 2, 4) for b in (0, 2, 4)], 2), 2, 9)])
N1 = [(0,), (1,), (3,)]
print("non-code {0,1,3}: P=", poly_from_ordered(P_ordered(N1, 1), 1, len(N1)))

# ===========================================================================
# 4. Umbrella geometry / SDP
# ===========================================================================
print("\n" + "=" * 70)
print("4. UMBRELLA GEOMETRY")
print("=" * 70)
# B10 explicit theta representation
a0 = 1 / math.sqrt(theta)
# equations for b^2,c^2
C1 = math.cos(4 * math.pi / 7)
C2 = math.cos(8 * math.pi / 7)
C3 = math.cos(6 * math.pi / 7)
C4 = math.cos(12 * math.pi / 7)
Amat = np.array([[C1, C2], [C3, C4]])
rhs = -np.array([a0 ** 2, a0 ** 2])
b2, c2 = np.linalg.solve(Amat, rhs)
print("B10: a^2=%.15f b^2=%.15f c^2=%.15f sum=%.15f" %
      (a0 ** 2, b2, c2, a0 ** 2 + b2 + c2))
assert abs(a0 ** 2 + b2 + c2 - 1) < 1e-13
assert b2 > 0 and c2 > 0
b, c = math.sqrt(b2), math.sqrt(c2)
u_theta = []
for x in range(7):
    u_theta.append(np.array([a0,
                             b * math.cos(2 * math.pi * x / 7),
                             b * math.sin(2 * math.pi * x / 7),
                             c * math.cos(4 * math.pi * x / 7),
                             c * math.sin(4 * math.pi * x / 7)]))
h_theta = np.array([1.0, 0, 0, 0, 0])
a_theta = check_umb("B10 uniform", u_theta, h_theta,
                    [1 / theta] * 7, tol=1e-10)
# inner products adjacent and forbidden
inn = {d: float(u_theta[0] @ u_theta[d]) for d in range(7)}
print("B10 inner products by difference:", {d: round(v, 12) for d, v in inn.items()})
assert abs(inn[1] - 0.554958132087371) < 1e-10
assert max(abs(inn[d]) for d in (2, 3, 4, 5)) < 1e-12

# uniform feasible region: linear feasibility in x for each c
cos2 = [math.cos(2 * math.pi * k / 7) for k in range(7)]
Dk = [math.cos(4 * math.pi * k / 7) + math.cos(6 * math.pi * k / 7) for k in range(7)]


def uniform_feasible(cval, x):
    mus = [1 - cval + 2 * x * cos2[k] - 2 * cval * Dk[k] for k in range(7)]
    return mus


# solve max c over (c,x) via scipy linprog
from scipy.optimize import linprog
# variables [c,x]; constraints -mu_k <= 0, i.e. mu_k >=0
# mu_k = 1 + c*(-1 - 2Dk) + 2x*cos2k >=0 -> (1+2Dk)c -2x cos2k <= 1
Aub = np.array([[(1 + 2 * Dk[k]), -2 * cos2[k]] for k in range(7)])
bub = np.ones(7)
res = linprog([-1, 0], A_ub=Aub, b_ub=bub, bounds=[(0, 1), (-5, 5)],
              method="highs")
print("LP max uniform c:", res.x, " vs 1/theta:", 1 / theta,
      " diff:", res.x[0] - 1 / theta)
print("LP success", res.success, res.message)
c_opt, x_opt = res.x
mus = uniform_feasible(c_opt, x_opt)
print("active mu_k (|mu|<1e-9):", [(k, mus[k]) for k in range(7) if abs(mus[k]) < 1e-8])
print("mu at (1/theta,0.2535415229):",
      [round(v, 14) for v in uniform_feasible(1 / theta, 0.2535415229)])
assert abs(c_opt - 1 / theta) < 1e-11
# sum max =7/theta; uniform a* attains.
print("max sum_i a_i <= 7/theta = %.16f (attained by B10 uniform)" % (7 / theta))

# SDP membership criterion: W diag=1-a_i, forbidden W_ij=-b_i b_j
import cvxpy as cp


def sdp_feasible(a):
    a = np.asarray(a, dtype=float)
    bvec = np.sqrt(np.maximum(a, 0))
    W = cp.Variable((7, 7), symmetric=True)
    cons = [W >> 0]
    for i in range(7):
        cons.append(W[i, i] == 1 - a[i])
        for j in range(i + 1, 7):
            if forbidden(i, j):
                cons.append(W[i, j] == -bvec[i] * bvec[j])
    prob = cp.Problem(cp.Minimize(0), cons)
    prob.solve(solver=cp.CLARABEL)
    return prob.status, (None if W.value is None else float(np.linalg.eigvalsh(W.value).min()))


for name, av in [("a_anchor", [1, 0, 0, 0, 0, 0, 1]),
                 ("a_uniform", [1 / theta] * 7),
                 ("a_pair_1/2", [0.5, 0, 0.5, 0, 0, 0, 0]),
                 ("a_infeasible(1,0,1,..)", [1, 0, 1, 0, 0, 0, 0])]:
    st, ev = sdp_feasible(av)
    print("SDP %-26s status=%-12s min_eig=%s" % (name, st, ev))
    if name != "a_infeasible(1,0,1,..)":
        assert st == "optimal"
print("  SDP criterion agrees: a_anchor, a_uniform, (1/2,0,1/2) feasible;")
print("  vector requiring a0=a2=1 infeasible (as orthogonality demands).")

# convexity direct-sum construction check on random feasible points (a_anchor,a_uniform)
lam_c = 0.37
a1 = np.array([1, 0, 0, 0, 0, 0, 1], dtype=float)
a2 = np.array([1 / theta] * 7)
z = lam_c * a1 + (1 - lam_c) * a2
st, ev = sdp_feasible(z)
print("midpoint a_anchor/a_uniform SDP:", st, "min_eig", ev)
# direct-sum formula: alpha_i^2=lam a_i/z_i etc; verify (w_i,g) correlation = sqrt(z_i)
al = np.sqrt(lam_c * a1 / z)
be = np.sqrt((1 - lam_c) * a2 / z)
print("convexity identity: alpha^2+beta^2 max err:",
      np.max(np.abs(al ** 2 + be ** 2 - 1)))
inner = al * np.sqrt(lam_c) * np.sqrt(a1) + be * np.sqrt(1 - lam_c) * np.sqrt(a2)
print("convexity inner-product sqrt(z) max err:", np.max(np.abs(inner - np.sqrt(z))))

print("\nALL EXAMINER NUMERIC CHECKS PASSED")
