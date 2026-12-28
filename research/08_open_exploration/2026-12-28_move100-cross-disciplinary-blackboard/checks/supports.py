"""Rational margins, numerical Gram replay and finite controls."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "scripts"))
from calibration_suite import c5_nonlinear_keyed_flat_4d

if not __debug__:
    raise RuntimeError("Assertions required")


def cubic(q):
    return 8*q**3 - 4*q*q - 4*q + 1


lo, hi = Q(".90096886"), Q(".90096888")
assert cubic(lo) < 0 < cubic(hi)
modes = [(Q(1), Q(1)), (2*lo**2-1, 2*hi**2-1),
         (3*hi-4*hi**3, 3*lo-4*lo**3), (-hi, -lo)]
for j, (v, _) in enumerate(modes):
    i = (3*j) % 7
    assert Q("1.39") + Q(".62")*v > 2*modes[min(i, 7-i)][1]
assert 0 < 2*modes[1][1] < Q("1.25")
assert -Q(".25") < modes[2][0]/lo < modes[2][1]/hi < 0
g2, g3 = 2*lo-1, 4*lo*(1-hi)
eps = Q(".001")
assert eps*20*(2*hi-1)+(1-eps)*Q("12.5") < Q("12.51")
assert 4*g3 - (1+eps)*Q("1.39") > Q(".035")
assert 20*g2 + 4*g3 - Q("12.51") - 2*Q("1.39") > Q(".035")
assert Q("1.415")**2 > 2 and 20*g2 > Q("14.15")
assert 20*g2 + 4*g3 - Q("16.15") > Q(".035")
assert Q(27, 10)**7 > 1000 and Q(".035")-7*eps > Q(".02")
assert 2*Q("1.39") > 6*4*hi*(1-lo)
print("PASS rational Fourier and first-order margins")


def dist(a, b, n=7):
    return min((a-b) % n, (b-a) % n)


q = np.cos(np.pi/7)
u, T = 1/(2*q), 7*q/(1+q)
D = np.array([[dist(i, j) for j in range(7)] for i in range(7)])
P = np.eye(7) + u*(D == 1)
w, V = np.linalg.eigh(P)
V = V[:, -5:]*np.sqrt(w[-5:])
h = V.sum(axis=0)
h /= np.linalg.norm(h)
for d, z in [(2, 1e-5), (3, 1e-6)]:
    tau = 7*np.sqrt(T)*z/2
    g = (2*q-1) if d == 2 else 4*q*(1-q)
    total = np.zeros_like(P)
    for a in range(7):
        b = (a+d) % 7
        W = np.kron(V, h)
        gains = np.ones(7)
        for i, j in [(a, b), (b, a)]:
            ids = np.where(D[i] >= 2)[0]
            F = V[ids]
            dual = np.linalg.solve(F@F.T, F)[list(ids).index(j)]
            W[i] += tau*np.kron(dual, V[i])
            gains[i] += 7*g*z/2
        np.testing.assert_allclose(W@np.kron(h, h)*np.sqrt(T), gains, atol=1e-13, rtol=0)
        R = W@W.T
        assert np.all(R[D < 2] > 0)
        E = np.zeros_like(P)
        E[a, b] = E[b, a] = 7*z
        np.testing.assert_allclose(R[D >= 2], E[D >= 2], atol=1e-13, rtol=0)
        total += R/7
    slope = np.cos(6*np.pi*d/7)/q
    diff = total - P - z*(slope*(D == 1)+(D == d))
    assert 0 < diff[0, 0] < 140*z*z
    np.testing.assert_allclose(diff, diff[0, 0]*np.eye(7), atol=1e-13, rtol=0)
print("PASS numerical Gram, gains and averaged coefficients on all 14 chords")

for words in [[(i, 2*i % 5) for i in range(5)], c5_nonlinear_keyed_flat_4d()]:
    for x in words:
        for i in [-2, -1]:
            for step in [-2, 2]:
                assert any(x[:-2] == y[:-2] and (y[i]-x[i]-step) % 5 == 0
                           and dist(x[-3-i], y[-3-i], 5) == 1 for y in words)
print("PASS pentagon diagonal and keyed control")

# Encode nonedges with their own exterior sites for k=3, plus binary tags.
X = list(product(range(3), repeat=3))
pairs = [(i, j) for i in range(len(X)) for j in range(i)]
conflicts = {(i, j): [p for p in range(3) if abs(X[i][p]-X[j][p]) == 2]
             for i, j in pairs}
nonedges = [p for p in pairs if len(conflicts[p]) != 1]
ext = [tuple(0 if i == a else 2 if i == b else 1 for a, b in nonedges)
       + tuple(map(int, f"{i:05b}")) for i in range(len(X))]
for i, j in pairs:
    ds = [dist(a, b) for a, b in zip(ext[i], ext[j])]
    assert 1 in ds and ((max(ds) == 1) == (len(conflicts[i, j]) == 1))
print("PASS exterior separation for the singleton-support example")

# G37. Compression witness for distance three, overlap and exponent budgets.
left, right = modes[1]
assert Q(".62") < left < right < Q(".625")
assert (1-Q(".8")*left)**2 < Q(".42")*(1-right**2)
assert 1-Q(".8")*right > Q(".5")
u_lo = 1/(2*hi)
T_lo = 7*lo/(1+lo)
tau = Q(".0009")
assert (2*tau)**2*10/T_lo < (u_lo*(Q(".006")-10*tau**2))**2
assert Q(27, 10)**17 > 2*10**7
assert Q("10.8") - 2 - (1+6) == Q("1.8")
print("PASS G37 signed overlap, nullspace witness and exponent margins")
