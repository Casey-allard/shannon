"""Seat omega, round 8 red-team of beta's Lemma beta1 / Consequence 2 (standalone, no repo imports).

Gmix = Cay(Z7,{+-1}) (layer a) and Cay(Z7,{+-2}) (layer b) joined by the perfect matching a_i ~ b_i.
Dual of Lovasz theta:  min t  s.t.  Z = t*I + Y - J >= 0,  Y symmetric, zero diagonal, supported on edges.
By Z7-invariance Y = u_a*A_a + u_b*A_b + w*Match, and Z block-diagonalises into seven 2x2 blocks
  Z_f = [[t + 2 u_a cos(2 pi f/7), w], [w, t + 2 u_b cos(4 pi f/7)]] - 7*[[1,1],[1,1]]*[f==0].
Checks:
 (1) theta(Gmix) against Delta's 5.984342095963336 with two solvers;
 (2) the frequency-0 block Z_0 has rank exactly 1 (second eigenvalue bounded away from 0);
 (3) hence K_0 v != 0 for v = (1,-1), where K = (Z+J)/theta;
 (4) brute-force (no symmetry reduction) primal SDP on the 14-vertex graph as an independent value check.
Rigorous consequence (argument in the report): if Z_0 != 0 then the (Z7 x Z7)-invariant optimal face of
Gmix (x) Gmix is the single point x0 (x) x0, so the layer-coupling functional is constant on the whole face.
"""
import math
import numpy as np
import cvxpy as cp

c = lambda k: math.cos(2 * math.pi * k / 7)

def dual(solver):
    t, ua, ub, w = cp.Variable(), cp.Variable(), cp.Variable(), cp.Variable()
    cons = []
    for f in range(4):
        blk = cp.bmat([[t + 2 * ua * c(f), w], [w, t + 2 * ub * c(2 * f)]])
        if f == 0:
            blk = blk - 7 * np.ones((2, 2))
        cons.append(blk >> 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=solver)
    return t.value, ua.value, ub.value, w.value

res = {}
for s in ("CLARABEL", "SCS"):
    kw = {}
    res[s] = dual(s)
    print(s, "theta, u_a, u_b, w =", ["%.10f" % float(v) for v in res[s]])

t, ua, ub, w = [float(v) for v in res["CLARABEL"]]
print("Delta's value 5.984342095963336 ; diff =", t - 5.984342095963336)
print("y_a = u_a/theta =", ua / t, " y_b =", ub / t, "(Delta: 0.4070866730, 0.4478193407)")
Z0 = np.array([[t + 2 * ua, w], [w, t + 2 * ub]]) - 7 * np.ones((2, 2))
ev = np.linalg.eigvalsh(Z0)
print("eig(Z_0) =", ev, " -> rank", int((ev > 1e-6).sum()))
K0 = (Z0 + 7 * np.ones((2, 2))) / t
v = np.array([1.0, -1.0])
print("K_0 v =", K0 @ v, " |K_0 v| =", np.linalg.norm(K0 @ v), " det K_0 =", np.linalg.det(K0))
x0 = np.linalg.eigh(Z0)[1][:, 0]; x0 = x0 / x0.sum() * t / 7.0
print("invariant optimal weighting per vertex (layer a, layer b) =", x0, " total =", 7 * x0.sum())
for f in range(1, 4):
    blk = np.array([[t + 2 * ua * c(f), w], [w, t + 2 * ub * c(2 * f)]])
    print("f=%d eig(Z_f) =" % f, np.linalg.eigvalsh(blk))

# (4) brute-force primal on 14 vertices
n = 14
A = np.zeros((n, n))
for i in range(7):
    for d in (1, 6):
        A[i, (i + d) % 7] = 1
    for d in (2, 5):
        A[7 + i, 7 + (i + d) % 7] = 1
    A[i, 7 + i] = A[7 + i, i] = 1
X = cp.Variable((n, n), symmetric=True)
cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i in range(n) for j in range(i + 1, n) if A[i, j]]
p = cp.Problem(cp.Maximize(cp.sum(X)), cons); p.solve(solver="CLARABEL")
print("brute-force primal theta =", p.value)
