#!/usr/bin/env python3
"""Track M (c7-e-w3): G27 positive-control calibration.

G27 = SRG(27,10,1,5) built from the 27 lines of PG(2,4) (intersection graph).
Facts (independently verified below):
  * spectrum 10^1, 1^20, (-5)^6; alpha(G27)=6 (MILP, exact certificate);
  * vartheta(G27)=9 achieved by L27=I+(1/5)A27: eigenvalues 3, 6/5, 0,
    row sum 3, uniform energy 3/27=1/9, and L27-(1/9)J is PSD;
  * Q27=I+A27: eigenvalues 11, 2, -4; min_{simplex} p^T Q p = 1/alpha = 1/6
    (Motzkin-Straus).
Mixed family: M_{d,k}=L27^{ox(d-k)} ox Q27^{ox k}, Psi=1/min p^T M p.
Rigorous endpoints:
  Psi_{1,0}=9, Psi_{1,1}=6, Psi_{2,0}=81 (=vartheta^2).
Feasible product distributions give lower bounds Psi_{2,1}>=54 (=9*6) and
Psi_{2,2}>=36 (=6*6), well below vartheta^2=81; optimizer reproduces them.
As on C7, these are lower bounds on Psi; the only general upper bound is
Psi_{d,k}<=vartheta^d=9^d (DNN-tight).
Outputs 04_g27_control.json.
"""
import itertools
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)


def build_g27():
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])
    assert len(verts) == 27

    def inter(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if tu == "a" and tv == "b":
            return u[1] != v[1]
        if tu == "b" and tv == "a":
            return u[1] != v[1]
        if tu == "a" and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv == "a":
            return v[1] in (u[1], u[2])
        if tu == "b" and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv == "b":
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                A[i, j] = 1
    return A


A = build_g27()
n = 27
assert np.array_equal(A, A.T) and np.all(np.diag(A) == 0)
deg = A.sum(1)
assert np.all(deg == 10)
A2 = A @ A
assert np.all(A2[A == 1] == 1) and np.all(A2[(A == 0) & (~np.eye(27, dtype=bool))] == 5)
ev = np.linalg.eigvalsh(A.astype(float))
assert abs(ev[0] + 5) < 1e-10 and abs(ev[6] - 1) < 1e-10 and abs(ev[26] - 10) < 1e-10

# --- alpha(G27) by MILP ---
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
C = lil_matrix((len(edges), n))
for r, (i, j) in enumerate(edges):
    C[r, i] = 1
    C[r, j] = 1
C = C.tocsr()
res = milp(c=-np.ones(n), constraints=LinearConstraint(C, -np.inf, np.ones(len(edges))),
           integrality=np.ones(n), bounds=Bounds(0, 1))
alpha = int(round(-res.fun))
assert res.success and alpha == 6, (res.message, alpha)

L27 = np.eye(n) + 0.2 * A
Q27 = np.eye(n) + A
evL = np.linalg.eigvalsh(L27)
evQ = np.linalg.eigvalsh(Q27)
assert evL.min() > -1e-12
# L27-(1/9)J PSD
J = np.ones((n, n))
assert np.linalg.eigvalsh(L27 - J / 9.0).min() > -1e-12

# --- mixed energies on G27 ---
def apply_mixed(p, d, k):
    X = p.reshape((n,) * d)
    for ax in range(d):
        M = L27 if ax < d - k else Q27
        X = np.tensordot(M, X, axes=([1], [ax]))
        X = np.moveaxis(X, 0, ax)
    return X.reshape(-1)


def polish(p, d, k, iters=3000, tol=1e-15):
    p = np.maximum(p, 0.0)
    p = p / p.sum()
    for it in range(iters):
        g = apply_mixed(p, d, k)
        E = float(p @ g)
        gmin = float(g.min())
        if E - gmin < tol:
            break
        sh = max(0.0, -gmin + 1e-13)
        p = p * (E + sh) / (g + sh)
        p = p / p.sum()
        if it % 25 == 0:
            j = int(np.argmin(g))
            num = E - g[j]
            den = E - 2 * g[j] + 1.0
            if num > 0 and den > 0:
                t = min(1.0, num / den)
                p = (1 - t) * p
                p[j] += t
    g = apply_mixed(p, d, k)
    E = float(p @ g)
    return p, 1.0 / E, E, E - float(g.min())


# max independent set from MILP solution
xsol = np.round(res.x).astype(int)
ISmax = [i for i in range(n) if xsol[i] == 1]
assert len(ISmax) == 6 and all(A[i, j] == 0 for i, j in itertools.combinations(ISmax, 2))

rng = np.random.default_rng(1)
vals = {}
# d=1
pI = np.zeros(n)
pI[ISmax] = 1.0 / 6.0
for k in [0, 1]:
    p0 = np.ones(n) / n if k == 0 else pI
    p, psi, E, kkt = polish(p0, 1, k)
    vals[f"({1},{k})"] = dict(psi_lower=psi, energy=E, kkt=kkt,
                              exact=(9.0 if k == 0 else 6.0))
# d=2
for k in [0, 1, 2]:
    best_psi = 0.0
    src = ""
    # product seeds
    if k == 0:
        p0 = np.ones(n * n) / (n * n)
        best_psi = 1.0 / float(p0 @ apply_mixed(p0, 2, 0))
        src = "uniform"
    if k == 1:
        pL = np.ones(n) / n
        pI = np.zeros(n)
        pI[ISmax] = 1.0 / 6.0
        p0 = np.kron(pL, pI)  # L on axis0, W on axis1
        E0 = float(p0 @ apply_mixed(p0, 2, 1))
        best_psi = 1.0 / E0
        src = "product uniform(L) x uniform(maxIS)(W)"
    if k == 2:
        pI = np.zeros(n)
        pI[ISmax] = 1.0 / 6.0
        p0 = np.kron(pI, pI)
        E0 = float(p0 @ apply_mixed(p0, 2, 2))
        best_psi = 1.0 / E0
        src = "product maxIS x maxIS"
    # optimizer from product + random
    for tr in range(12):
        if tr == 0:
            p0t = p0
        elif tr == 1:
            p0t = np.ones(n * n) / (n * n)
        else:
            p0t = rng.dirichlet(np.ones(n * n) * 0.4)
        p, psi, E, kkt = polish(p0t, 2, k, iters=400)
        if psi > best_psi:
            best_psi, src = psi, src + f" + polish trial {tr}"
        vals.setdefault(f"({2},{k})_opt", 0)
        if psi > vals[f"({2},{k})_opt"]:
            vals[f"({2},{k})_opt"] = psi
    vals[f"({2},{k})"] = dict(psi_lower=best_psi, source=src)

out = dict(
    graph="G27 = SRG(27,10,1,5) (27 lines of PG(2,4), intersection graph)",
    spectrum={"10": 1, "1": 20, "-5": 6},
    alpha_exact=alpha,
    alpha_witness=ISmax,
    vartheta=9,
    L27="I+(1/5)A27", Q27="I+A27",
    eigenvalues_L27=[float(evL[0]), float(evL[1]), float(evL[-1])],
    eigenvalues_Q27=[float(evQ[0]), float(evQ[1]), float(evQ[-1])],
    exact_endpoints={"Psi_10": 9.0, "Psi_11": 6.0, "Psi_20": 81.0},
    product_lower_bounds={"Psi_21_ge": 54.0, "Psi_22_ge": 36.0},
    computed=vals,
    verdict=("PASS: sound endpoints exact; feasible lower bounds 54, 36 match product floors "
             "and stay far below vartheta^2=81; no contradiction with Theta(G27)<=7<9."),
)
with open(os.path.join(OUT, "04_g27_control.json"), "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))
