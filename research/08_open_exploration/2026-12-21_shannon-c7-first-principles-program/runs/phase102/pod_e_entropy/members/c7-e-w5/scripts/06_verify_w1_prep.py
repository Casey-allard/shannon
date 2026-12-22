#!/usr/bin/env python3
"""p102-w5: audit w1 Phase102 prep (F2 decomposition n24new) and its factor tables."""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_lib as A
RUNS = HERE.parents[4]
MEMW1 = RUNS / "phase102/pod_e_entropy/members/c7-e-w1"
OUT = HERE.parent / "outputs"
meta = json.loads((MEMW1 / "outputs/01_prep.json").read_text())
z = np.load(MEMW1 / "outputs/affine_tables.npz")
C0 = z["C0"]; Cp = z["Cp"]; q0 = z["q0"]; qc = z["qc"]; B21 = z["B21"]
c0bin = np.frombuffer((MEMW1 / "outputs/C0.bin").read_bytes(), dtype=np.int8).reshape(-1, 13)
cpbin = np.frombuffer((MEMW1 / "outputs/Cp.bin").read_bytes(), dtype=np.int8).reshape(-1, 13)
q0bin = np.frombuffer((MEMW1 / "outputs/q0.bin").read_bytes(), dtype="<f8")
qcbin = np.frombuffer((MEMW1 / "outputs/qc.bin").read_bytes(), dtype="<f8")
print("shapes", C0.shape, Cp.shape, B21.shape, "bin matches npz:", np.array_equal(c0bin, C0), np.array_equal(cpbin, Cp))
# independent reconstruction from P100 w2 arrays
P = RUNS / "phase100/pod_e_entropy/members/c7-e-w2/outputs"
D24 = np.load(P / "D_n24new.npz")["D"].astype(np.int64); wt24 = np.load(P / "D_n24new.npz")["wt"].astype(np.int64)
D21 = np.load(P / "D_n21.npz")["D"].astype(np.int64); wt21 = np.load(P / "D_n21.npz")["wt"].astype(np.int64)
y = D24[:, :3]
m0 = np.all(y == 0, axis=1); mr = np.all(y == np.array([1, 1, -1]), axis=1); mm = np.all(y == -np.array([1, 1, -1]), axis=1)
X0 = D24[m0][:, 3:]; Xp = D24[mr][:, 3:]; Xm = D24[mm][:, 3:]
wr = wt24[mr] - 3; wm = wt24[mm] - 3
print("block counts", int(m0.sum()), int(mr.sum()), int(mm.sum()))
print("X0==D21", np.array_equal(X0, D21), "Xm==-Xp", np.array_equal(Xm, -Xp), "wt X0==wt21", np.array_equal(wt24[m0], wt21))
x0 = Xp[0]
print("x0 match", np.array_equal(x0, np.array(meta["x0"])))
# independent RREF basis of W21
INV7 = np.array([0, 1, 4, 5, 2, 3, 6], dtype=np.int64)
A_ = D21.copy() % 7; r = 0; piv = []
for c in range(21):
    idx = np.flatnonzero(A_[r:, c])
    if not len(idx): continue
    pr = r + int(idx[0]); A_[[r, pr]] = A_[[pr, r]]
    A_[r] = (A_[r] * INV7[int(A_[r, c])]) % 7
    rr = np.flatnonzero(A_[:, c]); rr = rr[rr != r]
    if len(rr): A_[rr] = (A_[rr] - A_[rr, c, None] * A_[r][None, :]) % 7
    piv.append(int(c)); r += 1
    if r == 13: break
B21i = A_[:13] % 7
print("B21 match", np.array_equal(B21i, B21 % 7), "piv", piv)
C0i = (D21[:, piv] % 7).astype(np.int8)
diff = (Xp - x0) % 7
Cpi = (diff[:, piv] % 7).astype(np.int8)
print("C0 match", np.array_equal(C0i, C0 % 7), "Cp match", np.array_equal(Cpi, Cp % 7))
u = A.U
q0i = u ** wt21.astype(float); qci = u ** wr.astype(float)
print("q0 close", np.max(np.abs(q0i - q0)), "qc close", np.max(np.abs(qci - qc)))
print("Mc vs Z21", repr(meta["Mc"]), repr(meta["Z21"]), meta["Mc"] - meta["Z21"])
# exact identity Mc=Z21 (integer polynomial divisibility by u^3-2u^2-u+1)
from collections import Counter
c21 = Counter(wt21.tolist()); cco = Counter(wr.tolist())
Pdiff = [c21.get(w, 0) - cco.get(w, 0) for w in range(max(max(c21), max(cco)) + 1)]
mm_ = [1, -1, -2, 1]
from fractions import Fraction
PP = [Fraction(x) for x in Pdiff]; MM = [Fraction(x) for x in mm_]
outq = [Fraction(0)] * (len(PP) - len(MM) + 1)
for k in range(len(PP) - len(MM), -1, -1):
    c = PP[k + len(MM) - 1] / MM[-1]; outq[k] = c
    for i in range(len(MM)): PP[k + i] -= c * MM[i]
rem = [x for x in PP[:len(MM) - 1] if x != 0]
print("coset vs D21 weight poly diff divisible by minimal poly?", not rem, "quotient deg", [int(x) for x in outq])
print("beta,alpha check", meta["beta"], 1 / (1 + 2 * u ** 3), meta["alpha"], 1 - 1 / (1 + 2 * u ** 3))
print("Z24 parts", meta["Z24"], meta["Z21"] * (1 + 2 * u ** 3))

# verify p_+(t,b) formula against direct D24 for random (t,b)
rng = np.random.default_rng(1020504)
def solve_B21(t):
    # solve B21i @ m = t over F7 (21 unknowns, 13 equations)
    M = np.hstack([B21i.copy(), t.reshape(-1, 1)]) % 7
    # Gauss-Jordan
    rr = 0; pivc = []
    for c in range(21):
        idx = np.flatnonzero(M[rr:, c])
        if not len(idx): continue
        pr = rr + int(idx[0]); M[[rr, pr]] = M[[pr, rr]]
        M[rr] = (M[rr] * INV7[int(M[rr, c])]) % 7
        rows = np.flatnonzero(M[:, c]); rows = rows[rows != rr]
        if len(rows): M[rows] = (M[rows] - M[rows, c, None] * M[rr][None, :]) % 7
        pivc.append(int(c)); rr += 1
        if rr == 13: break
    assert np.all(M[:13, 21] * 0 == 0)
    m = np.zeros(21, dtype=np.int64)
    for i, c in enumerate(pivc): m[c] = M[i, 21]
    assert np.array_equal((B21i @ m) % 7, t % 7)
    return m
maxdiff = 0.0
for trial in range(10):
    t = rng.integers(0, 7, size=13); b = int(rng.integers(0, 7))
    # w1 formula
    S0 = float(np.sum(q0i[(C0i.astype(np.int64) @ t) % 7 == 1]) + np.sum(q0i[(C0i.astype(np.int64) @ t) % 7 == 6]))
    rr = (Cpi.astype(np.int64) @ t) % 7
    Scb = float(np.sum(qci[((b + rr) % 7 == 1) | ((b + rr) % 7 == 6)]))
    p_w1 = (S0 + 2 * u ** 3 * Scb) / meta["Z24"]
    # direct ambient
    m = solve_B21(t)
    a_y = np.zeros(3, dtype=np.int64); a_y[0] = (b - int(m @ x0)) % 7
    amb = np.concatenate([a_y, m])
    vals = ((D24 % 7) @ amb) % 7
    p_dir = float(np.sum((u ** wt24.astype(float))[((vals == 1) | (vals == 6))])) / meta["Z24"]
    maxdiff = max(maxdiff, abs(p_w1 - p_dir))
print("max |w1 formula - direct|:", maxdiff)
res = dict(C0=bool(np.array_equal(C0i, C0 % 7)), Cp=bool(np.array_equal(Cpi, Cp % 7)),
           B21=bool(np.array_equal(B21i, B21 % 7)), q0_maxdiff=float(np.max(np.abs(q0i - q0))),
           qc_maxdiff=float(np.max(np.abs(qci - qc))), Mc_minus_Z21=meta["Mc"] - meta["Z21"],
           coset_poly_divisible=not rem, max_formula_diff=maxdiff,
           Z24=meta["Z24"], beta=meta["beta"], alpha=meta["alpha"])
(OUT / "06_w1_prep_check.json").write_text(json.dumps(res, indent=1))
