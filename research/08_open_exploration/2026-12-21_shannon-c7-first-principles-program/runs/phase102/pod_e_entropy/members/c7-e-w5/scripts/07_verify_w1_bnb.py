#!/usr/bin/env python3
"""p102-w5: audit w1 bnb_input.txt (n24new affine BnB rows, fixed-b decomposition).

Verifies:
  * parse 11377 rows; q formulas; depth = last nonzero+1
  * random (t,b): w1 bad mass -> p_+ equals direct D24 distribution
  * exact theta / qsum margin arithmetic; printed-q sum
"""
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
meta = json.loads((MEMW1 / "outputs/03_bnb_meta.json").read_text())
lines = (MEMW1 / "outputs/bnb_input.txt").read_text().strip().splitlines()
name, d, Ntot = lines[0].split(); d = int(d); Ntot = int(Ntot)
rows = []
for ln in lines[1:]:
    p = ln.split()
    depth = int(p[0])
    lam = np.array([int(x) for x in p[1:1 + depth]], dtype=np.int64) % 7
    q = float(p[1 + depth]); isc = int(p[2 + depth])
    rows.append((depth, lam, q, isc))
print("parsed", len(rows), "Ntot", Ntot, "d", d)
assert len(rows) == Ntot == 11377
# depth consistency
okdepth = all((depth == (int(np.flatnonzero(lam).max()) + 1 if len(lam) and np.any(lam) else 0)) for depth, lam, q, isc in rows)
print("depth consistent:", okdepth)
# q formula from u
u = A.U
Z21 = float(np.sum(u ** A.load("n21")["wt"].astype(float)))
Z24 = A.load("n24new")["Z"]
u3 = u ** 3
# recover expected q from weight: q = 2u^w/Z21 (off0) or 2u^3 u^w/Z21 (off1)
maxqerr = 0.0; badq = 0
for depth, lam, q, isc in rows:
    # try match weight 0..24
    best = None
    for w in range(0, 30):
        qe = (2 * u ** w / Z21) if isc == 0 else (2 * u3 * u ** w / Z21)
        e = abs(qe - q)
        if best is None or e < best[0]: best = (e, w, qe)
    maxqerr = max(maxqerr, best[0])
    if best[0] > 1e-15: badq += 1
print("max q formula err", maxqerr, "badq", badq)
# counts by isc
print("n off0", sum(1 for r in rows if r[3] == 0), "n off1", sum(1 for r in rows if r[3] == 1))
qsum = sum(r[2] for r in rows)
print("qsum printed", repr(qsum), "target 1-1/Z21+2u^3 =", repr(1 - 1 / Z21 + 2 * u3))
print("theta meta", meta["theta"])
# compute exact decimal theta
from decimal import Decimal, getcontext
getcontext().prec = 120
pi = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223172535940812848111745028410270193852110555964462294895493038196")
x = pi / 7; x2 = x * x; s = Decimal(1); term = Decimal(1)
for k in range(1, 100):
    term = term * (-x2) / Decimal((2 * k - 1) * (2 * k)); s += term
    if abs(term) < Decimal(10) ** (-110): break
uD = Decimal(1) / (2 * s); pstarD = Decimal(1) / (1 + s)
# Z21 exact from weight enumerator
wt21 = A.load("n21")["wt"].astype(int)
Z21D = Decimal(1) + sum(Decimal(2) * Decimal(int(c) // 2) * uD ** int(w) for w, c in zip(*np.unique(wt21[wt21 > 0], return_counts=True)))
thetaD = (Decimal(1) - pstarD) * (Decimal(1) + 2 * uD ** 3) - Decimal(1) / Z21D
theta_in = Decimal(meta["theta"])
qsumD = Decimal(1) - Decimal(1) / Z21D + 2 * uD ** 3
print("theta exact", str(thetaD)[:50])
print("theta input", str(theta_in)[:50])
print("theta_input - theta_true", str(theta_in - thetaD))
print("qsum exact", str(qsumD)[:50])
# bound p_+ if bad>=theta_true: (qsum_true-theta_true)/(1+2u3) = pstar exact by construction
print("pstar exact", str(pstarD)[:45])
# Check meta theta vs (1-p*)(1+2u3)-1/Z21 with float pstar:
pf = 0.526047541800843515323827385989659804076866996857
print("theta meta check float:", (1 - pf) * (1 + 2 * u3) - 1 / Z21, meta["theta"])
# random (t,b) direct check
rng = np.random.default_rng(1020505)
# load w1 Csel/Cinv
Csel = np.array(meta["Csel"], dtype=np.int64) % 7
Cinv = np.array(meta["Cinv"], dtype=np.int64) % 7
B21 = np.array(json.loads((MEMW1 / "outputs/01_prep.json").read_text())["B21"], dtype=np.int64) % 7
D24 = A.load("n24new")
D21 = A.load("n21")
x0 = np.array(json.loads((MEMW1 / "outputs/01_prep.json").read_text())["x0"], dtype=np.int64) % 7
INV7 = np.array([0, 1, 4, 5, 2, 3, 6], dtype=np.int64)
def solve_B21(t):
    M = np.hstack([B21.copy(), (t % 7).reshape(-1, 1)]) % 7
    rr = 0; pivc = []
    for c in range(21):
        idx = np.flatnonzero(M[rr:, c])
        if not len(idx): continue
        pr = rr + int(idx[0]); M[[rr, pr]] = M[[pr, rr]]
        M[rr] = (M[rr] * INV7[int(M[rr, c])]) % 7
        rws = np.flatnonzero(M[:, c]); rws = rws[rws != rr]
        if len(rws): M[rws] = (M[rws] - M[rws, c, None] * M[rr][None, :]) % 7
        pivc.append(int(c)); rr += 1
        if rr == 13: break
    m = np.zeros(21, dtype=np.int64)
    for i, c in enumerate(pivc): m[c] = M[i, 21]
    assert np.array_equal((B21 @ m) % 7, t % 7)
    return m
maxdiff = 0.0
for trial in range(20):
    t = rng.integers(0, 7, size=13); b = int(rng.integers(0, 7))
    bad = 0.0
    for depth, lam, q, isc in rows:
        v = (b if isc else 0) + (int(lam @ t[:depth]) if depth else 0)
        v %= 7
        if v != 1 and v != 6: bad += q
    p_w1 = (qsum - bad) / (1 + 2 * u3)
    # direct ambient
    cvec = (Cinv @ t) % 7
    m = solve_B21(cvec)
    a_y = np.zeros(3, dtype=np.int64); a_y[0] = (b - int(m @ x0)) % 7
    amb = np.concatenate([a_y, m])
    vals = ((D24["D"] % 7) @ amb) % 7
    p_dir = float(np.sum((u ** D24["wt"].astype(float))[((vals == 1) | (vals == 6))])) / Z24
    maxdiff = max(maxdiff, abs(p_w1 - p_dir))
print("max |w1 bad-mass p_+ - direct p_+|:", maxdiff)
res = dict(Ntot=Ntot, okdepth=okdepth, max_q_err=maxqerr, badq=badq,
           qsum_printed=qsum, qsum_target=float(1 - 1 / Z21 + 2 * u3),
           theta_meta=meta["theta"], theta_exact=str(thetaD)[:70],
           theta_input_minus_exact=str(theta_in - thetaD), max_p_direct_diff=maxdiff,
           Z21=Z21, Z24=Z24, Z21_beta_check=Z21 * (1 + 2 * u3) - Z24)
(OUT / "07_w1_bnb_check.json").write_text(json.dumps(res, indent=1))
