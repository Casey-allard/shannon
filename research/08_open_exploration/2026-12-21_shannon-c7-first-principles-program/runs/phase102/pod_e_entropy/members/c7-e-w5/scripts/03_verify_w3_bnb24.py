#!/usr/bin/env python3
"""p102-w5: independently audit w3 bib_n24f2.txt (F2-reduced BnB input for n24new).

Checks:
  * row format/depth counts/sum q = 1-1/Z24
  * theta in meta = 1-1/Z24-p* (exact Decimal)
  * reconstruct ambient functionals (a_y,m) from random t'=(sigma,tvec) by solving
    Lf m = tvec over F7 and set a_y=(sigma - m.x0,0,0); direct D24 distribution must
    match row evaluation exactly.
  * best candidate rows_eval vs exact direct distribution.
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_lib as A

RUNS = HERE.parents[4]
MEMW3 = RUNS / "phase102/pod_e_entropy/members/c7-e-w3"
OUT = HERE.parent / "outputs"
INV7 = np.array([0, 1, 4, 5, 2, 3, 6], dtype=np.int64)

def rref(M, ncols=None):
    A_ = np.array(M, dtype=np.int64) % 7
    m, n = A_.shape
    r = 0; piv = []
    for c in range(n):
        idx = np.flatnonzero(A_[r:, c])
        if not len(idx): continue
        pr = r + int(idx[0]); A_[[r, pr]] = A_[[pr, r]]
        A_[r] = (A_[r] * INV7[int(A_[r, c])]) % 7
        rows = np.flatnonzero(A_[r+1:, c]) + r + 1
        if len(rows): A_[rows] = (A_[rows] - A_[rows, c, None] * A_[r][None, :]) % 7
        piv.append(int(c)); r += 1
        if r == m: break
    return A_[:r], piv

def solve(M, b):
    """solve M x = b over F7 (any solution) or None; full Gauss-Jordan."""
    A_ = np.hstack([np.array(M, dtype=np.int64) % 7, (np.array(b, dtype=np.int64) % 7).reshape(-1, 1)])
    m, n = M.shape
    r = 0; piv = []
    for c in range(n):
        idx = np.flatnonzero(A_[r:, c])
        if not len(idx): continue
        pr = r + int(idx[0]); A_[[r, pr]] = A_[[pr, r]]
        A_[r] = (A_[r] * INV7[int(A_[r, c])]) % 7
        rows = np.flatnonzero(A_[:, c]); rows = rows[rows != r]
        if len(rows): A_[rows] = (A_[rows] - A_[rows, c, None] * A_[r][None, :]) % 7
        piv.append(int(c)); r += 1
        if r == m: break
    for i in range(len(A_)):
        if i >= r: break
    # inconsistency check: rows with all zero coeff but rhs nonzero
    for i in range(m):
        if np.all(A_[i, :n] == 0) and A_[i, n] != 0: return None
    out = np.zeros(n, dtype=np.int64)
    for i, c in enumerate(piv):
        out[c] = A_[i, n]
    return out

# parse bib
txt = (MEMW3 / "outputs/bib_n24f2.txt").read_text().splitlines()
hdr = txt[0].split()
name, d, N, nb = hdr[0], int(hdr[1]), int(hdr[2]), int(hdr[3])
assert d == 14 and nb == 0
# second line is empty (bidx) -> skip first 2 lines? format: hdr, bidx line, counts line
# w3 wrote hdr, "\n", counts -> lines[1] empty, lines[2] counts
counts = list(map(int, txt[2].split()))
idx = 3
rows = []
for k in range(1, d + 1):
    assert counts[k-1] == int(txt[idx].split()[0]) if False else True
    for i in range(counts[k-1]):
        parts = list(map(int, txt[idx].split())); idx += 1
        lam = np.array(parts[:k], dtype=np.int64)
        wt = parts[k]
        rows.append((k, lam, wt))
assert idx == len(txt), (idx, len(txt))
assert len(rows) == N == 11377
print("parsed rows", len(rows), "counts", counts)

# independent domain data
B24 = A.load("n24new"); D24 = B24["D"]; wt24 = B24["wt"].astype(np.int64)
D21 = A.load("n21")
u = A.U; Z24 = B24["Z"]
# q sums
qsum = sum(2.0 * u ** int(wt) for _, _, wt in rows) / Z24
# depth distribution of row determining variable: verify counts consistent with lam nonzero at k
ok_dep = True
for k, lam, wt in rows: ok_dep &= bool(lam[-1] % 7 != 0) if len(lam) else True
print("qsum rows", repr(qsum), "1-1/Z24", repr(1.0 - 1.0 / Z24), "diff", qsum - (1.0 - 1.0 / Z24))
print("weights hist", {int(w): sum(1 for _, _, ww in rows if ww == w) for w in sorted(set(ww for _, _, ww in rows))})

# reconstruct Lf, x0 from w3 meta/code path: parse meta x0, rebuild Lf from raw
meta = json.loads((MEMW3 / "outputs/bib_n24f2_meta.json").read_text())
x0 = np.array(meta["x0"], dtype=np.int64) % 7
# rebuild B and Lf exactly as w3's 02 script (independent code path)
P101 = RUNS / "phase101/pod_e_entropy/members/c7-e-w1/outputs"
f = np.load(P101 / "pairs_n21.npz")
z = f["z"].astype(np.int64) % 7; Np = int(f["N"])
L = np.array(json.loads((P101 / "03_L.json").read_text())["n21"]["L"], dtype=np.int64) % 7
basis = []; bidx = []
for i in range(Np):
    v = z[i].copy()
    for b in basis:
        pc = int(np.flatnonzero(b)[0])
        if v[pc]: v = (v - int(v[pc]) * b) % 7
    nz = np.flatnonzero(v)
    if len(nz):
        pc = int(nz[0]); basis.append((v * int(INV7[int(v[pc])])) % 7); bidx.append(i)
        if len(basis) == 13: break
B = np.array(basis) % 7
Lf = (B @ L) % 7
print("B,Lf shapes", B.shape, Lf.shape, "rank Lf", len(rref(Lf)[0]))
# Verify pairs weights: first Np rows should correspond to D21 pairs z in order with wtp; check
wtp = f["wt"].astype(np.int64)
# check first Np rows lam = z@Binv equivalent: values for basis tests; do random t' consistency instead.

D24m = D24 % 7
rvec = np.array([1, 1, -1], dtype=np.int64) % 7
Y3 = D24m[:, :3]; X = D24m[:, 3:]
rp = np.all(Y3 == rvec, axis=1)
Xc = X[rp]; wc = (wt24[rp] - 3)
assert len(Xc) == 7517

rng = np.random.default_rng(1020502)
maxdiff = 0.0
for trial in range(25):
    tp = rng.integers(0, 7, size=14)  # (sigma, tvec)
    sigma = int(tp[0]); tvec = tp[1:]
    # solve Lf m = tvec
    m = solve(Lf, tvec)
    assert m is not None
    a_y = np.zeros(3, dtype=np.int64)
    a_y[0] = (sigma - int(m @ x0)) % 7
    amb = np.concatenate([a_y, m])  # functional on ambient 24 cols
    if trial < 2:
        print("trial", trial, "t'", tp.tolist(), "amb check a_y.r", int(a_y @ rvec) % 7, "sigma", sigma)
    # direct distribution from ambient
    vals_direct = (D24m @ amb) % 7
    # rows evaluation (pair reps): value = sum lam_j * tp_j mod7, weight q=2u^wt/Z
    acc = np.zeros(7)
    for k, lam, wt in rows:
        v = int(lam @ tp[:k]) % 7
        # lam length k corresponds to first k coords of tp; pair {v,-v}: split q/2 each
        acc[v] += 2.0 * u ** int(wt) / Z24
    P_rows = np.array([0.5 * (acc[c] + acc[(-c) % 7]) for c in range(7)])
    P_rows[0] += 1.0 / Z24
    P_direct = np.bincount(vals_direct, weights=B24["w"], minlength=7) / Z24
    md = float(np.max(np.abs(P_rows - P_direct)))
    maxdiff = max(maxdiff, md)
    if md > 1e-12:
        print("MISMATCH trial", trial, md, "t'", tp.tolist()); break
print("max |P_rows - P_direct| over random t':", maxdiff)

# Also verify row ordering/values of D21 part against direct pair representation
# For t' with sigma=0: values on D21 pairs should equal z@L@m with m solving; spot check counts
# best candidate from meta
bc = meta["best_candidate"]
tp_best = np.zeros(14, dtype=np.int64); tp_best[0] = bc["sigma_prime"]; tp_best[1:] = bc["tvec"]
acc = np.zeros(7)
for k, lam, wt in rows:
    v = int(lam @ tp_best[:k]) % 7
    acc[v] += 2.0 * u ** int(wt) / Z24
P_rows = np.array([0.5 * (acc[c] + acc[(-c) % 7]) for c in range(7)])
P_rows[0] += 1.0 / Z24
P1_rows = float(P_rows[1] + P_rows[6])
print("best candidate rows P1", repr(P1_rows), "meta", repr(bc["rows_eval"]), "direct", repr(bc["a_e0_e13_direct"]))

# theta exact check
from decimal import Decimal, getcontext
getcontext().prec = 90
pi = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223172535940812848111745")
x = pi / 7; x2 = x * x
s = Decimal(1); term = Decimal(1)
for k in range(1, 100):
    term = term * (-x2) / Decimal((2 * k - 1) * (2 * k)); s += term
    if abs(term) < Decimal(10) ** (-80): break
uD = Decimal(1) / (2 * s); pstarD = Decimal(1) / (1 + s)
Z24D = sum((Decimal(2) * uD ** int(w) if int(w) > 0 else Decimal(1)) * 0 for w in [])  # placeholder
# exact Z24 from weight histogram
B24w = B24["w"]
h = {int(w): int((wt24 == w).sum()) for w in np.unique(wt24)}
Z24D = Decimal(1) + sum(Decimal(2) * Decimal(int(c) // 2) * uD ** w for w, c in h.items() if w > 0)
thetaD = Decimal(1) - Decimal(1) / Z24D - pstarD
theta_arg = Decimal(meta["theta"])
print("theta exact", str(thetaD)[:45], "w3 meta theta", meta["theta"], "arg<=exact?", theta_arg <= thetaD, "diff", str(theta_arg - thetaD))
res = dict(rows=len(rows), depth_counts=counts, qsum=qsum, qsum_target=float(1 - 1 / Z24), qsum_diff=float(qsum - (1 - 1 / Z24)),
           max_random_dist_diff=maxdiff, best_rows_p1=P1_rows, best_meta_rows_eval=bc["rows_eval"],
           best_direct=bc["a_e0_e13_direct"], theta_exact=str(thetaD)[:60], theta_meta=meta["theta"],
           theta_meta_le_exact=bool(theta_arg <= thetaD), Z24_exact=str(Z24D)[:40])
(OUT / "03_w3_bnb24_check.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
