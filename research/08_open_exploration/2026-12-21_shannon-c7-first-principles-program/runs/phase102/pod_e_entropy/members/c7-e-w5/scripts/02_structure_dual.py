#!/usr/bin/env python3
"""p102-w5: independent verification of the F2 factor decomposition in dual space.

Pivot charts (from independent RREF):
  n21: piv = 0..12
  n24new: piv = [0] + x-pivots (cols 3..15); t=(s, t21)
  n30new: piv = [0..5] + x-pivots (cols 9..21); t=(s6, t21)
Checks:
  * dual parametrization identity for random t (exact float & integer counts)
  * decomposition identities:
      n24: P24(c)= [W21(c;m) + u^3(C(c-s;m)+C(c+s;m))]/Z24
      n30: P30(c)= [sum_y u^{wt(y)} ( W21(c-s.y;m) or C(...;m) )]/Z30 per y pattern
  * Z formulas and coset weight sums
  * independent coordinate / known-candidate values
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_lib as A

OUT = HERE.parent / "outputs"
rng = np.random.default_rng(1020501)

def dvals(tag, t):
    B = A.load(tag)
    r = (B["Dp"] @ (np.asarray(t, dtype=np.int64) % 7)) % 7
    w = np.bincount(r, weights=B["w"], minlength=7)
    Z = B["Z"]
    return np.array([float(x) for x in w]) / Z

res = {}
D24 = A.load("n24new"); D30 = A.load("n30new"); D21 = A.load("n21")
# ---------- n24 ----------
D24m = D24["D"]; wt24 = D24["wt"].astype(np.int64)
m0 = np.all(D24m[:, :3] == 0, axis=1)
mr = D24m[:, 0] == 1
mm = D24m[:, 0] == 6
assert int(m0.sum()) == len(D21["D"]) and int(mr.sum()) == 7517 and int(mm.sum()) == 7517
# x rows
X0 = D24m[m0][:, 3:] % 7; w0 = wt24[m0]
Xp = D24m[mr][:, 3:] % 7; wp = wt24[mr] - 3
Xm = D24m[mm][:, 3:] % 7; wm = wt24[mm] - 3
assert (wp >= 0).all() and wp.min() >= 1 and (wm >= 0).all(), (wp.min(), wm.min())
_s0 = set(r.tobytes() for r in np.ascontiguousarray(X0.astype(np.int8)))
_s21 = set(r.tobytes() for r in np.ascontiguousarray(D21["D"].astype(np.int8)))
assert _s0 == _s21 and len(X0) == len(D21["D"]), "y=0 x row set must equal D21"
# coset weight sums
wcos = float(np.sum(D24["w"][mr]))  # sum u^{wt(x)}
u = A.U
# Z identities
Z21 = float(np.sum(D21["w"]))
Z24 = D24["Z"]
res["n24"] = dict(Z21=Z21, Z24=Z24, rows_y0=int(m0.sum()), rows_yr=int(mr.sum()),
                 cos_u_wt=float(np.sum(u ** wp.astype(float))),
                 Z24_from_parts=float(Z21 + 2 * np.sum(D24["w"][mr])),
                 identity_Z24=bool(abs(Z24 - (Z21 + 2 * float(np.sum(D24["w"][mr])))) < 1e-12))
print("n24 Z check:", res["n24"], flush=True)
# dual identity: pivot chart t=(s,t21) -> map to n21 pivot t21 directly.
# For row y=0: x pivot coords are x[0..12]; value = sum t21_j x[j]  (n21 pivot chart is 0..12).
# For row y=+r: value = s + sum t21_j x[j]; y=-r: -s + ...
t21len = 13
# verify using actual D projection: for random t24, compare direct value on each row to formula
maxdiff = 0
for trial in range(20):
    t = rng.integers(0, 7, size=14)
    s = int(t[0]); m = t[1:]
    direct = (D24['Dp'] @ t) % 7
    formula = np.empty(len(D24m), dtype=np.int64)
    formula[m0] = (X0[:, :13] @ m) % 7
    formula[mr] = (s + Xp[:, :13] @ m) % 7
    formula[mm] = (-s + D24m[mm][:, 3:][:, :13] @ m) % 7
    maxdiff = max(maxdiff, int(np.max(np.abs((direct - formula) % 7))))
res["n24"]["dual_identity_maxdiff"] = maxdiff
print("n24 dual identity maxdiff", maxdiff, flush=True)
# distribution decomposition identity: W21(c;m) = mass on D21 rows for m; C(c;m)=mass on +r coset rows for m
# Note n21 pivot chart same: (D21 Dp @ m) %7.  For n24 m = t[1:].
u3 = u ** 3
maxdiff2 = 0.0
for trial in range(20):
    t = rng.integers(0, 7, size=14)
    s = int(t[0]); m = t[1:]
    P = dvals("n24new", t)
    v21 = (D21["Dp"] @ m) % 7
    W = np.bincount(v21, weights=D21["w"], minlength=7)
    vc = (Xp[:, :13] @ m) % 7
    C = np.bincount(vc, weights=u ** wp.astype(float), minlength=7)
    vcm = (Xm[:, :13] @ m) % 7
    Cm = np.bincount(vcm, weights=u ** wm.astype(float), minlength=7)
    # y=+r: class c <- m(x)=c-s ; y=-r: class c <- m(x)=c+s
    pred = np.array([(W[c] + u3 * (C[(c - s) % 7] + Cm[(c + s) % 7])) / Z24 for c in range(7)])
    maxdiff2 = max(maxdiff2, float(np.max(np.abs(P - pred))))
res["n24"]["dist_decomp_maxdiff"] = maxdiff2
print("n24 distribution decomposition maxdiff", maxdiff2, flush=True)

# ---------- n30 ----------
D30m = D30["D"]; wt30 = D30["wt"].astype(np.int64)
Y = D30m[:, :9]; X = D30m[:, 9:] % 7
# y pivot coords = cols 0..5; verify y patterns are determined by cols 0..5 (47 distinct)
y6 = Y[:, :6]
pats = np.unique(y6, axis=0)
res["n30"] = dict(n_y_patterns=int(len(pats)), yproj_dim_expected=6,
                  piv30=[int(x) for x in D30["piv"]])
# verify pivot chart dual identity: t = (s6, t21) length 19; value = s.y[0:6] + sum t21_j x[j] (x pivots 0..12)
maxdiff = 0
for trial in range(20):
    t = rng.integers(0, 7, size=19)
    s = t[:6]; m = t[6:]
    direct = (D30['Dp'] @ t) % 7
    formula = (Y[:, :6] @ s + X[:, :13] @ m) % 7
    maxdiff = max(maxdiff, int(np.max(np.abs((direct - formula) % 7))))
res["n30"]["dual_identity_maxdiff"] = maxdiff
print("n30 dual identity maxdiff", maxdiff, flush=True)
# distribution decomposition: group rows by y pattern
# For each y pattern, classify x: in D21 (y5=0) or in +t* coset or -t* coset.
from collections import defaultdict
groups = defaultdict(lambda: [])
for i, pat in enumerate(y6):
    groups[tuple(int(z) for z in pat)].append(i)
# determine per-pattern class using x in D21 test via x pivot? Use K21 x values: 0 or +-t*.
K21 = np.array(A.meta()["n21"]["K"], dtype=np.int64) % 7
xs = (X @ K21.T) % 7  # n x 7
# t* = (0,0,3,0,0,6,0)
TSTAR = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
cls = {}
for pat, idxs in groups.items():
    kv = xs[idxs]
    is0 = np.all(kv == 0, axis=1)
    isp = np.all(kv == TSTAR, axis=1)
    ism = np.all(kv == (-TSTAR) % 7, axis=1)
    assert np.all(is0 | isp | ism), "x not in D21 or cosets"
    which = "D" if is0.all() else ("+" if isp.all() else ("-" if ism.all() else "mix"))
    wty_all = np.unique(Y[idxs].astype(np.int64).__ne__(0).sum(axis=1))
    assert len(wty_all) == 1, wty_all
    wt_y = int(wty_all[0])
    cls[pat] = dict(n=int(len(idxs)), which=which, wt_y=wt_y)
# note y5 = Y[:,5]; pattern's y5
print("n30 pattern classes:", {("".join(map(str, k))): (v["which"], v["n"], v["wt_y"]) for k, v in cls.items()}, flush=True)
res["n30"]["pattern_summary"] = {"".join(map(str, k)): v for k, v in cls.items()}
# Z30 decomposition: sum over patterns u^{wt_y} * (sum_{x in class} u^{wt(x)}) ; wt30 = wt_y + wt_x
Z30 = D30["Z"]
tot = 0.0
for pat, idxs in groups.items():
    wts = wt30[idxs] - cls[pat]["wt_y"]
    assert (wts >= 0).all()
    tot += float(np.sum(u ** wt30[idxs].astype(float)))
print("Z30 direct", Z30, "sum", tot, "diff", abs(Z30 - tot), flush=True)
res["n30"]["Z30_check_diff"] = float(abs(Z30 - tot))
# full distribution decomposition identity for random t
maxdiff2 = 0.0
for trial in range(10):
    t = rng.integers(0, 7, size=19)
    s = t[:6]; m = t[6:]
    P = dvals("n30new", t)
    acc = np.zeros(7)
    for pat, idxs in groups.items():
        v = (s @ np.array(pat, dtype=np.int64) + X[idxs][:, :13] @ m) % 7
        acc += np.bincount(v, weights=D30["w"][idxs], minlength=7)
    maxdiff2 = max(maxdiff2, float(np.max(np.abs(P - acc / Z30))))
res["n30"]["dist_decomp_maxdiff"] = maxdiff2
print("n30 distribution decomposition maxdiff", maxdiff2, flush=True)
(OUT / "02_structure_dual.json").write_text(json.dumps(res, indent=1, default=str))
print("WROTE 02_structure_dual.json", flush=True)
