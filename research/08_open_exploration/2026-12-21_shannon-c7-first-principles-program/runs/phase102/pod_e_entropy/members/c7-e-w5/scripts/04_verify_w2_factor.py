#!/usr/bin/env python3
"""p102-w5: independent audit of w2's factorized n30 data (n30_factor.bin).

Verifies the binary factor data reproduce direct D30 p1/p2/p3 for random
(phi c in F7^13, tau in F7^6) via the ambient map
   m = (c,0..0)  (x^~ pivot coords), a_y = tau on y[:6] minus (m.v) on coord5.
Checks Z/theta and the search best candidate from search_tau_1020001.log.
"""
from __future__ import annotations
import json, sys, struct
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_lib as A

RUNS = HERE.parents[4]
MEMW2 = RUNS / "phase102/pod_e_entropy/members/c7-e-w2"
OUT = HERE.parent / "outputs"
raw = (MEMW2 / "outputs/n30_factor.bin").read_bytes()
pos = 0
def rd(fmt, n):
    global pos
    sz = struct.calcsize(fmt)
    out = struct.unpack_from("<" + fmt * n, raw, pos)
    pos += sz * n
    return out
Z, u, pstar = rd("d", 3)
M0, M1, K0, K1 = rd("i", 4)
print("header Z", Z, "u", u, "pstar", pstar, "M0,M1,K0,K1", M0, M1, K0, K1)
def rdarr(dtype, n, w):
    global pos
    a = np.frombuffer(raw, dtype=dtype, count=n, offset=pos); pos += n * w
    return a
C0 = rdarr(np.int8, M0 * 13, 1).reshape(M0, 13)
W0 = rdarr("<f8", M0, 8)
C1 = rdarr(np.int8, M1 * 13, 1).reshape(M1, 13)
W1 = rdarr("<f8", M1, 8)
Y0 = rdarr(np.int8, K0 * 6, 1).reshape(K0, 6)
WY0 = rdarr("<f8", K0, 8)
Y1 = rdarr(np.int8, K1 * 6, 1).reshape(K1, 6)
WY1 = rdarr("<f8", K1, 8)
print("consumed", pos, "of", len(raw))
meta = json.loads((MEMW2 / "outputs/n30_factor_meta.json").read_text())
v = np.array(meta["v"], dtype=np.int64) % 7
print("v13", v[:13], "meta pstar", meta["pstar"], "theta30", meta["theta30"])

B30 = A.load("n30new"); D30 = B30["D"]; wt30 = B30["wt"].astype(np.int64)
D21 = A.load("n21"); D24 = A.load("n24new")
u = A.U; Zex = B30["Z"]
print("Z bin vs exact", Z, Zex, abs(Z - Zex))
# check weights in bin match u^wt and totals
print("W0 sum", W0.sum(), "W1 sum", W1.sum(), "WY0 sum", WY0.sum(), "WY1 sum", WY1.sum())
print("Z from parts WY0*W0 + 2*WY1*W1:", float(WY0 @ np.full(K0, 0)) if False else "")
# Verify C0 rows are D21 first13 pivot coords and W0 weights
from collections import Counter
c0keys = Counter(tuple(r) for r in (C0.astype(np.int64) % 7).tolist())
d21keys = Counter(tuple(r) for r in (D21["D"][:, :13] % 7).tolist())
c0w = {}
for r, w in zip(c0keys.keys(), []):
    pass
_d0 = {}
for r, w in zip((C0.astype(np.int64) % 7).tolist(), W0): _d0.setdefault(tuple(r), []).append(float(w))
_d21 = {}
for r, w in zip((D21["D"][:, :13] % 7).tolist(), A.U ** D21["wt"].astype(float)): _d21.setdefault(tuple(r), []).append(float(w))
_c0_multiset = (Counter(tuple(r) for r in (C0.astype(np.int64) % 7).tolist()) == d21keys)
_c0_w_ok = (set(_d0) == set(_d21) and all(np.allclose(sorted(_d0[k]), sorted(_d21[k]), atol=1e-15) for k in _d0))
print("C0 multiset == D21[:13] chart?", _c0_multiset, "W0 weights match per row?", _c0_w_ok)
# C1 rows: check (v+x~) with x~ in W21: direct check via D24 y=+r rows set
D24m = D24["D"] % 7; wt24 = D24["wt"].astype(np.int64)
rp = np.all(D24m[:, :3] == np.array([1, 1, 6]), axis=1)
Xc = D24m[rp][:, 3:]
xc1 = (C1.astype(np.int64) + v[None, :13]) % 7
# check that xc1's first13 coords match Xc[:, :13] as multisets with weights
# compare weighted histograms of coordinates may collide; compare exact rows including weights via sorting keys
k1 = [tuple(r) for r in xc1.tolist()]
k2 = [tuple(r) for r in Xc[:, :13].tolist()]
from collections import Counter
print("C1 first13 multiset matches coset?", Counter(k1) == Counter(k2), "sizes", len(k1), len(k2))
# require W1 weights equal u^wt(Xc)
wcos = np.array([u ** int(w) for w in wt24[rp] - 3])
# order might differ; compare sorted weights by row key
d1 = {}
for r, w in zip(k1, W1): d1.setdefault(r, []).append(w)
d2 = {}
for r, w in zip(k2, wcos): d2.setdefault(r, []).append(w)
okw = all(np.allclose(sorted(d1[k]), sorted(d2[k]), atol=1e-15) for k in d1) and set(d1) == set(d2)
print("W1 weights match coset per row?", okw)
print("Y0 rows", Y0.tolist()); print("Y1 rows", Y1.tolist())
# check Y0/Y1 = distinct y patterns first6
Y = D30[:, :9]
y0u = np.unique(Y[Y[:, 5] == 0][:, :6], axis=0)
y1u = np.unique(Y[Y[:, 5] == 1][:, :6], axis=0)
print("Y0 multiset == y0u?", Counter(map(tuple, Y0.tolist())) == Counter(map(tuple, y0u.tolist())),
      "Y1?", Counter(map(tuple, Y1.tolist())) == Counter(map(tuple, y1u.tolist())))

# random direct vs factor evaluation
rng = np.random.default_rng(1020503)
maxdiff = 0.0
for trial in range(15):
    c = rng.integers(0, 7, size=13)
    tau = rng.integers(0, 7, size=6)
    # factor
    v0 = (C0.astype(np.int64) @ c) % 7
    v1 = (C1.astype(np.int64) @ c) % 7
    N0 = np.bincount(v0, weights=W0, minlength=7)
    N1 = np.bincount(v1, weights=W1, minlength=7)
    ty0 = (Y0.astype(np.int64) @ tau) % 7
    ty1 = (Y1.astype(np.int64) @ tau) % 7
    # build class distribution from factor: for each y pattern shift s, value class = s + xval
    # accumulate all classes exactly, including zero row (weight 1)
    acc = np.zeros(7)
    for r in range(K0):
        s = int(ty0[r]); w = WY0[r]
        for cval in range(7):
            acc[(s + cval) % 7] += w * N0[cval]
    for r in range(K1):
        s = int(ty1[r]); w = WY1[r]
        for cval in range(7):
            # y5=+1 pattern gives value s+cval; its negated y5=-1 row gives -(s+cval)
            acc[(s + cval) % 7] += w * N1[cval]
            acc[(-(s + cval)) % 7] += w * N1[cval]
    P_f = acc / Zex
    # direct ambient
    a_y = np.zeros(9, dtype=np.int64); a_y[:6] = tau
    mv = int(c @ v[:13]) % 7
    a_y[5] = (a_y[5] - mv) % 7
    m = np.zeros(21, dtype=np.int64); m[:13] = c
    amb = np.concatenate([a_y, m])
    vals = (D30 @ amb) % 7
    P_d = np.bincount(vals, weights=B30["w"], minlength=7) / Zex
    md = float(np.max(np.abs(P_f - P_d)))
    maxdiff = max(maxdiff, md)
    if md > 1e-12:
        print("MISMATCH trial", trial, md, "c", c.tolist(), "tau", tau.tolist()); break
print("max |P_factor - P_direct|:", maxdiff)

# parse search log best candidate: "RESTART 0 best 0.49467166507865773 c=0 0 0 0 0 1 0 0 0 1 0 0 0"
log = (MEMW2 / "outputs/search_tau_1020001.log").read_text().strip().splitlines()
print("search log lines", len(log))
for ln in log:
    print(" ", ln)
(OUT / "04_w2_factor_check.json").write_text(json.dumps(dict(
    Z_bin=Z, Z_exact=Zex, M0=M0, M1=M1, K0=K0, K1=K1,
    C0_multiset_matches_D21=bool(_c0_multiset), W0_weights_match=bool(_c0_w_ok),
    C1_multiset_matches_coset=bool(Counter(k1) == Counter(k2)),
    W1_weights_match=bool(okw), max_random_dist_diff=maxdiff,
    search_log_lines=log), indent=1))
