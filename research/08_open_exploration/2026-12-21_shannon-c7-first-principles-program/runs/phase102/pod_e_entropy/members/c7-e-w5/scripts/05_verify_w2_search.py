#!/usr/bin/env python3
"""p102-w5: verify w2 search_tau_1020001.log best values by exhaustive tau maximization
(independently via the verified factor tables), and compute exact distribution/gains."""
from __future__ import annotations
import json, sys, struct, re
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
    sz = struct.calcsize(fmt); out = struct.unpack_from("<" + fmt * n, raw, pos); pos += sz * n; return out
Z, u, pstar = rd("d", 3); M0, M1, K0, K1 = rd("i", 4)
def rdarr(dtype, n, w):
    global pos
    a = np.frombuffer(raw, dtype=dtype, count=n, offset=pos); pos += n * w; return a
C0 = rdarr(np.int8, M0 * 13, 1).reshape(M0, 13)
W0 = rdarr("<f8", M0, 8)
C1 = rdarr(np.int8, M1 * 13, 1).reshape(M1, 13)
W1 = rdarr("<f8", M1, 8)
Y0 = rdarr(np.int8, K0 * 6, 1).reshape(K0, 6)
WY0 = rdarr("<f8", K0, 8)
Y1 = rdarr(np.int8, K1 * 6, 1).reshape(K1, 6)
WY1 = rdarr("<f8", K1, 8)
Zex = A.load("n30new")["Z"]; uu = A.U
# enumerate tau in F7^6 as base-7 digits consistent with eval.cpp: tv[j]=x%7; x/=7
x = np.arange(7 ** 6, dtype=np.int64)
taumat = np.stack([(x // (7 ** j)) % 7 for j in range(6)], axis=1)  # (117649,6)
YV0 = (taumat @ Y0.astype(np.int64).T) % 7   # (NT,K0)
YV1 = (taumat @ Y1.astype(np.int64).T) % 7
print("tables", YV0.shape, YV1.shape)
log = (MEMW2 / "outputs/search_tau_1020001.log").read_text().strip().splitlines()
entries = []
for ln in log:
    m = re.match(r"RESTART (\d+) best ([0-9.eE+-]+) c=([0-9 ]+)", ln)
    if not m:
        continue
    c = np.array([int(t) for t in m.group(3).split()], dtype=np.int64)
    entries.append((int(m.group(1)), float(m.group(2)), c))
print("parsed entries", len(entries))
results = []
for rr, claimed, c in entries:
    v0 = (C0.astype(np.int64) @ c) % 7
    v1 = (C1.astype(np.int64) @ c) % 7
    N0 = np.bincount(v0, weights=W0, minlength=7)
    N1 = np.bincount(v1, weights=W1, minlength=7)
    Q0 = np.array([N0[(1 - s) % 7] + N0[(6 - s) % 7] for s in range(7)])
    Q1 = np.array([N1[(1 - s) % 7] + N1[(6 - s) % 7] for s in range(7)])
    # value/total good numerator = sum_r WY0[r]*Q0[YV0[tau,r]] + 2 sum_r WY1[r]*Q1[YV1[tau,r]]
    g = np.zeros(7 ** 6)
    for r in range(K0):
        g += WY0[r] * Q0[YV0[:, r]]
    for r in range(K1):
        g += 2.0 * WY1[r] * Q1[YV1[:, r]]
    p = g / Zex
    bi = int(np.argmax(p))
    results.append(dict(restart=rr, claimed=claimed, recomputed=float(p[bi]),
                        diff=float(p[bi] - claimed), tau=[int(z) for z in taumat[bi]],
                        c=[int(z) for z in c]))
    print(f"restart {rr}: claimed {claimed:.17g} recomputed {p[bi]:.17g} diff {p[bi]-claimed:.3e}", flush=True)
best = max(results, key=lambda z: z["recomputed"])
print("BEST recomputed", best["recomputed"], "c", best["c"], "tau", best["tau"], "pstar", A.PSTAR)
# check max diff
maxdiff = max(abs(r["diff"]) for r in results)
print("max |claimed-recomputed|", maxdiff)
# best candidate exact distribution & gains in the pivot chart t=(tau,c)
c = np.array(best["c"], dtype=np.int64); tau = np.array(best["tau"], dtype=np.int64)
t_piv = np.concatenate([tau, c])
d = A.distribution("n30new", t_piv, exact=True)
from decimal import Decimal
print("exact distribution: p0..p6:", [x[:24] for x in d["p"]])
print("p_plus", d["p_plus"][:40], "p2", d["p2"][:30], "p3", d["p3"][:30])
g21 = A.exact_gain("n21", d["p_plus"], d["p2"], d["p3"])
g12 = A.exact_gain("n12", d["p_plus"], d["p2"], d["p3"])
print("G21", str(g21)[:40], "G12", str(g12)[:40])
print("theta30 exact 1-1/Z-pstar:", str(Decimal(1)-Decimal(1)/Decimal(d["Z"])-Decimal(A.PSTAR))[:50])
res = dict(results=results, max_abs_diff=float(maxdiff), best=best,
           best_p1_dec=str(d["p_plus"]), best_p2_dec=str(d["p2"]), best_p3_dec=str(d["p3"]),
           best_G21=str(g21), best_G12=str(g12), best_t_pivot=t_piv.tolist())
(OUT / "05_w2_search_check.json").write_text(json.dumps(res, indent=1))
