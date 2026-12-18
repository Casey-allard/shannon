"""Certified UB on theta(G_m[level l]) for ONE level, via exact self-feasibility at m, exact finite-m
relation within the level, and clique-merging of same-label groups (Lemma R2; only raises theta).
usage: u_level.py BASE m l [nomerge]   -> writes lvl_<BASE>_m<m>_l<l>.json/.npz
"""
import sys, json, math, time, os
from fractions import Fraction
import numpy as np
import mpmath as mp
from u_patterns import base, raw_patterns, self_feasible, conflict, pat_weight, dominate, name
from u_theta import theta_cvx, theta_admm2, certify_ub

mp.mp.dps = 40
bn, m, l = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
merge = not (len(sys.argv) > 4 and sys.argv[4] == "nomerge")
B = base(bn)
t0 = time.time()
P = raw_patterns(B, l)
if l == m:
    P = P[np.all(P[:, l:] == B["heavy"][0], axis=1)]
P = P[self_feasible(B, P, l, m)]
w = [pat_weight(B, p, l, m) for p in P]
A = conflict(B, P, l, P, l, m, same=True)
A = A | A.T
print(f"{bn} m={m} level {l}: {len(P)} self-feasible ({time.time()-t0:.0f}s)", flush=True)
if merge:
    keyd = {}
    for i, p in enumerate(P):
        keyd.setdefault(tuple(int(v) for v in p[:l]), []).append(i)
    groups = list(keyd.values())
    ng = len(groups)
    Ag = np.zeros((ng, ng), bool)
    for a in range(ng):
        for b in range(a + 1, ng):
            Ag[a, b] = Ag[b, a] = bool(A[np.ix_(groups[a], groups[b])].all())
    wg = [max(w[i] for i in G) for G in groups]
else:
    groups = [[i] for i in range(len(P))]; Ag = A; wg = w
keep = dominate(wg, Ag)
Ar = Ag[np.ix_(keep, keep)]; wr = [wg[i] for i in keep]
wm = max(wr); wn = np.array([float(Fraction(x, wm)) for x in wr])
print(f"  {len(groups)} vertices after merge, {len(wr)} after domination", flush=True)
if len(wn) <= 110:
    _, _, X, Y = theta_cvx(wn, Ar)
else:
    _, X, Y, _ = theta_admm2(wn, Ar, tol=1e-7, tmax=float(os.environ.get("ADMM_TMAX", "3000")), log=lambda s: print(s, flush=True), every=200)
ub, lmax = certify_ub(wn, Ar, Y)
UB = mp.mpf(ub) * wm
print(f"RESULT level {bn} m={m} l={l}: theta(G_m[level l]) <= {mp.nstr(UB, 20)}", flush=True)
with open(f"lvl_{bn}_m{m}_l{l}{'' if merge else '_nm'}.json", "w") as fh:
    json.dump(dict(base=bn, m=m, level=l, merged=merge, n=len(wr), ub=mp.nstr(UB, 30)), fh, indent=1)
np.savez_compressed(f"lvl_{bn}_m{m}_l{l}{'' if merge else '_nm'}.npz", A=Ar, wts=np.array([str(x) for x in wr]), Y=Y,
                    names=np.array([" ; ".join(name(B, P[i], l) for i in groups[k]) for k in keep]))
