"""Seat T: augment the corner blocked (s=2) levels<=2 code with blocked LEVEL-3 patterns (column generation).
Candidates = self-feasible level-3 blocked patterns compatible with every chosen pattern of the json code;
then a max independent set among them (equal weights (T/2)^3/6), compared with the plain V-only level-3 pattern
(weight T^3/6 = 8 blocked level-3 patterns).  usage: t_colour_l3.py code.json secs"""
import sys, json, math, itertools, time
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from t_colour import superletters, sconf, L5
from t_colour_code import merges
from t_mwis import mwis_ils

with open(sys.argv[1]) as fh:
    d = json.load(fh)
s = d["s"]; T = d["T"]
H, Lt = superletters(s)
Hs = ["".join(L5[c] for c in h) for h in H]
Ls = ["".join(L5[c] for c in x) for x in Lt]
CHL = np.array([[sconf(lt, h) for h in H] for lt in Lt]); CLL = np.array([[sconf(a, b) for b in Lt] for a in Lt])
def parse(nm):
    parts = nm.split("|"); g = [Hs.index(p.upper()) for p in parts[0::2]]; lam = [Ls.index(p.upper()) for p in parts[1::2]]
    return np.array(lam + g, dtype=np.int32), len(lam)
chosen = [parse(nm) for nm in d["patterns"]]
l = 3
P = np.array([list(lam) + list(g) for lam in itertools.product(range(len(Lt)), repeat=l)
              for g in itertools.product(range(len(H)), repeat=l + 1)], dtype=np.int32)
lam, gap = P[:, :l], P[:, l:]
ok = np.ones(len(P), bool)
for ev in merges(l, l):
    if all(k == "tt" and a == b for k, a, b in ev): continue
    M = np.ones(len(P), bool)
    for kind, a, b in ev:
        M &= CHL[lam[:, a], gap[:, b]] if kind != "tt" else CLL[lam[:, a], lam[:, b]]
    ok &= ~M
P = P[ok]
print(f"level-3 self-feasible: {len(P)}", flush=True)
def conf(X, l1, Y, l2):
    C = np.zeros((len(X), len(Y)), bool)
    lx, gx, ly, gy = X[:, :l1], X[:, l1:], Y[:, :l2], Y[:, l2:]
    for ev in merges(l1, l2):
        M = np.ones((len(X), len(Y)), bool)
        for kind, a, b in ev:
            if kind == "pq": M &= CHL[lx[:, a][:, None], gy[:, b][None, :]]
            elif kind == "qp": M &= CHL[ly[:, a][None, :], gx[:, b][:, None]]
            else: M &= CLL[lx[:, a][:, None], ly[:, b][None, :]]
            if not M.any(): break
        C |= M
    return C
alive = np.ones(len(P), bool)
for row, lc in chosen:
    if lc == 0:
        alive &= ~np.ones(len(P), bool) if False else alive   # all-heavy zone word vs level-3: check via merges(3,0)
    alive &= ~conf(P, l, row[None, :], lc)[:, 0]
Q = P[alive]
print(f"compatible with the {len(chosen)} chosen patterns: {len(Q)}", flush=True)
NS = int(sys.argv[3]) if len(sys.argv) > 3 else 6000
if len(Q) > NS:
    Q = Q[np.random.default_rng(7).choice(len(Q), NS, replace=False)]
    print(f"  random subsample of {NS} candidates", flush=True)
if len(Q) == 0: sys.exit()
C = np.zeros((len(Q), len(Q)), bool)
for i in range(0, len(Q), 1000):
    C[i:i + 1000] = conf(Q[i:i + 1000], l, Q, l)
C = C | C.T; np.fill_diagonal(C, False)
sol, wsum = mwis_ils(np.ones(len(Q)), C, iters=int(sys.argv[2]))
print(f"max independent level-3 blocked set found: {len(sol)} (break-even vs plain V-only level-3 pattern: > 8)", flush=True)
w3 = (T / s) ** 3 / 6
tail_old = sum(T ** k / math.factorial(k) for k in range(3, 60))
tail_new = sum(T ** k / math.factorial(k) for k in range(4, 60))
F_old = d["F"]; F_new = F_old - tail_old + tail_new + len(sol) * w3
print(f"T={T}: c old {math.log(F_old)/T:.6f} -> new {math.log(F_new)/T:.6f}")
def nm(row):
    f = lambda i, tab: tab[i]
    return Hs[row[l]] + "".join("|" + Ls[row[i]] + "|" + Hs[row[l + i + 1]] for i in range(l))
d2 = dict(d); d2["L"] = 3; d2["F"] = F_new; d2["c"] = math.log(F_new) / T
d2["patterns"] = d["patterns"] + [nm(Q[i]).replace("A", "a").replace("V", "v").replace("H", "h") for i in sol]
with open(sys.argv[1].replace(".json", "_L3.json"), "w") as fh:
    json.dump(d2, fh, indent=0)
