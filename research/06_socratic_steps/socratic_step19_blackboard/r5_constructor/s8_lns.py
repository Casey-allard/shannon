"""Seat C driver: LNS improvement of k-zone codes (k = 2, 3, 4) built from one zone graph S_m.
usage: s8_lns.py L m mode iters na nb sub_tl workers seed start2.txt [start_k.txt]
mode: 2 (G1xG1), 3 (G2xG1), 4 (G2xG2), where G2 = G1xG1 restricted to start2 pairs + top pairs."""
import sys, time, math, numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from s5_hier import *

L, m, mode, iters, na, nb = map(int, sys.argv[1:7]); sub_tl = float(sys.argv[7]); wk = int(sys.argv[8]); seed = int(sys.argv[9])
start2 = sys.argv[10]; startk = sys.argv[11] if len(sys.argv) > 11 else None
lg = lambda s: print(s, flush=True)
G1 = level1(L, m)
idx1 = {G1["labels"][i][0]: i for i in range(len(G1["w"]))}


def read_entries(fn):
    out = []
    with open(fn) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            out.append(tuple(x.strip() for x in ln.split("||")))
    return out


E2 = [(idx1[a], idx1[b]) for a, b in read_entries(start2)]
W2 = sum(G1["w"][a] * G1["w"][b] for a, b in E2)
lg(f"L={L} m={m} mode={mode}: start 2-zone rate {rate(W2, 2*m):.6f} ({len(E2)} pairs)")
if mode == 2:
    Ga = Gb = G1; X = E2
else:
    fw = np.array([float(x) for x in G1["w"]]); o = np.argsort(-fw)
    top = sorted(((fw[a] * fw[b], int(a), int(b)) for a in o[:120] for b in o[:120]), reverse=True)
    R2 = list(dict.fromkeys(E2 + [(a, b) for _, a, b in top[:2500]]))
    G2 = product(G1, G1, R2); pos = {p: k for k, p in enumerate(R2)}
    I2 = [pos[p] for p in E2]
    if mode == 3:
        Ga, Gb = G2, G1; X = [(i, s) for i in I2 for s in G1["S1"]]
    else:
        Ga = Gb = G2; X = [(i, j) for i in I2 for j in I2]
    if startk:
        lab2 = {G2["labels"][i]: i for i in range(len(R2))}
        Xs = []
        for e in read_entries(startk):
            if mode == 3:
                Xs.append((lab2[e[:2]], idx1[e[2]]))
            else:
                Xs.append((lab2[e[:2]], lab2[e[2:]]))
        X = Xs
P = product(Ga, Gb, X); check_is(P, range(len(X)))
W0 = weight(P, range(len(X))); n = m * len(P["ms"])
lg(f" start k={len(P['ms'])}-zone: |X|={len(X)} rate={rate(W0, n):.6f}")
t0 = time.time()
fn = f"lns{len(P['ms'])}_L{L}_m{m}_s{seed}.txt"


def save(X):
    P = product(Ga, Gb, X); check_is(P, range(len(X)))
    write_code(P, range(len(X)), fn, f"levels<={L} (LNS checkpoint)")
    lg(f"   checkpoint rate={rate(weight(P, range(len(X))), n):.6f}")


X = lns_product(Ga, Gb, X, iters, na, nb, sub_tl, wk, seed, lg, save=save)
P = product(Ga, Gb, X); check_is(P, range(len(X)))
W = weight(P, range(len(X)))
lg(f" after LNS ({time.time()-t0:.0f}s): |X|={len(X)} W={W} rate={rate(W, n):.6f}")
write_code(P, range(len(X)), fn, f"levels<={L} (LNS)")
lg(f" wrote {fn}")
