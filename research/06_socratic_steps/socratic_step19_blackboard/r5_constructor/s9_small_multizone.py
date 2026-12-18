"""Seat C driver: 3- and 4-zone codes by SMALL restricted products (top-K pairs x top-K singles, no hint
inflation), then greedy completion with the product code as fallback, then LNS.
usage: s9_small_multizone.py L m mode K tl workers start2.txt lns_iters"""
import sys, time, math, numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from s5_hier import *
L, m, mode, K = map(int, sys.argv[1:5]); tl = float(sys.argv[5]); wk = int(sys.argv[6]); start2 = sys.argv[7]; li = int(sys.argv[8])
lg = lambda s: print(s, flush=True)
G1 = level1(L, m); idx1 = {G1["labels"][i][0]: i for i in range(len(G1["w"]))}
E2 = []
with open(start2) as fh:
    for ln in fh:
        if ln.startswith("#") or not ln.strip():
            continue
        a, b = [x.strip() for x in ln.split("||")]
        E2.append((idx1[a], idx1[b]))
fw = np.array([float(x) for x in G1["w"]]); o = np.argsort(-fw)
top = sorted(((fw[a] * fw[b], int(a), int(b)) for a in o[:150] for b in o[:150]), reverse=True)
R2 = list(dict.fromkeys(E2 + [(a, b) for _, a, b in top[:4000]]))
G2 = product(G1, G1, R2); pos = {p: k for k, p in enumerate(R2)}; I2 = [pos[p] for p in E2]
W2 = weight(G2, I2); W1 = weight(G1, G1["S1"])
if mode == 3:
    Ga, Gb = G2, G1; fb = [(i, s) for i in I2 for s in G1["S1"]]; base = W2 * W1
else:
    Ga, Gb = G2, G2; fb = [(i, j) for i in I2 for j in I2]; base = W2 * W2
n = m * (mode)
lg(f"L={L} m={m} mode={mode} K={K}: product baseline rate {rate(base, n):.6f}")
X = mis_product(Ga, Gb, K, K, fb, tl, wk, lg, greedy_thr=1e-6, add_hint_vertices=False, fallback=fb)
P = product(Ga, Gb, X); check_is(P, range(len(X))); W = weight(P, range(len(X)))
lg(f" after small CP-SAT + completion: |X|={len(X)} rate={rate(W, n):.6f}")
fn = f"sm{mode}_L{L}_m{m}_K{K}.txt"
write_code(P, range(len(X)), fn, f"levels<={L}")
if li:
    X = lns_product(Ga, Gb, X, li, 40, 40, 8, wk, 7, lg)
    P = product(Ga, Gb, X); check_is(P, range(len(X))); W = weight(P, range(len(X)))
    lg(f" after LNS: |X|={len(X)} rate={rate(W, n):.6f}")
    write_code(P, range(len(X)), fn, f"levels<={L} (+LNS)")
lg(f" wrote {fn}")
