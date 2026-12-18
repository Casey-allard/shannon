"""Seat C driver: 2-, 3-, 4-zone codes on H6 by restricted products of one zone graph.
usage: s6_run_hier.py L m K tl workers [K2pairs] [hint2zone.txt]"""
import sys, time, math, numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from s5_hier import *

L, m, K, tl, wk = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
K2p = int(sys.argv[6]) if len(sys.argv) > 6 else 900
hintf = sys.argv[7] if len(sys.argv) > 7 else None
lg = lambda s: print(s, flush=True)
G1 = level1(L, m)
S1 = G1["S1"]
W1 = weight(G1, S1)
lg(f"L={L} m={m}: |V1|={len(G1['w'])} 1-zone W={W1} rate={rate(W1, m):.6f}")
hint = [(a, b) for a in S1 for b in S1]
if hintf:
    idx = {G1["labels"][i][0]: i for i in range(len(G1["w"]))}
    hh = []
    with open(hintf) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            a, b = [x.strip() for x in ln.split("||")]
            if a in idx and b in idx:
                hh.append((idx[a], idx[b]))
    if weight({"w": [G1["w"][i] * G1["w"][j] for i, j in hh]}, range(len(hh))) > W1 * W1:
        hint = hh
IS2 = mis_product(G1, G1, K, K, hint, tl, wk, lg)
G2full = {"w": None}
W2 = sum(G1["w"][a] * G1["w"][b] for a, b in IS2)
lg(f" 2-zone ({m}+{m}): W={W2} rate={rate(W2, 2*m):.6f}")
P2 = product(G1, G1, IS2); check_is(P2, range(len(IS2)))
write_code(P2, range(len(IS2)), f"hz2_L{L}_m{m}_K{K}.txt", f"levels<={L}")
# R2 = IS2 + top pairs
fw = np.array([float(x) for x in G1["w"]]); o = np.argsort(-fw)
top = []
for a in o[:200]:
    for b in o[:200]:
        top.append((fw[a] * fw[b], int(a), int(b)))
top.sort(reverse=True)
R2 = list(dict.fromkeys(IS2 + [(a, b) for _, a, b in top[:K2p]]))
G2 = product(G1, G1, R2)
pos = {p: k for k, p in enumerate(R2)}
I2 = [pos[p] for p in IS2]
# 3-zone
IS3 = mis_product(G2, G1, K, K, [(i, s) for i in I2 for s in S1], tl, wk, lg)
P3 = product(G2, G1, IS3); check_is(P3, range(len(IS3)))
W3 = weight(P3, range(len(IS3)))
lg(f" 3-zone ({m}+{m}+{m}): W={W3} rate={rate(W3, 3*m):.6f}  (product 2z x 1z: {rate(W2*W1, 3*m):.6f})")
write_code(P3, range(len(IS3)), f"hz3_L{L}_m{m}_K{K}.txt", f"levels<={L}")
# 4-zone
IS4 = mis_product(G2, G2, K, K, [(i, j) for i in I2 for j in I2], tl, wk, lg)
P4 = product(G2, G2, IS4); check_is(P4, range(len(IS4)))
W4 = weight(P4, range(len(IS4)))
lg(f" 4-zone ({m}x4): W={W4} rate={rate(W4, 4*m):.6f}  (product 2z x 2z: {rate(W2*W2, 4*m):.6f})")
write_code(P4, range(len(IS4)), f"hz4_L{L}_m{m}_K{K}.txt", f"levels<={L}")
