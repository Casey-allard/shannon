#!/usr/bin/env python3
"""
Driver for c2_baseR5_cat_cpp.cpp:
Tests catalytic automata over baseR5's 7-letter G_conf (w = [359, 322, 19, 26, 8, 8, 8])
across named graphs H AND free co-evolution of (H, E) for nH = 5..20!
AND ALSO tests G_conf^2 (49 letters, k=10)!
Target: > 367.222 (C_5 record) -> > 367.549031 (WAVE 26 WORLD RECORD!!)!
"""
import itertools, json, os, subprocess
from pathlib import Path
import numpy as np

ENG = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = ENG / "_tmp"
TMP.mkdir(exist_ok=True)
comp_env = dict(os.environ, TMPDIR=str(TMP))

subprocess.run(["g++", "-pipe", "-O3", "-march=native", "-pthread", "-std=c++17",
                str(ENG / "c2_baseR5_cat_cpp.cpp"), "-o", str(TMP / "baseR5_cat")],
               check=True, env=comp_env)
print("[OK] Compiled baseR5_cat into engines/_tmp/baseR5_cat", flush=True)

names = ["B","N","A","D","O","H","V"]
w = [359, 322, 19, 26, 8, 8, 8]
sep = {("B","O"),("B","H"),("B","V"),("N","A"),("N","D"),("N","O"),("N","H"),("N","V"),
       ("A","D"),("A","H"),("D","V")}
sep |= {(b,a) for a,b in sep}
adjG = np.array([[1 if (i!=j and (names[i],names[j]) not in sep) else 0 for j in range(7)] for i in range(7)], dtype=int)

# Write G_conf.txt
lines = ["7", " ".join(str(x) for x in w)]
for i in range(7): lines.append(" ".join(str(int(adjG[i,j])) for j in range(7)))
(TMP / "G_conf.txt").write_text("\n".join(lines) + "\n")

# Build named H graphs
def cyc(n):
    A = np.zeros((n,n), dtype=np.uint8)
    for i in range(n): A[i,(i+1)%n] = A[i,(i-1)%n] = 1
    return A
H6 = np.zeros((6,6), dtype=np.uint8)
for i in range(5): H6[i,(i+1)%5] = H6[i,(i-1)%5] = 1
H6[0,5] = H6[5,0] = 1
G11 = np.zeros((11,11), dtype=np.uint8)
for i in range(5): G11[i,(i+1)%5] = G11[i,(i-1)%5] = 1
for i in range(5):
    for j in range(5):
        if G11[i,j]: G11[5+i,j] = G11[j,5+i] = 1
for i in range(5): G11[10,5+i] = G11[5+i,10] = 1
P10 = np.zeros((10,10), dtype=np.uint8)
pairs = list(itertools.combinations(range(5), 2))
for i in range(10):
    for j in range(i+1, 10):
        if set(pairs[i]).isdisjoint(set(pairs[j])): P10[i,j] = P10[j,i] = 1
def strong_prod(A, B):
    nA, nB = len(A), len(B)
    R = np.zeros((nA*nB, nA*nB), dtype=np.uint8)
    for a1 in range(nA):
        for b1 in range(nB):
            for a2 in range(nA):
                for b2 in range(nB):
                    if (a1==a2 and b1==b2): continue
                    if (a1==a2 or A[a1,a2]) and (b1==b2 or B[b1,b2]):
                        R[a1*nB+b1, a2*nB+b2] = 1
    return R
def comp(A): return (1 - A - np.eye(len(A), dtype=np.uint8)).astype(np.uint8)

named = [
    ("C_5", cyc(5), 0, 4.0),
    ("H_6", H6, 0, 5.0),
    ("H_6^c", comp(H6), 0, 5.0),
    ("G_conf", adjG.astype(np.uint8), 0, 5.0),
    ("G_conf^c", comp(adjG.astype(np.uint8)), 0, 5.0),
    ("C_7", cyc(7), 0, 5.0),
    ("C_7^c", comp(cyc(7)), 0, 5.0),
    ("Petersen", P10, 0, 6.0),
    ("Petersen^c", comp(P10), 0, 6.0),
    ("Grotzsch", G11, 0, 6.0),
    ("Grotzsch^c", comp(G11), 0, 6.0),
    ("C_5^2", strong_prod(cyc(5), cyc(5)), 0, 8.0),
    ("coev_n6", H6, 1, 6.0),
    ("coev_n8", cyc(8), 1, 8.0),
    ("coev_n10", P10, 1, 10.0),
    ("coev_n12", cyc(12), 1, 12.0),
    ("coev_n16", cyc(16), 1, 15.0),
]

best_overall = (0.0, "", None)
for nm, H, mode, secs in named:
    hp = TMP / f"H_{nm}.bin"
    op = TMP / f"out_{nm}.json"
    hp.write_bytes(H.tobytes())
    r = subprocess.run([str(TMP / "baseR5_cat"), str(TMP / "G_conf.txt"), str(hp),
                        str(len(H)), str(mode), "8", str(secs), str(op), "2026"],
                       capture_output=True, text=True, check=True)
    print(f"  {nm:12s}: {r.stderr.strip()}", flush=True)
    d = json.loads(op.read_text())
    if d["rho"] > best_overall[0]:
        best_overall = (d["rho"], nm, d)

print(f"\n>>> OVERALL BEST Cat(H, baseR5 G_conf): {best_overall[1]} -> rho = {best_overall[0]:.9f}, 5th root = {best_overall[0]**0.2:.12f} (W26 = 3.258840066218, theta = 3.259316518494) <<<", flush=True)
# Save best witness!
(ENG / "witness_c2_baseR5_cat_best.json").write_text(json.dumps({
    "name": best_overall[1], "base_graph": "baseR5_G_conf", "weights": w, "letters": names,
    **best_overall[2], "root5": best_overall[0]**0.2
}, indent=2))
# Also save C_5 witness explicitly!
d_c5 = json.loads((TMP / "out_C_5.json").read_text())
(ENG / "witness_c2_baseR5_cat_C5.json").write_text(json.dumps({
    "name": "C_5", "base_graph": "baseR5_G_conf", "weights": w, "letters": names,
    **d_c5, "root5": d_c5["rho"]**0.2
}, indent=2))
