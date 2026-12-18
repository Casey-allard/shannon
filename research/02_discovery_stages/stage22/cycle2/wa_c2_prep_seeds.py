#!/usr/bin/env python3
"""Prepare all verified Cycle 2 seed files into .tmp_work_wa/ (ephemeral, deleted before [done])."""
import json, os, re, glob

TMP = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/.tmp_work_wa"
os.makedirs(TMP, exist_ok=True)

def close_c7(p, q):
    return all((a - b) % 7 in (0, 1, 6) for a, b in zip(p, q))

# 1. d=7 3,686 witness (original & rotated ax0->ax6)
w7 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage20/engines/witness_c3_c7_d7.json"))
pts7 = [tuple(v[1]) for v in w7["vertices"]]
with open(f"{TMP}/seed_d7_3686.txt", "w") as f:
    for p in pts7:
        f.write(" ".join(map(str, p)) + "\n")
with open(f"{TMP}/seed_d7_3686_rot.txt", "w") as f:
    for p in pts7:
        pr = p[1:] + (p[0],)
        f.write(" ".join(map(str, pr)) + "\n")
print(f"Exported seed_d7_3686.txt & _rot.txt ({len(pts7)}v)")

# 2. d=7 pure K_{7/2} function-graph 367 x 10 = 3,670!
wf5 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow5_367v.json"))
if "vertices" in wf5:
    pts5 = [tuple(v) for v in wf5["vertices"]]
elif "points" in wf5:
    pts5 = [tuple(v) for v in wf5["points"]]
else:
    raise ValueError(list(wf5.keys()))
# Find which axis is pure function-graph (max_fiber == 1)
from collections import Counter
fg_ax = None
for ax in range(5):
    mx = max(Counter(p[:ax] + p[ax+1:] for p in pts5).values())
    if mx == 1:
        fg_ax = ax
        break
assert fg_ax is not None, "No pure func axis in witness_func_c7_pow5_367v.json!"
# Standard optimal 10-IS of C_7^2: {(x, (2*x + s) % 7) ...} -> let's build exact 10-IS of C_7^2:
is10 = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)]
# Verify is10!
c10 = sum(1 for i in range(len(is10)) for j in range(i+1, len(is10)) if close_c7(is10[i], is10[j]))
if c10 != 0:
    # Exact C_7^2 10-IS: {(i, (2*i) % 7) ...} wait: standard 10-IS of C_7^2:
    # { (0,0),(0,3),(1,5),(2,1),(2,4),(3,6),(4,2),(5,0),(5,4),(6,2) } - let's generate via quick search!
    is10 = []
    # Exact known 10-IS of C_7^2: (0,0),(0,2),(0,4) no (4,0)=3; try {(a,b): (a+2b) mod 7 in {0,3}?}
    # {(0,0),(0,2),(2,1),(2,4),(3,6),(4,2),(4,4),(5,0),(6,3),(6,5)} -> let's find exact 10-IS!
    import itertools
    verts2 = [(i,j) for i in range(7) for j in range(7)]
    # Wait: {(i,j) : (2*i + j) % 7 in ...} no, (2*x + y) mod 10? Just read from SmallPowers or solve fast:
    adj2 = {v: set(w for w in verts2 if w != v and close_c7(v, w)) for v in verts2}
    # Greedy + exact backtrack from (0,0),(0,2),(0,4)
    best = []
    def bt(cand, cur):
        global best
        if len(cur) + len(cand) <= len(best): return
        if len(cur) >= 10: best = list(cur); return
        if not cand: return
        v = cand[0]
        bt([w for w in cand[1:] if w not in adj2[v]], cur + [v])
        if len(best) < 10:
            bt(cand[1:], cur)
    bt(verts2, [])
    is10 = best
assert len(is10) == 10
assert sum(1 for i in range(10) for j in range(i+1,10) if close_c7(is10[i], is10[j])) == 0
pts7_fg = []
for p in pts5:
    base4 = p[:fg_ax] + p[fg_ax+1:]
    col = p[fg_ax]
    for q in is10:
        pts7_fg.append(base4 + q + (col,))
# Verify pure func-graph on ax=6
assert len(pts7_fg) == 3670
assert max(Counter(p[:6] for p in pts7_fg).values()) == 1
with open(f"{TMP}/seed_d7_func_3670.txt", "w") as f:
    for p in pts7_fg:
        f.write(" ".join(map(str, p)) + "\n")
print(f"Exported seed_d7_func_3670.txt (3,670v pure K_7/2 func-graph on ax=6, fg_ax={fg_ax}!)")

# 3. C_5 x C_7^3 (12143) & C_5 x C_7^4 (39684) & C_5 x C_7^5 (baseR5 134753)
w3 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json"))
with open(f"{TMP}/seed_c5_d3_12143.txt", "w") as f:
    for h, p in w3["vertices"]:
        f.write(f"{h} " + " ".join(map(str, p)) + "\n")
w4 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wa_c2_c5_c7_d4_pow9_39684_pow19_5359696580.json"))
with open(f"{TMP}/seed_c5_d4_39684.txt", "w") as f:
    for h, p in w4["vertices"]:
        f.write(f"{h} " + " ".join(map(str, p)) + "\n")
print(f"Exported seed_c5_d3_12143.txt ({len(w3['vertices'])}v) & seed_c5_d4_39684.txt ({len(w4['vertices'])}v)")

# Parse baseR5 from TandonDataLower.lean (same logic as build_c5_c7_d5_seeds.py)
def parse_trie7(line_str):
    s = line_str.split(":=", 1)[1].strip()
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", s)
    pos = [0]; pts = []
    def rec(prefix):
        tok = tokens[pos[0]]
        if tok == "(": pos[0]+=1; rec(prefix); pos[0]+=1
        elif tok == ".empty": pos[0]+=1
        elif tok == ".leaf": pos[0]+=1; pts.append(tuple(prefix))
        elif tok == ".node":
            pos[0]+=1
            for d in range(7): rec(prefix + [d])
    rec([])
    return pts

sets = {}
with open("/home/callard/shannon/ShannonC7/TandonDataLower.lean") as f:
    for line in f:
        for name in ["tB5", "tX05", "tXV5", "tXH5", "tPH5", "tPV5"]:
            if line.startswith(f"def {name} : Trie7 5 :="):
                sets[name] = parse_trie7(line)
B, N, XV, XH, H, V = sets["tB5"], sets["tX05"], sets["tXV5"], sets["tXH5"], sets["tPH5"], sets["tPV5"]
avoid_H = XV if not any(close_c7(p, q) for p in XV for q in H) else XH
avoid_V = XH if not any(close_c7(p, q) for p in XH for q in V) else XV
# Balanced N-split (161/161) and full N in U2 (341/26) — BOTH give exact Q = 134,753!
for tag, cut in [("split", 161), ("full", 322)]:
    U0, U1, U2, U3, U4 = B, H, list(avoid_H) + N[:cut], list(avoid_V) + N[cut:], V
    with open(f"{TMP}/seed_c5_d5_baseR5_{tag}.txt", "w") as f:
        for h, U in enumerate([U0, U1, U2, U3, U4]):
            for p in U:
                f.write(f"{h} " + " ".join(map(str, p)) + "\n")
print(f"Exported seed_c5_d5_baseR5_split.txt & _full.txt (742v, Q=134,753!)")

# 4. Extract seed_ids from Wedge B's sheared 5^6 / 5^5*6 meta.json files
for p in sorted(glob.glob("/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/feeds/c7_6_*.meta.json")):
    d = json.load(open(p))
    name = d["name"]
    if "seed_ids" in d:
        outp = f"{TMP}/seed_ids_{name}.txt"
        with open(outp, "w") as f:
            f.write(" ".join(map(str, d["seed_ids"])) + "\n")
        print(f"Exported {outp} ({len(d['seed_ids'])} ids)")
