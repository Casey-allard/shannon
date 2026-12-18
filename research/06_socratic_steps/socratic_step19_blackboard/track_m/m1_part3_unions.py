#!/usr/bin/env python3
"""Track M1 — exact re-creation of the four Step-18 PART-3 '3-frame unions' (strike1b_deep_cavities_and_keller.py
lines 337-369): U = S710 u (I5[:, perm] * sgns + t) with t the best-overlap translation among 100 draws of
default_rng(42 + p_idx).  Writes m1/part3_union_<p>.txt."""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as f:
    b5 = json.load(f)
def decode_words(words):
    idx = np.array(words, dtype=np.int64); pts = np.zeros((len(idx), 5), dtype=np.int8)
    for j in range(5):
        pts[:, j] = idx % 7; idx //= 7
    return pts
I5 = decode_words(b5["I_tandon"])
allidx = set()
for k in ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]:
    allidx |= set(int(w) for w in b5[k])
S710 = decode_words(sorted(allidx))
perms = [([0, 1, 2, 3, 4], [1, 1, 1, 1, -1]), ([0, 2, 4, 1, 3], [1, 1, 1, 1, 1]),
         ([4, 3, 2, 1, 0], [1, 1, 1, 1, 1]), ([1, 0, 2, 3, 4], [1, 1, 1, 1, 1])]
os.makedirs(os.path.join(HERE, "m1"), exist_ok=True)
meta = {}
s710_set = set(map(tuple, S710.tolist()))
for p_idx, (perm, sgns) in enumerate(perms):
    Z5 = (I5[:, perm] * np.array(sgns, dtype=np.int8)) % 7
    rng = np.random.default_rng(42 + p_idx)
    best_ov, best_Z, best_t = -1, None, None
    for _ in range(100):
        t = rng.integers(0, 7, size=5, dtype=np.int8)
        Zt = (Z5 + t) % 7
        ov = sum(1 for row in Zt.tolist() if tuple(row) in s710_set)
        if ov > best_ov:
            best_ov, best_Z, best_t = ov, Zt, t
    U = np.array(sorted(s710_set | set(map(tuple, best_Z.tolist()))), dtype=np.int64)
    np.savetxt(os.path.join(HERE, f"m1/part3_union_{p_idx}.txt"), U, fmt="%d")
    meta[p_idx] = {"perm": perm, "sgns": sgns, "t": best_t.tolist(), "overlap": best_ov, "n": len(U)}
    print(p_idx, meta[p_idx])
with open(os.path.join(HERE, "m1/part3_meta.json"), "w") as f:
    json.dump(meta, f, indent=1)
