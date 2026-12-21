"""Cell-fiber LNS probes on the d=7 seed: remove one / several (x5,x6) cell fibers,
greedily repack the freed region, report gains."""
import json
import sys
import time
from itertools import combinations
from pathlib import Path

import numpy as np

import d7lib
import lns

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SEED = ROOT / "seeds" / "d7_M3686.txt"
rng = np.random.default_rng(777)
TRIES = int(sys.argv[1]) if len(sys.argv) > 1 else 12

pts = np.array(d7lib.load_points_txt(SEED), dtype=np.int64)
flat = lns.flat_of(pts)
st = lns.State(flat)
pos = np.full(lns.N, -1, dtype=np.int32)
pos[flat] = np.arange(len(flat), dtype=np.int32)

cell_of = {}
for i, p in enumerate(pts):
    cell_of.setdefault((int(p[5]), int(p[6])), []).append(i)
print("cells:", {str(k): len(v) for k, v in sorted(cell_of.items(), key=lambda kv: -len(kv[1]))})

def bdist(a, b):
    return max(min(abs(a[i] - b[i]), 7 - abs(a[i] - b[i])) for i in range(2))

keys = sorted(cell_of)
results = []

def trial(Ridx, label):
    Rflat = [int(flat[i]) for i in Ridx]
    for x in Rflat:
        st.remove(x)
    F = st.free()
    best = lns.greedy_many(st, F, rng, tries=TRIES)
    gain = len(best) - len(Ridx)
    rec = {"label": label, "m": len(Ridx), "freed": int(len(F)), "best_added": len(best), "gain": int(gain)}
    results.append(rec)
    if gain > 0:
        print("IMPROVEMENT", rec, "Rflat=", Rflat, "added=", [int(x) for x in best])
    for x in Rflat:
        st.add(x)
    assert st.M == 3686
    return rec

t0 = time.time()
# single cells
for k in keys:
    trial(cell_of[k], "cell%s" % (str(k),))
print("single-cell probes done %.1fs" % (time.time() - t0))
# adjacent cell pairs
for a, b in combinations(keys, 2):
    if bdist(a, b) <= 1:
        trial(cell_of[a] + cell_of[b], "cells%s+%s" % (str(a), str(b)))
print("adjacent-pair probes done %.1fs" % (time.time() - t0))
# all pairs of small cells (regardless of adjacency)
smalls = [k for k in keys if len(cell_of[k]) <= 20]
for a, b in combinations(smalls, 2):
    if bdist(a, b) > 1:
        trial(cell_of[a] + cell_of[b], "smalls%s+%s" % (str(a), str(b)))
print("small-pair probes done %.1fs" % (time.time() - t0))
# big + adjacent small cells (all neighbors)
for k in keys:
    if len(cell_of[k]) > 100:
        for k2 in keys:
            if k2 != k and bdist(k, k2) <= 1:
                trial(cell_of[k] + cell_of[k2], "big+adj %s+%s" % (str(k), str(k2)))
print("big+adjacent-small probes done %.1fs" % (time.time() - t0))

results.sort(key=lambda r: -r["gain"])
print("top results:")
for r in results[:15]:
    print("  ", r)
(HERE / "probe_cells_output.json").write_text(json.dumps({"tries": TRIES, "results": results}, indent=1) + "\n")
