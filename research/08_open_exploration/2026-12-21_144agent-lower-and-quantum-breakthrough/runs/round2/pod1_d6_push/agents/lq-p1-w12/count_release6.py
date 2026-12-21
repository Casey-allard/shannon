"""Count distinct cover-sets R (|R|<=T) of d6 M=1120 and the size |F| of the
freed region (vertices whose covering set is contained in R), per |R|."""
import json
import sys
import time
from pathlib import Path

import numpy as np

import d6lib
import lns6

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
START = ROOT / "START_d6_M1120.json"
T = int(sys.argv[1]) if len(sys.argv) > 1 else 8

doc, pts_list = d6lib.load_witness_json(START)
pts = np.array(pts_list, dtype=np.int64)
M0 = len(pts)
flat = lns6.flat_of(pts)
st = lns6.State(flat)
pos = np.full(lns6.N, -1, dtype=np.int32)
pos[flat] = np.arange(M0, dtype=np.int32)

low = np.nonzero(st.cover <= T)[0]
groups = {}
t0 = time.time()
for v in low:
    owners = pos[lns6.box_flat(lns6.DIGITS[int(v)])]
    owners = owners[owners >= 0]
    R = tuple(sorted(int(o) for o in owners))
    groups[R] = groups.get(R, 0) + 1
print("T=%d vertices=%d distinct_R=%d build=%.1fs" % (T, len(low), len(groups), time.time() - t0))

stats = {}
t0 = time.time()
items = sorted(groups.items(), key=lambda kv: (len(kv[0]), -kv[1]))
for gi, (R, mult) in enumerate(items):
    m = len(R)
    d = stats.setdefault(m, {"sets": 0, "freed_min": 10 ** 9, "freed_max": 0, "freed_sum": 0,
                             "freed_le64": 0, "freed_le128": 0, "freed_le256": 0})
    Rflat = [int(flat[i]) for i in R]
    for x in Rflat:
        st.remove(x)
    F = st.free()
    nf = int(len(F))
    d["sets"] += 1
    d["freed_min"] = min(d["freed_min"], nf)
    d["freed_max"] = max(d["freed_max"], nf)
    d["freed_sum"] += nf
    d["freed_le64"] += int(nf <= 64)
    d["freed_le128"] += int(nf <= 128)
    d["freed_le256"] += int(nf <= 256)
    for x in Rflat:
        st.add(x)
    assert st.M == M0
print("freed-region scan %.1fs" % (time.time() - t0))
for m in sorted(stats):
    d = stats[m]
    print("m=%d sets=%d freed[min=%d mean=%.1f max=%d] <=64:%d <=128:%d <=256:%d" % (
        m, d["sets"], d["freed_min"], d["freed_sum"] / d["sets"], d["freed_max"],
        d["freed_le64"], d["freed_le128"], d["freed_le256"]))
out = {"T": T, "vertices": int(len(low)), "distinct_R": len(groups),
       "size_hist": {}, "stats": {str(k): v for k, v in stats.items()}}
for R in groups:
    out["size_hist"][str(len(R))] = out["size_hist"].get(str(len(R)), 0) + 1
(HERE / ("count_release6_T%d_output.json" % T)).write_text(json.dumps(out, indent=1) + "\n")
