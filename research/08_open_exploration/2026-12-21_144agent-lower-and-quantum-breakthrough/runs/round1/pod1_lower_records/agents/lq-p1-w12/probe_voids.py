"""Probe low-cover void centres: remove the m code points covering a vertex c,
greedily repack the freed region, report any net gain (m -> >m)."""
import json
import sys
import time
from pathlib import Path

import numpy as np

import d7lib
import lns

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SEED = ROOT / "seeds" / "d7_M3686.txt"

T = int(sys.argv[1]) if len(sys.argv) > 1 else 4
TRIES = int(sys.argv[2]) if len(sys.argv) > 2 else 8
rng = np.random.default_rng(20261221 + T)

pts = np.array(d7lib.load_points_txt(SEED), dtype=np.int64)
flat = lns.flat_of(pts)
st = lns.State(flat)
print("loaded M=", st.M, "cover sum", int(st.cover.sum()))

pos = np.full(lns.N, -1, dtype=np.int32)
pos[flat] = np.arange(len(flat), dtype=np.int32)

low = np.nonzero(st.cover <= T)[0]
print("vertices with cover<=%d: %d" % (T, len(low)))
groups = {}
t0 = time.time()
for v in low:
    digs = lns.DIGITS[v]
    bf = lns.box_flat(digs)
    owners = pos[bf]
    owners = owners[owners >= 0]
    R = tuple(sorted(int(o) for o in owners))
    assert len(R) == int(st.cover[v]), (v, len(R), st.cover[v])
    g = groups.get(R)
    if g is None:
        groups[R] = 1
    else:
        groups[R] = g + 1
print("built %d distinct covering sets from %d vertices in %.2fs" % (len(groups), len(low), time.time() - t0))
sizes = {}
for R in groups:
    sizes[len(R)] = sizes.get(len(R), 0) + 1
print("distinct R size histogram:", dict(sorted(sizes.items())))

improvements = []
stats = {"tested": 0, "better": 0, "equal": 0, "worse": 0, "best_gain": 0, "by_m": {}}
t0 = time.time()
items = sorted(groups.items(), key=lambda kv: (len(kv[0]), -kv[1]))
for gi, (R, multiplicity) in enumerate(items):
    m = len(R)
    if m == 0:
        continue
    dist = stats["by_m"].setdefault(m, {"tested": 0, "best_gain": 0, "best_added": 0, "freed_max": 0})
    Rflat = [int(flat[i]) for i in R]
    for x in Rflat:
        st.remove(x)
    F = st.free()
    d = dist
    d["freed_max"] = max(d["freed_max"], int(len(F)))
    best = lns.greedy_many(st, F, rng, tries=TRIES)
    gain = len(best) - m
    d["tested"] += 1
    d["best_gain"] = max(d["best_gain"], gain)
    d["best_added"] = max(d["best_added"], len(best))
    stats["tested"] += 1
    if gain > 0:
        stats["better"] += 1
        stats["best_gain"] = max(stats["best_gain"], gain)
        print("IMPROVEMENT source m=%d gain=%d freed=%d R=%s nverts=%d" % (m, gain, len(F), R, multiplicity))
        improvements.append({"R_idx": list(R), "m": m, "gain": int(gain), "added": [int(x) for x in best],
                             "freed": int(len(F)), "multiplicity": int(multiplicity)})
        if len(improvements) >= 5:
            # restore and stop early to report
            for x in best:
                st.add(x)
            break
    elif gain == 0:
        stats["equal"] += 1
    else:
        stats["worse"] += 1
    # restore: state is S0 (R removed; `best` was never inserted). Re-add R -> original.
    for x in Rflat:
        st.add(x)
    assert st.M == 3686 and int(st.cover.sum()) == 8061282
    # sanity: cover non-negative and M unchanged
    if gi % 2000 == 0:
        print("  ... %d/%d tested, elapsed %.1fs, stats=%s" % (gi, len(items), time.time() - t0,
              json.dumps({k: v for k, v in stats.items() if k != "by_m"})))
print("DONE tested=%d elapsed=%.1fs" % (stats["tested"], time.time() - t0))
print(json.dumps(stats, indent=1))
if improvements:
    (HERE / ("probe_voids_T%d_improvements.json" % T)).write_text(json.dumps(improvements) + "\n")
else:
    (HERE / ("probe_voids_T%d_improvements.json" % T)).write_text("[]\n")
(HERE / ("probe_voids_T%d_output.json" % T)).write_text(json.dumps({"T": T, "tries": TRIES, "groups": len(groups), "stats": stats}, indent=1) + "\n")
