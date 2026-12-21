"""d=6 void-centre LNS probe: enumerate distinct covering sets R (|R|<=T) of
vertices v (cover[v]<=T), remove R, greedily repack the freed region.

If a strictly larger set is found, save it as witness_d6_M*.json (after two
independent exact checks) plus sha256. Always restores the base state so every
trial is relative to the same seed.

Usage: python3 -B -W error probe_voids6.py [T] [TRIES] [max_tests]
"""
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

T = int(sys.argv[1]) if len(sys.argv) > 1 else 2
TRIES = int(sys.argv[2]) if len(sys.argv) > 2 else 8
MAX_TESTS = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
rng = np.random.default_rng(20261221 + 100 * T + TRIES)

doc, pts_list = d6lib.load_witness_json(START)
pts = np.array(pts_list, dtype=np.int64)
M0 = len(pts)
flat = lns6.flat_of(pts)
st = lns6.State(flat)
pos = np.full(lns6.N, -1, dtype=np.int32)
pos[flat] = np.arange(M0, dtype=np.int32)
print("loaded d6 M=%d sha=%s" % (M0, d6lib.sha256_file(START)))

low = np.nonzero(st.cover <= T)[0]
print("T=%d: vertices with cover<=T: %d" % (T, len(low)))
groups = {}
t0 = time.time()
for v in low:
    owners = pos[lns6.box_flat(lns6.DIGITS[int(v)])]
    owners = owners[owners >= 0]
    R = tuple(sorted(int(o) for o in owners))
    assert len(R) == int(st.cover[v])
    groups[R] = groups.get(R, 0) + 1
print("built %d distinct covering sets in %.2fs" % (len(groups), time.time() - t0))
sizes = {}
for R in groups:
    sizes[len(R)] = sizes.get(len(R), 0) + 1
print("distinct R size histogram:", dict(sorted(sizes.items())))

improvements = []
stats = {"T": T, "tries": TRIES, "tested": 0, "better": 0, "equal": 0, "worse": 0,
         "best_gain": 0, "by_m": {}}
items = sorted(groups.items(), key=lambda kv: (len(kv[0]), -kv[1]))
t0 = time.time()
for gi, (R, multiplicity) in enumerate(items):
    if stats["tested"] >= MAX_TESTS:
        break
    m = len(R)
    if m == 0:
        continue
    d = stats["by_m"].setdefault(m, {"tested": 0, "best_gain": 0, "best_added": 0, "freed_max": 0})
    Rflat = [int(flat[i]) for i in R]
    for x in Rflat:
        st.remove(x)
    F = st.free()
    d["freed_max"] = max(d["freed_max"], int(len(F)))
    best = lns6.greedy_many(st, F, rng, tries=TRIES)
    gain = len(best) - m
    d["tested"] += 1
    d["best_gain"] = max(d["best_gain"], gain)
    d["best_added"] = max(d["best_added"], len(best))
    stats["tested"] += 1
    if gain > 0:
        stats["better"] += 1
        stats["best_gain"] = max(stats["best_gain"], gain)
        new_flat = [int(f) for i, f in enumerate(flat) if i not in set(R)] + [int(x) for x in best]
        new_pts = lns6.DIGITS[np.array(new_flat, dtype=np.int64)].astype(int)
        ok, vd = d6lib.verify_two_methods(new_pts)
        print("IMPROVEMENT m=%d gain=%d freed=%d newM=%d verified=%s R=%s" % (
            m, gain, len(F), len(new_flat), ok, R))
        rec = {"R_idx": list(R), "m": m, "gain": int(gain), "added": [int(x) for x in best],
               "newM": int(len(new_flat)), "verified": bool(ok), "freed": int(len(F))}
        if ok:
            wf = HERE / ("witness_d6_M%d.json" % len(new_flat))
            d6lib.write_witness(
                wf, "lq-p1-w12-d6-M%d-voidT%d" % (len(new_flat), T), new_pts, 6,
                "void-centre LNS: remove covering set R of size %d, randomized greedy repack (T=%d)" % (m, T),
                "Found by probe_voids6.py from START_d6_M1120.json (R_idx=%s); two-method exact check passed." % (list(R),),
                {"base_sha256": d6lib.sha256_file(START)})
            rec["witness_file"] = wf.name
            rec["witness_sha256"] = d6lib.sha256_file(wf)
            improvements.append(rec)
        # insert best so state becomes the improved set, then we can keep it as new base? no: restore below.
    elif gain == 0:
        stats["equal"] += 1
    else:
        stats["worse"] += 1
    # state is S0 (R removed; `best` was never inserted): re-add R -> original
    for x in Rflat:
        st.add(x)
    assert st.M == M0 and int(st.cover.sum()) == M0 * 729
    if gi % 2000 == 0:
        print("  ... %d/%d tested elapsed %.1fs stats=%s" % (
            gi, len(items), time.time() - t0, json.dumps({k: v for k, v in stats.items() if k != "by_m"})))
print("DONE tested=%d elapsed=%.1fs" % (stats["tested"], time.time() - t0))
print(json.dumps(stats, indent=1))
if improvements:
    improvements.sort(key=lambda r: -r["newM"])
    (HERE / ("probe_voids6_T%d_improvements.json" % T)).write_text(json.dumps(improvements, indent=1) + "\n")
else:
    (HERE / ("probe_voids6_T%d_improvements.json" % T)).write_text("[]\n")
(HERE / ("probe_voids6_T%d_output.json" % T)).write_text(json.dumps({"stats": stats, "groups": len(groups), "size_hist": {str(k): v for k, v in sorted(sizes.items())}}, indent=1) + "\n")
