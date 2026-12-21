"""d=6 exact cover-set release probe from START_d6_M1120.

Enumerates every distinct covering set R with |R| <= T (all vertices with
cover<=T). For each R: remove R, compute freed region F, and either
  * compute the EXACT maximum independent set of F (when |F| <= EXACT_LIMIT),
  * or use randomised greedy repacking.
If max independent set of F has size > |R|, a strictly larger 0-conflict set
exists; it is verified by two independent exact methods and saved as
witness_d6_M*.json, then the script stops (checkpoint first improvement).

Usage: python3 -B -W error probe_exact6.py [T] [EXACT_LIMIT] [GREEDY_TRIES] [MAX_IMPROVEMENTS]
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

T = int(sys.argv[1]) if len(sys.argv) > 1 else 6
EXACT_LIMIT = int(sys.argv[2]) if len(sys.argv) > 2 else 80
GREEDY_TRIES = int(sys.argv[3]) if len(sys.argv) > 3 else 8
MAX_IMP = int(sys.argv[4]) if len(sys.argv) > 4 else 1
rng = np.random.default_rng(1120000 + T * 17 + EXACT_LIMIT)

doc, pts_list = d6lib.load_witness_json(START)
pts = np.array(pts_list, dtype=np.int64)
M0 = len(pts)
flat = lns6.flat_of(pts)
st = lns6.State(flat)
pos = np.full(lns6.N, -1, dtype=np.int32)
pos[flat] = np.arange(M0, dtype=np.int32)
print("loaded d6 M=%d sha=%s" % (M0, d6lib.sha256_file(START)))

low = np.nonzero(st.cover <= T)[0]
groups = {}
t0 = time.time()
for v in low:
    owners = pos[lns6.box_flat(lns6.DIGITS[int(v)])]
    owners = owners[owners >= 0]
    R = tuple(sorted(int(o) for o in owners))
    groups[R] = groups.get(R, 0) + 1
print("T=%d EXACT_LIMIT=%d vertices_cover<=T=%d distinct_R=%d build=%.1fs" % (
    T, EXACT_LIMIT, len(low), len(groups), time.time() - t0))


def mis_exact(F):
    """Exact maximum independent set in the conflict graph induced by F (flat ids).
    Uses maximum clique (Tomita-style greedy-colour branch and bound) on the
    compatibility graph. Exact integer arithmetic."""
    k = len(F)
    if k == 0:
        return []
    if k == 1:
        return [int(F[0])]
    ptsF = lns6.DIGITS[np.asarray(F, dtype=np.int64)].astype(np.int16)
    diff = np.abs(ptsF[:, None, :] - ptsF[None, :, :]).astype(np.int16)
    dist = np.minimum(diff, 7 - diff).max(axis=2)
    comp = dist >= 2
    adj = [0] * k
    for i in range(k):
        row = comp[i]
        bits = np.packbits(row, bitorder="little")
        adj[i] = int.from_bytes(bits.tobytes(), "little") & ~(1 << i)
    best = [0, 0]

    def expand(P, size, mask):
        if P == 0:
            if size > best[0]:
                best[0] = size
                best[1] = mask
            return
        if size + P.bit_count() <= best[0]:
            return
        order = []
        bounds = []
        rem = P
        color = 0
        while rem:
            color += 1
            avail = rem
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(color)
                rem &= ~lsb
                avail &= ~lsb
                avail &= ~adj[v]
        for idx in range(len(order) - 1, -1, -1):
            if size + bounds[idx] <= best[0]:
                return
            v = order[idx]
            bit = 1 << v
            if not (P & bit):
                continue
            P &= ~bit
            newmask = mask | bit
            newP = P & adj[v]
            if newP == 0:
                if size + 1 > best[0]:
                    best[0] = size + 1
                    best[1] = newmask
            else:
                expand(newP, size + 1, newmask)

    expand((1 << k) - 1, 0, 0)
    mask = best[1]
    res = []
    while mask:
        lsb = mask & -mask
        res.append(int(F[lsb.bit_length() - 1]))
        mask &= ~lsb
    return res


stats = {"T": T, "exact_limit": EXACT_LIMIT, "greedy_tries": GREEDY_TRIES,
         "tested": 0, "exact_tested": 0, "greedy_tested": 0,
         "better": 0, "equal": 0, "worse": 0, "best_gain": 0, "by_m": {}}
improvements = []
items = sorted(groups.items(), key=lambda kv: (len(kv[0]), -kv[1]))
t0 = time.time()
for gi, (R, multiplicity) in enumerate(items):
    m = len(R)
    if m == 0:
        continue
    d = stats["by_m"].setdefault(m, {"sets": 0, "exact": 0, "greedy": 0, "best_gain": 0,
                                     "best_added": 0, "freed_max": 0, "max_exact_added": 0})
    Rflat = [int(flat[i]) for i in R]
    for x in Rflat:
        st.remove(x)
    F = st.free()
    nf = int(len(F))
    d["sets"] += 1
    d["freed_max"] = max(d["freed_max"], nf)
    if nf <= EXACT_LIMIT:
        chosen = mis_exact(F)
        d["exact"] += 1
        stats["exact_tested"] += 1
        d["max_exact_added"] = max(d["max_exact_added"], len(chosen))
    else:
        chosen = lns6.greedy_many(st, F, rng, tries=GREEDY_TRIES)
        d["greedy"] += 1
        stats["greedy_tested"] += 1
    gain = len(chosen) - m
    d["best_gain"] = max(d["best_gain"], gain)
    d["best_added"] = max(d["best_added"], len(chosen))
    stats["tested"] += 1
    if gain > 0:
        stats["better"] += 1
        stats["best_gain"] = max(stats["best_gain"], gain)
        new_flat = [int(f) for i, f in enumerate(flat) if i not in set(R)] + [int(x) for x in chosen]
        new_pts = lns6.DIGITS[np.array(new_flat, dtype=np.int64)].astype(int)
        ok, vd = d6lib.verify_two_methods(new_pts)
        print("IMPROVEMENT m=%d gain=%d freed=%d newM=%d verified=%s R=%s" % (
            m, gain, nf, len(new_flat), ok, R))
        if ok:
            wf = HERE / ("witness_d6_M%d.json" % len(new_flat))
            d6lib.write_witness(
                wf, "lq-p1-w12-d6-M%d-voidT%d" % (len(new_flat), T), new_pts, 6,
                "void-centre release: remove covering set R of size %d, exact/greedy max repack of freed region (T=%d, exact_limit=%d)" % (m, T, EXACT_LIMIT),
                "Found by probe_exact6.py from START_d6_M1120.json; R_idx=%s; two-method exact check passed." % (list(R),),
                {"base_sha256": d6lib.sha256_file(START)})
            rec = {"R_idx": list(R), "m": m, "gain": int(gain), "freed": nf,
                   "added": [int(x) for x in chosen], "newM": int(len(new_flat)),
                   "witness_file": wf.name, "witness_sha256": d6lib.sha256_file(wf),
                   "verified": True, "method": "exact" if nf <= EXACT_LIMIT else "greedy"}
            improvements.append(rec)
            # state remains S0 (R removed, chosen not inserted); stop after checkpoint
            if len(improvements) >= MAX_IMP:
                break
    elif gain == 0:
        stats["equal"] += 1
    else:
        stats["worse"] += 1
    # restore original
    for x in Rflat:
        st.add(x)
    assert st.M == M0 and int(st.cover.sum()) == M0 * 729
    if gi % 2000 == 0:
        el = time.time() - t0
        print("  ... %d/%d tested elapsed %.1fs %s" % (
            gi, len(items), el, json.dumps({k: v for k, v in stats.items() if k != "by_m"})))

print("DONE tested=%d elapsed=%.1fs" % (stats["tested"], time.time() - t0))
print(json.dumps(stats, indent=1))
(HERE / ("probe_exact6_T%d_improvements.json" % T)).write_text(json.dumps(improvements, indent=1) + "\n")
(HERE / ("probe_exact6_T%d_output.json" % T)).write_text(
    json.dumps({"stats": stats, "groups": len(groups), "distinct_R": len(groups)}, indent=1) + "\n")
