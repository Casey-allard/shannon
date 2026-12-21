"""Fast d=6 cover-set release analysis / LNS probe (subset-index method).

For every vertex v with cover[v] <= T, compute its covering set
  R_v = { i : v in box(p_i) } = owners of v.
Group vertices by R_v. For a candidate release R, the freed region is exactly
  F(R) = union_{empty != S subseteq R} { v : R_v == S },
so no State mutation is needed to evaluate a release. Then:
  * |F| <= EXACT_LIMIT: exact maximum independent set of the conflict graph on F
    (Tomita-style greedy-colour branch and bound, exact integer);
  * otherwise: randomised greedy repacking (GREEDY_TRIES orders).
If max independent set of F has size > |R| -> strictly larger 0-conflict set.
It is verified by two independent exact methods and saved as witness_d6_M*.json.

Usage: python3 -B -W error release6.py [T] [EXACT_LIMIT] [GREEDY_TRIES] [MAX_IMP] [count|probe]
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
MODE = sys.argv[5] if len(sys.argv) > 5 else "probe"
rng = np.random.default_rng(424242 + 31 * T + EXACT_LIMIT)

doc, pts_list = d6lib.load_witness_json(START)
pts = np.array(pts_list, dtype=np.int64)
M0 = len(pts)
flat = lns6.flat_of(pts)
st = lns6.State(flat)
pos = np.full(lns6.N, -1, dtype=np.int32)
pos[flat] = np.arange(M0, dtype=np.int32)
cover = st.cover
print("loaded d6 M=%d sha=%s" % (M0, d6lib.sha256_file(START)), flush=True)

t0 = time.time()
low = np.nonzero(cover <= T)[0]
verts_of = {}
for v in low:
    owners = pos[lns6.box_flat(lns6.DIGITS[int(v)])]
    owners = owners[owners >= 0]
    R = tuple(sorted(int(o) for o in owners))
    assert len(R) == int(cover[v])
    verts_of.setdefault(R, []).append(int(v))
print("T=%d vertices_cover<=T=%d distinct_R=%d build=%.1fs" % (
    T, len(low), len(verts_of), time.time() - t0), flush=True)
size_hist = {}
for R in verts_of:
    size_hist[len(R)] = size_hist.get(len(R), 0) + 1
print("distinct R size histogram:", dict(sorted(size_hist.items())), flush=True)


def mis_exact(F):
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
        bits = np.packbits(comp[i], bitorder="little")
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


def greedy_from_F(F, tries):
    if tries <= 0 or len(F) == 0:
        return []
    base = np.ones(lns6.N, dtype=bool)
    base[F] = False
    best = []
    for _ in range(tries):
        blocked = base.copy()
        bview = blocked.reshape((7,) * 6)
        order = F[rng.permutation(len(F))]
        chosen = []
        for xx in order:
            x = int(xx)
            if not blocked[x]:
                chosen.append(x)
                bview[np.ix_(*lns6.box_slices(lns6.DIGITS[x]))] = True
        if len(chosen) > len(best):
            best = chosen
    return best


stats = {"T": T, "exact_limit": EXACT_LIMIT, "greedy_tries": GREEDY_TRIES, "mode": MODE,
         "tested": 0, "exact_tested": 0, "greedy_tested": 0,
         "better": 0, "equal": 0, "worse": 0, "best_gain": 0, "by_m": {}}
improvements = []
allR = sorted(verts_of.keys(), key=lambda R: (len(R), -len(verts_of[R])))
t0 = time.time()
for gi, R in enumerate(allR):
    m = len(R)
    d = stats["by_m"].setdefault(m, {"sets": 0, "exact": 0, "greedy": 0, "best_gain": 0,
                                     "best_added": 0, "freed_min": 10 ** 9, "freed_max": 0,
                                     "freed_sum": 0, "max_exact_added": 0})
    # build freed region by subset lookup
    F = []
    for mask in range(1, 1 << m):
        S = tuple(R[i] for i in range(m) if (mask >> i) & 1)
        lst = verts_of.get(S)
        if lst:
            F.extend(lst)
    F = np.asarray(F, dtype=np.int64)
    nf = int(len(F))
    d["sets"] += 1
    d["freed_min"] = min(d["freed_min"], nf)
    d["freed_max"] = max(d["freed_max"], nf)
    d["freed_sum"] += nf
    if MODE == "count":
        continue
    if nf <= EXACT_LIMIT:
        chosen = mis_exact(F)
        d["exact"] += 1
        stats["exact_tested"] += 1
        d["max_exact_added"] = max(d["max_exact_added"], len(chosen))
    else:
        chosen = greedy_from_F(F, GREEDY_TRIES)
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
            m, gain, nf, len(new_flat), ok, R), flush=True)
        if ok:
            tag = "exact" if nf <= EXACT_LIMIT else "greedy"
            wf = HERE / ("witness_d6_M%d.json" % len(new_flat))
            d6lib.write_witness(
                wf, "lq-p1-w12-d6-M%d-voidT%d" % (len(new_flat), T), new_pts, 6,
                "cover-set release LNS: remove covering set R (m=%d), %s max repack of freed region (T=%d)" % (m, tag, T),
                "Found by release6.py from START_d6_M1120.json; R_idx=%s; two-method exact check passed." % (list(R),),
                {"base_sha256": d6lib.sha256_file(START)})
            rec = {"R_idx": list(R), "m": m, "gain": int(gain), "freed": nf,
                   "added": [int(x) for x in chosen], "newM": int(len(new_flat)),
                   "witness_file": wf.name, "witness_sha256": d6lib.sha256_file(wf),
                   "verified": True, "method": tag}
            improvements.append(rec)
            if len(improvements) >= MAX_IMP:
                break
    elif gain == 0:
        stats["equal"] += 1
    else:
        stats["worse"] += 1
    if gi % 5000 == 0:
        print("  ... %d/%d elapsed %.1fs" % (gi, len(allR), time.time() - t0), flush=True)

print("DONE tested=%d elapsed=%.1fs" % (stats["tested"], time.time() - t0), flush=True)
print(json.dumps(stats, indent=1), flush=True)
for m in sorted(stats["by_m"]):
    d = stats["by_m"][m]
    print("m=%d sets=%d exact=%d greedy=%d freed[min=%d mean=%.1f max=%d] max_exact_added=%d best_gain=%d" % (
        m, d["sets"], d["exact"], d["greedy"], d["freed_min"], d["freed_sum"] / d["sets"],
        d["freed_max"], d["max_exact_added"], d["best_gain"]), flush=True)
suffix = "_count" if MODE == "count" else ""
(HERE / ("release6_T%d%s_improvements.json" % (T, suffix))).write_text(json.dumps(improvements, indent=1) + "\n")
(HERE / ("release6_T%d%s_output.json" % (T, suffix))).write_text(json.dumps(
    {"stats": stats, "groups": len(verts_of), "size_hist": {str(k): v for k, v in sorted(size_hist.items())}},
    indent=1) + "\n")
