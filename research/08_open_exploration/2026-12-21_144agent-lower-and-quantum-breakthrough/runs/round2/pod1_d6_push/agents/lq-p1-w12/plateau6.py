"""d=6 iterated plateau / sink LNS from START_d6_M1120 (or a witness file).

Moves (remove a set R of code points, compute freed region F with cover==0,
repack F by exact MIS when small else randomised greedy):
  A: R = covering set of a random vertex v (cover[v] <= T_A)
  B: R = union of covering sets of v and a nearby random vertex w
  C: R = code points inside a random 4/5-coordinate window of radius 2
Accept: gain > 0 always (checkpoint witness); gain == 0 always (plateau/sink
move to a different equal-size configuration); gain < 0 with small probability
(tabu-like escape).  Keeps the best verified configuration.

Usage: python3 -B -W error plateau6.py [iters] [seed] [start_witness]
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

ITERS = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 991
START_PATH = Path(sys.argv[3]) if len(sys.argv) > 3 else START
OUT_TAG = sys.argv[4] if len(sys.argv) > 4 else "plateau6"

rng = np.random.default_rng(SEED)


def load_state(path):
    doc, pts_list = d6lib.load_witness_json(path)
    pts = np.array(pts_list, dtype=np.int64)
    flat = lns6.flat_of(pts)
    return doc, flat, lns6.State(flat)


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


def greedy_F(F, tries):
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


def covering_set(st, v):
    bf = lns6.box_flat(lns6.DIGITS[int(v)])
    return [int(x) for x in bf[st.occ[bf]]]


def save_witness(st, newM, method_note):
    pts = lns6.DIGITS[st.points()].astype(int)
    ok, vd = d6lib.verify_two_methods(pts)
    if not ok:
        print("VERIFY FAILED", vd)
        return None
    wf = HERE / ("witness_d6_M%d.json" % newM)
    tmp = HERE / ("witness_d6_M%d.json.tmp" % newM)
    d6lib.write_witness(tmp, "lq-p1-w12-d6-M%d-plateau" % newM, pts, 6, method_note,
                        "Found by plateau6.py (iterated sink/tabu LNS) from START_d6_M1120.json; two-method exact check passed.",
                        {"base_sha256": d6lib.sha256_file(START)})
    tmp.replace(wf)
    return wf


doc, flat, st = load_state(START_PATH)
bestM = st.M
best_flat = flat.copy()
print("start %s M=%d sha=%s" % (START_PATH, bestM, d6lib.sha256_file(START_PATH)), flush=True)

EXACT_LIMIT = 56
T_A = 8
moves = {"A": 0, "B": 0, "C": 0}
accepted = {"improve": 0, "plateau": 0, "worse": 0, "reject": 0}
improvements = []
t0 = time.time()
last_best = 0
for it in range(ITERS):
    r = rng.random()
    Rset = set()
    if r < 0.62:
        kind = "A"
        # random vertex v, retry a few times for cover[v] <= T_A
        v = int(rng.integers(lns6.N))
        for _ in range(8):
            if st.cover[v] <= T_A:
                break
            v = int(rng.integers(lns6.N))
        Rset.update(covering_set(st, v))
    elif r < 0.82:
        kind = "B"
        v = int(rng.integers(lns6.N))
        for _ in range(8):
            if st.cover[v] <= 6:
                break
            v = int(rng.integers(lns6.N))
        Rset.update(covering_set(st, v))
        delta = rng.integers(-1, 2, size=6)
        if not delta.any():
            delta[int(rng.integers(6))] = 1
        wcoords = (lns6.DIGITS[v].astype(int) + delta) % 7
        w = int(lns6.flat_of(wcoords))
        Rset.update(covering_set(st, w))
    else:
        kind = "C"
        k = 4 if rng.random() < 0.6 else 5
        axes = rng.choice(6, size=k, replace=False)
        center = rng.integers(0, 7, size=6)
        digs = lns6.DIGITS.astype(np.int16)
        okmask = np.ones(lns6.N, dtype=bool)
        for ax in axes:
            d = np.abs(digs[:, ax].astype(np.int16) - int(center[ax]))
            dd = np.minimum(d, 7 - d)
            okmask &= (dd <= 2)
        # also fix the non-chosen coordinates exactly
        fixed = [ax for ax in range(6) if ax not in set(int(a) for a in axes)]
        for ax in fixed:
            okmask &= (lns6.DIGITS[:, ax] == int(center[ax]))
        Rset.update(int(x) for x in np.nonzero(okmask & st.occ)[0])
    moves[kind] += 1
    if len(Rset) == 0 or len(Rset) > 80:
        continue
    R = sorted(Rset)
    for x in R:
        st.remove(x)
    F = st.free()
    nf = len(F)
    if nf <= EXACT_LIMIT:
        chosen = mis_exact(F)
    else:
        chosen = greedy_F(F, 4 if nf > 300 else 8)
    gain = len(chosen) - len(R)
    # acceptance
    accept = False
    if gain > 0:
        accept = True
        accepted["improve"] += 1
    elif gain == 0:
        accept = True
        accepted["plateau"] += 1
    else:
        # allow a worsening escape only when it is mild and M stays near best
        if gain >= -2 and st.M + gain >= bestM - 1 and rng.random() < 0.10:
            accept = True
            accepted["worse"] += 1
        else:
            accepted["reject"] += 1
    if accept:
        for x in chosen:
            st.add(x)
        if st.M > bestM:
            bestM = st.M
            best_flat = st.points().copy()
            wf = save_witness(st, bestM, "plateau/tabu LNS move (kind %s)" % kind)
            print("NEW BEST M=%d at iter %d kind=%s (witness %s)" % (
                bestM, it, kind, wf.name if wf else None), flush=True)
            improvements.append({"iter": it, "M": int(bestM), "kind": kind, "gain": int(gain),
                                 "witness": wf.name if wf else None,
                                 "sha256": d6lib.sha256_file(wf) if wf else None})
            (HERE / (OUT_TAG + "_improvements.json")).write_text(json.dumps(improvements, indent=1) + "\n")
    else:
        # restore R (chosen was never inserted)
        for x in R:
            st.add(x)
    if it % 1000 == 0:
        print(" iter %d M=%d bestM=%d moves=%s acc=%s elapsed=%.1fs" % (
            it, st.M, bestM, moves, accepted, time.time() - t0), flush=True)

# final report
final_ok, final_vd = d6lib.verify_two_methods(lns6.DIGITS[st.points()].astype(int))
pts_best = lns6.DIGITS[best_flat].astype(int)
ok_best, vd_best = d6lib.verify_two_methods(pts_best)
print("DONE iters=%d bestM=%d currentM=%d elapsed=%.1fs" % (ITERS, bestM, st.M, time.time() - t0))
print("best verify:", ok_best, json.dumps(vd_best, sort_keys=True))
print("moves", moves, "accepted", accepted)
summary = {"start": str(START_PATH), "start_sha256": d6lib.sha256_file(START_PATH),
           "iters": ITERS, "seed": SEED, "bestM": int(bestM), "currentM": int(st.M),
           "moves": moves, "accepted": accepted, "improvements": improvements,
           "best_verify_ok": bool(ok_best), "best_verify_detail": vd_best,
           "elapsed_sec": time.time() - t0}
(HERE / (OUT_TAG + "_output.json")).write_text(json.dumps(summary, indent=1) + "\n")
