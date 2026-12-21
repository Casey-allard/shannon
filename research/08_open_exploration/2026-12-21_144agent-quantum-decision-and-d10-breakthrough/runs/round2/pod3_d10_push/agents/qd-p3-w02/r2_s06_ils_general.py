#!/usr/bin/env python3
"""Round-2 s06: candidate-pool big-int local search for a large independent set
X inside V\\Z for any t=9/t=10 orientation recorded in r2_s05_screen_t9.json.

Improves on s04 by refreshing a pool of allowed, non-selected vertices with
conflict count <=2 and sampling from that pool (much higher useful-move rate),
plus greedy growth closure and true 2-for-3 moves.
"""
import sys
import json
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaolib as G
import r2_s02_aux_search as S2

OUT = G.ROOT / "out"
N5 = 7 ** 5


def build_nmasks(NEIGH_IDX):
    nm = [0] * N5
    for v in range(N5):
        b = np.zeros(N5, dtype=bool)
        b[NEIGH_IDX[v]] = True
        nm[v] = int.from_bytes(np.packbits(b, bitorder="little").tobytes(), "little")
    return nm


def main():
    time_limit = float(sys.argv[1]) if len(sys.argv) > 1 else 120.0
    ori_idx = int(sys.argv[2]) if len(sys.argv) > 2 else 107
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    t0 = time.time()
    NEIGH_IDX, COORDS = S2.build_neigh_idx()
    nm = build_nmasks(NEIGH_IDX)
    print("built nmasks %.1fs" % (time.time() - t0), flush=True)
    screen = json.loads((OUT / "r2_s05_screen_t9.json").read_text())
    recs = [r for r in screen["all"] if r["ori"] == ori_idx]
    assert len(recs) == 1, ori_idx
    rec = recs[0]
    t = rec["t"]
    PH_idx = rec["PH_idx"]; PV_idx = rec["PV_idx"]
    PH = S2.idx_to_pts(PH_idx); PV = S2.idx_to_pts(PV_idx)
    NPH = np.zeros(N5, dtype=bool); NPH[NEIGH_IDX[S2.pts_to_idx(PH)].ravel()] = True
    NPV = np.zeros(N5, dtype=bool); NPV[NEIGH_IDX[S2.pts_to_idx(PV)].ravel()] = True
    Z = NPH & NPV
    allowed = ~Z
    allowed_arr = np.flatnonzero(allowed)
    Zset = set(map(tuple, S2.idx_to_pts(np.flatnonzero(Z))))
    # candidate start: best candidate shift stored in screen record
    census = json.loads((G.ROOT / "prior_codes_census.json").read_text())["codes"]
    cands = {}
    for i, c in enumerate(census):
        cands[f"code{i}_{c['hash'][:8]}"] = [tuple(int(x) for x in p) for p in c["points"]]
    base = json.loads((G.ROOT / "input_w09_base_data.json").read_text())
    cands["canonical_BPZ_X"] = [tuple(int(x) for x in p) for p in base["X5"]]
    name = rec["best_candidate"]; cvec = S2.idx_to_pts([rec["best_shift_idx"]])[0]
    Xall = [tuple((np.array(p) + cvec) % 7) for p in cands[name]]
    X = 0
    for x in Xall:
        xt = tuple(int(v) for v in x)
        if xt not in Zset:
            X |= (1 << int(S2.pts_to_idx([xt])[0]))
    size = X.bit_count()
    print(f"orient {ori_idx} t={t} |Z|={int(Z.sum())} start {name} shift {cvec.tolist()} size {size}", flush=True)
    best_size = size
    best_X = X
    rng = np.random.default_rng(seed)

    def conn(Xmask, v):
        return (Xmask & nm[v]).bit_count()

    def grow_closure(Xmask):
        nonlocal size
        added = True
        while added:
            added = False
            for v in allowed_arr.tolist():
                if (Xmask >> v) & 1:
                    continue
                if (Xmask & nm[v]) == 0:
                    Xmask |= (1 << v); size += 1; added = True
        return Xmask

    X = grow_closure(X)
    if size > best_size:
        best_size = size; best_X = X
        print(f"  growth closure -> {best_size}", flush=True)
    # build pools
    def build_pools(Xmask):
        p0 = []; p1 = []; p2 = []
        for v in allowed_arr.tolist():
            if (Xmask >> v) & 1:
                continue
            k = (Xmask & nm[v]).bit_count()
            if k == 0:
                p0.append(v)
            elif k == 1:
                p1.append(v)
            elif k == 2:
                p2.append(v)
        return p0, p1, p2

    p0, p1, p2 = build_pools(X)
    print("pool sizes 0/1/2:", len(p0), len(p1), len(p2), flush=True)
    steps = 0; swaps = 0; moves2 = 0; growths = 0; refreshes = 0; kicks = 0
    last_improve = time.time()
    tstart = time.time()
    acc_since_refresh = 0
    while time.time() - tstart < time_limit:
        # growth first
        if p0:
            v = p0.pop()
            if ((X >> v) & 1) or conn(X, v) != 0:
                continue
            X |= (1 << v); size += 1; growths += 1; acc_since_refresh += 1
            if size > best_size:
                best_size = size; best_X = X; last_improve = time.time()
                print(f"  NEW BEST {best_size} (growth) step {steps} t={time.time()-tstart:.1f}s", flush=True)
            continue
        # choose k=1 or k=2 candidates
        if p1 and (not p2 or rng.random() < 0.7):
            v = p1[int(rng.integers(len(p1)))]
            if (X >> v) & 1:
                continue
            cm = X & nm[v]
            k = cm.bit_count()
            if k == 0:
                X |= (1 << v); size += 1; growths += 1; acc_since_refresh += 1
                if size > best_size:
                    best_size = size; best_X = X; last_improve = time.time()
                    print(f"  NEW BEST {best_size} (pool growth) t={time.time()-tstart:.1f}s", flush=True)
            elif k == 1:
                u = (cm & -cm).bit_length() - 1
                X ^= (1 << u) | (1 << v); swaps += 1; acc_since_refresh += 1
        elif p2:
            v = p2[int(rng.integers(len(p2)))]
            if (X >> v) & 1:
                continue
            cm = X & nm[v]
            k = cm.bit_count()
            if k == 1:
                u = (cm & -cm).bit_length() - 1
                X ^= (1 << u) | (1 << v); swaps += 1; acc_since_refresh += 1
            elif k == 2:
                b1 = cm & -cm; u1 = b1.bit_length() - 1
                cm2 = cm ^ b1; u2 = (cm2 & -cm2).bit_length() - 1
                X2 = X ^ (1 << u1) ^ (1 << u2)
                X2v = X2 | (1 << v)
                # look for w nonconflicting with X2v: sample from allowed_arr random
                found = None
                for _ in range(60):
                    w = int(allowed_arr[int(rng.integers(len(allowed_arr)))])
                    if ((X >> w) & 1) or w == v:
                        continue
                    if (X2v & nm[w]) == 0:
                        found = w; break
                if found is not None:
                    X3 = X2v | (1 << found)
                    found2 = None
                    for _ in range(60):
                        w2 = int(allowed_arr[int(rng.integers(len(allowed_arr)))])
                        if ((X >> w2) & 1) or w2 == v or w2 == found:
                            continue
                        if (X3 & nm[w2]) == 0:
                            found2 = w2; break
                    if found2 is not None:
                        X = X3 | (1 << found2); size += 1; moves2 += 1; acc_since_refresh += 1
                        if size > best_size:
                            best_size = size; best_X = X; last_improve = time.time()
                            print(f"  NEW BEST {best_size} (2-for-3) step {steps} t={time.time()-tstart:.1f}s", flush=True)
                    else:
                        X = X3; moves2 += 1; acc_since_refresh += 1
                else:
                    for _ in range(20):
                        w = int(allowed_arr[int(rng.integers(len(allowed_arr)))])
                        if ((X >> w) & 1) or w == v:
                            continue
                        if (X2v & nm[w]) == 0:
                            X = X2v | (1 << w); moves2 += 1; acc_since_refresh += 1
                            break
        else:
            # pools empty -> refresh
            acc_since_refresh = 999
        steps += 1
        if acc_since_refresh >= 120 or (not p0 and not p1 and not p2):
            p0, p1, p2 = build_pools(X)
            refreshes += 1
            acc_since_refresh = 0
            # growth closure occasionally
            if refreshes % 5 == 0:
                X = grow_closure(X)
                if size > best_size:
                    best_size = size; best_X = X; last_improve = time.time()
                    print(f"  NEW BEST {best_size} (closure) t={time.time()-tstart:.1f}s", flush=True)
        if time.time() - last_improve > 10.0:
            kicks += 1
            cur = []
            tmp = X
            while tmp:
                low = tmp & -tmp; cur.append(low.bit_length() - 1); tmp ^= low
            rr = int(rng.integers(6, 25))
            if len(cur) > rr:
                for u in rng.choice(np.array(cur), size=rr, replace=False).tolist():
                    X ^= (1 << int(u)); size -= 1
            last_improve = time.time()
            p0, p1, p2 = build_pools(X)
            acc_since_refresh = 0

    bits = []
    tmp = best_X
    while tmp:
        low = tmp & -tmp; bits.append(low.bit_length() - 1); tmp ^= low
    assert len(bits) == best_size
    pts = [tuple(int(x) for x in p) for p in S2.idx_to_pts(bits)]
    assert len(pts) == len(set(pts)) == best_size
    assert G.is_independent(pts, 5)
    assert all(p not in Zset for p in pts)
    outrec = {
        "orientation": ori_idx, "t": t, "Z_size": int(Z.sum()), "seed": seed,
        "start": {"size": int(Xall.__len__() - 0), "candidate": name, "shift": [int(v) for v in cvec]},
        "best_size": int(best_size), "steps": int(steps), "swaps": int(swaps),
        "moves2": int(moves2), "growths": int(growths), "refreshes": int(refreshes),
        "kicks": int(kicks), "elapsed_sec": round(time.time() - tstart, 1),
        "PH": [[int(v) for v in p] for p in PH], "PV": [[int(v) for v in p] for p in PV],
        "pairs": [[int(a), int(b)] for (a, b) in rec["pairs"]],
        "X_points": [[int(v) for v in p] for p in pts],
        "exact_independent": True,
    }
    fn = OUT / f"r2_s06_ils_ori{ori_idx}_seed{seed}.json"
    fn.write_text(json.dumps(outrec, indent=1) + "\n")
    print("BEST", best_size, "steps", steps, "swaps", swaps, "moves2", moves2,
          "growths", growths, "refreshes", refreshes, "kicks", kicks, "elapsed",
          round(time.time() - tstart, 1), "saved", fn.name, flush=True)


if __name__ == "__main__":
    main()
