#!/usr/bin/env python3
"""Round-2 s04: fast big-int local search for an independent set X inside
V\\Z (allowed region) for a chosen valid orientation.

Neighborhood masks are Python ints (16807 bits).  Moves:
  * random 1-for-1 swaps (cnt==1), free additions (cnt==0);
  * random 2-for-3 exchanges: pick v with 2 conflicts, remove the two, find
    two nonconflicting vertices w1,w2 and add v,w1,w2 -> size +1;
  * 2-for-2 plateau moves (remove two, add v and one w);
  * periodic kicks (remove random points) and full growth scans.
All size changes are tracked explicitly; the final set is re-verified exactly.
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


def load_cands():
    census = json.loads((G.ROOT / "prior_codes_census.json").read_text())
    codes = census["codes"]
    cands = {}
    for i, c in enumerate(codes):
        cands[f"code{i}_{c['hash'][:8]}"] = [tuple(int(x) for x in p) for p in c["points"]]
    base = json.loads((G.ROOT / "input_w09_base_data.json").read_text())
    cands["canonical_BPZ_X"] = [tuple(int(x) for x in p) for p in base["X5"]]
    return cands


def main():
    time_limit = float(sys.argv[1]) if len(sys.argv) > 1 else 90.0
    ori_sel = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    t0 = time.time()
    NEIGH_IDX, COORDS = S2.build_neigh_idx()
    nm = build_nmasks(NEIGH_IDX)
    print("built nmasks in %.1fs" % (time.time() - t0), flush=True)
    cands = load_cands()
    census = json.loads((G.ROOT / "prior_codes_census.json").read_text())["codes"]
    pts1, orients = S2.t10_orientations(census[1], NEIGH_IDX)
    s02 = json.loads((OUT / "r2_s02_aux_search.json").read_text())
    r = s02["results"][ori_sel]
    oc = orients[ori_sel]
    PH = S2.idx_to_pts(oc["PH_idx"])
    PV = S2.idx_to_pts(oc["PV_idx"])
    NPH = np.zeros(N5, dtype=bool); NPH[NEIGH_IDX[S2.pts_to_idx(PH)].ravel()] = True
    NPV = np.zeros(N5, dtype=bool); NPV[NEIGH_IDX[S2.pts_to_idx(PV)].ravel()] = True
    Z = NPH & NPV
    allowed = ~Z
    allowed_idx = np.flatnonzero(allowed)
    Zset = set(map(tuple, S2.idx_to_pts(np.flatnonzero(Z))))
    print(f"orientation {ori_sel}: |Z|={int(Z.sum())} allowed={len(allowed_idx)}", flush=True)

    starts = []
    for name, stat in r["per_candidate"].items():
        cvec = S2.idx_to_pts([stat["best_shift_idx"]])[0]
        Xall = [tuple((np.array(p) + cvec) % 7) for p in cands[name]]
        X = [tuple(int(v) for v in x) for x in Xall if tuple(int(v) for v in x) not in Zset]
        idxs = S2.pts_to_idx(X)
        mask = 0
        for u in idxs:
            mask |= (1 << int(u))
        starts.append((len(idxs), name, mask, cvec))
    starts.sort(reverse=True, key=lambda z: z[0])
    print("top starting sizes:", [(s[0], s[1]) for s in starts[:8]], flush=True)

    rng = np.random.default_rng(seed)
    _, name0, X, cvec0 = starts[0]
    size = X.bit_count()
    best_size = size
    best_X = X
    steps = 0
    swaps = 0
    growths = 0
    accepted2 = 0
    kicks = 0
    last_improve = time.time()
    tstart = time.time()
    while time.time() - tstart < time_limit:
        v = int(rng.integers(0, N5))
        if not allowed[v] or (X >> v) & 1:
            steps += 1
            continue
        cm = X & nm[v]
        k = cm.bit_count()
        if k == 0:
            X |= (1 << v)
            size += 1
            growths += 1
            if size > best_size:
                best_size = size
                best_X = X
                last_improve = time.time()
                print(f"  NEW BEST {best_size} step {steps} t={time.time()-tstart:.1f}s", flush=True)
        elif k == 1:
            u = (cm & -cm).bit_length() - 1
            X ^= (1 << u) | (1 << v)
            swaps += 1
        elif k == 2:
            b1 = cm & -cm
            u1 = b1.bit_length() - 1
            cm2 = cm ^ b1
            u2 = (cm2 & -cm2).bit_length() - 1
            X2 = X ^ (1 << u1) ^ (1 << u2)
            X2v = X2 | (1 << v)
            found = None
            for _ in range(40):
                w = int(rng.integers(0, N5))
                if not allowed[w] or w == v or ((X >> w) & 1):
                    continue
                if (X2v & nm[w]).bit_count() == 0:
                    found = w
                    break
            if found is not None:
                X3 = X2v | (1 << found)
                found2 = None
                for _ in range(40):
                    w2 = int(rng.integers(0, N5))
                    if not allowed[w2] or w2 == v or w2 == found or ((X >> w2) & 1):
                        continue
                    if (X3 & nm[w2]).bit_count() == 0:
                        found2 = w2
                        break
                if found2 is not None:
                    # remove 2 (u1,u2), add 3 (v,found,found2) -> +1
                    X = X3 | (1 << found2)
                    size += 1
                    accepted2 += 1
                    if size > best_size:
                        best_size = size
                        best_X = X
                        last_improve = time.time()
                        print(f"  NEW BEST {best_size} (2-for-3) step {steps} t={time.time()-tstart:.1f}s", flush=True)
                else:
                    # remove 2, add 2 (v,found) -> 0
                    X = X3
                    accepted2 += 1
            else:
                for _ in range(15):
                    w = int(rng.integers(0, N5))
                    if not allowed[w] or w == v or ((X >> w) & 1):
                        continue
                    if (X2v & nm[w]).bit_count() == 0:
                        X = X2v | (1 << w)
                        accepted2 += 1
                        break
        steps += 1
        if time.time() - last_improve > 6.0 and steps % 5000 == 0:
            kicks += 1
            cur = []
            tmp = X
            while tmp:
                low = tmp & -tmp
                cur.append(low.bit_length() - 1)
                tmp ^= low
            rr = int(rng.integers(5, 21))
            if len(cur) > rr:
                rem = rng.choice(np.array(cur), size=rr, replace=False)
                for u in rem.tolist():
                    X ^= (1 << int(u))
                    size -= 1
                last_improve = time.time()
            if size < best_size - 15:
                X = best_X
                size = best_size
        if steps % 2000000 == 0 and steps > 0:
            added_any = False
            for w in allowed_idx.tolist():
                if (X >> w) & 1:
                    continue
                if (X & nm[w]) == 0:
                    X |= (1 << w); size += 1; added_any = True
            if added_any and size > best_size:
                best_size = size; best_X = X
                print(f"  NEW BEST {best_size} (scan) t={time.time()-tstart:.1f}s", flush=True)

    bits = []
    tmp = best_X
    while tmp:
        low = tmp & -tmp
        bits.append(low.bit_length() - 1)
        tmp ^= low
    print("bit count of best_X:", len(bits), "recorded best_size:", best_size, flush=True)
    assert len(bits) == best_size
    pts = [tuple(int(x) for x in p) for p in S2.idx_to_pts(bits)]
    assert len(pts) == len(set(pts)) == best_size
    assert G.is_independent(pts, 5)
    assert all(p not in Zset for p in pts)
    rec = {
        "orientation": ori_sel, "Z_size": int(Z.sum()), "seed": seed,
        "start": {"size": starts[0][0], "candidate": name0, "shift": [int(v) for v in cvec0]},
        "best_size": int(best_size), "steps": int(steps), "swaps": int(swaps),
        "growths": int(growths), "accepted2": int(accepted2), "kicks": int(kicks),
        "elapsed_sec": round(time.time() - tstart, 1),
        "PH": [[int(v) for v in p] for p in PH],
        "PV": [[int(v) for v in p] for p in PV],
        "pairs": [[int(r_), int(q_)] for (r_, q_) in oc["pairs"]],
        "X_points": [[int(v) for v in p] for p in pts],
        "exact_independent": True,
    }
    fn = OUT / f"r2_s04_bigint_orient{ori_sel}_seed{seed}.json"
    fn.write_text(json.dumps(rec, indent=1) + "\n")
    print("BEST", best_size, "steps", steps, "swaps", swaps, "accepted2", accepted2,
          "kicks", kicks, "saved", fn.name, flush=True)


if __name__ == "__main__":
    main()
