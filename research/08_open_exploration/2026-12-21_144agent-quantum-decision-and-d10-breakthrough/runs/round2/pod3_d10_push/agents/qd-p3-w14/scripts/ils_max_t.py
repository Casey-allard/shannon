#!/usr/bin/env python3
"""Iterated local search over d=5 independent sets of size 367 maximising the
number of private pairs t_priv = #{q not in I : |N(q) cap I| = 1}.

Moves: remove k points, greedily refill legal vertices (random order), accept if
(size, t_priv) >= current (sideways drift).  Every new best / t_priv>=10 code is
saved for exact orientation screening.  No record claim is made here without the
pinned verifier.
"""
from pathlib import Path
import hashlib
import json
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
R2 = HERE.parent
sys.path.insert(0, str(HERE))
import d5lib as L
import z7engine as E

OUT = R2 / "outputs"
CODES = OUT / "codes_found"
OUT.mkdir(exist_ok=True)
CODES.mkdir(exist_ok=True)


def tpriv(pk):
    return int(np.sum((pk.c == 1) & (~pk.occ)))


def pts_hash(pts):
    arr = np.asarray(pts, dtype=np.int64)
    arr = arr[np.lexsort((arr[:, 4], arr[:, 3], arr[:, 2], arr[:, 1], arr[:, 0]))]
    return hashlib.sha256(arr.tobytes()).hexdigest()


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--iters", type=int, default=30000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tag", default="ils")
    ap.add_argument("--start", default="X5")  # X5 or T12 or both
    ap.add_argument("--time_limit", type=float, default=600.0)
    args = ap.parse_args()

    lib = L.load_census_library(str(R2 / "inputs" / "prior_codes_census.json"))
    byhash = {c["hash12"]: c["points"] for c in lib}
    starts = []
    if args.start in ("X5", "both"):
        starts.append(("X5", byhash["09358577e9e3"]))
    if args.start in ("T12", "both"):
        starts.append(("T12", byhash["26172bddbfb2"]))
    rng = np.random.default_rng(args.seed)
    t0 = time.time()
    overall = {"tag": args.tag, "iters": 0, "starts": [], "new_best_tpriv": None}
    saved = {}
    for name, I0 in starts:
        pk = E.Packing(5).load_points(I0)
        cur_t = tpriv(pk)
        best = pk.copy()
        best_t = cur_t
        hash0 = pts_hash(pk.pts)
        saved[hash0] = {"hash": hash0, "tpriv": cur_t, "start": name,
                        "points": pk.pts.astype(int).tolist()}
        hit_log = []
        it = 0
        for it in range(args.iters):
            if time.time() - t0 > args.time_limit:
                break
            k = int(rng.choice([1, 1, 2, 2, 3, 4]))
            M = pk.count
            sel = rng.choice(M, size=min(k, M), replace=False)
            rem = pk.pts[sel].astype(np.int64)
            snap_c = pk.c.copy(); snap_occ = pk.occ.copy(); snap_pts = pk.pts.copy(); snap_count = pk.count
            for p in rem:
                pk.remove_vec(p.astype(np.int8))
            cand = E.local_removal_candidates(pk, rem)
            E.refill_free(pk, cand, rng)
            new_t = tpriv(pk)
            accept = (pk.count > snap_count) or (pk.count == snap_count and new_t >= cur_t)
            if accept:
                cur_t = new_t
                if pk.count > snap_count:
                    hit_log.append({"it": it, "count": int(pk.count), "tpriv": int(new_t),
                                    "note": "d5 size > 367 FOUND"})
                    print(f"[ILS-{name}] it={it} SIZE {pk.count} > 367 !!!", flush=True)
                if (pk.count, new_t) > (best.count, best_t):
                    best = pk.copy(); best_t = new_t
                    h = pts_hash(pk.pts)
                    saved[h] = {"hash": h, "tpriv": int(new_t), "start": name,
                                "points": pk.pts.astype(int).tolist()}
                    hit_log.append({"it": it, "count": int(pk.count), "tpriv": int(new_t)})
                    print(f"[ILS-{name}] it={it} NEW BEST count={pk.count} tpriv={new_t} "
                          f"t={time.time()-t0:.1f}s", flush=True)
                if new_t >= 10 and pk.count == 367:
                    h = pts_hash(pk.pts)
                    if h not in saved:
                        saved[h] = {"hash": h, "tpriv": int(new_t), "start": name,
                                    "points": pk.pts.astype(int).tolist()}
            else:
                pk.c = snap_c; pk.occ = snap_occ; pk.pts = snap_pts; pk.count = snap_count
        overall["iters"] += it + 1
        overall["starts"].append({"start": name, "best_M": int(best.count),
                                  "best_tpriv": int(best_t), "best_hash": pts_hash(best.pts),
                                  "events": hit_log[-30:], "event_count": len(hit_log)})
        print(f"[ILS-{name}] done best M={best.count} tpriv={best_t} unique_saved={len(saved)} "
              f"t={time.time()-t0:.1f}s", flush=True)
        # save best code
        arr = best.pts.astype(int)
        np.save(CODES / f"{args.tag}_{name}_best_tpriv{best_t}.npy", arr)
    # write all saved unique codes (tpriv>=10 or new-best) to json
    with (OUT / f"{args.tag}_codes.json").open("w") as f:
        json.dump({"tag": args.tag, "seed": args.seed, "codes": list(saved.values()),
                   "overall": overall}, f, indent=0)
    with (OUT / f"{args.tag}_summary.json").open("w") as f:
        json.dump(overall, f, indent=1)
    print("saved", len(saved), "unique codes; overall", overall["iters"], "iters")


if __name__ == "__main__":
    main()
