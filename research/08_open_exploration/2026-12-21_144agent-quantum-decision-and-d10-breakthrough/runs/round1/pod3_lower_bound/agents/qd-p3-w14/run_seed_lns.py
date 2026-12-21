#!/usr/bin/env python3
"""Seat qd-p3-w14: exact seed check + full-space d=7 LNS / large-neighbourhood
ruin-and-recreate around the prior d7 M=3686 record, plus from-scratch controls."""
from pathlib import Path
import hashlib
import json
import time
import numpy as np

import z7engine as E

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)
CAMPAIGN = HERE.parents[4]
PRIOR = CAMPAIGN.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
SEED7 = PRIOR / "seeds" / "d7_M3686.txt"


def load_txt(p, d):
    pts = []
    with open(p) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            v = [int(x) for x in s.split()]
            assert len(v) == d and all(0 <= x < 7 for x in v)
            pts.append(v)
    pts = np.array(pts, dtype=np.int64)
    assert len(set(map(tuple, pts.tolist()))) == len(pts)
    return pts


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def main():
    t_start = time.time()
    seed = load_txt(SEED7, 7)
    pk = E.Packing(7).load_points(seed)
    ok, pairs = pk.conflicts()
    seed_hash = sha256_file(SEED7)
    print(f"[seed] d7 M={pk.count} independent={ok} pairs={len(pairs)} sha256={seed_hash}", flush=True)
    assert ok and pk.count == 3686
    records = {"seed": {"d": 7, "M": int(pk.count), "independent": bool(ok),
                        "sha256": seed_hash, "source": str(SEED7)}}

    # ---- from-scratch random greedy controls ----------------------------
    scratch = []
    for s in range(4):
        t0 = time.time()
        g = E.greedy_from_scratch(7, rng=np.random.default_rng(1000 + s))
        okg, prs = g.conflicts()
        scratch.append({"seed": 1000 + s, "M": int(g.count), "independent": bool(okg),
                        "conflict_pairs": len(prs), "seconds": round(time.time() - t0, 2)})
        print(f"[scratch] greedy seed={1000+s} M={g.count} ok={okg} t={time.time()-t0:.1f}s", flush=True)
    records["scratch_random_greedy"] = scratch

    best = pk.copy()
    best_records = []

    # ---- seeded LNS (ruin & recreate) ------------------------------------
    rng = np.random.default_rng(4242)
    t0 = time.time()
    cur = best.copy()
    iters = 0
    for it in range(900):
        k = [8, 16, 32, 64, 128][it % 5]
        mode = ["randk", "randk", "ball", "blocker"][(it // 5) % 4]
        if mode == "ball":
            kk = [1, 2, 3][it % 3]
        elif mode == "blocker":
            kk = [8, 16][it % 2]
        else:
            kk = k
        old, new = E.lns_step(cur, rng, k=int(kk), mode=mode, sideways=True)
        iters += 1
        if cur.count > best.count:
            best = cur.copy()
            best_records.append({"it": it, "mode": mode, "k": int(kk), "M": int(best.count),
                                 "seconds": round(time.time() - t0, 2)})
            print(f"[lns] it={it} mode={mode} k={kk} NEW BEST M={best.count} t={time.time()-t0:.1f}s", flush=True)
            np.save(OUT / "lns_best_points.npy", best.pts.astype(np.int64))
    dt_lns = time.time() - t0
    okb, prb = best.conflicts()
    print(f"[lns] done {iters} iters in {dt_lns:.1f}s best M={best.count} ok={okb}", flush=True)
    records["seeded_lns"] = {"iters": iters, "seconds": round(dt_lns, 2),
                             "best_M": int(best.count), "independent": bool(okb),
                             "improvements": best_records}

    # ---- layer releases: remove all selected with x_j == v, refill -------
    t0 = time.time()
    layer_stats = []
    base = best.copy()
    for j in range(7):
        for v in range(7):
            trial = best.copy()
            sel = np.flatnonzero(trial.pts[:, j] == v)
            if len(sel) == 0:
                continue
            removed = trial.pts[sel].astype(np.int64)
            for p in removed:
                trial.remove_vec(p.astype(np.int8))
            cand = E.local_removal_candidates(trial, removed)
            E.refill_free(trial, cand, np.random.default_rng(7000 + 10 * j + v))
            layer_stats.append({"coord": j, "value": v, "removed": int(len(sel)),
                                "new_M": int(trial.count)})
            if trial.count > best.count:
                best = trial
                print(f"[layer] coord={j} v={v} NEW BEST M={best.count}", flush=True)
                np.save(OUT / "lns_best_points.npy", best.pts.astype(np.int64))
    okb, prb = best.conflicts()
    records["layer_releases"] = {"count": len(layer_stats), "seconds": round(time.time() - t0, 2),
                                 "best_M": int(best.count), "independent": bool(okb),
                                 "max_gain": int(max(s["new_M"] for s in layer_stats) - 3686),
                                 "stats": layer_stats}
    print(f"[layer] 49 releases done best M={best.count} ok={okb} t={time.time()-t0:.1f}s", flush=True)

    # ---- 2-coordinate cell releases (randomised greedy refill) -----------
    t0 = time.time()
    cell_stats = []
    for j in range(7):
        for k in range(j + 1, 7):
            for a in range(7):
                for b in range(7):
                    trial = best.copy()
                    sel = np.flatnonzero((trial.pts[:, j] == a) & (trial.pts[:, k] == b))
                    if len(sel) == 0:
                        continue
                    removed = trial.pts[sel].astype(np.int64)
                    for p in removed:
                        trial.remove_vec(p.astype(np.int8))
                    cand = E.local_removal_candidates(trial, removed)
                    # 3 randomised refills
                    besttrial = None
                    for rep in range(3):
                        tt = trial.copy()
                        E.refill_free(tt, cand, np.random.default_rng(90000 + 1000 * j + 100 * k + 10 * a + b + rep))
                        if besttrial is None or tt.count > besttrial.count:
                            besttrial = tt
                    cell_stats.append({"coords": [j, k], "cell": [a, b], "removed": int(len(sel)),
                                       "new_M": int(besttrial.count)})
                    if besttrial.count > best.count:
                        best = besttrial
                        print(f"[cell] ({j},{k})=({a},{b}) NEW BEST M={best.count}", flush=True)
                        np.save(OUT / "lns_best_points.npy", best.pts.astype(np.int64))
    okb, prb = best.conflicts()
    records["cell_releases"] = {"count": len(cell_stats), "seconds": round(time.time() - t0, 2),
                                "best_M": int(best.count), "independent": bool(okb),
                                "max_gain": int(max(s["new_M"] for s in cell_stats) - 3686)}
    print(f"[cell] {len(cell_stats)} cell releases done best M={best.count} ok={okb} t={time.time()-t0:.1f}s", flush=True)

    records["overall"] = {"best_M": int(best.count), "independent": bool(okb),
                          "beats_prior_3686": bool(best.count > 3686),
                          "beats_baseline": bool(best.count >= 3904),
                          "total_seconds": round(time.time() - t_start, 1)}
    with open(OUT / "seed_lns_results.json", "w") as f:
        json.dump(records, f, indent=1)
    print("OVERALL best M =", best.count, "ok=", okb, "beats_prior:", best.count > 3686,
          "beats_baseline:", best.count >= 3904)


if __name__ == "__main__":
    main()
