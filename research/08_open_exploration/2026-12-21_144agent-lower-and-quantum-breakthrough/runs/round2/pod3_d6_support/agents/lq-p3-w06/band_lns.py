"""Band LNS around d6 M1120: destroy a 3-layer coordinate band and refill.

Band = {x_j in {c,c+1,c+2} mod 7} (width 3); freeze all points outside the
band; candidates = band vertices unblocked by frozen points; refill with
randomized greedy independent sets (multiple order heuristics) and accept
improving or sideways moves.  Improvements are exact-verified and written as
WITNESS_FORMAT discrete_z7 JSON immediately.

Usage: CUDA_VISIBLE_DEVICES="" python3 -B -W error band_lns.py [time_limit] [seed]
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
import d6_core as core

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
OUT.mkdir(exist_ok=True)

DIG = np.empty((core.N, 6), dtype=np.int8)
_x = np.arange(core.N)
for _k in range(6):
    DIG[:, _k] = (_x // (7 ** _k)) % 7

OFFS = core.OFFS
W7 = core.W7


def nbr_of_idx(v: int):
    arr = (DIG[v].astype(np.int64) + OFFS) % 7
    return (arr * W7[None, :]).sum(axis=1)


def greedy(C, rng, hits=None, mode=0):
    avail = np.zeros(core.N, dtype=bool)
    avail[C] = True
    if mode == 0 or hits is None:
        order = rng.permutation(C)
    elif mode == 1:
        # low blocker-count first, deterministic ties broken randomly per call
        order = C[np.argsort(hits[C], kind="stable")]
    else:
        order = C[np.argsort(hits[C] + rng.random(len(C)) * 2.5, kind="stable")]
    sel = []
    for v in order:
        if avail[v]:
            sel.append(int(v))
            avail[nbr_of_idx(int(v))] = False
    return np.array(sel, dtype=np.int64)


def main():
    tlim = float(sys.argv[1]) if len(sys.argv) > 1 else 90.0
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261221
    rng = np.random.default_rng(seed)
    pts, w = core.load_points()
    best_M = len(pts)
    best_pts = pts.copy()
    cur_pts = pts.copy()
    M0 = len(pts)
    # global counts of current solution
    cnt = np.zeros(core.N, dtype=np.int16)
    core.nbr_count_add(cnt, cur_pts, 1)
    assert (cnt[core.encode(cur_pts)] == 1).all()
    t0 = time.time()
    attempts = 0
    improves = 0
    sideways = 0
    band_attempts = {}
    last_imp = 0.0
    while time.time() - t0 < tlim:
        j = int(rng.integers(0, 6))
        c = int(rng.integers(0, 7))
        vs = [(c + t) % 7 for t in (0, 1, 2)]
        inband = np.isin(cur_pts[:, j], vs)
        cur_idx_all = core.encode(cur_pts)
        cur_idx = cur_idx_all[inband]
        cur = int(len(cur_idx))
        frozen = cur_pts[~inband]
        # counts from frozen only
        fcnt = cnt.copy()
        core.nbr_count_add(fcnt, cur_pts[inband], -1)
        mask = np.isin(DIG[:, j], vs)
        C = np.flatnonzero(mask & (fcnt == 0)).astype(np.int64)
        # hits of candidates by current band points = cnt - fcnt
        hits = cnt.astype(np.int32) - fcnt.astype(np.int32)
        mode = attempts % 3
        sel = greedy(C, rng, hits=hits, mode=mode)
        newn = len(sel)
        attempts += 1
        band_attempts[f"{j}:{c}"] = band_attempts.get(f"{j}:{c}", 0) + 1
        accept = False
        if newn > cur:
            accept = True
            improves += 1
        elif newn == cur and attempts % 2 == 0:
            accept = True
            sideways += 1
        if accept and not np.array_equal(np.sort(sel), np.sort(cur_idx)):
            newband_pts = core.decode(sel)
            new_pts = np.vstack([frozen, newband_pts])
            # update counts incrementally
            core.nbr_count_add(cnt, cur_pts[inband], -1)
            core.nbr_count_add(cnt, newband_pts, 1)
            cur_pts = new_pts
            if len(cur_pts) > best_M:
                ver = core.verify_two_methods(cur_pts)
                assert ver["both_ok"], ver
                assert (cnt[core.encode(cur_pts)] == 1).all()
                best_M = len(cur_pts)
                best_pts = cur_pts.copy()
                wid = f"lq-p3-w06-d6-M{best_M}-band-lns-v1"
                wp = HERE / "witnesses" / f"lq-p3-w06-discrete_z7-d6-M{best_M}-v1.json"
                core.write_witness(best_pts, wp, wid,
                    f"3-layer coordinate band LNS from d6 M1120: coord {j} values {vs}, greedy refill, new total {best_M}")
                last_imp = time.time() - t0
                with open(OUT / "band_lns_progress.jsonl", "a") as f:
                    f.write(json.dumps({"t": round(time.time() - t0, 2), "M": best_M,
                                        "coord": j, "values": vs,
                                        "verification": ver}) + "\n")
                print(f"[{time.time()-t0:6.1f}s] NEW BEST M={best_M} coord={j} vs={vs}", flush=True)
            # sanity current counts every so often
            if attempts % 50 == 0:
                assert (cnt[core.encode(cur_pts)] == 1).all()
    summary = {
        "start_M": M0, "best_M": best_M, "seed": seed, "elapsed_s": time.time() - t0,
        "attempts": attempts, "improvements": improves, "sideways": sideways,
        "band_attempts": band_attempts,
    }
    if best_M > M0:
        summary["best_verification"] = core.verify_two_methods(best_pts)
        summary["best_witness_files"] = [str(p.relative_to(HERE)) for p in (HERE / "witnesses").glob(f"lq-p3-w06-discrete_z7-d6-M{best_M}-v1.json")]
        core.write_witness(best_pts, OUT / "best_band_lns_points.json", f"lq-p3-w06-d6-M{best_M}-band-lns-best", "best points from band LNS")
        # also raw coordinate txt
        np.savetxt(OUT / "best_band_lns_points.txt", best_pts, fmt="%d")
    with open(OUT / "band_lns_results.json", "w") as f:
        json.dump(summary, f, indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
