"""Exact exhaustive single-base-cell (2D fiber) release-and-repack for the d=6
M=1120 START witness, over ALL 15 coordinate-pair decompositions (fiber coords
(a,b), base = other 4 coords, 2401 base cells each; 36,015 cell releases).
"""
import json
import os
import time
from itertools import combinations

import common6 as C
import d6_fiber as F

HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))


def other_coords(a, b):
    return [i for i in range(6) if i not in (a, b)]


def rebuild(pts, a, b, bi, chosen_mask):
    other = other_coords(a, b)
    bt = F.base_decode(bi)
    out = []
    for p in pts:
        if tuple(p[i] for i in other) != bt:
            out.append(p)
    m = chosen_mask
    while m:
        lb = m & -m
        f = lb.bit_length() - 1
        m ^= lb
        q = [0] * 6
        for k, oc in enumerate(other):
            q[oc] = bt[k]
        q[a] = f // 7
        q[b] = f % 7
        out.append(tuple(q))
    return out


def main():
    t0 = time.time()
    obj, pts = C.load_witness_json(START)
    M0 = len(pts)
    assert M0 == 1120
    out = {"start_M": M0, "pairs": {}, "elapsed_s": None}
    best_gain = None  # (gain, a, b, bi, chosen)
    total_gain = 0
    total_gain_cells = 0
    for a, b in combinations(range(6), 2):
        tp = time.time()
        cells, rem = F.pair_setup(pts, a, b)
        cands = F.candidates_all(cells, rem)
        cache = {}
        delta_hist = {}
        gains = []
        best_hist = {}
        for bi in range(2401):
            cur = cells[bi].bit_count()
            cand = cands[bi]
            best, chosen = F.exact_mis_fiber(cand, cache)
            delta = best - cur
            delta_hist[delta] = delta_hist.get(delta, 0) + 1
            best_hist[best] = best_hist.get(best, 0) + 1
            if delta > 0:
                gm = chosen
                assert gm & ~cand == 0 and gm.bit_count() == best
                gains.append({
                    "base_index": bi, "base_tuple": list(F.base_decode(bi)),
                    "current": cur, "exact_best": best, "gain": delta,
                    "candidate_size": cand.bit_count(),
                    "candidate_mask": cand,
                    "current_fiber_mask": cells[bi],
                    "chosen_fiber_mask": gm,
                })
                total_gain += delta
                total_gain_cells += 1
                if best_gain is None or delta > best_gain[0]:
                    best_gain = (delta, a, b, bi, gm)
        occ_cells = sum(1 for c in cells if c)
        out["pairs"]["%d%d" % (a, b)] = {
            "occupied_cells": occ_cells,
            "candidate_size_hist": {str(k): v for k, v in
                                     sorted(_hist(c.bit_count() for c in cands).items())},
            "delta_hist": {str(k): v for k, v in sorted(delta_hist.items())},
            "best_hist": {str(k): v for k, v in sorted(best_hist.items())},
            "gain_count": len(gains),
            "max_gain": max((g["gain"] for g in gains), default=0),
            "gain_examples": [
                {k: (v if k not in ("candidate_mask", "current_fiber_mask", "chosen_fiber_mask")
                     else v) for k, v in g.items()} for g in gains[:20]
            ],
            "elapsed_s": round(time.time() - tp, 2),
        }
        print("pair %d%d done: gain_count=%d max_gain=%d (%.1fs)" % (
            a, b, len(gains), max((g["gain"] for g in gains), default=0),
            time.time() - tp), flush=True)

    out["total_gain_cells_all_pairs"] = total_gain_cells
    out["total_gain_all_pairs"] = total_gain
    out["elapsed_s"] = round(time.time() - t0, 2)

    # If any single-cell release improves, build + verify the new witness and iterate.
    witnesses = []
    cur_pts = pts
    iteration = 0
    while best_gain is not None:
        delta, a, b, bi, chosen = best_gain
        new_pts = rebuild(cur_pts, a, b, bi, chosen)
        assert len(new_pts) == len(cur_pts) + delta
        ver = C.verify_all(new_pts)
        entry = {"pair": [a, b], "base_index": bi,
                 "base_tuple": list(F.base_decode(bi)), "gain": delta,
                 "new_M": len(new_pts), "verify": ver}
        if not ver["all_ok"]:
            entry["error"] = "verification failed; NOT saved"
            witnesses.append(entry)
            break
        wp = os.path.join(HERE, "witness_d6_M%d.json" % len(new_pts))
        wid = "lq-p1-w14-d6-M%d-fiber-release-v%d" % (len(new_pts), iteration + 1)
        sha = C.write_witness(
            wp, sorted(new_pts), wid, d=6,
            source={"pod": "pod1_d6_push", "agent": "lq-p1-w14",
                    "method": "exact single-base-cell 2D-fiber release-and-repack from START M=1120",
                    "parent_witness": obj.get("witness_id"),
                    "pair": [a, b], "base_cell": list(F.base_decode(bi)),
                    "gain": delta},
            notes=("M=%d intermediate d6 record; exact single-cell release gain %d "
                   "at pair %s base cell %s. NOT beating certified baseline (needs M>=1198)." % (
                       len(new_pts), delta, (a, b), list(F.base_decode(bi)))))
        entry["witness_path"] = os.path.basename(wp)
        entry["witness_sha256"] = sha
        witnesses.append(entry)
        cur_pts = new_pts
        iteration += 1
        if iteration >= 20:
            break
        # recompute next best gain on updated set
        best_gain = None
        for a2, b2 in combinations(range(6), 2):
            cells2, rem2 = F.pair_setup(cur_pts, a2, b2)
            cands2 = F.candidates_all(cells2, rem2)
            cache2 = {}
            for bi2 in range(2401):
                cur2 = cells2[bi2].bit_count()
                best2, chosen2 = F.exact_mis_fiber(cands2[bi2], cache2)
                if best2 > cur2:
                    if best_gain is None or best2 - cur2 > best_gain[0]:
                        best_gain = (best2 - cur2, a2, b2, bi2, chosen2)
        # witness already saved for this iteration
    out["witnesses"] = witnesses
    out["final_M"] = len(cur_pts)
    with open(os.path.join(HERE, "outputs", "release_single_output.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "pairs"}, indent=1))


def _hist(it):
    d = {}
    for x in it:
        d[x] = d.get(x, 0) + 1
    return d


if __name__ == "__main__":
    main()
