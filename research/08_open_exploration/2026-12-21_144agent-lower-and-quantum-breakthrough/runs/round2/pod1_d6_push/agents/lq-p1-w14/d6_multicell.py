"""Exact multi-cell (2-cell joint) base-cell release-and-repack for the d=6
M=1120 seed, over all 15 coordinate-pair fiber decompositions.

For every unordered adjacent pair of occupied base cells {i,j} (closed base
adjacency in C7^4):
  * candidates A_i, A_j when both cells are released (boundary = all other cells);
  * cheap exact upper bound: exact single-cell MIS of A_i + MIS of A_j; skip if
    <= current k_i + k_j;
  * otherwise solve the joint 2-cell maximum independent set exactly by bitset
    branch-and-bound (98-bit combined mask; within-cell C7^2 adjacency, cross-cell
    closed fiber conflict).
Any strict gain is rebuilt into a full Z7^6 witness, verified by three exact
methods and saved as WITNESS_FORMAT JSON.
"""
import json
import os
import time
from itertools import combinations

import common6 as C
import d6_fiber as F

HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))


def exact_mis_combined(mask):
    """Exact MIS on the 98-bit combined A|B fiber graph.  Returns (size, mask)."""
    if mask == 0:
        return 0, 0
    best = [0, 0]
    # adjacency cache for 98 vertices built on demand
    adj = [0] * 98
    for f in range(49):
        adj[f] = F.FIBER_ADJ[f] | (F.FIBER_NB_MASK[f] << 49)
        adj[49 + f] = (F.FIBER_ADJ[f] << 49) | F.FIBER_NB_MASK[f]

    def rec(cand, chosen, size):
        if size + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            if size > best[0]:
                best[0] = size
                best[1] = chosen
            return
        m = cand
        bv = -1
        bd = -1
        while m:
            lb = m & -m
            v = lb.bit_length() - 1
            deg = (adj[v] & cand).bit_count()
            if deg > bd:
                bd = deg
                bv = v
            m ^= lb
        vb = 1 << bv
        rec(cand & ~adj[bv] & ~vb, chosen | vb, size + 1)
        rec(cand & ~vb, chosen, size)

    rec(mask, 0, 0)
    return best[0], best[1]


def oriented_cand(i, j, rem):
    """Candidate fiber mask of cell i when {i,j} are both released."""
    forb = 0
    for nb in F.base_nb4(i):
        if nb != i and nb != j:
            forb |= rem[nb]
    return F.FULL & ~forb


def rebuild_pair(pts, a, b, i, j, chosen):
    other = [k for k in range(6) if k not in (a, b)]
    keep = []
    # base tuples of i and j
    for p in pts:
        bt = tuple(p[k] for k in other)
        bi = F.base_encode(bt)
        if bi != i and bi != j:
            keep.append(p)
    maskA = chosen & ((1 << 49) - 1)
    maskB = (chosen >> 49) & ((1 << 49) - 1)
    for bi, fm in ((i, maskA), (j, maskB)):
        bt = F.base_decode(bi)
        m = fm
        while m:
            lb = m & -m
            f = lb.bit_length() - 1
            m ^= lb
            q = [0] * 6
            for k, oc in enumerate(other):
                q[oc] = bt[k]
            q[a] = f // 7
            q[b] = f % 7
            keep.append(tuple(q))
    return keep


def main():
    t0 = time.time()
    obj, pts = C.load_witness_json(START)
    out = {"start_M": len(pts), "pairs": {}, "witnesses": [], "elapsed_s": None}
    cur_pts = pts
    iteration = 0
    while True:
        best_gain = None  # (delta, a,b,i,j,chosen)
        pair_summary = {}
        for a, b in combinations(range(6), 2):
            tp = time.time()
            cells, rem = F.pair_setup(cur_pts, a, b)
            occ = [i for i in range(2401) if cells[i]]
            occset = set(occ)
            cache = {}
            # single-cell candidate MIS cache
            cand_mis = {}
            stats = {"occ_cells": len(occ), "adj_occ_pairs": 0,
                     "pairs_passing_upperbound": 0, "joint_solved": 0,
                     "gain_count": 0, "max_gain": 0}
            examples = []
            for i in occ:
                for j in F.base_nb4(i):
                    if j <= i or j not in occset:
                        continue
                    stats["adj_occ_pairs"] += 1
                    ki = cells[i].bit_count()
                    kj = cells[j].bit_count()
                    Ai = oriented_cand(i, j, rem)
                    Aj = oriented_cand(j, i, rem)
                    # individual exact MIS of candidates (cached)
                    bi, _ = F.exact_mis_fiber(Ai, cache)
                    bj, _ = F.exact_mis_fiber(Aj, cache)
                    if bi + bj <= ki + kj:
                        continue
                    stats["pairs_passing_upperbound"] += 1
                    stats["joint_solved"] += 1
                    comb = Ai | (Aj << 49)
                    best, chosen = exact_mis_combined(comb)
                    if best > ki + kj:
                        delta = best - ki + 0 - kj
                        stats["gain_count"] += 1
                        stats["max_gain"] = max(stats["max_gain"], delta)
                        g = {"pair": [a, b], "cells": [i, j],
                             "cell_base_tuples": [list(F.base_decode(i)), list(F.base_decode(j))],
                             "current": [ki, kj], "exact_best": best, "gain": delta,
                             "cand_sizes": [Ai.bit_count(), Aj.bit_count()],
                             "chosen": chosen}
                        if len(examples) < 10:
                            examples.append({k: v for k, v in g.items() if k != "chosen"})
                        if best_gain is None or delta > best_gain[0]:
                            best_gain = (delta, a, b, i, j, chosen)
            stats["elapsed_s"] = round(time.time() - tp, 2)
            stats["examples"] = examples
            pair_summary["%d%d" % (a, b)] = stats
            print("pair %d%d: occ=%d adjpairs=%d passUB=%d solves=%d gains=%d (%.1fs)" % (
                a, b, stats["occ_cells"], stats["adj_occ_pairs"],
                stats["pairs_passing_upperbound"], stats["joint_solved"],
                stats["gain_count"], stats["elapsed_s"]), flush=True)
        out["pairs"] = pair_summary
        if best_gain is None:
            break
        delta, a, b, i, j, chosen = best_gain
        new_pts = rebuild_pair(cur_pts, a, b, i, j, chosen)
        assert len(new_pts) == len(cur_pts) + delta
        ver = C.verify_all(new_pts)
        entry = {"iteration": iteration + 1, "pair": [a, b], "cells": [i, j],
                 "cell_base_tuples": [list(F.base_decode(i)), list(F.base_decode(j))],
                 "gain": delta, "new_M": len(new_pts), "verify": ver}
        if not ver["all_ok"]:
            entry["error"] = "verification failed; NOT saved"
            out["witnesses"].append(entry)
            break
        wp = os.path.join(HERE, "witness_d6_M%d.json" % len(new_pts))
        wid = "lq-p1-w14-d6-M%d-multicell-v%d" % (len(new_pts), iteration + 1)
        sha = C.write_witness(
            wp, sorted(new_pts), wid, d=6,
            source={"pod": "pod1_d6_push", "agent": "lq-p1-w14",
                    "method": "exact 2-cell joint base-cell release-and-repack",
                    "parent_witness": obj.get("witness_id"),
                    "pair": [a, b],
                    "cells": [list(F.base_decode(i)), list(F.base_decode(j))],
                    "gain": delta},
            notes=("M=%d intermediate d6 record; exact 2-cell joint release gain %d "
                   "at pair %s cells %s. NOT beating certified baseline (needs M>=1198)." % (
                       len(new_pts), delta, (a, b),
                       [list(F.base_decode(i)), list(F.base_decode(j))])))
        entry["witness_path"] = os.path.basename(wp)
        entry["witness_sha256"] = sha
        out["witnesses"].append(entry)
        cur_pts = new_pts
        iteration += 1
        if iteration >= 20:
            break
    out["final_M"] = len(cur_pts)
    out["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(HERE, "outputs", "multicell_output.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("FINAL M", len(cur_pts), "elapsed", out["elapsed_s"])
    print(json.dumps(out["witnesses"], indent=1))


if __name__ == "__main__":
    main()
