"""Exact 2-cell joint release for FREE + OCCUPIED adjacent base-cell pairs,
for all 15 coordinate-pair fiber decompositions of the d=6 M=1120 seed.

Releasing a free cell j next to an occupied cell i can make fiber points of j
compatible that were forbidden only by i, so free-occupied pairs are a genuine
multi-cell augmentation channel (free-free pairs cannot help: rem[free]=0).
"""
import json
import os
import time
from itertools import combinations

import common6 as C
import d6_fiber as F
import d6_multicell as MC

HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))


def main():
    t0 = time.time()
    obj, pts = C.load_witness_json(START)
    out = {"start_M": len(pts), "pairs": {}, "witnesses": [], "elapsed_s": None}
    cur_pts = pts
    iteration = 0
    while True:
        best_gain = None
        pair_summary = {}
        for a, b in combinations(range(6), 2):
            tp = time.time()
            cells, rem = F.pair_setup(cur_pts, a, b)
            cands = F.candidates_all(cells, rem)
            occ = [i for i in range(2401) if cells[i]]
            cache = {}
            stats = {"free_occ_adj_pairs": 0, "nonzero_cand_freecell": 0,
                     "joint_solved": 0, "gain_count": 0, "max_gain": 0}
            examples = []
            for i in occ:
                ki = cells[i].bit_count()
                Ai = cands[i]
                for j in F.base_nb4(i):
                    if cells[j] != 0:
                        continue  # only free cells; occupied-occupied done in d6_multicell.py
                    stats["free_occ_adj_pairs"] += 1
                    forb = 0
                    for nb in F.base_nb4(j):
                        if nb != j and nb != i:
                            forb |= rem[nb]
                    Aj = F.FULL & ~forb
                    if Aj == 0:
                        continue
                    stats["nonzero_cand_freecell"] += 1
                    bj, _ = F.exact_mis_fiber(Aj, cache)
                    if bj <= 0:
                        continue
                    stats["joint_solved"] += 1
                    comb = Ai | (Aj << 49)
                    best, chosen = MC.exact_mis_combined(comb)
                    if best > ki:
                        delta = best - ki
                        stats["gain_count"] += 1
                        stats["max_gain"] = max(stats["max_gain"], delta)
                        g = {"pair": [a, b], "cells": [i, j],
                             "cell_base_tuples": [list(F.base_decode(i)), list(F.base_decode(j))],
                             "current": [ki, 0], "exact_best": best, "gain": delta,
                             "cand_sizes": [Ai.bit_count(), Aj.bit_count()],
                             "chosen": chosen}
                        if len(examples) < 10:
                            examples.append({k: v for k, v in g.items() if k != "chosen"})
                        if best_gain is None or delta > best_gain[0]:
                            best_gain = (delta, a, b, i, j, chosen)
            stats["elapsed_s"] = round(time.time() - tp, 2)
            stats["examples"] = examples
            pair_summary["%d%d" % (a, b)] = stats
            print("pair %d%d: freeocc=%d nonzero=%d solved=%d gains=%d (%.1fs)" % (
                a, b, stats["free_occ_adj_pairs"], stats["nonzero_cand_freecell"],
                stats["joint_solved"], stats["gain_count"], stats["elapsed_s"]), flush=True)
        out["pairs"] = pair_summary
        if best_gain is None:
            break
        delta, a, b, i, j, chosen = best_gain
        new_pts = MC.rebuild_pair(cur_pts, a, b, i, j, chosen)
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
        wid = "lq-p1-w14-d6-M%d-freeocc-v%d" % (len(new_pts), iteration + 1)
        sha = C.write_witness(
            wp, sorted(new_pts), wid, d=6,
            source={"pod": "pod1_d6_push", "agent": "lq-p1-w14",
                    "method": "exact free+occupied 2-cell joint release-and-repack",
                    "parent_witness": obj.get("witness_id"),
                    "pair": [a, b],
                    "cells": [list(F.base_decode(i)), list(F.base_decode(j))],
                    "gain": delta},
            notes=("M=%d intermediate d6 record; exact free+occupied 2-cell joint release gain %d "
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
    with open(os.path.join(HERE, "outputs", "multicell_freeocc_output.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("FINAL M", len(cur_pts), "elapsed", out["elapsed_s"])
    print(json.dumps(out["witnesses"], indent=1))


if __name__ == "__main__":
    main()
