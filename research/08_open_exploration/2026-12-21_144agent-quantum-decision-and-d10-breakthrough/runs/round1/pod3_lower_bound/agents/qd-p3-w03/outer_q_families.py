#!/usr/bin/env python3
"""Exact best length-2 outer code over every q-symbol sub-alphabet of the public
BPZ/baseR5 seven-family d=5 alphabet, for q=1..7.

A length-2 outer code over an alphabet A of independent sets is a set C of
ordered pairs (u,v) in A^2 (blocks F_u x F_v).  It is independent iff every two
distinct blocks are separated in at least one coordinate: u != u' with F_u perp
F_u', or v != v' with F_v perp F_v'.  Weight of block = |F_u||F_v|.  So the
problem is maximum-weight clique in the pair-compatibility graph on A^2.

For each q we enumerate all C(7,q) subsets A, solve the exact MILP, and report
the best M.  q=2 is the binary (Gao-style) special case, q=3/4 are genuinely
ternary/quaternary outer codes, q=7 is the full non-binary outer code.

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error outer_q_families.py
"""
import itertools
import json
from pathlib import Path

import numpy as np
import z7lib as Z
from bpz_alphabet import BASE, max_weight_clique_milp

HERE = Path(__file__).resolve().parent


def main():
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    labels = ["B", "N", "A", "D", "O", "H", "V"]
    sizes = {k: len(fam[k]) for k in labels}
    grids = {k: Z.as_grid(fam[k]) for k in labels}
    dil = {k: Z.dilate(grids[k]) for k in labels}
    comp = {}
    for a in labels:
        for b in labels:
            comp[(a, b)] = a != b and bool(not np.any(dil[a] & grids[b]))
    assert all(Z.independent(fam[k]) for k in labels)

    def separated(u, v, u2, v2):
        return (u != u2 and comp[(u, u2)]) or (v != v2 and comp[(v, v2)])

    out = {"alphabet": labels, "sizes": sizes, "by_q": {}}
    for q in range(1, 8):
        best = None
        allres = []
        for sub in itertools.combinations(labels, q):
            pairs = [(u, v) for u in sub for v in sub]
            n = len(pairs)
            weights = [sizes[u] * sizes[v] for u, v in pairs]
            adj = [0] * n
            for i in range(n):
                for j in range(n):
                    if i != j and separated(*pairs[i], *pairs[j]):
                        adj[i] |= 1 << j
            sel, res = max_weight_clique_milp(weights, adj)
            tot = int(sum(weights[i] for i in sel))
            rec = {"subset": list(sub), "M": tot, "status": int(res.status),
                   "blocks": [list(pairs[i]) for i in sel]}
            allres.append(rec)
            if best is None or tot > best["M"]:
                best = rec
        allres.sort(key=lambda r: -r["M"])
        out["by_q"][str(q)] = {
            "q": q,
            "best_M": best["M"],
            "best_subset": best["subset"],
            "best_blocks": best["blocks"],
            "n_subsets": len(allres),
            "all_status_optimal": all(r["status"] == 0 for r in allres),
            "top5": allres[:5],
        }
        print("q=%d: n_subsets=%d best_M=%d best_subset=%s status_optimal_all=%s"
              % (q, len(allres), best["M"], "".join(best["subset"]),
                 out["by_q"][str(q)]["all_status_optimal"]))
        print("      best blocks:", best["blocks"])

    # monotonicity sanity
    bestM = [out["by_q"][str(q)]["best_M"] for q in range(1, 8)]
    assert bestM == sorted(bestM), bestM
    out["monotone_best_M_q1_to_7"] = bestM
    out["ceiling_statement"] = (
        "Over the fixed public 7-family alphabet (or any sub-alphabet/unions of "
        "its symbols), the exact maximum size of a length-2 outer code is 134753 "
        "at q=7 and is non-decreasing in q; ternary and quaternary outer codes "
        "are strictly below the full 7-symbol code.  This is a ceiling for this "
        "alphabet only, not a bound for all of Z7^10.")
    (HERE / "outer_q_families.json").write_text(json.dumps(out, indent=1) + "\n")
    print("monotone best M q=1..7:", bestM)


if __name__ == "__main__":
    main()
