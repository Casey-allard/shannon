#!/usr/bin/env python3
"""Explore all 108 maximum 8-point independent sets W compatible with public
family B (W subset U_B = Z7^5 \\ N(B)); compute their exact compatibility with
the seven public families and look for new useful inner symbols.

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error explore_ub_variants.py
"""
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import w03lib as Z

HERE = Path(__file__).resolve().parent
QROOT = HERE.parents[4]  # campaign root
W08 = (QROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" /
       "round1" / "pod3_blowup" / "agents" / "lq-p3-w08")
BASE = W08 / "base_gadget.json"
LAB = ["B", "N", "A", "D", "O", "H", "V"]


def main():
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    comp_pts = Z.points_of(~Z.dilate(Z.as_grid(fam["B"])))
    n = len(comp_pts)
    grids = {k: Z.as_grid(fam[k]) for k in LAB}
    dil = {k: Z.dilate(grids[k]) for k in LAB}
    # conflict adjacency in the 16-point complement
    nb = [0] * n
    for i in range(n):
        for j in range(n):
            if i != j and not Z.compat_points([comp_pts[i]], [comp_pts[j]]):
                nb[i] |= 1 << j
    res = []

    def rec(cands, chosen):
        if not cands:
            res.append(tuple(chosen))
            return
        v = (cands & -cands).bit_length() - 1
        rec(cands & ~(1 << v), chosen)
        rec((cands & ~(1 << v)) & ~nb[v], chosen + [v])
    rec((1 << n) - 1, [])
    maxsets = [tuple(comp_pts[i] for i in r) for r in res if len(r) == 8]
    print("max 8-sets compatible with B:", len(maxsets))
    patterns = Counter()
    variants = []
    for idx, W in enumerate(maxsets):
        gW = Z.as_grid(W)
        dW = Z.dilate(gW)
        comp = []
        for k in LAB:
            if k == "B":
                ok = True
            else:
                ok = bool(not np.any(dW & grids[k]))
            comp.append(k if ok else "-")
        pat = "".join(comp)
        patterns[pat] += 1
        variants.append({"idx": idx, "pattern_BNADOHV": pat,
                         "compatible_families": [k for k, c in zip(LAB, comp) if c != "-"],
                         "points": [list(p) for p in W]})
    for pat, cnt in patterns.most_common():
        print("  pattern", pat, "count", cnt)
    out = {"n_max8sets": len(maxsets), "patterns": dict(patterns), "variants": variants}
    (HERE / "explore_ub_variants.json").write_text(json.dumps(out, indent=1) + "\n")
    # which are O,H,V
    for nm in ["O", "H", "V"]:
        target = frozenset(fam[nm])
        hits = [v["idx"] for v in variants if frozenset(tuple(p) for p in v["points"]) == target]
        print(nm, "indices", hits)


if __name__ == "__main__":
    main()
