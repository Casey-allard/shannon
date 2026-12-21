#!/usr/bin/env python3
"""Exact (time-limited) MWC over the full extended variant alphabet.

Pool A: base 7 + all distinct Part-B variant symbols (q=20, 400 pair vertices).
Pool B: base 7 + only the genuinely new variant symbols (those not equal to a
        union of base families) (q=15, 225 pair vertices).
If the MILP returns status 0 (Optimal) we have an exact ceiling for that
alphabet; otherwise the incumbent is a lower bound and the solver status is
reported honestly.

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" POOL_MILP_SECONDS=60 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pool_variant_mwc.py
"""
import itertools
import json
import os
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
import w03lib as Z

HERE = Path(__file__).resolve().parent
QROOT = HERE.parents[4]
W08 = (QROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" /
       "round1" / "pod3_blowup" / "agents" / "lq-p3-w08")
BASE = W08 / "base_gadget.json"
LAB = ["B", "N", "A", "D", "O", "H", "V"]
TL = float(os.environ.get("POOL_MILP_SECONDS", "60"))


def solve(pool, tl):
    grids = [Z.as_grid(p) for _, p in pool]
    dil = [Z.dilate(g) for g in grids]
    sizes = [len(p) for _, p in pool]
    q = len(pool)
    comp = np.zeros((q, q), dtype=bool)
    for i in range(q):
        for j in range(q):
            comp[i, j] = i != j and bool(not np.any(dil[i] & grids[j]))
    pairs = [(i, j) for i in range(q) for j in range(q)]
    weights = [sizes[i] * sizes[j] for i, j in pairs]
    n = len(pairs)
    adj = [0] * n
    for a in range(n):
        i, j = pairs[a]
        for b in range(n):
            if a == b:
                continue
            i2, j2 = pairs[b]
            if (i != i2 and comp[i, i2]) or (j != j2 and comp[j, j2]):
                adj[a] |= 1 << b
    rows = []
    cols = []
    r = 0
    for a in range(n):
        for b in range(a + 1, n):
            if not (adj[a] >> b) & 1:
                rows += [r, r]
                cols += [a, b]
                r += 1
    A = csr_matrix((np.ones(2 * r), (rows, cols)), shape=(r, n)) if r else None
    cons = [LinearConstraint(A, -np.inf, np.ones(r))] if r else []
    t0 = time.time()
    res = milp(c=-np.array(weights, dtype=float), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=cons, options={"time_limit": tl, "mip_rel_gap": 0.0})
    sel = [k for k in range(n) if res.x is not None and res.x[k] > 0.5]
    oksep = all(bool((adj[a] >> b) & 1) for ii, a in enumerate(sel) for b in sel[ii + 1:])
    return {"q": q, "n_pair_vertices": n, "n_incompat_constraints": r,
            "M_incumbent": int(sum(weights[k] for k in sel)),
            "status": int(res.status), "message": str(res.message)[:120],
            "blocks": [(pool[pairs[k][0]][0], pool[pairs[k][1]][0]) for k in sel],
            "all_separated": bool(oksep), "seconds": round(time.time() - t0, 1)}


def main():
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    base = [(k, fam[k]) for k in LAB]
    vs = json.loads((HERE / "variant_symbols.json").read_text())
    # all unions of base families (as point frozensets) to detect redundant symbols
    unions = set()
    for r in range(1, 8):
        for T in itertools.combinations(LAB, r):
            S = frozenset(p for t in T for p in fam[t])
            unions.add(S)
    seen = set()
    cand_new = []
    cand_all = []
    for rec in vs["partB_UN"]:
        if rec["alpha"] <= 0:
            continue
        W = frozenset(tuple(p) for p in rec["W"])
        if W in seen:
            continue
        seen.add(W)
        pts = [tuple(p) for p in rec["W"]]
        if any(W == frozenset(fam[k]) for k in LAB):
            continue
        cand_all.append(("V(%s,%d)" % ("+".join(rec["T"]) or "-", len(pts)), pts))
        if W not in unions:
            cand_new.append(("Vnew(%s,%d)" % ("+".join(rec["T"]) or "-", len(pts)), pts))
    out = {"base_M": 134753, "candidate_all": [c[0] for c in cand_all],
           "candidate_genuinely_new": [c[0] for c in cand_new], "TL": TL}
    print("all candidates", [c[0] for c in cand_all])
    print("genuinely new", [c[0] for c in cand_new], flush=True)
    for nm, pool in [("all", base + cand_all), ("new", base + cand_new)]:
        print("solving pool", nm, "q", len(pool), flush=True)
        r = solve(pool, TL)
        out["pool_" + nm] = r
        print(nm, "M", r["M_incumbent"], "status", r["status"], "msg", r["message"],
              "secs", r["seconds"], "blocks", r["blocks"], flush=True)
    (HERE / "pool_variant_mwc.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
