#!/usr/bin/env python3
"""Exact max-weight length-2 outer codes over extended inner alphabets.

Pool = the seven public BPZ/baseR5 families + the new variant symbols computed
in variant_symbols.py (Part B: maximum independent subsets of U_N compatible
with N and a subset T of the small families; plus all distinct U_B maximum
8-sets are noted but have the same base compatibility signature as O/H/V).

Experiments:
  E1: base7 + one new symbol W  (q=8, 64 pair vertices), exact MILP.
  E2: base7 + two new symbols   (q=9, 81 pair vertices), exact MILP.
Reports the exact best M and blocks for every tested alphabet; a block set is
an independent d10 set of size sum |S_u||S_v| (checked by the same pair
separation rules as bpz_alphabet.py).

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error extended_alphabet.py
Env: EXT_MILP_SECONDS (default 30).
"""
import itertools
import json
import os
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import w03lib as Z

HERE = Path(__file__).resolve().parent
QROOT = HERE.parents[4]
W08 = (QROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" /
       "round1" / "pod3_blowup" / "agents" / "lq-p3-w08")
BASE = W08 / "base_gadget.json"
LAB = ["B", "N", "A", "D", "O", "H", "V"]
TL = float(os.environ.get("EXT_MILP_SECONDS", "30"))


def max_weight_clique(weights, adj, tl):
    n = len(weights)
    rows = []
    cols = []
    data = []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if not (adj[i] >> j) & 1:
                rows += [r, r]
                cols += [i, j]
                data += [1.0, 1.0]
                r += 1
    if r:
        from scipy.sparse import csr_matrix
        A = csr_matrix((np.array(data), (np.array(rows), np.array(cols))), shape=(r, n))
        cons = [LinearConstraint(A, -np.inf, np.ones(r))]
    else:
        cons = []
    res = milp(c=-np.array(weights, dtype=float), integrality=np.ones(n),
               bounds=Bounds(0, 1), constraints=cons,
               options={"time_limit": tl, "mip_rel_gap": 0.0})
    sel = [i for i in range(n) if res.x is not None and res.x[i] > 0.5]
    return sel, res


def solve_alphabet(symbols, tl):
    """symbols: list of (name, points). Returns dict with exact/certified M, blocks."""
    grids = [Z.as_grid(p) for _, p in symbols]
    dil = [Z.dilate(g) for g in grids]
    sizes = [len(p) for _, p in symbols]
    q = len(symbols)
    comp = {}
    for i in range(q):
        for j in range(q):
            comp[(i, j)] = i != j and bool(not np.any(dil[i] & grids[j]))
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
            if (i != i2 and comp[(i, i2)]) or (j != j2 and comp[(j, j2)]):
                adj[a] |= 1 << b
    sel, res = max_weight_clique(weights, adj, tl)
    blocks = [(symbols[pairs[k][0]][0], symbols[pairs[k][1]][0]) for k in sel]
    ok = all(bool((adj[a] >> b) & 1) for ii, a in enumerate(sel) for b in sel[ii + 1:])
    return {"q": q, "sizes": sizes, "M": int(sum(weights[k] for k in sel)),
            "status": int(res.status), "blocks": blocks, "all_separated": bool(ok)}


def main():
    t_all = time.time()
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    base_syms = [(k, fam[k]) for k in LAB]
    vs = json.loads((HERE / "variant_symbols.json").read_text())
    # dedupe Part B candidate W sets; keep label T
    cand = {}
    for rec in vs["partB_UN"]:
        if rec["alpha"] <= 0:
            continue
        W = tuple(sorted(tuple(p) for p in rec["W"]))
        if W in cand:
            continue
        # skip if equal to a base family
        if any(set(W) == set(fam[k]) for k in LAB):
            continue
        cand[W] = {"T": rec["T"], "size": rec["alpha"], "points": [list(p) for p in W]}
    names = []
    syms = list(base_syms)
    for idx, (W, rec) in enumerate(cand.items()):
        nm = "W%d(%s,size%d)" % (idx, "+".join(rec["T"]) or "-", rec["size"])
        names.append(nm)
        syms.append((nm, [tuple(p) for p in rec["points"]]))
    print("candidate new symbols:", [(nm, len(syms[7 + i][1])) for i, nm in enumerate(names)], flush=True)
    out = {"base_symbols": LAB, "candidates": [{"name": nm, "size": len(syms[7 + i][1]),
                                               "T": cand[W]["T"]} for i, (W, nm) in enumerate(zip(cand.keys(), names))],
           "E1": [], "E2": []}
    base_best = 134753
    # E1 base + each candidate
    for i, nm in enumerate(names):
        t0 = time.time()
        pool = base_syms + [syms[7 + i]]
        r = solve_alphabet(pool, TL)
        r["added"] = nm
        out["E1"].append(r)
        print("E1 +%-28s M=%d status=%d blocks=%s (%.1fs)" %
              (nm, r["M"], r["status"], r["blocks"], time.time() - t0), flush=True)
    # E2 base + pairs of candidates
    for i, j in itertools.combinations(range(len(names)), 2):
        t0 = time.time()
        pool = base_syms + [syms[7 + i], syms[7 + j]]
        r = solve_alphabet(pool, TL)
        r["added"] = [names[i], names[j]]
        out["E2"].append(r)
        print("E2 +%s +%s M=%d status=%d (%.1fs)" %
              (names[i], names[j], r["M"], r["status"], time.time() - t0), flush=True)
    out["best_E1"] = max((r["M"] for r in out["E1"]), default=None)
    out["best_E2"] = max((r["M"] for r in out["E2"]), default=None)
    out["base_best"] = base_best
    out["improves_base"] = bool(max(out["best_E1"] or 0, out["best_E2"] or 0) > base_best)
    out["seconds"] = round(time.time() - t_all, 1)
    (HERE / "extended_alphabet.json").write_text(json.dumps(out, indent=1) + "\n")
    print("BEST E1", out["best_E1"], "BEST E2", out["best_E2"],
          "improves_base", out["improves_base"], "seconds", out["seconds"])


if __name__ == "__main__":
    main()
