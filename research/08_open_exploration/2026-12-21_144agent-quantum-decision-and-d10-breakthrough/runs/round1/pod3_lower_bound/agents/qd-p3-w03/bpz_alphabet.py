#!/usr/bin/env python3
"""Exact compatibility of the public BPZ/baseR5 seven-family d=5 alphabet
(F_B,F_N,F_A,F_D,F_O,F_H,F_V) and maximum-weight outer codes of length 2
over it (non-binary outer code, alphabet q=7).

Sources are read-only prior artifacts:
  - base_gadget.json of lq-p3-w08 (public baseR5_data decoded; verified below)
  - bpz_rules.json for the published S2a rule (only as a reference point)

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error bpz_alphabet.py
"""
import json
import itertools
from pathlib import Path

import numpy as np
import z7lib as Z

HERE = Path(__file__).resolve().parent
BLOOM = HERE.parents[5] / "2026-12-21_144agent-lower-and-quantum-breakthrough"
W08 = BLOOM / "runs" / "round1" / "pod3_blowup" / "agents" / "lq-p3-w08"
BASE = W08 / "base_gadget.json"
RULES = W08 / "bpz_rules.json"


def load_families():
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    return g, fam


def max_weight_clique_milp(weights, adj):
    """adj: list of bitmasks of compatible other vertices.  Exact via HiGHS MILP."""
    from scipy.optimize import milp, LinearConstraint, Bounds
    n = len(weights)
    c = -np.array(weights, dtype=float)
    rows = []
    cols = []
    data = []
    ub = []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if not (adj[i] >> j) & 1:
                rows += [r, r]
                cols += [i, j]
                data += [1.0, 1.0]
                ub.append(1.0)
                r += 1
    if r:
        A = __import__("scipy.sparse", fromlist=["csr_matrix"]).csr_matrix(
            (np.array(data), (np.array(rows), np.array(cols))), shape=(r, n))
        cons = [LinearConstraint(A, -np.inf, np.array(ub))]
    else:
        cons = []
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1), constraints=cons,
               options={"time_limit": 600.0, "mip_rel_gap": 0.0})
    sel = [i for i in range(n) if res.x is not None and res.x[i] > 0.5]
    return sel, res


def main():
    g, fam = load_families()
    labels = ["B", "N", "A", "D", "O", "H", "V"]
    out = {"alphabet": labels, "sizes": {}, "independent": {}, "compat": {}}
    grids = {}
    for k in labels:
        out["sizes"][k] = len(fam[k])
        out["independent"][k] = Z.independent(fam[k])
        grids[k] = Z.as_grid(fam[k])
    dil = {k: Z.dilate(grids[k]) for k in labels}
    for a in labels:
        out["compat"][a] = {}
        for b in labels:
            out["compat"][a][b] = (a != b) and bool(not np.any(dil[a] & grids[b]))
    out["compatible_pairs"] = [[a, b] for i, a in enumerate(labels) for b in labels[i + 1:]
                               if out["compat"][a][b]]

    # ---- verify the published S2a reference blocks B and O produce 134753
    rules = json.loads(RULES.read_text())
    s2a = rules["combining_rules"]["S2a"]["components"]
    ref_blocks = []
    for comp in ("B", "O"):
        for u, v in s2a[comp]:
            ref_blocks.append((u, v))
    w = out["sizes"]
    ref_size = sum(w[u] * w[v] for u, v in ref_blocks)
    out["published_S2a_B_union_O_blocks"] = ref_blocks
    out["published_S2a_B_union_O_size"] = ref_size
    # check admissibility of these blocks in our compatibility graph
    def separated(u, v, u2, v2):
        if u != u2 and out["compat"][u][u2]:
            return True
        if v != v2 and out["compat"][v][v2]:
            return True
        return False
    bad = []
    for i in range(len(ref_blocks)):
        for j in range(i + 1, len(ref_blocks)):
            u, v = ref_blocks[i]
            u2, v2 = ref_blocks[j]
            if not separated(u, v, u2, v2):
                bad.append([ref_blocks[i], ref_blocks[j]])
    out["published_S2a_BO_bad_pairs"] = bad

    # ---- max weight clique over ordered pairs (u,v), u,v in labels
    pairs = [(u, v) for u in labels for v in labels]
    idx = {p: i for i, p in enumerate(pairs)}
    n = len(pairs)
    weights = [w[u] * w[v] for u, v in pairs]
    adj = [0] * n
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            u, v = pairs[i]
            u2, v2 = pairs[j]
            if separated(u, v, u2, v2):
                adj[i] |= 1 << j
    out["pair_graph_n"] = n
    out["pair_graph_symmetric"] = all(((adj[i] >> j) & 1) == ((adj[j] >> i) & 1)
                                      for i in range(n) for j in range(n))
    sel, res = max_weight_clique_milp(weights, adj)
    sel_pairs = [list(pairs[i]) for i in sel]
    tot = sum(weights[i] for i in sel)
    out["exact_max_weight_clique_over_7symbols"] = {
        "status": int(res.status), "message": str(res.message),
        "blocks": sel_pairs, "M": int(tot),
        "weights": [int(weights[i]) for i in sel],
        "all_pairwise_separated": all(bool((adj[i] >> j) & 1) for ii, i in enumerate(sel)
                                      for j in sel[ii + 1:]),
    }
    # All optimal / near-optimal solutions? enumerate by excluding each chosen
    # vertex once to see alternative optima
    alternatives = []
    for i in sel:
        # forbid i by fixing its upper bound to 0: emulate by removing it and
        # resolving (weights set to -large is not exact; rebuild MILP without i)
        pairs2 = [p for k, p in enumerate(pairs) if k != i]
        sub = [k for k in range(n) if k != i]
        w2 = [weights[k] for k in sub]
        adj2 = [0] * (n - 1)
        pos = {k: t for t, k in enumerate(sub)}
        for a, k in enumerate(sub):
            for b, l in enumerate(sub):
                if a != b and (adj[k] >> l) & 1:
                    adj2[a] |= 1 << b
        s2, r2 = max_weight_clique_milp(w2, adj2)
        alternatives.append({
            "excluded": list(pairs[i]),
            "status": int(r2.status),
            "M": int(sum(w2[t] for t in s2)),
            "blocks": [list(pairs2[t]) for t in s2],
            "optimal": bool(r2.status == 0),
        })
    out["leave_one_out_optima"] = alternatives

    (HERE / "bpz_alphabet.json").write_text(json.dumps(out, indent=1) + "\n")
    print("sizes:", out["sizes"])
    print("independent:", out["independent"])
    print("compatible pairs:", out["compatible_pairs"])
    print("published S2a B+O size:", ref_size, "bad pairs:", len(bad))
    print("max weight clique over 7 symbols: M =", tot,
          "status", res.status, "blocks", sel_pairs)
    print("leave-one-out M values:", [(a["excluded"], a["M"], a["status"]) for a in alternatives])


if __name__ == "__main__":
    main()
