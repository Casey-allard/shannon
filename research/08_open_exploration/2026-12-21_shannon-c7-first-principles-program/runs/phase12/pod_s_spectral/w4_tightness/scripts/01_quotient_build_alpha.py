#!/usr/bin/env python3
"""Phase 12 / w4: build five m=4 quotient graphs Q_H and compute alpha via MILP."""
from __future__ import annotations
import itertools, json, math, pathlib, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "01_quotient_alpha.json"
P = 7
REPS = [(0, 1, 2, 3), (1, 1, 1, 2), (1, 1, 1, 3), (1, 1, 2, 2), (1, 1, 2, 3)]
D4 = [v for v in itertools.product(range(P), repeat=4) if all(x in (0, 1, 6) for x in v)]


def canon(v, H):
    return min(tuple((v[i] + h[i]) % P for i in range(4)) for h in H)


def build(h):
    H = {tuple(k * x % P for x in h) for k in range(P)}
    reps = {}
    for v in itertools.product(range(P), repeat=4):
        c = canon(v, H)
        reps.setdefault(c, []).append(v)
    keys = sorted(reps)
    idx = {c: i for i, c in enumerate(keys)}
    zero = idx[canon((0, 0, 0, 0), H)]
    # distinct nonzero connection cosets from D4
    Skeys = {canon(v, H) for v in D4}
    assert canon((0, 0, 0, 0), H) in Skeys
    S = [idx[c] for c in Skeys if c != canon((0, 0, 0, 0), H)]
    N = len(keys)
    # adjacency: u~v iff u-v in S (Cayley); build edge list
    edges = []
    adj = [[] for _ in range(N)]
    for u in range(N):
        ku = keys[u]
        for s in S:
            # u-s? use class representative difference: find v with kv = ku - s
            diff = tuple((ku[i] - keys[s][i]) % P for i in range(4))
            v = idx[canon(diff, H)]
            if u < v:
                edges.append((u, v)); adj[u].append(v); adj[v].append(u)
    degs = [len(a) for a in adj]
    return {"h": list(h), "N": N, "S_size": len(S), "degrees": sorted(set(degs)), "edges": edges, "adj": adj, "keys": keys, "H_size": len(H)}


def alpha_milp(N, edges, time_limit=120):
    rows = len(edges)
    M = lil_matrix((rows, N), dtype=float)
    for r, (u, v) in enumerate(edges):
        M[r, u] = 1; M[r, v] = 1
    res = milp(c=-np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(rows)),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    return {"status": int(res.status), "message": res.message, "objective": None if res.fun is None else -float(res.fun),
            "bound": None if res.mip_dual_bound is None else -float(res.mip_dual_bound),
            "selected": None if res.x is None else [int(i) for i in np.where(res.x > 0.5)[0]]}


def main():
    out = {"D4_size": len(D4), "reps": REPS, "graphs": []}
    for h in REPS:
        t0 = time.time()
        g = build(h)
        res = alpha_milp(g["N"], g["edges"], time_limit=120)
        row = {"h": list(h), "N": g["N"], "H_size": g["H_size"], "degree": g["degrees"], "S_size": g["S_size"],
               "edges": len(g["edges"]), "alpha_milp": res, "wall": time.time() - t0}
        out["graphs"].append(row)
        print(h, "N", g["N"], "deg", g["degrees"], "edges", len(g["edges"]), "alpha", res, "wall", round(time.time() - t0, 2), flush=True)
        # save cache graph info for script02
        cache = ROOT / "outputs" / f"graph_{h}.json"
        cache.write_text(json.dumps({"h": h, "N": g["N"], "edges": g["edges"], "S_size": g["S_size"], "degrees": g["degrees"]}, indent=2) + "\n")
    out["note"] = "Q_H=Cay(F7^4/H,S distinct nonzero images of D4); alpha by HiGHS MILP (time_limit 120s per graph)."
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
