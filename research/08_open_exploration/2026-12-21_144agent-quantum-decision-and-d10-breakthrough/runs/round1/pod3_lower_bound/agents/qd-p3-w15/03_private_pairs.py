#!/usr/bin/env python3
"""Stage 03: exact private-pair census for atoms d=1..8, Q-conflict graph
structure, exact maximum bipartite induced subset (valid complementary
transversal size) for d=5..8 via HiGHS MILP, and exact Gao binary-product
upper bounds for the d=11 splits (a,b) with a+b=11.

Gao binary product inequality (Lemma 1): for gadgets with profiles
(a_i,t_i,s_i,o_i,h_i,v_i), s_i <= a_i and
   a12 = (a1-t1)(a2-t2) + t1 s2 + s1 t2 <= a1*a2 + t1*t2.
The selected pairs are endpoint-disjoint private pairs, so t_i is at most the
maximum number of private pairs with distinct centres whose private-neighbour
conflict graph is bipartite (a proper 2-colouring is exactly the transversal
independence condition).  We compute that number exactly for d<=8.
"""
import sys, json, time, collections
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C


def qgraph(points, d):
    pairs, hist = C.private_pairs_census(points, d)
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    n = len(Q)

    def conf(a, b):
        return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(d))
    adj = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if conf(Q[i], Q[j]):
                adj[i].add(j)
                adj[j].add(i)
    # bipartite check
    color = [-1] * n
    comps = []
    bip = True
    for s in range(n):
        if color[s] >= 0:
            continue
        color[s] = 0
        stack = [s]
        comp = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if color[v] < 0:
                    color[v] = 1 - color[u]
                    stack.append(v)
                elif color[v] == color[u]:
                    bip = False
        comps.append(comp)
    return pairs, hist, R, Q, adj, bip, comps


def max_bipartite_milp(R, Q, adj, time_limit=120.0):
    """Exact max |S| such that Q[S] is bipartite with distinct centres."""
    n = len(Q)
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    m = len(edges)
    byc = collections.defaultdict(list)
    for i, r in enumerate(R):
        byc[r].append(i)
    same_pairs = []
    for idx in byc.values():
        for a in range(len(idx)):
            for b in range(a + 1, len(idx)):
                same_pairs.append((idx[a], idx[b]))
    rows = 2 * m + len(same_pairs)
    nv = 2 * n
    A = lil_matrix((rows, nv), dtype=float)
    lb = np.full(rows, -np.inf)
    ub = np.zeros(rows)
    k = 0
    for i, j in edges:
        # if both selected (x_i=x_j=1), z_i+z_j must be 1:
        #   z_i+z_j <= 3 - x_i - x_j  -> x_i+x_j+z_i+z_j <= 3
        A[k, i] = 1; A[k, j] = 1; A[k, n + i] = 1; A[k, n + j] = 1
        ub[k] = 3; k += 1
        # x_i+x_j-z_i-z_j <= 1
        A[k, i] = 1; A[k, j] = 1; A[k, n + i] = -1; A[k, n + j] = -1
        ub[k] = 1; k += 1
    for i, j in same_pairs:
        A[k, i] = 1; A[k, j] = 1; ub[k] = 1; k += 1
    A = A[:k].tocsr()
    c = np.zeros(nv); c[:n] = -1.0
    t0 = time.time()
    res = milp(c=c, integrality=np.ones(nv), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, lb[:k], ub[:k]),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    return {"status": int(res.status), "message": str(res.message),
            "objective_max": None if res.fun is None else int(round(-res.fun)),
            "seconds": round(time.time() - t0, 2),
            "n_variables": nv, "n_constraints": int(k),
            "bipartite_if_full": None}


def main():
    ptsall = json.loads((C.HERE / "atoms_points.json").read_text())
    out = {"agent": "qd-p3-w15", "atoms": {}, "d11_gao_upper_bounds": {}}
    tmax = {}
    for d in range(1, 9):
        pts = [tuple(p) for p in ptsall[str(d)]]
        t0 = time.time()
        pairs, hist, R, Q, adj, bip, comps = qgraph(pts, d)
        rec = {"d": d, "M": len(pts), "private_pairs": len(pairs),
               "distinct_centres": len(set(R)), "distinct_private_neighbours": len(set(Q)),
               "q_graph_edges": sum(map(len, adj)) // 2,
               "q_graph_bipartite": bool(bip),
               "q_graph_components": len(comps),
               "q_graph_largest_component": max([len(c) for c in comps], default=0),
               "seconds_census": round(time.time() - t0, 2)}
        if d >= 5:
            mr = max_bipartite_milp(R, Q, adj, time_limit=60.0)
            rec["max_valid_transversal_t_milp"] = mr
            print(f"d={d} pairs={len(pairs)} centres={rec['distinct_centres']} edges={rec['q_graph_edges']} bip={bip} tmax_milp={mr['objective_max']} status={mr['status']} sec={mr['seconds']}", flush=True)
            if mr["status"] == 0 and mr["objective_max"] is not None:
                tmax[d] = mr["objective_max"]
            else:
                # safe upper bound: selected pairs need distinct centres
                tmax[d] = rec["distinct_centres"]
        else:
            # tiny graphs: exact max bipartite induced subset by brute force
            best = 0
            n = len(Q)
            for mask in range(1 << n):
                Sset = [i for i in range(n) if mask >> i & 1]
                if len(set(R[i] for i in Sset)) != len(Sset):
                    continue
                # bipartite check induced
                col = {}
                ok = True
                for s in Sset:
                    if s in col:
                        continue
                    col[s] = 0
                    stack = [s]
                    while stack and ok:
                        u = stack.pop()
                        for v in adj[u]:
                            if v not in Sset:
                                continue
                            if v in col:
                                if col[v] == col[u]:
                                    ok = False; break
                            else:
                                col[v] = 1 - col[u]; stack.append(v)
                    if not ok:
                        break
                if ok:
                    best = max(best, len(Sset))
            rec["max_valid_transversal_t_exhaustive"] = best
            tmax[d] = best
            print(f"d={d} pairs={len(pairs)} centres={rec['distinct_centres']} edges={rec['q_graph_edges']} bip={bip} tmax={best}")
        out["atoms"][str(d)] = rec
    # Gao upper bounds for splits a+b=11 with a<=b and both <=8
    M = {d: len(ptsall[str(d)]) for d in range(1, 11)}
    for a in range(1, 6):
        b = 11 - a
        if a in tmax and b in tmax:
            pure = M[a] * M[b]
            gain_bound = tmax[a] * tmax[b]
            ub = pure + gain_bound
            rec = {"split": [a, b], "pure_M": pure, "tmax_a": tmax[a], "tmax_b": tmax[b],
                   "gao_gain_upper_bound_t_a_t_b": gain_bound,
                   "M_upper_bound": ub, "beats_411232": ub > 411232,
                   "beats_baseline_threshold_440246": ub >= 440246}
            out["d11_gao_upper_bounds"][f"{a}+{b}"] = rec
            print("bound", rec)
        else:
            rec = {"split": [a, b], "pure_M": M[a] * M[b],
                   "note": "t-bound for a d>=9 atom not computed in this stage; see README for the exact achieved/known gadget sizes and the pure-product gap"}
            out["d11_gao_upper_bounds"][f"{a}+{b}"] = rec
    out["best_materialized_gao_M"] = 411232
    out["best_pure_M"] = 411040
    out["d11_threshold"] = 440246
    with open(C.HERE / "private_pairs.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote private_pairs.json")


if __name__ == "__main__":
    main()
