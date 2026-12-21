#!/usr/bin/env python3
"""Test the cyclic layer-phase lift:
   S = {(t, c + t*delta) : t in Z7, c in C} subset Z7 x Z7^{d-1}.
Necessary+sufficient: C independent in Z7^{d-1} and
   (C - C) cap (delta + {-1,0,1}^{d-1}) = empty.
For a fixed delta this is a maximum independent set problem on the conflict
graph G_delta whose vertices are the seed points, edges if difference in
delta + box.
"""
import json
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import wd_common as wc

MY = HERE.parent
INPUTS = MY / "inputs"
OUT = MY / "outputs"
t0 = time.time()

BOX_CACHE = {}


def box_offsets(d):
    if d not in BOX_CACHE:
        BOX_CACHE[d] = wc.offsets_box(d)
    return BOX_CACHE[d]


def build_conflict_graph(P, d, delta):
    """Adjacency list of conflict graph on points P for shift delta."""
    n = len(P)
    offs = (delta[None, :] + box_offsets(d)) % 7  # 3^d x d
    nidx = np.zeros(7 ** d, dtype=np.int32)
    nidx[:] = -1
    nidx[wc.encode(P)] = np.arange(n, dtype=np.int32)
    adj = np.zeros((n, n), dtype=bool)
    for i in range(n):
        q = (P[i][None, :] - offs) % 7
        j = nidx[wc.encode(q)]
        js = j[j >= 0]
        # remove self-loop (only present when delta in box)
        js = js[js != i]
        adj[i, js] = True
    # symmetrize
    adj = adj | adj.T
    return adj


def greedy_mis(adj, rng, trials=30):
    n = adj.shape[0]
    best = []
    for tr in range(trials):
        if tr == 0:
            order = np.argsort(adj.sum(axis=1))
        else:
            deg = adj.sum(axis=1).astype(float)
            order = np.argsort(deg + rng.random(n) * 2.5)
        banned = np.zeros(n, dtype=bool)
        sel = []
        for v in order:
            if not banned[v]:
                sel.append(int(v))
                banned |= adj[v]
        if len(sel) > len(best):
            best = sel
    return best


def greedy_on_subset(adj, avail):
    """Greedy independent set inside vertex subset avail."""
    A = adj[np.ix_(avail, avail)]
    b = np.zeros(len(avail), dtype=bool)
    chosen = []
    for k in range(len(avail)):
        if not b[k]:
            chosen.append(k)
            b |= A[k]
    return [int(avail[k]) for k in chosen]


def improve_mis(adj, sel, rng, rounds=200):
    """1-for-many swaps / greedy refill to grow an independent set."""
    n = adj.shape[0]
    inS = np.zeros(n, dtype=bool)
    inS[sel] = True
    for it in range(rounds):
        improved = False
        Slist = np.flatnonzero(inS)
        for v in Slist:
            inS[v] = False
            blocked = adj[inS].any(axis=0) if inS.any() else np.zeros(n, dtype=bool)
            avail = np.flatnonzero(~inS & ~blocked)
            add = greedy_on_subset(adj, avail)
            if len(add) >= 2:
                inS[add] = True
                improved = True
                break
            inS[v] = True
        if not improved:
            Slist = np.flatnonzero(inS)
            if len(Slist) < 3:
                break
            rem = rng.choice(Slist, size=2, replace=False)
            inS[rem] = False
            blocked = adj[inS].any(axis=0) if inS.any() else np.zeros(n, dtype=bool)
            avail = np.flatnonzero(~inS & ~blocked)
            add = greedy_on_subset(adj, avail)
            inS[add] = True
    return np.flatnonzero(inS).tolist()


def analyze_seed(name, path, d, is_json):
    if is_json:
        doc = json.loads(Path(path).read_text())
        P = np.array(doc["points"], dtype=np.int64)
    else:
        P = wc.load_txt(path, d)
    assert P.shape[1] == d
    print("\n== %s: d=%d M=%d ==" % (name, d, len(P)))
    H = wc.difference_hist(P, d)
    C = wc.conflict_counts_from_hist(H, d)
    # A usable shift delta must lie OUTSIDE the box: if delta in box then the
    # two points (t, c+t delta) and (t+1, c+(t+1) delta) conflict for every c.
    # For delta outside the box, conflict(delta) counts only distinct pairs
    # whose difference is in delta + box.
    allpts = wc.decode(np.arange(7 ** d), d)
    inbox = np.all(np.abs(((allpts + 3) % 7) - 3) <= 1, axis=1)
    C2 = C.astype(np.int64).copy()
    C2[inbox] = 10 ** 18
    order = np.argsort(C2)
    best = int(order[0])
    delta = wc.decode(np.array([best]), d)[0]
    in_box = bool(inbox[best])
    print("best outside-box delta", delta.tolist(), "conflict", int(C2[best]),
          "delta_in_box", in_box)
    top = [(int(C2[i]), wc.decode(np.array([int(i)]), d)[0].tolist()) for i in order[:8]]
    print("top outside-box shifts:", top)
    t1 = time.time()
    adj = build_conflict_graph(P, d, delta)
    ne = int(adj.sum() // 2)
    deg = adj.sum(axis=1)
    print("conflict graph: n=%d edges=%d avgdeg=%.3f maxdeg=%d build_s=%.1f" %
          (len(P), ne, deg.mean(), deg.max(), time.time() - t1))
    rng = np.random.default_rng(12345)
    sel = greedy_mis(adj, rng, trials=60)
    print("greedy MIS", len(sel))
    sel = improve_mis(adj, sel, rng, rounds=60)
    print("improved MIS", len(sel))
    return {"name": name, "d": d, "M_seed": len(P), "best_delta": delta.tolist(),
            "conflict": int(C[best]), "delta_in_box": in_box,
            "graph_edges": ne, "avg_degree": float(deg.mean()),
            "max_degree": int(deg.max()), "mis_greedy": len(sel)}, P, adj, sel, delta


if __name__ == "__main__":
    r6 = analyze_seed("d6_M1120", MY.parents[4] / "seeds" / "d6_M1120.json", 6, True)
    r7 = analyze_seed("d7_M3686", INPUTS / "d7_M3686.txt", 7, False)
    summary = [r6[0], r7[0]]
    (OUT / "cyclic_lift_graphs.json").write_text(json.dumps(summary, indent=1))
    # save candidate sets for exact verification in the next step
    np.save(OUT / "cyclic_d6_bestdelta.npy", r6[4])
    np.save(OUT / "cyclic_d7_bestdelta.npy", r7[4])
    np.save(OUT / "cyclic_d6_C.npy", np.array(r6[1][r6[3]], dtype=np.int64))
    np.save(OUT / "cyclic_d7_C.npy", np.array(r7[1][r7[3]], dtype=np.int64))
    print("elapsed", round(time.time() - t0, 1))
