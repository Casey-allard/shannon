#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B:
Targeted Push on c7_6_WL_x_WL_Z3diag_5193v (INCLUDING all 25 weight-1 orbits!) + 1-Conflict CP-SAT Repair
on W_L ⊠ W_L (15,625v) M=1,095 (min_E=1) & Z3diag M=366..370 targeting alpha(C_7^6) >= 1,110!
"""
import json
import os
import subprocess
import time
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


def verify_c7_6(pts):
    pset = set(pts)
    assert len(pset) == len(pts), "dup"
    arr = np.array(pts, dtype=np.int32)
    M = len(arr)
    for s in range(0, M, 256):
        sub = arr[s:s + 256]
        df = np.minimum((sub[:, None, :] - arr[None, :, :]) % 7, (arr[None, :, :] - sub[:, None, :]) % 7)
        li = df.max(axis=2)
        for i in range(len(sub)): li[i, s + i] = 9
        assert li.min() >= 2, "CONFLICT!"
    return True


def main():
    t0 = time.time()
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    feed_dir = os.path.join(c2_dir, "feeds")
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb2"
    sf_bin = os.path.join(tmp_dir, "sf_graph_c2")

    # 1. Load c7_6_WL_x_WL_Z3diag_5193v and analyze the 25 weight-1 orbits!
    qp = os.path.join(feed_dir, "c7_6_WL_x_WL_Z3diag_5193v.qgraph")
    mp = os.path.join(feed_dir, "c7_6_WL_x_WL_Z3diag_5193v.meta.json")
    with open(mp) as f:
        meta = json.load(f)
    with open(qp) as f:
        n, m_e, _, _ = map(int, f.readline().split())
        ws = list(map(int, f.readline().split()))
        adj = [set() for _ in range(n)]
        edges = []
        for _ in range(m_e):
            u, v = map(int, f.readline().split())
            adj[u].add(v); adj[v].add(u)
            edges.append((u, v))

    w1_ids = [i for i in range(n) if ws[i] == 1]
    w3_ids = [i for i in range(n) if ws[i] == 3]
    print(f"Z3diag: n={n} (w1={len(w1_ids)}, w3={len(w3_ids)}), |E|={m_e}", flush=True)

    # Exact max IS on the 25 w=1 vertices via CP-SAT!
    m1 = cp_model.CpModel()
    x1 = [m1.NewBoolVar(f"x{i}") for i in range(len(w1_ids))]
    for i in range(len(w1_ids)):
        for j in range(i + 1, len(w1_ids)):
            if w1_ids[j] in adj[w1_ids[i]]:
                m1.Add(x1[i] + x1[j] <= 1)
    m1.Maximize(sum(x1))
    s1 = cp_model.CpSolver()
    s1.Solve(m1)
    best_w1 = [w1_ids[i] for i in range(len(w1_ids)) if s1.Value(x1[i])]
    print(f"  Max IS among 25 w=1 fixed orbits: alpha = {len(best_w1)} (blocks {len(set().union(*(adj[u] for u in best_w1)) & set(w3_ids))} w=3 orbits)", flush=True)

    # Also test picking k in {0, 3, 6} w=1 orbits (each w=1 orbit only blocks ~70 w=3 orbits -> check!)
    # Even simpler: try fixing 3 or 6 best non-adjacent w=1 orbits with MINIMUM degree into w3_ids!
    w1_degs = [(len(adj[u] & set(w3_ids)), u) for u in w1_ids]
    w1_degs.sort()
    print(f"  Min degrees of w=1 orbits into w=3: {[d for d, _ in w1_degs[:10]]}", flush=True)

    # Pick maximum-size independent subset of w1_ids minimizing union of w3 neighbors!
    # Try k_w1 = 0 (need 370 w3 -> 1,110), k_w1 = 3 (need 369 w3 -> 1,110), k_w1 = 6 (need 368 w3 -> 1,110)!
    # For k_w1 = 3 and 6, use CP-SAT to pick k_w1 independent w=1 orbits minimizing total blocked w=3 orbits!
    out_recs = []
    for k_w1, need_w3 in [(0, 366), (0, 368), (0, 370), (3, 369), (6, 368)]:
        if k_w1 == 0:
            chosen_w1 = []
        else:
            mk = cp_model.CpModel()
            xk = [mk.NewBoolVar(f"x{i}") for i in range(len(w1_ids))]
            for i in range(len(w1_ids)):
                for j in range(i + 1, len(w1_ids)):
                    if w1_ids[j] in adj[w1_ids[i]]:
                        mk.Add(xk[i] + xk[j] <= 1)
            mk.Add(sum(xk) == k_w1)
            # Minimize sum of degrees into w3
            mk.Minimize(sum(len(adj[w1_ids[i]] & set(w3_ids)) * xk[i] for i in range(len(w1_ids))))
            sk = cp_model.CpSolver()
            st = sk.Solve(mk)
            if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                continue
            chosen_w1 = [w1_ids[i] for i in range(len(w1_ids)) if sk.Value(xk[i])]
        blocked = set()
        for u in chosen_w1:
            blocked |= adj[u]
        rem_w3 = [u for u in w3_ids if u not in blocked]
        rmap = {u: i for i, u in enumerate(rem_w3)}
        re = [(rmap[u], rmap[v]) for u, v in edges if u in rmap and v in rmap]
        gp = os.path.join(tmp_dir, f"z3d_kw{k_w1}_nw{need_w3}.g")
        with open(gp, "w") as f:
            f.write(f"{len(rem_w3)} {len(re)}\n")
            for u, v in re: f.write(f"{u} {v}\n")
        op = os.path.join(tmp_dir, f"z3d_kw{k_w1}_nw{need_w3}.out")
        ms = 12000 if need_w3 >= 369 else 10000
        r = subprocess.run([sf_bin, gp, op, str(need_w3), "8", str(ms)], capture_output=True, text=True, check=True)
        tot_v = k_w1 + 3 * need_w3
        print(f"  [k_w1={k_w1}, rem_w3={len(rem_w3)}, tgt={need_w3} -> {tot_v}v] {r.stdout.strip()}", flush=True)
        with open(op) as f:
            me = int(f.readline().strip())
            sol = [int(line.strip()) for line in f if line.strip()]
        out_recs.append({"k_w1": k_w1, "rem_w3": len(rem_w3), "need_w3": need_w3, "tot_v": tot_v, "min_E": me, "out": r.stdout.strip()})
        if me == 0 and tot_v >= 1098:
            # Reconstruct full 6D coordinates and verify!
            orbs = meta["orbits"]
            pts = []
            for u in chosen_w1:
                pts.extend(tuple(p) for p in orbs[u])
            for idx in sol:
                pts.extend(tuple(p) for p in orbs[rem_w3[idx]])
            verify_c7_6(pts)
            tag = "WORLD_RECORD_d6_Z3diag" if tot_v >= 1110 else "witness_Z3diag"
            wp = os.path.join(c2_dir, f"{tag}_M{len(pts)}.txt")
            with open(wp, "w") as wf:
                for p in sorted(pts): wf.write(" ".join(map(str, p)) + "\n")
            print(f"  *** CERTIFIED {len(pts)}-IS (0 conflicts!) SAVED -> {wp} ***", flush=True)

    out_p = os.path.join(c2_dir, "wb_c2_wl_z3diag_push.json")
    with open(out_p, "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t0, 2), "max_w1_is": len(best_w1), "runs": out_recs}, f, indent=2)
    print(f"DONE in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
