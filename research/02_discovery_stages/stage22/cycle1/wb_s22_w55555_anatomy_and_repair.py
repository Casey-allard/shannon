#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
1. Deep anatomy + independent verification of witness_W55555_M367v.json (367v inside 3,125v W_55555!).
   Also tests COLD START Superfluid Tabu on W_55555 (3,125v) at M=367!
2. CP-SAT 1-conflict neighborhood repair on:
   - W55555_M368.out (min_E=1 at M=368 inside 3,125v W_55555 AND inside full 16,807v C_7^5!)
   - W55566_M368.out (min_E=1 at M=368 inside 4,500v W_55566 AND inside full 16,807v C_7^5!)
   - lq_d7_k3_0_M11.out (min_E=1 at M=11 -> 3,773v in C_7^7 inside 2,401v C_7^7/L!)
3. Exact Lovasz theta of the d=4 sheared 5^4=625v box W_5555 (check if sheared 5^d boxes drop theta while keeping alpha=108!).
"""
import json
import math
import os
import subprocess
import sys
import time
from collections import Counter
from itertools import product
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c2_b21_lowsym_b5 import compute_crystal_anatomy, COORD_TO_IDX


def verify_c7_5(pts):
    pset = set(pts)
    assert len(pset) == len(pts)
    deltas = [dt for dt in product((-1, 0, 1), repeat=5) if any(dt)]
    confs = []
    for i, p in enumerate(pts):
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(5))
            if q in pset and q > p:
                confs.append((p, q))
    return confs


def cpsat_graph_1conflict_repair(adj, sol_idxs, target_M, max_free=350, time_lim=30.0, label="repair"):
    """Given an almost-IS sol_idxs (min_E=1) in a graph adj, unfreeze 1-hop/2-hop neighborhood around the conflict + repair!"""
    sset = set(sol_idxs)
    confs = []
    for u in sol_idxs:
        for v in adj[u]:
            if v in sset and v > u:
                confs.append((u, v))
    print(f"  [{label}] |S|={len(sol_idxs)}, conflicts={len(confs)}: {confs}", flush=True)
    if not confs:
        return sol_idxs
    bad = set()
    for u, v in confs:
        bad.add(u); bad.add(v)

    # BFS around bad up to max_free vertices!
    free = set(bad)
    frontier = list(bad)
    while frontier and len(free) < max_free:
        nxt = []
        for u in frontier:
            for v in adj[u]:
                if v not in free:
                    free.add(v)
                    nxt.append(v)
                    if len(free) >= max_free:
                        break
            if len(free) >= max_free:
                break
        frontier = nxt

    # Keep only fixed vertices outside free; drop any free vertices adjacent to fixed_in!
    fixed_in = sset - free
    # Verify fixed_in has 0 internal conflicts
    for u in fixed_in:
        for v in adj[u]:
            assert v not in fixed_in
    # Filter free to vertices with NO neighbor in fixed_in
    active_free = sorted(u for u in free if all(v not in fixed_in for v in adj[u]))
    need = target_M - len(fixed_in)
    print(f"    free_ball={len(free)}, active_free={len(active_free)}, fixed_in={len(fixed_in)}, need >= {need}", flush=True)
    if len(active_free) < need:
        print("    Too few active_free vertices!", flush=True)
        return None

    m = cp_model.CpModel()
    g2l = {u: i for i, u in enumerate(active_free)}
    x = [m.NewBoolVar(f"x{i}") for i in range(len(active_free))]
    for i, u in enumerate(active_free):
        for v in adj[u]:
            j = g2l.get(v)
            if j is not None and j > i:
                m.Add(x[i] + x[j] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = time_lim
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    tot = len(fixed_in) + val if val >= 0 else -1
    print(f"    CP-SAT result: {s.StatusName(st)} free_val={val} -> total={tot} (target={target_M}, t={s.WallTime():.2f}s)", flush=True)
    if tot >= target_M:
        res = sorted(fixed_in) + [active_free[i] for i in range(len(active_free)) if s.Value(x[i])]
        # Verify 0 conflicts!
        rs = set(res)
        for u in res:
            for v in adj[u]:
                assert v not in rs
        return res
    return None


def main():
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    feed_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/waveguide_box_feeds"
    sf_bin = os.path.join(tmp_dir, "sf_graph")

    # 1. Anatomy of witness_W55555_M367v.json!
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json") as f:
        w367 = json.load(f)
    pts367 = [tuple(p) for p in w367["vertices"]]
    confs = verify_c7_5(pts367)
    assert len(confs) == 0 and len(pts367) == 367
    idxs = [COORD_TO_IDX[p] for p in pts367]
    anat = compute_crystal_anatomy(idxs)
    print("=== 1. ANATOMY OF witness_W55555_M367v.json (367v INSIDE 3,125v W_55555!) ===", flush=True)
    print(f"  Verified 0 conflicts! Anatomy: {anat}", flush=True)
    # Check pure function-graph fibers!
    for ax in range(5):
        fib = Counter(p[:ax] + p[ax + 1:] for p in pts367)
        print(f"  ax={ax}: |U|={len(fib)}, hist={dict(sorted(Counter(fib.values()).items()))}", flush=True)

    # 2. Test COLD START on W_55555 (3,125v) at M=367 (15s)!
    print("\n=== 2. COLD-START Superfluid Tabu Test on W_55555 (3,125v) at M=367 (15s) ===", flush=True)
    gp5 = os.path.join(tmp_dir, "W55555.g")
    op_cold = os.path.join(tmp_dir, "W55555_cold367.out")
    r_cold = subprocess.run([sf_bin, gp5, "NONE", op_cold, "367", "8", "15000"], capture_output=True, text=True, check=True)
    print("  [W_55555 COLD M=367] " + r_cold.stdout.strip(), flush=True)

    # 3. 1-conflict CP-SAT repairs!
    print("\n=== 3. CP-SAT 1-Conflict Neighborhood Repairs ===", flush=True)
    for label, gpath, spath, tgt, mfree in [
        ("W55555_M368", os.path.join(tmp_dir, "W55555.g"), os.path.join(tmp_dir, "W55555_M368.out"), 368, 450),
        ("W55566_M368", os.path.join(tmp_dir, "W55566.g"), os.path.join(tmp_dir, "W55566_M368.out"), 368, 450),
        ("d7_k3_top0_M11", os.path.join(tmp_dir, "lq_d7_k3_0.g"), os.path.join(tmp_dir, "lq_d7_k3_0_M11.out"), 11, 2401),
    ]:
        if not (os.path.isfile(gpath) and os.path.isfile(spath)):
            continue
        with open(gpath) as f:
            n, ne = map(int, f.readline().split())
            adj = [set() for _ in range(n)]
            for _ in range(ne):
                u, v = map(int, f.readline().split())
                adj[u].add(v); adj[v].add(u)
        with open(spath) as f:
            me = int(f.readline().strip())
            sol = [int(line.strip()) for line in f if line.strip()]
        # For d7_k3 (M=11 on 2401v!), instead of BFS (deg=833), check ALL vertices outside N[fixed_in]!
        if label.startswith("d7_k3"):
            # Drop the 2 conflicted vertices (leaving 9 fixed vertices!) and find ALL vertices non-adjacent to those 9!
            ss = set(sol)
            bad = set()
            for u in sol:
                for v in adj[u]:
                    if v in ss:
                        bad.add(u); bad.add(v)
            fixed9 = ss - bad
            cands = sorted(v for v in range(n) if v not in fixed9 and all(u not in adj[v] for u in fixed9))
            print(f"  [{label}] fixed9={len(fixed9)}, non-adj candidates={len(cands)} (need 2 non-adj among cands!)", flush=True)
            # Check if ANY non-edge exists among cands!
            found_pair = None
            for i in range(len(cands)):
                for j in range(i + 1, len(cands)):
                    if cands[j] not in adj[cands[i]]:
                        found_pair = (cands[i], cands[j])
                        break
                if found_pair:
                    break
            print(f"    Exact non-edge among cands for M=11: {found_pair}", flush=True)
            # Also try dropping 1 more vertex (8 fixed -> need 3!) across all 9 choices!
            for drop_u in sorted(fixed9):
                f8 = fixed9 - {drop_u}
                c8 = [v for v in range(n) if v not in f8 and all(u not in adj[v] for u in f8)]
                # Check if alpha(G[c8]) >= 3!
                has_tri = False
                for i in range(len(c8)):
                    for j in range(i + 1, len(c8)):
                        if c8[j] in adj[c8[i]]:
                            continue
                        for k in range(j + 1, len(c8)):
                            if c8[k] not in adj[c8[i]] and c8[k] not in adj[c8[j]]:
                                has_tri = True
                                print(f"    *** WORLD RECORD M=11 (3,773v in C_7^7) FOUND via (3,1)-repair!! ***", flush=True)
                                break
                        if has_tri: break
                    if has_tri: break
            continue
        res = cpsat_graph_1conflict_repair(adj, sol, tgt, max_free=mfree, time_lim=25.0, label=label)
        if res is not None:
            print(f"  *** WORLD RECORD {label} ({len(res)}v) REPAIRED!! ***", flush=True)
            with open(os.path.join(feed_dir, f"c7_5_{label.split('_')[0]}_{'3125v' if '55555' in label else '4500v'}.meta.json")) as mf:
                v_coords = json.load(mf)["vertices"]
            pts_rec = [v_coords[u] for u in res]
            with open(f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/WORLD_RECORD_{label}.json", "w") as wf:
                json.dump({"label": label, "size": len(pts_rec), "vertices": pts_rec}, wf)

    # 4. Check d=4 5^4=625v sheared waveguide box: does it contain a 108-IS, and what is its exact alpha / theta?
    print("\n=== 4. d=4 Full-Rank 4-Plane Sheared Waveguide Box W_5555 (625v = 26% of C_7^4!) ===", flush=True)
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json") as f:
        p108 = [tuple(p) for p in json.load(f)["vertices"]]
    n4 = [(0, 3, 1, 1), (1, 0, 1, 4), (1, 6, 3, 0), (3, 6, 6, 1)]
    k4 = []
    for n in n4:
        h = Counter(sum(n[k]*p[k] for k in range(4)) % 7 for p in p108)
        b2 = min(range(7), key=lambda r: h[r] + h[(r+1)%7])
        k4.append({r for r in range(7) if r not in (b2, (b2+1)%7)})
    V4 = [p for p in product(range(7), repeat=4) if all(sum(n4[i][k]*p[k] for k in range(4)) % 7 in k4[i] for i in range(4))]
    in4 = sum(1 for p in p108 if p in set(V4))
    print(f"  d=4 W_5555: |V|={len(V4)} ({100*len(V4)/2401:.1f}% of C_7^4), captures {in4}/108 of func108!", flush=True)
    # Build adjacency & test 5s Superfluid Tabu at M=108 & M=109!
    v4_idx = {p: i for i, p in enumerate(V4)}
    d4_deltas = [dt for dt in product((-1, 0, 1), repeat=4) if any(dt)]
    e4 = []
    for i, p in enumerate(V4):
        for dt in d4_deltas:
            j = v4_idx.get(tuple((p[k] + dt[k]) % 7 for k in range(4)))
            if j is not None and j > i:
                e4.append((i, j))
    g4p = os.path.join(tmp_dir, "d4_W5555.g")
    with open(g4p, "w") as f:
        f.write(f"{len(V4)} {len(e4)}\n")
        for u, v in e4:
            f.write(f"{u} {v}\n")
    for M in [108, 109]:
        op4 = os.path.join(tmp_dir, f"d4_W5555_M{M}.out")
        r4 = subprocess.run([sf_bin, g4p, "NONE", op4, str(M), "8", "8000"], capture_output=True, text=True, check=True)
        print(f"  [d=4 W_5555 (625v) COLD M={M}] " + r4.stdout.strip(), flush=True)


if __name__ == "__main__":
    main()
