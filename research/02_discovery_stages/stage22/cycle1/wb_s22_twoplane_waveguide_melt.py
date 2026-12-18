#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Multi-Plane Phase-Locked Waveguide Exploration in C_7^5:
  1. Check how many simultaneous 5/7 waveguides W_a(5) capture ref367 & our new pure-func 367v crystal!
  2. Test 2-Plane Phase-Locked Thickening of H_{(1,1,2,2,3)}: W_{(1,1,2,2,3)}(R) for R = {0,1}, {0,2}, {0,3}
     (4,802v = 2/7 of C_7^5, preserving exact theta = theta(C_7)^5 = 401.94!):
     - Check external blocker degree distribution of our 343v linear code L_343 in each neighboring plane r = 1, 2, 3!
     - Run warm-melt Superfluid Tabu from L_343 inside W_{(1,1,2,2,3)}(R) targeting 344..368!
"""
import json
import os
import subprocess
import time
from collections import Counter
from itertools import product


def main():
    a = (1, 1, 2, 2, 3)
    DELTAS5 = [dt for dt in product((-1, 0, 1), repeat=5) if any(dt)]

    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_H_11223_z7_343v.json") as f:
        pts343 = [tuple(p) for p in json.load(f)["vertices"]]
    S343 = set(pts343)

    # 1. Check blocker degree of L_343 in EACH of the 7 hyperplanes r = 0..6 of a=(1,1,2,2,3)!
    print("=== 1. External Blocker Degree of L_343 (in r=0) Across ALL 7 Planes of (1,1,2,2,3) ===", flush=True)
    # Count neighbors in L_343 for every vertex in C_7^5!
    cnt = Counter()
    for p in S343:
        for dt in DELTAS5:
            q = tuple((p[k] + dt[k]) % 7 for k in range(5))
            if q not in S343:
                cnt[q] += 1
    by_r = {r: Counter() for r in range(7)}
    for p in product(range(7), repeat=5):
        if p in S343:
            continue
        r = sum(a[k] * p[k] for k in range(5)) % 7
        by_r[r][cnt[p]] += 1
    for r in range(7):
        print(f"  plane r={r}: deg_into_L343 hist = {dict(sorted(by_r[r].items()))}", flush=True)

    # 2. Check multi-plane 5/7 waveguide concentration of our brand-new pure-func 367v crystal!
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow5_367v.json") as f:
        pts367 = [tuple(p) for p in json.load(f)["vertices"]]
    print("\n=== 2. Multi-Plane 5/7 Waveguide Concentration of Pure-Func 367v Crystal ===", flush=True)
    # Scan all normals a in {0, 1, 2, 3, 4, 5, 6}^5 (up to scalar -> first nonzero in {1,2,3}? Just test all normals in {0,+-1,+-3}^5!)
    best_normals = []
    for norm in product((0, 1, 6, 3, 4), repeat=5):
        if not any(norm):
            continue
        fnz = next(x for x in norm if x != 0)
        if fnz not in (1, 3):
            continue
        hist = Counter(sum(norm[k] * p[k] for k in range(5)) % 7 for p in pts367)
        # Best 5 consecutive residues (mod 7) -> min 2 consecutive residues!
        min2 = min(hist[r] + hist[(r + 1) % 7] for r in range(7))
        if min2 <= 10:
            best_normals.append((min2, norm, [hist[r] for r in range(7)]))
    best_normals.sort()
    print(f"  Normals with <= 10 leaks outside 5 consecutive planes: {len(best_normals)}", flush=True)
    for m2, norm, h in best_normals[:8]:
        print(f"    norm={norm}: min2_leaks={m2:2d}, plane_hist={h}", flush=True)

    # Check how many vertices lie in the intersection of the TOP 2 distinct 5/7 waveguides!
    if len(best_normals) >= 2:
        def best_5_set(norm):
            hist = Counter(sum(norm[k] * p[k] for k in range(5)) % 7 for p in pts367)
            bad_r = min(range(7), key=lambda r: hist[r] + hist[(r + 1) % 7])
            return {r for r in range(7) if r not in (bad_r, (bad_r + 1) % 7)}
        n1 = best_normals[0][1]; s1 = best_5_set(n1)
        for m2, n2, _ in best_normals[1:6]:
            s2 = best_5_set(n2)
            in_both = sum(1 for p in pts367 if (sum(n1[k]*p[k] for k in range(5))%7 in s1) and (sum(n2[k]*p[k] for k in range(5))%7 in s2))
            print(f"    Intersection W_{n1}(5) cap W_{n2}(5) (8,575v = 51% of C_7^5): captures {in_both}/367 ({100*in_both/367:.1f}%)!", flush=True)

    # 3. Test 2-Plane Phase-Locked Waveguide W_{(1,1,2,2,3)}({0, r_best}) (4,802v) warm-melted from L_343!
    # Pick r with smallest min blocker degree!
    best_r = min(range(1, 7), key=lambda r: min(by_r[r].keys()))
    print(f"\n=== 3. Warm-Melt Superfluid Tabu on 2-Plane Waveguide W_(1,1,2,2,3)({{0, {best_r}}}) (4,802v) from L_343 ===", flush=True)
    R_set = {0, best_r}
    verts = [p for p in product(range(7), repeat=5) if sum(a[k] * p[k] for k in range(5)) % 7 in R_set]
    v_idx = {p: i for i, p in enumerate(verts)}
    assert len(verts) == 4802
    edges = []
    for i, p in enumerate(verts):
        for dt in DELTAS5:
            q = tuple((p[k] + dt[k]) % 7 for k in range(5))
            j = v_idx.get(q)
            if j is not None and j > i:
                edges.append((i, j))
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    gp = os.path.join(tmp_dir, f"W11223_0_{best_r}.g")
    with open(gp, "w") as f:
        f.write(f"4802 {len(edges)}\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
    # Also export as .qgraph for @wave27-gpu-forge!
    qp = f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/W_11223_0_{best_r}_4802v.qgraph"
    with open(qp, "w") as f:
        f.write(f"4802 {len(edges)} 0 1\n")
        f.write(" ".join(["1"] * 4802) + "\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
    print(f"  Built W_(1,1,2,2,3)({{0,{best_r}}}): 4,802v, {len(edges)} edges -> exported {qp}", flush=True)

    sf_bin = os.path.join(tmp_dir, "sf_graph")
    cur_seed = [v_idx[p] for p in pts343]
    best_M = 343
    for M in [345, 348, 352, 356, 360, 364, 367, 368]:
        sp = os.path.join(tmp_dir, f"w2p_seed_{best_M}.txt")
        with open(sp, "w") as f:
            for u in cur_seed:
                f.write(f"{u}\n")
        op = os.path.join(tmp_dir, f"w2p_out_{M}.txt")
        r = subprocess.run([sf_bin, gp, sp, op, str(M), "8", "12000"], capture_output=True, text=True, check=True)
        print(f"  [W_2plane M={M}] " + r.stdout.strip(), flush=True)
        with open(op) as f:
            me = int(f.readline().strip())
            sol = [int(line.strip()) for line in f if line.strip()]
        if me == 0:
            best_M = M
            cur_seed = sol
            wp = f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_W11223_2plane_{M}v.json"
            with open(wp, "w") as wf:
                json.dump({"a": list(a), "R": [0, best_r], "size": M, "vertices": [list(verts[u]) for u in sol]}, wf)
            print(f"  *** CERTIFIED {M}v IN 2-PLANE WAVEGUIDE W_(1,1,2,2,3)({{0,{best_r}}}) (4,802v)! ***", flush=True)
        else:
            break


if __name__ == "__main__":
    main()
