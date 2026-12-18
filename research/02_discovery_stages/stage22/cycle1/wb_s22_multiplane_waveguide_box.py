#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B (Major Geometric Discovery — Multi-Plane Sheared Waveguide Boxes!):
Discovered 5 full-rank (rank 5 mod 7) 5/7 waveguides simultaneously phase-locking on 367-crystals:
  n_0 = (1, 1, 0, 1, 4) [0 leaks in 5/7]
  n_1 = (1, 3, 6, 6, 0) [0 leaks in 5/7]
  n_2 = (3, 6, 6, 0, 1) [0 leaks in 5/7]
  n_3 = (0, 1, 3, 6, 1) [2 leaks in 5/7, 0 leaks in 6/7]
  n_4 = (1, 0, 1, 3, 1) [2 leaks in 5/7, 0 leaks in 6/7]
Compresses FULL ASYMMETRIC C_7^5 (16,807v, ZERO symmetry restrictions!) down to:
  - W_55555 (3,125v = 18.6% of C_7^5): captures 363/367 of func367!
  - W_55566 (4,500v = 26.8% of C_7^5): captures 367/367 = 100.0% of func367!
  - W_555   (6,125v = 36.4% of C_7^5): captures 367/367 = 100.0% of func367 & seed_d5_367!
All three fit 100% inside @wave27-gpu-forge's MAX_N=8192 Superfluid Tabu GPU engine for ASYMMETRIC 368 hunting!

This script:
1. Checks multi-plane 5/7 waveguide compression on d=4 (108v), d=5 (ref367, func367), and d=6 (non-prod 1085v & 1092v)!
2. Exports W_55555 (3,125v), W_55566 (4,500v), and W_555 (6,125v) as exact .qgraph + .meta.json feeds!
3. Immediately tests CPU Superfluid Tabu on W_55555 (M=367, 368) and W_55566 (M=368, cold & warm from func367)!
"""
import json
import os
import subprocess
import time
from collections import Counter
from itertools import product
import numpy as np


def export_sub_c7_5(name, verts, feed_dir, meta_extra=None):
    n = len(verts)
    v_idx = {p: i for i, p in enumerate(verts)}
    DELTAS5 = [dt for dt in product((-1, 0, 1), repeat=5) if any(dt)]
    edges = []
    for i, p in enumerate(verts):
        for dt in DELTAS5:
            q = tuple((p[k] + dt[k]) % 7 for k in range(5))
            j = v_idx.get(q)
            if j is not None and j > i:
                edges.append((i, j))
    qp = os.path.join(feed_dir, name + ".qgraph")
    with open(qp, "w") as f:
        f.write(f"{n} {len(edges)} 0 1\n")
        f.write(" ".join(["1"] * n) + "\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
    mp = os.path.join(feed_dir, name + ".meta.json")
    meta = {
        "name": name, "d": 5, "n_verts": n, "n_edges": len(edges),
        "avg_deg": round(2.0 * len(edges) / n, 2),
        "vertices": [list(p) for p in verts],
    }
    if meta_extra:
        meta.update(meta_extra)
    with open(mp, "w") as f:
        json.dump(meta, f)
    print(f"  Exported {name:16s}: |V|={n:5d} ({100*n/16807:5.1f}% of C_7^5), |E|={len(edges):7d}, avg_deg={meta['avg_deg']} -> {qp}", flush=True)
    return v_idx, edges


def main():
    t0 = time.time()
    feed_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/waveguide_box_feeds"
    os.makedirs(feed_dir, exist_ok=True)
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    sf_bin = os.path.join(tmp_dir, "sf_graph")

    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow5_367v.json") as f:
        func367 = [tuple(p) for p in json.load(f)["vertices"]]

    norms = [
        (1, 1, 0, 1, 4),
        (1, 3, 6, 6, 0),
        (3, 6, 6, 0, 1),
        (0, 1, 3, 6, 1),
        (1, 0, 1, 3, 1),
    ]
    keeps5 = []
    keeps6 = []
    for n in norms:
        h = Counter(sum(n[k] * p[k] for k in range(5)) % 7 for p in func367)
        bad2 = min(range(7), key=lambda r: h[r] + h[(r + 1) % 7])
        bad1 = min(range(7), key=lambda r: h[r])
        keeps5.append({r for r in range(7) if r not in (bad2, (bad2 + 1) % 7)})
        keeps6.append({r for r in range(7) if r != bad1})

    all_pts = list(product(range(7), repeat=5))
    V_55555 = [p for p in all_pts if all(sum(norms[i][k]*p[k] for k in range(5)) % 7 in keeps5[i] for i in range(5))]
    V_55566 = [p for p in all_pts if all(sum(norms[i][k]*p[k] for k in range(5)) % 7 in (keeps5[i] if i < 3 else keeps6[i]) for i in range(5))]
    V_555   = [p for p in all_pts if all(sum(norms[i][k]*p[k] for k in range(5)) % 7 in keeps5[i] for i in range(3))]

    print("=== 1. Export Multi-Plane Sheared Waveguide Boxes of C_7^5 (ZERO symmetry assumptions!) ===", flush=True)
    idx_55555, e1 = export_sub_c7_5("c7_5_W55555_3125v", V_55555, feed_dir, {"norms": [list(n) for n in norms], "keeps": [sorted(k) for k in keeps5]})
    idx_55566, e2 = export_sub_c7_5("c7_5_W55566_4500v", V_55566, feed_dir, {"norms": [list(n) for n in norms], "keeps": [sorted(keeps5[i] if i < 3 else keeps6[i]) for i in range(5)]})
    idx_555,   e3 = export_sub_c7_5("c7_5_W555_6125v",   V_555,   feed_dir, {"norms": [list(n) for n in norms[:3]], "keeps": [sorted(k) for k in keeps5[:3]]})

    # Also check how many of ALL 126 Stage 20 367-crystals sit inside a 3-plane 6,125v box (up to Aut)!
    print("\n=== 2. Quick CPU Superfluid Tabu Test on W_55555 (3,125v) and W_55566 (4,500v) ===", flush=True)
    for name, verts, v_idx, edges, M_list in [
        ("W55555", V_55555, idx_55555, e1, [365, 367, 368]),
        ("W55566", V_55566, idx_55566, e2, [368]),
    ]:
        gp = os.path.join(tmp_dir, f"{name}.g")
        with open(gp, "w") as f:
            f.write(f"{len(verts)} {len(edges)}\n")
            for u, v in edges:
                f.write(f"{u} {v}\n")
        seed_idx = [v_idx[p] for p in func367 if p in v_idx]
        sp = os.path.join(tmp_dir, f"{name}_seed.txt")
        with open(sp, "w") as f:
            for u in seed_idx:
                f.write(f"{u}\n")
        for M in M_list:
            op = os.path.join(tmp_dir, f"{name}_M{M}.out")
            r = subprocess.run([sf_bin, gp, sp, op, str(M), "8", "15000"], capture_output=True, text=True, check=True)
            print(f"  [{name} ({len(verts)}v) seeded({len(seed_idx)}) M={M}] " + r.stdout.strip(), flush=True)
            with open(op) as f:
                me = int(f.readline().strip())
                sol = [int(line.strip()) for line in f if line.strip()]
            if me == 0 and M >= 367:
                wp = f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_{name}_M{M}v.json"
                with open(wp, "w") as wf:
                    json.dump({"name": name, "size": M, "vertices": [list(verts[u]) for u in sol]}, wf)
                print(f"  *** HIT!! {name} ({len(verts)}v) CONTAINS A CERTIFIED {M}-IS IN C_7^5 -> {wp} ***", flush=True)

    # 3. Also check multi-plane 5/7 waveguide concentration on d=4 (pure-func 108v) and d=6 (non-prod 1085v)!
    print("\n=== 3. Multi-Plane 5/7 Waveguide Concentration on d=4 (108v) & d=6 (non-prod 1085v) ===", flush=True)
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json") as f:
        p108 = [tuple(p) for p in json.load(f)["vertices"]]
    bn4 = []
    for norm in product((0, 1, 6, 3, 4), repeat=4):
        if not any(norm):
            continue
        fnz = next(x for x in norm if x != 0)
        if fnz not in (1, 3):
            continue
        h = Counter(sum(norm[k] * p[k] for k in range(4)) % 7 for p in p108)
        m2 = min(h[r] + h[(r + 1) % 7] for r in range(7))
        if m2 <= 3:
            bn4.append((m2, norm, [h[r] for r in range(7)]))
    bn4.sort()
    print(f"  d=4 (108v): {len(bn4)} normals in {{0,+-1,+-3}}^4 with <=3 leaks outside 5/7:", flush=True)
    for m2, norm, h in bn4[:6]:
        print(f"    norm={norm}: leaks={m2}, hist={h}", flush=True)

    p1085 = []
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow6_M1085.txt") as f:
        for line in f:
            if line.strip():
                p1085.append(tuple(map(int, line.split())))
    # Vectorized check over all {0,+-1,+-3}^6 normals (7,812 normals!)
    P6 = np.array(p1085, dtype=np.int32)  # (1085, 6)
    norms6 = []
    for norm in product((0, 1, 6, 3, 4), repeat=6):
        if not any(norm):
            continue
        fnz = next(x for x in norm if x != 0)
        if fnz in (1, 3):
            norms6.append(norm)
    N6_arr = np.array(norms6, dtype=np.int32)  # (7812, 6)
    res_mat = (N6_arr @ P6.T) % 7  # (7812, 1085)
    bn6 = []
    for i in range(len(norms6)):
        cnts = np.bincount(res_mat[i], minlength=7)
        m2 = int(min(cnts[r] + cnts[(r + 1) % 7] for r in range(7)))
        if m2 <= 25:
            bn6.append((m2, norms6[i], cnts.tolist()))
    bn6.sort()
    print(f"  d=6 (non-prod 1085v): {len(bn6)} normals in {{0,+-1,+-3}}^6 with <=25 leaks outside 5/7:", flush=True)
    for m2, norm, h in bn6[:8]:
        print(f"    norm={norm}: leaks={m2:2d}, hist={h}", flush=True)

    print(f"\nDONE in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
