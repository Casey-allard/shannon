#!/usr/bin/env python3
"""
Export top open Order-12 (especially 3+2 non-axis-fixing!), Order-8, and Order-4 B_5 classes
into research/02_discovery_stages/stage22/.tmp_work_wa/graphs/ for orbit_superfluid_tabu.cu.
Also classifies whether each open Order-12 class fixes a coordinate (4+1) or splits (3+2)!
"""
import json, os, struct, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import B5_ELEMS, build_orbit_graph
from wb_c2_b21_lowsym_b5 import enumerate_b5_subgroups

TMP_DIR = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wa"
GRAPH_DIR = os.path.join(TMP_DIR, "graphs_b5_open")
os.makedirs(GRAPH_DIR, exist_ok=True)


def save_gbin(path, weights, adj_list):
    n = len(weights)
    W = (n + 63) // 64
    adj_bits = np.zeros((n, W), dtype=np.uint64)
    for u in range(n):
        for v in adj_list[u]:
            if u != v:
                adj_bits[u, v >> 6] |= (np.uint64(1) << np.uint64(v & 63))
    with open(path, "wb") as f:
        f.write(struct.pack("<iii", n, W, 0))
        np.array(weights, dtype=np.int32).tofile(f)
        adj_bits.tofile(f)


def coord_orbits(K):
    """Return sorted orbit sizes of K acting on the 5 coordinate indices {0,1,2,3,4}."""
    seen = set()
    sizes = []
    for c in range(5):
        if c in seen:
            continue
        orb = {B5_ELEMS[gi][0][c] for gi in K}
        seen |= orb
        sizes.append(len(orb))
    return tuple(sorted(sizes, reverse=True))


def main():
    t0 = time.time()
    by_ord = enumerate_b5_subgroups()
    s21 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b21_lowsym_b5.json"))
    manifest = []

    # 1. ALL open Order-12 top classes (20 saved in top_open_classes, plus all 3+2 classes!)
    # Identify which Order-12 classes were NOT pruned in s21 (top_open_classes has top 20)
    ord12_top = {r["cls_id"]: r for r in s21["by_order"]["12"]["top_open_classes"]}
    # Check ALL 45 Order-12 classes for coordinate orbit split!
    split32_12 = []
    for cid, K in enumerate(by_ord[12]):
        sp = coord_orbits(K)
        if 1 not in sp:
            split32_12.append((cid, sp))
    print(f"Order 12: {len(split32_12)} classes with NO fixed coordinate (3+2 split): {[c for c,_ in split32_12]}", flush=True)

    # Export top 15 open Order-12 classes (prioritizing all 3+2 open classes + highest lp_ub!)
    cand12 = []
    for cid, r in ord12_top.items():
        sp = coord_orbits(by_ord[12][cid])
        cand12.append((0 if 1 not in sp else 1, -r["lp_ub"], cid, r["lp_ub"], sp))
    cand12.sort()
    for _, _, cid, lp_ub, sp in cand12[:16]:
        K = by_ord[12][cid]
        orbs, w, adj = build_orbit_graph(K)
        if len(w) > 4096:
            continue
        name = f"ord12_cls{cid}_sp{''.join(map(str,sp))}"
        path = os.path.join(GRAPH_DIR, f"{name}.gbin")
        save_gbin(path, w, [sorted(s) for s in adj])
        manifest.append({"order": 12, "cls_id": cid, "name": name, "n": len(w), "lp_ub": lp_ub, "split": list(sp), "path": path})

    # 2. Top 12 open Order-8 classes (excluding already-exported 147, 150, 151, 152)
    ord8_top = sorted(s21["by_order"]["8"]["top_open_classes"], key=lambda r: (-r["lp_ub"], -r["sa_max"]))
    cnt8 = 0
    for r in ord8_top:
        cid = r["cls_id"]
        if cid in (147, 150, 151, 152):
            continue
        K = by_ord[8][cid]
        sp = coord_orbits(K)
        orbs, w, adj = build_orbit_graph(K)
        if len(w) > 4096:
            continue
        name = f"ord8_cls{cid}_sp{''.join(map(str,sp))}"
        path = os.path.join(GRAPH_DIR, f"{name}.gbin")
        save_gbin(path, w, [sorted(s) for s in adj])
        manifest.append({"order": 8, "cls_id": cid, "name": name, "n": len(w), "lp_ub": r["lp_ub"], "split": list(sp), "path": path})
        cnt8 += 1
        if cnt8 >= 12:
            break

    # 3. Top 10 open Order-4 classes (n <= 4096, sorted by sa_max desc!)
    ord4_top = sorted(s21["by_order"]["4"]["top_open_classes"], key=lambda r: (-r["sa_max"], r["n_orbs"]))
    cnt4 = 0
    for r in ord4_top:
        cid = r["cls_id"]
        K = by_ord[4][cid]
        sp = coord_orbits(K)
        orbs, w, adj = build_orbit_graph(K)
        if len(w) > 4096:
            continue
        name = f"ord4_cls{cid}_sp{''.join(map(str,sp))}"
        path = os.path.join(GRAPH_DIR, f"{name}.gbin")
        save_gbin(path, w, [sorted(s) for s in adj])
        manifest.append({"order": 4, "cls_id": cid, "name": name, "n": len(w), "lp_ub": r["lp_ub"], "split": list(sp), "path": path})
        cnt4 += 1
        if cnt4 >= 10:
            break

    with open(os.path.join(TMP_DIR, "b5_open_manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"Exported {len(manifest)} top open B_5 quotients (Order 12/8/4) in {time.time() - t0:.2f}s.", flush=True)


if __name__ == "__main__":
    main()
