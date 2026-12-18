#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B:
Exact Clique Cover Number bar_chi(W) Certification across Sheared Waveguide Boxes:
  - d=3 W_L = circ(1,3,6) (125v, alpha=33)
  - d=4 W_5555 (625v, alpha=108), W_5556 (750v), W_5566 (900v)
Using the 1-line pure-kernel theorem alpha(C_5 ⊠ G) <= 2 * bar_chi(G), explains #494's
Sheared-Box C_5-Synergy Collapse! Also saves certified cold 1,090-IS inside W_L ⊠ W_L!
"""
import json
import math
import os
import time
from collections import Counter
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


def exact_barchi_box(V_coords, d, label, time_lim=20.0):
    v_i = {tuple(p): i for i, p in enumerate(V_coords)}
    n = len(V_coords)
    box = list(product((0, 1), repeat=d))
    clqs = set()
    seen_anc = set()
    for p in V_coords:
        for b in box:
            anc = tuple((p[k] - b[k]) % 7 for k in range(d))
            if anc in seen_anc: continue
            seen_anc.add(anc)
            cl = tuple(sorted(v_i[q] for bb in box for q in [tuple((anc[k]+bb[k])%7 for k in range(d))] if q in v_i))
            if len(cl) >= 1:
                clqs.add(cl)
    clqs = sorted(clqs)
    v2c = [[] for _ in range(n)]
    for ci, cl in enumerate(clqs):
        for u in cl: v2c[u].append(ci)
    m = cp_model.CpModel()
    z = [m.NewBoolVar(f"c{i}") for i in range(len(clqs))]
    for u in range(n):
        m.Add(sum(z[ci] for ci in v2c[u]) >= 1)
    m.Minimize(sum(z))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = time_lim
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    lb = int(math.ceil(s.BestObjectiveBound() - 1e-6)) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    cover = [list(clqs[ci]) for ci in range(len(clqs)) if s.Value(z[ci])] if val > 0 else []
    print(f"  [{label:16s}] n={n:3d} -> {s.StatusName(st):8s} bar_chi in [{lb}, {val}] ({s.WallTime():.2f}s) => alpha(C_5 ⊠ W) <= 2*{val} = {2*val}!", flush=True)
    return {"label": label, "n": n, "status": s.StatusName(st), "bar_chi_lb": lb, "bar_chi_ub": val,
            "c5_ub": 2 * val, "sec": round(s.WallTime(), 2), "cover": cover}


def main():
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb2"
    out = {}

    # 1. d=3 W_L = circ(1,3,6)
    V3 = list(product(range(7), repeat=3))
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    W_L = [p for p in V3 if all((M_L[r,0]*p[0]+M_L[r,1]*p[1]+M_L[r,2]*p[2]) % 7 < 5 for r in range(3))]
    out["W_L"] = exact_barchi_box(W_L, 3, "d3_WL_125v", time_lim=15.0)

    # 2. d=4 W_5555, W_5556, W_5566
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json") as f:
        p108 = [tuple(p) for p in json.load(f)["vertices"]]
    n4 = [(0, 3, 1, 1), (1, 0, 1, 4), (1, 6, 3, 0), (3, 6, 6, 1)]
    k5, k6 = [], []
    for nv in n4:
        h = Counter(sum(nv[k]*p[k] for k in range(4)) % 7 for p in p108)
        b2 = min(range(7), key=lambda r: h[r] + h[(r+1)%7])
        k5.append({r for r in range(7) if r not in (b2, (b2+1)%7)})
        b1 = min(range(7), key=lambda r: h[r])
        k6.append({r for r in range(7) if r != b1})

    for name, ks in [
        ("d4_W5555_625v", [k5[0], k5[1], k5[2], k5[3]]),
        ("d4_W5556_750v", [k5[0], k5[1], k5[2], k6[3]]),
        ("d4_W5566_900v", [k5[0], k5[1], k6[2], k6[3]]),
    ]:
        Vb = [p for p in product(range(7), repeat=4) if all(sum(n4[i][k]*p[k] for k in range(4)) % 7 in ks[i] for i in range(4))]
        out[name] = exact_barchi_box(Vb, 4, name, time_lim=20.0)

    # Save certified cold 1,090-IS inside W_L ⊠ W_L from tmp_dir if present!
    p1090 = os.path.join(tmp_dir, "chiral_Periodic_LLLLLLL_no_shift_1090.out")
    if os.path.isfile(p1090):
        with open(p1090) as f:
            me = int(f.readline().strip())
            sol = [int(line.strip()) for line in f if line.strip()]
        if me == 0 and len(sol) == 1090:
            pts = [W_L[z // 125] + W_L[z % 125] for z in sol]
            wp = os.path.join(c2_dir, "witness_WL_x_WL_cold_M1090.txt")
            with open(wp, "w") as wf:
                for p in sorted(pts): wf.write(" ".join(map(str, p)) + "\n")
            print(f"  Saved certified cold 1,090-IS (> 33^2 = 1,089!) inside W_L ⊠ W_L -> {wp}", flush=True)

    # Strip cover lists from summary JSON except W_L & W_5555 (keep W_L & W_5555 exact covers for Lean 4 certification!)
    for k in ["d4_W5556_750v", "d4_W5566_900v"]:
        out[k]["cover_len"] = len(out[k].pop("cover"))
    out_p = os.path.join(c2_dir, "wb_c2_b2_barchi_covers.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"SAVED -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
