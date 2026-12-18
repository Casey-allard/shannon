#!/usr/bin/env python3
"""Test exact CP-SAT on top Track 2 coset quotient graphs (lowest deg_sp & highest Hoffman)."""
import os
import subprocess
import sys
from solve_mwis import solve_graph

BASE = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits"
ENGINE = os.path.join(BASE, "a2_engine")
RES = os.path.join(BASE, "results")

def parse_cands(path, r, d):
    cands = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split()
        hoff = float(parts[0])
        deg_sp = int(parts[1])
        m_ub = float(parts[2])
        P = [int(x) for x in parts[3:]]
        assert len(P) == r * d
        cands.append((deg_sp, -hoff, m_ub, P))
    return cands

for d, k, fname, tlim in [
    (5, 1, "coset_d5_k1.txt", 10.0),
    (5, 2, "coset_d5_k2.txt", 10.0),
    (6, 2, "coset_d6_k2.txt", 25.0),
    (7, 3, "coset_d7_k3.txt", 25.0),
]:
    r = d - k
    cands = parse_cands(os.path.join(RES, fname), r, d)
    # Sort by lowest deg_sp first, deduplicate by deg_sp
    cands.sort()
    seen_deg = set()
    picked = []
    for item in cands:
        if item[0] not in seen_deg:
            seen_deg.add(item[0])
            picked.append(item)
        if len(picked) >= 3:
            break
    print(f"\n=== Track 2 Probe d={d}, k={k} (|L|={7**k}, N_cosets={7**r}) ===")
    for idx, (deg_sp, neg_h, m_ub, P) in enumerate(picked):
        pfile = os.path.join(RES, f"P_d{d}_k{k}_{idx}.txt")
        gfile = os.path.join(RES, f"G_d{d}_k{k}_{idx}.a2gr")
        with open(pfile, "w") as f:
            f.write(" ".join(str(x) for x in P) + "\n")
        subprocess.run([ENGINE, "coset_graph", str(d), str(k), pfile, gfile, "10"], check=True)
        res = solve_graph(gfile, time_limit=tlim, workers=10, verbose=True)
        print(f"  -> cand {idx} deg_sp={deg_sp}: M={res['obj']} (cosets={res['obj']//(7**k)}), ub={res['bound']}, status={res['status']}")
