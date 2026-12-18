#!/usr/bin/env python3
"""Exhaustive D_7 wr S_6 equivalence-class sweep for d=6, k=1 (|L|=7, N_cosets=16807) + d=6,7 dd=2."""
import itertools
import os
import subprocess
import sys
from decode_coset_and_check import decode_coset_solution

BASE = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits"
ENGINE = os.path.join(BASE, "a2_engine")
COSET_FAST = os.path.join(BASE, "coset_fast")
RES = os.path.join(BASE, "results")


def sweep_d6_k1_full():
    print("\n=== Track 2 Exhaustive Full-Support d=6, k=1 (|L|=7, N_cosets=16807) ===")
    # All non-decreasing 6-tuples in {1, 2, 3}^6 with v != (1,1,1,1,1,1)
    vecs = [
        v for v in itertools.combinations_with_replacement([1, 2, 3], 6)
        if not all(x == 1 for x in v)
    ]
    print(f"Total equivalence classes: {len(vecs)}")
    best_m = 0
    best_info = None
    for idx, v in enumerate(vecs):
        # Parity check P (5 x 6): since v[0] == 1, row i has P[i, 0] = (-v[i+1]) % 7, P[i, i+1] = 1
        P_flat = []
        for i in range(5):
            row = [(-v[i + 1]) % 7, 0, 0, 0, 0, 0]
            row[i + 1] = 1
            P_flat.extend(row)
        pfile = os.path.join(RES, f"P_d6_k1_{idx}.txt")
        gfile = os.path.join(RES, f"G_d6_k1_{idx}.a2gr")
        rfile = os.path.join(RES, f"R_d6_k1_{idx}.reps")
        with open(pfile, "w") as f:
            f.write(" ".join(str(x) for x in P_flat) + "\n")
        gp = subprocess.run([ENGINE, "coset_graph", "6", "1", pfile, gfile, "10"], capture_output=True, text=True, check=True)
        deg_sp = [kv.split("=")[1] for kv in gp.stdout.split() if kv.startswith("deg_sp=")][0]
        ip = subprocess.run([COSET_FAST, "solve_a2gr", gfile, "5000", str(1000 + idx), rfile, "10"], capture_output=True, text=True, check=True)
        wt = int([kv.split("=")[1] for kv in ip.stdout.split() if kv.startswith("best_wt=")][0])
        cosets = wt // 7
        print(f"  [{idx+1:2d}/{len(vecs)}] v={list(v)} deg_sp={deg_sp} -> cosets={cosets} M={wt}")
        if wt > best_m:
            best_m = wt
            sol = [int(x) for x in open(rfile).read().split()]
            best_info = (v, P_flat, sol, wt)
        # Clean up large graph files to save disk
        try:
            os.remove(gfile)
        except OSError:
            pass
    if best_info:
        v, P_flat, sol, wt = best_info
        out_prefix = os.path.join(RES, f"decoded_coset_d6_k1_M{wt}")
        decode_coset_solution(6, 1, P_flat, sol, out_prefix, meta={"v": list(v), "cosets": len(sol)})
    print(f">>> Best d=6, k=1: M={best_m}")


if __name__ == "__main__":
    sweep_d6_k1_full()
