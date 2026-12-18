#!/usr/bin/env python3
"""
Stage 8 Step 3B: Cold Non-H_705 / Non-baseR5 High-b (b=10..24) 5D (I0, I1, X) GPU Strike
Uses verified Stage 7 binary /home/callard/shannon/research/02_discovery_stages/stage7/lb_asymmetric_bpz/joint_asym_bpz.
"""
import json
import os
import struct
import subprocess
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage7/lb_asymmetric_bpz")
import run_asym_bpz as ra  # noqa: E402
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
import calibrate_and_verify as cal  # noqa: E402

NV = 16807
GPU_BIN = "/home/callard/shannon/research/02_discovery_stages/stage7/lb_asymmetric_bpz/joint_asym_bpz"
C367_B = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt"
WIT_CAL5 = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt"
PHIB_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1c_b5_and_t2/crystals_367"


def greedy_max_is_5d(rng, init=None, drop_n=0):
    arr = list(init) if init else []
    if drop_n > 0 and len(arr) > drop_n:
        rng.shuffle(arr)
        arr = arr[:len(arr) - drop_n]
    blocked = np.zeros(NV, dtype=bool)
    for u in arr:
        for nb in cal.closed_nbrs_5d(u):
            blocked[nb] = True
    free = np.where(~blocked)[0]
    rng.shuffle(free)
    out = list(arr)
    for u in free:
        uid = int(u)
        if not blocked[uid]:
            out.append(uid)
            for nb in cal.closed_nbrs_5d(uid):
                blocked[nb] = True
    return sorted(out)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    seeds_bin = os.path.join(here, "cold_seeds.bin")
    out_prefix = os.path.join(here, "run_cold")
    secs = sys.argv[1] if len(sys.argv) > 1 else "180"
    reps = sys.argv[2] if len(sys.argv) > 2 else "512"

    rng = np.random.default_rng(20261208)
    c_367b = ra.load_txt_ids(C367_B)
    c_wit = ra.load_txt_ids(WIT_CAL5)
    seeds = []

    # 1. Completely cold random maximal IS pairs (ZERO ref367 / ZERO baseR5 inheritance!)
    for k in range(24):
        i0 = greedy_max_is_5d(rng)
        # Build I1 coupled at high-b (~20-50 drops -> greedy re-grow!)
        i1 = greedy_max_is_5d(rng, init=i0, drop_n=int(rng.integers(18, 45)))
        pref = ("N", "D", "A")[k % 3]
        px = ra.greedy_X_from_ports(i0, i1, rng, prefer=pref)
        seeds.append((i0, i1, px))

    # 2. Crossed non-baseR5 crystals (WIT_CAL5, C367_B) perturbed at high b=12..25
    for base_c in (c_wit, c_367b):
        for k in range(20):
            perm = tuple(int(p) for p in rng.permutation(5))
            signs = tuple(int(s) for s in rng.choice([-1, 1], size=5))
            shift = tuple(int(s) for s in rng.integers(0, 7, size=5))
            c_tr = ra.apply_auto_5d(base_c, perm, signs, shift)
            i0 = greedy_max_is_5d(rng, init=c_tr, drop_n=int(rng.integers(10, 26)))
            i1 = greedy_max_is_5d(rng, init=c_tr, drop_n=int(rng.integers(10, 26)))
            pref = ("D", "N", "A")[k % 3]
            px = ra.greedy_X_from_ports(i0, i1, rng, prefer=pref)
            seeds.append((i0, i1, px))

    with open(seeds_bin, "wb") as f:
        f.write(struct.pack("<i", len(seeds)))
        for i0, i1, x in seeds:
            assert cal.verify_indep_5d(i0)[0] and cal.verify_indep_5d(i1)[0] and cal.verify_indep_5d(x)[0]
            f.write(struct.pack("<i", len(i0)))
            f.write(struct.pack(f"<{len(i0)}i", *i0))
            f.write(struct.pack("<i", len(i1)))
            f.write(struct.pack(f"<{len(i1)}i", *i1))
            f.write(struct.pack("<i", len(x)))
            f.write(struct.pack(f"<{len(x)}i", *x))
    print(f"Built {len(seeds)} cold non-H_705 seeds in {seeds_bin}", flush=True)

    cmd = [GPU_BIN, seeds_bin, out_prefix, str(secs), str(reps)]
    print(f"Launching: {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True)
    ver = ra.verify_best_json(out_prefix + "_best.json")
    print("=== EXACT VERIFICATION OF COLD CORES WINNER ===", flush=True)
    print(json.dumps(ver, indent=2), flush=True)


if __name__ == "__main__":
    main()
