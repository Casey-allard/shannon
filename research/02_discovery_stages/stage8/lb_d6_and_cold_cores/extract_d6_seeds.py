#!/usr/bin/env python3
"""
Stage 8 Step 3A: Parse exact Lean 4 Pow6Lower.lean (alpha(C_7^6) >= 1,109) witness,
verify 0 edges in C_7^{boxtimes 6}, and construct diverse multi-slice / twisted / Cl(0,6)
non-slab d=6 seed banks (d6_seeds.bin) for c7_d6_1109_gpu.
"""
import itertools
import os
import re
import struct
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
import calibrate_and_verify as cal  # noqa: E402

POW6_LEAN = "/home/callard/shannon/ShannonC7/Pow6Lower.lean"
D6_NPZ = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/best_d6_S1_cyclic_d6_N1109.npz"
WIT_CAL5 = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt"
C367_B = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt"
BASER5 = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/baseR5.npz"

N6 = 7 ** 6  # 117,649 tori vertices
POW7_6 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
OFFS6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int32)  # 729 closed neighbors


def encode6(pts):
    return (np.asarray(pts, dtype=np.int32) % 7) @ POW7_6


def decode6(ids):
    pts = np.empty((len(ids), 6), dtype=np.int32)
    tmp = np.asarray(ids, dtype=np.int32).copy()
    for i in range(5, -1, -1):
        pts[:, i] = tmp % 7
        tmp //= 7
    return pts


def closed_nbrs_6d(vid):
    c = decode6([vid])[0]
    return ((c[None, :] + OFFS6) % 7) @ POW7_6


def verify_indep_6d(ids):
    arr = sorted(set(int(x) for x in ids))
    assert len(arr) == len(ids), f"Duplicates: {len(ids)} -> {len(arr)}"
    pts = decode6(arr)
    # Fast vectorized neighbor check via bitmask / sorted hash
    in_set = np.zeros(N6, dtype=bool)
    in_set[arr] = True
    for i, c in enumerate(pts):
        nbs = ((c[None, :] + OFFS6) % 7) @ POW7_6
        # Expect only self hit
        hits = in_set[nbs]
        if int(hits.sum()) != 1:
            return False, f"Edge conflict at vid={arr[i]}"
    return True, None


def parse_pow6_lean():
    txt = open(POW6_LEAN).read()
    # Clean balanced paren parser around d6_1109_SliceX
    all_pts = []
    for k in range(7):
        pat = f"private def d6_1109_Slice{k} : Trie7 5 :="
        idx = txt.find(pat)
        assert idx >= 0, f"Missing Slice{k}"
        start = idx + len(pat)
        end = txt.find("\n", start)
        expr = txt[start:end].strip()
        pts5 = cal.parse_trie7_expr(expr)
        for p in pts5:
            all_pts.append((k,) + p)
    ids = sorted(int(v) for v in encode6(all_pts))
    return np.array(all_pts, dtype=np.int32), ids


def greedy_complete_6d(seed_ids, rng, drop_frac=0.0):
    ids = list(seed_ids)
    if drop_frac > 0.0:
        keep_n = int(round(len(ids) * (1.0 - drop_frac)))
        rng.shuffle(ids)
        ids = ids[:keep_n]
    blocked = np.zeros(N6, dtype=bool)
    pts = decode6(ids)
    for c in pts:
        nbs = ((c[None, :] + OFFS6) % 7) @ POW7_6
        blocked[nbs] = True
    free_idx = np.where(~blocked)[0]
    rng.shuffle(free_idx)
    out = list(ids)
    for u in free_idx:
        uid = int(u)
        if not blocked[uid]:
            out.append(uid)
            c = decode6([uid])[0]
            nbs = ((c[None, :] + OFFS6) % 7) @ POW7_6
            blocked[nbs] = True
    return sorted(out)


def main():
    t0 = time.time()
    pts_lean, ids_lean = parse_pow6_lean()
    ok, err = verify_indep_6d(ids_lean)
    assert ok, err
    print(f"Parsed Pow6Lower.lean: card={len(ids_lean)}, verified 0 edges in C_7^6!", flush=True)

    rng = np.random.default_rng(20261206)
    seeds = [ids_lean]

    # Automorphisms + 5%-18% multi-slice Cl(0,6)-style drops + greedy completions
    for k in range(12):
        perm = rng.permutation(6)
        signs = rng.choice([-1, 1], size=6)
        shift = rng.integers(0, 7, size=6)
        tr_pts = (pts_lean[:, perm] * signs + shift) % 7
        tr_ids = sorted(int(v) for v in encode6(tr_pts))
        if k < 4:
            seeds.append(tr_ids)
        else:
            # Drop slice-band or 8-15% and greedily complete!
            seeds.append(greedy_complete_6d(tr_ids, rng, drop_frac=0.06 + 0.02 * (k % 5)))

    # Also build twisted non-slab 3-layer mixed crystals from WIT_CAL5, C367_B, and ref367:
    c_wit = [int(x) for x in open(WIT_CAL5).read().split() if x.strip()]
    c_367b = [int(x) for x in open(C367_B).read().split() if x.strip()]
    b_r5 = np.load(BASER5)
    c_ref = sorted(set(int(x) for x in b_r5["B"]) | set(int(x) for x in b_r5["H"]))

    for idx_t, (s0_c, s2_c, s4_c) in enumerate([
        (c_wit, c_367b, c_ref),
        (c_367b, c_ref, c_wit),
        (c_ref, c_wit, c_367b),
        (c_wit, c_wit, c_367b),
    ]):
        # Place 3 mutually non-adjacent slices (0, 2, 4) with DIFFERENT 367-crystals + random automorphisms, then complete!
        base_ids = []
        for sl, c5 in [(0, s0_c), (2, s2_c), (4, s4_c)]:
            c5_pts = np.array([cal.id_to_v(v) for v in c5], dtype=np.int32)
            perm5 = rng.permutation(5)
            sgn5 = rng.choice([-1, 1], size=5)
            sh5 = rng.integers(0, 7, size=5)
            mc = (c5_pts[:, perm5] * sgn5 + sh5) % 7
            full6 = np.column_stack([np.full(len(mc), sl, dtype=np.int32), mc])
            base_ids.extend(int(v) for v in encode6(full6))
        # Also test dropping 10% of the slab to open holes across slices 1, 3, 5, 6!
        seeds.append(greedy_complete_6d(base_ids, rng, drop_frac=0.0))
        seeds.append(greedy_complete_6d(base_ids, rng, drop_frac=0.10))

    # Verify EVERY seed has 0 edges cleanly!
    for si, s in enumerate(seeds):
        ok_s, err_s = verify_indep_6d(s)
        assert ok_s, f"Seed {si} bad: {err_s}"

    out_bin = os.path.join(os.path.dirname(os.path.abspath(__file__)), "d6_seeds.bin")
    with open(out_bin, "wb") as f:
        f.write(struct.pack("<i", len(seeds)))
        for s in seeds:
            f.write(struct.pack("<i", len(s)))
            f.write(struct.pack(f"<{len(s)}i", *s))
    print(f"Wrote {len(seeds)} verified d=6 seeds (sizes={[len(s) for s in seeds]}) to {out_bin} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
