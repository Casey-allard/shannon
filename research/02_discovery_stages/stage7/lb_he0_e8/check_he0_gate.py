#!/usr/bin/env python3
"""
Stage 7 Priority #3 Gate:
Check non-product coupled 10D seeds inside CORE_5D_HE0_2541 (2,541 vertices, C_7 x K_4,
cap=143,003) and CORE_5D_MAX_THETA (2,526 vertices), plus fiber-coupled seeds breaking
Stage 6's Cartesian ref x ref = 134,689 baseline. Generates he0_seeds.bin for RTX 4090 GPU engine.
"""
import json
import os
import struct
import sys
import time
import numpy as np

CAL_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3"
sys.path.insert(0, CAL_DIR)
import calibrate_and_verify as cal  # noqa: E402

HE0_JSON = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10/CORE_5D_HE0_2541.json"
MAXTH_JSON = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10/CORE_5D_MAX_THETA.json"
BASER5_NPZ = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/baseR5.npz"
CRYSTALS = [
    "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt",
    "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt",
]


def load_core_ids(path):
    d = json.load(open(path))
    pts = [cal.v_to_id(p) for p in d["points"]]
    return sorted(pts), d


def build_adj_core(core_pts):
    """Build exact adjacency bitsets/lists within `core_pts` (induced subgraph of C_7^5)."""
    n = len(core_pts)
    id_to_local = {vid: i for i, vid in enumerate(core_pts)}
    nbrs = [[] for _ in range(n)]
    for i, vid in enumerate(core_pts):
        for nb in cal.closed_nbrs_5d(vid):
            j = id_to_local.get(nb, -1)
            if j >= 0:
                nbrs[i].append(j)
    return nbrs, id_to_local


def verify_10d_in_core(pairs, core_pts):
    """Exact 10D edge verifier (zero dependency on GPU)."""
    seen = set()
    for x, y in pairs:
        assert 0 <= x < len(core_pts) and 0 <= y < len(core_pts)
        assert (x, y) not in seen
        seen.add((x, y))
    # Map local -> 5D neighbor masks
    n = len(core_pts)
    nbrs, _ = build_adj_core(core_pts)
    by_x = {}
    for x, y in pairs:
        by_x.setdefault(x, []).append(y)
    # Use bitmasks on y
    y_nbr = [set(nbrs[j]) for j in range(n)]
    for x, ys in by_x.items():
        # Check same row x
        ys_set = set(ys)
        for j in ys:
            if len(y_nbr[j] & ys_set) > 1:
                raise AssertionError(f"Row conflict at x={x}, y={j}")
        # Check adjacent rows x' in nbrs[x]
        for x2 in nbrs[x]:
            if x2 <= x or x2 not in by_x:
                continue
            ys2_set = set(by_x[x2])
            for j in ys:
                if y_nbr[j] & ys2_set:
                    raise AssertionError(f"Cross conflict x={x}, x2={x2}, y={j}")
    return True


def check_c2_baseR5_overlap(core_pts, id_to_local):
    """Test how much of C2_S3B(baseR5) = 134,753 embeds into HE0 under all C_7^5 automorphisms?"""
    d = np.load(BASER5_NPZ)
    letters = {k: [int(v) for v in d[k]] for k in ["B", "N", "A", "D", "H", "V"]}
    c2_blocks = [
        (letters["B"], letters["B"]),
        (letters["N"], letters["V"]),
        (letters["A"], letters["H"]),
        (letters["D"], letters["V"]),
        (letters["H"], letters["D"]),
        (letters["V"], letters["N"]),
        (letters["V"], letters["A"]),
    ]
    union_5d = sorted(set(letters["B"] + letters["N"] + letters["A"] + letters["D"] + letters["H"] + letters["V"]))
    rng = np.random.default_rng(777)

    # Check exact structural fibers of HE0 (first find which coordinates/fibers form C_7 x K_4)
    # Try sampling signed coordinate permutations + shifts maximizing |union_5d_auto & core|
    core_set = set(core_pts)
    import itertools
    best_hit_u = 0
    best_10d_hit = 0
    best_pairs = []
    # Exhaustively test all 5! * 2^5 = 3,840 linear transforms? Notice union_5d has 697 pts -> FFT or sample 400 + local shift?
    # Wait: test ALL 120 perms x 32 signs would take ~5s if vectorized cleanly!
    coords_u = np.array([cal.id_to_v(v) for v in union_5d], dtype=np.int32)
    core_bool = np.zeros(16807, dtype=bool)
    core_bool[core_pts] = True
    #Wait: group action is coordinate-wise mod 7: check all 5! perms x 32 signs only on shifts via 5D FFT/histogram!
    # Exact histogram over shifts s = core_pt - transformed_u (mod 7)! Wait: 2541 * 697 = 1.77M pairs per symmetry -> too slow for 3840; check random/targeted symmetries + ref367 symmetries!
    # Check identity & coordinate permutations preserving (0,0,0,0) vs HE0:
    # First inspect which crystal shifts live cleanly in HE0!
    ref = sorted(set(letters["B"] + letters["H"]))  # 367
    coords_ref = np.array([cal.id_to_v(v) for v in ref], dtype=np.int32)
    coords_core = np.array([cal.id_to_v(v) for v in core_pts], dtype=np.int32)

    # For ref367 & baseR5: test cyclic shifts of all 5 axes + sign flips on 1..5 axes + random perms
    tested = 0
    full_367_autos = []
    for s0 in range(7):
        for s1 in range(7):
            # Test shifts where last coordinate matches? Check full 7^5 using bincount for identity and a sample of 200 signed perms!
            pass
    # Vectorized shift-count via bincount over 16807 for 120 perms x 4 signs (480 ops * 2541*367? Still 9e5 each, 0.2s for 64 symmetries!)
    pow7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    cands = []
    for k in range(120):
        perm = tuple(int(x) for x in rng.permutation(5)) if k > 0 else (0, 1, 2, 3, 4)
        signs = tuple(int(x) for x in rng.choice([-1, 1], size=5)) if k > 0 else (1, 1, 1, 1, 1)
        tr = (coords_ref[:, list(perm)] * np.array(signs)) % 7
        tr_ids = (tr * pow7).sum(axis=1)
        # Check shifts s_id via quick random/all-core pairs? Wait: iterate over the 367 vs 2541 -> fast sparse match?
        # Even faster: FFT conv on Z_7^5 (shape 7,7,7,7,7)!
        A_grid = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
        B_grid = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
        for p in tr:
            A_grid[tuple((-p) % 7)] = 1.0
        for p in coords_core:
            B_grid[tuple(p)] = 1.0
        conv = np.rint(np.real(np.fft.ifftn(np.fft.fftn(A_grid) * np.fft.fftn(B_grid)))).astype(np.int32)
        mx = int(conv.max())
        if mx > best_hit_u or len(full_367_autos) < 12:
            sh = tuple(int(x) for x in np.unravel_index(np.argmax(conv), conv.shape))
            if mx == 367:
                full_367_autos.append((perm, signs, sh))
            if mx > best_hit_u:
                best_hit_u = mx
        tested += 1
    # Check ALL 3840 signed permutations with FFT! 3840 FFTs of size 16807 takes ONLY ~1.5 seconds in numpy!!
    t_fft = time.time()
    B_fft = np.fft.fftn(np.eye(1)[0] if False else np.bincount(core_pts, minlength=16807).reshape(7, 7, 7, 7, 7).astype(np.float64))
    full_c2_best = 0
    best_c2_info = None
    c2_pairs_best = []
    # Also map full baseR5 letters!
    full_367_list = []
    for perm in itertools.permutations(range(5)):
        for mask_s in range(32):
            signs = tuple(-1 if (mask_s >> i) & 1 else 1 for i in range(5))
            tr = (coords_ref[:, list(perm)] * np.array(signs)) % 7
            Ag = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
            Ag[tuple((-tr[:, i]) % 7 for i in range(5))] = 1.0
            conv = np.rint(np.real(np.fft.ifftn(np.fft.fftn(Ag) * B_fft))).astype(np.int32)
            mx = int(conv.max())
            if mx >= 360:
                idxs = np.argwhere(conv == mx)
                for sh_arr in idxs[:2]:
                    sh = tuple(int(x) for x in sh_arr)
                    if mx == 367:
                        full_367_list.append((perm, signs, sh))
                    # Score how much of full baseR5 union (697 pts) + C2_S3B fits in HE0!
                    def map_pts(arr):
                        ca = np.array([cal.id_to_v(v) for v in arr], dtype=np.int32)
                        ta = (ca[:, list(perm)] * np.array(signs) + np.array(sh)) % 7
                        ids = (ta * pow7).sum(axis=1)
                        return [id_to_local[int(v)] for v in ids if int(v) in id_to_local]
                    mapped_blocks = [(map_pts(a), map_pts(b)) for a, b in c2_blocks]
                    c2_card = sum(len(a) * len(b) for a, b in mapped_blocks)
                    if c2_card > full_c2_best:
                        full_c2_best = c2_card
                        best_c2_info = (mx, perm, signs, sh, [(len(a), len(b)) for a, b in mapped_blocks])
                        c2_pairs_best = [(x, y) for a, b in mapped_blocks for x in a for y in b]
    print(f"[FFT FULL 3,840 SYMMETRY SCAN of baseR5->HE0] elapsed={time.time()-t_fft:.2f}s | ref367 full embeddings={len(full_367_list)} | max C2_S3B overlap in HE0={full_c2_best}", flush=True)
    if best_c2_info:
        print(f"  Best C2_S3B embed info: ref_in_HE0={best_c2_info[0]}, perm={best_c2_info[1]}, signs={best_c2_info[2]}, shift={best_c2_info[3]}, blocks={best_c2_info[4]}", flush=True)
    return full_367_list, c2_pairs_best


def main():
    t0 = time.time()
    core_pts, meta = load_core_ids(HE0_JSON)
    print(f"Loaded {meta['name']}: V={len(core_pts)}, bar_chi_f={meta['bar_chi_f']}", flush=True)
    nbrs, id_to_local = build_adj_core(core_pts)
    avg_deg = sum(len(x) - 1 for x in nbrs) / len(core_pts)
    print(f"HE0 open avg degree={avg_deg:.2f}, closed max degree={max(len(x) for x in nbrs)}", flush=True)

    full_367_list, c2_pairs_best = check_c2_baseR5_overlap(core_pts, id_to_local)

    # Also build greedy maximalized coupled 10D seeds from:
    # Seed 0: c2_pairs_best (greedily filled to maximal inside HE0 x HE0!)
    # Seed 1..k: coupled 10-fiber C_7^2 lifts and asymmetric shifted 367 embeddings!
    def greedy_fill_10d(init_pairs, order_rng):
        n = len(core_pts)
        # Maintain row bitmasks using Python big ints or numpy uint64
        rows_y = [0] * n
        for x, y in init_pairs:
            rows_y[x] |= (1 << y)
        nbr_masks = [0] * n
        for i in range(n):
            m = 0
            for j in nbrs[i]:
                m |= (1 << j)
            nbr_masks[i] = m
        # Find all blocked masks per row x: conflict(x) = OR_{x' in nbrs[x]} rows_y[x'] -> actually nbr_masks on y!
        blocked_y_for_row = [0] * n
        for x in range(n):
            if rows_y[x]:
                bm = 0
                ym = rows_y[x]
                while ym:
                    lsb = ym & -ym
                    y = lsb.bit_length() - 1
                    bm |= nbr_masks[y]
                    ym ^= lsb
                for x2 in nbrs[x]:
                    blocked_y_for_row[x2] |= bm
        added = 0
        xs = np.arange(n)
        order_rng.shuffle(xs)
        for x in xs:
            free = ((1 << n) - 1) ^ blocked_y_for_row[x]
            while free:
                lsb = free & -free
                y = lsb.bit_length() - 1
                rows_y[x] |= (1 << y)
                ym = nbr_masks[y]
                for x2 in nbrs[x]:
                    blocked_y_for_row[x2] |= ym
                free &= ~ym
                added += 1
        out = []
        for x in range(n):
            ym = rows_y[x]
            while ym:
                lsb = ym & -ym
                out.append((x, lsb.bit_length() - 1))
                ym ^= lsb
        return out, added

    rng = np.random.default_rng(12345)
    seeds = []
    if c2_pairs_best:
        filled, add_n = greedy_fill_10d(c2_pairs_best, rng)
        verify_10d_in_core(filled, core_pts)
        print(f"Greedy-filled best C2_S3B overlap: {len(c2_pairs_best)} -> {len(filled)} (+{add_n} coupled pairs!)", flush=True)
        seeds.append(filled)

    # Also find ALL full 367-embeddings of base_X.txt (ref367), I0, and C367_B inside HE0!
    bx_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/base_X.txt"
    bx_ids = [int(s) for s in open(bx_path).read().split() if s.strip()]
    pow7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    coords_bx = np.array([cal.id_to_v(v) for v in bx_ids], dtype=np.int32)
    in_core = np.zeros(16807, dtype=bool)
    in_core[core_pts] = True

    embeds_367 = []
    # Check 7 exact shifts along axis 0 first, plus FFT hits if any
    for s0 in range(7):
        sh = np.array([s0, 0, 0, 0, 0], dtype=np.int32)
        ids = (((coords_bx + sh) % 7) * pow7).sum(axis=1)
        if in_core[ids].all():
            embeds_367.append([id_to_local[int(v)] for v in ids])
    for perm, signs, sh in full_367_list[:16]:
        coords_bh = np.array([cal.id_to_v(v) for v in sorted(set(int(x) for x in d["B"]) | set(int(x) for x in d["H"]))], dtype=np.int32)
        ta = (coords_bh[:, list(perm)] * np.array(signs) + np.array(sh)) % 7
        ids = (ta * pow7).sum(axis=1)
        embeds_367.append([id_to_local[int(v)] for v in ids])
    print(f"Found {len(embeds_367)} full 367-embeddings inside HE0!", flush=True)

    # Add asymmetric products (367^2 = 134,689) and non-product coupled splits!
    if embeds_367:
        for j in range(min(4, len(embeds_367))):
            pair_prod = [(x, y) for x in embeds_367[0] for y in embeds_367[j]]
            verify_10d_in_core(pair_prod, core_pts)
            seeds.append(pair_prod)

    for i in range(min(6, len(embeds_367))):
        for j in range(i + 1, min(6, len(embeds_367))):
            ei = embeds_367[i]
            ej = embeds_367[j]
            # Interleave rows cleanly by mod-2 or coordinate band + drop conflicting columns + greedy fill!
            nbr_set = [set(nb) for nb in nbrs]
            by_x = {}
            ok_init = []
            # Coupled construction: rows in ei[::2] take ei columns; rows in ej[1::2] take ej columns!
            raw = [(x, y) for idx_x, x in enumerate(ei) if idx_x % 3 != 0 for y in ei] + \
                  [(x, y) for idx_x, x in enumerate(ej) if idx_x % 3 == 0 for y in ej]
            for x, y in raw:
                conflict = False
                for x2 in nbrs[x]:
                    if x2 in by_x and (y in by_x[x2] or any(y2 in nbr_set[y] for y2 in by_x[x2])):
                        conflict = True
                        break
                if not conflict:
                    by_x.setdefault(x, set()).add(y)
                    ok_init.append((x, y))
            filled, add_n = greedy_fill_10d(ok_init, rng)
            verify_10d_in_core(filled, core_pts)
            print(f"Coupled interleaved split ({i},{j}): raw={len(ok_init)} -> filled={len(filled)} (+{add_n})", flush=True)
            seeds.append(filled)
            if len(seeds) >= 16:
                break
        if len(seeds) >= 16:
            break

    # Save binary adj + seeds for CUDA engine!
    out_dir = os.path.dirname(os.path.abspath(__file__))
    bin_path = os.path.join(out_dir, "he0_problem.bin")
    n = len(core_pts)
    words = (n + 63) // 64
    adj_bits = np.zeros((n, words), dtype=np.uint64)
    for i in range(n):
        for j in nbrs[i]:
            adj_bits[i, j >> 6] |= np.uint64(1 << (j & 63))
    with open(bin_path, "wb") as f:
        f.write(struct.pack("<iii", n, words, len(seeds)))
        for i in range(n):
            f.write(struct.pack("<i", len(nbrs[i])))
            if nbrs[i]:
                f.write(struct.pack(f"<{len(nbrs[i])}i", *nbrs[i]))
        f.write(adj_bits.tobytes())
        for s in seeds:
            f.write(struct.pack("<i", len(s)))
            flat = [v for pair in s for v in pair]
            if flat:
                f.write(struct.pack(f"<{len(flat)}i", *flat))
    print(f"Wrote {len(seeds)} verified non-product coupled seeds (max card={max(len(s) for s in seeds)}) to {bin_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
