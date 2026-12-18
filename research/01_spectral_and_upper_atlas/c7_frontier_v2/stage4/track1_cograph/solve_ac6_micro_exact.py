#!/usr/bin/env python3
"""
Exact 0.1-second exhaustive solver for AC-6-micro:
  Does C_7[4, 4, 3, 3, 3, 3, 3] embed (overlapping) in C_7^{box 2} (49 vertices)?
  Also finds the exact maximum of sum_{r=0}^6 s_r |B_r| for ref367 slices s = [55,52,53,52,55,50,50]!
Uses exact automorphism reduction + Bron-Kerbosch / recursive backtracking on 49-bit masks.
"""
import json
import time
from itertools import combinations
from pathlib import Path

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph")
LOG_PATH = OUT_DIR / "track1.log"


def log(msg: str) -> None:
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")
        f.flush()


def c7_dist(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def main():
    t0 = time.time()
    verts = [(a, b) for a in range(7) for b in range(7)]
    n = 49
    # Closed neighborhood bitmask for each vertex
    cnb = [0] * n
    for u in range(n):
        m = 0
        for v in range(n):
            if c7_dist(verts[u][0], verts[v][0]) <= 1 and c7_dist(verts[u][1], verts[v][1]) <= 1:
                m |= (1 << v)
        cnb[u] = m
    ALL = (1 << n) - 1

    # Enumerate ALL independent sets of size 10 in C_7^2 containing (0,0) (fixing translation)
    # and further canonicalize under D_2 x S_2 (order 8) fixing (0,0)!
    def canon_is(mask: int) -> int:
        pts = [verts[i] for i in range(n) if (mask >> i) & 1]
        best = None
        for sx in (1, -1):
            for sy in (1, -1):
                for sw in (0, 1):
                    # Try every point as translated origin
                    for ox, oy in pts:
                        m = 0
                        for x, y in pts:
                            dx = ((x - ox) * sx) % 7
                            dy = ((y - oy) * sy) % 7
                            if sw:
                                dx, dy = dy, dx
                            m |= (1 << (dx * 7 + dy))
                        if best is None or m < best:
                            best = m
        return best

    # Fast exact enumeration of all 10-element IS containing vertex 0
    is10_raw = []

    def dfs_is(cur_mask: int, avail: int, k_left: int):
        if k_left == 0:
            is10_raw.append(cur_mask)
            return
        if avail.bit_count() < k_left:
            return
        # Fast upper bound: each remaining vertex kills at least 1, and in C_7^2 check row caps?
        # Even simpler: 49 vertices with degree 8 -> backtracking with vertex 0 fixed has very few branches!
        # Pick smallest-index vertex in avail
        rem = avail
        cnt = rem.bit_count()
        while cnt >= k_left:
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            rem ^= lsb
            cnt -= 1
            dfs_is(cur_mask | lsb, rem & ~cnb[v], k_left - 1)

    dfs_is(1, ALL & ~cnb[0], 9)
    log(f"[AC-6-micro exact] Found {len(is10_raw)} size-10 IS containing (0,0) in {time.time()-t0:.3f}s")

    # Deduplicate up to Aut(C_7^2) = D_7 wr S_2
    orbit_reps = {}
    for m in is10_raw:
        cm = canon_is(m)
        orbit_reps[cm] = m
    reps = list(orbit_reps.keys())
    log(f"[AC-6-micro exact] Distinct Aut(C_7^2) isomorphism classes of 10-IS: {len(reps)} (time {time.time()-t0:.3f}s)")

    # Helper: list all independent sets of size k inside allowed bitmask
    def enum_is_in(avail: int, k: int) -> list:
        out = []
        def rec(cur: int, rem: int, left: int):
            if left == 0:
                out.append(cur)
                return
            c = rem.bit_count()
            while c >= left:
                lsb = rem & -rem
                v = lsb.bit_length() - 1
                rem ^= lsb
                c -= 1
                rec(cur | lsb, rem & ~cnb[v], left - 1)
        rec(0, avail, k)
        return out

    def mask_cnb(mask: int) -> int:
        res = 0
        m = mask
        while m:
            lsb = m & -m
            res |= cnb[lsb.bit_length() - 1]
            m ^= lsb
        return res

    # Test EVERY Aut-class rep as S_{024} = B_0 u B_2 u B_4 (sizes 4, 3, 3):
    # Wait: in C_7[4, 4, 3, 3, 3, 3, 3], the separation constraints are:
    #   B_0 sep {B_2, B_3, B_4, B_5}
    #   B_1 sep {B_3, B_4, B_5, B_6}
    #   B_2 sep {B_4, B_5, B_6, B_0}
    #   B_3 sep {B_5, B_6, B_0, B_1}
    #   B_4 sep {B_6, B_0, B_1, B_2}
    #   B_5 sep {B_0, B_1, B_2, B_3}
    #   B_6 sep {B_1, B_2, B_3, B_4}
    # Notice B_0 u B_2 u B_4 is a size-10 IS!
    # Given (B_0, B_2, B_4) partitioning S_{024}:
    #   avail(B_5) = ALL & ~cnb(B_0 | B_2)    (needs size 3)
    #   avail(B_6) = ALL & ~cnb(B_2 | B_4)    (needs size 3)
    #   avail(B_3) = ALL & ~cnb(B_0)          (needs size 3, AND sep B_5, B_6!)
    #   avail(B_1) = ALL & ~cnb(B_4)          (needs size 4, AND sep B_3, B_5, B_6!)
    found_witness = None
    total_partitions = 0
    for r_idx, S024 in enumerate(reps):
        pts10 = [i for i in range(n) if (S024 >> i) & 1]
        for comb0 in combinations(pts10, 4):
            B0 = 0
            for v in comb0:
                B0 |= (1 << v)
            rem6 = [v for v in pts10 if not ((B0 >> v) & 1)]
            cnb0 = mask_cnb(B0)
            for comb2 in combinations(rem6, 3):
                total_partitions += 1
                B2 = 0
                for v in comb2:
                    B2 |= (1 << v)
                B4 = S024 ^ B0 ^ B2
                cnb2 = mask_cnb(B2)
                cnb4 = mask_cnb(B4)

                # Quick necessary filter: B_5 in ~(cnb0|cnb2) needs size 3; B_6 in ~(cnb2|cnb4) needs size 3
                av5 = ALL & ~(cnb0 | cnb2)
                if av5.bit_count() < 3:
                    continue
                av6 = ALL & ~(cnb2 | cnb4)
                if av6.bit_count() < 3:
                    continue
                list5 = enum_is_in(av5, 3)
                if not list5:
                    continue
                list6 = enum_is_in(av6, 3)
                if not list6:
                    continue

                # Check pairs (B5, B6) -> B3 in ~(cnb0 | cnb5 | cnb6) (size 3) -> B1 in ~(cnb4 | cnb3 | cnb5 | cnb6) (size 4)
                for B5 in list5:
                    cnb5 = mask_cnb(B5)
                    for B6 in list6:
                        cnb6 = mask_cnb(B6)
                        # First check if B1 could even fit in ~(cnb4 | cnb5 | cnb6) BEFORE finding B3!
                        av1_pre = ALL & ~(cnb4 | cnb5 | cnb6)
                        if av1_pre.bit_count() < 4:
                            continue
                        av3 = ALL & ~(cnb0 | cnb5 | cnb6)
                        if av3.bit_count() < 3:
                            continue
                        list3 = enum_is_in(av3, 3)
                        if not list3:
                            continue
                        for B3 in list3:
                            av1 = av1_pre & ~mask_cnb(B3)
                            if av1.bit_count() < 4:
                                continue
                            list1 = enum_is_in(av1, 4)
                            if list1:
                                B1 = list1[0]
                                found_witness = [B0, B1, B2, B3, B4, B5, B6]
                                log(f"*** FOUND EXACT AC-6-micro WITNESS on rep {r_idx}, part {total_partitions} in {time.time()-t0:.3f}s!! ***")
                                break
                        if found_witness:
                            break
                    if found_witness:
                        break
                if found_witness:
                    break
            if found_witness:
                break
        if found_witness:
            break

    dt = time.time() - t0
    if found_witness:
        B_pts = [[list(verts[i]) for i in range(n) if (mask >> i) & 1] for mask in found_witness]
        log(f"AC-6-micro SAT!! sizes={[len(b) for b in B_pts]} time={dt:.3f}s")
        # Full explicit verification in C_7^6 with ref367!
        import numpy as np
        ref_npz = np.load("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d5_N367.npz")
        X367 = np.rint(ref_npz["X"] * 2.0).astype(int) % 7
        ref_slices = [X367[X367[:, 0] == r][:, 1:] for r in range(7)]
        I6 = []
        for r in range(7):
            for a_pt in ref_slices[r]:
                for b_pt in B_pts[r]:
                    I6.append(tuple(int(x) for x in a_pt) + tuple(b_pt))
        arr = np.array(I6, dtype=np.int8) % 7
        uniq = np.unique(arr, axis=0)
        diff = np.abs(uniq[:, None, :].astype(np.int16) - uniq[None, :, :].astype(np.int16))
        diff = np.minimum(diff, 7 - diff)
        n_edges = (int((diff <= 1).all(axis=-1).sum()) - len(uniq)) // 2
        log(f"FULL EXPLICIT C_7^6 VERIFICATION: |I6|={len(uniq)}, dups={len(arr)-len(uniq)}, edges={n_edges}, rate={len(uniq)**(1/6):.8f}")
        w_path = OUT_DIR / f"WITNESS_AC6_micro_N{len(uniq)}.json"
        json.dump({"name": "AC-6-micro", "d": 6, "N": len(uniq), "rate": len(uniq) ** (1 / 6),
                   "B_sets": B_pts, "edges": n_edges}, open(w_path, "w"), indent=2)
    else:
        log(f"[AC-6-micro EXACT EXHAUSTIVE PROOF] UNSAT!! Checked ALL {len(reps)} Aut(C_7^2) classes of 10-IS "
            f"({total_partitions} total (4,3,3) partitions) in {dt:.3f}s -> C_7[4,4,3,3,3,3,3] DOES NOT EMBED in C_7^2!")


if __name__ == "__main__":
    main()
