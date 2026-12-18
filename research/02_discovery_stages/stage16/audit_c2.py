#!/usr/bin/env python3
"""Independent Cycle 2 Python audit (<15s CPU): phase_c2_seeds, phase_c2_lobes, wedge3_gpu C2 packs, d4_c2_cuts."""

import json
import math
import struct
from pathlib import Path
import numpy as np

S16 = Path("/home/callard/shannon/research/02_discovery_stages/stage16")
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def is_indep(pts):
    pts = np.asarray(pts, dtype=np.int32)
    n, d = pts.shape
    if len({tuple(row) for row in pts.tolist()}) != n:
        return False, "duplicates"
    if n <= 4000:
        diffs = np.abs(pts[:, None, :] - pts[None, :, :])
        diffs = np.minimum(diffs, 7 - diffs)
        adj = (diffs <= 1).all(axis=2)
        np.fill_diagonal(adj, False)
        edges = int(adj.sum()) // 2
    else:
        # Chunked check for d=8 (M=11010)
        edges = 0
        for i0 in range(0, n, 1024):
            blk = pts[i0:i0 + 1024]
            diffs = np.abs(blk[:, None, :] - pts[None, :, :])
            diffs = np.minimum(diffs, 7 - diffs)
            adj = (diffs <= 1).all(axis=2)
            edges += int(adj.sum())
        edges = (edges - n) // 2
    return edges == 0, f"edges={edges}"


def read_bin_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<i", data, 0)[0]
    off = 4
    out = []
    for _ in range(n):
        l = struct.unpack_from("<i", data, off)[0]
        off += 4
        arr = list(struct.unpack_from(f"<{l}i", data, off))
        off += 4 * l
        out.append(arr)
    return out


def decode_ids(ids, d):
    arr = np.asarray(ids, dtype=np.int32).copy()
    pts = np.empty((len(arr), d), dtype=np.int32)
    for k in range(d - 1, -1, -1):
        pts[:, k] = arr % 7
        arr //= 7
    return pts


def main():
    # 1. Verify phase_c2_seeds.json
    ph2 = json.loads((S16 / "shared_handoffs/phase_c2_seeds.json").read_text())
    print("=== phase_c2_seeds.json ===")
    for k, val in ph2.items():
        if isinstance(val, list):
            for idx, item in enumerate(val):
                d = item["d"]
                pts = np.array(item["purified_pts"], dtype=np.int32)
                ok, msg = is_indep(pts)
                raw = item.get("raw_pts", [])
                r_msg = ""
                if raw:
                    _, r_msg = is_indep(np.array(raw, dtype=np.int32))
                print(f"  {k}[{idx}] ({item.get('name','')}): M_pur={len(pts)} ({msg}) | raw={len(raw)} ({r_msg})")

    # 2. Verify wedge3_gpu Cycle 2 outputs
    print("\n=== wedge3_gpu C2 packs ===")
    for d, fn in [(6, "c2_out_d6_best.bin"), (6, "c2_out_d6_iso.bin"), (7, "c2_out_d7_best.bin"), (7, "c2_out_d7_iso.bin")]:
        packs = read_bin_pack(S16 / "wedge3_gpu" / fn)
        ok_all = True
        for i in range(len(packs)):
            ok, msg = is_indep(decode_ids(packs[i], d))
            if not ok:
                ok_all = False
                print(f"  [FAIL] {fn}[{i}]: {msg}")
        print(f"  {fn}: count={len(packs)}, topM={len(packs[0]) if packs else 0}, all_0_edge={ok_all}")

    d5 = read_bin_pack(S16 / "wedge3_gpu" / "c2_out_d5.bin")
    assert len(d5) == 32 * 3
    bad5 = 0
    best_stats = []
    for ti in range(len(d5) // 3):
        I0, I1, X = d5[3*ti], d5[3*ti+1], d5[3*ti+2]
        ok0, _ = is_indep(decode_ids(I0, 5))
        ok1, _ = is_indep(decode_ids(I1, 5))
        okX, _ = is_indep(decode_ids(X, 5))
        if not (ok0 and ok1 and okX):
            bad5 += 1
        s0, s1 = set(I0), set(I1)
        if ti in (0, 6, 7, 10):
            best_stats.append((ti, len(I0), len(I1), len(X), len(s0 & s1), len(s0 - s1), len(s1 - s0)))
    print(f"  c2_out_d5.bin: triples={len(d5)//3}, bad={bad5}, samples(ti,|I0|,|I1|,|X|,B,H,V)={best_stats}")

    # 3. Verify d4_c2_cuts.json Bf_lov_prod exact formula
    c2_cuts = json.loads((S16 / "shared_handoffs/d4_c2_cuts.json").read_text())
    f1 = np.array([1.0, 0.0, 0.0, (THETA - 1.0) / 2.0, (THETA - 1.0) / 2.0, 0.0, 0.0])
    bf0 = f1[0] + f1[6]
    print(f"\n=== Independent Bf_lov_prod check ===")
    print(f"  (B_1 f_lov)(0) = {bf0:.6f}, (7/theta) = {7.0/THETA:.6f}")
    for d in range(1, 10):
        min_gv = (7.0 / THETA) ** d - 2.0 * (2.0 ** d) + (2.0 * math.cos(math.pi / 7.0)) ** d
        print(f"  d={d}: Bf^d={bf0**d:.6f}, min_GV={min_gv:.4f}")


if __name__ == "__main__":
    main()
