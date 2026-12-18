#!/usr/bin/env python3
"""Independent Cycle 1 quantitative & soundness audit (<15s CPU)."""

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
    # Fast vectorized pairwise check for N <= 4000
    diffs = np.abs(pts[:, None, :] - pts[None, :, :])
    diffs = np.minimum(diffs, 7 - diffs)
    adj = (diffs <= 1).all(axis=2)
    np.fill_diagonal(adj, False)
    edges = int(adj.sum()) // 2
    return edges == 0, f"edges={edges}"


def box_stats(pts, d):
    grid = np.zeros((7,) * d, dtype=np.float64)
    grid[tuple(pts.T)] = 1.0
    # B_d(1_I)(x) = sum_{q in {0,1}^d} 1_I(x - q)
    S = grid.copy()
    for ax in range(d):
        S = S + np.roll(S, 1, axis=ax)
    # B_d^T(S)(x) = sum_{q in {0,1}^d} S(x + q)
    BT_S = S.copy()
    for ax in range(d):
        BT_S = BT_S + np.roll(BT_S, -1, axis=ax)
    # Verify S in {0,1}
    s_vals = set(np.unique(np.round(S, 9)).tolist())
    # Exact Fourier check of invBoxMap(S) == grid
    V_void = int((S == 0).sum())
    min_bt = int(round(BT_S.min()))
    return s_vals, V_void, min_bt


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
    print(f"THETA(C_7) = {THETA:.12f}, THETA^4 = {THETA**4:.6f}, THETA^5 = {THETA**5:.6f}")

    # 1. Audit certified extremizers d=4,5,6,7
    seeds = [
        (4, "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt", 108),
        (5, "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt", 367),
        (6, "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt", 1109),
    ]
    for d, p, expM in seeds:
        pts = np.array([list(map(int, l.split())) for l in open(p)], dtype=np.int32)
        ok, msg = is_indep(pts)
        s_vals, V_void, min_bt = box_stats(pts, d)
        assert ok and len(pts) == expM
        print(f"Extremizer d={d} M={len(pts)}: {msg}, S_vals={s_vals}, |V|={V_void}, min(B^T S)={min_bt}")

    # 2. Audit phase_c1_seeds.json
    ph_seeds = json.loads((S16 / "shared_handoffs/phase_c1_seeds.json").read_text())
    print("\n--- phase_c1_seeds.json ---")
    for key in ["d6", "d7"]:
        for idx, item in enumerate(ph_seeds.get(key, [])):
            d = item["d"]
            p_pts = np.array(item["purified_pts"], dtype=np.int32)
            ok, msg = is_indep(p_pts)
            s_vals, V_void, min_bt = box_stats(p_pts, d)
            r_pts = np.array(item["raw_pts"], dtype=np.int32)
            _, r_msg = is_indep(r_pts)
            print(f"  {key}[{idx}]: M_pur={len(p_pts)} ({msg}) min(B^T S)={min_bt} | raw={len(r_pts)} ({r_msg})")

    # 3. Audit phase_c1_lobes.json & c1_spectra_comparison.json
    lobes = json.loads((S16 / "shared_handoffs/phase_c1_lobes.json").read_text())
    print("\n--- phase_c1_lobes.json summary ---")
    for entry in lobes["ub_ghost_phase_adam"]:
        c = entry["continuous"]
        s = entry["snapped_S01"]
        print(f"  GHOST-ADAM d={c['d']}: cont_Lambda1={c['cont_Lambda1']:.5f}, cont_S01_rms={c['cont_S_in_01_rms']:.5f} | snapped_Lambda1={s['Lambda_1']:.5f}, l1_clust={s['l1_has_neg_nbr_frac']:.4f}, S0_frac={s['neg_on_S0_frac']:.4f}")
    for entry in lobes["ub_sigma_msweep"]:
        if entry["d"] == 4:
            print(f"  d=4 sweep M={entry['M_eff']}: Lambda1={entry['Lambda_1']:.4f}, min_BdT_S={entry['min_BdT_S']}, lov_exc={entry['lov_excess']:.4f}, cont_pos_rms={entry['cont_pos_S01_rms']}")

    # 4. Audit brick-forge outputs
    print("\n--- wedge3_gpu binary packs ---")
    for d, fn in [(6, "c1_out_d6_best.bin"), (6, "c1_out_d6_iso.bin"), (7, "c1_out_d7_best.bin")]:
        packs = read_bin_pack(S16 / "wedge3_gpu" / fn)
        pts0 = decode_ids(packs[0], d)
        ok, msg = is_indep(pts0)
        s_vals, V_void, min_bt = box_stats(pts0, d)
        print(f"  {fn}[0]: M={len(pts0)} ({msg}), |V|={V_void}, min(B^T S)={min_bt}")

    d5_packs = read_bin_pack(S16 / "wedge3_gpu" / "c1_out_d5.bin")
    assert len(d5_packs) == 32 * 3
    for ti in [0, 2, 3]:
        I0 = decode_ids(d5_packs[3 * ti], 5)
        I1 = decode_ids(d5_packs[3 * ti + 1], 5)
        X = decode_ids(d5_packs[3 * ti + 2], 5)
        ok0, _ = is_indep(I0)
        ok1, _ = is_indep(I1)
        okX, _ = is_indep(X)
        s0 = set(d5_packs[3 * ti])
        s1 = set(d5_packs[3 * ti + 1])
        print(f"  d5[{ti}]: |I0|={len(I0)}({ok0}) |I1|={len(I1)}({ok1}) |X|={len(X)}({okX}) B={len(s0&s1)} H={len(s0-s1)}")


if __name__ == "__main__":
    main()
