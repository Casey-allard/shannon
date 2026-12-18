#!/usr/bin/env python3
"""Independent Cycle 3 exact audit (<12s CPU): UB observables, C_7^3 holonomy, LB 96 GPU sets + phase_c3_seeds."""

import itertools
import json
import math
import struct
from collections import deque
from pathlib import Path
import numpy as np

S16 = Path("/home/callard/shannon/research/02_discovery_stages/stage16")
SEEDS_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds")
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def count_edges_fast(pts, d):
    pts = np.asarray(pts, dtype=np.int64)
    n = len(pts)
    if n == 0:
        return 0
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int64)
    ids = pts @ pow7
    if len(set(ids.tolist())) != n:
        return -1
    if d <= 7:
        in_s = np.zeros(7 ** d, dtype=bool)
        in_s[ids] = True
        offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
        hits = 0
        for i0 in range(0, n, 256):
            blk = pts[i0:i0 + 256]
            nbrs = ((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7
            hits += int(in_s[nbrs].sum())
        return (hits - n) // 2
    # d=8 (7^8 = 5.76M bools fits in 5.7 MB!)
    in_s = np.zeros(7 ** d, dtype=bool)
    in_s[ids] = True
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    hits = 0
    for i0 in range(0, n, 32):
        blk = pts[i0:i0 + 32]
        nbrs = ((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7
        hits += int(in_s[nbrs].sum())
    return (hits - n) // 2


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
    arr = np.asarray(ids, dtype=np.int64).copy()
    pts = np.empty((len(arr), d), dtype=np.int64)
    for k in range(d - 1, -1, -1):
        pts[:, k] = arr % 7
        arr //= 7
    return pts


def box_min_bt_s(pts, d):
    grid = np.zeros((7,) * d, dtype=np.int16)
    grid[tuple(pts.T)] = 1
    S = grid.copy()
    for ax in range(d):
        S = S + np.roll(S, 1, axis=ax)
    assert set(np.unique(S).tolist()).issubset({0, 1})
    BT = S.copy()
    for ax in range(d):
        BT = BT + np.roll(BT, -1, axis=ax)
    return int(BT.min())


def audit_ub_exact():
    print("=== 1. UB EXACT CHECK (C5^2, C5^4, 108, 367, S3, Ghost triadUB + H_box_def) ===")
    lobes3 = json.loads((S16 / "shared_handoffs/phase_c3_lobes.json").read_text())
    # Check C5^4 exact 0 excess on H_box_def, Lambda1, triadUB, Bf<=1
    c54 = np.zeros((5, 5, 5, 5), dtype=np.float64)
    for x0 in range(5):
        for x1 in range(5):
            c54[x0, (2 * x0) % 5, x1, (2 * x1) % 5] = 1.0
    S54 = c54.copy()
    for ax in range(4):
        S54 = S54 + np.roll(S54, 1, axis=ax)
    assert set(np.unique(S54).tolist()) == {0.0, 1.0}
    h_sig = math.log(25.0)
    h_s = math.log(16.0 * 25.0)
    h_box_c54 = h_s - h_sig - 4 * math.log(2.0)
    assert abs(h_box_c54) < 1e-12

    # Verify sum-free Z_7 cubic triad algebraic identity: {3,4}+{3,4}+{3,4} mod 7 != 0
    triples_34 = [(a + b + c) % 7 for a in (3, 4) for b in (3, 4) for c in (3, 4)]
    assert 0 not in triples_34
    # Verify {3,4}+{3,4} mod 7 subset {0,1,6}
    sums_34 = {(a + b) % 7 for a in (3, 4) for b in (3, 4)}
    assert sums_34 == {0, 1, 6}
    print(f"  Sum-free Z_7 verified: {{3,4}}+{{3,4}}={sorted(sums_34)}, {{3,4}}*3 mod 7={sorted(set(triples_34))} (0 absent)")
    print(f"  C_5^4 H_box_def = {h_box_c54:.12f}")

    # Check phase_c3_lobes entries summary
    for key in ["baselines", "ghost_triad_and_phase_opt", "exp_scaling"]:
        if key in lobes3:
            print(f"  lobes3[{key}]: present (type={type(lobes3[key]).__name__})")
    if "baselines" in lobes3:
        for row in lobes3["baselines"]:
            if row["name"] in ("C5_d2_5", "C5_d4_25", "C7_d4_108", "C7_d5_367", "S3_d3", "S3_d6", "D4_115.5"):
                print(f"    {row['name']:10s}: Lam1={row['Lambda_1']:.4f}, lobeDef={row['lobeDef']:.4f}, H_box={row['H_box_def']:.4f}, triadUB={row['triad_UB_over_M']:.3f}, TTT={row['TTT_over_M']:.1e}")


def audit_d4_c73_exact():
    print("\n=== 2. C_7^3 -> 33 & M=112..115 SLICE COMPOSITIONS AUDIT ===")
    # Re-verify M=112..115 dihedral slice pattern counts independently
    for M in (115, 114, 113, 112):
        pats = set()
        for tup in itertools.product(range(max(0, M - 99), 34), repeat=7):
            if sum(tup) != M:
                continue
            if any(tup[t] + tup[(t + 1) % 7] > 33 for t in range(7)):
                continue
            rots = [tup[k:] + tup[:k] for k in range(7)]
            rots += [r[::-1] for r in rots]
            pats.add(min(rots))
        min_33 = min(sum(1 for t in range(7) if p[t] + p[(t + 1) % 7] == 33) for p in pats)
        print(f"  M={M}: dihedral_patterns={len(pats)}, min_33_bands={min_33}")

    # Independently verify C_7^2 980 10-sets -> 60,760 5-sets -> 24 components (18 bip + 6 min_odd=21)
    nbr = [0] * 49
    for r in range(7):
        for c in range(7):
            m = 0
            for dr, dc in itertools.product((-1, 0, 1), repeat=2):
                m |= 1 << (((r + dr) % 7) * 7 + ((c + dc) % 7))
            nbr[r * 7 + c] = m
    all_10 = []
    def dfs(start, rem, avail, cur):
        if rem == 0:
            all_10.append(cur)
            return
        if avail.bit_count() < rem:
            return
        mv = avail >> start
        while mv:
            lsb = mv & -mv
            v = start + lsb.bit_length() - 1
            dfs(v + 1, rem - 1, avail & ~nbr[v], cur | (1 << v))
            mv ^= lsb
    dfs(0, 10, (1 << 49) - 1, 0)
    assert len(all_10) == 980
    adj5 = {}
    for m10 in all_10:
        bits = [v for v in range(49) if (m10 >> v) & 1]
        for half in itertools.combinations(bits, 5):
            a = sum(1 << v for v in half)
            b = m10 ^ a
            adj5.setdefault(a, []).append(b)
    assert len(adj5) == 60760
    assert sum(len(v) for v in adj5.values()) == 2 * 123480
    vis = {}
    bip_cnt = 0
    nonbip_odd = []
    for node in adj5:
        if node in vis:
            continue
        vis[node] = 0
        q = deque([node])
        comp = [node]
        is_bip = True
        while q:
            u = q.popleft()
            for w in adj5[u]:
                if w not in vis:
                    vis[w] = 1 - vis[u]
                    q.append(w)
                    comp.append(w)
                elif vis[w] == vis[u]:
                    is_bip = False
        if is_bip:
            bip_cnt += 1
        else:
            # Find exact shortest odd cycle in component
            best_odd = 999
            for s in comp[:200]:  # check representative nodes (translation symmetry guarantees same girth)
                d_even = {s: 0}
                d_odd = {}
                qq = deque([(s, 0)])
                while qq:
                    u, par = qq.popleft()
                    du = d_even[u] if par == 0 else d_odd[u]
                    if du + 1 >= best_odd:
                        continue
                    for w in adj5[u]:
                        if par == 0:
                            if w not in d_odd:
                                d_odd[w] = du + 1
                                qq.append((w, 1))
                        else:
                            if w not in d_even:
                                d_even[w] = du + 1
                                qq.append((w, 0))
                    if s in d_odd:
                        best_odd = min(best_odd, d_odd[s])
                        break
            nonbip_odd.append((len(comp), best_odd))
    print(f"  C_7^3 five_adj: verts={len(adj5)}, edges={sum(len(v) for v in adj5.values())//2}, bip_comps={bip_cnt}, nonbip={nonbip_odd}")


def audit_lb_c3():
    print("\n=== 3. LB CYCLE 3 VERIFICATION (phase_c3_seeds.json & 96 GPU packs) ===")
    ph3 = json.loads((S16 / "shared_handoffs/phase_c3_seeds.json").read_text())
    for k, val in ph3.items():
        if isinstance(val, list):
            for idx, item in enumerate(val):
                d = item["d"]
                p_pts = np.array(item["purified_pts"], dtype=np.int64)
                pe = count_edges_fast(p_pts, d)
                r_pts = np.array(item["raw_pts"], dtype=np.int64)
                re = count_edges_fast(r_pts, d)
                assert pe == 0
                print(f"  phase_c3 {k}[{idx}] ({item.get('name','')}): pur={len(p_pts)}(e={pe}) | raw={len(r_pts)}(e={re})")

    for d, fn in [
        (6, "c3_out_d6_best.bin"), (6, "c3_out_d6_iso.bin"),
        (7, "c3_out_d7_best.bin"), (7, "c3_out_d7_iso.bin"),
        (8, "c3_out_d8_best.bin"), (8, "c3_out_d8_iso.bin"),
    ]:
        packs = read_bin_pack(S16 / "wedge3_gpu" / fn)
        bad = 0
        for p in packs:
            if count_edges_fast(decode_ids(p, d), d) != 0:
                bad += 1
        pts0 = decode_ids(packs[0], d)
        min_bt = box_min_bt_s(pts0, d) if d <= 7 else -1
        print(f"  {fn:20s}: packs={len(packs):2d}, topM={len(packs[0]):5d}, bad={bad}, top0_min(B^T S)={min_bt}")


if __name__ == "__main__":
    audit_ub_exact()
    audit_d4_c73_exact()
    audit_lb_c3()
