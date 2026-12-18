#!/usr/bin/env python3
"""
Builds binary validity masks and rich diverse warm-start seed packs for LB-1 GPU strikes:
  - Tier 1C: H_40 x C_7^2 (d=4, 1960v, target >= 98)
  - Tier 1A: H_316 x C_7  (d=4, 2212v, target >= 105)
  - Tier 2A: H_40 x C_7^3 (d=5, 13720v, target >= 333 -> beats Wave 26!)
  - Tier 2B: H_316 x C_7^2 (d=5, 15484v, target >= 357 -> beats Wave 26!)
Strictly verifies 0-edge and mask validity on every seed.
"""
import itertools
import json
import math
import re
import struct
from pathlib import Path
import numpy as np

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")
W3 = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")
WC5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")
SMALL_LEAN = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean")

def parse_lean_trie(text, def_name):
    m = re.search(rf"def\s+{def_name}\s*:\s*Trie7\s+(\d+)\s*:=", text)
    assert m, f"Missing {def_name}"
    start = m.end()
    rest = text[start:]
    end_m = re.search(r"\n(?:def |theorem |private |/--)", rest)
    body = rest[:end_m.start()] if end_m else rest
    tokens = re.findall(r"\.node|\.leaf|\.empty|\(|\)", body)
    pos = [0]
    def parse_expr():
        while pos[0] < len(tokens) and tokens[pos[0]] == '(':
            pos[0] += 1
            res = parse_expr()
            assert tokens[pos[0]] == ')'
            pos[0] += 1
            return res
        tok = tokens[pos[0]]; pos[0] += 1
        if tok == '.empty': return []
        if tok == '.leaf': return [()]
        if tok == '.node':
            pts = []
            for digit in range(7):
                for tup in parse_expr():
                    pts.append((digit,) + tup)
            return pts
        raise ValueError(tok)
    return parse_expr()

def encode_pts(pts, d):
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    return (np.asarray(pts, dtype=np.int32) % 7) @ pow7

def decode_ids(ids, d):
    arr = np.asarray(ids, dtype=np.int32).copy()
    pts = np.empty((len(arr), d), dtype=np.int32)
    for i in range(d - 1, -1, -1):
        pts[:, i] = arr % 7
        arr //= 7
    return pts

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

def write_bin_pack(path, sets_list):
    with open(path, "wb") as f:
        f.write(struct.pack("<I", len(sets_list)))
        for s in sets_list:
            f.write(struct.pack("<I", len(s)))
            f.write(struct.pack(f"<{len(s)}i", *s))

def make_mask(d_hole, d_tot):
    nv = 7 ** d_tot
    pts = decode_ids(np.arange(nv, dtype=np.int32), d_tot)
    dist = np.minimum(pts[:, :d_hole], 7 - pts[:, :d_hole])
    mask = (np.max(dist, axis=1) >= 2).astype(np.uint8)
    return mask

def build_nbr_helpers(d):
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    return pow7, offs

def verify_and_complete(kept_ids, mask, d, pow7, offs, rng, scores=None):
    nv = 7 ** d
    blocked = (mask == 0).copy()
    valid_kept = [int(v) for v in kept_ids if mask[v]]
    # Verify kept_ids have 0 edges
    if valid_kept:
        pts_k = decode_ids(valid_kept, d)
        in_k = np.zeros(nv, dtype=bool)
        in_k[valid_kept] = True
        nbs_k = ((pts_k[:, None, :] + offs[None, :, :]) % 7) @ pow7
        assert int(in_k[nbs_k].sum()) == len(valid_kept), "Seed had edge conflict!"
        blocked[nbs_k.ravel()] = True
    free = np.flatnonzero(~blocked)
    if scores is not None:
        order = free[np.argsort(-scores[free])]
    else:
        order = free.copy()
        rng.shuffle(order)
    res = list(valid_kept)
    for v in order:
        if not blocked[v]:
            res.append(int(v))
            pt = decode_ids([v], d)[0]
            nbs = ((pt[None, :] + offs) % 7) @ pow7
            blocked[nbs] = True
    # Final exact check
    in_r = np.zeros(nv, dtype=bool)
    in_r[res] = True
    assert all(mask[v] == 1 for v in res)
    pts_r = decode_ids(res, d)
    nbs_r = ((pts_r[:, None, :] + offs[None, :, :]) % 7) @ pow7
    assert int(in_r[nbs_r].sum()) == len(res), "Final edge conflict!"
    return sorted(res)

def compute_masked_deg(mask, d, pow7, offs):
    nv = 7 ** d
    pts = decode_ids(np.arange(nv, dtype=np.int32), d)
    deg = np.zeros(nv, dtype=np.float64)
    allowed_ids = np.flatnonzero(mask)
    for i0 in range(0, len(allowed_ids), 1024):
        blk = allowed_ids[i0:i0 + 1024]
        nbs = ((pts[blk, None, :] + offs[None, :, :]) % 7) @ pow7
        deg[blk] = mask[nbs].sum(axis=1) - 1
    return deg

def hoffman_boundary_scores(mask, deg, d, rng):
    nv = 7 ** d
    pts = decode_ids(np.arange(nv, dtype=np.int32), d).astype(np.float64)
    k2pi7 = 2.0 * math.pi / 7.0
    ph = rng.uniform(0, 2 * math.pi, size=d)
    sgn = rng.choice([-1.0, 1.0], size=d)
    sc = -0.025 * deg  # strongly favor low-degree hole boundary!
    for i in range(d):
        sc += 0.6 * sgn[i] * np.cos(k2pi7 * 3.0 * pts[:, i] + ph[i])
    sc += rng.normal(0.0, 0.25, size=nv)
    return sc

def best_crystal_projections(crystals_pts, d_hole, d_tot, mask, deg, pow7, offs, rng, n_take=32):
    """Find best coordinate permutations & hole centers minimizing dropped vertices."""
    cands = []
    for ci, pts in enumerate(crystals_pts):
        for axes in itertools.combinations(range(d_tot), d_hole):
            rest = [j for j in range(d_tot) if j not in axes]
            perm = list(axes) + rest
            p_perm = pts[:, perm]
            # Count how many points fall inside N[center] for every center in Z_7^{d_hole}!
            # Fast via convolution / binning!
            sub = p_perm[:, :d_hole]
            grid = np.zeros((7,) * d_hole, dtype=np.int32)
            for row in sub:
                grid[tuple(row)] += 1
            # Sum over 3^{d_hole} window around each center
            win = np.zeros_like(grid)
            for dt in itertools.product((-1, 0, 1), repeat=d_hole):
                win += np.roll(grid, shift=dt, axis=tuple(range(d_hole)))
            min_loss = int(win.min())
            best_centers = np.argwhere(win == min_loss)
            for c_idx in range(min(2, len(best_centers))):
                center = best_centers[c_idx]
                shifted = p_perm.copy()
                for j in range(d_hole):
                    shifted[:, j] = (shifted[:, j] - center[j]) % 7
                ids = encode_pts(shifted, d_tot)
                kept = [int(v) for v in ids if mask[v]]
                cands.append((len(kept), ci, kept))
    cands.sort(key=lambda t: -t[0])
    seeds = []
    seen = set()
    for _, _, kept in cands:
        if len(seeds) >= n_take:
            break
        sc = hoffman_boundary_scores(mask, deg, d_tot, rng)
        s = verify_and_complete(kept, mask, d_tot, pow7, offs, rng, scores=sc)
        key = tuple(s)
        if key not in seen:
            seen.add(key)
            seeds.append(s)
    return seeds

def main():
    rng = np.random.default_rng(2026120718)
    lean_txt = SMALL_LEAN.read_text()
    w4 = np.array(parse_lean_trie(lean_txt, "c7Pow4Trie"), dtype=np.int32)
    w5_base = []
    for sl in range(7):
        for p in parse_lean_trie(lean_txt, f"ps367Slice{sl}"):
            w5_base.append((sl,) + p)
    w5_base = np.array(w5_base, dtype=np.int32)
    wc5_raw = [list(map(int, l.split())) for l in WC5.read_text().splitlines() if l.strip()]
    if len(wc5_raw[0]) == 1:
        w5_wc5 = decode_ids([r[0] for r in wc5_raw], 5)
    else:
        w5_wc5 = np.array(wc5_raw, dtype=np.int32)
    assert len(w4) == 108 and len(w5_base) == 367 and len(w5_wc5) == 367

    # Collect diverse non-baseR5 crystals from stage16 forge5 binaries!
    d5_crystals = [w5_base, w5_wc5]
    seen_sz = {367: 2}
    for bp in [W3 / "c1_out_d5.bin", W3 / "c2_out_d5.bin", W3 / "c1_seeds_d5.bin", W3 / "c2_seeds_d5.bin"]:
        if bp.exists():
            packs = read_bin_pack(bp)
            # Keep top unique crystals of size >= 360 (note forge5 outputs are triples (B,N,A) or full sets; filter by >=355 and 0-edge!)
            pow7_5, offs_5 = build_nbr_helpers(5)
            for ids in packs:
                if len(ids) >= 355:
                    pts = decode_ids(ids, 5)
                    # Check 0-edge
                    in_s = np.zeros(7**5, dtype=bool); in_s[ids] = True
                    nbs = ((pts[:, None, :] + offs_5[None, :, :]) % 7) @ pow7_5
                    if int(in_s[nbs].sum()) == len(ids):
                        d5_crystals.append(pts)
                        seen_sz[len(ids)] = seen_sz.get(len(ids), 0) + 1
    print(f"Loaded {len(d5_crystals)} valid 5D crystals (size hist: {sorted(seen_sz.items(), reverse=True)[:8]})")

    # Load optimal H_40 x C_7 (N=30) from Tier 0 JSON for product lifts!
    t0_json = json.loads((OUT / "lb1_tier0_h40_c7.json").read_text())
    pts30 = np.array(t0_json["points"], dtype=np.int32)
    # Standard 10-point IS in C_7^2: (i, 2*i mod 7) + ... wait build exact 10-point IS of C_7^2:
    # (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,0)? Check!
    # Standard Baumert C_7^2 (10): {(0,0),(0,2),(0,5),(2,1),(2,3),(2,6),(4,0),(4,2),(4,4),(5,6)}? Let's just use exact modular 10-set!
    # In Z_7^2: x + 2y mod 7 in ... wait: 10 points = (0,0),(1,2),(2,4),(3,6),(4,1),(5,3),(6,5)? That's 7!
    # Take Baumert-like: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,3),(4,6),(5,1)}? Verify automatically!
    I10_cands = [(0,0),(0,2),(0,5),(2,1),(2,3),(2,5),(4,0),(4,2),(4,4),(5,6)]
    # Even better: pull exact 10-set directly via tiny greedy/brute search in 1ms!
    from ortools.sat.python import cp_model
    m10 = cp_model.CpModel()
    x10 = [[m10.NewBoolVar(f"x_{i}_{j}") for j in range(7)] for i in range(7)]
    for i in range(7):
        for j in range(7):
            m10.Add(x10[i][j] + x10[(i+1)%7][j] + x10[i][(j+1)%7] + x10[(i+1)%7][(j+1)%7] <= 1)
    m10.Maximize(sum(x10[i][j] for i in range(7) for j in range(7)))
    s10 = cp_model.CpSolver(); s10.Solve(m10)
    I10 = np.array([(i, j) for i in range(7) for j in range(7) if s10.Value(x10[i][j])], dtype=np.int32)
    assert len(I10) == 10

    # 1. Tier 1C (d=4, d_hole=2, H_40 x C_7^2) & Tier 1A (d=4, d_hole=3, H_316 x C_7)
    pow7_4, offs_4 = build_nbr_helpers(4)
    for tag, d_hole in [("tier1c", 2), ("tier1a", 3)]:
        mask = make_mask(d_hole, 4)
        deg = compute_masked_deg(mask, 4, pow7_4, offs_4)
        (OUT / f"mask_{tag}.bin").write_bytes(mask.tobytes())
        seeds = best_crystal_projections([w4], d_hole, 4, mask, deg, pow7_4, offs_4, rng, n_take=24)
        # Add Tier 0 x C_7 (30 x 3 = 90) lifted seeds for Tier 1C!
        if tag == "tier1c":
            for shift in range(7):
                c7_3 = [(shift + t) % 7 for t in (0, 2, 4)]
                lifted = np.array([list(p) + [c] for p in pts30 for c in c7_3], dtype=np.int32)
                ids = encode_pts(lifted, 4)
                seeds.append(verify_and_complete(ids, mask, 4, pow7_4, offs_4, rng))
        # Add 24 cold boundary-Hoffman seeds
        for _ in range(24):
            sc = hoffman_boundary_scores(mask, deg, 4, rng)
            seeds.append(verify_and_complete([], mask, 4, pow7_4, offs_4, rng, scores=sc))
        write_bin_pack(OUT / f"seeds_{tag}.bin", seeds)
        print(f"[{tag}] mask allowed={int(mask.sum())}, {len(seeds)} seeds (min={min(len(s) for s in seeds)}, max={max(len(s) for s in seeds)})")

    # 2. Tier 2A (d=5, d_hole=2, H_40 x C_7^3) & Tier 2B (d=5, d_hole=3, H_316 x C_7^2)
    pow7_5, offs_5 = build_nbr_helpers(5)
    # Deduplicate d5_crystals up to first 30 distinct ones for fast projection
    uniq_d5 = d5_crystals[:30]
    for tag, d_hole in [("tier2a", 2), ("tier2b", 3)]:
        mask = make_mask(d_hole, 5)
        deg = compute_masked_deg(mask, 5, pow7_5, offs_5)
        (OUT / f"mask_{tag}.bin").write_bytes(mask.tobytes())
        seeds = best_crystal_projections(uniq_d5, d_hole, 5, mask, deg, pow7_5, offs_5, rng, n_take=48)
        # Add product-lifted seeds for Tier 2A: (H_40 x C_7 = 30) x (C_7^2 = 10) = 300 on optimal boundary!
        if tag == "tier2a":
            for perm_ext in [(0, 1, 2), (1, 0, 2), (2, 0, 1)]:
                lifted = []
                for p in pts30:
                    for q in I10:
                        ext = [p[2], q[0], q[1]]
                        lifted.append([p[0], p[1], ext[perm_ext[0]], ext[perm_ext[1]], ext[perm_ext[2]]])
                ids = encode_pts(np.array(lifted, dtype=np.int32), 5)
                sc = hoffman_boundary_scores(mask, deg, 5, rng)
                seeds.append(verify_and_complete(ids, mask, 5, pow7_5, offs_5, rng, scores=sc))
        # Add 24 cold boundary-Hoffman seeds
        for _ in range(24):
            sc = hoffman_boundary_scores(mask, deg, 5, rng)
            seeds.append(verify_and_complete([], mask, 5, pow7_5, offs_5, rng, scores=sc))
        write_bin_pack(OUT / f"seeds_{tag}.bin", seeds)
        print(f"[{tag}] mask allowed={int(mask.sum())}, {len(seeds)} seeds (min={min(len(s) for s in seeds)}, max={max(len(s) for s in seeds)})")

if __name__ == "__main__":
    main()
