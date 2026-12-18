#!/usr/bin/env python3
"""
Round 3 Task 1C Driver: d=6 Soliton-Foam + O(1)-Tied Keller-Mackey Dislocation Strike (> 1,109?)
1. Audits exact Mind 4 Soliton-Foam metrics (|V|, v_edges/rand, slit_twins +-3e_j, keller_twins +-2e_j,
   3-occ 1D lines) on d=6 baselines: I_33 x I_33 (1,089) AND certified seed_d6_1109 (1,109)!
2. Generates 4 genuinely non-brick / dislocated seed families (32 seeds):
   - Family A: 2-coord-tied Keller-Mackey dislocated (33 x 33) shearing rigid product void walls
   - Family B: Mind 2 skew-cycle B_6 = 3 I_6 + T - T^{-1} (det=1,296) rounded/thinned to 1,110
   - Family C: Twisted-hyperplane-dislocated seed_d6_1109 & non-H705 isotropic d=6
   - Family D: Pure cold random starts at M=1,110 (handled inside GPU)
3. Runs bounded RTX 4090 bursts (target_M=1,110 and target_M=1,100) with 4-way Soliton-Foam ablation
   (control gamma=0 vs mild/med/strong Goldilocks Soliton-Foam)!
4. Verifies 0-edge + audits exact Soliton-Foam metrics of the best forged d=6 crystals!
"""
import itertools
import json
import math
import re
import struct
import subprocess
import time
from pathlib import Path
import numpy as np

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")
BIN = OUT / "r3_d6_soliton_gpu"
D6_1109 = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt")
SMALL_LEAN = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean")
C3_ISO = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c3_out_d6_iso.bin")

def parse_lean_trie(text, def_name):
    m = re.search(rf"def\s+{def_name}\s*:\s*Trie7\s+(\d+)\s*:=", text)
    rest = text[m.end():]
    end_m = re.search(r"\n(?:def |theorem |private |/--)", rest)
    body = rest[:end_m.start()] if end_m else rest
    tokens = re.findall(r"\.node|\.leaf|\.empty|\(|\)", body)
    pos = [0]
    def parse_expr():
        while pos[0] < len(tokens) and tokens[pos[0]] == '(':
            pos[0] += 1; res = parse_expr(); assert tokens[pos[0]] == ')'; pos[0] += 1; return res
        tok = tokens[pos[0]]; pos[0] += 1
        if tok == '.empty': return []
        if tok == '.leaf': return [()]
        if tok == '.node':
            pts = []
            for digit in range(7):
                for tup in parse_expr(): pts.append((digit,) + tup)
            return pts
        raise ValueError(tok)
    return parse_expr()

def encode_pts(pts, d=6):
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    return (np.asarray(pts, dtype=np.int32) % 7) @ pow7

def decode_ids(ids, d=6):
    arr = np.asarray(ids, dtype=np.int32).copy()
    pts = np.empty((len(arr), d), dtype=np.int32)
    for i in range(d - 1, -1, -1):
        pts[:, i] = arr % 7; arr //= 7
    return pts

def read_pack(path, signed=False):
    data = Path(path).read_bytes()
    fmt = "<i" if signed else "<I"
    n = struct.unpack_from(fmt, data, 0)[0]
    off = 4; out = []
    for _ in range(n):
        l = struct.unpack_from(fmt, data, off)[0]; off += 4
        out.append(list(struct.unpack_from(f"<{l}i", data, off))); off += 4 * l
    return out

def write_pack(path, sets_list):
    with open(path, "wb") as f:
        f.write(struct.pack("<I", len(sets_list)))
        for s in sets_list:
            f.write(struct.pack("<I", len(s)))
            f.write(struct.pack(f"<{len(s)}i", *s))

def audit_soliton_foam_d6(pts, name=""):
    """Exact Mind 4 Goldilocks Soliton-Foam audit on d=6 (117,649 boxes!)."""
    pts = np.asarray(pts, dtype=np.int32)
    M = len(pts)
    nv = 7 ** 6
    grid = np.zeros((7,) * 6, dtype=np.int8)
    grid[tuple(pts.T)] = 1
    assert int(grid.sum()) == M

    # 1. Exact void set V(S): z in Z_7^6 with (z + {0,1}^6) cap S == empty!
    # Fast via 6 consecutive 1D circular sums along axes 0..5!
    occ = grid.astype(np.int16)
    for ax in range(6):
        occ = occ + np.roll(occ, -1, axis=ax)
    void = (occ == 0)
    nV = int(void.sum())
    # Exact check: 0 conflicts => every point hits 64 boxes, so nV == 7^6 - 64*M!
    v_frac = nV / nv
    # Count adjacent void pairs along the 6 axes (edges of cubical void complex V(S))
    v_edges = 0
    for ax in range(6):
        v_edges += int(np.sum(void & np.roll(void, -1, axis=ax)))
    rand_edges = 6.0 * nv * (v_frac ** 2)
    v_ratio = v_edges / rand_edges if rand_edges > 0 else 0.0

    # 2. Slit twins (+-3 e_j) and Keller twins (+-2 e_j)
    slit_pairs = 0
    keller_pairs = 0
    for ax in range(6):
        slit_pairs += int(np.sum(grid & np.roll(grid, 3, axis=ax)))
        keller_pairs += int(np.sum(grid & np.roll(grid, 2, axis=ax)))
    # Note: roll by 3 counts each unordered +-3 pair once (since 3 != -3 mod 7, wait: x and x+3 -> grid[x]&grid[x-3], each unordered pair counted ONCE!)

    # 3. 3-occupied 1D lines across all 6 axes
    lines3 = 0
    for ax in range(6):
        lcnt = grid.sum(axis=ax)
        lines3 += int(np.sum(lcnt >= 3))

    # 4. Exact 0-edge check via 3^6 neighborhood sum
    nb_sum = grid.astype(np.int16)
    for ax in range(6):
        nb_sum = nb_sum + np.roll(nb_sum, 1, axis=ax) + np.roll(nb_sum, -1, axis=ax)
    edge_hits = int(np.sum(nb_sum[grid == 1])) - M
    assert edge_hits == 0, f"EDGE CONFLICT in {name}: {edge_hits}!"

    info = {
        "name": name, "M": M, "nV": nV, "v_frac": round(v_frac, 4),
        "v_edges": v_edges, "v_ratio": round(v_ratio, 4),
        "slit_twins": slit_pairs, "keller_per_pt": round(keller_pairs / max(1, M), 4),
        "lines_occ3": lines3, "edges": 0,
    }
    print(f"  [FOAM d=6 {name:22s}] M={M:4d} | |V|={nV:5d} ({100*v_frac:4.1f}%) | v/rand={v_ratio:.4f} | slit={slit_pairs:3d} | keller/pt={keller_pairs/max(1,M):.3f} | 3-lines={lines3:3d}", flush=True)
    return info

def build_skew_cycle_d6_seed(target_M=1110):
    """Mind 2's d=6 skew-cycle lattice B_6 = 3 I_6 + T - T^{-1} (det=1,296) rounded to Z_7^6!"""
    B = 3 * np.eye(6)
    for i in range(6):
        B[i, (i + 1) % 6] += 1.0
        B[i, (i - 1) % 6] -= 1.0
    det = int(round(abs(np.linalg.det(B))))
    BinvT = np.linalg.inv(B).T
    # Enumerate integer vectors u in [-2..2]^6, map x = round(7 * BinvT @ u) mod 7 -> deduplicate!
    # Actually 7 * B^{-T} Z^6 / 7 Z^6 has det=1296 points: solve B^T * frac = integer mod B^T!
    # Fast exact enumeration via integer lattice points inside fundamental parallelepiped using Smith/random sampling
    rng = np.random.default_rng(2626)
    pts_set = set()
    # Grid of integer combinations covering all 1296 cosets
    for _ in range(15000):
        u = rng.integers(-6, 7, size=6)
        xf = (7.0 * (BinvT @ u)) % 7.0
        xi = tuple(int(round(c)) % 7 for c in xf)
        pts_set.add(xi)
    pts = list(pts_set)
    rng.shuffle(pts)
    return encode_pts(pts[:target_M], 6).tolist()

def main():
    t0 = time.time()
    rng = np.random.default_rng(1836)
    lean_txt = SMALL_LEAN.read_text()
    w3 = np.array(parse_lean_trie(lean_txt, "c7Pow3Trie"), dtype=np.int32)
    assert len(w3) == 33

    # 1. Audit d=6 baselines first!
    print("=== 1. EXACT D=6 GOLDILOCKS SOLITON-FOAM BASELINE AUDIT ===", flush=True)
    prod_33x33 = np.array([list(p) + list(q) for p in w3 for q in w3], dtype=np.int32)
    a_prod = audit_soliton_foam_d6(prod_33x33, "I_33 x I_33 (1089)")

    pts_1109 = np.array([list(map(int, l.split())) for l in D6_1109.read_text().splitlines() if l.strip()], dtype=np.int32)
    a_1109 = audit_soliton_foam_d6(pts_1109, "seed_d6_1109 (1109)")

    iso_list = []
    a_iso = None
    if C3_ISO.exists():
        iso_packs = read_pack(C3_ISO, signed=True)
        if iso_packs:
            pts_iso = decode_ids(iso_packs[0], 6)
            a_iso = audit_soliton_foam_d6(pts_iso, f"c3_iso ({len(pts_iso)})")
            iso_list = iso_packs[:8]

    # 2. Build diverse O(1)-tied Keller-Mackey dislocated + skew-cycle + twisted seeds!
    seeds = []
    # Family A: 2-coord-tied Keller-Mackey dislocated (33 x 33) (12 variants)
    for k in range(12):
        p6 = prod_33x33.copy()
        perm = rng.permutation(6)
        p6 = p6[:, perm]
        # 2-coordinate-tied piecewise-modular dislocation breaking Theorem 3A's 1-coord lock!
        a1, a2 = int(rng.integers(1, 6)), int(rng.integers(1, 6))
        mask_half = ((a1 * p6[:, 3] + a2 * p6[:, 4]) % 7) >= 3
        sh = rng.integers(1, 6, size=2)
        p6[mask_half, 0] = (p6[mask_half, 0] + sh[0]) % 7
        p6[mask_half, 1] = (p6[mask_half, 1] + sh[1]) % 7
        seeds.append(encode_pts(p6, 6).tolist())

    # Family B: Mind 2 skew-cycle B_6 rounded lattice (8 variants)
    for k in range(8):
        seeds.append(build_skew_cycle_d6_seed(1110))

    # Family C: Twisted-hyperplane-dislocated 1,109 & isotropic c3_iso (16 variants)
    for k in range(10):
        tp = (pts_1109[:, rng.permutation(6)] * rng.choice([-1, 1], size=6) + rng.integers(0, 7, size=6)) % 7
        ax_i, ax_j = rng.choice(6, size=2, replace=False)
        a, b = int(rng.integers(1, 7)), int(rng.integers(1, 7))
        c0 = int(rng.integers(0, 7))
        band = {(c0 + t) % 7 for t in range(3)}
        keep = [int(v) not in band for v in ((a * tp[:, ax_i] + b * tp[:, ax_j]) % 7)]
        seeds.append(encode_pts(tp[keep], 6).tolist())
    for s_iso in iso_list[:6]:
        seeds.append(s_iso)

    spath = OUT / "r3_d6_seeds.bin"
    opath1 = OUT / "r3_d6_out_1110.bin"
    opath2 = OUT / "r3_d6_out_1096.bin"
    write_pack(spath, seeds)
    print(f"\nBuilt {len(seeds)} diverse d=6 dislocated/skew-cycle/twisted seeds!", flush=True)

    # 3. Run TWO bounded RTX 4090 Soliton-Foam Gibbs Forge strikes:
    #    Strike 1 (45s): Direct World-Record Assault at target_M = 1,110 (cap 1,116)!
    print("\n=== 2. RTX 4090 D=6 SOLITON-FOAM GIBBS FORGE: STRIKE 1 (target_M=1,110, 45s) ===", flush=True)
    subprocess.run([str(BIN), str(spath), str(opath1), "64", "45", "1110", "1116", "1.1", "0.06", "6101"], check=True)
    #    Strike 2 (35s): Non-Brick Phase Discovery at target_M = 1,095 climbing toward 1,112!
    print("\n=== 3. RTX 4090 D=6 SOLITON-FOAM GIBBS FORGE: STRIKE 2 (start_M=1,095 -> cap 1,112, 35s) ===", flush=True)
    subprocess.run([str(BIN), str(spath), str(opath2), "64", "35", "1095", "1112", "1.1", "0.06", "6102"], check=True)

    # 4. Audit top forged d=6 crystals!
    print("\n=== 4. SOLITON-FOAM AUDIT OF TOP FORGED D=6 CRYSTALS ===", flush=True)
    s1 = read_pack(opath1, signed=False)
    s2 = read_pack(opath2, signed=False)
    all_sols = sorted(s1 + s2, key=len, reverse=True)
    forged_audits = []
    for idx, ids in enumerate(all_sols[:4]):
        pts = decode_ids(ids, 6)
        forged_audits.append(audit_soliton_foam_d6(pts, f"forged_d6_#{idx} ({len(ids)})"))

    best_ids = all_sols[0] if all_sols else []
    # Save best forged witness if > 1109 (breakthrough!) or summary JSON
    res = {
        "baselines": {"prod_33x33": a_prod, "seed_d6_1109": a_1109, "c3_iso": a_iso},
        "best_forged_N": len(best_ids),
        "beats_1109": bool(len(best_ids) > 1109),
        "forged_audits": forged_audits,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    if len(best_ids) > 1109:
        res["breakthrough_ids"] = best_ids
    (OUT / "r3_task1c_d6_results.json").write_text(json.dumps(res, indent=2))
    for p in (spath, opath1, opath2): p.unlink(missing_ok=True)
    print(f"\n==> TASK 1C D=6 COMPLETE: best_forged_N = {len(best_ids)} (beats_1109={len(best_ids) > 1109}) in {time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
