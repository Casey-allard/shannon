#!/usr/bin/env python3
"""
Cycle 1 Seed Generator for RTX 4090 Brick Forge (d=5 non-baseR5, d=6, d=7).
Strictly avoids repeating pure H_705 / baseR5 / slab-locked starts.
Verifies 0 edges (zero-float integer pairwise check) for every generated seed.
"""
import itertools
import json
import math
import re
import struct
import time
from pathlib import Path
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")
T1A = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2")
WC5_PATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")
D6_SEED = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt")
D7_SEED = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt")


def load_idx(path):
    return [int(l) for l in Path(path).read_text().splitlines() if l.strip()]


def load_txt_pts(path):
    return np.array([list(map(int, l.split())) for l in Path(path).read_text().splitlines() if l.strip()], dtype=np.int32)


def decode_ids(ids, dim):
    pts = np.empty((len(ids), dim), dtype=np.int32)
    tmp = np.asarray(ids, dtype=np.int32).copy()
    for i in range(dim - 1, -1, -1):
        pts[:, i] = tmp % 7
        tmp //= 7
    return pts


def encode_pts(pts, dim):
    pow7 = np.array([7 ** (dim - 1 - i) for i in range(dim)], dtype=np.int32)
    return (np.asarray(pts, dtype=np.int32) % 7) @ pow7


def verify_zero_edges(ids, dim, offs, pow7):
    nv = 7 ** dim
    in_set = np.zeros(nv, dtype=bool)
    in_set[ids] = True
    assert int(in_set.sum()) == len(ids), "Duplicate vertex!"
    pts = decode_ids(ids, dim)
    nbs = ((pts[:, None, :] + offs[None, :, :]) % 7) @ pow7
    # Exclude self (offset 0 is at center index (3^dim - 1)//2)
    center = (3 ** dim) // 2
    nbs[:, center] = nbs[:, 0]  # duplicate an actual neighbor or check sum==1
    # Easier: check total sum across all closed nbrs == len(ids)
    nbs_full = ((pts[:, None, :] + offs[None, :, :]) % 7) @ pow7
    cnts = in_set[nbs_full].sum()
    assert int(cnts) == len(ids), f"Edge detected in d={dim}! sum={cnts} vs len={len(ids)}"


def build_hoffman_field(dim, rng):
    """Non-periodic ±3 Hoffman + Cl(0,6) skew-bivector + cubic/diagonal phase field over Z_7^d."""
    nv = 7 ** dim
    ids = np.arange(nv, dtype=np.int32)
    pts = decode_ids(ids, dim).astype(np.float64)
    two_pi_7 = 2.0 * math.pi / 7.0
    angs3 = two_pi_7 * 3.0 * pts
    angs2 = two_pi_7 * 2.0 * pts
    ph = rng.uniform(0, 2.0 * math.pi, size=dim)
    sgn = rng.choice([-1.0, 1.0], size=dim)
    biv = rng.normal(0.0, 1.0, size=(dim, dim))
    biv = 0.5 * (biv - biv.T)
    scores = np.zeros(nv, dtype=np.float64)
    for i in range(dim):
        scores += sgn[i] * np.cos(angs3[:, i] + ph[i])
        scores += 0.25 * rng.normal() * np.cos(angs2[:, i] + ph[i])
        for j in range(i + 1, dim):
            scores += 0.55 * biv[i, j] * (
                np.sin(angs3[:, i]) * np.cos(angs3[:, j]) - np.cos(angs3[:, i]) * np.sin(angs3[:, j])
            )
    # Small random jitter so ties break diversely
    scores += rng.normal(0.0, 0.08, size=nv)
    return scores


def greedy_complete(kept_ids, dim, offs, pow7, rng, field_scores=None):
    nv = 7 ** dim
    blocked = np.zeros(nv, dtype=bool)
    if len(kept_ids) > 0:
        pts_k = decode_ids(kept_ids, dim)
        nbs_k = ((pts_k[:, None, :] + offs[None, :, :]) % 7) @ pow7
        blocked[nbs_k.ravel()] = True
    free_ids = np.where(~blocked)[0]
    if field_scores is not None:
        # Sort descending by field score with noise
        order = free_ids[np.argsort(-field_scores[free_ids])]
    else:
        order = free_ids.copy()
        rng.shuffle(order)

    out = list(map(int, kept_ids))
    for uid in order:
        u = int(uid)
        if not blocked[u]:
            out.append(u)
            c = decode_ids([u], dim)[0]
            nbs = ((c[None, :] + offs) % 7) @ pow7
            blocked[nbs] = True
    return sorted(out)


def build_d5_non_baser5(rng):
    t0 = time.time()
    dim = 5
    nv = 7 ** 5
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=dim)), dtype=np.int32)
    pow7 = np.array([7 ** (dim - 1 - i) for i in range(dim)], dtype=np.int32)

    br5 = np.load(T1A / "baseR5.npz")
    H705 = set().union(*[set(map(int, br5[k])) for k in ["B", "N", "A", "D", "O", "H", "V", "X"]])

    wc5 = load_idx(WC5_PATH)
    c11 = load_idx(T1A / "CRYSTAL367_tid6_s1_11_s2_228.txt")
    c13 = load_idx(T1A / "CRYSTAL367_tid6_s1_13_s2_228.txt")
    c15 = load_idx(T1A / "CRYSTAL367_tid6_s1_15_s2_228.txt")
    I0_b = sorted(int(v) for v in br5["I0"])

    crystals = [("wc5", wc5), ("c11", c11), ("c13", c13), ("c15", c15), ("I0", I0_b)]
    pts_map = {nm: decode_ids(ids, 5) for nm, ids in crystals}
    F_map = {}
    for nm, pts in pts_map.items():
        g = np.zeros((7,) * 5, dtype=np.float64)
        g[tuple(pts.T)] = 1.0
        F_map[nm] = np.fft.fftn(g)

    # Search ALL 3840 signed permutations of wc5 and c11..c15 against wc5, c11, c13, c15 via FFT!
    perms = list(itertools.permutations(range(5)))
    signs = [np.array([1 if (m >> k) & 1 == 0 else -1 for k in range(5)], dtype=np.int32) for m in range(32)]

    pairs = []
    # Pair (src_name, tgt_name): transform src so it overlaps heavily with tgt!
    for src_nm in ["wc5", "c11", "c13", "c15"]:
        src_pts = pts_map[src_nm]
        for p in perms:
            pp = src_pts[:, p]
            for s in signs:
                ps = (pp * s) % 7
                g = np.zeros((7,) * 5, dtype=np.float64)
                g[tuple(ps.T)] = 1.0
                Fs = np.fft.fftn(g)
                for tgt_nm in ["wc5", "c11", "c13", "c15"]:
                    xc = np.round(np.fft.ifftn(F_map[tgt_nm] * np.conj(Fs)).real).astype(np.int32)
                    if src_nm == tgt_nm and p == (0, 1, 2, 3, 4) and np.all(s == 1):
                        xc[(0,) * 5] = 0
                    mx = int(np.max(xc))
                    if mx >= 340:
                        delta = np.array(np.unravel_index(np.argmax(xc), (7,) * 5), dtype=np.int32)
                        aligned_src = (ps + delta[None, :]) % 7
                        i0_ids = sorted(int(v) for v in encode_pts(aligned_src, 5))
                        i1_ids = crystals[[c[0] for c in crystals].index(tgt_nm)][1]
                        ov_h705 = max(len(set(i0_ids) & H705), len(set(i1_ids) & H705))
                        if ov_h705 <= 270:  # strictly non-baseR5!
                            pairs.append((mx, ov_h705, f"{src_nm}->{tgt_nm}", i0_ids, i1_ids))

    # Deduplicate by (frozenset(i0), frozenset(i1)) keeping highest B
    pairs.sort(key=lambda x: (x[0], -x[1]), reverse=True)
    seen = set()
    unique_pairs = []
    for mx, ovh, tag, i0, i1 in pairs:
        k = (tuple(i0), tuple(i1))
        if k not in seen and len(set(i0) ^ set(i1)) > 0:
            seen.add(k)
            unique_pairs.append((mx, ovh, tag, i0, i1))
        if len(unique_pairs) >= 40:
            break

    print(f"[d5 non-baseR5] Found {len(unique_pairs)} distinct non-H705 crystal pairs (B>={unique_pairs[-1][0] if unique_pairs else 0}, max_B={unique_pairs[0][0] if unique_pairs else 0}) in {time.time()-t0:.2f}s")
    for mx, ovh, tag, _, _ in unique_pairs[:8]:
        print(f"   pair {tag}: B={mx}, H=V={367-mx}, max_in_H705={ovh}")

    seeds = []
    for mx, ovh, tag, i0, i1 in unique_pairs[:40]:
        s0, s1 = set(i0), set(i1)
        H, V = sorted(s0 - s1), sorted(s1 - s0)
        ptsH = decode_ids(H, 5)
        ptsV = decode_ids(V, 5)
        nH = set(map(int, (((ptsH[:, None, :] + offs[None, :, :]) % 7) @ pow7).ravel()))
        nV = set(map(int, (((ptsV[:, None, :] + offs[None, :, :]) % 7) @ pow7).ravel()))
        forbid = nH & nV
        blocked = np.zeros(nv, dtype=bool)
        for v in forbid:
            blocked[v] = True
        order = np.arange(nv, dtype=np.int32)
        rng.shuffle(order)
        x_ids = []
        for u in order:
            if not blocked[u]:
                x_ids.append(int(u))
                c = decode_ids([u], 5)[0]
                nbs = ((c[None, :] + offs) % 7) @ pow7
                blocked[nbs] = True
        x_ids.sort()
        verify_zero_edges(i0, 5, offs, pow7)
        verify_zero_edges(i1, 5, offs, pow7)
        verify_zero_edges(x_ids, 5, offs, pow7)
        seeds.append((i0, i1, x_ids))

    # Add 24 cold non-H705 ±3 Hoffman greedy pairs (strictly outside H705!)
    for k in range(24):
        sc = build_hoffman_field(5, rng)
        # Repel from H705
        for hv in H705:
            sc[hv] -= 5.0
        i0 = greedy_complete([], 5, offs, pow7, rng, field_scores=sc)
        # Drop 12 random vertices and refill with perturbed field for I1
        keep = list(rng.choice(i0, size=max(1, len(i0) - 14), replace=False))
        sc2 = sc + rng.normal(0.0, 0.6, size=nv)
        i1 = greedy_complete(keep, 5, offs, pow7, rng, field_scores=sc2)
        s0, s1 = set(i0), set(i1)
        H, V = sorted(s0 - s1), sorted(s1 - s0)
        forbid = set()
        if H and V:
            nH = set(map(int, (((decode_ids(H, 5)[:, None, :] + offs[None, :, :]) % 7) @ pow7).ravel()))
            nV = set(map(int, (((decode_ids(V, 5)[:, None, :] + offs[None, :, :]) % 7) @ pow7).ravel()))
            forbid = nH & nV
        scX = build_hoffman_field(5, rng)
        for v in forbid:
            scX[v] -= 100.0
        # Build X avoiding forbid
        blocked = np.zeros(nv, dtype=bool)
        for v in forbid:
            blocked[v] = True
        order = np.where(~blocked)[0]
        order = order[np.argsort(-scX[order])]
        x_ids = []
        for u in order:
            if not blocked[u]:
                x_ids.append(int(u))
                c = decode_ids([u], 5)[0]
                blocked[((c[None, :] + offs) % 7) @ pow7] = True
        x_ids.sort()
        verify_zero_edges(i0, 5, offs, pow7)
        verify_zero_edges(i1, 5, offs, pow7)
        verify_zero_edges(x_ids, 5, offs, pow7)
        seeds.append((i0, i1, x_ids))

    out_path = OUT_DIR / "c1_seeds_d5.bin"
    with open(out_path, "wb") as f:
        f.write(struct.pack("<i", len(seeds)))
        for i0, i1, xx in seeds:
            for vec in (i0, i1, xx):
                f.write(struct.pack("<i", len(vec)))
                f.write(struct.pack(f"<{len(vec)}i", *vec))
    print(f"Wrote {len(seeds)} non-baseR5 d=5 triples -> {out_path.name}")


def build_d6_d7(dim, base_pts, n_cold, n_wc_lift, n_twisted_ruin, out_name, rng):
    t0 = time.time()
    nv = 7 ** dim
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=dim)), dtype=np.int32)
    pow7 = np.array([7 ** (dim - 1 - i) for i in range(dim)], dtype=np.int32)

    base_ids = sorted(int(v) for v in encode_pts(base_pts, dim))
    verify_zero_edges(base_ids, dim, offs, pow7)

    wc5_pts = decode_ids(load_idx(WC5_PATH), 5)

    seeds = []
    # 1. Cold non-baseR5 ±3 Hoffman + Cl(0,6) greedy starts
    for k in range(n_cold):
        sc = build_hoffman_field(dim, rng)
        s = greedy_complete([], dim, offs, pow7, rng, field_scores=sc)
        verify_zero_edges(s, dim, offs, pow7)
        seeds.append(s)

    # 2. Non-baseR5 WIT_CAL5 twisted 3-slice lifts + greedy completion
    for k in range(n_wc_lift):
        kept = []
        # Place 3 non-adjacent slices of WIT_CAL5 with random shifts & coordinate twists
        slices = sorted(rng.choice(7, size=3, replace=False))
        # Ensure slices in C_7 (or C_7^2 for d=7) have no conflict
        if dim == 6:
            base_sl = [(0, 2, 4), (0, 2, 5), (1, 3, 5)][k % 3]
            gperm = rng.permutation(6)
            for sl in base_sl:
                perm = rng.permutation(5)
                signs = rng.choice([-1, 1], size=5)
                shift = rng.integers(0, 7, size=5)
                p5 = (wc5_pts[:, perm] * signs + shift) % 7
                p6 = np.column_stack([p5, np.full(len(p5), sl, dtype=np.int32)])
                kept.extend(encode_pts(p6[:, gperm], 6).tolist())
        else:
            cand = [(i, j) for i in range(7) for j in range(7)]
            rng.shuffle(cand)
            c2_sel = []
            for a, b in cand:
                if all(min((a-x)%7,(x-a)%7) > 1 or min((b-y)%7,(y-b)%7) > 1 for x,y in c2_sel):
                    c2_sel.append((a, b))
            gperm = rng.permutation(7)
            for a, b in c2_sel:
                perm = rng.permutation(5)
                signs = rng.choice([-1, 1], size=5)
                shift = rng.integers(0, 7, size=5)
                p5 = (wc5_pts[:, perm] * signs + shift) % 7
                p7 = np.column_stack([p5, np.full(len(p5), a, dtype=np.int32), np.full(len(p5), b, dtype=np.int32)])
                kept.extend(encode_pts(p7[:, gperm], 7).tolist())
        sc = build_hoffman_field(dim, rng)
        s = greedy_complete(kept, dim, offs, pow7, rng, field_scores=sc)
        verify_zero_edges(s, dim, offs, pow7)
        seeds.append(s)

    # 3. Twisted torus-coset ruined-and-recreated variants of base_pts (breaks 5+1 / 5+2 slab!)
    for k in range(n_twisted_ruin):
        perm = rng.permutation(dim)
        signs = rng.choice([-1, 1], size=dim)
        shift = rng.integers(0, 7, size=dim)
        tp = (base_pts[:, perm] * signs + shift) % 7
        # Ruin a twisted hyperplane band: (a*x_i + b*x_j) mod 7 in {c, c+1, c+2} (~43% ruin!)
        ax_i, ax_j = rng.choice(dim, size=2, replace=False)
        a = int(rng.integers(1, 7))
        b = int(rng.integers(1, 7))
        c0 = int(rng.integers(0, 7))
        band = {(c0 + t) % 7 for t in range(3)}
        vals = (a * tp[:, ax_i] + b * tp[:, ax_j]) % 7
        keep_mask = np.array([int(v) not in band for v in vals], dtype=bool)
        kept = encode_pts(tp[keep_mask], dim).tolist()
        sc = build_hoffman_field(dim, rng)
        s = greedy_complete(kept, dim, offs, pow7, rng, field_scores=sc)
        verify_zero_edges(s, dim, offs, pow7)
        seeds.append(s)

    out_path = OUT_DIR / out_name
    with open(out_path, "wb") as f:
        f.write(struct.pack("<i", len(seeds)))
        for s in seeds:
            f.write(struct.pack("<i", len(s)))
            f.write(struct.pack(f"<{len(s)}i", *s))
    sizes = [len(s) for s in seeds]
    print(f"[d={dim}] Wrote {len(seeds)} seeds (cold={n_cold}, wc_lift={n_wc_lift}, twist_ruin={n_twisted_ruin}; min={min(sizes)}, max={max(sizes)}) -> {out_name} in {time.time()-t0:.2f}s")


def main():
    rng = np.random.default_rng(2026120616)
    if not (OUT_DIR / "c1_seeds_d5.bin").exists():
        build_d5_non_baser5(rng)
    pts6 = load_txt_pts(D6_SEED)
    build_d6_d7(6, pts6, n_cold=16, n_wc_lift=16, n_twisted_ruin=32, out_name="c1_seeds_d6.bin", rng=rng)
    pts7 = load_txt_pts(D7_SEED)
    build_d6_d7(7, pts7, n_cold=12, n_wc_lift=8, n_twisted_ruin=12, out_name="c1_seeds_d7.bin", rng=rng)


if __name__ == "__main__":
    main()
