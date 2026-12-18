#!/usr/bin/env python3
"""
Builds diverse 5D binary seed pack `exp4_seeds.bin` for Tier 2 Rank #4 GPU strike (`exp4_rank1b_asym_gpu.cu`):
- Includes baseR5 (I0, I1, X) + flipped pairs,
- Asymmetric crystal offsets across base_I0, CRYSTAL367_tid6_{11,13,15}_s2_228, WIT_CAL5, and SmallPowers S5,
- Asymmetric perturbation pairs (B in 340..360, H != V) escaping H_705's symmetric H=V=8/9 basin.
"""
import re
import struct
from pathlib import Path
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage11/stage3")
NV = 7**5  # 16807


def parse_trie(expr, depth):
    tokens = re.findall(r"\.node|\.empty|\.leaf", expr)
    it = iter(tokens)
    words = []
    def rec(prefix, d):
        tok = next(it)
        if tok == ".empty": return
        elif tok == ".leaf": words.append(tuple(prefix))
        elif tok == ".node":
            for i in range(7): rec(prefix + [i], d - 1)
    rec([], depth)
    return words


def coords_to_idx(pts):
    return [int(((p[0]*7 + p[1])*7 + p[2])*7 + p[3])*7 + p[4] for p in pts]


def load_idx(path):
    return [int(l) for l in Path(path).read_text().splitlines() if l.strip()]


def build_nbrs():
    nbrs = [set() for _ in range(NV)]
    for v in range(NV):
        c = []
        t = v
        for _ in range(5):
            c.append(t % 7)
            t //= 7
        c = c[::-1]
        for d in np.ndindex((3,) * 5):
            nc = [(c[i] + d[i] - 1) % 7 for i in range(5)]
            u = (((nc[0]*7 + nc[1])*7 + nc[2])*7 + nc[3])*7 + nc[4]
            nbrs[v].add(u)
    return nbrs


def verify_indep(verts, nbrs):
    s = set(verts)
    for v in verts:
        if len((nbrs[v] - {v}) & s) > 0:
            return False
    return True


def greedy_fill(verts, nbrs, rng):
    s = set(verts)
    blk = set()
    for v in s:
        blk |= nbrs[v]
    order = np.arange(NV)
    rng.shuffle(order)
    for v in order:
        if v not in blk:
            s.add(int(v))
            blk |= nbrs[int(v)]
    return sorted(s)


def main():
    nbrs = build_nbrs()
    t1a = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2")
    I0_txt = load_idx(t1a / "base_I0.txt")
    I1_txt = load_idx(t1a / "base_I1.txt")
    X_txt = load_idx(t1a / "base_X.txt")
    assert verify_indep(I0_txt, nbrs) and verify_indep(I1_txt, nbrs) and verify_indep(X_txt, nbrs)

    # Exact Wave25/Wave26 frontier baseR5.npz: I0_w26 = B|H (367), I1_w26 = B|V (367), X_w26 (367)
    # Gives exact (B=359, N=322, A=19, D=26, H=8, V=8, F=0)!
    br5 = np.load(t1a / "baseR5.npz")
    I0_base = sorted(int(v) for v in (set(map(int, br5["B"])) | set(map(int, br5["H"]))))
    I1_base = sorted(int(v) for v in (set(map(int, br5["B"])) | set(map(int, br5["V"]))))
    X_base = sorted(int(v) for v in map(int, br5["X"]))
    assert len(I0_base) == 367 and len(I1_base) == 367 and len(X_base) == 367
    assert verify_indep(I0_base, nbrs) and verify_indep(I1_base, nbrs) and verify_indep(X_base, nbrs)

    c11 = load_idx(t1a / "CRYSTAL367_tid6_s1_11_s2_228.txt")
    c13 = load_idx(t1a / "CRYSTAL367_tid6_s1_13_s2_228.txt")
    c15 = load_idx(t1a / "CRYSTAL367_tid6_s1_15_s2_228.txt")
    wc5 = load_idx("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")
    sp = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean").read_text()
    s5_pts = []
    for i in range(7):
        m = re.search(rf"def ps367Slice{i}\s*:[^=]+:=\s*(.*?)(?=\n(?:/--|private |def |theorem ))", sp, re.S)
        s5_pts.extend([(i,) + p for p in parse_trie(m.group(1), 4)])
    S5_idx = coords_to_idx(s5_pts)

    crystals = [I0_base, I1_base, X_base, I0_txt, I1_txt, c11, c13, c15, wc5, S5_idx]
    for cr in crystals:
        assert verify_indep(cr, nbrs) and len(cr) == 367

    rng = np.random.default_rng(20261206)
    seeds = []
    # 1. Exact Wave26 baseR5 (B|H, B|V, X), base_txt, & sigma flips + asymmetrically melted variants
    seeds.append((I0_base, I1_base, X_base))
    seeds.append((I1_base, I0_base, X_base))
    seeds.append((I0_txt, I1_txt, X_txt))
    for _ in range(28):
        # Drop 4..18 vertices asymmetrically from H or V side & greedy refill (creates H != V!)
        i0 = list(I0_base)
        i1 = list(I1_base)
        k0 = int(rng.integers(2, 16))
        k1 = int(rng.integers(2, 16))
        drop0 = set(rng.choice(i0, size=k0, replace=False))
        drop1 = set(rng.choice(i1, size=k1, replace=False))
        i0_new = greedy_fill([v for v in i0 if v not in drop0], nbrs, rng)
        i1_new = greedy_fill([v for v in i1 if v not in drop1], nbrs, rng)
        dropX = set(rng.choice(X_base, size=int(rng.integers(4, 24)), replace=False))
        x_new = greedy_fill([v for v in X_base if v not in dropX], nbrs, rng)
        seeds.append((i0_new, i1_new, x_new))

    # 2. High-overlap C_7^5 automorphism crystal pairs across crystals
    # Also test shifts x -> a*x + t (mod 7) (where a in {+-1}^5, pi in S_5 subset)
    def to_coords(idxs):
        arr = np.zeros((len(idxs), 5), dtype=np.int32)
        t = np.array(idxs, dtype=np.int32)
        for i in range(4, -1, -1):
            arr[:, i] = t % 7
            t //= 7
        return arr

    crystals_c = [to_coords(cr) for cr in crystals]
    found_pairs = []
    for trial in range(1800):
        cA_i = int(rng.integers(0, len(crystals)))
        cB_i = int(rng.integers(0, len(crystals)))
        arrA = crystals_c[cA_i]
        # Random C_7^5 symmetry: signs in {+1, -1}^5, perm, shift in Z_7^5
        signs = rng.choice([-1, 1], size=5)
        perm = rng.permutation(5)
        shift = rng.integers(0, 7, size=5)
        tA = (arrA[:, perm] * signs + shift) % 7
        sA = set(int(((p[0]*7 + p[1])*7 + p[2])*7 + p[3])*7 + p[4] for p in tA)
        ov = len(sA & set(crystals[cB_i]))
        if 342 <= ov <= 362:
            found_pairs.append((ov, sorted(sA), crystals[cB_i]))
            if len(found_pairs) >= 48:
                break

    found_pairs.sort(key=lambda x: x[0], reverse=True)
    for ov, i0, i1 in found_pairs[:34]:
        # Build an F=0-biased X outside N[H] cap N[V]
        s0, s1 = set(i0), set(i1)
        H = s0 - s1
        V = s1 - s0
        NH = set().union(*(nbrs[v] for v in H)) if H else set()
        NV_set = set().union(*(nbrs[v] for v in V)) if V else set()
        forbid = NH & NV_set
        order = np.arange(NV)
        rng.shuffle(order)
        x_s, x_blk = [], set()
        for v in order:
            iv = int(v)
            if iv not in forbid and iv not in x_blk:
                x_s.append(iv)
                x_blk |= nbrs[iv]
        seeds.append((i0, i1, sorted(x_s)))

    # Write binary pack
    with open(OUT_DIR / "exp4_seeds.bin", "wb") as f:
        f.write(struct.pack("<i", len(seeds)))
        for i0, i1, xx in seeds:
            assert verify_indep(i0, nbrs) and verify_indep(i1, nbrs) and verify_indep(xx, nbrs)
            for vec in (i0, i1, xx):
                f.write(struct.pack("<i", len(vec)))
                f.write(struct.pack(f"<{len(vec)}i", *vec))
    print(f"Wrote {len(seeds)} diverse 5D seed triples (high-overlap crystal pairs found={len(found_pairs)}) -> exp4_seeds.bin")


if __name__ == "__main__":
    main()
