#!/usr/bin/env python3
"""
Cycle 2 Seed Generator for RTX 4090 Brick Forge (c2_brick_forge.cu).
Ingests @phase-engine's shared_handoffs/phase_c1_seeds.json (raw + purified d=6,7),
Cycle 1 outputs (c1_out_d6_best/iso, c1_out_d7_best), and non-baseR5 d=5 crystal triples
with H>=5, V>=5, F==0, and port-prioritized X fills on U_X.
Verifies exact 0 edges on every generated set.
"""
import itertools
import json
import math
import struct
import time
from pathlib import Path
import numpy as np

WDIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")
HANDOFF_SEEDS = Path("/home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c1_seeds.json")
T1A = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2")
WC5_PATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")
D6_SEED = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt")
D7_SEED = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt")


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


def write_bin_pack(path, vecs):
    with open(path, "wb") as f:
        f.write(struct.pack("<i", len(vecs)))
        for v in vecs:
            f.write(struct.pack("<i", len(v)))
            f.write(struct.pack(f"<{len(v)}i", *v))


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
    assert int(in_set.sum()) == len(ids), f"Duplicate vertex in d={dim}!"
    if not ids:
        return
    pts = decode_ids(ids, dim)
    hits = 0
    for i0 in range(0, len(pts), 512):
        blk = pts[i0:i0 + 512]
        nbs = ((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7
        hits += int(in_set[nbs].sum())
    assert hits == len(ids), f"Edge detected in d={dim}: hits={hits} != {len(ids)}"


def greedy_fill(init_ids, dim, offs, pow7, rng, blocked_mask=None, scores=None):
    nv = 7 ** dim
    blocked = np.zeros(nv, dtype=bool) if blocked_mask is None else blocked_mask.copy()
    kept = []
    if init_ids:
        for v in init_ids:
            if not blocked[v]:
                kept.append(int(v))
        if kept:
            pts = decode_ids(kept, dim)
            for i0 in range(0, len(pts), 256):
                blk = pts[i0:i0 + 256]
                blocked[((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7] = True
    rem = np.flatnonzero(~blocked)
    if len(rem) > 0:
        if scores is not None:
            order = rem[np.argsort(-(scores[rem] + rng.normal(0.0, 0.05, size=len(rem))))]
        else:
            order = rem.copy()
            rng.shuffle(order)
        for u in order:
            u_int = int(u)
            if not blocked[u_int]:
                kept.append(u_int)
                c = decode_ids([u_int], dim)[0]
                blocked[((c[None, :] + offs) % 7) @ pow7] = True
    kept.sort()
    return kept


def repair_raw_pts(raw_pts, dim, offs, pow7, rng, scores=None):
    """Iteratively prune highest-conflict vertices in raw_pts in O(N^2), then greedily refill free vertices."""
    ids = np.unique(encode_pts(raw_pts, dim))
    pts = decode_ids(ids, dim)
    # Build exact C_7^d induced adjacency matrix on cur
    adj = np.ones((len(ids), len(ids)), dtype=bool)
    for ax in range(dim):
        d = np.abs(pts[:, ax:ax + 1] - pts[None, :, ax])
        adj &= (d <= 1) | (d == 6)
    np.fill_diagonal(adj, False)
    alive = np.ones(len(ids), dtype=bool)
    degs = adj.sum(axis=1).astype(np.int32)
    while True:
        mx = int(degs[alive].max())
        if mx == 0:
            break
        cands = np.flatnonzero(alive & (degs >= max(1, mx - 1)))
        drop_idx = int(rng.choice(cands))
        alive[drop_idx] = False
        degs -= adj[:, drop_idx].astype(np.int32)
    kept = greedy_fill(ids[alive].tolist(), dim, offs, pow7, rng, scores=scores)
    verify_zero_edges(kept, dim, offs, pow7)
    return kept


def drifted_ruin(ids, dim, offs, pow7, rng):
    """Remove a 2/7 slab along ax1 and copy drifted (+3/+4 slice, +delta ax2) before refilling."""
    pts = decode_ids(ids, dim)
    ax1 = int(rng.integers(0, dim))
    ax2 = (ax1 + 1 + int(rng.integers(0, dim - 1))) % dim
    c0 = int(rng.integers(0, 7))
    keep_mask = ((pts[:, ax1] - c0) % 7) >= 2
    kept = pts[keep_mask]
    # Drifted template candidates from non-Period-2 slice (c0+3, c0+4) shifted along ax2
    src_mask = np.isin(pts[:, ax1], [(c0 + 3) % 7, (c0 + 4) % 7])
    src = pts[src_mask].copy()
    src[:, ax1] = (src[:, ax1] + 4) % 7
    src[:, ax2] = (src[:, ax2] + int(rng.integers(1, 7))) % 7
    kept_ids = encode_pts(kept, dim).tolist()
    nv = 7 ** dim
    blocked = np.zeros(nv, dtype=bool)
    if kept_ids:
        kpts = decode_ids(kept_ids, dim)
        for i0 in range(0, len(kpts), 256):
            blk = kpts[i0:i0 + 256]
            blocked[((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7] = True
    src_ids = encode_pts(src, dim).tolist()
    rng.shuffle(src_ids)
    for u in src_ids:
        if not blocked[u]:
            kept_ids.append(int(u))
            c = decode_ids([u], dim)[0]
            blocked[((c[None, :] + offs) % 7) @ pow7] = True
    filled = greedy_fill([], dim, offs, pow7, rng, blocked_mask=blocked)
    all_ids = sorted(set(kept_ids) | set(filled))
    verify_zero_edges(all_ids, dim, offs, pow7)
    return all_ids


def build_hoffman_scores(dim, rng):
    nv = 7 ** dim
    ids = np.arange(nv, dtype=np.int32)
    pts = decode_ids(ids, dim).astype(np.float64)
    w = 2.0 * math.pi / 7.0
    ph = rng.uniform(0, 2.0 * math.pi, size=dim)
    sgn = rng.choice([-1.0, 1.0], size=dim)
    sc = np.zeros(nv, dtype=np.float64)
    for i in range(dim):
        sc += sgn[i] * np.cos(3.0 * w * pts[:, i] + ph[i])
    return sc


def build_d5(rng):
    t0 = time.time()
    nv = 7 ** 5
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)
    pow7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    h705 = set(read_bin_pack(WDIR / "h705.bin")[0])

    crystals = []
    wc5 = sorted(int(l) for l in WC5_PATH.read_text().splitlines() if l.strip())
    crystals.append(("wc5", wc5, decode_ids(wc5, 5)))
    for nm, fn in [
        ("c11", "CRYSTAL367_tid6_s1_11_s2_228.txt"),
        ("c13", "CRYSTAL367_tid6_s1_13_s2_228.txt"),
        ("c15", "CRYSTAL367_tid6_s1_15_s2_228.txt"),
    ]:
        ids = sorted(int(l) for l in (T1A / fn).read_text().splitlines() if l.strip())
        crystals.append((nm, ids, decode_ids(ids, 5)))

    F_map = {}
    for nm, ids, pts in crystals:
        g = np.zeros((7,) * 5, dtype=np.float64)
        g[tuple(pts.T)] = 1.0
        F_map[nm] = np.fft.fftn(g)

    # Search Aut pairs with H >= 5, V >= 5 (B <= 362) and non-H705
    cands = []
    for src_nm, src_ids, src_pts in crystals:
        for p in itertools.permutations(range(5)):
            for fl_mask in range(32):
                ps = src_pts[:, list(p)].copy()
                for ax in range(5):
                    if (fl_mask >> ax) & 1:
                        ps[:, ax] = (-ps[:, ax]) % 7
                g = np.zeros((7,) * 5, dtype=np.float64)
                g[tuple(ps.T)] = 1.0
                Fs = np.fft.fftn(g)
                for tgt_nm in ["wc5", "c11", "c13", "c15"]:
                    xc = np.round(np.fft.ifftn(F_map[tgt_nm] * np.conj(Fs)).real).astype(np.int32)
                    # Require B in [320, 362] so H = V = 367 - B >= 5!
                    valid = (xc >= 320) & (xc <= 362)
                    if np.any(valid):
                        best_d = max(np.argwhere(valid), key=lambda d: int(xc[tuple(d)]))
                        mx = int(xc[tuple(best_d)])
                        aligned = (ps + np.asarray(best_d, dtype=np.int32)[None, :]) % 7
                        i0 = sorted(int(v) for v in encode_pts(aligned, 5))
                        i1 = crystals[[c[0] for c in crystals].index(tgt_nm)][1]
                        ovh = max(len(set(i0) & h705), len(set(i1) & h705))
                        if ovh <= 270:
                            cands.append((mx, ovh, f"{src_nm}->{tgt_nm}", i0, i1))

    cands.sort(key=lambda x: (-x[0], x[1]))
    seen = set()
    kept_pairs = []
    for mx, ovh, tag, i0, i1 in cands:
        key = (tuple(i0), tuple(i1))
        if key not in seen:
            seen.add(key)
            kept_pairs.append((mx, ovh, tag, i0, i1))
        if len(kept_pairs) >= 24:
            break

    def best_X_on_UX(i0, i1, trials=12):
        s0, s1 = set(i0), set(i1)
        H, V = sorted(s0 - s1), sorted(s1 - s0)
        nH = np.zeros(nv, dtype=bool)
        nV = np.zeros(nv, dtype=bool)
        if H:
            pH = decode_ids(H, 5)
            nH[((pH[:, None, :] + offs[None, :, :]) % 7) @ pow7] = True
        if V:
            pV = decode_ids(V, 5)
            nV[((pV[:, None, :] + offs[None, :, :]) % 7) @ pow7] = True
        forb = nH & nV
        # Score A+D ports higher (1.5) than N (1.0)
        port_sc = np.ones(nv, dtype=np.float64)
        port_sc[nH ^ nV] = 1.65
        best_x, best_sc = None, (-1, -1)
        for _ in range(trials):
            x = greedy_fill([], 5, offs, pow7, rng, blocked_mask=forb, scores=port_sc)
            A = sum(1 for v in x if nV[v] and not nH[v])
            D = sum(1 for v in x if nH[v] and not nV[v])
            N = len(x) - A - D
            sc = (N + 1.5 * (A + D) + 0.5 * min(A, D), len(x))
            if sc > best_sc:
                best_sc = sc
                best_x = x
        return best_x, best_sc

    triples = []
    for idx, (mx, ovh, tag, i0, i1) in enumerate(kept_pairs[:20]):
        x, _ = best_X_on_UX(i0, i1, trials=12)
        verify_zero_edges(i0, 5, offs, pow7)
        verify_zero_edges(i1, 5, offs, pow7)
        verify_zero_edges(x, 5, offs, pow7)
        triples.append((i0, i1, x))
        if idx < 5:
            s0, s1 = set(i0), set(i1)
            H, V = sorted(s0 - s1), sorted(s1 - s0)
            pH, pV = decode_ids(H, 5), decode_ids(V, 5)
            nH = set(map(int, (((pH[:, None, :] + offs[None, :, :]) % 7) @ pow7).ravel()))
            nV = set(map(int, (((pV[:, None, :] + offs[None, :, :]) % 7) @ pow7).ravel()))
            A = sum(1 for v in x if v in nV and v not in nH)
            D = sum(1 for v in x if v in nH and v not in nV)
            N = len(x) - A - D
            print(f"  [d5 pair {idx}: {tag}] B={mx} H=V={len(H)} N={N} A={A} D={D} ovH705={ovh}")

    # Plus 16 cold non-H705 pairs with H>=8, V>=8
    for k in range(16):
        sc = build_hoffman_scores(5, rng)
        for hv in h705:
            sc[hv] -= 6.0
        i0 = greedy_fill([], 5, offs, pow7, rng, scores=sc)
        keep = list(rng.choice(i0, size=max(1, len(i0) - 18), replace=False))
        i1 = greedy_fill(keep, 5, offs, pow7, rng, scores=sc + rng.normal(0.0, 0.5, size=nv))
        if len(set(i0) ^ set(i1)) < 8:
            keep = list(rng.choice(i0, size=max(1, len(i0) - 32), replace=False))
            i1 = greedy_fill(keep, 5, offs, pow7, rng, scores=-sc)
        x, _ = best_X_on_UX(i0, i1, trials=8)
        verify_zero_edges(i0, 5, offs, pow7)
        verify_zero_edges(i1, 5, offs, pow7)
        verify_zero_edges(x, 5, offs, pow7)
        triples.append((i0, i1, x))

    flat_vecs = []
    for i0, i1, x in triples:
        flat_vecs.extend([i0, i1, x])
    write_bin_pack(WDIR / "c2_seeds_d5.bin", flat_vecs)
    print(f"Wrote {len(triples)} triples ({len(flat_vecs)} vecs) -> c2_seeds_d5.bin in {time.time()-t0:.2f}s")


def build_dim(dim, phase_items, c1_best_path, c1_iso_path, bench_path, n_target, out_name, rng):
    t0 = time.time()
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=dim)), dtype=np.int32)
    pow7 = np.array([7 ** (dim - 1 - i) for i in range(dim)], dtype=np.int32)
    seeds = []

    # 1. Phase-engine purified_pts + multiple randomized raw_pts conflict repairs
    for idx, it in enumerate(phase_items):
        p_ids = sorted(int(v) for v in encode_pts(it["purified_pts"], dim))
        verify_zero_edges(p_ids, dim, offs, pow7)
        seeds.append(p_ids)
        raw = np.array(it["raw_pts"], dtype=np.int32)
        for rep_i in range(8):
            sc = build_hoffman_scores(dim, rng) if (rep_i & 1) else None
            rep_ids = repair_raw_pts(raw, dim, offs, pow7, rng, scores=sc)
            seeds.append(rep_ids)
        print(f"  [phase d={dim} item {idx}] M_target={it['M_target']} purified={len(p_ids)} | 8 repairs=[{min(len(s) for s in seeds[-8:])}..{max(len(s) for s in seeds[-8:])}]")

    # 2. Top Cycle 1 GPU outputs
    if c1_best_path.exists():
        bsets = read_bin_pack(c1_best_path)
        for s in bsets[:12]:
            verify_zero_edges(s, dim, offs, pow7)
            seeds.append(s)
    if c1_iso_path and c1_iso_path.exists():
        isets = read_bin_pack(c1_iso_path)
        for s in isets[:8]:
            verify_zero_edges(s, dim, offs, pow7)
            seeds.append(s)

    # 3. Drifted mod-7 slice ruins from benchmark & top C1 best
    bpts = np.array([list(map(int, l.split())) for l in bench_path.read_text().splitlines() if l.strip()], dtype=np.int32)
    bench_ids = sorted(int(v) for v in encode_pts(bpts, dim))
    verify_zero_edges(bench_ids, dim, offs, pow7)
    base_src = [bench_ids] + (bsets[:2] if c1_best_path.exists() else [])
    k = 0
    while len(seeds) < n_target:
        src = base_src[k % len(base_src)]
        seeds.append(drifted_ruin(src, dim, offs, pow7, rng))
        k += 1
    seeds = seeds[:n_target]
    write_bin_pack(WDIR / out_name, seeds)
    print(f"Wrote {len(seeds)} verified d={dim} seeds -> {out_name} (min={min(len(s) for s in seeds)}, max={max(len(s) for s in seeds)}) in {time.time()-t0:.2f}s")


def main():
    rng = np.random.default_rng(20261207)
    phase = json.load(open(HANDOFF_SEEDS))
    build_d5(rng)
    build_dim(6, phase["d6"], WDIR / "c1_out_d6_best.bin", WDIR / "c1_out_d6_iso.bin", D6_SEED, 64, "c2_seeds_d6.bin", rng)
    build_dim(7, phase["d7"], WDIR / "c1_out_d7_best.bin", None, D7_SEED, 32, "c2_seeds_d7.bin", rng)


if __name__ == "__main__":
    main()
