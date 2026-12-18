#!/usr/bin/env python3
"""
Stage 11 Tier 2 Rank #5 (LB Rank #2): Seed Generator for Uncropped d=6 & d=7 RTX 4090 Strike.
- Extracts verified exact d=6 (card=1,109) witness from ShannonC7/Pow6Lower.lean.
- Extracts verified exact d=7 (card=3,686) witness from external/c7_proof_bundle/certificates/witness_k7_3686.json.
- Verifies 0 edges in C_7^{boxtimes d} with standalone zero-float pairwise distance check.
- Writes exp5_seeds_d6.bin (64 seeds: 50% warm 1,109 automorphisms, 50% ±3 Cl(0,6) 5%-15% hybrid melt + greedy refill)
  and exp5_seeds_d7.bin (32 seeds: 50% warm 3,686 automorphisms, 50% ±3 Cl(0,6) 5%-15% hybrid melt + greedy refill).
"""
import itertools
import json
import math
import re
import struct
import time
from pathlib import Path
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage11/stage3")
POW6_LEAN = Path("/home/callard/shannon/ShannonC7/Pow6Lower.lean")
WIT7_JSON = Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k7_3686.json")


def parse_trie7(expr, depth):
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


def encode_pts(pts, dim):
    pow7 = np.array([7**(dim - 1 - i) for i in range(dim)], dtype=np.int32)
    return (np.asarray(pts, dtype=np.int32) % 7) @ pow7


def decode_ids(ids, dim):
    pts = np.empty((len(ids), dim), dtype=np.int32)
    tmp = np.asarray(ids, dtype=np.int32).copy()
    for i in range(dim - 1, -1, -1):
        pts[:, i] = tmp % 7
        tmp //= 7
    return pts


def verify_pairwise_zero_float(pts, dim):
    pts = np.asarray(pts, dtype=np.int32)
    n = len(pts)
    for i in range(n):
        d = np.abs(pts[i + 1:] - pts[i])
        d = np.minimum(d, 7 - d)
        if len(d) > 0 and np.any(np.all(d <= 1, axis=1)):
            return False, i
    return True, None


def verify_nbr_bitarray(ids, dim):
    nv = 7 ** dim
    pow7 = np.array([7**(dim - 1 - i) for i in range(dim)], dtype=np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=dim)), dtype=np.int32)
    in_set = np.zeros(nv, dtype=bool)
    in_set[ids] = True
    assert int(in_set.sum()) == len(ids)
    pts = decode_ids(ids, dim)
    for c in pts:
        nbs = ((c[None, :] + offs) % 7) @ pow7
        if int(in_set[nbs].sum()) != 1:
            return False
    return True


def cl06_hoffman_score(pts, dim, rng):
    """Evaluate ±3 Hoffman + Cl(0,6) skew-bivector wave packet across pts."""
    two_pi_7 = 2.0 * math.pi / 7.0
    ph = float(rng.uniform(0, 2 * math.pi))
    a_weights = rng.normal(0.0, 1.0, size=(dim, dim))
    a_weights = 0.5 * (a_weights - a_weights.T)  # Cl(0,6) skew bivector
    angs = two_pi_7 * 3.0 * pts  # ±3 Hoffman frequency!
    scores = np.zeros(len(pts), dtype=np.float64)
    for i in range(dim):
        scores += rng.choice([-1.0, 1.0]) * np.cos(angs[:, i] + ph)
        for j in range(i + 1, dim):
            scores += 0.6 * a_weights[i, j] * (np.sin(angs[:, i]) * np.cos(angs[:, j]) - np.cos(angs[:, i]) * np.sin(angs[:, j]))
    return scores


def hybrid_melt_refill(pts, dim, drop_frac, rng, offs, pow7):
    nv = 7 ** dim
    n_drop = max(4, int(round(len(pts) * drop_frac)))
    # Drop vertices preferentially from negative ±3 Cl(0,6) trough!
    scores = cl06_hoffman_score(pts, dim, rng)
    order_drop = np.argsort(scores)[:n_drop * 2]
    rng.shuffle(order_drop)
    drop_mask = np.zeros(len(pts), dtype=bool)
    drop_mask[order_drop[:n_drop]] = True
    kept_pts = pts[~drop_mask]
    kept_ids = encode_pts(kept_pts, dim).tolist()

    blocked = np.zeros(nv, dtype=bool)
    nbs_all = ((kept_pts[:, None, :] + offs[None, :, :]) % 7) @ pow7
    blocked[nbs_all.ravel()] = True

    free_ids = np.where(~blocked)[0]
    rng.shuffle(free_ids)
    # Process random free candidates dynamically
    out = list(kept_ids)
    for uid in free_ids:
        u = int(uid)
        if not blocked[u]:
            out.append(u)
            c = decode_ids([u], dim)[0]
            nbs = ((c[None, :] + offs) % 7) @ pow7
            blocked[nbs] = True
    return sorted(out)


def build_dim(dim, base_pts, n_warm, n_melt, out_name):
    t0 = time.time()
    pow7 = np.array([7**(dim - 1 - i) for i in range(dim)], dtype=np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=dim)), dtype=np.int32)
    rng = np.random.default_rng(20261206 + dim * 101)

    ok, bad_i = verify_pairwise_zero_float(base_pts, dim)
    assert ok, f"Base d={dim} failed pairwise verification at {bad_i}"
    base_ids = sorted(int(v) for v in encode_pts(base_pts, dim))
    assert verify_nbr_bitarray(base_ids, dim)
    print(f"Verified base d={dim}: card={len(base_ids)}, 0 edges (pairwise check OK)", flush=True)

    seeds = [base_ids]
    for k in range(1, n_warm):
        perm = rng.permutation(dim)
        signs = rng.choice([-1, 1], size=dim)
        shift = rng.integers(0, 7, size=dim)
        tp = (base_pts[:, perm] * signs + shift) % 7
        tids = sorted(int(v) for v in encode_pts(tp, dim))
        assert verify_nbr_bitarray(tids, dim)
        seeds.append(tids)

    for k in range(n_melt):
        perm = rng.permutation(dim)
        signs = rng.choice([-1, 1], size=dim)
        shift = rng.integers(0, 7, size=dim)
        tp = (base_pts[:, perm] * signs + shift) % 7
        df = 0.05 + 0.10 * ((k % 5) / 4.0)
        melted = hybrid_melt_refill(tp, dim, df, rng, offs, pow7)
        assert verify_nbr_bitarray(melted, dim), f"Melted seed d={dim} #{k} bad!"
        seeds.append(melted)

    out_path = OUT_DIR / out_name
    with open(out_path, "wb") as f:
        f.write(struct.pack("<i", len(seeds)))
        for s in seeds:
            f.write(struct.pack("<i", len(s)))
            f.write(struct.pack(f"<{len(s)}i", *s))
    sizes = [len(s) for s in seeds]
    print(f"Wrote {len(seeds)} verified d={dim} seeds (min={min(sizes)}, max={max(sizes)}) -> {out_name} in {time.time()-t0:.2f}s", flush=True)


def main():
    txt6 = POW6_LEAN.read_text()
    pts6 = []
    for k in range(7):
        pat = f"private def d6_1109_Slice{k} : Trie7 5 :="
        idx = txt6.find(pat)
        assert idx >= 0
        start = idx + len(pat)
        end = txt6.find("\n", start)
        for p in parse_trie7(txt6[start:end].strip(), 5):
            pts6.append((k,) + p)
    pts6 = np.array(pts6, dtype=np.int32)
    assert len(pts6) == 1109
    build_dim(6, pts6, 32, 32, "exp5_seeds_d6.bin")

    d7_obj = json.loads(WIT7_JSON.read_text())
    pts7 = np.array(d7_obj["words"], dtype=np.int32)
    assert len(pts7) == 3686 and pts7.shape[1] == 7
    build_dim(7, pts7, 16, 16, "exp5_seeds_d7.bin")


if __name__ == "__main__":
    main()
