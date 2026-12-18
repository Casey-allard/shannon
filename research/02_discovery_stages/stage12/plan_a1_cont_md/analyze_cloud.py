#!/usr/bin/env python3
"""Analyze continuous torus clouds: zero-float witness check, Fourier Bragg spectrum, and empirical symmetry generators."""
import argparse
import itertools
import math
import numpy as np


def verify_discrete_zero_float(path, d):
    words = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            row = [int(x) for x in s.split()]
            assert len(row) == d
            for c in row:
                assert 0 <= c < 7
            words.append(row)
    M = len(words)
    edges = 0
    for i in range(M):
        wi = words[i]
        for j in range(i + 1, M):
            wj = words[j]
            ok = False
            for k in range(d):
                diff = abs(wi[k] - wj[k])
                cd = diff if diff <= 3 else 7 - diff
                if cd >= 2:
                    ok = True
                    break
            if not ok:
                edges += 1
    print(f"[ZERO-FLOAT CHECK] {path}: d={d}, M={M}, edges={edges}")
    return edges == 0, M


def analyze_cloud(path, d, kmax=3, top_k=20):
    pts = np.loadtxt(path)
    if pts.ndim == 1:
        pts = pts.reshape(1, d)
    M, d_file = pts.shape
    assert d_file == d

    # 1. Exact continuous distances
    diffs = pts[:, None, :] - pts[None, :, :]
    diffs = np.abs(diffs)
    diffs = np.minimum(diffs, 7.0 - diffs)
    linf = diffs.max(axis=2)
    np.fill_diagonal(linf, 10.0)
    min_d = float(linf.min())
    ov_20 = int((linf < 2.0).sum() // 2)
    ov_195 = int((linf < 1.95).sum() // 2)
    ov_185 = int((linf < 1.85).sum() // 2)
    print(f"[CONT STATS] {path}: d={d}, M={M}, min_d={min_d:.6f}, ov(<2.0)={ov_20}, ov(<1.95)={ov_195}, ov(<1.85)={ov_185}")

    # 2. Fourier Bragg spectrum over k in [-kmax, kmax]^d \ {0}
    # Use symmetry F(-k) = conj(F(k)) so first nonzero entry > 0
    rng_k = list(range(-kmax, kmax + 1))
    k_vecs = []
    for k in itertools.product(rng_k, repeat=d):
        for c in k:
            if c > 0:
                k_vecs.append(k)
                break
            elif c < 0:
                break
    k_arr = np.array(k_vecs, dtype=np.float64)
    # Chunked matrix multiply to keep memory low
    amps = np.empty(len(k_arr), dtype=np.float64)
    bs = 4096
    scale = 2.0 * math.pi / 7.0
    for s in range(0, len(k_arr), bs):
        kb = k_arr[s : s + bs]
        phases = scale * (kb @ pts.T)
        re = np.cos(phases).sum(axis=1)
        im = np.sin(phases).sum(axis=1)
        amps[s : s + bs] = np.sqrt(re * re + im * im) / M

    order = np.argsort(-amps)
    print(f"[BRAGG TOP {top_k}] (k in [-{kmax},{kmax}]^{d}, |F(k)|/M):")
    for idx in order[:top_k]:
        kv = [int(x) for x in k_arr[idx]]
        print(f"  k={kv}  |F(k)|/M={amps[idx]:.5f}  P={amps[idx]**2:.5f}")

    # 3. Empirical near-translation symmetries from pairwise difference vectors
    # Sample up to 64 anchor points i, compute differences pts[j] - pts[i] mod 7,
    # quantize to 0.05 grid to find translation candidates, then refine exact overlap.
    n_anch = min(M, 32)
    cand_counts = {}
    for i in range(n_anch):
        dv = np.mod(pts - pts[i], 7.0)
        q = np.round(dv * 20.0).astype(int) % 140
        for row in q:
            key = tuple(int(x) for x in row)
            if any(x != 0 for x in key):
                cand_counts[key] = cand_counts.get(key, 0) + 1
    top_cands = sorted(cand_counts.items(), key=lambda kv: -kv[1])[:25]
    print("[EMPIRICAL TRANSLATIONS] top quantized difference shifts (tol=0.15):")
    shown = 0
    used = []
    for key, _ in top_cands:
        v = np.array(key, dtype=np.float64) / 20.0
        # Deduplicate modulo 0.25 torus distance
        dup = False
        for u in used:
            du = np.abs(v - u)
            du = np.minimum(du, 7.0 - du)
            if du.max() < 0.25:
                dup = True
                break
        if dup:
            continue
        used.append(v)
        shifted = np.mod(pts + v, 7.0)
        # Nearest neighbor distance from shifted to pts
        sd = np.abs(shifted[:, None, :] - pts[None, :, :])
        sd = np.minimum(sd, 7.0 - sd).max(axis=2)
        nn = sd.min(axis=1)
        match_frac = float((nn < 0.15).mean())
        mean_nn = float(nn.mean())
        print(f"  v=[{', '.join(f'{x:.2f}' for x in v)}]  match(<0.15)={match_frac:.3f}  mean_nn={mean_nn:.4f}")
        shown += 1
        if shown >= 10:
            break


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cloud", type=str, default="")
    ap.add_argument("--witness", type=str, default="")
    ap.add_argument("--dim", type=int, required=True)
    ap.add_argument("--kmax", type=int, default=3)
    args = ap.parse_args()
    if args.witness:
        verify_discrete_zero_float(args.witness, args.dim)
    if args.cloud:
        analyze_cloud(args.cloud, args.dim, kmax=args.kmax)
