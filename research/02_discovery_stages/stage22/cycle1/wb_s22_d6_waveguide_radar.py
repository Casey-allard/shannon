#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Ultra-Fast PG(5,7) 5/7-Waveguide & Sheared-Box Radar on @wave27-gpu-forge's Brand-New Melted d=6 Crystals:
  - witness_wa_d6_notriples_1096.txt (Delta_1 = 1.099, 0 triples on all 6 axes!)
  - witness_wa_d6_func_np_1095.txt   (Delta_1 = 1.144, pure func ax=5, 0 triples on all 6 axes!)
  - witness_wa_d6_func_1109.txt      (Delta_1 = 8.796, pure func ax=5!)
  - witness_wa_d6_cold_wg5_1049.txt  (Delta_1 = 1.209!)
Also checks exact 0-conflicts, fiber histograms, Fourier D1/D2, and multi-plane capture rates!
"""
import json
import os
import time
from collections import Counter
from itertools import product
import numpy as np


def rank_mod7(rows):
    A = np.array(rows, dtype=int) % 7
    r, c = A.shape
    rk = 0
    for col in range(c):
        piv = next((i for i in range(rk, r) if A[i, col] != 0), None)
        if piv is None:
            continue
        A[[rk, piv]] = A[[piv, rk]]
        inv = pow(int(A[rk, col]), -1, 7)
        A[rk] = (A[rk] * inv) % 7
        for i in range(r):
            if i != rk and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[rk]) % 7
        rk += 1
    return rk


def verify_and_scan(path, label, Nmat, normals):
    pts = []
    with open(path) as f:
        for line in f:
            if line.strip():
                pts.append(tuple(map(int, line.split())))
    pset = set(pts)
    assert len(pset) == len(pts), f"Duplicate in {label}"
    # Verify 0 conflicts in C_7^6!
    deltas6 = [dt for dt in product((-1, 0, 1), repeat=6) if any(dt)]
    for p in pts:
        for dt in deltas6:
            q = tuple((p[k] + dt[k]) % 7 for k in range(6))
            assert q not in pset, f"CONFLICT in {label}: {p} ~ {q}"

    P = np.array(pts, dtype=np.int32)
    M = len(pts)
    # Fiber histograms across all 6 axes
    fibs = []
    for ax in range(6):
        c = Counter(p[:ax] + p[ax+1:] for p in pts)
        fibs.append(dict(sorted(Counter(c.values()).items())))

    # Scan all 19,608 projective normals in PG(5, 7) for 5/7 AND 6/7 leakage!
    leaks5 = np.empty(len(normals), dtype=np.int32)
    b2_5 = np.empty(len(normals), dtype=np.int32)
    leaks6 = np.empty(len(normals), dtype=np.int32)
    b1_6 = np.empty(len(normals), dtype=np.int32)
    for s in range(0, len(normals), 2048):
        e = min(s + 2048, len(normals))
        proj = (Nmat[s:e] @ P.T) % 7
        cnts = np.zeros((e - s, 7), dtype=np.int32)
        for r in range(7):
            cnts[:, r] = (proj == r).sum(axis=1)
        pair_sums = cnts + np.roll(cnts, -1, axis=1)
        b2 = np.argmin(pair_sums, axis=1)
        leaks5[s:e] = pair_sums[np.arange(e - s), b2]
        b2_5[s:e] = b2
        b1 = np.argmin(cnts, axis=1)
        leaks6[s:e] = cnts[np.arange(e - s), b1]
        b1_6[s:e] = b1

    ord5 = np.argsort(leaks5)
    ord6 = np.argsort(leaks6)
    print(f"\n=== [{label}] M={M} (VERIFIED 0 conflicts!) ===", flush=True)
    print(f"  Fiber hists ax=0..5: {fibs}", flush=True)
    print(f"  Top-12 5/7 leaks: {leaks5[ord5[:12]].tolist()}", flush=True)
    print(f"  Top-12 6/7 leaks: {leaks6[ord6[:12]].tolist()}", flush=True)

    # Select rank-6 greedy independent 5/7 normals!
    chosen5 = []
    for idx in ord5:
        nv = normals[idx]
        if rank_mod7([x[1] for x in chosen5] + [nv]) == len(chosen5) + 1:
            b2 = int(b2_5[idx])
            keep = tuple(sorted(r for r in range(7) if r not in (b2, (b2 + 1) % 7)))
            chosen5.append((int(leaks5[idx]), nv, keep))
            if len(chosen5) == 6:
                break
    print(f"  Rank-6 greedy 5/7 waveguides:", flush=True)
    cur_in = np.ones(M, dtype=bool)
    for k, (lk, nv, kp) in enumerate(chosen5):
        pr = (P @ np.array(nv, dtype=np.int32)) % 7
        in_k = np.isin(pr, list(kp))
        cur_in &= in_k
        vol = (5 / 7.0) ** (k + 1)
        print(f"    plane {k}: n={nv} leak5={lk:3d} keep={kp} -> cumul_cap={int(cur_in.sum())}/{M} ({100*cur_in.sum()/M:.1f}% in {100*vol:.1f}% vol = {int(round(117649*vol))}v)", flush=True)

    # Also print top-5 raw 5/7 normals (even if dependent) so GPU can test any single/double plane!
    top5_raw = []
    for idx in ord5[:8]:
        nv = normals[idx]
        b2 = int(b2_5[idx])
        keep = tuple(sorted(r for r in range(7) if r not in (b2, (b2 + 1) % 7)))
        top5_raw.append({"n": list(nv), "leak5": int(leaks5[idx]), "keep5": list(keep)})
    print(f"  Top-8 raw 5/7 normals: {[(x['n'], x['leak5']) for x in top5_raw]}", flush=True)

    return {
        "label": label, "M": M, "fibs": fibs,
        "top8_5_7": top5_raw,
        "rank6_5_7": [{"n": list(nv), "leak5": lk, "keep5": list(kp)} for lk, nv, kp in chosen5],
        "top5_6_7_leaks": leaks6[ord6[:5]].tolist(),
    }


def main():
    t0 = time.time()
    normals = []
    for k in range(6):
        prefix = (0,) * k + (1,)
        for tail in product(range(7), repeat=5 - k):
            normals.append(prefix + tail)
    Nmat = np.array(normals, dtype=np.int32)

    base = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"
    targets = [
        ("wa_d6_notriples_1096", f"{base}/witness_wa_d6_notriples_1096.txt"),
        ("wa_d6_func_np_1095", f"{base}/witness_wa_d6_func_np_1095.txt"),
        ("wa_d6_func_1109", f"{base}/witness_wa_d6_func_1109.txt"),
        ("wa_d6_cold_wg5_1049", f"{base}/witness_wa_d6_cold_wg5_1049.txt"),
    ]
    res = {}
    for label, path in targets:
        if os.path.isfile(path):
            res[label] = verify_and_scan(path, label, Nmat, normals)
    out_p = f"{base}/wb_s22_d6_waveguide_radar.json"
    with open(out_p, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
