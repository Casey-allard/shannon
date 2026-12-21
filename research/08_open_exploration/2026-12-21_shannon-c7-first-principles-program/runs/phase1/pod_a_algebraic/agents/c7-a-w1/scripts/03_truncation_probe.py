#!/usr/bin/env python3
"""Probe spectral truncations of the rank-146 C7^4 lift witness.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
Writes ../outputs/03_truncation_probe.json and best truncated features .npy
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
N = 2401


def coords_all(d):
    C = np.zeros((7 ** d, d), dtype=int)
    for idx in range(7 ** d):
        x = idx
        for j in range(d - 1, -1, -1):
            C[idx, j] = x % 7
            x //= 7
    return C


def main():
    V = np.load(OUT / "witness_C7_4_rank146.npy").astype(np.float64)
    print("V", V.shape, flush=True)

    C = coords_all(4)
    adj = np.ones((N, N), dtype=bool)
    for k in range(4):
        df = np.abs(C[:, None, k] - C[None, :, k])
        df = np.minimum(df, 7 - df)
        adj &= (df <= 1)
    np.fill_diagonal(adj, True)
    nonedge = ~adj
    print("nonedge ordered count", int(nonedge.sum()), flush=True)

    U, s, Vt = np.linalg.svd(V, full_matrices=False)
    print("singular values top/bottom", s[0], s[-1], "rank", np.sum(s > 1e-8), flush=True)

    ks = [146, 145, 144, 143, 142, 140, 138, 135, 132, 130, 128, 125, 122, 120, 118, 115, 112, 110, 108, 107]
    results = {}
    G = np.zeros((N, N), dtype=np.float64)
    for i in range(len(s)):
        u = U[:, i]
        G += (s[i] ** 2) * np.outer(u, u)
        k = i + 1
        if k in ks:
            diag = np.diag(G)
            md = float(G[nonedge].max())
            mind = float(G[nonedge].min())
            results[str(k)] = {
                "k": k,
                "diag_min": float(diag.min()),
                "diag_max": float(diag.max()),
                "max_nonedge_raw": md,
                "min_nonedge_raw": mind,
                "max_nonedge_normalized": md / float(diag.min()) if diag.min() > 0 else None,
                "strict_negative_raw": bool(md < 0),
            }
            print(k, results[str(k)], flush=True)
            if k in (128, 120, 115, 110):
                Vk = U[:, :k] * s[:k][None, :]
                np.save(OUT / f"trunc_V_C7_4_k{k}.npy", Vk.astype(np.float32))
    (OUT / "03_truncation_probe.json").write_text(json.dumps(results, indent=2))
    print("wrote", OUT / "03_truncation_probe.json", flush=True)


if __name__ == "__main__":
    main()
