#!/usr/bin/env python3
"""Sweep relative block/simplex scaling before rank-120 spectral truncation.

V146 has 2m=98 block columns (W part) and m-1=48 simplex columns.  We scale
the block columns by t (simplex fixed at 1), verify the full rank-146 lift
stays strict, then test top-120 spectral truncation quality.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
Writes ../outputs/07_scale_sweep.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
N = 2401
NB = 2 * 49  # block columns


def coords_all(d):
    C = np.zeros((7 ** d, d), dtype=int)
    for idx in range(7 ** d):
        x = idx
        for j in range(d - 1, -1, -1):
            C[idx, j] = x % 7
            x //= 7
    return C


def main():
    V0 = np.load(OUT / "witness_C7_4_rank146.npy").astype(np.float64)
    C = coords_all(4)
    adj = np.ones((N, N), dtype=bool)
    for k in range(4):
        df = np.abs(C[:, None, k] - C[None, :, k])
        df = np.minimum(df, 7 - df)
        adj &= (df <= 1)
    np.fill_diagonal(adj, True)
    ne = ~adj
    print("nb", NB, "nonedge ordered", int(ne.sum()), flush=True)

    ts = [0.0105, 0.011, 0.012, 0.015, 0.02, 0.03, 0.05, 0.08, 0.12, 0.2, 0.4, 0.7, 1.0, 2.0, 5.0, 20.0]
    out = {}
    for t in ts:
        V = V0.copy()
        V[:, :NB] *= t
        # full lift stats
        G = V @ V.T
        md = float(G[ne].max())
        if md >= 0:
            out[str(t)] = {"full_lift_max_nonedge": md, "valid_lift": False}
            print(t, "INVALID full lift", md, flush=True)
            continue
        diag = G.diagonal()
        U, s, Vt = np.linalg.svd(V, full_matrices=False)
        for k in (120, 128, 115):
            Vk = U[:, :k] * s[:k][None, :]
            # avoid full Gram for all k? build
            Gk = Vk @ Vk.T
            dk = Gk.diagonal()
            normalized = Gk / np.sqrt(dk[:, None] * dk[None, :])
            out.setdefault(str(t), {})[f"k{k}"] = {
                "full_lift_max_nonedge": md,
                "max_nonedge_raw": float(Gk[ne].max()),
                "max_nonedge_normalized": float(normalized[ne].max()),
                "n_positive_ordered": int(np.sum(Gk[ne] > 0)),
                "n_positive_unordered": int(np.sum(Gk[np.triu(ne, 1)] > 0)),
                "min_singular": float(s[k-1]),
                "ratio_to_prev": float(s[k-1] / s[0]),
            }
        print(t, out[str(t)]["k120"], "k115max", out[str(t)]["k115"]["max_nonedge_normalized"], flush=True)
    (OUT / "07_scale_sweep.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "07_scale_sweep.json", flush=True)


if __name__ == "__main__":
    main()
