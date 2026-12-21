#!/usr/bin/env python3
"""Alternate block-simplex lift C7^2 boxtimes C7^2 with rank 153 and truncations.

Uses the 14-clique cover of C7^2 (from script 01) and the certified rank-10
witness for C7^2 (read-only prior Stage-18 file).  The lift has rank
14*10+13=153 and is a valid strict Gram for C7^4.  We compare its top-k
spectral truncations with those of the rank-146 lift.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
Writes ../outputs/06_alt_lift_153.json
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]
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
    cov = json.loads((OUT / "01_clique_cover_c7_3.json").read_text())
    m = cov["C7^2"]["milp_optimum"]
    cl = np.array(cov["C7^2"]["clique_of_vertex"], dtype=int)
    path = ROOT / "research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/checks/witness_c7sq_signrank_r10_verified.json"
    W = np.array(json.loads(path.read_text())["vectors"], dtype=np.float64)  # 49x10
    s10 = W.shape[1]
    # scale W rows to unit (positive scaling preserves signs)
    Wn = W / np.linalg.norm(W, axis=1, keepdims=True)

    # integer simplex vectors for m=14
    S = np.full((m, m - 1), -1, dtype=np.float64)
    for c in range(m - 1):
        S[c, c] = m - 1
    Sgram = S @ S.T
    maxnorm = float(np.diag(Sgram).max())
    # C7^2 witness margin
    C2 = coords_all(2)
    adj2 = np.ones((49, 49), dtype=bool)
    for k in range(2):
        df = np.abs(C2[:, None, k] - C2[None, :, k])
        df = np.minimum(df, 7 - df)
        adj2 &= (df <= 1)
    np.fill_diagonal(adj2, True)
    ne2 = ~adj2
    Wgram = Wn @ Wn.T
    mn = float(Wgram[ne2].max())  # closest to zero among negative non-edge entries
    print("m", m, "W nonedge min", mn, "max simplex norm", maxnorm, flush=True)
    beta = math.sqrt(min(0.5, 0.5 * (-mn) / maxnorm))
    print("beta", beta, flush=True)
    dim = m * s10 + (m - 1)
    V = np.zeros((N, dim), dtype=np.float64)
    # vertex index (p,q): p first C7^2 (49), q second (49) -> p*49+q
    for p in range(49):
        c = int(cl[p])
        for q in range(49):
            idx = p * 49 + q
            V[idx, c * s10:(c + 1) * s10] = Wn[q]
            V[idx, m * s10:] = beta * S[c]
    # verify all nonedges of C7^4
    C4 = coords_all(4)
    adj = np.ones((N, N), dtype=bool)
    for k in range(4):
        df = np.abs(C4[:, None, k] - C4[None, :, k])
        df = np.minimum(df, 7 - df)
        adj &= (df <= 1)
    np.fill_diagonal(adj, True)
    ne = ~adj
    G = V @ V.T
    print("V153 diag", G.diagonal().min(), G.diagonal().max(),
          "max_nonedge", G[ne].max(), "min_nonedge", G[ne].min(), flush=True)
    assert G[ne].max() < 0
    np.save(OUT / "alt_lift_C7_4_rank153.npy", V.astype(np.float32))

    # spectral truncations
    U, s, Vt = np.linalg.svd(V, full_matrices=False)
    print("s top/bottom", s[0], s[-1], "rank", int(np.sum(s > 1e-8)), flush=True)
    ks = [153, 152, 150, 148, 146, 145, 140, 135, 130, 128, 125, 122, 120, 118, 115, 112, 110, 107]
    res = {}
    Gk = np.zeros((N, N))
    for i in range(len(s)):
        u = U[:, i]
        Gk += (s[i] ** 2) * np.outer(u, u)
        k = i + 1
        if k in ks:
            Vk = Gk.copy()
            diag = np.diag(Vk)
            # row-normalized Gram signs: max raw is enough for sign, also normalize
            normalized = Vk / np.sqrt(np.maximum(diag[:, None] * diag[None, :], 1e-300))
            res[str(k)] = {
                "k": k,
                "max_nonedge_raw": float(Gk[ne].max()),
                "max_nonedge_normalized": float(normalized[ne].max()),
                "n_positive_ordered": int(np.sum(Gk[ne] > 0)),
                "strict": bool(Gk[ne].max() < 0),
            }
            print(k, res[str(k)], flush=True)
            if k in (120, 140):
                Vkf = U[:, :k] * s[:k][None, :]
                np.save(OUT / f"alt_trunc_V_k{k}.npy", Vkf.astype(np.float32))
    (OUT / "06_alt_lift_153.json").write_text(json.dumps({
        "m14": m, "rank": dim, "beta": beta,
        "seed_witness": str(path),
        "W_nonedges_min": mn,
        "truncations": res,
    }, indent=2))
    print("wrote", OUT / "06_alt_lift_153.json", flush=True)


if __name__ == "__main__":
    main()
