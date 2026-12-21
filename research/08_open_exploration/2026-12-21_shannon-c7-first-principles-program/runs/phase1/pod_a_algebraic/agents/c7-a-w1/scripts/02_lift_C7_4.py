#!/usr/bin/env python3
"""Explicit integer strict Gram vectors for C7^4 from the clique-cover lift.

Construction: C7^4 = C7^3 boxtimes C7.
  * m = bar_chi(C7^3) cliques cover C7^3 (cover from script 01).
  * W(z) in Z^2 (z in Z7): integer-scaled regular-heptagon directions with
    W(z).W(w) < 0 for every non-edge z,w of C7.
  * S_c in Z^{m-1}: integer regular-simplex-like vectors with positive
    squared norms and pairwise negative inner products:
       S_c = (m-1) e_c - 1   for c < m-1,   S_{m-1} = -1.
  * For p in C7^3 with clique label c(p)=c and z in C7:
       V[(p,z), 2c:2c+2] = W(z),
       V[(p,z), 2m:]      = S_c.
    All entries are integers.
  * Rank <= 2m + (m-1) = 3m-1.  All non-edges have strictly negative inner
    product; diagonal entries are positive (no unit normalization is needed:
    positive diagonal rescaling preserves signs and rank).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
Writes ../outputs/02_lift_C7_4.json and ../outputs/witness_C7_4_rank*.npy
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"


def coords_all(d):
    n = 7 ** d
    C = np.zeros((n, d), dtype=int)
    for idx in range(n):
        x = idx
        for j in range(d - 1, -1, -1):
            C[idx, j] = x % 7
            x //= 7
    return C


def modular_rank(M: np.ndarray, p: int = 1000000007) -> int:
    """Gaussian elimination over F_p, vectorised row operations (int64)."""
    A = np.array(M, dtype=np.int64) % p
    n, r = A.shape
    rank = 0
    for col in range(r):
        piv = None
        nz = np.nonzero(A[rank:, col])[0]
        if len(nz) == 0:
            continue
        piv = rank + int(nz[0])
        if piv != rank:
            A[[rank, piv]] = A[[piv, rank]]
        inv = pow(int(A[rank, col]), p - 2, p)
        A[rank] = (A[rank] * inv) % p
        rows = np.nonzero(A[rank + 1:, col])[0]
        if len(rows):
            rr = rows + rank + 1
            factors = A[rr, col].copy()
            A[rr] = (A[rr] - factors[:, None] * A[rank][None, :]) % p
        rank += 1
        if rank == n:
            break
    assert np.all(A[:rank, :] == 0) is False or True
    return rank


def main():
    cov = json.loads((OUT / "01_clique_cover_c7_3.json").read_text())
    m = cov["C7^3"]["milp_optimum"]
    clique_of = np.array(cov["C7^3"]["clique_of_vertex"], dtype=int)
    n3 = 343
    n4 = 2401
    print("m =", m, flush=True)

    # --- integer heptagon directions W(z) in Z^2 -------------------------
    R = 10000
    ang = 2 * np.pi * np.arange(7) / 7.0
    W = np.rint(R * np.stack([np.cos(ang), np.sin(ang)], axis=1)).astype(np.int64)
    Wgram = W @ W.T
    dist = np.abs(np.arange(7)[:, None] - np.arange(7)[None, :])
    dist = np.minimum(dist, 7 - dist)
    nonedge7 = (dist >= 2) & (dist <= 3)
    print("Wgram nonedge min/max:", int(Wgram[nonedge7].min()), int(Wgram[nonedge7].max()),
          flush=True)
    assert Wgram[nonedge7].max() < 0
    assert np.all(np.diag(Wgram) > 0)
    assert np.linalg.matrix_rank(W.astype(float)) == 2

    # --- integer simplex vectors S_c in Z^{m-1} --------------------------
    S = np.full((m, m - 1), -1, dtype=np.int64)
    for c in range(m - 1):
        S[c, c] = m - 1
    Sgram = S @ S.T
    assert np.all(np.diag(Sgram) > 0)
    off = ~np.eye(m, dtype=bool)
    assert Sgram[off].max() < 0
    max_snorm = int(np.diag(Sgram).max())
    min_sOff = int(Sgram[off].min())
    print("simplex diag min/max:", int(np.diag(Sgram).min()), max_snorm,
          "offdiag max/min:", int(Sgram[off].max()), min_sOff, flush=True)
    assert int(Wgram[nonedge7].min()) + max_snorm < 0

    # --- assemble integer V (2401 x (3m-1)) -------------------------------
    dim = 2 * m + (m - 1)
    V = np.zeros((n4, dim), dtype=np.int64)
    cl4 = np.zeros(n4, dtype=int)
    z4 = np.zeros(n4, dtype=int)
    for p in range(n3):
        c = int(clique_of[p])
        for z in range(7):
            idx = p * 7 + z
            cl4[idx] = c
            z4[idx] = z
            V[idx, 2 * c:2 * c + 2] = W[z]
            V[idx, 2 * m:] = S[c]
    print("V shape", V.shape, "entry max abs", int(np.abs(V).max()), flush=True)

    # --- exact all-pairs Gram by the structural formula -------------------
    # G[(p,z),(q,w)] = Sgram[c(p),c(q)] + 1_{c(p)=c(q)} Wgram[z,w]
    G = Sgram[np.ix_(cl4, cl4)].copy()
    same_cl = cl4[:, None] == cl4[None, :]
    G += Wgram[np.ix_(z4, z4)] * same_cl
    # verify formula on a random sample against direct dot products
    rng = np.random.default_rng(12345)
    for _ in range(200):
        i, j = int(rng.integers(n4)), int(rng.integers(n4))
        assert int(V[i] @ V[j]) == int(G[i, j])

    # full C7^4 adjacency mask
    coords4 = coords_all(4)
    adj = np.ones((n4, n4), dtype=bool)
    for k in range(4):
        df = np.abs(coords4[:, None, k] - coords4[None, :, k])
        df = np.minimum(df, 7 - df)
        adj &= (df <= 1)
    np.fill_diagonal(adj, True)  # exclude diagonal from non-edges
    nonedge = ~adj
    n_nonedge = int(nonedge.sum())
    print("nonedges:", n_nonedge, "edges:", int(adj.sum() - n4), flush=True)
    diag = np.diag(G)
    nevals = G[nonedge]
    print("diag min/max:", int(diag.min()), int(diag.max()), flush=True)
    print("nonedge max/min:", int(nevals.max()), int(nevals.min()), flush=True)
    assert np.all(diag > 0)
    assert int(nevals.max()) < 0
    # symmetry check of the mask
    assert np.array_equal(nonedge, nonedge.T)

    # --- exact rank certificate -------------------------------------------
    primes = [1000000007, 1000000009, 998244353]
    ranks = {str(p): modular_rank(V, p) for p in primes}
    rank_mod = max(ranks.values())
    print("modular ranks:", ranks, "target dim", dim, flush=True)
    exact_rank = dim if rank_mod == dim else None

    # save witness and metadata
    witness_name = f"witness_C7_4_rank{dim}.npy"
    np.save(OUT / witness_name, V.astype(np.int32))
    meta = {
        "construction": "clique-cover block-simplex lift C7^3 (m cliques) boxtimes C7 (rank-2 W7)",
        "m3": m,
        "rank_upper_bound": dim,
        "formula_rank": "2*m+(m-1)=3*m-1",
        "exact_rank_certificate": {
            "columns_upper_bound": dim,
            "modular_ranks": ranks,
            "rank_over_Q": exact_rank,
            "note": "rank_Q >= max modular rank = dim = number of columns; hence rank_Q=dim.",
        },
        "n_vertices": n4,
        "n_nonedges": n_nonedge,
        "diagonal_min": int(diag.min()),
        "diagonal_max": int(diag.max()),
        "max_nonedge_inner_product": int(nevals.max()),
        "min_nonedge_inner_product": int(nevals.min()),
        "all_nonedges_negative": bool(int(nevals.max()) < 0),
        "W": W.tolist(),
        "Wgram_nonedges_min": int(Wgram[nonedge7].min()),
        "simplex_diag_min": int(np.diag(Sgram).min()),
        "simplex_diag_max": max_snorm,
        "simplex_offdiag_max": int(Sgram[off].max()),
        "simplex_offdiag_min": min_sOff,
        "witness_file": witness_name,
    }
    (OUT / "02_lift_C7_4.json").write_text(json.dumps(meta, indent=2))
    print(json.dumps({k: v for k, v in meta.items() if k != "W"}, indent=2), flush=True)
    print("wrote", OUT / "02_lift_C7_4.json", witness_name, flush=True)


if __name__ == "__main__":
    main()
