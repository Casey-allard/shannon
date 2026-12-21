#!/usr/bin/env python3
"""Probe 3: pairwise spectral-split orthogonalisation (block-coordinate AP)."""
from __future__ import annotations

import json
import os
import sys
import time

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import apdr_lib as L  # noqa: E402

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
R2 = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents")
SEEDS = {
    "r5": os.path.join(R2, "lq-p4l-w08/outputs/improved/w05_r5_cplx.npz"),
    "r16_gc": os.path.join(AGENT, "outputs/seeds/gc_r16_d4.npz"),
}


def spectral_split(A, B):
    """One approximate nearest orthogonal PSD pair via eigenbasis of A+B.

    A,B: (...,r,r) Hermitian PSD.
    Returns A',B' supported on disjoint eigen-directions of A+B.
    """
    S = A + B
    w, V = np.linalg.eigh(L.herm(S))
    Vh = np.swapaxes(V.conj(), -1, -2)
    # diagonal elements of A,B in basis V
    a = np.real(np.einsum("...ik,...ij,...jk->...k", Vh, A, V))
    b = np.real(np.einsum("...ik,...ij,...jk->...k", Vh, B, V))
    ap = np.clip(a - b, 0.0, None)
    bp = np.clip(b - a, 0.0, None)
    Ap = (V * ap[..., None, :]) @ Vh
    Bp = (V * bp[..., None, :]) @ Vh
    return L.herm(Ap), L.herm(Bp)


def pairwise_sweep(B, eta=1.0, msg_pairs=None, shifts=None):
    """Gauss-Seidel block-coordinate pairwise spectral-split sweep."""
    B = B.copy()
    m, nv, r, _ = B.shape
    if msg_pairs is None:
        msg_pairs = [(i, j) for i in range(m) for j in range(i + 1, m)]
    if shifts is None:
        shifts = list(range(9))
    for (i, j) in msg_pairs:
        for sh in shifts:
            idx = L.NB[:, sh]
            A = B[i]
            Bm = B[j][idx]
            Ap, Bp = spectral_split(A, Bm)
            if eta < 1.0:
                Ap = (1 - eta) * A + eta * Ap
                Bp = (1 - eta) * Bm + eta * Bp
            B[i] = Ap
            # assign back; idx is a permutation
            Bj = B[j]
            Bj[idx] = Bp
            B[j] = Bj
    return L.herm(B)


def clean_eval(B, cleanup=2):
    Bc, rho = L.proj_Q(B, iters=cleanup, affine="scale")
    cross = L.fast_cross(Bc)
    S = Bc.sum(axis=1)
    sumres = float(np.max(np.abs(S - rho[None])))
    return max(cross, sumres), cross, float(np.min(np.linalg.eigvalsh(L.herm(Bc)))), Bc, rho


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "r5"
    steps = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    z = np.load(SEEDS[which])
    B = z["betas"].copy()
    out = []
    best = (np.inf, None)
    t0 = time.time()
    # optional initial cleanup
    B, _ = L.proj_Q(B, iters=2)
    print("seed", which, "fastcross", L.fast_cross(B), flush=True)
    for k in range(steps):
        B = pairwise_sweep(B, eta=1.0)
        B, _ = L.proj_Q(B, iters=2)
        raw = L.fast_cross(B)
        met, cross, mineig, Bc, rho = clean_eval(B, cleanup=2)
        if met < best[0]:
            best = (met, B.copy())
        out.append({"it": k, "raw": raw, "clean": met, "mineig": mineig, "best": best[0]})
        print(" it=%2d raw=%.4e clean=%.4e mineig=%+.2e best=%.4e (%.1fs)" % (
            k, raw, met, mineig, best[0], time.time() - t0), flush=True)
        if not np.isfinite(met) or raw < 1e-13:
            break
    L.save_arrays(os.path.join(AGENT, "outputs/arrays", "probe3_%s.npz" % which),
                  *L.affine_scale(best[1]))
    with open(os.path.join(AGENT, "outputs", "probe3_%s.json" % which), "w") as fh:
        json.dump({"hist": out, "best": best[0]}, fh, indent=2)
    print("best", best[0], flush=True)


if __name__ == "__main__":
    main()
