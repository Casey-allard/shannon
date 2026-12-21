#!/usr/bin/env python3
"""Inspect prior approximate rank-7 d=2 representation and baseline blocks."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[6] if len(HERE.parents) > 6 else None
# robust locate campaign: .../runs/phase2/pod_a_algebraic/agents/c7-a-w1/scripts
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]
PRIOR = CAMPAIGN / "runs/phase0/pod_a_algebraic/agents/c7-a-w4/outputs"


def main():
    path = PRIOR / "block_representation_probe_C7_d2_r7_M.npy"
    M = np.load(path)
    print("M shape", M.shape, "dtype", M.dtype, flush=True)
    s = np.linalg.svd(M, compute_uv=False)
    ev = np.linalg.eigvals(M)
    print("singular values:", s)
    print("eigenvalues:", np.array2string(ev, precision=4, max_line_width=200))
    print("trace", np.trace(M), "rank", np.linalg.matrix_rank(M, tol=1e-5))
    # block constraints residuals: diag blocks vs I, nonedge blocks vs 0
    for i in range(7):
        B = M[2*i:2*i+2, 2*i:2*i+2]
        print("diag", i, "dev from I", np.linalg.norm(B - np.eye(2)))
    # build C7^2 block adjacency mask: blocks i,j nonzero allowed if cyclic dist <=1 (including diag)
    # off-diagonal nonedges
    mx = 0.0
    for i in range(7):
        for j in range(7):
            d = min(abs(i - j), 7 - abs(i - j))
            if d >= 2:
                mx = max(mx, np.linalg.norm(M[2*i:2*i+2, 2*j:2*j+2]))
    print("max nonedge block norm", mx)
    # N7 baseline
    N = np.zeros((14, 14), dtype=complex)
    for i in range(7):
        P = [(i, 0), ((i + 1) % 7, 1)]
        for a in P:
            for b in P:
                N[2*a[0]+a[1], 2*b[0]+b[1]] += 1
    print("N7 trace", np.trace(N), "eig", np.linalg.eigvals(N))
    # scores
    for p in (0.005, 0.02, 0.05, 0.1, 0.2, 0.5):
        def score(S):
            return float(np.sum(np.where(S > 1e-12, S, 0.0) ** p) / 2)
        print("p", p, "prior M score", score(s), "N7", score(np.linalg.svd(N, compute_uv=False)))


if __name__ == "__main__":
    main()
