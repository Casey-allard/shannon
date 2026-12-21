#!/usr/bin/env python3
"""Translation-invariant fractional Haemers d-reps of Q_H via Fourier blocks.

M_{(x),(y)} = B_{y-x} with B_0=I_d, B_s=0 for s not in S0.
The Fourier transform gives 49 small blocks S_chi = I_d + sum_s chi(s) B_s,
rank(M)=sum_chi rank(S_chi).  We minimize sum nuclear norms of S_chi (a convex
relaxation promoting low rank) over the 26 free edge blocks B_s.
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import numpy as np
import cvxpy as cp

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
from qh_common import S0  # noqa: E402


def build_fourier_data(d):
    S = sorted(S0((1, 2, 3)) - {(0, 0)})
    chars = [(a, b) for a in range(7) for b in range(7)]
    # coefficient of B_s in S_chi = exp(2pi i (a*s1+b*s2)/7)
    C = np.zeros((49, len(S)), dtype=complex)
    for k, (a, b) in enumerate(chars):
        for j, s in enumerate(S):
            C[k, j] = np.exp(2j * np.pi * (a * s[0] + b * s[1]) / 7.0)
    return S, chars, C


def solve(d, reweight_rounds=0, solver=cp.SCS):
    S, chars, C = build_fourier_data(d)
    m = len(S)
    # variables: A[j] = Re B_sj, Bv[j]=Im B_sj, each d x d
    A = [cp.Variable((d, d)) for _ in range(m)]
    Bv = [cp.Variable((d, d)) for _ in range(m)]
    # realification of S_chi: [[Ar,-Ai],[Ai,Ar]]
    def S_expr(k):
        Ar = np.eye(d)
        Ai = np.zeros((d, d))
        for j in range(m):
            c = C[k, j]
            Ar = Ar + c.real * A[j] - c.imag * Bv[j]
            Ai = Ai + c.real * Bv[j] + c.imag * A[j]
        return Ar, Ai

    exprs = [S_expr(k) for k in range(49)]
    blocks = []
    cons = []
    weights = [1.0] * 49
    for k in range(49):
        Ar, Ai = exprs[k]
        R = cp.bmat([[Ar, -Ai], [Ai, Ar]])
        blocks.append(R)
    obj = cp.sum([cp.normNuc(blocks[k]) for k in range(49)])
    prob = cp.Problem(cp.Minimize(obj), [])
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if solver == cp.SCS:
            prob.solve(solver=cp.SCS, max_iters=15000, eps=1e-6, verbose=False)
        else:
            prob.solve(solver=solver, verbose=False)
    print("d", d, "status", prob.status, "nuc obj", prob.value, flush=True)
    # extract blocks, real/imag matrices, ranks
    B_re = [np.array(v.value, dtype=float) for v in A]
    B_im = [np.array(v.value, dtype=float) for v in Bv]
    Bc = [(B_re[j] + 1j * B_im[j]) for j in range(m)]
    ranks = []
    sblocks = []
    for k in range(49):
        Sm = np.eye(d, dtype=complex)
        for j in range(m):
            Sm = Sm + C[k, j] * Bc[j]
        sblocks.append(Sm)
        sv = np.linalg.svd(Sm, compute_uv=False)
        ranks.append(int(np.sum(sv > 1e-5)))
    rank_sum = int(sum(ranks))
    # verify M fitting by reconstructing edges/diagonal
    B_all = { (0,0): np.eye(d, dtype=complex) }
    for j, s in enumerate(S):
        B_all[s] = Bc[j]
    nonedges_ok = True
    # Fourier inversion check
    inv_err = 0.0
    for a in range(7):
        for B in range(7):
            Mblock = np.zeros((d, d), dtype=complex)
            for j, s in enumerate(S):
                Mblock += np.exp(-2j * np.pi * (a * s[0] + B * s[1]) / 7.0) * Bc[j]
            # coefficient should be zero (nonedge difference), because all nonedges
            # are differences outside S0, not these (a,B) directly; spectral check
            # rather reconstruct B_s via inverse DFT
            pass
    # inverse DFT to check B_0 and B_s outside S0 vanish
    B_rec = {}
    for x in range(7):
        for y in range(7):
            val = np.zeros((d, d), dtype=complex)
            for k, (a, b) in enumerate(chars):
                val += np.exp(-2j * np.pi * (a * x + b * y) / 7.0) * sblocks[k]
            val /= 49.0
            B_rec[(x, y)] = val
    zeros = max(np.linalg.norm(B_rec[(x, y)]) for x in range(7) for y in range(7)
                if (x, y) not in S0((1, 2, 3)) )
    diag_err = np.linalg.norm(B_rec[(0, 0)] - np.eye(d))
    print("rank sum", rank_sum, "rank/d", rank_sum / d, "ranks", ranks,
          "nonedge zero err", zeros, "diag err", diag_err, flush=True)
    return {
        "d": d, "status": prob.status, "nuclear_objective": None if prob.value is None else float(prob.value),
        "ranks": ranks, "rank_sum": rank_sum, "rank_over_d": rank_sum / d,
        "nonedge_zero_error": float(zeros), "diag_error": float(diag_err),
        "singular_values_per_chi": [list(map(float, np.linalg.svd(sb, compute_uv=False))) for sb in sblocks],
        "B_edge_real": [x.tolist() for x in B_re],
        "B_edge_imag": [x.tolist() for x in B_im],
    }


def main():
    out = {}
    for d in (2, 3):
        out[str(d)] = solve(d)
    (OUT / "04_qh_fourier_fractional.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "04_qh_fourier_fractional.json", flush=True)


if __name__ == "__main__":
    main()
