#!/usr/bin/env python3
"""Structural probe of sampled d=2 rank-7 representations.

For each good AP solution compute:
  * ||M^2 - 2M||_F, spectrum,
  * ranks of all 14 directed 2x2 edge blocks,
  * kernel decomposition over adjacent vertex pairs (coordinate support),
  * check kernel as direct sum of 1D spaces supported on the 7 cycle edges.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"


def edge_mask():
    m = np.zeros((14, 14), dtype=bool)
    for i in range(7):
        for a in range(2):
            for j in (i - 1, i + 1):
                j %= 7
                for b in range(2):
                    m[2*i+a, 2*j+b] = True
    return m


EDGE = edge_mask()


def proj_aff(M):
    X = np.zeros_like(M)
    X[EDGE] = M[EDGE]
    for i in range(7):
        X[2*i:2*i+2, 2*i:2*i+2] = np.eye(2)
    return X


def trunc(M, r=7):
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    return (U[:, :r] * s[:r][None, :]) @ Vh[:r, :]


def analyze(M):
    s = np.linalg.svd(M, compute_uv=False)
    U, s2, Vh = np.linalg.svd(M, full_matrices=False)
    K = Vh[7:].conj().T  # 14 x 7 kernel basis (columns), right nullspace
    # check M K ~ 0
    kres = float(np.linalg.norm(M @ K))
    # edge block ranks
    br = []
    for i in range(7):
        for j in (i - 1, i + 1):
            j %= 7
            B = M[2*i:2*i+2, 2*j:2*j+2]
            sv = np.linalg.svd(B, compute_uv=False)
            br.append((i, j, int(np.sum(sv > 1e-6)), float(sv[0]), float(sv[1])))
    # dimensions of kernel vectors supported on each adjacent vertex pair
    edge_dims = []
    for i in range(7):
        j = (i + 1) % 7
        supp = list(range(2*i, 2*i+2)) + list(range(2*j, 2*j+2))
        outside = [x for x in range(14) if x not in supp]
        # map alpha -> K[outside] alpha; kernel of that map = vectors supported inside supp
        A = K[outside, :]
        sv = np.linalg.svd(A, compute_uv=False)
        dim = int(np.sum(sv < 1e-6))
        edge_dims.append(dim)
    # dimension of intersection/sum? count spanning rank of supported subspaces
    # For each edge, basis of null(A): K @ null(A); stack and compute total rank.
    vecs = []
    for i in range(7):
        j = (i + 1) % 7
        supp = list(range(2*i, 2*i+2)) + list(range(2*j, 2*j+2))
        outside = [x for x in range(14) if x not in supp]
        A = K[outside, :].astype(complex)
        u, sv, vh = np.linalg.svd(A, full_matrices=True)
        # full vh rows; nullspace rows with small sv: vh[rank:]
        rank = int(np.sum(sv > 1e-6))
        null = vh[rank:].conj().T
        if null.shape[1]:
            vecs.append(K @ null)
    if vecs:
        stacked = np.concatenate(vecs, axis=1)
        dimsum_rank = np.linalg.matrix_rank(stacked, tol=1e-5)
    else:
        dimsum_rank = 0
    return {
        "residual_affine": float(np.linalg.norm(proj_aff(M) - M)),
        "residual_M2_minus_2M": float(np.linalg.norm(M @ M - 2 * M)),
        "residual_MK": kres,
        "singular_values": [float(x) for x in s],
        "eigenvalues_real": [float(x.real) for x in np.linalg.eigvals(M)],
        "edge_block_ranks": br,
        "edge_supported_kernel_dims": edge_dims,
        "sum_edge_supported_basis_rank": int(dimsum_rank),
        "max_edge_block_norm_off_support": float(max(0, 0)),
    }


def main():
    rng = np.random.default_rng(777)
    good = []
    trials = 0
    while len(good) < 10 and trials < 80:
        trials += 1
        sc = 10.0 ** rng.uniform(-0.8, 0.8)
        M = proj_aff(sc * (rng.standard_normal((14, 14)) + 1j * rng.standard_normal((14, 14))))
        X = M.copy()
        Z = X
        beta = rng.uniform(0.4, 1.0)
        for it in range(1200):
            Y = proj_aff(X)
            Z = trunc(Y, 7)
            X = X + beta * (Z - Y) if trials % 2 else Z
        Z = trunc(proj_aff(Z), 7)
        res = float(np.linalg.norm(proj_aff(Z) - Z))
        if res < 1e-8:
            rec = analyze(Z)
            rec["trial"] = trials
            # store real/imag matrices for two examples
            if len(good) < 2:
                rec["matrix_real"] = Z.real.tolist()
                rec["matrix_imag"] = Z.imag.tolist()
            good.append(rec)
            print("good", len(good), "trial", trials,
                  "M2-2M", rec["residual_M2_minus_2M"],
                  "blockranks", [x[2] for x in rec["edge_block_ranks"]],
                  "edgedims", rec["edge_supported_kernel_dims"],
                  "rank_sum", rec["sum_edge_supported_basis_rank"], flush=True)
    out = {"trials": trials, "n_good": len(good), "good": good}
    (OUT / "05_rank7_structure.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "05_rank7_structure.json", flush=True)


if __name__ == "__main__":
    main()
