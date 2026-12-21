#!/usr/bin/env python3
"""Local landscape of P_k(M) around the identity representation and scalar-tI family."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"


def path_blocks():
    return [(i, (i + 1) % 7) for i in range(7)] + [(i, (i - 1) % 7) for i in range(7)]


POS = path_blocks()


def make_M(d, blocks):
    M = np.zeros((7 * d, 7 * d), dtype=complex)
    for i in range(7):
        M[d*i:d*i+d, d*i:d*i+d] = np.eye(d)
    for (i, j), B in zip(POS, blocks):
        M[d*i:d*i+d, d*j:d*j+d] = B
    return M


def top_product(M, k):
    s = np.linalg.svd(M, compute_uv=False)
    top = np.sort(s)[::-1][:k]
    if np.any(top <= 1e-14):
        return 0.0
    return float(np.prod(top))


def score_gp(M, d, p):
    s = np.linalg.svd(M, compute_uv=False)
    return float(np.sum(np.where(s > 1e-12, s, 0.0) ** p) / d)


def main():
    rng = np.random.default_rng(555)
    out = {"d2_identity_perturbations": {}, "scalar_tI_d2": {}, "scalar_tI_d3": {}}
    # random perturbations of identity, d=2
    for eps in (1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0):
        mn = 1e9; mx = 0.0
        for _ in range(200):
            blocks = []
            for _ in POS:
                blocks.append(eps * (rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))) / 2)
            M = make_M(2, blocks)
            P = top_product(M, 7)
            mn = min(mn, P); mx = max(mx, P)
        out["d2_identity_perturbations"][str(eps)] = {"min_P": mn, "max_P": mx}
        print("eps", eps, "min", mn, "max", mx, flush=True)
    # scalar tI family: M=I + t A(C7) otimes I2
    A = np.zeros((7, 7))
    for i in range(7):
        A[i, (i + 1) % 7] = A[(i + 1) % 7, i] = 1
    Mbase = np.kron(A, np.eye(2))
    best = (1e9, None)
    for t in np.linspace(-2.0, 2.0, 2001):
        M = np.eye(14) + t * Mbase
        P = top_product(M, 7)
        if P < best[0]:
            best = (P, float(t))
    out["scalar_tI_d2"] = {"min_P": best[0], "t": best[1],
                           "G_p_at_min": {str(p): score_gp(np.eye(14) + best[1] * Mbase, 2, p)
                                          for p in (0.005, 0.02, 0.05, 0.1, 0.12)}}
    print("scalar tI d2 min P", best, flush=True)
    # scalar tI d3
    Mbase3 = np.kron(A, np.eye(3))
    best3 = (1e9, None)
    for t in np.linspace(-2.0, 2.0, 801):
        M = np.eye(21) + t * Mbase3
        P = top_product(M, 11)
        if P < best3[0]:
            best3 = (P, float(t))
    out["scalar_tI_d3"] = {"min_P": best3[0], "t": best3[1]}
    print("scalar tI d3 min P", best3, flush=True)
    (OUT / "02_identity_landscape.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "02_identity_landscape.json")


if __name__ == "__main__":
    main()
