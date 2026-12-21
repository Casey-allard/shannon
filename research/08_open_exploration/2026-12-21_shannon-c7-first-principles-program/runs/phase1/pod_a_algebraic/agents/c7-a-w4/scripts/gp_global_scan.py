#!/usr/bin/env python3
"""Broad global Monte-Carlo scan for low G_p d-representations of C7.

Samples:
  * i.i.d. complex Gaussian edge blocks at many scales/spectral radii
  * sparse / {0,+-1} / phase-only blocks
  * block-diagonal similarity transforms D N D^{-1} of the clique witness N
    (D with 2x2 blocks, random complex)
  * perturbations of the clique witness
Evaluates G_p at p grid with exact singular value thresholding, and records
the best candidates found for later L-BFGS-B polishing.
"""
import json
import os
import sys
import numpy as np

OUT = sys.argv[1] if len(sys.argv) > 1 else None
rng = np.random.default_rng(20261221)
PS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.95]


def edges7():
    pairs = []
    for u in range(7):
        for v in [(u + 1) % 7, (u - 1) % 7]:
            pairs.append((u, v))
    return pairs


PAIRS = edges7()


def build(x, d):
    """x: real vector length len(PAIRS)*2*d*d -> nd x nd d-representation."""
    M = np.zeros((7 * d, 7 * d), dtype=complex)
    for v in range(7):
        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    k = 0
    for (u, v) in PAIRS:
        M[u * d:(u + 1) * d, v * d:(v + 1) * d] = \
            (x[k:k + d * d] + 1j * x[k + d * d:k + 2 * d * d]).reshape(d, d)
        k += 2 * d * d
    return M


def encode(M, d):
    xs = []
    for (u, v) in PAIRS:
        blk = M[u * d:(u + 1) * d, v * d:(v + 1) * d]
        xs.extend(blk.real.ravel()); xs.extend(blk.imag.ravel())
    return np.array(xs)


def profile(M, d, tau=1e-10):
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > tau]
    return np.array([float(np.sum(s ** p) / d) for p in PS])


def min_over_p(prof):
    return float(np.min(prof))


def clique_rep():
    N = np.zeros((14, 14), dtype=complex)
    for i in range(7):
        a = 2 * i; b = 2 * ((i + 1) % 7) + 1
        N[a, a] = N[b, b] = N[a, b] = N[b, a] = 1
    return N


def main():
    nv = len(PAIRS) * 2
    results = {f"d{d}": {"n_samples": 0, "global_best": None, "candidates": []}
               for d in [2, 3]}
    # keep top candidates by min over p and per selected p
    for d in [2, 3]:
        store = results[f"d{d}"]
        best_overall = np.inf
        cands = []
        N_samp = 4000 if d == 2 else 1500
        for s in range(N_samp):
            kind = s % 6
            if kind == 0:
                scale = 10 ** rng.uniform(-2.5, 1.0)
                x = rng.normal(size=nv * d * d) * scale
            elif kind == 1:
                x = np.zeros(nv * d * d)
                idx = rng.choice(len(x), size=max(1, len(x) // 4), replace=False)
                x[idx] = rng.normal(size=len(idx)) * 2.0
            elif kind == 2:
                x = rng.choice([-1.0, 0.0, 1.0], size=nv * d * d)
            elif kind == 3:
                nz = rng.integers(1, max(2, nv * d * d // 2))
                x = np.zeros(nv * d * d)
                x[:nz] = rng.normal(size=nz) * 3.0
                rng.shuffle(x)
            elif kind == 4:
                x = rng.normal(size=nv * d * d) / (1 + rng.random(nv * d * d) * 5)
            else:
                # rank-1-ish edge blocks
                x = rng.normal(size=nv * d * d) * 0.3
            M = build(x, d)
            pr = profile(M, d)
            mo = float(np.min(pr))
            if mo < best_overall:
                best_overall = mo
            cands.append((mo, x))
        # similarity transforms of clique witness (d=2 only)
        if d == 2:
            N = clique_rep()
            for s in range(3000):
                # random block-diagonal D with 2x2 blocks
                D = np.zeros((14, 14), dtype=complex)
                for v in range(7):
                    typ = s % 3
                    if typ == 0:
                        E = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
                    elif typ == 1:
                        E = np.diag(rng.normal(size=2)) + 0.1 * (rng.normal(size=(2, 2)))
                    else:
                        E = rng.normal(size=(2, 2)) * rng.choice([0.1, 0.3, 1.0, 3.0]) + np.eye(2)
                    if abs(np.linalg.det(E)) < 1e-3:
                        E = E + np.eye(2)
                    D[2 * v:2 * v + 2, 2 * v:2 * v + 2] = E
                M = D @ N @ np.linalg.inv(D)
                x = encode(M, 2)
                pr = profile(M, d)
                mo = float(np.min(pr))
                if mo < best_overall:
                    best_overall = mo
                cands.append((mo, x))
        cands.sort(key=lambda t: t[0])
        results[f"d{d}"]["n_samples"] = len(cands)
        results[f"d{d}"]["global_best"] = best_overall
        results[f"d{d}"]["candidates"] = [dict(value=float(v), x=[float(z) for z in x])
                                          for v, x in cands[:12]]
        print(f"d={d}: n={len(cands)} best min_p G_p = {best_overall:.6f}", flush=True)
        for i, (v, x) in enumerate(cands[:3]):
            M = build(x, d)
            pr = profile(M, d)
            print("   top", i, "min", round(v, 6),
                  "profiles:", {str(p): round(float(pr[j]), 4) for j, p in enumerate(PS)}, flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(results, f)
    print("DONE")


if __name__ == "__main__":
    main()
