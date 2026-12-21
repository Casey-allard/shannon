#!/usr/bin/env python3
"""Find low-rank fitting matrices by alternating projection and evaluate
the Schatten-p profile g_M(p) = sum_i sigma_i(M)^p.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py OUT.json
"""
import json
import math
import sys
import numpy as np

OUT = sys.argv[1] if len(sys.argv) > 1 else None


def cycle_adj(q):
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def project_fitting(M, A, diag_one=True):
    n = A.shape[0]
    P = M.copy()
    for i in range(n):
        for j in range(n):
            if i == j:
                P[i, j] = 1.0 if diag_one else P[i, j]
            elif A[i, j] == 0:
                P[i, j] = 0.0
    return P


def ap_lowrank(A, r, trials=200, seed=7, steps=2000, tol=1e-13, cplx=True):
    """Alternating projection onto {rank<=r} and fitting affine space."""
    n = A.shape[0]
    rng = np.random.default_rng(seed)
    best = None
    dtype = complex if cplx else float
    for t in range(trials):
        if cplx:
            X = rng.normal(size=(n, r)) + 1j * rng.normal(size=(n, r))
            Y = rng.normal(size=(n, r)) + 1j * rng.normal(size=(n, r))
        else:
            X = rng.normal(size=(n, r))
            Y = rng.normal(size=(n, r))
        M = X @ Y.T
        for it in range(steps):
            M = project_fitting(M, A)
            U, s, Vh = np.linalg.svd(M, full_matrices=False)
            Mlow = (U[:, :r] * s[:r]) @ Vh[:r, :]
            diff = np.linalg.norm(M - Mlow)
            M = Mlow
            if diff < tol:
                break
        M = project_fitting(M, A)
        # residual: distance to rank<=r
        U, s, Vh = np.linalg.svd(M, full_matrices=False)
        tail = float(np.sqrt(np.sum(s[r:] ** 2)))
        if best is None or tail < best[0]:
            best = (tail, M.copy(), s.copy(), it)
    return best


def main():
    result = {}
    for q, r in [(5, 3), (5, 2), (7, 4), (7, 3)]:
        A = cycle_adj(q)
        tail, M, s, it = ap_lowrank(A, r, trials=120, seed=99 + r, steps=4000)
        prof = {}
        for p in [0.05, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0, 2.0]:
            prof[str(p)] = float(np.sum(s ** p))
        key = f"C{q}_r{r}"
        result[key] = dict(tail=tail, singular_values=[float(t) for t in s],
                           profile=prof, iterations=int(it))
        print(f"{key}: tail={tail:.3e} sigma={[round(float(x),4) for x in s]}")
        print("   profile:", {k: round(v, 4) for k, v in prof.items()}, flush=True)
        np.save(OUT.replace(".json", f"_{key}.npy") if OUT else f"/tmp/{key}.npy", M)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(result, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
