#!/usr/bin/env python3
"""Find d-representations of C_q (blocks d x d, diagonal I_d, non-edge blocks 0)
via alternating projection onto rank <= r, and evaluate Schatten-p profiles.

d-representation: M indexed by V x [d]; M_vv = I_d ; M_uv = 0_d for uv non-edge.
Fractional Schatten-p candidate: G_p(G) = inf_{d,M} ||M||_p^p / d.
"""
import json
import sys
import numpy as np

OUT = sys.argv[1] if len(sys.argv) > 1 else None


def cycle_adj(q):
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def project_rep(M, A, d):
    n = A.shape[0]
    P = M.copy()
    for u in range(n):
        for v in range(n):
            sl = slice(u * d, (u + 1) * d)
            sl2 = slice(v * d, (v + 1) * d)
            if u == v:
                P[sl, sl2] = np.eye(d)
            elif A[u, v] == 0:
                P[sl, sl2] = 0.0
    return P


def ap_rep(A, d, r, trials=40, seed=3, steps=3000, tol=1e-13):
    n = A.shape[0]
    N = n * d
    rng = np.random.default_rng(seed)
    best = None
    for t in range(trials):
        M = rng.normal(size=(N, r)) + 1j * rng.normal(size=(N, r))
        X = rng.normal(size=(N, r)) + 1j * rng.normal(size=(N, r))
        M = M @ X.conj().T
        for it in range(steps):
            M = project_rep(M, A, d)
            U, s, Vh = np.linalg.svd(M, full_matrices=False)
            Mlow = (U[:, :r] * s[:r]) @ Vh[:r, :]
            diff = np.linalg.norm(M - Mlow)
            M = Mlow
            if diff < tol:
                break
        M = project_rep(M, A, d)
        U, s, Vh = np.linalg.svd(M, full_matrices=False)
        tail = float(np.sqrt(np.sum(s[r:] ** 2)))
        if best is None or tail < best[0]:
            best = (tail, M.copy(), s.copy(), it)
    return best


def main():
    res = {}
    # C7: d=2 rank7 (H_f=3.5), d=4 rank14; also d=1 r=4 for reference
    # C5: d=2 rank5 (H_f=2.5)
    specs = [("C5", 5, 2, 5), ("C7", 7, 2, 7), ("C7", 7, 4, 14)]
    for name, q, d, r in specs:
        A = cycle_adj(q)
        tail, M, s, it = ap_rep(A, d, r, trials=30, seed=17 + d)
        prof = {}
        for p in [0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0, 2.0]:
            prof[str(p)] = float(np.sum(s ** p) / d)
        key = f"{name}_d{d}_r{r}"
        res[key] = dict(tail=tail, sigma=[float(x) for x in s],
                        profile=prof, it=int(it))
        print(f"{key}: tail={tail:.3e} sigma={[round(float(x),4) for x in s]}")
        print("   G_p candidates:", {k: round(v, 5) for k, v in prof.items()}, flush=True)
        if OUT:
            np.save(OUT.replace(".json", f"_{key}_M.npy"), M)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
