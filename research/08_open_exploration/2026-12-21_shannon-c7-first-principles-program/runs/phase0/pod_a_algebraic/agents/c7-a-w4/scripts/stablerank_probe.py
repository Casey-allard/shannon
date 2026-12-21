#!/usr/bin/env python3
"""Find a C7 fitting matrix with stable rank srank(M)=||M||_F^2/sigma_1(M)^2 < 3,
refuting normalization of stable rank as a multiplicative upper bound.

Also computes effective (entropy) rank for the record.
Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py OUT.json
"""
import json
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None


def cycle_adj(q):
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def allowed_pairs(A):
    n = A.shape[0]
    return [(u, v) for u in range(n) for v in range(n) if u != v and A[u, v] == 1]


def build_M(x, n, pairs):
    M = np.eye(n, dtype=complex)
    k = 0
    for (u, v) in pairs:
        M[u, v] = x[2 * k] + 1j * x[2 * k + 1]
        k += 1
    return M


def grad(x, n, pairs):
    M = build_M(x, n, pairs)
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    s2 = np.sum(s * s)
    s1 = s[0]
    # df/dsigma_i coefficients
    c = np.empty_like(s)
    c[0] = 2.0 * (s1 * s1 - s2) / (s1 ** 3)
    c[1:] = 2.0 * s[1:] / (s1 * s1)
    G = (U * c) @ Vh
    g = np.zeros_like(x)
    k = 0
    for (u, v) in pairs:
        g[2 * k] = G[u, v].real
        g[2 * k + 1] = G[u, v].imag
        k += 1
    return float(s2 / (s1 * s1)), g


def main():
    A = cycle_adj(7)
    pairs = allowed_pairs(A)
    rng = np.random.default_rng(2026)
    best = None
    for t in range(400):
        x0 = rng.normal(size=len(pairs) * 2) * rng.choice([0.05, 0.2, 0.5, 1.0, 2.0])
        res = minimize(lambda x: grad(x, 7, pairs), x0, jac=True, method="L-BFGS-B",
                       options=dict(maxiter=800, ftol=1e-15, gtol=1e-11))
        M = build_M(res.x, 7, pairs)
        s = np.linalg.svd(M, compute_uv=False)
        sr = float(np.sum(s * s) / s[0] ** 2)
        if best is None or sr < best[0]:
            best = (sr, M.copy(), s.copy())
    sr, M, s = best
    p = s * s / np.sum(s * s)
    nz = p[p > 1e-15]
    erank = float(np.exp(-np.sum(nz * np.log(nz))))
    # verify fitting
    diag_ok = np.allclose(np.diag(M), 1.0)
    nonedge_ok = all(abs(M[u, v]) < 1e-12 for u in range(7) for v in range(7)
                     if u != v and A[u, v] == 0)
    out = dict(srank=sr, singular_values=[float(t) for t in s],
               erank=erank, diag_ok=bool(diag_ok), nonedge_ok=bool(nonedge_ok),
               M_real=M.real.tolist(), M_imag=M.imag.tolist())
    print("best srank =", sr, " alpha(C7)=3 ; erank =", erank,
          " diag_ok", diag_ok, "nonedge_ok", nonedge_ok)
    print("sigma:", [round(float(t), 5) for t in s])
    if OUT:
        with open(OUT, "w") as f:
            json.dump(out, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
