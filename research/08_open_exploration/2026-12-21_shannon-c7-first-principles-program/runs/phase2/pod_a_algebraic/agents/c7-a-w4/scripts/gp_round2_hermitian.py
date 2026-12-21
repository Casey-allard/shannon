#!/usr/bin/env python3
"""Phase 2: Hermitian vs general complex d=2 d-representations.

M = M^* with diagonal blocks I_2 and off-diagonal edge blocks B_i (adjoint on
the reverse edge).  Objective (1/2) sum |lambda_i(M)|^p.
The clique witness N_7 is real symmetric hence included as a seed.
"""
import json
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None
PS = [0.02, 0.1, 0.3, 0.5]


def witness():
    N = np.zeros((14, 14), dtype=complex)
    for v in range(7):
        N[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
    for i in range(7):
        u = i; w = (i + 1) % 7
        N[2 * u + 0, 2 * w + 1] = 1
        N[2 * w + 1, 2 * u + 0] = 1
    return N


def encode(M):
    x = []
    for i in range(7):
        u = i; w = (i + 1) % 7
        blk = M[2 * u:2 * u + 2, 2 * w:2 * w + 2]
        x.extend(blk.real.ravel()); x.extend(blk.imag.ravel())
    return np.array(x, dtype=float)


def build(x):
    M = np.zeros((14, 14), dtype=complex)
    for v in range(7):
        M[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
    for i in range(7):
        u = i; w = (i + 1) % 7
        B = (x[8 * i:8 * i + 4] + 1j * x[8 * i + 4:8 * i + 8]).reshape(2, 2)
        M[2 * u:2 * u + 2, 2 * w:2 * w + 2] = B
        M[2 * w:2 * w + 2, 2 * u:2 * u + 2] = B.conj().T
    return M


def val(x, p, tau=1e-10):
    w = np.linalg.eigvalsh(build(x))
    w = w[np.abs(w) > tau]
    return float(np.sum(np.abs(w) ** p) / 2.0)


def main():
    rng = np.random.default_rng(4242)
    N = witness()
    xN = encode(N)
    res = {}
    for p in PS:
        base = val(xN, p)
        best = (base, xN.copy(), "witness")
        seeds = [(xN, "witness"), (np.zeros(56), "identity")]
        for sc in [0.1, 0.5, 1.5]:
            seeds.append((xN + rng.normal(size=56) * sc, f"wpert{sc}"))
        for t in range(10):
            sc = 10 ** rng.uniform(-1.5, 0.7)
            seeds.append((rng.normal(size=56) * sc, f"rand{t}"))
        for x0, tag in seeds:
            r = minimize(lambda z: val(z, p), x0, method="L-BFGS-B",
                         options=dict(maxiter=500, ftol=1e-15))
            v = val(r.x, p)
            if v < best[0]:
                best = (v, r.x.copy(), tag)
        res[str(p)] = dict(witness=base, best=float(best[0]), tag=best[2],
                           improved=bool(best[0] < base - 1e-7))
        print(f"Hermitian d=2 p={p}: witness {base:.6f}, best {best[0]:.6f} ({best[2]})", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
