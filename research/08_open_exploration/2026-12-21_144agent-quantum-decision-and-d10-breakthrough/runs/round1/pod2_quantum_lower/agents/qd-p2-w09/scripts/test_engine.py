#!/usr/bin/env python3
"""Validate engine objective/gradient against dense formula and finite differences."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import engine as E


def main():
    rng = np.random.default_rng(7)
    m, K, r = 3, 1, 3
    Q = E.orthonormalize_batch(rng.normal(size=(m, E.NV, K, r)) +
                               1j * rng.normal(size=(m, E.NV, K, r)))
    lam = rng.uniform(0.2, 1.0, size=r)
    lam /= np.linalg.norm(lam)
    Fo, GQ, gl = E.objective_grad(Q, lam)
    Fd = E.dense_Fo(Q, lam)
    # finite differences on lam
    eps = 1e-7
    fd_lam = np.zeros(r)
    for a in range(r):
        lp = lam.copy(); lp[a] += eps
        lm = lam.copy(); lm[a] -= eps
        fd_lam[a] = (E.objective_grad(Q, lp, False)[0] - E.objective_grad(Q, lm, False)[0]) / (2 * eps)
    # tangent random direction
    dQ = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
    # project dQ onto tangent space of Stiefel product: dQ - Q sym(Q^H dQ)
    Qf = Q.reshape(m, -1, r)
    df = dQ.reshape(m, -1, r)
    A = np.einsum("mka,mkb->mab", Qf.conj(), df)
    A = 0.5 * (A + np.conj(np.swapaxes(A, -1, -2)))
    df = df - np.matmul(Qf, A)
    dQ = df.reshape(Q.shape)
    eps = 1e-7
    Qp = E.orthonormalize_batch(Q + eps * dQ)
    Qm = E.orthonormalize_batch(Q - eps * dQ)
    fd_dir = (E.objective_grad(Qp, lam, False)[0] - E.objective_grad(Qm, lam, False)[0]) / (2 * eps)
    an_dir = float(2.0 * np.sum((np.conj(GQ) * dQ).real))
    out = {
        "Fo_fast": Fo, "Fo_dense": Fd, "absdiff": abs(Fo - Fd),
        "lam_grad_maxdiff": float(np.max(np.abs(gl - fd_lam))),
        "directional_fd": fd_dir, "directional_analytic": an_dir,
        "directional_absdiff": abs(fd_dir - an_dir),
        "lam_norm": float(np.linalg.norm(lam)),
        "Q_orth_err": float(np.max(np.abs(np.einsum("mka,mkb->mab", Qf.conj(), Qf) - np.eye(r)[None]))),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
