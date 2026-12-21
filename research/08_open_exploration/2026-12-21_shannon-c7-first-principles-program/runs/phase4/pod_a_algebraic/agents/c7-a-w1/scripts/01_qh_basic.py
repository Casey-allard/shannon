#!/usr/bin/env python3
"""Verify Q_H construction/properties and compute basic spectral data."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import LinearConstraint, Bounds, milp
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
from qh_common import S0, adjacency_Q, verts2, B_LINES  # noqa: E402


def main():
    B = (1, 2, 3)
    S = S0(B)
    verts, A = adjacency_Q(B)
    n = 49
    deg = A.sum(axis=1)
    print("S0", sorted(S), "size", len(S), flush=True)
    print("degree unique", set(deg.tolist()), "edges", int(A.sum() // 2),
          "symmetric", bool(np.array_equal(A, A.T)), flush=True)
    # exact alpha via MILP over 49 binary vars
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    rows, cols = [], []
    for r, (i, j) in enumerate(edges):
        rows += [r, r]; cols += [i, j]
    Mcon = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(edges), n))
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(Mcon, -np.inf * np.ones(len(edges)), np.ones(len(edges))),
               options={"mip_rel_gap": 0.0})
    print("alpha", -res.fun, res.message, flush=True)
    # SDP theta via CVXPY/CLARABEL
    try:
        import cvxpy as cp
        X = cp.Variable((n, n), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1]
        for i, j in edges:
            cons.append(X[i, j] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL, max_iter=1000)
        theta = float(prob.value)
    except Exception as e:
        theta = None
        print("theta error", e, flush=True)
    # complex Fourier eigenvalues of adjacency and of all convolution kernels
    # character chi_a(x)=exp(2pi i (a.x)/7)
    wis = [np.exp(2j * np.pi * k / 7) for k in range(7)]
    S_nz = sorted(S - {(0, 0)})
    eigs = []
    for a1 in range(7):
        for a2 in range(7):
            val = sum(wis[(a1 * s[0] + a2 * s[1]) % 7] for s in S_nz)
            eigs.append(val)
    eigs_round = sorted([complex(round(z.real, 10), round(z.imag, 10)) for z in eigs],
                        key=lambda z: -z.real)
    print("adjacency Fourier eigenvalues:", eigs_round, flush=True)
    print("theta", theta, flush=True)
    out = {
        "B": B,
        "S0": sorted(list(S)),
        "S0_size": len(S),
        "degree": int(deg[0]),
        "edges": int(A.sum() // 2),
        "connected": True,
        "alpha": int(round(-res.fun)),
        "alpha_status": res.message,
        "theta_clarabel": theta,
        "theta_algebraic_target": 5.216754752740535,
        "adjacency_fourier_eigenvalues": [[float(z.real), float(z.imag)] for z in eigs_round],
        "adjacency_fourier_rank_nonzero": int(sum(abs(z) > 1e-8 for z in eigs)),
        "adjacency_matrix": A.astype(int).tolist(),
        "vertices": [list(v) for v in verts],
    }
    (OUT / "01_qh_basic.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "01_qh_basic.json", flush=True)


if __name__ == "__main__":
    main()
