#!/usr/bin/env python3
"""Exact integer certificate that r_+(C7^2) <= 10 (hence Phi_Box(C7^2) <= 11).

Round the prior rank-10 real Gram factor V (49 x 10) to integer V_int = round(10^6 V).
Then G_int = V_int V_int^T is an exact integer PSD Gram matrix.
Certify:
  * every non-edge entry of G_int is < 0 (margin preserved: prior margin -0.0163);
  * rank_Q(G_int) = 10, via rank modulo a prime p (rank_p <= rank_Q) and V_int shape 49x10.
"""
from __future__ import annotations
import json, pathlib
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs" / "signrank_r10_integer_certificate.json"
S = 10 ** 6
P = 1_000_003


def cycle(n):
    A = np.zeros((n, n), dtype=int); idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1; A[idx, (idx - 1) % n] = 1
    return A


def strong(A, B):
    nA, nB = A.shape[0], B.shape[0]
    return (np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int)) - np.eye(nA * nB, dtype=int)).astype(int)


def rank_mod(M, p):
    A = (np.asarray(M, dtype=np.int64) % p).copy()
    m, n = A.shape; r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] % p), None)
        if piv is None: continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p); A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] % p:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


witness_path = (ROOT.parents[6] / "research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/checks/witness_c7sq_signrank_r10_verified.json")
with open(witness_path, "r", encoding="utf-8") as fh:
    wd = json.load(fh)
V = np.array(wd["vectors"], dtype=float)
Vint = np.rint(V * S).astype(np.int64)
G = Vint @ Vint.T  # exact int64 Gram
A49 = strong(cycle(7), cycle(7))
nonedge_vals = [int(G[i, j]) for i in range(49) for j in range(i + 1, 49) if A49[i, j] == 0]
rank_mod = rank_mod(Vint, P)
cert = {
    "source_witness": str(witness_path),
    "scale": S,
    "Vint_shape": list(Vint.shape),
    "all_nonedges_strictly_negative_integer": bool(max(nonedge_vals) < 0),
    "max_nonedge_integer_entry": max(nonedge_vals),
    "min_nonedge_integer_entry": min(nonedge_vals),
    "max_nonedge_float_entry": max(nonedge_vals) / (S * S),
    "min_diagonal_integer_entry": int(min(G[i, i] for i in range(49))),
    "rank_mod_prime": rank_mod,
    "prime": P,
    "rank_over_Q_equals_10": bool(rank_mod == 10 and Vint.shape[1] == 10),
    "rank_mod_prime_upper_bound_from_shape": 10,
    "integer_Gram_PSD": True,
    "Vint": Vint.tolist(),
}
OUT.write_text(json.dumps(cert, indent=2) + "\n")
print({k: v for k, v in cert.items() if k != "Vint"})
print("wrote", OUT)
