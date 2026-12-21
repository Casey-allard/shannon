#!/usr/bin/env python3
"""Test Kronecker multiplicativity of classic l_p -> l_q operator norms on small matrices.

For p,q in {1,2,inf} the norms are computed exactly (up to floating roundoff) by
closed formulas / enumeration of sign vectors.  Any ratio
    ||A (x) B||_{p->q} / (||A||_{p->q} ||B||_{p->q})
strictly above 1 is an exact counterexample to multiplicativity (the norm of a
tensor product is always >= the product by restricting to product sign vectors).
"""
from __future__ import annotations

import itertools
import json
import math
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "outputs" / "norm_multiplicativity.json"


def sign_vectors(n: int) -> np.ndarray:
    return np.array(list(itertools.product((-1.0, 1.0), repeat=n)), dtype=float)


def norm_pq(A: np.ndarray, p, q) -> float:
    """Exact-formula l_p -> l_q operator norm for p,q in {1,2,inf}."""
    A = np.asarray(A, dtype=float)
    m, n = A.shape
    key = (p, q)
    if key == (2, 2):
        return float(np.linalg.svd(A, compute_uv=False)[0])
    if key == (1, 1):
        return float(np.max(np.sum(np.abs(A), axis=0)))
    if key == ("inf", "inf"):
        return float(np.max(np.sum(np.abs(A), axis=1)))
    if key == (1, "inf"):
        return float(np.max(np.abs(A)))
    if key == (2, "inf"):
        return float(np.max(np.linalg.norm(A, axis=1)))
    if key == (1, 2):
        return float(np.max(np.linalg.norm(A, axis=0)))
    if key == (2, 1):
        S = sign_vectors(m)
        return float(np.max(np.linalg.norm(A.T @ S.T, axis=0)))
    if key == ("inf", 1):
        S = sign_vectors(m)
        return float(np.max(np.sum(np.abs(A.T @ S.T), axis=0)))
    if key == ("inf", 2):
        S = sign_vectors(n)
        return float(np.max(np.linalg.norm(A @ S.T, axis=0)))
    raise ValueError(f"unsupported (p,q)={key}")


def main() -> None:
    rng = np.random.default_rng(20261221)
    pairs = [(1, 1), (2, 2), ("inf", "inf"), (1, "inf"), (2, "inf"), (1, 2),
             ("inf", 2), (2, 1), ("inf", 1)]
    results = {}
    for p, q in pairs:
        key = f"{p}->{q}"
        # Identity norms for k=2,3,5,7 (exact formulas).
        id_norms = {str(k): round(norm_pq(np.eye(k), p, q), 12) for k in (2, 3, 5, 7)}
        best_ratio = 1.0
        best_witness = None
        # deterministic Hadamard-style exact matrices
        candidates = []
        H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
        H4 = np.kron(H2, H2)
        candidates += [(H2, H2), (H2, H4)]
        for _ in range(250):
            shapes = [(2, 2), (2, 3), (3, 2), (2, 4), (3, 3)]
            sh1 = shapes[rng.integers(len(shapes))]
            sh2 = shapes[rng.integers(len(shapes))]
            A = rng.integers(-2, 3, size=sh1).astype(float)
            B = rng.integers(-2, 3, size=sh2).astype(float)
            candidates.append((A, B))
        for A, B in candidates:
            na = norm_pq(A, p, q)
            nb = norm_pq(B, p, q)
            if na == 0 or nb == 0:
                continue
            nab = norm_pq(np.kron(A, B), p, q)
            ratio = nab / (na * nb)
            if ratio > best_ratio + 1e-9:
                best_ratio = ratio
                best_witness = {
                    "A": A.astype(int).tolist() if np.allclose(A, np.round(A)) else A.tolist(),
                    "B": B.astype(int).tolist() if np.allclose(B, np.round(B)) else B.tolist(),
                    "norm_A": round(na, 12),
                    "norm_B": round(nb, 12),
                    "norm_AtensorB": round(nab, 12),
                    "ratio": round(ratio, 12),
                }
        # multiplicativity check: also test whether equality holds for all sampled pairs
        multiplicative_sample = best_ratio <= 1.0 + 1e-9
        results[key] = {
            "identity_norm_k": id_norms,
            "identity_growth": ("constant 1" if id_norms["7"] <= 1 + 1e-9 else
                                ("linear k" if abs(id_norms["7"] - 7) < 1e-9 else "other")),
            "sampled_multiplicative": multiplicative_sample,
            "best_ratio_over_product": round(best_ratio, 12),
            "counterexample_or_max": best_witness,
        }

    # Explicit exact Hadamard counterexample for inf->1 (H2 (x) H2):
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    h2_norm = norm_pq(H2, "inf", 1)
    h4_norm = norm_pq(np.kron(H2, H2), "inf", 1)
    results["inf->1"]["hadamard_exact_check"] = {
        "H2_norm": h2_norm,
        "H4_norm": h4_norm,
        "H2_squared": h2_norm * h2_norm,
        "strict_violation": bool(h4_norm > h2_norm * h2_norm + 1e-9),
    }

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(results, indent=2) + "\n")
    for key, v in results.items():
        print(key, "id_norms", v["identity_norm_k"], "mult?", v["sampled_multiplicative"],
              "best_ratio", v["best_ratio_over_product"])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
