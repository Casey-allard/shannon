#!/usr/bin/env python3
"""PSD sign-rank / box parameter Phi_Box(G)=1+r_+(G): exact calibration and nonmultiplicativity.

r_+(G) = min rank X over PSD matrices X with X_uv < 0 for every non-edge u!=v (u!=v).
alpha(G) <= 1 + r_+(G) (Stage-27 Thm 3.1, re-used here).
"""
from __future__ import annotations

import json
import math
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs" / "psd_signrank_box.json"
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1
    A[idx, (idx - 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A).astype(int)


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = A.shape[0], B.shape[0]
    return (np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int))
            - np.eye(nA * nB, dtype=int)).astype(int)


def main() -> None:
    out: dict = {}
    # regular-polygon rank-2 Gram witnesses for C5 and C7
    poly = {}
    for n in (5, 7):
        A = cycle(n)
        ang = np.array([2 * math.pi * k / n for k in range(n)])
        V = np.column_stack([np.cos(ang), np.sin(ang)])
        G = V @ V.T
        nonedge_vals = [G[i, j] for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
        sv = np.linalg.svd(V, compute_uv=False)
        poly[f"C{n}"] = {
            "rank": int(np.sum(sv > 1e-9)),
            "max_nonedge_inner_product": float(max(nonedge_vals)),
            "min_nonedge_inner_product": float(min(nonedge_vals)),
            "all_nonedges_negative": bool(max(nonedge_vals) < 0),
            "phi_box_upper": 3,
        }
    out["rank2_polygon_witnesses"] = poly

    # C7^2 rank-10 witness from prior campaign (read-only), re-verified here
    witness_path = (ROOT.parents[6] /
                    "research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/checks/witness_c7sq_signrank_r10_verified.json")
    C7 = cycle(7)
    C7sq = strong(C7, C7)
    with open(witness_path, "r", encoding="utf-8") as fh:
        wd = json.load(fh)
    V = np.array(wd["vectors"], dtype=float)
    G = V @ V.T
    nonedges = [G[i, j] for i in range(49) for j in range(i + 1, 49) if C7sq[i, j] == 0]
    sv = np.linalg.svd(V, compute_uv=False)
    eig = np.linalg.eigvalsh(G)
    out["C7sq"] = {
        "alpha_C7sq": 10,
        "lower_bound_phi_box_from_alpha": 10,
        "rank10_witness": {
            "V_shape": list(V.shape),
            "numerical_rank": int(np.sum(sv > 1e-8)),
            "min_singular_value": float(sv.min()),
            "max_nonedge_entry": float(max(nonedges)),
            "all_nonedges_strictly_negative": bool(max(nonedges) < 0),
            "lambda_min_G": float(eig.min()),
            "max_diag_deviation": float(np.max(np.abs(np.diag(G) - 1))),
            "phi_box_upper": 11,
        },
        "rigorous_interval_for_phi_box": [10, 11],
        "sqrt10": math.sqrt(10.0),
        "sqrt11": math.sqrt(11.0),
        "theta_C7_sq": THETA_C7 ** 2,
        "both_endpoints_below_theta_sq": bool(math.sqrt(11.0) < THETA_C7 ** 2),
    }
    cert_path = ROOT / "outputs" / "signrank_r10_integer_certificate.json"
    if cert_path.exists():
        with open(cert_path, "r", encoding="utf-8") as fh:
            cert = json.load(fh)
        out["C7sq"]["exact_integer_certificate"] = {
            k: cert[k] for k in ("scale", "Vint_shape", "all_nonedges_strictly_negative_integer",
                                 "max_nonedge_integer_entry", "rank_mod_prime", "prime",
                                 "rank_over_Q_equals_10")
        }
    out["nonmultiplicativity_exact"] = {
        "phi_box_C7": 3,
        "phi_box_C7_squared": 9,
        "phi_box_C7sq_lower": 10,
        "violation": "10 > 9 = Phi_Box(C7)^2, so Phi_Box(C7 boxtimes C7) > Phi_Box(C7)^2",
        "witness_reason": "alpha(C7^2)=10 and alpha(G)<=Phi_Box(G); Phi_Box(C7)=1+r_+(C7)=1+2=3",
    }
    out["conditional_lead"] = {
        "name": "even-power box-rank inequality (CB)",
        "statement": "1 + r_+(C7^{boxtimes 2k}) <= 11^k for all k>=1",
        "implication": "alpha(C7^{2k})^{1/(2k)} <= sqrt(11) for all k, hence Theta(C7) <= sqrt(11)=3.3166247903554 < theta(C7)",
        "status": "OPEN; verified only k=1 upper (witness rank 10 on C7^2); no all-n proof; fragile gap theta^2/11 = 1.0006288",
        "falsifier": "any k>=2 with 1+r_+(C7^{2k}) > 11^k (first possible test: k=2, C7^4)",
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2)[:2000])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
