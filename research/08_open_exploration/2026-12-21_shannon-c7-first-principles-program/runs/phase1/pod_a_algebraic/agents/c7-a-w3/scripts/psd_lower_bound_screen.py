#!/usr/bin/env python3
r"""Lower-bound screen for r_+(C7^n): alpha-1, Forster sign-rank, inertia, trace.

Also records the status of the rank-constrained C7^4 feasibility question and
the power-law target r_+(C7^{2k}) <= 11^k - 1.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error psd_lower_bound_screen.py
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
ALPHA = {1: 3, 2: 10, 3: 33, 4: 108}


def eig_IplusA(d: int):
    vals = (1 + 2 * np.cos(2 * math.pi * np.arange(7) / 7.0))
    # product over d coordinates
    prod = np.array([1.0])
    for _ in range(d):
        prod = np.outer(prod, vals).ravel()
    return prod  # eigenvalues of I+A_G, length 7^d


def main() -> None:
    out = {"theta_C7": THETA7,
           "alpha_anchors": {str(k): v for k, v in ALPHA.items()},
           "rows": []}
    for d in range(1, 5):
        N = 7 ** d
        mu = eig_IplusA(d)
        # adjacency A_G eigenvalues mu-1
        lam = mu - 1.0
        npos = int((lam > 1e-9).sum()); nneg = int((lam < -1e-9).sum()); nzero = N - npos - nneg
        # Forster +-1 matrix M = 2(I+A_G) - J: signs + on diag and C7^d edges, - on nonedges
        # eigenvalues: trivial 2*3^d - N; orthogonal 2*mu
        triv = 2.0 * (3 ** d) - N
        orth = 2.0 * mu[1:]  # all non-trivial characters (index 0 is trivial)
        normM = float(max(abs(triv), np.max(np.abs(orth))))
        forster = N / normM
        alpha = ALPHA[d]
        row = {
            "d": d, "N": N, "alpha": alpha,
            "alpha_minus_1_lower_bound": alpha - 1,
            "A_G_inertia": {"n_plus": npos, "n_zero": nzero, "n_minus": nneg},
            "inertia_independence_upper_min_n0_plus_min": int(nzero + min(npos, nneg)),
            "forster_natural_sign_matrix_norm": normM,
            "forster_lower_bound_sign_rank": forster,
            "theta_d": THETA7 ** d,
            "N_over_theta_d": N / (THETA7 ** d),
            "certified_r_plus_upper_phase1": {1: 2, 2: 10, 3: 41, 4: 153}[d],
            "power_law_target_r_plus_upper": (11 ** (d // 2) - 1) if d % 2 == 0 else None,
        }
        # standard trace/Cauchy-Schwarz lower bound: r >= N^2/tr(X^2) >= 1 only
        row["trace_bound_with_trivial_trX2_le_N2"] = 1.0
        out["rows"].append(row)
    out["c7four_status"] = {
        "n_vertices": 2401,
        "n_nonedges": int((2401 * 2400) // 2),  # placeholder replaced below
        "alpha": 108,
        "rigorous_lower_bounds": {"alpha_minus_1": 107,
                                   "forster_natural_sign_matrix": None,
                                   "inertia_based_r_plus": "no valid inertia inequality for r_+ derived; adjacency inertia only bounds alpha"},
        "rank_constrained_sdp_107_to_120": "NOT RUN: full 2401-vertex rank-constrained PSD SDP is out of reach for this round; no infeasibility certificate or witness at rank <=120 was obtained.",
        "best_certified_upper_r_plus": 153,
        "fractional_clique_cover_ideal_lift_min_at_n4": 127.625,
        "power_law_target_r_plus_le_120_falsified": False,
        "power_law_target_status": "OPEN: r_+(C7^4) is only bracketed 107 <= r_+ <= 153; the lift (even with fractional covers, ideal min 127.625) cannot certify r_+<=120."
    }
    # exact nonedge count for C7^4: total pairs minus edges; degree of C7^d = 3^d-1
    out["c7four_status"]["n_nonedges"] = int((2401 * (2401 - 1) - 2401 * (81 - 1)) // 2)
    out["conclusion"] = (
        "alpha-1 = 2,9,32,107 is the only strong rigorous lower bound obtained; "
        "Forster bound on the natural sign matrix is ~1; adjacency inertia bound "
        "is an upper bound on alpha, not a lower bound on r_+; trace bound is "
        "trivial. The power-law target r_+(C7^4) <= 120 is not falsified and not "
        "certified; it is bracketed 107 <= r_+(C7^4) <= 153. The block-simplex/"
        "clique-cover lift cannot certify it: fractional-cover ideal min at n=4 "
        "is 127.625 > 120 and integral-cover lift gives 153."
    )
    (OUT / "psd_lower_bound_screen.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
