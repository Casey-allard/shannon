#!/usr/bin/env python3
"""Evaluator wrapper for the sharpest asymmetric tilted-exponential corner (p2_w23).

Evaluates the engineered anti-S-shaped tilted exponential dual corner over TH(G):
  C_{beta, t0}(G) = { b in R_+^V : forall a in TH(G), sum_v b_v psi(a_v) <= 1 }
  psi(t) = t + 2.5 * t * (1 - t) * (0.455 - t) * exp(-6 * (t - 0.455)^2)
across all 9 Species 2 keys (lower bound on phi_C(G) = 1 / c_C(G) from valid TH(G) points).

Emits one JSON object on stdout for checks/verify_candidate.py.
"""
from __future__ import annotations

import json
import math

import numpy as np

from script import (
    SPECIES2_KEYS,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    SQRT5,
    exact_alpha,
    psi_tilted_exp,
)

BETA = -2.5
T0 = 0.455


def main() -> int:
    # Exact vertex-transitive Lovasz vartheta values for the 9 Species 2 graphs
    vt = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": SQRT5,
        "C7": VARTHETA_C7,
        "Cbar7": VARTHETA_C7_COMP,
        "C5_sq": 5.0,
        "C7_sq": VARTHETA_C7 * VARTHETA_C7,
        "C7_x_Cbar7": 7.0,
    }
    ns = {
        "Kbar_2": 2,
        "Kbar_3": 3,
        "Kbar_4": 4,
        "C5": 5,
        "C7": 7,
        "Cbar7": 7,
        "C5_sq": 25,
        "C7_sq": 49,
        "C7_x_Cbar7": 49,
    }
    values: dict[str, float] = {}
    lam_grid = np.linspace(0.0, 1.0, 201)
    for k in SPECIES2_KEYS:
        n = ns[k]
        alpha = exact_alpha(k)
        c = vt[k] / n
        # Best lower bound on max_{a in TH(G)} sum_v psi(a_v) from 2-point mixture of 1_I and unif TH
        best = float(alpha)
        unif = float(n * psi_tilted_exp(c, BETA, T0))
        if unif > best:
            best = unif
        for lam in lam_grid:
            a_in = lam + (1.0 - lam) * c
            a_out = (1.0 - lam) * c
            val = alpha * float(psi_tilted_exp(a_in, BETA, T0)) + (n - alpha) * float(
                psi_tilted_exp(a_out, BETA, T0)
            )
            if val > best:
                best = val
        values[k] = best

    out = {
        "species": "species2",
        "candidate_id": "p2_w23_anti_s_tilted_exp_dual_th",
        "values": values,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
