#!/usr/bin/env python3
"""Phase 7 / w4: s=u1 face analysis (light linear algebra + prior face data)."""
from __future__ import annotations
import json, math, pathlib
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "03_face_analysis.json"
U1 = 1 / (2 * math.cos(math.pi / 7))
THETA = 7 / (1 + 2 * U1)


def cycle(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def main():
    A = cycle(7)
    W = np.eye(7) + U1 * A
    J = np.ones((7, 7))
    th_inv_J = (1 / THETA) * J
    R = W - th_inv_J
    ew, ev = np.linalg.eigh(W)
    er = np.linalg.eigvalsh(R)
    out = {
        "u1": U1, "theta": THETA,
        "W_eigenvalues": sorted([float(x) for x in ew]),
        "W_rank_numeric": int(np.sum(np.abs(ew) > 1e-10)),
        "W_row_sum": float(W.sum(axis=1)[0]),
        "R=W-theta^-1 J eigenvalues": sorted([float(x) for x in er]),
        "R_rank_numeric": int(np.sum(er > 1e-10)),
        "R_psd_numeric": bool(er.min() > -1e-10),
        "R_kernel_dim_n": 3,
        "kernel_dims_7pow_n_minus_5pow_n_plus_1": {"n1": 7 - 5 + 1, "n2": 49 - 25 + 1, "n3": 343 - 125 + 1},
        "stationary_equals_face_global_proof": "At u1, W=theta^-1 J + R with J all-ones, R PSD, R1=0. Then W^⊗n p = theta^-n J^⊗n p + R_n p = theta^-n 1 + R_n p. Stationary W^⊗n p=m1 implies R_n p=(m-theta^-n)1; inner product with1 and R_n1=0 forces m=theta^-n and R_n p=0. Conversely R_n p=0,sum p=1 gives W^⊗n p=theta^-n1. Global minimality: p^TW^⊗n p=theta^-n + p^TR_n p = theta^-n iff p in ker R_n. Hence stationary=ker R_n cap Delta=Argmin=global at u1.",
        "face_ratio_formula": "For p in face: m=theta^-n, L=n logtheta, nDelta=H(p)-nlogtheta>=0, I_q/n=logtheta+Lambda log u1 <= logtheta. Hence R=(H(p)/n-logtheta)/(I_q/n) >= (H(p)/n-logtheta)/logtheta.",
        "entropy_floor_implication": {
            "floor": "H(p) >= (2/3) n log7",
            "delta_min": (2 / 3) * math.log(7) - math.log(THETA),
            "R_lower": ((2 / 3) * math.log(7) - math.log(THETA)) / math.log(THETA),
            "above_1_16": ((2 / 3) * math.log(7) - math.log(THETA)) / math.log(THETA) > 1 / 16,
            "necessary_entropy_per_n_for_TRMI_1_16": (17 / 16) * math.log(THETA),
            "p_H_H_over_n": (2 / 3) * math.log(7),
        },
        "known_face_points_prior_phase6": {
            "n1_vertex": 0.3093795620665622,
            "n2_phase0": 0.20645597827547055,
            "n3_p1xp2": 0.24026269415221257,
            "uniform": 0.8394096023657832,
            "p_H_n3_u1": 0.09341109194701237,
            "min_known": 0.09341109194701237,
        },
        "convex_combination_observation": "Entropy H is concave: H(sum theta_i p_i) >= sum theta_i H(p_i) >= min_i H(p_i). Thus no convex combination of face points (e.g. code minimizers / p_H rotations) can have H below the minimum entropy of its components; Delta=H/n-logtheta is at least the weighted average/min component Delta. Mixing cannot lower Delta below a component; ratio can only be checked but no mixture is known below 1/16.",
        "ratio_to_zero": "R->0 on face would require H(p)/n -> logtheta=1.1992619. Linear-subspace ('3-block hyperplane', dim n/3) points attain H/n=(2/3)log7=1.2972734, Delta=.0980115, ratio .093411; polynomial method bounds linear code dims <=n/3. Nonlinear face points with H/n below (17/16)logtheta=1.274216 (needed to violate TRMI(1/16) even with I_q max) are not known; open.",
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2)[:2800])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
