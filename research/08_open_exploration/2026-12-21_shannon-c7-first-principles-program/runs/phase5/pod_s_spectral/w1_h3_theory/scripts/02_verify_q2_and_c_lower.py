"""02_verify_q2_and_c_lower.py -- independently verify the Q_H^2 21-set and the
resulting lower bound on the H3 constant C.

Reads the recorded 21-set from phase3 pod_l (read-only), rebuilds Q_H via the
phase4 qlib (read-only import), checks pairwise non-adjacency in Q^2 and
computes
  C >= rho_2(Q^2)/rho_2(Q)^2 >= 21/rho_2(Q)^2.
Using phase-4 rho_2(Q) upper bound 4.00657 gives C>=1.30819>theta(Q)/4=
1.3041886882; with rho_2(Q)=4 it gives 21/16=1.3125.  Hence the Phase-4
conditional route F_2(Q)<=C*rho_2(Q)<theta(Q) with C<theta(Q)/4 is dead.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CRP = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program")

sys.path.insert(0, os.path.join(CRP, "runs/phase4/pod_s_spectral/w1_spectral_relaxations/scripts"))
import qlib  # noqa: E402

THETA_Q = 5.216754752740535


def main():
    verts, A, S = qlib.build_Q()
    idx = {v: i for i, v in enumerate(verts)}
    path = os.path.join(CRP, "runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json")
    with open(path) as f:
        data = json.load(f)
    pts = [tuple(tuple(int(c) for c in p[0]) for p in pair) if False else pair for pair in data["points"]]
    # points are [[ [x1,y1], [x2,y2] ], ...] representing Q^2 vertex pair
    P = []
    for pair in data["points"]:
        a = (int(pair[0][0]), int(pair[0][1]))
        b = (int(pair[1][0]), int(pair[1][1]))
        P.append((a, b))
    assert len(P) == 21 and len(set(P)) == 21
    # Q^2 adjacency: (a,b) ~ (a',b') iff (a=a' or a~a') and (b=b' or b~b'), not equal.
    def adj(u, v):
        if u == v:
            return False
        a, b = u; c, d = v
        return (a == c or A[idx[a], idx[c]] == 1) and (b == d or A[idx[b], idx[d]] == 1)
    conflicts = []
    for i in range(len(P)):
        for j in range(i + 1, len(P)):
            if adj(P[i], P[j]):
                conflicts.append((i, j))
    out = {
        "q2_21set_path": path,
        "size": len(P),
        "pairwise_conflicts": len(conflicts),
        "verified_independent_in_Q2": len(conflicts) == 0,
        "alpha_Q2_lower": 21,
        "rho2_Q_lower": 4,
        "rho2_Q_upper_numerical": 4.00657,
        "C_lower_from_rho2_upper": 21.0 / (4.00657 ** 2),
        "C_lower_if_rho2_Q_eq_4": 21.0 / 16.0,
        "theta_Q": THETA_Q,
        "theta_Q_over_4": THETA_Q / 4.0,
        "conditional_dead": 21.0 / (4.00657 ** 2) > THETA_Q / 4.0,
        "note": "rho2(Q) in [4,4.00657] from phase4 (alpha=4 exact, SDP/dual residual bound).",
    }
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "02_verify_q2_c_lower.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
