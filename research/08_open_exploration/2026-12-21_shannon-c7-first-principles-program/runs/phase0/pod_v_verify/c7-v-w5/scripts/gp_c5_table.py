#!/usr/bin/env python3
"""Explicit G_p(C5), G_p(C5^2), G_p(C7) calibration table requested by Pod V lead.

G_p(G) = inf_{d>=1, M d-representation} ||M||_p^p / d,  ||M||_p^p = sum sigma_i(M)^p,
M_uv = 0 for ordered non-edges, M_vv = I_d.

Only explicit feasible matrices give rigorous UPPER bounds on the infimum G_p;
lower bounds come from proved laws: G_p(G) >= Theta(G) and >= alpha(G),
and the elementary bound max(Theta, n^p for d=1, ...).

Explicit upper-bound witness: w2's odd-cycle 2-block matrix M_q (q=5,7), a
d=2 representation; for C5^2 the 4-representation M5 tensor M5 gives
U_p(C5^2) = U_p(C5)^2 exactly (singular values multiply).

Outputs: outputs/gp_c5_table.txt and outputs/gp_c5_table.json
"""
from __future__ import annotations

import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
THETA5 = math.sqrt(5.0)
THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
LOWER_CORRIDOR = 3.2588407547461085
ALPHA_C7SQ = 10
ALPHA_C7CUBE = 33
OUT = {}


def w2_block(q):
    A = np.array([[1, 1], [-1, -1]], dtype=float)
    B = np.array([[0, 0], [1, 0]], dtype=float)
    M = np.zeros((2 * q, 2 * q), dtype=float)
    for x in range(q):
        for y in range(q):
            d = (x - y) % q
            if d == 0:
                blk = np.eye(2)
            elif d == 1:
                blk = A
            elif d == q - 1:
                blk = B
            else:
                blk = np.zeros((2, 2))
            M[2 * x:2 * x + 2, 2 * y:2 * y + 2] = blk
    return M


def main():
    ps = [0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 1 / 3, 0.4, 0.5, 0.6, 2 / 3, 0.75, 0.8, 0.9, 1.0, 1.5, 2.0]
    s5 = np.linalg.svd(w2_block(5), compute_uv=False)
    s7 = np.linalg.svd(w2_block(7), compute_uv=False)
    s5c = s5[s5 > 1e-8]
    s7c = s7[s7 > 1e-8]
    # tensor square C5^2: singular values are products s5_i*s5_j (exact identity)
    s5sq = np.array([a * b for a in s5c for b in s5c])
    OUT["witness"] = {
        "C5": {"d": 2, "shape": [10, 10], "singular_values": s5.tolist()},
        "C7": {"d": 2, "shape": [14, 14], "singular_values": s7.tolist()},
        "C5sq_tensor": {"d": 4, "shape": [100, 100], "singular_values": s5sq.tolist()},
    }

    rows = []
    print("G_p calibration table (explicit feasible matrices give upper bounds U_p; laws give lower bounds L_p)")
    print("G_p(C5): lower = max(sqrt5, 5^p for p<1; exact 5 for p>=1); best explicit upper U_p = min(w2-block, w4 clique 2.5*2^p); p>=1 exact 5")
    print("G_p(C5^2): lower = 5 (Theta(C5^2)=alpha=5); best explicit upper = min(block tensor square, clique tensor (2.5*2^p)^2); p>=1 exact 25")
    print("G_p(C7): lower = max(7^p, sqrt10, 33^(1/3), 3.2588407547461085) for p<1; exact 7 for p>=1; best explicit upper = min(w2-block, w4 clique 3.5*2^p); p>=1 exact 7")
    for p in ps:
        U5_block = float(np.sum(s5c ** p) / 2)
        U7_block = float(np.sum(s7c ** p) / 2)
        U5sq_block = float(np.sum(s5sq ** p) / 4)
        # w4 clique-partition representation N=sum_i 1_{P_i}1_{P_i}^T, P_i={(i,0),(i+1,1)}:
        # d=2, rank q, singular values all 2 -> G_p(C_q) <= (q/2)*2^p (verified independently)
        U5_clique = 2.5 * (2.0 ** p)
        U7_clique = 3.5 * (2.0 ** p)
        U5 = min(U5_block, U5_clique)
        U7 = min(U7_block, U7_clique)
        U5sq = min(U5sq_block, U5_clique ** 2)
        if p >= 1:
            U5 = U7 = None  # set exact below
        L5 = 5.0 if p >= 1 else max(THETA5, 5.0 ** p)
        L5sq = 5.0 if p < 1 else 25.0  # Theta(C5^2)=5; but for p>=1 exact G_p(C5^2)=n=25
        if p >= 1:
            L5 = 5.0  # exact G_p(C5)=n for p>=1
            L5sq = 25.0
            U5 = 5.0
            U7 = 7.0
            U5sq = 25.0
        L7 = 7.0 if p >= 1 else max(7.0 ** p, math.sqrt(ALPHA_C7SQ), ALPHA_C7CUBE ** (1 / 3), LOWER_CORRIDOR)
        # sanity: laws
        assert THETA5 - 1e-12 <= U5
        assert L5sq - 1e-12 <= U5sq
        assert L7 - 1e-12 <= U7
        # sanity: tensor identity U5sq = U5^2
        assert abs(U5sq - U5 ** 2) < 1e-8, (p, U5sq, U5 ** 2)
        # bounds for C5^2 inherited: 5 <= G_p(C5^2) <= G_p(C5)^2 <= U5^2
        rec = {
            "p": p,
            "G_p_C5_lower": L5, "G_p_C5_upper": U5,
            "G_p_C5_upper_block": U5_block, "G_p_C5_upper_clique": U5_clique,
            "G_p_C5sq_lower": L5sq, "G_p_C5sq_upper": U5sq,
            "U5_squared": U5 ** 2,
            "G_p_C7_lower": L7, "G_p_C7_upper": U7,
            "G_p_C7_upper_block": U7_block, "G_p_C7_upper_clique": U7_clique,
            "C7_upper_below_theta": bool(U7 < THETA7),
            "C5_upper_ge_sqrt5": bool(U5 >= THETA5),
            "C5sq_upper_ge_5": bool(U5sq >= 5.0),
            "C5sq_upper_le_C5_upper_sq": bool(U5sq <= U5 ** 2 + 1e-9),
        }
        rows.append(rec)
        print(f"p={p:6.3f} | C5: [{L5:.6f}, {U5:.6f}] | C5^2: [{L5sq:.6f}, {U5sq:.6f}] (U5^2={U5**2:.6f}) | C7: [{L7:.6f}, {U7:.6f}] {'<theta!' if U7 < THETA7 else '>=theta'}")
    OUT["rows"] = rows
    OUT["summary"] = {
        "theta_C5": THETA5, "theta_C7": THETA7, "lower_corridor_C7": LOWER_CORRIDOR,
        "C5_gate": "G_p(C5)>=sqrt5 proved for ALL p>0 (Theta(C5)<=G_p(C5)); explicit best upper (=clique 2.5*2^p) >= sqrt5 for all tested p; exact G_p(C5)=5 for p>=1; p->0 limit candidate 2.5 (=H_f)",
        "C5_valid_p_range": "all p>0 satisfy the normalization/C5 gate; strict-improvement window is 0<p<1 only (for p>=1 G_p=n exactly)",
        "C5sq_sanity": "5 <= G_p(C5^2) <= G_p(C5)^2; explicit clique tensor gives U_p(C5^2)=(2.5*2^p)^2 exactly; all tested p pass",
        "C7_result": "no tested p in [0.02,2.0] gives an explicit G_p(C7) upper bound below theta(C7)=3.317667; best explicit upper = min(w2-block, w4 clique-partition) = w4 clique-partition 3.5*2^p: 3.5489 at p=.02, 3.7512 at p=.1, 4.0204 at p=.2, 4.9497 at p=.5, limit 3.5 as p->0; all >theta",
        "p_range_note": "lower bound for C7 is max(7^p, sqrt10=3.1623, 33^(1/3)=3.2075, 3.25884...) for 0<p<1, exact 7 for p>=1; at p=.1 lower 3.25884, upper 3.7512",
    }
    print("\nSUMMARY:")
    for k, v in OUT["summary"].items():
        print(f"  {k}: {v}")
    with open(os.path.join(W5, "outputs", "gp_c5_table.json"), "w") as f:
        json.dump(OUT, f, indent=2)
    print("wrote outputs/gp_c5_table.json")


if __name__ == "__main__":
    main()
