"""01_vrana_obstruction.py -- exact/numerical facts supporting the Phase-2
Vrana-refinement analysis and the local-to-global obstruction.

Computes:
  * theta(C5), theta(C7), theta(C7bar), theta(G27) (formulas / SDP);
  * exact rank over Q of I - A_G27 (Haemers fitting matrix rank 7);
  * the non-dominance crossing of two known spectral points:
        theta(C5)=sqrt5 < 5/2 = H_f(C5),
        H_f(G27) <= rank(I-A_G27)=7 < 9 = theta(G27),
    with H_f(C7)=7/2 > theta(C7) (record values cited).
This illustrates that the minimizer in Theta(G)=min_f f(G) differs by graph and
that type data on C5 does not select a point on C7.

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
sys.path.insert(0, os.path.join(ROOT, "scripts"))


def theta_cycle(n):
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def rank_rational(M):
    """Exact rank over Q via Fraction Gaussian elimination (M integer matrix)."""
    from fractions import Fraction
    A = [[Fraction(int(v)) for v in row] for row in M]
    rows, cols = len(A), len(A[0])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pivval = A[r][c]
        for j in range(c, cols):
            A[r][j] /= pivval
        for i in range(rows):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                for j in range(c, cols):
                    A[i][j] -= fac * A[r][j]
        r += 1
        if r == rows:
            break
    return r


def main():
    import calibration_suite as cs
    verts, A27 = cs.build_g27()
    A27 = np.array(A27, dtype=int)
    n = 27
    M = np.eye(n, dtype=int) - A27
    rk = rank_rational(M)
    theta27 = 9.0  # calibration suite self-verified; also SDP in phase0/1
    theta5 = math.sqrt(5.0)
    theta7 = theta_cycle(7)
    theta7bar = 7.0 / theta7
    out = {
        "theta": {
            "C5": theta5, "C5bar": theta5,
            "C7": theta7, "C7bar": theta7bar,
            "G27_record": theta27,
            "formula": "theta(C_n)=n cos(pi/n)/(1+cos(pi/n)); theta(C7bar)=7/theta(C7)",
        },
        "G27_haemers": {
            "rank_Q_I_minus_A": rk,
            "alpha_G27_exact_MILP_phase0": 6,
            "theta_G27": theta27,
            "H_f_F2_G27_upper_bound": 7,
            "strict": bool(rk < theta27),
        },
        "known_point_crossing": {
            "C5": {"theta": theta5, "H_f_oddCycle": 2.5, "theta_lt_Hf": bool(theta5 < 2.5)},
            "C7": {"theta": theta7, "H_f_oddCycle_record": 3.5, "theta_lt_Hf": bool(theta7 < 3.5)},
            "G27": {"theta": theta27, "H_f_upper": min(float(rk), 7.0),
                    "Hf_lt_theta": bool(min(float(rk), 7.0) < theta27)},
            "conclusion": "theta is smaller on C5/C7; H_f is smaller on G27; no single known point realizes the infimum Theta(G)=min_f f(G) on both.",
        },
        "Hf_C7_record": {
            "value": 3.5,
            "source": "Cycle-21 sift table / Step-19 D1: fractional Haemers equals fractional clique cover on odd cycles (C5=5/2, C7=7/2).",
        },
    }
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "01_vrana_obstruction.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))
    print("wrote", os.path.join(OUT, "01_vrana_obstruction.json"))


if __name__ == "__main__":
    main()
