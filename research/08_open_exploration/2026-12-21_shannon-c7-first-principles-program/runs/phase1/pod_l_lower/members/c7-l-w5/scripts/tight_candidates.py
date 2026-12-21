#!/usr/bin/env python3
"""Theta-tight weighted-screen candidates at m=3: cosets of 8 lines H=<(1,b,c)>
with bc=+-1 in Z7^3.

Computes quotient Q_H on Z7^2: |S_H|=26, degree 26, theta(Q_H)=theta(C7)^3/7,
alpha(Q_H) (exact MILP), spectrum, and a greedy lower bound on alpha(Q_H^2)
lifted to a code in C7^6.  Saves outputs/tight_candidates.json.
"""
import itertools
import json
import math
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theta_common import THETA7, theta_weighted, alpha_weighted

TH = THETA7
B_LINES = [(1, b, c) for b in (2, 3, 4, 5) for c in (2, 3, 4, 5) if (b * c) % 7 in (1, 6)]


def reduce_line(x, B):
    c = int(x[0]) % 7
    return ((int(x[1]) - c * B[1]) % 7, (int(x[2]) - c * B[2]) % 7)


def quotient_S(B):
    S = set()
    for x in itertools.product((6, 0, 1), repeat=3):
        if all(v == 0 for v in x):
            continue
        S.add(reduce_line(x, B))
    return sorted(S)


def main():
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    report = {"theta": TH, "theta_cubed_over_7": TH ** 3 / 7, "lines": []}
    assert len(B_LINES) == 8
    for B in B_LINES:
        S = quotient_S(B)
        S0 = set(S) | {(0, 0)}
        # full adjacency of Q_H on Z7^2
        verts = list(itertools.product(range(7), repeat=2))
        idx = {v: i for i, v in enumerate(verts)}
        E = []
        for i, v in enumerate(verts):
            for j in range(i + 1, 49):
                d = ((verts[j][0] - v[0]) % 7, (verts[j][1] - v[1]) % 7)
                if d in set(S):
                    E.append((i, j))
        # spectrum via FFT
        arr = np.zeros((7, 7))
        for s in S:
            arr[s[0], s[1]] = 1
        F = np.fft.fft2(arr).real
        thQ = theta_weighted(E, [1.0] * 49)[0]
        alQ, chosen, msg = alpha_weighted(49, E, [1.0] * 49, time_limit=20)
        rec = {
            "H_generator": list(B), "S_size": len(S), "degree": len(S),
            "theta_Q_sdp": thQ, "theta_Q_theory": TH ** 3 / 7,
            "alpha_Q": alQ, "alpha_Q_milp_status": msg,
            "spectrum_min_max": [float(F.min()), float(F.max())],
            "hoffman_bound": float(49 * (-F.min()) / (len(S) - F.min())),
        }
        report["lines"].append(rec)
        print("H", B, "|S|", len(S), "thetaQ", round(thQ, 9),
              "alphaQ", alQ, "msg", msg, flush=True)

    # ---- greedy lower bound on alpha(Q_H^2) for the first line ----
    B = B_LINES[0]
    S0 = set(quotient_S(B)) | {(0, 0)}
    verts4 = list(itertools.product(range(7), repeat=4))  # two Z7^2 blocks
    def pair_indep(u, v):
        d0 = ((u[0] - v[0]) % 7, (u[1] - v[1]) % 7)
        d1 = ((u[2] - v[2]) % 7, (u[3] - v[3]) % 7)
        return not (d0 in S0 and d1 in S0)
    rng = random.Random(7)
    best = []
    for trial in range(15):
        order = verts4[:]
        rng.shuffle(order)
        chosen_words = []
        for u in order:
            ok = True
            for v in chosen_words:
                if not pair_indep(u, v):
                    ok = False
                    break
            if ok:
                chosen_words.append(u)
        if len(chosen_words) > len(best):
            best = chosen_words[:]
    ok = all(pair_indep(a, b) for i, a in enumerate(best) for b in best[i + 1:])
    report["first_line_Q_squared"] = {
        "H_generator": list(B), "greedy_independent_size": len(best),
        "greedy_verified": ok,
        "lift_code_size_in_C7_6": 49 * len(best),
        "lift_rate": (49 * len(best)) ** (1.0 / 6),
        "note": "greedy lower bound only; upper theta(Q_H)^2 = %.6f" % (TH ** 6 / 49),
    }
    print("Q_H^2 greedy:", report["first_line_Q_squared"], flush=True)

    # verify the lifted code itself (words in C7^3: index coset rep + H element)
    # Each quotient vertex (a,b) represents coset with pivot coord 0: (0,a,b)+t*B.
    def coset_rep(v):
        # unique rep with coord0=0: subtract v0*B
        c = v[0] % 7
        return ((v[0] - c * B[0]) % 7, (v[1] - c * B[1]) % 7, (v[2] - c * B[2]) % 7)
    lifted = set()
    for (a0, a1, b0, b1) in best:
        rep0 = coset_rep((0, a0, a1))
        rep1 = coset_rep((0, b0, b1))
        for t0 in range(7):
            w0 = tuple((rep0[k] + t0 * B[k]) % 7 for k in range(3))
            for t1 in range(7):
                w1 = tuple((rep1[k] + t1 * B[k]) % 7 for k in range(3))
                lifted.add(w0 + w1)
    lifted = list(lifted)
    ok_lift = True
    for i in range(len(lifted)):
        for j in range(i + 1, len(lifted)):
            if all(((lifted[i][k] - lifted[j][k]) % 7) in (0, 1, 6) for k in range(6)):
                ok_lift = False
                break
        if not ok_lift:
            break
    report["first_line_Q_squared"]["lifted_code_size"] = len(lifted)
    report["first_line_Q_squared"]["lifted_code_verified_independent"] = ok_lift
    print("lifted code size", len(lifted), "verified", ok_lift, flush=True)

    with open(os.path.join(outdir, "tight_candidates.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote tight_candidates.json")


if __name__ == "__main__":
    main()
