#!/usr/bin/env python3
"""P2-W04-ORBIT-THETA evaluator (self-contained, gate v5 / 14 keys, KILL).

Orbit-uniform / vertex-uniform weighted theta.  On a vertex-transitive graph
every automorphism-invariant weight vector is constant (single orbit), and
theta_{c*1}(G) = c * theta(G) by homogeneity, so after normalization the
weighted theta is identically theta(G).  Values are the exact known Lovasz
theta values:
    Kbar_m: m; P3,C4: 2; P6: 3; C9: 9 cos(pi/9)/(1+cos(pi/9)); Pet: 4;
    C5: sqrt(5); C7: vartheta(C7); Cbar7: 7/vartheta(C7);
    C5^2: 5; C7^2: vartheta(C7)^2; C7 boxtimes Cbar7: 7.
This is the boundary vartheta point: the strict C7 and Cbar7 targets fail
with exact margin 0 (complement duality product = 7).
"""
from __future__ import annotations

import json
import math
import sys

sys.dont_write_bytecode = True


def compute_values():
    vt = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    c9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": c9,
        "Pet": 4.0,
        "C5": math.sqrt(5.0),
        "C7": vt,
        "Cbar7": 7.0 / vt,
        "C5_sq": 5.0,
        "C7_sq": vt * vt,
        "C7_x_Cbar7": 7.0,
    }


def main():
    print(json.dumps({
        "species": "species2",
        "candidate_id": "P2-W04-ORBIT-THETA",
        "values": compute_values(),
        "note": ("kill: boundary theta point; C7 equals vartheta(C7) and "
                 "Cbar7 equals vartheta(Cbar7), exact strict margins 0"),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
