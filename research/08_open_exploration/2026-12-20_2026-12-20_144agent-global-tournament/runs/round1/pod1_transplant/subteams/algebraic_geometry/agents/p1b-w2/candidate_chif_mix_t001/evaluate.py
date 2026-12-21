#!/usr/bin/env python3
"""Killed spurious Species-2 functional: phi_t(G)=theta(G)^(1-t)*chi_f(G)^t, t=1/100.

Prints one JSON object on stdout: {"species":"species2","candidate_id":...,"values":{...}}.
Retained as a failed/killed candidate: it passed the stale v1 nine-key gate, but on
shared gate v5 it fails the alpha lower bounds for Pet (4^(1-t)*(5/2)^t < 4) and
P6 (theta(P6)=3, chi_f(P6)=2 since P6 is bipartite with an edge, so
3^(1-t)*2^t < 3). It is also not a Vrana spectral point (multiplicativity and
co-homomorphism monotonicity fail; see manifest and README).
"""
from __future__ import annotations

import json
import math

T = 0.01
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_CBAR7 = 7.0 / THETA7
THETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))


def mix(theta: float, chi_f: float) -> float:
    return (theta ** (1.0 - T)) * (chi_f ** T)


def compute_values() -> dict[str, float]:
    return {
        # Kbar_m: theta=chi_f=m
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        # perfect graphs: theta=alpha; fractional chromatic numbers are chi_f(P3)=2,
        # chi_f(C4)=2, chi_f(P6)=2 (any bipartite graph with an edge has chi_f=2).
        "P3": mix(2.0, 2.0),
        "C4": mix(2.0, 2.0),
        "P6": mix(3.0, 2.0),
        "C9": mix(THETA_C9, 9.0 / 4.0),
        "Pet": mix(4.0, 5.0 / 2.0),
        "C5": mix(math.sqrt(5.0), 5.0 / 2.0),
        "C7": mix(THETA7, 7.0 / 3.0),
        "Cbar7": mix(THETA_CBAR7, 7.0 / 2.0),
        "C5_sq": mix(5.0, 5.0),
        "C7_sq": mix(THETA7 * THETA7, 49.0 / 10.0),
        "C7_x_Cbar7": mix(7.0, 7.0),
    }


def main() -> int:
    print(json.dumps({"species": "species2", "candidate_id": "P1B-W2-CHIF-MIX-001", "values": compute_values()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
