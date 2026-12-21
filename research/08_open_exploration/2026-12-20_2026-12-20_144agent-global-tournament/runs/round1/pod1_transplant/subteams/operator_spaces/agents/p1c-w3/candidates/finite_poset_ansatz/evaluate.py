#!/usr/bin/env python3
"""Species-2 evaluator for POD1C-FINITE-POSET-ANSATZ.

This evaluator recomputes ONLY the finite 14-key value tuple of the explicit
finite-poset / few-product asymmetric convex-corner ansatz of p1c-w3:

  c = 0.30685 (c0=1/vartheta(C7)=0.301416609 < c <= 1/3)
  C(C7)    = conv_down( TH(Cbar7) union { c * 1_7 } )
  C(Cbar7) = TH(C7) intersect { b >= 0 : sum_v b_v <= 1/c }
  C(C5)    = TH(Cbar5)
  C(G)     = TH(bar G) for P3, C4, P6, C9, Pet (perfect graphs -> alpha)
  products: C5_sq=5, C7_sq=(1/c)^2, C7_x_Cbar7=(1/c)*(7c)=7.

It does NOT construct a global convex-corner family on all finite graphs and
does NOT prove Kronecker closure or contravariance for all graphs.  A passing
numeric gate is explicitly NOT a proof and NOT a claim that this is a valid
Vrana spectral point.
"""
from __future__ import annotations

import json
import math


def compute_values() -> dict:
    c = 0.30685
    sqrt5 = math.sqrt(5.0)
    vartheta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vartheta_c9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    # finite-poset ansatz values
    x = 1.0 / c            # C(C7) uniform radius is c  -> phi = log_2(1/c) -> 2^F = 1/c
    y = 7.0 * c            # C(Cbar7) uniform radius 1/(7c) -> phi = 7c
    assert c > 1.0 / vartheta_c7
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": vartheta_c9,
        "Pet": 4.0,
        "C5": sqrt5,
        "C7": x,
        "Cbar7": y,
        "C5_sq": 5.0,
        "C7_sq": x * x,
        "C7_x_Cbar7": x * y,
    }


def main() -> int:
    print(json.dumps({
        "species": "species2",
        "candidate_id": "POD1C-FINITE-POSET-ANSATZ",
        "values": compute_values(),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
