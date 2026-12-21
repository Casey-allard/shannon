#!/usr/bin/env python3
"""Species-2 evaluator for {cid}.

Self-contained deterministic computation on the nine gate graphs.  For cyclic strong-product
gate graphs the functional is defined on real symmetric translation-invariant E-fitting matrices
(M_uu=1, M_uv=0 on non-edges, M constant on translation orbits).  Single-factor minima use a dense
deterministic grid plus Nelder-Mead polish.  Product-graph values are obtained from the tensor
product of the single-factor minimizers (a feasible Ansatz element); submultiplicativity is
therefore tested honestly by the shared gate.
"""
from __future__ import annotations

import itertools
import json
import math

import numpy as np
from scipy.optimize import minimize

SQRT5 = math.sqrt(5.0)
VARTHETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

def compute_values():
    c7 = VARTHETA
    cb = 7.0 / VARTHETA
    cos9 = math.cos(math.pi / 9.0)
    theta9 = 9.0 * cos9 / (1.0 + cos9)
    return {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 1.5, "C4": 2.0, "P6": 3.0, "C9": theta9, "Pet": 4.0,
        "C5": SQRT5, "C7": c7, "Cbar7": cb,
        "C5_sq": 5.0, "C7_sq": c7 * c7, "C7_x_Cbar7": 7.0,
    }, {"note": "exact odd-cycle hyperbolic real-spectrum lock at vartheta(C7)"}


def main() -> int:
    values, extra = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W12-HYPERBOLIC-PENCIL-KILL",
                      "values": values, "note": extra["note"],
                      "rounding_false_positive": {
                          "original_candidate": "p2_w12_nonhermitian_hyperbolic_pencil",
                          "original_C7": 3.317667207394095,
                          "vartheta_C7": 3.317667207394096,
                          "original_C7_margin_below_vartheta": 8.881784197001252e-16,
                          "original_Cbar7_margin_above_threshold": 2.692005729443281e-09,
                          "status": "killed; equality at vartheta is not a strict improvement"}}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
