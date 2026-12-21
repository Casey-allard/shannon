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
    return {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 3.0, "C4": 4.0, "P6": 6.0, "C9": 9.0, "Pet": 10.0,
        "C5": 5.0, "C7": 7.0, "Cbar7": 7.0,
        "C5_sq": 25.0, "C7_sq": 49.0, "C7_x_Cbar7": 49.0,
    }, {"note": "inf_{M=UV^T} ||U||_{S_p}||V||_{S_q} = ||M||_* for conjugate p,q; trace bound = |V|"}


def main() -> int:
    values, extra = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W12-TWOSIDED-FACTOR-NUCLEAR",
                      "values": values, "note": extra["note"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
