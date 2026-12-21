#!/usr/bin/env python3
"""Vertex-count plus fermionic determinant correction phi(G)=|V| + alpha ln|det(I+sA_G)| at s=0.65, alpha=-0.5."""
from __future__ import annotations

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
import r2common as C


CID = "R2-P1D-W3-VERTEX-DET"
PARAMS = {'s': 0.65, 'alpha': -0.5}
DEFINITION = 'phi(G)=|V(G)| + alpha ln|det(I+s A_G)|; Kbar_m -> m'

def compute():
    s, alpha = 0.65, -0.5
    return {k: C.vertex_det(k, s, alpha) for k in C.KEYS}


def main():
    values = compute()
    out = {
        "species": "species2",
        "candidate_id": CID,
        "values": values,
        "diagnostics": {"params": PARAMS, "definition": DEFINITION},
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
