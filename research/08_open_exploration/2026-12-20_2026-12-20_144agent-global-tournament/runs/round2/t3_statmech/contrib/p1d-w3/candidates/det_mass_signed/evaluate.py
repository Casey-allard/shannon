#!/usr/bin/env python3
"""Fermionic Gaussian determinant functional phi(G)=ln|det(xI-sA_G)|/ln x at s=-2, x=1.4572."""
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


CID = "R2-P1D-W3-FERMION-DET-MASS"
PARAMS = {'s': -2.0, 'x': 1.4572}
DEFINITION = 'phi(G)=ln|det(xI-sA_G)|/ln x = sum_i ln|x-s lambda_i|/ln x; Kbar_m -> m'

def compute():
    s, x = -2.0, 1.4572
    return {k: C.det_mass(k, s, x) for k in C.KEYS}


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
