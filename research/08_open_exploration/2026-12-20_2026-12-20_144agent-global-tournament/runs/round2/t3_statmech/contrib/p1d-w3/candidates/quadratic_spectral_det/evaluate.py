#!/usr/bin/env python3
"""Quadratic spectral determinant functional phi(G)=sum_i ln|a+b lambda_i+c lambda_i^2|/ln a at a=0.5,b=0.6,c=0.2."""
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


CID = "R2-P1D-W3-QUAD-SPECTRAL-DET"
PARAMS = {'a': 0.5, 'b': 0.6, 'c': 0.2}
DEFINITION = 'phi(G)=sum_i ln(a + b lambda_i + c lambda_i^2)/ln a with a>0,a!=1; Kbar_m -> m'

def compute():
    a, b, c = 0.5, 0.6, 0.2
    return {k: C.quadratic_det(k, a, b, c) for k in C.KEYS}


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
