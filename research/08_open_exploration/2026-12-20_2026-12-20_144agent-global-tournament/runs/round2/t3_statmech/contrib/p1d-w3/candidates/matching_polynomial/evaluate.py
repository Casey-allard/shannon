#!/usr/bin/env python3
"""Matching-polynomial signed functional phi(G)=ln|mu_G(x)|/ln x at x=2.96074 (mu_G(x)=x^n M_G(-1/x^2))."""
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


import monomer_dimer as MD

CID = "R2-P1D-W3-MATCHING-POLY"
PARAMS = {'x': 2.96074}
DEFINITION = 'phi(G)=ln|mu_G(x)|/ln x = |V| + ln|M_G(-1/x^2)|/ln x, mu_G matching polynomial; Kbar_m -> m'

def compute():
    x = 2.96074
    return {k: C.matching_poly_log(k, x, MD) for k in C.KEYS}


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
