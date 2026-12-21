#!/usr/bin/env python3
"""Generalized Ihara graph-zeta / loop-series determinant functional phi=ln|det(I-uA+u^2(D-tI))|/ln|1-u^2 t| at t=3,u=0.11351."""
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


CID = "R2-P1D-W3-IHARA-ZETA-LOOP"
PARAMS = {'t': 3.0, 'u': 0.11351}
DEFINITION = 'phi(G)=ln|det(I-uA_G+u^2(D_G-tI))|/ln|1-u^2 t|; Kbar_m -> m'

def compute():
    t, u = 3.0, 0.11351
    return {k: C.ihara_det(k, t, u) for k in C.KEYS}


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
