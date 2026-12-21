#!/usr/bin/env python3
"""Negative-fugacity (signed) hard-core free energy phi(G)=ln|I_G(-t)|/ln|1-t| at t=0.1086."""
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


CID = "R2-P1D-W3-SIGNED-HC-NEG-T01086"
PARAMS = {'t': 0.1086}
DEFINITION = 'phi_t(G)=ln|I_G(-t)|/ln|1-t|, z=-t negative fugacity in the exact independence polynomial; phi(Kbar_m)=m'

def compute():
    t = 0.1086
    return {k: C.hardcore_complex(k, complex(-t, 0.0)) for k in C.KEYS}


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
