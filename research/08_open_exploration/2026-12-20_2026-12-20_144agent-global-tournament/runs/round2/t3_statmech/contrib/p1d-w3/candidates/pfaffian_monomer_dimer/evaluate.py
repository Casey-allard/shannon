#!/usr/bin/env python3
"""Pfaffian duplicated-gadget monomer-dimer functional phi(G)=|V|+beta ln|Pf(S_G(s))| at s=-0.2462, beta=2."""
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


CID = "R2-P1D-W3-PFAFFIAN-MONOMER-DIMER"
PARAMS = {'s': -0.2462, 'beta': 2.0}
DEFINITION = 'phi(G)=|V|+beta ln|Pf(S_G(s))|, S_G(s) duplicated 2n x 2n skew gadget: dimer pairs weight 1, edges (u0,v0),(u1,v1) weight s; Kbar_m -> m'

def compute():
    s, beta = -0.2462, 2.0
    return {k: C.NV[k] + beta * C.pfaffian_logabs(k, s) for k in C.KEYS}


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
