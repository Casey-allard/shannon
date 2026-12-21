#!/usr/bin/env python3
"""Signed monomer-dimer functional phi(G)=|V|+beta ln|M_G(z)| at z=-0.8665, beta=-1.05."""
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

CID = "R2-P1D-W3-SIGNED-MONOMER-DIMER"
PARAMS = {'z': -0.8665, 'beta': -1.05}
DEFINITION = 'phi(G)=|V(G)| + beta ln|M_G(z)|, M_G(z)=sum_k m_k z^k monomer-dimer partition function; Kbar_m -> m'

def compute():
    z, beta = -0.8665, -1.05
    return {k: C.signed_monomer_dimer(k, z, beta, MD) for k in C.KEYS}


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
