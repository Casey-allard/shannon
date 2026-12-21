#!/usr/bin/env python3
"""Complex-fugacity (signed) hard-core free energy phi(G)=ln|I_G(r e^{i theta})|/ln|1+r e^{i theta}| at r=3, theta=0.3."""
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


CID = "R2-P1D-W3-SIGNED-HC-COMPLEX"
PARAMS = {'r': 3.0, 'theta': 0.3}
DEFINITION = 'phi_z(G)=ln|I_G(z)|/ln|1+z|, complex fugacity z=r e^{i theta}; phi(Kbar_m)=m'

def compute():
    r, theta = 3.0, 0.3
    z = r * complex(math.cos(theta), math.sin(theta))
    return {k: C.hardcore_complex(k, z) for k in C.KEYS}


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
