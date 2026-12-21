#!/usr/bin/env python3
"""rho_2(C7^2) via the full Aut(C7^2)=(D7 x D7) : S2 invariant SDP (238 orbit variables,
1030 x 1030 moment matrix).  Also exact alpha(C7^2)=10 by MILP and theta=theta(C7)^2.

Run in background if needed.  Outputs: outputs/02b_target_c7sq.json
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rho2_lib as R
import fourier_block as F

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def main():
    t0 = time.time()
    A = R.strong(R.cycle(7), R.cycle(7))
    res = {
        "n": int(A.shape[0]),
        "theta_closed_form": THETA_C7**2,
        "groups": "Aut(C7 boxtimes C7) = (D7 x D7) : S2, order 392",
    }
    # alpha exact
    al = R.alpha_milp(A)
    res["alpha_milp"] = al
    print("alpha MILP", al["value"], al["status"], flush=True)
    gens = R.gens_cycle_square(7)
    # SCS solve via translation-Fourier block diagonalization (exact reformulation)
    r = F.build_block_sdp(
        A,
        gens,
        7,
        solver="SCS",
        solver_opts={"eps_abs": 1e-6, "eps_rel": 1e-6, "max_iters": 200000},
        verbose=False,
    )
    res["rho2_SCS_fourier_block"] = r
    print("rho2 SCS fourier block", r, flush=True)
    res["seconds_total"] = round(time.time() - t0, 2)
    (OUT / "02b_target_c7sq.json").write_text(json.dumps(res, indent=2))
    print("wrote outputs/02b_target_c7sq.json")


if __name__ == "__main__":
    main()
