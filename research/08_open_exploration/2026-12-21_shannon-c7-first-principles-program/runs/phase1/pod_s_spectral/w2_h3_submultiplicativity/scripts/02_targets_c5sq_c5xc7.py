#!/usr/bin/env python3
"""Compute rho_2 on the structured targets C5^2 and C5 boxtimes C7.

For vertex-transitive targets the symmetry-reduced SDP is exact (invariant optimizer
exists).  We also compute:
  * exact alpha by MILP (HiGHS),
  * theta by SDP and by closed forms (theta multiplicative),
so that the exact sandwich alpha <= rho_2 <= theta can certify rho_2 whenever they meet.

Outputs: outputs/02_targets_c5sq_c5xc7.json
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rho2_lib as R

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
SQRT5 = math.sqrt(5.0)
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def main():
    res = {"constants": {"sqrt5": SQRT5, "theta_C7": THETA_C7}}
    C5, C7 = R.cycle(5), R.cycle(7)
    targets = {
        "C5^2": (R.strong(C5, C5), R.gens_cycle_square(5), 5.0, 5.0),
        "C5xC7": (R.strong(C5, C7), R.gens_product(5, 7), SQRT5 * THETA_C7, None),
    }
    res["targets"] = {}
    for name, (A, gens, theta_expected, alpha_expected) in targets.items():
        print("=== target", name, "n=", A.shape[0], flush=True)
        row = {"n": int(A.shape[0]), "theta_expected": theta_expected}
        # exact alpha
        al = R.alpha_milp(A)
        row["alpha_milp"] = al
        print("alpha MILP", al["value"], al["status"], al["message"], flush=True)
        # symmetry-reduced rho2
        r_scs = R.invariant_sdp(A, gens, solver="SCS")
        row["rho2_SCS"] = r_scs
        print("rho2 SCS", r_scs["value"], r_scs["status"], r_scs["times"], flush=True)
        # theta SDP (only small enough for 25; 35 is fine too)
        try:
            th = R.theta_sdp(A, solver="CLARABEL")
            row["theta_sdp"] = th
            print("theta SDP", th, flush=True)
        except Exception as e:  # pragma: no cover
            row["theta_sdp"] = {"error": str(e)}
        row["sandwich"] = {
            "alpha_lower": al["value"],
            "rho2_numeric": r_scs["value"],
            "theta_upper": row.get("theta_sdp", {}).get("value"),
            "theta_closed_form": theta_expected,
        }
        res["targets"][name] = row
    (OUT / "02_targets_c5sq_c5xc7.json").write_text(json.dumps(res, indent=2))
    print("wrote outputs/02_targets_c5sq_c5xc7.json")


if __name__ == "__main__":
    main()
