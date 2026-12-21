#!/usr/bin/env python3
"""Valid (arbitrary-ensemble) actual-scale Gram relaxation scan.

This drops the diagonal upper bound P_00 <= 1/2401 (which is only valid for a
uniformly trace-symmetric ensemble, not for the symmetrized Gram of an
arbitrary ensemble).  All remaining constraints are necessary for any exact
r x r ensemble:
  PSD blocks, Q=0 on confusable pairs, P,Q >= 0 entrywise, P1=Q1,
  S = 1^T P 1 = Tr(rho^2) in [1/r, 1],
  P_00 = Tr((beta_i^u)^2) >= 1/(2401 r),
  P_uv, Q_uv <= S/49  (beta_i^u <= rho).
Feasibility is relaxation feasibility; infeasibility would exclude all exact
ensembles at the stated r.
"""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sdp_gram_scan as S  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "outputs")


def main():
    res = {"relaxation": "actual_scale_valid_no_diag_upper",
           "description": S.actual_scale.__doc__,
           "scan": []}
    for r in (1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 16, 24, 32, 48, 49, 64, 100):
        x = S.actual_scale(11, r, "feas", include_diag=True, diag_upper=False)
        res["scan"].append(x)
        print("valid actual m=11 r=%3d: %-10s t=%6.2f S=%s P00=%s eig-=%s eig+=%s"
              % (r, x["status"], x["time"],
                 ("%.6f" % x["S"]) if "S" in x else "-",
                 ("%.3e" % x["P_00"]) if "P_00" in x else "-",
                 ("%.2e" % x["min_eig_P_minus_Q"]) if "min_eig_P_minus_Q" in x else "-",
                 ("%.2e" % x["min_eig_P_plus_m1_Q"]) if "min_eig_P_plus_m1_Q" in x else "-"),
              flush=True)
        with open(os.path.join(OUT, "sdp_valid_scan.json"), "w") as f:
            json.dump(res, f, indent=2)
    print("written", os.path.join(OUT, "sdp_valid_scan.json"))


if __name__ == "__main__":
    main()
