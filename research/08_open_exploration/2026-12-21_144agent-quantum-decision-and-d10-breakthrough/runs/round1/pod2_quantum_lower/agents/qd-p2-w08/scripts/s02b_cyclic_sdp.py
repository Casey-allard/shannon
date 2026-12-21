#!/usr/bin/env python3
"""s02b: short cyclic-Z7 covariant SDP subset (cvxpy CLARABEL), incremental saves.
Avoids the slow full-cov s=7 compile; full-cov s=1..3 already saved in
outputs/s02_sdp_results.json.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w08_lib as L  # noqa: E402
import s02_covariant_sdp as S2  # noqa: E402


def main():
    out = {"description": "cyclic-Z7 covariant outer-product SDP relaxation "
                          "(cvxpy CLARABEL), d=7, m=11",
           "runs": []}
    L.save_json("s02b_cyclic_sdp.json", out)

    def add(r):
        out["runs"].append(r)
        L.save_json("s02b_cyclic_sdp.json", out)
        print("CYC", r.get("direction"), "s", r["s"], "rho", r["rho_mode"],
              "->", r["status"], "(%.2fs)" % r["solve_time_sec"], flush=True)

    out["cyclic_triple_count_t10"] = len(S2.cyclic_triples((1, 0))[0])
    L.save_json("s02b_cyclic_sdp.json", out)
    for t in [(1, 0), (1, 2), (0, 1), (1, 1)]:
        for rho_mode in ("I7", "free_diag"):
            add(S2.solve_cyclic_cov(11, 1, t, rho_mode=rho_mode))
    # s=2 at one direction, rho=I7
    add(S2.solve_cyclic_cov(11, 2, (1, 0), rho_mode="I7"))
    print("saved outputs/s02b_cyclic_sdp.json")


if __name__ == "__main__":
    main()
