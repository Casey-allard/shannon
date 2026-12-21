#!/usr/bin/env python3
"""Task 1 core verification: independent rho_2 on basic graphs.

Checks rho_2(C5)=2, rho_2(C7)=3, rho_2(Kbar_n)=n, rho_2(K_n)=1 for n=1..6, plus C4, C6,
P3.  Also cross-checks the symmetry-reduced implementation against the generic one on
C5, C7, C4, C6 (a nontrivial consistency check of the orbit ansatz).

Outputs: outputs/01_verify_small.json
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


def main():
    res = {"generic": {}, "invariant_crosscheck": {}}
    P3 = R.np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=int)
    graphs = {"C5": R.cycle(5), "C7": R.cycle(7), "C4": R.cycle(4), "C6": R.cycle(6), "P3": P3}
    for n in range(1, 7):
        graphs[f"K{n}"] = R.complete(n)
        graphs[f"Kbar{n}"] = R.edgeless(n)
    for name, A in graphs.items():
        r = R.generic_sdp(A, solver="CLARABEL")
        if r["value"] is None:
            r["fallback_SCS"] = R.generic_sdp(A, solver="SCS")
            r = {**r["fallback_SCS"], "clarabal_status": r["status"]}
        res["generic"][name] = r
        print("generic", name, r["value"], r["status"], r["seconds"])

    # cross-check invariant ansatz on vertex-transitive graphs
    for name, A, gens in [
        ("C5", R.cycle(5), R.gens_cycle(5)),
        ("C7", R.cycle(7), R.gens_cycle(7)),
        ("C4", R.cycle(4), R.gens_cycle(4)),
        ("C6", R.cycle(6), R.gens_cycle(6)),
    ]:
        ri = R.invariant_sdp(A, gens, solver="CLARABEL")
        res["invariant_crosscheck"][name] = ri
        print("invariant", name, ri["value"], ri["status"], ri["times"])

    # assertions on the required values
    def gv(name):
        return res["generic"][name]["value"]

    checks = {
        "rho2(C5)==2": abs(gv("C5") - 2) < 1e-4,
        "rho2(C7)==3": abs(gv("C7") - 3) < 1e-4,
        "rho2(Kbar_n)==n": all(abs(gv(f"Kbar{n}") - n) < 1e-4 for n in range(1, 7)),
        "rho2(K_n)==1": all(abs(gv(f"K{n}") - 1) < 1e-4 for n in range(1, 7)),
        "rho2(C4)==2": abs(gv("C4") - 2) < 1e-4,
        "rho2(C6)==3": abs(gv("C6") - 3) < 1e-4,
        "rho2(P3)==2": abs(gv("P3") - 2) < 1e-4,
        "generic==invariant (<=5e-3)": all(
            abs(res["generic"][k]["value"] - res["invariant_crosscheck"][k]["value"]) < 5e-3
            for k in ["C5", "C7", "C4", "C6"]
        ),
    }
    res["checks"] = checks
    print(json.dumps(checks, indent=2))
    (OUT / "01_verify_small.json").write_text(json.dumps(res, indent=2))
    print("wrote outputs/01_verify_small.json")


if __name__ == "__main__":
    main()
