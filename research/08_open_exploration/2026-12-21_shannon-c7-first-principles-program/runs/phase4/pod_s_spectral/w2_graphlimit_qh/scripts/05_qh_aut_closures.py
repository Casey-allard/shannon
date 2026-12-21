#!/usr/bin/env python3
"""Q: automorphism/rank verification and closure remarks (hypothesis (c)).

* Verifies the affine automorphism group Z7^2 : C6 of order 294 by enumerating
  GL(2,7) stabilizers of S_H.
* Records that the adjacency algebra has rank 11 (= number of distinct eigenvalues).
* Records the logical obstruction for a "quotient spectral point": a spectral point must
  be defined on all finite graphs with S1-S4; Q-specific values or typed capacities are
  not multiplicative/additive functionals on the graph semiring, and for every genuine
  spectral point on vertex-transitive Q the value is the uniform evaluation.

Outputs: outputs/05_qh_aut_closures.json
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import qh_lib

OUT = HERE.parent / "outputs"


def main():
    A, S, _ = qh_lib.build_Q()
    Sset = set(S)
    # enumerate GL(2,7)
    gl = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    det = (a * d - b * c) % 7
                    if det == 0:
                        continue
                    gl.append((a, b, c, d))
    stab = []
    for (a, b, c, d) in gl:
        ok = True
        for x, y in S:
            nx = (a * x + b * y) % 7
            ny = (c * x + d * y) % 7
            if (nx, ny) not in Sset:
                ok = False
                break
        if ok:
            stab.append((a, b, c, d))
    res = {
        "gl27_order": len(gl),
        "stabilizer_S_order": len(stab),
        "stabilizer_elements": stab,
        "affine_aut_group_order": 49 * len(stab),
        "expected_aut_order": 294,
        "matches_294": 49 * len(stab) == 294,
    }
    ev = np.linalg.eigvalsh(A.astype(float))
    distinct = np.unique(np.round(ev, 8))
    res["num_distinct_eigenvalues"] = int(len(distinct))
    res["adjacency_algebra_rank"] = int(len(distinct))
    res["rank11_matches"] = int(len(distinct)) == 11

    res["quotient_spectral_point_obstruction"] = {
        "spectral_point_domain": "all finite simple graphs, S1-S4 (additive under disjoint union, multiplicative under strong product, cohom-monotone, f(K1)=1)",
        "Q_specific_value": "a prescription of f(Q), f(Q^n) or typed capacities C(Q,P) does not define values on K1, K_n, Kbar_m, general G; no S1-S2-S3 extension is given",
        "vertex_transitive_uniform_rule": "for any genuine spectral point f and vertex-transitive Q, F(Q,P) is concave and Aut(Q)-invariant, hence f(Q)=F(Q,U); typed refinements f(Q,P)<=f(Q,U)=f(Q)",
        "typed_capacity_bound": "Theta(Q,P)<=theta(Q,P)<=theta(Q,U)=theta(Q), so typed/quotient codes cannot by themselves give a multiplicative upper bound below theta(Q)",
        "known_points_on_Q": {
            "theta(Q)": "5.216754752740535 (recorded exact algebraic / SDP confirmed)",
            "chibar_f(Q)": "49/8 = 6.125 (fractional clique cover)",
            "theta'(Q)": "equals theta (Delsarte LP, recorded)",
            "note": "all known spectral points are >= theta(Q) on Q; a sub-theta point would have to be genuinely new",
        },
    }
    (OUT / "05_qh_aut_closures.json").write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k in ("gl27_order", "stabilizer_S_order", "affine_aut_group_order", "matches_294", "num_distinct_eigenvalues", "rank11_matches")}, indent=2))


if __name__ == "__main__":
    main()
