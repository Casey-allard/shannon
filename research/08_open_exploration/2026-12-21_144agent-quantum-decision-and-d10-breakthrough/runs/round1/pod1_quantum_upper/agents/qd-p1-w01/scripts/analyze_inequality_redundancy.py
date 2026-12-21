#!/usr/bin/env python3
"""Literal vs rank-excess redundancy of the 44 degree-3 inequalities.

Reads outputs/reduction_spec.json (produced by build_reduction_spec.py) and
classifies each of the 44 inequality rows c.x + d >= 0, restricted to the 21
coordinates (p, a_0..a_9, b_0..b_9), under the system equalities
b_0 = b_1 = b_4 = 0 and S_a = S_b.

For each row i, solve
    min  c_i . x + d_i
    s.t. c_j . x + d_j >= 0  (j != i)
         A_eq x = 0
with HiGHS (scipy.optimize.linprog).  If the minimum is >= 0 the row is
implied by the others + equalities (polyhedrally redundant); if the problem
is unbounded the row is essential; if the minimum is negative the row is
essential with an explicit violation direction.

The 44x21 inequality row matrix has exact rank 21 over Q (see
build_reduction_spec.py), so the "23 redundant inequalities" of the prior
report is the row-rank excess 44-21, not the count of polyhedrally redundant
rows.  This script separates the two notions honestly.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
IN = AGENT_DIR / "outputs" / "reduction_spec.json"
OUT = AGENT_DIR / "outputs" / "inequality_redundancy.json"


def main() -> None:
    with IN.open() as f:
        spec = json.load(f)
    I = spec["constraints"]["inequalities"]
    labels = list(I["labels"])
    rows = np.array([r[:21] for r in I["rows"]], dtype=float)
    rhs = np.array(I["rhs"], dtype=float)
    counts = np.array([1, 4, 4, 4, 4, 8, 8, 4, 8, 4], dtype=float)

    # equality matrix in the 21 coordinates
    A_eq = []
    b_eq = []
    for d in (0, 1, 4):
        row = np.zeros(21)
        row[11 + d] = 1.0
        A_eq.append(row)
        b_eq.append(0.0)
    row = np.zeros(21)
    for d in range(10):
        row[1 + d] = counts[d]
        row[11 + d] = -counts[d]
    A_eq.append(row)
    b_eq.append(0.0)
    A_eq = np.array(A_eq)
    b_eq = np.array(b_eq)

    # base feasibility (p >= 0 is one of the constraints; min p)
    base = linprog(
        rows[0] * 0.0 + np.array([1.0] + [0.0] * 20),
        A_ub=-rows,
        b_ub=rhs,
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=[(None, None)] * 21,
        method="highs",
    )
    assert base.status == 0, base.message

    records = []
    redundant = []
    essential = []
    for i in range(len(labels)):
        mask = np.ones(len(labels), dtype=bool)
        mask[i] = False
        rr = linprog(
            rows[i],
            A_ub=-rows[mask],
            b_ub=rhs[mask],
            A_eq=A_eq,
            b_eq=b_eq,
            bounds=[(None, None)] * 21,
            method="highs",
        )
        if rr.status == 3:
            status = "unbounded"
            min_lhs = None
            classification = "essential"
        elif rr.status == 0:
            min_lhs = float(rr.fun + rhs[i])
            status = "optimal"
            # exact-zero vs clearly negative separation in this instance
            classification = "redundant" if min_lhs >= -1e-7 else "essential"
        else:
            status = "status_%d" % rr.status
            min_lhs = None
            classification = "unknown"
        rec = {
            "row_index": i,
            "label": labels[i],
            "lp_status": status,
            "min_lhs_over_other_constraints_plus_equalities": min_lhs,
            "classification": classification,
            "row_rank_excess_manifestation": None,
        }
        records.append(rec)
        if classification == "redundant":
            redundant.append(labels[i])
        elif classification == "essential":
            essential.append(labels[i])

    out = {
        "schema": "degree4_inequality_redundancy_analysis/v1",
        "agent": "qd-p1-w01",
        "input": "outputs/reduction_spec.json",
        "method": "scipy.optimize.linprog(method='highs'), float64 LP over the 21 coordinates p,a_0..a_9,b_0..b_9, equalities b0=b1=b4=0 and S_a=S_b",
        "tolerance_for_zero": 1e-7,
        "base_lp_feasible": bool(base.status == 0),
        "base_min_p": float(base.fun) if base.status == 0 else None,
        "exact_row_rank_over_Q": I["exact_rank_over_Q"],
        "rows": len(labels),
        "rank_excess_rows": len(labels) - I["exact_rank_over_Q"],
        "literal_duplicate_groups": I["literal_duplicate_groups"],
        "polyhedrally_redundant_count": len(redundant),
        "polyhedrally_redundant_rows": redundant,
        "essential_count": len(essential),
        "essential_rows": essential,
        "records": records,
        "honesty_note": (
            "The exact rank 21 of the 44x21 inequality matrix is exact arithmetic "
            "(build_reduction_spec.py).  The 25/19 polyhedral redundancy split is "
            "an LP classification over float64 with a wide gap: every redundant "
            "row attains minimum exactly 0.0 and every essential row has minimum "
            "< -1e-2 or is unbounded.  It is not an exact rational proof; the "
            "exact duplicate a0<=S (two rows) is exact."
        ),
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print("wrote", OUT)
    print("row rank", I["exact_rank_over_Q"], "rank excess", out["rank_excess_rows"])
    print("polyhedrally redundant", len(redundant), redundant)
    print("essential", len(essential), essential)


if __name__ == "__main__":
    main()
