#!/usr/bin/env python3
"""Exact saturation checks for the two large public BPZ/baseR5 families.

For family K in {B, N}: compute the compatibility complement
    U_K = Z7^5 \\ N(F_K) = {x : x not confusable with any point of F_K},
i.e. exactly the points that may be adjoined to F_K in an independent set.
Then solve the maximum independent set problem on the induced conflict graph of
U_K exactly with HiGHS MILP.  For B we also exhaustively enumerate all
independent sets of the 16-point complement.

Outputs alphabet_saturation.json / alphabet_saturation_stdout.txt.

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error alphabet_saturation.py
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
import z7lib as Z
from bpz_alphabet import BASE

HERE = Path(__file__).resolve().parent


def alpha_of(points):
    n = len(points)
    rows = []
    cols = []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if not Z.compat_points([points[i]], [points[j]]):
                rows += [r, r]
                cols += [i, j]
                r += 1
    A = csr_matrix((np.ones(2 * r), (rows, cols)), shape=(r, n)) if r else None
    cons = [LinearConstraint(A, -np.inf, np.ones(r))] if r else []
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=cons, options={"time_limit": 300.0, "mip_rel_gap": 0.0})
    sel = [i for i in range(n) if res.x is not None and res.x[i] > 0.5]
    return res.status, str(res.message), sel, points


def main():
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    out = {}
    for key in ("B", "N"):
        comp_pts = Z.points_of(~Z.dilate(Z.as_grid(fam[key])))
        status, msg, sel, pts = alpha_of(comp_pts)
        rec = {
            "family": key, "size": len(fam[key]),
            "complement_size": len(comp_pts),
            "milp_status": int(status), "milp_message": msg,
            "alpha_complement": len(sel),
            "max_extension_total": len(fam[key]) + len(sel),
            "one_max_set": [list(pts[i]) for i in sel],
            "optimal": bool(status == 0),
        }
        if key == "B":
            n = len(comp_pts)
            nb = [0] * n
            for i in range(n):
                for j in range(n):
                    if i != j and not Z.compat_points([pts[i]], [pts[j]]):
                        nb[i] |= 1 << j
            res = []

            def rec_ind(cands, chosen):
                if not cands:
                    res.append(tuple(chosen))
                    return
                v = (cands & -cands).bit_length() - 1
                rec_ind(cands & ~(1 << v), chosen)
                rec_ind((cands & ~(1 << v)) & ~nb[v], chosen + [v])
            rec_ind((1 << n) - 1, [])
            maxsets = [frozenset(pts[i] for i in r) for r in res if len(r) == 8]
            rec["independent_set_size_histogram"] = {
                str(k): sum(1 for r in res if len(r) == k) for k in sorted(set(len(r) for r in res))}
            rec["number_of_max_sets_size_8"] = len(maxsets)
            rec["O_H_V_are_max_sets"] = {k: bool(frozenset(fam[k]) in maxsets) for k in ("O", "H", "V")}
        out[key] = rec
        print(key, "size", len(fam[key]), "complement", len(comp_pts),
              "MILP status", status, "alpha", len(sel), "extension total", rec["max_extension_total"])
        if key == "B":
            print("   independent-set size histogram:", rec["independent_set_size_histogram"])
            print("   max sets size 8:", rec["number_of_max_sets_size_8"],
                  "O/H/V included:", rec["O_H_V_are_max_sets"])
    (HERE / "alphabet_saturation.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
