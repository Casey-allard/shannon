#!/usr/bin/env python3
"""Exact max independent set of C7^{boxtimes d} for d=1,2 via HiGHS MILP,
plus exact verification of the d=3 M=33 reference code (read-only copy from
prior campaign's lq-p5-w16 witness, not re-proved optimal here).

Run (pinned):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error small_dim_mis.py
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

import z7lib

AGENT_DIR = Path(__file__).resolve().parent


def confusable_pairs(d):
    verts = list(itertools.product(range(7), repeat=d))
    verts.sort()
    edges = []
    for i in range(len(verts)):
        a = verts[i]
        for j in range(i + 1, len(verts)):
            if z7lib.confusable(a, verts[j]):
                edges.append((i, j))
    return verts, edges


def solve_d(d):
    verts, edges = confusable_pairs(d)
    n = len(verts)
    rows = []
    cols = []
    data = []
    for k, (i, j) in enumerate(edges):
        rows.extend((k, k))
        cols.extend((i, j))
        data.extend((1.0, 1.0))
    A = csr_matrix((np.array(data, dtype=float), (np.array(rows), np.array(cols))), shape=(len(edges), n))
    c = -np.ones(n, dtype=float)
    t0 = time.time()
    res = milp(
        c=c,
        constraints=LinearConstraint(A, -np.inf * np.ones(len(edges)), np.ones(len(edges))),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        options={"time_limit": 600.0, "mip_rel_gap": 0.0, "disp": False},
    )
    elapsed = time.time() - t0
    assert res.status == 0, (res.status, res.message)
    x = np.rint(res.x).astype(int)
    chosen = [verts[i] for i in range(n) if x[i] == 1]
    ok, bad = z7lib.independent_direct(chosen)
    assert ok, bad
    return {
        "d": d, "vertices": n, "edges": len(edges), "M_exact": len(chosen),
        "milp_status": int(res.status), "milp_message": str(res.message),
        "objective": float(res.fun), "seconds": round(elapsed, 3),
        "points": [list(p) for p in sorted(chosen)],
        "verified_independent_direct": ok,
        "dual_bound": "MILP optimal (status 0, zero relative gap)",
    }


def main():
    out = {"method": "HiGHS MILP via scipy.optimize.milp, pairwise conflict constraints",
           "results": {}}
    for d in (1, 2):
        r = solve_d(d)
        r["witness_file"] = f"witness_d{d}_M{r['M_exact']}.json"
        # materialize witness from the r points
        sha = z7lib.write_witness(
            AGENT_DIR / r["witness_file"], f"qd-p3-w22-exact-d{d}-M{r['M_exact']}-v1",
            d, [tuple(p) for p in r["points"]],
            source={"pod": "pod3_lower_bound", "agent": "qd-p3-w22",
                    "method": f"exact global HiGHS MILP max independent set in Z7^{d}"},
            notes=f"Exact optimum of C7^{d} computed by MILP; independent witness checked by direct cyclic pairwise test.",
            representation="materialized_exact_milp_optimum",
        )
        r["witness_sha256"] = sha
        out["results"][str(d)] = r
        print(f"d={d}: exact M={r['M_exact']} (vertices={r['vertices']}, edges={r['edges']}, "
              f"status={r['milp_status']}, {r['seconds']}s)")

    # d=3 M=33 reference check (copy from prior read-only campaign artifact)
    src = (AGENT_DIR.parents[5] /
           "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json")
    obj = json.loads(Path(src).read_text())
    pts = [tuple(int(x) for x in p) for p in obj["points"]]
    assert obj["d"] == 3 and len(pts) == 33 and len(set(pts)) == 33
    ok_direct, bad = z7lib.independent_direct(pts)
    # copy reference into own directory for self-contained evidence
    ref_copy = AGENT_DIR / "reference_d3_M33_prior_p5w16.json"
    ref_copy.write_text(json.dumps(obj, indent=1) + "\n")
    cnt, occ = z7lib.blocker_counts(pts, 3)
    # box-sum check: for every point of I its closed-neighbourhood (27 cells)
    # contains only itself, i.e. cnt==1 on points.
    pts_arr = np.array(pts)
    points_cnt_all_one = bool(np.all(cnt[pts_arr[:, 0], pts_arr[:, 1], pts_arr[:, 2]] == 1))
    maximal = bool(int(np.sum((cnt == 0) & (occ == 0))) == 0)
    out["results"]["3"] = {
        "source_file": str(src),
        "copied_reference_file": ref_copy.name,
        "source_witness_id": obj["witness_id"],
        "M_checked": 33,
        "verified_independent_direct": ok_direct,
        "verified_independent_box_sum": points_cnt_all_one,
        "outside_zero_blocker_vertices": int(np.sum((cnt == 0) & (occ == 0))),
        "private_neighbours": int(np.sum((cnt == 1) & (occ == 0))),
        "maximal": maximal,
        "optimum_claimed_here": False,
        "note": "d=3 M=33 reference code verified independent and maximal; global optimality NOT claimed here (primal 0.5%-gap MILP probe timed out). "
                "Prior lq-p5-w16 claimed exact MILP optimality 33; we checked only the code itself.",
    }
    print(f"d=3: reference M=33 independent={ok_direct} maximal={maximal}")
    (AGENT_DIR / "small_dim_mis_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print("wrote small_dim_mis_results.json")


if __name__ == "__main__":
    main()
