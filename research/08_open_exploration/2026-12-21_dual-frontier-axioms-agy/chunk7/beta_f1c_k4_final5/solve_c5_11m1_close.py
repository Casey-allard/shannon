#!/usr/bin/env python3
"""Close the 21 TO orbits of c5_(1,5,9), 21 TO orbits of c5_(3,4,9), and all 924 I_8 orbits of c5_(1,6,8)."""
from __future__ import annotations

import concurrent.futures
import itertools
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix, vstack

CHUNK6_DIR = Path(__file__).resolve().parents[2] / "chunk6" / "beta_f1c_k4_exact"
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT_DIR))
from solve_c5_11m1 import enumerate_ik_orbits  # noqa: E402

_G: dict[str, Any] = {}


def _init_worker(orb_map: dict[int, list[list[int]]]) -> None:
    q = s6.build_z2_quotient("c5", (1, 1, -1), False, add_fiber_cuts=True)
    n, M, ub, mw, orbs, pt_to_orb = q["n_orbits"], q["M"], q["ub"], q["mw"], q["orbs"], q["pt_to_orb"]
    extra: dict[tuple[tuple[int, int], ...], float] = {}
    for i in range(7):
        for pts in [
            [((i + di) % 7, j, k, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)],
            [(j, (i + di) % 7, k, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)],
            [(j, k, (i + di) % 7, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)],
        ]:
            cnt: dict[int, int] = {}
            for p in pts:
                oid = pt_to_orb.get(p)
                if oid is not None:
                    cnt[oid] = cnt.get(oid, 0) + 1
            if sum(cnt.values()) > 23:
                extra[tuple(sorted(cnt.items()))] = 23.0
    keys = list(extra.keys())
    M2 = lil_matrix((len(keys), n), dtype=float)
    for r, k in enumerate(keys):
        for idx, c in k:
            M2[r, idx] = float(c)
    Ms = vstack([M, M2.tocsc()]).tocsc()
    ubs = np.concatenate([ub, np.full(len(keys), 23.0)])
    V = {
        "x3_0": np.array([sum(1.0 for (_, _, c, w) in o if w == 3 and c == 0) for o in orbs]),
        "x2_0": np.array([sum(1.0 for (_, _, c, w) in o if w == 2 and c == 0) for o in orbs]),
        "x2_3": np.array([sum(1.0 for (_, _, c, w) in o if w == 2 and c == 3) for o in orbs]),
    }
    _G["q"] = q
    _G["Ms"] = Ms
    _G["ubs"] = ubs
    _G["V"] = V
    _G["orb_map"] = orb_map


def solve_orb(args: tuple[str, int, int, int, int, float, int | None]) -> tuple[str, int, int, float, str]:
    lbl, x3v, x2v, k, oi, tl, x2_3v = args
    q, Ms, ubs, V = _G["q"], _G["Ms"], _G["ubs"], _G["V"]
    n, mw, orbs, pt_to_orb = q["n_orbits"], q["mw"], q["orbs"], q["pt_to_orb"]
    ik = _G["orb_map"][k][oi]
    m_tgt = np.array([9.0, 9.0, 24.0, 9.0, 24.0])
    ub_v = np.ones(n)
    allowed = set()
    rows = lil_matrix((k, n), dtype=float)
    for pi, ab in enumerate(ik):
        a, b = divmod(ab, 7)
        for c in (3, 4):
            oid = pt_to_orb[(a, b, c, 2)]
            rows[pi, oid] = 1.0
            allowed.add(oid)
    for i, o in enumerate(orbs):
        if any(p[3] == 2 and p[2] in (3, 4) for p in o) and i not in allowed:
            ub_v[i] = 0.0
    erows = [mw, rows.tocsc(), V["x3_0"][None, :], V["x2_0"][None, :]]
    erhs = [m_tgt, np.ones(k), np.array([float(x3v)]), np.array([float(x2v)])]
    if x2_3v is not None:
        erows.append(V["x2_3"][None, :])
        erhs.append(np.array([float(x2_3v)]))
    Ae = vstack(erows).tocsc()
    be = np.concatenate(erhs)
    t0 = time.perf_counter()
    rlp = linprog(np.zeros(n), A_ub=Ms, b_ub=ubs, A_eq=Ae, b_eq=be, bounds=[(0.0, float(u)) for u in ub_v], method="highs")
    if rlp.status == 2:
        return (lbl, oi, 2, round(time.perf_counter() - t0, 4), "LP")
    res = milp(np.zeros(n), integrality=np.ones(n, int), bounds=Bounds(0, ub_v),
               constraints=[LinearConstraint(Ms, -np.inf, ubs), LinearConstraint(Ae, be, be)],
               options={"time_limit": tl})
    return (lbl, oi, int(res.status), round(time.perf_counter() - t0, 4), "MILP")


def main() -> int:
    with open(OUT_DIR / "c5_11m1_9.json") as f:
        d9 = json.load(f)
    to_159 = d9["c5_(1,5,9)"]["to_orbits"]
    to_349 = d9["c5_(3,4,9)"]["to_orbits"]

    t0 = time.perf_counter()
    _, orbs9 = enumerate_ik_orbits(9)
    _, orbs8 = enumerate_ik_orbits(8)
    print(f"Loaded I_9 ({len(orbs9)}) and I_8 ({len(orbs8)}) orbits in {time.perf_counter()-t0:.2f}s", flush=True)
    orb_map = {9: orbs9, 8: orbs8}

    summary: dict[str, Any] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=6, initializer=_init_worker, initargs=(orb_map,)) as pool:
        # 1. Finish the 21 TO orbits of (1,5,9) and 21 TO orbits of (3,4,9) with x2_3 split (tau: x2_3 >= 5 for k=9!)
        for lbl, x3v, x2v, olist in [("c5_(1,5,9)_to", 1, 5, to_159), ("c5_(3,4,9)_to", 3, 4, to_349)]:
            tc = time.perf_counter()
            jobs = [(lbl, x3v, x2v, 9, oi, 120.0, None) for oi in olist]
            # Split into x2_3 == 5, 6, 7, 8, 9 (tau gives x2_3 >= 5!)
            jobs = [(lbl, x3v, x2v, 9, oi, 60.0, x23) for oi in olist for x23 in (5, 6, 7, 8, 9)]
            recs = list(pool.map(solve_orb, jobs))
            n_lp = sum(1 for r in recs if r[2] == 2 and r[4] == "LP")
            n_milp = sum(1 for r in recs if r[2] == 2 and r[4] == "MILP")
            n_feas = sum(1 for r in recs if r[2] == 0)
            n_to = len(recs) - n_lp - n_milp - n_feas
            print(f"  {lbl:14s} ({len(olist)} orbs x5) | LP-inf={n_lp:3d} MILP-inf={n_milp:3d} FEAS={n_feas} TO={n_to:3d} | dt={time.perf_counter()-tc:.2f}s", flush=True)
            summary[lbl] = {
                "n_subjobs": len(recs), "lp_inf": n_lp, "milp_inf": n_milp,
                "feas": n_feas, "timeout": n_to, "elapsed_sec": round(time.perf_counter() - tc, 2),
                "to_cases": [(r[1], r[2]) for r in recs if r[2] not in (0, 2)],
            }

        # 2. Run all 924 I_8 orbits of c5_(1,6,8)
        tc = time.perf_counter()
        jobs = [("c5_(1,6,8)", 1, 6, 8, oi, 30.0, None) for oi in range(len(orbs8))]
        recs = list(pool.map(solve_orb, jobs))
        n_lp = sum(1 for r in recs if r[2] == 2 and r[4] == "LP")
        n_milp = sum(1 for r in recs if r[2] == 2 and r[4] == "MILP")
        n_feas = sum(1 for r in recs if r[2] == 0)
        n_to = len(recs) - n_lp - n_milp - n_feas
        print(f"  {'c5_(1,6,8)':14s} (924 orbs)   | LP-inf={n_lp:3d} MILP-inf={n_milp:3d} FEAS={n_feas} TO={n_to:3d} | dt={time.perf_counter()-tc:.2f}s", flush=True)
        summary["c5_(1,6,8)"] = {
            "n_orbits": len(orbs8), "lp_inf": n_lp, "milp_inf": n_milp,
            "feas": n_feas, "timeout": n_to, "elapsed_sec": round(time.perf_counter() - tc, 2),
            "to_orbits": [r[1] for r in recs if r[2] not in (0, 2)],
        }

    with open(OUT_DIR / "c5_11m1_close.json", "w") as f:
        json.dump(summary, f, indent=2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
