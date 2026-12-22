#!/usr/bin/env python3
"""Parallel HiGHS exact runner for cb7 (1,1,-1) sub-tuples."""
from __future__ import annotations

import concurrent.futures
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

CHUNK6_DIR = Path(__file__).resolve().parents[2] / "chunk6" / "beta_f1c_k4_exact"
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent

_G: dict[str, Any] = {}


def _init_worker() -> None:
    q = s6.build_z2_quotient("cb7", (1, 1, -1), False, add_fiber_cuts=True)
    n, orbs = q["n_orbits"], q["orbs"]

    def ind(fn: Any) -> np.ndarray:
        v = np.zeros(n)
        for i, o in enumerate(orbs):
            for (_, _, c, w) in o:
                if fn(c, w):
                    v[i] += 1.0
        return v

    V = {
        "x2_0": ind(lambda c, w: w == 2 and c == 0),
        "A024": ind(lambda c, w: w in (0, 2, 4) and c in (1, 2)),
        "x5_0": ind(lambda c, w: w == 5 and c == 0),
        "x5_34": ind(lambda c, w: w == 5 and c in (3, 4)),
        "A135": ind(lambda c, w: w in (1, 3, 5) and c in (1, 2)),
        "A136": ind(lambda c, w: w in (1, 3, 6) and c in (1, 2)),
        "a2": ind(lambda c, w: w == 2 and c in (1, 2)),
        "a5": ind(lambda c, w: w == 5 and c in (1, 2)),
        "a6": ind(lambda c, w: w == 6 and c in (1, 2)),
        "a0": ind(lambda c, w: w == 0 and c in (1, 2)),
        "a4": ind(lambda c, w: w == 4 and c in (1, 2)),
        "x5_3": ind(lambda c, w: w == 5 and c == 3),
    }
    _G["q"] = q
    _G["V"] = V


def solve_job(args: tuple[str, list[int], dict[str, int], str, int, float]) -> dict[str, Any]:
    label, m, extra_eq, pin_type, oi, tl = args
    q = _G["q"]
    V = _G["V"]
    n, M, ub, mw, orbs, pt_to_orb = (
        q["n_orbits"], q["M"], q["ub"], q["mw"], q["orbs"], q["pt_to_orb"]
    )
    eq_m = mw[[0, 1, 2, 5], :]
    ev = np.array([float(m[w]) for w in [0, 1, 2, 5]])
    i10 = s6.I10_ORBITS_CANON[oi]

    if pin_type == "x5_34":
        ws, cs = (5,), (3, 4)
    elif pin_type == "A135":
        ws, cs = (1, 3, 5), (1, 2)
    elif pin_type == "A024":
        ws, cs = (0, 2, 4), (1, 2)
    else:
        raise ValueError(pin_type)

    ub_v = np.ones(n)
    allowed: set[int] = set()
    pair_rows = lil_matrix((10, n), dtype=float)
    for pi, ab in enumerate(i10):
        a, b = divmod(ab, 7)
        for w in ws:
            for c in cs:
                oid = pt_to_orb.get((a, b, c, w))
                if oid is not None:
                    pair_rows[pi, oid] += 1.0
                    allowed.add(oid)
    for i, o in enumerate(orbs):
        if any(p[3] in ws and p[2] in cs for p in o) and i not in allowed:
            ub_v[i] = 0.0

    cons = [
        LinearConstraint(M, -np.inf, ub),
        LinearConstraint(eq_m, ev, ev),
        LinearConstraint(pair_rows.tocsc(), np.ones(10), np.ones(10)),
    ]
    for k, val in extra_eq.items():
        cons.append(LinearConstraint(V[k][None, :], [float(val)], [float(val)]))
    # Safe tau-symmetry break ONLY when extra_eq is tau-invariant!
    if (
        pin_type == "x5_34"
        and extra_eq.get("A135", -1) == extra_eq.get("A136", -2)
        and extra_eq.get("a5", -1) == extra_eq.get("a6", -2)
    ):
        cons.append(LinearConstraint(V["x5_3"][None, :], [5.0], [10.0]))
    if pin_type == "A024":
        cons.append(LinearConstraint((V["a0"] - V["a4"])[None, :], [0.0], [10.0]))

    t0 = time.perf_counter()
    res = milp(
        np.zeros(n),
        integrality=np.ones(n, int),
        bounds=Bounds(0, ub_v),
        constraints=cons,
        options={"time_limit": tl},
    )
    dt = round(time.perf_counter() - t0, 3)
    rec: dict[str, Any] = {
        "label": label,
        "m": m,
        "extra_eq": extra_eq,
        "pin_type": pin_type,
        "i10_orbit": oi,
        "status": int(res.status),
        "elapsed_sec": dt,
        "message": str(res.message),
    }
    if int(res.status) == 0 and res.x is not None:
        verts = []
        for i, xv in enumerate(res.x):
            if xv > 0.5:
                for (a, b, c, w) in orbs[i]:
                    verts.append(((a * 7 + b) * 7 + c) * 7 + w)
        rec["verts"] = sorted(verts)
    return rec


def main() -> int:
    which = sys.argv[1] if len(sys.argv) > 1 else "m12"
    tl = float(sys.argv[2]) if len(sys.argv) > 2 else 120.0
    jobs: list[tuple[str, list[int], dict[str, int], str, int, float]] = []

    if "1" in which:
        m1 = [7, 8, 9, 8, 7, 17, 17]
        for lbl, ex, pin in [
            ("m1_t1", {"x2_0": 3, "x5_0": 3, "x5_34": 10, "A135": 10, "A136": 10, "a5": 2, "a6": 2}, "x5_34"),
            ("m1_t2", {"x2_0": 3, "x5_0": 4, "x5_34": 9,  "A135": 10, "A136": 10, "a5": 2, "a6": 2}, "A135"),
            ("m1_t3", {"x2_0": 3, "x5_0": 4, "x5_34": 10, "A135": 10, "A136": 9,  "a5": 2, "a6": 1}, "x5_34"),
        ]:
            for oi in range(3):
                jobs.append((lbl, m1, ex, pin, oi, tl))

    if "2" in which:
        m2 = [8, 7, 7, 7, 8, 18, 18]
        for lbl, ex, pin in [
            ("m2_t1", {"x2_0": 3, "x5_0": 3, "x5_34": 10, "A135": 10, "A136": 9, "a5": 3, "a6": 2}, "x5_34"),
            ("m2_t2", {"x2_0": 3, "x5_0": 4, "x5_34": 9,  "A135": 10, "A136": 9, "a5": 3, "a6": 2}, "A135"),
            ("m2_t3", {"x2_0": 3, "x5_0": 4, "x5_34": 10, "A135": 9,  "A136": 9, "a5": 2, "a6": 2}, "x5_34"),
            ("m2_t4", {"x2_0": 3, "x5_0": 4, "x5_34": 10, "A135": 10, "A136": 8, "a5": 3, "a6": 1}, "x5_34"),
        ]:
            for oi in range(3):
                jobs.append((lbl, m2, ex, pin, oi, tl))

    if "3" in which:
        m3 = [8, 8, 7, 8, 8, 17, 17]
        for lbl, ex, pin in [
            ("m3_t1", {"x2_0": 3, "x5_0": 3, "x5_34": 10, "A135": 10, "A136": 10, "a5": 2, "a6": 2}, "x5_34"),
            ("m3_t2", {"x2_0": 3, "x5_0": 4, "x5_34": 9,  "A135": 10, "A136": 10, "a5": 2, "a6": 2}, "A135"),
            ("m3_t3", {"x2_0": 3, "x5_0": 4, "x5_34": 10, "A135": 10, "A136": 9,  "a5": 2, "a6": 1}, "x5_34"),
            ("m3_t4", {"x2_0": 3, "x5_0": 5, "x5_34": 8,  "A135": 10, "A136": 10, "a5": 2, "a6": 2}, "A135"),
            ("m3_t5", {"x2_0": 3, "x5_0": 5, "x5_34": 9,  "A135": 10, "A136": 9,  "a5": 2, "a6": 1}, "A135"),
            ("m3_t6", {"x2_0": 3, "x5_0": 5, "x5_34": 10, "A135": 9,  "A136": 9,  "a5": 1, "a6": 1}, "x5_34"),
            ("m3_t7", {"x2_0": 3, "x5_0": 5, "x5_34": 10, "A135": 10, "A136": 8,  "a5": 2, "a6": 0}, "x5_34"),
            ("m3_t8", {"x2_0": 5, "x5_0": 3, "x5_34": 10, "A135": 10, "A136": 10, "a5": 2, "a6": 2}, "x5_34"),
        ]:
            for oi in range(3):
                jobs.append((lbl, m3, ex, pin, oi, tl))

    if "4" in which:
        m4 = [7, 7, 7, 7, 7, 19, 19]
        for lbl, ex, pin in [
            ("m4_t01", {"x2_0": 1, "x5_0": 3, "x5_34": 10, "A135": 10, "A136": 10, "a5": 3, "a6": 3}, "x5_34"),
            ("m4_t02", {"x2_0": 1, "x5_0": 4, "x5_34": 9,  "A135": 10, "A136": 10, "a5": 3, "a6": 3}, "A135"),
            ("m4_t03", {"x2_0": 1, "x5_0": 4, "x5_34": 10, "A135": 10, "A136": 9,  "a5": 3, "a6": 2}, "x5_34"),
            ("m4_t04", {"x2_0": 1, "x5_0": 5, "x5_34": 8,  "A135": 10, "A136": 10, "a5": 3, "a6": 3}, "A135"),
            ("m4_t05", {"x2_0": 1, "x5_0": 5, "x5_34": 9,  "A135": 10, "A136": 9,  "a5": 3, "a6": 2}, "A135"),
            ("m4_t06", {"x2_0": 1, "x5_0": 5, "x5_34": 10, "A135": 9,  "A136": 9,  "a5": 2, "a6": 2}, "x5_34"),
            ("m4_t07", {"x2_0": 1, "x5_0": 5, "x5_34": 10, "A135": 10, "A136": 8,  "a5": 3, "a6": 1}, "x5_34"),
            ("m4_t08", {"x2_0": 1, "x5_0": 6, "x5_34": 7,  "A135": 10, "A136": 10, "a5": 3, "a6": 3}, "A135"),
            ("m4_t09", {"x2_0": 1, "x5_0": 6, "x5_34": 8,  "A135": 10, "A136": 9,  "a5": 3, "a6": 2}, "A135"),
            ("m4_t10", {"x2_0": 1, "x5_0": 6, "x5_34": 9,  "A135": 9,  "A136": 9,  "a5": 2, "a6": 2}, "A024"),
            ("m4_t11", {"x2_0": 1, "x5_0": 6, "x5_34": 9,  "A135": 10, "A136": 8,  "a5": 3, "a6": 1}, "A135"),
            ("m4_t12", {"x2_0": 1, "x5_0": 6, "x5_34": 10, "A135": 9,  "A136": 8,  "a5": 2, "a6": 1}, "x5_34"),
            ("m4_t13", {"x2_0": 1, "x5_0": 6, "x5_34": 10, "A135": 10, "A136": 7,  "a5": 3, "a6": 0}, "x5_34"),
            ("m4_t14", {"x2_0": 3, "x5_0": 3, "x5_34": 10, "A135": 10, "A136": 10, "a5": 3, "a6": 3}, "x5_34"),
            ("m4_t15", {"x2_0": 3, "x5_0": 4, "x5_34": 9,  "A135": 10, "A136": 10, "a5": 3, "a6": 3}, "A135"),
            ("m4_t16", {"x2_0": 3, "x5_0": 4, "x5_34": 10, "A135": 10, "A136": 9,  "a5": 3, "a6": 2}, "x5_34"),
        ]:
            for oi in range(3):
                jobs.append((lbl, m4, ex, pin, oi, tl))

    only_x34_10 = ("only10" in sys.argv)
    if only_x34_10:
        jobs = [j for j in jobs if j[3] == "x5_34"]
    t0 = time.perf_counter()
    results = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=6, initializer=_init_worker) as pool:
        for rec in pool.map(solve_job, jobs):
            results.append(rec)
            print(
                f"  {rec['label']:7s} pin={rec['pin_type']:5s} orb={rec['i10_orbit']} | "
                f"st={rec['status']} dt={rec['elapsed_sec']:6.2f}s | {rec['message'][:52]}",
                flush=True,
            )
            if rec["status"] == 0:
                print(f"  *** FEASIBLE FOUND! *** verts len={len(rec.get('verts', []))}", flush=True)
    out = OUT_DIR / f"receipts_{which}.json"
    with open(out, "w") as f:
        json.dump(results, f, indent=2)
    n_inf = sum(1 for r in results if r["status"] == 2)
    n_feas = sum(1 for r in results if r["status"] == 0)
    print(f"DONE {which}: {len(results)} jobs | {n_inf} infeasible | {n_feas} FEASIBLE | {len(results)-n_inf-n_feas} timeout | {time.perf_counter()-t0:.2f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
