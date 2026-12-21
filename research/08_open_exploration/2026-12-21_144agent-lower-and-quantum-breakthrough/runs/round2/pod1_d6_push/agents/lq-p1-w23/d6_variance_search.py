#!/usr/bin/env python3
"""Variance-minimization / void-seeking relocation descent from the d6 M1120 START.

Moves: relocate y in I to an exclusive site x not in I (bare(x)=1, unique conflict
y); preserves M=1120 and independence.  Objectives: var (min Var(Phi_I)) and void
(maximize #{Phi_I<0.7}).  After descent: check direct insertables (Phi=0), r<=2
augmenting sets, and exact-verify the same-size configuration.  Saves exploratory
same-size configs (NOT record witnesses); bounded time.
"""
import json
import time
from pathlib import Path

import numpy as np

import lovasz_field as lf
from search_engine import Engine, find_augmenting

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
R2 = CAMP / "runs" / "round2" / "pod1_d6_push"
D = 6


def coords_from_flat(flat, d=6):
    out = []
    x = int(flat)
    for _ in range(d):
        out.append(x % 7)
        x //= 7
    return list(reversed(out))


def summarize(eng):
    phi = eng.phi
    return {
        "M": int(eng.M),
        "var_phi": float(np.sum((phi - eng.mu) ** 2) / eng.N),
        "mean_phi": float(phi.mean()),
        "min_phi": float(phi.min()),
        "max_phi": float(phi.max()),
        "phi_below_0p7_float": int(np.sum(phi < 0.7)),
        "phi_below_0p5_float": int(np.sum(phi < 0.5)),
        "bare_zero_sites": int(np.sum(eng.bare == 0)),
        "exclusive_alt_sites": int(len(eng.exclusive_sites()[0])),
    }


def descent(engine, objective, max_accept=50, time_budget=25.0):
    t0 = time.time()
    history = []
    for it in range(max_accept):
        if time.time() - t0 > time_budget:
            break
        xs, pids = engine.exclusive_sites()
        if len(xs) == 0:
            break
        ys_needed = sorted(set(int(p) for p in pids))
        box_y = {y: engine.box_flat(engine.points[y]) for y in ys_needed}
        best = None
        for x, y in zip(xs, pids):
            y = int(y)
            if objective == "var":
                dvar, _ = engine.delta_var_move(y, int(x), box_y=box_y[y])
                score = dvar
            else:
                dlt = engine.void_delta_move(y, int(x), threshold=0.7, box_y=box_y[y], mode="count_lt")
                score = -float(dlt)
            if best is None or score < best[0]:
                best = (score, y, int(x))
        if best is None or best[0] >= -1e-15:
            break
        score, y, x = best
        engine.apply_changes([y], [coords_from_flat(x)])
        history.append({"step": it + 1, "removed_point_index": y,
                        "added_site_flat": x, "objective_score": float(score),
                        "var_after": engine.var})
    return history, time.time() - t0


def main():
    with open(R2 / "START_d6_M1120.json") as f:
        start = json.load(f)
    seed_pts = np.asarray(start["points"], dtype=np.int64)
    out = {}
    for objective in ["var", "void"]:
        eng = Engine(seed_pts, D)
        before = summarize(eng)
        hist, secs = descent(eng, objective, max_accept=50, time_budget=25.0)
        after = summarize(eng)
        phi_direct, _ = lf.direct_field(eng.points, D)
        cons = float(np.max(np.abs(phi_direct - eng.phi)))
        eng2 = Engine(eng.points, D)
        found, astats = find_augmenting(eng2, max_r=2)
        indep = lf.is_independent_exact(eng.points.tolist(), D)
        rec = {"objective": objective, "accepted_moves": len(hist),
               "before": before, "after": after,
               "incremental_vs_direct_field_max_abs_diff": cons,
               "final_independent_exact": bool(indep),
               "final_augmenting_found": len(found),
               "final_augmenting_stats": astats,
               "trajectory": hist, "seconds": round(secs, 2)}
        out[objective] = rec
        with open(HERE / f"config_d6_M1120_{objective}.json", "w") as f:
            json.dump({"note": "Round-2 exploratory same-size M=1120 relocation config; NOT a record witness",
                       "d": 6, "M": int(eng.M), "points": eng.points.tolist()}, f)
        print(f"obj={objective}: moves={len(hist)} var {before['var_phi']:.6g}->{after['var_phi']:.6g} "
              f"min {before['min_phi']:.5g}->{after['min_phi']:.5g} "
              f"<0.7 {before['phi_below_0p7_float']}->{after['phi_below_0p7_float']} "
              f"phi0={after['bare_zero_sites']} excl={after['exclusive_alt_sites']} "
              f"indep={indep} aug_found={len(found)} cons={cons:.1e} t={secs:.1f}s", flush=True)
    with open(HERE / "d6_variance_search_output.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
