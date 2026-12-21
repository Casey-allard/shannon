#!/usr/bin/env python3
"""Bounded variance-minimization and void-seeking relocation coordinate descent.

Move set: relocate one point y in I to a site x not in I that conflicts with
exactly one point of I (namely y).  Such moves preserve size M and independence.
Objectives:
  * var  : minimize Var(Phi_I)  (equivalently sum_x (Phi_I(x)-mu)^2, mu=M/theta^d)
  * void : maximize #{x : Phi_I(x) < 0.7}
After descent we report field statistics, direct-insertable sites (Phi=0) and
re-run the augmenting-set probe.  Bounded (max accepted moves + time budget).
Writes variance_search_output.json.
"""
import json
import time
from pathlib import Path

import numpy as np

import lovasz_field as lf
from search_engine import Engine, find_augmenting

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEEDS = CAMP / "seeds"


def descent(engine, objective, max_accept=80, time_budget=40.0):
    t0 = time.time()
    history = []
    for it in range(max_accept):
        if time.time() - t0 > time_budget:
            break
        xs, pids = engine.exclusive_sites()
        if len(xs) == 0:
            break
        # precompute boxes for the points that have alternatives
        ys_needed = sorted(set(int(p) for p in pids))
        box_y = {y: engine.box_flat(engine.points[y]) for y in ys_needed}
        best = None
        for x, y in zip(xs, pids):
            y = int(y)
            if objective == "var":
                dvar, _ = engine.delta_var_move(y, int(x), box_y=box_y[y])
                score = dvar
            elif objective == "void":
                d = engine.void_delta_move(y, int(x), threshold=0.7, box_y=box_y[y], mode="count_lt")
                score = -float(d)
            else:
                raise ValueError(objective)
            if best is None or score < best[0]:
                best = (score, y, int(x))
        if best is None or best[0] >= -1e-15:
            break
        score, y, x = best
        xc = lf_coords_from_flat(x, engine.d)
        engine.apply_changes([y], [xc])
        history.append({"step": it + 1, "point_removed": y, "site_added_flat": x,
                        "objective_score": float(score),
                        "var_after": engine.var})
    return history, time.time() - t0


def lf_coords_from_flat(flat, d):
    out = []
    x = int(flat)
    for _ in range(d):
        out.append(x % 7)
        x //= 7
    return list(reversed(out))


def summarize(engine, d):
    phi = engine.phi
    return {
        "M": int(engine.M),
        "var_phi": float(np.sum((phi - engine.mu) ** 2) / engine.N),
        "mean_phi": float(phi.mean()),
        "min_phi": float(phi.min()),
        "max_phi": float(phi.max()),
        "phi_below_0p7_float": int(np.sum(phi < 0.7)),
        "bare_zero_sites": int(np.sum(engine.bare == 0)),
        "exclusive_alt_sites": int(len(engine.exclusive_sites()[0])),
    }


def main():
    out = {}
    for d, M in [(5, 367), (6, 1118)]:
        seed_pts = lf.load_points(SEEDS / f"d{d}_M{M}.txt")
        out[f"d{d}_M{M}"] = {}
        for objective in ["var", "void"]:
            t0 = time.time()
            eng = Engine(seed_pts, d)
            before = summarize(eng, d)
            hist, secs = descent(eng, objective, max_accept=80, time_budget=35.0)
            after = summarize(eng, d)
            # consistency of incrementally maintained field with direct evaluation
            phi_direct, _ = lf.direct_field(eng.points, d)
            cons = float(np.max(np.abs(phi_direct - eng.phi)))
            eng2 = Engine(eng.points, d)
            xs, _ = eng2.exclusive_sites()
            found, astats = find_augmenting(eng2, max_r=2)
            rec = {
                "objective": objective,
                "accepted_moves": len(hist),
                "before": before,
                "after": after,
                "incremental_vs_direct_field_max_abs_diff": cons,
                "final_points_independent_exact": bool(lf.is_independent_exact(eng.points, d)),
                "final_exclusive_alt_sites": int(len(xs)),
                "final_augmenting_found": len(found),
                "final_augmenting_stats": astats,
                "trajectory": hist[:200],
                "seconds": round(time.time() - t0, 2),
            }
            # save final configuration (exploratory same-M configuration, not a record)
            with open(HERE / f"config_d{d}_M{M}_{objective}.json", "w") as f:
                json.dump({"note": "exploratory same-size relocation result; NOT a record witness",
                           "d": d, "M": int(eng.M), "points": eng.points.tolist()}, f)
            out[f"d{d}_M{M}"][objective] = rec
            print(f"d={d} M={M} obj={objective}: moves={len(hist)} "
                  f"var {before['var_phi']:.6g}->{after['var_phi']:.6g} "
                  f"min {before['min_phi']:.4g}->{after['min_phi']:.4g} "
                  f"<0.7 {before['phi_below_0p7_float']}->{after['phi_below_0p7_float']} "
                  f"phi0={after['bare_zero_sites']} excl={after['exclusive_alt_sites']} "
                  f"aug_found={len(found)} cons={cons:.1e} t={rec['seconds']}s")
    with open(HERE / "variance_search_output.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
