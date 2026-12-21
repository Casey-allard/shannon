#!/usr/bin/env python3
"""Phase-6 independent completion of the size-22 row-fibre orbit enumeration.

Loads all known representatives from w3 (67), w1 (44), and w5 extras (22),
deduplicates to Aut(Q)-orbits, builds exact no-good cuts for ALL 294 Aut(Q)
images (restricted to u0=1), and runs HiGHS on the nested binary encoding
u=1[m>=1], w=1[m>=2], m=u+w in {0,1,2}, sum m=22, clique rows <=4.
Every newly discovered orbit is added, its lift tested independently by the
pair-domain AC-3/MAC from phase 5, and the loop continues until MILP is
infeasible (complete) or a time/solve cap is hit (honest partial).

Outputs: outputs/enum_progress.json, outputs/phase6_enum.json
"""
import importlib.util
import itertools
import json
import sys
import time
from pathlib import Path

import highspy
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
CAM = HERE.parents[4]
P5 = CAM / "phase5" / "pod_l_lower" / "members"
# load pure helper definitions from phase5 audit (main guarded)
spec = importlib.util.spec_from_file_location(
    "p5audit", CAM / "phase5" / "pod_l_lower" / "members" / "c7-l-w4" / "scripts" / "01_phase5_audit.py")
pa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pa)

PERMS = pa.PERMS
CLQ = pa.CLQ
CLQ_M = pa.CLQ_M
P = 7


def canonical_m(m):
    best = None
    for p in PERMS:
        img = [0] * 49
        for i, x in enumerate(m):
            if x:
                img[p[i]] = x
        t = tuple(img)
        if best is None or t < best:
            best = t
    return best


def orbit_cut_rows(m):
    """Return no-good rows (row, ub) for all Aut(Q) images of m with u0=1."""
    u = [1 if x >= 1 else 0 for x in m]
    w = [1 if x >= 2 else 0 for x in m]
    seen = set()
    for p in PERMS:
        uu = [0] * 49
        ww = [0] * 49
        for i in range(49):
            if u[i]:
                uu[p[i]] = 1
            if w[i]:
                ww[p[i]] = 1
        if uu[0]:
            seen.add((tuple(uu), tuple(ww)))
    rows = []
    for uu, ww in seen:
        row = np.zeros(98, dtype=np.float64)
        ones = 0
        for i in range(49):
            if uu[i]:
                row[i] = 1.0
                ones += 1
            else:
                row[i] = -1.0
            if ww[i]:
                row[49 + i] = 1.0
                ones += 1
            else:
                row[49 + i] = -1.0
        rows.append((row, ones - 1))
    return rows


def add_cut(h, row, ub):
    h.addRow(-highspy.kHighsInf, float(ub), 98, np.arange(98, dtype=np.int32), row)


def main():
    t0 = time.time()
    # known reps
    known_m = []
    w3 = json.loads((P5 / "c7-l-w3" / "outputs" / "m22_enumerate.json").read_text())
    known_m += [o["m"] for o in w3.get("orbits", [])]
    w1 = json.loads((P5 / "c7-l-w1" / "outputs" / "size22_orbits_m012.json").read_text())
    known_m += w1.get("orbits", [])
    w5 = json.loads((P5 / "c7-l-w5" / "outputs" / "extra22_orbits.json").read_text())
    for s in w5.get("reps", []):
        known_m.append([1 if i in s else 0 for i in range(49)])
    # canonical unique orbits
    orbit_reps = {}
    for m in known_m:
        if len(m) != 49 or sum(m) != 22 or max(m) > 2:
            continue
        orbit_reps.setdefault(canonical_m(m), m)
    print("known unique orbits:", len(orbit_reps), "from", len(known_m), "reps", flush=True)
    # highspy model
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("mip_rel_gap", 0.0)
    for i in range(98):
        h.addVariable(lb=0.0, ub=1.0, obj=0.0, type=highspy.HighsVarType.kInteger)
    for C in CLQ:
        inds = C + [49 + i for i in C]
        h.addRow(-highspy.kHighsInf, 4.0, len(inds), np.array(inds, dtype=np.int32),
                 np.ones(len(inds), dtype=np.float64))
    for i in range(49):
        h.addRow(-highspy.kHighsInf, 0.0, 2, np.array([i, 49 + i], dtype=np.int32),
                 np.array([-1.0, 1.0]))
    h.addRow(22.0, 22.0, 98, np.arange(98, dtype=np.int32), np.ones(98))
    h.changeColBounds(0, 1.0, 1.0)  # u0=1
    all_orbits = dict(orbit_reps)
    lifts = {}
    ncuts = 0
    for m in orbit_reps.values():
        for row, ub in orbit_cut_rows(m):
            add_cut(h, row, ub)
            ncuts += 1
    print("base model built; initial cuts", ncuts, flush=True)

    budget = 600.0
    completed = False
    status_final = None
    batch = 0
    while time.time() - t0 < budget:
        h.setOptionValue("time_limit", 60.0)
        h.run()
        st = str(h.getModelStatus())
        status_final = st
        if "Infeasible" in st:
            completed = True
            print("MILP INFEASIBLE after orbits", len(all_orbits), "cuts", ncuts, "time", round(time.time() - t0, 1), flush=True)
            break
        vals = h.getSolution().col_value if h.getSolution().col_value is not None else None
        if vals is None or "Optimal" not in st:
            print("stopping: status", st, "no/incumbent unavailable; time", round(time.time() - t0, 1), flush=True)
            break
        u = [int(round(vals[i])) for i in range(49)]
        w = [int(round(vals[49 + i])) for i in range(49)]
        m = tuple(u[i] + w[i] for i in range(49))
        key = canonical_m(m)
        if key in all_orbits:
            print("unexpected existing orbit returned; stopping", flush=True)
            break
        clique_ok = pa.clique_feasible([i for i, x in enumerate(m) if x > 0])
        lift, nodes = pa.lift_feasible(list(m))
        n = len(all_orbits) + 1
        all_orbits[key] = list(m)
        lifts[str(n)] = {"m": list(m), "hist": {str(k): m.count(k) for k in sorted(set(m))},
                         "clique_ok": clique_ok, "lift": lift, "nodes": nodes}
        newcuts = orbit_cut_rows(m)
        for row, ub in newcuts:
            add_cut(h, row, ub)
        ncuts += len(newcuts)
        batch += 1
        print(f"orbit {n}: hist {lifts[str(n)]['hist']} clique {clique_ok} lift {lift} nodes {nodes} cuts {ncuts} time {round(time.time()-t0,1)}", flush=True)
        # progress snapshot
        (OUT / "enum_progress.json").write_text(json.dumps({
            "num_orbits": len(all_orbits), "completed": False,
            "all_lifts_false": all(x["lift"] is False for x in lifts.values()),
            "lifts": lifts,
            "known_initial_orbits": len(orbit_reps),
            "cuts": ncuts,
            "elapsed": round(time.time() - t0, 1),
        }, indent=1))
        if lift is not False:
            print("LIFT FOUND / undecided; stopping for inspection", flush=True)
            break
        if n >= 400:
            print("orbit cap 400 reached; stopping", flush=True)
            break
    all_lifts_false = all(x["lift"] is False for x in lifts.values())
    res = {
        "initial_known_orbits": len(orbit_reps),
        "total_orbits": len(all_orbits),
        "completed_infeasible": completed,
        "final_milp_status": status_final,
        "cuts": ncuts,
        "all_known_lifts_false": all_lifts_false,
        "any_lift_true": any(x["lift"] is True for x in lifts.values()),
        "new_orbits": lifts,
        "interval": ([21, 21] if completed and all_lifts_false else [21, 22]),
        "note": ("Exhaustive: all size-22 row-fibre Aut(Q)-orbits enumerated; all lifts UNSAT => alpha(Q^2)<=21, combined lower21 => alpha=21."
                 if completed and all_lifts_false else
                 "Not complete; known orbits all lift-UNSAT but enumeration did not reach infeasibility within budget."),
        "elapsed_s": round(time.time() - t0, 1),
    }
    (OUT / "phase6_enum.json").write_text(json.dumps(res, indent=2) + "\n")
    print("FINAL", {k: res[k] for k in ["initial_known_orbits", "total_orbits", "completed_infeasible",
                                        "final_milp_status", "cuts", "all_known_lifts_false", "any_lift_true", "interval", "elapsed_s"]}, flush=True)


if __name__ == "__main__":
    main()
