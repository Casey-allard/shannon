#!/usr/bin/env python3
"""Phase-7 continuation of the size-22 row-fibre orbit enumeration from the
lead's canonical union of 90 distinct orbits.

Incremental HiGHS MILP over nested binary (u,w):
  u=1[m>=1], w=1[m>=2], w<=u, m=u+w in {0,1,2}, sum22, u0=1;
  1379 clique rows sum_{x in C} m_x<=4;
  exact-assignment no-good cuts over all 294 Aut(Q) images with u0=1.
Strategy: random objectives to find new feasible orbits quickly; after each
new orbit add its full orbit cuts and independently lift-test with pair-domain
AC-3/MAC; periodically/lastly zero-objective feasibility with long limit to
certify infeasibility (completion).
Outputs outputs/phase7_enum_progress.json and outputs/phase7_enum_final.json.
"""
import importlib.util
import itertools
import json
import random
import sys
import time
from pathlib import Path

import highspy
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

# sibling paths: HERE=.../runs/phase7/pod_l_lower/members/c7-l-w4/scripts
RUNS = HERE.parents[4]
CAM = RUNS.parent
P5 = RUNS / "phase5" / "pod_l_lower" / "members"
LEAD_KNOWN = RUNS / "phase7" / "pod_l_lower" / "members" / "c7-pod-l" / "outputs" / "known_union_all.json"
spec = importlib.util.spec_from_file_location("p5audit", RUNS / "phase5" / "pod_l_lower" / "members" / "c7-l-w4" / "scripts" / "01_phase5_audit.py")
pa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pa)
PERMS = pa.PERMS
CLQ = pa.CLQ
RNG = random.Random(20261222)


def canon(m):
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


def orbit_cuts(m):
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


def main():
    t0 = time.time()
    # load seed 90 and any previously saved new orbits
    known = {}
    lead = json.loads(LEAD_KNOWN.read_text())
    initial_reps = lead["reps"] if isinstance(lead, dict) else lead
    for m in initial_reps:
        known[canon(tuple(m))] = list(m)
    initial_known = len(known)
    new_orbits = []
    progress_path = OUT / "phase7_enum_progress.json"
    if progress_path.exists():
        try:
            pr = json.loads(progress_path.read_text())
            for x in pr.get("new_orbits", []):
                m = x["m"]
                known.setdefault(canon(tuple(m)), list(m))
                new_orbits.append(x)
        except Exception:
            pass
    print("seed known", initial_known, "resumed total known", len(known), flush=True)
    # build model
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("threads", 8)
    h.setOptionValue("log_file", str(OUT / "highs.log"))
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
    h.changeColBounds(0, 1.0, 1.0)
    ncuts = 0
    # only add cuts for new orbits not already in seed? seed reps already have no cuts in this fresh model
    for m in known.values():
        for row, ub in orbit_cuts(m):
            h.addRow(-highspy.kHighsInf, float(ub), 98, np.arange(98, dtype=np.int32), row)
            ncuts += 1
    print("model built rows", h.getNumRow(), "cuts", ncuts, "time", round(time.time() - t0, 1), flush=True)

    def save(completed, status):
        payload = {
            "initial_known": initial_known,
            "total_known": len(known),
            "new_orbits": new_orbits,
            "cuts": ncuts,
            "completed": completed,
            "last_milp_status": status,
            "elapsed_s": round(time.time() - t0, 1),
            "interval": [21, 21] if completed and not any(x.get("lift", [None])[0] is True for x in new_orbits) else [21, 22],
            "all_new_lifts_unsat": all(x.get("lift", [None])[0] is False for x in new_orbits),
        }
        progress_path.write_text(json.dumps(payload, indent=1) + "\n")

    completed = False
    last_status = None
    iterations = 0
    latest_new = None
    while True:
        iterations += 1
        elapsed = time.time() - t0
        # Alternate random objective discovery and zero-objective feasibility attempts
        # Zero objective is a pure feasibility problem and has been the most
        # reliable discovery mode; periodically try a random objective.
        use_random = False  # pure feasibility for hardest infeasibility proof
        if use_random:
            cost = np.array([RNG.choice([-3, -1, 0, 1, 3]) for _ in range(98)], dtype=np.float64)
            h.changeColsCost(98, np.arange(98, dtype=np.int32), cost)
            h.setOptionValue("time_limit", 45.0)
        else:
            h.changeColsCost(98, np.arange(98, dtype=np.int32), np.zeros(98))
            h.setOptionValue("time_limit", 600.0)
        h.run()
        st = str(h.getModelStatus())
        last_status = st
        vals = h.getSolution().col_value if h.getSolution().col_value is not None else None
        if "Infeasible" in st:
            completed = True
            print("MILP INFEASIBLE after", len(known), "orbits", "cuts", ncuts,
                  "time", round(time.time() - t0, 1), flush=True)
            save(True, st)
            break
        if vals is None:
            print("iter", iterations, "status", st, "no solution; time", round(time.time() - t0, 1), flush=True)
            save(False, st)
            if elapsed > 7200:
                break
            if st.endswith("kTimeLimit") and iterations % 3 == 0:
                pass
            continue
        u = [int(round(vals[i])) for i in range(49)]
        w = [int(round(vals[49 + i])) for i in range(49)]
        m = [u[i] + w[i] for i in range(49)]
        # validate feasibility (HiGHS can leave all-zero col_value on timeout)
        ok = sum(m) == 22 and max(m) <= 2 and all(sum(m[x] for x in C) <= 4 for C in CLQ) and u[0] == 1
        key = canon(tuple(m))
        if not ok:
            print("iter", iterations, "status", st, "no feasible incumbent yet; time", round(time.time() - t0, 1), flush=True)
            save(False, st)
            continue
        if key in known:
            print("iter", iterations, "status", st, "returned known orbit; time", round(time.time() - t0, 1), flush=True)
            save(False, st)
            # if random objective stalled returning known at optimum, next iterations try again
            if iterations % 5 == 0:
                pass
            continue
        lift = pa.lift_feasible(m)
        known[key] = m
        rec = {"m": m, "lift": lift,
               "hist": {str(k): m.count(k) for k in sorted(set(m))},
               "clique_ok": True, "time": round(time.time() - t0, 1)}
        new_orbits.append(rec)
        for row, ub in orbit_cuts(m):
            h.addRow(-highspy.kHighsInf, float(ub), 98, np.arange(98, dtype=np.int32), row)
            ncuts += 1
        print("NEW orbit", len(known), "hist", rec["hist"], "lift", lift,
              "cuts", ncuts, "status", st, "time", round(time.time() - t0, 1), flush=True)
        save(False, st)
        if lift[0] is True:
            print("LIFT SAT FOUND; stopping for 22-set extraction", flush=True)
            break
        if len(known) >= 500:
            break
    final = {
        "initial_known": initial_known,
        "final_known": len(known),
        "new_count": len(new_orbits),
        "new_orbits": new_orbits,
        "cuts": ncuts,
        "completed": completed,
        "last_milp_status": last_status,
        "elapsed_s": round(time.time() - t0, 1),
        "all_new_lifts_unsat": all(x.get("lift", [None])[0] is False for x in new_orbits),
        "interval": [21, 21] if completed else [21, 22],
        "conclusion": ("EXHAUSTIVE INFEASIBLE: all orbits enumerated, all lifts UNSAT => alpha(Q^2)=21"
                       if completed and all(x.get("lift", [None])[0] is False for x in new_orbits)
                       else ("SAT lift found" if any(x.get("lift", [None])[0] is True for x in new_orbits)
                             else "PARTIAL: enumeration not exhausted; all discovered lifts UNSAT")),
    }
    (OUT / "phase7_enum_final.json").write_text(json.dumps(final, indent=1) + "\n")
    print("FINAL", {k: final[k] for k in ["initial_known", "final_known", "new_count", "cuts",
                                           "completed", "last_milp_status", "elapsed_s", "conclusion"]}, flush=True)


if __name__ == "__main__":
    main()
