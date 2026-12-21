#!/usr/bin/env python3
"""Build exact cuts for all 84 currently known distinct size-22 Aut(Q)-orbits
collected across phase5/phase6 sibling outputs + our discoveries, then test
HiGHS feasibility.  If infeasible, all orbits exhausted; if optimal, reports a
new orbit representative (which would extend coverage).
Writes outputs/full_known_status.json.
"""
import importlib.util
import itertools
import json
import time
from pathlib import Path

import highspy
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
CAM = HERE.parents[4]
P5 = CAM / "phase5" / "pod_l_lower" / "members"
P6 = CAM / "phase6" / "pod_l_lower" / "members"
spec = importlib.util.spec_from_file_location("p5audit", CAM / "phase5" / "pod_l_lower" / "members" / "c7-l-w4" / "scripts" / "01_phase5_audit.py")
pa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pa)
PERMS = pa.PERMS
CLQ = pa.CLQ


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


def cuts_for(m):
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
        row = np.zeros(98)
        ones = 0
        for i in range(49):
            row[i] = 1.0 if uu[i] else -1.0
            row[49 + i] = 1.0 if ww[i] else -1.0
            ones += uu[i] + ww[i]
        rows.append((row, ones - 1))
    return rows


def main():
    t0 = time.time()
    reps = {}
    def addms(ms):
        for m in ms:
            if len(m) == 49 and sum(m) == 22 and max(m) <= 2:
                reps.setdefault(canon(m), list(m))
    w3 = json.loads((P5 / "c7-l-w3" / "outputs" / "m22_enumerate.json").read_text())
    addms([o["m"] for o in w3["orbits"]])
    addms(json.loads((P5 / "c7-l-w1" / "outputs" / "size22_orbits_m012.json").read_text())["orbits"])
    addms([[1 if i in s else 0 for i in range(49)]
           for s in json.loads((P5 / "c7-l-w5" / "outputs" / "extra22_orbits.json").read_text())["reps"]])
    addms([o["m"] for o in json.loads((P6 / "c7-pod-l" / "outputs" / "discovered.json").read_text())["orbits"]])
    addms(json.loads((P6 / "c7-l-w1" / "outputs" / "resume_state.json").read_text())["new_orbits"])
    addms([o["m"] for o in json.loads((P6 / "c7-l-w3" / "outputs" / "m22_resume_progress.json").read_text())["orbits"]])
    ep = OUT / "enum_progress.json"
    if ep.exists():
        addms([v["m"] for v in json.loads(ep.read_text())["lifts"].values()])
    fk0 = OUT / "full_known_status.json"
    if fk0.exists():
        try:
            addms([x["m"] for x in json.loads(fk0.read_text()).get("new_orbits", [])])
        except Exception:
            pass
    print("known distinct orbits", len(reps), flush=True)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("time_limit", 120.0)
    for i in range(98):
        h.addVariable(lb=0.0, ub=1.0, obj=0.0, type=highspy.HighsVarType.kInteger)
    for C in CLQ:
        inds = C + [49 + i for i in C]
        h.addRow(-highspy.kHighsInf, 4.0, len(inds), np.array(inds, dtype=np.int32), np.ones(len(inds)))
    for i in range(49):
        h.addRow(-highspy.kHighsInf, 0.0, 2, np.array([i, 49 + i], dtype=np.int32), np.array([-1.0, 1.0]))
    h.addRow(22.0, 22.0, 98, np.arange(98, dtype=np.int32), np.ones(98))
    h.changeColBounds(0, 1.0, 1.0)
    ncuts = 0
    for m in reps.values():
        for row, ub in cuts_for(m):
            h.addRow(-highspy.kHighsInf, float(ub), 98, np.arange(98, dtype=np.int32), row)
            ncuts += 1
    print("cuts", ncuts, "model built time", round(time.time() - t0, 1), flush=True)
    budget = 360.0
    new_orbits = []
    completed = False
    st = None
    while time.time() - t0 < budget:
        h.setOptionValue("time_limit", 60.0)
        h.run()
        st = str(h.getModelStatus())
        if "Infeasible" in st:
            completed = True
            break
        vals = h.getSolution().col_value if h.getSolution().col_value is not None else None
        if vals is None or "Optimal" not in st:
            break
        u = [int(round(vals[i])) for i in range(49)]
        w = [int(round(vals[49 + i])) for i in range(49)]
        new_m = [u[i] + w[i] for i in range(49)]
        key = canon(tuple(new_m))
        if key in reps:
            print("unexpected known orbit returned; stopping", flush=True)
            break
        lift = pa.lift_feasible(new_m)
        reps[key] = new_m
        new_orbits.append({"m": new_m, "lift": lift, "hist": {str(k): new_m.count(k) for k in sorted(set(new_m))},
                           "clique_ok": pa.clique_feasible([i for i, x in enumerate(new_m) if x > 0])})
        for row, ub in cuts_for(new_m):
            h.addRow(-highspy.kHighsInf, float(ub), 98, np.arange(98, dtype=np.int32), row)
            ncuts += 1
        print("new orbit", len(reps), "m", new_m, "lift", lift, "cuts", ncuts, "elapsed", round(time.time() - t0, 1), flush=True)
        (OUT / "full_known_status.json").write_text(json.dumps({
            "known_orbits": len(reps), "cuts": ncuts, "completed": False,
            "new_orbits": new_orbits, "elapsed": round(time.time() - t0, 1),
            "all_lifts_false": all(x["lift"][0] is False for x in new_orbits),
        }, indent=2) + "\n")
        if lift[0] is not False:
            print("LIFT FOUND/undecided; stopping for inspection", flush=True)
            break
        if len(reps) >= 300:
            break
    res = {"known_orbits": len(reps), "cuts": ncuts, "milp_status": st,
           "completed": completed, "new_orbits": new_orbits,
           "all_new_lifts_false": all(x["lift"][0] is False for x in new_orbits),
           "elapsed": round(time.time() - t0, 1),
           "conclusion": ("INFEASIBLE: all known orbits exhausted; if all lifts UNSAT then alpha(Q^2)=21" if completed
                          else ("partial: added %d new orbits, not exhausted, last status %s" % (len(new_orbits), st)))}
    (OUT / "full_known_status.json").write_text(json.dumps(res, indent=2) + "\n")
    print(res["conclusion"], "elapsed", res["elapsed"], flush=True)


if __name__ == "__main__":
    main()
