#!/usr/bin/env python3
"""Phase-6 audit snapshot: union/intersections of all known size-22 orbits,
validity checks, 21-set lower re-verification, and sibling claim audit.
Outputs outputs/phase6_audit.json/.txt.
"""
import importlib.util
import itertools
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
CAM = HERE.parents[4]
P5 = CAM / "phase5" / "pod_l_lower" / "members"
P6 = CAM / "phase6" / "pod_l_lower" / "members"
spec = importlib.util.spec_from_file_location("p5audit", CAM / "phase5" / "pod_l_lower" / "members" / "c7-l-w4" / "scripts" / "01_phase5_audit.py")
pa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pa)
PERMS = pa.PERMS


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


def main():
    t0 = time.time()
    cats = {}

    def add(name, ms):
        s = set()
        for m in ms:
            if len(m) == 49 and sum(m) == 22 and max(m) <= 2:
                s.add(canon(m))
        cats[name] = s

    w3p5 = json.loads((P5 / "c7-l-w3" / "outputs" / "m22_enumerate.json").read_text())
    add("w3_p5", [o["m"] for o in w3p5["orbits"]])
    w1p5 = json.loads((P5 / "c7-l-w1" / "outputs" / "size22_orbits_m012.json").read_text())
    add("w1_p5", w1p5["orbits"])
    w5extra = json.loads((P5 / "c7-l-w5" / "outputs" / "extra22_orbits.json").read_text())["reps"]
    add("w5_extra22", [[1 if i in s else 0 for i in range(49)] for s in w5extra])
    ld = json.loads((P6 / "c7-pod-l" / "outputs" / "discovered.json").read_text())
    add("lead_p6", [o["m"] for o in ld["orbits"]])
    w1r = json.loads((P6 / "c7-l-w1" / "outputs" / "resume_state.json").read_text())
    add("w1_p6_new", w1r.get("new_orbits", []))
    w3r = json.loads((P6 / "c7-l-w3" / "outputs" / "m22_resume_progress.json").read_text())
    add("w3_p6_all", [o["m"] for o in w3r.get("orbits", [])])
    ep = OUT / "enum_progress.json"
    if ep.exists():
        add("w4_p6_new", [v["m"] for v in json.loads(ep.read_text()).get("lifts", {}).values()])
    fk = OUT / "full_known_status.json"
    if fk.exists():
        f = json.loads(fk.read_text())
        add("w4_full_new", [x["m"] for x in f.get("new_orbits", [])])
    union = set()
    for s in cats.values():
        union |= s
    # incremental union stats
    base = set()
    incremental = {}
    for name in ["w3_p5", "w1_p5", "w5_extra22", "lead_p6", "w1_p6_new", "w3_p6_all", "w4_p6_new", "w4_full_new"]:
        if name in cats:
            incremental[name] = {"size": len(cats[name]), "new_vs_prior": len(cats[name] - base)}
            base |= cats[name]
    # validate every union rep
    valid = True
    hists = {}
    for k in union:
        m = list(k)
        if not (sum(m) == 22 and max(m) <= 2 and pa.clique_feasible([i for i, x in enumerate(m) if x > 0])):
            valid = False
        h = tuple(sorted((x, m.count(x)) for x in set(m)))
        hists[str(h)] = hists.get(str(h), 0) + 1
    # lower 21 re-verify
    w1p = CAM / "phase3" / "pod_l_lower" / "members" / "c7-l-w1" / "outputs" / "q2_ils_cpp.json"
    w1 = json.loads(w1p.read_text())
    Gp = [u * 49 + v for u in range(49) for v in range(49)
          if not (((pa.V[u][0]) % 7, (pa.V[u][1]) % 7) in pa.S0 and ((pa.V[v][0]) % 7, (pa.V[v][1]) % 7) in pa.S0)]
    W21 = [0] + [Gp[i] for i in w1["set_Gprime"]]
    bad21 = 0
    for i in range(len(W21)):
        for j in range(i + 1, len(W21)):
            if tuple(((pa.V[W21[j] // 49][k] - pa.V[W21[i] // 49][k]) % 7) for k in range(2)) in pa.S0 and \
               tuple(((pa.V[W21[j] % 49][k] - pa.V[W21[i] % 49][k]) % 7) for k in range(2)) in pa.S0:
                bad21 += 1
    res = {
        "source_orbit_counts": {k: len(v) for k, v in cats.items()},
        "incremental_union": incremental,
        "union_distinct_known_orbits": len(union),
        "all_union_members_valid": valid,
        "histogram_distribution_orbit_reps": hists,
        "lower_21": {"size": len(W21), "conflicts": bad21, "independent": bad21 == 0 and len(W21) == 21},
        "full_known_status_snapshot": json.loads(fk.read_text()) if fk.exists() else None,
        "sibling_claims": {
            "w3_phase5": "completed=false stop67 orbits all lifts false; partial only",
            "w3_phase6_resume": "log stopped at orbit76 by time limit; progress orbits list may include reloaded+new; no completion claim",
            "w1_phase5": "independent44 orbits; union with w3=75; not exhaustive",
            "w5_phase6_exhaustive_csp": "tested145 supplied patterns all UNSAT (not deduplicated orbits; not exhaustive orbit coverage)",
            "w2_phase6": "consolidation; alpha in[21,22]; theta bounds valid; no false bound",
            "lead_phase6": "discovered additional orbits; no completion claim unless output says so",
        },
        "bounds": {"alpha_Q2_lower": 21, "alpha_Q2_upper": 22,
                   "status": ("EXACT alpha=21 if full_known_status completed infeasible and all lifts UNSAT" if fk.exists() and json.loads(fk.read_text()).get("completed") else
                              "OPEN in {21,22}: known orbits all lift-UNSAT, enumeration not yet exhausted")},
    }
    res["elapsed_s"] = round(time.time() - t0, 2)
    (OUT / "phase6_audit.json").write_text(json.dumps(res, indent=2) + "\n")
    lines = ["PHASE 6 AUDIT SNAPSHOT", "=" * 88]
    lines.append(f"source orbit counts: {res['source_orbit_counts']}")
    lines.append(f"union distinct known orbits: {len(union)}; all valid={valid}")
    lines.append(f"lower21: {res['lower_21']}")
    lines.append(f"bounds: {res['bounds']}")
    (OUT / "phase6_audit.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
