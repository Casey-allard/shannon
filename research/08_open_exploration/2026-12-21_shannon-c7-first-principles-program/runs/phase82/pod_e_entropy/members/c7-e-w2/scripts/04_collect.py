#!/usr/bin/env python3
"""04_collect.py -- aggregate outputs/states/*.json + queue/*.jsonl into
outputs/final_summary.json, outputs/best_overall.json, outputs/top_candidates.json."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import search_common as C

def main():
    states = {}
    objs = []
    for p in sorted((OUT / "states").glob("state_*.json")):
        st = C.load_json(p)
        if not isinstance(st, dict):
            continue
        role = st.get("role", p.stem)
        states[role] = {
            "role": role, "kind": st.get("kind"), "seed": st.get("seed"),
            "started": st.get("started"), "updated": st.get("updated"),
            "deadline_epoch": st.get("deadline_epoch"), "complete": st.get("complete"),
            "counts": st.get("counts", {}), "restarts": st.get("restarts"),
            "error": st.get("error"),
            "best_R_phi_cpp": (st.get("best") or {}).get("R_phi_cpp"),
            "best_R_phi_stats": (st.get("best") or {}).get("R_phi"),
            "best_D": (st.get("best") or {}).get("D"),
            "best_K": (st.get("best") or {}).get("K"),
            "best_record": st.get("best"),
            "top": st.get("top", []),
            "baseline_rphi_cpp": st.get("baseline_rphi_cpp"),
            "args": st.get("args"),
        }
        if st.get("best"):
            objs.append(st["best"])
        for r in (st.get("top") or []):
            if isinstance(r, dict) and "K" in r:
                objs.append(r)
    for p in sorted((OUT / "queue").glob("*.jsonl")):
        try:
            for line in open(p):
                try:
                    r = json.loads(line)
                except Exception:
                    continue
                if isinstance(r, dict) and "K" in r:
                    r["_queue_file"] = p.name
                    objs.append(r)
        except Exception:
            pass
    # unique by K bytes, keep lowest R_phi_cpp
    uniq = {}
    for r in objs:
        try:
            K = np.array(r["K"], dtype=np.int64)
            if K.shape != (8, 24):
                continue
        except Exception:
            continue
        kk = C.key_of(K)
        v = float(r.get("R_phi_cpp", r.get("R_phi", 1e9)))
        if kk not in uniq or v < float(uniq[kk].get("R_phi_cpp", 1e9)):
            rr = dict(r); rr["K_hash"] = kk
            uniq[kk] = rr
    items = sorted(uniq.values(), key=lambda r: float(r.get("R_phi_cpp", r.get("R_phi", 1e9))))
    baseline_cpp = 1.0993884731211852
    better = [r for r in items if float(r.get("R_phi_cpp", 1e9)) < baseline_cpp - 1e-9]
    summary = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
               "member": "c7-pod-e/p82-w2",
               "baseline_exact_decimal": "1.0993884731217695325182000848493705487926461805725935132554908343673679353519896519476326619983465607",
               "baseline_float_stats": 1.0993884731217403,
               "baseline_R_phi_cpp": baseline_cpp,
               "n_states": len(states), "n_distinct_candidates": len(items),
               "n_candidates_below_baseline_cpp_1e-9": len(better),
               "best_candidate": items[0] if items else None,
               "states": states,
               "genuine_new_record": bool(better),
               "caveat": "float C++ R_phi noise ~1e-13; new record requires exact Decimal < baseline exact"}
    with open(OUT / "final_summary.json", "w") as f:
        json.dump(summary, f, indent=1)
    with open(OUT / "top_candidates.json", "w") as f:
        json.dump({"generated": summary["generated"], "top": items[:20]}, f, indent=1)
    with open(OUT / "best_overall.json", "w") as f:
        json.dump({"generated": summary["generated"], "best": items[0] if items else None,
                   "is_genuine_new_record": bool(better)}, f, indent=1)
    print("states", len(states), "distinct", len(items), "below_baseline", len(better))
    for r, s in states.items():
        print(f"  {r}: kind={s['kind']} seed={s['seed']} complete={s['complete']} "
              f"best_cpp={s['best_R_phi_cpp']} D={s['best_D']} counts={s['counts']}")
    if items:
        b = items[0]
        print("overall best rphi_cpp", b.get("R_phi_cpp"), "stats", b.get("R_phi"), "D", b.get("D"))
    return 0

if __name__ == "__main__":
    sys.exit(main())
