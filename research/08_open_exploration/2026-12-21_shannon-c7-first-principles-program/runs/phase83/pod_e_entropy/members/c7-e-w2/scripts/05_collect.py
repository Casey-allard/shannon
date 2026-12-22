#!/usr/bin/env python3
"""05_collect.py -- aggregate Phase83 Pod E w2 states/outputs into summary.json/best_overall.json."""
from __future__ import annotations
import glob, hashlib, json, os, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import search_common as C
import n27_lib as L

BASE_FLOAT = C.BASE_FLOAT
GEN_TOL = 1e-9


def main():
    states = []
    for p in sorted(glob.glob(str(OUT / "states" / "state_*.json"))):
        try:
            o = json.loads(Path(p).read_text())
            o["_file"] = os.path.basename(p)
            states.append(o)
        except Exception as e:
            print("skip", p, e)
    agg = {"member": "c7-pod-e/p83-w2", "phase": 83, "generated": C.now(),
           "baseline": {"R_phi_stats_float": BASE_FLOAT, "R_phi_brief_float": C.BRIEF_FLOAT,
                        "R_phi_decimal": L.BASELINE_RPHI_DEC, "D": 84931, "rank": 9,
                        "pivots": L.BASELINE_PIV, "bad": 0, "nonzero_codewords": 7 ** 9 - 1},
           "roles": {}, "totals": {}, "distinct_top_candidates": [], "near_ties": [],
           "any_genuine_improvement": False, "best_below_baseline": None}
    all_cands = {}
    tot = {}
    for st in states:
        role = st.get("role", st["_file"])
        b = st.get("best")
        r = {"seed": st.get("seed"), "kind": st.get("kind"), "args": st.get("args"),
             "complete": st.get("complete"), "error": st.get("error"),
             "started": st.get("started"), "updated": st.get("updated"),
             "counts": st.get("counts", {}), "current_rphi": st.get("current_rphi"),
             "current_D": st.get("current_D"),
             "best_rphi": None if not b else b.get("R_phi_cpp"),
             "best_D": None if not b else b.get("D"),
             "best_delta_vs_baseline_float": None if not b else b.get("R_phi_cpp") - BASE_FLOAT,
             "top": [{"R_phi_cpp": t.get("R_phi_cpp"), "D": t.get("D"), "tag": t.get("tag"),
                      "pivots": t.get("pivots"),
                      "K_sha1_16": hashlib.sha1(np.array(t["K"], dtype=np.int8).tobytes()).hexdigest()[:16]}
                     for t in st.get("top", [])],
             "n_near_below_baseline_1e9": len([x for x in st.get("near", [])
                                               if x.get("R_phi_cpp", 9) < BASE_FLOAT - GEN_TOL])}
        agg["roles"][role] = r
        for k, v in (st.get("counts") or {}).items():
            if isinstance(v, (int, float)):
                tot[k] = tot.get(k, 0) + v
        for t in st.get("top", []):
            try:
                K = np.array(t["K"], dtype=np.int64)
                if K.shape != (9, 27):
                    continue
            except Exception:
                continue
            kk = hashlib.sha1(K.astype(np.int8).tobytes()).hexdigest()[:16]
            rp = t.get("R_phi_cpp", t.get("R_phi"))
            cur = all_cands.get(kk)
            rec = {"K_sha1_16": kk, "R_phi_cpp": rp, "D": t.get("D"), "tag": t.get("tag"),
                   "role": t.get("role", role), "pivots": t.get("pivots"), "K": t["K"]}
            if cur is None or (rp is not None and rp < cur["R_phi_cpp"]):
                all_cands[kk] = rec
    agg["totals"] = tot
    cands = sorted(all_cands.values(), key=lambda x: (x["R_phi_cpp"] is None, x["R_phi_cpp"]))
    agg["n_distinct_top_candidates"] = len(cands)
    for c in cands[:20]:
        agg["distinct_top_candidates"].append({k: c[k] for k in ("K_sha1_16", "R_phi_cpp", "D", "tag", "role", "pivots")})
    below = [c for c in cands if c["R_phi_cpp"] is not None and c["R_phi_cpp"] < BASE_FLOAT - GEN_TOL]
    ties = [c for c in cands if c["R_phi_cpp"] is not None and abs(c["R_phi_cpp"] - BASE_FLOAT) <= 1e-8]
    agg["near_ties"] = [{k: c[k] for k in ("K_sha1_16", "R_phi_cpp", "D", "tag", "role")} for c in ties[:20]]
    if below:
        agg["any_genuine_improvement"] = True
        best = below[0]
        # attach full record if available in state
        agg["best_below_baseline"] = {k: best[k] for k in ("K_sha1_16", "R_phi_cpp", "D", "tag", "role")}
        C.save_json(OUT / "best_overall.json", {"best": {"K": best["K"], "R_phi_cpp": best["R_phi_cpp"],
                                                         "D": best["D"], "tag": best["tag"], "role": best["role"]},
                                                 "baseline": agg["baseline"], "note": "float-screened improvement; validate with 04_validate_candidate.py"})
    else:
        C.save_json(OUT / "best_overall.json", {"best": None, "baseline": agg["baseline"],
                                                 "note": "no candidate below baseline beyond 1e-9 float tolerance; baseline remains best"})
    C.save_json(OUT / "summary.json", agg)
    print(json.dumps({"roles_complete": {k: v["complete"] for k, v in agg["roles"].items()},
                      "n_distinct_top": len(cands), "any_genuine_improvement": agg["any_genuine_improvement"],
                      "best": None if not below else agg["best_below_baseline"],
                      "n_near_ties": len(ties), "totals": tot}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
