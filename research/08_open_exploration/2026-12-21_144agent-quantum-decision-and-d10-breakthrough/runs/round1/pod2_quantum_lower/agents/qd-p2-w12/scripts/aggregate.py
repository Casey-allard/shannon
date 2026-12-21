#!/usr/bin/env python3
"""Aggregate all run records into summaries and pick best candidates."""
import json, shutil, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
sys.path.insert(0, str(HERE))
import d11lib as d11
OUT = AGENT / "outputs"
REC = OUT / "logs/records"
ARR = OUT / "arrays"
recs = []
for p in sorted(REC.glob("*.json")):
    with open(p) as f:
        recs.append(json.load(f))
# group best by (K, obj) and overall
def best_key(r, key):
    return r[key]
summary = {"n_runs": len(recs), "runs": recs}
by = {}
for r in recs:
    k = (r["K"], r["obj"])
    if k not in by or r["residual_metric"] < by[k]["residual_metric"]:
        by[k] = r
summary["best_by_K_obj_residual"] = {"%s" % (k,): v for k, v in by.items()}
bestres = min(recs, key=lambda r: r["residual_metric"]) if recs else None
bestfo = min(recs, key=lambda r: r["Fo"]) if recs else None
summary["best_overall_residual"] = bestres
summary["best_overall_Fo"] = bestfo
# per (K,obj,init)
by3 = {}
for r in recs:
    k = (r["K"], r["obj"], r["init"])
    if k not in by3 or r["residual_metric"] < by3[k]["residual_metric"]:
        by3[k] = r
summary["best_by_K_obj_init"] = {"%s" % (k,): v for k, v in by3.items()}
with open(OUT / "summaries/search_summary.json", "w") as f:
    json.dump(summary, f, indent=1)
# copy best arrays to clear names
for label, r in [("best_residual", bestres), ("best_Fo", bestfo)]:
    if r is not None:
        shutil.copyfile(AGENT / r["npz"], ARR / (label + ".npz"))
        with open(ARR / (label + ".json"), "w") as f:
            json.dump(r, f, indent=1)
print("n_runs", len(recs))
if bestres:
    print("BEST RESIDUAL", bestres["tag"], "K", bestres["K"], "obj", bestres["obj"],
          "init", bestres["init"], "res", bestres["residual_metric"],
          "Fo", bestres["Fo"], "F2", bestres["F2"])
if bestfo:
    print("BEST Fo", bestfo["tag"], "K", bestfo["K"], "obj", bestfo["obj"],
          "init", bestfo["init"], "Fo", bestfo["Fo"],
          "res", bestfo["residual_metric"])
print("by K,obj:")
for k in sorted(by):
    r = by[k]
    print(" K=%2d obj=%-2s best tag=%-28s res=%.4e Fo=%.4e mineig=%.2e" % (
        k[0], k[1], r["tag"], r["residual_metric"], r["Fo"], r["min_eig_beta"]))
