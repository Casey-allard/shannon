#!/usr/bin/env python3
"""Build submission.json for lq-p3-w16 from witness files/results.json."""
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = "lq-p3-w16"
POD = "pod3_blowup"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


results = json.loads((HERE / "results.json").read_text()) if (HERE / "results.json").exists() else None

witnesses = []
for p in sorted(HERE.glob(f"{AGENT}-*.json")):
    obj = json.loads(p.read_text())
    kind = obj.get("kind")
    if kind not in ("discrete_z7", "continuous_torus"):
        continue
    d = obj["d"]
    M = obj["claimed_M"]
    beats = (M * (10 ** (16 * d))) > (32588407547461085 ** d)
    witnesses.append({
        "path": p.name,
        "witness_id": obj.get("witness_id"),
        "sha256": sha(p),
        "d": d,
        "M": M,
        "kind": kind,
        "beats_baseline": bool(beats),
        "representation": "materialized",
    })

files = ["README.md", "torus_engine.py", "search_dissociated.py",
         "denominator4_search.py", "denominator4_d5_output.txt",
         "make_submission.py", "engine_run.log", "results.json"] + [w["path"] for w in witnesses]
outputs = ["results.json", "engine_run.log"]
if (HERE / "search_dissociated_results.json").exists():
    files.append("search_dissociated_results.json")
    outputs.append("search_dissociated_results.json")

sub = {
    "agent": AGENT,
    "pod": POD,
    "tree": "tree-cf3b9aaf4be9b9c1",
    "tasks": "lq-pod3",
    "shared_task": "task-24",
    "claim": ("Built an exact rational continuous-torus lattice/box-packing engine on (R/(7/2)Z)^d: "
              "HNF lattices L' containing 7Z^d with box-avoidance give codes C=ker(H)<=F_7^d of sizes "
              "49(d4),343(d5),343(d6),2401(d7),2401(d8),16807(d9),117649(d10); exact rational torus "
              "witnesses v/2 and discrete Z_7 lifts were verified, plus three exact torus isometry "
              "variants per seed for d=4..8. None beats the certified baseline; best exact M per d are "
              "108,367,1118,3686,12143,16807,117649."),
    "status": "computer-assisted (exact arithmetic)",
    "scripts": ["torus_engine.py", "search_dissociated.py", "make_submission.py"],
    "outputs": outputs,
    "files": files,
    "falsifier": ("Run torus_engine.py or the campaign verifier on any lq-p3-w16-*.json: each discrete witness "
                  "must show 0 conflicts by big-integer bitset and direct cyclic Chebyshev checks (algebraic "
                  "certificate: all 2^d column subset sums distinct and all nonzero codewords avoid {0,+-1}^d); "
                  "each continuous_torus witness must show exact cyclic L_inf >= 1 by Fraction/integer-LCM "
                  "distance check. A single conflicting pair refutes that witness."),
    "closed_bucket_check": {
        "closest_buckets": [1, 16],
        "why_not_closed": ("This is a constructive lower-bound/packing engine, not an upper bound; it does not "
                           "revive any closed bucket. It uses only exact rational torus points and finite "
                           "Z_7 codes and states honestly that no baseline improvement was found. The "
                           "denominator-4 d=5 candidate is an exact exhaustive kill (no 392 packing).")
    },
    "witnesses": witnesses,
    "kill_records": [
        {
            "id": "lq-p3-w16-kill-denominator4-d5-392",
            "claim": "No denominator-4 (m=2) lattice packing of 392=7^2*2^3 points exists in d=5.",
            "method": "exhaustive over all 140,050 2-dim subspaces A_7<=F_7^5 avoiding {0,+-2}^5 and all 155 3-dim subspaces A_2<=F_2^5: no disjoint pair",
            "script": "denominator4_search.py",
            "output": "denominator4_d5_output.txt",
            "status": "killed"
        },
        {
            "id": "lq-p3-w16-no-baseline-beat",
            "claim": "No denominator-2 HNF lattice code d=4..10 beats the certified baseline or exceeds the seed records.",
            "evidence": "results.json best_exact_per_d; M=7^k values 49,343,343,2401,2401,16807,117649 vs thresholds 113,368,1198,3904,12721,41455,135093",
            "status": "killed"
        }
    ],
}
if results is not None:
    sub["best_exact_per_d"] = results.get("best_exact_per_d")
    sub["summary"] = results.get("summary")
(HERE / "submission.json").write_text(json.dumps(sub, indent=1))
print("wrote submission.json with", len(witnesses), "witnesses")
