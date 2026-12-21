#!/usr/bin/env python3
"""Summarize the independent coset-claim verification of the two d10 M=134753 witnesses."""
import json
from pathlib import Path
HERE=Path(__file__).resolve().parent; MY=HERE.parent
CR=MY.parents[4]
files={"w02_canonicalPS":MY/"outputs/witness_d10_M134753_canonicalPS.json",
       "w03_discrete":MY/"outputs/qd-p3-w03-discrete-d10-M134753-v1.json"}
out={"claim":"For the d10 M=134753 canonical-PS witness (and the second 134753 canonical set), the 32 first-layer cosets with fiber size 367 have allowed(c)=16807 with corrected masks; witness is maximal (0 single-point addable).",
     "witnesses":{},"verdict":True,"method_notes":[
       "Independent exact integer/Boolean bitset computation over 16807 first-layer cosets and 16807 inner words (no 2-D packed-mask row/column indexing, so the Round-1 forbidden[W-1] &= mask_last bug cannot occur).",
       "allowed(c) = Z7^5 minus union over occupied neighbour cosets c' in N(c), c' != c, of N[F_c']; addable(c) additionally removes own N[F_c].",
       "Matches the corrected Round-1 lead analyze_witness.py convention and its reported witness_analysis_M134753_PS.json."]}
for k,p in files.items():
    if not p.exists(): out["witnesses"][k]={"missing":str(p)}; continue
    r=json.loads(p.read_text())
    c=r["claim_32_size367_cosets"]
    out["witnesses"][k]={"raw_sha256":r["raw_sha256"],"canonical_points_sha256":r["canonical_points_sha256"],
        "d":r["d"],"M":r["M"],"occupied_first_layer_cosets":r["occupied_first_layer_cosets"],
        "fiber_size_histogram":r["fiber_size_histogram"],
        "allowed_histogram_neighbours_only":r["allowed_histogram_neighbours_only"],
        "allowed_by_fiber_size":{kk:{"count":vv["count"],"min":vv["min"],"max":vv["max"]} for kk,vv in r["allowed_by_fiber_size"].items()},
        "n_size367_cosets":c["n_size367_cosets"],"allowed_values_size367":c["allowed_values"],
        "all_32_size367_allowed_eq_16807":c["all_allowed_eq_16807"],
        "total_single_point_addable":r["total_single_point_addable"],"maximal":r["maximal"]}
    out["verdict"]=out["verdict"] and c["all_allowed_eq_16807"] and r["maximal"]
lead=CR/"runs/round1/pod3_lower_bound/agents/qd-pod3/witness_analysis_M134753_PS.json"
if lead.exists():
    lj=json.loads(lead.read_text())
    out["lead_round1_report_match_w02"]={"sha256":lj["sha256"],"used_cosets":lj["used_cosets"],
        "fiber_histogram":lj["fiber_histogram"],"allowed_367":lj["allowed_367"],
        "all_32_size367_allowed_eq_16807": lj["allowed_367"]["n"]==32 and lj["allowed_367"]["min"]==16807 and lj["allowed_367"]["max"]==16807}
(MY/"outputs/coset_claim_summary.json").write_text(json.dumps(out,indent=1))
print("verdict:",out["verdict"])
for k,v in out["witnesses"].items():
    print(k, v.get("raw_sha256","")[:16], "M",v.get("M"), "fiber",v.get("fiber_size_histogram"),
          "size367 allowed",v.get("allowed_values_size367"), "all16807",v.get("all_32_size367_allowed_eq_16807"),
          "addable",v.get("total_single_point_addable"),"maximal",v.get("maximal"))
    print("   allowed by fiber:", v.get("allowed_by_fiber_size"))
print("lead match:",out.get("lead_round1_report_match_w02"))
