#!/usr/bin/env python3
"""Generate POD_REPORT.json for Pod 6 from roster, submissions, and validation."""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

POD = Path(__file__).resolve().parent
CAMPAIGN = POD.parents[2]
REPO = POD.parents[5]

roster = json.loads((POD / "roster.json").read_text(encoding="utf-8"))
val = json.loads((POD / "pod_validation.json").read_text(encoding="utf-8"))

members = []
for m in roster["members"]:
    d = POD / m["dir"]
    s = json.loads((d / "submission.json").read_text(encoding="utf-8"))
    members.append({
        "agent": m["agent"],
        "role": m["role"],
        "dir": m["dir"],
        "assignment": m["assignment"],
        "status": s.get("status"),
        "claim": s.get("claim"),
        "scripts": s.get("scripts"),
        "outputs": s.get("outputs"),
        "falsifier": s.get("falsifier"),
        "closest_buckets": (s.get("closed_bucket_check") or {}).get("closest_buckets"),
    })

report = {
    "pod": "pod6_redteam",
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "timeline": {"tree": "c5f2cc0dd3e255de", "tasks": ["pod6-redteam", "sync1"]},
    "shared_task": "task-6",
    "phase": "pre-sync ready; post-sync audit + SYNC_01 deliverables pending root hard-sync signal",
    "headcount": 24,
    "workers_spawned": 23,
    "lead": "pod6-redteam",
    "isolation": "Pre-sync Pod 6 read only COMMON_BRIEF, the master obstruction map, checks/, templates/, repository source files and its own outputs. No Pods 1-5 outputs were read by Pod 6 pre-sync. The root-reported p2_w12 numbers were used only as numbers from the root message to build a synthetic table.",
    "gate_versions_observed": {
        "v1": {"sha256": "d5e87c70cacbdf693e937fb35678e67dfa4eaab7b8e5e4a93ccfbe953d280539", "selftest": "8/8", "note": "shipped at Round-1 start; all worker probes ran against v1"},
        "v2": {"sha256": "9fe528bf202ba58158b5f914d065b560dbd6f5c22d287c575e637e276d1f3961", "selftest": "9/9", "note": "STRICT_MARGIN 1e-9"},
        "v3": {"sha256": "a179bd4c02fb57930ba647a4b6cf6a4df850582306cbd3966ce4510acad86589", "selftest": "10/10", "note": "gate0 lower bounds C5_sq,C7,C7_sq,C7_x_Cbar7"},
        "v4": {"sha256": "18030cef1e1c5c53b0dd76c942454caad5a37f341281de13c3df25f638e78a8a", "selftest": "13/13", "note": "P3,C4,P6 alpha anchors"},
        "v5_FINAL": {"sha256": "cbd50cc967643b5dd8b4ec091935e6dd594942cd99ebfb6f2b07ddc01093fd0e", "selftest": "15/15", "note": "C9,Pet alpha>=4; 14 required Species-2 keys; lead audit rerun at v5"},
    },
    "roster_headcount": len(members),
    "roster": members,
    "validation": val,
    "deliverable_index": {
        "roster_contract": ["roster.json", "ASSIGNMENTS.md", "POD_CONTRACT.md"],
        "independent_harness_and_tests": [
            "p6-w01/ (independent Species-2 gate, 61 cases)",
            "p6-w02/ (independent Species-1 gate, 177 cases)",
            "p6-w03/ (metadata bypass, 127 probes)",
            "p6-w04/ (tolerance abuse, 53 tables)",
            "p6-w05/ (submultiplicativity direction/loopholes, 27 cases)",
            "p6-w06/ (process-level attacks, 32 probes)",
            "p6-w07/fresh_gate.py (fresh-process rerun/determinism runner)",
            "p6-w12/evidence_audit.py (stale/forged/prose evidence detector)",
            "p6-w13/ (high-precision constants / ULP audit)",
            "p6-w16/ast_audit.py (evaluator AST integrity scanner)",
            "p6-w19/ (Species-2 axiom consistency panel)",
            "p6-w20/ (gate selftest mutation testing, 7/26 killed v1)",
            "pod6-redteam/script.py (lead gate audit, v5)",
            "pod6-redteam/strict_margin_test.py (named strict-margin test, v5)",
        ],
        "duplicate_bucket_audit": [
            "DUPLICATE_AUDIT_CHECKLIST.md (all 28 buckets + 5 auto-rejected families)",
            "p6-w08/bucket_audit.py (77/77 cases, 1239/1239 assertions)",
            "p6-w09/bucket_signatures.json (28 buckets, 329 regex, 198 negative controls; validation 24/24)",
            "p6-w15/bucket_wash.py (declared-vs-actual bucket washing; 57/57 checks)",
            "p6-w14/prior_art_audit.json (36 FTS queries + 11 ripgrep passes; map errata)",
            "p6-w18/lean_inventory.json + audit_lean_claim.py (74 Lean modules, static claim checker)",
        ],
        "d1_to_d7_kill_audit": [
            "p6-w10/ (exact d=1 alpha=3, d=2 alpha=10 with certificates; d=3 witness 33 + upper 35 from slice double count)",
            "p6-w11/kill_local_decay.py (exact (3/7)^d baselines; 255/255 assertions)",
            "p6-w17/witness_check.py (exact independent-set validator d=1..7; 17 repo seed files accepted)",
            "p6-w21/record_kill.py (floor(vartheta^d)=[3,11,36,121,401,1333,4424]; 78/78 tests)",
            "p6-w22/scaling_audit.py (Species-1 scaling/units/derivation red flags, 23 codes)",
            "p6-w23/sync_audit.py (hard-sync audit driver skeleton + reallocation rules)",
        ],
        "lead_reports": ["PRE_SYNC_FINDINGS.md", "DUPLICATE_AUDIT_CHECKLIST.md", "POD_REPORT.json", "POD_REPORT.md", "pod_validation.json"],
        "post_sync_campaign_root_authorized": ["SYNC_01.md", "SYNC_01.json", "MASTER_OBSTRUCTION_MAP_APPEND_01.md"],
    },
    "key_findings": [
        "Gate v5 FINAL requires 14 Species-2 keys and passes its 15/15 selftest; all old gate_result.json records are stale and must be rerun fresh at sync.",
        "v1 false positives fixed by v2-v5: float-rounding-equality Gate-3 passes (p2_w12 reported by root), missing lower-bound/alpha anchors (tiny C7, negative product values, missing P3/C4/P6/C9/Pet).",
        "Still accepted by v5: squeeze violations (Cbar7>C5; C5=100 & Cbar7=100), inflated Kbar, 1e-12 tolerance slacks below certified lower bounds, Species-1 constants/local-decay+1e-6/vartheta^d, and length-only metadata (boilerplate, path escape).",
        "Named strict-margin rule (abs and rel >=1e-9) rejects the root-reported p2_w12 numbers (NOT a survivor); v5 enforces absolute-only 1e-9, leaving C7=vartheta-2e-9 accepted with rel margin 6.02e-10.",
        "Float baseline (3.0/7.0)^d is below exact (3/7)^d at every d=1..7; at d=5,6,7 correctly rounded equality floats pass the shared strict > without beating the exact rational (p6-w02, p6-w11, p6-w13).",
        "Duplicate audit kit covers all 28 buckets + 5 auto-rejected families with zero cross-bucket signature hits in validation.",
        "d=1..7 audit ground truth: alpha(C7)=3, alpha(C7^2)=10 exact here; floor(vartheta(C7)^d)=[3,11,36,121,401,1333,4424]; 17 repository seed witnesses (d4 108, d5 367, d6 1109, d7 3670 & 3686) accepted with 0 conflicts; best finite roots below certified lower bound 3.258840066218353.",
        "Map errata for append: Bucket 27 parenthetical values 9.985/34.643/118.065 equal formula values 8.985237/33.642745/117.065010 plus 1.000000; Lean theorem+lemma count is 20,030 vs CLAUDE.md 20,010 (convention unresolved); 'Borell' absent from master map while archive has 60 hits.",
        "Prior-art audit: all 11 assigned closed mechanisms are documented in the master maps (buckets given in p6-w14); only Vrana Target (b) overlap is open. scripts/archive_search.py hardcodes /home/callard/shannon and is unusable on this macOS checkout; read-only SQLite surrogate used.",
        "Gate mutation test (v1): 7/26 mutants killed; 19 selftest coverage survivors including removing complement duality and loosening tolerances.",
        "Process-layer weaknesses: orphan descendant survives while gate passes; uncapped stdout; manifest/evaluator self-modification undetected; forged gate_result persists if --json-out omitted.",
    ],
    "open_items_until_sync": [
        "Spawn/monitor is complete: exactly 23 direct workers plus the lead (headcount 24); no worker spawned agents.",
        "Await root hard-sync signal; on signal snapshot hashes of all pods (sync_snapshot.py), rerun every candidate fresh under v5 FINAL, audit definitions/witnesses/Lean claims, and write campaign-root SYNC_01.md, SYNC_01.json, MASTER_OBSTRUCTION_MAP_APPEND_01.md.",
        "Apply rejection label FLOATING_EQUALITY_NO_MARGIN / reject root-reported p2_w12 and POD1F-W3-SHIFTRADIUS if fresh v5 confirms.",
        "At sync, do not list any prose-only claim; only verified survivors, verified new Lean lemmas, verified new impossibility theorems, and reallocation orders for dead subteams.",
    ],
}
out = POD / "POD_REPORT.json"
out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
print(json.dumps({"out": str(out.relative_to(POD)), "headcount": report["headcount"],
                  "members": len(members), "workers": sum(1 for m in members if m["role"] == "worker")}, indent=2))
