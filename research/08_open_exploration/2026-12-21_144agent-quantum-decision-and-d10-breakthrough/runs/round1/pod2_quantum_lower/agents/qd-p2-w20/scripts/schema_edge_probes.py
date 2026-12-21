#!/usr/bin/env python3
"""Targeted schema-semantics probes of the shared verifier's povm_code path.

All probe manifests live under outputs/probes (not outputs/manifests), are
schema variants of our own exact m=10 control, and are verified individually.
Probes confirm:
  1. claim_type povm_m11_code with m=10 fails claim.m_equals_11 (status rejected);
  2. a tampered data.sha256 fails data.sha256;
  3. reversing the sites list (a graph automorphism of C7⊠²) without permuting
     the effect axis still passes as a control: validity depends only on
     confusability among the coordinates in sites[u];
  4. swapping only two entries of the sites list (not an automorphism) without
     permuting effects fails orthogonality: sites[u] is the coordinate of
     effect axis u.
"""
from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
from pathlib import Path

from manifest_builder import sha256_file, write_manifest, validate_manifest_basics

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
CAMPAIGN = AGENT_DIR.parents[4]
VERIFIER = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"
OUT = AGENT_DIR / "outputs"
PROBES = OUT / "probes"
LOGS = OUT / "logs"
MANIFESTS = OUT / "manifests"


def run_probe(name: str, manifest: dict) -> dict:
    mp = PROBES / f"{name}.manifest.json"
    write_manifest(manifest, mp)
    probs = validate_manifest_basics(manifest, base_dir=PROBES)
    rp = LOGS / f"probe_{name}.json"
    sp = LOGS / f"probe_{name}.stderr.txt"
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(VERIFIER),
         "--manifest", str(mp), "--json-out", str(rp)],
        capture_output=True, text=True, env=env, cwd=str(CAMPAIGN))
    sp.write_text(proc.stderr, encoding="utf-8")
    with open(rp, encoding="utf-8") as fh:
        rep = json.load(fh)
    res = rep["results"][0]
    failed = [c["name"] for c in res["checks"] if not c["ok"]]
    print(f"{name}: exit={proc.returncode} status={res['status']} failed={failed} "
          f"basic_validation_problems={probs}")
    return {
        "probe": name,
        "manifest_rel": str(mp.relative_to(AGENT_DIR)),
        "report_rel": str(rp.relative_to(AGENT_DIR)),
        "exit_code": proc.returncode,
        "ok": res["ok"],
        "accepted": res["accepted"],
        "status": res["status"],
        "failed_checks": failed,
        "basic_validation_problems": probs,
        "n_checks": len(res["checks"]),
    }


def main() -> int:
    PROBES.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(parents=True, exist_ok=True)
    with open(MANIFESTS / "control_m10_rank1.manifest.json", encoding="utf-8") as fh:
        base = json.load(fh)
    # Re-point data path relative to outputs/probes (same relative depth as outputs/manifests).
    base["data"]["path"] = "../arrays/control_m10_rank1.npz"
    base["data"]["sha256"] = sha256_file(OUT / "arrays" / "control_m10_rank1.npz")

    rows = []

    # Probe 1: claim_type claims m=11 but m=10 -> only claim.m_equals_11 fails.
    p1 = copy.deepcopy(base)
    p1["claim_id"] = "qd-p2-w20-probe-m11-claim-on-m10"
    p1["claim_type"] = "povm_m11_code"
    p1["claim"] = "PROBE: m=10 control mislabelled as povm_m11_code"
    rows.append(run_probe("m11_claim_on_m10", p1))

    # Probe 2: tampered sha256 -> only data.sha256 fails.
    p2 = copy.deepcopy(base)
    p2["claim_id"] = "qd-p2-w20-probe-tampered-sha"
    p2["data"]["sha256"] = "0" * 64
    rows.append(run_probe("tampered_sha256", p2))

    # Probe 3: reversed sites = graph automorphism -> still a valid control.
    p3 = copy.deepcopy(base)
    p3["claim_id"] = "qd-p2-w20-probe-reversed-sites-automorphism"
    p3["sites"] = list(reversed(p3["sites"]))
    rows.append(run_probe("reversed_sites_automorphism", p3))

    # Probe 4: swap two site labels only -> misaligned effects, orthogonality fails.
    p4 = copy.deepcopy(base)
    p4["claim_id"] = "qd-p2-w20-probe-swapped-sites-unpermuted"
    p4["sites"] = copy.deepcopy(base["sites"])
    p4["sites"][0], p4["sites"][1] = p4["sites"][1], p4["sites"][0]
    rows.append(run_probe("swapped_sites_unpermuted", p4))

    report = {
        "purpose": ("schema semantics probes on our own m=10 control; probes 1,2,4 "
                    "expected rejected, probe 3 (automorphism relabeling) expected "
                    "to remain a valid checked_noncertificate control"),
        "probes": rows,
        "summary": {
            "rejected_probe_names": [r["probe"] for r in rows if r["status"] == "rejected"],
            "noncertificate_probe_names": [
                r["probe"] for r in rows if r["status"] == "checked_noncertificate"],
            "accepted_any": any(r["accepted"] for r in rows),
        },
    }
    with open(OUT / "schema_edge_probes.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")
    print(json.dumps(report["summary"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
