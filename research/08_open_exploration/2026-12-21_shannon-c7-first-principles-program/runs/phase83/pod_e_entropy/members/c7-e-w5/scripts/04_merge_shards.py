#!/usr/bin/env python3
"""Merge p83-w5 candidate audit shards into canonical outputs JSON."""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import p83_lib as p83  # noqa: E402
import ptc83_lib as a  # noqa: E402

SHARD_GLOBS = ["ptc_phase83_nearch_audits.json", "ptc_phase83_shard_*.json",
               "ptc_phase83_late_*.json", "ptc_phase83_extra_*.json"]


def main():
    merged = {}
    sources = []
    for pat in SHARD_GLOBS:
        for p in sorted(OUT.glob(pat)):
            try:
                d = json.loads(p.read_text())
            except Exception as e:  # noqa: BLE001
                print("skip", p.name, e)
                continue
            sources.append(p.name)
            for r in d.get("candidates", []):
                merged[r["matrix_sha16_rref"]] = r
    base = json.loads((OUT / "ptc_phase83_baseline_n27_audit.json").read_text())
    rows = sorted(merged.values(),
                  key=lambda r: (r.get("stats_float") or {}).get("R_phi", 1e9)
                  if r.get("stats_float") else 1e9)
    out = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "auditor": "c7-pod-e/p83-w5 (c7-e-w5)",
        "phase": 83,
        "baseline": {"D": base["baseline_n27"]["D"],
                     "R_phi_decimal120": base["baseline_n27"]["stats_decimal160"]["R_phi"],
                     "R_phi_float": base["baseline_n27"]["stats_float"]["R_phi"]},
        "tie_eps_decimal": "1E-30",
        "sources": sources,
        "counts": {
            "strictly_better_Rphi": sum(1 for r in rows if
                (r.get("vs_baseline") or {}).get("classification") == "strictly_better_Rphi"),
            "equivalent_Rphi": sum(1 for r in rows if
                (r.get("vs_baseline") or {}).get("classification") == "equivalent_Rphi"),
            "worse_Rphi": sum(1 for r in rows if
                (r.get("vs_baseline") or {}).get("classification") == "worse_Rphi"
                or ((r.get("vs_baseline") or {}).get("classification_float") == "worse_Rphi_float")),
            "full_audited": sum(1 for r in rows if r.get("audit_level") == "full"),
            "structural_fast": sum(1 for r in rows if r.get("audit_level") != "full"),
            "structural_FAIL": sum(1 for r in rows if not r.get("structural_pass")),
            "any_Rphi_le_0": any(Decimal(r["stats_decimal120"]["R_phi"]) <= 0
                                 for r in rows if r.get("stats_decimal120")),
            "any_R2_le_0": any(Decimal(r["stats_decimal120"]["R2"]) <= 0
                               for r in rows if r.get("stats_decimal120")),
        },
        "candidates": rows,
    }
    (OUT / "ptc_phase83_candidate_audits.json").write_text(
        json.dumps(a.strip_private(out), indent=1))
    print("merged", len(rows), "candidates from", len(sources), "files")
    print(json.dumps(out["counts"], indent=1))
    for r in rows:
        vb = r.get("vs_baseline") or {}
        print(f"  {r['matrix_sha16_rref']} {r['audit_level']:16s} rank={r['rank']} "
              f"D={r['D']} bad={r.get('hitting',{}).get('bad_nonzero')} "
              f"phi_f={r.get('stats_float',{}).get('R_phi')} "
              f"cls={vb.get('classification') or vb.get('classification_float')} "
              f"verdict={r['verdict']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
