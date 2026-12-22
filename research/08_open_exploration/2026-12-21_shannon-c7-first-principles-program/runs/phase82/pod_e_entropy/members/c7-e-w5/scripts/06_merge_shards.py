#!/usr/bin/env python3
"""p82-w5 Phase 82: merge shard candidate-audit JSONs into canonical audits file."""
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
import ptc82 as a  # noqa: E402


def main():
    base = json.loads((OUT / "ptc_phase82_baseline_D23163_audit.json").read_text())
    getcontext_prec = 150
    from decimal import getcontext
    getcontext().prec = getcontext_prec
    base_dec = {"R_phi": Decimal(base["stats_decimal100"]["R_phi"]),
                "R2": Decimal(base["stats_decimal100"]["R2"])}
    allr = {}
    for p in sorted(OUT.glob("ptc_phase82_shard_*.json")) + [OUT / "ptc_phase82_candidate_audits.json"]:
        if not p.exists():
            continue
        try:
            d = json.loads(p.read_text())
        except Exception:
            continue
        for r in d.get("candidates", []):
            sha = r["matrix_sha16_rref"]
            # prefer 'full' over structural_fast; later entries can overwrite older ones
            if sha in allr and allr[sha].get("audit_level") == "full" and r.get("audit_level") != "full":
                continue
            allr[sha] = r
    rows = sorted(allr.values(), key=lambda r: ((r.get("stats_float") or {}).get("R_phi", 1e9)
                                                 if r.get("stats_float") else 1e9))
    counts = {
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
        "any_Rphi_le_0": any(Decimal(r["stats_decimal100"]["R_phi"]) <= 0
                             for r in rows if r.get("stats_decimal100")),
        "any_R2_le_0": any(Decimal(r["stats_decimal100"]["R2"]) <= 0
                           for r in rows if r.get("stats_decimal100")),
    }
    out = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "auditor": "c7-pod-e/p82-w5 (c7-e-w5)",
        "phase": 82,
        "baseline": {"D": base["D"], "R_phi_decimal100": base["stats_decimal100"]["R_phi"],
                     "R_phi_float": base["stats_float"]["R_phi"]},
        "near_eps_reported": 1e-6,
        "tie_eps_decimal": "1E-30",
        "counts": counts,
        "candidates": rows,
    }
    (OUT / "ptc_phase82_candidate_audits.json").write_text(json.dumps(a.strip_private(out), indent=1))
    print("merged", len(rows), "rows; counts:", counts)
    return 0


if __name__ == "__main__":
    sys.exit(main())
