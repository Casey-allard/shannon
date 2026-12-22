#!/usr/bin/env python3
"""p83-w5: exact algebraic gauge check for w1 candidate 88a6526067632f70.

If candidate RREF equals RREF(K_base * diag(s)) for s_j in {+1,-1}, then the
candidate code is a signed coordinate-flip gauge of the baseline code:
  - rank and hitting (coordinate values 3<->4 swap) preserved,
  - D box bijects by d_j -> s_j d_j (weight preserved),
  - every prefix-trie collision probability is preserved (the flip only
    relabels +-1 children under each parent), hence R_phi/R2/RJ/Rfull identical.
This script finds the sign vector s and verifies the RREF identity exactly.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import ptc83_lib as a  # noqa: E402
import p83_lib as p83  # noqa: E402

SHA = "88a6526067632f70"


def main():
    u = json.loads((OUT / "ptc_phase83_peer_candidates_union.json").read_text())
    e = [x for x in u["matrices_sorted"] if x["matrix_sha16_rref"] == SHA][0]
    C = e["K_rref"]
    base, piv = a.rref_mod7(p83.K27_BASELINE)
    signs = None
    for j in range(27):
        for s in (1, 6):
            M = [[(v * (s if k == j else 1)) % 7 for k, v in enumerate(row)] for row in base]
            R, _ = a.rref_mod7(M)
            if R == C:
                signs = {j: s}
    if signs is None:
        # try all single flips and report
        rec = {"sha": SHA, "single_flip_gauge": False, "conclusion": "not a single-coordinate sign flip"}
    else:
        j, s = next(iter(signs.items()))
        M = [[(v * (s if k == j else 1)) % 7 for k, v in enumerate(row)] for row in base]
        R, _ = a.rref_mod7(M)
        rec = {
            "sha": SHA, "single_flip_gauge": True, "flipped_column": j,
            "sign_mod7": s, "rref_of_flipped_baseline_equals_candidate": bool(R == C),
            "pivots": piv,
            "proof": ("candidate code = baseline code with coordinate %d negated; "
                      "signed coordinate flip preserves hitting (3<->4), |D|, weight "
                      "histogram, and every prefix-trie collision probability; "
                      "hence exact R_phi/R2/RJ/R_full tie with baseline" % j),
            "reported": e["provenance"][0]["reported"],
            "provenance_files": sorted({p["file"] for p in e["provenance"]}),
        }
    rec["generated_at"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    (OUT / "ptc_phase83_gauge_tie_88a.json").write_text(json.dumps(rec, indent=1))
    print(json.dumps(rec, indent=1))
    return 0 if rec.get("single_flip_gauge") else 1


if __name__ == "__main__":
    sys.exit(main())
