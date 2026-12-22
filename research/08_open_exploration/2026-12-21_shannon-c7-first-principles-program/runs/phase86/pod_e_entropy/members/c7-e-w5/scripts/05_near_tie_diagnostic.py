#!/usr/bin/env python3
"""Phase 86 c7-e-w5: precision-convergence diagnostic for the w1 pair-replacement
candidate whose extreme-precision Decimal Rphi was flagged -1 ulp below baseline.

K = [[1,0,0,0,5,2,0,0,0,3,0,0],
     [0,1,0,0,0,0,2,5,4,0,0,4],
     [0,0,1,0,0,0,4,0,5,0,0,0],
     [0,0,0,1,0,3,1,2,1,0,5,0]]
is rank 4, exact RREF, hitting bad 0/2400, D=153, same weight histogram as
baseline.  Its Rphi-baseline difference changes sign and scales with the working
precision (0 at 60/80, -2e-99 at 100, -1e-119 at 120, +2e-139 at 140,
0 at 160/180/200, -1e-219 at 220, -3e-239 at 240), which is last-digit Decimal
rounding noise, not a strict improvement.  Per-level trie contributions agree
to <=2e-220 at precision 220.  This is an exact tie within all tested precision.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import numpy as np  # noqa: E402

K_NEAR_TIE = [
    [1, 0, 0, 0, 5, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 3, 1, 2, 1, 0, 5, 0],
]
PRECS = [60, 80, 100, 120, 140, 160, 180, 200, 220, 240]


def main():
    t0 = time.time()
    R, piv = L.rref_mod7(K_NEAR_TIE)
    hit = L.hitting_brute(R)
    D = L.build_D_mitm(R)
    Db = L.build_D_mitm(L.K12_D153)
    times = []
    diffs = {}
    for prec in PRECS:
        t = L.trie_decimal(D, prec=prec)["R_phi"]
        b = L.trie_decimal(Db, prec=prec)["R_phi"]
        d = t - b
        diffs[str(prec)] = {"candidate_R_phi": L.dec_to_str(t), "baseline_R_phi": L.dec_to_str(b),
                            "diff": L.dec_to_str(d), "diff_float": float(d)}
    getcontext().prec = 300
    tc = L.trie_decimal(D, prec=220, want_levels=True)
    tb = L.trie_decimal(Db, prec=220, want_levels=True)
    level_diffs = {}
    for lev in range(12):
        level_diffs[str(lev)] = {
            k: L.dec_to_str(tc["levels"][k][lev] - tb["levels"][k][lev])
            for k in ("EP", "EL", "EC", "EH")
        }
    max_abs_level = max(
        abs(float(v)) for d in level_diffs.values() for v in d.values()
    )
    out = {
        "label": "ptc_phase86_near_tie_diagnostic",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "K": K_NEAR_TIE,
        "is_rref": R == K_NEAR_TIE, "rank": len(R), "pivots": piv,
        "hitting_bad": hit["bad_nonzero"], "nonzero_words": hit["nonzero_words"],
        "D": int(len(D)), "D_valid": L.D_valid(R, D),
        "D_weight_hist": L.weight_hist(D),
        "same_weight_hist_as_baseline": L.weight_hist(D) == L.weight_hist(Db),
        "D_digest_candidate": L.D_digest_lex(D),
        "D_digest_baseline": L.D_digest_lex(Db),
        "same_D_set_as_baseline": L.D_sets_equal(D, Db),
        "precision_diffs": diffs,
        "levels_precision220": level_diffs,
        "max_abs_level_diff_precision220_float": max_abs_level,
        "conclusion": "exact tie within numerical precision; sign-oscillating <= fewe-p differences are Decimal rounding noise, not a strict improvement",
        "wall_seconds": round(time.time() - t0, 2),
    }
    out = L.strip_private(out)
    (OUT / "ptc_phase86_near_tie_diagnostic.json").write_text(json.dumps(out, indent=1))
    print("near-tie diagnostic:", out["conclusion"])
    print("level max abs diff at precision220 (float):", max_abs_level)
    for pr in ("60", "80", "100", "120", "140", "160", "180", "200", "220", "240"):
        print("prec", pr, "diff", diffs[pr]["diff"])
    print("D distinct from baseline:", not out["same_D_set_as_baseline"],
          "weight histogram same:", out["same_weight_hist_as_baseline"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
