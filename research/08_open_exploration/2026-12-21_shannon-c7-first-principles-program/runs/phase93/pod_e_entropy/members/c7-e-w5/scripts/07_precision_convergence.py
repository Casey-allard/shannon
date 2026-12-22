#!/usr/bin/env python3
"""Phase 93 c7-e-w5: convergence of additive n18+n9 Decimal R_phi with
working precision, to establish which leading digits are trustworthy.

Computes factor prefix tries at prec in {220, 260, 300} and compares the
summed n27 R_phi/R2 with:
  * audit_lib prec=240 additive (06_highprec_check.py)
  * w3 fresh decimal220_additive token
  * AUTH27 baseline_Rphi_decimal token (240 sig digits, from baseline_data_93)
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
import p93_lib as P93  # noqa: E402
import numpy as np  # noqa: E402


def firstdiff(x, y):
    for i, (a, b) in enumerate(zip(x, y)):
        if a != b:
            return {"index": i, "x_ctx": x[max(0, i - 12):i + 15],
                    "y_ctx": y[max(0, i - 12):i + 15]}
    return {"index": min(len(x), len(y)), "x_ctx": "", "y_ctx": ""}


def main():
    K18 = P93.K18_D2069_ROWS
    K9 = P93.K9_KORDER_ROWS
    D18 = L.build_D_mitm(np.array(K18, dtype=np.int64), split_left=9)
    D9 = L.build_D_mitm(np.array(K9, dtype=np.int64), split_left=4)
    out = {"label": "precision_convergence", "runs": {}}
    t0 = time.time()
    for prec in (220, 260, 300):
        t1 = time.time()
        t18 = L.trie_decimal(D18, prec=prec)
        t9 = L.trie_decimal(D9, prec=prec)
        old = getcontext().prec
        getcontext().prec = prec + 20
        rp = t18["R_phi"] + t9["R_phi"]
        r2 = t18["R2"] + t9["R2"]
        getcontext().prec = old
        out["runs"][str(prec)] = {
            "R_phi": format(rp, "f"), "R2": format(r2, "f"),
            "seconds": round(time.time() - t1, 2),
        }
        print(f"prec={prec} wall={out['runs'][str(prec)]['seconds']}s")
        print(" Rphi tail:", out["runs"][str(prec)]["R_phi"][-70:], flush=True)

    # save the runs first (independent of the high-precision direct job)
    (OUT / "ptc_phase93_precision_convergence.json").write_text(
        json.dumps(out, indent=1))
    # load my earlier 240 result and the tokens (may be missing while running)
    hpp = OUT / "ptc_phase93_highprec_check.json"
    if hpp.exists():
        hp = json.loads(hpp.read_text())
        mine240 = hp["additive_n27_decimal240"]["R_phi"]
        mine240r2 = hp["additive_n27_decimal240"]["R2"]
    else:
        mine240 = ""; mine240r2 = ""
    w3 = json.loads((ROOT.parent / "c7-e-w3" / "outputs" /
                     "01_verify_baseline.json").read_text())
    w3_220 = w3["decimal220_additive"]["R_phi"]
    auth27 = ("1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621346368408035713056644135701239402934061994506060893474809435838")
    out["tokens"] = {"my240": mine240, "w3_220": w3_220, "auth27": auth27,
                     "my240_R2": mine240r2}
    out["firstdiff"] = {
        "prec220_vs_260": firstdiff(out["runs"]["220"]["R_phi"],
                                    out["runs"]["260"]["R_phi"]),
        "prec260_vs_300": firstdiff(out["runs"]["260"]["R_phi"],
                                    out["runs"]["300"]["R_phi"]),
        "prec260_vs_auth27": firstdiff(out["runs"]["260"]["R_phi"], auth27),
        "prec300_vs_auth27": firstdiff(out["runs"]["300"]["R_phi"], auth27),
        "prec260_vs_w3_220": firstdiff(out["runs"]["260"]["R_phi"], w3_220),
    }
    if mine240:
        out["firstdiff"]["prec260_vs_my240"] = firstdiff(
            out["runs"]["260"]["R_phi"], mine240)
        out["firstdiff"]["my240_vs_auth27"] = firstdiff(mine240, auth27)
    out["converged_260_300_prefix_same_through_index"] = (
        out["firstdiff"]["prec260_vs_300"]["index"])
    out["seconds"] = round(time.time() - t0, 2)
    (OUT / "ptc_phase93_precision_convergence.json").write_text(
        json.dumps(out, indent=1))
    for k, v in out["firstdiff"].items():
        print(k, v)
    return 0


if __name__ == "__main__":
    sys.exit(main())
